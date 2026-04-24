/*
 * bench2-2.c — Chameleon (carry-only) with new clean types
 *
 * Uses carry_finder_t, carry_dh_t, carry_perm_walk from library.
 * No _v1 types.
 *
 * Author: Fabian Franz & Claude (Anthropic)
 * License: MIT
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "carry_rng_lib.h"

#define SIZE (200 * 1024 * 1024)
#define RUNS 5

static double bench(const char *label, void (*fn)(void *ctx, uint8_t *buf, size_t n),
                    void *ctx, uint8_t *buf, size_t n) {
    double times[RUNS];
    for (int r = 0; r < RUNS; r++) {
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        fn(ctx, buf, n);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        times[r] = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
    }
    for (int i = 0; i < RUNS - 1; i++)
        for (int j = i + 1; j < RUNS; j++)
            if (times[j] < times[i]) { double t = times[i]; times[i] = times[j]; times[j] = t; }
    double sum = 0;
    for (int i = 1; i < RUNS - 1; i++) sum += times[i];
    double avg = sum / (RUNS - 2);
    double mbits = (double)n * 8.0 / 1e6 / avg;
    printf("  %-35s  %.3fs  →  %8.0f Mbit/s\n", label, avg, mbits);
    return mbits;
}

/* ══════════════════════════════════════════════════════
 * Carry-only fast context (new clean types)
 * ══════════════════════════════════════════════════════ */

typedef struct {
    __m512i reg[4];
    uint64_t p[4];
    uint8_t perm[64];
    __m512i perm_vec;
    __m512i running_mask;
    carry_finder_t finder;
    carry_dh_t dh;
    int tick;
} carry_fast_ctx_t;

static void carry_fast_init_perm(carry_fast_ctx_t *r) {
    for (int i = 0; i < 64; i++) r->perm[i] = (uint8_t)i;
    uint64_t lanes[8];
    _mm512_storeu_si512((__m512i*)lanes, r->reg[0]);
    uint64_t seed = lanes[0];
    for (int i = 63; i > 0; i--) {
        seed = seed * 6364136223846793005ULL + 1;
        int j = (int)((seed >> 33) % (uint64_t)(i + 1));
        uint8_t tmp = r->perm[i];
        r->perm[i] = r->perm[j];
        r->perm[j] = tmp;
    }
    r->perm_vec = _mm512_loadu_si512((__m512i*)r->perm);
    r->running_mask = _mm512_setzero_si512();
    r->dh.active = 0;
    r->tick = 0;
    r->finder.rotate_reg = 0;
    r->finder.total_rotations = 0;
}

/* ── Gen: carry-only, no rotation ── */

static void gen_fast(carry_fast_ctx_t *r, uint8_t *buf, size_t n) {
    __m512i pv0 = _mm512_set1_epi64(r->p[0]);
    __m512i pv1 = _mm512_set1_epi64(r->p[1]);
    __m512i pv2 = _mm512_set1_epi64(r->p[2]);
    __m512i pv3 = _mm512_set1_epi64(r->p[3]);
    __m512i running_mask = r->running_mask;
    __m512i perm_vec = r->perm_vec;
    uint8_t *perm = r->perm;
    size_t aligned_n = n & ~127ULL;
    size_t i = 0;

    while (i < aligned_n) {
        uint8_t block0[64] __attribute__((aligned(64)));
        uint8_t block1[64] __attribute__((aligned(64)));

        for (int j = 0; j < 64; j += 4) {
            block0[j]   = (uint8_t)carry_shift(&r->reg[0], pv0);
            block0[j+1] = (uint8_t)carry_shift(&r->reg[1], pv1);
            block0[j+2] = (uint8_t)carry_shift(&r->reg[2], pv2);
            block0[j+3] = (uint8_t)carry_shift(&r->reg[3], pv3);
        }
        for (int j = 0; j < 64; j += 4) {
            block1[j]   = (uint8_t)carry_shift(&r->reg[3], pv3);
            block1[j+1] = (uint8_t)carry_shift(&r->reg[2], pv2);
            block1[j+2] = (uint8_t)carry_shift(&r->reg[1], pv1);
            block1[j+3] = (uint8_t)carry_shift(&r->reg[0], pv0);
        }

        __m512i z0 = _mm512_load_si512((__m512i*)block0);
        __m512i z1 = _mm512_load_si512((__m512i*)block1);
        z1 = _mm512_xor_si512(z1, z0);
        z0 = _mm512_xor_si512(z0, running_mask);
        running_mask = z1;

        z0 = _mm512_permutexvar_epi8(perm_vec, z0);
        z1 = _mm512_permutexvar_epi8(perm_vec, z1);

        _mm512_stream_si512((__m512i*)(buf + i),      z0);
        _mm512_stream_si512((__m512i*)(buf + i + 64), z1);

        int sa = block0[0] & 63;
        int sb = block1[0] & 63;
        uint8_t tmp = perm[sa];
        perm[sa] = perm[sb];
        perm[sb] = tmp;
        perm_vec = _mm512_loadu_si512((__m512i*)perm);

        i += 128;
    }
    _mm_sfence();
    r->running_mask = running_mask;
    r->perm_vec = perm_vec;
}

/* ── Gen: carry-only with rotation + DH ── */

static void gen_fast_rotate(carry_fast_ctx_t *r, uint8_t *buf, size_t n) {
    __m512i pv[4] = {
        _mm512_set1_epi64(r->p[0]), _mm512_set1_epi64(r->p[1]),
        _mm512_set1_epi64(r->p[2]), _mm512_set1_epi64(r->p[3])
    };
    __m512i running_mask = r->running_mask;
    __m512i perm_vec = r->perm_vec;
    int tick = r->tick;
    uint64_t carry_acc = 0;
    size_t aligned_n = n & ~127ULL;
    size_t i = 0;

    while (i < aligned_n) {
        uint8_t block0[64] __attribute__((aligned(64)));
        uint8_t block1[64] __attribute__((aligned(64)));

        uint32_t c = 0;
        for (int j = 0; j < 64; j += 4) {
            block0[j]   = (uint8_t)carry_shift(&r->reg[0], pv[0]);
            block0[j+1] = (uint8_t)carry_shift(&r->reg[1], pv[1]);
            block0[j+2] = (uint8_t)carry_shift(&r->reg[2], pv[2]);
            block0[j+3] = (uint8_t)carry_shift(&r->reg[3], pv[3]);
        }
        /* Capture last carries for accumulator */
        c  = (uint32_t)block0[60];
        c |= (uint32_t)block0[61] << 8;
        c |= (uint32_t)block0[62] << 16;
        c |= (uint32_t)block0[63] << 24;

        for (int j = 0; j < 64; j += 4) {
            block1[j]   = (uint8_t)carry_shift(&r->reg[3], pv[3]);
            block1[j+1] = (uint8_t)carry_shift(&r->reg[2], pv[2]);
            block1[j+2] = (uint8_t)carry_shift(&r->reg[1], pv[1]);
            block1[j+3] = (uint8_t)carry_shift(&r->reg[0], pv[0]);
        }

        carry_acc ^= (uint64_t)c;
        carry_acc = (carry_acc << 5) | (carry_acc >> 59);

        /* Perm walk before output */
        uint8_t rot = ((uint8_t)carry_acc & 0x1F) | 1;
        perm_vec = carry_perm_walk(perm_vec, rot);

        __m512i z0 = _mm512_load_si512((__m512i*)block0);
        __m512i z1 = _mm512_load_si512((__m512i*)block1);
        z1 = _mm512_xor_si512(z1, z0);
        z0 = _mm512_xor_si512(z0, running_mask);
        running_mask = z1;

        z0 = _mm512_permutexvar_epi8(perm_vec, z0);
        z1 = _mm512_permutexvar_epi8(perm_vec, z1);

        _mm512_stream_si512((__m512i*)(buf + i),      z0);
        _mm512_stream_si512((__m512i*)(buf + i + 64), z1);

        /* Background work every 64 blocks */
        if (++tick >= 64) {
            tick = 0;
            uint64_t seed = carry_acc >> 32;

            if (r->dh.active) {
                if (carry_dh_tick(&r->dh)) {
                    int tgt = r->dh.target;
                    carry_dh_apply(&r->reg[tgt], &r->dh);
                    r->p[tgt] = r->dh.p;
                    pv[tgt] = _mm512_set1_epi64(r->dh.p);

                    int next_reg = (tgt + 1) & 3;
                    int rots = r->finder.total_rotations + 1;
                    carry_finder_start(&r->finder, 47, 61, seed);
                    r->finder.total_rotations = rots;
                    r->finder.rotate_reg = next_reg;
                }
            } else {
                carry_finder_tick(&r->finder);
                if (r->finder.found) {
                    int tgt = r->finder.rotate_reg;
                    carry_dh_start(&r->dh, seed, r->finder.prime, tgt);
                }
            }
        }

        i += 128;
    }
    _mm_sfence();
    r->running_mask = running_mask;
    r->perm_vec = perm_vec;
    r->tick = tick;
}

/* ── Wrappers ── */

static void wrap_safe(void *ctx, uint8_t *buf, size_t n) {
    carry_rng_gen((carry_rng_t *)ctx, buf, n);
}

static void wrap_fast(void *ctx, uint8_t *buf, size_t n) {
    gen_fast((carry_fast_ctx_t *)ctx, buf, n);
}

static void wrap_fast_rotate(void *ctx, uint8_t *buf, size_t n) {
    carry_fast_ctx_t *rc = (carry_fast_ctx_t *)ctx;
    carry_finder_start(&rc->finder, 47, 61, 0x123456789ABCDEFULL);
    rc->finder.rotate_reg = 0;
    rc->finder.total_rotations = 0;
    rc->dh.active = 0;
    gen_fast_rotate(rc, buf, n);
}

static void init_from_safe(carry_fast_ctx_t *fast, carry_rng_t *safe,
                           const uint64_t primes[4]) {
    for (int i = 0; i < 4; i++) fast->p[i] = primes[i];
    fast->reg[0] = safe->reg[0];
    fast->reg[1] = safe->reg[1];
    fast->reg[2] = safe->reg[2];
    uint64_t la[8], lb[8], ld[8];
    _mm512_storeu_si512((__m512i*)la, safe->reg[0]);
    _mm512_storeu_si512((__m512i*)lb, safe->reg[1]);
    for (int j = 0; j < 8; j++) {
        ld[j] = (la[j] ^ lb[j]) % primes[3];
        if (!ld[j]) ld[j] = 1;
    }
    fast->reg[3] = _mm512_loadu_si512((__m512i*)ld);
    carry_fast_init_perm(fast);
}

int main(void) {
    uint8_t *buf = aligned_alloc(64, SIZE);
    if (!buf) { perror("alloc"); return 1; }

    uint8_t key[32];
    for (int i = 0; i < 32; i++) key[i] = (uint8_t)(i * 37 + 7);

    printf("╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  bench2-2 — Chameleon (carry-only) new clean types          ║\n");
    printf("║  %d MB, trimmed mean of %d runs                             ║\n",
           SIZE / (1024*1024), RUNS);
    printf("╚══════════════════════════════════════════════════════════════╝\n\n");

    /* Find 4 safe primes */
    printf("─── Finding 4 safe primes ───\n\n");
    uint64_t primes[4];
    uint64_t starts[4] = {
        (1ULL << 47) + 1, (1ULL << 50) + 1,
        (1ULL << 54) + 1, (1ULL << 57) + 1,
    };
    for (int i = 0; i < 4; i++) {
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        uint64_t checked = 0;
        for (uint64_t p = starts[i]; ; p += 2) {
            checked++;
            if (carry_is_safe_prime(p)) { primes[i] = p; break; }
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double dt = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
        int bits = 64 - __builtin_clzll(primes[i]);
        printf("  p[%d] = %lu  (%d-bit)  found in %.4fs (%lu checked)\n",
               i, primes[i], bits, dt, checked);
    }
    printf("\n");

    carry_rng_t safe;
    carry_rng_init_keyed(&safe, key);

    carry_fast_ctx_t fast;
    carry_fast_init_keyed(&fast, key, CARRY_FAST_BURN_DEFAULT,
                          (carry_fast_gen_fn)gen_fast_rotate);

    printf("─── Keyed Init ───\n\n");
    for (int j = 0; j < 4; j++) {
        int bits = 64 - __builtin_clzll(fast.p[j]);
        printf("  p[%d] = %lu  (%d-bit)\n", j, fast.p[j], bits);
    }
    printf("\n");

    printf("─── Throughput ───\n\n");

    double sp_safe = bench("Safe (full arch)", wrap_safe, &safe, buf, SIZE);
    int nz = 0;
    for (int i = 0; i < 1000; i++) nz += (buf[i] != 0);
    printf("    sanity: %d/1000 nonzero\n\n", nz);

    double sp_fast = bench("Fast (XOR+Perm, 4 primes)", wrap_fast, &fast, buf, SIZE);
    nz = 0;
    for (int i = 0; i < 1000; i++) nz += (buf[i] != 0);
    printf("    sanity: %d/1000 nonzero\n\n", nz);

    carry_fast_ctx_t rot;
    memcpy(&rot, &fast, sizeof(rot));
    carry_fast_init_perm(&rot);

    double sp_rot = bench("Fast + rotation + DH", wrap_fast_rotate, &rot, buf, SIZE);
    nz = 0;
    for (int i = 0; i < 1000; i++) nz += (buf[i] != 0);
    printf("    sanity: %d/1000 nonzero\n\n", nz);

    printf("─── Summary ───\n\n");
    printf("  Safe:                 %8.0f Mbit/s\n", sp_safe);
    printf("  Fast:                 %8.0f Mbit/s   (%.1fx vs safe)\n", sp_fast, sp_fast / sp_safe);
    printf("  Fast + rot + DH:      %8.0f Mbit/s   (%.1fx vs safe)\n", sp_rot, sp_rot / sp_safe);
    printf("  Rotation overhead:    %.1f%%\n", 100.0 * (1.0 - sp_rot / sp_fast));
    printf("\n");

    free(buf);
    return 0;
}
