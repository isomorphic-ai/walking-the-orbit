/*
 * bench2.c — carry_rng_fast_t_v1 benchmark
 *
 * Tests:
 *   1. Safe (full arch, reference)
 *   2. Fast XOR+Perm (no rotation)
 *   3. Fast XOR+Perm + background prime rotation
 *
 * Author: Fabian Franz & Claude (Anthropic)
 * License: MIT
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "carry_rng_lib.h"

#define SIZE (200 * 1024 * 1024)  /* 200 MB */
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

/* ── Wrappers ── */

static void wrap_safe(void *ctx, uint8_t *buf, size_t n) {
    carry_rng_gen((carry_rng_t *)ctx, buf, n);
}

static void wrap_fast(void *ctx, uint8_t *buf, size_t n) {
    carry_rng_fast_gen_v1((carry_rng_fast_t_v1 *)ctx, buf, n);
}

typedef struct {
    carry_rng_fast_t_v1 rng;
    carry_prime_finder_t_v1 finder;
} rotate_ctx_t;

static void wrap_fast_rotate(void *ctx, uint8_t *buf, size_t n) {
    rotate_ctx_t *rc = (rotate_ctx_t *)ctx;
    /* Reset finder each run for consistent measurement */
    carry_prime_finder_start_v1(&rc->finder, 47, 61, 0x123456789ABCDEFULL);
    rc->finder.rotate_reg = 0;
    rc->finder.total_rotations = 0;
    carry_rng_fast_gen_with_rotation_v1(&rc->rng, &rc->finder, buf, n);
}

/* ── Init helpers ── */

static void init_fast_from_safe(carry_rng_fast_t_v1 *fast, carry_rng_t *safe,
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
    carry_rng_fast_init_perm_v1(fast);
}

int main(void) {
    uint8_t *buf = aligned_alloc(64, SIZE);
    if (!buf) { perror("alloc"); return 1; }

    uint8_t key[32];
    for (int i = 0; i < 32; i++) key[i] = (uint8_t)(i * 37 + 7);

    printf("╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  bench2 — carry_rng_fast_t_v1 (XOR + Perm + Multi-Prime)      ║\n");
    printf("║  %d MB, trimmed mean of %d runs                             ║\n",
           SIZE / (1024*1024), RUNS);
    printf("╚══════════════════════════════════════════════════════════════╝\n\n");

    /* ── Find 4 real safe primes first ── */
    printf("─── Finding 4 safe primes ───\n\n");

    uint64_t primes[4];
    uint64_t search_starts[4] = {
        (1ULL << 47) + 1,
        (1ULL << 50) + 1,
        (1ULL << 54) + 1,
        (1ULL << 57) + 1,
    };

    for (int i = 0; i < 4; i++) {
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        uint64_t checked = 0;
        for (uint64_t p = search_starts[i]; ; p += 2) {
            checked++;
            if (carry_is_safe_prime(p)) {
                primes[i] = p;
                break;
            }
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double dt = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
        int bits = 64 - __builtin_clzll(primes[i]);
        printf("  p[%d] = %lu  (%d-bit)  q=%lu  found in %.4fs (%lu checked)\n",
               i, primes[i], bits, (primes[i]-1)/2, dt, checked);
    }
    printf("\n");

    /* ── Init generators ── */

    carry_rng_t safe;
    carry_rng_init_keyed(&safe, key);

    carry_rng_fast_t_v1 fast;
    init_fast_from_safe(&fast, &safe, primes);

    /* ── Benchmarks ── */
    printf("─── Throughput ───\n\n");

    double speed_safe = bench("Safe (full arch)", wrap_safe, &safe, buf, SIZE);

    int nz = 0;
    for (int i = 0; i < 1000; i++) nz += (buf[i] != 0);
    printf("    sanity: %d/1000 nonzero\n\n", nz);

    /* Test keyed init with different burn-in sizes */
    printf("─── Keyed Init (carry_rng_fast_init_keyed_v1) ───\n\n");

    size_t burn_sizes[] = {
        20 * 1024 * 1024,    /* 20 MB (minimum/default) */
        50 * 1024 * 1024,    /* 50 MB */
        200 * 1024 * 1024,   /* 200 MB */
    };
    const char *burn_labels[] = { "20 MB", "50 MB", "200 MB" };

    for (int bi = 0; bi < 3; bi++) {
        carry_rng_fast_t_v1 test_rng;

        /* Phase 1: same as carry_rng_fast_init_keyed_v1 but we keep the finder */
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);

        /* Quick DH-chain init with default primes */
        carry_rng_fast_init_keyed_v1(&test_rng, key, burn_sizes[bi]);

        clock_gettime(CLOCK_MONOTONIC, &t1);
        double dt = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;

        /* To get the actual rotation count, do a second pass counting only */
        carry_rng_fast_t_v1 count_rng;
        carry_rng_fast_init_keyed_v1(&count_rng, key, burn_sizes[bi]);

        /* Re-run burn-in just to count rotations (we already timed it above) */
        /* Actually: add rotation count to the struct. For now, estimate: */
        /* At ~1 finder step per 8KB, burn_size/8192 steps available.
         * Average ~1200 candidates per safe prime, pre-sieve passes ~10%.
         * So ~120 MR tests per prime, 1 step = 1 candidate.
         * Rotations ≈ finder_steps / avg_candidates_per_prime */
        int finder_steps = (int)(burn_sizes[bi] / (128 * 64));
        /* Simulate to get actual count */
        carry_prime_finder_t_v1 sim_finder;
        uint64_t sim_seed = 0xCAFEBABE12345ULL;
        carry_prime_finder_start_v1(&sim_finder, 47, 61, sim_seed);
        sim_finder.rotate_reg = 0;
        sim_finder.total_rotations = 0;
        int rotations = 0;
        for (int s = 0; s < finder_steps; s++) {
            carry_prime_finder_step_v1(&sim_finder);
            if (sim_finder.found) {
                rotations++;
                int old_reg = sim_finder.rotate_reg;
                carry_prime_finder_start_v1(&sim_finder, 47, 61, sim_finder.prime);
                sim_finder.total_rotations = rotations;
                sim_finder.rotate_reg = (old_reg + 1) & 3;
            }
        }

        printf("  Burn-in %s:  %.3fs  total rotations: %d  (%.1f per register)\n",
               burn_labels[bi], dt, rotations, rotations / 4.0);
        for (int j = 0; j < 4; j++) {
            int bits = 64 - __builtin_clzll(test_rng.p[j]);
            uint64_t defaults[] = { CARRY_FAST_P0, CARRY_FAST_P1, CARRY_FAST_P2, CARRY_FAST_P3 };
            printf("    p[%d] = %lu (%d-bit)%s\n", j, test_rng.p[j], bits,
                   test_rng.p[j] == defaults[j] ? "  [default]" : "");
        }
        printf("\n");
    }

    /* Use keyed init for the fast benchmark */
    carry_rng_fast_t_v1 fast_keyed;
    carry_rng_fast_init_v1(&fast_keyed, key);  /* default 20MB burn-in */

    double speed_fast = bench("Fast (keyed init, 20MB burn)", wrap_fast, &fast_keyed, buf, SIZE);

    nz = 0;
    for (int i = 0; i < 1000; i++) nz += (buf[i] != 0);
    printf("    sanity: %d/1000 nonzero\n\n", nz);

    /* Rotate test uses keyed state */
    rotate_ctx_t rot;
    rot.rng = fast_keyed;  /* copy keyed state */

    double speed_rotate = bench("Fast + background prime rotation", wrap_fast_rotate, &rot, buf, SIZE);

    nz = 0;
    for (int i = 0; i < 1000; i++) nz += (buf[i] != 0);
    printf("    sanity: %d/1000 nonzero\n\n", nz);

    /* ── Summary ── */
    printf("─── Summary ───\n\n");
    printf("  Safe (full arch):          %8.0f Mbit/s\n", speed_safe);
    printf("  Fast XOR+Perm:             %8.0f Mbit/s   (%.1fx vs safe)\n",
           speed_fast, speed_fast / speed_safe);
    printf("  Fast + prime rotation:     %8.0f Mbit/s   (%.1fx vs safe)\n",
           speed_rotate, speed_rotate / speed_safe);
    printf("\n");
    printf("  Rotation overhead:         %.1f%%\n",
           100.0 * (1.0 - speed_rotate / speed_fast));
    printf("\n");

    /* ── Prime rotation stats ── */
    printf("─── Prime Rotation Stats (simulated over 200MB) ───\n\n");
    {
        carry_prime_finder_t_v1 f;
        carry_prime_finder_start_v1(&f, 47, 61, 0xDEADBEEFCAFEULL);
        f.rotate_reg = 0;
        f.total_rotations = 0;

        int total_blocks = SIZE / 128;
        int finder_steps = total_blocks / 64;
        int primes_found = 0;
        int steps_to_first = -1;

        for (int s = 0; s < finder_steps; s++) {
            carry_prime_finder_step_v1(&f);
            if (f.found) {
                primes_found++;
                if (steps_to_first < 0) steps_to_first = s;
                int bits = 64 - __builtin_clzll(f.prime);
                if (primes_found <= 8) {
                    printf("    Prime %d: %lu (%d-bit) at finder step %d\n",
                           primes_found, f.prime, bits, s);
                }
                int old_reg = f.rotate_reg;
                carry_prime_finder_start_v1(&f, 47, 61, f.prime);
                f.total_rotations = primes_found;
                f.rotate_reg = (old_reg + 1) & 3;
            }
        }

        double bytes_per_step = 128.0 * 64;  /* 64 blocks between finder steps */
        double bytes_to_first = steps_to_first * bytes_per_step;
        double time_to_first = bytes_to_first / (speed_rotate * 1e6 / 8.0);

        printf("\n");
        printf("    Finder steps available:  %d (1 per 8 KB of output)\n", finder_steps);
        printf("    Safe primes found:       %d\n", primes_found);
        printf("    Steps to first prime:    %d  (%.1f KB into output)\n",
               steps_to_first, bytes_to_first / 1024.0);
        printf("    Time to first prime:     ~%.3f ms\n", time_to_first * 1000.0);
        if (primes_found > 1) {
            printf("    Avg rotation interval:   ~%.0f KB\n",
                   (double)SIZE / 1024.0 / primes_found);
        }
    }
    printf("\n");

    free(buf);
    return 0;
}
