/*
 * carry_rng_neon.c — ARM NEON Triple Carry-Bit RNG
 *
 * Dual-register design for Apple M1/M2/M3 (AArch64 NEON).
 * 2 × 2 lanes of uint64x2_t = 4 chains per register.
 * Chain 0 = selector, chains 1-3 = data (3 bits per step per register).
 *
 * NEON has 32 × 128-bit registers (v0-v31).
 * Each holds 2 × uint64_t = 2 orbit states.
 * We use 2 registers per "half" = 4 chains per half.
 *
 * Layout per half (2 NEON registers):
 *   reg_lo: [sel, data0]
 *   reg_hi: [data1, data2]
 *   → 1 selector + 3 data = 3 output bits per step
 *
 * Two halves (A and B): selector picks which half to output.
 * Both halves advance unconditionally. Constant-time. Spectre-immune.
 *
 * Author: Fabian Franz
 * License: MIT
 *
 * Build:
 *   macOS: clang -O3 -o carry_rng_neon carry_rng_neon.c
 *   Linux aarch64: gcc -O3 -o carry_rng_neon carry_rng_neon.c
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#ifdef __aarch64__
#include <arm_neon.h>
#define HAS_NEON 1
#else
#define HAS_NEON 0
#endif

/* 57-bit safe prime, g=2 */
#define P  72057594037931507ULL

/* ── Spread seed across orbit ── */
static inline uint64_t spread(uint64_t seed) {
    uint64_t s = (seed % (P - 2)) + 1;
    for (int i = 0; i < 57; i++) {
        __uint128_t sq = (__uint128_t)s * s;
        s = (uint64_t)(sq % P);
        if (s == 0) s = 1;
    }
    return s;
}

/* ── Branchless scalar carry_bit ── */
static inline int carry_bit(uint64_t *state) {
    uint64_t s = *state << 1;
    int carry = (s >= P);
    *state = s - (uint64_t)carry * P;
    return carry;
}

/* ── Scalar triple carry bit (portable fallback + M1 baseline) ── */

typedef struct {
    uint64_t s[3];  /* 0=selector, 1=data_a, 2=data_b */
    int next_sel;
} triple_rng_t;

static void triple_init(triple_rng_t *rng, uint64_t seed) {
    rng->s[0] = spread(seed);
    rng->s[1] = spread(seed ^ 0xDEADBEEF12345678ULL);
    rng->s[2] = spread(seed ^ 0x9E3779B97F4A7C15ULL);
    rng->next_sel = carry_bit(&rng->s[0]);
}

static inline int triple_bit(triple_rng_t *rng) {
    int sel = rng->next_sel;
    rng->next_sel = carry_bit(&rng->s[0]);
    return carry_bit(&rng->s[1 + sel]);
}

static void triple_generate(triple_rng_t *rng, uint8_t *out, size_t n_bytes) {
    for (size_t i = 0; i < n_bytes; i++) {
        uint8_t byte = 0;
        for (int bit = 0; bit < 8; bit++)
            byte |= (triple_bit(rng) << bit);
        out[i] = byte;
    }
}

/* ── NEON dual-register generator ── */
/*
 * NEON: 128-bit registers, 2 × uint64 per register.
 * Use 4 registers per half = 8 chains per half.
 * Chain 0 = selector, chains 1-7 = data = 7 output bits per step.
 * Two halves (A, B) = 8 registers total (out of 32 available).
 * Matches AVX-512 layout: 1 selector + 7 data per half.
 */

#if HAS_NEON

typedef struct {
    /* Half A: 8 chains in 4 NEON registers */
    uint64x2_t a[4];  /* a[0]=[sel, d0], a[1]=[d1, d2], a[2]=[d3, d4], a[3]=[d5, d6] */
    /* Half B: 8 chains in 4 NEON registers */
    uint64x2_t b[4];  /* same layout */
    int use_b;
} neon_rng_t;

static void neon_init(neon_rng_t *rng, uint64_t seed) {
    for (int r = 0; r < 4; r++) {
        uint64_t sa[2], sb[2];
        for (int l = 0; l < 2; l++) {
            int idx = r * 2 + l;
            sa[l] = spread(seed ^ ((uint64_t)(idx + 1) * 0x9E3779B97F4A7C15ULL));
            sb[l] = spread(seed ^ ((uint64_t)(idx + 9) * 0x517CC1B727220A95ULL));
        }
        rng->a[r] = vld1q_u64(sa);
        rng->b[r] = vld1q_u64(sb);
    }
    rng->use_b = 0;
}

/*
 * Step one half (4 NEON registers = 8 chains).
 * Returns 8 carry bits: bit 0 = selector, bits 1-7 = data.
 */
static inline uint8_t neon_step_half(uint64x2_t regs[4]) {
    uint64x2_t p_vec = vdupq_n_u64(P);
    uint8_t carries = 0;

    for (int r = 0; r < 4; r++) {
        uint64x2_t dbl = vshlq_n_u64(regs[r], 1);
        uint64x2_t cmp = vcgeq_u64(dbl, p_vec);
        regs[r] = vsubq_u64(dbl, vandq_u64(cmp, p_vec));
        carries |= (uint8_t)((vgetq_lane_u64(cmp, 0) & 1) << (r * 2));
        carries |= (uint8_t)((vgetq_lane_u64(cmp, 1) & 1) << (r * 2 + 1));
    }

    return carries;
}

static void neon_generate(neon_rng_t *rng, uint8_t *out, size_t n_bytes) {
    size_t i = 0;
    uint32_t bit_buf = 0;
    int bits_avail = 0;

    while (i < n_bytes) {
        /* Step BOTH halves unconditionally */
        uint8_t carries_a = neon_step_half(rng->a);
        uint8_t carries_b = neon_step_half(rng->b);

        /* Pick output from selected half */
        uint8_t selected = rng->use_b ? carries_b : carries_a;

        /* Bit 0 = selector (consumed), bits 1-7 = data (output) */
        int sel = selected & 1;
        uint8_t data = selected >> 1;  /* 7 data bits */

        bit_buf |= ((uint32_t)data << bits_avail);
        bits_avail += 7;

        rng->use_b = sel;

        while (bits_avail >= 8 && i < n_bytes) {
            out[i++] = (uint8_t)(bit_buf & 0xFF);
            bit_buf >>= 8;
            bits_avail -= 8;
        }
    }
}

#endif /* HAS_NEON */

/* ── Statistical Tests ── */
static void test_all(const uint8_t *data, size_t n_bytes) {
    size_t total = n_bytes * 8;
    size_t ones = 0;
    for (size_t i = 0; i < n_bytes; i++)
        ones += __builtin_popcount(data[i]);
    double bias = ((double)ones / total - 0.5) * 100.0;
    printf("  Bias:    %+.4f%% %s\n", bias,
           (bias > -0.05 && bias < 0.05) ? "PASS" : "");

    size_t runs = 1;
    int prev = data[0] & 1;
    for (size_t i = 0; i < n_bytes; i++)
        for (int bit = (i == 0 ? 1 : 0); bit < 8; bit++) {
            int curr = (data[i] >> bit) & 1;
            if (curr != prev) runs++;
            prev = curr;
        }
    size_t n1 = ones, n0 = total - ones;
    double exp_r = 1.0 + 2.0 * n0 * n1 / (double)total;
    double var = (2.0*n0*n1*(2.0*n0*n1 - total)) / ((double)total*total*(total-1));
    double z = (runs - exp_r) / __builtin_sqrt(var);
    printf("  Runs:    z=%+.3f %s\n", z,
           (z > -1.96 && z < 1.96) ? "PASS" : "FAIL");

    size_t pairs[4] = {0};
    prev = data[0] & 1;
    for (size_t i = 0; i < n_bytes; i++)
        for (int bit = (i == 0 ? 1 : 0); bit < 8; bit++) {
            int curr = (data[i] >> bit) & 1;
            pairs[prev * 2 + curr]++;
            prev = curr;
        }
    double exp_p = (double)(total - 1) / 4.0;
    double chi2 = 0;
    for (int i = 0; i < 4; i++) { double d = pairs[i] - exp_p; chi2 += d*d/exp_p; }
    printf("  Pairs:   chi2=%.3f %s\n", chi2, chi2 < 7.81 ? "PASS" : "FAIL");
}

/* ── Timing helper ── */
static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

/* ── Main ── */
int main(void) {
    printf("╔═══════════════════════════════════════════════╗\n");
    printf("║  DH Triple Carry-Bit RNG                     ║\n");
    printf("║  p = %llu          ║\n", (unsigned long long)P);
    printf("║  57-bit safe prime, g=2                       ║\n");
#if HAS_NEON
    printf("║  Mode: ARM NEON (8 regs, 16 chains, 7 bits/step) ║\n");
#else
    printf("║  Mode: Scalar (portable, pipelined triple)    ║\n");
#endif
    printf("╚═══════════════════════════════════════════════╝\n\n");

    size_t test_size = 10 * 1024 * 1024;  /* 10 MB */
    uint8_t *buf = malloc(test_size);
    double t0, t1;

    /* Scalar triple (always available) */
    triple_rng_t trng;
    triple_init(&trng, 123456789ULL);

    t0 = now_sec();
    triple_generate(&trng, buf, test_size);
    t1 = now_sec();

    double sc_mbps = test_size * 8.0 / (t1 - t0) / 1e6;
    printf("── Scalar triple carry bit ──\n");
    printf("  %.3fs = %.0f Mbit/s = %.1f MB/s\n", t1-t0, sc_mbps, sc_mbps/8);
    test_all(buf, test_size);
    printf("\n");

#if HAS_NEON
    /* NEON dual-register */
    neon_rng_t nrng;
    neon_init(&nrng, 987654321ULL);

    t0 = now_sec();
    neon_generate(&nrng, buf, test_size);
    t1 = now_sec();

    double neon_mbps = test_size * 8.0 / (t1 - t0) / 1e6;
    printf("── NEON full (8 regs, 16 chains, 1 sel + 7 data per half) ──\n");
    printf("  %.3fs = %.0f Mbit/s = %.1f MB/s\n", t1-t0, neon_mbps, neon_mbps/8);
    test_all(buf, test_size);

    printf("\n── Speedup ──\n");
    printf("  NEON / Scalar: %.1fx\n", neon_mbps / sc_mbps);
#else
    printf("── NEON not available (not AArch64) ──\n");
    printf("  Scalar triple is the portable fallback.\n");
    printf("  On M1: compile with clang -O3 for NEON auto-vectorization.\n");
#endif

    printf("\n── Architecture ──\n");
    printf("  Constant-time: no branches in carry computation\n");
    printf("  Spectre-immune: both halves advance unconditionally\n");
    printf("  Memory: %d bytes (8 NEON regs + selector flag)\n",
           (int)(8 * 16 + 4));
    printf("  Security: DH hardness + register hiding\n");

    free(buf);
    return 0;
}
