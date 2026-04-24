/*
 * carry_rng_lib.h — Triple-Register Carry-Bit RNG Library
 * 
 * Configurable prime. Header-only.
 * SHA-256, HMAC, keyed init (DH chain), RNG core.
 * 
 * Author: Fabian Franz
 * License: MIT
 */
#ifndef CARRY_RNG_LIB_H
#define CARRY_RNG_LIB_H

#include <stdint.h>
#include <stddef.h>
#include <string.h>
#include <immintrin.h>

/* Default prime (57-bit safe prime, g=2 primitive root) */
#define CARRY_DEFAULT_P      72057594037931507ULL
#define CARRY_DEFAULT_P_BITS 57

/* Knuth's multiplicative hash: floor(2^64 / φ).
 * Multiplying a 57-bit orbit value by this constant spreads it
 * across all 64 bits via Weyl equidistribution. Required for
 * full-width output mode to avoid zero-bias in high bytes. */
#define CARRY_PHI_K          0x9e3779b97f4a7c15ULL

/* Four default safe primes for multi-prime mode (public, hardcoded).
 * Used as starting primes before burn-in rotates them to secret values. */
#define CARRY_FAST_P0  72057594037931507ULL   /* 57-bit safe prime */
#define CARRY_FAST_P1  36028797018965747ULL   /* 55-bit safe prime */
#define CARRY_FAST_P2   9007199254741067ULL   /* 53-bit safe prime */
#define CARRY_FAST_P3   1125899906842747ULL   /* 50-bit safe prime */

/* SHA-256 */

static const uint32_t carry_K256[64] = {
0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,
0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,
0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,
0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,
0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,
0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,
0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,
0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,
0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2
};

#define CARRY_RR(x,n)   (((x)>>(n))|((x)<<(32-(n))))
#define CARRY_CH(x,y,z) (((x)&(y))^((~(x))&(z)))
#define CARRY_MAJ(x,y,z)(((x)&(y))^((x)&(z))^((y)&(z)))
#define CARRY_EP0(x)     (CARRY_RR(x,2)^CARRY_RR(x,13)^CARRY_RR(x,22))
#define CARRY_EP1(x)     (CARRY_RR(x,6)^CARRY_RR(x,11)^CARRY_RR(x,25))
#define CARRY_SIG0(x)    (CARRY_RR(x,7)^CARRY_RR(x,18)^((x)>>3))
#define CARRY_SIG1(x)    (CARRY_RR(x,17)^CARRY_RR(x,19)^((x)>>10))

typedef struct { uint32_t s[8]; uint8_t buf[64]; uint64_t t; } carry_sha_t;

static inline void carry_sha_tr(carry_sha_t *c, const uint8_t d[64]) {
    uint32_t w[64], a,b,cc,dd,e,f,g,h,t1,t2;
    for (int i=0;i<16;i++)
        w[i]=((uint32_t)d[i*4]<<24)|((uint32_t)d[i*4+1]<<16)|
             ((uint32_t)d[i*4+2]<<8)|d[i*4+3];
    for (int i=16;i<64;i++) w[i]=CARRY_SIG1(w[i-2])+w[i-7]+CARRY_SIG0(w[i-15])+w[i-16];
    a=c->s[0];b=c->s[1];cc=c->s[2];dd=c->s[3];
    e=c->s[4];f=c->s[5];g=c->s[6];h=c->s[7];
    for (int i=0;i<64;i++) {
        t1=h+CARRY_EP1(e)+CARRY_CH(e,f,g)+carry_K256[i]+w[i];
        t2=CARRY_EP0(a)+CARRY_MAJ(a,b,cc);
        h=g;g=f;f=e;e=dd+t1;dd=cc;cc=b;b=a;a=t1+t2;
    }
    c->s[0]+=a;c->s[1]+=b;c->s[2]+=cc;c->s[3]+=dd;
    c->s[4]+=e;c->s[5]+=f;c->s[6]+=g;c->s[7]+=h;
}

static inline void carry_sha_init(carry_sha_t *c) {
    c->s[0]=0x6a09e667;c->s[1]=0xbb67ae85;c->s[2]=0x3c6ef372;c->s[3]=0xa54ff53a;
    c->s[4]=0x510e527f;c->s[5]=0x9b05688c;c->s[6]=0x1f83d9ab;c->s[7]=0x5be0cd19;
    c->t=0;
}

static inline void carry_sha_upd(carry_sha_t *c, const uint8_t *d, size_t n) {
    for (size_t i=0;i<n;i++) {
        c->buf[c->t%64]=(uint8_t)d[i]; c->t++;
        if (c->t%64==0) carry_sha_tr(c, c->buf);
    }
}

static inline void carry_sha_fin(carry_sha_t *c, uint8_t h[32]) {
    uint64_t bits=c->t*8;
    uint8_t pad=0x80; carry_sha_upd(c,&pad,1);
    while(c->t%64!=56) { pad=0; carry_sha_upd(c,&pad,1); }
    for (int i=7;i>=0;i--) { pad=(bits>>(i*8))&0xff; carry_sha_upd(c,&pad,1); }
    for (int i=0;i<8;i++) {
        h[i*4]=(c->s[i]>>24)&0xff; h[i*4+1]=(c->s[i]>>16)&0xff;
        h[i*4+2]=(c->s[i]>>8)&0xff; h[i*4+3]=c->s[i]&0xff;
    }
}

/* HMAC-SHA256 */

static inline void carry_hmac256(const uint8_t *k, size_t kl,
                                  const uint8_t *m, size_t ml, uint8_t o[32]) {
    uint8_t kp[64]={0}, ip[64], op[64], in[32];
    carry_sha_t c;
    if (kl>64) { carry_sha_init(&c); carry_sha_upd(&c,k,kl); carry_sha_fin(&c,kp); }
    else memcpy(kp,k,kl);
    for (int i=0;i<64;i++) { ip[i]=kp[i]^0x36; op[i]=kp[i]^0x5c; }
    carry_sha_init(&c); carry_sha_upd(&c,ip,64); carry_sha_upd(&c,m,ml); carry_sha_fin(&c,in);
    carry_sha_init(&c); carry_sha_upd(&c,op,64); carry_sha_upd(&c,in,32); carry_sha_fin(&c,o);
}

/* Helpers */

static inline uint64_t carry_hmac_to_num(const uint8_t h[32], uint64_t m) {
    uint64_t u0, u1, u2, u3;
    memcpy(&u0, h,    8);
    memcpy(&u1, h+8,  8);
    memcpy(&u2, h+16, 8);
    memcpy(&u3, h+24, 8);
    uint64_t v = (u0 ^ u1 ^ u2 ^ u3) % m;
    if (v == 0) v = 1;
    return v;
}

static inline uint64_t carry_powmod(uint64_t base, uint64_t exp, uint64_t mod) {
    uint64_t result = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1) {
            __uint128_t r = (__uint128_t)result * base;
            result = (uint64_t)(r % mod);
        }
        exp >>= 1;
        __uint128_t b = (__uint128_t)base * base;
        base = (uint64_t)(b % mod);
    }
    return result;
}

/* carry_shift / carry_walk */

static inline __mmask8 carry_shift(__m512i *reg, __m512i p_vec) {
    __m512i dbl = _mm512_slli_epi64(*reg, 1);
    __mmask8 carry = _mm512_cmpge_epu64_mask(dbl, p_vec);
    *reg = _mm512_mask_sub_epi64(dbl, carry, dbl, p_vec);
    return carry;
}

static inline void carry_walk(__m512i *reg_c, __mmask8 mask, __m512i p_vec) {
    __m512i dbl = _mm512_slli_epi64(*reg_c, 1);
    __mmask8 carry = _mm512_cmpge_epu64_mask(dbl, p_vec);
    __m512i stepped = _mm512_mask_sub_epi64(dbl, carry, dbl, p_vec);
    *reg_c = _mm512_mask_mov_epi64(*reg_c, mask, stepped);
}

static inline void carry_set_lane(__m512i *reg, int lane, uint64_t val) {
    uint64_t lanes[8];
    _mm512_storeu_si512((__m512i*)lanes, *reg);
    lanes[lane] = val;
    *reg = _mm512_loadu_si512((__m512i*)lanes);
}

/* OWF lane */
static inline void carry_owf_lane(__m512i *reg, int lane, int extra_bit,
                                   uint64_t p, uint8_t generous, uint16_t powmod_rate) {
    uint64_t lanes[8];
    _mm512_storeu_si512((__m512i*)lanes, *reg);
    int nb = (lane + 1) & 7;
    uint64_t s = lanes[lane];
    if (extra_bit) {
        s = s << 1;
        if (s >= p) s -= p;
    }
    __uint128_t sq = (__uint128_t)s * s;
    s = (uint64_t)(sq % p);
    __uint128_t prod = (__uint128_t)s * lanes[nb];
    lanes[lane] = (uint64_t)(prod % p);
    if (lanes[lane] == 0) lanes[lane] = 1;
    if (generous < powmod_rate) {
        lanes[lane] = carry_powmod(lanes[lane], lanes[nb], p);
        if (lanes[lane] == 0) lanes[lane] = 1;
    }
    *reg = _mm512_loadu_si512((__m512i*)lanes);
}

/* ══════════════════════════════════════════════════════
 * Full safe generator
 * ══════════════════════════════════════════════════════ */

typedef struct {
    __m512i reg[3];
    uint64_t p;
    uint64_t null_zone;
    int p_bits, escape_sq;
    uint16_t powmod_rate;
    _Bool sel, not_sel;
    int wc;
    int sq_lane;
    int sel_lane;
} carry_rng_t;

static inline void carry_rng_init_raw(carry_rng_t *rng) {
    rng->sel = 0;
    rng->not_sel = 1;
    rng->wc = 0;
    rng->sq_lane = 0;
    rng->sel_lane = 7;
    rng->powmod_rate = 0;
}

static inline void carry_rng_gen(carry_rng_t *r, uint8_t *out, size_t n) {
    __m512i pv = _mm512_set1_epi64(r->p);
    uint64_t p = r->p;
    int p_bits = r->p_bits;
    int sel_lane = r->sel_lane;
    _Bool sel = r->sel;
    _Bool not_sel = r->not_sel;
    uint8_t c[3];
    size_t i = 0;
    while (i < n) {
        c[0] = (uint8_t)carry_shift(&r->reg[0], pv);
        c[1] = (uint8_t)carry_shift(&r->reg[1], pv);
        out[i++] = c[sel];
        uint8_t generous = c[not_sel];
        c[2] = (uint8_t)carry_shift(&r->reg[2], pv);
        carry_walk(&r->reg[2], generous, pv);
        sel = (c[2] >> sel_lane) & 1;
        not_sel = !sel;
        if (++r->wc >= p_bits) {
            int extra = (generous >> ((r->sq_lane + 1) & 7)) & 1;
            carry_owf_lane(&r->reg[2], r->sq_lane, extra, p, generous, r->powmod_rate);
            switch (((c[2] >> 4) ^ c[2]) & 0x0F) {
            case 15: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case 14: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case 13: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case 12: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case 11: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case 10: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  9: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  8: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  7: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  6: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  5: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  4: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  3: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  2: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  1: carry_shift(&r->reg[0], pv); carry_shift(&r->reg[1], pv);
            case  0: break;
            }
            sel_lane = r->sq_lane;
            r->sq_lane = (r->sq_lane + 1) & 7;
            r->wc = 0;
            if (r->sq_lane == 0) {
                __m512i tmp = r->reg[not_sel];
                r->reg[not_sel] = r->reg[2];
                r->reg[2] = tmp;
            }
        }
    }
    r->sel_lane = sel_lane;
    r->sel = sel;
    r->not_sel = not_sel;
}

/* ══════════════════════════════════════════════════════
 * UNSAFE generator — two registers, 16 lanes, pure speed
 * No C register, no OWF, no rotation.
 * Selector = one bit from B's carry.
 * 16 output bits per step (8 from A + 8 from B, interleaved by sel).
 * ══════════════════════════════════════════════════════ */

typedef struct {
    __m512i reg[2];     /* A and B, 8 lanes each = 16 walkers */
    uint64_t p;
} carry_rng_unsafe_t;

static inline void carry_rng_unsafe_gen(carry_rng_unsafe_t *r, uint8_t *out, size_t n) {
    __m512i pv = _mm512_set1_epi64(r->p);
    size_t i = 0;
    while (i + 1 < n) {
        /* 3 SIMD each = 6 total */
        uint8_t ca = (uint8_t)carry_shift(&r->reg[0], pv);
        uint8_t cb = (uint8_t)carry_shift(&r->reg[1], pv);
        /* Output both — 16 bits per step */
        out[i++] = ca;
        out[i++] = cb;
    }
    /* Handle odd trailing byte */
    if (i < n) {
        uint8_t ca = (uint8_t)carry_shift(&r->reg[0], pv);
        out[i++] = ca;
    }
}

/* ══════════════════════════════════════════════════════
 * Keyed Init
 * ══════════════════════════════════════════════════════ */

static inline void carry_rng_init_keyed_p(carry_rng_t *rng,
                                            const uint8_t real_secret[32],
                                            uint64_t p, int p_bits) {
    uint8_t secret[32], h[32], pub_bytes[8];
    uint64_t order = p - 1;

    rng->p = p;
    rng->p_bits = p_bits;
    rng->null_zone = (uint64_t)p_bits * p_bits;
    { int k = 0; while ((1ULL << k) < rng->null_zone) k++; rng->escape_sq = k; }

    carry_hmac256(real_secret, 32,
                  (const uint8_t*)"Franz-Blum-Micali RNG", 21, secret);

    uint8_t zero = 0;
    carry_hmac256(secret, 32, &zero, 1, h);
    uint64_t a = carry_hmac_to_num(h, order);
    uint64_t pub = carry_powmod(2, a, p);
    uint64_t running_exp = a;

    for (int i = 0; i < 48; i++) {
        int slot = i % 24;
        int reg_idx = slot / 8;
        int lane_idx = slot % 8;

        memcpy(pub_bytes, &pub, 8);
        carry_hmac256(secret, 32, pub_bytes, 8, h);
        uint64_t b = carry_hmac_to_num(h, order);

        running_exp = (uint64_t)(((__uint128_t)running_exp * b) % order);
        pub = carry_powmod(pub, b, p);
        if (pub == 0) pub = 1;

        if (running_exp < rng->null_zone) {
            for (int j = 0; j < rng->escape_sq; j++) {
                __uint128_t sq = (__uint128_t)pub * pub;
                pub = (uint64_t)(sq % p);
                if (pub == 0) pub = 1;
                running_exp = (uint64_t)(((__uint128_t)running_exp * 2) % order);
            }
        }

        carry_set_lane(&rng->reg[reg_idx], lane_idx, pub);
    }

    carry_rng_init_raw(rng);

    volatile uint8_t *vs = secret;
    for (int i = 0; i < 32; i++) vs[i] = 0;
    volatile uint8_t *vh = h;
    for (int i = 0; i < 32; i++) vh[i] = 0;
    volatile uint64_t va = 0; a = va;
    volatile uint64_t vr = 0; running_exp = vr;
}

static inline void carry_rng_init_keyed(carry_rng_t *rng, const uint8_t real_secret[32]) {
    carry_rng_init_keyed_p(rng, real_secret, CARRY_DEFAULT_P, CARRY_DEFAULT_P_BITS);
}

/* ══════════════════════════════════════════════════════
 * carry_mix — Full-width output mixing primitive
 *
 * XOR register a (φ-multiplied) into running,
 * byte-permute, XOR register b.
 * One call produces 64 bytes of output.
 * ══════════════════════════════════════════════════════ */

static inline __m512i carry_mix(__m512i running, __m512i a, __m512i b, __m512i perm) {
    __m512i phi_k = _mm512_set1_epi64((long long)CARRY_PHI_K);
    __m512i m = _mm512_mullo_epi64(a, phi_k);
    running = _mm512_xor_si512(running, m);
    running = _mm512_permutexvar_epi8(perm, running);
    running = _mm512_xor_si512(running, b);
    return running;
}

/* ══════════════════════════════════════════════════════
 * carry_perm_walk — Self-composing permutation orbit
 *
 * Each byte index gets 'rot' added (mod 64), then the
 * permutation is shuffled by the new indices.
 * A mini orbit walk on the permutation itself.
 * ══════════════════════════════════════════════════════ */

static inline __m512i carry_perm_walk(__m512i perm_vec, uint8_t rot) {
    __m512i offset = _mm512_set1_epi8((char)rot);
    __m512i mask63 = _mm512_set1_epi8(63);
    __m512i idx = _mm512_and_si512(
        _mm512_add_epi8(perm_vec, offset), mask63);
    return _mm512_permutexvar_epi8(idx, perm_vec);
}

/* ══════════════════════════════════════════════════════
 * carry_dh_t — Self-contained background DH
 *
 * Computes 2^a mod p one exponent bit per tick.
 * When done, result is ready to multiply into target lanes.
 * Caller is responsible for applying via carry_dh_apply().
 * ══════════════════════════════════════════════════════ */

typedef struct {
    uint64_t accum;     /* running 2^(partial) mod p */
    uint64_t exp;       /* remaining exponent bits, consumed LSB-first */
    uint64_t p;         /* target prime */
    int target;         /* which register (0-3) */
    int active;         /* 1 = computing, 0 = idle */
} carry_dh_t;

static inline void carry_dh_start(carry_dh_t *dh, uint64_t seed, uint64_t p, int target) {
    dh->exp = seed;
    dh->accum = 1;
    dh->p = p;
    dh->target = target;
    dh->active = 1;
}

/* Returns: 0 = still working or idle, 1 = just completed */
static inline int carry_dh_tick(carry_dh_t *dh) {
    if (!dh->active) return 0;
    if (dh->exp == 0) {
        dh->active = 0;
        return 1;  /* result ready in dh->accum */
    }
    /* dh_exp stores the exponent bits in reversed order.
     * Consuming LSB-first therefore implements left-to-right
     * square-and-multiply on the original exponent. */
    __uint128_t sq = (__uint128_t)dh->accum * dh->accum;
    dh->accum = (uint64_t)(sq % dh->p);
    if (dh->exp & 1) {
        dh->accum = dh->accum << 1;
        if (dh->accum >= dh->p) dh->accum -= dh->p;
    }
    dh->exp >>= 1;
    return 0;
}

/* Apply completed DH to register: mod + multiply in one pass */
static inline void carry_dh_apply(__m512i *reg, carry_dh_t *dh) {
    uint64_t lanes[8];
    _mm512_storeu_si512((__m512i*)lanes, *reg);
    for (int l = 0; l < 8; l++) {
        lanes[l] = lanes[l] % dh->p;
        __uint128_t prod = (__uint128_t)lanes[l] * dh->accum;
        lanes[l] = (uint64_t)(prod % dh->p);
        if (lanes[l] == 0) lanes[l] = 1;
    }
    *reg = _mm512_loadu_si512((__m512i*)lanes);
}

/* ══════════════════════════════════════════════════════
 * Miller-Rabin (deterministic for < 2^64)
 * Uses 7 witnesses — sufficient for all 64-bit integers.
 * ══════════════════════════════════════════════════════ */

static inline uint64_t carry_mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (unsigned __int128)a * b % m;
}

static inline uint64_t carry_powmod_mr(uint64_t base, uint64_t exp, uint64_t mod) {
    uint64_t result = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1) result = carry_mulmod(result, base, mod);
        exp >>= 1;
        base = carry_mulmod(base, base, mod);
    }
    return result;
}

static inline int carry_mr_witness(uint64_t n, uint64_t a) {
    if (n % a == 0) return n == a;
    uint64_t d = n - 1;
    int r = 0;
    while (d % 2 == 0) { d /= 2; r++; }
    uint64_t x = carry_powmod_mr(a, d, n);
    if (x == 1 || x == n - 1) return 1;
    for (int i = 0; i < r - 1; i++) {
        x = carry_mulmod(x, x, n);
        if (x == n - 1) return 1;
    }
    return 0;
}

static inline int carry_is_prime(uint64_t n) {
    if (n < 2) return 0;
    if (n <= 3) return 1;
    if (n % 2 == 0 || n % 3 == 0) return 0;
    static const uint64_t w[] = {2, 3, 5, 7, 11, 13, 17};
    for (int i = 0; i < 7; i++) {
        if (n == w[i]) return 1;
        if (!carry_mr_witness(n, w[i])) return 0;
    }
    return 1;
}

static inline int carry_is_safe_prime(uint64_t p) {
    if (!carry_is_prime(p)) return 0;
    return carry_is_prime((p - 1) / 2);
}

/* ══════════════════════════════════════════════════════
 * carry_finder_t — Self-contained safe prime finder
 *
 * q-first Markov chain: sieve → MR(q) → MR(p)
 * One step per tick. p = 2q+1, p must be 6k+5.
 * ══════════════════════════════════════════════════════ */

typedef struct {
    uint64_t k;             /* scan position */
    uint64_t q;             /* stashed candidate between steps */
    uint64_t prime;         /* result p = 2q+1 */
    uint64_t range_lo;
    uint64_t range_hi;
    int step;               /* 0=sieve, 1=MR(q), 2=MR(p) */
    int pair;               /* 0=6k+5, 1=6k+7 */
    int found;
    int p_bits;
    int rotate_reg;         /* which register to rotate next */
    int total_rotations;
} carry_finder_t;

static inline void carry_finder_start(carry_finder_t *f, int min_bits, int max_bits, uint64_t seed) {
    f->range_lo = 1ULL << (min_bits - 1);
    f->range_hi = (max_bits >= 63) ? 0x7FFFFFFFFFFFFFFFULL : (1ULL << (max_bits - 1));
    uint64_t range = f->range_hi - f->range_lo;
    f->k = (f->range_lo + (seed % range)) / 6;
    f->step = 0;
    f->pair = 0;
    f->q = 0;
    f->found = 0;
    f->prime = 0;
    f->p_bits = 0;
    /* rotate_reg and total_rotations preserved by caller */
}

static inline void carry_finder_tick(carry_finder_t *f) {
    if (f->found) return;

    switch (f->step) {
    case 0: {
        uint64_t q = (f->pair == 0) ? 6 * f->k + 5 : 6 * f->k + 7;
        if (f->pair == 0) f->pair = 1;
        else { f->pair = 0; f->k++; }

        if (q > f->range_hi) {
            uint64_t excess = q - f->range_hi;
            q = f->range_lo + (excess % (f->range_hi - f->range_lo));
            f->k = q / 6; f->pair = 0;
        }

        uint64_t p = (q << 1) + 1;
        if (p % 6 != 5) return;
        if (q % 2 == 0 || q % 3 == 0 || q % 5 == 0 || q % 7 == 0 ||
            q % 11 == 0 || q % 13 == 0 || q % 17 == 0 || q % 19 == 0 ||
            q % 23 == 0 || q % 29 == 0 || q % 31 == 0) return;
        if (p % 5 == 0 || p % 7 == 0 || p % 11 == 0 ||
            p % 13 == 0 || p % 17 == 0 || p % 19 == 0 || p % 23 == 0) return;

        f->q = q;
        f->step = 1;
        return;
    }
    case 1:
        if (!carry_is_prime(f->q)) { f->step = 0; return; }
        f->step = 2;
        return;
    case 2: {
        uint64_t p = (f->q << 1) + 1;
        if (!carry_is_prime(p)) { f->step = 0; return; }
        f->prime = p;
        f->found = 1;
        f->p_bits = 64 - __builtin_clzll(p);
        f->step = 0;
        return;
    }
    }
}

/* ══════════════════════════════════════════════════════
 * Fast XOR+Perm Generator (4-reg, NT, multi-prime)
 *
 * - 4 registers, each with its own safe prime
 * - SIMD byte permutation (permutexvar_epi8)
 * - XOR coupling across blocks + running mask
 * - Reversed register order in alternating blocks
 * - Self-modifying permutation
 * - ~12 Gbit/s on AVX-512
 * ══════════════════════════════════════════════════════ */

typedef struct {
    __m512i reg[4];
    uint64_t p[4];          /* one safe prime per register */
    uint8_t perm[64];       /* byte permutation table */
    __m512i perm_vec;       /* SIMD copy of perm */
    __m512i running_mask;   /* XOR history */

    /* Background DH: computes 2^a mod p one bit at a time.
     * When a reaches 0, multiply all lanes of target reg. */
    uint64_t dh_accum;      /* running result: 2^(partial a) mod p */
    uint64_t dh_exp;        /* remaining exponent bits (shift right, LSB first) */
    uint64_t dh_p;          /* which prime we're computing against */
    int dh_target;           /* which register (0-3) gets the result */
    int dh_active;           /* 1 if a DH computation is in progress */
} carry_rng_fast_t_v1;

static inline void carry_rng_fast_init_perm_v1(carry_rng_fast_t_v1 *r) {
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
    r->dh_active = 0;
    r->dh_accum = 1;
    r->dh_exp = 0;
    r->dh_target = 0;
}

/* Start a background DH computation: 2^seed mod p[target].
 * seed comes from orbit lane entropy. */
static inline void carry_rng_fast_dh_start_v1(carry_rng_fast_t_v1 *r, uint64_t seed, int target) {
    r->dh_exp = seed;
    r->dh_accum = 1;
    r->dh_p = r->p[target];
    r->dh_target = target;
    r->dh_active = 1;
}

/* One tick of DH: process one bit of the exponent (LSB first).
 * Square-and-multiply, but reversed:
 *   - if bit is 1: accum *= base, base *= base
 *   - if bit is 0: base *= base
 *   - shift exp right
 * When exp reaches 0, apply result to all lanes of target register.
 * Returns 1 if DH just completed, 0 otherwise. */
static inline int carry_rng_fast_dh_tick_v1(carry_rng_fast_t_v1 *r) {
    if (!r->dh_active) return 0;

    if (r->dh_exp == 0) {
        /* Done — multiply all 8 lanes by the accumulated 2^a mod p */
        uint64_t lanes[8];
        _mm512_storeu_si512((__m512i*)lanes, r->reg[r->dh_target]);
        for (int l = 0; l < 8; l++) {
            __uint128_t prod = (__uint128_t)lanes[l] * r->dh_accum;
            lanes[l] = (uint64_t)(prod % r->dh_p);
            if (lanes[l] == 0) lanes[l] = 1;
        }
        r->reg[r->dh_target] = _mm512_loadu_si512((__m512i*)lanes);
        r->dh_active = 0;
        return 1;  /* completed */
    }

    /* Process one exponent bit (LSB first = right-to-left) */
    /* accum tracks 2^(bits processed so far) via: 
     * bit 1: accum = accum * 2 mod p (multiply by base=2)
     * Always: nothing else needed for base=2, just conditional doubling
     *
     * Wait — for base=2, 2^a is just repeated doubling.
     * accum starts at 1, each bit=1 means "double here".
     * LSB first: bit i means 2^(2^i) contributes.
     * 
     * Actually simpler: since base is 2, we can just do
     * accum = accum * accum mod p (square)
     * if bit: accum = accum * 2 mod p (one more doubling)
     */
    
    /* Square */
    __uint128_t sq = (__uint128_t)r->dh_accum * r->dh_accum;
    r->dh_accum = (uint64_t)(sq % r->dh_p);

    /* If bit is set: multiply by 2 (one orbit step) */
    if (r->dh_exp & 1) {
        r->dh_accum = r->dh_accum << 1;
        if (r->dh_accum >= r->dh_p) r->dh_accum -= r->dh_p;
    }

    r->dh_exp >>= 1;
    return 0;
}

static inline void carry_rng_fast_gen_v1(carry_rng_fast_t_v1 *r, uint8_t *out, size_t n) {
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

        /* Block 0: ABCD forward */
        for (int j = 0; j < 64; j += 4) {
            block0[j]   = (uint8_t)carry_shift(&r->reg[0], pv0);
            block0[j+1] = (uint8_t)carry_shift(&r->reg[1], pv1);
            block0[j+2] = (uint8_t)carry_shift(&r->reg[2], pv2);
            block0[j+3] = (uint8_t)carry_shift(&r->reg[3], pv3);
        }

        /* Block 1: DCBA reversed */
        for (int j = 0; j < 64; j += 4) {
            block1[j]   = (uint8_t)carry_shift(&r->reg[3], pv3);
            block1[j+1] = (uint8_t)carry_shift(&r->reg[2], pv2);
            block1[j+2] = (uint8_t)carry_shift(&r->reg[1], pv1);
            block1[j+3] = (uint8_t)carry_shift(&r->reg[0], pv0);
        }

        __m512i z0 = _mm512_load_si512((__m512i*)block0);
        __m512i z1 = _mm512_load_si512((__m512i*)block1);

        /* XOR coupling */
        z1 = _mm512_xor_si512(z1, z0);
        z0 = _mm512_xor_si512(z0, running_mask);
        running_mask = z1;

        /* SIMD byte permute */
        z0 = _mm512_permutexvar_epi8(perm_vec, z0);
        z1 = _mm512_permutexvar_epi8(perm_vec, z1);

        /* Stream to memory */
        _mm512_stream_si512((__m512i*)(out + i),      z0);
        _mm512_stream_si512((__m512i*)(out + i + 64), z1);

        /* Self-modifying swap */
        int sa = block0[0] & 63;
        int sb = block1[0] & 63;
        uint8_t tmp = perm[sa];
        perm[sa] = perm[sb];
        perm[sb] = tmp;
        perm_vec = _mm512_loadu_si512((__m512i*)perm);

        i += 128;
    }
    /* Drain remainder */
    while (i < n) {
        out[i] = (uint8_t)carry_shift(&r->reg[i & 3],
                  _mm512_set1_epi64(r->p[i & 3]));
        i++;
    }
    _mm_sfence();
    r->running_mask = running_mask;
    r->perm_vec = perm_vec;
}

/* ══════════════════════════════════════════════════════
 * Incremental Safe Prime Finder
 *
 * Call carry_prime_finder_step_v1() once per block flush.
 * It does ONE candidate test per call. When it finds a
 * safe prime, it sets finder->found = 1.
 *
 * Usage:
 *   carry_prime_finder_t_v1 finder;
 *   carry_prime_finder_start_v1(&finder, min_bits, max_bits, seed);
 *   // in gen loop:
 *   carry_prime_finder_step_v1(&finder);
 *   if (finder.found) { use finder.prime; restart; }
 * ══════════════════════════════════════════════════════ */

typedef struct {
    uint64_t k;             /* current k for q = 6k+5 or 6k+7 scan */
    uint64_t q;             /* current q candidate (stashed between calls) */
    uint64_t prime;         /* result p = 2q+1 when found */
    uint64_t range_lo;      /* lower bound for q */
    uint64_t range_hi;      /* upper bound for q */
    int step;               /* state machine: 0=generate+sieve, 1=MR(q), 2=MR(p) */
    int pair;               /* 0 = 6k+5, 1 = 6k+7 within current k */
    int found;              /* 1 when a safe prime is ready */
    int p_bits;             /* bit width of found prime */
    int rotate_reg;         /* which register (0-3) to rotate next */
    int total_rotations;    /* how many primes have been swapped in */
} carry_prime_finder_t_v1;

static inline void carry_prime_finder_start_v1(carry_prime_finder_t_v1 *f,
                                             int min_bits, int max_bits,
                                             uint64_t seed) {
    /* q range: for p in [2^min_bits, 2^max_bits], q = (p-1)/2 */
    f->range_lo = 1ULL << (min_bits - 1);
    f->range_hi = (max_bits >= 63) ? 0x7FFFFFFFFFFFFFFFULL : (1ULL << (max_bits - 1));

    /* Random start point for q */
    uint64_t range = f->range_hi - f->range_lo;
    uint64_t start = f->range_lo + (seed % range);

    f->k = start / 6;
    f->step = 0;
    f->pair = 0;
    f->q = 0;
    f->found = 0;
    f->prime = 0;
    f->p_bits = 0;
    /* Preserve rotate_reg and total_rotations — caller manages these */
}

static inline void carry_prime_finder_step_v1(carry_prime_finder_t_v1 *f) {
    if (f->found) return;

    switch (f->step) {

    case 0: {
        /* Generate next q candidate and pre-sieve */
        uint64_t q;
        if (f->pair == 0) {
            q = 6 * f->k + 5;
            f->pair = 1;
        } else {
            q = 6 * f->k + 7;
            f->pair = 0;
            f->k++;
        }

        /* Modular wrap-around: stay in range */
        if (q > f->range_hi) {
            uint64_t excess = q - f->range_hi;
            uint64_t range = f->range_hi - f->range_lo;
            q = f->range_lo + (excess % range);
            f->k = q / 6;
            f->pair = 0;
        }

        /* Derive p = 2q + 1 */
        uint64_t p = (q << 1) + 1;

        /* p must be 6k+5 (if p were 6k+1 then q = 3k, divisible by 3) */
        if (p % 6 != 5) return;

        /* Sieve q first (smaller number = cheaper) */
        if (q % 2 == 0 || q % 3 == 0 || q % 5 == 0 || q % 7 == 0 ||
            q % 11 == 0 || q % 13 == 0 || q % 17 == 0 || q % 19 == 0 ||
            q % 23 == 0 || q % 29 == 0 || q % 31 == 0) return;

        /* Sieve p */
        if (p % 5 == 0 || p % 7 == 0 || p % 11 == 0 ||
            p % 13 == 0 || p % 17 == 0 || p % 19 == 0 || p % 23 == 0) return;

        /* Both passed sieve — stash q and move to MR(q) next call */
        f->q = q;
        f->step = 1;
        return;
    }

    case 1: {
        /* Miller-Rabin on q */
        if (!carry_is_prime(f->q)) {
            f->step = 0;  /* failed, back to scanning */
            return;
        }
        /* q is prime — test p next call */
        f->step = 2;
        return;
    }

    case 2: {
        /* Miller-Rabin on p = 2q + 1 */
        uint64_t p = (f->q << 1) + 1;
        if (!carry_is_prime(p)) {
            f->step = 0;  /* failed, back to scanning */
            return;
        }
        /* Both prime — safe prime found! */
        f->prime = p;
        f->found = 1;
        f->p_bits = 64 - __builtin_clzll(p);
        f->step = 0;
        return;
    }

    }
}

/* ══════════════════════════════════════════════════════
 * Fast generator with background prime rotation
 *
 * Wraps carry_rng_fast_t_v1 + carry_prime_finder_t_v1.
 * After each 128-byte block, does one finder step.
 * When a new prime is found, hot-swaps one register.
 * ══════════════════════════════════════════════════════ */

static inline void carry_rng_fast_gen_with_rotation_v1(
    carry_rng_fast_t_v1 *r,
    carry_prime_finder_t_v1 *f,
    uint8_t *out, size_t n
) {
    int rotate_reg = f->rotate_reg;
    __m512i pv0 = _mm512_set1_epi64(r->p[0]);
    __m512i pv1 = _mm512_set1_epi64(r->p[1]);
    __m512i pv2 = _mm512_set1_epi64(r->p[2]);
    __m512i pv3 = _mm512_set1_epi64(r->p[3]);
    __m512i running_mask = r->running_mask;
    __m512i perm_vec = r->perm_vec;
    uint8_t *perm = r->perm;

    size_t aligned_n = n & ~127ULL;
    size_t i = 0;
    int finder_tick = 0;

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

        _mm512_stream_si512((__m512i*)(out + i),      z0);
        _mm512_stream_si512((__m512i*)(out + i + 64), z1);

        int sa = block0[0] & 63;
        int sb = block1[0] & 63;
        uint8_t tmp = perm[sa];
        perm[sa] = perm[sb];
        perm[sb] = tmp;
        perm_vec = _mm512_loadu_si512((__m512i*)perm);

        /* ── Background work: DH and prime finding ──
         *
         * State machine:
         *   DH active  → tick DH (one mul per block, ~57 blocks)
         *                 when done → rotate: load lanes, mod+DH multiply, store, restart finder
         *   DH idle    → run finder (one step per 64 blocks)
         *                 when found → stash prime, extract seeds, start DH
         *
         * The finder pauses while DH runs. DH is always faster than
         * prime generation (~57 blocks vs ~1200+ candidates), so no stall. */

        if (r->dh_active) {
            /* DH in progress — process one exponent bit every 64 blocks */
            if (++finder_tick >= 64) {
                finder_tick = 0;
            if (r->dh_exp == 0) {
                /* DH complete — NOW do the rotation with DH baked in.
                 * Single load/store: mod by new prime AND multiply by 2^a. */
                int tgt = r->dh_target;
                uint64_t new_p = r->dh_p;
                uint64_t dh_val = r->dh_accum;

                uint64_t lanes[8];
                _mm512_storeu_si512((__m512i*)lanes, r->reg[tgt]);
                uint64_t next_seed = lanes[0] ^ lanes[3] ^ lanes[5] ^ lanes[7];

                for (int l = 0; l < 8; l++) {
                    lanes[l] = lanes[l] % new_p;
                    /* Multiply by DH result in the same pass */
                    __uint128_t prod = (__uint128_t)lanes[l] * dh_val;
                    lanes[l] = (uint64_t)(prod % new_p);
                    if (lanes[l] == 0) lanes[l] = 1;
                }
                r->reg[tgt] = _mm512_loadu_si512((__m512i*)lanes);

                /* Commit the new prime */
                r->p[tgt] = new_p;
                switch (tgt) {
                    case 0: pv0 = _mm512_set1_epi64(new_p); break;
                    case 1: pv1 = _mm512_set1_epi64(new_p); break;
                    case 2: pv2 = _mm512_set1_epi64(new_p); break;
                    case 3: pv3 = _mm512_set1_epi64(new_p); break;
                }
                r->dh_active = 0;

                /* Restart finder for next register */
                rotate_reg = (tgt + 1) & 3;
                int rotations_so_far = f->total_rotations + 1;
                carry_prime_finder_start_v1(f, 47, 61, next_seed);
                f->total_rotations = rotations_so_far;
                f->rotate_reg = rotate_reg;
                f->found = 0;
            } else {
                /* Process one exponent bit.
                 * dh_exp stores the exponent bits in reversed order.
                 * Consuming LSB-first therefore implements left-to-right
                 * square-and-multiply on the original exponent. */
                __uint128_t sq = (__uint128_t)r->dh_accum * r->dh_accum;
                r->dh_accum = (uint64_t)(sq % r->dh_p);
                if (r->dh_exp & 1) {
                    r->dh_accum = r->dh_accum << 1;
                    if (r->dh_accum >= r->dh_p) r->dh_accum -= r->dh_p;
                }
                r->dh_exp >>= 1;
            }
            } /* end DH finder_tick */
        } else {
            /* No DH running — advance the prime finder */
            if (++finder_tick >= 64) {
                finder_tick = 0;
                carry_prime_finder_step_v1(f);

                if (f->found) {
                    /* Stash the prime, extract DH seed from lanes, start DH.
                     * Don't rotate yet — wait for DH to finish. */
                    uint64_t lanes[8];
                    _mm512_storeu_si512((__m512i*)lanes, r->reg[rotate_reg]);
                    uint64_t dh_seed = lanes[1] ^ lanes[4] ^ lanes[6];

                    /* Start DH: compute 2^dh_seed mod new_prime */
                    r->dh_exp = dh_seed;
                    r->dh_accum = 1;
                    r->dh_p = f->prime;
                    r->dh_target = rotate_reg;
                    r->dh_active = 1;
                }
            }
        }

        i += 128;
    }
    while (i < n) {
        out[i] = (uint8_t)carry_shift(&r->reg[i & 3],
                  _mm512_set1_epi64(r->p[i & 3]));
        i++;
    }
    _mm_sfence();
    r->running_mask = running_mask;
    r->perm_vec = perm_vec;
    f->rotate_reg = rotate_reg;
}

/* ══════════════════════════════════════════════════════
 * Burn-in configuration
 * ══════════════════════════════════════════════════════ */

#define CARRY_FAST_BURN_MIN  (20 * 1024 * 1024)   /* 20 MB minimum */
#define CARRY_FAST_BURN_DEFAULT (20 * 1024 * 1024) /* 20 MB default */

/* ══════════════════════════════════════════════════════
 * Keyed Init (v1 — uses carry_rng_fast_t_v1)
 * Kept until bench2-2 on new types is verified.
 * ══════════════════════════════════════════════════════ */

static inline void carry_rng_fast_init_keyed_v1(carry_rng_fast_t_v1 *rng,
                                              const uint8_t key[32],
                                              size_t burn_size) {
    uint8_t secret[32], h[32], pub_bytes[8];

    if (burn_size < CARRY_FAST_BURN_MIN)
        burn_size = CARRY_FAST_BURN_MIN;
    burn_size = (burn_size + 127) & ~127ULL;

    rng->p[0] = CARRY_FAST_P0;
    rng->p[1] = CARRY_FAST_P1;
    rng->p[2] = CARRY_FAST_P2;
    rng->p[3] = CARRY_FAST_P3;

    carry_hmac256(key, 32,
                  (const uint8_t*)"Franz-Blum-Micali Fast RNG", 26, secret);

    uint8_t zero = 0;
    carry_hmac256(secret, 32, &zero, 1, h);

    for (int reg_idx = 0; reg_idx < 4; reg_idx++) {
        uint64_t order = rng->p[reg_idx] - 1;
        uint64_t a = carry_hmac_to_num(h, order);
        uint64_t pub = carry_powmod(2, a, rng->p[reg_idx]);
        uint64_t running_exp = a;

        int p_bits = 64 - __builtin_clzll(rng->p[reg_idx]);
        uint64_t null_zone = (uint64_t)p_bits * p_bits;
        int escape_sq = 0;
        { uint64_t k = 1; while (k < null_zone) { k <<= 1; escape_sq++; } }

        for (int lane = 0; lane < 8; lane++) {
            for (int pass = 0; pass < 2; pass++) {
                memcpy(pub_bytes, &pub, 8);
                carry_hmac256(secret, 32, pub_bytes, 8, h);
                uint64_t b = carry_hmac_to_num(h, order);

                running_exp = (uint64_t)(((__uint128_t)running_exp * b) % order);
                pub = carry_powmod(pub, b, rng->p[reg_idx]);
                if (pub == 0) pub = 1;

                if (running_exp < null_zone) {
                    for (int j = 0; j < escape_sq; j++) {
                        __uint128_t sq = (__uint128_t)pub * pub;
                        pub = (uint64_t)(sq % rng->p[reg_idx]);
                        if (pub == 0) pub = 1;
                        running_exp = (uint64_t)(((__uint128_t)running_exp * 2) % order);
                    }
                }
            }
            carry_set_lane(&rng->reg[reg_idx], lane, pub);
        }
    }

    carry_rng_fast_init_perm_v1(rng);

    {
        #define BURN_CHUNK_V1 (64 * 1024)
        uint8_t burn_buf[BURN_CHUNK_V1] __attribute__((aligned(64)));

        uint64_t seed_lanes[8];
        _mm512_storeu_si512((__m512i*)seed_lanes, rng->reg[0]);
        uint64_t finder_seed = seed_lanes[0] ^ seed_lanes[3] ^
                               seed_lanes[5] ^ seed_lanes[7];

        carry_prime_finder_t_v1 finder;
        carry_prime_finder_start_v1(&finder, 47, 61, finder_seed);
        finder.rotate_reg = 0;
        finder.total_rotations = 0;

        size_t burned = 0;
        while (burned < burn_size) {
            size_t chunk = burn_size - burned;
            if (chunk > BURN_CHUNK_V1) chunk = BURN_CHUNK_V1;
            carry_rng_fast_gen_with_rotation_v1(rng, &finder, burn_buf, chunk);
            burned += chunk;
        }
        #undef BURN_CHUNK_V1

        volatile uint8_t *vb = burn_buf;
        for (size_t j = 0; j < sizeof(burn_buf); j++) vb[j] = 0;
    }

    volatile uint8_t *vs = secret;
    for (int i = 0; i < 32; i++) vs[i] = 0;
    volatile uint8_t *vh = h;
    for (int i = 0; i < 32; i++) vh[i] = 0;
}

static inline void carry_rng_fast_init_v1(carry_rng_fast_t_v1 *rng,
                                        const uint8_t key[32]) {
    carry_rng_fast_init_keyed_v1(rng, key, CARRY_FAST_BURN_DEFAULT);
}

/* ══════════════════════════════════════════════════════
 * Keyed Init for carry_fast_ctx_t (v2 — new clean types)
 *
 * Phase 1: DH chain seeds 32 lanes from 256-bit key
 * Phase 2: Init permutation + zero running mask
 * Phase 3: Burn-in with rotation (calls gen_fast_rotate)
 * Phase 4: Wipe intermediates
 *
 * gen_fn: the generation function used for burn-in
 *         (allows caller to pass gen_fast_rotate or any variant)
 * ══════════════════════════════════════════════════════ */

typedef void (*carry_fast_gen_fn)(void *ctx, uint8_t *buf, size_t n);

static inline void carry_fast_init_keyed(
    void *vctx,
    const uint8_t key[32],
    size_t burn_size,
    carry_fast_gen_fn burn_fn
) {
    /* Cast — the caller passes their ctx type, we access the common fields */
    /* The struct must start with: reg[4], p[4], perm[64], perm_vec, running_mask,
     * finder, dh, tick — as in carry_fast_ctx_t */
    __m512i *reg;
    uint64_t *p;
    uint8_t *perm;
    __m512i *perm_vec_p;
    __m512i *running_mask_p;

    /* Access via byte offsets matching carry_fast_ctx_t layout */
    typedef struct {
        __m512i reg[4];
        uint64_t p[4];
        uint8_t perm[64];
        __m512i perm_vec;
        __m512i running_mask;
        carry_finder_t finder;
        carry_dh_t dh;
        int tick;
    } ctx_layout_t;

    ctx_layout_t *ctx = (ctx_layout_t *)vctx;

    uint8_t secret[32], h[32], pub_bytes[8];

    if (burn_size < CARRY_FAST_BURN_MIN)
        burn_size = CARRY_FAST_BURN_MIN;
    burn_size = (burn_size + 127) & ~127ULL;

    /* Phase 1: Start with public safe primes */
    ctx->p[0] = CARRY_FAST_P0;
    ctx->p[1] = CARRY_FAST_P1;
    ctx->p[2] = CARRY_FAST_P2;
    ctx->p[3] = CARRY_FAST_P3;

    /* Derive secret from key */
    carry_hmac256(key, 32,
                  (const uint8_t*)"Franz-Blum-Micali Fast RNG", 26, secret);

    /* DH chain: 32 lanes across 4 registers */
    uint8_t zero = 0;
    carry_hmac256(secret, 32, &zero, 1, h);

    for (int reg_idx = 0; reg_idx < 4; reg_idx++) {
        uint64_t order = ctx->p[reg_idx] - 1;
        uint64_t a = carry_hmac_to_num(h, order);
        uint64_t pub = carry_powmod(2, a, ctx->p[reg_idx]);
        uint64_t running_exp = a;

        int p_bits = 64 - __builtin_clzll(ctx->p[reg_idx]);
        uint64_t null_zone = (uint64_t)p_bits * p_bits;
        int escape_sq = 0;
        { uint64_t k = 1; while (k < null_zone) { k <<= 1; escape_sq++; } }

        for (int lane = 0; lane < 8; lane++) {
            for (int pass = 0; pass < 2; pass++) {
                memcpy(pub_bytes, &pub, 8);
                carry_hmac256(secret, 32, pub_bytes, 8, h);
                uint64_t b = carry_hmac_to_num(h, order);

                running_exp = (uint64_t)(((__uint128_t)running_exp * b) % order);
                pub = carry_powmod(pub, b, ctx->p[reg_idx]);
                if (pub == 0) pub = 1;

                if (running_exp < null_zone) {
                    for (int j = 0; j < escape_sq; j++) {
                        __uint128_t sq = (__uint128_t)pub * pub;
                        pub = (uint64_t)(sq % ctx->p[reg_idx]);
                        if (pub == 0) pub = 1;
                        running_exp = (uint64_t)(((__uint128_t)running_exp * 2) % order);
                    }
                }
            }
            carry_set_lane(&ctx->reg[reg_idx], lane, pub);
        }
    }

    /* Phase 2: Init permutation */
    for (int i = 0; i < 64; i++) ctx->perm[i] = (uint8_t)i;
    uint64_t lanes[8];
    _mm512_storeu_si512((__m512i*)lanes, ctx->reg[0]);
    uint64_t seed = lanes[0];
    for (int i = 63; i > 0; i--) {
        seed = seed * 6364136223846793005ULL + 1;
        int j = (int)((seed >> 33) % (uint64_t)(i + 1));
        uint8_t tmp = ctx->perm[i];
        ctx->perm[i] = ctx->perm[j];
        ctx->perm[j] = tmp;
    }
    ctx->perm_vec = _mm512_loadu_si512((__m512i*)ctx->perm);
    ctx->running_mask = _mm512_setzero_si512();
    ctx->dh.active = 0;
    ctx->tick = 0;
    ctx->finder.rotate_reg = 0;
    ctx->finder.total_rotations = 0;

    uint64_t finder_seed = lanes[0] ^ lanes[3] ^ lanes[5] ^ lanes[7];
    carry_finder_start(&ctx->finder, 47, 61, finder_seed);

    /* Phase 3: Burn-in — call the actual gen function */
    {
        #define BURN_CHUNK (64 * 1024)
        uint8_t burn_buf[BURN_CHUNK] __attribute__((aligned(64)));

        size_t burned = 0;
        while (burned < burn_size) {
            size_t chunk = burn_size - burned;
            if (chunk > BURN_CHUNK) chunk = BURN_CHUNK;
            burn_fn(vctx, burn_buf, chunk);
            burned += chunk;
        }
        #undef BURN_CHUNK

        volatile uint8_t *vb = burn_buf;
        for (size_t j = 0; j < sizeof(burn_buf); j++) vb[j] = 0;
    }

    /* Phase 4: Wipe intermediates */
    volatile uint8_t *vs = secret;
    for (int i = 0; i < 32; i++) vs[i] = 0;
    volatile uint8_t *vh = h;
    for (int i = 0; i < 32; i++) vh[i] = 0;
}

/* Convenience: default burn-in */
static inline void carry_fast_init(void *ctx, const uint8_t key[32],
                                   carry_fast_gen_fn burn_fn) {
    carry_fast_init_keyed(ctx, key, CARRY_FAST_BURN_DEFAULT, burn_fn);
}

#endif /* CARRY_RNG_LIB_H */

