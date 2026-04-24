# Walking the Orbit

Experimental implementations for **Walking the Orbit: A Streaming Random Number Generator from Diffie-Hellman Hardness**.

The paper explores a high-throughput random number generator inspired by the Blum-Micali hard-core predicate. Instead of performing a full modular exponentiation per output bit, the generator walks the multiplicative orbit in `Z*_p` using modular doubling and extracts carry bits from the reduction step.

A single walking chain leaks state information, so the proposed construction uses multiple orbit walkers, hidden selector state, periodic nonlinear transformations, register rotation, and an optional Diffie-Hellman exponentiation step.

This repository contains the paper source and C implementations used to experiment with the design. The published paper is available on Zenodo: <https://zenodo.org/records/19709620>.

## Repository Layout

```text
.
├── 01-walking-the-orbit.md   # Paper source
├── header.tex                # LaTeX/Pandoc header
└── src/
    ├── carry_rng_lib.h       # AVX-512-oriented header-only implementation
    ├── bench2.c              # AVX-512 benchmark / fast-path experiment
    └── carry_rng_neon.c      # ARM NEON standalone demo
```

## Core Idea

For a safe prime `p` and generator `g = 2`, each step doubles the current orbit state:

```c
state = state * 2;
carry = state >= p;
if (carry) state -= p;
```

The carry bit indicates whether modular reduction occurred. This is related to the threshold predicate used by Blum-Micali, but computed with a shift, compare, and conditional subtract rather than a full modular exponentiation.

The paper argues that a secure construction needs more than this single walk. The proposed architecture adds:

- Multiple independent orbit walkers.
- A hidden selector chain that controls which output chain is observed.
- Hidden bits consumed by the selector state.
- Periodic squaring and cross-lane mixing.
- Register rotation to limit long-term constraint accumulation.
- Optional modular exponentiation controlled by `powmod_rate`.

## Security Status

This is a research prototype.

The construction is motivated by number-theoretic hardness and by the structure of the Blum-Micali generator, but the full generator does **not** currently have a formal security reduction. Passing statistical tests is not evidence of cryptographic security.

Do not use this as a replacement for established CSPRNGs such as ChaCha20, AES-CTR DRBG, HMAC_DRBG, or operating-system randomness APIs.

## Implementations

### ARM NEON Demo

`src/carry_rng_neon.c` is a standalone Apple Silicon / AArch64 demo. It includes:

- A scalar triple-chain fallback.
- A NEON vectorized implementation.
- Basic bias, runs, and pair-frequency tests.
- A small throughput benchmark.

Build on macOS Apple Silicon:

```sh
clang -O3 -Wall -Wextra -o carry_rng_neon src/carry_rng_neon.c
```

Run:

```sh
./carry_rng_neon
```

Example local result on Apple arm64:

```text
Scalar triple carry bit: 373 Mbit/s
NEON full:              1389 Mbit/s
```

### AVX-512 Header and Benchmark

`src/carry_rng_lib.h` contains the AVX-512-oriented implementation, including:

- SHA-256 and HMAC-SHA256 helpers.
- Keyed initialization through a Diffie-Hellman-style chain.
- The three-register carry RNG.
- Optional powmod strengthening.
- Safe-prime utilities.
- Fast multi-prime experimental paths.

`src/bench2.c` benchmarks the AVX-512 implementation and fast-path variants. It requires an x86-64 compiler and CPU with the relevant AVX-512 features.

Typical build command on a suitable x86-64 machine:

```sh
cc -O3 -Wall -Wextra \
  -mavx512f -mavx512bw -mavx512vl \
  -o bench2 src/bench2.c
```

Run:

```sh
./bench2
```

The AVX-512 benchmark will not build on Apple Silicon because the target does not support AVX-512 compiler flags.

## Paper

The paper is available as:

- Published record: <https://zenodo.org/records/19709620>
- Repository source: `01-walking-the-orbit.md`

The paper covers:

- The performance limitation of Blum-Micali.
- Orbit walking via modular doubling.
- Why a single walking chain is not secure.
- The three-register hidden-selector construction.
- Periodic squaring, hidden-bit injection, and register rotation.
- Optional Diffie-Hellman strengthening.
- Statistical and throughput evaluation.
- Limitations and open security questions.

## Current Experimental Results

The paper reports approximately:

- `~925 Mbit/s` for the full AVX-512 architecture with `powmod_rate = 0`.
- `~530 Mbit/s` with full DH strengthening every rotation.
- `~960 Mbit/s` for an earlier ARM NEON measurement.
- Successful NIST SP 800-22, Dieharder, and PractRand tests up to the tested scales.

Local Apple Silicon NEON demo result observed from this checkout:

- Scalar: `~373 Mbit/s`
- NEON: `~1389 Mbit/s`

These numbers are hardware-, compiler-, and implementation-dependent.

## License

MIT License.
