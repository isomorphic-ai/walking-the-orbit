---
title: "Walking the Orbit: A Streaming Random Number Generator from Diffie-Hellman Hardness"
author: "Fabian Franz"
date: "April 2026"
abstract: "We revisit the Blum–Micali generator by replacing modular exponentiation with an efficient orbit walk in $\\mathbb{Z}^*_p$, extracting one bit per step via the carry of modular doubling. While a single walking chain leaks state information, we introduce a three-register construction where a hidden chain controls output selection and evolves from non-output bits. Periodic nonlinear transformations and register rotation disrupt state reconstruction and limit information accumulation. An optional Diffie–Hellman step can be applied at configurable rate to strengthen hardness. The resulting generator achieves ~1 Gbit/s while maintaining a clear number-theoretic security rationale."
---

## Abstract

The Blum–Micali generator demonstrates that the discrete logarithm problem implies a cryptographically secure pseudorandom generator, but its reliance on a full modular exponentiation per output bit renders it impractical. This work revisits the construction from a different perspective: instead of repeatedly jumping to new orbit positions via exponentiation, we walk the multiplicative orbit of a generator in $\mathbb{Z}$\*_p using a single modular multiplication per step.

We observe that the carry bit produced during this walk — indicating whether modular reduction occurs — serves as the same hard-core predicate used in Blum–Micali, but at constant cost. However, a single walking chain is not secure: successive output bits leak information about the internal state due to the invertibility of the underlying group operation.

To address this, we introduce a three-register construction in which two chains produce output and a third hidden chain controls their interaction. Output bits are drawn from one of two chains according to a selector derived from the hidden chain, while the hidden chain itself evolves based on non-output bits that are consumed at each step. Periodically, the hidden chain undergoes a nonlinear transformation combining squaring and cross-dependence, introducing ambiguity in its preimage and disrupting state tracking. The roles of the registers are then rotated, preventing long-term accumulation of constraints.

This architecture replaces the per-step one-way permutation of Blum–Micali with a layered design: efficient orbit walking for throughput, hidden-state feedback to limit information leakage, and periodic nonlinear transformations to impede reconstruction. An optional Diffie–Hellman exponentiation step can be applied at configurable rate to strengthen the connection to standard hardness assumptions.

The resulting generator achieves high throughput — approximately 1 Gbit/s on modern CPUs — while retaining a clear security rationale grounded in the structure of $\mathbb{Z}$\*_p. We present this construction as a practical design motivated by number-theoretic hardness, and as a basis for further formal analysis.

## 1. Problem

Cryptographically secure pseudorandom number generators (CSPRNGs) require two properties: statistical quality (indistinguishable from true randomness) and computational security (no efficient adversary can predict future outputs from past outputs). The gold standard for provable security is reduction to a hard mathematical problem — if breaking the RNG implies solving the hard problem, the RNG is as secure as the problem is hard.

The Blum–Micali generator [BlumMicali1984:hardcore-predicate] achieves this for the discrete logarithm problem. Given a prime p and generator g of $\mathbb{Z}$\*_p, the generator produces one bit per iteration by computing g^x mod p and testing whether the result exceeds p/2. This bit — the hard-core predicate of the discrete logarithm — is provably unpredictable under the DLP assumption.

The problem: Blum-Micali requires a full modular exponentiation per output bit. For an n-bit prime, this costs O(n) modular multiplications per bit, each of which is O(n²) in bit complexity. The total cost is O(n³) bit operations per random bit. For a 2048-bit prime, this translates to roughly 10$^9$ bit operations per output bit — orders of magnitude slower than practical PRNGs like ChaCha20 or AES-CTR, which produce random bits at hardware speed.

This performance gap has made Blum-Micali a theoretical landmark but a practical footnote. Nobody uses it.

## 2. Limitations of Blum-Micali

The Blum–Micali generator [BlumMicali1984:hardcore-predicate] operates as follows:

```
State: x_0 (secret seed)
Iteration i:
    x_{i+1} = g^{x_i} mod p
    output_i = 1 if x_{i+1} > p/2, else 0
```

Each iteration requires computing g^{x_i} mod p from scratch — a full modular exponentiation involving O(log x_i) squarings and multiplications mod p. The state x_i is not algebraically related to x_{i-1} in any way that allows incremental computation; the discrete exponentiation function is a one-way permutation that scrambles the state completely.

The fundamental limitation: Blum-Micali treats each iteration as an independent computation. It jumps to a new position on the orbit of g via exponentiation, extracts one bit, then jumps again. The orbit structure — the fact that successive powers of g form a cyclic group — is used only for the security proof, never for efficiency.

The cost breakdown for an n-bit prime:

- Modular exponentiation: O(n) multiply-and-square steps
- Each modular multiplication: O(n²) bit operations (schoolbook) or O(n log n) with FFT
- Per output bit: O(n³) or O(n² log n) bit operations
- Throughput: approximately n³ clock cycles per bit

For n = 2048: roughly 8 × 10$^9$ operations per bit, yielding kilobits per second on modern hardware. Compared to ChaCha20 at ~10 gigabits per second, Blum-Micali is six orders of magnitude slower.

## 3. Walking the Orbit

The key observation is simple: you don't need to jump to a new orbit position each iteration. You can *walk* the orbit one step at a time.

Consider the cyclic group generated by g mod p. The orbit is:

```
g^0, g^1, g^2, g^3, ..., g^{order-1}, g^0, g^1, ...
```

Moving from position a to position a+1 on the orbit requires a single multiplication by g:

```
g^{a+1} mod p = (g^a mod p) * g mod p
```

One multiplication. Not an exponentiation. Not O(n) multiplications. Just one.

For g = 2, this multiplication becomes a left shift:

```
new_state = state * 2
carry = 1 if new_state >= p, else 0
new_state = new_state - carry * p
```

Three machine instructions: shift, compare, conditional subtract.

The carry bit is the same predicate used in Blum-Micali. It indicates whether doubling the current orbit value caused a modular reduction. This single bit is exactly the Blum-Micali output bit — but computed via one shift and one conditional subtraction instead of a full modular exponentiation.

Even a walk produces a pattern of 0s and 1s that appears unpredictable without knowledge of the state. We observed that averaging p_bits consecutive carry bits across orbit positions produces a standing-wave pattern. At smaller scales (around 2^14), the landscape retains identifiable valleys and peaks; at cryptographic scales (a 47-bit prime), it is essentially flat, with local deviations consistent with random sampling and overall bit frequencies near 50:50. This disappearance of exploitable structure with increasing prime size is analogous to the phase-transition phenomenon in random constraint satisfaction [Cheeseman1991:sat-phase-transition], where problem instances near the critical threshold lose all structure that solvers could exploit.

Given the current public value, you can *compute* the next state (multiply by g), but you cannot efficiently predict the carry bit without information about the state, which is tied to the discrete logarithm of the current orbit position.

And walking is fast. Three instructions per bit. No exponentiation. No key schedule. No lookup table. Just arithmetic on the group.

This construction reuses the threshold predicate of Blum–Micali, but does not inherit its security reduction. The Blum–Micali proof does not apply to this setting.

This observation appears to be absent from the literature. Blum and Micali's construction [BlumMicali1984:hardcore-predicate], and subsequent analyses by Goldreich and Levin [GoldreichLevin1989:hardcore-bit], Håstad et al. [HILL1999:owf-to-prg], and others, focus on the one-way permutation framework where each step applies f(x) = g^x mod p. The orbit-walking construction applies f(x) = g × x mod p instead — a different function with the same hard-core predicate but dramatically lower cost.

## 4. From Walk to Secure Generator

A simple walk on the orbit gives us the ideal speed: one carry bit per shift, three instructions, the same hard-core predicate that Blum-Micali uses.

But there is a critical difference. In Blum-Micali, the state is scrambled by a one-way permutation at every step. In the walking orbit, the state evolves by multiplication by 2 — which is trivially invertible. The carry bit appears unpredictable without knowledge of the state — predicting it would require information about the discrete logarithm of the current value. However, the state itself can be constrained and potentially recovered from observed bits.

The construction that follows addresses three weaknesses of a simple orbit walk: direct state leakage, deterministic evolution, and long-term accumulation of constraints.

### 4.1 What the Attacker Actually Faces

We consider two adversary models: an efficient predictor, who attempts to predict the next output bit with non-negligible advantage over random guessing, and a state reconstruction attacker, who attempts to recover internal generator state from observed outputs, potentially with unbounded computation and storage. The construction is designed to resist the first and to obstruct the second through hidden state evolution, ambiguity injection, and periodic disruption.

The attacker cannot predict the next carry bit. What they *can* do is accumulate observed bits and narrow down which state produced them.

Each carry bit tells the attacker whether the state was above or below p/2. This halves the candidate set:

```
After 1 bit:       50% of p candidates remain
After 2 bits:      25% of p candidates remain
...
After log_2(p) bits: the candidate set becomes small
```

For a 57-bit prime, 57 observed carry bits narrow the state to a small number of candidates. The attacker would still need a dictionary of all 2^57 orbit positions to perform the lookup — which is substantial — but the information has been leaked.

**A single walking orbit chain is not cryptographically secure.** This is the honest starting point. The walk is fast and the predicate is real, but a patient observer with sufficient storage could attempt to recover the state by matching observed carry sequences against precomputed orbit positions.

### 4.2 Three Chains

Don't use one chain. Use three.

We add a second orbit walker, Chain B, running independently from Chain A on the same prime. We add a third orbit walker, Chain C, to serve as the control plane — it will decide which of A or B speaks, but it will never output directly.

At each step, we draw a bit from C. That bit selects which of A or B produces the output:

```
draw(chain):
    advance chain one step on the orbit
    return the carry bit

sel = draw(C)
output = draw(chain[sel])
```

Since C's carry bits are approximately fair (section 5), A and B each contribute roughly half the output. Every output bit has a 50% chance of coming from either chain. The attacker observes the bit but does not know which chain produced it. Each observation therefore introduces ambiguity in attribution, forcing the attacker to consider multiple consistent histories.

This changes the dictionary attack fundamentally. Each observed bit constrains *one* of the two chains — but the attacker doesn't know which. The effective branching factor is approximately 2 per observed bit, compounding over time. After p_bits output bits, each chain has been constrained by only half the observations, leaving the candidate set far larger than it would be for a single chain.

But there is a catch. In some states, the observed carry value is valid for only one of A or B. An attacker with a complete dictionary of carry sequences can identify these positions and learn one bit about C's selector. Over enough output, these leaks accumulate.

So C must not be static. At each step, the non-selected chain produces a carry bit that is never output — we call this the *generous bit*, given freely by the non-selected chain, consumed by C, never output. In later sections we refer to it as the *hidden bit* interchangeably. We use it to evolve C:

```
hidden_bit = draw(chain[!sel])

walk(C, hidden_bit):
    if hidden_bit = 1: advance C one step
    // if hidden_bit = 0: C stays
```

When A is selected for output, B's carry becomes the hidden bit. When B is selected, A's carry becomes the hidden bit. This hidden bit determines whether C advances. Even when the attacker identifies an invalid state, they do not know how far C has walked since their last observation. The hidden bits are consumed and gone. There is no record.

The result is a feedback system under partial observability: the attacker sees only a projection of the full state evolution.

### 4.3 The Deterministic Walk

For any candidate starting state, the evolution of each chain is fully determined by the walk. As output bits are observed, the attacker can eliminate inconsistent candidates and progressively narrow the set of possible states.

The selector hides which chain produced each output, but not the deterministic evolution of each candidate trajectory. After p_bits steps, the attacker has accumulated significant constraints on both chains. We need to disrupt this. We draw several bits from C and use them to advance A and B by a secret number of additional steps:

```
draw_bits(chain, n):
    draw n bits from chain, return as integer

k = draw_bits(C, 4)         // 4 bits from C -> value 0-15
for j = 0 to k:
    draw(A); draw(B)         // both advance, carries discarded
```

Both chains advance the same amount — revealing nothing about A versus B. The amount is secret, determined by C.

This disrupts the attacker's accumulated constraints. But given enough output, a patient attacker could still attempt to track A and B through the extra steps. The walk is still deterministic between disruptions. There is no one-way function in the chain yet.

### 4.4 The One-Way Function

The ideal solution is a Blum-Micali jump on C:

```
blum_jump(C):
    c = 2^c mod p
```

The previous state corresponds to the discrete logarithm of the result. Recovering the pre-jump state requires solving the DLog problem. This is a standard one-way permutation under the discrete logarithm assumption.

After a Blum jump, C is at a position with no efficiently computable relationship to its previous trajectory. The carry sequence from this point forward follows a different permutation of the orbit. The next p_bits output bits are selected by a truly fresh C.

But this costs O(log p) multiplications — exactly the expense we set out to avoid.

### 4.5 The Practical Alternative

We can get most of the benefit at a fraction of the cost. We draw one hidden bit, then square:

```
carry_square(C, hidden_bit):
    if hidden_bit = 1: c = c * 2 mod p      // additional orbit step (multiplication by g)
    c = c * c mod p                          // squaring
```

This is not a provable one-way function, but it introduces ambiguity in the predecessor state: modular square root yields two candidates, and the hidden orbit step — which the attacker does not observe — doubles this to four possible predecessors. Each application increases the number of possible predecessor states, introducing additional ambiguity for backward reconstruction.

All transformations remain within the multiplicative group, preserving a consistent algebraic structure throughout the construction. Every bit influencing state evolution is either hidden or derived from a state that has undergone nonlinear transformation.

The cost is two multiplications, amortized over p_bits output steps. Negligible.

Blum, Blum, and Shub [BlumBlumShub1986:quadratic-residuosity] proved that squaring is a one-way permutation on quadratic residues modulo a Blum integer N = pq, under the factoring assumption. Our setting — squaring modulo a known prime — does not satisfy this reduction, since the factorization is trivially known. The ambiguity we exploit is the 2-to-1 structure of the map, not a one-way property.

### 4.6 The Rotation

Even with carry_square on C, there is a deeper problem. C's evolution depends on hidden bits from A and B. If an attacker could somehow predict A and B perfectly, C would eventually become predictable too — it's downstream of A and B's state.

So we rotate. After p_bits steps and after C has been squared, we draw one more bit from C and use it to swap C into the output pool:

```
sel = draw(C)
swap(chain[sel], C)
```

C enters the output pool as a fresh, squared orbit position. The displaced chain becomes the new C.

But the new C was just an output chain — its state has been partially constrained by the attacker's observations. If it immediately becomes the control plane, the selector quality degrades.

So before the new C takes over, it also receives a hidden bit injection and squaring. The hidden bit is drawn from the old C — which is still the control plane at this point:

```
hidden = draw(old_C)
carry_square(new_C, hidden)
```

Now the new C is at a squared position that depends on a bit the attacker never saw. Its carry sequence is a fresh permutation. The attacker cannot easily reuse previously accumulated constraints.

The design is intended to obstruct efficient recovery of the internal state from observed output bits. Each rotation cycle introduces a squaring and hidden-bit injection on the incoming control register, both dependent on bits that were never output. Recovering the pre-rotation state from post-rotation output requires inverting the squaring map and guessing the hidden bit — compounding ambiguity across successive rotations.

The full cycle: p_bits fast steps (three instructions each), then two squarings and a rotation. For a 57-bit prime: 57 fast steps, then two multiplications. That's the cost of the entire security layer.

### 4.7 Optional: The Full DH Step

For applications that want maximum security margin, the Blum-Micali jump from section 4.4 can be applied at a configurable rate — from 0% (squaring only, fastest) to 100% (full DH every rotation, strongest). Predicting the result of this step without the state would imply solving a Diffie-Hellman instance.

An efficient strategy: maintain a shadow state that accumulates the exponentiation incrementally — one multiplication per output step — so that after p_bits steps the result is ready to be multiplied into C. This spreads the cost evenly and avoids a single expensive step.

### 4.8 Parallelism

Everything above operates on single bits and single states. Nothing prevents running multiple independent copies of each chain in parallel. To achieve high throughput, each of A, B, and C can contain multiple independent orbit walkers. The security argument is per-chain, not per-walker: adding walkers increases throughput without changing the security structure.

This is described in section 6.

### 4.9 The Null Zone

Orbit positions near g^0 = 1 produce predictable carries. For the 57-bit prime, a standing wave in the carry statistics extends up to approximately position 120. The safe threshold is p_bits² (= 3,249 for 57 bits). Above this, the worst-case deviation from 50% is within 3σ of the expected variance. This disappearance of exploitable statistical structure at cryptographic prime sizes is analogous to the phase-transition phenomenon in random constraint satisfaction [Cheeseman1991:sat-phase-transition], where problem instances near the critical threshold lose all structure that solvers could exploit.

When keyed initialization produces a running exponent below p_bits², exactly ceil(log$_2$(p_bits²)) escape squarings are applied (= 12 for 57 bits). This is the smallest uniform count that guarantees every starting exponent 1 ≤ a < p_bits² reaches a × 2^k ≥ p_bits², without risk of wrapping past the group order.

### 4.10 Keyed Initialization

A 256-bit key is expanded into chain states via a Diffie-Hellman chain:

```
secret = HMAC(key, "Franz-Blum-Micali RNG")

a = hmac_to_num(HMAC(secret, 0), order)
pub = g^a mod p
running_exp = a

for each chain position (two passes):
    b = hmac_to_num(HMAC(secret, pub), order)
    pub = pub^b mod p               // genuine DH: (g^a)^b = g^(a*b)
    running_exp = running_exp * b mod order
    if running_exp < p_bits^2:      // null zone escape
        escape squarings
    store pub as chain state

wipe(secret, a, b, running_exp)
```

Two passes ensure every position depends on the full chain. The hmac_to_num function XOR-folds all 256 HMAC output bits into a nonzero value modulo the group order, preserving entropy from all output bits.

### 4.11 Acknowledgement

This construction is not a formal cryptographic proof. The security argument is layered and each layer is motivated by a specific attack, but the composition has not been formally reduced to a standard hardness assumption. For comparison, Håstad et al. [HILL1999:owf-to-prg] established the standard for such reductions, showing that any one-way function implies a PRG — but at a cost in construction complexity that precludes practical use. We do not claim: a reduction of the full construction to the discrete logarithm assumption, provable next-bit unpredictability, resistance to exhaustive state reconstruction, or superiority over established constructions such as ChaCha20 or AES-CTR. We present it as a practical construction with clear security rationale, open to formal analysis and community scrutiny.

## 5. Related Work

### 5.1 DLog-Based Generators

The provably secure pseudorandom generator was introduced by Blum and Micali [BlumMicali1984:hardcore-predicate], who showed that the most significant bit of g^x mod p is a hard-core predicate under the discrete logarithm assumption. Goldreich and Levin [GoldreichLevin1989:hardcore-bit] later established that a universal hard-core predicate (the inner product with a random string) exists for any one-way function. The carry bit in our construction is the same threshold predicate, evaluated on successive orbit positions rather than on independently exponentiated states.

The central limitation of Blum-Micali is performance: each output bit requires a full modular exponentiation. Gennaro [Gennaro2004:improved-dlog-prg] addressed this by extracting more bits per exponentiation using smaller exponents, demonstrating continued interest in making number-theoretic generators practical. Our approach takes a different route — we eliminate the exponentiation from the hot path entirely, replacing it with an orbit walk at O(1) cost per bit, and add hidden-state mechanisms to recover some of the security lost by removing the per-step one-way permutation.

### 5.2 Quadratic Residuosity and One-Way Functions

Blum et al. [BlumBlumShub1986:quadratic-residuosity] proposed a generator based on the quadratic residuosity assumption, using repeated squaring modulo a Blum integer. Like our construction, it extracts bits from a deterministic walk through a group and relies on the hardness of inverting the squaring map under the factoring assumption. Their squaring step is inherently 2-to-1, providing built-in backward ambiguity. We use a similar squaring operation periodically on the hidden register, combined with hidden-bit injection and register rotation to achieve additional mixing at lower amortized cost.

At a higher level of abstraction, Håstad et al. [HILL1999:owf-to-prg] showed that any one-way function implies the existence of a pseudorandom generator. Our layered design — starting with a fast but invertible primitive and strengthening it through composition and hidden state — follows this intuition in a practical construction, even though we do not claim a formal reduction.

### 5.3 Unpredictability and Hard-Core Predicates

Recent work by Mazor et al. [Mazor2023:counting-unpredictable-bits] revisited the notion of unpredictability in pseudorandom generators and generalized the hard-core predicate concept to counting multiple unpredictable bits per invocation. Our hidden-selector mechanism is related in spirit to this direction: rather than extracting a single proven-hard bit per step, we extract multiple bits whose security rationale combines the carry predicate with a hidden selector — an approach that maintains clean algebraic structure while increasing throughput.

### 5.4 Quantum Resistance

Feng [Feng2023:quantum-attack-bm] analyzed quantum attacks on the Blum-Micali generator and showed that even corrected quantum approaches remain exponential-time, concluding that DLog-based generators retain security for sufficiently large parameters. Our construction also adds a second layer that is not purely a discrete-log reduction: hidden selector state and feedback-driven evolution. We do not claim formal post-quantum security from this layer, but it may provide additional practical resistance even if number-theoretic assumptions weaken.

### 5.5 Symmetric-Key Constructions

ChaCha20 [Bernstein2008:chacha20] and AES-CTR represent the current practical standard for high-speed stream generation, achieving 10-40 Gbit/s through carefully designed permutations. NIST SP 800-90A [NIST80090A:drbg-constructions] specifies several DRBG constructions (CTR_DRBG, Hash_DRBG, HMAC_DRBG) based on these symmetric primitives. These generators are fast and widely deployed, but their security is based on symmetric-key cryptanalysis rather than a reduction to a single number-theoretic hardness assumption.

Our construction occupies a middle ground: high practical speed with explicit number-theoretic grounding. The carry predicate is rooted in the structure of $\mathbb{Z}$\*_p, and the hidden selector provides an additional layer that does not rely solely on a single computational hardness assumption.

### 5.6 Phase Transitions and Landscape Flatness

Cheeseman et al. [Cheeseman1991:sat-phase-transition] showed that random instances of NP-complete problems near the satisfiability threshold are the hardest to solve — the exploitable structure vanishes. Our frequency-flatness observation is loosely analogous: at cryptographic prime sizes, the carry sequence's statistical structure disappears and all orbit positions become indistinguishable. This flat landscape helps explain why simple frequency-based or pattern-matching attacks do not appear effective against the carry sequence.

### 5.7 Orbit Structure and DLog Attacks

Galbraith et al. [Galbraith2010:equivalence-classes-dlog] explored equivalence classes under group homomorphisms to accelerate discrete logarithm computation via Pollard rho and kangaroo methods. Their work demonstrates how orbit structure can be exploited for efficient state recovery. Our construction deliberately stays within a single orbit but uses hidden selectors and periodic rotations to make efficient orbit-tracking attacks substantially harder in practice. The hidden-state feedback is intended to prevent efficient tracking of the generator's position, even for an attacker with knowledge of the orbit structure.

## 6. Implementation and Evaluation

### 6.1 Register Architecture

Three AVX-512 registers (512 bits each), each holding 8 lanes of uint64. Registers are fixed at positions 0, 1, 2. A boolean sel indexes which of registers 0/1 is active. Register 2 is always C.

```c
typedef struct {
    __m512i reg[3];
    uint64_t p;
    uint64_t null_zone;      // p_bits^2
    int p_bits, escape_sq;
    uint16_t powmod_rate;    // 0=never, 256=always
    _Bool sel, not_sel;
    int wc, sq_lane, sel_lane;
} carry_rng_t;
```

### 6.2 The Core Loop

```c
c[0] = carry_shift(&reg[0], pv);    // 3 SIMD: shift, compare, masked subtract
c[1] = carry_shift(&reg[1], pv);    // 3 SIMD
out[i] = c[sel];                     // 8-bit output, byte-aligned
generous = c[not_sel];               // 8 hidden bits
c[2] = carry_shift(&reg[2], pv);    // 3 SIMD: C carries -> selector
carry_walk(&reg[2], generous, pv);   // 3 SIMD: C walks selectively
sel = (c[2] >> sel_lane) & 1;        // selector from C
```

12 SIMD instructions per step. 8 output bits. C's shift and walk are grouped after the output store, allowing the CPU to overlap scalar and SIMD work.

### 6.3 The Rotation Path

Every p_bits steps:

```c
// OWF: if bit: s = s*2 mod p; then s = s^2 mod p; then s = s*neighbor mod p; + optional powmod
carry_owf_lane(&reg[2], sq_lane, extra_bit, p, generous, powmod_rate);

// Extra doublings driven by C's carries (XOR-folded)
k = ((c[2] >> 4) ^ c[2]) & 0x0F;
for j = 0 to k: carry_shift(&reg[0]); carry_shift(&reg[1]);

// After 8 rotations: swap reg[not_sel] <-> reg[2]
```

In the implementation, the extra-doubling count is derived from all eight bits of C's carry byte by XOR-folding the high and low nibbles.

### 6.4 Keyed Initialization

256-bit key → HMAC → 48-link DH chain → 24 lanes. Null zone escape via 12 squarings. Volatile wipe of all intermediates. Init time: ~0.09ms.

### 6.5 Statistical Quality

1.68 billion output bits (200 MB), keyed initialization:

| Test      | Result                        | Status |
|-----------|-------------------------------|--------|
| Bias      | +0.0003%                      | PASS   |
| Runs      | z = -0.226                    | PASS   |
| Byte chi² | 295.3 (df=255)                | PASS   |
| Avalanche | 63/64 bytes on 1-bit key flip | PASS   |

The single matching byte in the avalanche test is expected: for independent random bytes, the probability of at least one coincidence in 64 is approximately 22%. Different key pairs produce 64/64. Determinism: identical on same key (PASS).

Full test battery:

| Suite                       | Tests                       | Result             |
|-----------------------------|-----------------------------|--------------------|
| NIST SP 800-22              | 12 tests, 10 sequences each | All pass (9-10/10) |
| Dieharder                   | 29 tests                    | 0 FAILED, 0 WEAK   |
| PractRand 0.94              | 248 tests at 1 GB           | No anomalies       |
| GF(2) matrix rank           | chi² = 2.13                 | PASS               |
| Bit-plane linear complexity | 5000/5000 all 8 planes      | PASS               |
| Bit-plane autocorrelation   | all < ±0.016                | PASS               |

No statistical anomalies were observed across standard test suites, including NIST SP 800-22, Dieharder, and PractRand up to 1 GB. Statistical success does not imply cryptographic security; it indicates only that no simple structural weaknesses are visible at the tested scales.

### 6.6 Performance

x86 VM with AVX-512, 200 MB, trimmed mean of 5 interleaved runs:

| Configuration                     | Throughput  |
|-----------------------------------|-------------|
| Full architecture (powmod_rate=0) | ~925 Mbit/s |
| + 5% powmod                       | ~900 Mbit/s |
| + 50% powmod                      | ~640 Mbit/s |
| + ~100% powmod                    | ~530 Mbit/s |
| ARM NEON (Apple M1)               | ~960 Mbit/s |

State: 204 bytes. Init: 0.09ms.

### 6.7 Local Predictability

We evaluated short-range predictability using 1-bit, 2-bit, and 3-bit context predictors over 10 independent runs of 64 million bits each. For each run and context length, we report the maximum prediction bias normalized by the expected standard deviation (σ) of a random sequence.

Across all runs, carry_rng exhibits behavior comparable to established stream ciphers and the system CSPRNG:

| Context | carry_rng avg/max | ChaCha20 avg/max | AES-CTR avg/max | os.urandom avg/max |
|---------|-------------------|------------------|-----------------|--------------------|
| 1-bit   | 1.2σ / 2.2σ       | 1.1σ / 2.2σ      | 0.9σ / 1.9σ     | 0.9σ / 2.0σ        |
| 2-bit   | 1.5σ / 2.0σ       | 1.3σ / 2.7σ      | 1.4σ / 3.1σ     | 1.4σ / 2.0σ        |
| 3-bit   | 1.8σ / 3.2σ       | 1.9σ / 2.5σ      | 1.9σ / 3.4σ     | 1.7σ / 2.2σ        |

The maximum observed deviations remain within the expected range for finite sampling (up to 3.2σ for carry_rng, comparable to 3.4σ for AES-CTR and 2.5σ for ChaCha20 under the same test conditions). No context consistently exhibits elevated bias across runs, and the identity of the maximum-bias context varies randomly. This indicates the absence of stable low-order structure and suggests that short-range predictors do not obtain a meaningful advantage over random guessing.

## 7. Refinements and Extensions

### 7.1 Configurable Powmod Rate

The powmod_rate parameter (0-256) controls how often a full DH exponentiation supplements the OWF squaring. The generous byte provides the randomized test. At rate 0: OWF only (~925 Mbit/s). At rate 256: full DH every rotation (~530 Mbit/s). The relationship between the squaring-only and full-DH modes is analyzed in Appendix A.

### 7.2 Configurable Prime

The prime is stored in the generator state. Any safe prime fitting in 64 bits works. The null zone threshold and escape squaring count are precomputed at initialization from p_bits.

### 7.3 Reduced Security Mode

For maximum throughput, the construction simplifies to two registers without C. The selector comes from one bit of B. This removes C-selector independence and the OWF rotation but retains the hidden selector property. Throughput: ~1.4 Gbit/s.

### 7.4 Larger Primes

For primes beyond 64 bits, the shift-compare-subtract optimization still applies on multi-precision integers at O(n) per bit — a factor-of-n improvement over Blum-Micali.

### 7.5 GPU and Parallelism

Each SIMD lane is an independent orbit walker. The three-register architecture uses 24 independent chains. The security properties are per-register, not per-lane. Wider SIMD or GPU warps scale throughput directly.

## 8. Conclusion

The Walking Orbit Generator begins with a simple observation: Blum–Micali's carry bit [BlumMicali1984:hardcore-predicate] can be computed by walking the orbit instead of jumping across it. This reduces the per-bit cost from O(n) multiplications to three machine instructions.

A single walking chain is not secure — its state leaks through O(log p) output bits. We do not claim otherwise.

The security comes from a feedback loop between three registers. A and B output at 50:50, selected by C. C evolves from hidden bits every step. C is nonlinearly transformed before rotating into the output pool. The extra doublings from C reset A and B's state. The attacker sees only one side of this loop, and each rotation destroys the information needed to connect the two sides.

The construction achieves ~925 Mbit/s on x86 with 204 bytes of state, configurable security through the powmod rate, and keyed initialization via a DH chain. All statistical tests pass on 1.68 billion output bits.

| Component   | Role                 |
|-------------|----------------------|
| Walk        | Speed                |
| Hidden bits | Entropy recycling    |
| Squaring    | Ambiguity            |
| Rotation    | Reset / independence |
| Powmod      | Hardness anchor      |

The orbit was always there. Walking it is fast. The feedback loop is what makes it safe.

## Appendix A: Backward Branching and Discrete Logarithm Hardness

### A.1 Branch-Consistent Predecessor Oracle Implies DLog

Modular exponentiation is not a single monolithic operation. It is a compressed orbit walk: a sequence of doublings and squarings applied via the square-and-multiply algorithm.

To compute g^a mod p, we process the bits of a from most significant to least:

```
result = 1
for each bit b of a (MSB first):
    result = result^2 mod p             // squaring (doubling the exponent)
    if b = 1: result = result * g mod p // multiply (adding 1 to the exponent)
```

Each iteration is one level of the walk: a squaring followed by an optional multiplication by g. For a p_bits-bit exponent, there are p_bits such levels.

Recovering the exponent by reversing square-and-multiply requires resolving, at each level, both a branch ambiguity (whether a multiply-by-g occurred) and a square-root ambiguity (which of the two modular square roots is the true predecessor).

**Proposition.** Let G = ⟨g⟩ be a cyclic group of known order, and let y = g^a. Suppose there exists an oracle O that, on input y, returns the exponent-consistent predecessor of y under the square-and-multiply recursion — i.e. it reveals whether the last exponent bit was 0 or 1 and returns the corresponding predecessor state. Then a can be recovered in O(log |G|) oracle calls.

*Proof sketch.* Write the exponent recursion as a_{i+1} = 2a_i + b_i, where b_i ∈ {0, 1}. In value space:

```
y_{i+1} = y_i^2 mod p             if b_i = 0
y_{i+1} = y_i^2 * g mod p         if b_i = 1
```

Going backward from y = g^a: if a is even, the predecessor is an exponent-halving predecessor of y; if a is odd, the predecessor is an exponent-halving predecessor of y · g^{−1}. At each step, the oracle reveals the correct branch bit b_i and the correct predecessor. Repeating for ⌈log$_2$ |G|⌉ levels recovers all bits of a, hence recovers the discrete logarithm. □

An oracle for choosing the exponent-consistent backward branch implies an efficient DLog solver. This does not prove that DLog hardness *is* square-root branching ambiguity — known DLog algorithms (Pollard rho, index calculus) do not invert square-and-multiply directly. But it establishes that resolving this ambiguity is at least as powerful as solving DLog.

### A.2 Connection to the Generator

Our periodic hidden nonlinear step — one optional doubling followed by one squaring — recreates a local form of the backward ambiguity described in A.1. Each application introduces one level of branch-and-root ambiguity that an adversary must resolve to track the control register's state backward through a rotation. We do not claim a reduction from inverting this step to discrete logarithm hardness. The connection is structural: the generator's nonlinear transformation is one level of the same recursion that, applied log p times, reconstructs the full square-and-multiply process underlying modular exponentiation.

At powmod_rate=0, the generator applies one such level per rotation cycle. At powmod_rate=256, it applies p_bits levels per rotation — a full DLog-hard exponentiation. The powmod_rate dial controls how many levels of backward branching the adversary must resolve per rotation.

## References

**[BlumMicali1984:hardcore-predicate]** Blum, M. & Micali, S. (1984). How to Generate Cryptographically Strong Sequences of Pseudo-Random Bits. *SIAM Journal on Computing*, 13(4), 850–864. DOI: 10.1137/0213053

**[GoldreichLevin1989:hardcore-bit]** Goldreich, O. & Levin, L.A. (1989). A Hard-Core Predicate for All One-Way Functions. *Proceedings of the 21st Annual ACM Symposium on Theory of Computing (STOC '89)*, 25–32. DOI: 10.1145/73007.73010

**[Gennaro2004:improved-dlog-prg]** Gennaro, R. (2005). An Improved Pseudo-Random Generator Based on the Discrete Logarithm Problem. *Journal of Cryptology*, 18(2), 91–110. DOI: 10.1007/s00145-004-0215-y

**[BlumBlumShub1986:quadratic-residuosity]** Blum, L., Blum, M. & Shub, M. (1986). A Simple Unpredictable Pseudo-Random Number Generator. *SIAM Journal on Computing*, 15(2), 364–383. DOI: 10.1137/0215025

**[HILL1999:owf-to-prg]** Håstad, J., Impagliazzo, R., Levin, L.A. & Luby, M. (1999). A Pseudorandom Generator from any One-way Function. *SIAM Journal on Computing*, 28(4), 1364–1396. DOI: 10.1137/S0097539793244708

**[Mazor2023:counting-unpredictable-bits]** Mazor, N. & Pass, R. (2023). Counting Unpredictable Bits: A Simple PRG from One-Way Functions. *Theory of Cryptography Conference (TCC 2023)*, LNCS 14369, 191–218. DOI: 10.1007/978-3-031-48615-9_7

**[Feng2023:quantum-attack-bm]** Feng, T. (2023). Analysis of a Quantum Attack on the Blum-Micali Pseudorandom Number Generator. *IACR Cryptology ePrint Archive*, Paper 2023/1639. URL: https://eprint.iacr.org/2023/1639

**[Bernstein2008:chacha20]** Bernstein, D.J. (2008). ChaCha, a variant of Salsa20. *Workshop Record of SASC 2008*, Lausanne, Switzerland. URL: https://cr.yp.to/chacha/chacha-20080120.pdf

**[NIST80090A:drbg-constructions]** Barker, E. & Kelsey, J. (2015). Recommendation for Random Number Generation Using Deterministic Random Bit Generators. *NIST Special Publication 800-90A*, Revision 1. DOI: 10.6028/NIST.SP.800-90Ar1

**[Cheeseman1991:sat-phase-transition]** Cheeseman, P., Kanefsky, B. & Taylor, W.M. (1991). Where the Really Hard Problems Are. *Proceedings of the 12th International Joint Conference on Artificial Intelligence (IJCAI-91)*, 331–337.

**[Galbraith2010:equivalence-classes-dlog]** Galbraith, S.D. & Ruprai, R.S. (2010). Using Equivalence Classes to Accelerate Solving the Discrete Logarithm Problem in a Short Interval. *Public Key Cryptography — PKC 2010*, LNCS 6056, 368–383. DOI: 10.1007/978-3-642-13013-7_22

## License

This work is licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0).
---

*Implementation: carry_rng_lib.h (header-only, MIT license, configurable prime, AVX-512 / ARM NEON)*
