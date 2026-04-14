# The Butterfly Transform in GeneHunter

*How a signal-processing trick makes exact multipoint linkage analysis
tractable, and why it works.*

---

## 1. The Problem

At the heart of GeneHunter is a Hidden Markov Model with an unusual
property: the state space is exponentially large, but the transition
matrix has very specific structure.  The butterfly transform exploits
that structure to make the HMM tractable.

### 1.1 The transition step

Recall the HMM setup.  The hidden state is an **inheritance vector** v
-- a bit string of length b = 2n, where n is the number of non-founder
individuals.  Each bit records, for one meiosis, which of the parent's
two chromosomes was transmitted.  The state space has N = 2^b states.

Between adjacent markers separated by recombination fraction theta, the
HMM's forward algorithm requires computing, for every target state v:

```
alpha'[v] = SUM over all u of T(v | u) * alpha[u]
```

where T(v | u) is the transition probability from state u to state v.
This is a matrix-vector product: alpha' = T * alpha.

With N states, the naive matrix-vector product costs O(N^2) operations.
For a pedigree with 8 non-founders, N = 2^16 = 65,536, so a single
transition step costs ~4 billion operations.  With M markers, the total
cost of the forward pass alone would be ~4 * 10^9 * M.  That is too
slow.

### 1.2 The structure of T

But the transition matrix T is not arbitrary.  Each of the b meioses
recombines independently with probability theta.  So:

```
T(v | u) = PRODUCT_{j=0}^{b-1} t(v_j | u_j)
```

where v_j is the j-th bit of v and the single-bit transition is:

```
t(0 | 0) = 1 - theta      t(0 | 1) = theta
t(1 | 0) = theta           t(1 | 1) = 1 - theta
```

The transition matrix T is a **Kronecker product** (tensor product) of b
identical 2x2 matrices:

```
T = t (x) t (x) t (x) ... (x) t       [b copies]
```

where (x) denotes the Kronecker product and t is the 2x2 matrix:

```
t = [ 1-theta   theta  ]
    [ theta    1-theta  ]
```

This Kronecker structure is the key.

---

## 2. The Butterfly

### 2.1 Kronecker products and factor-at-a-time computation

A basic identity from linear algebra: if A = A_1 (x) A_2 (x) ... (x)
A_b, and each A_j is a k x k matrix, then the product A * x can be
computed by applying one factor at a time.  Each factor costs O(k * N)
rather than O(N^2), and there are b factors, so the total cost is:

```
O(b * k * N) instead of O(N^2)
```

For our case, k = 2 (each meiosis has two states) and N = 2^b, so:

```
O(b * 2 * 2^b) = O(b * N)
```

For b = 16 and N = 65,536 this is about 2 million operations -- a factor
of 32,000 faster than the naive O(N^2) = 4 billion.

### 2.2 The butterfly operation

Applying one factor of the Kronecker product corresponds to a
**butterfly operation** on the state vector.  For bit j, the operation
is:

```
For every pair of states (v0, v1) that differ only in bit j:
    v0 = some state with bit j = 0
    v1 = v0 with bit j flipped to 1

    new[v0] = (1 - theta) * old[v0] + theta * old[v1]
    new[v1] = theta * old[v0] + (1 - theta) * old[v1]
```

This processes all N states in N/2 pair operations.  Applied
sequentially for each of the b bits, it computes the full transition
T * alpha in b passes.

The name "butterfly" comes from the signal-processing literature, where
the same computational pattern appears in the Fast Fourier Transform
(FFT).  If you draw the data-flow graph -- showing which pairs of
elements interact at each pass -- the crossing lines resemble a
butterfly's wings.

### 2.3 Worked example

Consider b = 2 bits, N = 4 states: {00, 01, 10, 11}.

The transition matrix is:

```
T = t (x) t = [ (1-theta)^2     theta(1-theta)   theta(1-theta)   theta^2         ]
              [ theta(1-theta)   (1-theta)^2      theta^2          theta(1-theta)  ]
              [ theta(1-theta)   theta^2          (1-theta)^2      theta(1-theta)  ]
              [ theta^2          theta(1-theta)   theta(1-theta)   (1-theta)^2     ]
```

Naive matrix-vector product: 16 multiplications, 12 additions.

Butterfly approach:

**Pass 1 (bit 0):**  Process pairs that differ in bit 0: (00, 01) and
(10, 11).

```
new[00] = (1-theta) * old[00] + theta * old[01]
new[01] = theta * old[00] + (1-theta) * old[01]
new[10] = (1-theta) * old[10] + theta * old[11]
new[11] = theta * old[10] + (1-theta) * old[11]
```

4 multiplications (or 8 counting both terms per pair), 4 additions.

**Pass 2 (bit 1):**  Process pairs that differ in bit 1: (00, 10) and
(01, 11).

```
final[00] = (1-theta) * new[00] + theta * new[10]
final[10] = theta * new[00] + (1-theta) * new[10]
final[01] = (1-theta) * new[01] + theta * new[11]
final[11] = theta * new[01] + (1-theta) * new[11]
```

Same cost.  Total: 2 passes * 8 operations = 16 operations (vs 28 for
the naive approach).  The saving is modest for b = 2 but grows
exponentially: for b = 16, it is a factor of N / (2b) = 65,536 / 32 =
2,048.

### 2.4 Pseudocode

```
function butterfly_transition(alpha, N, b, theta):
    for j = 0 to b-1:
        mask = 1 << j
        for v = 0 to N-1:
            if v AND mask != 0: continue    // process each pair once
            v0 = v                          // bit j = 0
            v1 = v OR mask                  // bit j = 1
            a = alpha[v0]
            b = alpha[v1]
            alpha[v0] = (1 - theta) * a + theta * b
            alpha[v1] = theta * a + (1 - theta) * b
    return alpha
```

The inner loop runs N/2 times per pass, and there are b passes, for a
total of b * N / 2 pair operations = O(b * N).

---

## 3. Why This Works: The Mathematics

### 3.1 Kronecker product identity

The identity that underlies the butterfly is:

```
(A (x) B) * vec(X) = vec(B * X * A^T)
```

for matrices of compatible dimensions.  More generally, for b factors:

```
(A_1 (x) A_2 (x) ... (x) A_b) * x
```

can be computed by reshaping x into a b-dimensional array and
contracting one dimension at a time with each A_j.  This is the
"tensor-train" or "mode-k product" decomposition.

For our case, x is a vector of length 2^b, which we view as a
b-dimensional array of size 2 x 2 x ... x 2.  Contracting dimension j
with the 2x2 matrix t is exactly the butterfly operation on bit j.

### 3.2 Connection to the Walsh-Hadamard transform

When theta = 0.5 (unlinked loci), the single-meiosis transition matrix
becomes:

```
t = [ 0.5  0.5 ]
    [ 0.5  0.5 ]
```

and the full transition matrix is T = (1/N) * J, where J is the
all-ones matrix.  In this case, T * alpha = (sum of alpha) / N for every
component -- the uniform distribution.

For general theta, we can write:

```
t = (1-theta) * I + theta * F
```

where I is the 2x2 identity and F = [[0,1],[1,0]] is the bit-flip
matrix.  The Kronecker product of b copies of F is a permutation matrix
that flips all bits -- a single permutation, not a sum.

The butterfly computes a mixture of "no flips" and "flips" on each bit,
which is algebraically a convolution in the Walsh-Hadamard basis.
Specifically:

```
(T * alpha)[v] = SUM_d C(b, d) * theta^d * (1-theta)^(b-d) * (H_d * alpha)[v]
```

where H_d sums over all states at Hamming distance d from v.  This is a
convolution of alpha with the binomial weight function, computed
efficiently via the Walsh-Hadamard butterfly.

GeneHunter's `convolve_fft_2()` function exploits exactly this: it
transforms both the state vector and the binomial weights into the
Walsh-Hadamard domain, multiplies, and transforms back.

### 3.3 Connection to the Fast Fourier Transform

The butterfly pattern is the same one used in the Cooley-Tukey FFT
algorithm.  In the FFT, the "twiddle factor" at each stage is a complex
root of unity.  In the genetic butterfly, the twiddle factor is the 2x2
recombination matrix:

```
FFT:      [ 1    w ]      Genetics:  [ 1-theta   theta   ]
          [ 1   -w ]                 [ theta     1-theta  ]
```

The FFT computes the Discrete Fourier Transform of a signal; the
genetic butterfly computes the Kronecker product of b copies of a 2x2
matrix with a state vector.  Both exploit the same recursive
factorisation of a structured matrix into a product of sparse factors.

---

## 4. Extensions

### 4.1 Different recombination fractions per meiosis

In the simplest version, all meioses share the same theta (the
recombination fraction between two markers).  But the butterfly
generalises trivially to meiosis-specific recombination rates: simply
use a different theta_j for bit j in the j-th butterfly pass.

GeneHunter uses this when sex-specific recombination rates are modelled
(different theta for paternal vs maternal meioses).

### 4.2 Butterfly for Viterbi (max instead of sum)

The Viterbi algorithm replaces the sum in the forward pass with a
maximum:

```
delta'[v] = MAX over u of T(v | u) * delta[u]
```

The butterfly works for max as well as sum, because the Kronecker
structure is preserved:

```
For bit j, process pairs (v0, v1):
    new[v0] = max( (1-theta) * old[v0], theta * old[v1] )
    new[v1] = max( theta * old[v0], (1-theta) * old[v1] )
```

The key mathematical fact is that both max and sum distribute over the
product structure of the Kronecker transition.  Formally, for positive
values:

```
max_u PRODUCT_j f_j(v_j, u_j) * delta[u]
```

can be computed by sequential per-bit maximisations because the factors
f_j depend only on bit j of u and v, and the max can be pushed inside
the product one factor at a time.

For backtracing, each butterfly pass records which branch (recombination
or not) achieved the maximum.  The predecessor state is recovered by
unwinding the passes in reverse order, flipping bits where recombination
was chosen.

### 4.3 Butterfly for the backward pass

The backward pass applies the transposed transition:

```
beta[v] = SUM_u T(u | v) * emission[u] * beta[u]
```

Since T is symmetric (T(u | v) = T(v | u) because the single-meiosis
matrix t is symmetric), the backward butterfly is identical to the
forward butterfly -- just applied in the reverse marker direction with
an intervening emission multiplication.

### 4.4 Non-uniform theta across the vector

When some bits represent paternal meioses and others represent maternal
meioses, and the recombination fraction differs between sexes, the
butterfly naturally handles this: use theta_male for paternal bits and
theta_female for maternal bits.  The cost remains O(b * N).

---

## 5. Complexity Comparison

### 5.1 Transition step

| Method | Cost per marker | b = 10 | b = 16 | b = 20 |
|---|---|---|---|---|
| Naive matrix-vector | O(N^2) = O(4^b) | 10^6 | 4 * 10^9 | 10^12 |
| Butterfly | O(b * N) = O(b * 2^b) | 10^4 | 10^6 | 2 * 10^7 |
| Speedup factor | N / (2b) | 51x | 2,048x | 52,428x |

### 5.2 Full forward-backward

For M markers:

| Method | Total cost | Typical (b=16, M=20) |
|---|---|---|
| Naive | O(M * N^2) | 8 * 10^10 |
| Butterfly | O(M * b * N) | 2 * 10^7 |

The butterfly makes the problem tractable on 1990s hardware -- and
trivially fast on modern machines.

### 5.3 Space

The butterfly operates in-place on the state vector (size N), so it adds
no asymptotic space overhead beyond the forward/backward vectors
themselves (O(M * N) for all markers, or O(N) if checkpointing).

---

## 6. The Butterfly in GeneHunter's Source Code

The butterfly appears in several functions in `src/newcombo.c`:

### 6.1 TransSetupConvolve (line ~2240)

Sets up the butterfly parameters for a specific recombination fraction:
computes `l_theta[k]` and `l_ctheta[k]` for each possible number of
recombinations k in a sub-block of meioses.

### 6.2 TransAndMap (line ~2331)

Applies the butterfly to a compressed state vector, handling the mapping
between the full state space (including uninformative bits) and the
reduced space of legal inheritance vectors.  This is a generalised
butterfly that skips fixed bits.

### 6.3 convolve_fft_2 (line ~2617)

A Walsh-Hadamard implementation used for transition convolution.  Uses
`bit_cnt[]` (precomputed Hamming weights) to apply the binomial
recombination kernel in the transform domain.

### 6.4 Butterfly for Viterbi

The Viterbi butterfly is implicit in the `haplo_reduce()` function
(line ~1781), which uses a recursive reduction (equivalent to the
butterfly) for maximum-likelihood haplotype reconstruction.

### 6.5 Our R package implementation

The rgenehunter package implements the butterfly directly in
`src/lander_green.c`:

**sum_butterfly()** -- the standard butterfly for the forward and
backward passes.  Each bit pair is processed in-place:

```c
for (int j = 0; j < n_bits; j++) {
    int mask = 1 << j;
    for (int v = 0; v < n_states; v++) {
        if (v & mask) continue;
        double a = vec[v], b = vec[v | mask];
        vec[v]        = keep * a + theta * b;
        vec[v | mask] = theta * a + keep * b;
    }
}
```

**max_butterfly()** -- the Viterbi variant, recording per-bit
recombination choices for backtracing:

```c
for (int j = 0; j < n_bits; j++) {
    for (int v = 0; v < n_states; v++) {
        int partner = v ^ mask;
        double same = keep * old[v];
        double flip = theta * old[partner];
        if (same >= flip) {
            vec[v] = same;
            recomb[j * n_states + v] = 0;
        } else {
            vec[v] = flip;
            recomb[j * n_states + v] = 1;
        }
    }
}
```

---

## 7. The Bigger Picture

The butterfly transform in GeneHunter is an instance of a broad
principle: **when a large matrix has Kronecker (tensor product)
structure, its matrix-vector product can be computed in O(N log N)
or O(b * N) time by factoring the computation into a sequence of
small, structured operations.**

This principle appears throughout computational science:

| Domain | Transform | Matrix structure |
|---|---|---|
| Signal processing | Fast Fourier Transform | DFT matrix = Kronecker of twiddle factors |
| Genetics (GeneHunter) | Recombination butterfly | Transition matrix = Kronecker of 2x2 recomb matrices |
| Quantum computing | Quantum gate circuits | Multi-qubit unitary = Kronecker of single-qubit gates |
| Tensor decomposition | Tucker / tensor-train | Kronecker-structured covariance |
| Combinatorics | Möbius inversion on lattices | Zeta transform = butterfly on subset lattice |

In all cases, the key insight is the same: the structure of the problem
-- independence across components, whether they are frequencies, meioses,
qubits, or subsets -- permits a factored computation that avoids the
full N^2 cost.

GeneHunter was one of the earliest applications of this idea in
computational biology.  The fact that meioses are biologically
independent events translates directly into a Kronecker product
structure in the transition matrix, which in turn admits the butterfly
factorisation.  The biology gives the algorithm its speed.

---

## References

- Lander ES, Green P (1987). Construction of multilocus genetic linkage
  maps in humans. *PNAS* 84:2363-2367.

- Kruglyak L, Daly MJ, Reeve-Daly MP, Lander ES (1996). Parametric and
  nonparametric linkage analysis: a unified multipoint approach. *Am J
  Hum Genet* 58:1347-1363.

- Cooley JW, Tukey JW (1965). An algorithm for the machine calculation
  of complex Fourier series. *Math Comput* 19:297-301.

- Van Loan CF (2000). The ubiquitous Kronecker product. *J Comput Appl
  Math* 123:85-100.

- Elston RC, Stewart J (1971). A general model for the genetic analysis
  of pedigree data. *Hum Hered* 21:523-542.
