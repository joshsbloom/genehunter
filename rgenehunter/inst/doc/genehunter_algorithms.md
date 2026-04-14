# GeneHunter: Algorithms for Multipoint Linkage Analysis

*A guide to the genetic problems GeneHunter solves and the computational
methods it uses to solve them.*

---

## 1. The Genetic Problem

### 1.1 Finding disease genes with family data

The central question GeneHunter addresses is: **given genotype data from a
family affected by a genetic disease, where in the genome does the disease
gene lie?**

Humans carry two copies of each chromosome -- one from each parent.  At
each position along a chromosome, a child inherits one of their father's
two copies and one of their mother's two copies.  The key insight behind
linkage analysis is that loci close together on the same chromosome tend to
be inherited together, because recombination (crossing-over) between them
is rare.

If we genotype family members at many marker loci (positions with known
variable alleles) and observe that a particular chromosomal segment
co-segregates with the disease, we have evidence that the disease gene is
in that segment.

### 1.2 What makes this hard

Several things make the problem computationally difficult:

- **Phase is unknown.**  We observe unordered genotypes (which two alleles
  someone carries) but not which allele came from which parent.
- **Incomplete data.**  Not every family member can be genotyped; some may
  be deceased or unavailable.
- **Multiple markers.**  We want to combine information across many linked
  markers simultaneously (multipoint analysis), which is far more powerful
  than testing one marker at a time.
- **The state space is exponential.**  The number of possible inheritance
  patterns grows as 2^(2n) where n is the number of non-founder
  individuals in the pedigree.

GeneHunter's contribution (Kruglyak et al., 1996) was to provide an
exact, efficient algorithm for complete multipoint linkage analysis in
moderate-sized pedigrees by formulating the problem as a Hidden Markov
Model.

---

## 2. Background: Recombination and Genetic Maps

### 2.1 Recombination

During meiosis, homologous chromosomes exchange segments through
crossing-over.  The **recombination fraction** between two loci, denoted
theta, is the probability that a recombination event occurs between them in
a single meiosis.  Two loci on different chromosomes recombine freely
(theta = 0.5); loci close together on the same chromosome have theta close
to 0.

### 2.2 Map functions

Because multiple crossovers can occur along a chromosome, the relationship
between physical distance and recombination fraction is not linear.  Map
functions convert between the two:

**Haldane map function** (assumes no crossover interference):

    d = -50 ln(1 - 2*theta)         [cM from theta]
    theta = 0.5 (1 - e^(-0.02*d))   [theta from cM]

**Kosambi map function** (models positive interference):

    d = 25 ln[(1 + 2*theta) / (1 - 2*theta)]   [cM from theta]
    theta = 0.5 tanh(0.02*d)                    [theta from cM]

where d is in centiMorgans (cM) and theta is the recombination fraction.
GeneHunter supports both; Kosambi is the default and is generally more
realistic for human data.

---

## 3. The Inheritance Vector Representation

### 3.1 Founders and non-founders

A pedigree consists of **founders** (individuals with no parents in the
pedigree) and **non-founders** (individuals with both parents present).
Each founder carries two alleles of unknown phase; their alleles are the
ultimate source of all genetic material in the family.

### 3.2 Inheritance vectors

For each non-founder, at each genomic position, we need to know:
- Which of their father's two chromosomes they inherited (0 or 1)
- Which of their mother's two chromosomes they inherited (0 or 1)

This gives 2 bits per non-founder.  The **inheritance vector** v is the
concatenation of these bits for all non-founders.  With n non-founders,
the inheritance vector has 2n bits, yielding 2^(2n) possible states.

For example, in a nuclear family with 2 founders and 3 children (3
non-founders), the inheritance vector has 6 bits and 64 possible states.

### 3.3 What the inheritance vector determines

Given an inheritance vector v:

1. We can trace every allele in the pedigree back to a specific **founder
   allele** (a particular chromosome copy of a specific founder).
2. We can determine every individual's genotype given the founder alleles.
3. We can assess whether observed genotypes are compatible with v.
4. We can compute IBD (identity by descent) sharing between any pair of
   individuals.

The inheritance vector is the hidden state in GeneHunter's HMM.

---

## 4. The Lander-Green Hidden Markov Model

### 4.1 HMM structure

GeneHunter casts multipoint linkage analysis as inference in a Hidden
Markov Model with the following structure:

| HMM Component | Genetic Meaning |
|---|---|
| **Hidden states** | Inheritance vectors v in {0, ..., 2^(2n)-1} |
| **Observations** | Genotype data at each marker locus |
| **Transition** | Recombination between adjacent markers |
| **Emission** | Probability of observed genotypes given inheritance vector |
| **Time steps** | Marker loci along the chromosome |

### 4.2 Transition probabilities

Between adjacent markers separated by recombination fraction theta, each
of the 2n meioses independently recombines with probability theta.  The
transition probability from state u to state v is therefore:

    P(v | u) = theta^d * (1 - theta)^(2n - d)

where d = Hamming distance between u and v (number of bits that differ).

Crucially, this factorises across meioses: each bit flips independently.
This structure enables the butterfly optimisation described in Section 5.

### 4.3 Emission probabilities

At each marker, the emission probability P(genotypes | v) answers: "given
this inheritance pattern, how likely are the observed genotypes?"

The computation proceeds in two stages:

**Stage 1: Genotype compatibility (maskTest).**
GeneHunter first determines which inheritance vectors are *compatible*
with the observed genotypes.  For each marker, a bitmask pair
(maskTest[m][0], maskTest[m][1]) encodes the constraint:

    Vector v is legal if and only if (v & mask) == pattern

This efficiently eliminates the vast majority of states.  For example,
if a parent is homozygous at a marker, the corresponding inheritance bit
is uninformative and can be masked out.

**Stage 2: Founder allele probability.**
For compatible vectors, the emission probability is computed by:

1. Tracing each individual's two alleles back to specific founder allele
   slots (using the inheritance vector to follow the inheritance chain).
2. Enumerating all possible allele assignments to the founder slots that
   are consistent with observed genotypes (accounting for unknown phase).
3. Weighting each valid assignment by the product of allele frequencies.

For the disease locus, GeneHunter uses a peeling algorithm that
propagates disease genotype probabilities through the pedigree:

    P(parent genotype | children, spouse, inheritance vector)
        proportional to P(spouse) * PRODUCT_k P(child_k | parent, spouse, v)

The offspring genotype is determined by the parent genotypes and the
inheritance vector bits.  Penetrance parameters link genotype to disease
status:

    P(affected | genotype) = f_genotype

where f is specified by the disease model (e.g., f = (0.001, 0.999,
0.999) for a dominant model with 99.9% penetrance).

### 4.4 Forward-backward algorithm

Given the HMM, GeneHunter runs the standard forward-backward algorithm:

**Forward pass.**  Compute alpha[m][v] = P(genotypes at markers 1..m,
state_m = v):

    alpha[0][v] = (1/N) * emission[0][v]
    alpha[m][v] = emission[m][v] * SUM_u P(v|u) * alpha[m-1][u]

Each vector is normalised to prevent underflow; the normalisation
constants (scale factors) are saved to recover the likelihood.

**Backward pass.**  Compute beta[m][v] = P(genotypes at markers m+1..M |
state_m = v):

    beta[M][v]  = 1
    beta[m][v]  = SUM_u P(u|v) * emission[m+1][u] * beta[m+1][u]

**Posterior.**  The posterior probability of inheritance vector v at
marker m is:

    P(v | all data) = alpha[m][v] * beta[m][v] / Z

where Z = SUM_v alpha[m][v] * beta[m][v].

**Between-marker interpolation.**  To evaluate the posterior at an
arbitrary position x between markers m and m+1, GeneHunter:

1. Applies the transition operator from marker m to position x (with
   recombination fraction proportional to the distance) to the left
   (forward) vector.
2. Applies the transition from marker m+1 to position x to the right
   (backward) vector.
3. Takes their element-wise product and normalises.

This is implemented in the `likelihood()` function using `TransSetupConvolve`
and `TransBetweenAndDot`.

---

## 5. The Butterfly Optimisation

### 5.1 The computational bottleneck

The transition step in the forward-backward algorithm requires, for each
state v, summing over all states u:

    SUM_u P(v|u) * alpha[u]

With N = 2^(2n) states, the naive computation is O(N^2) per marker --
prohibitively expensive for even moderate pedigrees.

### 5.2 Exploiting independence across meioses

Because each meiosis recombines independently, the transition factorises:

    P(v | u) = PRODUCT_{j=0}^{2n-1} P(v_j | u_j)

where v_j and u_j are the j-th bits and P(v_j | u_j) = (1-theta) if
v_j = u_j, theta otherwise.

This means the sum can be decomposed into a sequence of 2-point operations
-- one per bit.  For bit j, we transform the vector by:

    new[v with bit_j = 0] = (1-theta) * old[v with bit_j = 0]
                           + theta     * old[v with bit_j = 1]

    new[v with bit_j = 1] = theta     * old[v with bit_j = 0]
                           + (1-theta) * old[v with bit_j = 1]

This is a **butterfly operation**, identical in structure to the
Walsh-Hadamard transform.  Each bit requires O(N) operations, and there
are 2n bits, so the total cost is:

    O(2n * 2^(2n)) instead of O(2^(4n))

For a family with 5 non-founders (10 bits, 1024 states), this reduces
the transition cost from ~1 million to ~10 thousand operations per marker.

### 5.3 Extension to Viterbi

The same butterfly structure works for the Viterbi algorithm (replacing
sum with max), enabling O(2n * N) Viterbi decoding for haplotype
reconstruction.  During each butterfly pass, the algorithm records which
branch (recombination or no recombination) achieved the maximum, enabling
backtracing of the most likely inheritance vector path.

---

## 6. Linkage Statistics

GeneHunter computes several statistics from the HMM posteriors.  All are
evaluated at a dense grid of positions along the chromosome.

### 6.1 Parametric LOD score

The LOD (logarithm of odds) score tests whether the data are more likely
under linkage (theta < 0.5) than under no linkage (theta = 0.5):

    LOD(position) = log10[ L(theta) / L(theta = 0.5) ]

where the likelihood at a position is:

    L = SUM_v P(v | data, position) * P(disease status | v, disease model)

The parametric LOD score requires a specified disease model (mode of
inheritance, penetrance, disease allele frequency).

**Interpretation:**  A LOD score of 3.0 (1000:1 odds) is the traditional
threshold for declaring genome-wide significant linkage in humans.

### 6.2 Heterogeneity LOD (HLOD)

When families may differ in whether they are linked to a given region,
GeneHunter computes the HLOD, which allows a fraction alpha of families
to be linked and (1 - alpha) to be unlinked:

    HLOD(position) = max_alpha SUM_i log10[ alpha * 10^LOD_i + (1 - alpha) ]

where LOD_i is the per-family LOD score.  The maximisation over alpha is
performed by grid search (alpha from 0 to 1 in steps of 0.0001).

### 6.3 Non-parametric linkage (NPL) score

The NPL score tests for excess allele sharing among affected individuals
without assuming a disease model.  GeneHunter implements two scoring
functions:

**S_pairs** -- counts pairwise allele sharing among affecteds:

    S_pairs = (1/P) SUM_{i<j} SUM_{a,b} 0.25 * I(allele_i[a] == allele_j[b])

where P = number of affected pairs and the sum is over both alleles of
each individual.

**S_all** (Whittemore & Halpern, 1994) -- considers all affecteds
simultaneously using a combinatorial score:

    S_all = (1/2^n) SUM_configs [ PRODUCT_a (m_a !) - 1 ]

where m_a is the multiplicity of founder allele a among the n affected
individuals under a particular allele-choice configuration.  This is
computed efficiently using Gray code enumeration.

The NPL statistic is normalised to a Z-score:

    Z_NPL = (E[S | data] - E[S | null]) / sqrt(Var[S | null])

where the expectation is over inheritance vectors weighted by the HMM
posterior, and the null moments are computed under the assumption of free
recombination.

**P-values** are computed by enumerating the exact null distribution of
the score.

### 6.4 Information content

Information content measures how much the marker data constrains the
inheritance pattern at a given position:

    IC(position) = 1 - Var[S | data, position] / Var[S | null]

When IC = 1, the marker data completely determines the inheritance
vectors (no uncertainty).  When IC = 0, the markers provide no
information and we are effectively doing single-point analysis.

Information content typically peaks at marker positions and dips between
markers, reflecting the loss of information due to recombination.

---

## 7. Haplotype Reconstruction

### 7.1 The problem

Given genotype data, we want to reconstruct the most likely **haplotype**
-- the specific combination of alleles on each chromosome -- for every
individual at every position.

### 7.2 The Viterbi algorithm

GeneHunter finds the most likely sequence of inheritance vectors across
all markers using the Viterbi algorithm:

    v*[1..M] = argmax_{v[1],...,v[M]} P(v[1],...,v[M] | all genotype data)

The Viterbi algorithm has the same structure as the forward algorithm but
replaces summation with maximisation:

    delta[m][v] = emission[m][v] * MAX_u P(v|u) * delta[m-1][u]
    psi[m][v]   = argmax_u ...

followed by backtracing from the best final state.

### 7.3 Two reconstruction methods

GeneHunter offers two methods:

- **Viterbi** (maximum a posteriori path): finds the single most likely
  sequence of inheritance vectors.
- **Maximum marginal** (MaxProb): at each marker independently, reports
  the inheritance vector with the highest posterior probability.  This may
  produce an inconsistent path but maximises per-position accuracy.

Given the reconstructed inheritance vectors, each individual's haplotype
is determined by tracing alleles through the pedigree from founder to
descendant.

---

## 8. Additional Analyses

### 8.1 Affected sib-pair analysis

For pairs of affected siblings, GeneHunter estimates the IBD sharing
proportions (z0, z1, z2) -- the probability that the pair shares 0, 1,
or 2 alleles identical by descent:

For each inheritance vector v with posterior probability p(v):
- If the siblings' allele sources are all distinct: z0 += p(v)
- If they share exactly one allele source: z1 += p(v)
- If they share both allele sources: z2 += p(v)

Under the null hypothesis of no linkage, E[z0] = 0.25, E[z1] = 0.50,
E[z2] = 0.25 for full siblings.  Excess sharing (elevated z1 and z2)
indicates linkage.

### 8.2 Transmission disequilibrium test (TDT)

The TDT tests for both linkage and association by comparing the number
of times a particular allele is transmitted versus not transmitted from
heterozygous parents to affected offspring:

    chi^2 = (T - U)^2 / (T + U)

where T = number of transmissions and U = number of non-transmissions.

GeneHunter extends this to multi-locus haplotype TDT (2-5 loci) and
provides permutation-based significance testing.

### 8.3 Variance-components QTL mapping

For quantitative traits, GeneHunter fits a variance-components model
where the trait variance is decomposed into:

    Var(Y) = sigma^2_a + sigma^2_d + sigma^2_e

- sigma^2_a: additive genetic variance due to the QTL
- sigma^2_d: dominance genetic variance
- sigma^2_e: residual (environmental + polygenic) variance

The covariance between relatives is modelled as a function of their IBD
sharing probabilities, which are estimated from the HMM posteriors.
Maximum-likelihood estimation yields a LOD score at each position.

---

## 9. Computational Complexity

### 9.1 Time complexity

| Operation | Cost |
|---|---|
| Emission per marker | O(N) with maskTest pruning |
| Transition (butterfly) | O(b * N) where b = 2n bits |
| Forward-backward | O(M * b * N) for M markers |
| Viterbi | O(M * b * N) |
| Full scan | O(F * M * b * N) for F families |

where N = 2^b = 2^(2n) is the number of states.

### 9.2 Space complexity

GeneHunter stores the full forward and backward vectors at each marker:
O(M * N).  For 10 bits (32 non-founders), N = 1024; for 16 bits (8
non-founders), N = 65536.

### 9.3 Practical limits

The exponential growth of the state space limits GeneHunter to pedigrees
with at most about 16 non-founder meioses (max_bits = 16 by default,
expandable to ~24).  Larger pedigrees must be trimmed by removing
uninformative individuals.

For large-family designs (e.g., hundreds of haploid progeny from a
cross), the Lander-Green algorithm is inappropriate.  Instead, each
individual can be analysed independently with a 2-state HMM, reducing
the complexity to O(N_progeny * M).  The `gh_haploid_hmm()` function in
this package implements this approach.

---

## 10. Summary of Key Algorithms

| Problem | Method | Key Idea |
|---|---|---|
| Multipoint likelihood | Forward-backward on inheritance vectors | Butterfly transition exploits meiotic independence |
| Parametric linkage | LOD score from HMM posteriors | Compare linked vs unlinked likelihood |
| Non-parametric linkage | NPL score (S_pairs or S_all) | Score allele sharing without disease model |
| Genetic heterogeneity | HLOD with alpha estimation | Allow fraction of families unlinked |
| Haplotype reconstruction | Viterbi algorithm | Most likely inheritance path |
| Information content | Posterior variance reduction | How much markers constrain inheritance |
| IBD estimation | Posterior allele source identity | Trace sharing through posteriors |
| QTL mapping | Variance components + IBD | Model trait covariance from IBD |
| Large crosses | Per-individual 2-state HMM | Independent progeny, linear scaling |

---

## References

- Kruglyak L, Daly MJ, Reeve-Daly MP, Lander ES (1996). Parametric and
  nonparametric linkage analysis: a unified multipoint approach. *Am J Hum
  Genet* 58:1347-1363.

- Lander ES, Green P (1987). Construction of multilocus genetic linkage
  maps in humans. *PNAS* 84:2363-2367.

- Whittemore AS, Halpern J (1994). A class of tests for linkage using
  affected pedigree members. *Biometrics* 50:118-127.

- Haldane JBS (1919). The combination of linkage values, and the
  calculation of distances between the loci of linked factors. *J Genet*
  8:299-309.

- Kosambi DD (1944). The estimation of map distances from recombination
  values. *Ann Eugenics* 12:172-175.

- Haseman JK, Elston RC (1972). The investigation of linkage between a
  quantitative trait and a marker locus. *Behav Genet* 2:3-19.
