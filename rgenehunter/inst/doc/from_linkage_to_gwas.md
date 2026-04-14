# From Linkage to GWAS: GeneHunter's Legacy in Modern Genetics

*How family-based linkage mapping gave way to genome-wide association
studies, and the conceptual threads that connect GeneHunter's algorithms
to contemporary computational quantitative genetics.*

---

## 1. The Arc of Gene Mapping

The history of human gene mapping is, roughly, a story told in three
acts:

1. **Linkage mapping (1980--2005):** collect large families, genotype
   hundreds of microsatellite markers, find chromosomal regions that
   co-segregate with disease.
2. **Genome-wide association (2005--present):** genotype millions of SNPs
   in thousands of unrelated individuals, test each variant for
   statistical association with a trait.
3. **Post-GWAS biology (2015--present):** integrate GWAS hits with
   functional genomics, fine-mapping, polygenic scores, and causal
   inference.

GeneHunter sits squarely in the first act, but its intellectual DNA runs
through all three.  This document traces those threads.

---

## 2. The Linkage Era

### 2.1 What linkage mapping achieved

Between the mid-1980s and early 2000s, linkage analysis was the primary
tool for finding genes underlying Mendelian diseases.  The approach:

- Recruit large families segregating a disease.
- Genotype family members at a genome-wide panel of polymorphic markers
  (typically 300--400 microsatellites spaced ~10 cM apart).
- Test whether any marker region co-segregates with the disease status
  more often than expected by chance.
- Declare significance at LOD >= 3 (approximately p < 5 x 10^-5,
  adjusted for the genome-wide search).

Linkage mapping was spectacularly successful for monogenic disorders:
Huntington's disease (1983), cystic fibrosis (1989), BRCA1 (1994), and
hundreds more.  By the late 1990s, the positional cloning pipeline --
linkage to narrow the region, then physical mapping and sequencing to
find the gene -- was routine.

### 2.2 GeneHunter's specific contributions

Before GeneHunter, multipoint linkage analysis was either approximate
(LINKAGE used a different parameterisation that scaled poorly with
markers) or limited to small marker sets.  GeneHunter introduced:

- **Exact multipoint analysis** using the Lander-Green HMM, handling
  all markers simultaneously.
- **Unified parametric and non-parametric analysis** in a single
  framework -- the same forward-backward pass produces both LOD scores
  and NPL statistics.
- **Information content mapping**, which quantified for the first time
  how much of the inheritance information the markers actually captured
  at each position.
- **Practical haplotype reconstruction** via the Viterbi algorithm on
  the inheritance vector HMM.

The software was widely adopted.  By one count, the 1996 paper was cited
over 4,500 times.

### 2.3 The limits of linkage

Despite its successes, linkage mapping had fundamental limitations:

**Resolution.**  Linkage localises genes to broad regions (typically
5--20 cM, or 5--20 Mb).  Within families, there are simply not enough
meioses to narrow the signal further.  The 2^(2n) state space of the
Lander-Green algorithm limits analysis to moderate-sized pedigrees,
capping the total information.

**Power for complex traits.**  For diseases influenced by many genes of
small effect -- diabetes, heart disease, schizophrenia -- no single
locus produces a LOD score above 3 in a feasibly-sized family study.
The linkage era's most painful lesson was the decade-long effort to find
"the genes for" common diseases through family studies, which largely
failed.

**Ascertainment.**  Large multi-generational families segregating a
clear phenotype are rare for most traits.  Population-based designs are
far easier to scale.

These limitations motivated the shift to association studies.

---

## 3. The Transition

### 3.1 The conceptual leap: from co-segregation to co-occurrence

Linkage and association test different things:

| | Linkage | Association |
|---|---|---|
| **Unit of analysis** | Family | Population |
| **Signal** | Co-segregation of a region with disease within a family | Co-occurrence of an allele with disease across the population |
| **Resolution** | ~10 cM (millions of bases) | ~10 kb (linkage disequilibrium block) |
| **Power** | High for rare, penetrant variants | High for common variants of small effect |
| **Markers needed** | Hundreds (microsatellites) | Millions (SNPs) |

The transition was enabled by technology (SNP arrays, then sequencing)
and by the recognition that common diseases are influenced by many
common variants of small effect (the "common disease, common variant"
hypothesis).

### 3.2 What had to change

Several conceptual and methodological shifts were required:

**From inheritance vectors to linkage disequilibrium.**  In families,
the HMM hidden state tracks which parental chromosome was inherited.  In
populations, the analogous concept is the *haplotype background* -- which
ancestral chromosome segment a person carries, as revealed by patterns
of linkage disequilibrium (LD).  The idea is the same (nearby loci
co-travel), but the timescale shifts from one generation to thousands.

**From parametric models to agnostic scans.**  GeneHunter's LOD score
required specifying a disease model.  GWAS tests each SNP marginally,
without assuming a genetic model.  Interestingly, GeneHunter's NPL score
was already model-free -- it tested for excess allele sharing without
specifying penetrance.  This non-parametric philosophy prefigured the
GWAS approach.

**From rare families to large cohorts.**  Linkage required carefully
phenotyped families; GWAS requires large, minimally phenotyped cohorts.
The UK Biobank (500,000 individuals) is the apotheosis of this shift.

**From significance to prediction.**  Linkage mapped genes one at a
time.  Modern quantitative genetics aggregates effects across the genome
into polygenic scores, a fundamentally different goal.

### 3.3 The bridge: family-based association tests

The transition was not abrupt.  Family-based association tests like the
TDT (which GeneHunter implemented) occupied the middle ground:

- They used family data (like linkage).
- They tested specific alleles (like association).
- They were robust to population stratification (an advantage over
  case-control GWAS).

GeneHunter's multi-locus TDT (testing haplotype transmission) was a
direct precursor to haplotype-based association methods that became
important in early GWAS.

---

## 4. GeneHunter's Conceptual Legacy

Although GeneHunter is rarely run today, its core ideas pervade modern
computational genetics.  The following sections trace specific conceptual
components from GeneHunter into contemporary methods.

### 4.1 Hidden Markov Models on genomes

**In GeneHunter:**  The Lander-Green algorithm models inheritance as an
HMM where hidden states are inheritance vectors and transitions are
recombination events.

**In modern genetics:**  HMMs on genomes are now ubiquitous:

- **Genotype imputation** (IMPUTE, Beagle, Minimac).  The hidden state
  is the haplotype an individual carries at each position, drawn from a
  reference panel.  The transition models historical recombination.  The
  emission models genotyping error.  The forward-backward algorithm
  produces posterior allele probabilities -- exactly as in GeneHunter,
  but the state space is a panel of reference haplotypes rather than
  inheritance vectors.

- **Phasing** (SHAPEIT, Eagle).  Determines which alleles are on the
  same chromosome.  Uses an HMM where the hidden state is a pair of
  reference haplotypes, with transitions at recombination points.  The
  butterfly optimisation from GeneHunter appears here as well: Eagle2
  (Loh et al., 2016) uses a related factorisation to speed its HMM.

- **Local ancestry inference** (RFMix, LAMP).  In admixed populations,
  the hidden state at each position is which ancestral population
  contributed that segment.  Transitions are ancestry switches
  (analogous to recombination in the inheritance vector HMM).

- **IBD segment detection** (GERMLINE, hap-IBD, iLASH).  Identifies
  chromosome segments shared identical-by-descent between individuals.
  This is the population-scale extension of GeneHunter's IBD
  computation, applied to millions of pairs.

The conceptual chain is direct: GeneHunter demonstrated that exact
probabilistic inference on a genome-scale HMM was both tractable and
powerful.  Every subsequent genomic HMM method builds on that insight.

### 4.2 The inheritance vector and the Li-Stephens model

GeneHunter's HMM has a specific state space: all possible inheritance
patterns in a known pedigree.  In 2003, Li and Stephens introduced a
different HMM for population genetics, where the hidden state is which
haplotype in a panel the focal individual's chromosome "copies" at each
position.  The Li-Stephens model is, in a sense, the population-genetic
analogue of the Lander-Green model:

| | Lander-Green | Li-Stephens |
|---|---|---|
| **Hidden state** | Inheritance vector in a pedigree | Copying state from a haplotype panel |
| **Transition** | Recombination in one generation | Recombination over many generations |
| **Emission** | Genotype given inheritance pattern | Allele given copied haplotype (with mutation) |
| **State space** | 2^(2n) for n non-founders | K reference haplotypes |

The Li-Stephens model underlies most modern imputation and phasing
methods.  Its transition model (a mutation-like switch between reference
haplotypes) plays the same role as recombination in the Lander-Green
model.

### 4.3 Information content and imputation quality (r-squared)

**In GeneHunter:**  Information content at a position measures how much
the marker data constrains the inheritance pattern:

    IC = 1 - Var(score | data) / Var(score | null)

IC ranges from 0 (markers provide no information) to 1 (inheritance
completely determined).  It quantifies the fraction of the theoretical
linkage information that is actually extracted.

**In modern GWAS:**  Imputation quality (often denoted r^2 or INFO) measures
how well a variant's genotype is predicted from the surrounding data:

    r^2 = Var(E[g | data]) / Var(g)

This is conceptually identical to GeneHunter's information content --
both measure the fraction of genetic information recovered from
incomplete data.  When imputation r^2 is low, association tests lose
power, just as linkage tests lose power when GeneHunter's IC is low.

The practice of filtering GWAS results by INFO > 0.3 (or 0.8) is a
direct descendant of the practice of interpreting GeneHunter's
information content plots.

### 4.4 IBD sharing: from sib pairs to biobank-scale relatedness

**In GeneHunter:**  IBD sharing probabilities (z0, z1, z2) between
relative pairs are computed from the posterior distribution over
inheritance vectors.  These are used for affected sib-pair linkage
analysis and QTL mapping.

**In modern genetics:**  IBD estimation has scaled from family studies
to entire biobanks:

- **Relatedness estimation** in GWAS (KING, PLINK) identifies
  cryptic relatives in supposedly unrelated samples.  The underlying
  computation -- estimating the fraction of the genome shared IBD --
  is the same as GeneHunter's z0/z1/z2 estimation, applied genome-wide.

- **IBD-based association** (IBDNe, TRIBES) uses long shared segments
  to detect recent selection or map disease genes in isolated
  populations.

- **Genetic relationship matrices** (GRMs) in mixed-model GWAS (GCTA,
  BOLT-LMM) use genome-wide allele sharing as a proxy for relatedness.
  The GRM entry between individuals i and j is a population-scale
  analogue of GeneHunter's IBD estimator.

### 4.5 Variance components: from family QTL mapping to GCTA

**In GeneHunter:**  The variance-components QTL analysis decomposes
phenotypic variance as:

    Var(Y) = sigma^2_a + sigma^2_d + sigma^2_e

where sigma^2_a is the additive QTL variance, estimated by modelling
the covariance between relatives as a function of their IBD sharing at
the test locus.

**In modern genetics:**  GCTA (Yang et al., 2011) and related methods
use the same variance-components framework, but replace family-based IBD
with genome-wide SNP-based relatedness:

    Var(Y) = sigma^2_g + sigma^2_e

    Cov(Y_i, Y_j) = sigma^2_g * GRM_ij

The mathematical framework is identical -- a linear mixed model with a
genetic covariance structure.  What changed is the source of the
relatedness matrix: GeneHunter computed it from HMM posteriors in known
families; GCTA computes it from SNP genotypes in populations.

This line of descent continues through:
- **BOLT-LMM** and **REGENIE** for efficient mixed-model GWAS.
- **LD score regression** for partitioning heritability.
- **Genomic prediction** in agriculture and human risk scores.

### 4.6 The butterfly and fast algorithms for structured matrices

**In GeneHunter:**  The butterfly optimisation reduces the HMM
transition cost from O(N^2) to O(b*N) by exploiting the product
structure of the transition matrix (independent per-meiosis
recombination).

**In modern genetics:**  The insight that structured genetic matrices
admit fast algorithms appears repeatedly:

- **Fast GRM computation** exploits the fact that the genetic
  relationship matrix is a product of the genotype matrix with its
  transpose, enabling O(n*m) computation for n individuals and m SNPs.

- **Haseman-Elston regression** (which GeneHunter implemented for QTL
  mapping) was rediscovered as a fast alternative to mixed-model REML
  for heritability estimation.

- **Low-rank approximations** in BOLT-LMM and SAIGE exploit the
  spectral structure of the GRM to reduce mixed-model GWAS from O(n^3)
  to roughly O(n*m).

The general principle -- that genetic data has exploitable mathematical
structure -- was demonstrated concretely by GeneHunter's butterfly and
has motivated a generation of algorithmic work.

### 4.7 Non-parametric testing: from NPL to permutation-based GWAS

**In GeneHunter:**  The NPL score tests for linkage without specifying
a disease model.  It computes the expected allele-sharing score under
the HMM posterior and compares to the null distribution.  This was
motivated by the recognition that misspecifying the genetic model could
destroy power.

**In modern genetics:**  The same model-free philosophy drives:

- **Permutation testing** in GWAS and gene-set analysis (where the
  null distribution is derived empirically).
- **Burden tests and SKAT** for rare-variant association, which
  aggregate variant effects without specifying effect sizes.
- **LDSC intercept** as a test for confounding, which is agnostic to
  the genetic architecture.

The broader lesson: robust, non-parametric methods that make minimal
assumptions about the genetic architecture are often preferable to
parametric models that may be wrong.

---

## 5. What GWAS Does Not Inherit from Linkage

Not everything carried over.  Several aspects of the linkage framework
were abandoned or radically reworked:

### 5.1 Family structure

Linkage fundamentally requires family data.  GWAS works primarily with
unrelated individuals.  The entire machinery of pedigree peeling,
inheritance vectors, and nuclear family likelihood calculations has no
direct analogue in standard GWAS.

### 5.2 Penetrance models

GeneHunter's parametric LOD score required specifying penetrance
(probability of disease given genotype).  GWAS estimates effect sizes
from the data and does not require prior specification of genetic
architecture.

### 5.3 Map resolution

Linkage resolution is limited by the number of meioses in the pedigree
(typically tens).  GWAS resolution is limited by LD patterns shaped by
thousands of generations of recombination, giving orders-of-magnitude
finer mapping.

### 5.4 The Lander-Green state space

The 2^(2n) state space of inheritance vectors is specific to known
pedigrees.  Population-based methods replace this with state spaces over
haplotype panels (Li-Stephens) or with non-HMM approaches entirely
(regression).

---

## 6. The Modern Synthesis

Contemporary computational quantitative genetics sits at the
intersection of several traditions, and GeneHunter's contributions are
woven throughout:

```
                    GeneHunter (1996)
                    /       |        \
                   /        |         \
        HMM on          Variance       IBD/allele
        genomes         components     sharing
           |                |              |
     Li-Stephens      GCTA (2011)     KING, GRM
      model (2003)         |              |
           |          BOLT-LMM (2015)     |
     Imputation,           |              |
     Phasing         LD score regression  |
     (IMPUTE,              |              |
      Beagle,        Polygenic scores     |
      Eagle)               |              |
           \               |             /
            \              |            /
             Modern GWAS infrastructure
```

The core ideas -- probabilistic inference on genomes, variance
decomposition, identity-by-descent, structured-matrix algorithms,
non-parametric testing -- are as relevant as ever.  They have simply been
re-implemented at population scale.

---

## 7. Lessons for the Next Transition

As genetics moves toward whole-genome sequencing, biobank-scale data,
and integration with molecular phenotypes, several of GeneHunter's
lessons remain instructive:

**Exact methods matter.**  GeneHunter's insistence on exact (not
approximate) multipoint analysis set a standard.  Approximate methods
are necessary at scale, but understanding the exact solution disciplines
the approximation.

**Unify related analyses.**  GeneHunter computed parametric LOD, NPL,
information content, and haplotypes from a single forward-backward pass.
Modern methods that unify related tasks (e.g., joint imputation and
phasing, or joint association and fine-mapping) gain efficiency and
coherence from the same principle.

**Information content is fundamental.**  Quantifying how much of the
genetic signal is actually captured by the data -- whether expressed as
GeneHunter's IC or imputation r^2 -- prevents over-interpretation and
guides study design.

**Exploit mathematical structure.**  The butterfly transform was not
just a speed trick; it reflected a deep property of genetic inheritance
(independence across meioses).  The most impactful computational
advances in genetics have similarly exploited the mathematical structure
of genetic data (LD structure, low-rank GRMs, sparse haplotype sharing).

**Make the HMM explicit.**  When GeneHunter made the HMM the central
organising abstraction, it clarified what was being computed and why.
As methods grow more complex, maintaining explicit probabilistic models
-- even when the final implementation uses approximations -- remains
essential for interpretability and correctness.

---

## References

- Kruglyak L, Daly MJ, Reeve-Daly MP, Lander ES (1996). Parametric and
  nonparametric linkage analysis: a unified multipoint approach. *Am J
  Hum Genet* 58:1347-1363.

- Lander ES, Green P (1987). Construction of multilocus genetic linkage
  maps in humans. *PNAS* 84:2363-2367.

- Li N, Stephens M (2003). Modeling linkage disequilibrium and
  identifying recombination hotspots using single-nucleotide polymorphism
  data. *Genetics* 165:2213-2233.

- Marchini J, Howie B, Myers S, McVean G, Donnelly P (2007). A new
  multipoint method for genome-wide association studies by imputation of
  genotypes. *Nat Genet* 39:906-913.

- Browning SR, Browning BL (2007). Rapid and accurate haplotype phasing
  and missing-data inference for whole-genome association studies by use
  of localized haplotype clustering. *Am J Hum Genet* 81:1084-1097.

- Loh PR, Danecek P, Palamara PF, et al. (2016). Reference-based
  phasing using the Haplotype Reference Consortium panel. *Nat Genet*
  48:1443-1448.

- Yang J, Lee SH, Goddard ME, Visscher PM (2011). GCTA: a tool for
  genome-wide complex trait analysis. *Am J Hum Genet* 88:76-82.

- Loh PR, Tucker G, Bulik-Sullivan BK, et al. (2015). Efficient
  Bayesian mixed-model analysis increases association power in large
  cohorts. *Nat Genet* 47:284-290.

- Bulik-Sullivan BK, Loh PR, Finucane HK, et al. (2015). LD score
  regression distinguishes confounding from polygenicity in genome-wide
  association studies. *Nat Genet* 47:291-295.

- Spielman RS, McGinnis RE, Ewens WJ (1993). Transmission test for
  linkage disequilibrium: the insulin gene region and insulin-dependent
  diabetes mellitus (IDDM). *Am J Hum Genet* 52:506-516.

- Haseman JK, Elston RC (1972). The investigation of linkage between
  a quantitative trait and a marker locus. *Behav Genet* 2:3-19.
