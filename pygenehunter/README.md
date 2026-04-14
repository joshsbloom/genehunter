# pygenehunter

Python interface to [GeneHunter 2.1_r2](http://www.broadinstitute.org/ftp/distribution/software/genehunter/) for genetic linkage analysis.

## Install

```bash
# Build the GeneHunter binary first
# (cd ../cgenehunter/GH-V2.1_r2 && make)

pip install .
```

The package needs the `gh` binary for CLI wrapper functions. Set its location with:

```bash
export PYGENEHUNTER_GH_PATH=/path/to/gh
```

or pass `gh_path=` to any function that needs it.

## API overview

### GeneHunter CLI wrappers

These functions drive the `gh` binary via subprocess -- they compose GeneHunter shell commands, pipe them to `gh`, and parse the text output.

| Function | GH command | Description |
|---|---|---|
| `gh_scan()` | `scan pedigrees`, `total stat` | Multipoint LOD + NPL linkage scan |
| `gh_single_point()` | `single point on`, `scan pedigrees` | Marker-by-marker linkage analysis |
| `gh_tdt()` | `tdt`, `tdt2`--`tdt5`, `perm1`/`perm2` | Transmission disequilibrium test |
| `gh_haseman_elston()` | `haseman elston` | Sib-pair QTL regression |
| `gh_variance_components()` | `variance components` | Variance-components QTL (polygenic + QTL + dominance) |
| `gh_nonparametric_qtl()` | `nonparametric` | Rank-based nonparametric QTL test |
| `gh_ml_variance()` | `ml variance` | ML variance estimation per IBD state |
| `gh_no_dom_var()` | `no dom var` | Restricted VC model (no dominance) |
| `gh_estimate()` | `estimate` | Affected sib-pair IBD estimation |
| `gh_exclude()` | `exclude` | Exclusion mapping |
| `gh_dump_ibd()` | `dump ibd on` | Per-pair IBD sharing probabilities |
| `gh_pexcess()` | `pexcess1`/`pexcess2`/`pexcess3` | P-excess LD test (1--3 locus haplotypes) |
| `gh_haplotypes()` | `haplotype on` | Haplotype reconstruction (Viterbi or max-prob) |
| `gh_simulate_null()` | `simulate` | Null NPL distribution via simulation |
| `gh_run()` | *(raw passthrough)* | Send arbitrary commands to `gh` |
| `gh_find()` | -- | Locate the `gh` binary on disk |

The `gh_tdt()` function also accepts `one_parent=True` (GH command `one parent tdt on`) and `quantitative=True` (GH command `qtdt on`).

### New analysis functions (no GH CLI equivalent)

These are implemented in pure Python + NumPy and do not require the `gh` binary. They expose the full HMM posterior -- every inheritance vector probability at every marker -- which GeneHunter's CLI never offered directly (it only outputs summary statistics like LOD, NPL, and information content).

| Function | Description |
|---|---|
| `gh_hmm()` | Lander-Green HMM: forward-backward, Viterbi, full posterior over inheritance vectors. |
| `gh_haploid_hmm()` | 2-state HMM for haploid progeny (e.g. yeast spores) with EM for recombination fraction and phase estimation. |
| `gh_simulate_cross()` | Simulate haploid cross genotype data with errors and missingness. |
| `gh_genotype_probs()` | Per-individual diploid genotype probabilities derived from `gh_hmm()` posteriors. |
| `gh_ibd_states()` | P(IBD=0,1,2) between two individuals at each marker from `gh_hmm()` posteriors. |
| `gh_decode_iv()` | Decode an inheritance vector into founder allele source assignments. |

### Data format utilities

| Function | Description |
|---|---|
| `Marker`, `DiseaseModel`, `GeneticMap` | Dataclasses for genetic map definitions |
| `read_locus_file()` / `write_locus_file()` | LINKAGE locus file I/O |
| `read_pedigree_file()` / `write_pedigree_file()` | LINKAGE pedigree file I/O |
| `cm_to_theta()` / `theta_to_cm()` | Map function conversions (Kosambi or Haldane) |

### Format converters (modern -> LINKAGE)

GeneHunter only reads the 1996 LINKAGE format. These converters produce LINKAGE locus + pedigree files from common modern formats:

| Function | Description |
|---|---|
| `plink_bed_to_linkage()` | PLINK BED/BIM/FAM -> LINKAGE (reads 2-bit BED directly) |
| `plink_ped_to_linkage()` | PLINK PED/MAP (text) -> LINKAGE, with per-marker A/C/G/T -> 1/2 recoding |
| `vcf_to_linkage()` | VCF (or VCF.gz) -> LINKAGE. Requires a FAM file or pedigree dict (VCF lacks family structure). |

All converters compute allele frequencies from the data and derive inter-marker distances from genetic map (cM) columns when present, falling back to `mb_to_cm * physical_distance` otherwise. No external dependencies beyond numpy.

### Plotting (requires matplotlib)

```bash
pip install pygenehunter[plot]
```

| Function | Description |
|---|---|
| `plot_scan()` | LOD, NPL, and information content panels |
| `plot_hmm()` | Posterior entropy, top states, emission sparsity |
| `plot_haploid_hmm()` | Haplotype assignments, crossover map, theta, EM convergence |

## Quick start

```python
from pygenehunter import *

# Lander-Green HMM with full posterior (no gh binary needed)
hmm = gh_hmm("linkloci.dat", "linkped.pre")
probs = gh_genotype_probs(hmm, "20")

# Haploid cross HMM
sim = gh_simulate_cross(n_progeny=200, n_markers=50, theta=0.02)
fit = gh_haploid_hmm(sim["progeny"], sim["parent_geno"], phase_known=False)
print(fit)

# Linkage scan (requires gh binary)
res = gh_scan("linkloci.dat", "linkped.pre")
```

## Dependencies

- **Required:** numpy >= 1.22
- **Optional:** matplotlib >= 3.5 (for plotting)
- **Optional:** GeneHunter `gh` binary (for CLI wrapper functions only)
