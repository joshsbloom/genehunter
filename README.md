# GeneHunter

This repository contains [GeneHunter 2.1_r2](http://www.broadinstitute.org/ftp/distribution/software/genehunter/) (Kruglyak et al., 1996) patched to compile on modern systems, along with R and Python wrapper packages that provide a programmatic interface to the tool.

GeneHunter performs multipoint linkage analysis in human genetics using the Lander-Green Hidden Markov Model algorithm. It computes LOD scores, non-parametric linkage (NPL) statistics, haplotype reconstructions, transmission disequilibrium tests, and variance-components QTL mapping.

## Repository layout

```
genehunter/
  cgenehunter/          Original C source (patched) + tarball
    GH-V2.1_r2/           Patched source tree; run `make` to build the `gh` binary
    gh-v2_1_r2.tar.gz     Original upstream tarball for reference
  rgenehunter/          R package wrapping GeneHunter
  pygenehunter/         Python package wrapping GeneHunter
  test/                 Cross-language test scripts (haploid HMM, QTL scans)
```

## Patches to the C code

The original GeneHunter 2.1_r2 (Whitehead Institute, 1996-2001) targeted SunOS, DEC Alpha, and Solaris. Several changes were needed to compile on modern Linux and macOS with GCC 10+ and Clang:

**Makefile** -- added compiler flags for modern C strictness:
- `-fcommon`: restores legacy behavior for multiply-defined globals (GCC 10+ defaults to `-fno-common`)
- `-Wno-implicit-function-declaration`, `-Wno-implicit-int`, `-Wno-deprecated-non-prototype`, `-Wno-incompatible-function-pointer-types`, `-Wno-format`, `-Wno-return-type`: suppress warnings from K&R-style C that is now flagged as errors

**ansilib/system.h** -- platform compatibility:
- macOS `fgetln` conflict: the MAPMAKER utility library defines `fgetln()` which collides with macOS's libc; resolved via `#define fgetln gh_fgetln` under `__APPLE__`
- macOS `malloc.h`: guarded with `#ifndef __APPLE__` (macOS provides `malloc` via `stdlib.h`)
- `send` macro conflict: renamed to avoid collision with socket headers

**src/pslib.c** -- replaced `#include <malloc.h>` with `#include <stdlib.h>` (standard C)

**src/varcom.c** -- renamed `fmax()` to `gh_fmax()` to avoid collision with the C99 standard library function

No algorithmic changes were made. The patched code produces identical results to the original.

## Building

```bash
cd cgenehunter/GH-V2.1_r2
make          # produces the `gh` executable
```

Requires `gcc` and the standard C math library. The default platform is Linux (`-D_SYS_OSF`). For Solaris, edit line 6 of the Makefile to use `-D_SYS_SOLARIS`.

## R and Python wrappers

Both packages provide the same two categories of functionality:

### 1. GeneHunter CLI wrappers (require `gh` binary)

Programmatic access to GeneHunter's interactive shell commands. Each function composes a sequence of GH commands, pipes them to the `gh` binary via subprocess, and parses the text output into structured data.

| Function | GH command | Description |
|---|---|---|
| `gh_scan()` | `scan pedigrees`, `total stat` | Multipoint LOD + NPL linkage scan |
| `gh_single_point()` | `single point on`, `scan pedigrees` | Marker-by-marker linkage analysis |
| `gh_tdt()` | `tdt`, `perm1`/`perm2` | Transmission disequilibrium test (incl. one-parent and quantitative modes) |
| `gh_pexcess()` | `pexcess1`/`pexcess2`/`pexcess3` | P-excess LD test for multi-locus haplotypes |
| `gh_haseman_elston()` | `haseman elston` | Sib-pair QTL regression |
| `gh_variance_components()` | `variance components` | Full variance-components QTL analysis |
| `gh_ml_variance()` | `ml variance` | ML variance estimation per IBD state |
| `gh_no_dom_var()` | `no dom var` | Restricted VC model (no dominance variance) |
| `gh_nonparametric_qtl()` | `nonparametric` | Rank-based nonparametric QTL test |
| `gh_estimate()` | `estimate` | Affected sib-pair IBD estimation |
| `gh_exclude()` | `exclude` | Exclusion mapping |
| `gh_dump_ibd()` | `dump ibd on` | Per-pair IBD sharing probabilities |
| `gh_haplotypes()` | `haplotype on` | Haplotype reconstruction |
| `gh_simulate_null()` | `simulate` | Null NPL distribution via simulation |

### 2. New analysis functions (no `gh` binary needed)

These reimplement and extend GeneHunter's core Lander-Green algorithm, exposing the full HMM posterior over inheritance vectors at every marker. GeneHunter's CLI only outputs summary statistics (LOD, NPL, information content) -- these functions give access to the underlying probability distributions, enabling analyses that the original tool could not perform directly.

| Function | Description |
|---|---|
| `gh_hmm()` | Lander-Green HMM for diploid pedigrees: full forward-backward posteriors + Viterbi path |
| `gh_haploid_hmm()` | 2-state HMM for haploid progeny (yeast spores, plant gametes) with EM |
| `gh_simulate_cross()` | Simulate haploid cross data with recombination, errors, and missingness |
| `gh_genotype_probs()` | Per-individual diploid genotype probabilities from HMM posteriors |
| `gh_ibd_states()` | P(IBD=0,1,2) between two individuals at each marker |
| `gh_decode_iv()` | Decode inheritance vector to founder allele assignments |

Implementation: the R package uses C extensions (`.Call()` interface) for the HMM algorithms; the Python package uses pure NumPy reimplementations of the same algorithms.

### Data format utilities

Both packages read and write LINKAGE-format locus and pedigree files and provide Kosambi/Haldane map function conversions.

### Format converters (modern -> LINKAGE)

GeneHunter only reads the 1996 LINKAGE format.  Both packages include converters that produce LINKAGE locus + pedigree files from common modern formats, allowing you to run GeneHunter on contemporary sequencing or genotyping data without external tools:

| Function | Description |
|---|---|
| `plink_bed_to_linkage()` | PLINK BED/BIM/FAM -> LINKAGE (reads 2-bit BED directly) |
| `plink_ped_to_linkage()` | PLINK PED/MAP (text) -> LINKAGE, with per-marker A/C/G/T -> 1/2 recoding |
| `vcf_to_linkage()` | VCF (or VCF.gz) -> LINKAGE.  Requires external pedigree info (FAM file or dict) since VCF lacks family structure. |

Allele frequencies are computed from the data; inter-marker distances use the genetic map column when present, falling back to `mb_to_cm * physical_distance`.

## Installing the wrappers

**R:**
```bash
R CMD INSTALL rgenehunter
```
```r
options(rgenehunter.gh_path = "cgenehunter/GH-V2.1_r2/gh")
```

**Python:**
```bash
pip install ./pygenehunter
```
```bash
export PYGENEHUNTER_GH_PATH=cgenehunter/GH-V2.1_r2/gh
```

## References

Kruglyak L, Daly MJ, Reeve-Daly MP, Lander ES (1996). Parametric and nonparametric linkage analysis: a unified multipoint approach. *Am J Hum Genet* 58:1347-1363.
