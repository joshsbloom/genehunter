# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

GeneHunter 2.1_r2 is a genetic linkage analysis program (Whitehead Institute, 1996-2001) for multipoint inheritance analysis using LOD scores and NPL statistics. It is a self-contained C application (~30K lines across 27 source files) with no third-party dependencies beyond the standard C math library.

## Build

All source is under `cgenehunter/GH-V2.1_r2/`. From that directory:

```bash
make        # builds the `gh` executable
make clean  # removes .o files and rebuilds
```

The Makefile defaults to Linux (`SYS= -D_SYS_OSF`) with `gcc`. For Solaris, edit line 6 to use `-D_SYS_SOLARIS`. The build suppresses many legacy C warnings via `-Wno-*` flags.

There is no test suite. Validation is done by running `gh` interactively against the sample data files (`linkloci.dat`, `linkped.pre`).

## Architecture

### Source layout (under `cgenehunter/GH-V2.1_r2/`)

- **`src/`** — 18 C source files: core analysis algorithms
- **`ansilib/`** — 9 C source files: cross-platform utility library (shell, memory, I/O, strings, math) borrowed from MAPMAKER

### Central header

**`src/npl.h`** defines all global state: the `LOCUS_INFO`, `PHENOTYPE_INFO`, `PED_MEMBER` structs, and global arrays (`famtree[]`, `locus[]`, `phenotype[]`, `map_order[]`, `map_distance[]`).

### Key modules

| File | Role |
|---|---|
| `src/ghmain.c` | Entry point, shell init, command registration |
| `src/finalprep.c` | Pedigree loading, inheritance vectors, haplotype reconstruction |
| `src/newcombo.c` | Likelihood calculations, statistical scoring, Fourier transform speedups |
| `src/newcmds.c` | User-facing commands (analysis config, output options) |
| `src/pair_analysis.c` | Sibling pair analyses (exclusion mapping, variance components, Haseman-Elston) |
| `src/tdtprep.c` | Transmission Disequilibrium Test setup and analysis |
| `src/varcom.c` | Variance components via EM algorithm |
| `src/draw.c` | PostScript pedigree visualization |
| `src/locprep.c` | Marker data file parsing (LINKAGE format) |

### Interactive shell

`gh` runs as an interactive shell (implemented in `ansilib/shell.c`). Commands like `load markers`, `scan pedigrees`, `use`, `analysis`, `haplotype`, `tdt`, etc. are registered in `ghmain.c` and dispatched to their respective modules.

### Environment

The `GH_DIR` environment variable tells `gh` where to find `gh.help` and `gh.ps`. If unset, it defaults to the current directory.

## rgenehunter R Package

`rgenehunter/` contains an R package (v0.1.0, author: Jonathan Bloom) that wraps GeneHunter with a modern R interface. No external R package dependencies beyond base R.

### Build / Install

```bash
R CMD INSTALL rgenehunter/
```

The package includes its own compiled C code (`src/`) and also needs the `gh` binary. `gh_find()` searches: user option `rgenehunter.gh_path` → bundled copy → `gh_genehunter` on PATH → common install locations.

### Package layout

| Directory | Contents |
|---|---|
| `R/` | 11 source files: engine, formats, scan, hmm, haploid_hmm, tdt, qtl, sibpair, plot, zzz |
| `src/` | `lander_green.c` (Lander-Green HMM), `haploid_hmm.c` (haploid HMM), `init.c` (R registration) |
| `man/` | 27 roxygen2-generated .Rd files |
| `tests/testthat/` | Unit tests for format conversions and I/O round-trips |
| `inst/extdata/` | Sample LINKAGE files (`linkloci.dat`, `linkped.pre`) |
| `inst/doc/` | Algorithm docs: `butterfly_transform.md`, `genehunter_algorithms.md`, `from_linkage_to_gwas.md` |

### Key R functions

**Analysis** — `gh_scan()` (multipoint LOD + NPL), `gh_single_point()`, `gh_tdt()`, `gh_estimate()` (sib-pair IBD), `gh_exclude()` (exclusion mapping), `gh_haseman_elston()`, `gh_variance_components()`, `gh_nonparametric_qtl()`, `gh_dump_ibd()`, `gh_hmm()`, `gh_haploid_hmm()`, `gh_simulate_cross()`.

**Data constructors** — `gh_marker()`, `gh_disease_model()`, `gh_map()`.

**LINKAGE I/O** — `read_locus_file()`, `write_locus_file()`, `read_pedigree_file()`, `write_pedigree_file()`.

**Utilities** — `gh_find()`, `gh_run()`, `cm_to_theta()`, `theta_to_cm()`.

S3 `plot()`, `print()`, and `summary()` methods are defined for `gh_scan`, `gh_hmm`, `gh_haploid_hmm`, and `gh_tdt` objects.

### C integration

The two native C functions use R's `.Call()` interface:

- **`C_lander_green`** — Full Lander-Green HMM: inheritance vectors, founder allele enumeration, butterfly/Walsh-Hadamard transforms for O(b·2^b) complexity, forward/backward/Viterbi.
- **`C_haploid_hmm`** — 2-state HMM for haploid progeny tracking parental haplotype origin; supports genotyping errors, missing data, and EM for recombination fraction estimation.

### How it drives GeneHunter

Most analysis functions (`gh_scan`, `gh_tdt`, etc.) work by: writing R data to temporary LINKAGE-format files → invoking the `gh` binary via `gh_run()` with a scripted command sequence on stdin → parsing the text output back into R data structures.
