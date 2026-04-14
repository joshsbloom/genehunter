#' @keywords internal
"_PACKAGE"

#' rgenehunter: R Interface to the GeneHunter Linkage Analysis Software
#'
#' Provides a modern R interface to GeneHunter (Kruglyak, Daly, Reeve-Daly,
#' and Lander, 1996), a program for complete multipoint linkage analysis.
#' GeneHunter performs:
#'
#' - **Multipoint linkage analysis** (parametric LOD scores and
#'   non-parametric NPL statistics)
#' - **Single-point analysis** (marker-by-marker)
#' - **Haplotype reconstruction**
#' - **Information content mapping**
#' - **Transmission disequilibrium testing** (TDT, multi-locus TDT)
#' - **Affected sib-pair analysis** (IBD estimation and exclusion mapping)
#' - **Quantitative trait linkage** (Haseman-Elston regression,
#'   variance-components analysis)
#'
#' @section Getting started:
#'
#' 1. Ensure the GeneHunter `gh` binary is compiled and accessible.
#'    Set its location with `options(rgenehunter.gh_path = "/path/to/gh")`.
#' 2. Load marker data and pedigree files, then run an analysis:
#'
#' ```r
#' locus <- system.file("extdata", "linkloci.dat", package = "rgenehunter")
#' ped <- system.file("extdata", "linkped.pre", package = "rgenehunter")
#' res <- gh_scan(locus, ped)
#' plot(res)
#' ```
#'
#' @section Key functions:
#'
#' \describe{
#'   \item{[gh_scan()]}{Multipoint linkage scan (LOD + NPL)}
#'   \item{[gh_single_point()]}{Single-point linkage analysis}
#'   \item{[gh_tdt()]}{Transmission disequilibrium test}
#'   \item{[gh_estimate()]}{Affected sib-pair IBD estimation}
#'   \item{[gh_exclude()]}{Exclusion mapping}
#'   \item{[gh_haseman_elston()]}{Haseman-Elston QTL regression}
#'   \item{[gh_variance_components()]}{Variance-components QTL analysis}
#'   \item{[gh_marker()], [gh_disease_model()], [gh_map()]}{Data constructors}
#'   \item{[read_locus_file()], [read_pedigree_file()]}{File readers}
#'   \item{[write_locus_file()], [write_pedigree_file()]}{File writers}
#' }
#'
#' @references
#' Kruglyak L, Daly MJ, Reeve-Daly MP, Lander ES (1996).
#' Parametric and nonparametric linkage analysis: a unified multipoint
#' approach. *American Journal of Human Genetics*, 58(6):1347--1363.
#'
#' @name rgenehunter-package
NULL
