.onLoad <- function(libname, pkgname) {
  # Set default options if not already set
  op <- options()
  defaults <- list(rgenehunter.gh_path = NULL)
  toset <- !(names(defaults) %in% names(op))
  if (any(toset)) options(defaults[toset])

  invisible()
}

.onAttach <- function(libname, pkgname) {
  tryCatch({
    gh <- gh_find()
    packageStartupMessage(
      "rgenehunter: using GeneHunter at ", gh
    )
  }, error = function(e) {
    packageStartupMessage(
      "rgenehunter: GeneHunter binary not found. ",
      "Set options(rgenehunter.gh_path = '/path/to/gh')."
    )
  })
}
