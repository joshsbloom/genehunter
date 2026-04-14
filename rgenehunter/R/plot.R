#' Plot GeneHunter linkage scan results
#'
#' Produces diagnostic plots from a multipoint or single-point linkage scan.
#' By default all three panels (LOD score, NPL score, and information
#' content) are drawn.
#'
#' @param x A `gh_scan` object returned by [gh_scan()] or
#'   [gh_single_point()].
#' @param what Character vector specifying which panels to draw.  Any
#'   combination of `"lod"`, `"npl"`, and `"info"`.
#' @param per_pedigree Logical; if `TRUE`, overlay individual pedigree
#'   curves in addition to the total (default `FALSE`).
#' @param threshold Optional numeric LOD threshold to draw as a horizontal
#'   reference line (e.g., 3.0 for genome-wide significance).
#' @param ... Additional graphical parameters passed to [plot()].
#'
#' @return `NULL`, invisibly.
#'
#' @export
#' @examples
#' \dontrun{
#' res <- gh_scan(locus, ped)
#' plot(res)
#' plot(res, what = "lod", threshold = 3)
#' }
plot.gh_scan <- function(x,
                         what = c("lod", "npl", "info"),
                         per_pedigree = FALSE,
                         threshold = NULL,
                         ...) {

  what <- match.arg(what, several.ok = TRUE)
  df <- x$total
  if (nrow(df) == 0) {
    message("No results to plot.")
    return(invisible(NULL))
  }

  is_single_point <- "marker" %in% names(df)
  n_panels <- length(what)

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par))

  if (n_panels > 1) {
    graphics::par(mfrow = c(n_panels, 1), mar = c(4, 4, 2, 1))
  }

  if (is_single_point) {
    xvals <- seq_len(nrow(df))
    xlab <- "Marker"
    x_at <- xvals
    x_labels <- df$marker
  } else {
    xvals <- df$position
    xlab <- "Position (cM)"
    x_at <- NULL
    x_labels <- NULL
  }

  ped_cols <- grDevices::adjustcolor(
    grDevices::rainbow(length(x$per_pedigree)), alpha.f = 0.5
  )

  for (panel in what) {
    if (panel == "lod") {
      yvals <- df$lod_score
      ylab <- "LOD Score"
      main <- "LOD Score"
    } else if (panel == "npl") {
      yvals <- df$npl_score
      ylab <- "NPL Score"
      main <- "NPL Score"
    } else {
      yvals <- df$information
      ylab <- "Information Content"
      main <- "Information Content"
    }

    ylim <- range(yvals, na.rm = TRUE)
    if (per_pedigree && length(x$per_pedigree) > 0) {
      for (p in x$per_pedigree) {
        col_name <- if (panel == "lod") "lod_score"
                    else if (panel == "npl") "npl_score"
                    else "information"
        ylim <- range(ylim, p[[col_name]], na.rm = TRUE)
      }
    }

    if (!is.null(threshold) && panel == "lod") {
      ylim <- range(ylim, threshold)
    }

    graphics::plot(xvals, yvals, type = if (is_single_point) "h" else "l",
         xlab = xlab, ylab = ylab, main = main,
         ylim = ylim, lwd = 2, xaxt = if (is_single_point) "n" else "s",
         ...)

    if (is_single_point) {
      graphics::axis(1, at = x_at, labels = x_labels, las = 2, cex.axis = 0.7)
    }

    if (per_pedigree && length(x$per_pedigree) > 0) {
      for (j in seq_along(x$per_pedigree)) {
        p <- x$per_pedigree[[j]]
        col_name <- if (panel == "lod") "lod_score"
                    else if (panel == "npl") "npl_score"
                    else "information"
        if (is_single_point) {
          pxvals <- seq_len(nrow(p))
        } else {
          pxvals <- p$position
        }
        graphics::lines(pxvals, p[[col_name]], col = ped_cols[j], lty = 2)
      }
    }

    if (!is.null(threshold) && panel == "lod") {
      graphics::abline(h = threshold, col = "red", lty = 2)
    }

    if (panel == "lod") {
      graphics::abline(h = 0, col = "gray", lty = 3)
    }
  }

  invisible(NULL)
}
