# ==============================================================================
# ASPIS: enrichment result dotplots (GSEA / ORA)
#
# Moved here from talaria_export.R's private .talaria_gsea_dotplot() /
# .talaria_ora_dotplot() helpers (2026-12-02) -- those existed only as
# internals called from inside TALARIA_export_gsea()/TALARIA_export_ora()'s
# file-writing loop, with no way to call them directly and get a ggplot
# back. That's backwards for a Visualization-module function: per the
# project's own module split (TALARIA = I/O/export, ASPIS = visualization),
# drawing logic belongs here, with TALARIA_export_*() calling these public
# functions rather than duplicating plotting code as private helpers.
# ==============================================================================

# Word-wrap a label at a given character width, instead of truncating it.
# underscore_breaks = TRUE treats "_" as the break point (MSigDB-style
# pathway names like "GOBP_CHROMOSOME_SEGREGATION" have no spaces to wrap
# on): substitute "_" -> " ", wrap with strwrap(), restore "_" everywhere
# except at the chosen line breaks (same approach as GAIA's
# AETHER_plot_gsea_dotplot() / .wrap_gsea_label()). underscore_breaks = FALSE
# (the gprofiler2 term_name / plain-title case) just wraps directly, since
# those strings already have spaces. Shared by ASPIS_plot_gsea_dotplot() and
# ASPIS_plot_ora_dotplot().
.aspis_wrap_label <- function(label, width, underscore_breaks = FALSE) {
  if (is.na(label) || nchar(label) <= width) return(label)
  if (isTRUE(underscore_breaks)) {
    spaced  <- gsub("_", " ", label, fixed = TRUE)
    wrapped <- paste(strwrap(spaced, width = width), collapse = "\n")
    gsub(" ", "_", wrapped, fixed = TRUE)
  } else {
    paste(strwrap(label, width = width), collapse = "\n")
  }
}


#' Dotplot of GSEA results (NES by significance)
#'
#' Plots the top enriched and top depleted gene sets from a
#' \code{\link{KERAUNOS_gsea}}/\code{\link{KERAUNOS_gsea_pseudobulk}} result
#' as a dotplot: NES on the x-axis, pathway on the y-axis, point size mapped
#' to gene set size, and colour mapped to significance (\eqn{-\log_{10}(padj)}).
#' Pathway names are word-wrapped (never truncated) at \code{max_label_length}.
#'
#' This is the function \code{\link{TALARIA_export_gsea}} calls internally to
#' generate its per-collection dotplot PNGs. Call it directly to remake or
#' tweak a specific plot (a different \code{top_n}, \code{collection}, or
#' \code{font_size}, or to keep iterating on the returned \code{ggplot}
#' itself) without re-running the full export.
#'
#' @param result A \code{keraunos_gsea} object (one cluster's result). For a
#'   \code{keraunos_gsea_multi} object (from
#'   \code{\link{KERAUNOS_gsea_pseudobulk}}), index into
#'   \code{result$results[["<cluster>"]]} first.
#' @param collection Character or \code{NULL}. Restrict the plot to one gene
#'   set collection (matching a value in \code{result$results$collection},
#'   e.g. \code{"GO:BP"} or \code{"C2:CP:REACTOME"}). \code{NULL} (default)
#'   uses every tested gene set regardless of collection.
#' @param top_n Integer. Total pathways shown, split evenly between top
#'   enriched (NES > 0) and top depleted (NES < 0) by \code{padj}. Default
#'   \code{20L}.
#' @param title Character. Plot title, word-wrapped at \code{title_wrap_width}.
#'   Default \code{"GSEA"}.
#' @param font_size Numeric. Base font size for pathway labels; title/subtitle
#'   sizes scale off it (\code{font_size + 4} / \code{font_size + 1}). Lower
#'   it for dotplots with many rows or long names (e.g. GO:BP), raise it for
#'   short lists. Default \code{8}.
#' @param max_label_length Integer. Pathway names longer than this are
#'   word-wrapped onto multiple lines (never truncated with "..."). MSigDB
#'   names have no spaces, so "_" is treated as the break point, the same way
#'   a space would be. Default \code{55}.
#' @param title_wrap_width Integer. Character width at which the title is
#'   word-wrapped onto multiple lines instead of running outside the plot's
#'   bounds. Default \code{60}.
#'
#' @return A \code{ggplot}, or \code{NULL} if no gene set in \code{result}
#'   (after the \code{collection} filter, if given) has a non-\code{NA}
#'   \code{padj}/\code{NES}.
#'
#' @examples
#' \dontrun{
#' # Remake one export's REACTOME dotplot with a larger top_n and font_size
#' ASPIS_plot_gsea_dotplot(gsea_multi$results[["Astrocyte_2"]],
#'                          collection = "C2:CP:REACTOME",
#'                          top_n = 30, font_size = 7)
#' }
#' @export
ASPIS_plot_gsea_dotplot <- function(result, collection = NULL, top_n = 20L,
                                     title = "GSEA", font_size = 8,
                                     max_label_length = 55,
                                     title_wrap_width = 60) {

  if (!inherits(result, "keraunos_gsea"))
    stop("'result' must be a keraunos_gsea object (see KERAUNOS_gsea()/",
         "KERAUNOS_gsea_pseudobulk()). For a keraunos_gsea_multi object, ",
         "index into result$results[[\"<cluster>\"]] first.", call. = FALSE)

  df <- result$results
  if (!is.null(collection)) {
    if (!"collection" %in% names(df))
      stop("'collection' was given but result$results has no 'collection' column.",
           call. = FALSE)
    df <- df[!is.na(df$collection) & df$collection == collection, , drop = FALSE]
  }

  df <- df[!is.na(df$padj) & !is.na(df$NES), , drop = FALSE]
  if (nrow(df) == 0L) return(NULL)

  n_each  <- ceiling(top_n / 2)
  pos_df  <- df[df$NES > 0, , drop = FALSE]
  neg_df  <- df[df$NES < 0, , drop = FALSE]
  pos_top <- head(pos_df[order(pos_df$padj), ], n_each)
  neg_top <- head(neg_df[order(neg_df$padj), ], n_each)
  plot_df <- rbind(pos_top, neg_top)

  if (nrow(plot_df) == 0L) return(NULL)

  plot_df$label <- vapply(plot_df$pathway, .aspis_wrap_label, character(1L),
                           width = max_label_length, underscore_breaks = TRUE)
  plot_df       <- plot_df[order(plot_df$NES), , drop = FALSE]
  plot_df$label <- factor(plot_df$label, levels = unique(plot_df$label))

  ggplot2::ggplot(plot_df,
                  ggplot2::aes(x = NES, y = label,
                               size = size, colour = -log10(padj))) +
    ggplot2::geom_point() +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "grey50", linewidth = 0.5) +
    ggplot2::scale_colour_gradient(low = "#deebf7", high = "#08519c",
                                    name = "-log10(padj)") +
    ggplot2::scale_size_continuous(name  = "Gene set\noverlap",
                                    range = c(2, 8)) +
    ggplot2::labs(
      title    = .aspis_wrap_label(title, title_wrap_width),
      subtitle = paste0("Top ", nrow(pos_top), " enriched / ",
                        nrow(neg_top), " depleted (by padj)"),
      x = "NES", y = NULL
    ) +
    KHALKOS_theme_cauldron() +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold", size = font_size + 4),
      plot.subtitle = ggplot2::element_text(size = font_size + 1, colour = "grey40"),
      axis.text.y   = ggplot2::element_text(size = font_size)
    )
}


#' Dotplot of ORA results (fold enrichment by significance)
#'
#' Plots the top over-represented terms from a \code{\link{KERAUNOS_ora}}/
#' \code{\link{KERAUNOS_ora_pseudobulk}} result as a dotplot, faceted by
#' source database: fold enrichment on the x-axis, term on the y-axis, point
#' size mapped to intersection size, and colour mapped to significance
#' (\eqn{-\log_{10}(p\text{-value})}). Term names are word-wrapped (never
#' truncated) at \code{max_label_length}.
#'
#' This is the function \code{\link{TALARIA_export_ora}} calls internally to
#' generate its up/down dotplot PNGs. Call it directly to remake or tweak a
#' specific plot (a different \code{top_n}, colour gradient, or
#' \code{font_size}, or to keep iterating on the returned \code{ggplot}
#' itself) without re-running the full export.
#'
#' @param result A \code{keraunos_ora} object -- one direction's result. For
#'   a \code{keraunos_ora_multi} object (from
#'   \code{\link{KERAUNOS_ora_pseudobulk}}), index into
#'   \code{result$results[["<cluster>"]]$up} or \code{$down} first.
#' @param top_n Integer. Total terms shown, distributed evenly across source
#'   databases present in \code{result$significant}. Default \code{20L}.
#' @param title Character. Plot title, word-wrapped at \code{title_wrap_width}.
#'   Default \code{"ORA"}.
#' @param low_colour,high_colour Character. Colour gradient endpoints for
#'   \eqn{-\log_{10}(p\text{-value})}. Defaults give a red gradient
#'   (\code{"#fee5d9"} -> \code{"#a50f15"}) -- pass a blue gradient (e.g.
#'   \code{"#eff3ff"} -> \code{"#08519c"}) when plotting a "down" direction
#'   next to an "up" one, to tell them apart at a glance.
#' @param font_size Numeric. Base font size for term labels; the title size
#'   scales off it (\code{font_size + 4}). Default \code{8}.
#' @param max_label_length Integer. Term names longer than this are
#'   word-wrapped onto multiple lines (never truncated with "..."). Default
#'   \code{55}.
#' @param title_wrap_width Integer. Character width at which the title is
#'   word-wrapped onto multiple lines instead of running outside the plot's
#'   bounds. Default \code{60}.
#'
#' @return A \code{ggplot}, or \code{NULL} if \code{result$significant} has
#'   no rows.
#'
#' @examples
#' \dontrun{
#' # Remake one export's "up" dotplot with a larger top_n
#' ASPIS_plot_ora_dotplot(ora_multi$results[["Astrocyte_2"]]$up, top_n = 30)
#' }
#' @export
ASPIS_plot_ora_dotplot <- function(result, top_n = 20L, title = "ORA",
                                    low_colour = "#fee5d9", high_colour = "#a50f15",
                                    font_size = 8, max_label_length = 55,
                                    title_wrap_width = 60) {

  if (!inherits(result, "keraunos_ora"))
    stop("'result' must be a keraunos_ora object (see KERAUNOS_ora()/",
         "KERAUNOS_ora_pseudobulk()). For a keraunos_ora_multi object, ",
         "index into result$results[[\"<cluster>\"]]$up or $down first.",
         call. = FALSE)

  df <- result$significant
  if (nrow(df) == 0L) return(NULL)

  df$fold_enrichment <- (df$intersection_size / df$query_size) /
                        (df$term_size / df$effective_domain_size)
  df$fold_enrichment[!is.finite(df$fold_enrichment)] <- NA_real_

  n_sources   <- length(unique(df$source))
  top_per_src <- max(2L, ceiling(top_n / n_sources))

  plot_df <- do.call(rbind, lapply(split(df, df$source), function(sub) {
    head(sub[order(sub$p_value), ], top_per_src)
  }))
  rownames(plot_df) <- NULL

  plot_df$label <- vapply(plot_df$term_name, .aspis_wrap_label, character(1L),
                           width = max_label_length, underscore_breaks = FALSE)
  plot_df       <- plot_df[order(plot_df$source,
                                  plot_df$fold_enrichment), , drop = FALSE]
  plot_df$label <- factor(plot_df$label, levels = unique(plot_df$label))

  ggplot2::ggplot(plot_df,
                  ggplot2::aes(x = fold_enrichment, y = label,
                               size = intersection_size,
                               colour = -log10(p_value))) +
    ggplot2::geom_point() +
    ggplot2::facet_grid(source ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_gradient(low = low_colour, high = high_colour,
                                    name = "-log10(p-value)") +
    ggplot2::scale_size_continuous(name  = "Intersection\nsize",
                                    range = c(2, 8)) +
    ggplot2::labs(title = .aspis_wrap_label(title, title_wrap_width),
                  x = "Fold Enrichment", y = NULL) +
    KHALKOS_theme_cauldron() +
    ggplot2::theme(
      plot.title   = ggplot2::element_text(face = "bold", size = font_size + 4),
      axis.text.y  = ggplot2::element_text(size = font_size),
      strip.text.y = ggplot2::element_text(angle = 0, hjust = 0)
    )
}
