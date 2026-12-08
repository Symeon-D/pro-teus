# ==========================================================
# Methods / session report: one Markdown file that records how the results were produced.
# build_methods_report() is pure (list in, text out) so it can be tested without a Shiny session.
# ==========================================================
APP_NAME <- "Pro-teus"

# input values worth recording: atomic, short, not files, not buttons, not shiny internals
clean_inputs <- function(inp) {
  inp <- inp[order(names(inp))]
  keep <- vapply(names(inp), function(n) {
    v <- inp[[n]]
    !grepl("^[.]|^shiny|^plotly|_rows_|_cell_|_search|_state|_columns|_selected$|^dt_|file|upload|^nav$|^job", n) &&
      is.atomic(v) && !is.null(v) && length(v) > 0 && length(v) <= 25 && !(inherits(v, "integer") && length(v) == 1 && grepl("^[a-z_]*(btn|go|run|reset|stop|apply|skip|load|dl)[a-z_]*$", n))
  }, logical(1))
  lapply(inp[keep], function(v) if (inherits(v, "Date")) as.character(v) else v)
}

pkg_versions <- function(pkgs) {
  v <- vapply(pkgs, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_), "")
  v[!is.na(v)]
}
REPORT_PKGS <- c("shiny", "limma", "sva", "variancePartition", "NormalyzerDE", "pmartR", "fgsea", "clusterProfiler",
                 "gprofiler2", "rrvgo", "ComplexHeatmap", "ggplot2")

# info: list(time, format, n_samples, excluded, n_proteins, hidden, filter, norm, imputation, sv, design,
#            test, fc, contrasts (char), de_counts (named int), enrich (char)); missing entries are skipped
build_methods_report <- function(info, inputs = list(), versions = pkg_versions(REPORT_PKGS), session_text = NULL) {
  L <- character(); add <- function(...) L <<- c(L, paste0(...))
  val <- function(x) if (is.null(x) || !length(x) || all(is.na(x))) NULL else paste(x, collapse = ", ")
  line <- function(label, x) { x <- val(x); if (!is.null(x)) add("- **", label, ":** ", x) }

  add("# ", APP_NAME, " analysis report"); add("")
  add("Generated: ", info$time %||% format(Sys.time(), "%Y-%m-%d %H:%M:%S")); add("")
  add("## Data")
  line("Input format", info$format)
  line("Samples", info$n_samples); line("Excluded samples", info$excluded); line("Proteins before filtering", info$n_proteins); line("Hidden proteins", info$hidden)
  add(""); add("## Processing")
  line("Filtering", info$filter); line("Normalization", info$norm); line("Imputation", info$imputation)
  line("Surrogate variables / batch", info$sv)
  add(""); add("## Differential analysis")
  line("Test", info$test); line("Fold-change threshold", info$fc); line("Design", info$design)
  if (length(info$contrasts)) { add("- **Contrasts:**"); for (cn in info$contrasts) add("  - ", cn) }
  if (length(info$de_counts)) {
    add(""); add("| Contrast | Significant proteins |"); add("|---|---|")
    for (n in names(info$de_counts)) add("| ", n, " | ", info$de_counts[[n]], " |")
  }
  if (!is.null(val(info$enrich))) { add(""); add("## Enrichment"); line("Settings", info$enrich) }
  if (length(versions)) {
    add(""); add("## Software")
    add("R ", paste(R.version$major, R.version$minor, sep = "."), "; ", paste(paste(names(versions), versions), collapse = ", "))
  }
  if (length(inputs)) {
    add(""); add("## All app settings"); add("")
    add("```")
    for (n in names(inputs)) add(n, " = ", paste(format(inputs[[n]]), collapse = ", "))
    add("```")
  }
  if (!is.null(session_text)) { add(""); add("## sessionInfo()"); add(""); add("```"); L <- c(L, session_text); add("```") }
  paste(L, collapse = "\n")
}
