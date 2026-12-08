# Methods report download: Markdown with data, processing, DE settings, package versions and all app inputs.
# Runs inside server(); everything is read defensively because the user may download at any stage of the analysis.
safe <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) NULL)

report_info <- function() {
  r <- safe(de_res())
  fm <- safe(filter_msg()); fm <- if (length(fm) && nzchar(fm)) fm else NULL
  info <- list(
    time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    format = safe(det_fmt()),
    n_samples = safe(ncol(final_expr())),
    excluded = safe({ e <- excluded(); if (length(e)) paste0(length(e), " (", paste(e, collapse = ", "), ")") else NULL }),
    n_proteins = safe(nrow(raw_aligned())), hidden = safe(if (length(excl_prot())) length(excl_prot())),
    filter = fm, norm = safe(norm_label()), imputation = safe(imp_label()),
    sv = safe({ sv <- sva_sv_df(); if (is.null(sv)) NULL else paste(colnames(sv), collapse = ", ") }),
    design = safe(if (length(input$de_covs)) paste("group +", paste(input$de_covs, collapse = " + ")) else "group"),
    test = if (!is.null(r)) r$test else NULL, fc = if (!is.null(r)) safe(input$de_fc) else NULL,
    contrasts = if (!is.null(r)) c(r$single_names, r$ftest_names) else NULL,
    enrich = safe(paste0("organism ", input$ora_org, "; id type ", ora_id_type(), "; background ", input$ora_bg,
                         "; methods ", paste(input$ora_method, collapse = "/")))
  )
  if (!is.null(r)) {
    m <- safe(dt_matrix(r$dt))
    if (!is.null(m)) info$de_counts <- as.list(setNames(colSums(abs(m) > 0, na.rm = TRUE), colnames(m)))
  }
  info
}

output$dl_report <- downloadHandler(
  filename = function() paste0("proteus_report_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".md"),
  content = function(file) {
    txt <- build_methods_report(report_info(), clean_inputs(reactiveValuesToList(input)),
                                session_text = utils::capture.output(print(utils::sessionInfo())))
    writeLines(txt, file, useBytes = TRUE)
  })
