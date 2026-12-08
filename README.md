# Pro-teus

An R Shiny app for label-free proteomics: from a protein table to QC, filtering, normalization, imputation,
batch correction, differential expression, heatmaps and enrichment analysis. Deployed on Posit Connect Cloud.

## Workflow (tabs)
1. **Data** - expression table (Perseus / generic) + sample sheet, Group assignment, sample exclusion, QC plots, rMd outlier detection, Venn of detected proteins.
2. **Normalization** - NormalyzerDE-based evaluation and normalization.
3. **Imputation** - several methods with evaluation.
4. **Batch / SVA** - surrogate variable analysis (Group included by default).
5. **Differential expression** - limma (duplicateCorrelation, arrayWeights, F-tests), volcano plots, per-contrast summaries, Venn of significant proteins, protein plots.
6. **Heatmap** - normal / sideways / circular, rectangles / squares / circles, auto-fit to the window, Morpheus export, processed matrix.
7. **ORA / GSEA** - g:Profiler, clusterProfiler, GeneCodis, rrvgo; GSEA with fgsea or clusterProfiler, filters, redundancy removal and several plot types.
   **Flame** (optional module of tab 7): sends gene sets and ranked lists to a workspace on <https://flame-enrich.org>, can start the enrichment tools there and opens the workspace.

The **Report** button (bottom right) downloads a Markdown methods report (data, processing, settings, package versions, `sessionInfo()`).

See [CHANGELOG.md](CHANGELOG.md) for what changed since commit `f522158`.

## Run locally
```r
Rscript install_packages.R     # once (some packages take a while)
shiny::runApp()
```

## Layout
```
app.R                 entry point
parts/                UI + server pieces, one pair per tab
functions/            analysis and plotting functions
data/                 demo data
install_packages.R    package list
make_manifest.R       regenerates manifest.json for Posit Connect (run it after the new package `ggridges` was added)
```

## Deployment (Posit Connect Cloud)
Regenerate `manifest.json` with `make_manifest.R` after changing packages, commit, and redeploy from GitHub.

## Optional configuration
- `GITHUB_PAT` (token with `gist` scope): required for *Open in Morpheus* and *Open in Ora-cle*. Without it for Morpheus use *Download GCT* and open the file in
  <https://software.broadinstitute.org/morpheus/> (File > Open) and for Ora-cle download the enrichment file and upload the file in <https://symeon-d.github.io/ora-cle/> (Upload CSV / TSV).

- `FLAME_SERVER` (optional): address of a self-hosted Flame (default `https://flame-enrich.org`), e.g. `http://127.0.0.1:8000`. The Flame module needs no token;
  it talks to the public Flame REST API (`/api/v1`) from the app server, so the server needs outbound internet access.

## Notes
- Heavy jobs (ORA, imputation, NormalyzerDE) run in a background R process (`callr`), so *Stop process* works.
