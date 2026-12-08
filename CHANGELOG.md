# Changelog

Everything below was added **after** commit `f522158`
("Inclusion of sva, multiple protein plots, protein search bars, fixes to volcano plots").

## More enrichment methods and gene-set sources
- **ORA, eight methods = the eight tools of Flame:** g:Profiler, GeneCodis, clusterProfiler plus five new ones, all native (they do not need Flame) - **Enrichr**,
  **STRING** (custom background through STRING identifiers), **PANTHER**, **WebGestalt** and **Reactome**. All methods write the same result table, so
  quick view, multi-cluster plot, rrvgo, ORA-cle and the downloads work for every method. The clusterProfiler correction boxes apply to clusterProfiler.
- **WebGestalt** talks to the public REST API of webgestalt.org (data version 2024, the one WebGestaltR uses; the R package itself needs a Rust compiler to build, so it is not
  a dependency): its gene sets (GO non-redundant BP / MF / CC, KEGG, Reactome, WikiPathways, PANTHER pathways; human only: DisGeNET, OMIM, GLAD4U diseases and drugs, HPO), its
  id mapping (symbol / Ensembl / Entrez / UniProt) and its reference genome (used when you choose no background), and WebGestalt's own ORA (hypergeometric test on the genes that
  carry an annotation, term-size limits applied to the annotated sets, BH over all sets inside the limits). Compared with WebGestaltR 1.0.1 on the same list, with the
  genome and with a custom background, for 11 sources: term sizes and overlaps are identical, p-values and FDRs agree to 1e-11, and the significant sets are identical.
- **Reactome** uses its Analysis Service (Reactome pathways only). Human: your ids are projected onto the curated human pathways. Other species: the pathways of the species
  (inferred by Reactome), queried with Entrez ids because gene symbols are ambiguous between species there (mouse and rat symbols returned no significant pathway at all, Entrez ids
  38 and 6). Reactome has no custom background: it tests against every entity it has for the species, and the sidebar says so.
- **Annotation sources instead of three ontologies, per method as the services offer them** (checked live against each service and against Flame's `GET /config`):
  every method runs only the sources it really has, the others are skipped and the sidebar says which. **GeneCodis** has GO, KEGG, Reactome, WikiPathways, PANTHER pathways,
  HPO, OMIM, MGI, BioPlanet, PharmGKB, LINCS and CollecTRI (not only GO; the databases an organism has follow GeneCodis' own list: HPO / OMIM / BioPlanet /
  PharmGKB / LINCS are human only, and the server rejects them for mouse). GeneCodis' miRTarBase is not offered: its API returns no table for a list of genes (human and mouse tested),
  although Flame lists it. **Enrichr** adds cell-type marker libraries (PanglaoDB, CellMarker, Azimuth, Tabula Sapiens), GeneSigDB, Rummagene, MGI phenotypes, Orphanet,
  Hallmark, BioCarta, CORUM, compartments and tissues. **STRING** adds Pfam, InterPro, SMART, UniProt keywords, PubMed, diseases, tissues. **clusterProfiler** reads every
  MSigDB collection (Hallmark, C1 positional, C2 CP / CGP / BioCarta / PID / KEGG MEDICUS, C3 targets, C4, C6, C7, C8, C9) and your own GMT file; its KEGG sets are the legacy KEGG sets of
  MSigDB, not the current KEGG that Flame's clusterProfiler reads from the KEGG server. rrvgo / clusterProfiler simplification apply to GO sources only.
- Tested live with a human list of 320 genes, every pair the matrix claims: g:Profiler 11 of 11, Enrichr 22 of 22, STRING 16 of 16, PANTHER 9 of 9, GeneCodis 14 of 14,
  clusterProfiler 24 of 24 (GO:BP / GO:MF were not re-run; they use the unchanged enrichGO path), WebGestalt 12 of 12, Reactome 1 of 1, plus a full pipeline run
  (CSV + PNG per method and source; WebGestalt and Reactome run through `run_ora_analysis_pipeline` with a 3000-gene background, the sources Reactome does not have were skipped
  with a message). Mouse was checked for GeneCodis (KEGG, MGI and CollecTRI work, HPO is rejected by the server), WebGestalt (7 of 7 sources it has for mouse, rat and worm: GO, KEGG,
  Reactome, WikiPathways, PANTHER pathways) and Reactome (mouse 38, rat 6, worm 80 significant pathways).
- **Removed:** the offline Fisher exact test added in the first version of this round - it is not a method of Flame.
- **Flame module:** the snapshot of the sources each Flame tool offers (`FLAME_SOURCES`) was refreshed from the live configuration of Flame 3.0 (it lacked GeneCodis' BioPlanet /
  PharmGKB / LINCS / CollecTRI / miRNA, Enrichr's cell-type libraries, WebGestalt's GLAD4U, PANTHER's GO slim and many clusterProfiler / MSigDB collections).
- **GSEA on the same collections:** fgsea and clusterProfiler GSEA run on GO or any MSigDB collection or your GMT file (several at once); redundancy removal by Jaccard works for
  every source, rrvgo / simplify for GO; the running-score plot reads the sets of the chosen source.
- **Fix: the ORA pipeline saved no PNG plots** (every method logged `[PLOT SKIPPED] unused arguments`). `GO_plot_wrapper()` called an older version of the dot plot that
  `functions/my_custom_gpro_dotplot.R` had replaced (different arguments, and it returns the plot, not a list). The wrapper now calls the current function, keeps the top N
  terms itself and sets the figure height from the wrapped term labels. The CSV files and the in-app plots were never affected.
- New files: `functions/genesets.R` (source registry, MSigDB / GMT loaders), `functions/ora_engines.R` (engines, web clients, method table). New packages: `msigdbr`.
- Limits to know: Enrichr has no custom background (term sizes come from its library); PANTHER takes the background only when it is short (its web service accepts about 7500
  characters of address), otherwise it uses its whole-genome reference; STRING maps proteins first (one call per second, slow for thousands of proteins); Reactome has no
  custom background; WebGestalt applies the term-size limits of the sidebar inside its test (leave *Max term size* at 500 to reproduce WebGestalt's defaults of 10 and 500),
  and its disease, drug and HPO sets exist for human only. The WebGestalt data version (`WG_VERSION` in `functions/ora_engines.R`) is fixed to 2024.

## Deployment
- `manifest.json` regenerated: it was from 24 November and lacked `msigdbr`, `babelgene`, `ggridges` and the files added since (Flame module, organisms, report, gene-set
  and ORA engine files). `make_manifest.R` now checks every package the code uses (read from the code, plus the species databases) against the manifest instead of a fixed
  list that did not know `msigdbr`; `deps.R` lists `msigdbr`, `ggridges` and `BiocParallel`.

## Flame connection (not yet run in R - the API calls were tested with Python against flame-enrich.org)
- **Flame module** (tab 7, tick *Flame (web tool)*): sends gene sets (up / down, Venn regions, heatmap clusters, custom sets) and the ranked lists of the
  contrasts (moderated t) to a new workspace on <https://flame-enrich.org> through its REST API, optionally starts the chosen tools
  (g:Profiler, clusterProfiler, Enrichr, WebGestalt, PANTHER, GeneCodis, STRING, Reactome; GSEA with clusterProfiler) and opens the workspace in a new tab.
  The tested proteins are loaded as background list (tools that support one). Organism and identifier type follow the ORA settings
  (SYMBOL / ENSEMBL / ENTREZ / UNIPROT -> Flame id formats). The *Flame* tab shows the lists sent, the workspace link and the state of the runs
  (polled until they finish); tools that Flame cannot run (organism, list size) are reported there.
- No token needed (unlike Morpheus / ORA-cle). `FLAME_SERVER` points to a self-hosted Flame. New files: `functions/flame.R`, `parts/server_flame.R`, `parts/ui_flame.R`.
- `ORGANISMS` carries the NCBI taxonomy id; `gsea_rankings()` (server_gsea.R) is shared by GSEA and Flame.

## Ported from Pa-RNA-ssus (not yet run - no local R session)
### Pathway enrichment
- **GSEA overhaul:** fgsea and clusterProfiler GSEA (choose one or both) give one common result table. A filter bar above the plots
  (q-value, p-value, direction, |NES|, set size, intersecting genes, name, top N) and optional redundancy removal (Jaccard of the leading edge,
  rrvgo, clusterProfiler's simplify rule) apply to every plot. New plots: enrichment (bars / dots, any metric), comparison dot plot, two-group
  mirrored comparison, Manhattan, ridgeline (needs `ggridges`) and running score. The result-file table shows the terms after the filters / simplification.
- **ORA / GSEA:** the background now defaults to the proteins tested in the differential analysis. The identifier type of the protein names
  (symbol, Ensembl, Entrez, UniProt) is detected and can be overridden; it is used for ORA, GSEA and the GO gene sets.
### Data tab
- **Sample info:** the group table can be reordered (arrows); QC plots (option *Order of the samples in the plots*), heatmap, contrast dropdowns and
  protein plots follow that order. Sort arrows beside every column name of the table. The sample sheet can be built in the app
  (*Add column*, move / remove columns) when no file is uploaded; an uploaded file replaces it.
- **Automatic sample-name matching:** expression column names are matched to the sample sheet (exact, case / punctuation-insensitive, whole token,
  prefix, contained); the best-matching sheet column becomes the sample-name column and the Data page says what was renamed.
### Other
- **Report** button (bottom right): Markdown methods report with data, processing, DE settings, package versions, all app settings and `sessionInfo()`.
- SVA: numeric covariates are z-scored, collinear known covariates give a clear message; background-job errors show the real error line.
- Volcano colours follow the calls of the analysis (decideTests method / treat) instead of the plain thresholds.
- PCA: manual group colours are skipped (no warning) when a group has no colour. The heatmap switches to the gene sets of the differential analysis once it has run.

## Data tab
- **Perseus-style imports:** a `#!{Type}` annotation row is now read correctly (the "T" bug).
- **Sample exclusion** (Sample info tab): multi-select, *Remove from analysis* / *Restore* / *Restore all*.
  Removed samples are ignored by every tab; the filter, normalization, imputation and results reset; a warning appears if
  fewer than 2 groups remain; the status bar shows the number removed.
- **Outlier detection (rMd, pmartR):** new sub-tab with metric selection, p-value cutoff (numeric box, default 0.05),
  labelled rMd plot, flagged-samples table, per-sample boxplots of every metric (flagged sample marked with an X, one plot per row)
  and a *Remove detected outliers (n)* button. Legend title is "Group".
- **Venn of detected proteins:** region extraction (unique / common / discordant proteins) and a 3-sheet Excel download.
  The Venn functions no longer write PNG files to a temp folder unless a file name is given.
- **Sparse sample columns are no longer dropped on import:** in Excel/CSV files where missing values are written as the text
  "NaN", a sample column with more than half of its values missing was mistaken for a text (gene-name) column and left out.
- **Proteins without a gene name:** the name now falls back to the Protein Name, then the accession / protein group, then the
  description, and finally "Protein_<row>". Stray "|" (e.g. `P07823|`) are removed. Fixes the "row names contain missing values"
  error in the Imputation plots.
- **Hide proteins:** an eye icon at the start of every row of the *Expression data* table hides that protein (e.g. contaminants such as
  `con_KERATIN02`). Hidden rows are faded and every tab works without them; click again (or *Use all proteins again*) to bring them back.
  Changing the selection resets the filter, normalization, imputation and results, like removing samples. The status bar shows how many are hidden.
  The icon also updates while a search is typed in the table.
- **Contaminant detection:** proteins whose name starts with `con_` (also MaxQuant's `CON__`) are flagged in a red box above the
  table with a *Hide all contaminants* button (it sets the eye icon of all of them at once; each can still be restored one by one).
- **Venn (detected proteins):** all groups are preselected (up to 7, the maximum a Venn can show).
- **Perseus:** every annotation row (`#!{Type}`, `#!{C:Group1}`, ...) is removed, also when the file was saved as xlsx / csv or the
  `#!` label is not in the first column.
- **Sample info:** the same eye icon removes / restores a sample with one click (faded row = removed). It replaces the old
  selection box and Remove / Restore buttons; *Restore all samples* stays. The rMd outlier removal updates the icons too.
- Uploading new files no longer crashes the Sample-info tab (stale `group_vars`).

## Normalization
- Normalization is attempted first; if it cannot run the status bar reports *"Normalization skipped: too many missing values"*.

## Batch correction (SVA)
- The Group variable is included by default.

## Differential expression
- Volcano: Y axis defaults to P.Value; when fewer than 5 proteins are significant only those are labelled;
  fixed the endless refresh between label counts (label changes are debounced with an echo guard).
- "Differentially expressed proteins per contrast": a zero on the down side is drawn on the left.
- arrayWeights: *Show weights* button in the Volcano "Show data" style (Group / Sample / Weight rows, scrolls sideways).
- Protein plots: *Free y-axis* is off by default.

## Heatmap (largely rewritten)
- **Directions:** normal, sideways (samples as rows) and circular. **Shapes:** rectangles, square boxes, circles
  (circle drawing and linear 20-100 % size-by-value follow Morpheus.js).
- **Auto-fit:** every direction/shape is fitted into the visible window (no scrolling). A bigger box size or typed
  width/height makes the plot scrollable. Fonts (sample, group, gene), box size, figure size (cm) and Z-bar height show their
  auto-fitted value; each has a **reset** button that is only enabled when the value was changed.
- Size inputs apply at once on a single change and are throttled (0.5 s) while dragging.
- **Group boxes** are drawn with `decorate_annotation`, so they sit exactly on their samples; sample names can be rotated
  (squares); without sample names the colour boxes match the group boxes.
- **Legends:** separate Z-score bar and group legend (*Show group legend*), both centred on the heatmap body; bar height capped to the canvas.
- **Gene names:** position drop-down (normal: right/left, sideways: down/up); font auto-fits.
- **Circular:** one ring per sample (or per group when merged), no sample names, group names in the opening, small spacers
  between groups, opening size / start angle controls, auto thinning of rings when circlize runs out of space,
  Z-score bar right next to the circle. Options that do not apply are greyed out and unticked.
- Top N blank = all proteins, in every direction. Cluster column in the processed matrix only when rows are clustered.
- **Processed matrix:** scrollable DT table with CSV download, like the other tables.
- **Open in Morpheus:** exports the matrix as GCT 1.3 to a secret GitHub Gist (needs `GITHUB_PAT` with `gist` scope) and opens Morpheus;
  fallback *Download GCT*.

## Over-representation analysis
- Heatmap clusters are only offered as gene sets when a cluster column exists.

## Dependencies
- Added `pmartR` (`install_packages.R`).
