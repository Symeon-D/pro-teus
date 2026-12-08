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
7. **ORA / GSEA** - over-representation with the eight methods of Flame (g:Profiler, GeneCodis, clusterProfiler, Enrichr, STRING, PANTHER, WebGestalt, Reactome; all run inside the app) on many
   annotation sources (GO, KEGG, Reactome, WikiPathways, MSigDB collections, HPO, MGI, OMIM, CORUM, subcellular compartments, tissues, diseases, cell-type markers, InterPro / Pfam / SMART domains,
   UniProt keywords, drugs, transcription-factor and miRNA targets, your own GMT file); each method offers only the sources it really has (table below);
   the proteins tested in the differential analysis are the background wherever the method allows it.
   GSEA with fgsea or clusterProfiler on GO, MSigDB collections or your own sets, filters, redundancy removal (Jaccard for every source, rrvgo / simplify for GO) and several plot types.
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
make_manifest.R       regenerates manifest.json for Posit Connect and checks that every package the code uses is in it
```

## Deployment (Posit Connect Cloud)
Regenerate `manifest.json` with `make_manifest.R` after changing packages or adding / editing files (it records every file with its checksum, so run it last, right before the commit), commit, and redeploy from GitHub.
Packages that are only loaded by name at run time go into `deps.R`; `scan_deps.R` lists the ones that are missing there.

## Optional configuration
- `GITHUB_PAT` (token with `gist` scope): required for *Open in Morpheus* and *Open in Ora-cle*. Without it for Morpheus use *Download GCT* and open the file in
  <https://software.broadinstitute.org/morpheus/> (File > Open) and for Ora-cle download the enrichment file and upload the file in <https://symeon-d.github.io/ora-cle/> (Upload CSV / TSV).

- `FLAME_SERVER` (optional): address of a self-hosted Flame (default `https://flame-enrich.org`), e.g. `http://127.0.0.1:8000`. The Flame module needs no token;
  it talks to the public Flame REST API (`/api/v1`) from the app server, so the server needs outbound internet access.

- Enrichment sources: the offline methods (clusterProfiler, GSEA) read GO from the organism database and MSigDB from the `msigdbr` package
  (it downloads its data from Zenodo on first use and caches it). Enrichr, STRING, PANTHER, WebGestalt, Reactome, g:Profiler and GeneCodis are web services, so the server needs outbound internet access.

### ORA: which method offers which annotation source
`x` = offered, `human` = GeneCodis / WebGestalt has this database for human only (GeneCodis, for mouse and rat, offers GO, KEGG, Reactome, WikiPathways, PANTHER pathways, MGI and CollecTRI;
for other organisms see `GENECODIS_ORG_DBS` in `functions/ora_engines.R`). A method skips every source it does not offer (the sidebar and the log say so). Tested live
against each service on 2026-12-08; the lists of the services change over time. The method table is `ORA_METHODS` in `functions/ora_engines.R`; the sources are in `functions/genesets.R`.
WebGestalt has disease, drug and HPO sets for human only (mouse, rat and worm: GO, KEGG, Reactome, WikiPathways, PANTHER pathways). Reactome has no custom background.

| Source | g:Profiler | GeneCodis | clusterProfiler | Enrichr | STRING | PANTHER | WebGestalt | Reactome |
|---|---|---|---|---|---|---|---|---|
| GO biological process / molecular function / cellular component | x | x | x | x | x | x | x |  |
| GO slim (BP / MF / CC) |  |  |  |  |  | x |  |  |
| KEGG pathways | x | x | x | x | x |  | x |  |
| Reactome pathways | x | x | x | x | x | x | x | x |
| WikiPathways | x | x | x | x | x |  | x |  |
| PANTHER pathways |  | x |  | x |  | x | x |  |
| BioCarta | | | x | x | | |  |  |
| PID, KEGG MEDICUS, other canonical pathways (MSigDB CP) | | | x | | | |  |  |
| BioPlanet pathways |  | human |  |  |  |  |  |  |
| Hallmark |  |  | x | x | x |  |  |  |
| MSigDB: chemical & genetic perturbations, oncogenic, ImmuneSigDB, vaccine response, computational perturbations, cancer gene neighborhoods, cancer modules, 3CA, chromosome bands | | | x | | | |  |  |
| Cell type signatures (MSigDB C8) |  |  | x |  |  |  |  |  |
| PanglaoDB, CellMarker, Azimuth, Tabula Sapiens |  |  |  | x |  |  |  |  |
| Human Phenotype Ontology | x | human | x | x | x |  | human |  |
| MGI mammalian phenotype |  | x |  | x |  |  |  |  |
| Diseases (Jensen DISEASES) |  |  |  | x | x |  |  |  |
| DisGeNET, GLAD4U diseases |  |  |  |  |  |  | human |  |
| OMIM diseases |  | human |  |  |  |  | human |  |
| Orphanet rare diseases |  |  |  | x |  |  |  |  |
| Subcellular compartments, tissues |  |  |  | x | x |  |  |  |
| Human Protein Atlas | x |  |  |  |  |  |  |  |
| CORUM protein complexes | x |  |  | x |  |  |  |  |
| InterPro, Pfam, SMART domains, UniProt keywords |  |  |  |  | x |  |  |  |
| PANTHER protein class |  |  |  |  |  | x |  |  |
| PharmGKB drugs, LINCS perturbations |  | human |  |  |  |  |  |  |
| GLAD4U drugs |  |  |  |  |  |  | human |  |
| Transcription factor targets (g:Profiler: TRANSFAC, clusterProfiler: GTRD) | x |  | x |  |  |  |  |  |
| TF targets, legacy motifs (MSigDB) |  |  | x |  |  |  |  |  |
| CollecTRI TF targets |  | x |  |  |  |  |  |  |
| miRNA targets (g:Profiler: miRTarBase, clusterProfiler: miRDB) | x |  | x |  |  |  |  |  |
| miRNA targets, legacy motifs (MSigDB) |  |  | x |  |  |  |  |  |
| PubMed publications |  |  |  |  | x |  |  |  |
| GeneSigDB, Rummagene |  |  |  | x |  |  |  |  |
| Your own gene sets (GMT file) |  |  | x |  |  |  |  |  |

clusterProfiler's KEGG here is the legacy KEGG set of MSigDB (about 190 pathways); Flame's clusterProfiler reads the current KEGG from the KEGG server, so its KEGG results differ.

## Notes
- Heavy jobs (ORA, imputation, NormalyzerDE) run in a background R process (`callr`), so *Stop process* works.
