# ==========================================================
# Organism registry + identifier helpers for the enrichment tab (ORA / GSEA)
# (ported from Pa-RNA-ssus; UniProt accessions added because protein tables often use them as names)
# ==========================================================
ORGANISMS <- list(
  human = list(label = "Homo sapiens (human)",    orgdb = "org.Hs.eg.db", gprofiler = "hsapiens",    genecodis = "Homo sapiens", taxid = 9606),
  mouse = list(label = "Mus musculus (mouse)",    orgdb = "org.Mm.eg.db", gprofiler = "mmusculus",   genecodis = "Mus musculus", taxid = 10090),
  rat   = list(label = "Rattus norvegicus (rat)", orgdb = "org.Rn.eg.db", gprofiler = "rnorvegicus", genecodis = "Rattus norvegicus", taxid = 10116),
  worm  = list(label = "Caenorhabditis elegans",  orgdb = "org.Ce.eg.db", gprofiler = "celegans",    genecodis = "Caenorhabditis elegans", taxid = 6239)
)

# NCBI taxonomy id (taxid) is what Flame wants; OrgDb package -> registry entry / key (NULL when unknown)
orgdb_choices <- function() setNames(vapply(ORGANISMS, function(o) o$orgdb, character(1)), vapply(ORGANISMS, function(o) o$label, character(1)))
orgdb_info <- function(orgdb) { for (o in ORGANISMS) if (identical(o$orgdb, orgdb)) return(o); NULL }
orgdb_to_key <- function(orgdb) { for (k in names(ORGANISMS)) if (identical(ORGANISMS[[k]]$orgdb, orgdb)) return(k); NULL }

# loads the OrgDb of an organism only when it is needed
get_orgdb <- function(organism) {
  o <- ORGANISMS[[organism]]
  if (is.null(o)) stop("Unknown organism: ", organism)
  if (!requireNamespace(o$orgdb, quietly = TRUE)) stop("The annotation package '", o$orgdb, "' is not installed.")
  getExportedValue(o$orgdb, o$orgdb)
}

# "UNIPROT" (accessions), "ENSEMBL" (genes, with or without version), "ENTREZ" (integers) or "SYMBOL" (everything else)
guess_id_type <- function(ids) {
  ids <- as.character(ids); ids <- ids[!is.na(ids) & nzchar(ids)]
  if (!length(ids)) return("SYMBOL")
  ids <- sub("\\.[0-9]+$", "", utils::head(ids, 500))
  if (mean(grepl("^(ENS[A-Z]*G[0-9]{6,}|WBGene[0-9]+)$", ids)) > 0.8) return("ENSEMBL")
  if (mean(grepl("^[0-9]+$", ids)) > 0.8) return("ENTREZ")
  if (mean(grepl("^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$", ids)) > 0.8) return("UNIPROT")
  "SYMBOL"
}

# id type names: the app says SYMBOL / ENSEMBL / ENTREZ / UNIPROT, AnnotationDbi says ENTREZID
id_keytype <- function(type) switch(type, ENTREZ = "ENTREZID", ENTREZID = "ENTREZID", ENSEMBL = "ENSEMBL", UNIPROT = "UNIPROT", "SYMBOL")
# Ensembl ids lose their version (ENSG0000001.5 -> ENSG0000001), UniProt isoforms their suffix (P12345-2 -> P12345)
strip_ids <- function(x, type) {
  if (identical(type, "ENSEMBL")) sub("\\.[0-9]+$", "", x)
  else if (type %in% c("UNIPROT")) sub("-[0-9]+$", "", x)
  else x
}

# maps ENSEMBL / ENTREZ / UNIPROT ids to gene symbols; ids without a symbol keep their original id
id_to_symbol <- function(ids, organism, from = guess_id_type(ids)) {
  ids <- as.character(ids)
  if (identical(from, "SYMBOL")) return(ids)
  key <- strip_ids(ids, if (identical(from, "ENTREZ")) "ENTREZ" else from)
  kt <- id_keytype(from)
  db <- get_orgdb(organism)
  map <- tryCatch(suppressMessages(AnnotationDbi::select(db, keys = unique(key), keytype = kt, columns = "SYMBOL")),
                  error = function(e) NULL)
  if (is.null(map) || !nrow(map)) return(ids)
  map <- map[!is.na(map$SYMBOL) & nzchar(map$SYMBOL) & !duplicated(map[[kt]]), , drop = FALSE]
  sym <- map$SYMBOL[match(key, map[[kt]])]
  ifelse(is.na(sym), ids, sym)
}
