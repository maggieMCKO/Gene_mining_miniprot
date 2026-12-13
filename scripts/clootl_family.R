#!/usr/bin/env Rscript
# clootl_family.R - assign a clootl (AVES tree of life; eBird/Clements taxonomy) order and family to
# every genome in genome_taxonomy.tsv (written by genome_taxonomy.py). Birds only.
#
# Usage: clootl_family.R <genome_taxonomy.tsv> <out.tsv> [taxonomy_year=2025] [manual.tsv]
#   manual.tsv (optional): two tab-separated columns, NCBI species name <TAB> clootl SCI_NAME,
#   for hand-checked cases (e.g. a genus NCBI has not updated).
#
# Matching layers, first hit wins (column clootl_match_layer):
#   ncbi_taxid  NCBI species taxid listed in clootl's ott_tax_sources (name-free join)
#   sci_name    NCBI species name == clootl SCI_NAME
#   synonym     NCBI species name == clootl H_M_name / Birdlife_name / IOC_name
#   manual      NCBI species name listed in manual.tsv
#   genus       no species match, but the genus is in exactly one clootl family (family only)
#   none        not matched (e.g. an extinct species not in clootl)
# A layer that hits several clootl species is used only if they share one family; clootl_sci_name is
# then left blank.
suppressPackageStartupMessages(library(clootl))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("usage: clootl_family.R <genome_taxonomy.tsv> <out.tsv> [year] [manual.tsv]")
YEAR <- if (length(a) >= 3 && nzchar(a[3])) as.integer(a[3]) else 2025L
MANUAL <- character(0)
if (length(a) >= 4 && nzchar(a[4])) {
  m <- read.delim(a[4], header = FALSE, colClasses = "character", quote = "")
  MANUAL <- setNames(m[[2]], m[[1]])
}

tx <- clootl_data$taxonomies[[paste0("year", YEAR)]]
if (is.null(tx)) stop("clootl has no taxonomy for year ", YEAR, "; available: ",
                      paste(names(clootl_data$taxonomies), collapse = ", "))
tx <- tx[tx$CATEGORY == "species", ]
tx$fam  <- sub(" \\(.*", "", tx$FAMILY)
tx$famc <- sub(".*\\((.*)\\)$", "\\1", tx$FAMILY)
tx$genus <- sub(" .*", "", tx$SCI_NAME)

g <- read.delim(a[1], colClasses = "character", quote = "", check.names = FALSE)
ids <- regmatches(tx$ott_tax_sources, gregexpr("ncbi:[0-9]+", tx$ott_tax_sources))
id_row <- data.frame(id = sub("ncbi:", "", unlist(ids)), row = rep(seq_along(ids), lengths(ids)))
gen_fam <- tapply(tx$fam, tx$genus, function(f) unique(f))

pick <- function(rows) {
  rows <- unique(rows)
  if (!length(rows) || length(unique(tx$fam[rows])) > 1) return(NULL)
  list(row = if (length(rows) == 1) rows else NA, fam_row = rows[1])
}
out <- vector("list", nrow(g))
for (i in seq_len(nrow(g))) {
  # species key: NCBI species name (binomial), or the first two words of the label as a fallback
  sp <- g$species_name[i]
  if (!nzchar(sp)) sp <- paste(head(strsplit(g$label[i], "_")[[1]], 2), collapse = " ")
  sp <- paste(head(strsplit(sp, " ")[[1]], 2), collapse = " ")
  hit <- NULL; layer <- ""
  for (L in c("ncbi_taxid", "sci_name", "synonym", "manual")) {
    rows <- switch(L,
      ncbi_taxid = if (nzchar(g$species_taxid[i])) id_row$row[id_row$id == g$species_taxid[i]] else integer(0),
      sci_name   = which(tx$SCI_NAME == sp),
      synonym    = which(tx$H_M_name == sp | tx$Birdlife_name == sp | tx$IOC_name == sp),
      manual     = which(tx$SCI_NAME %in% MANUAL[sp]))
    hit <- pick(rows); if (!is.null(hit)) { layer <- L; break }
  }
  if (!is.null(hit)) {
    r <- hit$fam_row
    out[[i]] <- c(if (is.na(hit$row)) "" else tx$SCI_NAME[hit$row], tx$ORDER[r], tx$fam[r], tx$famc[r], layer)
  } else {
    gn <- sub(" .*", "", sp)
    f <- if (gn %in% names(gen_fam)) gen_fam[[gn]] else character(0)
    if (length(f) == 1) {
      r <- which(tx$fam == f)[1]
      out[[i]] <- c("", tx$ORDER[r], f, tx$famc[r], "genus")
    } else out[[i]] <- c("", "", "", "", "none")
  }
}
o <- as.data.frame(do.call(rbind, out), stringsAsFactors = FALSE)
names(o) <- c("clootl_sci_name", "clootl_order", "clootl_family", "clootl_family_common", "clootl_match_layer")
res <- cbind(g[, c("accession", "label", "species_name", "ncbi_family")], o)
res$clootl_taxonomy_year <- YEAR
write.table(res, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat("[clootl_family] clootl", as.character(packageVersion("clootl")), "taxonomy year", YEAR, "\n", file = stderr())
cat("[clootl_family] match layers:", paste(names(table(res$clootl_match_layer)), table(res$clootl_match_layer),
    sep = "=", collapse = " "), "\n", file = stderr())
