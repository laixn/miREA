## Reconstructs how background_GGI_Reactome (bundled in data/) was originally
## built from Reactome's Functional Interaction (FI) network. Not run during
## R CMD build/check; this is provenance documentation, not part of the
## installed package. The package itself does not fetch this live at runtime
## (see data(background_GGI_Reactome)) -- re-run the function below only if
## you want a fresh snapshot instead of the bundled one. Reactome's dated
## release URLs are pinned and immutable, so re-running with the same date
## reproduces the bundled snapshot exactly.
##
## After the step below, background_GGI_Reactome.csv additionally went
## through a gene-symbol harmonization pass (check_gene_names(), which maps
## to current HGNC symbols/aliases and is not reproduced here; see
## https://github.com/laixn/miREA_paper, data/raw_data/background/raw/GGI/
## and R/lib.R for the exact harmonization code used in the manuscript).

## ---- Reactome ----------------------------------------------------------
## Input: the Reactome Functional Interaction (FI) network flat file,
## distributed as "FIsInGene_<date>_with_annotations.txt" from Reactome's
## download page (https://reactome.org/download-data,
## https://reactome.org/download/tools/ReactomeFIs/), pinned here to the
## exact dated release used to build background_GGI_Reactome: the
## 2025-04-14 release. Reactome hosts past dated releases permanently at
## stable URLs, so this will not drift over time. Reactome's data (including
## this derived FI network) is licensed CC0 (https://reactome.org/license),
## so the bundled snapshot carries no usage restrictions.
## Column `Direction` encodes the relationship type: "-" (undirected),
## "->"/"<-" (single direction), "|-|"/"|->"/"<-|" (both-ways with
## activating/inhibiting flavors).
build_background_GGI_reactome <- function(
    url = "https://reactome.org/download/tools/ReactomeFIs/FIsInGene_04142025_with_annotations.txt.zip") {
  tmp_zip <- tempfile(fileext = ".zip")
  tmp_dir <- tempfile()
  dir.create(tmp_dir)
  on.exit(unlink(c(tmp_zip, tmp_dir), recursive = TRUE), add = TRUE)

  utils::download.file(url, destfile = tmp_zip, quiet = TRUE, mode = "wb")
  utils::unzip(tmp_zip, exdir = tmp_dir)
  txt_file <- list.files(tmp_dir, pattern = "_with_annotations\\.txt$", full.names = TRUE)[1]
  fi <- utils::read.table(txt_file, sep = "\t", header = TRUE, quote = "", stringsAsFactors = FALSE)

  expand_direction(fi)
}

expand_direction <- function(fi) {
  ## each direction code maps to how source/target are swapped on the
  ## second (reverse) row; single-direction rows ("->"/"<-") are kept as-is
  split_one <- function(gene1, gene2, dir) {
    switch(dir,
      "-"   = list(c(gene1, gene2, "-"), c(gene2, gene1, "-")),
      "<->" = list(c(gene1, gene2, "<-"), c(gene2, gene1, "->")),
      "|-|" = list(c(gene1, gene2, "|-"), c(gene2, gene1, "-|")),
      "|->" = list(c(gene1, gene2, "|-"), c(gene2, gene1, "->")),
      "<-|" = list(c(gene1, gene2, "<-"), c(gene2, gene1, "-|")),
      list(c(gene1, gene2, dir))
    )
  }
  expanded <- do.call(rbind, unlist(
    Map(split_one, fi$Gene1, fi$Gene2, fi$Direction),
    recursive = FALSE
  ))
  result <- as.data.frame(expanded, stringsAsFactors = FALSE, row.names = seq_len(nrow(expanded)))
  colnames(result) <- c("source_gene", "target_gene", "direction")
  result
}
