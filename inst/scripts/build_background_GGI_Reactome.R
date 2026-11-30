## Reconstructs how code/miREA_pkg/data/background_GGI_Reactome.rda was originally
## built from Reactome's Functional Interaction (FI) network. The package itself does not 
## fetch this live at runtime but provide the bundled one (see data(background_GGI_Reactome)). 
##
## After the step below, background_GGI_Reactome.csv additionally went
## through a gene-symbol harmonization pass via harmonize_background_GGI()
## (check_gene_names(), biomaRt/Ensembl-based alias mapping, see
## gene_name_harmonization.R in this directory), applied separately to the
## source_gene and target_gene columns.

## ---- Reactome ----------------------------------------------------------
## Input: the Reactome Functional Interaction (FI) network flat file,
## distributed as "FIsInGene_<date>_with_annotations.txt" from Reactome's
## download page (https://reactome.org/download-data,
## https://reactome.org/download/tools/ReactomeFIs/, the 2025-04-14 release). 
## The FI network is one of Reactome's own official download products 
## (served from reactome.org/download), and Reactome's license page 
## (https://reactome.org/license) states that "all data in the
## Reactome database and files derived from that data" are licensed CC0 --
## which covers this file as a whole, as published by Reactome.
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
            "-" = list(c(gene1, gene2, "-"), c(gene2, gene1, "-")),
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

## Assumes the working directory is inst/scripts/ (where this file and
## gene_name_harmonization.R both live); adjust the source() path otherwise.
harmonize_background_GGI <- function(background_ggi) {
    source("gene_name_harmonization.R", local = TRUE)
    background_ggi <- check_gene_names(df = background_ggi, colname = "source_gene")$result
    check_gene_names(df = background_ggi, colname = "target_gene")$result
}
