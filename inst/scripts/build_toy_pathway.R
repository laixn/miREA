## Reconstructs how code/miREA_pkg/data/toy_pathway.rda was originally built.
## toy_pathway is a fixed, independently-curated set of 10 Reactome pathways
## (originally selected as the 10 pathways with smallest padj in the
## Edge_Score1D output of the full-cohort BLCA run -- not reproduced here,
## since it requires the full, non-downsampled BLCA enrichment run; see
## build_toy_data.R). This script instead reconstructs the same 10
## pathways' gene membership from a freshly downloaded Reactome pathway
## gene set, matched by Reactome stable ID (`id_map` below) rather than
## display name, since Reactome documents stable IDs -- not names -- as the
## identifier guaranteed to persist across releases; gene membership itself
## can still differ slightly from the bundled v94 snapshot, since
## Reactome's current-release GMT download has no dated/archived URL to pin
## to. Any ID not found in the downloaded file is skipped with a message(),
## not an error.
build_toy_pathway <- function(gmt_url = "https://reactome.org/download/current/ReactomePathways.gmt.zip") {
    id_map <- c(
        "Cell Cycle" = "R-HSA-1640170",
        "Cell Cycle, Mitotic" = "R-HSA-69278",
        "IL-6-type cytokine receptor ligand interactions" = "R-HSA-6788467",
        "Interferon alpha/beta signaling" = "R-HSA-909733",
        "Interleukin-4 and Interleukin-13 signaling" = "R-HSA-6785807",
        "Interleukin-6 family signaling" = "R-HSA-6783589",
        "Negative regulation of TCF-dependent signaling by WNT ligand antagonists" = "R-HSA-3772470",
        "Reelin signalling pathway" = "R-HSA-8866376",
        "Signaling by Interleukins" = "R-HSA-449147",
        "WNT ligand biogenesis and trafficking" = "R-HSA-3238698"
    )

    tmp_zip <- tempfile(fileext = ".zip")
    tmp_dir <- tempfile()
    dir.create(tmp_dir)
    on.exit(unlink(c(tmp_zip, tmp_dir), recursive = TRUE), add = TRUE)
    utils::download.file(gmt_url, destfile = tmp_zip, quiet = TRUE, mode = "wb")
    utils::unzip(tmp_zip, exdir = tmp_dir)
    gmt_file <- list.files(tmp_dir, pattern = "\\.gmt$", full.names = TRUE)[1]

    lines <- strsplit(readLines(gmt_file), "\t")
    ids <- vapply(lines, `[[`, character(1), 2)

    result <- list()
    for (name in names(id_map)) {
        idx <- match(id_map[[name]], ids)
        if (is.na(idx)) {
            message("Reactome ID ", id_map[[name]], " (", name, ") not found in the downloaded gmt; skipping.")
            next
        }
        genes <- lines[[idx]][-(1:2)]
        result[[name]] <- data.frame(pathway = name, gene = genes)
    }
    do.call(rbind, result)
}

## ---- Save (not run automatically) ---------------------------------------
## toy_pathway <- build_toy_pathway()
## usethis::use_data(toy_pathway, overwrite = TRUE, compress = "xz")
