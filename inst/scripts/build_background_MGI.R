## Reconstructs how code/miREA_pkg/data/background_MGI.rda was originally built
## from Hua et al. (2023) Supplementary Table S2. This is provenance documentation,
## not part of the installed package.
##
## Source: Hua, X., Li, Y., Pentaparthi, S.R., et al. (2023). Landscape of MicroRNA
## Regulatory Network Architecture and Functional Rerouting in Cancer.
## Cancer Res, 83, 59-73. Article DOI: 10.1158/0008-5472.CAN-20-0371.
##
## Supplementary Table S2 ("suppst2.txt") is the non-cancer-specific, global
## set of predicted miRNA-gene interactions (miRNA, Gene, site_number,
## site_loci, site_score, region), derived by the paper's authors from
## TargetScan/RNA22/RNAhybrid site-level predictions filtered by AGO CLIP-seq
## support (see Methods in the paper). It is a ~19MB flat text file. The
## journal's PMC mirror URL (pmc.ncbi.nlm.nih.gov/articles/instance/...)
## now serves a bot-protection challenge page instead of the file to
## unauthenticated HTTP clients; the AACR Figshare deposit (same CC BY 4.0
## dataset cited below) serves it directly via its API, used here instead.
##
## While the article itself is published under CC BY-NC-ND 4.0,
## Supplementary Table S2 is deposited separately on AACR's Figshare data
## repository (dataset DOI: 10.1158/0008-5472.22430560.v1) under the
## Creative Commons Attribution 4.0 International (CC BY 4.0) license
## (https://creativecommons.org/licenses/by/4.0/), which permits
## redistribution and derivative works, subject to attribution.
## background_MGI (built from steps 1-2 below) is a derivative of
## Supplementary Table S2 (deduplicated + gene-symbol harmonized) and is
## redistributed as part of this package under those CC BY 4.0 terms, with
## attribution to Hua et al. (2023) as given above.
##
## Step 1: download and read Supplementary Table S2, reduce the
## site-level predictions to distinct miRNA-gene pairs, and correct the
## mature-miRNA name casing: Supplementary Table S2 writes every miRNA as
## "hsa-mir-...", but standard miRBase nomenclature (and the bundled
## background_MGI) capitalizes the mature arm product as "hsa-miR-...",
## reserving lowercase "mir" for the precursor/gene locus. Confirmed by
## comparing a freshly downloaded copy against the bundled background_MGI:
## case-insensitive pairs match at ~92%, but only ~0.6% match exactly
## without this fix, confirming casing (not gene-symbol harmonization) is
## the dominant source of mismatch at this step.
build_background_MGI_from_supp_table_s2 <- function(
    url = "https://ndownloader.figshare.com/files/39876895") {
    tmp_file <- tempfile(fileext = ".txt")
    on.exit(unlink(tmp_file), add = TRUE)
    utils::download.file(url, destfile = tmp_file, quiet = TRUE, mode = "wb")

    bg_global <- utils::read.table(tmp_file,
        sep = "\t", header = TRUE,
        quote = "", stringsAsFactors = FALSE
    )
    bg_global$miRNA <- gsub("mir", "miR", bg_global$miRNA)
    unique(bg_global[, c("miRNA", "Gene")])
}

## Step 2: harmonize gene symbols to current Ensembl/HGNC gene names via
## biomaRt, dropping genes with no alias mapping. Depends on a live
## Ensembl/biomaRt symbol map that is updated independently of this
## package, so re-running it will not necessarily reproduce the exact
## bundled snapshot (miRBase/HGNC symbols as of 09/2025).
## Assumes the working directory is inst/scripts/ (where this file and
## gene_name_harmonization.R both live); adjust the source() path otherwise.
harmonize_background_MGI <- function(background_mgi) {
    source("gene_name_harmonization.R", local = TRUE)
    check_gene_names(df = background_mgi, colname = "Gene")$result
}
