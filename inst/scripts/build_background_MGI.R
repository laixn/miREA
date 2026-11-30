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
## support (see Methods in the paper). It is a ~19MB flat text file, publicly
## downloadable from the journal's PMC mirror:
## https://pmc.ncbi.nlm.nih.gov/articles/instance/9811166/bin/can-20-0371_supplementary_data_suppst2.txt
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
## Step 1: download and read Supplementary Table S2, then reduce the
## site-level predictions to distinct miRNA-gene pairs.
build_background_MGI_from_supp_table_s2 <- function(
    url = "https://pmc.ncbi.nlm.nih.gov/articles/instance/9811166/bin/can-20-0371_supplementary_data_suppst2.txt") {
    tmp_file <- tempfile(fileext = ".txt")
    on.exit(unlink(tmp_file), add = TRUE)
    utils::download.file(url, destfile = tmp_file, quiet = TRUE, mode = "wb")

    bg_global <- utils::read.table(tmp_file,
        sep = "\t", header = TRUE,
        quote = "", stringsAsFactors = FALSE
    )
    unique(bg_global[, c("miRNA", "Gene")])
}

## Step 2: harmonize gene symbols to the current HGNC nomenclature. The
## manuscript used check_gene_names() (HGNChelper-based symbol lookup). See
## https://github.com/laixn/miREA_paper, data/raw_data/background/raw/MGI/
## (background_mirv22_gene_untransformed.csv -> background_MGI_HGNChelper.csv,
## with log_geneNameCheck recording the exact remapping/removal decisions)
## and R/lib.R for the harmonization code actually used. That step is not
## reproduced verbatim here because it depends on a live HGNChelper symbol
## map that is updated independently of this package. Consult the
## miREA_paper repository for the exact snapshot used for the bundled
## background_MGI (miRBase/HGNC symbols v115, 09/2025).
