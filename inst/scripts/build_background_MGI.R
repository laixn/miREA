## Reconstructs how background_MGI (bundled in data/) was originally built
## from Hua et al. (2023) Supplementary Table S2. Not run during R CMD
## build/check; this is provenance documentation, not part of the installed
## package.
##
## Hua, X., Li, Y., Pentaparthi, S.R., et al. (2023). Landscape of MicroRNA
## Regulatory Network Architecture and Functional Rerouting in Cancer.
## Cancer Res, 83, 59-73. DOI: 10.1158/0008-5472.CAN-20-0371.
##
## Supplementary Table S2 ("suppst2.txt") is the non-cancer-specific, global
## set of predicted miRNA-gene interactions (miRNA, Gene, site_number,
## site_loci, site_score, region), derived by the paper's authors from
## TargetScan/RNA22/RNAhybrid site-level predictions filtered by AGO CLIP-seq
## support (see Methods in the paper). It is a ~19MB flat text file, publicly
## downloadable from the journal's PMC mirror (no web-tool query or access
## restriction involved):
## https://pmc.ncbi.nlm.nih.gov/articles/instance/9811166/bin/can-20-0371_supplementary_data_suppst2.txt
##
## The paper is published under the CC BY-NC-ND 4.0 license (Creative
## Commons Attribution-NonCommercial-NoDerivatives). No separate license is
## stated for the supplementary data tables specifically. Because
## background_MGI (built from steps 1-2 below) is a *derivative* of
## Supplementary Table S2 (deduplicated + gene-symbol harmonized), and is
## bundled/redistributed as part of this package, there is a real
## uncertainty about whether this is permitted by the "NoDerivatives" clause
## of CC BY-NC-ND. This package does not attempt to resolve that legal
## question; it is disclosed here and in README.md for transparency. This
## script intentionally does not bundle a copy of Supplementary Table S2
## itself -- it only documents how to download it from the link above and
## reproduce background_MGI from it.
##
## Step 1: download and read Supplementary Table S2, then reduce the
## site-level predictions to distinct miRNA-gene pairs.
build_background_MGI_from_supp_table_s2 <- function(
    url = "https://pmc.ncbi.nlm.nih.gov/articles/instance/9811166/bin/can-20-0371_supplementary_data_suppst2.txt") {
  tmp_file <- tempfile(fileext = ".txt")
  on.exit(unlink(tmp_file), add = TRUE)
  utils::download.file(url, destfile = tmp_file, quiet = TRUE, mode = "wb")

  bg_global <- utils::read.table(tmp_file, sep = "\t", header = TRUE,
                                  quote = "", stringsAsFactors = FALSE)
  unique(bg_global[, c("miRNA", "Gene")])
}

## Step 2: harmonize gene symbols to the current HGNC nomenclature. The
## manuscript used check_gene_names() (HGNChelper-based symbol lookup); see
## https://github.com/laixn/miREA_paper, data/raw_data/background/raw/MGI/
## (background_mirv22_gene_untransformed.csv -> background_MGI_HGNChelper.csv,
## with log_geneNameCheck recording the exact remapping/removal decisions)
## and R/lib.R for the harmonization code actually used. That step is not
## reproduced verbatim here because it depends on a live HGNChelper symbol
## map that is updated independently of this package; consult the
## miREA_paper repository for the exact snapshot used for the bundled
## background_MGI (miRBase/HGNC symbols v115, 09/2025).
