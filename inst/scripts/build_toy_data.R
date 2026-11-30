## Documents how the bundled toy_* example datasets were derived, and
## reproduces the subsampling step (Step 4 below) that produces
## toy_gene_mat/toy_gene_DEdata/toy_mir_mat/toy_mir_DEdata from the
## manuscript's own deposited BLCA differential-expression/expression data.
##
## Authoritative source for the full pipeline (including the parts not
## reproduced here): https://github.com/laixn/miREA_paper
##   - data/raw_data/cancer_data/{DEG,DEmiR,paired}/BLCA_*.csv holds the
##     processed BLCA differential-expression and paired-sample expression
##     data that Step 4 subsamples from -- the same deposit toy_pathway's 10
##     Reactome pathways were themselves selected from (see R/data.R; the
##     enrichment run under data/input_data/{hallmark,Reactome}/
##     BLCA_*_input_data.RData shares this same underlying DE/expression data
##     regardless of which pathway database was tested downstream).
##   - data/raw_data/pathway/Reactome/ holds the processed Reactome pathway
##     gene sets (v94, 2,766 pathways, updated 09/2025; see R/data.R) that
##     toy_pathway's 10 pathways are selected from.
##
## Pipeline summary (BLCA cohort, all steps use public TCGA GDC data):
##   1. Download BLCA miRNA-seq and RNA-seq (gene expression) raw counts from
##      the GDC data portal (https://portal.gdc.cancer.gov/), open-tier
##      access, no controlled-access authorization required.
##   2. Run differential expression (DESeq2) separately for genes and
##      miRNAs between tumor and normal samples, producing
##      BLCA_DEG.csv/BLCA_DEmiR.csv (log2FC, stat, padj).
##   3. Restrict candidate miRNA-gene pairs to those present in
##      background_MGI (see build_background_MGI.R), compute Spearman
##      correlation between each miRNA/gene pair's paired tumor-sample
##      expression, producing the paired BLCA_data.csv.
##   4. toy_gene_mat/toy_mir_mat/toy_gene_DEdata/toy_mir_DEdata in this
##      package are a fixed, downsampled subset of the above (see
##      build_toy_data() below for the exact sampling logic).
##   5. toy_pathway is a fixed, independently-curated set of 10 Reactome
##      pathways. They were selected as the top 10 enriched pathways in
##      Edge_Score1D output of the full BLCA run with smallest padj values.
##
## Steps 1-3 are not re-executable from this script: the raw per-sample GDC
## count files and the intermediate processed_data/DE/{gene,miRNA}/*.csv
## files are not part of this package. This file exists to document the
## chain of custody for Bioconductor review, and to make Step 4 (the only
## step with a direct, fixed input -> output mapping onto this package's
## bundled data) exactly reproducible.
##
## ---- Step 4: subsample the deposited BLCA data (executable) -------------
## Input: the processed BLCA DE/expression tables, available from either of:
##   - https://github.com/laixn/miREA_paper, under
##     data/raw_data/cancer_data/{DEG,DEmiR,paired}/BLCA_*.csv (~106MB
##     total for BLCA; this repository only carries the BLCA subset used by
##     this package, not the full multi-cancer-type collection below).
##   - the manuscript's Zenodo deposit (10.5281/zenodo.18803209,
##     https://zenodo.org/records/18803209, archive "miREA-code-data.zip",
##     10.4GB), which additionally covers every cancer type analyzed in the
##     manuscript, not just BLCA. Use this if full, immutable-DOI provenance
##     matters more than download size.
## Either way, pass the path to the extracted/cloned `data/raw_data/cancer_data`
## subdirectory as `cancer_data_dir` below.
##
## Filtering: We keep all samples and differential expression analysis results.
## Genes/miRNAs are restricted by the following criteria:
##   - genes: must belong to one of toy_pathway's 10 Reactome pathways
##     (unique(toy_pathway$gene)).
##   - miRNAs: must target one of those genes via background_MGI, AND be
##     DE-testable in BLCA_DEmiR.csv.
## Resulting sizes: 1,145 pathway genes (1,142 with a DESeq2 result), 790 miRNAs,
## 403 tumor samples for both toy_gene_mat (1,145 x 403) and toy_mir_mat (790 x 403).
##
## toy_pathway.rda/background_MGI.rda/background_GGI_Reactome.rda are NOT
## regenerated here (unchanged; toy_pathway is an independently-curated,
## fixed set of 10 Reactome pathways, and background_MGI/GGI are shipped in
## full, undownsampled form). This function only (re)builds the four
## TCGA-derived toy_* objects.
build_toy_data <- function(cancer_data_dir, pkg_dir = ".") {
    gene_DEdata <- data.table::fread(
        file.path(cancer_data_dir, "DEG", "BLCA_DEG.csv"),
        select = c("gene", "log2FoldChange", "stat", "padj")
    )
    mir_DEdata <- data.table::fread(
        file.path(cancer_data_dir, "DEmiR", "BLCA_DEmiR.csv"),
        select = c("miRNA", "log2FoldChange", "stat", "padj")
    )

    ## paired/BLCA_{gene,mir}_TP.csv: raw counts, tumor samples only (unnamed
    ## first column holds the gene/miRNA symbol).
    gene_mat <- data.table::fread(file.path(cancer_data_dir, "paired", "BLCA_gene_TP.csv"))
    gene_mat <- as.data.frame(gene_mat, check.names = FALSE)
    rownames(gene_mat) <- gene_mat[[1]]
    gene_mat[[1]] <- NULL

    mir_mat <- data.table::fread(file.path(cancer_data_dir, "paired", "BLCA_mir_TP.csv"))
    mir_mat <- as.data.frame(mir_mat, check.names = FALSE)
    rownames(mir_mat) <- mir_mat[[1]]
    mir_mat[[1]] <- NULL

    load(file.path(pkg_dir, "data", "toy_pathway.rda"))
    load(file.path(pkg_dir, "data", "background_MGI.rda"))

    pathway_genes <- unique(toy_pathway$gene)

    pathway_mirs <- unique(background_MGI$miRNA[background_MGI$gene %in% pathway_genes])
    pathway_mirs <- intersect(pathway_mirs, mir_DEdata$miRNA)

    missing_from_DEdata <- setdiff(pathway_genes, gene_DEdata$gene)
    if (length(missing_from_DEdata) > 0) {
        message(
            length(missing_from_DEdata), " pathway gene(s) have no DESeq2 result (independent filtering): ",
            paste(missing_from_DEdata, collapse = ", ")
        )
    }

    toy_gene_DEdata <- as.data.frame(gene_DEdata[gene_DEdata$gene %in% pathway_genes, ])
    colnames(toy_gene_DEdata) <- c("gene", "log2FoldChange", "stat", "padj")

    toy_mir_DEdata <- as.data.frame(mir_DEdata[mir_DEdata$miRNA %in% pathway_mirs, ])
    colnames(toy_mir_DEdata) <- c("miRNA", "log2FoldChange", "stat", "padj")

    toy_gene_mat <- gene_mat[rownames(gene_mat) %in% pathway_genes, , drop = FALSE]
    toy_mir_mat <- mir_mat[rownames(mir_mat) %in% pathway_mirs, , drop = FALSE]

    message(nrow(toy_gene_DEdata), " genes / ", ncol(toy_gene_mat), " tumor samples in toy_gene_mat/toy_gene_DEdata.")
    message(nrow(toy_mir_DEdata), " miRNAs / ", ncol(toy_mir_mat), " tumor samples in toy_mir_mat/toy_mir_DEdata.")

    list(
        toy_gene_DEdata = toy_gene_DEdata,
        toy_mir_DEdata = toy_mir_DEdata,
        toy_gene_mat = toy_gene_mat,
        toy_mir_mat = toy_mir_mat
    )
}

## ---- Save (not run automatically) ---------------------------------------
## toy_data <- build_toy_data(cancer_data_dir = "/path/to/miREA-code-data/data/raw_data/cancer_data")
## list2env(toy_data, envir = environment())
## usethis::use_data(toy_gene_DEdata, overwrite = TRUE, compress = "xz")
## usethis::use_data(toy_mir_DEdata, overwrite = TRUE, compress = "xz")
## usethis::use_data(toy_gene_mat, overwrite = TRUE, compress = "xz")
## usethis::use_data(toy_mir_mat, overwrite = TRUE, compress = "xz")
