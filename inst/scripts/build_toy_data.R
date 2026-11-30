## Documents how the bundled toy_* example datasets were derived. This file
## is descriptive, not a one-click reproducible script: the pipeline spans
## several manual steps over TCGA BLCA cohort data and local differential
## expression runs. It is not run during R CMD build/check.
##
## Authoritative source: https://github.com/laixn/miREA_paper
##   - data/raw_data/cancer_data/{DEG,DEmiR,paired}/BLCA_*.csv holds the
##     processed BLCA differential-expression and paired-sample expression
##     data that toy_gene_mat/toy_gene_DEdata/toy_mir_mat/toy_mir_DEdata are
##     subsampled from (see this package's own data-raw/generate_toy_data.R
##     for the subsampling step).
##   - data/raw_data/pathway/Reactome/ holds the processed Reactome pathway
##     gene sets (v94, 2,766 pathways, updated 09/2025; see R/data.R) that
##     toy_pathway's 10 pathways are selected from.
##
## Pipeline summary (BLCA cohort, all steps use public, non-dbGaP-restricted
## TCGA GDC data):
##   1. Download BLCA miRNA-seq and RNA-seq (gene expression) raw counts from
##      the GDC data portal (https://portal.gdc.cancer.gov/), open-tier
##      access, no controlled-access authorization required.
##   2. Run differential expression (DESeq2) separately for genes and
##      miRNAs between tumor and normal samples, producing
##      BLCA_DEG.csv/BLCA_DEmiR.csv (log2FC, stat, padj).
##   3. Restrict candidate miRNA-gene pairs to those present in
##      background_MGI (see build_background_MGI.R), compute Spearman
##      correlation between each miRNA/gene pair's paired tumor-sample
##      expression, producing the paired BLCA_data.csv used as
##      input_data$data$Edge_Score2D/Edge_Topology's underlying MGI table.
##   4. toy_gene_mat/toy_mir_mat/toy_gene_DEdata/toy_mir_DEdata in this
##      package are a fixed, downsampled subset of the above, selected by
##      data-raw/generate_toy_data.R (see that file for the exact sampling
##      logic and random seed).
##   5. toy_pathway is a fixed, independently-curated set of 10 Reactome
##      pathways (not subsampled from the above BLCA run); see R/data.R for
##      the exact selection criterion (lowest (padj, p_value) in the
##      Edge_Score1D output of the full manuscript BLCA run).
##
## Steps 1-3 are not re-executable from this script: the raw per-sample GDC
## count files and the intermediate processed_data/DE/{gene,miRNA}/*.csv
## files live outside this repository (see miREA_paper for the closest
## equivalent artifacts). This file exists to document the chain of custody
## for Bioconductor review, not to provide a literal one-click rebuild.
