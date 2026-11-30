# inst/scripts/

Documents how the data objects bundled in `data/` were obtained and
prepared, per the Bioconductor package guidelines
(https://contributions.bioconductor.org, "Package data" chapter). These
files are provenance documentation, not part of the installed package code
path, and are not run during `R CMD build`/`check`.

All source data used is public (TCGA GDC open-tier access, published journal
supplementary data, Reactome's public FI network/pathway downloads) -- none
of it involves dbGaP-controlled or otherwise access-restricted data. These
scripts document an independently reproducible construction path from those
public sources. They are not a guarantee of reproducing the manuscript's own
frozen results, which are available via Zenodo (10.5281/zenodo.18803209) and
the `miREA_paper` GitHub repository.

- `build_background_GGI_Reactome.R` -- `background_GGI_Reactome`, built from
  the Reactome Functional Interaction network's 2025-04-14 dated release
  (CC0-licensed), then harmonized via `harmonize_background_GGI()` (calls
  `check_gene_names()` from `gene_name_harmonization.R`). Fully executable.
- `build_background_MGI.R` -- `background_MGI`, built from Hua et al. (2023)
  Supplementary Table S2 (deduplicated to distinct miRNA-gene pairs), then
  harmonized via `harmonize_background_MGI()` (calls `check_gene_names()`
  from `gene_name_harmonization.R`). Fully executable.
- `gene_name_harmonization.R` -- `check_gene_names()`/`gene_ensembl2name()`,
  the biomaRt/Ensembl-based gene-symbol harmonization helpers called by
  `build_background_MGI.R`/`build_background_GGI_Reactome.R`.
- `build_toy_data.R` -- the four TCGA-derived `toy_*` datasets.
  `download_blca_counts()`/`run_blca_deseq2()` download BLCA gene/miRNA
  counts from the GDC portal and run the tumor-vs-normal DESeq2 analysis;
  `build_toy_data()` subsamples the result to `toy_pathway`'s genes/miRNAs.
  Fully executable.
- `build_toy_pathway.R` -- `toy_pathway`, reconstructed from a freshly
  downloaded Reactome pathway gene set, matched by Reactome stable ID.
  Fully executable.

Requires (only to run these scripts, not declared in `DESCRIPTION` since
they are not used by the installed package itself): `TCGAbiolinks`,
`SummarizedExperiment`, `DESeq2`, `miRBaseConverter`, `biomaRt`,
`data.table`.

Full, canonical analysis code for the associated manuscript is at
https://github.com/laixn/miREA_paper.
