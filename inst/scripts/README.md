# inst/scripts/

Documents how the data objects bundled in `data/` were obtained and
prepared, per the Bioconductor package guidelines
(https://contributions.bioconductor.org, "Package data" chapter). These
files are provenance documentation, not part of the installed package code
path, and are not run during `R CMD build`/`check`.

All source data used is public (TCGA GDC open-tier access, published journal
supplementary data, Reactome's public FI network download) -- none of it
involves dbGaP-controlled or otherwise access-restricted data.

- `build_background_GGI.R` -- `background_GGI_Reactome`, built from the
  Reactome Functional Interaction network's 2025-04-14 dated release
  (CC0-licensed). Fully executable.
- `build_background_MGI.R` -- `background_MGI`, built from Hua et al. (2023)
  Supplementary Table S2 (deduplicated to distinct miRNA-gene pairs, then
  harmonized to current HGNC gene symbols). The download + dedup step is
  executable; the HGNC harmonization step points to the authoritative code
  in the `miREA_paper` repository rather than being reproduced here.
- `build_toy_data.R` -- the four `toy_*` TCGA-derived datasets and
  `toy_pathway`. The underlying TCGA BLCA differential expression pipeline
  spans several manual steps not reproducible as a single script, and is
  documented descriptively, pointing to the `miREA_paper` repository for
  the actual processed intermediate files; the final subsampling step onto
  this package's bundled `toy_*` objects is reproducible via
  `build_toy_data()`, given a local copy of `miREA_paper`'s or the Zenodo
  deposit's `data/raw_data/cancer_data` directory.

Full, canonical analysis code for the associated manuscript (including the
complete data-generation pipeline these scripts summarize) is at
https://github.com/laixn/miREA_paper.
