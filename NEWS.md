# miREA 0.99.6

* Added `inst/scripts/` documenting how the bundled `background_GGI_Reactome`,
  `background_MGI`, and `toy_*` data objects were obtained and prepared, per
  Bioconductor's data-provenance requirement. `background_GGI_Reactome` is
  the 2025-04-14 Reactome Functional Interaction network release -- one of
  Reactome's own official download products, so it is covered by Reactome's
  license page statement that "all data in the Reactome database and files
  derived from that data" are CC0; `background_MGI` is built from
  Supplementary Table S2 of Hua et al. (2023, Cancer Res,
  doi:10.1158/0008-5472.CAN-20-0371); while the article itself is
  CC BY-NC-ND 4.0, Supplementary Table S2 is deposited separately on AACR's
  Figshare repository (doi:10.1158/0008-5472.22430560.v1) under CC BY 4.0,
  under which `background_MGI` is redistributed with attribution.
* Fixed `Edge_Topology()`'s `p_empirical` for `pvalueType = "std"`: the
  empirical permutation count (`nMoreExtreme`) was one-sided
  (`min(n_up, n_down)`) while the analytic `p_value` was correctly doubled
  for the two-sided case, so the two reported p-value columns were on
  inconsistent scales. `p_empirical` is now
  `min(1, 2 * (nMoreExtreme + 1) / (nPerm + 1))` for `"std"`, matching
  `p_value`'s two-sided convention. `"pos"`/`"neg"` results are unchanged.
  The same one-sided/two-sided mismatch affected the internal adaptive
  early-stopping cutoffs: since `min(n_up, n_down)` can never exceed half
  the permutations run so far, comparing it unscaled against the same
  cutoffs used for `"pos"`/`"neg"` made the stage-1 early stop unreachable,
  and the stage-2 cutoff stricter than intended, for `"std"`. Both cutoffs
  now compare `2 * min(n_up, n_down)` (matching `p_empirical`'s doubling),
  so `"std"` pathways benefit from the same early-stopping behavior as
  `"pos"`/`"neg"`. This only affects how many permutations are run for a
  pathway (`nPerm`), not the correctness of any previously reported
  `p_value`/`p_empirical`.
* Clarified that `pvalueType` does not apply to `Edge_Score2D`/
  `Edge_Network`: both use an inherently unsigned/non-negative test
  statistic with only one biologically meaningful direction (equivalent to
  `"pos"`), not a bug but previously undocumented and silently ignored by
  `miREA()`'s dispatch. `miREA()` now emits an informational `message()`
  when a non-applicable `pvalueType$Edge` is supplied for these methods.
* Consolidated the toy-data provenance script into `inst/scripts/`: the
  previously separate, privately-pathed `data-raw/generate_toy_data.R` is
  removed, and its subsampling logic is now `build_toy_data()` in
  `inst/scripts/build_toy_data.R`, parameterized on a `cancer_data_dir`
  obtainable from either the public `miREA_paper` GitHub repository or the
  manuscript's Zenodo deposit, instead of a local, non-reproducible path.
  `inst/scripts/build_toy_data.R` additionally gained
  `download_blca_counts()`/`run_blca_deseq2()` (download BLCA gene/miRNA
  counts from the GDC portal and run the tumor-vs-normal DESeq2 analysis
  that `build_toy_data()` subsamples from), and a new
  `inst/scripts/build_toy_pathway.R` reconstructs `toy_pathway` from a
  freshly downloaded Reactome pathway gene set, matched by Reactome stable
  ID. Together these make the whole `toy_*` pipeline independently
  reproducible from public sources without relying on `miREA_paper`/Zenodo.
  Added `inst/scripts/gene_name_harmonization.R` with the actual
  `check_gene_names()` helper used to build `background_MGI` and
  `background_GGI_Reactome` (biomaRt/Ensembl-based symbol mapping; corrects
  earlier, inaccurate documentation that described this step as
  HGNChelper-based), and wired `build_background_MGI.R`/
  `build_background_GGI_Reactome.R` to actually call it via new
  `harmonize_background_MGI()`/`harmonize_background_GGI()` wrappers
  instead of only describing the step in prose. Verified by actually
  re-running the scripts against live sources: the Reactome FI network and
  Hua et al. Supplementary Table S2 downloads both reproduce the bundled
  data's gene/pair sets at ~92-99% overlap (the rest attributable to the
  live Ensembl/biomaRt symbol map, not the scripts themselves); this also
  caught two real bugs, now fixed -- the hardcoded PMC download URL for
  Supplementary Table S2 now serves a bot-protection challenge page instead
  of the file (replaced with the AACR Figshare deposit's direct API
  download link), and the raw table's miRNA names (`hsa-mir-...`) were
  missing the mature-arm capitalization (`hsa-miR-...`) used throughout the
  bundled `background_MGI` (precise, uncapitalized pair matches were 0.6%
  before this fix, 91.5% after).
* `miREA()` now auto-derives a convenience default `background` per target
  from `input_data` when not supplied (`TG`/`MiR` from the gene/miRNA
  universe of the requested pathways, `Edge` from the bundled
  `background_MGI`), replacing the previous unconditional "background must
  be supplied" error. A `message()` is emitted whenever this happens, since
  the derived universe is only a convenience default that can materially
  change ORA results; if `input_data` lacks the required field, the
  previous explicit-error behavior is preserved (with updated wording).
  `Edge_ORA()`/`Edge_Score2D()` (which lack `input_data` and so cannot
  auto-derive) keep their explicit-background requirement, with wording
  updated to match. Updated the main vignette and all nine per-method
  vignettes to match: the main vignette's Step 2 no longer describes
  `background` as required, and each per-method vignette's "Run through
  `miREA()`" example no longer passes an unnecessary `background` argument
  (and, for the four methods with no `background` parameter of their own,
  no longer discusses one at all).

# miREA 0.99.5

* Fixed a broken `@examples` block in `plotHeatmapSankey()`: a multi-line
  comment was missing a leading `#` on its last line, which R CMD check
  parsed as code and failed on with a syntax error (also affecting the R
  code problem check).
* `getAllInputData()` now always computes the per-MGI `strength` and `MGI`
  columns for any `Edge_` method, not only `Edge_Score1D`/`Edge_Score2D`/
  `Edge_Topology`. Previously, building `input_data` from `Edge_ORA` or
  `Edge_Network` alone produced a `data` table missing `strength`, which
  made `plotHeatmap()`/`plotHeatmapSankey()` error when called on such
  input_data. `scoreFun`'s default/validation now applies whenever any
  `Edge_` method is requested, matching the above.
* Standardized the differential-expression threshold comparison to be
  boundary-inclusive (`>=`, not `>`) everywhere it is used: the node-based
  and edge-based DE/DEMGI definitions in `getAllInputData()`, the
  DEMGI/DEG/DEmiRs filters and heatmap `*` DE-star annotations in
  `plotHeatmap()`/`plotHeatmapSankey()`. This fixes a prior inconsistency
  where the internal Sankey-building helper already used `>=` while every
  other DE check used strict `>`, which could make a boundary-value MGI
  count as DE in one plot panel but not the other within the same
  `plotHeatmapSankey()` call. Note this also changes the DE-calling rule
  used by `TG_ORA`/`TG_Score`/`MiR_ORA`/`Edge_ORA`/`Edge_Network`'s
  enrichment analyses themselves (not only plotting), so results for MGIs
  exactly at a cutoff boundary may differ from previous releases.
* Removed the unused, dead-code-only internal `fetch_background_GGI_reactome()`
  helper: `getAllInputData()`'s `GGI_source = "Reactome"` has always loaded
  the bundled `background_GGI_Reactome` snapshot directly and never called
  this function. Corrected the accompanying `background_GGI_Reactome`
  documentation, which incorrectly described a live Reactome re-fetch path.
* Removed dead default argument values from the internal `plot_sankey()`
  helper (its single call site always passed every argument explicitly);
  also removed its `n_pathway` parameter, which the function never used
  (the top-N-enriched-pathway restriction is already applied once, upstream,
  in `build_heatmap_components()`).
* Added regression tests for the above: `Edge_ORA`/`Edge_Network`-only
  `input_data` now carries `strength` and plots successfully; the DEMGI
  classification in `plotHeatmap()`/`plotHeatmapSankey()` is independently
  re-derived and checked against the documented inclusive (`>=`) rule.

# miREA 0.99.4

* Restored consistent 4-space indentation across the R source, fixing an
  accidental partial reformat to 2-space indentation introduced while
  preparing the previous release.
* Wrapped long roxygen documentation lines, vignette prose, and the
  `DESCRIPTION` `biocViews` field to at most 80 characters, addressing the
  BiocCheck line-length and indentation NOTEs. 

# miREA 0.99.3

* Addressed comments from the first round of Bioconductor review
  (bioconductor/BiocContributions#244).
* Fixed `getAllInputData()`'s `background_GGI` fallback: a broken `load()`
  call to a path that did not exist in the installed package was replaced with a live `OmnipathR` fetch or a bundled Reactome snapshot.
* Fixed RNG handling in `Edge_Score2D()`, `Edge_Topology()`, and
  `Edge_Network()`: removed a global-environment side effect from seed
  snapshotting, draw permutations from a single seeded stream instead of
  reseeding per iteration (via `BiocParallel`'s `RNGseed` in parallel
  runs), and give `Edge_Topology()` independent per-pathway seeds.
* Fixed `Edge_Network()` silently dropping zero-valued permutation scores
  from each pathway's null distribution, which had biased the mean, SD,
  and z-score, and could drop pathways from the output entirely.
* Fixed an `NA`/zero-SD branch condition in `Edge_Score2D()`/
  `Edge_Topology()` that produced `NA` p-values.
* Fixed `Edge_Score2D()`/`Edge_Topology()` mutating caller-supplied
  data.frames in place via `data.table::setDT()`.
* Added `p_empirical`, the empirical permutation p-value, alongside the
  existing normal-approximation `p_value`, and documented
  `Edge_Topology()`'s adaptive early stopping (the actual number of
  permutations run for a pathway can be lower than `iter`).
* Clarified data provenance and licensing: `toy_pathway` now uses Reactome
  pathways (CC0) instead of the previous MSigDB/KEGG-derived set, and
  `?miREA_background_data` documents the source database, version, and
  license of `background_MGI` and `background_GGI_Reactome`.
* Added a vignette section on supplying custom `background_MGI`/
  `background_GGI`, and fixed a documented `background = NULL` fallback
  that did not match `miREA()`'s actual behavior (it always errors on a
  missing background).
* Minor documentation fixes: removed a stray reference to a nonexistent
  `Edge_TopoScore` method, corrected the `pvalueCutoff` documentation
  (pathways above, not below, the cutoff are filtered out), removed an
  invalid `decrease` argument from an internal `arrange()` call, and fixed
  several typos.
* Switched parallel computing in `Edge_Score2D()`, `Edge_Topology()`, and
  `Edge_Network()` from `parallel::makeCluster()`/`parLapply()` to
  `BiocParallel::bplapply()` with a `BPPARAM` argument, removing the
  `RhpcBLASctl` dependency.
* Added `DElogFCCutoff`, `DEpadjCutoff`, `corCutoff`, and `corPadjCutoff`
  arguments to `getAllInputData()` for thresholds that were previously
  hard-coded.
* `getAllInputData()` now accepts `DESeq2::results()`/`limma::topTable()`
  output directly as differential expression input, matched by column
  name instead of a fixed 4-column position, and its internal
  `coerce_expr_mat()` gained an `assay` argument for `SummarizedExperiment`
  input.
* Replaced several `warning()`/`stop(paste(...))` calls with `message()`/
  `stop(...)`.
* `miREAResult` gained a `setValidity()` method and slot-name validation
  in `$`/`[[`, and now records methods that failed, with their error
  messages, instead of only emitting a warning.
* Fixed `plotSummary()` returning a message string instead of its plots
  invisibly when saving to `plot_path`.
* Removed unused internal functions `ranknorm_pos()` and `sigmoid_pos()`.
* Reduced the size of the bundled toy datasets to the 1,142 genes and 790
  miRNAs actually used by `toy_pathway`.
* Added tests for seed reproducibility (the same seed gives identical
  results, `seed = NULL` gives different results across runs), input
  immutability, and the `background_GGI = NULL` fallback path. 
* Unit test coverage is now 92.4% (`covr::package_coverage()`).
* Noted the recommended `iter` (>= 1000) and the expected runtime of
  `Edge_Topology()`/`Edge_Network()` on real-sized data in the vignette.
* Added nine additional vignettes, one per enrichment method, alongside
  the existing Quick Start vignette.

# miREA 0.99.0

* Initial Bioconductor submission.
* Four node-based and five edge-based miRNA-oriented enrichment methods:
  `TG_ORA`, `TG_Score`, `MiR_ORA`, `MiR_Score`, `Edge_ORA`, `Edge_Score1D`,
  `Edge_Score2D`, `Edge_Topology`, `Edge_Network`.
* `getAllInputData()` to prepare method-specific input data from raw
  expression and differential-expression tables.
* `plotSummary()`, `plotHeatmap()`, and `plotHeatmapSankey()` for
  visualizing and comparing enrichment results.
