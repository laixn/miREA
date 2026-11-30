# miREA: a network-based tool for edge-based microRNA-oriented enrichment analysis

[![Static Badge](https://img.shields.io/badge/Preprint-bioRxiv-darkred)](https://doi.org/10.64898/2026.02.27.708509)
[![Static Badge](https://img.shields.io/badge/ZENODO-10.5281/zenodo.18803208-red)](https://zenodo.org/records/18803209)

We present miRNA-oriented Enrichment Analysis (**miREA**) framework, which
integrates miRNA-gene interaction (**MGI**) networks with miRNA and gene
transcriptomic data to improve functional interpretation of miRNAs.

miREA is designed to address the intrinsic many-to-many regulatory
interactions of MGIs and reduce biases introduced by conventional
node-centric enrichment approaches, by explicitly modeling **miRNA-gene
regulatory networks**, **pathway topology**, and **expression-informed MGI
edge scores**.

![Workflow](Figure1.png)

---

## Key Features

* miREA leverages **MGI** for network-based pathway enrichment analysis.
* miREA designs **MGI scores** to characterize regulatory strengths of MGIs.
* miREA implements **four node-based methods** and **five edge-based
  methods**, spanning over-representation, scoring-based, topology-aware, and
  network propagation approaches.
* The edge-based methods **outperform** node-based methods in sensitivity and
  biological interpretability.
* miREA elucidates **miRNA-gene-pathway regulatory mechanisms** in bladder
  cancer.

---

## Installation

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("miREA")
```

The development version can be installed directly from GitHub.

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("laixn/miREA")
```

## Usage

See `vignette("miREA")` for a full worked example using the small example
dataset bundled with the package (`?miREA_example_data`), covering the full
workflow from `getAllInputData()` to `miREA()` to
`plotSummary()`/`plotHeatmap()`/`plotHeatmapSankey()`.

```r
library(miREA)
vignette("miREA", package = "miREA")
```

Every exported function also has a runnable example on its own help page,
e.g. `?Edge_ORA`, `?Edge_Score1D`.

## Output

miREA returns results containing the following.

* a list named `input_data` for the input data of miREA.
* a list named `result` for the enrichment result, including parameters,
  valid methods, time for different methods, and a data.frame for each
  method.
* visualization plots for methods comparison, and heatmap/Sankey plots for
  each edge-based method to explore the miRNA-gene-pathway regulatory
  mechanisms discovered.

All raw data, processed data, and original results for the various cancer
types and pathway sets used in the miREA manuscript have been deposited at
[![Static Badge](https://img.shields.io/badge/ZENODO-grey)](https://zenodo.org/records/18803209).

---

## Third-party data licensing

This package is distributed under the Artistic License 2.0. At runtime it
can retrieve molecular interaction data from [Omnipath](https://omnipathdb.org/)
(via `OmnipathR`) and/or bundle a [Reactome](https://reactome.org/) Functional
Interaction network snapshot, and it bundles a `background_MGI` snapshot
derived from a published journal article. These are not the same thing as
the package's own license, as summarized below.

* **Reactome**: the bundled `background_GGI_Reactome` snapshot (the
  2025-04-14 Functional Interaction network release) is one of Reactome's
  own official download products. Reactome's
  [license page](https://reactome.org/license) states that "all data in the
  Reactome database and files derived from that data" are licensed
  [CC0](https://reactome.org/license) (public domain dedication), which
  covers this file as a whole, as published by Reactome, with no usage
  restrictions, not even attribution.
* **`background_MGI` / Hua et al. (2023)**: `background_MGI` is derived from
  Supplementary Table S2 of Hua, X., Li, Y., Pentaparthi, S.R., et al.
  (2023), "Landscape of MicroRNA Regulatory Network Architecture and
  Functional Rerouting in Cancer," *Cancer Research*, 83, 59-73
  (article doi:10.1158/0008-5472.CAN-20-0371). While the article itself is
  published under
  [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/),
  Supplementary Table S2 is deposited separately on AACR's Figshare data
  repository (dataset doi:10.1158/0008-5472.22430560.v1) under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), which permits
  redistribution and derivative works (including commercial use), subject
  to attribution. `background_MGI` is a derivative of that table
  (deduplicated to distinct miRNA-gene pairs and harmonized to current HGNC
  gene symbols; see `inst/scripts/build_background_MGI.R`) and is
  redistributed here under the same CC BY 4.0 terms, with attribution to
  Hua et al. (2023) as given above.
* **Omnipath**: Omnipath aggregates interactions from many underlying
  databases, each carrying its own license, some of which restrict
  commercial use. `getAllInputData(..., GGI_source = "Omnipath")` fetches
  Omnipath's **full, unfiltered** interaction set live (not bundled with the
  package), and miREA does not filter by license or source. Omnipath/OmnipathR
  does expose a `license` argument intended for this, but in our testing it
  did not actually narrow the returned interactions, so rather than give a
  false impression of filtering, miREA returns the data as-is. If your use
  case requires a license-restricted subset (e.g. commercially-licensed
  sources only), filter it yourself, for example using
  `OmnipathR::resource_info()` to inspect each source's license, and supply
  the result via `background_GGI`.

The Artistic License 2.0 of this package does **not** extend to such
third-party data. Users are responsible for ensuring their use of retrieved
interaction data complies with the applicable source licenses.

---

## Citation

Zhesi Zhang, Xin Lai. miREA: a network-based tool for microRNA-oriented enrichment
analysis. Submitted (2026).

```bibtex
@article{Zhang_miREA_2026,
  title={miREA: a network-based tool for microRNA-oriented enrichment analysis},
  author={Zhesi Zhang, Xin Lai},
  journal={PLoS Computational Biology, Accepted},
  preprint={bioRxiv: 10.64898/2026.02.27.708509},
  year={2026}}
```

---

© [Lai Lab](https://sites.google.com/view/lai-lab). This package is available under the [Artistic-2.0](https://opensource.org/licenses/Artistic-2.0) license.
