# Targeted single-cell RNA-seq analysis of chemoresistant SUM159 cells (GSE266351)

R code for manuscript Methods Sections 2.4–2.9, reconstructed from the supplied author script.

## Data source and design

[GEO GSE266351](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266351); associated publication [PMID 38999963](https://pubmed.ncbi.nlm.nih.gov/38999963/). This is a BD Rhapsody Onco-BC targeted single-cell expression panel, not whole-transcriptome scRNA-seq. The workflow begins with the GEO-supplied MTX/TSV count matrices, not FASTQ reads. The six populations were multiplexed into two GEO records, with no biological replicates provided.

| Population | GEO record | SampleTag | Local sample folder | Previous retained cells |
|---|---|---:|---|---:|
| 2D Naive | GSM8245469 | 1 | parental_attached | 5305 |
| 2D Doxorubicin | GSM8245469 | 3 | doxorubicin_attached | 7032 |
| 2D Paclitaxel | GSM8245469 | 2 | paclitaxel_attached | 5896 |
| 3D Naive | GSM8245470 | 4 | parental_spheroid | 4362 |
| 3D Doxorubicin | GSM8245470 | 8 | doxorubicin_spheroid | 3776 |
| 3D Paclitaxel | GSM8245470 | 6 | paclitaxel_spheroid | 3751 |
| Total | | | | 30122 |

The original processed object contained 373 merged features, 293 variable features, and eight clusters. These are verification targets, not hard-coded results.

## Repository files

- GSE266351_final_analysis.R — full analysis workflow.
- install_dependencies.R — optional setup.
- README.md — instructions and methodological notes.
- .gitignore — excludes raw data, result directories, objects and R session state.

## Setup and execution

Use a clean R session and a compatible R/Bioconductor environment. The manuscript draft specified R 4.4.0 and Seurat v5; the earlier author session reported Seurat 5.5.0. Verify actual versions from the final run. A lockfile is not supplied because the complete prior package environment was unavailable.

Run once, then restart R:

    source("install_dependencies.R")

The program obtains GSE266351_RAW.tar from GEO if the six sample folders are absent. Alternatively, manually download the archive from the GEO series page and place it in the data directory or use the six existing sample directories. Each directory must contain barcodes.tsv.gz, features.tsv.gz and matrix.mtx.gz.

Default input:

    data/GSE266351/
      doxorubicin_attached/
      doxorubicin_spheroid/
      paclitaxel_attached/
      paclitaxel_spheroid/
      parental_attached/
      parental_spheroid/

Run from the repository directory:

    Rscript GSE266351_final_analysis.R data/GSE266351 results

For an existing local dataset, run in RStudio, replacing the example data path with your actual path:

    base_dir <- "C:/path/to/GSE266351"
    Sys.setenv(
      GSE266351_DATA = base_dir,
      GSE266351_OUTPUT = file.path(base_dir, "GitHub_Final_Results"),
      GSE266351_FEATURE_MODE = "original"
    )
    source("GSE266351_final_analysis.R")

The script must be in the current working directory, or supply its full path to source().

### Feature presence and GO backgrounds

The default original feature mode preserves the original merged gene-union strategy. Because sample feature lists differ, absent feature rows are not necessarily true biological zeros. A raw feature-presence audit is exported. An optional shared-feature sensitivity run restricts pairwise DE and regression to genes in both input matrices and pooled group correlations/network to the intersection of raw feature lists. It does not change merged preprocessing/UMAP or the main descriptive 17-gene plots.

    Sys.setenv(GSE266351_FEATURE_MODE = "shared")
    source("GSE266351_final_analysis.R")

Both modes produce two separate GO output sets:
- **historical_database**: original default database-wide enrichment background, BH correction, p-value cutoff 0.05 and q-value cutoff 0.2.
- **tested_panel**: recommended for this targeted assay; the comparison-specific Entrez-mapped genes with finite test results form the enrichment background universe. GO terms are filtered by BH-adjusted p < 0.05.

Do not mix the historical and corrected results. Use the tested-panel results after checking the rerun, and document the change in the manuscript.

## Analysis settings

| Method | Settings |
|---|---|
| 2.4 Preprocessing | Read10X; unique identifiers; sample prefixes; min.cells=1; min.features=0; retain nFeature_RNA > 5 and nCount_RNA > 10; LogNormalize scale factor 10,000; VST requesting 331 variable features; ScaleData. Mitochondrial proportion recorded where measurable, not used for exclusion. |
| 2.5 Clustering | 30 PCs calculated; first 15 used; Louvain algorithm=1; resolution=0.3; UMAP; JoinLayers; positive cluster markers min.pct=0.05, logfc.threshold=0.05, return.thresh=0.01. |
| 2.6 Expression and DE | 17 genes; dotplots, heatmaps, gene UMAPs, violin plots; Wilcoxon; nine contrasts; min.pct=0.01 for focused DE, 0.05 for all-gene DE; logfc.threshold=0; Seurat Bonferroni p_val_adj. |
| 2.7 GO BP | All-gene DE; adjusted DE p < 0.05 and absolute log2FC > 0.1; Entrez mapping; all significant genes and up/down lists; BH GO adjustment; minGSSize=10, maxGSSize=500. |
| 2.8 Correlation and network | Group means of back-transformed log-normalized RNA; Pearson correlations; complete-linkage Euclidean hierarchical clustering; four naïve-vs-resistant regressions; pooled-cell Pearson network with absolute r >= 0.25; unweighted degree. |
| 2.9 Reporting | Figures, tables, input checksums, package versions, session information and RDS objects. |

### Nine comparisons

1. 2D Doxorubicin vs Naive
2. 2D Paclitaxel vs Naive
3. 2D Doxorubicin vs Paclitaxel
4. 3D Doxorubicin vs Naive
5. 3D Paclitaxel vs Naive
6. 3D Doxorubicin vs Paclitaxel
7. 2D Naive vs 3D Naive
8. 2D Doxorubicin vs 3D Doxorubicin
9. 2D Paclitaxel vs 3D Paclitaxel

Positive log2FC means higher expression in the first group relative to the reference.

### Resistance-associated genes

| Module | Genes |
|---|---|
| Drug efflux | ABCB1, ABCG2 |
| Apoptosis | BAX, BCL2, BCL2L11, CASP3 |
| DNA repair | ATM, BRCA1 |
| Survival signaling | EGFR, AKT1 |
| EMT/stemness | VIM, CD44, EPCAM, SOX2, ACTA2 |
| Proliferation | MKI67, MYC |

### Outputs

    results/original/
      01_QC/
      02_UMAP_Clusters/
      03_Resistance_Expression/
      04_Differential_Expression/
      05_GO_BP/
        historical_database/
        tested_panel/
      06_Correlation_Regression/
      07_Network/
      08_Objects/
      Analysis_summary.txt
      package_versions.csv
      sessionInfo.txt

Figures are exported as 600-dpi PNG and PDF, alongside CSV tables, RDS objects and a GraphML network. GO_status_summary.csv identifies empty results and any enrichment errors. No plot is created for enrichment without significant terms.

## Changes from the uploaded code

1. Removed duplicated installation commands, package imports, trial-sample code, repeated comparisons, hard-coded paths in the main analysis and repeated session reloads.
2. Replaced the undefined run_pathway_analysis() call with a fully defined GO BP workflow. KEGG and Reactome are not in the final manuscript Methods 2.7, and the supplied script lacks the function used for these analyses, so they are not included.
3. Created the missing hub_table using network degree, exporting the connectivity table. Preserved the actual inclusive network threshold |r| >= 0.25 from the original code, not the draft's strict > 0.25.
4. Used the Seurat v5 layer API, normalized group column names once, and maintained distinct full-panel and focused-panel DE lists.
5. Scaled all available resistance genes for the cell-level heatmap in a separate temporary object. The original heatmap could omit genes not scaled as variable features. No clustering is rerun for this figure.
6. Added a raw feature-presence audit, optional shared-feature sensitivity, and tested-panel GO background separately; the original merged-feature workflow remains the default.
7. Preserved the actual strict QC cutoffs and unique-ID procedure. The original script made duplicate identifiers unique rather than removing those genes. Mitochondrial content is reported as unavailable where no MT genes are present.
8. Added consistent output paths, input checksums, expected count checks, package version reporting, handling of empty enrichment results, and deterministic seeds. The original figure styling has been standardized without changing the biological group definitions.

## Scientific interpretation and manuscript corrections

- GEO explicitly reports no biological replicates. Cell-level tests are exploratory and cannot establish independent replicate-level significance. 2D versus 3D is confounded with library differences; no biological batch correction is performed.
- "Layer integration" in Section 2.5 should be replaced by "consolidation of sample-specific RNA assay layers using JoinLayers."
- Section 2.4 should state that cells with five or fewer detected genes or ten or fewer counts were excluded. Gene identifiers were made unique.
- Section 2.6 should distinguish the two detection cutoffs: 1% focused genes and 5% full-panel genes.
- Section 2.7 should identify the comparison-specific mapped tested-gene background if the corrected GO results are used.
- Section 2.8 should report inclusive absolute correlation >= 0.25, and that mean expression was computed from back-transformed log-normalized data.
- Section 2.9 should specify Seurat's Bonferroni adjustment for DE and BH adjustment for GO, rather than saying all p-values are BH-adjusted.
- Dotplot/heatmap colors reflect relative expression, not evidence by themselves of differential expression. Gene-level correlations/regression describe expression-profile similarity; genes are not biological replicates. The pooled co-expression network establishes associations, not validated gene regulation.
- Established drug-resistant populations are not equivalent to an acute treatment time course. The data do not establish nanoparticle effects or resistance reversal.

## Suggested Section 2.9 wording

Differential expression analyses used cell-level Wilcoxon rank-sum tests with Bonferroni-adjusted p-values. Gene Ontology Biological Process enrichment p-values were adjusted using the Benjamini–Hochberg procedure. Adjusted p-values < 0.05 were used as screening thresholds. Because no independent biological replicates were available, cell-level statistical comparisons were interpreted as exploratory and not as replicate-level inference. Report the actual R/Seurat and annotation package versions from the final run.

## Before submission

This code was reviewed and reconstructed from the actual supplied R file. It was not executed on the original matrices in the author's R environment. Run the complete script, verify 30,122 cells, 373 features, 293 variable features, eight clusters and the final manuscript figures, and capture the actual package versions. Recheck GO terms using the corrected background before choosing them for the manuscript.

## Data and code availability

The targeted single-cell RNA sequencing dataset is publicly available in NCBI GEO under accession GSE266351. Analysis scripts and documentation are available in this repository once publicly released. Insert the verified public repository URL and version or archive DOI in the manuscript.

## References

- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266351
- https://satijalab.org/seurat/reference/findmarkers
- https://satijalab.org/seurat/reference/averageexpression
- https://bioconductor.org/packages/clusterProfiler/
