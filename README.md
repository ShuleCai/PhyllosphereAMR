# PhyllosphereAMR

This archive contains the input tables and R scripts for Figs. 1a–e, 2a–j and 4a–d of the phyllosphere AMR study. The 18 main-figure scripts directly under `scripts/` read from `data/` and write to `figures/`. The eight original scripts in `scripts/global_mapping/` require additional inputs.

## Run the figures

Extract the archive and open a terminal in the directory containing `data/`, `scripts/` and `figures/`. Keep the directory names unchanged. Run each script in a fresh R session. To regenerate Fig. 1b, run

```sh
Rscript --vanilla scripts/Fig1b_beta_diversity.R
```

To regenerate all panels in a POSIX shell, run

```sh
mkdir -p figures
for script in scripts/Fig*.R; do
  Rscript --vanilla "$script" || exit 1
done
```

The scripts overwrite their corresponding PDFs. The output directory can be empty. If it has been deleted, recreate it before running a Fig. 2 script individually.

| Panels | Scripts | Output |
| --- | ---: | --- |
| Fig. 1a–e | 5 | 5 PDFs |
| Fig. 2a–i | 9 | 9 PDFs |
| Fig. 2j | 1 | 10 gene-cluster PDFs in `figures/Fig2j/` |
| Fig. 4a–d | 3 | 4 PDFs, including two from `Fig4ab_MAG_kmeans_umap.R` |

## Global mapping

The original modelling and mapping scripts are included in `scripts/global_mapping/`. The plotting commands above skip this directory. These scripts depend on external data, software and intermediate R objects. Replace the `/path/to/` placeholders before using them in the original analysis environment.

| Scripts | Additional requirements include |
| --- | --- |
| 1 and 2 | H2O model objects, AutoML results, selected predictor tables and response data for each habitat |
| 3 and 6 | The gridded prediction and uncertainty table, loaded as `final_result` |
| 4 | `Final_1_risk_abun_pred_mean_sd.csv`, clustering packages and geographic layers |
| 5 | The classified grid, loaded as `final_result_risk` |
| 7 | Training features, `res_extract_imputed`, `tif_stack_crop` and `xy_both_filtered2` |
| 8 | The `res_bands` and `preddf_combined_f` objects from script 7, FactoMineR and geometry |

## Plotting dependencies

The scripts were tested with R 4.2.1 on macOS. Install the required packages in an R session if they are missing. ComplexHeatmap is distributed through Bioconductor.

```r
packages <- c("agricolae", "circlize", "dplyr", "extrafont", "GGally", "ggplot2",
              "ggpubr", "ggraph", "ggthemes", "hash", "igraph", "metacoder",
              "reshape2", "stringr", "tibble", "tidyr", "treemap", "umap",
              "vegan", "viridis", "BiocManager")
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) install.packages(missing)
if (!requireNamespace("ComplexHeatmap", quietly = TRUE))
  BiocManager::install("ComplexHeatmap")
```

Several Fig. 2 scripts use the `ArialMT` PDF font. Check its availability with `"ArialMT" %in% names(grDevices::pdfFonts())`. The test environment used ggplot2 3.5.2, vegan 2.6-4, metacoder 0.3.7, igraph 1.3.5, circlize 0.4.17, ComplexHeatmap 2.25.2 and umap 0.2.10.0.

## Data and reproducibility

- The 687 metagenomes use matching sample IDs in the metadata and abundance matrices. SRA accessions are retained.
- Fig. 1b uses Bray–Curtis dissimilarities for 669 samples with nonzero abundance across 100 ARG subtypes. The two axes explain 30.4% and 14.1%. PERMANOVA uses 9,999 permutations. Marginal boxplots use the same sample coordinates as the scatter plot. Figs. 1d and 1e retain all 687 samples.
- Fig. 2 uses the scripts and reference PDFs from [commit 6e6f851](https://github.com/ShuleCai/PhyllosphereAMR/commit/6e6f851de424d337d6d6a3f16ff93170aa147080). The heat-tree layout in Fig. 2e can vary across environments. Automatic colours in Figs. 2h and 2i can vary between runs.
- Fig. 4a,b reproduce the archived clusters from `data/MAG_bigtable.csv`. Fig. 4c,d use the matching labels in `data/MAG_bigtable_w_Clusters.csv`.
- For Supplementary Fig. 8 and Supplementary Table 9, run `Rscript --vanilla scripts/Supplementary_Fig_8.R` with the R package `cluster`. Each seed from 1 to 10,000 is set once before fitting k = 3 through 12 in order, with one random start per fit. The PDF, individual scores and summary tables are written to `figures/`.

## License

See [LICENSE](LICENSE) for the MIT License.
