# IBS7048 | Does a high-fiber diet change the gut microbiome?

The dataset includes one sample from each of 48 mice and 64 ASVs. Counts and sample metadata are simulated. See [data/readme.txt](data/readme.txt) for data sources and variable definitions.

## Run from a fresh copy

1. Clone the repository or extract the downloaded ZIP. Keep the folder structure intact.
2. Open `IBS7048-Final.Rproj` in RStudio. This sets the working directory to the repository root. If using another R environment, start R in the folder containing `data/` and the five R scripts.
3. Install any missing packages listed below. Run the following commands in order from the project root. The scripts write to `figures/` and `results/` and can replace existing outputs.

```r
stopifnot(file.exists("data/exam_data.rds"), file.exists("data/asv.fasta"))
source("01_composition.R", encoding = "UTF-8")
source("02_alpha.R", encoding = "UTF-8")
source("03_phylogeny.R", encoding = "UTF-8")
source("04_beta.R", encoding = "UTF-8")
source("05_differential_abundance.R", encoding = "UTF-8")
```



| Step | Analysis and outputs |
|---|---|
| 1 | ID checks, depth, diet by batch, family composition and Figure 1 |
| 2 | Alpha diversity, two linear models, Figure 2 and Figure2-c.Residual_plot.png |
| 3 | DECIPHER alignment, JC69 neighbor-joining tree, midpoint rooting, results/rooted_tree.nwk and Figure 3 |
| 4 | Bray–Curtis and UniFrac distances, PCoA, PERMANOVA, PERMDISP, rarefaction and Figure 4. This step reads the tree from step 3. |
| 5 | CLR regression, BH adjustment for all 17 families, results/Q5_differential_abundance.csv and Figure 5 |

## Analysis environment

R 4.4.1 (2024-06-14 ucrt), Windows 11 x64 (build 26300). The following versions were reported by `packageVersion()` on the analysis computer.

| Package | Version | Distribution |
|---|---|---|
| Biostrings | 2.74.1 | Bioconductor |
| DECIPHER | 3.2.0 | Bioconductor |
| phangorn | 2.12.1 | CRAN |
| ape | 5.8.1 | CRAN |
| vegan | 2.7.3 | CRAN |
| phyloseq | 1.50.0 | Bioconductor |
| ggplot2 | 4.0.3 | CRAN |
| patchwork | 1.3.2 | CRAN |
| ggrepel | 0.9.8 | CRAN |
| scales | 1.4.0 | CRAN |

## Random seeds

| Step | Operation | Seed |
|---|---|---:|
| 1 | Figure 1 jitter and export | 7048 |
| 2 | Jitter in each Figure 2 panel | 7048 |
| 3 | Before alignment with one processor | 123 |
| 4 | Each PERMANOVA, including the rarefied analysis, with 999 permutations within batch | 7048 |
| 4 | Weighted UniFrac PERMDISP with 999 unrestricted permutations | 7048 |
| 4 | One subsample without replacement to 2,849 reads per mouse, in the supplied count order | 7048 |
| 5 | Figure 5 label placement and jitter | 7048 |

The rarefied PERMANOVA retains log₂(original read depth). Control and batch A are the reference levels in the regression models.
