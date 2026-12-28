# Applied-Bioinformatics

This repository contains the R scripts, analyses, and supplementary outputs for our Applied Bioinformatics project investigating DNA methylation patterns in pigs exposed to barren and enriched housing environments.

## Project Overview

We analysed DNA methylation data from 98 pigs raised in either barren or enriched environments (weeks 2–11), where some individuals switched environments at week 12. Cheek swabs were collected at 11 and 16 weeks of age to explore whether early-life environmental marks are persistent, reversible, or newly induced after moving to a new environment.

## Repository Structure

The repository is organised chronologically following the workflow of the analysis. Some folders contain a subfolder named experiments, containing exploratory analyses, however, the main script is always located two level below root (under the first folder). 

* **`01_PCA_Hierarchical clustering/`**  
  Exploratory data analysis including Principal Component Analysis (PCA) and hierarchical clustering to visualize sample structure and check for batch or group effects.

* **`02_Non-parametric_tests/`**  
  Non-parametric statistical testing ( Kruskal–Wallis and Mann–Whitney tests) used to statistically evaluate differences between housing groups.

* **`03_Dream/`**  
  Differential methylation modeling using the `dream` framework, adjusting for covariates such as sex and batch.

* **`04_DMRs_First_Analysis/`**  
  Initial analysis and filtering of Differentially Methylated Regions (DMRs) following the statistical modeling.

* **`05_Annotation/`**  
  Extraction and genomic annotation of the 77 significant DMRs to identify nearby or overlapping genes.

* **`06_DMRs_GO_terms/`**  
  Gene Ontology (GO) enrichment and functional interpretation of the annotated DMR-associated genes.

## Usage Notes
* All analyses were performed in R.
* Raw and large intermediate data files (such as `.rda`/`.rds` count tables) are excluded from version control via `.gitignore` (or stored locally) to keep the repository lightweight.
* If running scripts directly, make sure to update local file paths where applicable.

## Authors & Acknowledgements

* **Project group:** Applied Bioinformatics course, Uppsala University  
* **Supervisor:** Lisa Klasson  
* **Client:** Fabio Pertille
