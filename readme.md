---
editor_options: 
  markdown: 
    wrap: sentence
---

This repository implements the CMISST (Covariance Map Index with SST) methodology as described in Burke et al. (2025).
It provides a scalable pipeline to generate stock-specific ocean indices and compare their predictive performance against basin-scale climate indices (PDO, NPGO, ONI,etc.) using salmon productivity data.

📂 Repository Structure

-   **`R/`**: Core implementation scripts.

    -   `run_index_skill.R`: Main execution wrapper for multi-stock analysis.

    -   `index_forecast_report.Rmd`: A comprehensive R Markdown report template for visualizing results.

-   **`analysis/`**: Analysis and diagnostic functions

    -   `analysis_funs.R`: Helper functions for data cleaning, lagging, and grid-searching, and cross-validation.

    -   `diagnostics.R`: Plotting functions for skill heatmaps and residual diagnostics.

    -   `get_index.R`: Functions to build covariance maps and project SST anomalies into indices (from Burke 2025)

<!-- -->

-   **`data/`**:

    -   `oceanSSTData.RData`: Gridded SST anomaly data (ERSST).

    -   `salmon_productivity_compilation.csv`: Stock-recruit time series.

📊 Key Features Stock-Specific Fingerprinting: Unlike basin-scale indices, CMISST identifies the specific spatial SST patterns that correlate with an individual stock's survival.

Rigorous Validation: Uses Leave-One-Out Cross-Validation (LOOCV) where the covariance map is entirely rebuilt for every fold.

Head-to-Head Comparison: Automatically compares CMISST skill against PDO, NPGO, and ONI to determine if localized indices provide added value.

Diagnostic Suite: Generates observed-vs-predicted time series, skill heatmaps, and residual analysis to identify forecasting potential.

🛠 Requirements

R Packages: dplyr, tidyr, ggplot2, patchwork, knitr, kableExtra.

Data requirements:

-   gridded SST anomalies (e.g., ERSST v5)

-   salmon productivity dataset (<https://github.com/Pacific-salmon-assess/dfo_salmon_compilation>)

-   Ocean basin indices from Pacea (<https://github.com/pbs-assess/pacea>)
