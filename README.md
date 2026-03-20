# Life Table Mortality Analysis — USA National (Race/Ethnicity)

**Authors:** bettencourt, tannirae (Urban Science Lab, University of Chicago)
**Contact:** tannirae@uchicago.edu

## Overview

This project fits a two-component mortality model to US national life tables stratified by race/ethnicity and sex. The model combines:

1. **Gompertz component** — exponential increase in adult mortality, fitted as the tangent-from-below to log mortality rates
2. **Stretched-exponential (Weibull) component** — captures elevated early-life mortality, fitted to the residuals at young ages

The fitting procedure is applied to all available race/ethnicity × sex strata from CDC/NCHS National Vital Statistics life tables.

## Data Sources

- **2022 data:** CDC/NCHS National Vital Statistics Reports — *United States Life Tables, 2022*
  - Files: `Table01.xlsx` – `Table18.xlsx` (18 tables, current directory)
- **2017 data:** CDC/NCHS National Vital Statistics Reports — *United States Life Tables, 2017*
  - Files: `USA_detailed_Life_Tables_2017/Table01.xlsx` – `Table18.xlsx`

Tables cover: total population, Hispanic, American Indian/Alaska Native (non-Hispanic), Asian (non-Hispanic), Black (non-Hispanic), and white (non-Hispanic) × {general, male, female}.

## Installation

```bash
pip install -r requirements.txt
```

## Usage

```bash
# Run on 2022 data (current directory)
python life_table_analysis.py

# Run on 2017 data
python life_table_analysis.py --data_dir USA_detailed_Life_Tables_2017

# Specify a custom output directory
python life_table_analysis.py --data_dir USA_detailed_Life_Tables_2017 --out_dir my_output/2017
```

## Output

All outputs are written to `pdf_output/<year>/` by default:

| File | Description |
|------|-------------|
| `TableXX_<label>.pdf` | Two-page PDF per table: (1) log mortality + model fit, (2) residuals with stretched-exponential overlay |
| `composite_residuals.pdf` | All 18 residual curves overlaid on one figure |
| `fitted_parameters.csv` | Table of fitted parameters for all strata |

### `fitted_parameters.csv` columns

| Column | Description |
|--------|-------------|
| `year` | Data year (e.g. 2022, 2017) |
| `table` | Source file stem (e.g. `Table01`) |
| `population` | Race/ethnicity group label |
| `sex` | `general`, `male`, or `female` |
| `mu0` | log(μ₀) — stretched-exponential amplitude |
| `tau` | τ — characteristic age scale |
| `beta` | β — shape exponent |
| `gompertz_slope` | Gompertz slope (b) |
| `gompertz_intercept` | Gompertz intercept (a) |
| `min_age` | Age at minimum log mortality |

## Model

For age *x*, the full model is:

```
log μ(x) = [log(μ₀) − (x/τ)^β]  +  [a + b·x]
            stretched-exponential       Gompertz
```

The Gompertz component is found by the tangent-from-below method: the line through the minimum of log μ that is tangent from below to the curve at older ages. The stretched-exponential is then fit to the residuals at ages ≤ min_age.
