# HCCfeage — Ferro-Aging Clinicogenomic Survival Predictor

Local Shiny decision-support app for hepatocellular carcinoma (HCC).
It applies a **locked 9-gene ferro-aging signature** together with
pathological stage to estimate individualized **1-, 3-, and 5-year
overall-survival probabilities**.

The app is the clinical-translation deliverable (FIG 8) of the
companion manuscript on ferro-aging in HCC.

---

## Signature

Nine locked signature genes (coefficients frozen from TCGA-LIHC training):

```
PTBP1  ATP1B3  HMOX1  RAP1GAP  NR1D1  FCER1G  SDC3  PTK7  MAP7D1
```

Plus pathological stage (`I` / `II` / `III` / `IV`).

The app does **not** refit the model; it strictly applies pre-computed
gene z-scaling, gene coefficients, and a baseline hazard bundled in
`model/fig8_model_package.rds`.

---

## Inputs

Two input modes are supported:

1. **Manual entry** — type in the nine gene expression values plus the
   stage selector.
2. **CSV upload** — upload a one-row CSV with the nine signature gene
   columns plus a `stage` column. See `example_input.csv` for the
   expected format.

Expression values should be on the normalized expression scale used in
the training workflow (matched to the scaling stored in the locked
model package).

---

## Outputs

- Gene-risk score (weighted 9-gene contribution)
- Final clinicogenomic score (gene-risk + stage)
- High- or low-risk group assignment (vs. training median cutoff)
- Predicted 1-, 3-, and 5-year overall-survival probabilities
- Per-gene weighted contribution table

---

## Quick start

Install the two required R packages once:

```r
install.packages(c("shiny", "ggplot2", "scales"))
```

Then launch the app from the repo root:

```r
shiny::runApp(".", launch.browser = TRUE)
```

or from any other working directory:

```r
shiny::runApp("path/to/HCCfeage", launch.browser = TRUE)
```

The app resolves its own directory at runtime, so it works from any
working directory as long as `app.R`, `example_input.csv`, and the
`model/` folder stay together.

---

## Repository layout

```
HCCfeage/
├── app.R                        # Shiny UI + server
├── example_input.csv            # One-row example for manual / upload mode
├── model/
│   ├── fig8_model_package.rds   # Locked gene coefficients, scaling, baseline hazard
│   └── fig8_prediction_template.csv
└── README.md
```

---

## Notes

- The app is fully local and offline.
- It does **not** transmit inputs anywhere; all computation happens in
  the local R session.
- This tool is research software and is **not** intended for clinical
  decision-making without independent validation.

## Citation

Please cite the companion ferro-aging HCC manuscript when using this
application or the locked signature.
