# Breast cancer response to neoadjuvant chemotherapy

Code for *Tumor Dicarboxylate Omega-Oxidation Anchors a Pretreatment Serum Signature for Neoadjuvant Chemotherapy Resistance and Prognosis in Breast Cancer*.

## Repository

- `model/build_and_validate_model.py` develops and internally validates the four-metabolite model.
- `figures/Figure2.R` draws the pathway heatmaps, intersections and effect sizes.
- `figures/Figure3.R` compares resistant and parental cell lines (B–D).
- `figures/Figure4.R` displays single-cell embeddings and pathway scores.
- `figures/Figure5.R` draws metabolite distributions, odds ratios, the nomogram and ROC curves (B–F).
- `figures/Figure6.R` draws survival curves and numbers at risk.

The R scripts use prepared plotting inputs that are not included here. Figure 1 and panels 3A and 5A were prepared separately.

## Software

The model was tested with Python 3.8.20. Install the dependencies in a separate environment.

```bash
python -m pip install numpy==1.24.4 pandas==2.0.3 scipy==1.10.1 \
  scikit-learn==1.3.2 statsmodels==0.14.1 openpyxl==3.1.5
```

The figures use R 4.4.2, grid, Cairo 1.7.0, systemfonts 1.3.2, ragg 1.5.2 and Arial.

## Model development and validation

Download Supplementary Table S2 from the article and place the Excel file in the repository root. Run the following command from that directory, choosing a new output directory.

```bash
python model/build_and_validate_model.py \
  --input "Supplementary Table S2.xlsx" --output results/
```

The script uses non-pCR as the positive outcome. It restores sample order, log₂-transforms concentrations and checks the stratified 70:30 split against Table S2. The random seed is 20260411.

Within the training set, 50 repeats of five-fold cross-validation with LASSO and elastic net rank the five candidates. The four highest-ranked metabolites enter ridge logistic regression. Repeated nested cross-validation estimates out-of-fold probabilities for selecting the cutoff by Youden’s index. Final tuning uses ten repeats of five-fold cross-validation.

The fitted model and cutoff are applied once to the holdout set. The script writes feature rankings, coefficients, preprocessing parameters, the cutoff, predictions, performance metrics, 95% bootstrap intervals for validation metrics (1,000 resamples) and decision-curve net benefits to local CSV files.
