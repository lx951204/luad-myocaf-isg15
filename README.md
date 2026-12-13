# Myo-CAF ISG15 in lung adenocarcinoma

Analysis and figure code for *Fibroblast ISG15 expression tracks incomplete pathological regression after neoadjuvant chemoimmunotherapy in lung adenocarcinoma*.

The clinical scripts test associations with pathological regression. They start from patient summaries in the study's Source Data. The plotting scripts read the supplied figure inputs. Raw sequencing, cell annotation, matching and upstream enrichment calculations are outside the scope of this repository.

## Inputs

Obtain the accompanying Source Data archive from the study materials. Reviewers can use the archive supplied with the submission. Extract it locally so that the following paths exist at the repository root.

```text
Source_Data/
  atlas/
  support/
  sensitivity/
    S1_eligibility_33.csv
    S2_pseudobulk.csv
  forest.csv
scripts/
```

The complete Source Data directory is required for the figures. No patient records, expression matrices, study data or proprietary packages are distributed here. Keep input files and generated tables local.

## Clinical sensitivity analyses

Use Python 3.12 and the dependencies in `requirements.txt`. From the repository root run

```sh
python -m pip install -r requirements.txt
python scripts/clinical_sensitivity.py
```

The script writes four tables under `results/`. The names match the reference files in `Source_Data/sensitivity/` so that results can be compared directly. The analyses cover cell-count thresholds, exclusion of inflammatory CAF proxies, mutual adjustment for state and abundance, and epithelial copy-number adjustment. The patient is the sampling unit. The script retains the original resampling seeds. Sensitivity P values do not replace the multiplicity-adjusted primary results.

## Figures

Use R 4.5.1, Arial, UTF-8 and a Cairo-enabled R build. Tested packages include data.table 1.18.6.1, ggplot2 4.0.3, patchwork 1.3.2, ggrepel 0.9.8, ggbeeswarm 0.7.3, scales 1.4.0, ragg 1.5.2, gridExtra 2.3.1 and RANN 2.6.3.

From the repository root, create both output directories and run the four entry points in order. Leave `NPG_EXPORT` and `PAPER_FIGS` unset for a complete run.

```sh
mkdir Figures
mkdir Supplementary_Figures
cd scripts
Rscript --vanilla paper_figures.R
Rscript --vanilla paper_si_panels.R
Rscript --vanilla supp.R
Rscript --vanilla additions.R
```

The final command renders Figure 4 and supplementary figures S8 and S9 and checks the supplied residual correlations. The complete run produces seven main figures and nine supplementary figures, each as a vector PDF and a 600 dpi PNG. Plotting reads the archived inputs directly and does not overwrite them.

### Portable plotting theme

The public scripts replace the original proprietary BatchPlot dependency with [theme_luad()](scripts/theme_luad.R), a lightweight ggplot2 theme written for this repository. It uses ggplot2 and R's built-in grid graphics only. Palette, labels and data scales are retained. Minor differences in font metrics and spacing can occur across systems. The theme is available under the [MIT license](LICENSE-theme.txt). The license is specific to that file.
