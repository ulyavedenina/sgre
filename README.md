# Semantically Grounded Reliability Estimation for Medical Vision–Language Models

Vision–language models (VLMs) can detect findings on chest radiographs, but their confidence scores rarely tell when a prediction is wrong. This repository contains the code of our approach, **semantically grounded reliability estimation**: besides the question about the target finding, the frozen VLM answers a fixed set of clinical questions about the same image (for example, whether an opacity is present and where it is located). A meta-model (random forest) combines these answers with the confidence score to estimate the probability that the prediction is correct, and uses this estimate to refine the prediction.

The approach was evaluated on eight medical and general-purpose VLMs, 11 findings and two datasets, MIMIC-CXR and CheXpert.

---

## Repository structure

| Folder | Content |
|---|---|
| `compile_features/` | **Stage 1.** Construction of the feature space from 10,000 MIMIC-CXR reports |
| `data_collection/` | **Stage 2.** Reference labels, VLM predictions and feature inference for the evaluation studies |
| `metamodels/` | **Stage 3.** Meta-models, evaluation, statistics and failure-mode analysis (R) |
| `data/` | Study identifiers, annotation schema, final feature space and the reviewed term mappings |
| `demo/` | Example chest radiograph for a quick test of the inference notebooks |

---

## Data

The datasets are not included and require registration:

- **MIMIC-CXR**: the images (MIMIC-CXR-JPG 2.1.0) and reports are available to credentialed users through [PhysioNet](https://physionet.org/content/mimic-cxr-jpg/).
- **CheXpert**: the images, and the reports from CheXpert Plus, are available from the [Stanford Center for Artificial Intelligence in Medicine and Imaging](https://aimi.stanford.edu/).

The folder `data/` contains everything needed to reproduce our samples and feature space:

| File | Content |
|---|---|
| `test_10k.csv` | **Construction set**: the 10,000 MIMIC-CXR studies used to build the feature space (despite its name) |
| `20k_random_mimic.csv` | Evaluation set, MIMIC-CXR: 20,000 studies |
| `20k_random_chexpert.csv` | Evaluation set, CheXpert: 20,000 studies |
| `schema_instruction.pdf` | Annotation schema: classes, allowed values and relations |
| `closed_classes.csv` | Allowed values of the closed classes of the schema |
| `grouped_features_inference.txt` | **Final feature space**: 368 features of 177 entities with their allowed values |
| `llm_feat_200-100.csv` | Variable importance of the candidate features, used for the feature selection |
| `umls_candidates_open_classes_man_cleaned_checked_radlex.csv` | Reviewed UMLS and RadLex matches of the open terms |
| `synonym_groups_checked.txt`, `canonical_synonym_map_checked.txt` | Reviewed synonym groups and the resulting canonical map |
| `Radlex.csv` | RadLex terms used for matching |

The construction and evaluation sets of MIMIC-CXR share no patients. The three identifier files use `;` as separator.

---

## Installation

### Python (stages 1 and 2)

A CUDA GPU is required for the model inference (we used CUDA 12.8).

```bash
pip install -r requirements.txt
```

The text-cleaning step additionally uses the scispaCy model `en_core_sci_lg`, which is installed from its URL as described on the [scispaCy website](https://allenai.github.io/scispacy/).

### R (stage 3)

The R code was run with R 4.5.2. The package versions are listed in `metamodels/requirements_R.txt`.

```r
install.packages(c("dplyr", "tidyr", "tibble", "ggplot2", "gt", "knitr", "rmarkdown", "rio",
                   "stringi", "pROC", "grf", "glmnet", "xgboost", "future",
                   "mlr3", "mlr3learners", "mlr3measures", "mlr3misc", "mlr3tuning", "paradox"))
remotes::install_github(c("skranz/restorepoint", "skranz/stringtools", "skranz/glueformula"))
```

---

## Running the pipeline

### Notebooks from the terminal

Every notebook that can run unattended has a cell tagged `parameters` with its inputs, outputs and model. You can set them in that cell, or run the notebook from the terminal with [papermill](https://papermill.readthedocs.io), which overrides them and saves an executed copy as a log:

```bash
papermill <notebook>.ipynb runs/<run_name>.ipynb -p NAME value -p NAME value
papermill --help-notebook <notebook>.ipynb    # lists the parameters of a notebook
```

Run the notebooks from their own folder, so that relative paths such as `../data/` resolve. The executed copies in `runs/` can contain printed data, so keep them out of version control.

### Stage 1: feature space construction (`compile_features/`)

The feature space used in the paper is provided in `data/grouped_features_inference.txt`, so this stage is only needed to build a new one.

| Step | Notebook / script | What it does |
|---|---|---|
| 1 | `annotate_json.ipynb` | MedGemma-27B-text converts each report into a JSON annotation following the schema |
| 2 | `text_cleaning_feature.ipynb` | Normalizes the annotations and standardizes the open terms with UMLS, RadLex and synonym groups. **Interactive:** contains two manual review steps (see the notebook) |
| 3 | `feature_extraction.ipynb` | Converts the cleaned annotations into features |
| 4 | `gt_collection.ipynb` | Derives the reference labels of the 11 findings from the reports |
| 5 | `compile_data.ipynb` | Merges labels and features into one table |
| 6 | `metamodels/prepare_data_llm.R`, `metamodels/llm_est.R` | Random forests per finding and their variable importance (`llm_feat_200-100.csv`) |
| 7 | `get_features.ipynb` | Selects the features and writes the feature space with its allowed values |

For step 6, save the table of step 5 as `metamodels/data_raw_llm/llm_10k.csv` and run in R, from `metamodels/`:

```r
source("prepare_data_llm.R"); make_llm_disease_dat("data_raw_llm/llm_10k.csv")
source("llm_est.R"); llm_make_Xetc_by_di(); llm_rf_var_imp(); llm_comb_var_imp()
```

### Stage 2: predictions for the evaluation studies (`data_collection/`)

Run for each dataset and VLM:

| Step | Notebook | What it does |
|---|---|---|
| 1 | `gt_collection.ipynb` | Reference labels of the 11 findings from the reports (once per dataset) |
| 2 | `vlm_prediction.ipynb` | Prediction and confidence score of the VLM for each finding |
| 3 | `feature_prediction.ipynb` | The VLM infers the values of all 368 features (vLLM, constrained decoding) |
| 4 | `compile_data.ipynb` | Merges labels, predictions and features |
| 5 | `feature_extraction.ipynb` | Brings the inferred features into the format of the meta-models |

Example for MedGemma-4B:

```bash
cd data_collection
papermill vlm_prediction.ipynb runs/vlm_mg4.ipynb -p MODEL_ID google/medgemma-4b-it \
  -p INPUT_CSV studies.csv -p OUTPUT_CSV out/vlm_mg4.csv -p IMAGE_PATHS_COLUMN image_paths -p BATCH_SIZE 16
papermill feature_prediction.ipynb runs/feat_mg4.ipynb -p MODEL_CHOICE mg4 \
  -p INPUT_CSV studies.csv -p OUTPUT_DIR out -p OUTPUT_FILENAME feat_mg4.csv
```

The batch sizes used in the paper are listed at the top of `vlm_prediction.ipynb`. The settings of the feature inference are stored per model in `feature_prediction.ipynb` and selected with `MODEL_CHOICE`.

**Hand-off to stage 3:** save the final table of each VLM as `vlm_features_<VLM>_disease_removed.csv` (the VLM name is read from the file name) in

- `metamodels/data_raw_vlm/` for MIMIC-CXR,
- `metamodels/data_raw_vlm_chexpert/` for CheXpert.

### Stage 3: meta-models and evaluation (`metamodels/`)

Run in R from `metamodels/`, for `dataset = "mimic"` and `dataset = "chexpert"`:

```r
source("prep_vlm_di_dat.R"); run_prep_vlm_di_dat("mimic")   # one table per finding
source("pred_correct.R");    run_pred_correct("mimic")      # meta-models, baselines, 5-fold cross-validation -> pdf_mimic.Rds

rmarkdown::render("medai_miccai_with_holm.Rmd",    params = list(dataset = "mimic"))   # diagnostic AUC, Brier score
rmarkdown::render("correctness_auc_with_holm.Rmd", params = list(dataset = "mimic"))   # correctness AUC
```

Then, once both datasets are done:

```bash
Rscript bootstrap_ci.R mimic        # confidence intervals and tests of the means over findings (Tables 1 and 2)
Rscript bootstrap_ci.R chexpert
Rscript run_mean_difference.R       # failure-mode analysis on both datasets
```

All output folders are created automatically.

| Output | Content |
|---|---|
| `pdf_<dataset>.Rds` | Out-of-sample predictions of all meta-models and baselines |
| `tex/` | Tables and per-finding results with significance tests |
| `ci_results_<dataset>.csv`, `ci_tests_<dataset>.csv` | Bootstrap confidence intervals and tests |
| `md_results/` | Failure modes, their effect sizes and figures |

---

## Demo

`demo/00025252_053.png` is a chest radiograph from the public [NIH ChestX-ray14](https://nihcc.app.box.com/v/ChestXray-NIHCC) dataset. To test the inference notebooks without credentialed data, create a CSV with one row,

```csv
file_path,image_paths
00025252_053,['../demo/00025252_053.png']
```

and pass it as `INPUT_CSV` to `vlm_prediction.ipynb` (with `-p IMAGE_PATHS_COLUMN image_paths`) and to `feature_prediction.ipynb`. The meta-models cannot be demonstrated, because they are trained on MIMIC-CXR and CheXpert, which require credentialed access.

---

## Citation

If you use this code, please cite our paper. The reference will be added upon publication.

## License

See `LICENSE`.

## Acknowledgements

This work was funded by the Deutsche Forschungsgemeinschaft (DFG, German Research Foundation), GRK 3012, 520750254. The demo image is from the NIH ChestX-ray14 dataset, provided by the NIH Clinical Center.
