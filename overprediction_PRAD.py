# Burner (17/12/2026): do LinearRegression models predict a LARGER change (|predicted delta| > |observed delta|) for
# nonvariable regions more often than for the other sets? (Gab: nonvariable = candidates for negative selection,
# should vary less than expected.) delta = 0 means no tumour-vs-normal change, so |.| is measured from 0.
# Two views:
#  1. own model: out-of-fold predictions of each set's own model (significance_calls.tsv). Each model is fitted on
#     its own set, so it is calibrated to that set's spread by construction.
#  2. cross model: the 5 cv_plus models of FUNCTIONAL and of NONFUNCTIONAL applied to every set (mean of the 5
#     predictions; out-of-sample for the other sets; for the model's own set the out-of-fold prediction is used).
# Per (model, set): fraction of regions with |pred| > |obs|, median |pred|, median |obs|, SD pred, SD obs.
# Output: analyses/PRAD_METEOR/overprediction.tsv (printed)
# Run on the cluster from the project folder with the pilot env:  python - < overprediction_PRAD.py
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
import joblib
import numpy as np
import pandas as pd

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
BASE = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1"
OUT_DIR = "analyses/PRAD_METEOR"
SETS = ["functional_ge2", "nonfunctional", "nonvariable"]
MODEL_SETS = ["functional_ge2", "nonfunctional"]
N_FOLDS = 5

def summarise(model, region_set, observed, predicted):
    over = np.abs(predicted) > np.abs(observed)
    return {"model": model, "regions": region_set, "n": len(observed), "frac_abs_pred_gt_abs_obs": over.mean(),
            "median_abs_obs": np.median(np.abs(observed)), "median_abs_pred": np.median(np.abs(predicted)),
            "SD_obs": observed.std(), "SD_pred": predicted.std(),
            "frac_same_sign": (np.sign(predicted) == np.sign(observed)).mean()}

rows = []
own = {}
for region_set in SETS:
    calls = pd.read_csv(f"{BASE.format(DATASET_ID, region_set)}/significance_calls.tsv", sep="\t", index_col=0)
    own[region_set] = calls
    rows.append(summarise("own (out-of-fold)", region_set, calls["observation"].to_numpy(), calls["prediction"].to_numpy()))

for model_set in MODEL_SETS:
    pipes = [joblib.load(f"{BASE.format(DATASET_ID, model_set)}/cv_plus_models/{fold}.pkl") for fold in range(N_FOLDS)]
    names = list(pipes[0].named_steps["imputation"].feature_names_in_)
    for region_set in SETS:
        if region_set == model_set:
            calls = own[region_set]
            rows.append(summarise(f"{model_set} model", region_set, calls["observation"].to_numpy(), calls["prediction"].to_numpy()))
            continue
        matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_{region_set}", sep="\t", usecols=["binID", "delta"] + names).set_index("binID")
        predicted = np.mean([pipe.predict(matrix[names]) for pipe in pipes], axis=0)
        rows.append(summarise(f"{model_set} model", region_set, matrix["delta"].to_numpy(), predicted))
        print(f"applied {model_set} model to {region_set} ({len(matrix):,} regions)")

table = pd.DataFrame(rows)
table.to_csv(f"{OUT_DIR}/overprediction.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(table.to_string(index=False, float_format=lambda x: "%.4g" % x))
