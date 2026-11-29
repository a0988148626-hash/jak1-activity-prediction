"""Train a Random Forest per off-target kinase (JAK2, JAK3, TYK2) on Morgan
fingerprints, using the same scaffold-split + RF recipe as the JAK1 baseline.
Then evaluate a derived *selectivity index* (pActivity_JAK1 - pActivity_X)
on molecules that have measured data for both JAK1 and kinase X.

Important limitation (see README): the JAK1 side of the selectivity index
uses the JAK1 model's prediction for whatever molecule is being scored. That
molecule was not necessarily held out of the JAK1 model's own training set
(JAK1 and the off-target kinases were split independently). Only the
off-target kinase's prediction is guaranteed held-out for molecules in that
kinase's own test split. So this evaluates "how well does the selectivity
index reproduce measured values when at least the off-target side is
out-of-sample", not a fully double-blind selectivity prediction.
"""
import json
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error
from scipy.stats import pearsonr, spearmanr

RDLogger.DisableLog("rdApp.*")

TARGETS = ["jak2", "jak3", "tyk2"]
RESULTS_PATH = "results/selectivity_metrics.json"


def morgan_fp(smiles, radius=2, n_bits=2048):
    mol = Chem.MolFromSmiles(smiles)
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
    arr = np.zeros((n_bits,), dtype=np.int8)
    for idx in fp.GetOnBits():
        arr[idx] = 1
    return arr


def evaluate(y_true, y_pred):
    return {
        "r2": r2_score(y_true, y_pred),
        "rmse": float(np.sqrt(mean_squared_error(y_true, y_pred))),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "n": int(len(y_true)),
    }


def train_rf(df):
    X = np.stack([morgan_fp(s) for s in df["canonical_smiles"]])
    y = df["pActivity"].values
    train_mask = (df["split"] == "train").values
    val_mask = (df["split"] == "val").values
    test_mask = (df["split"] == "test").values
    rf = RandomForestRegressor(n_estimators=500, max_depth=None, n_jobs=-1, random_state=42)
    rf.fit(X[train_mask], y[train_mask])
    metrics = {
        "val": evaluate(y[val_mask], rf.predict(X[val_mask])),
        "test": evaluate(y[test_mask], rf.predict(X[test_mask])),
    }
    return rf, metrics


def main():
    results = {}

    jak1_df = pd.read_csv("data/processed/jak1_dataset.csv")
    print(f"JAK1: {len(jak1_df)} molecules (existing split, reused as-is)")
    jak1_rf, jak1_metrics = train_rf(jak1_df)
    results["jak1"] = jak1_metrics
    print(f"  val: R2={jak1_metrics['val']['r2']:.3f}  test: R2={jak1_metrics['test']['r2']:.3f}")

    jak1_lookup = jak1_df.set_index("inchikey")["pActivity"]

    selectivity_results = {}
    for name in TARGETS:
        df = pd.read_csv(f"data/processed/{name}_dataset.csv")
        print(f"\n{name.upper()}: {len(df)} molecules")
        rf, metrics = train_rf(df)
        results[name] = metrics
        for split in ["val", "test"]:
            m = metrics[split]
            print(f"  {split}: R2={m['r2']:.3f} RMSE={m['rmse']:.3f} MAE={m['mae']:.3f} (n={m['n']})")

        # Selectivity index evaluation on this kinase's held-out TEST molecules
        # that also have measured JAK1 data.
        test_df = df[df["split"] == "test"].copy()
        test_df["jak1_pActivity"] = test_df["inchikey"].map(jak1_lookup)
        overlap = test_df[test_df["jak1_pActivity"].notna()].copy()
        if len(overlap) >= 10:
            X_overlap = np.stack([morgan_fp(s) for s in overlap["canonical_smiles"]])
            pred_target = rf.predict(X_overlap)
            pred_jak1 = jak1_rf.predict(X_overlap)
            measured_sel = overlap["jak1_pActivity"].values - overlap["pActivity"].values
            predicted_sel = pred_jak1 - pred_target
            pear_r, pear_p = pearsonr(measured_sel, predicted_sel)
            spear_r, spear_p = spearmanr(measured_sel, predicted_sel)
            sel_metrics = {
                "n": int(len(overlap)),
                "pearson_r": float(pear_r),
                "spearman_r": float(spear_r),
                "mae": float(mean_absolute_error(measured_sel, predicted_sel)),
                "rmse": float(np.sqrt(mean_squared_error(measured_sel, predicted_sel))),
            }
            print(f"  selectivity index (JAK1 - {name.upper()}) on {len(overlap)} overlap test molecules: "
                  f"pearson_r={pear_r:.3f} MAE={sel_metrics['mae']:.3f}")
        else:
            sel_metrics = {"n": int(len(overlap)), "note": "too few overlap molecules for a meaningful correlation"}
            print(f"  selectivity index: only {len(overlap)} overlap test molecules, skipping correlation")
        selectivity_results[f"jak1_vs_{name}"] = sel_metrics

    results["selectivity_index"] = selectivity_results

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved metrics to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
