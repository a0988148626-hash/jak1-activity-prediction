"""Per-prediction applicability-domain (AD) / confidence estimate for the test set.

Two cheap, standard QSAR AD signals, computed for every test molecule:
  1. RF ensemble disagreement: std across individual trees' predictions.
  2. Tanimoto nearest-neighbor distance (1 - max similarity) to the training set,
     on the same Morgan fingerprints used for modeling.

Neither requires anything beyond the model/fingerprints already built. Their
usefulness is checked, not assumed: we report the correlation between each
signal and the model's actual absolute error on the test set.
"""
import json
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
from rdkit import RDLogger
from sklearn.ensemble import RandomForestRegressor
from scipy.stats import pearsonr, spearmanr

RDLogger.DisableLog("rdApp.*")

DATA_PATH = "data/processed/jak1_dataset.csv"
RESULTS_PATH = "results/applicability_domain_metrics.json"
OUT_CSV = "data/processed/applicability_domain_test.csv"

# RF hyperparameters from cross_validate.py's tuning pass, for consistency
# with the headline results.
RF_PARAMS = {"n_estimators": 800, "min_samples_leaf": 2, "max_features": 0.3, "max_depth": 40}


def morgan_fp_bitvect(smiles, radius=2, n_bits=2048):
    mol = Chem.MolFromSmiles(smiles)
    return AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)


def to_array(bitvect, n_bits=2048):
    arr = np.zeros((n_bits,), dtype=np.int8)
    for idx in bitvect.GetOnBits():
        arr[idx] = 1
    return arr


def main():
    df = pd.read_csv(DATA_PATH)
    fps = [morgan_fp_bitvect(s) for s in df["canonical_smiles"]]
    X = np.stack([to_array(fp) for fp in fps])
    y = df["pActivity"].values

    train_mask = (df["split"] == "train").values
    test_mask = (df["split"] == "test").values
    train_fps = [fp for fp, m in zip(fps, train_mask) if m]

    rf = RandomForestRegressor(n_jobs=-1, random_state=42, **RF_PARAMS)
    rf.fit(X[train_mask], y[train_mask])

    X_test = X[test_mask]
    y_test = y[test_mask]
    test_idx = df.index[test_mask]

    # 1. tree-ensemble disagreement
    tree_preds = np.stack([t.predict(X_test) for t in rf.estimators_])  # (n_trees, n_test)
    pred_mean = tree_preds.mean(axis=0)
    pred_std = tree_preds.std(axis=0)
    abs_error = np.abs(pred_mean - y_test)

    # 2. Tanimoto nearest-neighbor distance to the training set
    nn_dist = np.zeros(len(test_idx))
    test_fps = [fp for fp, m in zip(fps, test_mask) if m]
    for i, fp in enumerate(test_fps):
        sims = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
        nn_dist[i] = 1.0 - max(sims)

    out = pd.DataFrame({
        "inchikey": df.loc[test_idx, "inchikey"].values,
        "canonical_smiles": df.loc[test_idx, "canonical_smiles"].values,
        "y_true": y_test,
        "y_pred": pred_mean,
        "abs_error": abs_error,
        "rf_tree_std": pred_std,
        "tanimoto_nn_distance": nn_dist,
    })
    out.to_csv(OUT_CSV, index=False)

    r_std, p_std = pearsonr(pred_std, abs_error)
    rho_std, _ = spearmanr(pred_std, abs_error)
    r_nn, p_nn = pearsonr(nn_dist, abs_error)
    rho_nn, _ = spearmanr(nn_dist, abs_error)

    # simple AD rule: flag the quartile with the worst nn_distance as "outside domain"
    q75 = np.quantile(nn_dist, 0.75)
    in_domain = nn_dist <= q75
    mae_in = float(np.mean(abs_error[in_domain]))
    mae_out = float(np.mean(abs_error[~in_domain]))

    summary = {
        "n_test": int(len(test_idx)),
        "rf_tree_std_vs_abs_error": {"pearson_r": float(r_std), "pearson_p": float(p_std), "spearman_rho": float(rho_std)},
        "tanimoto_nn_distance_vs_abs_error": {"pearson_r": float(r_nn), "pearson_p": float(p_nn), "spearman_rho": float(rho_nn)},
        "nn_distance_quartile_cutoff": float(q75),
        "mae_in_domain_q1_q3": mae_in,
        "mae_outside_domain_q4": mae_out,
    }
    print(json.dumps(summary, indent=2))
    with open(RESULTS_PATH, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved per-molecule AD table to {OUT_CSV}")
    print(f"Saved summary to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
