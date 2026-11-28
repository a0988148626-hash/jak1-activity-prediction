"""Train baseline ML models (Random Forest, LightGBM, XGBoost) to predict
JAK1 pActivity (pIC50/pKi/pChEMBL-like, -log10(M)) from Morgan fingerprints,
using the scaffold-based train/val/test split from clean_data.py.
"""
import json
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error
import lightgbm as lgb
import xgboost as xgb

RDLogger.DisableLog("rdApp.*")

DATA_PATH = "data/processed/jak1_dataset.csv"
RESULTS_PATH = "results/baseline_metrics.json"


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


def main():
    df = pd.read_csv(DATA_PATH)
    print(f"Loaded {len(df)} molecules")

    X = np.stack([morgan_fp(s) for s in df["canonical_smiles"]])
    y = df["pActivity"].values

    train_mask = (df["split"] == "train").values
    val_mask = (df["split"] == "val").values
    test_mask = (df["split"] == "test").values

    X_train, y_train = X[train_mask], y[train_mask]
    X_val, y_val = X[val_mask], y[val_mask]
    X_test, y_test = X[test_mask], y[test_mask]
    print(f"train={len(y_train)} val={len(y_val)} test={len(y_test)}")

    results = {}

    rf = RandomForestRegressor(n_estimators=500, max_depth=None, n_jobs=-1, random_state=42)
    rf.fit(X_train, y_train)
    results["random_forest"] = {
        "val": evaluate(y_val, rf.predict(X_val)),
        "test": evaluate(y_test, rf.predict(X_test)),
    }

    lgbm = lgb.LGBMRegressor(n_estimators=1000, learning_rate=0.05, num_leaves=63,
                              random_state=42, verbosity=-1)
    lgbm.fit(X_train, y_train, eval_set=[(X_val, y_val)],
             callbacks=[lgb.early_stopping(50, verbose=False)])
    results["lightgbm"] = {
        "val": evaluate(y_val, lgbm.predict(X_val)),
        "test": evaluate(y_test, lgbm.predict(X_test)),
        "best_iteration": lgbm.best_iteration_,
    }

    xgbr = xgb.XGBRegressor(n_estimators=1000, learning_rate=0.05, max_depth=6,
                             subsample=0.8, colsample_bytree=0.8, random_state=42,
                             early_stopping_rounds=50, eval_metric="rmse")
    xgbr.fit(X_train, y_train, eval_set=[(X_val, y_val)], verbose=False)
    results["xgboost"] = {
        "val": evaluate(y_val, xgbr.predict(X_val)),
        "test": evaluate(y_test, xgbr.predict(X_test)),
        "best_iteration": int(xgbr.best_iteration),
    }

    # Trivial baseline: predict the training mean (sanity check the split is learnable at all)
    mean_pred_val = np.full_like(y_val, y_train.mean())
    mean_pred_test = np.full_like(y_test, y_train.mean())
    results["mean_baseline"] = {
        "val": evaluate(y_val, mean_pred_val),
        "test": evaluate(y_test, mean_pred_test),
    }

    for name, r in results.items():
        print(f"\n{name}:")
        for split in ["val", "test"]:
            m = r[split]
            print(f"  {split}: R2={m['r2']:.3f} RMSE={m['rmse']:.3f} MAE={m['mae']:.3f} (n={m['n']})")

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved metrics to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
