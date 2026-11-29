"""Repeated scaffold-split cross-validation for honest error bars, plus a
light hyperparameter search (done once on the original seed=42 split so it
doesn't overfit to any one of the repeated splits).

For each of N_SEEDS independent Bemis-Murcko scaffold splits, train RF /
LightGBM / XGBoost with the same tuned hyperparameters and evaluate on that
split's held-out test set. Reports mean +/- std, which is what the single
80/10/10 split in train_baseline.py could not show.
"""
import json
import time
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error
from sklearn.model_selection import ParameterSampler
import lightgbm as lgb
import xgboost as xgb

from scaffold_split import scaffold_split

RDLogger.DisableLog("rdApp.*")

DATA_PATH = "data/processed/jak1_dataset.csv"
RESULTS_PATH = "results/cross_validated_metrics.json"
N_SEEDS = 5
SEEDS = [42, 1, 7, 123, 2024]
TUNING_SEED = 42
N_TUNING_ITERS = 12


def morgan_fp(smiles, radius=2, n_bits=2048):
    mol = Chem.MolFromSmiles(smiles)
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
    arr = np.zeros((n_bits,), dtype=np.int8)
    for idx in fp.GetOnBits():
        arr[idx] = 1
    return arr


def evaluate(y_true, y_pred):
    return {
        "r2": float(r2_score(y_true, y_pred)),
        "rmse": float(np.sqrt(mean_squared_error(y_true, y_pred))),
        "mae": float(mean_absolute_error(y_true, y_pred)),
    }


def tune_rf(X_train, y_train, X_val, y_val, n_iter=N_TUNING_ITERS):
    space = {
        "n_estimators": [300, 500, 800],
        "max_depth": [None, 20, 30, 40],
        "min_samples_leaf": [1, 2, 4],
        "max_features": ["sqrt", 0.3, 0.5],
    }
    best = None
    for params in ParameterSampler(space, n_iter=n_iter, random_state=TUNING_SEED):
        model = RandomForestRegressor(n_jobs=-1, random_state=TUNING_SEED, **params)
        model.fit(X_train, y_train)
        rmse = np.sqrt(mean_squared_error(y_val, model.predict(X_val)))
        if best is None or rmse < best[0]:
            best = (rmse, params)
    return best[1]


def tune_lgbm(X_train, y_train, X_val, y_val, n_iter=N_TUNING_ITERS):
    space = {
        "num_leaves": [31, 63, 127],
        "learning_rate": [0.03, 0.05, 0.08],
        "min_child_samples": [10, 20, 40],
        "feature_fraction": [0.7, 0.85, 1.0],
    }
    best = None
    for params in ParameterSampler(space, n_iter=n_iter, random_state=TUNING_SEED):
        model = lgb.LGBMRegressor(n_estimators=1500, random_state=TUNING_SEED, verbosity=-1, **params)
        model.fit(X_train, y_train, eval_set=[(X_val, y_val)],
                  callbacks=[lgb.early_stopping(50, verbose=False)])
        rmse = np.sqrt(mean_squared_error(y_val, model.predict(X_val)))
        if best is None or rmse < best[0]:
            best = (rmse, {**params, "n_estimators": model.best_iteration_})
    return best[1]


def tune_xgb(X_train, y_train, X_val, y_val, n_iter=N_TUNING_ITERS):
    space = {
        "max_depth": [4, 6, 8],
        "learning_rate": [0.03, 0.05, 0.08],
        "subsample": [0.7, 0.85, 1.0],
        "colsample_bytree": [0.6, 0.8, 1.0],
    }
    best = None
    for params in ParameterSampler(space, n_iter=n_iter, random_state=TUNING_SEED):
        model = xgb.XGBRegressor(n_estimators=1500, random_state=TUNING_SEED,
                                  early_stopping_rounds=50, eval_metric="rmse", **params)
        model.fit(X_train, y_train, eval_set=[(X_val, y_val)], verbose=False)
        rmse = np.sqrt(mean_squared_error(y_val, model.predict(X_val)))
        if best is None or rmse < best[0]:
            best = (rmse, {**params, "n_estimators": int(model.best_iteration)})
    return best[1]


def main():
    df = pd.read_csv(DATA_PATH)
    print(f"Loaded {len(df)} molecules")
    X = np.stack([morgan_fp(s) for s in df["canonical_smiles"]])
    y = df["pActivity"].values
    scaffolds = df["scaffold"].values

    # --- tune once on the original seed=42 split ---
    tuning_split = scaffold_split(df, seed=TUNING_SEED)
    tr, va = (tuning_split == "train").values, (tuning_split == "val").values
    print("Tuning RF...")
    rf_params = tune_rf(X[tr], y[tr], X[va], y[va])
    print("  best RF params:", rf_params)
    print("Tuning LightGBM...")
    lgbm_params = tune_lgbm(X[tr], y[tr], X[va], y[va])
    print("  best LightGBM params:", lgbm_params)
    print("Tuning XGBoost...")
    xgb_params = tune_xgb(X[tr], y[tr], X[va], y[va])
    print("  best XGBoost params:", xgb_params)

    tuned_params = {"random_forest": rf_params, "lightgbm": lgbm_params, "xgboost": xgb_params}

    # --- repeated scaffold splits with the locked hyperparameters ---
    per_seed = {"random_forest": [], "lightgbm": [], "xgboost": []}
    t0 = time.time()
    for seed in SEEDS:
        split = scaffold_split(df, seed=seed)
        tr, va, te = (split == "train").values, (split == "val").values, (split == "test").values
        X_tr, y_tr = X[tr], y[tr]
        X_va, y_va = X[va], y[va]
        X_te, y_te = X[te], y[te]

        rf = RandomForestRegressor(n_jobs=-1, random_state=seed, **rf_params)
        rf.fit(X_tr, y_tr)
        per_seed["random_forest"].append(evaluate(y_te, rf.predict(X_te)))

        lgbm = lgb.LGBMRegressor(random_state=seed, verbosity=-1, **lgbm_params)
        lgbm.fit(X_tr, y_tr)
        per_seed["lightgbm"].append(evaluate(y_te, lgbm.predict(X_te)))

        xgbr = xgb.XGBRegressor(random_state=seed, **xgb_params)
        xgbr.fit(X_tr, y_tr)
        per_seed["xgboost"].append(evaluate(y_te, xgbr.predict(X_te)))

        print(f"seed {seed}: RF R2={per_seed['random_forest'][-1]['r2']:.3f} "
              f"LGBM R2={per_seed['lightgbm'][-1]['r2']:.3f} "
              f"XGB R2={per_seed['xgboost'][-1]['r2']:.3f} "
              f"({time.time()-t0:.0f}s elapsed)")

    summary = {}
    for model_name, runs in per_seed.items():
        summary[model_name] = {}
        for metric in ["r2", "rmse", "mae"]:
            vals = [r[metric] for r in runs]
            summary[model_name][metric] = {"mean": float(np.mean(vals)), "std": float(np.std(vals)), "values": vals}

    print("\n=== Repeated scaffold-split CV results (n=%d seeds) ===" % len(SEEDS))
    for model_name, m in summary.items():
        print(f"{model_name}: R2={m['r2']['mean']:.3f}+/-{m['r2']['std']:.3f}  "
              f"RMSE={m['rmse']['mean']:.3f}+/-{m['rmse']['std']:.3f}  "
              f"MAE={m['mae']['mean']:.3f}+/-{m['mae']['std']:.3f}")

    with open(RESULTS_PATH, "w") as f:
        json.dump({"seeds": SEEDS, "tuned_params": tuned_params, "per_seed": per_seed, "summary": summary}, f, indent=2)
    print(f"\nSaved to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
