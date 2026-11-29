"""Shared Bemis-Murcko scaffold split, usable with any random seed so it can
be repeated for more robust cross-validated error bars (see cross_validate.py)."""
import random
import pandas as pd


def scaffold_split(mol_df, seed=42, frac_train=0.8, frac_val=0.1):
    scaffold_to_indices = {}
    for idx, scaf in mol_df["scaffold"].items():
        scaffold_to_indices.setdefault(scaf, []).append(idx)
    groups = list(scaffold_to_indices.values())
    rng = random.Random(seed)
    rng.shuffle(groups)
    groups.sort(key=len, reverse=True)
    n_total = len(mol_df)
    n_train_target = int(frac_train * n_total)
    n_val_target = int(frac_val * n_total)
    train_idx, val_idx, test_idx = [], [], []
    for g in groups:
        if len(train_idx) + len(g) <= n_train_target or (not val_idx and not test_idx and len(train_idx) < n_train_target):
            train_idx.extend(g)
        elif len(val_idx) + len(g) <= n_val_target:
            val_idx.extend(g)
        else:
            test_idx.extend(g)
    split = pd.Series(index=mol_df.index, dtype=object)
    split.loc[train_idx] = "train"
    split.loc[val_idx] = "val"
    split.loc[test_idx] = "test"
    return split
