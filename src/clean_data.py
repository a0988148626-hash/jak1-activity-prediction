"""Clean and merge ChEMBL + BindingDB JAK1 activity data into a single
molecule-level dataset with a scaffold-based train/val/test split.

Input:
  data/raw/chembl_jak1_activities.csv   (one row per ChEMBL activity record)
  data/raw/bindingdb_jak1_partial.csv   (one row per BindingDB affinity record, Ki only, partial sample)

Output:
  data/processed/jak1_dataset.csv       (one row per unique molecule: InChIKey, canonical SMILES,
                                          pActivity (median across all measurements), n_measurements,
                                          sources, scaffold, split)
  data/processed/jak1_measurements_long.csv (long table of every individual measurement kept, for transparency)
"""
import math
import sys
import pandas as pd
from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

RAW_DIR = "data/raw"
OUT_DIR = "data/processed"


def canonicalize(smiles):
    if not isinstance(smiles, str) or not smiles:
        return None, None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None
    try:
        inchikey = Chem.MolToInchiKey(mol)
    except Exception:
        return None, None
    canon_smiles = Chem.MolToSmiles(mol)
    return canon_smiles, inchikey


def murcko_scaffold(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        return Chem.MolToSmiles(scaffold)
    except Exception:
        return None


def load_chembl():
    df = pd.read_csv(f"{RAW_DIR}/chembl_jak1_activities.csv")
    n0 = len(df)
    # ChEMBL's own duplicate flag: drop to avoid double counting the same
    # measurement entered more than once in the database.
    df = df[df["potential_duplicate"] == 0].copy()
    # data_validity_comment flags things like "Outside typical range" - drop if present.
    df = df[df["data_validity_comment"].isna()].copy()
    # Only keep exact (non-censored) measurements, consistent with pChEMBL's own definition.
    df = df[df["standard_relation"] == "="].copy()
    df = df[df["pchembl_value"].notna()].copy()
    rows = []
    for _, r in df.iterrows():
        canon, inchikey = canonicalize(r["canonical_smiles"])
        if canon is None:
            continue
        rows.append({
            "inchikey": inchikey,
            "canonical_smiles": canon,
            "pvalue": float(r["pchembl_value"]),
            "value_type": r["standard_type"],
            "source": "ChEMBL",
            "source_id": r["molecule_chembl_id"],
            "assay_id": r["assay_chembl_id"],
        })
    print(f"ChEMBL: {n0} raw rows -> {len(df)} after filtering -> {len(rows)} with parseable SMILES", file=sys.stderr)
    return pd.DataFrame(rows)


def bindingdb_affinity_to_p(affinity_type, affinity_str):
    s = str(affinity_str).strip()
    if s.startswith("<") or s.startswith(">"):
        return None  # censored, exclude from continuous target (consistent with ChEMBL relation=='=' filter)
    try:
        nm = float(s)
    except ValueError:
        return None
    if nm <= 0:
        return None
    # BindingDB affinities from this endpoint are reported in nM.
    molar = nm * 1e-9
    return -math.log10(molar)


def load_bindingdb():
    df = pd.read_csv(f"{RAW_DIR}/bindingdb_jak1_partial.csv")
    n0 = len(df)
    rows = []
    for _, r in df.iterrows():
        canon, inchikey = canonicalize(r["smile"])
        if canon is None:
            continue
        p = bindingdb_affinity_to_p(r["affinity_type"], r["affinity"])
        if p is None:
            continue
        rows.append({
            "inchikey": inchikey,
            "canonical_smiles": canon,
            "pvalue": p,
            "value_type": r["affinity_type"],
            "source": "BindingDB",
            "source_id": str(r["monomerid"]),
            "assay_id": r["doi"],
        })
    print(f"BindingDB: {n0} raw rows -> {len(rows)} with parseable SMILES + exact affinity", file=sys.stderr)
    return pd.DataFrame(rows)


def scaffold_split(mol_df, seed=42, frac_train=0.8, frac_val=0.1):
    import random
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


def main():
    chembl = load_chembl()
    bindingdb = load_bindingdb()
    long_df = pd.concat([chembl, bindingdb], ignore_index=True)
    long_df.to_csv(f"{OUT_DIR}/jak1_measurements_long.csv", index=False)

    agg = long_df.groupby("inchikey").agg(
        canonical_smiles=("canonical_smiles", "first"),
        pActivity=("pvalue", "median"),
        pActivity_std=("pvalue", "std"),
        n_measurements=("pvalue", "count"),
        sources=("source", lambda s: "+".join(sorted(set(s)))),
    ).reset_index()

    agg["scaffold"] = agg["canonical_smiles"].apply(murcko_scaffold)
    agg = agg[agg["scaffold"].notna()].reset_index(drop=True)

    agg["split"] = scaffold_split(agg)

    agg.to_csv(f"{OUT_DIR}/jak1_dataset.csv", index=False)

    print(f"\nFinal unique-molecule dataset: {len(agg)} molecules", file=sys.stderr)
    print(agg["sources"].value_counts(), file=sys.stderr)
    print(agg["split"].value_counts(), file=sys.stderr)
    print(agg["pActivity"].describe(), file=sys.stderr)
    n_multi = (agg["n_measurements"] > 1).sum()
    print(f"Molecules with >1 measurement: {n_multi} ({n_multi/len(agg)*100:.1f}%)", file=sys.stderr)
    high_std = agg[(agg["n_measurements"] > 1) & (agg["pActivity_std"] > 1.0)]
    print(f"Molecules with std(pActivity) > 1.0 log unit across replicates: {len(high_std)}", file=sys.stderr)


if __name__ == "__main__":
    main()
