"""Clean ChEMBL activity data for JAK2, JAK3 and TYK2 into per-target,
per-molecule datasets, using the same filtering/canonicalization/aggregation
logic as clean_data.py's load_chembl(), so the four kinases are processed
identically and are comparable for the selectivity analysis.

Input:
  data/raw/chembl_jak2_activities.csv
  data/raw/chembl_jak3_activities.csv
  data/raw/chembl_tyk2_activities.csv
  data/raw/chembl_recovered_inchi.csv  (shared InChI-recovery map, covers
                                         JAK1 + JAK2/JAK3/TYK2 failed ids)

Output (one file per target):
  data/processed/{jak2,jak3,tyk2}_dataset.csv
    inchikey, canonical_smiles, pActivity, pActivity_std, n_assays, n_measurements
"""
import sys
import pandas as pd
from rdkit import RDLogger
from clean_data import canonicalize, canonicalize_from_inchi, load_recovered_inchi, murcko_scaffold
from scaffold_split import scaffold_split

RDLogger.DisableLog("rdApp.*")

RAW_DIR = "data/raw"
OUT_DIR = "data/processed"

TARGETS = ["jak2", "jak3", "tyk2"]


def load_target(name, recovered_inchi):
    df = pd.read_csv(f"{RAW_DIR}/chembl_{name}_activities.csv")
    n0 = len(df)
    df = df[df["potential_duplicate"] == 0].copy()
    df = df[df["data_validity_comment"].isna()].copy()
    df = df[df["standard_relation"] == "="].copy()
    df = df[df["pchembl_value"].notna()].copy()
    rows = []
    n_recovered = 0
    for _, r in df.iterrows():
        canon, inchikey = canonicalize(r["canonical_smiles"])
        if canon is None:
            inchi = recovered_inchi.get(r["molecule_chembl_id"])
            canon, inchikey = canonicalize_from_inchi(inchi)
            if canon is None:
                continue
            n_recovered += 1
        rows.append({
            "inchikey": inchikey,
            "canonical_smiles": canon,
            "pvalue": float(r["pchembl_value"]),
            "assay_id": r["assay_chembl_id"],
        })
    long_df = pd.DataFrame(rows)
    print(f"{name.upper()}: {n0} raw rows -> {len(df)} after filtering -> {len(long_df)} with parseable "
          f"structure ({n_recovered} recovered via InChI reconstruction)", file=sys.stderr)

    per_assay = long_df.groupby(["inchikey", "assay_id"]).agg(
        canonical_smiles=("canonical_smiles", "first"),
        assay_pvalue=("pvalue", "mean"),
    ).reset_index()
    agg = per_assay.groupby("inchikey").agg(
        canonical_smiles=("canonical_smiles", "first"),
        pActivity=("assay_pvalue", "median"),
        pActivity_std=("assay_pvalue", "std"),
        n_assays=("assay_pvalue", "count"),
    ).reset_index()
    n_measurements = long_df.groupby("inchikey").size().rename("n_measurements")
    agg = agg.merge(n_measurements, on="inchikey")

    agg["scaffold"] = agg["canonical_smiles"].apply(murcko_scaffold)
    agg = agg[agg["scaffold"].notna()].reset_index(drop=True)
    agg["split"] = scaffold_split(agg)

    print(f"{name.upper()}: {len(agg)} unique molecules", file=sys.stderr)
    print(agg["split"].value_counts(), file=sys.stderr)
    return agg


def main():
    recovered_inchi = load_recovered_inchi()
    for name in TARGETS:
        agg = load_target(name, recovered_inchi)
        agg.to_csv(f"{OUT_DIR}/{name}_dataset.csv", index=False)


if __name__ == "__main__":
    main()
