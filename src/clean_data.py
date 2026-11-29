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
from scaffold_split import scaffold_split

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


def canonicalize_from_inchi(inchi):
    if not isinstance(inchi, str) or not inchi:
        return None, None
    mol = Chem.MolFromInchi(inchi)
    if mol is None:
        return None, None
    try:
        inchikey = Chem.MolToInchiKey(mol)
    except Exception:
        return None, None
    return Chem.MolToSmiles(mol), inchikey


def load_recovered_inchi():
    """Molecules whose activity-endpoint SMILES failed to parse (see README:
    a legacy ChEMBL SMILES-serialization bug), recovered via their
    standard_inchi from ChEMBL's /molecule.json endpoint instead."""
    try:
        df = pd.read_csv(f"{RAW_DIR}/chembl_recovered_inchi.csv")
    except FileNotFoundError:
        return {}
    return {row["molecule_chembl_id"]: row["standard_inchi"] for _, row in df.iterrows()}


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
    recovered_inchi = load_recovered_inchi()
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
            "value_type": r["standard_type"],
            "source": "ChEMBL",
            "source_id": r["molecule_chembl_id"],
            "assay_id": r["assay_chembl_id"],
        })
    print(f"ChEMBL: {n0} raw rows -> {len(df)} after filtering -> {len(rows)} with parseable structure "
          f"({n_recovered} recovered via InChI reconstruction)", file=sys.stderr)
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
    df = pd.read_csv(f"{RAW_DIR}/bindingdb_jak1_full.csv")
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


def main():
    chembl = load_chembl()
    bindingdb = load_bindingdb()
    long_df = pd.concat([chembl, bindingdb], ignore_index=True)
    long_df.to_csv(f"{OUT_DIR}/jak1_measurements_long.csv", index=False)

    # Two-stage aggregation instead of a flat median over every raw record:
    # 1) collapse repeat measurements within the SAME assay (inchikey, assay_id)
    #    to that assay's mean, so an assay that happens to report many
    #    near-duplicate points doesn't dominate the molecule's final value
    #    just by volume.
    # 2) take the median of those per-assay values across assays/sources.
    # This weights "how many independent assays agree" rather than "how many
    # raw rows exist", which is the more defensible heterogeneity handling.
    per_assay = long_df.groupby(["inchikey", "assay_id"]).agg(
        canonical_smiles=("canonical_smiles", "first"),
        assay_pvalue=("pvalue", "mean"),
        source=("source", "first"),
    ).reset_index()

    agg = per_assay.groupby("inchikey").agg(
        canonical_smiles=("canonical_smiles", "first"),
        pActivity=("assay_pvalue", "median"),
        pActivity_std=("assay_pvalue", "std"),
        n_assays=("assay_pvalue", "count"),
        sources=("source", lambda s: "+".join(sorted(set(s)))),
    ).reset_index()
    n_measurements = long_df.groupby("inchikey").size().rename("n_measurements")
    agg = agg.merge(n_measurements, on="inchikey")

    agg["scaffold"] = agg["canonical_smiles"].apply(murcko_scaffold)
    agg = agg[agg["scaffold"].notna()].reset_index(drop=True)

    agg["split"] = scaffold_split(agg)

    agg.to_csv(f"{OUT_DIR}/jak1_dataset.csv", index=False)

    print(f"\nFinal unique-molecule dataset: {len(agg)} molecules", file=sys.stderr)
    print(agg["sources"].value_counts(), file=sys.stderr)
    print(agg["split"].value_counts(), file=sys.stderr)
    print(agg["pActivity"].describe(), file=sys.stderr)
    n_multi_assay = (agg["n_assays"] > 1).sum()
    n_multi_record = (agg["n_measurements"] > 1).sum()
    print(f"Molecules with >1 independent assay: {n_multi_assay} ({n_multi_assay/len(agg)*100:.1f}%)", file=sys.stderr)
    print(f"Molecules with >1 raw measurement (any assay): {n_multi_record} ({n_multi_record/len(agg)*100:.1f}%)", file=sys.stderr)
    high_std = agg[(agg["n_assays"] > 1) & (agg["pActivity_std"] > 1.0)]
    print(f"Molecules with std(pActivity) > 1.0 log unit across independent assays: {len(high_std)}", file=sys.stderr)


if __name__ == "__main__":
    main()
