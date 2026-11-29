"""Parse ChEMBL molecule.json batch responses (saved tool-result files, in
either plain-text or JSON-wrapped [{"type":"text","text":...}] form) into a
CSV of molecule_chembl_id -> standard_inchi / canonical_smiles, used to
recover molecules whose activity-endpoint SMILES failed to parse.
"""
import json
import sys
import csv


def load_text(path):
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        raw = f.read()
    stripped = raw.strip()
    if stripped.startswith("["):
        try:
            blocks = json.loads(stripped)
            if isinstance(blocks, list) and blocks and "text" in blocks[0]:
                return "\n".join(b.get("text", "") for b in blocks)
        except json.JSONDecodeError:
            pass
    return raw


def extract_json_objects(text):
    decoder = json.JSONDecoder()
    pos = 0
    results = []
    n = len(text)
    while pos < n:
        idx = text.find("{", pos)
        if idx == -1:
            break
        try:
            obj, end = decoder.raw_decode(text, idx)
            results.append(obj)
            pos = end
        except json.JSONDecodeError:
            pos = idx + 1
    return results


def main():
    in_paths = sys.argv[1:-1]
    out_path = sys.argv[-1]
    rows = {}
    total_pages = 0
    for p in in_paths:
        text = load_text(p)
        for obj in extract_json_objects(text):
            if "molecules" not in obj:
                continue
            total_pages += 1
            for mol in obj["molecules"]:
                mid = mol.get("molecule_chembl_id")
                if mid is None:
                    continue
                structs = mol.get("molecule_structures") or {}
                rows[mid] = {
                    "molecule_chembl_id": mid,
                    "standard_inchi": structs.get("standard_inchi"),
                    "canonical_smiles": structs.get("canonical_smiles"),
                }
    print(f"Parsed {total_pages} page objects, {len(rows)} unique molecules", file=sys.stderr)
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=["molecule_chembl_id", "standard_inchi", "canonical_smiles"])
        writer.writeheader()
        for mid in sorted(rows):
            writer.writerow(rows[mid])


if __name__ == "__main__":
    main()
