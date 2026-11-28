"""Parse one or more concatenated ChEMBL activity.json API responses (as saved by
the web_fetch_exa tool-results files) into a single deduplicated CSV."""
import json
import sys
import csv

FIELDS = [
    "activity_id", "molecule_chembl_id", "canonical_smiles", "standard_type",
    "standard_relation", "standard_value", "standard_units", "pchembl_value",
    "standard_flag", "activity_comment", "data_validity_comment",
    "potential_duplicate", "assay_chembl_id", "document_chembl_id",
]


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
    all_rows = {}
    total_pages = 0
    for p in in_paths:
        with open(p, "r", encoding="utf-8", errors="replace") as f:
            text = f.read()
        objs = extract_json_objects(text)
        for obj in objs:
            if "activities" not in obj:
                continue
            total_pages += 1
            for act in obj["activities"]:
                aid = act.get("activity_id")
                if aid is None:
                    continue
                all_rows[aid] = {k: act.get(k) for k in FIELDS}
    print(f"Parsed {total_pages} page objects, {len(all_rows)} unique activity_id rows", file=sys.stderr)
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        for aid in sorted(all_rows):
            writer.writerow(all_rows[aid])


if __name__ == "__main__":
    main()
