"""Generate paginated ChEMBL activity.json URLs for JAK2/JAK3/TYK2, for the
selectivity model. Same field trimming as the original JAK1 fetch."""
import sys

TARGETS = {
    "JAK2": ("CHEMBL2971", 18070),
    "JAK3": ("CHEMBL2148", 10824),
    "TYK2": ("CHEMBL3553", 10612),
}
FIELDS = ("activity_id,molecule_chembl_id,canonical_smiles,standard_type,standard_relation,"
          "standard_value,standard_units,pchembl_value,standard_flag,activity_comment,"
          "data_validity_comment,potential_duplicate,assay_chembl_id,document_chembl_id")
LIMIT = 1000

for name, (chembl_id, total) in TARGETS.items():
    offset = 0
    while offset < total:
        url = (
            "https://www.ebi.ac.uk/chembl/api/data/activity.json?"
            f"target_chembl_id={chembl_id}&pchembl_value__isnull=false"
            f"&limit={LIMIT}&offset={offset}&only={FIELDS}"
        )
        print(f"{name}\t{offset}\t{url}")
        offset += LIMIT
