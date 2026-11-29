"""Generate the batch-fetch URLs for recovering structures of ChEMBL molecules
whose activity-endpoint canonical_smiles failed to parse (see clean_data.py).

This script only prints URLs (meant to be fetched externally, batch by batch,
and saved to data/raw/chembl_inchi_pages/); the actual fetching happens via
the web-fetch tool in the session, one URL at a time to avoid the
cross-contamination seen with concurrent multi-URL batches earlier in this
project.
"""
import sys

BATCH_SIZE = 100

with open("data/raw/failed_molecule_ids.txt") as f:
    ids = [l.strip() for l in f if l.strip()]

for i in range(0, len(ids), BATCH_SIZE):
    batch = ids[i:i + BATCH_SIZE]
    url = (
        "https://www.ebi.ac.uk/chembl/api/data/molecule.json?"
        f"molecule_chembl_id__in={','.join(batch)}"
        "&only=molecule_chembl_id,molecule_structures.standard_inchi,molecule_structures.canonical_smiles"
        f"&limit={BATCH_SIZE}"
    )
    print(url, file=sys.stdout)
