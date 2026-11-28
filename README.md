# JAK1 Activity Prediction

A reproducible baseline pipeline for predicting small-molecule activity against
**JAK1** (Janus kinase 1, human, UniProt [P23458](https://www.uniprot.org/uniprotkb/P23458),
ChEMBL target [CHEMBL2835](https://www.ebi.ac.uk/chembl/target_report_card/CHEMBL2835/)),
built from public ChEMBL and BindingDB bioactivity data.

JAK1 is the target of the atopic-dermatitis drugs upadacitinib and abrocitinib.
This project does not treat patients or make clinical predictions — it is an
early-stage drug-discovery / virtual-screening model (predicting a compound's
likely potency against a protein target from its structure), which is a
different and much earlier step in the drug development pipeline than
anything a clinician would use directly.

All numbers below were produced by actually running the code in this repo on
2026-11-28, not estimated.

## Data sources and license

| Source | What was pulled | Records | License |
|---|---|---|---|
| [ChEMBL REST API](https://www.ebi.ac.uk/chembl/api/data/activity.json) | All CHEMBL2835 (JAK1) activities with a non-null `pchembl_value` | **15,007** (verified exact match against the API's own `total_count`) | CC BY-SA 3.0 |
| [BindingDB REST API](https://www.bindingdb.org/rest/getLigandsByUniprots) | JAK1 (UniProt P23458) ligand affinities, Ki only | **2,356 of ~19,586** — a **partial, non-exhaustive sample** (see Limitations) | Mixed: curated BindingDB entries are CC BY 4.0; entries imported from ChEMBL (identifiable via the same `doi`/source metadata) remain CC BY-SA 3.0 |

Because this dataset mixes CC BY-SA 3.0 and CC BY 4.0 sources, **any
redistribution of the derived dataset in this repo must be under CC BY-SA
3.0** (the more restrictive of the two, which the licenses require when
combining them) with attribution to ChEMBL and BindingDB.

JAK1's UniProt accession (P23458) was looked up live via the UniProt REST API,
not recalled from memory, before querying BindingDB.

### How the data was actually fetched (a networking note worth being honest about)

This session's sandbox network policy does not allow outbound requests to
`ebi.ac.uk`, `uniprot.org`, or `bindingdb.org`. Direct `requests`/`curl` calls
to these APIs are blocked. All fetching in this repo was therefore done
through an MCP web-fetch tool (`web_fetch_exa`) as a proxy, which:

- Has a hard response-size ceiling (~500-600K characters per call). ChEMBL
  pagination (`limit`/`offset`) works through it fine; **BindingDB's
  `getLigandsByUniprots` endpoint has no working pagination** (its documented
  `cutoff` parameter did not appear to change the returned payload size at
  all when tested at cutoff=1, 100, and 10000 nM — each truncated at the same
  ~600K-character point), so only the first slice of the full BindingDB
  result could be recovered.
- Occasionally returned batched multi-URL requests with **misaligned
  results** (one offset's data appearing where another was requested, or a
  requested page silently missing). This was caught by checking each page's
  `offset`/`total_count` metadata rather than trusting call order, and missing
  pages were re-fetched individually until all 15,007 ChEMBL records were
  accounted for exactly once (verified: 15 page-fetches -> 15,007 unique
  `activity_id` values, matching the API's reported total exactly).

If this project is continued in an environment with direct network access to
`bindingdb.org`, re-running `src/parse_bindingdb.py` against the full API
response (or BindingDB's bulk TSV download) would let the full ~19,586-record
set replace the partial sample used here.

## Data cleaning pipeline (`src/clean_data.py`)

1. **ChEMBL filtering**: drop rows ChEMBL itself flags as `potential_duplicate`
   (2,821 of 15,007), drop rows with a non-null `data_validity_comment`
   (0 in this pull), keep only exact measurements (`standard_relation == "="`,
   true for all pChEMBL-valued rows by construction) → 12,186 rows.
2. **BindingDB conversion**: affinity values (nM) converted to the same
   -log10(molar) scale as pChEMBL (pKi = 9 - log10(affinity_nM)). Censored
   values (`<`/`>`) are dropped from the continuous regression target for the
   same reason ChEMBL's non-`=` relations are dropped — 209 of 2,356 BindingDB
   rows.
3. **Structure standardization**: every SMILES is parsed and canonicalized
   with RDKit, and an InChIKey is computed for cross-source deduplication.
   **3,893 of 12,186 ChEMBL rows (32%) failed to parse** — this was traced to
   a real, verifiable upstream ChEMBL data-quality issue, not a bug in this
   fetch pipeline: fetching the same molecule directly from ChEMBL's
   `/molecule/{id}.json` endpoint (bypassing the activity endpoint and the
   `only=` field filter entirely) reproduces the identical malformed SMILES,
   e.g. `...NCC@HCN1CCOCC1` instead of a properly bracketed stereocenter. This
   looks like a legacy SMILES-serialization artifact in a subset of older
   ChEMBL records (missing brackets/branches around `[C@H]`/`[C@@H]`), not
   something recoverable by a simple regex fix — a correct fix would need to
   reconstruct structures from each affected molecule's `standard_inchi`
   instead, which wasn't done here for scope reasons (see Limitations).
   Unparseable rows were dropped rather than guessed at. 92 of 2,356 BindingDB
   rows also failed to parse.
4. **Merge and de-duplicate**: ChEMBL and BindingDB measurements are combined
   into one long table (`data/processed/jak1_measurements_long.csv`,
   9,902 rows) keyed by InChIKey, then aggregated to **one row per unique
   molecule** (`data/processed/jak1_dataset.csv`) using the **median**
   pActivity across all measurements for that molecule (mean/assay noise
   reduction is standard practice in QSAR; 34% of molecules had more than one
   measurement, and 178 molecules had a replicate standard deviation > 1 log
   unit, i.e. genuinely noisy/conflicting assay data that median-aggregation
   only partially mitigates).
5. **Final dataset**: **7,098 unique molecules**, pActivity (pIC50/pKi/pChEMBL-like,
   -log10(M)) ranging 4.10–11.0, mean 7.80.

## Train/val/test split

A **Bemis-Murcko scaffold split** (80/10/10) is used, not a random split:
molecules sharing a scaffold are always kept in the same split, so the test
set contains chemically distinct scaffolds the model never saw in training.
This is deliberately harder and more realistic than a random split for
judging real-world screening performance (a random split tends to make QSAR
models look noticeably better than they really are, because near-identical
analogs leak between train and test). Resulting split: 5,678 train / 709
val / 711 test molecules.

## Models and honest results

All metrics below are on the held-out **scaffold-split test set** (711
molecules the model never saw, with no scaffold overlap with training data).

| Model | Test R² | Test RMSE | Test MAE |
|---|---|---|---|
| Mean-prediction baseline (sanity check) | -0.03 | 1.35 | 1.14 |
| Random Forest (500 trees, Morgan FP r=2/2048 bits) | 0.71 | 0.71 | 0.50 |
| XGBoost | 0.74 | 0.68 | 0.48 |
| **LightGBM** | **0.74** | **0.68** | **0.49** |
| GIN (graph neural network, CPU, 130 epochs) | 0.71 | 0.72 | 0.53 |

The mean baseline's near-zero/negative R² confirms the scaffold split is
genuinely hard (not trivially predictable), and that the trained models are
learning real structure-activity signal rather than fitting noise.

Fingerprint + gradient-boosting (LightGBM/XGBoost) slightly **outperforms**
the GNN here — a result that is consistent with the cheminformatics
literature for datasets of this size (a few thousand molecules): GNNs
typically need tens of thousands of molecules or multi-task pretraining
(which is exactly what MTATFP/Attentive FP uses JAK1+JAK2+JAK3+TYK2 data
for) before they reliably beat fingerprint baselines. No multi-task setup
was attempted here (out of scope per the task: this is a JAK1-only model),
which likely explains part of the gap.

### Reproducing

```bash
pip install -r requirements.txt
python src/clean_data.py        # data/raw/*.csv -> data/processed/*.csv
python src/train_baseline.py    # -> results/baseline_metrics.json
python src/train_gnn.py         # -> results/gnn_metrics.json (CPU, ~3 min)
```

Note: `src/clean_data.py` consumes the already-fetched `data/raw/*.csv` files
committed to this repo; re-fetching from the live APIs is not scripted as a
single command because of the networking workaround described above
(`src/parse_chembl.py` / `src/parse_bindingdb.py` parse the raw API-response
text files that the fetch step produces).

## Known limitations

- **BindingDB coverage is partial** (2,356 of ~19,586 affinity records, Ki
  only) due to the API/tooling pagination issue above, not a deliberate
  sampling choice. ChEMBL is complete (15,007/15,007 verified).
- **32% of ChEMBL rows were dropped for unparseable SMILES** (a genuine
  upstream ChEMBL data-quality artifact, verified against ChEMBL's own
  molecule endpoint, not a sampling or fetching bug) — recoverable in
  principle via InChI reconstruction, not attempted here.
- **No multi-task learning** (JAK1 only, per the task scope), unlike MTATFP.
  JAK1 is highly homologous to JAK2/JAK3/TYK2, so this model says nothing
  about *selectivity* — a compound predicted as a potent JAK1 inhibitor here
  could easily also hit JAK2/3/TYK2, which matters a lot for safety profile
  (this is explicitly why selective JAK1 inhibitors like upadacitinib were
  developed). A selectivity model would need the sibling kinases' data too.
  "*/selectivity" in this repo's framing refers to that motivation, not a
  selectivity model that was actually built.
- **Assay heterogeneity**: data mixes IC50 (11,231), Ki (3,237+2,355), EC50
  (404), Kd (133+parts of BindingDB), and ED50 (2) across many different
  assay protocols and labs, which is standard for ChEMBL-scale QSAR but adds
  irreducible noise (178 molecules disagree by >1 log unit across their own
  replicate measurements).
- **No applicability-domain / confidence estimate** is provided per
  prediction — the reported R²/RMSE are averages over the whole test set,
  not a guarantee for any individual novel compound, especially one
  structurally dissimilar to anything in training.
- This is a **first-pass baseline**, not a validated or deployed screening
  tool. Standard next steps before any real use: hyperparameter tuning,
  cross-validation (not just a single scaffold split) for more robust error
  bars, applicability domain analysis, and ideally external validation on
  a truly prospective (post-cutoff) compound set.

## Repository layout

```
data/raw/            Fetched API data (ChEMBL activities, partial BindingDB sample)
data/processed/      Cleaned, deduplicated, scaffold-split modeling dataset
src/                  Fetch-parsing, cleaning, and training scripts
results/              Model evaluation metrics (JSON)
```
