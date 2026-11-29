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

All numbers below were produced by actually running the code in this repo
(2026-11-28 to 2026-11-29), not estimated.

## Data sources and license

| Source | What was pulled | Records | License |
|---|---|---|---|
| [ChEMBL REST API](https://www.ebi.ac.uk/chembl/api/data/activity.json) | All CHEMBL2835 (JAK1) activities with a non-null `pchembl_value` | **15,007** (verified exact match against the API's own `total_count`) | CC BY-SA 3.0 |
| [BindingDB REST API](https://www.bindingdb.org/rest/getLigandsByUniprots) | JAK1 (UniProt P23458) ligand affinities (IC50/Ki/EC50/Kd) | **19,167 unique records** (19,586 raw, 419 exact duplicates removed) — complete, verified against the live API's own count | Mixed: curated BindingDB entries are CC BY 4.0; entries imported from ChEMBL (identifiable via shared `doi`/source metadata) remain CC BY-SA 3.0 |

Because this dataset mixes CC BY-SA 3.0 and CC BY 4.0 sources, **any
redistribution of the derived dataset in this repo must be under CC BY-SA
3.0** (the more restrictive of the two, which the licenses require when
combining them) with attribution to ChEMBL and BindingDB.

JAK1's UniProt accession (P23458) was looked up live via the UniProt REST API,
not recalled from memory, before querying BindingDB.

### How the data was actually fetched (a networking note worth being honest about)

This project's cloud sandbox network policy does not allow outbound requests
to `ebi.ac.uk`, `uniprot.org`, or `bindingdb.org` by default. Both the
ChEMBL activity pull and the ChEMBL structure-recovery pass (below) were done
through an MCP web-fetch tool (`web_fetch_exa`) as a proxy, which has a hard
response-size ceiling (~500-600K characters per call, and a 2048-character
URL length limit) — ChEMBL's own offset/limit pagination, and its
`molecule_chembl_id__in=` batch filter, both work fine through it once
batched to stay under those caps. ChEMBL's REST API (`activity.json`,
`molecule.json`, even its own `/status.json` health check) also had a
multi-hour outage mid-session, confirmed genuinely server-side (the plain
`ebi.ac.uk/chembl/` website kept loading throughout) rather than a networking
problem on this end; work resumed once it recovered.

**BindingDB's `getLigandsByUniprots` endpoint has no working pagination** at
all (its documented `cutoff` parameter didn't change the returned payload
size when tested at cutoff=1, 100, and 10000 nM — each truncated at the same
point through the proxy), so a first pass only recovered 2,356 of ~19,586
records, Ki only (kept in `data/raw/bindingdb_jak1_partial.csv` for the
record). That was fixed properly rather than worked around: a second cloud
session was spun up in a purpose-built environment with direct, uncapped
network access to `bindingdb.org`, which pulled the complete dataset with
plain Python in a single call (no pagination needed — the endpoint returns
everything at once; the proxy's size cap was the only real obstacle). It
verified **19,586** affinity records from the live API, deduplicated to
**19,167**, and opened a PR with the full file
(`data/raw/bindingdb_jak1_full.csv`), which was reviewed and merged.
`src/clean_data.py` now reads the full file.

## Data cleaning pipeline (`src/clean_data.py`)

1. **ChEMBL filtering**: drop rows ChEMBL itself flags as `potential_duplicate`
   (2,821 of 15,007), drop rows with a non-null `data_validity_comment`
   (0 in this pull), keep only exact measurements (`standard_relation == "="`,
   true for all pChEMBL-valued rows by construction) → 12,186 rows.
2. **BindingDB filtering & conversion**: affinity values (nM) converted to the
   same -log10(molar) scale as pChEMBL. Censored values (`<`/`>`) are dropped
   from the continuous regression target, for the same reason ChEMBL's
   non-`=` relations are dropped — 4,517 of 19,167 BindingDB rows.
3. **Structure standardization + recovery**: every SMILES is parsed and
   canonicalized with RDKit, and an InChIKey is computed for cross-source
   deduplication. **3,893 of 12,186 ChEMBL rows (3,427 distinct molecules,
   32%) initially failed to parse** — traced to a real, verifiable legacy
   ChEMBL data-quality issue (confirmed directly against ChEMBL's own
   `/molecule/{id}.json` endpoint, independent of this fetch pipeline): a
   subset of older records store stereocenters without their brackets, e.g.
   `...NCC@HCN1CCOCC1` instead of a properly bracketed `[C@H]`. Rather than
   drop these, the affected molecules' `standard_inchi` was batch-fetched
   from ChEMBL's `molecule.json?molecule_chembl_id__in=...` endpoint (35
   calls of ~100 IDs each) and reconstructed with RDKit's `MolFromInchi`.
   **3,389 of 3,427 (98.9%) recovered cleanly** with zero further parse
   failures; the remaining 38 simply have no `standard_inchi` in ChEMBL at
   all (not the bracket-dropping bug — genuinely unrecoverable this way).
   BindingDB's own SMILES parsed cleanly throughout (~0.1% failures).
4. **Merge and aggregate**: ChEMBL and BindingDB measurements are combined
   into one long table (`data/processed/jak1_measurements_long.csv`) keyed by
   InChIKey. Aggregation is **two-stage**, not a flat median over every raw
   record: first, repeat measurements within the *same assay*
   (`inchikey, assay_id`) are averaged, so an assay that happens to report
   many near-duplicate points can't dominate a molecule's value by volume
   alone; then the **median** of those per-assay values is taken across
   assays/sources. 81.9% of molecules (10,070) have more than one
   independent assay behind their value, and 95 of those disagree by more
   than 1 log unit across assays — genuine cross-lab noise that
   median-aggregation only partly smooths over.
5. **Final dataset**: **12,299 unique molecules** — 10,048 with measurements
   from both ChEMBL and BindingDB, 1,831 from BindingDB only, 420 from
   ChEMBL only (most ChEMBL activities turn out to already be mirrored
   inside BindingDB's own dataset, which itself imports from ChEMBL).
   pActivity (pIC50/pKi/pChEMBL-like, -log10(M)) ranges 4.01–11.90, mean 7.89.

## Train/val/test split

A **Bemis-Murcko scaffold split** (80/10/10) is used, not a random split:
molecules sharing a scaffold are always kept in the same split, so the test
set contains chemically distinct scaffolds the model never saw in training.
This is deliberately harder and more realistic than a random split for
judging real-world screening performance (a random split tends to make QSAR
models look noticeably better than they really are, because near-identical
analogs leak between train and test). Resulting split: 9,839 train / 1,229
val / 1,231 test molecules.

## Models and honest results

### Single scaffold split (`src/train_baseline.py`, `src/train_gnn.py`)

All metrics on the held-out **test set** (1,231 molecules, no scaffold
overlap with training data):

| Model | Test R² | Test RMSE | Test MAE |
|---|---|---|---|
| Mean-prediction baseline (sanity check) | -0.03 | 1.37 | 1.15 |
| Random Forest (Morgan FP r=2/2048 bits) | 0.72 | 0.72 | 0.48 |
| LightGBM | 0.72 | 0.71 | 0.49 |
| XGBoost | 0.73 | 0.70 | 0.49 |
| GIN (graph neural network, CPU) | 0.71 | 0.73 | 0.53 |

The mean baseline's near-zero R² confirms the scaffold split is genuinely
hard, not trivially predictable — the trained models are learning real
structure-activity signal rather than fitting noise.

### Repeated scaffold splits + light hyperparameter tuning (`src/cross_validate.py`)

A single 80/10/10 split is one draw from a distribution, not a stable
estimate. Hyperparameters were tuned once (random search, locked before
looking at any other split) on the seed=42 split, then evaluated across
**5 independently reseeded scaffold splits** to get an honest mean ± std
instead of one point estimate:

| Model | Test R² | Test RMSE | Test MAE |
|---|---|---|---|
| **Random Forest** (tuned) | **0.741 ± 0.010** | **0.675 ± 0.014** | **0.466 ± 0.009** |
| LightGBM (tuned) | 0.731 ± 0.012 | 0.688 ± 0.014 | 0.483 ± 0.010 |
| XGBoost (tuned) | 0.729 ± 0.011 | 0.691 ± 0.013 | 0.493 ± 0.010 |

With proper tuning and repeated splits, **Random Forest is at least as good
as the gradient-boosted models, not worse** — the opposite ranking from the
single untuned split above. That reversal is itself the point: a single
split's ranking of close models is not reliable, which is exactly why this
section exists. The tight std (≈0.01 R²) across 5 very different random
scaffold partitions says the ~0.73-0.74 R² range is a genuine property of
this model/data combination, not an artifact of one lucky or unlucky split.

Fingerprint models modestly outperform the GNN here, consistent with the
cheminformatics literature for datasets of this size: GNNs typically need
tens of thousands of molecules, or multi-task pretraining across
JAK1/2/3/TYK2 (what MTATFP/Attentive FP uses JAK1+JAK2+JAK3+TYK2 data for),
before reliably beating fingerprint baselines. No multi-task setup was
attempted here — this is a JAK1-only model by design (see Limitations).

### Applicability domain / per-prediction confidence (`src/applicability_domain.py`)

Two standard, cheap QSAR signals were computed per test molecule and checked
— not assumed — against actual test-set error:

| Signal | Pearson r vs \|error\| | Spearman ρ vs \|error\| |
|---|---|---|
| Random Forest tree-ensemble disagreement (std across trees) | 0.483 (p≈9×10⁻⁷³) | 0.486 |
| Tanimoto nearest-neighbor distance to training set | 0.326 (p≈7×10⁻³²) | 0.277 |

Both are significantly, meaningfully correlated with actual error — flagging
the worst quartile of nearest-neighbor distance as "outside the applicability
domain" nearly doubles mean absolute error (**0.393 in-domain vs 0.701
outside**, n=1,231). In practice: a prediction with high RF tree disagreement
or with no close structural neighbor in the training set should be trusted
much less than the headline R² suggests. Per-molecule values are in
`data/processed/applicability_domain_test.csv`.

### Reproducing

```bash
pip install -r requirements.txt
python src/clean_data.py           # data/raw/*.csv -> data/processed/*.csv
python src/train_baseline.py       # -> results/baseline_metrics.json
python src/train_gnn.py            # -> results/gnn_metrics.json (CPU, ~3-5 min)
python src/cross_validate.py       # -> results/cross_validated_metrics.json (CPU, ~5-10 min)
python src/applicability_domain.py # -> results/applicability_domain_metrics.json
```

`src/clean_data.py` consumes the already-fetched `data/raw/*.csv` files
committed to this repo, including `data/raw/chembl_recovered_inchi.csv` (the
InChI-based structure recovery described above); re-fetching from the live
APIs is not scripted as a single command because of the networking
workaround described above (`src/parse_chembl.py` / `src/parse_chembl_inchi.py`
parse the raw ChEMBL API-response text files the fetch step produces; the
BindingDB full fetch was a plain, direct Python script run in a different
network environment, not committed here since it's a one-off that only
needs network access, not this repo).

## Known limitations

- **No multi-task/selectivity model** (JAK1 only, per the task's scope).
  JAK1 is highly homologous to JAK2/JAK3/TYK2, so this model says nothing
  about *selectivity* — a compound predicted as a potent JAK1 inhibitor here
  could easily also hit JAK2/3/TYK2, which matters a lot for safety (it's
  exactly why selective JAK1 inhibitors like upadacitinib were developed). A
  real selectivity model would need to fetch and train on the sibling
  kinases' data too — a substantially bigger follow-up, intentionally not
  started here pending a scope decision.
- **Assay heterogeneity**: data mixes IC50 (largest share), Ki, EC50, and Kd
  across many different assay protocols and labs. The two-stage
  assay-then-molecule aggregation (above) reduces but doesn't eliminate this;
  95 molecules still disagree by >1 log unit across independent assays.
- **38 ChEMBL molecules remain unrecoverable** (no `standard_inchi` at all in
  ChEMBL, not the bracket-dropping bug) — a negligible, documented gap, not
  swept under the rug.
- **The applicability-domain flag is a heuristic, not a calibrated
  confidence interval** — it's a validated *relative* risk signal (flagged
  molecules really do have ~1.8x the error), not a probabilistic guarantee
  for any single compound.
- This is a **baseline model with honestly cross-validated error bars**, not
  a validated or deployed screening tool. It has not been checked against
  any truly prospective (post-cutoff) compound set, which would be the real
  test of generalization.

## Repository layout

```
data/raw/            Fetched API data (ChEMBL activities, full + partial BindingDB pulls, recovered InChI)
data/processed/      Cleaned, deduplicated, scaffold-split modeling dataset + AD table
src/                  Fetch-parsing, cleaning, training, CV, and AD scripts
results/              Model evaluation metrics (JSON)
```
