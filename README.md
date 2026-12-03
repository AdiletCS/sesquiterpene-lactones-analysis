# Sesquiterpene lactone analysis — NPASS 3.0

Scientific Python code supporting a study prepared for the **Eurasian Journal of Chemistry**. The program selects and classifies sesquiterpene lactones, calculates skeletal specialization (S) and oxidation (O), and describes their distribution in plants. It uses RDKit graph processing; it does not train an AI model.

The method follows Emerenciano, Kaplan and Gottlieb, *Evolution of Sesquiterpene Lactones in Angiosperms* (1985), Biochemical Systematics and Ecology 13, 145–166. **S** measures bond changes relative to precursor P: `S = (b + f) / N`. **O** measures oxidation with the original fragment-loss correction: `O = (o + 3*c - h) / N`. See [METHODS.md](METHODS.md) for definitions, classification and weighting rules. Scientific algorithms and numerical results have not been changed for publication.

## What is public and what requires separate inputs?

This is a **code release with conditional data reproduction**, not a self-contained public reproduction of the complete study.

| Available immediately | Requires separately obtained historical inputs |
| --- | --- |
| Scientific source code and programmed skeleton definitions | Curated reference JSON and structural regression fixtures |
| Synthetic statistics tests and input-connection tests | Compound-level results, 37 exclusions, source associations and article tables |
| Raw NPASS filenames and SHA256 hashes | Frozen taxonomy, matching NPASS TXT files and the fixed 410-ID subset |

Selected NPASS records, merged taxonomy, curated reference files and derived CSVs are withheld from Git pending clarification of redistribution permissions. None have been deleted from the author's local preparation folder. The public repository contains their filenames and checksums, not their contents. **Downloading NPASS alone does not restore the historical taxonomy, fixtures or fixed 410-ID subset.**

## Files

- [src/](src/): scientific code; [indices.py](src/indices.py) calculates S/O, [structure_screen.py](src/structure_screen.py) classifies structures, [skeleton_templates.py](src/skeleton_templates.py) defines skeleton graphs, and [automatic_mapping.py](src/automatic_mapping.py) contains atom correspondence and withholding rules.
- [final_statistics.py](src/final_statistics.py), [final_taxonomy.py](src/final_taxonomy.py) and [statistics_checks.py](src/statistics_checks.py): statistics, EAS/EAO and taxonomy processing.
- [tests/](tests/): synthetic checks and conditional historical regression tests.
- [data/npass_snapshot.json](data/npass_snapshot.json): required raw NPASS hashes and historical control counts.
- [provenance/local_inputs_sha256.json](provenance/local_inputs_sha256.json): all 28 separately required files and hashes.
- [provenance/files_sha256.json](provenance/files_sha256.json): public-file integrity manifest.
- [provenance/source_manifest.json](provenance/source_manifest.json): original module/function provenance; some entries describe inputs withheld from this code release.
- [DATA_AND_RIGHTS.md](DATA_AND_RIGHTS.md): distribution scope and restrictions.

`private_inputs/`, locally connected `data/reference`, `data/fixtures`, `data/snapshots`, `data/derived`, raw inputs and outputs are Git-ignored. Never use `git add -f` to upload them.

## Install on Windows

Install **64-bit Python 3.11** from https://www.python.org/downloads/ and enable the Python launcher. Open PowerShell in the repository root:

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

Using the environment's Python directly avoids PowerShell activation-policy changes. Requirements pin RDKit 2022.09.5 and the study's library versions. Previous Windows checks used CPython 3.11.5. Fresh online installation could not be confirmed in the preparation environment because package/network access failed. No Linux/macOS execution is claimed.

Final packaging check on Windows with the existing pinned dependencies: 9 public tests passed; 5 module/data checks were explicitly skipped. The connector validated all 28 retained inputs. Neither full NPASS processing nor article-statistics recalculation was rerun.

Without private inputs, historical chemistry test modules and two saved-data checks are explicitly **skipped**, not passed. Synthetic statistics and local-input tests remain runnable. This does not validate the study's compound results.

## Connect historical study inputs locally

Obtain a permission-compatible copy of the historical input set from the authors. A public download for this exact complete set is **not established**. Preserve the relative paths listed in `provenance/local_inputs_sha256.json`: the supplied folder must contain `data/reference/`, `data/fixtures/`, `data/snapshots/` and `data/derived/`.

On the author's computer the retained copy is `private_inputs` inside this preparation folder:

```powershell
.\.venv\Scripts\python.exe -m src.local_inputs --source .\private_inputs
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

For an independently supplied local set, replace `.\private_inputs` with its folder path. The connector checks every SHA256 before copying, refuses differing existing destinations, and does not download data. Connected copies remain ignored by Git. No missing historical input is silently reconstructed from current API responses.

## Repeat statistics from historical intermediate data

After connecting the complete historical input set:

```powershell
.\.venv\Scripts\python.exe -m src.release verify --output outputs/derived_check
```

This recalculates means, ranges, Pearson correlations, skeleton distributions, genus/tribe/family EAS and EAO, both weighting methods, Table 2 and Table 3 from compound and species rows. It compares them with the historical expected tables; it does **not** recalculate chemical indices from raw SMILES.

Expected historical controls: 3169 classified NPASS IDs, 3132 with S/O, 37 withheld, 2811 primary IDs, 9578 unique compound–species pairs, 410 fixed Table 1 IDs, and 62 qualifying Asteraceae genera in corrected Table 2. These figures describe the historical study; they are not newly verified by a public code-only checkout. IDs are not necessarily unique molecular structures.

Outputs include `verification.json`, `sample_statistics.csv`, `skeleton_distributions.csv`, `correlation_by_skeleton.csv`, `table2_corrected.csv`, `table3_checked.csv`, and `weighting_genus.csv`, `weighting_tribe.csv`, `weighting_family.csv`. Use a new output directory for every run; existing runs are preserved.

## Obtain NPASS 3.0 and repeat S/O from raw structures

Visit the [official NPASS project](https://bidd.group/NPASS/index.php) and use its download facility or ask the maintainers for these exact historical files:

1. `NPASS3.0_naturalproducts_structure.txt`
2. `NPASS3.0_naturalproducts_species_pair.txt`
3. `NPASS3.0_species_info.txt`

No working direct link to the matching historical snapshot has been established. Store the files outside Git, for example `C:/datasets/NPASS3`. Check their hashes against [data/npass_snapshot.json](data/npass_snapshot.json). A file merely labelled 3.0 may differ; the runner rejects different or missing files. Do not substitute a newer version.

With **both** the matching three TXT files and connected historical study inputs:

```powershell
.\.venv\Scripts\python.exe -m src.release reproduce --npass C:/datasets/NPASS3 --output outputs/raw_run
```

This reruns selection, classification, mapping/S/O and statistics using the frozen taxonomy and compares the results. Network name matching is disabled. Full compound results are at `outputs/raw_run/workspace/results/automatic_mapping/compound_results.csv`; the log is `outputs/raw_run/run.log`. This full run was not repeated during final packaging.

## Find results, exclusions and ambiguity

After connecting local inputs:

- `data/derived/all_compound_indices_3169.csv`: per-ID classification, mapping status and S/O.
- `data/derived/excluded_37_with_reasons.csv`: 29 unsupported homologies, 5 ambiguous mappings, 3 insufficient stereochemistry cases.
- `data/fixtures/sample_audit.json`: selected detailed mapping diagnostics; not a complete list of all rejected candidates.
- `data/derived/table1_checked.csv`: fixed 410-ID named subset; `table2_corrected.csv` and `table3_checked.csv`: historical expected tables.
- `data/derived/compound_species_9578.csv`: source rows for statistical recalculation.

The code distinguishes uncertain classification from ambiguous atom correspondence. Historical preclassification candidate ambiguities are not distributed as a complete saved list; they require the raw selection run.

## Linux/macOS (commands provided, not execution-tested)

Python 3.11 and a compatible RDKit wheel are required:

```bash
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m unittest discover -s tests -v
# Requires separately obtained input set:
.venv/bin/python -m src.local_inputs --source /path/to/historical-input-set
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python -m src.release verify --output outputs/derived_check
# Also requires matching raw NPASS files:
.venv/bin/python -m src.release reproduce --npass /path/to/NPASS3 --output outputs/raw_run
```

## Interpretation and limitations

EAS/EAO are group means of S/O. Pair weighting gives a compound more influence when it occurs in more accepted species. Equal-species weighting first averages within each species and then gives species equal weight. These are descriptive summaries, not proof of evolutionary causation or independent observations.

Carbon homology is conditional on curated mappings, not experimental tracing. A weak correlation does not prove independence; predictive benefit for AI has not been tested. Some groups are small. Frozen taxonomy contains historical inconsistencies, including Viburnum family assignments. The original rule includes two furanoid relatives. The automatic naming rule yielding the fixed 410-ID subset was not recovered. New API queries cannot guarantee the same taxa or sample.

Without permission-compatible historical inputs, reviewers can inspect algorithms and run synthetic tests, but **cannot independently recalculate the article's complete chemical and statistical results from this public repository alone**. No license is assigned automatically, and this repository does not grant rights to third-party materials.
