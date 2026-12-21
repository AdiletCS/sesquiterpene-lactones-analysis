# Sesquiterpene lactones - NPASS 3.0

Research materials for the **Eurasian Journal of Chemistry**. RDKit classifies plant sesquiterpene lactones and calculates **S**, skeletal specialization relative to precursor P, and **O**, oxidation of the homologous carbon core. No AI model is trained. The unchanged method follows Emerenciano, Kaplan and Gottlieb (1985): `S = (b + f) / N`, `O = (o + 3*c - h) / N`. Definitions and averaging rules: [METHODS.md](METHODS.md).

## Six tables for reviewers

| File | Contents |
| --- | --- |
| [compound_results_3169.csv](data/compound_results_3169.csv) | All classified IDs, original/core SMILES, exact S/O and mapping diagnostics; 3132 have released S/O |
| [excluded_37.csv](data/excluded_37.csv) | All 37 withheld structures, reasons and mapping/stereochemistry diagnostics |
| [table1_410_machine_readable.csv](data/table1_410_machine_readable.csv) | **Full machine-readable Table 1: 410 named records, recommended by the reviewer for removal from the article's main text** |
| [compound_species_9578.csv](data/compound_species_9578.csv) | Unique ID-species pairs underlying the 2811-ID primary sample |
| [table2_corrected.csv](data/table2_corrected.csv) | 62 Asteraceae genera with at least three species; EAS/EAO, ranges and ranks |
| [table3_checked.csv](data/table3_checked.csv) | Five selected Asteraceae tribes and both averaging methods |

Table 1 is unchanged from the version checked against the author's final manuscript: all 410 names, IDs, row numbers and article S/O match. Start with `article_row`, `np_id`, `compound_name_transcribed`, `S_article`, `O_article`; other columns retain exact fractions and diagnostics. Different structures with identical names remain separate. Empty S/O means withheld, not zero.

## Windows: install and reproduce

Install **64-bit Python 3.11**, then run in PowerShell at the repository root:

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m src.release prepare
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe -m src.release verify --output outputs/statistics
.\.venv\Scripts\python.exe -m src.release reproduce --npass data/npass --output outputs/full_run
```

`prepare` verifies SHA-256 and unpacks both supplied archives; different existing inputs are never overwritten. `verify` recalculates statistics from saved rows. `reproduce` reruns selection, classification, atom mapping, S/O and statistics from raw NPASS using frozen taxonomy.

Successful `verification.json` files must confirm **3169 classified IDs, 3132 calculated, 37 withheld, 2811 primary IDs, 9578 pairs, 1487 species and 62 Table 2 genera**. Exact fractions/statuses, observations and statistical tables are compared with controls. Use a new output directory on repeat runs.

Full-run results: `outputs/full_run/workspace/results/automatic_mapping/compound_results.csv`; log: `outputs/full_run/run.log`. Earlier classification ambiguities are regenerated in `outputs/full_run/workspace/results/npass_preparation/ambiguous_compounds.csv`; they differ from the 37 mapping exclusions.

## Inputs, hashes and sources

- [npass_source.zip](data/npass_source.zip): three original NPASS 3.0 TXT exports with unchanged filenames/bytes (46.92 MiB compressed).
- [historical_inputs.zip](data/historical_inputs.zip): 18 necessary reference/fixture/taxonomy inputs and expected statistical controls, restored to their original paths.
- [manifest.json](manifest.json): all file/member SHA-256, original TXT names/sizes, source provenance and validation evidence. Original download date: unknown.

The distribution has **31 files**; archives contain 21 additional extracted inputs. Original data are retained, not hidden dependencies on an author's private project.

NPASS: https://bidd.group/NPASS/index.php ; database paper: https://doi.org/10.1093/nar/gkaf1196 . **Permission to redistribute NPASS is not confirmed.** Downloadability and article open access are not treated as permission. Taxonomy: [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/), [GBIF Backbone Taxonomy](https://doi.org/10.15468/39omei). Source-specific qualifications remain in the manifest. No license is assigned automatically.

## Validation and interpretation

This simplified layout passed **51 tests without skips**, saved-row statistical checks and the **full raw NPASS workflow on a new clean copy**. All required counts, exact S/O fractions, withholding statuses and source pairs matched controls. Validation used the official process-local telemetry opt-out and a Python network guard; no calculation network attempts were observed. See `current_validation` in the manifest.

Fresh online package installation and Linux/macOS execution were not tested. On Linux/macOS use `python3.11` and `.venv/bin/python` for the same commands.

Taxonomy is historical; live rematching is not performed. Homology is template-conditional. The original scope includes two furanoid relatives. Pair-weighted means S=0.3350, O=-0.7620 refer to 9578 pairs, not unweighted IDs. Weak correlation does not prove independence. The fixed 410-ID subset is supplied explicitly; its original automatic naming-selection rule was not recovered.
