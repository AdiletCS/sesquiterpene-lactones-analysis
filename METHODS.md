# Calculation and sampling rules

The following modules are byte-identical to the audited working project: `indices.py`, `automatic_mapping.py`, `skeleton_templates.py`, `structure_screen.py`, `prepare_npass.py`, `run_mapping_validation.py`, `calculate_npass_indices.py`, `final_statistics.py` and `final_taxonomy.py`. This release does not amend formulas, templates, chemical mappings or source observations.

## Selection

NPASS files are read as tab-delimited strings. Plant sources have `kingdom_name = Viridiplantae`; angiosperm membership uses NCBI ancestor 3398 in frozen family/genus lineages. Missing or invalid SMILES are not imputed. RDKit canonicalization retains available stereochemistry and removes supplied atom-map labels.

The broad structural screen accepts cyclic ester rings of 5–7 atoms with sufficiently large connected carbon components and certain C14/C15 cyclic-ether/furanoid relatives. A candidate is not a positive classification. Whole carbon-component graphs are compared with the curated templates, temporarily generalizing C–C bond orders while retaining oxygen/carbonyl anchors and required double-bond geometry. There are 26 registered codes, 24 enabled. The problematic drawings for 1.2.1 and 1.2.1.4 are not forced into active classes. Classification matches are capped at 512; mapping matches at 4096.

## Chemical indices

`S = (b + f) / N` and `O = (o + 3*c - h) / N` are unchanged. Bond changes are counted at carbon endpoints. Formation of a cyclic core carbon–heteroatom bond contributes according to the existing method. Isolated E/Z changes are compared using homologous carbon references, not oxidation-dependent CIP priority changes. The loss correction distinguishes actual loss of an absent moiety from mere ring opening. Core atoms, rather than arbitrarily hydrogenated extracted drawings, determine the indices.

The mapper discards target atom-map labels and enumerates chemically anchored mappings. It does not choose the smallest S, use a maximum common subgraph, or select values closest to expected results. S/O are released only when admissible mappings of one core give a single exact fraction pair and required homology/geometry is supported. Multiple equivalent mappings are retained. Unsupported/ambiguous cases remain withheld.

## Taxonomy and observations

The frozen species snapshot records the study's strict GBIF/NCBI resolution and source URLs. Accepted synonyms collapse to one species. Unresolved species, conflicting identities and unattributable co-cultures do not become species observations. An observation is a unique NPASS ID–accepted-species pair; repeated publications do not add analytical weight. Different NPASS IDs with the same canonical structure remain separate in the primary analysis. Structure hashes preserve their shared identity for unique-structure counts.

## Statistics

For a group, the primary mean is `sum(S_j*n_j)/sum(n_j)` (and similarly for O), with `n_j` the number of accepted species containing compound j. This is exactly the mean over unique ID–species rows. The alternative first averages compounds within each species, then gives each species mean equal weight. Neither method repairs missing botanical observations or unequal study intensity.

Corrected Table 2 includes Asteraceae genera with at least three accepted species, with no extra minimum-pair threshold. Its compound column counts unique NPASS IDs; pair counts and unique structures are separate. Ranks are descending, using equal minimum rank for ties. Table 3 uses the five named tribes Anthemideae, Heliantheae, Eupatorieae, Cardueae and Inuleae. Exact fractions underlie the means; decimals are for presentation. Release comparisons tolerate 1e-12 decimal differences while identifier sets, exact fractions and counts must agree.

Pearson coefficients are descriptive. With fewer than three observations or a constant S/O, correlation is not defined. Fewer than ten observations are flagged as small, without treating n>=10 as proof of adequacy. Species and repeated compound observations are not independent experiments, so ordinary inferential p-values are not supplied.

The functions in `statistics_checks.py` are copied verbatim from the verified reviewer audit; the standalone entry point reuses them. Original 1985 numerical comparisons, historical genus reconstructions as a scientific claim, rendering, spreadsheets and manuscripts are outside this release's reproduction claim.
