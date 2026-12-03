# Distribution scope

This public code release contains author-maintained Python implementations, tests, programmed molecular graph rules and documentation. Publication does not assign a license or assert ownership of third-party sources. The authors must retain responsibility for their code's authorship; no third-party papers or images are included.

To avoid relying on unconfirmed redistribution terms, all 28 historical reference/fixture/taxonomy/derived-data files are withheld from Git. Their paths and hashes are recorded in `provenance/local_inputs_sha256.json`. The author's preparation folder retains these files under ignored `private_inputs/data/`. No scientific data were deleted or altered. Tests requiring these files skip explicitly when they are absent.

NPASS source: https://bidd.group/NPASS/index.php . Downloadability is not treated as redistribution permission. Matching raw TXT files must be obtained separately under applicable terms. The merged historical taxonomy is also not redistributed: general NCBI government-data policies and a GBIF Backbone CC BY 4.0 license do not establish the source/license of every record in that merged snapshot.

`src.local_inputs` connects an already obtained historical input set locally and verifies hashes. It neither obtains permission nor provides a public download. Access to the exact complete input set remains unresolved for independent reviewers. The full scientific workflow is conditional on that access; this is not claimed to be a complete public data reproduction.

Do not commit `private_inputs/`, connected data directories or the raw NPASS files. Do not add a license without determining the applicable rights.
