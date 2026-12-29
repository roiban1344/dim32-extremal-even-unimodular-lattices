# Record B: computation record

What the Zenodo record B ("computation record"), DOI 10.5281/zenodo.25716515 (version 1), contains.
Record A holds the list of lattices and the verification kit (DOI 10.5281/zenodo.25716020); the paper cites both.

| File | Content |
|---|---|
| `computation-record.md` | Specification of the computation, scale, checks and limits, and a summary of the use of AI |
| `../code/` | Snapshot of the research code (no history), with `MANIFEST.sha256` and the Gram matrices from which the class tables are rebuilt (`code/tables/`); in the record as `computation-record-code.zip` |

What the record leaves out on purpose: the chronology of the project, the conversations with AI tools, costs and the
operation of the cloud accounts. They are not needed to rerun or check the computation.

## Zenodo metadata (record B)

| Field | Value |
|---|---|
| Title | Computation record: the classification of the extremal even unimodular lattices of dimension 32 |
| DOI | 10.5281/zenodo.25716515 (version 1) |
| Resource type | Publication / Report |
| Creator | the author, with ORCID |
| Related identifiers | `references` 10.5281/zenodo.25716020 (record A, the data and the verification kit), resource type Dataset; `isSupplementTo` https://github.com/roiban1344/dim32-extremal-even-unimodular-lattices (the public repository: paper source, data format and verification kit), resource type Software |
| Files | `computation-record.md`, and `computation-record-code.zip` (`code/` with `MANIFEST.sha256`) |

Record A carries the converse link, `isReferencedBy` 10.5281/zenodo.25716515.

