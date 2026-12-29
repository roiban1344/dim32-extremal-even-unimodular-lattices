# Record B: computation record

Contents planned for the Zenodo record B ("computation record"), DOI 10.5281/zenodo.25716515 (version 1).
Record A holds the list of lattices and the verification kit (DOI 10.5281/zenodo.25716020); the paper cites both.

| File | Content | State |
|---|---|---|
| `computation-record.md` | Specification of the computation, scale, checks and limits, and a summary of the use of AI | final |
| `../code/` | Snapshot of the research code (no history), with `MANIFEST.sha256` and the Gram matrices from which the class tables are rebuilt (`code/tables/`) | in this repository; goes into the record as `code/` |

What the record leaves out on purpose: the chronology of the project, the conversations with AI tools, costs and the
operation of the cloud accounts. They are not needed to rerun or check the computation.

Before upload, run the disclosure scan on this directory and on `code/`.

## Zenodo metadata (record B)

| Field | Value |
|---|---|
| Title | Computation record: the classification of the extremal even unimodular lattices of dimension 32 |
| DOI | 10.5281/zenodo.25716515 (version 1) |
| Resource type | Publication / Report |
| Creator | the author, with ORCID |
| Related identifiers | `references` 10.5281/zenodo.25716020 (record A, the data and the verification kit), resource type Dataset; `isSupplementTo` https://github.com/roiban1344/dim32-extremal-even-unimodular-lattices (URL, the public repository: paper source, data format and verification kit), resource type Software; `isSupplementTo` the paper (add its identifier once it has one; Hexagon gives no DOI yet), resource type Publication |
| Files | `computation-record.md`, and `code/` as one archive with `MANIFEST.sha256` |

Record A should carry the converse link: `isReferencedBy` 10.5281/zenodo.25716515.

