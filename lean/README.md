# Lean formalization

Lean 4 (v4.38.0-rc2, `lean-toolchain`) with Mathlib at a fixed commit (`lakefile.toml`, `lake-manifest.json`). It
formalizes parts of the paper that do not depend on computation; the appendix "Statements formalized in Lean" of the paper
lists them. The computed values (the Gram matrices, the orders |Aut L|, King's mass) enter as hypotheses. The comments in the
sources are in Japanese.

| File | Content |
|---|---|
| `Extremal32/Defs.lean` | The definitions: Gram matrices, extremality, isometry, Aut L, frames, the mass |
| `Extremal32/*.lean` | The statements and their proofs |
| `Extremal32/Checker.lean`, `CheckerMain.lean` | A checker for extremality of a Gram matrix, proved correct, and its program |
| `CheckAxioms.lean` | Prints the axioms that the statements use |
| `sample-check/` | The run of the checker on 1,000 random rows of the list |

```sh
lake exe cache get              # the compiled Mathlib
lake build                      # checks all proofs
lake env lean CheckAxioms.lean  # only propext, Classical.choice, Quot.sound
```
