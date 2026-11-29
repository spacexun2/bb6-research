# 002 · How Three Gates Were Saved in a 6 × 6 Table

Xiang Qiu · [Version 1.0.0](https://github.com/spacexun2/bb6-research/releases/tag/002-v1.0.0)

The 6 × 6 Boolean table in pequalnp unit `L-meta-66650` can be implemented by a 15-gate AND/OR circuit with fan-in at most two. Grouping identical rows gives an 18-gate baseline. Two shared partial disjunctions replace three repeated gates in its column selectors.

The Lean certificate was accepted upstream and merged into pequalnp's `main` in commit `ae65fb3`. [Merged PR #68210](https://github.com/open-goat/pequalnp-proofs/pull/68210#event-37611097361) · [Lean source in the upstream repository](https://github.com/open-goat/pequalnp-proofs/blob/ae65fb3a5e7d09f795bc5c215ccad61829db2460/lean/PEqualNP/Outside/L_meta_66650.lean)

- [Research note (PDF)](note.pdf) · [LaTeX source](note.tex) · [Circuit diagrams (TikZ)](circuits.tex)
- [Lean certificate](L_meta_66650.lean) · [Independent Python verifier](verify.py) · [Technical review record](publication-review.md)

The Lean theorem certifies that the 15-gate witness meets the posted bound of 17 and matches every one-hot row–column pair, with legal gate types and wire references. The written proof gives an exact minimum of 15 for the fixed grouped-row architecture. For general fan-in-at-most-two monotone circuits on the same input promise, this note gives the bounds 11 and 15.

## Reproduce

From this directory, run `python verify.py` with Python 3.10 or later and assertions enabled. It checks the two circuits against the table on 36 one-hot inputs, and against the Boolean edge function on all 4,096 inputs. The script also checks the input witnesses used in the general lower bound.

To rebuild the PDF with a LaTeX installation that includes PGF/TikZ, run `pdflatex -halt-on-error note.tex` twice.

To check the submitted Lean theorem with Lean 4.36.0 and the pinned project dependencies, run the following from a shell with Git and elan.

```sh
git clone https://github.com/spacexun2/pequalnp-proofs.git
cd pequalnp-proofs
git checkout 2a52a999434980c0dbe83d5ffb562d9c0bace2df
cd lean
lake exe cache get
lake build PEqualNP.Outside.L_meta_66650
```

The Lean file here is byte-identical to the file in that commit and carries the upstream [Apache 2.0 license](LICENSE-lean.txt). The theorem's axiom audit returns `propext` and `Quot.sound`. [Original task](https://pequalnp.com/desk/row?gap=L-meta-66650)
