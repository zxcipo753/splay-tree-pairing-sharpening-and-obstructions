# Pairing Bounds and Charging Obstructions for Splay Trees

Qian Peng and Peiwei Wu · December 22, 2026 · v1.0.0

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py)

The paper asks which costs in the analysis of splay trees come from comparing adjacent labels, and which require the geometry of the offline tree. A single comparator path can appear in many different blocks even when the interiors of all simultaneous blocks are disjoint.

## Results and scope

Write `L = log log n` and `P = 2^sqrt(log L · log log L)`, with binary logarithms. Let `C` count requests plus comparator rotations.

- **Theorem A** bounds adjacent pairings by a subpolynomial function of the label range per insertion or arbitrary label reset.
- **Theorems B and B+** bound the weighted significant large drops `Q` on the backward closure by the splay cost, and the splay cost by `P^O(1) (n + C + Q)` on normal traces. This preserves every fixed power saving up to an arbitrarily small loss in the exponent. Transferring an arbitrarily slow little-o saving remains open.
- **Theorem E** gives `P^O(1) (1 + log(1 + D)) (n + C)` for a normal comparator with depth drift at most `D`. At linear or greater length this implies an o(L) ratio, for example when `log(1 + D) ≤ L^(1 − δ)` for fixed positive δ. The paper makes no drift-preservation assumption about normalization.
- **Theorems D, 1 and 2** control first losses, prove snapshot disjointness and handle a single source at arbitrary initial height under activation with no later paid entries.
- **Theorems C1, C2, 3A, 3B and 4** distinguish a sorting lower bound in the raw subtractive game, positive increments of specific potentials, and repeated use of a path across live blocks. The periodic comparator meets the depth-three rotation limit. The reset need not preserve a constant proper-rib bound. Both BST costs are linear in the period length.
- **Theorem 5 and Propositions 1–2** separate the two offline optima on the same word and analyze padding. The repeat example concerns the simulation in [Iacono, Section 7](https://arxiv.org/pdf/2612.26453v1). The existence of a different transformation is left open. Splaying satisfies the state-invariance hypothesis of the direct padding argument.

The paper uses the normal-form theorem of [Chmel et al.](https://arxiv.org/abs/2607.18498) to compare with the unrestricted offline optimum. It leaves dynamic optimality and unrestricted o(L) competitiveness open.

## Reproduction

Run from this directory with Python 3.8 or later and Tectonic.

```sh
python3 verify.py
tectonic main.tex
```

The program uses the Python standard library, fixed seeds and assertions. Run it with assertions enabled. It requires no network access or external data. Tectonic may download TeX resources on its first build. Both illustrations are drawn in TikZ.

| Check | Finite coverage |
| --- | --- |
| Pairing | 6 integer tail certificates and 96 traces with resets and splits |
| Drops and live participants | 4,950 gap pairs at 37 rational phases and 36 backward projections |
| Sorting and first losses | All 46,232 permutations of sizes 2 through 8, plus 21 variation tests |
| Geometry | All 1,990 ordered pairs of BST shapes on 1 through 5 keys, including nulls and consecutive subblocks |
| Activation and drift | 4,100 shallow-hit prefix bounds and 820 two-rotation histories |
| Local and periodic constructions | 8 reversible offset tests, 4 singleton sweeps, all four-key transitions and complete one- and four-period runs at h = 5, 8, 16, 32 |
| Padding and separation | Search visits, explicit pointer costs and 5 finite checks of the schedule-count estimate |

At h = r = 32, one period takes 8,766 requests. The certified triples contribute 4,350 units of depth variation and 1,943 interior vertices with multiplicity. Four periods give 17,400 and 7,772. The verifier tracks the memberships needed for these certificates and replays the reset on both trees. It does not enumerate all possible refinements or all marks in the reset.

The repeat example gives 639 versus 108 search visits. For the specified return-and-rebuild implementation the full pointer costs are 12,392 versus 689. The asymptotic estimates, structural accounting and union bound over offline schedules are proved analytically. The program checks finite consequences.

## Citation and license

See [CITATION.cff](CITATION.cff) for the preferred citation and [LICENSE](LICENSE) for the MIT license. Qian Peng is the corresponding author.
