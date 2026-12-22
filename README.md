# Pairing Bounds and Charging Obstructions for Splay Trees

Qian Peng and Peiwei Wu · December 22, 2026 · v1.1.0

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py)

Which costs of splaying can be controlled by comparing adjacent labels? Which also require the geometry of the offline tree? The paper separates the initial cost from the cost of later comparisons and shows how one comparator path can contribute to many different blocks over time.

## Results and scope

Write `L = log log n` and `P = 2^sqrt(log L · log log L)`, with binary logarithms stabilized at small arguments. The comparator cost `C` counts requests plus rotations. A normal trace serves requests at the root and obeys fixed bounds on the logarithmic height coefficient, proper-rib length and rotation depth.

- **Theorem 1** gives a subpolynomial bound in the ordered label range per insertion or arbitrary reset. The recursion projects passes into buckets, controls reentries and chooses a cutoff to pay for late losses.
- **Theorems 2–3** give `Q ≤ Splay ≤ O(n) + P^O(1) (C + Q)`. The weighted sum `Q` uses one initial shrinking block per nonempty side, the prescribed cuts and the backward closure in Sections 3–4. It can depend on both initial trees. Fixed power savings in `L` transfer with an arbitrarily small loss in the exponent.
- **Theorem 4** gives `Splay = O(n + C G_D log³(2G_D))`, where `G_D` is a sufficiently large fixed constant plus `ceil(log(1 + min(D,M)))`. Here `D` measures depth drift from fixed references and `M` is the maximum comparator depth including nulls. Bounded drift gives `O(n + C)` at every word length.
- **Theorems 5–8** give a sorting obstruction for raw gaps, a first-loss bound using variation, disjoint interiors at a fixed time and a bound on one initial block under activation with no further paid entries.
- **Theorems 9–12** test local charges and repeated snapshots. One refinement of a periodic execution gives marked interior size and variation of order `m log n` with both tree costs linear in `m`. Splitting sources into singletons on the same execution eliminates all marks. The comparator permits one rotation per request at depth at most three. Its return construction allows long proper ribs.
- **Theorem 13** proves a sharp logarithmic gap between the two offline optima on the same word. Propositions 1–2 explain [Iacono’s padding argument](https://arxiv.org/pdf/2612.26453v1) and the effect of retaining hidden state across repeats. The example leaves open the existence of a different simulation.

Passing to the unrestricted optimum uses [Chmel et al., Theorem 2 and Appendix C](https://arxiv.org/pdf/2607.18498v1). No drift guarantee is assumed for this normalization. The paper leaves unrestricted `o(log log n)` competitiveness and dynamic optimality of ordinary splay open.

## Reproduction

Run from this directory with Python 3.8 or later and Tectonic.

```sh
python3 -I -B -W error verify.py
tectonic main.tex
```

The program uses the standard library, fixed seeds and assertions. It requires no network access or external data. Tectonic may download TeX resources on its first build. Both illustrations are drawn in TikZ.

| Check | Finite coverage |
| --- | --- |
| Pairing | 6 integer tail certificates with rounded cutoffs and 96 traces with resets and splits |
| Junction | Parent exchange, both child lists and signed shifts in the ten-key example |
| Drops and marking | 4,950 gap pairs at 37 rational phases and 36 sorting projections with dead targets, marked paid starts, adjacency and unit-change counts |
| Sorting and first losses | All 46,232 permutations of sizes 2 through 8, plus 21 variation tests |
| Geometry | All 1,990 ordered pairs of BST shapes on 1 through 5 keys, including nulls and consecutive subblocks |
| Activation and drift | 4,100 shallow-hit prefix bounds and 820 two-rotation histories |
| Local and periodic constructions | 8 reversible offset tests, 4 singleton sweeps, all four-key transitions and complete one- and four-period runs at h = 5, 8, 16, 32 |
| Padding and separation | Search visits, explicit pointer costs and 5 finite checks of the schedule-count estimate |

At h = r = 32, one period takes 8,766 requests. The certified triples contribute 4,350 units of depth variation and 1,943 interior vertices with multiplicity. Four periods give 17,400 and 7,772. The program replays both trees and tracks the selected chains by owner and side. It omits some conversions and does not enumerate every mark or refinement. The reported splay cost uses the conventional `1 + 2d` count. In the pointer implementation in Section 1, each zig-zig adds two traversals.

The repeat example gives 639 versus 108 search visits. For the specified return-and-rebuild implementation the full pointer costs are 12,392 versus 689. The general recurrence, continuous averaging, structural bounds and union bound over offline schedules are proved analytically.

## Changes in v1.1.0

- **Theorem 3** sharpens the splay-to-weighted-drop reduction to `Splay ≤ O(n) + P^O(1) (C + Q)`, separating the linear initialization cost while explicitly tracking shrinking initial lineages, dead-target terminations, marked paid starts, and potential initial-tree dependence of `Q`.
- **Theorem 4** refines the bounded-drift estimate via a truncated unit-change count to `O(n + C G_D log³(2G_D))`, where `G_D = g_0 + ceil(log(1 + min(D, M)))`, yielding linear total cost `O(n + C)` under bounded depth drift.
- **Sections 1, 3, and 4** fix the comparator constants, initial blocks, cuts, pass order, and thresholds defining `Q`, add a ten-key junction example following signed offsets through a rotation, clarify **Theorem 12** (including singleton-split mark erasure and long proper ribs in the return construction), and number **Theorems 1–13** sequentially.
- **Section 1.3** expands the related-work comparison with Chmel et al., Sandlund's signed reductions and join-time accounting, and Rozhoň's indexed layer compression, with pinned arXiv citations.
- **`verify.py`** adds the ten-key junction verification and checks marked paid starts, dead targets, and unit changes across 36 sorting projections.

## Citation and license

See [CITATION.cff](CITATION.cff) for the preferred citation and [LICENSE](LICENSE) for the MIT license. Qian Peng is the corresponding author.
