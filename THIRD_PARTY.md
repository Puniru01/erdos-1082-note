# Sources and contributions

[Overview](README.md) · [Validation record](VALIDATION.md) · [Large-order review guide](working-paper/large-orders/REVIEW.md)

Puniru is the author named on the six manuscripts. AI tools were used for exploration, proofs, programming, writing and internal cross-checks. The papers contain their own bibliographies. This page explains the dependencies most relevant to the claims and to reproduction.

## The problem and the linear estimates

The [problem page](https://www.erdosproblems.com/1082) distinguishes counting all distances from counting distances at a single point. This release concerns the first question. It allows arbitrarily many concyclic points.

The [explicit bounds](papers/03_lower/ExplicitBounds.pdf) use the rounding argument of [Péter Ágoston and Krishnendu Bhowmick](https://arxiv.org/abs/2611.25148) and discuss the diameter column and centroid estimates in [Bhowmick, HAL version 1](https://hal.science/hal-05864246v1), Lemmas 2.3 and 2.4. The note develops the layer projections, the deletion estimate for long columns and the two rational certificates. The second pair of arithmetic checks uses different algorithms for the same inequalities.

## Finite sets and external data

[Amit and Claude, Planar distance sets](https://github.com/alonamit1729/planar-distance-sets/tree/8c970143bd3ad3daa185e199a86cc5b365028025) supply the [seven-point identifiers](https://github.com/alonamit1729/planar-distance-sets/blob/8c970143bd3ad3daa185e199a86cc5b365028025/seven-distances/certificates/L7.json). The file is obtained directly from the authors' repository by [prepare.py](reproduction/prepare.py) or imported locally. It is excluded from this distribution. Its revision, path, size and SHA-256 are fixed in the [instructions](REPRODUCE.md).

The computation in [Finite](papers/02_finite/Finite.pdf) generates a cover from smaller sets and tests candidates outside the table. The two compressed algebraic tables included here serve as reference outputs of the calculations described in that paper. The proof depends on the companion [diameter note](papers/06_diameters/Diameter.pdf), whose bibliography identifies the geometric antecedents and the versions used.

## Rotation orbits

The arbitrary-phase count and a preliminary $20\sqrt n$ condition for a regular polygon arose during this project's AI-assisted exploration. The preliminary estimates also used a choice of pins giving $32c^{-3/8}n^{7/8}$. These figures record the development of the method. The [orbit paper](papers/05_orbits/Orbits.pdf) gives the arguments with the improved constants, using directed angular differences and weights for the target sets. Its proofs include the needed group counts and the argument for rotations of infinite order. The difference-set classification and the term $37$ overlap with the large-order manuscript. They are counted once here.

[Yi Yu's rich-circle note](https://zenodo.org/records/24730456), dated 1 December 2026, is the source of the translated-curve approach in the treatment of unrestricted angles. See the [circle section](papers/05_orbits/orbitcircle.tex) and the [large-order reduction](working-paper/large-orders/circle.tex). The separate [all-orders circle note](papers/04_circles/AnyRichCircle.pdf) treats a circle containing strictly more points than the number of distances, under the no-three-collinear hypothesis. It uses finite arithmetic tests.

## Large orders and Wang's method

The main methodological source for [Few distances without collinear triples](working-paper/large-orders/Asymptotic.pdf) is Yifei Wang, [On the eventual nonexistence of planar crescent configurations, version 1](https://hexagonmath.org/2612.02041v1), 14 December 2026. Its record identifies primarily AI-generated text and lists [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). That notice describes Wang's preprint. The preprint is available from the cited source and is not included here.

Wang studies a different multiplicity problem with stronger position assumptions. The present argument allows concyclic quadruples and repeated multiplicities. It selects a large subset with controlled rows and a sparse family of isosceles triangles, then rederives the estimates needed for that setting. The proof does not assume Wang's conclusion or the truth of the intermediate claims in that preprint. Throughout the working paper, W followed by section numbers refers to Wang's version 1.

| Our sections | Relevant part of Wang v1 | Point to check under the present hypotheses |
|---|---|---|
| 2–4 | §§2–3 | The retained core, algebraic realization, row estimates and counts of matches on two restricted populations |
| 5–8 | §§4–11 | Marginal gaps, limits of matches, exclusion of separated clusters and parametrizations of the arrays |
| 9 | §§12–13 | Selected rotations, global heights and the determinant estimate |
| 10–13 | §§14–19 | Finite alphabets, marked triangles, fixed positive mass and precision at several places |
| 14–15 | §§20–24 | The local product estimate, the two-pin calculation and the information argument allowing exceptional pins |
| 16 | §§25–26 | Uniform treatment of places, moving thresholds and the final contradiction |

Section 1 uses Yu's circle method and an additional analysis of the remaining radii. See the [review guide](working-paper/large-orders/REVIEW.md) for the distinction between the half bound and the stronger structure theorem.

These source notices do not grant a repository-wide reuse license. External materials retain their own terms. No endorsement by the cited authors is implied.
