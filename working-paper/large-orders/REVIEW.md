# Reviewing the proposed large-order proof

[Paper](Asymptotic.pdf) · [TeX](Asymptotic.tex) · [Sources and section map](../../THIRD_PARTY.md) · [Project overview](../../README.md)

**Working paper for independent review.** Let $P$ consist of $N$ distinct points in the real plane with no three collinear. The count $D(P)$ uses all unordered pairs. The manuscript proposes a sufficiently-large-order result. It gives no numerical starting order. The finite computations and the two explicit linear estimates are separate results.

## A short route to the main question

1. Read **Theorem 1.3** on page 2. For fixed $K>0$ and $0<\rho_0<1$, suppose every circle contains at most $K N^{7/8}$ points. The claim is that $D(P)>\rho_0 N$ for all sufficiently large $N$. The main proof occupies §§2–16.
2. For the half bound use **Lemma 1.4** and **Corollary 1.5** in [the circle reduction](circle.tex). Fix $\rho_0=1/2$ and choose $K$ first. If $D(P)\le N/2$, Theorem 1.3 forces a circle above this threshold. Check how the distance lists exclude a second positive radius and how the difference set determines the equality cases.
3. The direct deduction on page 5 can be checked without Lemma 1.6. **Theorem 1.1 and Corollary 1.2** require the additional structure argument in that lemma. Check the periodicity assertion, the use of complete lists of differences and the torsion count separately. A defect confined to this stronger step need not affect the direct deduction.

## Where a fresh proof check is most useful

| Sections | Source files | Questions |
|---|---|---|
| 2–4 | [Core](core.tex), [realizations](setup.tex), [motions](structure/part2.tex) | Can a heavily repeated distance at a pin evade the row estimates? Are pair multiplicities controlled after selecting the triangles? Are all concyclicities preserved under specialization? |
| 5–8 | [Limits and compactness](structure/part2.tex) | Which marginals factor in the conditional experiment? Can one endpoint reach the stopping cut while the other remains internal? Check the order of truncation and passage to the limit. |
| 9–13 | [Heights](heights.tex), [fixed-mass estimates](audit/part14.tex) | Check the common denominators and the product formula, the division of products between the two pins, and the choices shared by all matches of a given position. |
| 14–16 | [Local estimates](local.tex), [observations](entropy.tex), [summation](closing.tex) | Are the same tested site and extra anchors used where required? Check the equality case for entropy, the control of small mass and the order of the sum over places and the limiting operations. |

The manuscript follows [Wang's version 1](https://hexagonmath.org/2612.02041v1) for the comparison of heights with local concentration. It supplies the arguments in the setting of #1082(i). In particular, the crescent hypotheses about multiplicities and concyclic quadruples cannot be used here. The [source map](../../THIRD_PARTY.md) also records [Yu's role](https://zenodo.org/records/24730456) in the circle reduction.

Independent comments are especially useful when they identify a precise lemma or displayed relation, the quantifier or implication in question, and which of the two routes it affects. The manuscript has received internal, AI-assisted checks. It has not undergone external peer review or formal verification.
