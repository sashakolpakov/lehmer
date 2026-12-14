# Supplement to the consolidated weighted subset sums manuscript

These results refer to Version 2 of *Weighted subset sums of powers in a prime cyclic group*, particularly its finite counts (P4) and (W7). The outstanding question in Section 18 is whether $`b_*>0`$.

## The weighted count in Section 17

Fix $s>0$ in the manuscript's range $s\le1$. Suppose its limiting count $K(s)$ of distinct source polynomials with weighted density less than $s$ is finite and equals $K$. Let $t_i$ be the $`i`$th smallest integer $k\varphi(j)$, counted with multiplicity, over positive $k$ and squarefree $j$, including $j=1$. In (W9) one can strengthen the conclusion to

```math
 b_*\ge\max\left\{
    \frac{s}{2^{\lceil K/2\rceil}},\quad
    \frac{s\log_2(3/2)}{8t_{K+1}}
 \right\}.
```

The denominator $t_{K+1}$ grows as $K/\ln K$. For example, $K=100$ gives 22 in place of 101. The gain comes from counting powers and roots of unity together. After multiplying conjugates whose ratios are roots of unity, one obtains a unit $\beta$ with the original measure. Each $\zeta_j\beta^k$ at squarefree order $j$ is then a distinct admissible source for the weighted polynomial count, with logarithmic measure at most $k\varphi(j)\ln M(\beta)$. There are $T\ln T+O(T)$ qualifying pairs up to cost $T$. The proof also turns a large observed probability at one prime into an explicit lower bound on all sufficiently late weighted counts. [Weighted-count proof and finite row cutoff](how-powers-and-squarefree-twists-amplify-the-count-of-weighted-failures.md)

## The integer rows in Section 16

The Part III count satisfies $N_{m+1}(s)\ge N_m(s)$ for every $m\ge4096$, simultaneously in $s$. The injection takes $F(T)$ to $F(T^{m+1})$. Voutier's degree bound rules out the large-prime power obstruction to this substitution. The proof retains the strict threshold in (P4), including the $+1$ in that test. The explicit cutoff applies to the integer rows. Realization at the selected prime uses the separate sufficiently-large-row bound of the manuscript. [Proof of nesting](the-polynomial-count-at-factorial-degrees-is-nondecreasing-from-4096.md)

## What a single failure contributes in Sections 7–10

For a fixed failing source polynomial $f$, let $H$ be the number of substitutions $f(T^h)$ used for propagation, $1\le h\le H$, on the manuscript's linear schedule in the new width. The contribution of this family to the mean over primes is $c_fH+O_f(1)$ with $c_f$ rational. For a root primitive in the unit group of its field modulo torsion the mean is $H+o(1)$. Moreover, for each fixed $C>0$ the same family can give more than $CA$ failures at a positive lower proportion of primes at width $A$. This identifies exactly how much a single failing source can contribute to the ordinary mean. [Mean, factor counts and tail estimates](the-prime-mean-of-failures-propagated-from-one-polynomial.md)

## Two bounds to carry into the consolidation

The signed-digit proof in Section 4 gives the stated factor $1/8$. Two earlier results also improve the numerical summary. Every passing mask in Section 1 contains a dissociated subset of more than $0.1402765$ times its size. In the degree-ten family of Section 6 the periodic construction retains at least $\lceil19a/48\rceil$ sites; its limiting gap to the stated upper bound $0.400424$ is less than $0.004591$ of the original sites. [Dissociated subsets of a passing mask](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md) · [Periodic mask and its certificate](a-periodic-weighted-subset-of-the-degree-ten-power-list.md)

Proving $K(s)<\infty$ for one fixed $s>0$ would give a positive uniform fraction. Monotonicity and the sharper quantitative implication do not establish that finiteness.
