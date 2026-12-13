# How many shortest signed returns of fixed arity can carry a small factor

Fix \(K\ge6\) and put \(r=\lfloor K/2\rfloor\). Count normalized polynomials \(W(T)=\sum_{i=1}^k c_iT^{e_i}\), \(c_i=\pm1\), \(0=e_1<\cdots<e_k=L\), \(c_k=1\), \(k\le K\). Suppose \(W\) vanishes at a nontorsion algebraic unit \(\alpha\) with \(0<H=\ln M(\alpha)\le h\), and no proper nonempty subsum of this relation vanishes there. Every shortest signed return has this property. For \(0<h<h_0(K)\) and \(N\ge2\), the number of these **words**, at all relative spans \(L/\deg\alpha\), is at most
\[
 \begin{array}{ll}
 O_K\!\left(h^4(1+\ln(1/h))N^r\right) & (L\le N),\\
 O_K\!\left(h^4(1+\ln(1/h))N^{r-1}\right) & (L=N).
 \end{array}                                                           \tag{1}
\]
Repeated initial translations and different factors of the same word are counted once. In particular a proportion \(O_K(h^4(1+\ln(1/h)))\) of the \(N^r\) scale remains even within the finite-dimensional exponent families that can carry a reciprocal factor. This is an upper count. A single exceptional sequence could still have \(H\to0\).

## The dimension of the whole return

Take \(h_0\) below the logarithm of the plastic number, so Smyth's theorem makes the minimal polynomial of \(\alpha\) reciprocal. Apply the finite torus descent for the \(k\)-term signed form and its inversion. It produces finitely many integral parametrizations (depending only on \(K\)), a torus character lattice \(\Lambda\), and a Laurent form \(F\) divisible by a rational irreducible reciprocal Laurent polynomial \(G\) which vanishes at the marked point. The exponents of the actual word are the values of one integral linear functional on the support characters of \(F\), up to translation. They remain distinct. [Finite descent and its primary source](../../solved-conjectures/research/lehmer-mahler-measure/reciprocal-factors-in-finite-rank-torus-models-of-sparse-polynomials.md#specializing-at-a-reciprocal-point) · [Amoroso, Leroux and Sombra, Theorem 3.1](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

Let \(\Lambda_G\) be the saturated sublattice spanned by differences of support characters of \(G\). Translate \(G\) so that its characters lie in \(\Lambda_G\). Multiplication by \(G\) preserves each coset of \(\Lambda_G\); splitting its cofactor into cosets therefore splits \(F\) into Laurent multiples of \(G\) with disjoint supports. Each nonempty part would give a nonempty vanishing subsum at \(\alpha\). Thus the **entire support of \(F\)** lies in one coset. It spans that coset over \(\mathbb R\) because its Newton polytope is the sum of the Newton polytopes of its factors. After translating to the first term, its exponents are parametrized by \(s=\operatorname{rank}\Lambda_G\) integer coordinates. The centrally symmetric Newton polytope of \(G\) has at least \(2s\) vertices, and its sum with another polytope has at least as many vertices, by refinement of normal fans. Thus \(s\le r\). This uses the rank bound of the earlier torus theorem and indecomposability to control the remaining characters of the signed word. [Vertex bound](../../solved-conjectures/research/lehmer-mahler-measure/reciprocal-factors-in-finite-rank-torus-models-of-sparse-polynomials.md#counting-vertices-at-equality)

## Counting the two narrow ends

At either end put \(g_1\) for the distance from the extreme exponent to its neighbor and \(g_2\) for its distance to the third exponent from that end. The span–height bound \(LH/\deg\alpha\ge\eta_K>0\), the quadratic end-gap estimate and the Jensen estimate for the end triple give
\[
  1\le g_1\le C_K h^2 L,\qquad 2\le g_2\le C_K h^2(1+\ln(1/h))L.      \tag{2}
\]
Both bounds are simultaneous, and use \(H\le h\) with \(h_0\) sufficiently small. [Quadratic end spacing and the span–height estimate](a-mahler-gap-from-the-end-spacing-of-a-binary-return.md) · [The end-triple Jensen bound](../../solved-conjectures/research/lehmer-mahler-measure/a-jensen-bound-for-small-factors-and-separated-leading-terms.md)

Fix one of the finitely many parametrizations and one ordering of its characters. When \(s=r\), at most \(k-2r\le1\) support point can be a nonvertex. If both ordered end triples were affinely collinear, each middle point would lie on the segment between the other two points of its triple, by their distinct ordered values. Those two middle points differ since \(k\ge2r\ge6\). There would be at least two nonvertices. Consequently at one end \(g_1,g_2\) are independent integral linear functionals of the parameter. Complete them to a rational coordinate system using \(s-2\) differences of support characters. These other coordinates are integers of absolute value at most \(N\). By (2) the first two coordinates have at most \(C_K h^2N\) and \(C_K h^2(1+\ln(1/h))N\) possible positive integer values. This proves the first line of (1) for these charts.

For \(s<r\) use one end gap \(g_1\) and \(s-1\) further independent differences. Their count is \(O_K(h^2N^s)\), which fits the same bound because (2) for the third site implies \(h^2(1+\ln(1/h))N\gg_K1\) whenever a word occurs. For the fixed-span bound include the functional \(L\) in either coordinate system. If it belongs to the span of the chosen small gaps, their bounds in (2) would imply \(L\le C'_K h^2(1+\ln(1/h))L\). There are finitely many charts and orderings, so one choice of \(h_0(K)>0\) excludes every such case. Otherwise one of the unrestricted coordinates is replaced by \(L=N\), saving a factor \(N\). This proves (1).

## A discriminant obstruction at the first width

For a shortest return, let \(d=\deg\alpha\), \(R=L/d\), and \(\Delta=d\ln d-\ln|\operatorname{disc}P_\alpha|\) for its monic minimal polynomial. Irrespective of the relative span,
\[
       H\gg_K [1+\max(0,\Delta/d)]^{-1}\gg_K 1/\ln(2d).               \tag{3}
\]
Indeed the \(L\)-site prefix is injective, so the fair collision entropy there is exactly \(L\ln2\). The established entropy–discriminant upper bound gives
\[
 R(\ln2-H)\le \Delta/(2d)+\tfrac12\ln(1+R)+H+O(1).
\]
For \(H\le(\ln2)/2\) absorb the logarithm to obtain \(R\ll1+\max(0,\Delta/d)\). Now \(RH\ge\eta_K\) gives (3). Larger \(H\) satisfies (3) directly. In particular, if \(H\to0\) then \(R\to\infty\) and \(\Delta\ge(2\ln2-o(1))L\). A family with \(|\operatorname{disc}P_\alpha|^{1/d}\gg d\) cannot have first-return arity bounded and measure tending to one. The unconditional lower bound in (3) gives \(O_K(\exp[-c_K a/\ln(2+a)])\) for either first-repeat trace restricted only by arity \(K\): split at width \(a\), using \(d<L+1\) below the cutoff and the geometric word tail above it. [Fair entropy and the power-order discriminant, (4)](what-near-invariance-of-one-binary-collision-forces-on-the-native-discriminant.md#prefix-collision-and-discriminant-deficit) · [First-repeat traces and their tails](recovering-the-full-mahler-infimum-from-the-first-binary-repeat-in-a-prime-cycle.md)
