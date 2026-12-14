# Curves through pairs of residue roots at the original prime

Let $P$ be a reciprocal monic irreducible mark of degree $d$ and logarithmic Mahler measure $H$ for an original prime input of width $a\ge20$. Assume that distinct complex conjugates are distinct modulo multiplication by a root of unity. Every Salem polynomial satisfies this assumption. A *mixed pair* consists of two distinct conjugates that are not inverses. The two are multiplicatively independent. Indeed their positive absolute heights coincide, so a nontrivial multiplicative relation up to torsion would have exponents equal in absolute value. The torsion-class assumption and reciprocity then identify the conjugates or make them inverses.

Take any nonempty Galois-invariant set $S$ of ordered mixed pairs whose reduction is specified at the original prime. One can take all pairs having specified multiplicities for their ratio in the ratio resultant, or select the pairs whose ratio belongs to the roots of a specified rational factor. Distinct ratios and all their multiplicities survive at the original prime. Write $\bar S$ for the resulting set of geometric pairs. [Exact reduction of all ratio multiplicities](the-sum-of-squared-rotated-gcds-at-the-original-prime.md#why-the-original-prime-preserves-every-ratio-multiplicity)

Suppose a nonzero polynomial of total degree at most $1\le E\le d$ over the algebraic closure of the original finite field vanishes on $\bar S$. Then
```math
 H\ \ge\ 6\cdot10^{-17}\,\frac dE\,
               \frac{(\ln\ln E')^{11}}{(\ln E')^{13}},\qquad E'=\max(16,E).       \tag{1}
```
The coefficients in the finite field are unrestricted. Even if the normalized sum of squared gcd degrees tends to zero, a constant fraction of the original positions survives when $E$ is at most a fixed constant times $d(\ln\ln d)^{11}/(\ln d)^{13}$ for large $d$. If $E$ is little-oh of this threshold, then the retained fraction tends to one. [Selection at arbitrary measure](how-many-original-positions-survive-at-large-mahler-measure.md)

## Interpolating at all pairs in the residue field

For exponent pairs $(i,j)$ with $i+j\le E$ and $(b,c)$ with $0\le b,c<d$ form the matrix
```math
     T_{(i,j),(b,c)}=\sum_{(u,v)\in S}u^{i+b}v^{j+c}.
```
Its entries are rational algebraic integers by Galois invariance, hence integers. The evaluation matrix of the monomials $X^bY^c$ on the full $d$ by $d$ grid of conjugates is invertible over a splitting field by univariate Vandermonde interpolation in each coordinate. Its restriction to any subset of that grid has independent rows. Thus the rank of $T$ equals the rank of the evaluations of the degree-$`E`$ monomials on $S$. The argument works after reduction as well since the $d$ roots remain distinct. In particular each of these ranks is at most $d^2$, even when there are more monomials than that bound.

Every entry has absolute value at most $d^2\exp((E+2d)H)$ since the house of the mark is at most $e^H$. A minor of order $t\le d^2$ therefore has log absolute value, if nonzero, at most
```math
       t\bigl(\tfrac12\ln t+2\ln d+(E+2d)H\bigr)
       \le a^2(3+3a/2)\ln a < (2^a-1)\ln2<\ln p .
```
Here $d\le a-1$ and $H\le(\ln a)/2$ from the signed collision host. The penultimate comparison holds at 20, and the ratio of the polynomial-log expression at successive integers is bounded by $(1+1/a)^4<2$ thereafter. Hence no nonzero minor vanishes modulo $p$. The dimension of the space of relations of total degree at most $E$ over the residue field is exactly its dimension over $\mathbb Q$. This is a rank statement; coefficients of an individual residue relation need not be lifted. A chosen set of monomials within this degree range obeys the same identity by taking the corresponding rows.

There is a nonzero rational relation of degree at most $E$. A rationally irreducible factor through any selected point defines a curve in the torus of degree $e\le E$. The point has multiplicatively independent coordinates, so it lies on no torsion curve. Pontreau's Theorem 2 bounds the projective height of the point from below by $1.2\cdot10^{-16}(\ln\ln e')^{11}/(e(\ln e')^{13})$, with $e'=\max(e,16)$. The expression decreases with $e$, since $\ln\ln 16>1$. The projective height is at most $h(u)+h(v)=2H/d$. This proves (1). [Pontreau, Theorem 2](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=2)

## A count of irreducible factors

Delete the diagonal and inverse pairs from the ratio resultant. For these power-stable reciprocal marks their ratio values are disjoint from all mixed ratio values. To see this, put the conjugates modulo torsion in their real vector space and give it a Galois-invariant inner product. Every conjugate then has the same norm. An equality of a difference with twice a conjugate attains equality in the triangle inequality, forcing the two endpoints to be that conjugate and its negative. Equality modulo torsion among conjugates is equality here. The diagonal ratio 1 is excluded by distinctness. Thus the mixed factor can be obtained by dividing by $(Y-1)^d\prod_{P(z)=0}(Y-z^2)$, taking the ratio resultant monic.

Write the mixed factor as $\prod_{j=1}^R Q_j^{m_j}$ over $\mathbb Q$. There are $b_j=m_j\deg Q_j$ ordered pairs above the roots of $Q_j$, with $\sum_jb_j=d(d-2)$. If $b_j$ is their count, interpolation supplies a nonzero curve through them of degree at most $\lceil\sqrt{2b_j}\rceil$, since the number of monomials exceeds $b_j$. In particular $b_j\le d(d-2)/R$ for at least one factor. For $R\ge3$, the resulting degree is at most $d$. Taking (1) gives
```math
        H\gg \sqrt R\;\frac{(\ln\ln(16d))^{11}}{(\ln(16d))^{13}}.                  \tag{2}
```
The logarithmic ratio on the right compares to the ratio at smaller arguments by monotonicity on $[16,\infty)$. Thus order $(\ln d)^{26}/(\ln\ln d)^{22}$ irreducible factors suffice for positive selection. This concerns the rational factorization, as splitting a rational factor at one finite prime need not give a Galois-invariant set of pairs. Estimate (1) also applies to much larger pair sets when their evaluation matrices have unexpectedly low rank.

For every Salem mark all mixed ratios have multiplicity two, and all $d(d-2)$ mixed pairs occur in that single multiplicity class. Its evaluations impose independent conditions on the degree-$`E`$ monomials whenever $E<d-2$: fixing the first root leaves $d-2$ different second roots, so a vanishing polynomial of that degree is identically zero in its second coordinate. Each coefficient vanishes at all $d$ first roots and must vanish identically. This holds in both characteristics. A degree-saving curve for a Salem mark consequently requires a finer choice of pair set. No such choice for all Salem marks is presently established. [Exact multiplicity counts for Salem roots](the-sum-of-squared-rotated-gcds-at-the-original-prime.md#from-rank-to-a-fraction-at-all-widths)
