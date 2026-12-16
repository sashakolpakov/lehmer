# Why the integer score series has no meromorphic modular model

For the minimal polynomial $P$ of a nontorsion algebraic unit, write $d=\deg P$, let $P^{[n]}$ have the $n$th powers of its roots with multiplicity, and let $\|P^{[n]}\|_1$ be the sum of the absolute values of its coefficients. Define

$$
G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1,\qquad
S(q)=\sum_{n\ge1}G_nq^n,\qquad
\mu=\inf_P M(P),
$$

where $M(P)=\prod_{\alpha:\,P(\alpha)=0}\max(1,|\alpha|)$. Each score is a positive integer, so the minimum exists at every width.

**Theorem.** For every integer $k$ and every finite-index subgroup of $\mathrm{SL}_2(\mathbb Z)$, the germ $S(e^{2\pi iz})$ at infinity cannot be the expansion of a weight-$k$ modular form meromorphic on the upper half-plane and at every cusp. This also covers finite-order characters by passage to their kernels.

The first-drop parity selector uses the residues $(G_{64m^6}/1024)\bmod 2$ as weights in a different Lambert series. Its level-$31$ Eisenstein identity at the benchmark is compatible with the theorem for $S$. The proof below treats both possibilities for the infimum $\mu$ and leaves the existence of a first drop open. [Parity selector and level-$31$ identity](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## The radius and the winning degrees

For a fixed $P$ one has

$$
2^d M(P)^n\le 2^d\|P^{[n]}\|_1\le 4^d M(P)^n.
$$

The lower bound uses $M(P^{[n]})=M(P)^n\le\|P^{[n]}\|_1$. For the upper bound multiply the one-norms $1+|\alpha|^n$ of its linear factors. Taking $n$th roots and testing each fixed $P$ gives $G_n^{1/n}\to\mu$, so the radius of $S$ is $R=1/\mu$. [Score and degree bounds](prime-divisors-of-the-scores-under-an-exact-modular-dyadic-trace.md)

Write $d_n$ for the smallest degree of a minimizer at width $n$. If $\mu$ is unattained, then $d_n\to\infty$. Indeed, minimizers of bounded degree on an infinite subsequence would have bounded measure by $M(P)\le G_n^{1/n}$. A bound on degree and measure bounds each coefficient by $2^{\deg P}M(P)$, leaving finitely many integral polynomials. A recurring minimizer would then have measure $\mu$. In particular, the exponent of $2$ dividing $G_n$ tends to infinity in the unattained case, since $2^{d_n}$ divides $G_n$.

## An integral relation with the modular invariant

Assume a meromorphic modular model of weight $k$ exists. Normalize by $a=\min_{n\ge1}v_2(G_n)$ and put $H=2^{-a}S$. This normalization gives integral coefficients and leaves at least one coefficient odd. With $\Delta$ the modular discriminant, let

$$
U=\frac{H^{12}}{\Delta^k}.
$$

Then $U$ is a weight-zero modular function meromorphic on the compactified modular curve of the subgroup. In particular, $U$ is algebraic over $\mathbb C(j)$, since the map to the compactified level-one curve with coordinate $j$ has finite degree. The expansion of $U$ belongs to $\mathbb Z((q))$ because $\Delta=q\prod_{n\ge1}(1-q^n)^{24}$. [Milne, Modular Functions and Modular Forms, Proposition 1.16](https://www.jmilne.org/math/CourseNotes/MF.pdf#page=20)

In fact $A(j,U)=0$ for some primitive integral polynomial $A(X,Y)$ of positive $Y$-degree. To see this, fix the finite set of monomials in a complex polynomial relation. Vanishing of each Laurent coefficient is a homogeneous rational linear condition on its coefficients, since $j$ also has an integral expansion. The row space is finite dimensional, so finitely many rational rows span all the constraints. Their common kernel contains a nonzero rational vector because it contains a nonzero complex one. Clearing denominators and dividing out the content gives $A$. The relation must involve $Y$ since $j$ is nonconstant.

## An attained infimum gives an impossible pole

If $\mu$ is attained, then it is algebraic by the product formula defining $M(P)$, and $\mu>1$ by Kronecker's theorem for nontorsion units. Thus $0<R<1$ is algebraic. As $q$ increases to $R$ from below, $S(q)$ tends to infinity because $G_n\ge\mu^n$. The local coordinate $q=e^{2\pi iz}$ at $z=(\ln R)/(2\pi i)$ is regular, so a meromorphic model has a pole there. The discriminant has no zeros in the upper half-plane, hence $U$ has a pole as well.

Write $A(X,Y)=\sum_{i=0}^{b}A_i(X)Y^i$ with $A_b\ne0$. Dividing the relation by $U^b$ and taking the limit gives $A_b(j(R))=0$, where $j(R)$ denotes the modular invariant evaluated at the nome $R$. But Barré-Sirieix, Diaz, Gramain and Philibert proved that $j(q)$ is transcendental at every algebraic nome with $0<|q|<1$. This excludes an attained infimum under the modularity assumption. [Gramain's account of the Mahler–Manin theorem](https://www.numdam.org/item/JTNB_1999__11_1_73_0/)

## An unattained infimum gives an impossible reduction modulo two

In the unattained case, $v_2(G_n)\to\infty$. Reduction of $H$ therefore gives a nonzero polynomial $B(q)\in\mathbb F_2[q]$ with zero constant term. Write a bar for coefficientwise reduction modulo two. The leading term of $\bar j$ is $q^{-1}$, so $\bar j$ is transcendental over the constant field $\mathbb F_2$, by the distinct leading exponents of its powers. The primitive relation gives

$$
\bar A(\bar j,\bar U)=0,\qquad
\bar A(\bar j,Y)\ne0.
$$

Consequently $\bar U$ is algebraic over $\mathbb F_2(\bar j)$. The identity $j\Delta=E_4^3$ and $E_4\equiv1\bmod 2$ give $\bar\Delta=1/\bar j$. Thus $B(q)^{12}=\bar U\bar\Delta^k$ and then $B(q)$ are algebraic over $\mathbb F_2(\bar j)$. Since $B$ is nonconstant, $q$ is algebraic over $\mathbb F_2(B(q))$. The field $\mathbb F_2(\bar j,q)$ now has transcendence degree one over $\mathbb F_2$, which would make $\bar j$ algebraic over $\mathbb F_2(q)$.

To see the contradiction explicitly, Jacobi's identity for $\prod_{n\ge1}(1-u^n)^3$ gives

$$
\bar\Delta
=q\prod_{n\ge1}(1-q^{8n})^3
=\sum_{m\ge0}q^{1+4m(m+1)}
=\sum_{m\ge0}q^{(2m+1)^2}.
$$

Let $c_n$ be the indicator of an odd square. For each $e\ge3$, the subsequence $(c_{2^e n+1})_{n\ge0}$ has its first term equal to one and its next one at $n=2^{e-2}-1$. Indeed, the odd square roots of $1$ modulo $2^e$ are $\pm1$ and $2^{e-1}\pm1$ modulo $2^e$. The smallest positive root after $1$ is $2^{e-1}-1$, and its square is $1+2^e(2^{e-2}-1)$. These distinct subsequences lie in the $2$-kernel of $(c_n)$, so the kernel is infinite. Christol's theorem identifies algebraic power series over $\mathbb F_2(q)$ with coefficient sequences of finite $2$-kernel. Hence $\bar\Delta$, and therefore its reciprocal $\bar j$, is transcendental over $\mathbb F_2(q)$. This excludes the unattained case and proves the theorem. [Christol, Kamae, Mendès France and Rauzy, Theorem 1](https://www.numdam.org/item/BSMF_1980__108__401_0/)

## Attainment from the 2-adic sizes of the integer coefficients

The one-variable Tate algebra $\mathbb Q_2\langle q\rangle$ consists of series whose coefficients tend to zero in $\mathbb Q_2$. For the score series one has

$$
S\in\mathbb Q_2\langle q\rangle
\quad\Longleftrightarrow\quad
\mu\text{ is unattained}.
$$

In particular, a single fixed $K$ with $2^K\nmid G_n$ at infinitely many widths would prove that $\mu$ is attained and hence strictly greater than one. If a polynomial of degree $D$ attains $\mu$, then for $N,K\ge1$ one has the quantitative bound

$$
\#\{1\le n\le N:v_2(G_n)\ge K\}
\ll N2^{-cK}+1,\qquad c=(2^{2D}-1)^{-1}.
$$

The implied constant may depend on the finite set of possible winners. Thus the upper asymptotic density of these widths is $O(2^{-cK})$.

Nonattainment already gave $v_2(G_n)\to\infty$. For the converse, test the degree-$D$ achiever to get $G_n\le4^D\mu^n$. The lower score bound then places every winning degree at most $2D$ and every winning measure at most $4^D\mu$. The coefficient bound leaves a finite set of possible winning polynomials.

For each such $P$ take its integral companion matrix $A$. It is invertible over $\mathbb Z$ because its determinant is a unit. Choose a common positive $l$ such that every $A^l$ is the identity modulo four, using the finite matrix groups modulo four. At $n=r+lu$ with $0\le r<l$, interpolate the matrix powers by $A^r\exp(u\log A^l)$. The logarithm has entries in $4\mathbb Z_2$, and the coefficient of $u^j$ in the exponential has valuations at least $2j-v_2(j!)$. The entries thus belong to $\mathbb Q_2\langle u\rangle$ and agree with $A^n$ at nonnegative integer $u$. Every signed sum $F(u)$ of the characteristic polynomial coefficients is again a restricted power series. At each integer $u$ one of these signed sums equals $\|P^{[n]}\|_1>0$, so identically zero sums can be discarded.

Each remaining $F$ has finitely many zeros in $\mathbb Z_2$ by Strassmann's theorem. A zero has multiplicity at most $2^d-1$, with $d=\deg P$. Indeed, after diagonalizing $A$ over a finite splitting field, the signed sum is a linear combination of at most $2^d$ functions $\exp(u\lambda_i)$, one per subset of roots before equal terms are combined. For a subset with root product $\beta$, its parameter is $\lambda_i=\log(\beta^l)$, since each eigenvalue of $A^l$ is $1$ modulo $4$ in the splitting field's ring of integers. With $s$ distinct parameters and nonzero coefficients, the matrix of derivatives of orders $0,\ldots,s-1$ at any point is Vandermonde times an invertible diagonal matrix. Thus a zero has order at most $s-1$. [Strassmann's theorem and factorization at a zero, Conrad, Theorem 10.1](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf#page=37)

Choose disjoint small balls about the zeros of $F$. On a ball about $\alpha$ of multiplicity $e$, the quotient $F(u)/(u-\alpha)^e$ extends to a nonvanishing continuous function. Its valuation is bounded above there, and the valuation of $F$ is bounded above on the compact complement of the balls. Consequently, for large $K$, the condition $v_2(F(u))\ge K-d$ puts $u$ in one of finitely many residue classes of modulus at least $2^{(K-O(1))/e}$, one class per zero, with $e\le2^{2D}-1$. Each class contains $O(N2^{-cK}+1)$ integers with $1\le r+lu\le N$. At a winning width $v_2(G_n)=d+v_2(F(u))$ for a nonzero signed sum. Summing these counts over the fixed polynomials, residue classes and signs proves the bound. Taking $K$ sufficiently large leaves infinitely many widths with $v_2(G_n)<K$, which gives the asserted Tate-algebra criterion.

There is also an absolute degree comparison on an explicit kind of recurrent set. Let $V=\liminf_{n\to\infty}v_2(G_n)$. If $D$ is the least attaining degree, then
$$
 D\le V\le4D .
$$
In fact on a set of widths with bounded gaps, every winning polynomial of degree $d$ satisfies $v_2(G_n)=2d$. For the lower bound, only finitely many winning polynomials are possible, and each with measure strictly above $\mu$ eventually loses. All later winners have degree at least $D$.

For the upper bound, keep the common matrix period $l$ above. Form the finite vector of unit complex numbers $\alpha/|\alpha|$ over all roots of the finite candidate family. Along $n=lu$, the widths for which every argument of $(\alpha/|\alpha|)^n$ has absolute value less than $\pi/(6D)$ have bounded gaps. Indeed the closure of the cyclic orbit in the compact product of circles is a compact group. Translates of this neighborhood of its identity by nonnegative powers cover the group by density, and a finite subcover bounds the return gaps. At each such width, the real part of every product of up to $2D$ powered roots of a candidate is positive. Conjugation makes each elementary symmetric sum real, so all of them are positive. Hence its coefficient norm is precisely $\det(I+A^n)$. As $A^n=I+4B$ for an integral matrix $B$, this determinant is $2^d\det(I+2B)$ with odd second factor. Including the score prefactor $2^d$ proves the exact reading. Nonattainment gives $V=+\infty$ as above.
