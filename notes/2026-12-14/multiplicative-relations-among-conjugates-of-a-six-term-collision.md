# Multiplicative relations among conjugates of a six-term collision

Let $P$ be an irreducible nontorsion factor of an integer polynomial $W$ with six nonzero coefficients, all signs. Remove any initial monomial from $W$, and assume its positive exponents have gcd one. From the roots of $P$ choose distinct $x_1,\ldots,x_s$, never choosing both a root and its inverse. If
```math
          \prod_{i=1}^s x_i^{k_i}\text{ is a root of unity},\qquad
                   1\le\sum_i |k_i|\le4,                              \tag{1}
```
for integers $k_i$, then
```math
                        M(P)\ge 1+\eta,\qquad
                 \eta=\frac{0.31}{70\cdot12!}.                        \tag{2}
```
This includes a product equality between two different unordered pairs, up to a root of unity, after removing any cancelling indices and inverse pairs. The argument applies in every signature and to an individual factor even when other factors of $W$ have roots outside the circle.

In particular, at every binary width $n$, the number of ordinary subset sums of $1,x,\ldots,x^{n-1}$ for a root of such a $P$ is at least
```math
                    \exp\!\left(\frac n2[1-(1+\eta)^{-2}]\right).
```
This is the all-width Gram lower bound with (2). It holds at the original width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ at every sufficiently large prime $p$ if the multiplier $y$ has order at least $\lceil\log_2p\rceil$, has the given primitive six-term return at width $a$, and its marked factor satisfies (1). Indeed a signed difference of width $a$ has norm at that factor of magnitude at most $a^a(\sqrt6)^a<p$, so its vanishing at $y$ is equivalent to native vanishing. [Binary Gram inequality](counting-common-refinements-of-binary-sums-at-prime-roots.md#passing-from-a-joined-reading-to-a-product-polynomial) · [Six-term lift](how-many-slow-six-term-multipliers-can-share-a-coset.md#lifting-an-entire-coset-at-one-prime)

## A restriction that grows with the separation of the two trinomials

If $M(P)<1+\eta$, the six-term classification forces, up to sign,
```math
 W=A+\varepsilon X^m A^*,\qquad A=1+cX^b+eX^D,\qquad
 A^*(X)=X^D A(1/X),\qquad m>4\cdot10^{15}D .
```
Here $0<b<D$, $c,e,\varepsilon$ are signs, $A$ is nonreciprocal up to sign, and $\gcd(b,D,m)=1$. More generally, consider any such primitive pair with $m/D\to\infty$, without a measure bound on $P$. If $K_{\min}$ is the minimum positive $\sum_i|k_i|$ in a relation as in (1) with its upper bound removed, then, uniformly in the chosen irreducible factor,
```math
                 K_{\min}\ \ge
              \ \left(\frac1{4\ln3}-o(1)\right)\ln(m/D).                \tag{3}
```
Take $K_{\min}=\infty$ when there is no such relation. This strengthens the pairwise equidistribution for this family. For every fixed $s$, the simultaneous conjugates of any $s$ chosen roots of the same factor without duplicates or inverse pairs tend to product Haar measure on the unit circles. A universal gap for a factor whose conjugates have no short relation of this type remains open. [Six-term classification and separation](how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md) · [Earlier pairwise result](../../research/lehmer-mahler-measure/simple-factors-and-joint-conjugate-distribution-in-the-six-term-family.md)

Put $h=h(x_i)$ for the common absolute logarithmic Weil height. Each $x_i$ is a unit, since the end coefficients of $W$ are units. At these roots the rational function $`R=-\varepsilon A/A^*`$ satisfies
```math
                   x_i^m=R(x_i),\qquad (m-D)h\le\ln3.                \tag{4}
```
The common roots of $`A,A^*`$ are torsion, as seen by subtracting their constant-normalized forms. The height inequality follows by bounding the projective height of $`(A(x_i):A^*(x_i))`$ at each place. The rational function $R$ is nonconstant, with finite nonzero values at zero and infinity.

For $m/D>4\cdot10^{15}$, or eventually in the limit in (3), the chosen roots have pairwise independent images in the multiplicative group modulo roots of unity. In fact $x_i^u/x_j^v$ torsion gives $|u|=|v|$ by their equal positive heights. Hence $x_i$ is a torsion multiple of $x_j$ or of its inverse. The inverse is also a root of $W$ by reciprocity. Substituting two torsion-related roots of $W$ into (4) and eliminating the $`m`$th power gives at most eighteen torsion monomials of span $2D$. By (4), $2Dh<10^{-10}$, so the resulting equality is an identity of rational functions by the eighteen-term estimate. For the quotient $\xi$ of the two roots this identity forces $\xi^m=\xi^b=\xi^D=1$. The gcd assumption gives $\xi=1$. This argument uses only (4) and the separation, so it also applies when $M(P)$ is larger than $1+\eta$. [Eighteen-term estimate and proof of the rotation identity](sparse-relations-with-eighteen-root-of-unity-terms.md)

## Why a multiplicative relation gives a nonzero polynomial

Suppose a relation exists, discard its zero coefficients and put $K=\sum |k_i|$. Write $\zeta=\prod x_i^{k_i}$. Raising the relation to the power $m$ gives $\prod R(x_i)^{k_i}=\zeta^m$. Clearing denominators yields a vanishing sum $Q(\mathbf x)=0$ of at most $L=2\cdot3^K$ monomials with torsion coefficients. Each exponent in the $`i`$th coordinate is between $0$ and $|k_i|D$, including for negative $k_i$, since negative powers interchange the two trinomials.

Group these monomials according to whether their values differ by a root of unity before adding coefficients. At least one group has nonzero total coefficient after its common monomial is removed. To see this, take the group generated by the $x_i$ modulo its torsion, choose a basis and lift the basis back to algebraic units. Write $x_i=c_i\mathbf t^{v_i}$ in this basis with $c_i$ torsion and $v_i$ a nonzero integer vector. The vectors $v_i$ are pairwise nonparallel. If every group cancelled, then the following equality would hold for independent Laurent variables $\mathbf X$.
```math
                    \prod_i R(c_i\mathbf X^{v_i})^{k_i}=\zeta^m.
```
For any $i$, the nonconstant rational function $R$ has a zero or pole in the multiplicative group, because it has neither at zero nor at infinity. After cancelling common factors first, its pullback has a zero or pole along a component of an equation $\mathbf X^{v_i}=u$, $u\ne0$. To verify this even for nonprimitive $v_i$, write it as $g v_i'$ with $v_i'$ primitive, extend $v_i'$ to an integer basis, and factor the univariate binomial into its $g$ simple linear factors in that coordinate. Every such component has direction $v_i'$ up to sign. The remaining functions have distinct directions, and hence cannot cancel this divisor. Its nonzero multiplicity after raising to $k_i$ contradicts the constant right side. This argument allows common cyclotomic factors of the original trinomials and repeated factors of $W$.

## Comparing conjugate phases

Average over all embeddings $\sigma$ of a common number field containing the $x_i$ and coefficients of $Q$. Put $r_i=|\sigma x_i|$, $u_i=\sigma x_i/r_i$. Let $S_\sigma$ be the sum $Q$ with coefficients conjugated and the variables replaced by $u_i$. Divide the actual zero $Q(\sigma\mathbf x)$, also with conjugated coefficients, by $\prod_i\max(1,r_i)^{|k_i|D}$. Every monomial now differs from its phase by at most $\min(1,B_\sigma)$, with $B_\sigma=\sum_i |k_i|D|\ln r_i|$. Thus
```math
               \mathbb E |S_\sigma|^2\le L^2\mathbb E B_\sigma
                              =2L^2 KDh.                              \tag{5}
```
The factor two uses $\mathbb E|\ln|\sigma x_i||=2h$ for a unit.

In the expansion of this square, terms within each group sum to the squared absolute value of the conjugate of its total torsion coefficient. Every nonzero such coefficient is an algebraic integer, so its mean square is at least one by its integral norm and the arithmetic-geometric mean inequality. A cross term between two different groups is the phase of a conjugate of a nontorsion unit $z$ of height at most $v=KDh$, by the coordinate exponent ranges. If $U(v)$ bounds the modulus of the mean phase of every nontorsion unit of height at most $v$, it follows that
```math
                    1\le L(L-1)U(v)+2L^2v .                         \tag{6}
```

For $0<v\le1.1\cdot10^{-15}$ one can use $U(v)=1/50000$. Indeed the degree $q$ of $z$ exceeds $10^{11}$. Voutier gives $h(z)>(\ln\ln q/\ln q)^3/(4q)$ for $q\ge3$. For $16\le q\le10^{11}$ this bound is decreasing and at $10^{11}$ it exceeds $(3.2/26)^3/(4\cdot10^{11})>1.1\cdot10^{-15}$. For $3\le q<16$ use $\ln\ln3>1/12$ and $\ln16<3$. Rational units are torsion and a nontorsion quadratic unit has measure at least the golden ratio. The reflected-discriminant phase estimate then gives
```math
 \left|\mathbb E\frac{\sigma z}{|\sigma z|}\right|
 \le 2v+\sqrt{\frac{2v+(1+\ln q)/q}{1-1/q}}
 <\frac1{50000}.
```
In the final comparison use $\ln(10^{11})<26$ and the decrease of $(1+\ln q)/q$. Equal repetitions of the embeddings do not change this mean. For $K\le4$ and $m/D>4\cdot10^{15}$, equation (4) gives $v\le 4\ln3/(m/D-1)<1.1\cdot10^{-15}$. Setting $L\le162$ in (6) gives the contradiction $1\le162\cdot161/50000+2\cdot162^2\cdot1.1\cdot10^{-15}<0.53$. This proves (2) by contraposition. [Voutier's degree bound](https://doi.org/10.4064/aa-74-1-81-95) · [Reflected-discriminant estimate (2)](sparse-relations-with-eighteen-root-of-unity-terms.md#a-signed-angular-sum)

For the asymptotic comparison, those same inequalities give $U(v)\le v^{1/2-o(1)}$ as $v\downarrow0$. To verify uniformity put $t=\ln(1/v)$. For large $t$, Voutier and bounded-degree finiteness give $q\gg1/(vt^3)$. In the range $16\le q\le1/v$ this follows from $\ln q\le t$ and $\ln\ln q\ge1$. The remaining range $q>1/v$ gives the bound directly. Monotonicity gives $(1+\ln q)/q\ll vt^4$. The phase estimate is therefore $`O(\sqrt v\,t^2)`$.

Fix any $\delta>0$. If $u=m/D\to\infty$ and $K\le(1/(4\ln3)-\delta)\ln u$, then $v\ll(\ln u)/u$ by (4). The right side of (6) is at most $`O(9^K\sqrt{(\ln u)/u}\,(\ln u)^2)`$, which tends to zero. Here $`\sqrt v\,(\ln(1/v))^2`$ is increasing at small $v$, so an arbitrarily small actual height only improves the estimate. This proves (3). Finally every fixed nonzero integer character on the $s$ chosen roots has nontorsion value eventually by (3), and its height tends to zero by (4). One-dimensional equidistribution of its conjugates, followed by the character criterion and radial concentration from the heights, proves the joint Haar conclusion. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

## An integer test using the products of two conjugates

Let $P$ now be a monic reciprocal irreducible unit polynomial of degree $d=2r$ with nontorsion roots $\alpha_1,\ldots,\alpha_d$. Define the monic integer polynomial
```math
 Q(T)=\frac{\prod_{i\le j}(T-\alpha_i\alpha_j)}{(T-1)^r}.
```
There are $r$ unordered inverse pairs, and none of the roots equals its own inverse. The division is therefore exact. If $P$ is a factor of the primitive six-term word above with $M(P)<1+\eta$, then $Q$ has degree $d^2/2$, has simple roots, and has no root of unity among them. No two distinct roots of $Q$ have a root-of-unity quotient. In particular these $d^2/2$ roots remain distinct and nontorsion after they are raised to any common positive power.

Indeed, choose one representative from each inverse pair of $P$ and use its formal exponent vector $e_i$ in $\mathbb Z^r$. The $r$ removed products have vector zero. All remaining unordered products, including squares, have the distinct vectors
```math
             \pm2e_i,\qquad \pm e_i\pm e_j\quad(i\lt j).
```
Each has weight two, and the difference of any two has weight at most four. By (1)–(2) none of these nonzero vectors evaluates to torsion. The same proof also applies to the polynomial of the powered conjugates $\alpha_i^k$ for every $k\ge1$, since a value is torsion precisely when its $`k`$th power is torsion.

Consequently **on any circle of radius greater than one, $P$ has at most two roots, and two such roots must be complex conjugates**. If $|\alpha_i|=|\alpha_j|>1$, the two products $\alpha_i\overline{\alpha_i}$ and $\alpha_j\overline{\alpha_j}$ coincide and exceed one. Simplicity of $Q$ implies that the unordered pairs are the same. The conclusion includes squares of real roots, holds on radii below one by inversion, and persists for the original conjugates raised to any common positive power. It concerns the radii of the roots of $P$.

All these conditions can be checked without approximating complex roots. Compute the polynomial of unordered products as the monic square root of
```math
       \mathrm{Res}_X(P(X),X^d P(T/X))\,
       \mathrm{Res}_X(P(X),T-X^2).
```
The first resultant counts ordered products and the second supplies one extra copy of each diagonal product. Their product has the asserted integral square root by symmetry. Divide by $(T-1)^r$ to obtain $Q$.

For a single exact test that also detects relations of odd weight, put $B(T)=(T-1)P(T)Q(T)$ and $N=\deg B=1+d+d^2/2$. The roots with multiplicity are the evaluations of **all** formal vectors of weight at most two, once per vector. This holds even if different vectors give the same root. Compute
```math
             C(T)=\frac{\mathrm{Res}_X(B(X),B(TX))}{(T-1)^N}.
```
Up to its leading sign, $C$ is the polynomial of all ordered quotients of two distinct formal vectors. The division removes precisely the $N$ diagonal choices. Thus (1) holds **if and only if** $C$ has a cyclotomic factor. In one direction, the difference of the two vectors is nonzero of weight at most four. In the other, partition the at most four signed unit vectors in the relation into two groups of size at most two and negate the second group. The resulting distinct vectors give a torsion quotient, including the case that quotient is one. Since $\deg C=N(N-1)$ and $\varphi(j)\ge\sqrt{j/2}$, testing the finitely many cyclotomic polynomials of order $j\le2N^2(N-1)^2$ suffices. Every detected cyclotomic factor therefore certifies the stride-one binary lower bound for a marked factor of a primitive six-term return.
