# How many original power positions survive deleting disjoint signed returns

Let $D$ be the largest number of positions with distinct binary subset sums in a list of length $a$. For the prime-field problem the list is $1,x,\ldots,x^{a-1}$, where $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and the multiplicative order of $x$ is at least $\lceil\log_2p\rceil$. If there is a binary collision, the complete collision partition lifts to a nontorsion algebraic unit with monic minimal polynomial $f$. Write $H=\ln M(f)>0$ for its logarithmic Mahler measure. Then at every such input
```math
 D\ \ge\ \frac{0.67\,a}{\lceil (\ln23)/(2H)\rceil}.
 \tag{1}
```
Along inputs with $H\to0$ the lower bound is $(1.34/\ln23-o(1))Ha$, with $1.34/\ln23>0.4273$. Every retained set gives $2^D$ distinct sums in the original field and passes the nonempty weighted cap. The supplied extraction estimate gave $Ha/(12\ln2)$ for small $H$. The uniform positive-fraction question remains open when $H$ can approach zero. [Original extraction estimate](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#proof-of-the-extraction-estimate-from-the-supplied-manuscript) · [Transfer of all binary collisions, including small widths](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## A covering inequality for an arbitrary finite list

Call a set $S$ of positions signable if some assignment of a sign to each of its positions sums to zero in the group. Include the empty set. Define $Z(q)=\sum_S q^{|S|}$ over **distinct supports**. For every $0<q,t<1$,
```math
 D\ln(1/t)\ \ge\ a\ln(1+q(1-t))-\ln Z(q). \tag{2}
```
This applies in any abelian group. Starting from any mask $T$, discard the support of a nonzero signed relation inside it until the remaining mask has distinct binary sums. The discarded relations have disjoint supports. Their union $S$ is signable, and at most $D$ positions remain in $T\setminus S$. Consequently for $u=q/(1-qt)>0$,
```math
 (1+u)^a\le\sum_{S}u^{|S|}
           \sum_{j\le D}\binom{a-|S|}{j}u^j
       \le t^{-D}(1+ut)^a Z\!\left(\frac{u}{1+ut}\right).
```
The binomial sum is over nonnegative indices. Using $(1+u)/(1+ut)=1+q(1-t)$ proves (2). The deletion step is the finite signed-support covering argument. Tilting the gains from both the removed and surviving sites gives the displayed finite-length inequality. [The original covering by signed supports](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#erasing-positions-from-prescribed-supports)

## A bound for all supports at once

For powers of an algebraic unit with monic minimal polynomial $f$ of degree $d$, let $M=M(f)$ and $\vartheta(s)=\sum_{j\in\mathbb Z}\exp(-sj^2)$. For every width $a$,
```math
 Z(q)\le \vartheta(-M^2\ln q)^{(a-d)_+}.
 \tag{3}
```
Indeed the integer vectors representing polynomials of degree below $a$ divisible by $f$ form a lattice with basis the shifts of $f$ that fit inside the interval. In increasing order of degree, subtracting any real combination of earlier shifts leaves $f$ times a monic polynomial. The coefficient Euclidean norm of the result is at least its Mahler measure, hence at least $M$. Each Gram–Schmidt length is therefore at least $M$. Sum the Gaussian $`q^{\|v\|_2^2}`$ over this lattice in triangular coordinates. With later coordinates fixed, Poisson summation bounds the shifted one-dimensional Gaussian sum by its value at shift zero. This gives the right side of (3). Each signable support has a representative with $`\|v\|_2^2=|S|`$, proving the bound. For $a\le d$ the only such vector is zero. [Gaussian bound for the shift lattice](../../research/lehmer-mahler-measure/independent-positions-and-the-boundary-integral-for-binary-subset-sums.md)

The same argument applies to any prescribed set of $m$ powers, with exponent $m-d'$ in (3), where $d'$ is the rational dimension of their span. Put a basis of the restricted integer relation lattice in echelon form by last nonzero coordinate. The leading coefficient of each echelon vector is a nonzero integer and stays fixed when earlier vectors are subtracted. Divisibility by $f$ over the reals gives the same Gram–Schmidt lower bound even across gaps in the exponents. In (2) use $a=m$.

## Numerical constant and integer amplification

Combine (2) and (3), bounding $(a-d)_+$ by $a$. At $M^2\ge23$, take $q=73/100$ and $t=20/21$. The resulting lower bound exceeds $0.67a$. This can be checked with one rational inequality. With $z=(73/100)^{23}$ we have $\vartheta(-23\ln q)\le1+2z/(1-z^3)$ since $j^2\ge1+3(j-1)$ for $j\ge1$. Clearing denominators gives
```math
 \left(\frac{1+73/2100}{1+2z/(1-z^3)}\right)^{100}
           > (21/20)^{67}.
```

Here is the step bringing the selection back to the original powers. If, for every nontorsion unit and every width $a$, the fraction $D/a$ is at least $b(H)$, then it is at least $b(kH)/k$ for every positive integer $k$. To see this, put $\beta=\alpha^k$ and $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]\le k$. The logarithmic measure at $\beta$ is $kH/e$. The first $e$ residue classes of the original indices modulo $k$ contain at least $ea/k$ sites. Sets dissociated in these individual classes unite to a dissociated set since $1,\alpha,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\beta)$. For $e=1$ apply the initial bound in the longest class. For $e>1$ apply induction on the degree to $\beta$ with multiplier $e$ in each nonempty class. Its resulting fraction is at least $b(kH)/e$, proving the assertion. Choose $k=\lceil(\ln23)/(2H)\rceil$ for (1). [Integer amplification and a separate entropy estimate](decoding-a-binary-power-cube-from-its-real-relation-space.md#amplifying-by-an-arbitrary-integer)

For large $M$ the same cover gives $D/a\ge1-O((1+\ln M)/M^2)$ uniformly in width and in the prescribed list of exponents. For instance use $q=\exp(-4\ln M/M^2)$ and $t=\exp(-1/M^2)$ for $M\ge2$. Then $\ln\vartheta(-M^2\ln q)=O(M^{-4})$ and $M^2\ln(1+q(1-t))=q+O(M^{-2})$.

## A bound using just the finite order

Write $r$ for the order of $x$, $\varphi$ for Euler's totient, and put
```math
 \lambda=\frac{\ln p}{\varphi(r)},\qquad
 E=\frac{a\ln\|\Phi_r\|_1}{\varphi(r)},\qquad s=\frac{\ln23}{2}.
```
Here $\Phi_r$ is the cyclotomic polynomial and its coefficient norm is the sum of absolute values. There is a bound entirely in terms of the finite input,
```math
 \frac{D}{a}\ge \frac{0.67\lambda}{s+0.67E+\lambda}\qquad(a\ge1).
 \tag{4}
```
If a signed collision occurs, the native degree $d$ is at most $D$. The nonzero integer resultant of $f$ and $\Phi_r$ is a multiple of $p$. Its root-product bound gives $\lambda\le H+(D/a)E$. Set $v=D/a$. From (1) and $\lceil s/H\rceil\le1+s/H$ we get $H\le sv/(0.67-v)$ when $v<0.67$. Substitution and rearrangement yield (4), which also holds for $v\ge0.67$ and when the full list is dissociated. If $f$ has $h$ distinct roots of exact order $r$ modulo $p$, the determinant is divisible by $p^h$ and the same bound uses $h\lambda$. Uniformly $E=o(1)$ on the prescribed schedule as $p\to\infty$. [Cyclotomic determinant and coefficient estimates](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)

For example, when $\varphi(r)\le (1+o(1))\lceil\log_2p\rceil$, at least $0.2925a$ positions have distinct subset sums for all sufficiently large inputs in such a sequence. Indeed (unless the full list passes by dissociation) the determinant gives $H\ge\ln2-o(1)$. Apply integer amplification with $k=2$. In (2)–(3) at $M^2=16$ take $q=33/50$, $t=11/12$. The same rational theta bound gives a retained fraction strictly greater than $0.585$, and that strict inequality persists for $M^2=16-o(1)$ by continuity. Dividing by two gives the claim.
