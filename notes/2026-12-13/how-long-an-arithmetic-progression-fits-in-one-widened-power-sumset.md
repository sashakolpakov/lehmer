# How long an arithmetic progression fits in one widened power sumset

For a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and take $x$ of order at least $n$. Call the input colliding when two subsets of $1,x,\ldots,x^{a-1}$ have the same sum. At a colliding input of width $a\ge20$, form a single set on those same positions,
```math
 L=2^{a^2},\qquad S=\left\{\sum_{j=0}^{a-1}e_jx^j:
                         e_j\in\mathbb Z,\ |e_j|\le L\right\}
       \subseteq\mathbb F_p,\qquad
 d=\left\lfloor\frac{\ln|S|}{\ln L}\right\rfloor .
```
Let $P$ be the largest integer $T<p$ such that for some nonzero $w$ the set $S$ contains $0,w,2w,\ldots,Tw$. Then $1\le d<a$. The following is a standalone open finite-group problem.

**Find a fixed $b>1$ such that every sufficiently large eligible colliding input satisfies**
```math
                         P\ge\left\lfloor L b^{(a-d)/d}\right\rfloor .       \tag{1}
```
The step may depend on the prime and the multiplier, and is shared by all the integers in the progression. The existential question is unchanged if one asks only for a nonzero $w\in S$ for which $\lfloor L b^{(a-d)/d}\rfloor w\in S$. At inputs with no binary collision all original positions already have distinct subset sums.

Let $`H_*`$ be the infimum of the logarithmic Mahler measures of nontorsion algebraic units. The supremum of the positive bases $b$ for which (1) holds eventually is $`e^{H_*}`$, including the trivial base one. Equivalently, assigning an empty minimum the value $+\infty$,
```math
       \liminf_{p\to\infty}\ \min_{x\ {\rm eligible,\ colliding}}
                    \frac{d}{a-d}\ln(P/L)=H_* .                              \tag{2}
```
These assertions also hold with only the two endpoints in the existence test for a specified base. The boundary base $`b=e^{H_*}`$ is attained. [Proof at the boundary](the-critical-progression-length-and-the-conjugates-near-the-unit-circle.md#the-boundary-constants-are-attained) Thus finding any base above one in (1) is equivalent to uniform exponential growth of the original binary power sums. [Equivalence with the binary problem](which-short-word-slopes-must-occur-on-the-even-positions.md#exact-quantifiers-at-stride-two)

## Representing integer points of the real zonotope

Let $f$ be the monic minimal polynomial of a nontorsion unit $\beta$, let $d=\deg f$, $M=M(f)$ and $`F=\|f\|_1`$. Use the basis $1,\beta,\ldots,\beta^{d-1}$ of the lattice $\mathbb Z[\beta]$. For an integer $m>d$, let $Z_m$ consist of real sums of the first $m$ powers with coefficients in $[-1,1]$, in the real vector space of that lattice. Let $S_{m,L}$ use integer coefficients in $[-L,L]$. For $L>F/2$,
```math
 (L-F/2)Z_m\cap\mathbb Z[\beta]\ \subseteq\ S_{m,L}                           \subseteq\ LZ_m\cap\mathbb Z[\beta].                 \tag{3}
```
Indeed, represent a lattice point in the first set by both an integral power-basis polynomial $U$ and a real polynomial $A$ of degree below $m$ with coefficients bounded by $L-F/2$. Their difference is divisible by $f$ over the reals because equality here is equality of all real power-basis coordinates. Write $A-U=fQ$ and round the coefficients of $Q$ to the nearest integers. The polynomial $`U+f\,\mathrm{round}(Q)`$ represents the same point, has degree below $m$, and differs from $A$ in each coefficient by at most $F/2$. [Related rounding argument for a short annihilator](../2026-12-11/what-a-small-fourth-power-loss-forces-on-the-conjugate-moduli.md#annihilating-the-digit-error-outside-a-short-initial-segment)

Give the lattice covolume one. For every $h=m-d\ge1$ one has
```math
                              \mathrm{vol}(Z_m)\ge 2^d M^h.                    \tag{4}
```
Let $C$ be the matrix of multiplication by $\beta$. For $|z|=1$ expand $\det(I+z C^h)$ by multilinearity in its columns. For each subset $`J\subseteq\{0,\ldots,d-1\}`$ one selects the original site $j+h$ for each $j\in J$ and $j$ for each $j\notin J$. Distinct choices give distinct multisets of selected positions, even when the first and last power bases overlap. At position $i<d$ the multiplicity is $1-1_J(i)+1_J(i-h)$ with $1_J$ taken to vanish at negative indices. These multiplicities recover $1_J(i)$ successively. Repeated selected sites give zero determinants. The sum of the absolute determinants over all choices is therefore bounded by the sum over all $d$-subsets of the $m$ original sites. The zonotope volume formula makes the latter sum $2^{-d}\mathrm{vol}(Z_m)$. The geometric mean of $|\det(I+z C^h)|$ on the unit circle is $\prod_{\sigma}\max(1,|\sigma\beta|^h)=M^h$ by Jensen's formula. This proves (4), with no loss for overlapping end blocks. [Zonotope volume formula](https://www.sciencedirect.com/science/article/pii/S0024379510000443) · [Earlier endpoint determinant bound](how-the-first-radius-to-reach-a-prescribed-fraction-of-the-prime-cycle-grows.md)

Minkowski's first theorem gives a nonzero lattice point $w\in M^{-h/d}Z_m$. At equality in the volume bound this follows by shrinking dilations down to the closed body and using lattice discreteness. Thus every integer $0\le j\le(L-F/2)M^{h/d}$ has $j w\in S_{m,L}$ by (3). Conversely if $w,Tw\in S_{m,L}$ with $w\ne0$ and $T\ge1$ an integer, then $|N(w)|\ge1$ and $|N(Tw)|\le(mL)^d M^{m-1}$ by evaluating its digit word in each embedding. In particular the native longest progression satisfies
```math
    \left\lfloor(L-F/2)M^{(m-d)/d}\right\rfloor
           \le P_{m,L}\le mL M^{(m-1)/d}.                                  \tag{5}
```
The upper estimate uses only the first nonzero term and the final term. The lower estimate supplies every intermediate multiple of the same step. [Minkowski's convex body theorem](https://math.ucla.edu/~sharifi/notes/algnum-ch04.html)

## Uniform transfer and the dimension read from the sumset

A binary collision at the prescribed width gives a monic irreducible factor $f$ of a signed word which vanishes modulo $p$ at $x$. Every root $\beta$ is a nontorsion unit, $d=\deg f\le a-1$, and $M(f)\le\sqrt a$. A scalar reduction sends $\beta$ to $x$. The coefficient one-norm satisfies $F\le2^d M(f)$. [Factor at an eligible colliding input](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Take $m=a$ and $L=2^{a^2}$. For a word with digit magnitudes at most $L(T+1)$, its native norm in absolute value is at most $(aL(T+1))^d M^{a-1}$. This is less than $p$ for all $T\le(2L+1)^a$ and $a\ge20$. Indeed its base-two logarithm is at most
```math
 a\big(\log_2 a+a^2+1+a(a^2+2)\big)
             +\tfrac12(a-1)\log_2 a < 2a^4 < 2^a-1 < \log_2 p.
```
The purely numerical middle inequality follows at 20 and persists because $(1+1/a)^4<2$. Consequently distinct native digit sums reduce to distinct residues, and every equality $j w=v$ between modular sums at these integers $j$ holds between their native lifts. The modular set has at most $(2L+1)^a<p$ elements and positive progression length is bounded by its cardinality. The longest modular progression therefore equals the native one. The same lifting applies to a single prescribed $T=\lfloor L b^{(a-d)/d}\rfloor$ for each fixed $b\ge1$ at all sufficiently large widths.

The first $d$ powers give $(2L+1)^d$ distinct sums. For an upper bound on the full set normalize the embedding coordinates by $r_\sigma=aL\max(1,|\sigma\beta|^{a-1})$. Their product is $U=(aL)^d M^{a-1}$, counting both complex embeddings. Two distinct order points have nonzero integral norm of their difference, so some normalized coordinate distance is at least $U^{-1/d}$. Take real and imaginary components at complex places. Cover the normalized unit box in these $d$ real coordinates by cubes of side at most $1/(2U^{1/d})$. Each contains at most one point, and at most $(1+4U^{1/d})^d\le5^d U$ cubes suffice. It follows that
```math
   d\ln L\le\ln|S|\le d\ln L+d\ln(5a)+(a-1)\ln M < (d+1)\ln L .
```
The last inequality follows from $M\le\sqrt a$ and $\log_2(5a^{3/2})<a$ for $a\ge20$. This proves that the integer recovered from the single set $S$ equals the native degree.

## A polynomial digit bound from one doubling count

The same open problem and sharp infimum use a smaller alphabet with one further count. On the original $a$ powers take $L=4^a$, form the signed set $S$ as before, and use
```math
       d=\mathop{\mathrm{round}}\left(\log_2\frac{|S+S|}{|S|}\right).
```
This recovers precisely the same degree for $a\ge20$. In fact, write $V=\mathrm{vol}(Z_a)$ in power-basis coordinates. The centered half-unit fundamental cube lies in $Z_a/2$ because the first $d$ vectors are the standard basis. Covering by unit cells puts the number of lattice points of $r Z_a$ between $(r-1/2)^d V$ and $(r+1/2)^d V$ for $r\ge1/2$. For the lower bound, round each point of $(r-1/2)Z_a$ in the power basis. For the upper bound, each cell centered on $rZ_a$ is contained in $(r+1/2)Z_a$. By (3),
```math
               (L-(F+1)/2)^d V\le |S_{a,L}|\le(L+1/2)^d V .
```
The set $S+S$ is the digit set at cap $2L$ since every allowable doubled digit splits into two allowable original digits. The transfer proof also applies at $2L\le2^{a^2}$. Put $u=(F+1)/(2L)$, $v=1/(2L)$. Relative to $2^d$, the doubling ratio lies between $((1-u/2)/(1+v))^d$ and $((1+v/2)/(1-u))^d$. Since $0<v\le u<1/2$, its natural logarithm differs from $d\ln2$ by at most $3du$. This is below $(\ln2)/2$ for $a\ge20$, using $F\le2^{a-1}\sqrt a$ and the decreasing bound $3a(2^{a-1}\sqrt a+1)/(2\cdot4^a)$. Thus nearest-integer rounding is unambiguous. Inequality (6) below applies with the new $L$ since its uniform error still tends to zero.

For fixed $b>1$ the target $T=\lfloor 4^a b^{(a-d)/d}\rfloor$ is at most $(4b)^a\le n^{\log_2(4b)}$. Given $d$, a certificate for a passing progression can list its step and one digit word for every $jw$, $1\le j\le T$. Its length is polynomial in the bit length $n$ of $p$. In the two-endpoint version just two words suffice. This is a size statement for a proposed progression at the specified degree. Computing either cardinality by listing $S$ can take much longer.

## The range where the width is comparable to the dimension

There is also a finite lower bound requiring no measure estimate. Write $a=qd+r$ with $q\ge1$ and $0\le r<d$. Then
```math
      2^{-d}\mathrm{vol}(Z_a)\ge q^{d-r}(q+1)^r .                       \tag{7}
```
Indeed the $q$ consecutive full blocks are each a rational basis, and the remaining $r$ vectors are independent. Fix $i$ of the tail vectors and quotient by their span. Each full block contains a basis of the quotient, of dimension $d-i$. The vectors carry their original site labels. For any partial ordered independent sequence of $j$ sites, each chosen block basis offers at least $d-i-j$ new independent choices. Greedy extension therefore gives at least $q^{d-i}(d-i)!$ ordered bases, or $q^{d-i}$ unordered ones. Adjoin the fixed tail sites. Summing over the tail subsets gives $\sum_i\binom ri q^{d-i}=q^{d-r}(q+1)^r$ full bases in the original list. Each has integral determinant of absolute value at least one in the power basis. The volume formula gives (7).

For $t=a/d>1$, let $U(t)$ linearly interpolate $\ln q$ at positive integer arguments $q$. Minkowski and (3), now with (7), give
```math
           \frac d{a-d}\ln(P/L)
              \ge \frac{U(t)}{t-1}+\frac d{a-d}\ln(1-\eta_a),
             \qquad \eta_a=(2^{a-1}\sqrt a+1)/L .
```
Concavity and $U(1)=0$ make $U(t)/(t-1)$ nonincreasing. Thus each fixed bound on $a/d$ gives a positive rate at every sufficiently large eligible colliding input in that range. For instance, when $a/d\le9$ the limiting lower bound is $\ln(9)/8>\ln(13/10)$ since $9\cdot10^8>13^8$. The error tends uniformly to zero. A sequence along which the normalized growth tends to zero must therefore have $a/d\to\infty$.

## Taking the worst input

With $h=a-d$ and $\eta_a=(2^{a-1}\sqrt a+1)/L$, inequalities (5) give
```math
 \ln M +\frac d h\ln(1-\eta_a)
       \le \frac d h\ln(P/L)
       \le \frac{a-1}{h}\ln M+\frac d h\ln a .                             \tag{6}
```
On the left, $d/h\le a$ and $a\eta_a\to0$ independently of the source. Hence every fixed $`b<e^{H_*}`$ satisfies (1) at every eligible colliding input of sufficiently large width.

For any fixed algebraic unit with $0<\ln M<\ln2$, the binary words at that source collide for all sufficiently large widths. Their number of values is at most $(5a)^d M^{a-1}$ by the same packing estimate. A positive proportion of primes in each sufficiently large dyadic interval have a scalar reduction of the unit of order greater than $\sqrt p$. At all these primes the original word partition agrees with the native one by the norm bound. In particular the fixed unit gives the factor in (6), since every sufficiently short integral relation vanishing modulo $p$ vanishes at that unit. At fixed degree the right side of (6) tends to $\ln M$, as does the lower bound. This gives (2) by taking units approaching the infimum. The infimum is below $\ln2$, for example by the positive root of $X^2-X-1$. The same upper bound from a single endpoint rules out every $`b>e^{H_*}`$ in the two-endpoint test too. For $b=1$ the step one works. [High-order scalar reductions](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md)

For a fixed source, (5) also shows the progression exponent at any fixed integer digit bound $L>F/2$ as the width grows. Allowing the large specified digit bound in (1) covers all minimal polynomials simultaneously and lets the modular cardinality recover their degrees. Establishing a positive uniform lower bound for the normalized progression growth in (1) remains open.
