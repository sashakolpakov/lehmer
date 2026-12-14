# When rotating the residue roots recovers an exact factor of the power word

Let $F\in\mathbb Z[X]$ have degree $D\ge1$, nonzero endpoints, and coefficient absolute values at most $B\ge1$. Signs and zeros are allowed. For a prime $\ell>8B^2$ and a nonzero $v\in\overline{\mathbb F}_\ell$ of order $m$, measure the change in the root multiset by
```math
       k_v=D-\deg\gcd(\bar F(X),\bar F(vX)).
```
All multiplicities count. Root orders, field degrees and the number of distinct roots of $F$ can grow without bound.

Fix a nonnegative integer $k$. There are computable integers $p_0,J$ depending only on $k,B$ with the following property. Collect any nonempty finite list of tests at any such primes with $k_v\le k$ and $m>J$. Write $M$ for the least common multiple of their orders. There is an **exact rational factorization**
```math
             (1-X^{p_0})F(X)=E(X)V(X^M),\qquad \deg E\le J,           \tag{1}
```
where $E$ is the initial coefficient segment through degree $J$ of the left side, and $V(0)=1$. In particular **if $M\ge\delta D$ for a fixed $\delta>0$, the Mahler measures of all nontorsion unit factors belong to a finite positive-gap list**, depending only on $B,k,\delta$. The orders in individual tests may be $o(D)$, and the marked degree need not occupy a prescribed fraction of $D$. At every marked prime width $a$ this gives at least $2^{c a}$ distinct subset sums for a uniform $c>0$ by retaining a positive fraction of the original positions. [Selection and transfer from a measure bound](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

For signed coefficients the general statement holds at every prime at least five. For a signed $F$ and $k\le1$, it holds with $p_0=2$, $J=4$ at **every odd auxiliary prime**. If $D<3M$, every nontorsion unit factor has measure exactly the golden ratio, and one can retain **at least half the original positions** with distinct sums. We first prove the bounded-defect result, then derive these small constants.

For a signed collision of **inclusion-minimal support**, a different conclusion holds without any lower bound on $m/D$. Suppose some tested rotation has a loss between one and a fixed $k$. If $\ell\ge5$ and $m>J$, or if $m\le J$ and $\ell>(2k)^k$, a uniform positive fraction follows. Thus at primes at least five only finitely many pairs of auxiliary prime and rotation order remain for this bounded positive loss. For loss exactly one, every odd prime and every order work, and the exact optimal size at the original prime is $\lfloor a/2\rfloor+1$. The existence of a rotation with bounded positive loss at every slow input remains open.

## A coefficient window and consecutive roots

Work over the algebraic closure of the residue field and reduce the ratio
```math
              \bar F(vX)/\bar F(X)=A(X)/B_0(X).
```
Both blocks have degree $k_v\le k$ and neither has a zero at zero. For $H(X)=B_0(X/v)\bar F(X)$, comparison of coefficients gives $v^i[X^i]H=[X^i]A\bar F$. Each of the two coefficients is determined by the same window of $k+1$ consecutive input coefficients, padding by zeros. Thus the nonzero coefficients of $H$ occupy at most $L=(2B+1)^{k+1}$ exponent classes modulo $m$. This works for $v$ of arbitrary degree over the prime field.

Fix an orbit $z\langle v\rangle$ with $z\ne0$. If $H$ vanishes to multiplicity at least $t$ at $L$ consecutive points on this orbit, it vanishes to that multiplicity everywhere on the orbit. Indeed for $0\le j<t$ the polynomial $X^j H^{[j]}(X)$, using the $`j`$th Hasse derivative, uses only the same exponent classes. Its evaluations at $zv^i$, as a function of $i$, form a linear combination of at most $L$ geometric sequences with distinct ratios $v^h$. A square Vandermonde system on successive indices forces all their coefficients to vanish. This also works when $m<L$, with at most $m$ distinct ratios. The Hasse derivatives ensure the assertion includes multiplicities divisible by $\ell$.

At each integer level $t\ge1$ take the orbit points where the multiplicity in $\bar F$ is at least $t$. Count runs of consecutive occupied points only on partially occupied levels. Across all levels and orbits their number is exactly $k_v$. In fact each rising edge contributes its increase of multiplicity, and their total is the degree lost by taking the rotated gcd. At a partial level whose longest run is shorter than $L$, there are at most $(L-1)$ occupied points per run. At a level with a run of length at least $L$, the whole orbit is occupied at that level in $H$ by the Vandermonde argument. Summed over such levels the number of missing points is at most $\deg B_0$, since each is supplied by the extra multiplicity in $B_0(X/v)$.

On each orbit choose a median of its multiplicities, for definiteness the lower median. The sum of absolute deviations from this constant equals the sum over levels of the smaller of the occupied and unoccupied counts. It is zero on empty or full levels. The preceding inequalities bound the total over all orbits by $kL$. The median is invariant under permuting the orbit. Frobenius permutes the orbits and their multiplicities, even when it changes the order in which the points are visited. The constant multiplicities therefore give a polynomial in $X^m$ over $\mathbb F_\ell$, since a complete nonzero orbit has polynomial $X^m-z^m$. After correcting the remaining signed multiplicities there is an identity
```math
           \bar F(X)=U(X)W(X^m)/V_1(X),\qquad
           \deg U+\deg V_1\le h:=kL .                                 \tag{2}
```
Here $U,V_1$ are coprime, $V_1(0)=W(0)=1$, and the constants are absorbed in $U$. The orbit argument itself requires no lower bound on $m$ or $\ell$ beyond retaining the two endpoints and the coefficient alphabet.

## Recovering the same integer prefix at every prime

Put $b_0=2B+1$, $q_0=b_0^h$, $`p_0=\mathop{\mathrm{lcm}}(1,\ldots,q_0)`$, and take $J=p_0+2h+q_0+2$. Because $m>J$, the first $m$ coefficients of the series $U/V_1$ equal those of $\bar F$. Each belongs to an alphabet of at most $b_0$ symbols. After degree $h$ these coefficients obey a fixed deterministic recurrence of order $g=\deg V_1\le h$, by multiplication by $V_1$ and its constant term one. Among $q_0+1$ consecutive states of length $g$ within these first $m$ positions, two must agree. The infinite series therefore has an eventually periodic tail of period at most $q_0$. If $g=0$ the denominator is already one. In either case $V_1\mid 1-X^{p_0}$ by coprimality. This argument permits poles of higher multiplicity in positive characteristic.

It follows from (2) that $(1-X^{p_0})\bar F=E_0(X)W(X^m)$ for $\deg E_0\le p_0+h<m$. For the *integer* polynomial $G=(1-X^{p_0})F$, arrange the coefficients in a matrix with entry $[X^{jm+i}]G$ in row $0\le i<m$, column $j\ge0$. It has rank one modulo $\ell$. Every integer entry has modulus at most $2B$, so all its two-rowed minors have modulus at most $8B^2<\ell$ and vanish over $\mathbb Q$. Rows with $i>p_0+h$ vanish even over the integers, by their entry bound. The first column is exactly the segment $E$ of $G$ through degree $J$, padded by zeros. Its constant coefficient is nonzero. The rank-one factorization now gives $G/E\in\mathbb Q[X^m]$. The same initial segment of the same integer polynomial works at every tested prime and order. Intersecting the polynomial subrings gives (1).

For signed coefficients, normalize $F(0)=1$. The assertion also holds at five and seven. Write $G_i=[X^i]G$ and $s_j=G_{jm}$. The modular identity gives $G_{jm+i}\equiv s_jG_i$ for $0\le i<m$. Both $s_j$ and every $G_i$ have absolute value at most two. At seven the two sides differ by at most six. At five, equality over the integers follows at once if the first column has no entry of absolute value two. Otherwise choose an index $u+hp_0<m$ with such an entry, where $0\le u<p_0$. Along the sequence $u,u+p_0,\ldots$ of indices less than $m$, the signed coefficients of $F$ attain both signs (a difference of absolute value two), and at the initial preceding negative index the coefficient is zero. In block $j$, summing the differences along this sequence gives
```math
 F_{jm+u+hp_0}\equiv F_{jm+u-p_0}+s_j F_{u+hp_0}\pmod 5.
```
Here subscripts denote coefficients and include the initial index at $h=-1$. If $s_j$ is nonzero modulo five, the three residues $F_{jm+u-p_0}$ and $F_{jm+u-p_0}\pm s_j$ must form the entire signed alphabet. Their sum forces $F_{jm+u-p_0}=0$ modulo five, whence $s_j=\pm1$ modulo five and as an integer. All products $s_jG_i$ are then in $[-2,2]$, including when $s_j=0$, so equality modulo five gives integer equality throughout every block. This proves the same lifting for bounded defect at all primes at least five.

If $M\ge\delta D$, the degree of $V$ is at most $1+1/\delta$, since $M>J\ge p_0$. Its coefficients are $[X^{jM}]G/F(0)$ and hence belong to a fixed finite set. The coefficients and degree of $E$ are bounded as well, so both polynomials range over finite lists. For any nontorsion algebraic unit $\alpha$ that is a root of $F$, either $E(\alpha)=0$ or $\beta=\alpha^M$ is a root of one of the fixed polynomials $V$. In the second case put $K=\mathbb Q(\beta)$, $t=[K(\alpha):K]\le M$ and $u=N_{K(\alpha)/K}\alpha$. Then $u^M=\beta^t$ and $h(u)=(t/M)h(\beta)\le h(\beta)$ for the absolute logarithmic height $h(\cdot)$. There are only finitely many such $u$ in the fixed field by Northcott finiteness. Since $\ln M(\alpha)=[K:\mathbb Q]h(u)$, there are only finitely many values, each strictly positive. This proves the uniform selection result.

## An inclusion-minimal collision and finitely many exceptional pairs

Let $F$ be a signed relation at the original prime multiplier, with nonempty support minimal under inclusion among supports of signed collisions. Remove any initial monomial so $F(0)=\pm1$. At the original widths $a\ge6$ there is a monic irreducible factor vanishing at the multiplier modulo the prime, with a nontorsion algebraic unit root $\alpha$. Every integral polynomial vanishing at $\alpha$ vanishes at the multiplier by reduction. [Transfer at the original prime](../2026-12-13/totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md)

Suppose a rotation of order $m>J$ has $1\le k_v\le k$ at an auxiliary prime $\ell\ge5$. Use (1) with this single order. If $E(\alpha)\ne0$, the minimal polynomial $U$ of $\alpha^m$ divides $V$. Then $U(X^m)$ is coprime to $1-X^{p_0}$ since its roots are nontorsion. Consequently $U(X^m)$ divides $F$. In the unique expansion
```math
                      F(X)=\sum_{r=0}^{m-1}X^r f_r(X^m)
```
each $f_r$ is divisible by $U$, by writing the quotient in the same way. Each nonempty residue class is therefore individually a signed collision. Minimality forces every exponent into class zero since the constant coefficient is nonzero. But a polynomial in $X^m$ has defect zero, contradicting $k_v>0$. Thus $E(\alpha)=0$ and the marked degree is at most $J$. Every conjugate of $\alpha$ has modulus less than two by the signed coefficient bound on $F$. There are only finitely many possible minimal polynomials of such bounded degree, since the coefficients are elementary symmetric functions of bounded roots. Their nontorsion measures have a positive gap, giving a positive fraction depending only on $k$.

Here is the complementary estimate for small orders. In a rotation of any order $m\ge2$ remove the minimum multiplicity on each orbit. The remaining polynomial has degree at most $(m-1)k$: each of the at most $k$ partially occupied levels contributes at most $m-1$ roots, summed over all orbits. The removed complete orbits give a polynomial in $X^m$ over the base field. Thus modulo $\ell$ all nonzero residue polynomials $f_r(Y)$ are multiples of one common polynomial, with quotients of degree at most $k-1$ since $(m-1)k<mk$. A nonzero signed $f_r$ stays nonzero in every characteristic.

For each such $r$ the equation $C f_r+D' f_0=0$ has a nonzero solution modulo $\ell$ in polynomials $C,D'$ of degree at most $k-1$. The integer coefficient matrix has $2k$ columns, integer entries of absolute value at most one, and every maximal minor of size $2k$ vanishes modulo $\ell$. Hadamard bounds their absolute values by $(2k)^k$. Thus at $\ell>(2k)^k$ the same system has a nonzero solution over the rationals. The argument also works if several distinct tested primes at this same order, each with defect at most $k$, have product exceeding $(2k)^k$. In that case require at least one positive defect. If the matrix has fewer rows than columns the rational relation exists automatically.

For each nonzero $f_r$, both $f_0/\gcd(f_r,f_0)$ and $f_r/\gcd(f_r,f_0)$ now have degree at most $k-1$. Let $U$ be the common monic gcd in $\mathbb Q[Y]$ of all nonzero $f_r$. The polynomial $f_0/U$ agrees up to scalar with the least common multiple of the quotients $f_0/\gcd(f_r,f_0)$, so has degree at most $(m-1)(k-1)$. It follows that every $f_r/U$ has degree at most $m(k-1)$ and
```math
            F=E(X)U(X^m),\qquad \deg E\le m^2(k-1)+m-1 .
```
If $U(\alpha^m)=0$, the same individual residue classes are signed collisions, forcing defect zero by minimality. Hence $E(\alpha)=0$. For $m\le J$ the displayed degree bound gives a fixed positive gap as above. Combined with the large-order result, all exceptional pairs at primes at least five with $1\le k_v\le k$ belong to the explicit finite rectangle $m\le J$, $5\le\ell\le(2k)^k$.

Zero defect is detected directly in every characteristic. The constant coefficient makes $\bar F(vX)/\bar F(X)=1$ when this ratio is constant. Every nonzero signed coefficient survives reduction. It follows that zero defect is equivalent to $m$ dividing every occupied exponent, independently of the prime.

## Losing one root under rotation

For $k_v=0$ the multiplicities are constant on each orbit and $\bar F=W(X^m)$. For $k_v=1$, remove the minimum multiplicity on each orbit. Exactly one partially occupied level of exactly one orbit is left, consisting of a single run of length $1\le t<m$. After normalizing $F(0)=1$ by changing the global sign if needed, the reduction is $G_0(X)W(X^m)$, with $W(0)=1$ and
```math
            G_0(X)=\prod_{j=0}^{t-1}(1-cv^j X),\qquad c\ne0 .
```
Since $t<m$, the coefficients $g_i$ of $G_0$ are signed residues. From
$(1-cX)G_0(vX)=(1-cv^tX)G_0(X)$ one obtains
```math
       g_i/g_{i-1}=c\,(v^{i-1}-v^t)/(v^i-1),\qquad 1\le i\le t .
```
In particular all coefficients are nonzero since $t<m$. At an odd prime these quotients belong to $`\{1,-1\}`$. As a function of $v^i$ the right side is a Möbius function. It is injective unless $v^{t+1}=1$. Hence $t\le2$ or $t=m-1$, with the ratios all equal to the same sign in the latter case. For $m>4$ the alternatives are disjoint. Thus the prefix block lifts to a signed polynomial of degree at most two or to $1+\epsilon X+\cdots+(\epsilon X)^{m-1}$, $\epsilon=\pm1$. Every block in the residue word is a scalar multiple of this prefix, and the scalars are signed by reading the coefficients at multiples of $m$. Reduction on $`\{-1,0,1\}`$ is injective at every odd prime, so this block factorization holds over the integers. When $k_v=0$ take the prefix one.

Multiplying by $1-X^2$, in the small-degree case the common prefix becomes $(1-X^2)G_0(X)$ of degree at most four, now using the signed lift. In the geometric case it becomes $1+\epsilon X$, with the extra factor $1-(\epsilon X)^m$ absorbed in the polynomial in $X^m$. Thus the same proof of (1) works with $J=4$, $p_0=2$ even at three, five and seven. The only possible nontorsion unit roots of this prefix are signed golden-ratio units and their inverses, by the quadratic formula.

There is an exact signed factorization before multiplication by $1-X^2$. If $\deg E\ge2$, the formula from any test gives $E=(1-X^2)G_0$ for a signed polynomial $G_0$ of degree at most two and constant term one. Cancelling gives $F=G_0 W(X^M)$. If $\deg E=1$, it equals $1+\epsilon X$ for $\epsilon=\pm1$, and $(1-\epsilon X)F=V(X^M)$. Evaluating at $X=\epsilon$ gives $V(\epsilon^M)=0$. Divide $V(Y)$ by $1-\epsilon^M Y$ to get
```math
      F=(1+\epsilon X+\cdots+(\epsilon X)^{M-1})W(X^M).
```
In both cases the prefix has degree less than $M$ and constant term one. Thus the coefficients of $W$ are the actual signed coefficients of $F$ at multiples of $M$.

If $D<3M$, then $\deg W\le2$. The only nontorsion unit roots of signed degree-at-most-two polynomials with nonzero endpoints are the golden ratio $\varphi=(1+\sqrt5)/2$, its negative and their inverses. Let $\alpha$ be a nontorsion root of $F$. Either $\alpha$ itself belongs to this list or $\beta=\alpha^M$ belongs to it. In the latter case put $t=[\mathbb Q(\alpha):\mathbb Q(\beta)]$ and take the relative norm $u$ as before. It is a nontorsion quadratic unit and satisfies $\ln M(u)=(t/M)\ln\varphi$. Any real quadratic unit with a conjugate of absolute value $z>1$ has either $z+1/z$ an integer at least three or $z-1/z$ an integer at least one. Thus $M(u)\ge\varphi$, forcing $t=M$. In particular $M(\alpha)=\varphi$ in both cases.

For a golden root, take the positions $0,2,4,\ldots$. The square of an exterior conjugate has modulus $\varphi^2>2$, so the largest term in a nonzero signed difference dominates all its predecessors. For $\alpha^M=\beta$, write each original position as $r+Mj$ with $0\le r<M$. In each residue class keep the positions where $j$ is even. A signed sum on those positions is a linear combination of $1,\alpha,\ldots,\alpha^{M-1}$ over $\mathbb Q(\beta)$. They are independent because $t=M$, and the same domination shows that each nonempty lane contributes a nonzero coefficient. Each lane keeps at least half its positions. This proves the stated count at the algebraic unit for every width. At a marked prime of original width $a\ge6$ every signed difference at the multiplier lifts to the marked factor, so this same set works modulo the original prime. [Exact transfer of signed differences](../2026-12-13/totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md)

The optimal number in this class can be computed exactly. Let $f(0)=0$ and $f(L)=\lfloor L/2\rfloor+1$ for $L\ge1$. On the first $L$ powers of a golden root the maximum size of a dissociated set is $f(L)$. It suffices to work at $\varphi$: conjugation preserves signed independence and changing the sign of the root only changes signs of coefficients. For the lower bound use $0$ and all positive odd indices less than $L$. Each newly added odd power dominates all its predecessors, since
```math
                1+\varphi+\varphi^3+\cdots+\varphi^{2s-1}=\varphi^{2s}
                         \qquad(s\ge1).
```
For the matching upper bound look at consecutive index gaps in a dissociated set. Two gaps of size one separated only by gaps of size two give a translated copy of $0,1,3,\ldots,2s+1,2s+2$, which violates this identity. Thus the number of gaps of size one is at most one more than the number of gaps of size at least three. A set of size $h\ge1$ consequently has span at least $2(h-1)-1$. Its span is at most $L-1$, giving $h\le f(L)$.

When $\alpha^M=\beta$ is golden, let $L_r$ count indices $0\le i<a$ congruent to $r$ modulo $M$. Independence of the relative power basis shows that a set is dissociated exactly when its intersection with every residue class is dissociated at $\beta$ in the quotient indices. Hence the exact optimum is $\sum_{r=0}^{M-1}f(L_r)$. This formula holds at the original marked prime by the same transfer. In particular the one-half constant is sharp as $a/M\to\infty$.

For loss exactly one the inclusion-minimal case works at **every odd prime and every order $m\ge2$**. The single-order proof that $t\le2$ or $t=m-1$ and that $F=G_0 W(X^m)$ does not require $m>4$; that threshold only separates the alternatives and identifies a common corrected prefix for several orders. Here $G_0$ is nonconstant. If $W$ were nonconstant, at least one factor would vanish at the original multiplier and its support would be properly contained in that of $F$. Indeed the support of $F$ is the disjoint union of copies of the prefix at the occupied multiples of $m$, and both factors have nonzero constant coefficients. Thus $W$ is constant by minimality. A geometric prefix has only torsion roots and cannot contain the nontorsion marked factor. The remaining prefix has degree at most two, so the marked root is golden. The exact optimum at every such original input is therefore $f(a)=\lfloor a/2\rfloor+1$.

For a finite input take $p=2^{89}-1$ and $x=249894768794950159677677870$. Here $a=6$, the order is at least $89$, and the relation $1+x-x^2=0$ is inclusion-minimal since a two-site relation on those exponents would imply order at most four. At the auxiliary prime eleven the two roots of $1+X-X^2$ are four and eight. Rotation by two loses exactly one of them. The optimum at the original prime is four, attained at $0,1,3,5$. This can be checked entirely with integers.

```python
from itertools import combinations

p = 2**89 - 1
x = 249894768794950159677677870
lucas = 4
for _ in range(87):
    lucas = (lucas**2 - 2) % p
assert lucas == 0
assert (x*x - x - 1) % p == 0
assert all(pow(x, j, p) != 1 for j in range(1, 89))

def dissociated(sites):
    sums = {0}
    for j in sites:
        shifted = {(s + pow(x, j, p)) % p for s in sums}
        if shifted & sums:
            return False
        sums |= shifted
    return True

assert dissociated([0, 1, 3, 5])
assert all(not dissociated(sites) for sites in combinations(range(6), 5))
```

For an infinite dense family take $M=q_1q_2$ for two distinct growing odd primes and
```math
 F=(1+X+\cdots+X^{M-1})(1-X^M-X^{2M}).
```
At any odd prime not dividing $M$, rotations of orders $q_1,q_2$ each lose exactly one root with multiplicity, since the rotated ratio is $(1-X)/(1-vX)$. Their orders together give $D=3M-1<3M$. At *every* auxiliary prime the first block alone has at least $\min(q_1,q_2)-1$ distinct geometric roots, because the prime-to-characteristic part of $M$ is at least that large. Thus at every prime these hosts have a growing number of distinct roots, while the preceding formula gives the exact optimum on their nontorsion factor.

In fact the golden factor $X^{2M}+X^M-1$ is irreducible. Let $\beta$ be the positive root of $Y^2+Y-1$, so $M(\beta)$ is the golden ratio. For $\alpha^M=\beta$, the norm argument above gives $\ln M(u)=(t/M)\ln M(\beta)$, since the nontorsion unit $u$ in the quadratic field generates that field. The quadratic lower bound forces $t=M$. Thus the marked factor itself has at least the prime-to-characteristic part of $M$ in distinct residue roots at every prime. This is a restriction on every integer host of this factor.

## A reciprocal family at which every prime has many roots

Put $A(Y)=Y^4-Y^3-Y^2-Y+1$. For every odd $M$, the polynomial $P=A(X^M)$ is irreducible and reciprocal. Its Mahler measure equals the largest root $\beta$ of $A$, where $1<\beta<2$. To see this, write $Y^{-2}A(Y)=Z^2-Z-3$ with $Z=Y+Y^{-1}$. One trace root is $y_0=(1+\sqrt{13})/2>2$ and the other lies in $(-2,2)$. The element $Z^2-4$ is negative at the second real embedding of the trace field, so is not a square there. This proves degree four. There is one positive root outside the unit circle, its positive inverse, and a conjugate pair on the circle. The inequality $y_0<5/2$ gives $\beta<2$.

The elementary minimum in degree four makes the factorization argument effective. For any reciprocal quartic unit with real conjugates $\rho>1,\rho^{-1}$ and a nonreal conjugate pair on the unit circle, put $y=\rho+\rho^{-1}$ and let $z\in(-2,2)$ be the other trace. The trace polynomial is monic quadratic integral. Its value at two is a negative integer, and $y+z$ is a positive integer. Hence

```math
                 1\le(y-2)(2-z)\le(y-2)(1+y).
```

This forces $y\ge y_0$ and $\rho\ge\beta$. Now take $\alpha^M=\beta$, $t=[\mathbb Q(\alpha):\mathbb Q(\beta)]$, and the relative norm $u$. At the two real places of $\mathbb Q(\beta)$, its values are $\rho=\beta^{t/M}$ and $\rho^{-1}$, since $u^M=\beta^t$ and $M$ is odd. Its other two values have modulus one and are nonreal, since a conjugate equal to $\pm1$ would make $u$ torsion. These four values are distinct and closed under inversion, so $u$ is a reciprocal quartic of the indicated type. The preceding minimum gives $t\ge M$. This proves the irreducibility of $P$.

Take $M=q_1q_2$ as above and use the dense signed collision polynomial $F=(1+X+\cdots+X^{M-1})P$ of degree $5M-1$. The rotations of orders $q_1,q_2$ each lose exactly one root, and the least common multiple is $M$. At every auxiliary prime $\ell$, one nonzero root of $\bar A$ already gives at least the prime-to-$`\ell`$ part of $M$ in distinct geometric roots of $\bar P$, hence at least $\min(q_1,q_2)$. Thus even changing the signed host of this reciprocal factor cannot give a bounded number of roots. Here the exact measure is $\beta$. In fact at least **two thirds** of the original positions can be kept. In each residue class $r$ modulo $M$ retain $r+Mj$ when $j$ is zero or one modulo three. At the exterior root $\beta$, the sum of the moduli of earlier retained terms divided by that of the last one is at most
```math
                    \frac{\beta^{-1}+\beta^{-3}}{1-\beta^{-3}}<1.
```
The strict inequality is $\beta^3-\beta^2-2>0$, which follows from $A(12/7)=-131/2401<0$ and $(12/7)^3-(12/7)^2-2>0$. In each lane the largest term dominates, and the independence of $1,\alpha,\ldots,\alpha^{M-1}$ over $\mathbb Q(\beta)$ combines the lanes. Each initial segment of a lane retains at least two thirds of its positions. The same exact transfer gives this fraction at the marked prime.

These examples occur at the original prime widths. For each fixed $M$, infinitely many primes $p$ divide some value $P(n)$: evaluating at large multiples of any proposed finite set of primes gives absolute values greater than one coprime to the set, since $P(0)=1$. At such a prime a marked root $x$ has order $j$ satisfying $p\le |\mathrm{Res}(P,X^j-1)|\le 2^{4M}\beta^j$. Since $\beta<2$, for all sufficiently large such $p$ this implies $j\ge\lceil\log_2p\rceil$. The full width eventually contains the support of $F$. The same prime-divisor and resultant argument applies to the golden factors, using degree $2M$, measure $\varphi<2$ and constant term $-1$. Consequently the sharp one-half limit above occurs at eligible prime inputs.

A single rotation of bounded order gives no general gap by this argument. For example $F_0(X^m)$ has zero defect at order $m$ for every signed input $F_0$ at characteristics prime to $m$. The estimate uses the order information, or the combined orders, together with the small defect.
