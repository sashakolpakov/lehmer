# Constant terms of two short blocks separated by a power

At a prime $p$ put $n=\lceil\log_2p\rceil$, $r=\lceil\log_2n\rceil$. Fix one integer $K\ge3$ and set

~~~math
                    B=r^3,\qquad m=KB+r+1.
~~~

Take $x\in\mathbb F_p^\times$ of order at least $n$. At each width $2\le j\le r$ consider all pairs $A,C\in\mathbb Z[T]$ of degree below $j$ satisfying

~~~math
 \max(\|A\|_1,\|C\|_1)^j\le 2^B,\qquad A(x)=x^m C(x)\ne0,             \tag{1}
~~~

where $`\|A\|_1`$ sums absolute coefficients. The two blocks occupy positions $0,\ldots,j-1$ and $m,\ldots,m+j-1$. The coefficients may be signed. There is no preliminary test for a short relation at $x$.

**One missing parity pattern.** For each $i=0,\ldots,j-1$ ask for a pair in (1) with

~~~math
       C(T)\equiv T^i\pmod 2,\qquad
       A(0)\equiv\mathbf1_{i=j-1}\pmod 2.                              \tag{2}
~~~

The first congruence is coefficientwise. The second uses just the constant term of the other block.

**Theorem.** For each fixed $K\ge3$ the following assertions are equivalent.

1. Every nontorsion algebraic unit $\alpha$ satisfies $\ln M(\alpha)\ge (\ln2)/K$.
2. At every sufficiently large prime, for every indicated $x$ and every $2\le j\le r$, at least one of the $j$ patterns (2) is missing.
3. Assertion 2 holds on a set of primes of relative natural density one.

The missing index may depend on $p,x,j$. Equality in the measure bound is allowed. Even in assertion 3 one can restrict to $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. The existence of a fixed $K$ passing this test is equivalent to uniform exponential growth of the ordinary binary subset sums. It remains open.

There are also two tests using fewer pairs. At the same prime and multiplier, consider the vectors $(A(0),C(0))$ in $\mathbb Z^2$ from (1) over **all** the widths. It suffices to show that these vectors lie on one line through zero. An alternative is to exclude one [prescribed pattern on four coefficients](#one-pair-read-in-both-directions) when the same pair works at $x$ and $x^{-1}$. Each test is equivalent to a positive gap when $K$ may be chosen. The exact threshold above uses all $j$ rows.

The [separated binary blocks](one-nonzero-common-difference-between-two-separated-binary-blocks.md) ask for a nonzero common difference at ordinary binary width. Here the blocks are much shorter, and the larger digit range allows all the parity patterns to be forced by one small unit. The product of the width and the number of bits used to bound a coefficient is at most $B$ up to integer rounding.

## Two independent constant terms force a small unit

Suppose two pairs $(A_i,C_i)$ at widths $j_i$ give nonproportional constant-term vectors. Put $j=\max(j_1,j_2)$. Then

~~~math
       G=A_1 C_2-A_2 C_1,\qquad G(0)\ne0,\qquad G(x)=0.
~~~

In fact only $G\ne0$ is needed. We have $\deg G\le2j-2$ and $`\|G\|_1\le2^{2B+1}<p`$ for large $p$. Its content is prime to $p$. Some primitive irreducible factor $P$ with positive leading coefficient satisfies $P(x)=0$ in the prime field. Write $d=\deg P$, $H=\ln M(P)$ and let $\alpha$ be any root of $P$. There is no monicity assumption. We have $d\le2j-2$ and $`M(P)\le M(G)\le\|G\|_1`$ by multiplicativity and the unit-circle bound.

Every pair $(A,C)$ in (1) at this $x$ satisfies

~~~math
                  A(\alpha)=\alpha^m C(\alpha)\ne0.                    \tag{3}
~~~

Indeed $F=A-T^m C$ has degree at most $m+r-1$, coefficient one-norm at most $2^{B+1}$ and a common root modulo $p$ with $P$. A nonzero resultant would be divisible by $p$ but would satisfy

~~~math
 \log_2|\mathop{\mathrm{Res}}(P,F)|
     \le(m+r-1)(2B+1)+d(B+1)=O_K(r^6)<\log_2 p.
~~~

The estimate follows from the product over roots, including the leading coefficient of $P$. Hence $P$ divides $F$. If either side in (3) were zero, $P$ would divide $A$ or $C$ over the integers by Gauss's lemma, contrary to (1). Here $P\ne T$ since $x\ne0$.

For a pair of width $j$, put $`D=\max(\|A\|_1,\|C\|_1)`$. The height inequality in the needed normalization is

~~~math
                  (m-j+1)H\le d\ln D\le (d/j)B\ln2.                    \tag{4}
~~~

For completeness take the usual real absolute value and the prime absolute values normalized by $|\ell|_\ell=1/\ell$. At each place $v$ use all $d$ roots $z$ in an algebraic closure of the completion. By (3),

~~~math
 \max(|A(z)|_v,|C(z)|_v)
     =|C(z)|_v\max(1,|z|_v)^m
     \le D_v\max(1,|z|_v)^{j-1},
~~~

where $D_v=D$ at infinity and $D_v=1$ at finite places. The product of $|C(z)|_v$ over all roots and places is one by the product formula for the nonzero rational norm of $C(\alpha)$. The corresponding product of $\max(1,|z|_v)$ is $M(P)$. Indeed if the leading coefficient is $a$, the finite-place product at $\ell$ is $1/|a|_\ell$ by primitivity and multiplicativity of the maximum coefficient norm over the $\ell$-adic field. The latter follows by normalizing each factor to maximum norm one and multiplying the nonzero reductions. The factor $a$ contributed by the finite places gives precisely the leading coefficient in $M(P)$. Multiplication proves (4).

Since $m-j+1>KB$ and $d<2j$, we have $H<2(\ln2)/K<\ln2$. Both the leading coefficient and the absolute constant coefficient of $P$ are positive integers bounded by $M(P)$, hence both are one. Thus $\alpha$ is a unit. A cyclotomic factor of index $s$ would require $s\ge n$ since $x^s=1$, whereas $\varphi(s)\ge\sqrt{s/2}>2r$ for large $n$. The totient inequality follows by multiplying the prime-power factors of $\varphi(s)^2/s$, each at least one except possibly $1/2$ from the prime two. This proves the small-unit conclusion for two independent constant terms.

## The exact threshold from all the rows

If every pattern (2) occurs at one width $j$, the rows $0,j-1$ give independent constant-term vectors already modulo two. Apply the preceding construction. The $j$ coefficient vectors of the $C$ polynomials form a basis over $\mathbb Q$ since their determinant is odd. From (3),

~~~math
   \alpha^m V\subseteq V,\qquad
   V=\mathop{\mathrm{span}}_{\mathbb Q}(1,\alpha,\ldots,\alpha^{j-1}).
~~~

This forces $d\le j$. Otherwise write $\alpha^m=R(\alpha)$ for $\deg R<j$. Its degree $s$ must be positive since a rational power value of an algebraic unit is a rational unit, and $\alpha$ is nontorsion. Multiplying by $\alpha^{j-s}\in V$ gives a polynomial of degree exactly $j$ in $\alpha$ belonging to $V$, contradicting $d>j$. Consequently (4) gives $H<(\ln2)/K$ strictly. This proves assertion 1 implies assertion 2, which immediately implies assertion 3.

## Why a fixed small unit realizes every row

Suppose $0<H=\ln M(\alpha)<(\ln2)/K$ for a fixed nontorsion unit of degree $d\ge2$. Use its integral power basis in $\mathbb Z[\alpha]$ and let $M$ be the integer matrix of multiplication by $\alpha$ in this basis. Its determinant is $\pm1$. The following bound on short integer solutions is useful for the parity requirement.

For each $m\ge1$ there are $d$ linearly independent integer pairs $(a,c)$ with

~~~math
       a=M^m c,\qquad
       \max(\|a\|_1,\|c\|_1)\le C_\alpha e^{mH/d}.                     \tag{5}
~~~

Indeed take coefficient vectors $`u,v\in\{0,\ldots,S\}^d`$ and form $u(\alpha)-\alpha^m v(\alpha)$, reading the vectors as polynomials. In each conjugate coordinate $z$, divide by $\max(1,|z|)^m$. The images lie in a ball of radius $2S D_\alpha$ in the maximum norm, where $D_\alpha=\max_z\sum_{i<d}|z|^i$. Distinct images are separated by at least $e^{-mH/d}$, since the product of the unscaled absolute differences over the embeddings is a nonzero absolute integer norm. Counting conjugate pairs as two real dimensions, disjoint balls of half this separation bound the number of images by

~~~math
                       (1+4S D_\alpha e^{mH/d})^d.
~~~

Take $S=\lceil(2+4D_\alpha)e^{mH/d}\rceil$. This count is less than $(S+1)^{2d}$. Subtracting two colliding pairs gives $(a,c)$ with $a=M^m c$ and $c\ne0$. Apply $M^i$ to both vectors for $0\le i<d$. The resulting second vectors are independent because multiplication by the nonzero element $c(\alpha)$ is invertible over the field. The finitely many matrices $M^i$ only change the constant in (5).

Every prescribed class of $c$ modulo two can be attained in (5) after increasing $C_\alpha$. Start at any integral pair $(M^m c_0,c_0)$ with this class. Express it in the real basis of the graph given by (5). Subtract the nearest even integer multiple of each basis vector in those coordinates. The coefficients left over have magnitude at most one, and subtraction preserves the class. This argument needs no assertion that the short pairs form an integral basis.

Take arbitrarily large $r$ divisible by the order of $M$ modulo two. Then $m=Kr^3+r+1$ gives $M^m\equiv M\pmod 2$. For each $i=0,\ldots,d-1$ choose $c\equiv e_i$ as above. The constant coordinate of $a$ is even for $i<d-1$ and odd for $i=d-1$, since the minimal polynomial is monic with constant coefficient $\pm1$. Also

~~~math
        d\ln(C_\alpha e^{mH/d})=mH+O_\alpha(1)\lt B\ln 2
~~~

for all sufficiently large such $r$. Thus the coefficients obey (1) at width $d$ and have exactly the residues (2). At any reduction of $\alpha$ the values remain nonzero for large $p$. Indeed $c(\alpha)\ne0$ by the power basis and the nonzero parity, and its log absolute norm is at most $B\ln 2+(d-1)H<\ln p$. The same bound applies to $a(\alpha)$.

For clarity about the prime quantifier, take the dyad $2^{n-1}<p<2^n$ with $n=2^r$ along this subsequence. It has the required values of $n,r$. At a positive proportion of primes in each sufficiently late dyad, $\alpha$ has a reduction of order in $(\sqrt p,(p-1)/2]$. One can use the [fixed-field count (3)](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) with the extension adjoining a square root, relative degree at most two and $2H<1$. These proportions may depend on $\alpha$. A set of primes of relative natural density one omits only a vanishing fraction in each such dyad by the prime number theorem. Hence all $d$ patterns occur together at tested primes, contradicting assertion 3. No assumption on the degrees of powers of $\alpha$ is needed.

This also proves the claimed sufficiency of the collinearity test. In the other direction, a gap $H\ge h_0>0$ rules out two nonproportional vectors as soon as $2(\ln2)/K\le h_0$ by (4). The [all-prime inverse estimate (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) turns any positive gap into ordinary uniform exponential growth. Conversely the reductions of a fixed unit have at most $(2n+1)^d e^{(n-1)H}$ ordinary endpoints by the [same norm packing](one-nonzero-common-difference-between-two-separated-binary-blocks.md#what-a-single-witness-forces-across-primes), so uniform growth forces a positive gap.

## One pair read in both directions

An alternative sufficient test is to exclude a **single** pair satisfying (1) simultaneously at $x$ and $x^{-1}$ with the four corner parities

~~~math
            (A_0,A_{j-1},C_0,C_{j-1})\equiv(1,0,1,1)\pmod2.             \tag{6}
~~~

Here the subscripts are coefficients, including zeros at the high end. If the pair exists, $`C^*,A^*`$ with $`F^*(T)=T^{j-1}F(T^{-1})`$ form a second pair at $x$, by the equality at $x^{-1}$. The two constant-term vectors are independent modulo two by (6). Thus a positive gap excludes this configuration for all sufficiently large fixed $K$.

Conversely, exclusion on a density-one set for one $K$ forces $H\ge(\ln2)/K$ for all nontorsion units. Indeed a smaller unit must be reciprocal by [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169), since $2^{1/3}$ is less than the plastic number. Its degree is at least three. A reciprocal quadratic nontorsion unit has integral trace of absolute value at least three and measure at least $(3+\sqrt5)/2$. Write its monic minimal polynomial as $T^d+\sum_{i<d}P_iT^i$. In the construction (5) now prescribe

~~~math
                C(T)\equiv1+T^{d-1}+P_{d-1}T^{d-2}\pmod2.
~~~

On the same dyads $A$ is congruent modulo two to the remainder of $TC$ modulo the minimal polynomial. Its constant coefficient is odd and the coefficient of $T^{d-1}$ is even, giving (6). Reciprocity sends (3) to the equality at $\alpha^{-1}$ as well. Both block values at the inverse reduction remain nonzero by the same norm bound because inversion permutes the conjugates. This proves the sufficient test, also on the restricted order interval.
