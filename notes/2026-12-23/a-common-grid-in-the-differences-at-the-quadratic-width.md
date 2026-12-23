# A common grid in the differences at the quadratic width

## All the small fractions on one step

Use the [two finite tests (1)](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#one-common-nonzero-difference). Thus $p$ has $d^3$ bits, $x$ has order at least $d^3$, and the tests supply an algebraic unit $\alpha$ with minimal polynomial $P$, degree $r\le d$ and log Mahler measure $`0<H\le0.60`$. Reduction sends $\alpha$ to $x$. Write

~~~math
    A_m=\sum_{j=0}^{m-1}\{0,x^j\},\qquad
    D_m=A_m-A_m,\qquad m=d^2 .
~~~

Here $`J D_m`$ denotes $J$ sums, with additive digits between $-J$ and $J$.

There are absolute constants $c,C>0$. Use $J=5$ in general, $J=3$ if $H\le0.20$, or $J=1$ if $H\ln d\le c$. The [variation estimate](two-copies-for-the-quadratic-grid-by-variation-in-the-covering-argument.md#the-assertion-for-the-binary-sums) also gives $J=2$ for $H\le0.17$. The [tensor estimate](all-integer-patterns-on-one-step-at-the-full-logarithmic-height.md#applying-the-covering-bound-to-the-common-grid) gives (1) with $J=1$ for all $H\le0.01$ without asserting the translation in the next paragraph. For every integer $1\le R\le 2^{\lfloor d^2/2\rfloor}$ there is a set $W$ of residues containing zero with

~~~math
 \boxed{\begin{aligned}
      \ln |W| &\ge mH-r\ln R-Cr\ln(2d),
      \\ \sum_{w\in W}\sum_{i=0}^{r-1} b_{w,i} x^i w
                 &\in J D_m
       \quad \text{for every integer array with }
          \sum_{w,i}|b_{w,i}|\le R .
 \end{aligned}}                                                        \tag{1}
~~~

This holds for every sufficiently large $d$. The array can be chosen after fixing $W$. In the case $H\ln d\le c$ there is a **single** $`y\in A_m`$ such that the entire family in (1) lies in $`A_m-y`$. The [same translate survives prescribed bits](#prescribing-bits-after-the-grid-is-fixed). In particular every nonzero $w\in W$ works as the **same** step for every numerator and denominator through $R$. For such a nonzero $w$ the grid

~~~math
            \left\{ w\sum_{i=0}^{r-1} b_i x^i:
                           0\le b_i\le\lfloor R/r\rfloor\right\}
                      \subseteq J D_m                                \tag{2}
~~~

is proper, meaning its displayed parameters give distinct elements. One can obtain a proper grid with log cardinality at least $mH-O(r\ln(2d))$, whereas $`\ln |J D_m|\le mH+O(r\ln(2d))`$.

Indeed choose $R$ by rounding down $\exp(mH/r-(C+2)\ln(2d))$. This is larger than $r$ eventually by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), also using finiteness at bounded degree and measure. Since $r\ge2$ and $H\le0.60$, this choice is within the search limit for large $d$. The upper bound is norm packing with digits through $J$ in absolute value.

There is an upper bound for any such $W$, even if we only ask that $`w,Rw\in J D_m`$ for every $w\in W$,

~~~math
                \ln |W|\le (mH-r\ln R)_+ + O(r\ln(2d)) .             \tag{3}
~~~

Thus the exponential scale in (1) simultaneously governs the whole construction. A uniform extension to $\ln R\gg d$ in the binary case remains open.

## A short multiplier between two relation lattices

Work first in characteristic zero. We construct a multiple $Q=P A$, both $Q$ and $A$ monic integral with unit constant terms. There will be a nonzero integral polynomial $G$ such that

~~~math
       A\mid G,\qquad P\nmid G,\qquad
       \deg G\lt D=\deg Q,\qquad
       \ln\|G\|_1\ll\ln(2r),\qquad DH\ll r\ln(2r).                  \tag{4}
~~~

Multiplication by $G$ sends congruences modulo $P$ to congruences modulo $Q$. The benefit is that the second lattice allows rounding in a fixed range of digits, while all small steps can be chosen in the original $r$ dimensions.

For the first two choices of alphabet here are the widths used below. Write $L=\ln(2r)$. With a sufficiently large absolute $`C_0`$ take

~~~math
 \begin{array}{c|c|c}
 J&\lambda&M\\ \hline
 5&0.61&\lceil C_0rL/H\rceil
 \\ 3&0.21&\lceil C_0rL/H\rceil .
 \end{array}
~~~

In these two cases the construction in characteristic zero works at every $`m\ge C_1rL/H`$ for sufficiently large absolute $`C_1`$. The single-copy case will use a separate choice of multiple below.

We use $H^{-1}\ll L^3$ by the same degree bound as above.

For a polynomial $B$ let $`T_B(j)`$ be the integer lattice of its multiples fitting in length $j$. Write $`H_B=\ln M(B)`$, where $M(B)$ denotes Mahler measure, and

~~~math
        E_B(v)=\ln\det T_B(v+\deg B)-vH_B \qquad(v\ge0)
~~~

with covolumes in the lattice span. This excess is nonnegative and nondecreasing by Jensen and Parseval on orthogonalized monic shifts. At $j$ from $M$ to $2M+1$, the [Vandermonde bound](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer) gives

~~~math
           E_P(j-r)\le rH+(r/2)\ln j\ll rL .
~~~

Use the greatest-rank minimizer among sublattices $`U\subseteq T_P(j)`$ of

~~~math
              \ln\det U+\lambda(j-\mathop{\mathrm{rank}}U).
~~~

If its codimension is $k$, comparison with the whole lattice gives

~~~math
                   (\lambda-H)(k-r)\le E_P(j-r) .                    \tag{5}
~~~

Indeed each nonzero leading coefficient in an integer echelon basis has modulus at least one, so each orthogonalization length is at least $e^H$ by Jensen and Parseval. In each case we may ensure $k\le M/4$ by the choice of $`C_0`$ since the displayed Vandermonde bound grows only logarithmically in $`C_0`$.

The [consecutive width argument](../2026-12-21/the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) shows that the codimension cannot increase. At some $`M\le j<2M`$ the codimensions at $j,j+1$ agree, say at $D$. The upper minimizer is then $`T_Q(j+1)`$ for a primitive integral multiple $Q$ of $P$ of degree $D$ with nonzero constant term. The lower one is $`T_Q(j)`$ by nesting, rank and saturation. Comparison with the zero lattice shows $`H_Q\le\lambda<\ln 2`$, giving unit endpoints with the monic sign. Writing $v=j-D$ and $a=D-r$, comparison with $`T_P(j)`$ gives

~~~math
           E_Q(v)+vH_A+(\lambda-H)a\le E_P(j-r)\ll rL .             \tag{6}
~~~

In particular $DH\ll rL$. Also $`H_A<H`$ by choosing $`C_0`$ sufficiently large. Indeed $v\ge3M/4$ and the upper bound in (6) is at most $`C_2(1+\ln C_0)rL`$ for absolute $`C_2`$. Thus $P\nmid A$ even if $H$ is small. Padding the lower minimizer with a zero and comparing at the upper width shows that the log determinant increment from $`T_Q(j)`$ to $`T_Q(j+1)`$ is at most $\lambda$.

Every rank-$`s`$ sublattice of the dual of $`T_Q(j)`$ in its span has determinant at least $e^{-\lambda s}$ by minimality, testing the primitive kernel of the dual sublattice. This bound persists at every greater width. Each later quotient on adjoining a new shift has length at most $e^\lambda$ by shifting the preceding approximation. Project a dual sublattice onto the preceding relation span and bound separately its projection into the old dual and its kernel in the rank-one quotient dual, as in the [persistence argument](the-doubling-cost-at-all-later-widths-and-alphabets.md#the-same-multiple-works-at-all-later-lengths).

For these two choices of $J$ we have $D\ll rL$ by (5). We claim

~~~math
                            E_A(r)\ll rL .                           \tag{7}
~~~

Use the [potential comparison (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at the common width $v$ in (6), making $`C_0`$ large enough that $`v\ge K_0D`$. In its notation $`L_P,L_Q\ll rL`$ by the excess bounds, and $`f_A=f_Q-f_P`$. If $A$ is nonconstant, test at the maximizing density $`\nu_A`$. This gives

~~~math
 E_A(r)\le E_A(v)\le L_A\le-\int\nu_A f_A
            \le 2\sqrt{L_A}(\sqrt{L_P}+\sqrt{L_Q})+3(L_P+L_Q) .
~~~

Absorption proves (7), also immediate when $A=1$. No assumption on the factors of $A$ was used.

For $J=1$ use the [longer width construction (2)–(3)](a-longer-starting-width-for-doubling-at-small-measure.md#a-stable-recurrence-for-arbitrary-rates-tending-to-zero) with $T=(\ln r)^{3/4}$, $\lambda=2H$. Here $H\to0$ by $H\ln d\le c$, so $r\to\infty$. The lower condition on $T$ holds since $\sqrt{H\ln r\ln\ln r}=o(T)$. We have the same dual and increment bounds at some $r e^T\le j\le3r e^T$, with $D=r+o(r)$ and $A$ cyclotomic or a product of cyclotomic factors. Estimate (7) follows from the [bound on the extra factor preceding (6)](a-longer-starting-width-for-doubling-at-small-measure.md#estimating-the-extra-degree). Indeed if $`P(X)=P_0(X^e)`$ with $e$ maximal then the construction uses $`A(X)=A_0(X^e)`$ with $`E_{A_0}(r/e)\ll (r/e)\ln r`$. Splitting shifts by their residue modulo $e$ gives $`E_A(r)=e E_{A_0}(r/e)`$.

In all cases the first $r$ shifts of $A$ span an integral lattice of rank $r$ and log determinant $`rH_A+E_A(r)\ll rL`$ in dimension $D$. By Minkowski applied in its span there is a nonzero member $G$ of Euclidean norm at most $2\sqrt r\exp(O(L))$, and hence coefficient one-norm at most $\exp(O(L))$. In each construction $P\nmid A$ and $G/A$ has degree strictly below $r$. Hence $P\nmid G$, proving (4).

## Integer filling in the auxiliary lattice

Let $`V_{B,n}`$ be the matrix with columns $1,X,\ldots,X^{n-1}$ in power coordinates modulo a monic polynomial $B$. Put $`V=V_{Q,m}`$. We need the integer points of

~~~math
                 V[-\epsilon,\epsilon]^m,\qquad
     \epsilon=\begin{cases}
       1/10 & J=3,5,
       \\ 1/(12\sqrt m) & J=1 .
     \end{cases}                                                       \tag{8}
~~~

For $J=3,5$ each such point has a representation by digits $-J$ through $J$. Indeed choose a real preimage in the box and an arbitrary integral preimage, available by the first $D$ columns. The difference belongs to the span of $`T_Q(m)`$. By the [central section bound used for (5)](the-doubling-cost-at-all-later-widths-and-alphabets.md#filling-the-inner-digit-box-for-five-or-more-copies) with the above dual estimate, the covering radius of this lattice in sup norm is at most $\pi e^\lambda$. This bound uses the dual determinant estimate alone. Adjust the integral preimage by a lattice vector. The resulting integer coordinates are bounded absolutely by $`\pi e^\lambda+1/10<J+1`$ with the corresponding $\lambda$ from the table.

For $J=1$ apply the [pointwise binary filling theorem (1)–(3)](a-central-ellipsoid-of-binary-differences-by-opposite-fourier-slices.md#pointwise-filling-in-the-binary-sumset). Its width condition holds since $m=d^2$, $D=r+o(r)\le1.05d$ eventually and $j\ll r\exp((\ln r)^{3/4})$, so $j\ln m=o(m)$. Its small parameter condition holds since $\lambda\ln m\le4c$. Every real vector in the box in (8) has Euclidean norm at most $1/12$. Therefore its image has norm at most $1/12$ after applying $(VV^{\mathsf T})^{-1/2}$ since the normalized matrix has orthonormal rows. Thus there is one integral $`y_Q\in V\{0,1\}^m`$ such that the translate by $`y_Q`$ of **all** the lattice points in (8) lies in $`V\{0,1\}^m`$.

## Constructing all steps and all their combinations

Put $n=m-D-r$, so $n\ge r$ in the stated ranges. The centered zonotope

~~~math
                Z=V_{P,n}[-1/2,1/2]^n\subseteq\mathbb R^r
~~~

has volume at least $\exp((n-r)H)$. Here $`|Z|`$ denotes volume. Indeed its volume is the sum of absolute maximal minors by the zonotope volume formula. This is at least their Euclidean norm, which is $`\det T_P(n)`$ by Cauchy–Binet and the [power basis identity](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer). Apply Jensen on the shifts.

Set $`\delta=\epsilon/(R\|G\|_1)`$. Some translate of $\delta Z$ contains at least $`\delta^r |Z|`$ lattice points by averaging over a unit cell. Subtract a fixed such point. This gives a set $U$ containing zero of integer points in $`V_{P,n}[-\delta,\delta]^n`$ with

~~~math
              \ln|U|\ge(n-r)H-r\ln(R\|G\|_1/\epsilon)
                    \ge mH-r\ln R-O(r\ln(2m)).                       \tag{9}
~~~

Here $D H\ll rL$ and $`\ln\|G\|_1\ll L`$ are essential. The dimension in the power of $\delta$ is $r$, even when there are extra roots in $Q$.

For each $u\in U$ let $`f_u`$ be its integral power basis representative of degree below $r$, and choose a real representative $`h_u`$ of length $n$ with coefficients bounded in absolute value by $\delta$. The elements $`w_u=G(\alpha)f_u(\alpha)`$ are distinct because $P\nmid G$. For each $`i<r`$ we have

~~~math
                   X^i G f_u\equiv X^i G h_u\pmod Q ,
~~~

since the difference $`f_u-h_u`$ is a real multiple of $P$ and $A$ divides $G$. The right side has degree below $m$ and coefficient supremum at most $`\delta\|G\|_1`$. Every integer combination of these right sides with one-norm of the weights at most $R$ therefore has coefficients bounded by $\epsilon$. Its image modulo $Q$ is integral by the left sides. The filling in (8) applies simultaneously. Reducing modulo $P$ proves (1) in characteristic zero, including the fixed translation in the binary case.

## Returning to the prime cycle

Reduce the steps at $\alpha$ to $x$. Each step belongs to the signed digit set of width $m$ with digits bounded by $J$ by (1) for a single coefficient. No two such values merge by the norm bound $`mH+r\ln(2Jm)<\ln p`$ for nonzero differences. The lower bound and all simultaneous representations thus survive. For the translated binary assertion take $y$ the reduction of $`y_Q`$ first modulo $P$ and then at $x$.

To prove properness in (2), cancel the nonzero step in the prime field. A nonzero difference polynomial of degree below $r$ cannot vanish at $\alpha$, and its log absolute norm is at most $`rH+r\ln R<\ln p`$ by the height cutoff. It cannot vanish at $x$ either.

Finally, if $`w,Rw\in J D_m`$, then their lifts satisfy the same relation since $`mH+r\ln(Jm(1+R))<\ln p`$ for large $d$. Thus the lifted $w$ has absolute value at every embedding $\sigma$ at most

~~~math
                  \frac{Jm}R \max(1,|\sigma\alpha|^m).
~~~

Multiply the coordinate at this embedding by $`\exp(mH/r)/\max(1,|\sigma\alpha|^m)`$. The factors over all embeddings multiply to one. Distinct points remain separated by at least one in some embedding by integrality of the norm of their difference. Packing products of real intervals and complex disks of radius $1/2$ gives

~~~math
                   |W|\le\left(1+\frac{2Jm\exp(mH/r)}R\right)^r ,
~~~

which proves (3).

## Prescribing bits after the grid is fixed

In the case $H\ln d\le c$ fix the translate $y$ above. For a sufficiently small absolute $`c_1>0`$ we can prescribe **any** $`b\le c_1/\sqrt H`$ binary digits, at any positions, and still realize every member of the translated family in (1). If all positions lie in the middle half, we can take $`b\le c_1/H`$. Each translated target then has at least

~~~math
                   2^{m-b}\exp\big(-(1+o(1))mH\big)                 \tag{10}
~~~

representing words with the chosen bits. The positions and values can differ for each target.

Indeed the proof above supplies for each target an integral lift modulo $Q$ within normalized distance $0.85$ of the binary mean. In the [estimate with prescribed bits (7)](a-central-ellipsoid-of-binary-differences-by-opposite-fourier-slices.md#a-uniform-estimate-with-prescribed-bits) the parameter is $\eta=2H+j/m\sim 2H$, since $j\le 3r\exp((\ln r)^{3/4})$, $m=d^2$, $r\le d$ and $1/H\ll\ln^3(2r)$. In particular $1/\eta=o(m^{1/4})$. The pointwise estimate gives conditional probability at least an absolute constant times $`L_0`$ in either case by taking $`c_1`$ sufficiently small.

To bound $`L_0`$ from below, the integral $`I_0`$ there is at least $\exp(-O(D))$. On the cube of radius $1/4$ the product of cosines dominates $`\exp(-C_2\|z\|^2)`$ for a sufficiently large absolute $`C_2`$. This Gaussian on the $D$-dimensional section puts at least half its mass in the cube by the leverage bound, Gaussian tails and the union bound. Its full integral is $`(\pi/C_2)^{D/2}`$. The denominator of $`L_0`$ is $`\det T_Q(m)`$. At the stable width $j$, comparison with $`T_P(j)`$ as in (6) gives $`E_Q(j-D)\ll r\ln(2r)`$ and $`H_Q=H`$ since the extra factors are cyclotomic. If a pure substitution of order $e$ was removed, use this comparison on each residue at the width before substitution and add the $e$ log determinants at the restored width. By shifting the last orthogonalization trial, successive increments in $`E_Q`$ cannot increase. Thus

~~~math
       E_Q(m-D)\ll\frac{m}{j-D}r\ln(2r)=o(mH).
~~~

Since $D=o(mH)$ as well, $`L_0\ge\exp(-(1+o(1))mH)`$. Multiplying by the number of words consistent with the prescription proves (10) after reduction.
