# Adding binary intervals by erasing one basis in a common quotient

## Uniformity in the number and locations of the intervals

Let $p>2^{n-1}$ be an odd prime and let $x$ have multiplicative order at least $n$ modulo $p$. Define

~~~math
 A_j=\sum_{i=0}^{j-1}\{0,x^i\},\qquad
 S_j(h)=\ln|hA_j|,\qquad S_j=S_j(1),\qquad s_j=S_j/j,\qquad L_j=\ln(1/s_j).
~~~

Suppose $s_m$ is sufficiently small for some $m\le n$. For $m\le j\le n$ let $d_j$ be the least degree of an irreducible factor vanishing at $x$ modulo $p$ in the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). Use exactly the gcd construction there at width $j$. It applies since $S_j\le\lceil j/m\rceil S_m$, so $s_j\le 2s_m$.

**Theorem.** For every $t\ge2$ and all starts $a_1,\ldots,a_t$ giving disjoint intervals of length $m$ in $[0,n)$,

~~~math
 \boxed{\displaystyle
     \ln\left|\sum_{i=1}^t x^{a_i}A_m\right|
                 \ge S_m+d_n(\ln t-C s_m).}                           \tag{1}
~~~

One has $d_n\ge d_m$. The absolute error inside the parentheses is independent of the number of intervals, their gaps and the ratio $n/m$. In particular

~~~math
                   |A_{tm}|\ge |A_m|(te^{-C s_m})^{d_m}
                             \qquad (tm\le n).
~~~

More generally replace $A_m,S_m$ in (1) by $hA_m,S_m(h)$ whenever the positive integer $h$ satisfies

~~~math
                    S_n(h)\le\ln p-C_0 S_n/L_n .                       \tag{2}
~~~

Here $C_0$ is a sufficiently large absolute constant. The condition is on the full interval. For $h=1$ it is automatic. The result also holds if any interval is replaced by a set of positions containing it, with the same right side.

The bound measures growth relative to the entire count on one block. Its exponent is a degree determined by the prime lattice. It gives no positive absolute lower bound for $S_n/n$.

## The same quotient works even for short intervals

Apply the [quotient construction](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#finding-a-quotient-with-few-identifications) at width $n$ and digit cap $h$ under (2). There is a monic integral polynomial $Q$ with unit constant term and degree $r\ge d_n$ such that in the free group $D=\mathbb Z[T]/(Q)$ every $r$ consecutive columns $T^i$ are a basis. The map to the prime sends $T^i$ to $x^i$. Among digit readings on the first $n$ sites each prime value comes from at most $\exp(\eta r)$ distinct quotient values, where

~~~math
                   \eta\le 1/100,\qquad
                   \eta\ll s_n\quad\text{if }r<2d_n .                 \tag{3}
~~~

These multiplicity bounds pass to any selection of sites by padding with zeros.

Write $G_j$ for the common lift at width $j$. The key extra observation is

~~~math
                 Q\mid G_n\mid G_m,\qquad
        d_m\le d_n\le r\le\deg G_m\ll S_m/L_m=o(m).                  \tag{4}
~~~

Indeed $G_j$ is the primitive gcd of a largest-rank minimizing lattice at price $\ln\sqrt2$. Padding by zeros puts the minimizing lattice at $m$ inside the one at $n$ by [isometric inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The construction of $Q$ uses a width at least $n$ and a price at least $\ln\sqrt2$. Its minimizing lattice consists entirely of multiples of $Q$, so inclusion applies again. The degree bound for $G_m$ is [the common lift estimate (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). The little-oh is as $s_m$ tends to zero. In particular the quotient dimension is small compared with one block, however sparse the placement of the blocks.

## Paying for one cell at each addition

Let $X_i$ be the quotient sums on interval $i$ at cap $h$. We claim that for each $i$ one can find a lattice basis with binary sumset $B_i$ and a finite set $Y_i\subset D$ such that

~~~math
             Y_i+B_i\subseteq X_i,\qquad
             \ln|Y_i|\ge S_m(h)-C_1 r s_m.                            \tag{5}
~~~

If $h\ge 1/s_m$, use the first $r$ positions and reduce their caps by one. As in the [single-column argument](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#independent-residues-in-the-quotient), each reduction costs at most $\ln(1+1/h)$ in log size. Here $|X_i|\ge\exp(S_m(h))$ by reduction at the prime.

Otherwise $S_m(h)\ll S_m$ by the [price approximation](a-larger-price-at-every-digit-cap-by-separating-cyclotomic-directions.md#an-approximation-by-the-lattice-minimum) at caps $1,h$. Indeed the binary minimizing codimension at price $(L_m+\ln L_m)/2$ is $O(S_m/L_m)$ by the cost bound there, and the price increase is at most $L_m$. Take $b=\lfloor m/r\rfloor$ disjoint consecutive bases. The [entropy deletion inequality](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#choosing-a-basis-that-is-cheap-to-erase) gives a basis whose entire removal retains log size at least

~~~math
          (1-1/b)\ln |X_i|\ge (1-1/b)S_m(h)\ge S_m(h)-O(r s_m).
~~~

Use the remaining positions for $Y_i$ and the erased basis for $B_i$.

For any nonempty finite $Z\subset D$,

~~~math
             |Z+X_i|^{1/r}\ge |Z|^{1/r}+|Y_i|^{1/r}.                  \tag{6}
~~~

Choose coordinates using the basis in (5), and put $U=[0,1)^r$. Both $Z$ and $Y_i$ consist of integer points in these coordinates. The sets $Z+U$ and $Y_i+U$ have volumes $|Z|$ and $|Y_i|$. Their sum lies in $Z+X_i+U$ since $`U+U=\{0,1\}^r+U`$. The ordinary Brunn–Minkowski inequality proves (6). At the next addition we can change coordinates for **both** operands, since the old sum is again a finite subset of $D$.

Start with $Z=X_1$ and add each remaining interval by (6). Applying (3) to their union gives

~~~math
     \ln\left|\sum_i x^{a_i} hA_m\right|
      \ge S_m(h)+r\left(\ln(1+(t-1)e^{-C_1s_m})-\eta\right).
~~~

For $r<2d_n$ use $\eta\ll s_n\le2s_m$ and $r\ge d_n$. For $r\ge2d_n$ the parentheses are at least $(\ln t)/2$ for sufficiently small $s_m$. This proves (1) and its digit version.

## Independent columns suffice for the addition step

For finite nonempty $Z,Y$ in a free abelian group, let $B$ be the binary sumset of any $k$ independent columns. Then

~~~math
               |Z+Y+B|^{1/k}\ge |Z|^{1/k}+|Y|^{1/k}.                  \tag{7}
~~~

This refines the [geometric-mean form of the cube bound](../2026-12-22/a-rank-term-above-the-measure-on-every-slow-mask.md#keeping-one-cube-at-each-addition). The columns can generate a proper sublattice of any index or lower rank. Partition both sets into cosets of the lattice generated by those columns. Let $a,b$ be the largest sizes of a part of $Z,Y$ respectively. By symmetry take $a/b\ge |Z|/|Y|$. Fix a part of $Z$ of size $a$ and add successively each part of $Y$, of size $b_i$, always including $B$. The outputs lie in disjoint cosets. Translating inside a coset and applying the cell argument in the generated lattice gives at least

~~~math
              (a^{1/k}+b_i^{1/k})^k
                      \ge b_i(1+(|Z|/|Y|)^{1/k})^k
~~~

points in each output. Sum over the parts to get (7).
