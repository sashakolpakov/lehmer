# Full coverage by sums with ordinary denominators

## The transition for a prescribed list

Take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. Put

~~~math
        A_v=\sum_{j=0}^{v-1}\{0,x^j\},\qquad
        A=A_n,\quad S=\ln|A|,\quad s=S/n .
~~~

Use [retained near-minimizers of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). In particular a nontorsion algebraic unit $\alpha$ reducing to $x$ has degree $d\to\infty$ and log Mahler measure $H$ satisfying

~~~math
             nH\sim S,\qquad d\ln n=o(S),\qquad S=o(\ln p).
~~~

Only these lift properties are needed. Binary values at $\alpha$ and $x$ correspond bijectively through width $n$ since any nonzero difference has absolute norm at most $`e^{nH+d\ln n}<p`$.

There are absolute constants $`C_0,C_1`$ with the following property. Take $1\le k\le n$ and

~~~math
              1\le v\le n-C_0 d\ln n/H,\qquad
              y_1,\ldots,y_k\in A_v\setminus\{0\}.
~~~

The denominators may repeat. With $O=\mathbb Z[\alpha]$ and the same letters denoting lifted values, put

~~~math
       \mathcal L=\sum_{i=1}^k y_i^{-1}O,\qquad
       D=[\mathcal L:O],\qquad
       F=\sum_{i=1}^k y_i^{-1} A\quad\text{in }\mathbb F_p .
~~~

Then

~~~math
 \boxed{\begin{aligned}
      \ln |F|&\ge\min\{\ln p,\ \ln D+(n-v)H-C_1d\ln n\},
      \\ \ln D+(n-v)H&\ge\ln p+C_1d\ln n
                     \quad\Longrightarrow\quad F=\mathbb F_p .
 \end{aligned}}                                                       \tag{1}
~~~

In both conclusions each numerator may be required to have a binary word with exactly $\lfloor n/2\rfloor$ ones. The proof represents a target by small real polynomials in the common lattice $\mathcal L$, then obtains all the numerators by integer rounding.

In particular there is a **single** family $`B'\subseteq A_v\setminus\{0\}`$ with $`\ln|B'|\sim S`$ at a width $v\sim n$ such that **every list of distinct denominators from this family gives full coverage** at one common length

~~~math
                       k=(1+o(1))\frac{\ln p}{S}.                     \tag{2}
~~~

This is optimal to leading order since $`|F|\le |A|^k`$. Also, for independent uniform nonzero denominators from the whole $`A_v`$, full coverage holds with probability tending to one at a length as in (2). These statements concern sums of ratios, leaving the uniform lower bound on the original binary rate open.

## A common body for all denominators

Let $P$ be the minimal polynomial of $\alpha$. From the [integer filling construction (2)–(3)](../2026-12-23/from-injectivity-to-full-coverage-with-prescribed-binary-digits.md#integer-filling-at-a-prescribed-count), take a monic integer polynomial $Q=P R$ and an integer polynomial $G$ with

~~~math
           X-1\mid R,\qquad R\mid G,\qquad P\nmid G,\qquad
           H\deg G\ll d\ln(2d),\quad
           \ln\|G\|_1\ll\ln(2d).
~~~

In particular the coefficient bound is for the [short multiplier itself](../2026-12-23/a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices). Put $g=G(\alpha)$. Its nonzero absolute norm is at most $`e^{H\deg G}\|G\|_1^d<p`$, so $g$ reduces to a nonzero residue. The width condition for the cited construction holds since $nH/(d\ln(2d))\to\infty$.

There is a common center $c\in O$ with the following property. If $a\in O$ has a **real** polynomial representative $f$ at $\alpha$ in the real vector space $`K_\mathbb R=\mathbb Q(\alpha)\otimes_\mathbb Q\mathbb R`$, and

~~~math
                    \deg(G f)\lt n,\qquad \|G f\|_\infty\le0.01 ,
~~~

then $c+ga$ is a binary reading of width $n$ and the prescribed count. Indeed the representative $f$ differs from an integer representative by a real multiple of $P$, so $G f$ has integral remainder modulo $Q$. This remainder evaluates to zero at $1$. Thus it can be added to the integral center in the cited construction, whose image at $\alpha$ gives $c$. All real representation statements use the entire real vector space, or equivalently remainders in $\mathbb R[X]/(P)$.

Use

~~~math
        m=n-v-d-\deg G,\qquad
        \delta=(100 k d n\|G\|_1)^{-1},\qquad
        Z=\left\{\sum_{j=0}^{m-1} b_j\alpha^j: |b_j|\le\delta,
                                 \ b_j\in\mathbb R\right\}.
~~~

By choosing $`C_0`$ large we have $m/d\to\infty$. Normalize volume so $O$ has covolume one. The body $Z$ satisfies

~~~math
            \ln\mathop{\mathrm{vol}}(Z/2)\ge (n-v)H-O(d\ln n).         \tag{3}
~~~

Indeed the image of $[0,2]^m$ contains translates of a unit power-basis cell at every distinct binary reading at width $m$. Their interiors are disjoint. There are at least $e^{mH}$ readings by the [binary lower bound (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md). Scale by $\delta/4$ and translate to get $Z/2$. This proves (3) since $\ln(1/\delta)=O(\ln n)$ and $(d+\deg G)H\ll d\ln n$. Increase $`C_0`$ so that the volume of $Z/2$ exceeds one.

## Rounding a sum and its individual terms

The reduction map on $\mathcal L$ is defined by localizing $O$ at the denominators, which are nonzero modulo $p$. It is onto because $\mathcal L$ contains $O$. Its kernel $`\mathcal L_0`$ has covolume $p/D$. Both lattices are stable under multiplication by $\alpha$.

By the volume of $Z/2$ there is a nonzero $u\in Z\cap O$, using two points differing by a lattice vector. For any nonzero $t\in Z$ belonging to one of the lattices $`O,\mathcal L_0`$, the vectors

~~~math
                        t,\ \alpha t,\ \ldots,\ \alpha^{d-1}t
~~~

belong to the same lattice and are a real basis of $`K_\mathbb R`$, because a nonzero element of the field is invertible there. Rounding coefficients in this basis yields a representative of any vector modulo the lattice with a real polynomial of length at most $m+d$ and coefficients bounded by $d\delta/2$.

If $Z$ contains a nonzero element of $`\mathcal L_0`$, apply this rounding to one lift of every residue to find $w\in\mathcal L$ with that residue and these bounds. This case holds whenever $`\mathop{\mathrm{vol}}(Z/2)>p/D`$. If there is no such nonzero element, reduction is injective on $\mathcal L\cap(Z/2)$. The latter set has at least $`D\mathop{\mathrm{vol}}(Z/4)`$ points. Indeed average the number of $\mathcal L$-points in a translate of $Z/4$ over a fundamental region, and subtract one point of a maximizing translate. Every such $w$ satisfies the same bounds. Thus the number of residues achieved by these small representatives is at least

~~~math
                     \min\{p,\ D\mathop{\mathrm{vol}}(Z/4)\}.
~~~

For each such $w$ start with any decomposition in the defining sum of $\mathcal L$. For the first $k-1$ terms round modulo $O$ with the basis from $u$. Add the subtracted elements of $O$ to the last summand, which is allowed since $`O\subseteq y_k^{-1} O`$. This gives

~~~math
          w=\sum_{i=1}^k w_i,\qquad w_i\in y_i^{-1}O,
~~~

where the last term is the small representative of $w$ minus the other small terms. Every $`w_i`$ therefore has a real polynomial of length at most $m+d$ with coefficients bounded by $kd\delta/2$. Each $`y_i`$ has a binary polynomial of length $v$. The product represents $`a_i=y_iw_i\in O`$, and multiplying further by $G$ gives a polynomial of degree below $n$ and coefficient bound

~~~math
                       v\|G\|_1 kd\delta/2\le0.01 .
~~~

Consequently every $`c+ga_i`$ is a permitted numerator. The resulting sum upstairs is

~~~math
                       c\sum_{i=1}^k y_i^{-1}+g w .
~~~

The same translation and nonzero dilation apply to the entire set of small representatives. Together with (3), this proves (1), enlarging $`C_1`$ to allow a strict volume inequality for coverage.

## Every distinct list from one large family

Take $`v=n-\lceil C_0 d\ln n/H\rceil\sim n`$. At width $v$ form the [subset with distinct assigned prime ideals](high-moments-of-reciprocals-of-ordinary-sums.md#a-large-subset-with-unique-sums-of-reciprocals). Its construction only needs $d\ln n=o(vH)$ and $vH=o(\ln p)$ with $H\to0$. There are $\exp((1-o(1))S)$ nonzero binary denominators $y$ with distinct rational primes $`q_y`$ dividing their absolute norms and

~~~math
                         \ln q_y\ge vH-O(d\ln(2d)).
~~~

For each list of distinct such denominators the group $\mathcal L/O$ contains $`y_i^{-1}O/O`$ of order $`\mathcal N y_i`$, the absolute norm of $`y_i`$. Thus

~~~math
             \prod_i q_{y_i}\mid D,\qquad D\le\prod_i\mathcal N y_i
~~~

where the upper bound follows by addition from the product of the subgroups. In particular $\ln D\ge k(vH-O(d\ln(2d)))$. Taking $k$ just large enough for this lower bound to exceed $`\ln p+C_1d\ln n`$ proves (2).

We can choose the family so that the transition in (1) has a matching upper bound, uniformly in the list. For each denominator record the integer parts of the nonnegative deficits

~~~math
     \ln\left(\frac{n\max(1,|\sigma\alpha|)^v}{|\sigma y|}\right)
~~~

over all embeddings. Their sum is $O(d\ln n)$ by the assigned prime. There are $\exp(o(S))$ possible records. Retain the largest class, still of log size $(1+o(1))S$. Within this family the log product over embeddings of $`\min_i|\sigma y_i|`$ is at least $vH-O(d\ln n)$, since the moduli within each embedding vary by at most a factor $\mathrm e$.

Every lifted output lies in $\mathcal L$, in an embedding box of radii $`R_\sigma=kn\max(1,|\sigma\alpha|)^n/\min_i|\sigma y_i|`$. The product of the radii is at most $\exp((n-v)H+O(d\ln n))$. A nonzero $w\in\mathcal L$ satisfies $\mathcal N w\ge1/D$ since $wO\subseteq\mathcal L$. After dividing the coordinates by the radii, two outputs upstairs therefore have distance at least $`(D\prod_\sigma R_\sigma)^{-1/d}`$ in the maximum norm. Packing in the real $d$-dimensional space gives at most $`3^d D\prod_\sigma R_\sigma`$ points, since $`R_\sigma\ge1`$. Reduction can only decrease the count. Thus on this family, allowing even repeated entries,

~~~math
     \boxed{\displaystyle
                  \ln|F|=\min\{\ln p,\ \ln D+(n-v)H\}
                                         +O(d\ln n).}                \tag{4}
~~~

This error is independent of the list length.

## Random ordinary denominators

Keep the same $v$. Choose the $`y_i`$ independently and uniformly in $`A_v\setminus\{0\}`$. Write

~~~math
       T_v=vH+d\ln n,\qquad
       E_k=d\ln n+\frac{T_v\ln(2k)}{\ln T_v}.
~~~

For $k\le n$ we claim, with probability $1-O(n^{-2})$,

~~~math
                         \ln D\ge k(vH-O(E_k)).                       \tag{5}
~~~

Use the maximal order $\mathcal O$ of the field, and write $J$ for the ideal least common multiple of $`(y_1),\ldots,(y_{i-1})`$ there, starting with the unit ideal. It has log norm at most $`kT_v`$. To specify the next principal ideal $`(y_i)`$, first give its ideal gcd with $J$, then the remaining factor. The log norm of the latter is exactly the increase of the log norm of the least common multiple.

By the [truncated divisor bound](high-moments-of-reciprocals-of-ordinary-sums.md#bookkeeping-for-ideals-and-generators) with $`T_v`$ in place of $T$, the gcd has $`\exp(O(E_k))`$ choices. Given that the increase is at most $a\ge0$, the remaining factor has at most $`\exp(a+O(E_k))`$ choices. Indeed sum inverse norms to exponent $`1+d/T_v`$, taking $`a\le T_v`$. Each principal ideal has at most $`\exp(O(E_k))`$ possible generators in the embedding bounds for width $v$ by the same generator count. Since $`\ln|A_v|\ge vH`$, the conditional probability of an increase below $`vH-C E_k`$ is at most $n^{-3}$ for sufficiently large absolute $C$. If the proposed threshold is negative there is nothing to check. Union over the entries gives the claim for the log norm of the final least common multiple.

Indeed $`\mathcal L'=\sum_i y_i^{-1}\mathcal O`$ has index over $\mathcal O$ equal to that norm, by taking the minimum valuation at each prime ideal. Also $[\mathcal L':\mathcal L]\le[\mathcal O:O]^k$ by addition of the quotient groups. Since $\ln[\mathcal O:O]\ll d\ln(2d)$ by the power-basis discriminant bound, the cost of passing to $D$ is absorbed in (5).

Finally for $k\le2\ln p/S$ one has $`\ln(2k)=o(\ln T_v)`$ by the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and $S\sim nH$. Thus $`E_k=o(S)`$ uniformly there. Applying (1) and (5) at a length just above $\ln p/S$ by a suitable vanishing relative margin proves the random assertion in (2).
