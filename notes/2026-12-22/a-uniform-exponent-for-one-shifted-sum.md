# A uniform exponent for one shifted sum

## The bound

For a prime $p$ of bit length $N$ and $x$ of order at least $N$ modulo $p$, put

~~~math
 W_i=\sum_{a=0}^{i-1}\{0,x^a\},\quad W=W_n,\quad M=|W|,\quad
 S=\ln M,\quad m=\lceil\log_2 M\rceil,\quad
 K=\frac{|W+x^m W|}{M},\quad \theta=\frac{\ln K}{S}.
~~~

**Theorem.** For the [single shifted sum](a-single-sum-of-two-dilates-at-the-bit-length-of-the-count.md#one-fixed-shift-rule) at $n=\lfloor\sqrt N\rfloor$,

~~~math
 \boxed{\displaystyle
   |W+x^m W|\ \ge
      \ M^{1+\left(\frac{9}{4\ln2}-o(1)\right)
                         (\ln\ln n/\ln n)^3}.}                         \tag{1}
~~~

The estimate holds uniformly as $n\to\infty$ for all $n\le N$ with $M\le p^{1-c}$, for any fixed $`0<c<1`$. In particular one may take any fixed fraction of the bit length below one.

More precisely, if $\theta\ln n$ is sufficiently small in terms of $c$, there is a nontorsion algebraic unit of degree $d$ and log Mahler measure $h$ such that

~~~math
       d\ll n\theta^2,\qquad
       h\le(1+O(\theta))\,\theta\ln 2,\qquad
       nh\le S\le (1+O(\theta\ln n))nh .                              \tag{2}
~~~

The comparison with $h$ has leading coefficient one in natural units per appended position. It agrees with the [limit on reductions of a fixed small unit](a-single-sum-of-two-dilates-at-the-bit-length-of-the-count.md#matching-the-exponent-at-a-fixed-unit). The bound in (1) still tends to exponent one.

## A path using a sparse list of blocks

We use $rA$ for the sum of $r$ copies and $z\cdot A$ for scalar multiplication. For any centrally symmetric finite set $A$ and invertible scalar $y$ let $`J=|A+y\cdot A|/|A|`$. The [minimal-growth argument](a-single-sum-of-two-dilates-at-the-bit-length-of-the-count.md#appending-one-shifted-copy-at-a-time) gives

~~~math
 |rA|\le J^r |A|,\qquad |2A+y\cdot A|\le J^4 |A|,\qquad
 \left|\sum_{i=0}^k y^i\cdot A\right|\le J^{4k}|A|.                   \tag{3}
~~~

For the first inequality iterate with base $y\cdot A$ and summand $A$. The other two are the triple and chain bounds at the same link.

For binary sums at any nonzero multiplier in a field, write $y=x^m$ and $L=\lfloor n/m\rfloor\ge1$. For every $k\ge1$ we have

~~~math
        |W_{n+km}|\le M K^{k+3\lfloor(k-1)/L\rfloor}.                 \tag{4}
~~~

Indeed the blocks $y^i\cdot W$ at indices $0,L,2L,\ldots$ through $k$, together with index $k$, cover all positions since $Lm\le n$. Choose one representation of each target as $`\sum_{i=0}^k u_i`$, using $`u_i\in y^i\cdot W`$ at these indices and zero elsewhere. Choose arbitrary $`w_i\in y^i\cdot W`$ for $`1\le i<k`$, and set $`w_0=0`$, $`w_k=u_k`$. Record the $k$ values

~~~math
                  u_i-w_i+w_{i+1}\qquad(0\le i\lt k).
~~~

Their sum recovers the target, hence its chosen representation. The successive values then recover all $`w_i`$. Each record entry has at most $KM$ possibilities by symmetry, except at the positive multiples of $L$ below $k$, where it has at most $K^4 M$ by (3). Divide by the $M^{k-1}$ choices to obtain (4).

## Lifting both counts by bounded relations

Assume $\theta\ln n$ is sufficiently small in terms of $c$ from now on. We first show

~~~math
                            |(24n) W_{4n}|\lt p .                       \tag{5}
~~~

Take $`A=W_{4n}`$ and $k=\lceil3n/m\rceil$. Then $A$ lies in the sum of the first $k+1$ consecutive copies $y^i\cdot W$. Moreover $`|2W+y\cdot(2W)|\le K^7M`$. In fact apply $`|P+Q||R|\le|P+R||Q-R|`$ with $P=2W$, $Q=y\cdot(2W)$, $R=W$. The first factor on the right is at most $K^3M$ and the second at most $K^4 M$ by (3) with $y^{-1}$ and symmetry. Thus (3) with base $2W$ gives $`|2A|\le M K^{2+28k}`$.

Write $`J_0=|2A|/|A|`$. Then $`|A+2\cdot A|\le |3A|\le J_0^3 |A|`$. Apply the chain bound with scalar two to express the digits from zero through $2^r-1$ in binary. Taking $`r=\lceil\log_2(24n+1)\rceil`$ gives

~~~math
       \ln |(24n)A|\le S+O(k\ln K\ln n)
                       \le S+O(n\theta\ln n)<\ln p ,
~~~

since $S\le(1-c)\ln p$ and $n\le N$. This proves (5).

Let $V$ be the rational span of the modular relations in $4n$ positions with coefficients bounded by three in magnitude. Every integer vector in $V$ is still a modular relation. Otherwise these integer vectors would read onto the whole prime field. Subtract integer combinations of a basis selected from the generating relations to put the basis coefficients in $[0,1)$. The resulting integer vectors have each coordinate of magnitude at most $12n$. Translating all the digit intervals contradicts (5).

Take the primitive gcd $F$ of the nonzero modular relations with this coefficient bound in $n+m$ positions. There is even a relation of degree below $n$, since $`|2W|\le K^2 M<3^n`$ gives a collision of ternary words. The coefficient vector of $F$ belongs to $V$. Indeed divide the list by $F$ over the rationals and take a quotient $f$ of maximal degree $b$. If $b=0$ the claim is immediate. Otherwise the quotients generate the unit ideal modulo $f$. Express one modulo $f$ using multipliers of degree below $b$, then subtract a multiple of $f$ of multiplier degree below $b$ to obtain one exactly. Multiplying back by $F$ uses only shifts fitting in $2(n+m)\le4n$.

It follows that $F(x)=0$ modulo $p$. Take a primitive irreducible factor $P$ vanishing there and a complex root $\alpha$. Every relation from the list at width $n+m$ vanishes at $\alpha$, and every integral relation there vanishes at $x$ by Gauss's lemma. This transfers $M,K$ and $`|3W|`$ exactly, since all differences in those lists use coefficients of magnitude at most three. Also $\alpha\ne0$ and $`d=\deg P<n`$.

## Recovering the measure with the full coefficient

Work now at $\alpha$, keeping $W,M,S,m,K$ for the transferred sets and numbers. By (4),

~~~math
   \limsup_{k\to\infty}\frac{\ln |W_{n+km}|}{n+km}
                   \le (1+3/L)\frac{\ln K}{m}\le 4\theta\ln 2 .      \tag{6}
~~~

Thus there is a binary collision at some length. Trimming the zero ends of its difference proves that $\alpha$ is an algebraic unit.

In the integral power basis of $\mathbb Z[\alpha]$ the set $W$ contains every vertex of the unit cube. With $C=[0,1)^d$, the union $W+C$ has volume $M$, and its dilation by two lies in $3W+C$ by taking integer parts of the doubled cube coordinates. Consequently

~~~math
                 2^d M\le |3W|\le K^3 M,\qquad
                        d\le 3\theta S/\ln 2 .                       \tag{7}
~~~

If $\alpha$ had finite order $l$, then $l\ge N$ by reduction. But $`\varphi(l)\ge l/(1+\log_2 l)`$, by ordering the distinct prime factors and bounding the $`i`$th from below by $i+1$. This contradicts (7) since $d\le3\theta n$ and $\theta\ln n$ is sufficiently small.

For completeness the log measure $h$ is small enough for the binary rounding theorem. The [binary lattice estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives

~~~math
            \ln|W_j|\ge (j/48)\min(h,\ln\sqrt2).
~~~

Indeed every rank-$`r`$ lattice of relations has log covolume at least $rh$. Order an integral echelon basis by increasing highest position. Each orthogonal residual is divisible by $P$ over the reals and has unchanged nonzero integer leading coefficient, so its norm is at least $e^h$ by Jensen and Parseval. Use (6) to get $h\ll\theta$. Thus for large $n$ the [rounding estimate (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $`\ln|W_j|\ge jh`$ at every length.

The distinct readings in the real and complex embeddings have mutual distance at least one in the maximum of the coordinate moduli, by the nonzero integer norm of a difference. Packing balls of radius $1/2$ within radii $`n\max(1,|z|)^n+1/2`$ at the conjugates $z$, counting a complex pair in two dimensions, gives

~~~math
             nh\le S\le nh+d\ln(2n+1)\le nh+O(\theta\ln n) S .
~~~

Absorb the last term. Then $S\ll nh\ll n\theta$, so $d\ll n\theta^2$ by (7) and $1/L\ll m/n\ll\theta$. Applying the rounding lower bound in (6) now yields $h\le(1+O(\theta))\theta\ln2$. This proves (2).

Finally the complementary range $\theta\ln n$ bounded below already implies (1). In the small range $h\to0$, so $d\to\infty$ by finiteness at bounded degree and measure. The [degree estimate (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives

~~~math
             h\ge (9/4-o(1))(\ln\ln d/\ln d)^3
               \ge (9/4-o(1))(\ln\ln n/\ln n)^3
~~~

by eventual monotonicity. Combining with (2) proves (1).
