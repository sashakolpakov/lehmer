# Three heights recover the size of ordinary subset sums at the same width

Let $`b_m`$ be the minimum number of distinct subset sums of $`1,\alpha,\ldots,\alpha^{m-1}`$ over nontorsion algebraic units, and set $`u_m=(\log b_m)/m`$. These minima are determined by ordinary subset sums in prime fields. For bounded nonnegative weights $`a_m`$ on the odd positive integers, put

~~~math
 A(q)=\exp\!\left(24\sum_{m\ {\rm odd}} a_m\log(1-q^m)\right),\qquad
 S_r(v)=\sum_{j=1}^{r-1}\log|A(e^{(2\pi ij-v)/r})|.
~~~

Use the logarithm of each factor that vanishes at zero. Set $`\mathcal D f(v)=f(v)-2f(2v)+f(4v)`$. At each odd prime $`r`$ form the real number

~~~math
          T_r(a)=\left.\mathcal D_v\big(S_r(v)-\log A(e^{-v})\big)
                                                        \right|_{v=8}.
~~~

The positive value $`A(e^{-v})`$ makes the untwisted term unambiguous. With absolute comparison constants, at every sufficiently large odd prime one has

~~~math
                            T_r(u)\asymp\log b_r.                         \tag{1}
~~~

Both sides use width $`r`$. A linear lower bound along an unbounded subsequence of odd primes would prove exponential ordinary subset growth at every width, since $`(\log b_m)/m`$ has a limit equal to its infimum. [Finite cyclic recovery at a prescribed width](exact-finite-binary-minima-at-nearly-full-width.md) · [Existence of the limit and equivalence to a positive gap](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy)

Write $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion units, powering the roots with multiplicity. Fix $`0<t\le\log2`$ and let $`S(t)`$ consist of the odd $`m`$ with $`G_m\ge e^{tm}`$. If $`M`$ is the first omitted odd index or infinity, at the same primes and uniformly in $`t`$ one has

~~~math
                  T_r(\mathbf1_{S(t)})\asymp\min(r,M^2/r),              \tag{2}
~~~

where the right side equals $`r`$ at $`M=\infty`$. The unnormalized statistic tends to zero after an omission. A positive limit superior for one fixed $`t>0`$ would establish a gap. For $`g_m=\min(\log2,(\log G_m)/m)`$ one has

~~~math
                             T_r(g)\asymp r g_r.                         \tag{3}
~~~

In (2) the polar factor $`q^{-1}`$ of the level-two modular unit has been removed in the definition of $`A`$.

## The three-height kernel

Writing $`h(y)=-\log(1-e^{-y})`$, the combination at the three heights is

~~~math
 K(y)=h(y)-2h(2y)+h(4y)=\log\frac{1+e^{-y}}{1+e^{-2y}}.
~~~

It satisfies $`0<K(y)\le\min(y,e^{-y})`$ since $`\log(1+x)\le x`$ and $`e^{-y}(1-e^{-y})\le\min(y,e^{-y})`$. Also $`K(y)/y`$ extends continuously to $`1/2`$ at zero and stays positive on $`[0,8]`$. On $`1\le y\le2`$ one has $`K(y)>1/20`$ using $`\log(1+x)\ge x/(1+x)`$, which gives $`K(y)\ge e^{-y}(1-e^{-y})/(1+e^{-y})`$.

Multiplication over prime twists for one factor gives $`h(vm/r)-h(vm)`$ at $`r\nmid m`$ and $`-(r-1)h(vm/r)`$ at $`r\mid m`$. Applying $`\mathcal D`$ and including the untwisted term gives exactly

~~~math
  \frac{T_r(a)}{24}=
      \sum_{m\ {\rm odd}}a_m K(8m/r)+\sum_{r\mid m,\ m\ {\rm odd}}a_m K(8m)
                         -r\sum_{j\ {\rm odd}}a_{rj}K(8j).             \tag{4}
~~~

All series converge absolutely. In the last sum the sum of the kernel weights is at most $`e^{-8}/(1-e^{-16})<1/2000`$. At least $`r/16-1`$ odd indices lie in $`[r/8,r/4]`$, where the kernel in the first sum exceeds $`1/20`$.

## Proof of the estimates at the given width

For any $`j,m\ge1`$, taking an optimizer at width $`m`$ and splitting the word into blocks gives $`b_j\le b_m^{\lceil j/m\rceil}`$. Monotonicity also gives $`b_j\le b_m`$ for $`j\le m`$. Thus $`u_m\le ru_r/m`$ at $`m\le r`$, $`u_m\le2u_r`$ at $`m\ge r`$, and $`u_{rj}\le u_r`$. Conversely $`u_m\ge ru_r/(m\lceil r/m\rceil)\ge(4/5)u_r`$ in the indicated window. The first sum in (4) through $`r`$ is $`O(ru_r)`$ by $`K(y)\le y`$, and above $`r`$ by the exponential tail. The second is $`O(u_r)`$. For the lower bound retain only the window in the first sum and subtract the entire last sum. Its coefficient divided by $`ru_r`$ is at least $`(1/16-1/r)(4/5)(1/20)-1/2000`$, bounded away from zero. This proves (1).

For (3) put $`s_m=(\log G_m)/m`$. The score of each unit of degree $`d`$ and log measure $`H`$ lies between $`\exp(d\log2+mH)`$ and $`\exp(2d\log2+mH)`$. Testing a winner at width $`j`$ in the score at width $`m`$ gives $`s_m\le\max(1,2j/m)s_j`$. Clipping at $`\log2`$ preserves this inequality. Hence $`g_{rj}\le g_r`$ for $`j\ge2`$ and $`g_m\ge g_r`$ for $`m\le r/2`$. All upper bounds in the ordinary proof hold with at most a further factor of two. The same window gives the lower bound, proving (3). By linearity the left side of (3) is also the integral of $`T_r(\mathbf1_{S(t)})`$ over $`0<t\le\log2`$.

For (2), if $`r\le2M`$ all odd indices in the indicated window are present, and the weights in the last sum are at most one. The window argument gives the required lower bound while bounded weights give the upper bound $`O(r)`$. For $`M<r\le2M`$ the two quantities $`\min(r,M^2/r)`$ and $`r`$ differ by at most a factor four. If $`r>2M`$, the score comparison $`s_m\le s_M<t`$ at all $`m\ge2M`$ shows that every retained part is below $`2M`$. Both sums involving multiples of $`r`$ in (4) vanish. Since $`K(y)\asymp y`$ for $`0<y\le8`$, the remaining sum is comparable to $`r^{-1}\sum_{m\in S(t)}m`$. The odd indices below $`M`$ are present, $`M\ge3`$ since $`G_1\ge8`$, and none above $`2M`$ is present. Thus the sum is comparable to $`M^2/r`$. This proves (2). [Earlier one-height Fricke estimate](all-prime-fricke-lower-bounds-from-ordinary-binary-subset-counts.md)

Here the cancellation between three heights changes a kernel diverging logarithmically at zero into one vanishing linearly there. This controls the contribution of all shorter widths in terms of the count at the given width.

## The slope at the full selector and the first moment after an omission

For the full odd selector the leading constant in (2) is explicit. With $`v=8`$, $`w=2\pi/\sqrt2`$ and $`c>0`$ absolute,

~~~math
      T_r(\mathbf1_{\rm odd})=\gamma r+\frac vr+O(e^{-cr}),\qquad
      \gamma=\frac{w^2}{4v}-24\sum_{m\ {\rm odd}}K(vm)>0 .             \tag{5}
~~~

To see this put $`f(s)=\log V_0(e^{-s})`$ for $`V_0(q)=\Delta(z)/\Delta(2z)`$ at $`q=e^{2\pi iz}`$. The twist product and inversion give $`f(s)+f(w^2/s)=12\log2`$ and, before applying $`\mathcal D`$,

~~~math
       S_r(v)-\log A(e^{-v})
               =r f(v)-f(rv)-f(v/r)+v/r .
~~~

The full modular product has $`f(y)=y+O(e^{-y})`$ near infinity. Substituting in the expression using inversion on $`f(v/r)`$ and taking the three-height difference cancels the constant $`-12\log2`$. The linear coefficient is $`\mathcal D(f(v)-v+w^2/v)=\gamma`$, and positivity follows from the alias bound. [The full twist and inversion identities](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md#proof)

For a finite selector $`S=S(t)`$ the exact expression at every $`r>2M`$ reduces to $`24\sum_{m\in S}K(vm/r)`$. Since $`K(y)=y/2+O(y^2)`$, one has

~~~math
             rT_r(\mathbf1_S)=12v\sum_{m\in S}m+O_v(M^3/r).
~~~

This expression for $`T_r`$ extends to real $`r>2M`$. It is strictly decreasing for $`r>2vM/\log(1+\sqrt2)`$, because $`K`$ is strictly increasing on $`0<y<\log(1+\sqrt2)`$ by differentiating its defining ratio. The full-selector values in (5) are eventually strictly increasing along primes. Thus even proving $`T_s(\mathbf1_{S(t)})\ge T_r(\mathbf1_{S(t)})`$ at arbitrarily large pairs of odd primes $`r<s`$ for one fixed threshold would prove a positive gap. Here the smaller prime must tend to infinity.
