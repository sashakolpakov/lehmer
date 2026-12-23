# An Abel limit for the loss from joining two ordinary blocks

Let $B=2^n$. The [stride test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts) uses a prime $`2^{B^3}<p\le2^{B^6}`$ and an $x$ of order at least $`\lceil\log_2 p\rceil`$ in its multiplicative group. On a single binary word of length $B$ read

~~~math
       \sum_{0\le a+ij\lt B,\ j\ge0} b_{a+ij}x^j\bmod p
                      \qquad(1\le i\le r,\ 0\le a\lt i).
~~~

An input passes at $r$ if the number of distinct arrays is at most $2^{B/150}$. Let $`t=T_n`$ be the largest $r\le B$ at which some input passes, taking zero if there is none. At the same input write $`S_m=\ln|\sum_{i=0}^{m-1}\{0,x^i\}|`$. Use the same prime and multiplier at lengths $B$ and $2B$.

For $t>0$ consider the entirely finite quantity

~~~math
      D_n(j)=\frac{t^2}{B}
         \max_{\text{inputs passing at }t-j}(2S_B-S_{2B}).
~~~

We use either $j=0$ or the following integer $`j=j_n`$,

~~~math
      j_n=\left\lfloor\min\left(\frac{t-1}2,
            \ \max\left(t^{.48},\min(t^{2/3},t/n)\right)\right)\right\rfloor .
~~~

For $t=0$ use $`D_n=1`$ for both rules. The second rule keeps the same prime range, length and cutoff. Only the number of strides changes. For large $t$ one has $`\lfloor t^{.48}\rfloor\le j_n\le t^{2/3}`$.

## The limit and a positive lower bound

Write $`D_n`$ for either choice. For every fixed $`0<a<1`$ the two means have the same finite limit.

~~~math
     \boxed{\displaystyle
       \lim_{z\uparrow1}(1-z)\sum_{n\ge1}D_n^a z^n
                  =\lim_{N\to\infty}\frac1N\sum_{n\le N}D_n^a.}      \tag{1}
~~~

Their common value is **positive if and only if** ordinary binary subset sums have uniform exponential growth. Here uniformity means at least $\exp(cm)$ sums for some absolute $c>0$, at every sufficiently large prime and every multiplier of order at least $`m=\lceil\log_2 p\rceil`$ at that length.

The second rule gives a lower bound for the loss. If $`T_n\to\infty`$, then outside a set of natural density zero we have, with $\lambda=(\ln2)/150$,

~~~math
 \boxed{\displaystyle
           (1-o(1))\lambda\,\frac{j_n}t
                    \le D_n(j_n)\ll\frac{\ln^2 t}{t^{.02}}.}          \tag{2}
~~~

Equivalently, the maximum of $`(2S_B-S_{2B})/S_B`$ over the **same** inputs is between $`(1-o(1)) j_n/t^2`$ and $O(t^{-1.02}\ln^2 t)$. In particular the lower bound is at least $(1-o(1))t^{-1.52}$. A lower bound $c/t$ on a set of positive upper density would prove uniform growth, allowing a fixed bounded-$`t`$ alternative there. Even $c/t^{1.01}$ would suffice by the upper bound in (2).

## When the maximum grows without bound

Suppose $`T_n\to\infty`$. Write $`K=T_{n^+}-t+1`$ with $`n^+=n+\lceil10\log_2(n+2)\rceil`$. Call an index good when

~~~math
        K\le t^{.67}/4,\qquad \left(K\le t^{.485}/4
                      \quad\text{or}\quad nK\le t^{1.005}/4\right),        \tag{3}
~~~

where the first inequality is always required. The [increment count](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#back-to-binary-counts) gives $O(N^{.996})$ other indices through $N$, since the constant factors only change the implicit bounds.

Let $r=t-j$, using either rule. At large good indices we have

~~~math
         K+j\le r^{.67},\qquad \left(K+j\le r^{.485}
                     \quad\text{or}\quad n(K+j)\le r^{1.005}\right),
~~~

again requiring the first inequality. Indeed $j\le t^{2/3}$ and $r\sim t$. For $n\le t^{.52}$ one has $nj\le t$ and $nK\le t^{1.005}/4$. For $n>t^{.52}$ one has $j\le t^{.48}$ and both branches of (3) give $K\le t^{.485}/4$.

The [two-prime estimate (3)](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md) applies to any pass at $r$ with parameters $r,K+j$. To spell out why maximality can be dropped here, that proof uses a pass at the initial stride and failure at the later stride $`r+(K+j)=T_{n^+}+1`$. The latter gives $`(r+K+j)h_B\ge\lambda-O(n^{-3})`$ for the least positive log measure through degree $B$. The lift has $`rH<\lambda`$, so $rH=\lambda+O((K+j)/r)$ and $`H/h_B=1+o(1)`$. The rank bound, removal of full substitutions, descent to an intermediate stride and gcd estimates use just these inequalities and the initial pass. The estimates of the determinant, including the [small increment case (6)](ordinary-counts-at-shorter-lengths-and-many-powers.md#bounding-the-shift-determinant), use only those bounds. This gives

~~~math
       0\le S_B-BH\ll Bt^{-2.02}\ln^2 t,\qquad S_B\sim B\lambda/t
~~~

uniformly. The exact lift persists to $2B$ by the norm bound, so $`S_{2B}\ge2BH`$. This proves the upper bound in (2) and the analogous one for $`D_n(0)`$.

## Exceptional indices do not affect the fractional moments

At any large index put $`\eta_n=\min(1,(K-1)/t)`$. At a bad index $K\gg t^{.485}$ by (3), and $`K\gg j_n`$. For the latter claim, when $K>t^{.67}/4$ use $`j_n\le t^{2/3}`$. Otherwise both $K>t^{.485}/4$ and $K>t^{1.005}/(4n)$ hold, covering the two terms of the maximum in the definition of $`j_n`$. Thus $`K+j\ll t\eta_n`$ if $K\le t$, and $`1\ll\eta_n`$ if $K>t$.

For any input passing at $r$ the [rank estimate](partitioning-binary-positions-for-an-arbitrary-recurrence.md#back-to-every-successful-input) for its original lift of degree $b$ gives

~~~math
    bt^2/B\ll\lambda-rH\ll\eta_n .
~~~

The last bound uses the same later failure when $K\le t$ and is trivial otherwise. By [packing in the embeddings](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input), $`S_B\le BH+b\ln(8B)`$. Therefore on the bad indices

~~~math
       D_n\ll n\eta_n,\qquad
       \sum_{\substack{n\le N\\\text{bad}}}D_n\ll N\ln^2(2N).
~~~

Here $`\sum_{n\le N,\,t>0}\eta_n\ll\ln^2(2N)`$ by summing log increments as in the linked count. Hölder bounds the sum of $`D_n^a`$ there by $O(N^{.996(1-a)+a}\ln^{2a}(2N))=o(N)$. On the good indices $`D_n=o(1)`$, proving the zero Cesàro limit.

## Producing the loss at the shorter stride

Use the [dyadic substitution construction (5)–(9)](a-simultaneous-lower-bound-on-the-loss-at-every-power.md#increasing-the-excess-while-retaining-a-pass) at a large good index. Start with a stripped input minimizing joint support at $t$. It has lifted log measure $`H\sim h_B\sim\lambda/t`$ and ordinary excess per position $`e=S_B/B-H=o(H)`$. For $`j=j_n`$ choose the target

~~~math
                     b_*=\frac{jH}{r(r+1)}=o(H).
~~~

If $`e\ge(1-(\ln t)^{-1/2})b_*`$, keep the original input, which passes at $r$. Otherwise the construction takes successive square roots up to the first crossing of this threshold. The measure stays $H$ and the resulting input still has $e=o(H)$. Its joint log count through $r$, divided by $B$, is strictly less than

~~~math
                  rH+r(r+1)b_*=tH\le\lambda.
~~~

Thus it passes at $r$. In either case the [two-block bound (5)](a-simultaneous-lower-bound-on-the-loss-at-every-power.md#a-uniform-bound-from-the-ordinary-excess) gives $`2S_B-S_{2B}\ge(1-o(1))Be`$. This proves the lower bound in (2).

## When the maximum is bounded

The [fixed cutoff dichotomy](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#concatenation-removes-the-delay) identifies this case with uniform growth. Eventually $t$ is constant and so is $j$. If $t=0$ the limit equals one. Otherwise let $`h_*`$ denote the infimum of positive log measures. Since $t+1$ never passes at late widths, $`(t+1)h_*\ge\lambda`$. For any pass at $r=t-j\ge(t+1)/2$, its lifted unit $\alpha$ satisfies

~~~math
                    H<\lambda/r\le 2h_*.
~~~

Thus a square root of $\alpha$ cannot lie in its field, since that would give a unit generating the same field with log measure $H/2$. The square root has minimal polynomial $P(X^2)$ when $P$ is the minimal polynomial of $\alpha$. The [prime construction](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) realizes it at width $2B$. The norm test is exact through $4B$ there. The even and odd lists are independent by the degree doubling, both for ordinary counts and for the simultaneous array by the substitution identity. Consequently the new input passes at $r$ and doubles **both** $`S_B`$ and $`S_{2B}`$ at their respective doubled lengths. Thus $`D_{n+1}\ge D_n`$ once $t,j$ are constant. The sequence is bounded by $t^2\ln 2$.

It is strictly positive. Since $`S_B\le\lambda B`$, there is a nonzero ternary relation of span less than $B$. Shift it to put its lowest nonzero coefficient at $B-1$. It also has a term at or beyond $B$, and the contribution of the first block is nonzero modulo $p$. Splitting into its positive and negative binary words therefore gives two different pairs of ordinary block values with equal concatenation. Hence $`S_{2B}<2S_B`$. The eventual limit of $`D_n^a`$ is positive.

This proves the Cesàro alternatives. Summation by parts gives the Abel limit in both cases. Conversely at zero the nonnegative coefficients give the Tauberian implication immediately by taking $z=e^{-1/N}$, since $z^n\ge e^{-1}$ through $N$. What is missing is a lower bound strong enough to keep (1) positive when the number of tested strides is allowed to grow.
