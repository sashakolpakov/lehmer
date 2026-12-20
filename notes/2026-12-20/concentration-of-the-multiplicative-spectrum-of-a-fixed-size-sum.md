# Concentration of the multiplicative spectrum of a fixed-size sum

We sample subsets of a single prescribed size. Each sum is weighted by its number of representations. If uniform exponential growth fails, the multiplicative characters carrying these weights must concentrate at angles much smaller than the ordinary growth rate. There is also a sharp distinction between the first and second angular moments. For a proportion tending to one of the widths in a short interval, a vanishing fraction of the spectral mass accounts for nearly the entire second moment.

## The finite statistic

Let $p$ be an odd $n$-bit prime, let $x$ have order at least $n$ and put $g_i=x^i$. As in the [disjoint end-gap theorem](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#one-finite-test), write

~~~math
       S=\ln\#\left\{\sum_{i\in A}g_i:A\subseteq[0,n)\right\},
                  \qquad s=S/n .
~~~

At width $m\le n$ and size $1\le h\le m/2$, write

~~~math
   f(a)=\#\left\{A\subseteq[0,m): |A|=h,\ \sum_{i\in A}g_i=a\right\},
       \qquad B=\sum_a f(a)^2,\qquad B^*=B-f(0)^2.
~~~

Here and below $`B^*>0`$ is required. On the multiplicative characters of $\mathbb F_p^\times$ put

~~~math
      \nu(\chi)=\frac{\left|\sum_{a\ne0} f(a)\chi(a)\right|^2}
                         {(p-1)B^*},
             \qquad v(\chi)=|1-\chi(x)|.
~~~

This is a probability by orthogonality. Take two independent uniform $h$-sets $A,B'$ in the interval. Let $\gamma$ be the conditional probability that their union contains position zero given that their sums agree and are nonzero. The sets may intersect.

Let $q_m$ be the first factorial crossing for **disjoint** sets at width $m$. Explicitly, if $D^I_j(y)$ is the probability that an ordered uniform disjoint pair of $j$-sets on $I$ has sum difference $y$, and $D^I_j=D^I_j(0)$, take

~~~math
          q_m=\min\{1\le j\le m/2:
                      (2j)^{2j}D^{[0,m)}_j\ge(2j)!\}.
~~~

**Theorem.** If there is no uniform positive exponent for ordinary binary sums, there is a sequence with $S\to\infty$, $s\to0$ and the following properties. At every $m\sim n$, $2q_m\sim S$. Take $h=q_m$, or any $h\sim S/2$. Then $`B^*>0`$ eventually and

~~~math
 \boxed{\begin{aligned}
    (1+o(1))s^2/4&\le\gamma=o(s),
    \\ \nu\{v\ge u\}&\ll \min(1,\gamma/u,s^2/u^2)\qquad (0\lt u\le2),
    \\ \mathbb E_\nu v^a&=o(s^a)\qquad (0\lt a<2\text{ fixed}),
    \\ \mathbb E_\nu v^2&\le(1+o(1))s^2/2 .
 \end{aligned}}                                                       \tag{1}
~~~

There is a matching lower bound at almost all nearby widths. For each fixed $C>0$ put $M=\lfloor C/s\rfloor$. With $h=q_m$ at each width,

~~~math
     \boxed{\displaystyle
       \frac1M\sum_{m=n-M}^{n-1}
           \left|\frac{\mathbb E_\nu v^2}{s^2}-\frac12\right|
                      \longrightarrow0 .}                             \tag{2}
~~~

The same holds if $2h/S\to1$ uniformly in the indicated interval. For every fixed $L>0$ the region $v\le Ls$ has mass tending to one but contributes $o(s^2)$ to the second moment by $v^2\le Ls v$ there. The complementary region carries the second moment in (2).

In particular a lower bound $\mathbb E_\nu v\ge c s$ for some absolute $c>0$ at every sufficiently small-rate first crossing at $m=n$ would suffice for the gap. Another sufficient estimate uses just the characters with $\chi(x)=1$, as shown below. Neither bound is established here.

## Two identities at a finite prime

For fixed $h$ let $`B^*_l`$ count ordered pairs at width $l$ with equal nonzero sums. Translating a pair of subsets by one multiplies both sums by $x$. Thus $`B^*_m-B^*_{m-1}`$ counts pairs using position zero and is nondecreasing in $m$. The conditional chance of using the last site also equals $\gamma$. By orthogonality, for every integer $j$,

~~~math
       c_j=\mathbb E_\nu\chi(x)^j
            =\frac{\sum_{a\ne0} f(a) f(x^j a)}{B^*}
            \ge (1-|j|\gamma)_+ .                                    \tag{3}
~~~

Indeed $c_{-j}=c_j\ge0$. For $0\le j\le m$ translate just the second set of each pair on the first $m-j$ sites by $j$. This gives $`c_j\ge B^*_{m-j}/B^*_m`$, and telescoping gives the claim. For $j>m$ use $\gamma\ge1/m$ by the same telescoping.

For $0<u\le2$ take $l=\lceil4/u\rceil$. On $v\ge u$ the modulus of the average of $\chi(x)^j$ over $0\le j<l$ is at most $2/(lu)\le1/2$. By (3) the expected deficit of the real part from one is at most $(l-1)\gamma/2$. Therefore

~~~math
                \nu\{v\ge u\}\le 4\gamma/u .
~~~

Moreover if $`r=\mathop{\mathrm{ord}}_p(x)>2/\gamma`$ then

~~~math
       \boxed{\displaystyle
           r\,\nu\{\chi(x)=1\}=\sum_{j\bmod r} c_j
            \ \ge\sum_{j\in\mathbb Z}(1-|j|\gamma)_+\ge 1/\gamma .}    \tag{4}
~~~

The last sum bounds the integral by convexity on the positive half-line. Thus an upper bound $O(1/s)$ on the left would suffice at the same crossings, since $r\gamma\to\infty$ on the sequence.

For the second identity, let $b(a)$ count $(h-1)$-sets of $I=[1,m)$ with sum $a$. Write $G(y)=\sum_a b(a)b(a+y)$. The two functions $f(a)$ and $f(x^{-1}a)$ have the same contribution from $h$-sets on $I$. Their remaining parts are $b(a-1)$ and $b(a-g_m)$. Their difference vanishes at zero since $x^{-1}0=0$. Hence

~~~math
       \boxed{\displaystyle
       \mathbb E_\nu v^2=2(1-c_1)
                    =\frac{2G(0)}{B^*}
                       \left(1-\frac{G(g_m-1)}{G(0)}\right).}          \tag{5}
~~~

Here $G(0)/B$ is exactly the probability of **both** sets using the first position, given equality including zero.

## Passing from disjoint to independent pairs

Use the sequence in the end-gap theorem and its [uniform deletion estimate (15)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#uniform-control-after-arbitrary-deletions), which also gives the assertion about $q_m$. We recall the needed [Tauberian estimates](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle). On any $I$ omitting $o(n)$ sites, when $2l/S\to1$,

~~~math
       D_l^I=e^{-S+o(S)},\qquad
       D_{l-1}^I/D_l^I\to1,\qquad
       \max_y D_l^I(y)/D_l^I\to1 .                                  \tag{6}
~~~

Also $\ln n=o(S)$ and $ns^2\to\infty$. Indeed $s\sim H$ for a nontorsion unit of log measure $H\to0$ and degree at most $\sqrt n$ on this sequence, so the [height lower bound (10)](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md#nontorsion-factors-and-all-multiplicities) suffices.

For two independent uniform $h$-sets on $[0,m)$ let $K_0$ count their common positions. The unconditional chance of $K_0=0$ is $\exp(-O(h^2/m))=e^{-o(S)}$. Hence $B/\binom mh^2\ge e^{-S-o(S)}$ by (6). For just one $h$-set, the [upper bound for arbitrary signs](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#upper-bound-from-a-single-transform) at $k=h$, $\lambda=1/2$ with every sign positive gives

~~~math
       \frac{\max_a f(a)}{\binom mh}
                          \le \exp\left(-\frac{1+\ln2}{2}S+o(S)\right),
       \qquad f(0)^2/B\le \exp(-(\ln2)S+o(S)).                         \tag{7}
~~~

In particular zero is negligible even on the $s^2$ scale.

Given equal sums including zero, write $p_k=\Pr(K_0=k\mid\text{equality})$. For any fixed $0<\delta<1$ the tail $k\ge\delta h$ has probability at most $\exp(-c_\delta S\ln(1/s))$ for some $c_\delta>0$. Indeed before conditioning use $\binom hj(h/m)^j$ with $j=\lceil\delta h\rceil$ and then divide by the lower bound for equality. For $l=h-k$ the actual count of pairs at $k$ is

~~~math
       B p_k=\frac{m!}{l!^2 k!(m-2h+k)!}\,D_l^{[0,m)} .
~~~

Here $D_0^I=1$. In particular

~~~math
       (k+1)p_{k+1}=\frac{(h-k)^2}{m-2h+k+1}
                    \frac{D_{h-k-1}^{[0,m)}}{D_{h-k}^{[0,m)}}p_k
                                     \qquad(k=o(h)).
~~~

Sum through a cutoff $k\le\delta_n h$ with $\delta_n\downarrow0$ slowly enough that the remaining tail times $h$ tends to zero, possible by the fixed-$`\delta`$ bounds. By (6) the conditional mean of $K_0$ is $(1+o(1))h^2/m$.

For each $k$, the two disjoint remainders are uniform subject to equality, and the common part is a uniform $k$-subset of the unused positions. For $k\le\delta_n h$ the chance the first site is in either remainder is $o(s)$ uniformly by (15). The probability it belongs to the common part is therefore $(1-o(1))k/(m-2l)$. Summing and using (7) gives

~~~math
           G(0)/B^*\sim h^2/m^2\sim s^2/4,\qquad
                      (1+o(1))s^2/4\le\gamma=o(s).                   \tag{8}
~~~

This proves the second moment upper bound by (5). The tail in (1) follows from (3) and Markov's inequality. More precisely, split the integral of $`a u^{a-1}\nu\{v\ge u\}`$ at $\gamma$ and $s^2/\gamma$ to get

~~~math
        \mathbb E_\nu v^a\ll_a
        \begin{cases}
           \gamma^a,& 0\lt a<1,
           \\ \gamma(1+\ln(s/\gamma)), & a=1,
           \\ \gamma^{2-a}s^{2a-2},&1\lt a<2.
        \end{cases}
~~~

This proves (1).

## Averaging the correlation between the two ends

To finish (2), we show that $G(g_m-1)/G(0)$ tends to zero in mean on the specified interval. For each $m$ take $I=[1,m)$ and independently sample two $(h-1)$-sets there. Conditional on the **number** $k$ of common positions alone, their difference has law $D^I_{h-1-k}(y)$. As above the terms $k>\delta_n(h-1)$ contribute $o(1)$ to $G(y)/G(0)$ uniformly in $y$, on choosing $\delta_n\downarrow0$ sufficiently slowly. Indeed their unconditional probability divided by the probability of equality tends to zero. The remaining terms give a weighted sum of $D^I_l(y)/D^I_l$ with nonnegative weights of total at most one, with $2l/S\to1$ uniformly.

Use the [exponential comparison (5)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#comparing-an-exact-coefficient-with-an-exponential-weight) at fixed $1<\sigma\le2$ and $t=\sigma s$. Let $\xi$ be uniform modulo $p$ and $\phi$ an independent uniform angle. Write $\theta_i=2\pi\xi g_i/p+\phi$ and $\mathbb E_J$ for expectation after tilting by $\exp(t\sum_{j\in J}\cos\theta_j)$ and normalizing. The comparison and the [monotonicity of cosine means](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights) give

~~~math
     \frac{G(g_m-1)}{G(0)}
         \le\mathbb E_{[0,n)}\cos(\theta_m-\theta_0)+o(1).
~~~

Indeed the comparison first gives the expectation on $I$ for each retained $l$. This is nonnegative by Fourier expansion and only increases on adding all missing sites. The error is uniform by applying the comparison to arbitrary sequences of the retained indices.

Put $J=[0,n-M)$, $F=t\sum_{m=n-M}^{n-1}\cos\theta_m$. The [endpoint increment formula (4)](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights), summed over the $M$ insertions, gives

~~~math
     1+\tfrac12\mathbb E_J F^2\le\mathbb E_J e^F
                        =\exp(C(\sigma-1)+o(1)).
~~~

All moments of $F$ under this tilt are nonnegative by expanding into characters. Since $|F|\le 2C$, we have $\mathbb E_{[0,n)}F^2\le e^{2C}\mathbb E_J F^2$. Also

~~~math
     \mathbb E_{[0,n)}
       \left|\frac1M\sum_{m=n-M}^{n-1} e^{\mathrm i\theta_m}\right|^2
             \le \frac{2}{(Mt)^2}\mathbb E_{[0,n)}F^2 .
~~~

This follows from $2\cos u\cos v=\cos(u-v)+\cos(u+v)$ and nonnegativity of all cosine means of characters. Cauchy–Schwarz bounds the average correlation with $e^{\mathrm i\theta_0}$ by the square root of this last bound. Taking the upper limit first and then $\sigma\downarrow1$ gives zero since $Mt\to C\sigma$. This proves (2) by (5) and (8).

## A single nontrivial character averaged over reductions

There is also a version of the peak bound (4) using one prescribed character of large prime order per multiplier. At $m=n$, $h=q_n$, take the unit $\beta$ of degree at most $\sqrt n$ supplied by the sequence. Write $X=2^n$, let $Q$ be the first prime at least $X^{1/1024}$ and take $k=\lfloor\sqrt n\rfloor !$. Use all pairs $(p',x')$ with $p'\in(X/2,X]$ prime, $p'\equiv1\bmod Q$, and $x'$ a scalar reduction of $\beta$ outside $(\mathbb F_{p'}^\times)^Q$. Take $\chi_{x'}$ of order $Q$ with $\chi_{x'}(x')=\exp(2\pi\mathrm i/Q)$. Denote by $f_{x'}$ the corresponding representation count. Then

~~~math
    \boxed{\displaystyle
      \mathbb E_{(p',x')}
       \frac{\left|\sum_{a\ne0} f_{x'}(a)\chi_{x'}^k(a)\right|^2}{B^*}
                        \ge \frac1\gamma-o(1).}                       \tag{9}
~~~

In particular $s$ times this mean tends to infinity. The original $\gamma$ and $`B^*`$ apply throughout, since at every scalar reduction a nonzero difference of readings has absolute norm at most $n^{\deg\beta}e^{nH}=e^{o(n)}<X/2$. Thus the equalities, zeros and multiplicities are exactly those at $\beta$ itself.

Here are the details of the weighted application of the [character comparison](which-characters-detect-ordinary-binary-orbits-at-one-index.md#splitting-counts-and-independent-ratios). By its splitting calculation the ratio of the number of pairs to the number of indicated primes is $1-1/Q+O(X^{-1/50})$. For a ratio $z$ of nonzero native readings multiplicatively independent of $\beta$, the mean of $\chi_{x'}^k(\bar z)$ is $O(X^{-1/50})$. For a dependent ratio the [factorial choice of index](which-characters-detect-ordinary-binary-orbits-at-one-index.md#dependent-ratios-and-the-growth-criterion) gives mean $1+O(X^{-1/1024+o(1)})$. These estimates are uniform for this varying unit, since its degree is at most $n$, its log measure tends to zero, and the chosen readings belong to its ordinary support at width $n$.

Expand the square in (9). The sum of all normalized pair weights is at most the number of distinct readings by Cauchy–Schwarz, hence at most $e^S=X^{o(1)}$. Thus the total error is $o(1)$ and the main term keeps all dependent ratios with nonnegative weights. In particular it includes every ratio $\beta^j$ for $j\in\mathbb Z$, with no duplication since $\beta$ is nontorsion. Translating one of the two sets in the common interval as in (3) bounds the weight at each such ratio from below by $(1-|j|\gamma)_+$. Summation proves (9).
