# Constructing multipliers with small loss from earlier binary words

We give an upper bound on the [two-count Abel test](an-abel-bound-using-only-the-word-and-its-double.md#two-counts) using **earlier finite counts**. The starting multiplier can be chosen arbitrarily at sufficiently small rate. Its normalized log count at twice the original length is an upper bound on a new rate meeting the prescribed loss test. When a minimizer already has relative loss $O(1/j)$ at width $2^j$, the length enlargement needed for the test with exponent $1+\epsilon$ is only $O(j^\epsilon)$.

## The construction in prime fields

For each index $j$ take primes $p$ of $m=2^j$ bits and multipliers $y$ of order at least $m$. Use the log count

~~~math
        S_l(y)=\ln\#\left\{\sum_{i=0}^{l-1} a_i y^i:
                                     a_i\in\{0,1\}\right\}.
~~~

Put

~~~math
       u=S_m(y)/m,\qquad b=\frac{2S_m(y)-S_{2m}(y)}{S_m(y)},\qquad
       G(u)=u^{-1/3}\ln(1/u).
~~~

Write $R_j$ for the minimum of $u$ over these pairs. Fix any $\epsilon>0$. Write $V_k$ for the minimum at index $k$ restricted by $b\le k^{-1-\epsilon}$ in the notation at that index, using infinity for the empty minimum.

**Theorem 1.** There are constants $C=C_\epsilon$ and $c>0$ for which the following holds for large $j$ and sufficiently small $u$. For $k\ge j+2$ we have

~~~math
            \boxed{\displaystyle
                 V_k\le\frac{S_{2m}(y)}{2m}
                              =(1-b/2)u}                             \tag{1}
~~~

in either of the following ranges.

* For any starting pair it suffices that

~~~math
                        2^{k-j}\ge C j^{2+\epsilon} b/G(u).
                                                                         \tag{2}
~~~

* If $u\le 2 R_j$ and $j b\le c G(u)$ it suffices that

~~~math
                        2^{k-j}\ge C j^{1+\epsilon} b.                 \tag{3}
~~~

In the limiting regime $u\to0$, pairs giving the bound in (1) and passing the test exist at $2^{n-o(n)}$ primes of $n=2^k$ bits. The construction can give order greater than $p_{\rm new}^{1/3}$. The multiplier at the longer width comes from an algebraic lift of the starting one or a power of that lift.

**Consequences.** Define $U_j=\min_{3\le i\le j}R_i$, put $\tau=10^{-18}$ and use the [log ratio](an-abel-bound-using-only-the-word-and-its-double.md#two-counts)

~~~math
                      A_k=\ln\frac{\min(V_k,\tau)}{\min(R_k,\tau)}.
~~~

If uniform growth fails, then $R_j\to0$ and $U_j\to0$. Write $L=\lceil(2+\epsilon)\log_2 k\rceil$. Then at every sufficiently large $k$,

~~~math
      \boxed{\displaystyle
          0\le A_k\le \ln(U_{k-L}/R_k)\le \ln(U_{k-L}/U_k) .}         \tag{4}
~~~

In particular

~~~math
        \limsup_{N\to\infty}
           \frac{\displaystyle\sum_{k=3}^N A_k/\ln k}
                {\ln(1/U_N)}
                     \le \frac{2+\epsilon}{\ln2}.                     \tag{5}
~~~

If for some fixed $M$ every sufficiently late index $j$ has a minimizer with $j b\le M$, one can replace $L$ in (4) by $\lceil\epsilon\log_2 k\rceil+O_{M,\epsilon}(1)$ and the ratio in (5) **converges to $\epsilon/\ln2$**. We also give a bound separating out the cost of indices with larger $j b$ below.

The question of giving a bounded upper estimate for the numerator in (5) remains open. The construction bounds it in terms of a running minimum that can still tend to zero in this argument.

## From the first two counts to one algebraic unit

We prove the estimates in the limit $j\to\infty$, $u\to0$. All implicit constants are absolute unless a parameter is indicated. Uniformity in this limit gives the assertions for sufficiently large $j$ and sufficiently small $u$.

Use the [weighted lift](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at parameter $\lceil(\ln2)/u\rceil-1$. Let $\beta$ be its nontorsion unit of degree $d$ and log measure $H$, reducing to $y$. Write $F$ for the full polynomial gcd at threshold $\ln\sqrt2$ in width $m$, $f=\deg F$, $H_0=\ln M(F)$ and $X=mu-mH_0$. We have $H\le H_0\le u$ and $X>0$. Use $S_l$ also for algebraic readings. The full gcd agrees at $\beta$ and $y$ and

~~~math
      S_m(\beta)=mu+o(X),\qquad
      S_{2m}(\beta)=S_{2m}(y)+o(X).
~~~

Indeed the lifted range contains both words. The log errors are $O(f U e^{-2U})=o(X)$ for the parameter $U\to\infty$ of that lift, since $f\ln(1/u)\ll X$. The [native two-block bound (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) now gives

~~~math
             X\ll mu b,\qquad
             d\ll X/G(u)\ll mu b/G(u).                               \tag{6}
~~~

The degree bound here is part of the weighted lift. In particular $b>0$.

We will need the **exact** comparison with the modular count at $2m$. Write $H_2$ for the log measure of the native full gcd at width $2m$, and $X_2=S_{2m}(\beta)-2mH_2$. By inclusion of the shorter minimizing rows $H_2\le H_0$. The [shorter word estimate (5)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) gives

~~~math
        mH_0+X\le S_m(\beta)\le mH_2+O(X_2),
                        \qquad X\ll X_2 .
~~~

Apply the two-block bound at $2m$. It gives $S_{4m}(\beta)\le 2 S_{2m}(\beta)-c_1 X_2<2S_{2m}(y)$ eventually. Thus by concatenating blocks, at every multiple $n$ of $4m$,

~~~math
                  \frac{S_n(\beta)}n<\frac{S_{2m}(y)}{2m}.             \tag{7}
~~~

## Choosing a power and reducing it

For (2) we want a log measure uniformly comparable to $u$ without increasing the degree. If $H\ge u/8$, put $\gamma=\beta$. Otherwise square repeatedly until the log measure first reaches $u/8$ and call the resulting unit $\gamma$. Indeed squaring multiplies the absolute logarithmic height by two and either leaves the degree fixed or halves it. Thus the log measure either doubles or stays unchanged, and is unbounded along the iteration since height tends to infinity. In the second case $u/8\le\ln M(\gamma)<u/4$. In both cases $\deg\gamma\le d$.

For $n=2^k$ the embedding box upper bound and [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) give

~~~math
       u/8\le\ln M(\gamma)
              \le S_{2n}(\gamma)/(2n)\le S_n(\gamma)/n
                           \le\ln M(\gamma)+O(d k/n).
~~~

By (6) and (2), taking $C$ sufficiently large gives $d k/n\le c_2 u/k^{1+\epsilon}$ with $c_2$ as small as required. For $k\le2j$ this follows directly with a factor $2^{2+\epsilon}$. For $k>2j$ it follows by $b\le1$, $G(u)>1$ and exponential decay of $2^{j-k}$. This proves the required relative loss at $n$. When $\gamma=\beta$ the rate comparison is (7). Otherwise $S_n(\gamma)/n<u/3$ eventually, while $S_{2m}(y)/(2m)\ge u/2$ by containment.

To reduce to the required prime size, the [prime count with trivial extension](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) applies. Indeed the log discriminant is at most $d\ln d+2d\ln M(\gamma)=o(n)$ and $d\ln n=o(n)$. This gives the stated number of primes with the asserted order. Every binary partition through width $2n$ is preserved, since a nonzero difference has log absolute norm at most $d\ln(2n)+2n\ln M(\gamma)=o(n)$. This proves (1) in the first range.

## Better transfer at small relative loss

Assume $u\le 2R_j$ and $j b\le c G(u)$. We prove first that **the only nontorsion factor of $F$ is the minimal polynomial of $\beta$, with multiplicity one**. By the embedding box estimate,

~~~math
              u\le S_m(\beta)/m\le H+O(dj/m)
                               \le H+O(cu).
~~~

If there were another nontorsion irreducible factor, even a repeat, its log measure would thus be $O(cu)$. Its degree $e$ is $O(X/G(u))$ by the [degree estimate for every factor (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess). For clarity, the inputs there are $H_0\le u$, $f+E_F(m)\ll X$ and the shorter width $\lceil X/u\rceil$, with $E_F(m)$ the log shift volume minus $mH_0$. The first two follow from the [full gcd estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $\beta$ since the native excess is $X+o(X)$. Thus the proof applies here independently of how the starting pair was chosen. In particular $e j/m\ll cu$. We could reduce a root of this other factor at an $m$-bit prime by the same prime count, with order at least $m$. By the embedding bound its rate there is $O(cu)<u/2\le R_j$ if $c$ is sufficiently small. This is impossible. Hence $H_0=H$ and $H\ge 3u/4$ by decreasing $c$ once more.

For $k-j\ge(3+\epsilon)\log_2 j$ the proof of (2) already applies. In the remaining range, $f\ll X/\ln(1/u)$ implies

~~~math
                f/m\ll u b/\ln(1/u)\ll u^{2/3}/j .
~~~

Use the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) and $E_F(m)+f\ll X$ to obtain

~~~math
          E_F(n)\ll X\left(1+\frac{1+\ln(n/m)}{\ln(m/f)}\right)
                              \ll_\epsilon X.
~~~

The [recurrence volume upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) applied to remainders modulo $F$ therefore gives $S_n(\beta)\le nH+O_\epsilon(X)$. The native lower bound gives $S_{2n}(\beta)\ge 2nH$. Consequently

~~~math
          \frac{2S_n(\beta)-S_{2n}(\beta)}{S_n(\beta)}
                                \ll_\epsilon 2^{j-k} b.
~~~

This meets the required bound by (3) with $C$ sufficiently large. Here $d k\ll m u$ by (6), so $d\ln n=o(n)$ again. We may reduce at $n$ bits preserving both partitions. Together with (7) this proves Theorem 1.

## Charging the actual earlier decreases

Suppose uniform growth fails. For each $j$ take $b_j$ to be the least $b$ among pairs attaining $R_j$. Set $G_j=G(R_j)$ and $D_j=\ln(U_{j-1}/U_j)$ for $j\ge4$. For all sufficiently large $j$ define

~~~math
     l_j=\begin{cases}
           \max(2,\lceil\log_2(C j^{1+\epsilon} b_j)\rceil),
                                      & j b_j\le c G_j,
           \\ \max(2,\lceil\log_2(C j^{2+\epsilon} b_j/G_j)\rceil),
                                      & j b_j> c G_j .
         \end{cases}
~~~

Here $b_j>0$ by (6). Because $G_j\to\infty$, the maximum of $l_j$ over all sufficiently late $j\le k$ is at most $\lceil(2+\epsilon)\log_2 k\rceil$ for large $k$. An index attaining $U_{k-L}$ tends to infinity, and by (1) at that index $V_k\le U_{k-L}$. This proves (4).

More precisely, with a sufficiently late starting index $j_0$, for all sufficiently large $k$,

~~~math
          A_k+\ln(R_k/U_k)
             \le\sum_{\substack{j_0\le j\le k\\k\lt j+l_j}}D_j .          \tag{8}
~~~

Indeed the cap is inactive by (4) and the underlying construction. Take the last $j\ge j_0$ with $D_j>0$ and $j+l_j\le k$, which exists eventually since $U_k\to0$. By (1) we have $V_k\le U_j$, and all later positive decreases occur in the sum on the right.

Sum (8) after division by $\ln k$. For $N\to\infty$ this gives the estimate

~~~math
       \sum_{k=3}^N\frac{A_k}{\ln k}
            \le O(1)+\sum_{j=j_0}^N\frac{l_j D_j}{\ln j}.              \tag{9}
~~~

This proves (5) by $\sum_{j=j_0}^N D_j=\ln(1/U_N)+O(1)$. Moreover one has explicitly

~~~math
  \begin{aligned}
      \sum_{k=3}^N \frac{A_k}{\ln k}
       &\le \frac{\epsilon}{\ln2}\ln(1/U_N)+O(1)
        + \sum_{j=j_0}^N\frac{D_j}{\ln j}\,
           \left(C_\epsilon+\log_2^+(j b_j)
                 +\mathbf 1_{\{j b_j>c G_j\}}\log_2^+(j/G_j)\right).
  \end{aligned}                                                       \tag{10}
~~~

Here $\log_2^+ x=\max(0,\log_2 x)$. Thus only large values of the relative loss at **strict records** can raise the leading upper coefficient beyond $\epsilon/\ln 2$. Even the term $C_\epsilon\sum D_j/\ln j$ is $o(\ln(1/U_N))$ by splitting at a fixed large index.

### A uniform quadratic saving

Write $T_j=\ln(1/U_j)$. At strict records $j$ we have $\ln G_j\ge T_j/3$ eventually. Using (2) alone to choose the waiting length, we can therefore take

~~~math
       l_j\le \frac{(2+\epsilon)\ln j-T_j/3}{\ln 2}+O_\epsilon(1).
~~~

Indeed $b_j\le1$ and $T_j\le3\ln j+O(1)$ by the [all-prime bound](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and the [degree estimate](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error). Thus the right side tends to infinity. Partial summation gives $\sum_{j=j_0}^N D_j/\ln j=O(\ln\ln N)$. Since $2D_jT_j\ge T_j^2-T_{j-1}^2$, (9) yields

~~~math
        \boxed{\displaystyle
        (\ln 2)\sum_{k=3}^N\frac{A_k}{\ln k}
           \le (2+\epsilon)T_N-\frac{T_N^2}{6\ln N}
                          +O_\epsilon(\ln\ln N).}                     \tag{11}
~~~

In particular the right side is at most $(9/2+3\epsilon)\ln N+O_\epsilon(\ln\ln N)$, since $T_N\le3\ln N+O(1)$. This last upper bound on the weighted sum also holds under uniform growth by [the convergent direction of the Abel criterion](an-abel-bound-using-only-the-word-and-its-double.md#the-upper-comparison). If $T_N/\ln N\to\lambda>0$ under failure, (9) with the same waiting length gives the sharper upper coefficient $(2+\epsilon-\lambda/3)/\ln 2$ in (5), by summing $D_j T_j/\ln j=(\lambda+o(1))D_j$.

### The coefficient under a bound on the relative loss

Suppose $j b_j\le M$ eventually for some fixed $M$. Then $l_j\le \epsilon\log_2 j+O_{M,\epsilon}(1)$ eventually. This gives the asserted shorter lag in (4), and (10) yields the upper coefficient $\epsilon/\ln2$.

To see the matching lower coefficient, first note that $R_j$ is eventually decreasing. At a pair attaining $R_j,b_j$ we have $d j=o(m)$ by (6). Reduce $\beta$ at a $2m$-bit prime as above. By the two-block bound at $\beta$,

~~~math
       R_{j+1}\le S_{2m}(\beta)/(2m)
                         \le u-c_3 X/m\lt u .
~~~

In the other direction reduce the same unit at an $m/2$-bit prime and apply the shorter word estimate. This gives $R_{j-1}\le H_0+O(X/m)\le R_j(1+O_M(1/j))$. Thus $U_j=R_j$ eventually, and $\ln(1/R_k)=\ln(1/U_N)+o(1)$ uniformly for $N-O(\ln N)\le k\le N$. Apply the [telescoping integral (8)](an-abel-bound-using-only-the-word-and-its-double.md#a-telescoping-integral) for any fixed $0<a<\epsilon$ in place of its parameter $c$. Its last unit interval uses only such indices. Therefore

~~~math
             \ln(1/U_N)\le O_a(1)
                            +\frac{\ln2}{a}\sum_{k=3}^N A_k/\ln k.
~~~

Letting $a$ tend to $\epsilon$ after taking the limit inferior proves the matching coefficient and completes the comparison.
