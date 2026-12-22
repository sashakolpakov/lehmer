# The cost of changing minimizers before a stride loss

Take $n=2^j$ and minimize the log number $`S_j`$ of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ over $n$-bit primes and multipliers of order at least $n$. Write $`s_j=S_j/n`$. For a minimizing pair let $`F_m`$ be its log count on just the first $m$ sites. Thus $`F_n=S_j`$. The earlier minimum $`S_{j-r}`$ uses primes of **bit length** $2^{j-r}$, while $`F_{2^{j-r}}`$ uses the original pair.

For all sufficiently large $j$ use the integer lags

~~~math
    3\log_2\ln j\le r\le (\ln j)^{1/3},\qquad m=2^{j-r}.
~~~

One may use just the smallest such lag. Put

~~~math
    R_j=\min_r\frac{(F_m-S_{j-r})_+}{S_j},\qquad
    C_j=\min_r\frac{F_m-ms_j}{S_j}.
~~~

Here $`C_j\ge0`$ by concatenation. The first quantity measures how much the current minimizer loses against the minimum at a shorter width. The second compares that prefix with the rate of the very same word.

Use the fractional stride losses $`L_j(k)`$ on this pair from the [deletion experiment](an-abel-series-for-deleting-residue-classes-in-the-original-word.md). Fix $K\ge2$. Let $`B_j`$ be the maximum of the following quantities.

* Take $`L_j(k)`$ at any stride $`2\le k\le (\ln 2)/(68s_j)`$ that is two or odd with no two distinct prime divisors $l,r$ satisfying $l\mid r-1$.
* Take $`\sum_{k\in A}L_j(k)`$ for any pairwise coprime subset $A$ of $`\{2,\ldots,K\}`$.

The second option includes a single fixed stride. All quantities inside a comparison use **one** minimizing pair.

## A convergent remainder

If uniform exponential growth fails, for every fixed $\epsilon>0$,

~~~math
   \boxed{\displaystyle
    \sum_j \min\left\{e^{-2\sqrt{\ln j}},
          \ \max_{\rm ties}\big[B_j-(1+\epsilon)R_j\big]_+\right\}<\infty .}
                                                                        \tag{1}
~~~

In particular on indices where a chosen minimizer is still optimal at **any** of the shorter widths, the stride losses themselves have finite sum after this cap. The same holds if the excesses $`R_j`$ there have finite sum. Thus it would suffice to force $`B_j\ge c/j`$ for some $c>0$ on such a set of divergent reciprocal sum. More generally, for any fixed $`0<\delta<1`$, the set on which some tie satisfies

~~~math
               B_j\ge c/j,\qquad R_j\le(1-\delta)B_j
~~~

has finite reciprocal sum under failure. This follows by taking $`(1+\epsilon)(1-\delta)<1`$. The [logarithmic estimate](a-logarithmic-bound-for-capped-losses-at-odd-prime-strides.md) for the entire sequence would allow a loss of size $1/j$ at every index.

Conversely, under uniform growth $`s_j`$ is bounded below, so for sufficiently large fixed $K$ one has $`B_j\ge1/2`$ eventually by the number of remaining sites. Also $`R_j,C_j\le m\ln 2/S_j=o(1)`$ using any allowed lag. The series in (1) then diverges. Its coefficients are nonnegative, so convergence is equivalent to boundedness of the Abel averages $`\sum_j a_j z^j`$ without a prefactor, where $`a_j`$ is the summand and $`0<z<1`$. The needed lower bound is open.

## A leading term from a shorter prefix

Write $`h_v`$ for the least positive log Mahler measure of an algebraic unit of degree at most $v$, and $`g_j=h_{2^j}`$. We first work on **any** sequence of minimizing pairs with

~~~math
          s_j\to0,\qquad
          1\le s_j/g_j\le 1+O(\tau_j),\qquad
          \tau_j=e^{-\sqrt{\ln j}}.                                  \tag{2}
~~~

Let $z$ be the full-width lift from [the comparison of several strides](loss-on-iterating-several-strides.md#the-lift-and-the-cost-of-reduction). Write $P$ for its minimal polynomial, $d=\deg P$, $H=\ln M(P)$ and $`X=S_j-nH`$. We claim, uniformly in the displayed lags,

~~~math
       \boxed{\displaystyle F_m=mH+X+o(X),\qquad
         C_j=(1+o(1))X/S_j,\qquad B_j\le(1+o(1))C_j.}                 \tag{3}
~~~

The cited comparison gives $`g_j\le H\le s_j`$, $X>0$, $d=o(X)$, and a discrepancy $O(d)$ between the native and prime counts in logarithms on every mask. In particular $`X\ll \tau_j S_j`$. Define $`E_P(v)`$ as the log Euclidean volume of the first $v$ coefficient shifts of $P$ minus $vH$, and put

~~~math
    U_v(P)=\tfrac12\sum_{P(y)=0}\ln^+
                  \frac{\min(v,1/|\ln|y||)}{d},
        \qquad 1/0=\infty .
~~~

By [equation (6) of that comparison](loss-on-iterating-several-strides.md#the-extra-loss-at-a-product),

~~~math
                      X=E_P(n)+U_n(P)+o(X).                          \tag{4}
~~~

In particular $`E_P(n)\ll X`$. The same equation at the product of any of the fixed coprime strides, together with [the lower bound (2) there](loss-on-iterating-several-strides.md#combining-losses-on-one-word), gives $`S_j\sum_{k\in A}L_j(k)\le X+o(X)`$. There are only finitely many products, and rotation resultants in that lower bound have nonnegative logs. For the moving strides use the [pointwise bound at the original prime](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime), giving $`S_j L_j(k)\le X+o(X)`$ as well.

We justify preserving the excess at $m$, where the pair need not minimize. We have $X=o(mH)$ since $`2^r\tau_j=o(1)`$, and $\ln(m/d)\gg\sqrt{\ln j}$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
    0\le E_P(n)-E_P(m)
      \ll d+\frac{1+\ln(n/m)}{\ln(m/d)}(E_P(m)+d)=o(X).
~~~

For the radial term the elementary difference bound $d\ln(n/m)/2$ need not suffice. Instead for $v\ge m>d$ every summand that increases already contributes $\ln(m/d)/2$ at $m$. Thus

~~~math
     0\le U_n(P)-U_m(P)\le U_m(P)\frac{\ln(n/m)}{\ln(m/d)}=o(X).
~~~

We now check the inputs of the [accuracy proof (6) for one class](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#accuracy-for-one-class) at $m$. Its [volume bounds (3)–(4)](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#volumes-and-a-first-collision) give $`U_m(P)\le E_P(m)+O(d)`$, so $`Y=E_P(m)\asymp X`$ by (4). They also give a native log count at most $mH+O(Y)$, using $d(1+\ln(1+Y/d))=o(Y)$. The [full gcd estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give a monic gcd $G$ at threshold $\ln\sqrt2$ with unit ends, multiple of $P$, of degree $o(Y)$ and excess $`E_G(m)=O(Y)`$. Moreover

~~~math
                m\ln M(G/P)\le O(Y)=o(m g_j).
~~~

Thus $G/P$ is cyclotomic, allowing the polynomial one. Its excess is $O(Y)$ by the [cyclotomic comparison (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison).

For any arbitrarily large fixed list of auxiliary primes $l$, the roots of $P$ remain distinct after powering by each $l$ by [the fixed-power conclusion at the original prime](loss-on-iterating-several-strides.md#fixed-powers-at-this-prime). The powered polynomials are pairwise coprime by their distinct absolute logarithmic heights. Their excesses at $m$ are at most $`E_P(2lm)+dlH=Y+o(Y)`$ by [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) and the same width comparison. These are all the inputs to the negative correlation and projected volume steps of the cited accuracy proof. In particular the exclusion of an extra nontorsion factor above replaces the only use there of global minimization at a related width. We obtain

~~~math
           F_m=mH+E_P(m)+U_m(P)+o(Y)
~~~

after the $O(d)$ reduction error. This proves the first formula of (3). Subtracting $`ms_j=mH+2^{-r}X`$ proves the second, and the stride bounds prove the third.

## Summing the change of reference width

Assume failure. By the [degree comparison (5)](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime) and the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights),

~~~math
      g_i\le s_i\le g_{i-\lceil7\log_2 i\rceil}+O(i^{-6}),
           \qquad g_i\gg i^{-3},\qquad g_i\to0 .
~~~

Put $`a_j'=\lceil9\log_2 j\rceil`$ and $`v_j=\ln(g_{j-a_j'}/g_j)`$. The degree minima decrease, so

~~~math
                  \sum_{j\le T}v_j\ll (\ln(2+T))^2 .                \tag{5}
~~~

Indeed each consecutive log drop occurs $O(\ln(2+T))$ times and their sum is $O(\ln(2+T))$. On $`v_j>\tau_j`$ the cap in (1) costs at most $`\tau_j v_j`$, summable by (5), for example by grouping $`2^i\le\ln j<2^{i+1}`$.

Otherwise (2) holds. For every allowed lag, $`s_{j-r}`$ and $`s_j`$ both lie between $`g_j`$ and $`g_{j-a_j'}+O(j^{-6})`$. Thus

~~~math
       |R_j-C_j|\ll (\ln j)^{-3}(v_j+j^{-3}).
~~~

This follows by subtracting the two reference values, dividing by $`S_j`$, using $m/n\le(\ln j)^{-3}$, and taking positive parts and minima. The right hand side is summable by (5), since the same groups contribute $O(2^{-i})$. Now (3) gives $`B_j\le(1+\epsilon)C_j`$ eventually on these indices, uniformly in the tie. This proves (1).

## An uncapped test with one later count

One can omit the cap by an observable restriction. Keep only indices satisfying

~~~math
            s_j\le(1+\tau_j)s_{j+\lceil9\log_2 j\rceil}.              \tag{6}
~~~

Replace $`S_{j-r}`$ in $`R_j`$ by $`\min(S_{j-r},2ms_j)`$ and denote the result by $`R_j'`$. Under failure,

~~~math
   \boxed{\displaystyle
      \sum_{j\text{ satisfying }(6)}
          \max_{\rm ties}[B_j-(1+\epsilon)R_j']_+<\infty .}            \tag{7}
~~~

Indeed the upper degree comparison at the later index gives $`s_{j+\lceil9\log_2 j\rceil}\le g_j+O(j^{-6})`$, so (2) follows on the entire selected set. The reference change now costs at most $`O((\ln j)^{-3}(\min(1,v_j)+j^{-3}))`$ by the preceding comparison when $`v_j\le1`$ and by truncation otherwise. This proves (7). With $`C_j`$ in place of $`R_j'`$ the summands vanish eventually.

Under uniform growth (6) holds infinitely often. Otherwise start at a sufficiently large index and iterate $`j\mapsto j+\lceil9\log_2 j\rceil`$. Its $i$-th iterate is $O(i^2)$ by induction after increasing the constant, so the sum of $`\tau_j`$ along this orbit diverges. Repeated failure of (6) would force the rates to zero. At each selected index $`R_j'=o(1)`$ by the same site count as before. Thus the series in (7) diverges for every sufficiently large fixed $K$.
