# The rate before a doubling of the relation length

There is a summable part of the first-doubling series that can be recognized using **only earlier ordinary minima** together with the current score. Outside this part, a long relation selected at a doubling must already have been preceded by ordinary minimizers of comparable or greater degree. The ordinary rate has to fall on that earlier interval. These falls pay for the doublings without counting any ordinary decrease twice, even when the intervals overlap.

## Two finite selections

Use the [first-doubling experiment](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test) at $n=n_j=2^j$. The primes have bit length $n^2$, the multipliers have order at least $n^2$ and $Y_n(x)$ counts the binary sums on exponents zero through $n-1$. Write $d(x)$ for the first degree $`1\le k<n`$ of a nonzero integral polynomial relation at $x$ with coefficient one-norm at most $2^{k+1}$, with default $n$. Put

~~~math
 \begin{aligned}
   t_j&=2\ln(2n_j),\qquad
   f_j=\min_{p,x}\frac{\ln Y_n(x)+t_j d(x)}{n},
   \\ s_j&=\min_{p,x}\frac{\ln Y_n(x)}n,\qquad
   \delta_j=\ln(s_{j-1}/s_j).
 \end{aligned}
~~~

Take any minimizer for $f_j$ and write $d_j$ for its $d(x)$. Write $e_j^-,e_j^+$ for the **least and greatest** $d(x)$ over all minimizers for $s_j$. Define

~~~math
              D_j=\frac{t_j d_j}{n_j},\qquad u_j=D_j/f_j.
~~~

Beginning at a sufficiently large fixed $j_0$, the set $K$ keeps the first later index at which $d_j$ has at least doubled relative to the most recent kept index. The bounds below work at **all** indices and hence for any choice of $K$.

## Which doublings can be discarded

Here is a choice of lengths for the earlier intervals. Fix $\eta,\rho\ge0$ with $`\eta+\rho>0`$ and $`\rho<1/6`$. Use

~~~math
 \begin{aligned}
   T_j&=\ln(1/s_j),\qquad W(T)=T^\eta e^{\rho T},\qquad
                  B_h=W(T_{\lfloor h/2\rfloor}),
   \\ r_j&=\max\{2,\lceil\log_2(j s_j^{1/3} W(T_j)^2)\rceil\},
   \\ i(h)&=\max\{i:\ k+r_k\le h\ \text{for every } j_0\le k\le i\},
   \\ M_i&=\max_{j_0\le j\le i}\frac{e_j^+}{s_j}.
 \end{aligned}                                                        \tag{1}
~~~

Use sufficiently large $h$ throughout. We have $h-i(h)\le r_{i(h)+1}$ by the first failure in (1), and $r_j\le\log_2 j+O_{\eta,\rho}(1)$ since $s^{1/3}W(\ln(1/s))^2$ is bounded. If for example $s_j\asymp(\ln j/j)^3$, choosing $\rho=0$ gives $h-i(h)\le(1+2\eta)\log_2\ln h+O_\eta(1)$ and $B_h\asymp(\ln h)^\eta$.

Fix $`0<c<1/2`$ and $`0<\epsilon<1/2-c`$. For each $h$ use the earlier indices

~~~math
     J_h(c)=\{j:i(h)\lt j\lt h,\quad s_j\le f_h-cD_h,\quad
              e_k^-\ge c d_h\ \text{for all } j\le k\lt h\}.
~~~

**Theorem.** The sum of $u_h$ over all $h$ satisfying **either** of the following conditions is finite.

~~~math
 \boxed{\displaystyle
       \frac{d_h}{f_h}\le B_h M_{i(h)},}                              \tag{2}
~~~

~~~math
 \boxed{\displaystyle
       \sum_{j\in J_h(c)}\delta_j
           \le(1/2-c-\epsilon)u_h .}                                  \tag{3}
~~~

Thus, if the uniform exponential growth assertion fails, the first-doubling series still diverges after imposing both opposite strict inequalities. In particular the normalized ordinary degree $e_j^-/s_j$ must exceed the entire earlier maximum through $i(h)$ by a factor tending to infinity somewhere in this short interval, apart from summable total price. There is also a bound on how many such prices the same earlier falls can pay for.

## Packing into earlier decreases

Suppose $s_j\to0$. Then $B_h\to\infty$. For sufficiently large $H$ define

~~~math
              \mathcal E(H)=B_H^{-1}+\frac{(\ln H)^2}{H}.
~~~

The sum in the theorem over $h\ge H$ is $O_{\eta,\rho,c,\epsilon}(\mathcal E(H))$. More precisely, for **every** finite set $A$ of indices $h\ge H$,

~~~math
 \boxed{\displaystyle
     \sum_{h\in A}\ln\frac{1-c u_h}{1-u_h/2}
       \ \le
     \ \sum_{j\in\bigcup_{h\in A}J_h(c)}\delta_j
                   +O_{\eta,\rho}(\mathcal E(H)).}                    \tag{4}
~~~

One can take $c=0$ in (4) and enlarge the sets on the right to all $`i(h)<j<h`$. With positive $c$ and $h$ failing (2), every $j\in J_h(c)$ satisfies

~~~math
             \frac{e_j^-}{s_j}\ge c B_h M_{i(h)} .                     \tag{5}
~~~

Indeed $s_j\le f_h$ and $e_j^-\ge c d_h$. This also holds at each index from $j$ through $h-1$.

For example, if a set of kept indices has summable ordinary decreases on this union, its prices are summable. The argument does not establish that upper bound for the full remaining union.

## Charging the previous maximum

The [ordinary minimum comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) and [score comparison](a-binary-count-at-the-first-doubling-of-the-relation-length.md#the-abel-sums-for-the-two-selection-rules) give $s_j\le f_j$, eventual monotonicity of both rates, a common limit and $s_j\gg j^{-3}$. With a positive limit $\sum_j u_j$ already converges by [concatenation (4)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling). We may therefore suppose $s_j\to0$.

We first prove the stronger estimate

~~~math
 \boxed{\displaystyle
       \sum_{h\ge H} B_h\frac{t_h}{n_h} M_{i(h)}
                           \ll_{\eta,\rho} B_H^{-1}.}                 \tag{6}
~~~

For an ordinary minimizing lift of degree $e$ let $X$ be the excess of its minimum log count above $n_j$ times the log measure of the full gcd at threshold $\ln\sqrt2$. We use the [shorter-width degree bound (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) and the [two-block estimate (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width), which give

~~~math
    e\ll X\frac{s_j^{1/3}}{T_j},\qquad
    X\ll n_j(s_j-s_{j+1}).
~~~

For the degree bound, the full gcd $F$ satisfies $D+E_F(n_j)\ll X\le S_j$ with $D=\deg F$, $S_j=n_j s_j$, by [the support excess bound](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd). Thus the cited argument applies at $m=\lceil X/s_j\rceil$. The minimal polynomial divides the full gcd and the doubled count at this lift is bounded below by the ordinary minimum at $j+1$. The relation length at the reducing pair equals $e$. To check this, the [ordinary lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) has log measure below $0.4$ and $`e<n_j`$. The minimal polynomial has coefficient one-norm at most $`2^e\exp(0.4)<2^{e+1}`$, so $k=d(x)\le e$. Any defining relation of degree $k$ has value at the lift of absolute norm at most $2^{(k+1)e}\exp(0.4 k)$, strictly below the prime since $e=o(n_j)$ by the preceding bounds. Its norm is divisible by the prime, so the value vanishes. This proves the equality at every tie. Consequently, writing $a_j=1-s_{j+1}/s_j$,

~~~math
                    \frac{e_j^+}{s_j}
              \ll n_j a_j \frac{s_j^{1/3}}{T_j}.                      \tag{7}
~~~

Replace the maximum in (6) by the sum over $j_0\le j\le i(h)$. The part $`j<h/2`$ costs $O_{\eta,\rho}(H^6 2^{-H/2})$ by $e_j^+\le 2^j$, $s_j\gg j^{-3}$ and $B_h=O_{\eta,\rho}(h)$, the last bound following from $`\rho<1/6`$. For the remaining pairs $h/2\le j\le i(h)$ we have $B_h\le W(T_j)$ and $h\ge j+r_j$. By (7) this part costs at most a constant times

~~~math
 \begin{aligned}
     \sum_{j\ge\lfloor H/2\rfloor}
       W(T_j)a_j\frac{s_j^{1/3}}{T_j}\sum_{h\ge j+r_j}h2^{j-h}
       &\ll \sum_{j\ge\lfloor H/2\rfloor}
            W(T_j)a_j\frac{s_j^{1/3}}{T_j}\, j2^{-r_j}
       \\ &\le\sum_{j\ge\lfloor H/2\rfloor}\frac{a_j}{T_j W(T_j)} .
 \end{aligned}
~~~

For $T_j\ge1$, the summand is bounded by a constant times the integral of $1/(tW(t))$ over $[T_j,T_{j+1}]$. Indeed $a_j=1-\exp(T_j-T_{j+1})\le\min(1,T_{j+1}-T_j)$ and the integrand changes by at most a bounded factor on the first unit interval. The integral from $T$ to infinity is $O_{\eta,\rho}(1/W(T))$ for $T\ge1$, by integrating a power when $\rho=0$ and by exponential decay otherwise. This proves (6), hence the bound on the prices satisfying (2).

For sufficiently late $j\le h$, concatenate the ordinary minimizing lift of degree $e_j^-$ to length $n_h$ and test it in the [native score formula (1)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact). This gives

~~~math
        f_h\le s_j+\frac{t_h e_j^-}{n_h}.
~~~

In particular (6) implies, with $\ln^+x=\max(0,\ln x)$,

~~~math
          \sum_{h\ge H}\ln^+\frac{f_h}{s_{i(h)}}
               \le \sum_{h\ge H}\frac{t_h}{n_h} M_{i(h)}
               \ll_{\eta,\rho} B_H^{-2}.                             \tag{8}
~~~

The factor $B_H^{-2}$ uses monotonicity of $B_h$ on the tail. This is the cost of the upper endpoint of the packing.

## The lower endpoint and disjointness

For the selected lift at $h$ write $H_h$ for its log measure. The [score lower bound (5)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling) gives $H_h\le f_h-D_h$ eventually. First consider $d_h\ge n_h/h^7$. At $m=n_h/2$ we have $`d_h<m`$ eventually and the [power basis volume bound](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis) gives

~~~math
   \begin{aligned}
     s_{h-1}
       &\le H_h+\frac{d_h}{m}
             \left(\ln 2+\frac12\ln m+\frac12\ln(e m/d_h)\right)
       \\ &\le f_h-\left(\frac12-O\left(\frac{\ln h}{h}\right)\right)D_h.
   \end{aligned}                                                       \tag{9}
~~~

Here $\ln(e m/d_h)=O(\ln h)$ whereas $t_h=2\ln(2n_h)$. Also concatenating the selected lift itself gives at **all** sufficiently large indices

~~~math
                f_{h+1}\le f_h-\frac{h}{2(h+1)} D_h .                 \tag{10}
~~~

For $`d_h<n_h/h^7`$ we have $u_h=O(h^{-3})$ since $f_h\gg h^{-3}$. Their total price after $H$ is $O(H^{-2})$. At all indices (10) gives $\sum_{h\le N}u_h\ll\ln N$ by telescoping from a fixed late start and the lower bound on $f_h$. Thus by dyadic summation

~~~math
             \sum_{h\ge H}\frac{\ln h}{h}u_h
                            \ll\frac{(\ln H)^2}{H}.                   \tag{11}
~~~

Measure intervals of positive rates using $dy/y$. For each $h$ begin with

~~~math
             \big(f_h-D_h/2,\ f_h-cD_h\big].
~~~

Discard the small-degree indices just treated. For every other $h$ intersect the interval with

~~~math
           (f_{h+1},f_h]\ \cap\ (s_{h-1},s_{i(h)}].
~~~

The surviving intervals are disjoint by the first restriction. The total logarithmic length discarded at the lower endpoints is $O((\ln H)^2/H)$ by (9)–(11), since every starting interval lies above $f_h/2$. The total length removed at the upper endpoints is $O_{\eta,\rho}(B_H^{-2})$ by (8). This controls all the lost length including cases where nothing survives.

Split each surviving interval at the ordinary levels $s_j$. Any surviving level $y$ in $(s_j,s_{j-1}]$ has $`i(h)<j<h`$. For each $`j\le k<h`$ the trial inequality used for (8) gives

~~~math
               \frac{t_h e_k^-}{n_h}\ge f_h-s_k
                        \ge f_h-s_j\ge cD_h .
~~~

Thus $j\in J_h(c)$, and $s_k\le f_h$ also gives (5) for every such $k$ when (2) fails. The total length assigned to $(s_j,s_{j-1}]$ is at most $\delta_j$ by disjointness. This proves (4) with its stated restriction.

Finally the original length is at least $(1/2-c)u_h$ by integrating over the starting interval. At each index satisfying (3), at least $\epsilon u_h$ of this length has been discarded. The discarded length estimate therefore proves the tail bound for (3). This completes the theorem. The [first-doubling criterion](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test) gives the assertion about divergence on the remaining indices if uniform exponential growth fails.

## Ordinary decreases and all later prime cycles

There is a second way to apply the estimate on earlier degrees. This one uses **only ordinary minima**. It retains the full divergent part of their Abel series and forces exact injectivity for every later choice of multiplier, including every tie.

Write $S_j=n_j s_j$, keep the parameters of (1), and set

~~~math
 \begin{aligned}
   q_h &= \frac{n_h}{t_h}(s_{h-1}-s_h),
   \\ I_h &= \{j_0\le j\lt h:S_h\ge 2^{r_j} S_j\},\qquad
   P_h = \sum_{j\in I_h} e_j^+ .
 \end{aligned}
~~~

Use only the indices

~~~math
       \boxed{\displaystyle
         \mathcal G=\{h:q_h>B_h P_h,\quad q_h\ge n_h/h^7\}.}           \tag{12}
~~~

The threshold defining $I_h$ uses growth of **log cardinality**. Equivalently $h-j\ge r_j+\log_2(s_j/s_h)$. Every sufficiently large $h$ includes all $j$ through $h-4\log_2 h-O(1)$ by the lower bound $s_h\gg h^{-3}$. The second cutoff in (12) can be weakened or dropped for the summability result.

**Theorem.** Unconditionally $\sum_{h\notin\mathcal G}\delta_h<\infty$, starting sufficiently late. If $s_h\to0$, then

~~~math
 \boxed{\displaystyle
        \sum_{h\ge H,\ h\notin\mathcal G}\delta_h
                      \ll_{\eta,\rho} B_H^{-1}+H^{-2}.}              \tag{13}
~~~

In particular for any sufficiently late fixed $H$,

~~~math
  \sum_{h\ge H}\delta_h z^h
    =\sum_{h\ge H,\ h\in\mathcal G}\delta_h z^h
       +\sum_{h\ge H,\ h\notin\mathcal G}\delta_h+o(1)
                      \qquad (z\uparrow1).
~~~

Uniform exponential growth is therefore equivalent to boundedness of the first sum on the right. This last bound is open.

Suppose $s_h\to0$. For every sufficiently large $h\in\mathcal G$ the following holds simultaneously for **all** $l\ge h$. At **any** ordinary minimizing pair $(p_l,x_l)$ put $N=n_l$. For positive integers $v,m$ with $(m-1)v<N^2$ and

~~~math
                  m\le (2-C\ln h/h)q_h                              \tag{14}
~~~

for an absolute constant $C$, the map

~~~math
       (a_0,\ldots,a_{m-1})\longmapsto
                \sum_{i=0}^{m-1}a_i x_l^{vi}\pmod{p_l},
              \qquad 0\le a_i\le 2^N,\quad a_i\in\mathbb Z
~~~

is injective. Starting the progression at any other position multiplies the output by a nonzero scalar. In particular every such progression has exactly $2^m$ ordinary subset sums. The length allowed by (14) exceeds the **sum** $P_h$ of earlier maximal relation lengths by a factor tending to infinity.

### Why growth of log cardinality suffices

When the rate has positive limit all the decreases are summable. Assume $s_h\to0$. The indices $q_h<n_h/h^7$ cost $O(H^{-2})$ in total after $H$, since

~~~math
            \delta_h\le e^{\delta_h}-1=t_h q_h/S_h .
~~~

Consider the set $E$ where $q_h\le B_h P_h$. The part of $B_h t_h P_h/S_h$ from $j<h/2$ is $O(h^5 2^{-h/2})$ by $B_h\ll h$, $S_h\gg 2^h h^{-3}$ and $e_j^+\le 2^j$. For $j\ge h/2$ in $I_h$ use (7), $B_h\le W(T_j)$ and $2^{r_j}\ge j s_j^{1/3} W(T_j)^2$. They give

~~~math
  \frac{B_h t_h e_j^+}{S_h}
       \ll \frac{a_j}{T_j W(T_j)}
                           \frac{2^{r_j}S_j}{S_h}.                    \tag{15}
~~~

The last fraction is at most one. The first factor is summable by the integral after (7). Thus $\delta_h=o(1)$ along $E$, using only the tail starting at $h/2$.

By the native minimum formula $S_h\ge S_{h-1}$, since every ordinary support contains the one at half width. At sufficiently late $h\in E$ we now have

~~~math
                    S_h/S_{h-1}=2e^{-\delta_h}\ge 3/2 .
~~~

For fixed $j$ the fractions $2^{r_j}S_j/S_h$ over admissible $h\in E$ therefore sum to at most three, even with gaps between those indices. Sum (15) first in $h$ and then over $j\ge H/2$. The same integral bounds the result by $O(1/B_H)$, proving (13). The Abel identity follows by dominated convergence on the discarded terms.

### The degree required at every later multiplier

Let $\gamma$ be **any** nontorsion algebraic unit with log measure at most $s_h$. Group its conjugates by equality modulo roots of unity. Let $r$ be the number of classes. The product $\beta$ of the members of the class of $\gamma$ has degree $r$ and the same log measure. Indeed the Galois action permutes the classes transitively. Products for two different classes are different since equality would make the ratio of their representatives torsion. Moduli agree within each class. This is the [class product identity (2)](short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets). Every nonzero power of $\gamma$ has degree at least $r$.

Test $\beta$ at width $w=n_h/2$. By the native minimum and [the embedding bound (2)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact),

~~~math
        w(s_{h-1}-s_h)\le r\ln(2w),\qquad r\ge (1+1/h)q_h .
~~~

For $h\in\mathcal G$ this gives $r\ge n_h/h^7$. If $r\le w$ then the power basis volume bound used for (9) gives

~~~math
       q_h\ln(2n_h)
             =w(s_{h-1}-s_h)
             \le r\left(\tfrac12\ln w+\ln 2
                                     +\tfrac12\ln(e w/r)\right).
~~~

Since $\ln(e w/r)=O(\ln h)$, this proves $r\ge(2-C\ln h/h)q_h$. If $r>w$ the same conclusion follows from $q_h=o(n_h)$. In particular all nonzero powers have degree exceeding $B_h P_h$ for large $h$. They cannot be conjugate to any nonzero power of any earlier minimizing lift indexed by $I_h$.

Finally the lift $\gamma$ of $x_l$ has log measure at most $s_l\le s_h$ by the full gcd bound and degree $d\le e_l^+=o(N)$ by (7). A difference of two distinct inputs in (14) gives a nonzero polynomial $R$ of degree below $m$, so $R(\gamma^v)\ne0$. Its absolute norm down to the rationals is at most

~~~math
          (m\,2^N)^d\exp\big((m-1)v s_l\big)
                  =\exp(o(N^2))\lt p_l .
~~~

Here $m\le N$ eventually and the bound is uniform for $l\ge h$. A modular collision would make this nonzero integer divisible by $p_l$. This proves the claimed injectivity.

The injectivity range is proportional to the size of an individual rate decrease times $n_h/t_h$. Counting the ordinary words in just this range still leaves a loss in the exponent. The remaining problem is to control how often the decreases in (12) can accumulate.

### A version using cardinalities alone

One need not determine any $e_j^+$ to select the indices. In (12) replace $P_h$ by

~~~math
        U_h=\sum_{j\in I_h}
             \frac{S_j s_j^{1/3}}{T_j}
                   \left(1-\frac{s_{j+1}}{s_j}\right).
~~~

Every quantity here uses ordinary cardinalities through $h$. Estimate (15) applies directly to these summands, and each is $O(2^j)$, so (13) and the Abel identity hold with this selection as well. When $s_h\to0$, (7) gives $P_h\ll U_h$ for sufficiently late starting index. With an earlier fixed start one may add a fixed constant on the right, absorbed eventually since some $a_j$ is positive on every tail and every fixed $j$ eventually belongs to $I_h$. Thus (14) and separation from **all** the indicated earlier powers hold also for the cardinality test.
