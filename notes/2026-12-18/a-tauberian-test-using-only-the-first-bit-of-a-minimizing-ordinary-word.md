# A Tauberian test using only the first bit of a minimizing ordinary word

Here is a test using a single ordinary subset of $n$ positions, its sum, and the indicator that position zero belongs to it. It works even if the minimizing multiplier changes at every width.

## A finite experiment

For each sufficiently large integer $n$, use primes $2^{n^2-1}<p<2^{n^2}$ and multipliers $x\in\mathbb F_p^\times$ of order at least $n^2$. With independent fair bits put
~~~math
                          Y=\sum_{i=0}^{n-1} B_i x^i .
~~~
Choose a pair $(p,x)$ that minimizes the Shannon entropy of $Y$ among these pairs. Ties may be resolved arbitrarily. At the chosen pair measure, in nats,
~~~math
        S_n=\mathsf H(Y),\qquad I_n=\mathsf I(B_0;Y),\qquad
        b_n=S_n/n,\qquad C_n=S_n-nI_n,\qquad L_n=C_n/n .
~~~
The symbol $I_n$ refers to the first bit of the **same** minimizing word. No minimization of the mutual information is used. All the data are determined by counts. If $k_y$ words give $y$, of which $l_y$ begin with one, then
~~~math
 \begin{aligned}
 S_n &= n\ln2-2^{-n}\sum_y k_y\ln k_y ,
 \\ I_n &= \ln2-2^{-n}\sum_{k_y>0} k_y h_2(l_y/k_y),
 \\ h_2(t)&=-t\ln t-(1-t)\ln(1-t).
 \end{aligned}
~~~
Use $0\ln0=0$. Minimization of $S_n$ just maximizes the integer product of $k_y^{k_y}$ over occupied $y$. The large prime interval is used to make the minima consistent across widths. The growth assertion below concerns the original logarithmic width.

**Results.** Eventually $b_n$ and $I_n$ are nonincreasing, $C_n$ is nonnegative and nondecreasing, and $b_n,I_n$ have the same limit. We have
~~~math
   \sum_n\frac{L_n}{n}<\infty,\qquad
   \sum_{n=n_0}^{N-1}\frac{L_n}{S_n}
         =\ln\frac{b_{n_0}}{b_N}+K+O(1/N)                             \tag{1}
~~~
for any sufficiently large fixed $n_0$ and some constant $K$.

In particular the following three conditions are equivalent.

1. Some absolute $\delta>0$ gives at least $e^{\delta m}$ ordinary subset sums of the first $m=\lceil\log_2p\rceil$ powers at **every** sufficiently large prime and every multiplier of order at least $m$.
2. The series $\sum L_n/S_n$ converges.
3. The function $\sum (L_n/S_n)z^n$ stays bounded as $z\uparrow1$ through real values.

Unconditionally the partial sums in (1) grow at most as $3\ln\ln N-3\ln\ln\ln N+O(1)$. Convergence of the first series in (1) follows from concavity. The second tests for a positive limit.

**A sufficient upper bound.** Write $w_n=(\ln n)^3 L_n/n$. If condition 1 fails, then
~~~math
 \limsup_{t\downarrow0}
    \frac{\sum_{n\ge n_0} w_n e^{-tn}}{(\ln\ln(1/t))^4}
  =\limsup_{N\to\infty}
    \frac{\sum_{n=n_0}^N w_n}{(\ln\ln N)^4}
  \ \ge\ \frac{27}{16}.                                                \tag{2}
~~~
Thus a strict upper bound below $27/16$ in either expression suffices. A pointwise sufficient condition is
~~~math
             \limsup_{n\to\infty}
                \frac{(\ln n)^4}{(\ln\ln n)^3}
                   \left(\frac{\mathsf H(Y)}{n}-\mathsf I(B_0;Y)\right)
               <\frac{27}{4}.                                           \tag{3}
~~~
Neither upper bound is proved here. In (3), $L_n\to0$ is unconditional. The rate of that convergence is essential. The [integer test below](#a-test-on-four-integer-counts) gives a sufficient inequality using only ordinary word counts.

## Why the finite minima form a concave sequence

For a nontorsion algebraic unit $\alpha$, write $s_n(\alpha)$ for the entropy of its fair binary sum on the first $n$ powers, with $s_0=0$. We claim that eventually
~~~math
             S_n=\min_\alpha s_n(\alpha),                               \tag{4}
~~~
and that every minimizing prime multiplier has the same labeled word partition as some minimizing unit. The minimum on the right exists since at any fixed width there are only finitely many partitions. The degree-ten unit of log measure below $0.163$ gives $s_n(\alpha)/n<0.17$ eventually by the [embedding count](the-generating-function-of-extra-ordinary-words-at-one-multiplier.md#identifying-the-coefficients). Every native minimizer therefore has a nontrivial binary collision, and its degree $d$ is below $n$. Its log measure $H$ is less than $0.4$, by the [collision bound (7)](an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) and the fact that Shannon entropy dominates collision entropy.

Every such minimizer has a reducing root of order at least $n^2$ at some prime in this interval. Indeed apply the [uniform prime estimate (17)](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) at bit length $n^2$, where $d\ln(n^2)=o(n^2)$. The mean number of eligible roots is positive. Reduction cannot increase the entropy.

Conversely any modular minimizer must then have a nontrivial collision. Remove initial zero coefficients from a nonzero difference polynomial and choose a monic irreducible factor $P$ vanishing at the multiplier. Its constant term has absolute value one. A torsion factor of order $r$ would have $r\ge n^2$, hence $\varphi(r)\ge r/(1+\log_2 r)>n$. Thus it defines a nontorsion unit $\alpha$. Its measure is at most $\sqrt n$ by Jensen and Parseval on the difference polynomial. For any nonzero native difference at width $n$, the absolute norm is at most $n^d (\sqrt n)^{n-1}<p$ eventually. Such a difference cannot vanish at the reducing root. This proves the equality of partitions and (4), also preserving the joint distribution with the first bit up to relabeling the endpoints.

For fixed $\alpha$, $s_n-s_{n-1}$ is the information about the first bit in the length-$`n`$ sum. Conditional on that bit, what remains is a translated and scaled shorter sum. Adding another independent bit decreases this mutual information by data processing. Thus each $s_n(\alpha)$ is discretely concave. The minimum is concave as well. More precisely, compare at widths $n-1,n,n+1$ using a minimizer at $n$. Then
~~~math
                    S_n-S_{n-1}\ge I_n\ge S_{n+1}-S_n\ge I_{n+1}.      \tag{5}
~~~
This relates the first bits at **different primes**, including any choices at ties.

Since $s_0=0$, we get $I_n\le b_n$, and $b_n$ decreases. Also
~~~math
      C_{n+1}-C_n=S_{n+1}-S_n-I_{n+1}+n(I_n-I_{n+1})\ge0.
~~~
The sequences $I_n$ and $b_n$ have the same limit by (5) and averaging. It equals the infimum of the native Shannon rates since the two infima over widths and units commute. The [ordinary collision and support estimates](an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) together with the [all-prime equivalence](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md) identify positivity of this infimum with condition 1. Indeed the native entropy rates are bounded above by $H$ and below by the supremum of the increasing functions in the [optimized strip estimate (5)](the-ordinary-support-rate-on-large-families-of-subsets.md#the-constant-and-the-small-measure-error). That supremum is positive for $H>0$ and is $H(1-O(e^{-c/H}))$ near zero for an absolute $c>0$.

## The exact series and its error

Set $r_n=I_n-(S_{n+1}-S_n)$. By (5), $0\le r_n\le I_n-I_{n+1}$, so $\sum_{n\ge N} r_n\le I_N\le\ln2$. Direct subtraction gives
~~~math
                b_n-b_{n+1}=\frac{L_n+r_n}{n+1}.                        \tag{6}
~~~
In particular $\sum L_n/n$ converges. Since $L_n+r_n\le b_n$, the relative drop $(b_n-b_{n+1})/b_n$ is at most $1/(n+1)$. Taylor expansion with bounded remainder now gives
~~~math
           \ln\frac{b_n}{b_{n+1}}
               =\frac{L_n}{S_n}+\frac{r_n}{(n+1)b_n}+O(n^{-2}).
~~~
The last two terms after $L_n/S_n$ have absolute tail $O(1/N)$ because $S_n$ is increasing and $\sum_{n\ge N}r_n/S_n\le I_N/S_N\le1/N$. Summation proves (1). Nonnegativity gives the Abel criterion by monotone convergence.

We will use the asymptotic lower bound
~~~math
             b_n\ge (9/4-o(1))
                          \left(\frac{\ln\ln n}{\ln n}\right)^3 .         \tag{7}
~~~
Indeed the minimizing unit in (4) has $d<n$, so [Louboutin's constant in the Dobrowolski bound](https://arxiv.org/pdf/1211.3110#page=2) gives this lower bound for its log measure, using monotonicity of the comparison function for large arguments. Bounded degrees give a fixed positive lower bound by finiteness at bounded measure. The [optimized strip estimate](the-ordinary-support-rate-on-large-families-of-subsets.md#the-constant-and-the-small-measure-error) with the strip count nearest to $1/(2H)$ for small $H$ therefore gives (7) with the same asymptotic constant. This proves the stated unconditional estimate for (1).

## The third logarithmic moment

Put $f(n)=(\ln n)^3$ and
~~~math
                 U(N)=\sum_{n=n_0}^N f(n)(b_n-b_{n+1}).
~~~
By (6), $U(N)-\sum_{n=n_0}^N w_n$ converges absolutely as a series of differences. Indeed $L_n$ is bounded, $\sum f(n)/n^2<\infty$, and $f(n)/(n+1)$ is bounded while $\sum r_n<\infty$.

Suppose condition 1 fails, so $b_n\downarrow0$. For the partial-sum inequality in (2) we may assume $U(N)=O((\ln\ln N)^4)$. Then
~~~math
              b_M=O\left(\frac{(\ln\ln M)^4}{(\ln M)^3}\right).
~~~
To see this, sum the successive drops from $M$ onwards in intervals $M^{2^i}\le n<M^{2^{i+1}}$. On interval $i$ the total drop is at most $U(M^{2^{i+1}})/(2^i\ln M)^3$, summable with the stated bound.

Now take $M=\lceil N^{\ln\ln N}\rceil$. Sum the lower bound (7) with weights $f(n)-f(n-1)\sim3(\ln n)^2/n$. Express each $b_n$ as the sum of its subsequent drops. This gives
~~~math
 \begin{aligned}
   (27/16-o(1))(\ln\ln N)^4
       &\le\sum_{n=n_0}^N (f(n)-f(n-1))b_n
       \\ &\le U(M)+f(N)b_{M+1}.
 \end{aligned}
~~~
The constant comes from integrating $(27/4)(\ln\ln x)^3/(x\ln x)$. The last term is $O(\ln\ln N)$, and $\ln\ln M\sim\ln\ln N$. This proves the partial-sum lower bound in (2). The same integral comparison proves that (3) would contradict it.

For the equality in (2), let $W(N)=\sum_{n_0\le n\le N}w_n$. Taking $t=1/(N\ln N)$ bounds the Abel sum below by $e^{-1/\ln N}W(N)$. For the reverse inequality assume the partial-sum limsup is finite and use
~~~math
            \sum_n w_n e^{-tn}=\int_0^\infty e^{-y}W(\lfloor y/t\rfloor)\,dy .
~~~
Divide by $(\ln\ln(1/t))^4$. The integrand is bounded by a constant times $e^{-y}(1+y^4)$ for small $t$ by the assumed growth and monotonicity. For each fixed $y>0$, $\ln\ln(y/t)\sim\ln\ln(1/t)$. The upper limit under this integrable bound proves the reverse inequality.

## How much early injectivity costs

The same quantity $C_n$ measures a constraint on a minimizing multiplier **inside its own word**. For the chosen pair let $s_j$ be the entropy of its first $j$ sites. Let $T$ be the largest $j\le n$ for which those sites have all $2^j$ sums distinct. Since all increments through $n$ are at least $I_n$, we have
~~~math
          C_n\ge s_j-jI_n\quad(1\le j\le n),\qquad
          C_n\ge T(\ln2-I_n).                                          \tag{8}
~~~
Consequently $\sum_n T/n^2<\infty$, since $I_n\le b_n<0.17$ eventually. This imposes no separate collision sampling or conditioning.

For any fixed $\eta>0$, at indices with $b_n\le(\ln n)^{-1-\eta}$ we also have
~~~math
                    C_n\gg_\eta d\ln^2(1/b_n),                          \tag{9}
~~~
where $d$ is the degree of a unit realizing the chosen partition as in (4). Indeed the first $d$ sites are injective, so $d\ln2\le n b_n$. Take $j=\lfloor d/(2b_n)\rfloor\le n$. Then $jI_n\le d/2$ and $j/d\ge(\ln(2d))^{1+\eta/2}$ eventually. The [squared logarithm estimate (2)](a-squared-logarithm-degree-bound-at-the-original-multiplier.md) bounds $s_j$ below by a constant times $d\ln^2(1/b_n)$. Use (8) to conclude. This is a lower bound on the loss. Closing (2) requires an upper bound.

## A bound at the original logarithmic width from just one more bit

The degree gain also applies at a **given** prime without minimizing. Here set $m=\lceil\log_2 p\rceil$, take $`\mathop{\mathrm{ord}}_p(x)\ge m`$, and write $h_j$ for the ordinary Shannon entropy at this $x$ and width $j$. Fix $\epsilon,\eta>0$. Suppose
~~~math
           h_m\le (1-\epsilon)\ln p,\qquad
           u=h_{m+1}-h_m\le(\ln m)^{-1-\eta}.
~~~
For all sufficiently large such primes there is a nontorsion unit of degree $d$ reducing to $x$, preserving all binary equalities through width $2m$, with
~~~math
                 d\ll_{\epsilon,\eta}
                        \frac{h_m-mu}{\ln^2(1/u)} .                    \tag{10}
~~~
Thus the numerator may use the measured excess over the last bit's contribution. No small upper bound on the support is required.

Indeed $u>0$, since otherwise the law conditional on the first bit would be invariant under translation by one. A uniform distribution at the odd prime cannot have dyadic probabilities. Since $u\ln m\to0$, the [one-bit inverse](../2026-12-12/when-one-extra-bit-determines-the-later-prime-cycle-growth.md#recovering-a-factor-from-one-bit) gives the exact partition and $d\le K_\epsilon m u$. The rank argument there precedes the order restriction. As in the [all-order version](../2026-12-16/one-bit-growth-in-terms-of-the-measured-curvature-of-ordinary-subset-sums.md#the-width-scale-result-at-every-eligible-order), a cyclotomic factor would have degree at least $m/(1+\log_2 m)$, exceeding $K_\epsilon m u$ eventually. We may take $K_\epsilon\ge1$.

Use $j=\lfloor d/(2K_\epsilon u)\rfloor\le m$ in the fixed-multiplier version of (8), with $u$ as the lower bound on all increments through $m$. Since $j/d\ge(\ln(2d))^{1+\eta/2}$ eventually, the same native estimate gives $h_j\gg_{\epsilon,\eta}d\ln^2(1/u)$, while $ju\le d/(2K_\epsilon)$. This proves (10).

## A test on four integer counts

The following version of the remaining problem uses only integers and rational arithmetic. For $j\ge j_0$ set $n=2^j$. Select an $n^2$-bit prime and a multiplier of order at least $n^2$ maximizing $\prod_{y:k_y>0} k_y^{k_y}$ as above. In case of ties use the least prime and then the least positive multiplier.

For each $1\le k<n$ take the first $k+1$ powers of this **same** multiplier. For every occupied sum $y$, form the two-by-two table
~~~math
       A_{ab}=\#\left\{u\in\{0,1\}^{k+1}:
          \sum_{i=0}^{k}u_i x^i=y,\quad u_0=a,\quad u_k=b\right\}.
~~~
Let $m$ be its total, $r_a,c_b$ its row and column sums, and $D=A_{00}A_{11}-A_{01}A_{10}$. Skip cells with $r_ac_b=0$. In every other cell let $l_{ab}$ be the least integer $l\ge0$ with $m A_{ab}\le 2^l r_a c_b$. Define
~~~math
 \begin{aligned}
        V(A)&=\frac{D^2}{m}
              \sum_{a,b:\ r_ac_b>0}\frac{1+l_{ab}}{m A_{ab}+r_ac_b},
        \\ R_n&=\sum_{k=1}^{n-1}\frac{k}{2^{k+1}}\sum_y V(A(k,y)).
 \end{aligned}                                                         \tag{11}
~~~
Only departures from proportional rows contribute. Put $t_j=\lfloor\log_2 j\rfloor$, equivalently the index of the leading binary digit starting at zero.

**Sufficient inequality to prove.** For every sufficiently large $j$ show
~~~math
                       j^4 R_{2^j}\le 6\cdot 2^j t_j^3.                 \tag{12}
~~~
A weaker sufficient inequality, allowing individual exceptions, is
~~~math
                   \sum_{j=j_0}^{2^K}\frac{j^3 R_{2^j}}{2^j}
                                \le \tfrac98 K^4                       \tag{13}
~~~
for every sufficiently large integer $K$. Here $j_0$ can be any fixed sufficiently large starting index. We prove unconditionally $\sum_{j\ge j_0}2^{-j}R_{2^j}<\infty$. The weight $j^3$ in (13) is the extra requirement.

### Why the determinants measure the loss

At a fixed minimizing multiplier put $i_k=\mathsf I(B_0;Y_k)$, with $Y_k$ the endpoint of the first $k$ sites. Then $i_n=I_n$. As $B_k$ is independent of $(B_0,Y_k)$ and $Y_k$ can be recovered from $Y_{k+1}$ given $B_k$, the chain rule gives
~~~math
      i_k-i_{k+1}=\mathsf I(B_0;B_k\mid Y_{k+1}),\qquad
      C_n=\sum_{k=1}^{n-1} k\mathsf I(B_0;B_k\mid Y_{k+1}).             \tag{14}
~~~
The second identity follows by summing $i_k-i_n$ over $1\le k\le n$.

For a table conditioned on $Y_{k+1}=y$, the joint probability and product probability in a cell are $p'=A_{ab}/m$ and $q'=r_a c_b/m^2$. Their difference is $\pm D/m^2$. Put $t=p'/q'$ when $q'>0$, and let $l$ be the least nonnegative integer with $t\le2^l$. We have
~~~math
 \frac{1+l}{10}\frac{(t-1)^2}{t+1}
       \le t\ln t-t+1
       \le (1+l)\frac{(t-1)^2}{t+1}.                                   \tag{15}
~~~
For the upper bound when $0<t\le1$ use $\ln t\le2(t-1)/(t+1)$, and use continuity at zero. For $t\ge1$ the upper bound holds even with $1+\ln t$ in place of $1+l$. After rearranging this amounts to $(3t-1)\ln t\le 2t(t-1)$, which follows from $\ln t\le(t-1)(t+1)/(2t)$ and $(3t-1)(t+1)\le4t^2$. For the lower bound when $t\le16$, the second derivative $1/t$ gives at least $(t-1)^2/(2\max(1,t))$, and $l\le4$. For $t>16$ use $t\ln t-t+1\ge t\ln t/2$, $(t-1)^2/(t+1)\le t$ and $1+l\le2+(\ln t)/\ln2$.

Multiply (15) by $q'$ and sum over cells. The linear terms cancel. Weighting by $m/2^{k+1}$ and using (14) proves
~~~math
                              C_n\le R_n\le10 C_n .                     \tag{16}
~~~
The monotonicity of $C_n$ and convergence of $\sum C_n/n^2$ now imply the claimed unconditional dyadic convergence by summing from $2^j$ to $2^{j+1}-1$.

### An exact rational criterion

Define $a_y$ to be the least nonnegative integer with $2^{a_y} k_y\ge 2^n$ for an occupied endpoint of the full word. Put $W_n=2^{-n}\sum_{y:k_y>0} k_y a_y$. Then
~~~math
              S_n/\ln2\le W_n< S_n/\ln2+1 .
~~~
Consequently **condition 1 holds if and only if**
~~~math
                          \sum_{j\ge j_0}\frac{R_{2^j}}{W_{2^j}}<\infty .
                                                                         \tag{17}
~~~
Indeed $S_n\to\infty$ by (7). For $m=2^j$ the monotonicities and $S_{2m}\le2S_m$ give
~~~math
 \frac{C_m}{4S_m}
        \le \sum_{n=m}^{2m-1}\frac{C_n}{n S_n}
        \le \frac{2 C_{2m}}{S_{2m}} .
~~~
Now apply (1) and (16). The same comparison gives an unconditional bound $O(\ln J)$ on the partial sum through $j=J$. Thus the series with rational coefficients $R_{2^j}/W_{2^j}$ at indices $j$ has bounded values $\sum_j (R_{2^j}/W_{2^j})z^j$ as $z\uparrow1$ exactly under condition 1.

### The constants in the rational test

Since $C_n$ is nondecreasing, on each sufficiently late dyadic block
~~~math
 \sum_{2^{j-1}\lt n\le2^j}\frac{(\ln n)^3 C_n}{n^2}
       \le (j\ln2)^3 \frac{R_{2^j}}{2^j},
~~~
using $\sum_{a<n\le2a}n^{-2}\le1/(2a)$. Under (13) the partial sum on the left of this comparison accumulated through $N_K=2^{2^K}$ is at most $\tfrac98(\ln2)^3 K^4+O(1)$. Since $\ln\ln N_K=K\ln2+\ln\ln2$, the ratio of successive normalizers tends to one. Monotonicity of partial sums gives an upper limit in (2) of at most $9/(8\ln2)<27/16$. Hence (13) suffices.

Under (12) the left side of (13) is bounded above by
~~~math
        O(1)+6\sum_{j=j_0}^{2^K}\frac{(\log_2 j)^3}{j}
                      =\left(\frac{3\ln2}{2}+o(1)\right)K^4.
~~~
Since $3\ln2/2<9/8$, this implies (13).
