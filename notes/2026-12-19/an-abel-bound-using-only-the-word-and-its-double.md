# An Abel bound using only the word and its double

We give a finite-field criterion for uniform exponential growth using ordinary binary subset sums at lengths $n$ and $2n$. The same multiplier and prime are used at both lengths. The prime has $n$ bits. This version of the [one-collision test](one-collision-at-the-original-prime-size-on-any-short-progression.md#a-single-abel-bound-using-two-ordinary-counts) asks for a smaller loss on doubling and removes the separate collision requirement.

## Two counts

For $k\ge3$ take $n=2^k$. At a prime $p$ of $n$ bits and a residue $y$ of order at least $n$, write

~~~math
      S_l(y)=\ln\#\left\{\sum_{i=0}^{l-1}b_i y^i:b_i\in\{0,1\}\right\},
             \qquad Q_n(y)=2S_n(y)-S_{2n}(y)\ge0.
~~~

Thus $Q_n$ measures the loss in log count when joining two independently chosen words. Put $R_k=\min S_n(y)/n$ over all such pairs. Fix any $\epsilon>0$ and define

~~~math
      V_k=\min\left\{\frac{S_n(y)}n:
                   Q_n(y)\le\frac{S_n(y)}{k^{1+\epsilon}}\right\},
               \qquad
      A_k=\ln\frac{\min(V_k,\tau)}{\min(R_k,\tau)},\qquad
                 \tau=10^{-18}.                                      \tag{1}
~~~

Use infinity for the empty minimum. At $\epsilon=1$ even the test defining $V_k$ can be written directly on the integer counts $Y_l=\exp S_l(y)$ as $Y_{2n}^{k^2}\ge Y_n^{2k^2-1}$.

**Theorem.** Uniform exponential growth at the original prime bit length is equivalent to

~~~math
           \boxed{\displaystyle
              \sup_{0\lt z<1}\sum_{k\ge3}\frac{A_k}{\ln k}z^k<\infty .}    \tag{2}
~~~

For example it would suffice at every sufficiently large $k$ with $R_k<\tau$ to find any eligible pair with

~~~math
             Q_n(y)\le S_n(y)/k^2,\qquad
             S_n(y)\le nR_k\left(1+\frac1{k(\ln\ln k)^2}\right).
                                                                         \tag{3}
~~~

This follows from the integral test. Establishing the required bound on the increase over $R_k$ remains open.

## The upper comparison

Let $h_l$ be the least positive log Mahler measure of a unit through degree $2^l$ and $g_l=\min(\tau,h_l)$. By the [all-prime bound (1)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) we have $R_k\ge g_k$. With $t_k=\lceil(5+\epsilon)\log_2 k\rceil$,

~~~math
                     \min(V_k,\tau)\le g_{k-t_k}+O(k^{-4-\epsilon}).   \tag{4}
~~~

Indeed when $h_{k-t_k}<\tau$, reduce a unit attaining it at an $n$-bit prime as in the [trial through twice the width](one-collision-at-the-original-prime-size-on-any-short-progression.md#upper-comparison). Its degree is at most $n/k^{5+\epsilon}$. The reduction has order at least $n$ and preserves the partition through $2n$. The embedding box bound and native lower bound give

~~~math
       h_{k-t_k}\le S_{2n}(y)/(2n)\le S_n(y)/n
                        \le h_{k-t_k}+O(k^{-4-\epsilon}).
~~~

This suffices in (1) since $h_l\gg(\ln l/l)^3$ by the [degree estimate](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error). When $h_{k-t_k}\ge\tau$ the cap gives (4) directly.

Consequently

~~~math
          0\le A_k\le\ln(g_{k-t_k}/g_k)+O(k^{-1-\epsilon}).           \tag{5}
~~~

Each log decrease of $g$ occurs $O(\ln k)$ times at comparable indices. Under uniform growth the [height minimum has positive limit](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), so division by $\ln k$ and summation prove (2). If uniform growth fails, $h_l\to0$ and (4) gives $V_k\to0$.

## What doubling controls at earlier widths

Assume failure and take any pair attaining $u=V_k$ for sufficiently large $k$. With the [weighted lift](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at parameter $\lceil(\ln2)/u\rceil-1$, let $\beta$ be the unit, $d$ its degree, $H_0$ the log measure of the full polynomial gcd, and $X=nu-nH_0$. Then $S_n(\beta)=nu+o(X)$ with the same gcd. Reduction gives $S_{2n}(y)\le S_{2n}(\beta)$. By the [native two-block decrease](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) and the degree bound in the lift,

~~~math
         X\ll Q_n(y)\le nu/k^{1+\epsilon},\qquad
           d\ll X u^{1/3}/\ln(1/u).                                  \tag{6}
~~~

In particular the rate bound uses the **relative** size of $Q_n$ even if $u$ tends very slowly to zero.

Fix $0<c<\epsilon$. For any integer $0\le a\le c\log_2 k+1$ put $w=n/2^a$. The [shorter word bound (5)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) gives

~~~math
       S_w(\beta)\le wH_0+O(X)\le
                       wu\left(1+O(k^{-1-\epsilon+c})\right).
~~~

We also have $d\ln(2w)=O(w k^{c-\epsilon})=o(w)$. The [prime count with trivial extension](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) therefore gives a degree-one reduction at a $w$-bit prime. Indeed the log discriminant is at most $d\ln d+2d\ln M(\beta)=o(w)$ and $\ln M(\beta)\le u$. The log norm of $\beta^i-1$ for $1\le i<w$ is at most $d\ln2+wu=o(w)$, so the new order is at least $w$. Reduction can only decrease the count. In particular, uniformly over all these $a$,

~~~math
            \boxed{\displaystyle
             \ln(1/R_k)-\ln(1/R_{k-a})\le A_k+O(k^{-1-\epsilon+c}).}   \tag{7}
~~~

Here the cap is inactive for large $k$. This is a comparison between the actual finite minima, which need not be monotone.

## A telescoping integral

On the real half-line place consecutive half-open intervals $I_k$, starting with a sufficiently large fixed index, of lengths

~~~math
                         |I_k|=\frac1{c\log_2 k}.
~~~

Define $F(t)=\ln(1/R_k)$ on $I_k$. If $t\in I_k$ and $t-1$ is in the domain, then $t-1\in I_{k-a}$ for some $0\le a\le c\log_2 k+1$. Indeed each intervening interval has length at least $|I_k|$. Hence (7) bounds $F(t)-F(t-1)$ simultaneously at all such $t$. Integrating up to the right endpoint $T_N$ of $I_N$ gives

~~~math
           \int_{T_N-1}^{T_N}F(t)\,dt
                  \le O_c(1)+\frac{\ln2}{c}
                                \sum_{k\le N,\ k\ge3}\frac{A_k}{\ln k}.
                                                                         \tag{8}
~~~

The error series converges since $c<\epsilon$. Under failure $R_k\to0$, so the integral tends to infinity. This proves the converse of (2) by nonnegativity and monotone convergence.

For a quantitative form use (4) on the final interval. For all sufficiently large $N$ its indices have $k-t_k\ge N-\lceil(7+2\epsilon)\log_2 N\rceil=:b_N$. Thus if growth fails,

~~~math
       \liminf_{N\to\infty}
           \frac{\displaystyle\sum_{3\le k\le N} A_k/\ln k}
                         {\ln(1/h_{b_N})}\ge \frac{\epsilon}{\ln 2}.   \tag{9}
~~~

This follows by letting $c$ increase to $\epsilon$ after taking the limit inferior. The averaging in (8) avoids having to control jumps in rounding a moving integer window.

## Exact leading term for a smaller permitted loss

There is an Abel comparison with finite additive error if we change the upper bound in (1) to $Q_n(y)\le 2^{-r_k}S_n(y)$, where $r_k=\lfloor\sqrt k\rfloor$. Write $`A'_k`$ for the new capped log ratio and $\delta_l=\ln(g_{l-1}/g_l)$ for $l\ge2$. Then

~~~math
         \lim_{z\uparrow1}\left(
           \sum_{k\ge3}\frac{A'_k}{r_k}z^k
                       -\sum_{l\ge2}\delta_l z^l\right)
                            \quad\text{exists and is finite}.          \tag{10}
~~~

For the upper bound in (5), replace $t_k$ by $r_k+\lceil 6\log_2 k\rceil$. The trial now has rate error $O(2^{-r_k}k^{-5})$, sufficient for the new doubling test. If growth is uniform, the log decreases are summable and the sum of $`A'_k/r_k`$ is finite by the same overlap calculation, since $t_k=O(\sqrt k)$.

Under failure, at the new constrained minima we have $u\to0$ and (6) gives $d=o(n2^{-r_k})$. Thus the constrained rate is at least $h_{k-r_k}$. By (4) the unconstrained rate is at most $h_{k-\lceil6\log_2 k\rceil}+O(k^{-5})$, using $\epsilon=1$ there. Together these estimates give

~~~math
          \sum_{k\ge k_0}\frac1{r_k}
               \left| A'_k-\sum_{k-r_k\lt l\le k}\delta_l\right|<\infty.
~~~

Indeed the endpoint errors apart from $O(k^{-2})$ are log decreases within $O(\ln k)$ of either endpoint. On $K\le k<2K$ their total before division by $r_k$ is $O((\ln K)^2)$ by the degree bound and overlap $O(\ln K)$ at either endpoint. This is summable over dyadic $K$ after division by $\sqrt K$. Finally the [Abel comparison for moving sums (14)](the-summable-price-of-replacing-a-prime-entropy-test-by-exact-vanishing.md#the-coefficient-in-the-abel-sum) with exponent $1/2$ proves (10). In this case $g_l=h_l$ eventually, so capping changes only a finite initial segment.

Thus the error from using just two finite counts can be summed at this scale. A bound on the common divergent part under the failure hypothesis would still be needed to exclude that hypothesis.
