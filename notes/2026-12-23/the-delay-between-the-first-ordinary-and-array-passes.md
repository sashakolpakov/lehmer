# The delay between the first ordinary and array passes

At index $n\ge1$ let $B=2^n$ and use primes $`2^{B^3}<p\le2^{B^6}`$ with multipliers $x$ of order at least $`\lceil\log_2 p\rceil`$. Write $`S_r(B)`$ for the natural log of the number of different arrays

~~~math
   \left(\sum_{0\le a+ij\lt B,\ j\ge0} b_{a+ij}x^j\bmod p
                   \right)_{1\le i\le r,\ 0\le a\lt i}
                            \qquad (b\in\{0,1\}^B).
~~~

In particular $`S_1(B)`$ uses just one ordinary subset sum. Put $\lambda=(\ln2)/150$. Define two finite tests for $1\le r\le B$.

* The ordinary test passes if some input has $`rS_1(B)\le\lambda B`$.
* The array test passes if some input has $`S_r(B)\le\lambda B`$.

The two tests may choose different inputs. Denote their largest passing strides by $`U_n,T_n`$, respectively, with value zero for an empty maximum. Both tests are integer comparisons after exponentiating and taking the $`150`$th power. Let $`b_r`$ and $`a_r`$ be the first indices of passage of the ordinary and array tests, respectively, with value infinity if there is no passage.

## A logarithmic delay and an Abel criterion

The [array theorem](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts) gives monotonicity of $`T_n`$ and $`T_n\ll(n/\ln n)^3`$. Uniform exponential growth of the ordinary sums at all sufficiently large primes, using word length $`\lceil\log_2 p\rceil`$ and order at least that length, is equivalent to boundedness of $`T_n`$.

**Theorem.** Whenever $`b_r`$ is finite and $r$ is sufficiently large,

~~~math
                  a_r\le b_r+\log_2 r+O(1).                           \tag{1}
~~~

If uniform growth fails, both first indices are finite for all $r$ and

~~~math
          \boxed{\displaystyle
             \limsup_{r\to\infty}\frac{a_r-b_r}{\log_2 r}=1.}         \tag{2}
~~~

In fact a summability criterion works at the exponent one in (2). At any change $`T_n>T_{n-1}`$, with $`T_0=0`$, use only the first new stride $`v=T_{n-1}+1`$. Form the finite coefficient

~~~math
       W_n=\frac1{T_n}\max\left(\{0\}\cup
          \{2^{n-m}:1\le m\le n,\ U_m\ge v\}\right).
~~~

Set $`W_n=0`$ at all other indices. The sequence is bounded. For every fixed $a>0$,

~~~math
 \boxed{\displaystyle
    \text{uniform exponential growth}
       \quad\Longleftrightarrow\quad
         \sup_{0\lt z<1}\sum_{n\ge1} W_n^a z^n<\infty.}                  \tag{3}
~~~

For example it suffices to prove $`\sum W_n^2<\infty`$. At this exponent all changes with $`2^{n-b_v}\le T_n^{1/2-\epsilon}`$ already have a summable contribution for every $\epsilon>0$, since the new values of $`T_n`$ are distinct. No control on these changes is needed. Mere unboundedness of $`T_n`$ for an abstract increasing sequence would not give (2) or the divergence in (3). The estimates use the specific relation between the two tests.

## From one ordinary count to a joint count

Suppose the ordinary test passes at $`M=2^{b_r}`$. Since it passes at stride one in the array test, the [native lift](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) gives a nontorsion unit $\alpha$ of degree at most $M$, of log measure at most $\lambda$, with native ordinary log support $`F(M)=S_1(M)`$. Write $F(l)$ for its log support at any other length.

Apply the [ordinary fitted gcd estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $M$, since $F(M)/M\le\lambda/r\to0$. Its monic unit polynomial $G$ vanishes at $\alpha$. Put $h=\ln M(G)$, $f=\deg G$, $X=F(M)-Mh$, and let $`J_G(l)`$ be the log covolume of the first $l$ coefficient shifts less $lh$. Then

~~~math
                   f+J_G(M)\ll X,\qquad f\ll M/r .
~~~

The fitted measure $h$ can exceed the log measure of $\alpha$. The important point is to use this same $h$ at the next width. For any fixed $C\ge1$ and all sufficiently large $r$ depending on $C$, the [width comparison (7)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) gives

~~~math
             J_G(l)\ll X\qquad (1\le l\le 2CrM)
~~~

with an absolute constant, since $\ln(2Cr)/\ln(M/f)\le2$ eventually. For $`l<M`$ use monotonicity. Thus the [recurrence zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and the digit bound below degree $f$ give $`F(l)\le lh+C_0 X`$ with $`C_0`$ absolute.

Take $`C>C_0+1`$ fixed and use the first power of two $B\ge CrM$. Realize $\alpha$ at an admissible prime of width $B$ by the [prime construction](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input). Multiplying the number of possibilities in all separate rows and using their total length $rB$ gives

~~~math
      S_r(B)\le rBh+C_0\frac{r(r+1)}2X
           \le rB(h+X/M)=rB F(M)/M\le\lambda B .
~~~

This proves (1). At a change $`a_v=n`$ it gives $`W_n\ll v/T_n\le1`$ up to an absolute constant, with finitely many small strides harmless.

If uniform growth fails, $`T_n\to\infty`$. Thus $`a_r`$ is finite for every $r$ and there are units of arbitrarily small positive log measure by the lift. Fix one of log measure strictly below $\lambda/r$. The same prime construction and the embedding upper bound $F(B)\le B\ln M(\alpha)+\deg(\alpha)\ln(8B)$ show $`b_r<\infty`$.

## A change followed by few further strides

Write $`t=T_n`$, $`n^+=n+\lceil10\log_2(n+2)\rceil`$ and $`K_n=T_{n^+}-t+1`$. Work under failure of uniform growth. At any sufficiently late change with $`K_n\le t^{1/4}`$ we claim

~~~math
             b_t\le n-\log_2 t+O(1),\qquad W_n\gg1 .                 \tag{4}
~~~

Choose a pass at $t$ with lifted unit $\alpha$ of degree $d$ and log measure $H$. Put $`\Delta=S_t(B)-BtH`$. By the [measure floor and the quadratic comparison (1)–(2)](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#the-individual-input),

~~~math
           F(B)-BH\ll\Delta/t^2 .
~~~

Indeed $`h_B\sim\lambda/t`$ and $`\Delta/B\ll K_n/t\ll t^{-3/4}`$ allow a fixed positive $`\epsilon<1/4`$ there. The [rank bound (3)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#results) gives $d\ll\Delta/t^2$ as well. By [preservation of earlier ordinary counts (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support),

~~~math
                F(M)\le MH+C_1\Delta/t^2\qquad(1\le M\le B).
~~~

Choose $M$ the first power of two at least $C B/t$ with fixed $`C>C_1+1`$. We have $d\le M$ eventually, by $\Delta\le\lambda B$. At an admissible prime for $\alpha$ at width $M$ we use only the upper bound $`S_1(M)\le F(M)`$, which follows by reduction. We get

~~~math
           t S_1(M)/M\le tH+\Delta/B\le\lambda .
~~~

This proves (4), since the ordinary test also passes at $v\le t$. Even a very small $\Delta$ gives the full delay in this argument.

## Grouping changes over long intervals

It remains to handle the case where every sufficiently late change has $`K_n>t^{1/4}`$. Then each change has a successor within $`\lceil10\log_2(n+2)\rceil`$ steps. In particular the gaps after the first such change are $O(\ln n)$, so $t\gg n/\ln n$ for all large $n$ and $\ln t\asymp\ln n$.

Call an index good if

~~~math
                         K_n\le 1+(t/n)\ln^{10} n.                   \tag{5}
~~~

For large $N$ the interval $[N,2N]$ contains only $O(N/\ln^8 N)$ other indices. Indeed the [sum of moving relative increments](from-the-maximal-stride-to-one-ordinary-sum.md#the-logarithmic-weight) through $2N$ is $O(\ln^2 N)$, and each violation contributes at least a constant times $\ln^{10} N/N$.

Write $`j_n=T_n-T_{n-1}`$. We claim that there are $\gg N/\ln^2 N$ good changes in $[N,2N]$ with

~~~math
                           j_n\ge K_n/\ln^2 n .                       \tag{6}
~~~

To see this partition $[N,2N]$ into disjoint consecutive intervals of length $\lceil\ln^2 N\rceil$, ignoring a final shorter interval. All except $O(N/\ln^8 N)$ of these intervals consist entirely of good indices. A change occurs within $O(\ln N)$ steps from the start of each such interval. If (6) fails there, some change in the following $O(\ln N)$ steps has size at least $`c j_n\ln N`$ with $c>0$ absolute. Indeed the sum of those changes is $`K_n-1`$, which exceeds $`j_n\ln^2 n-1`$. Repeat from this larger change. There can be only $O(\ln N/\ln\ln N)$ iterations, since $`T_{3N}\ll N^3`$. The total distance used is $O(\ln^2 N/\ln\ln N)=o(\ln^2 N)$. Hence (6) holds at a change inside the interval. This proves the count.

Fix one such change and put $`r=t-\lfloor j_n/2\rfloor`$. We have $v\le r\le t$, so $`a_r=n`$. Also $`j_n\to\infty`$ by (6) and the assumption on $`K_n`$. The [local upper bound (2)–(3)](the-two-block-loss-up-to-logarithmic-factors.md#a-local-estimate) at the pass at $t$ gives

~~~math
             F(M)-MH\ll B K_n(\ln t)^{2050}/t^3
                                     \qquad(1\le M\le B).            \tag{7}
~~~

Here (5), $\ln n\asymp\ln t$ and $t\ll n^3$ ensure $`K_n\le t^{2/3}(\ln t)^{20}`$ and $`nK_n\le t(\ln t)^{20}`$ for all large $n$. The degree satisfies $`d\ll BK_n/t^3`$ by the rank bound and the measure floor as in (4).

Use the first dyadic width $M$ at least $B(\ln t)^{2054}/t$. Then $d\le M\le B$ for large $n$. Realize $\alpha$ at this width. Since $tH\le\lambda$, (6) and (7) give

~~~math
    r S_1(M)/M\le rH+O(K_n/(t(\ln t)^4))
             \le \lambda-\lambda\frac{\lfloor j_n/2\rfloor}{t}
                       +o(j_n/t)<\lambda .
~~~

Thus $`b_v\le b_r\le n-\log_2 t+2054\log_2\ln t+1`$. We have proved that in this second case, for all large $N$,

~~~math
   \#\{n\in[N,2N]:W_n\ge (\ln N)^{-2055}\}\gg N/\ln^2 N.               \tag{8}
~~~

## The boundary of the series

In the case of infinitely many changes as in (4), the coefficient $`W_n`$ is bounded away from zero infinitely often and $`a_t-b_t\ge\log_2 t-O(1)`$ there. Otherwise (8) holds and the witnesses $r\ge t/2$ constructed above have $`a_r-b_r\ge\log_2 r-O(\log\ln r)`$. Together with (1) this proves (2).

In the first case $`\sum_n W_n^a`$ diverges for every $a>0$. In the second case (8) gives a lower bound of order $N/(\ln N)^{2+2055a}$ on the sum over $[N,2N]$. This proves divergence there as well. With uniform growth the sequence $`T_n`$ stabilizes, so there are only finitely many nonzero coefficients. Monotone convergence for the nonnegative coefficients now proves (3).

Proving the needed summability for even one exponent remains open.
