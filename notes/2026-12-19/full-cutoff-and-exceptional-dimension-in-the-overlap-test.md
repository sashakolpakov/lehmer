# A full limit at fixed overlap allowance outside a set of dimension zero

The [cost of halving an overlap](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#a-fixed-allowance-with-no-smoothing-of-the-partial-sums) satisfies a limit inferior identity at almost every fixed allowance if uniform growth fails. We obtain a limit along **all** cutoffs with an error estimate. In particular it suffices for uniform growth to force a discrepancy along arbitrarily sparse subsequences, allowed to vary with the allowance. The set of allowances need only have positive Hausdorff dimension.

## Finite quantities and statement

At $k\ge3$ put $n=2^k$. For primes of $n$ bits and multipliers $y$ of order at least $n$, use

~~~math
 \begin{aligned}
 B_n(y)&=\left\{\sum_{j=0}^{n-1} b_j y^j:b_j\in\{0,1\}\right\},
 &S_n(y)&=\ln |B_n(y)|,
 \\ M_n(y)&=\ln\max_z\#\{(a,b)\in B_n(y)^2:a+y^n b=z\},
 &T_k&=2^k/k^4 .
 \end{aligned}
~~~

Fix the small cap $\tau$ from the cited test. Let $W_k(t)$ be the minimum of $S_n(y)/n$ subject to $M_n(y)\le 2^tT_k$, capped at $\tau$ even if empty. Define

~~~math
 \begin{aligned}
 L_k(t)&=\ln(\tau/W_k(t)),&
 D_k(t)&=L_k(t+1)-L_k(t),
 \\ I_k(t)&=L_{k+1}(t)-L_k(t),&
 V_N(t)&=\sum_{k=3}^N |D_k(t)-I_k(t)|.
 \end{aligned}
~~~

**Theorem.** Suppose uniform exponential growth of the ordinary binary supports at prime bit length fails. Then $L_k(0)\to\infty$. For each $0<\lambda<1$ the exceptional set

~~~math
 \left\{t\in[0,1]:
      \limsup_{N\to\infty}\frac{V_N(t)}{(1+L_{N+1}(t))^\lambda}>0
 \right\}
 \quad\text{has Hausdorff dimension at most }1-\lambda.               \tag{1}
~~~

In particular outside a set of Hausdorff dimension zero,

~~~math
 \boxed{\displaystyle
   \lim_{N\to\infty}\frac{\sum_{k=3}^N D_k(t)}{1+L_{N+1}(t)}=1,
   \qquad \lim_{N\to\infty}\frac{V_N(t)}{1+L_{N+1}(t)}=0 .}          \tag{2}
~~~

For Lebesgue almost every fixed $t$, for every $\epsilon>0$,

~~~math
            V_N(t)=o\!\left((\ln(2+L_{N+1}(t)))^{2+\epsilon}\right).
                                                                        \tag{3}
~~~

All three conclusions also hold on replacing $D_k(t)$ by $\min(D_k(t),P_{k+1}(t))$, with $P$ the price for the additional condition $S_n(y^2)\le 3S_n(y)/2$ in the cited test.

The denominator in (2) uses the same $t$ as the numerator. We need no bound on the ratios of consecutive $L$ values. A strict excess in the **limit superior** in the first part of (2) on any set of positive Hausdorff dimension would prove uniform growth. Whether such an excess can be forced remains open.

## The allowance needed to transport one level

Write $u=S_n(y)/n$ and $U=\ln(1/u)$ at a winner below the cap for $W_k(s)$ with $0\le s\le2$. For large $k$ we have $u\to0$ uniformly under failure, by [the two tests, (3)](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#how-low-the-constrained-minima-can-go). We claim that at these winners

~~~math
                  M_{2n}(y)\le (1+C a(U))M_n(y),\qquad
                  a(v)=\frac{\ln(2+v)}{1+v}.                         \tag{4}
~~~

Indeed $2S_n-S_{2n}\le M_n\le4T_k$. Apply [transport (1)–(2)](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap) with width factor two. The labeled partitions through $4n$ agree with those of a unit $\beta$ of degree $d$, log measure $H$, and can be realized at a prime of $2n$ bits. Work at the unit. Its full gcd at width $n$ has log measure $H$ by [removal of extra factors](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#why-no-extra-factor-survives), and $X=S_n-nH>0$ with $d\ll X$. Put $A=B_{2n}(\beta)$. The [quantitative later support estimate (2)](ordinary-decreases-persist-at-every-later-width.md#two-estimates-at-a-single-unit) and the [continuation estimate (1)–(2)](counting-word-growth-at-all-integer-ratios.md#a-lower-bound-for-the-increase) give

~~~math
    S_{2n}\le 2nH+X+O(a(U)X),\qquad
    S_{4n}\ge 4nH+X-O(du^{1/6}).
~~~

Moreover $\ln|A-A+A|\le S_{2n}+O(a(U)X)$. Indeed the log doubling constant at $2n$ is $O(a(U)X)$ by the same quantitative estimate, since $S_{2n}/(2n)\le u$ and the full gcd there still vanishes at $\beta$, so its excess is at most $S_{2n}-2nH=O(X)$. Apply Plünnecke's inequality and use that $-A$ is a translate of $A$. Equivalently one may use the [dilation bound (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) with the quantitative volume error as in the proof of the log doubling bound. Thus by the [overlap injection (11)](guessing-the-block-readings-from-their-total.md#the-worst-overlap-and-one-count-at-zero),

~~~math
 \begin{aligned}
     M_{2n}&\le 2\ln|A-A+A|-S_{4n}\le X+O(a(U)X),
     \\ M_n&\ge 2S_n-S_{2n}\ge X-O(a(U)X).
 \end{aligned}
~~~

This proves (4). Only block values and equality of totals are needed to transfer the overlaps.

For $t\in[0,1]$ and all sufficiently large $x$, (4) yields the implication

~~~math
  L_k(t+1-\eta(x))\ge x\quad\Longrightarrow\quad L_{k+1}(t)\ge x,
       \qquad \eta(x)=C_1 a(x).                                       \tag{5}
~~~

Here $\eta(x)<1$ and $C_1$ is a sufficiently large absolute constant. Indeed a winner on the left has $U\ge x$ and $x\le L_k(2)\ll1+\ln k$ by the degree bound in the cited tests. Thus $k$ is large, $k^{-1}\ll a(x)$ and

~~~math
       (1+C a(U)) 2^{t+1-\eta(x)}T_k\le 2^t T_{k+1}.
~~~

The rate cannot increase under doubling, and the new prime provided by transport gives (5).

## Counting crossings of the same level

For each $x>0$ define

~~~math
          E_k(x)=\{t\in[0,1]:L_{k+1}(t)\lt x\le L_k(t+1)\}.
~~~

For all sufficiently large $x$ there are at most four $k$ for which this set is nonempty, each set lying in an interval of length $\eta(x)$. To see the length bound use (5). A $t$ in the set satisfies $L_k(t+1-\eta(x))<x\le L_k(t+1)$. By monotonicity the first allowance $s$ in $[0,2]$ with $L_k(s)\ge x$ then satisfies $t+1-\eta(x)<s\le t+1$. The first allowance exists because the minima are finite step functions including their left endpoints.

For the number bound, the [width comparisons (4)](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#moving-an-overlap-bound-between-widths) give, eventually,

~~~math
    L_{k+1}(0)\ge L_k(0),\qquad
    L_{k+4}(0)\ge L_k(2),\qquad
    I_k(t)-D_k(t)\le e_k,\qquad \sum_k e_k<\infty.
~~~

If $E_k(x)$ is nonempty, then $L_{k+1}(0)<x\le L_{k+4}(0)$. This gives the asserted bound since for large $x$ all contributing $k$ are large. On any bounded range of $x$ only finitely many $k$ can contribute since $L_k(0)\to\infty$.

Set

~~~math
      Z_t(R)=\int_0^R\sum_{k\ge3}\mathbf 1_{E_k(x)}(t)\,dx .
~~~

At $R$ above every $L_k(t+1)$ through index $N$, this dominates the sum of all positive parts of $D_k(t)-I_k(t)=L_k(t+1)-L_{k+1}(t)$ through $N$. The negative parts cost $O(1)$ in total by the summable comparison, uniformly in $t$.

## A covering by short intervals

Fix $0<\theta<1$. In a dyadic band $X\le x<2X$ with $X=2^j$ large, partition $[0,1]$ into consecutive intervals of length $\eta(X)$ with a possibly shorter last interval. For each interval $J$ charge it

~~~math
          m_J=\int_X^{2X}\#\{k:E_k(x)\cap J\ne\varnothing\}\,dx .
~~~

These are integrals of step functions since only finitely many indices and allowances of change occur in this band. Each level contributes at most an absolute constant across all intervals by the crossing bounds. Thus $\sum_J m_J\ll X$. Cover the intervals with $m_J>X^\theta$ by their closures, at most $O(X^{1-\theta})$ intervals of length $O((\ln X)/X)$. For each $s>1-\theta$ the sum of the $`s`$th powers of their lengths over all bands converges. The set covered infinitely often therefore has Hausdorff dimension at most $1-\theta$. Outside this set each late band costs at most $X^\theta$ at the given $t$. Summing the geometric bounds gives

~~~math
                         Z_t(R)=O_t((1+R)^\theta).
~~~

For the almost everywhere estimate, instead integrate with a weight. For any $\epsilon>0$,

~~~math
 \int_0^1\int_0^\infty
       \frac{\sum_{k\ge3}\mathbf 1_{E_k(x)}(t)}
            {(\ln(2+x))^{2+\epsilon}}\,dx\,dt
       \ \ll\ 1+\int_2^\infty\frac{a(x)}{(\ln(2+x))^{2+\epsilon}}\,dx
       <\infty .
~~~

This follows by integrating in $t$ first and using the crossing bounds. At each $t$ where the inner integral is finite, splitting off a tail of arbitrarily small weighted mass gives $Z_t(R)=o((\ln(2+R))^{2+\epsilon})$. Use a countable sequence of positive $\epsilon$ decreasing to zero.

## Stopping at the actual last level

In both estimates $Z_t(R)=o(R)$. Put $R_N=\max_{3\le k\le N} L_k(t+1)$ and $Y_N=L_{N+1}(t)$. These tend to infinity. At an index attaining the maximum, $L_{k+1}(t)\le Y_N$ for large $N$ by eventual monotonicity. Therefore

~~~math
          R_N\le Y_N+Z_t(R_N),\qquad V_N(t)\le Z_t(R_N)+O(1).
~~~

Hence $R_N\le 2Y_N$ eventually, even if the last index has an unusually large jump. This proves (3). For (1) take any $\theta<\lambda$ with $\theta>0$, then let $\theta$ increase to $\lambda$. The exceptional set in (2) lies in the exceptional set in (1) for every $\lambda<1$, by telescoping $I_k$. Finally the smaller price lies between $I_k-e_k$ and $D_k$ by [comparison (9)](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#the-square-and-the-half-width) for all large $k$, so the same proof applies.

## A predetermined finite list at each cutoff

The exceptional set in (2) might contain all rational allowances. There is nevertheless a version using only a finite list of rational allowances specified in advance at each $N$. Fix $\epsilon,\delta>0$. Under failure, put $m=\lceil\ln N\rceil$ and use $t=j/m$ for $0\le j<m$. Then

~~~math
 \frac1m\#\left\{0\le j\lt m:
   V_N(j/m)>\delta\,(\ln(2+L_{N+1}(j/m)))^{2+\epsilon}\right\}
                   \longrightarrow0 .                               \tag{6}
~~~

One can equally use the rational budget factors $1+j/m$ by taking $t=\log_2(1+j/m)$. Thus a positive proportion violating this bound along a subsequence would suffice for uniform growth. The allowances need not recur.

To see this, write $b(x)=(\ln(2+x))^{2+\epsilon/2}$. On either grid, an interval of length $r$ contains a fraction $O(r+1/m)$ of the points by the spacing. The degree bound gives $R_N\le C(1+\ln N)=:U_N$ uniformly. Average over the grid the quantity

~~~math
                   \int_0^{U_N}\sum_k
                           \mathbf 1_{E_k(x)}(t)\frac{dx}{b(x)} .
~~~

The crossing bounds make the average at most

~~~math
             O\left(1+\int_2^\infty\frac{a(x)}{b(x)}\,dx
                           +\frac{U_N}{m}\right)=O_\epsilon(1).
~~~

Outside a fraction $O_\epsilon(1/K)$ the quantity is at most $K$, so $Z_t(R_N)\le K b(R_N)$. For each fixed $K$ the preceding stopping argument now gives $R_N\le2Y_N$ uniformly on the retained points for large $N$, using $Y_N\ge L_{N+1}(0)\to\infty$. There $V_N(t)\le K b(2Y_N)+O(1)$, below the threshold in (6) eventually. Let $K$ increase to infinity. The same argument works for the smaller price.
