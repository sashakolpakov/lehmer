# The first derivative to reach one for an arbitrary binary collision

For each prime and multiplier one arbitrary collision and one arbitrary irreducible factor suffice. There is a first crossing of a fixed rational threshold. Its location divided by the bit length has a limit independent of both choices.

## The finite test

Take $n$ large. Average uniformly over the primes $2^{n-1}<p\le2^n$, and within each prime average uniformly over the $x\in\mathbb F_p^\times$ of order at least $n$. Do the following once per pair.

1. Choose **any** two different binary words of length $n$ with the same sum of powers of $x$ modulo $p$. There is a repetition since $2^n>p$. Write $Z$ for the difference polynomial with leading sign chosen positive.
2. Choose **any** monic irreducible integer factor $P$ of $Z$ satisfying $P(x)=0\bmod p$. Such a factor exists by monicity. If it is cyclotomic, assign zero at every index. Otherwise assign $1/\Delta_j(P)$ at index $j$, where $\Delta_j(P)$ is the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{j-1}P$, with $\Delta_0=1$.

Use the same choices for all $j$. Each noncyclotomic selection has a nontorsion unit root, since $x\ne0$ and the lowest nonzero coefficient of $Z$ has modulus one. The cyclotomic check is finite. A cyclotomic factor of degree below $n$ has conductor at most $2n^2$ by $\varphi(r)\ge\sqrt{r/2}$.

Write $c_j$ for the average. Form the polynomial and rational numbers
~~~math
 \begin{aligned}
       W&=2n\lceil(\ln n)^3\rceil,\qquad A_n(z)=\sum_{j=0}^W c_j z^j,
       \\ U_k&=\frac{A_n^{(k)}(1)}{k!}=\sum_{j=k}^W\binom jk c_j,\qquad
       b_n=\min\{1\le k\le 2n: U_k\ge1\}.
 \end{aligned}
~~~
Use $b_n=2n+1$ for the empty set. This construction has no minimization over relations, divisors or lattices. Only the first crossing of the resulting list of numbers matters. The [earlier orbit bound](an-abel-average-of-one-arbitrary-binary-collision-at-each-multiplier.md) uses an average over divisors and a default term. Neither is used here.

**The remaining inequality in these terms** is to prove that for some $\eta>0$, infinitely many $n$ satisfy
~~~math
              \sum_{j=k}^W\binom jk c_j < 1
                        \quad(1\le k\le\eta n).                         \tag{1}
~~~
One may use any one rule for the two choices. It even suffices to prove $U_{\lfloor\eta n\rfloor}<1$ infinitely often for one fixed $0<\eta<2$.

## Location of the crossing

Let $H_s$ be the minimum log Mahler measure of a nontorsion unit of degree at most $s$, $`H_*`$ the infimum over all degrees, and
~~~math
       G_s=\frac1{\exp(2H_s)-1},\qquad G_*=\frac1{\exp(2H_*)-1},
                   \qquad d=\lfloor n/(\ln n)^5\rfloor .
~~~
Allow $`G_*=\infty`$. The degree-ten example gives $G_s>2$ for $s\ge10$ by its [measure below $1.1763$](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure).

**Theorem.** Uniformly over both choices, the crossing exists for all sufficiently large $n$, and
~~~math
     \frac{n\ln2-O(n/\ln n)}{\ln G_n}
                  \le b_n\le
     \frac{n\ln2+O(n/(\ln n)^4)}{\ln G_d}+1.                           \tag{2}
~~~
In particular
~~~math
        \boxed{\displaystyle\lim_{n\to\infty}\frac{b_n}{n}
                           =\frac{\ln2}{\ln G_*}}                      \tag{3}
~~~
with value zero in the infinite case. For every fixed $0<\alpha<2$ and $k=\lfloor\alpha n\rfloor$,
~~~math
        \lim_{n\to\infty}\frac{\ln U_k}{n}
                       =\alpha\ln G_*-\ln2,\qquad
        \lim_{n\to\infty}\frac{U_{k+1}}{U_k}=G_* .                     \tag{4}
~~~
Consequently (1), the single-index version stated after it and [uniform exponential growth of the binary support](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) are equivalent. Below the limiting crossing fraction the derivative tends exponentially to zero, and above it the derivative grows exponentially or faster. We make no claim about the value right at the limiting fraction.

The unconditional lower bound in (2) gives
~~~math
                  b_n\ge\left(\frac{\ln2}3-o(1)\right)
                              \frac{n}{\ln\ln n} .                     \tag{5}
~~~
Indeed [Louboutin's estimate as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2) gives $H_n\gg(\ln\ln n/\ln n)^3$ and $G_n\ll(\ln n/\ln\ln n)^3$. Replacing (5) by a linear lower bound along some unbounded sequence remains open.

## Every collision selects the same factor at the needed reductions

Let $P$ attain $H_d$, of degree $s\le d$, and let $P(x)=0\bmod p$ at an eligible pair. We claim that every allowed selection at this pair returns $P$. In particular we must handle a possible repeated factor in an arbitrary signed difference.

Take the multiplicity $a\ge0$ of $P$ in $Z$, write $Z=P^a B$ and take the Hasse derivative
~~~math
        D_a Z(T)=\sum_{i\ge a}\binom ia z_i T^{i-a},\qquad
                          Z(T)=\sum_i z_i T^i .
~~~
At any root $u$ of $P$, the coefficient of $v^a$ in $Z(u+v)$ gives
~~~math
                       (D_a Z)(u)=P'(u)^a B(u)\ne0.
~~~
The same identity holds modulo $P$ as a polynomial identity over the integers, by monic division. The integer resultant is therefore nonzero and satisfies
~~~math
          \ln|\mathop{\mathrm{Res}}(P,D_a Z)|
                       \le s(a+1)\ln n+nH_d .                          \tag{6}
~~~
Indeed at each root use the bound $n^{a+1}\max(1,|u|)^n$ and multiply. On the other hand $aH_d\le\ln M(Z)\le(\ln n)/2$ by multiplicativity and Parseval. The degree bound used for (5) gives
~~~math
       a\ll(\ln n)^4/(\ln\ln n)^3,\qquad s(a+1)\ln n=o(n).
~~~
Since $H_d<\ln\sqrt2$ eventually, (6) is strictly below $\ln p$. If $B(x)=0\bmod p$, then $D_a Z$ and $P$ would have a common root modulo $p$ and the resultant would be divisible by $p$. Thus $B(x)\ne0\bmod p$. This forces $a\ge1$ and excludes every other irreducible choice. It also shows $P'(x)\ne0\bmod p$.

## Lower bound for the derivatives

A proportion at least $\exp(-O(s\ln(2s)))$ of the primes in the dyad admit such a root of order above $2n^2$. This is the [moving degree-one prime estimate used for (6)](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound), with the prime bit length here equal to $n$. Its hypotheses hold since $s\ln(2s)=o(n)$ and $H_d$ stays bounded. Excluding orders through $2n^2$ costs only $O(sn^2+n^4)$ in log prime weight. Each prime with one such root gives it conditional probability at least $2^{-n}$. The preceding argument forces the selection of $P$ there.

The [Vandermonde volume estimate](one-short-orbit-and-the-exact-exponential-threshold.md#thresholds-and-the-converse) gives
~~~math
          \Delta_j(P)\le(j+s)^s\exp(2(j+s-1)H_d).
~~~
Hence for every $0\le j\le W$, since $s\ln(W+s)=O(n/(\ln n)^4)$,
~~~math
                 c_j\ge 2^{-n}\exp(-O(n/(\ln n)^4))e^{-2jH_d}.
~~~
The full sum of $\binom jk q^j$ over $j\ge k$, at $q=e^{-2H_d}$, is $(1+G_d)G_d^k$. The normalized mean of $j$ is $k+(k+1)G_d=o(W)$ uniformly for $1\le k\le2n$ by the estimate for (5). Thus at least half the mass occurs by $W$. We obtain
~~~math
                U_k\ge 2^{-n}\exp(-O(n/(\ln n)^4))G_d^k
                             \qquad (1\le k\le2n).                    \tag{7}
~~~
This supplies the upper bound in (2), with the integer rounding included.

## How rare an exceptional factor must be

For each fixed $R\ge2$, restrict the average to selected noncyclotomic factors with $M(P)\le R$, keeping the original probability weights. Write its total probability as $m_R$. By the [bounded-measure count (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md), at most $\exp(O_R(n/\ln n))$ positive-leading integer polynomials of degree at most $n$ have measure at most $R$. Each has at most $n$ residue roots here, since the selections are monic. There are at least $p-1-\sum_{i<n}i$ eligible multipliers. Thus
~~~math
                       m_R\le 2^{-n}\exp(O_R(n/\ln n)).                \tag{8}
~~~
For each selected polynomial the successive squared orthogonalized lengths are at least $M(P)^2$ by Jensen and Parseval. Its inverse determinant is at most $M(P)^{-2j}$. Using the full binomial sums as upper bounds gives
~~~math
       U_k\le m_R(1+G_n)G_n^k
                         +(1+g_R)g_R^k,\qquad
                  g_R=\frac1{R^2-1}.                                  \tag{9}
~~~
For $R=2$ and $k\ge1$, the second term is at most $4/9$. This proves the lower bound in (2). Taking limits in (2) gives (3).

For $k=\lfloor\alpha n\rfloor$, choose a fixed $R$ so large that $\alpha\ln g_R<-2\ln2$. Equations (7)–(9) prove the first limit in (4), including when $G_d\to\infty$. In particular the contribution of $M(P)>R$ to $U_k$ is exponentially smaller than $U_k$.

## From the growth rate to the adjacent ratio

Keep this fixed $R$. Write $V_i$ for the normalized derivatives of the restricted average over $M(P)\le R$ with the shift sum extended to infinity. Its coefficients are positive for large $n$ by the forced selection in (7). The [log-convexity argument (5)–(7)](an-abel-average-of-one-arbitrary-binary-collision-at-each-multiplier.md#recovering-the-small-contribution-by-adjacent-derivatives) gives
~~~math
                (V_k/V_0)^{1/k}\le V_{k+1}/V_k\le G_n .
~~~
In detail, the adjacent ratios of the coefficients increase since each reciprocal Gram sequence has this property and Cauchy–Schwarz preserves it under averaging. Pascal's identity expresses $V_{i+1}/(V_i+V_{i+1})$ as their mean under weights that tilt increasingly towards higher indices as $i$ increases. Thus the consecutive derivative ratios increase, giving the geometric mean bound.

Here $V_0\le(1+G_n)m_R$. The witness for (7) belongs to the restricted average, so (7)–(8) imply
~~~math
                  V_{k+1}/V_k\ge G_d\exp(-O_\alpha(1/\ln n)).
~~~
Finally $V_i=U_i(1+O(e^{-c_\alpha n}))$ for $i=k,k+1$ and some $c_\alpha>0$. The omitted factors were bounded in (9). For the added indices $j>W$, the terms are bounded by
~~~math
            \binom ji e^{-2jH_n}\le e^{-jH_n},
~~~
since $WH_n/i\gg(\ln\ln n)^3$ dominates $\ln(\mathrm e W/i)=O(\ln\ln n)$ and $\ln(\mathrm e s)/s$ decreases for $s>1$. Their sum is exponentially negligible compared with (7). This proves the second limit in (4).

The cancellation of the factor $2^{-n}$ between $V_k$ and $V_0$ matters here. It is the cost of locating one residue root among the multipliers. Keeping that cost in (7) but omitting it in (8) would lose a fixed factor at every linear derivative order.


## One coefficient and a sharp crossing

The coefficient at the original word length already gives a gap test. Uniformly over the choices,
~~~math
                    -\frac1{2n}\ln(2^n c_n)\longrightarrow H_* .        \tag{10}
~~~
Indeed the estimate before (7) gives the lower bound for $c_n$. Splitting at $R=2$ as in (8) gives
~~~math
       2^{-n}e^{-2nH_d-O(n/(\ln n)^4)}
             \le c_n\le 2^{-n}e^{-2nH_n+O(n/\ln n)}+4^{-n}.
~~~
The last term is negligible since $2H_n$ stays strictly below $\ln2$.

For all sufficiently large $n$ the first crossing cannot reverse anywhere in the tested range. For $1\le k\le2n$,
~~~math
     U_k\ge1\quad\Longrightarrow\quad
       \exp\!\left(\frac{n}{k}\left(\ln2-O(1/\ln n)\right)\right)
                         \le\frac{U_{k+1}}{U_k}\le G_n .                \tag{11}
~~~
The upper bound follows from $c_{j+1}\le e^{-2H_n}c_j$ by Pascal's rule. For the lower bound take $R=2$ in the preceding argument. By (5), $k\gg n/\ln\ln n$. By (9), $V_k\ge U_k-(4/3)3^{-k}$ and $V_0\le2^{-n}\exp(O(n/\ln n))$. Log-convexity gives
~~~math
       V_{k+1}\ge V_k(V_k/V_0)^{1/k}.
~~~
Subtracting the tail beyond $W$, bounded uniformly by $\exp(-\Omega(n(\ln\ln n)^3))$ as above, and using $U_k\ge1$ proves (11).

## Escape of mass at the first crossing

Put a probability distribution on $j$ by
~~~math
                   \Pr(J_n=j)=\frac{\binom j{b_n}c_j}{U_{b_n}}
                                \qquad (b_n\le j\le W).
~~~

* If $`H_*>0`$, some fixed $C$ gives $\Pr(J_n>Cn)\le e^{-c n}$ for some $c>0$ and all large $n$.
* If $`H_*=0`$, then $\Pr(J_n\le Cn)\to0$ for **every** fixed $C$.

Indeed in the first case use $`c_j\le e^{-2H_*j}`$ and $b_n\le2n$. For sufficiently large $C$ the binomial coefficient for $j>Cn$ is at most $`e^{H_*j}`$, by $`2n\ln(\mathrm e j/(2n))\le H_*j`$. Sum the geometric tail and use $U_{b_n}\ge1$. In the second case $b_n=o(n)$ by (3), while $b_n\to\infty$ by (5). For $M(P)\le2$ the numerator summed over $j\le Cn$ is at most
~~~math
           m_2\binom{\lfloor Cn\rfloor+1}{b_n+1}
                     \le \exp(-n\ln2+o(n))
~~~
by (8) and the binomial sum identity. For the remaining factors it is at most $(4/3)3^{-b_n}$. Both vanish.

Thus even a fixed positive fraction of the mass below a fixed multiple of $n$ along an unbounded sequence would suffice. Proving such retention is the outstanding step.


## A Tauberian test using only the first n shifts

Keep exactly the same choices and coefficients. We can use just the truncated polynomial $B_n(z)=\sum_{j=0}^n c_j z^j$. Put $m=\lfloor n/2\rfloor$ and $`q_*=\exp(-2H_*)`$. Then
~~~math
     \boxed{\displaystyle
       \lim_{n\to\infty}
        \frac{B_n^{(m)}(1)}{m!\binom nm c_n}
         =\frac{2q_*}{2q_*-1}
         =\frac{2}{2-\exp(2H_*)}.}                                    \tag{12}
~~~
Thus it suffices to beat **two** by a fixed positive margin along any unbounded sequence. This is a comparison with the very last summand of a positive sum. No information about indices above $n$ is used in the proof.

First, uniformly over $m\le j<n$ and over the choices,
~~~math
       \exp(-2H_d-O(1/\ln n))\le \frac{c_{j+1}}{c_j}\le e^{-2H_n}.       \tag{13}
~~~
For the lower bound let $a_j$ be the contribution to $c_j$ from the selections of measure at most four, with cyclotomic choices still assigned zero. The sequence is log-convex and $a_0=m_4$. It contains all the forced selections, so by the coefficient estimate before (7) and by (8),
~~~math
        \frac{a_{j+1}}{a_j}\ge(a_j/a_0)^{1/j}
                              \ge\exp(-2H_d-O(1/\ln n)).
~~~
Also $0\le c_j-a_j\le16^{-j}$, exponentially small relative to $a_j$ for $j\ge m$ through $n$, since $2H_d<\ln2$ and $a_j\ge2^{-n}\exp(-2jH_d-O(n/(\ln n)^4))$. This proves the lower bound. The upper bound follows term by term by orthogonalizing the shifts. In particular the single adjacent ratio $c_n/c_{n-1}$ tends to $`q_*`$.

Write $w_j=\binom jm c_j$ for $m\le j\le n$. Then
~~~math
           \frac{w_{j-1}}{w_j}=\left(1-\frac mj\right)\frac{c_{j-1}}{c_j}
                           \qquad(m\lt j\le n).
~~~
Since $`q_*>1/2`$, (13) bounds all these ratios by one fixed $\rho<1$ for large $n$. At each fixed distance from the end they tend to $`1/(2q_*)`$. Consequently $`w_{n-l}/w_n\to(2q_*)^{-l}`$ for every fixed $l\ge0$, with the summable majorant $\rho^l$ after extending by zero. Summing the geometric limit proves (12).

The mean distance from the last term under these weights likewise tends to $`1/(2q_*-1)`$ by domination with $l\rho^l$. A gap would force this mean above one by a fixed amount. The geometric domination gives convergence, but leaves the strict inequality unproved.


## How far the finite ratio is above two

Denote the finite ratio in (12) by $D_n$. The comparison also gives
~~~math
    \frac{2}{2-\exp(2H_n)}-O(1/n)\le D_n
                 \le\frac{2}{2-\exp(2H_d)}+O(1/\ln n).                 \tag{14}
~~~
For the upper bound use (13) and $1-m/j\le1/2+1/(2n)$ in each backward ratio and sum the geometric majorant. For the lower bound, for $0\le l\le n/4$,
~~~math
       \frac{\binom{n-l}m}{\binom nm}
           \ge 2^{-l}\prod_{a=0}^{l-1}\left(1-\frac a{n-a}\right)
           \ge 2^{-l}(1-O(l^2/n)).
~~~
Combine with $c_{n-l}/c_n\ge\exp(2lH_n)$ and sum. Since $\exp(2H_n)/2$ stays uniformly below one, the quadratic error contributes $O(1/n)$ and the discarded geometric tail is exponentially small.

In particular the $9/4$ constant in the [degree estimate](https://arxiv.org/pdf/1211.3110#page=2) yields
~~~math
                   D_n\ge 2+(9-o(1))
                            \left(\frac{\ln\ln n}{\ln n}\right)^3 .    \tag{15}
~~~
Indeed $2/(2-\exp(2u))\ge2+4u$ on $0\le u<\ln\sqrt2$. Thus $D_n$ eventually exceeds two even in the possible case of a limit equal to two. A fixed excess on infinitely many lengths remains necessary.
