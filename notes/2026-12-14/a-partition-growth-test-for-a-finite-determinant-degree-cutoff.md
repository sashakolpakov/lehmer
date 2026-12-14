# A partition growth test for a finite determinant degree cutoff

An explicit polynomial prefactor in a coefficient bound would give a computable last degree for the unrestricted determinant search. The leading exponential in this test can be obtained unconditionally. The gap is in the error term.

## Which degrees to count

At each even degree $d\ge8$, take the finite list of monic reciprocal irreducible integer polynomials with coefficients bounded in magnitude by $2^{d+1}$ and with no root-of-unity quotient between distinct roots. For each $P$ on the list, $R(P)$ is the ratio of its Gram determinants at shift counts $d^2$ and $d^2-1$. Define $B(d)$ to be the maximum of $\lceil1/(R(P)-1)\rceil$ over all listed polynomials of degree at most $d$, with maximum zero on the empty set. These are finite integer computations and $R(P)>1$. A record is an even degree with $B(d)>B(d-2)$. A last record gives the uniform margin $1/\max(1,B(d))$ once its degree is included in the computation. [Determinant lists and equivalence](what-is-finite-in-the-determinant-gap.md)

Retain the first record. After retaining degree $e$, retain the first subsequent record strictly above $2^{e^2}$, if one exists. Every record lies in an interval $[e,2^{e^2}]$ starting at a retained record. Thus a bound $D$ on the retained degrees gives $2^{D^2}$ as a last degree to check. Infinitely many records would still give infinitely many retained degrees.

For a retained degree $e$, set $h_e=\lceil\log_2 e\rceil^2$. Introduce $e+h_e$ distinguishable parts of weight $e$, each usable with arbitrary multiplicity. Write

~~~math
 F(z)=\prod_{e\ {\rm retained}}(1-z^e)^{-(e+h_e)},
 \qquad A(N)=\sum_{j=0}^N[z^j]F(z).
~~~

Every $A(N)$ is exactly computable using degrees through $N$. The extra $h_e$ parts ensure that even one late record exceeds any fixed polynomial prefactor. This is a generating function built from the degree records. A recurrence in the shift count for one polynomial gives no bound on its coefficients.

## An effective stopping rule

Suppose there are explicit $C\ge1$, $b\ge0$ and $n_0$ such that, at every even $n\ge n_0$,

~~~math
                         A(n^2)\le C\,4^n n^b.                 \tag{1}
~~~

At any retained $d$, its own parts give

~~~math
 A(d^2)\ge {2d+h_d\choose d}
 = {2d\choose d}\prod_{i=1}^{h_d}\frac{2d+i}{d+i}.
~~~

Indeed at most $d$ such parts can be used, and the cumulative multiset count is the displayed binomial. The central binomial coefficient is at least $4^d/(2d+1)$. Each term in the log of the product is at least $\log2-i/d$, using $\log(1+i/d)\le i/d$. The sum of the losses is at most one for $d\ge 2^{16}$. To see this, for $k=\lceil\log_2 d\rceil\ge17$ use $k^2(k^2+1)\le2^k<2d$. The first inequality holds at 17 and its left side increases by a factor less than two per step. At $d=2^{16}$ the bound follows directly. Thus every retained degree $d\ge2^{16}$ satisfies

~~~math
 \log A(d^2)\ge d\log4+\frac{(\log d)^2}{\log2}-\log(2d+1)-1 .
~~~

Put $u=1/\log2$. Choose an integer $D\ge\max(2^{16},n_0)$ with

~~~math
       \log D>(b+1)/(2u),\qquad
       u(\log D)^2>(b+1)\log D+\log(3C)+1.
~~~

The difference between the two sides of the second comparison increases for every larger degree. Since $2d+1\le3d$, the lower bound contradicts (1) at every retained $d\ge D$. Computing the determinant lists through $2^{D^2}$ now gives a certified margin in every degree. If the upper estimate is $C4^n n^b\exp(\theta(\log n)^2)$ with an explicit $\theta<u$, replace $u$ by $u-\theta$ in both comparisons. An asymptotic with an unspecified onset proves finiteness qualitatively. The numerical stopping rule uses a certified onset.

## The unconditional estimate

For the full list one has, for all $N\ge2$,

~~~math
      \log A(N)\le(\log4)\sqrt N+O\big((\log(2N))^2\big).   \tag{2}
~~~

Let $e$ be the largest retained degree at most $N$. If there is none, $A(N)=1$. Each earlier retained degree is at most $\sqrt{\log_2 e}$. Since the retained degrees at least double, and $h_j=O(j)$, the sum of all earlier color counts is $O(\sqrt{\log(2N)})$. Each earlier color can be used at most $N$ times, so together they contribute at most $O((\log(2N))^{3/2})$ to the logarithm of the count.

Put $k=\lfloor N/e\rfloor$. The contribution from the last degree is at most

~~~math
 {e+k+h_e\choose k}
 \le {e+k\choose k}(1+k/e)^{h_e}.
~~~

Writing $t=k/e$, the binomial theorem yields $\log {e+k\choose k}\le g(t)\sqrt{ek}$, where

~~~math
 g(t)=\frac{(1+t)\log(1+t)-t\log t}{\sqrt t}\le g(1)=\log4 .
~~~

Indeed $g(t)=g(1/t)$. For $t>1$ the derivative has the sign of $(t-1)\log(1+1/t)-\log t$, which is negative since $(t-1)/t\le\log t$. For $k\le4e$ the extra colors cost at most $h_e\log5=O((\log(2N))^2)$. For $k>4e$, the binomial contributes at most $g(4)\sqrt N$ with $g(4)<\log4$. The extra colors cost $O((\log(2N))^3)$, absorbed by $(\log4-g(4))\sqrt N$ for all sufficiently large $N$. This proves (2).

The critical coefficient can also be determined. Put $N=n^2$ and fix $0<\delta<1/2$. If $t$ is outside $[1-\delta,1+\delta]$, then $g(t)$ is bounded strictly below $\log4$, and the leading term absorbs every logarithmic error above. Inside this interval $e$ is comparable to $n$, since $t\le n^2/e^2<t+1/e$. Thus $h_e=(\log n)^2/(\log2)^2+O_\delta(\log n)$ and its multiplier $\log(1+t)$ is at most $\log(2+\delta)$. Divide the excess over $n\log4$ by $(\log n)^2$, take the upper limit, and then send $\delta$ to zero. This proves an unconditional upper bound of $1/\log2$ for that upper limit. The single-record bound attains it along the retained degrees if there are infinitely many. If the records stop, $F$ is a finite product and its cumulative coefficients grow at most polynomially. In particular,

~~~math
 \limsup_{\substack{n\to\infty\\n\ {\rm even}}}
 \frac{\log A(n^2)-n\log4}{(\log n)^2}
 =
 \begin{cases}
 -\infty & \text{if the determinant budgets are bounded},
 \\ 1/\log2 & \text{if they are unbounded}.
 \end{cases}
~~~

The coefficient of the squared logarithm in (2) matters. The proof of (2) works for any set of record degrees after the stated spacing procedure, including an infinite set. Obtaining (1), or a subcritical squared-logarithm bound, requires an upper estimate that uses the determinants themselves. The unrestricted finite cutoff remains open.

For comparison, in the family of noncyclotomic irreducible factors of Pisot shifts of order at least three, the degree series counting distinct factors with $R(P)\le(61/50)^2$ is exactly $z^{10}+z^{18}$. Degree 18 is the actual last exception for that family and threshold. [Family proof and exact checks](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)
