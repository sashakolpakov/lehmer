# Two exact limits for counting conjugates on the unit circle

The order and the shift in a scalar binary sum can distinguish the **number** of conjugates on the unit circle from their **proportion**. This gives a derivative criterion at each fixed order, with a specified measure threshold. It also gives a limit with a forbidden interval of values in the problem of proving uniform growth.

## The finite counts

Let $n=N^3$ and consider $n$-bit primes $p$ and multipliers $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$. Use

~~~math
          c=\frac{\ln2}{100},\qquad
          M=100n+\lceil n/\ln N\rceil,\qquad
          A=\lceil\exp(M/g)\rceil .
~~~

Here $g\ge1$ and $N\ge2$. The extra length makes the ceiling $`c_N=n\ln2/M`$ approach $c$ from below with $`c-c_N\asymp1/\ln N`$. Let $s$ be the natural log of the number of distinct subset sums of $x^i$ on $`0\le i<N`$ and $W$ that for $(A+i)^{j-1}x^i$ on $`0\le i<M`$. Define

~~~math
       D=s-\frac{NW}{jM},\qquad
       a_j(N,g)=\mathbb E_p\max_x e^{-D},\qquad
       b_j(N,g)=\max\left(\frac12,\max_{p,x}\frac{NW}{jMs}\right).
~~~

The prime average is uniform and empty maxima contribute zero. Here $g$ is the divisor in the exponent of the shift, so it plays the role of $N/u$ in the [fixed shift parameter limit](an-exact-limit-for-the-best-single-shift-at-each-size.md).

For a nontorsion algebraic unit $\alpha$ put $H=\ln M(\alpha)$, $d=\deg\alpha$, and let $\nu$ count all conjugates on the unit circle. For each order $j$ define

~~~math
  \begin{aligned}
    \mathcal U_j&=\{\alpha:0\lt H\lt c/j\},
    \\ r_j(g)&=\min\{\nu:\alpha\in\mathcal U_j,\ d\ge gH\},
    \\ \rho_j&=\inf\{\nu/d:\alpha\in\mathcal U_j\}.
  \end{aligned}
~~~

The minimum or infimum of the empty set is $+\infty$.

**Theorem.** For each sufficiently large fixed $j$ the following statements hold.

1. For every fixed $g\ge1$ with $`r_j(g)<\infty`$,

~~~math
          \min_{p,x}D=r_j(g)\ln N+O_{j,g}(1),\qquad
          a_j(N,g)\asymp_{j,g}N^{-r_j(g)}.                            \tag{1}
~~~

If $`r_j(g)=\infty`$, then $`D\gg_{j,g}N/\ln N`$ uniformly. In either case the $k$-th radial derivative at one of $`\sum_{N\ge2} a_j(N,g)z^N`$ is finite exactly when $`r_j(g)>k+1`$. This includes $k=0$.

2. For the single sequence $g=\sqrt{\ln N}$, starting at $N\ge3$,

~~~math
           \boxed{\displaystyle
             \lim_{N\to\infty}\frac{N}{(\ln N)^{3/2}}
                   \big(1-b_j(N,\sqrt{\ln N})\big)=\rho_j .}           \tag{2}
~~~

The results are unchanged after removal of a vanishing fraction of the primes at each length. In (2) the only possibilities are a value **strictly less than one** and $+\infty$. Every nontorsion unit has at least two conjugates off the unit circle, so one member of $`\mathcal U_j`$ gives $`\rho_j<1`$.

In fact the direction bounding the limsup in (2) above by each individual $\nu/d$ holds for every fixed $j\ge150$. Thus the following assertion, phrased entirely in finite cyclic groups, is equivalent to uniform exponential growth,

~~~math
          \boxed{\displaystyle
            \exists j\ge150:\quad
              \limsup_{N\to\infty}\frac{N}{(\ln N)^{3/2}}
                      \big(1-b_j(N,\sqrt{\ln N})\big)\ge1 .}          \tag{3}
~~~

If growth fails, the [ordinary collision estimate (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) gives units of arbitrarily small positive log measure. This makes every $`\mathcal U_j`$ nonempty. Under growth splitting the full $n$-bit word into $N^2$ short words gives $s\gg N$, so $`b_j=1/2`$ eventually at every sufficiently large fixed $j$.

## Two inequalities on the same short polynomial

Write $t=s/N$. For $t\ge2c/j$ the field ceiling gives $D\ge s/2$. Otherwise for $j\ge150$ the [short lift (6)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#the-strict-inequality-at-every-finite-input) at large $N$ provides an irreducible polynomial with a nontorsion unit root $\alpha$ of degree $`d<N`$ reducing to $x$. It gives exact equality of short binary partitions, $d\ln2\le s$ and $H\le t$. Hence $`jH<2c<1/50`$. By the [single-shift formula (1)](the-joint-support-of-several-scalar-shifts.md#how-the-information-in-different-shifts-adds) and reduction,

~~~math
     \frac WM\le
         \min\big\{c_N,\ H+(j-1)\min(H,d/g)\big\}
                             +O_j(d\ln N/M).                         \tag{4}
~~~

The cap itself is exact as an upper bound, and rounding $A$ has been absorbed in the other error. Therefore

~~~math
   D\ge s-NH+\frac{j-1}{j}N(H-d/g)_+
                                    -O_j(d\ln N/N^2).                 \tag{5}
~~~

For $j$ sufficiently large, $H$ lies in the range of the [uniform estimate for near-neutral conjugates (1)](the-neutral-contribution-to-the-scalar-length-series.md). Thus, with absolute constants $`c_1,C>0`$, simultaneously for $0\le m\le\nu$,

~~~math
              s-NH\ge c_1 d+m\ln N-Cm^2\ln(2m+2).                    \tag{6}
~~~

No bound on the spacing of the arguments occurs here.

## Fixed divisor and the first divergent derivative

If $H\ge c/j$, the exact cap gives $`D\ge N(c-c_N)/j\gg_j N/\ln N`$. If $`H<c/j`$ but $`d<gH`$, the positive difference $H-d/g$ is bounded below in terms of $g,j$. Indeed $`d<gc/j`$ and bounded degree and measure permit only finitely many polynomials by the elementary symmetric coefficient bounds. Equation (5) gives $`D\gg_{g,j} N`$ in this case. For all remaining inputs use (6) with $`m=r_j(g)`$ in (5). Thus the proposed minimum is a lower bound up to $`O_{g,j}(1)`$, including the claimed separate estimate when the set is empty.

To attain the bound in the nonempty case fix a unit realizing $`r_j(g)`$, with minimal polynomial $P$. At a positive proportion of the primes of every large length $n$, $P$ has a root in the required interval by the [degree-one prime count](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) since $`2H<1`$. The short count satisfies

~~~math
                         s\le NH+\nu\ln N+O_\alpha(1)                \tag{7}
~~~

by [embedding boxes (12)](the-neutral-contribution-to-the-scalar-length-series.md#appending-an-earlier-word). The long integer reading has log support at least $`jMH-O_{\alpha,j}(\ln M)`$ by the single-shift formula, since $d\ln A\ge MH$. We may transfer this lower bound with loss $`O_{\alpha,j,g}(\ln n)`$ at a positive proportion of primes. Indeed each nonzero difference norm has logarithm $`O_{\alpha,j,g}(n)`$, so the [pair count after (3)](an-exact-limit-for-the-best-single-shift-at-each-size.md#attaining-each-term-at-all-large-lengths) applies. There is room under the cap since $`jH<c`$ strictly. Hence $`D\le\nu\ln N+O_{\alpha,j,g}(1)`$. The unit can be fixed in terms of $j,g$. This proves both statements of (1). The derivative criterion follows by summing $`N^k a_j(N,g)`$.

## Growing divisor and the proportion of neutral conjugates

Let $g=\sqrt{\ln N}$. To prove the lower bound in (2), consider any subsequence on which the normalized expression is bounded above. The floor cannot attain the maximum for large $N$ in this subsequence. At a maximizing input put $`\epsilon=1-b_j(N,g)`$. By (5)–(6) it is nonnegative for all large $N$ and $\epsilon=O(g\ln N/N)$. We have

~~~math
     H\le t\le\frac{c_N}{j(1-\epsilon)}<\frac cj,\qquad
     d\ge(1-o(1))tg.                                                 \tag{8}
~~~

The strict inequality uses $g\ln N/N=o(1/\ln N)$. For the last estimate in (8), insert $W/M=jt(1-\epsilon)$ in (4), use $H\le t$, and divide by $t$, using $d/t\le N/\ln2$ to control the error. In particular if $`\mathcal U_j`$ is empty no such subsequence exists.

Suppose $`\rho_j>0`$ is finite. Use $`m=\lceil\rho_j\min(d,tg)\rceil`$, so $1\le m\le\nu$ and $m=O(g+1)$. The loss in (6) is $o(m\ln N)$ uniformly even for growing $m$. By (5)–(6),

~~~math
          Nt\epsilon=D\ge(1-o(1))m\ln N
                    \ge (\rho_j-o(1))tg\ln N .
~~~

This proves the lower bound, with the zero case immediate.

For the reverse bound, fix any $`\alpha\in\mathcal U_j`$. This argument works for $j\ge150$. Choose a prime $b$ just above $Hg/d$, with $b\sim Hg/d$. Such choices exist by the prime number theorem. Take $P$ the minimal polynomial and let $\beta^b=\alpha$. The [repetition argument](recovering-the-collision-radius-at-the-full-prime-width.md#repeating-an-integer-table-before-reduction) shows that $P(T^b)$ is irreducible for large $N$, of degree $bd$ and log measure $H$.

Take the positive proportion of $n$-bit primes at which $P$ has an eligible root $y$. The proportion of all $n$-bit primes with $p\equiv1\bmod b$ is $O(1/b)$ by the [Brun–Titchmarsh inequality](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36), since $`b\asymp_\alpha\sqrt{\ln N}`$ and the dyad has size comparable to $2^n$. Discard these primes and take the unique solution of $x^b=y$, whose order equals that of $y$.

By the single-shift formula, the long integer count at $\beta$ has log at least $`jMH-O_{\alpha,j}(b\ln M)`$ since $bd\ge Hg$. Each nonzero difference has log absolute norm at most

~~~math
           MH+bd(\ln M+(j-1)\ln(A+M))=O_{\alpha,j}(n),
~~~

using $`b=O_\alpha(g)`$. Thus the same pair count as for fixed $g$ gives $`W/M\ge jH-O_{\alpha,j}(b\ln M/M)`$ at a positive proportion of primes. On the short word split into $b$ classes of exponents modulo $b$ and use (7) at $y$. This gives

~~~math
         s\le NH+\nu b\ln(2N/b)+O_\alpha(b).
~~~

Combining the two estimates and $b/g\to H/d$ gives

~~~math
     \limsup_{N\to\infty}\frac N{g\ln N}(1-b_j(N,g))\le\frac{\nu}{d}.
~~~

Taking the infimum proves (2).

## What is still needed

For all sufficiently large fixed $j$ the [degree estimate (3)](the-degree-forced-by-a-small-gap-at-one-half.md#retaining-the-additive-cost-of-the-degree) and (4) imply $`1-b_j(N,g)\gg j^{1/3}(\ln j)g/N`$ at $g=\sqrt{\ln N}$. Indeed a ratio above $1/2$ forces $`t<2c/j`$ and $d\gg tg$ by (4), and (5) retains the degree cost. The estimate therefore yields a lower bound of order $j^{1/3}\ln j/\ln N$ in (3). The target is a limsup of at least one with $j$ fixed. Passing to larger orders as $N$ grows would change that requirement.
