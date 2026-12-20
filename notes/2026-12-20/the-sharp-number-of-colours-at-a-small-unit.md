# The sharp number of colours at a small unit

## The threshold

Use the [colouring experiment](replacing-opposite-pairs-by-coloured-cycles.md#a-lower-bound-for-all-primes) with window length $b$, bit length $m$ and $j=6\lfloor m/(6b)\rfloor$. Each slot gives two independent uniform positions in a common uniform window on the cycle of positions. Require different endpoints in each slot and condition on equality of the two sums of powers. Let $T_k$ count the colourings of the $j$ slots with $k$ labelled colours such that each colour separately returns and no single colour contains opposite edges.

First use a nontorsion algebraic unit $\beta$ of degree $d$ with log measure $H\to0$ and exact equality of sums at $\beta$. Assume

~~~math
        bH^3/\ln(e/H)\to\infty,\qquad
          b^2=o(mH),\qquad d\ln(3m)=o(jH^6).                          \tag{1}
~~~

Write $N_l$ for the unconditioned probability of a return of $l$ pairs with distinct endpoints within each pair, and $`N'_l`$ with opposite edges forbidden as well. Put $u=b\sqrt{N_j/N_{j-2}}$.

**Theorem.** For every fixed $\lambda>0$, if $kH\to\lambda$, then

~~~math
   \boxed{\displaystyle
       uH\to1,\qquad
       \frac{\ln\mathbb E T_k}{jH^2}\longrightarrow
                         \frac{11\lambda}{60}-\frac13 .}              \tag{2}
~~~

The result holds also at any reduction with $mH+d\ln(3m)<\ln p$. Thus the least number of colours giving at least as many allowed coloured returns as returns is asymptotic to $20/(11H)$, or equivalently to $20u/11$. The existence of such a sequence of units is open.

## A criterion entirely in the prime cycle

Let $k=k(b)$ be any prescribed integer function with $k\to\infty$ and $k^3\ln b=o(b)$. Uniform exponential growth of the ordinary binary subset sums is equivalent to the following comparison.

> For arbitrarily large $b$, for every sufficiently large $m$ depending on $b$, every $m$-bit prime $p$ and every $x$ of order at least $m$ modulo $p$, the number of allowed coloured returns is at least the number of returns.

Under growth the [fixed palette argument using triangles](colouring-returns-of-noncancelling-pairs-in-windows.md#directed-triangles-under-uniform-growth) works eventually. Under failure, use the [power and prime construction](the-sharp-covering-threshold-for-one-pair-per-window.md#tuning-the-measure-and-passing-to-primes) with target $1/k$. It gives $H=1/k+O(k^{-2})$ and eligible primes of arbitrarily large bit length at each sufficiently large $b$. Choose $m$ large enough for all width and norm requirements. Then (2) with $\lambda=1$ gives

~~~math
                  \ln\mathbb E T_k=(-3/20+o(1))j/k^2<0 .
~~~

All comparisons count ordered choices, including the windows, so the mean is exactly the quotient of the two integer counts. For example $k=\lfloor(b/\ln^2 b)^{1/3}\rfloor$ is admissible. A uniform proof of the comparison remains open.

## The cubic contribution of the window matrix

Write $A$ for the matrix of cyclic window averages, $`K=A^* A`$ and $z_i=\chi(\beta^i)$ for Haar character $\chi$. The transform for one pair with distinct endpoints is $`Y=\|Az\|^2/m-1/b`$. We have $N_l=\mathbb E Y^l$ even though $Y$ may be negative. For the pressure $P$ of the unit use [the contact parameters (6)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure),

~~~math
       P(s)\le s^2/(4\tau),\qquad
       s_*=2\tau\mu,\qquad P(s_*)=\tau\mu^2,\qquad
       \tau\sim H,\qquad\mu\to1.
~~~

Choose $\delta=o(H^2)$ with $\delta bH/\ln(e/H)\to\infty$ and $\delta\ge H^3$, possible by (1). Put $\sigma=(1-\delta)\tau$ and

~~~math
          J_\sigma=(m\sigma)^2\omega_2,\qquad
          V_\sigma=(m\sigma)^3\omega_3 ,
~~~

where $\omega_l$ is the total weight of simple directed cycles of length $l$ up to rotation as in [the cycle sums (3)](replacing-opposite-pairs-by-coloured-cycles.md#inserting-directed-cycles). Thus $J_\sigma\sim jH^2/3$ and $V_\sigma\sim 11jH^3/60$. We prove

~~~math
           \ln\mathbb E e^{\sigma mY}
                         \le J_\sigma+V_\sigma+o(jH^3).              \tag{3}
~~~

Use the [complex Gaussian integral and comparison (4)](colouring-returns-of-noncancelling-pairs-in-windows.md#a-gaussian-comparison). With $G$ standard independent circular complex Gaussians of variance one, set $`S=\sqrt b A^*G`$ and $s_i=2\sqrt{\sigma/b}|S_i|$. The [pressure inequality for arbitrary couplings](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure) gives

~~~math
         \mathbb E e^{\sigma mY}
            \le e^{-\sigma m/b}\mathbb E_G \exp\sum_i P(s_i).
~~~

Integrate $\exp(\sum_i s_i^2/4)$ first, giving $\det(I-\sigma K)^{-1}$. Under this tilt $S$ has covariance $bK(I-\sigma K)^{-1}$, with norm at most $b/(1-\sigma)$ and common variance $v\in[1,(1-\sigma)^{-1}]$. Put $q=b/((1-\sigma)v)$ and $D=|S_i|^2/v$, which has density $e^{-D}$ on the positive half-line. The remaining integral is bounded by the $m/q$ power of the single marginal integral of $\exp(q(P(s_i)-s_i^2/4))$.

* For $s_i\le H^2$, the [quartic bound (1)](a-quartic-bound-for-signed-returns-by-two-contour-shifts.md#the-uniform-estimate) and $\ln I_0(s)\le s^2/4$ bound the exponent above by $C\ln(e/H)D^2/b$. Here $D\ll bH^3$, so this bound is at most $D/2$. By $e^y-1\le ye^y$ for $y\ge0$, the excess above one integrated over this range is at most $O(\ln(e/H)/b)=o(H^3)$.
* For $H^2<s_i\le cH$ with sufficiently small fixed $c$, the [small argument bound (4)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure) gives $P(s_i)\le s_i^2/(8\sigma)$. The exponent is at most $D/2$, and $D\gg bH^3$. This costs $o(H^3)$.
* Above $cH$ the contact bound gives an exponent at most $(1-\delta/(1-\sigma))D$ with $D\gg bH$. The contribution is $O(\delta^{-1}e^{-c'\delta bH})=o(H^3)$.

Thus the total log cost of the remaining integral is $o(jH^3)$. As $K$ has spectrum in $[0,1]$ and trace $m/b$,

~~~math
   -\sigma m/b-\ln\det(I-\sigma K)
    =\tfrac12\sigma^2\mathop{\mathrm{tr}}K^2
      +\tfrac13\sigma^3\mathop{\mathrm{tr}}K^3+O(jH^4)
    =J_\sigma+V_\sigma+o(jH^3).
~~~

Indeed the off-diagonal part is $m$ times the edge probability matrix, and its square and cube have traces $2m^2\omega_2$ and $3m^3\omega_3$. The diagonal $I/b$ introduces an error $O(jH^2/b)$ in the last equality. This proves (3).

## Extracting the coefficients

Write $B_l=l!/(m\tau)^l$. In (3) keep the terms formed by inserting $h=\lfloor J_\sigma\rfloor$ opposite pairs into a tuple counted by $`N'_l`$, $0\le l\le j$. The [insertion estimate (6)](colouring-returns-of-noncancelling-pairs-in-windows.md#inserting-opposite-pairs) yields

~~~math
   \mathbb E e^{\sigma mY}
      \ge \frac{(m\sigma)^l N'_l}{l!}
             \frac{J_\sigma^h}{h!}\exp(-O(h/b^2)).
~~~

Indeed each insertion loses at most a fraction $O(j/(mb))=O(b^{-2})$ of the pair weight by excluding all previously used edges in either direction. The log of the factor after the first fraction is $J_\sigma+o(jH^3)$ by Stirling and (1). Therefore uniformly

~~~math
            N'_l\le B_l
           \exp\big(V_\sigma+o(jH^3)-l\ln(1-\delta)\big).              \tag{4}
~~~

We also need

~~~math
       N_l=B_l\exp(J_\sigma+o(jH^2))
                 \qquad (j/2\le l\le 2j).                            \tag{5}
~~~

The upper bound is immediate by keeping one term of (3). For the lower bound we detail the width requirements for reusing the [prefix estimate (7)–(8)](colouring-returns-of-noncancelling-pairs-in-windows.md#a-matching-lower-bound-without-opposite-pairs). First take $j/3\le l\le2j$ and $n=\lfloor l/(\tau\mu^2)\rfloor$, $a=n/m$. Then $a\asymp 1/(bH)$ and $b/n=O(b^2H/m)=o(H^2)$. Restrict to windows in the prefix of length $n$. The edge weights there have sum at most $a$ and maximum $1/(mb)$. In the coefficient recursion for the generating function forbidding opposite edges, the error in each consecutive ratio at a transform value at least $\eta a$ is $O_\eta(l/(amb))=O_\eta(H/b)=o(H^2)$ for fixed small $\eta>0$. At a transform value below $\eta a$ the transform is at least $-a/b$ and the absolute coefficient times $l!$ is at most $(\eta a)^l\exp(o(jH^2))$, by the circle estimate there.

For the lower bound at large transform values use the tilt at $`s_*`$ on the prefix. The log normalizer error $O(d\ln(3m))$ is $o(lH^4)$ by (1). Thus with tilted probability at least half the average real part $X$ of the prefix phases lies within $H^2$ of $\mu$, by the contact bound at $`s_*\pm2\tau H^2`$. The restricted transform there is at least $a(X^2-O(b/n+1/b))$, with $1/b=o(H^2)$. Undoing the tilt gives a log contribution at least

~~~math
        l\left(\ln\frac{l}{m\tau}
                   +2\ln(X/\mu)-2X/\mu+1\right)-o(jH^2)
                   \ge \ln B_l-o(jH^2).
~~~

The smaller transform range is exponentially negligible since $B_l^{1/l}/a\to1/e$. Hence $`N'_l\ge B_l\exp(-o(jH^2))`$ in this range. For (5) insert $\lfloor J_\sigma\rfloor$ opposite pairs starting at $l-2\lfloor J_\sigma\rfloor$, now using the weight $m\tau$ in place of $m\sigma$. The factor gained after dividing by $B_l$ has log $J_\sigma+o(jH^2)$ since $\tau/\sigma\to1$.

Log convexity on even indices and (5) now give $u\sim bj/(m\tau)\sim1/H$. Explicitly, bracket $(\ln N_j-\ln N_{j-2})/2$ by slopes to even indices near $(1\pm\epsilon)j$ and use Stirling. Their differences from $\ln(j/(m\tau))$ are $O(\epsilon)+o(1)$ for fixed $0<\epsilon<1/4$. Then let $\epsilon$ decrease to zero.

Finally, distributing slots between colours gives exactly

~~~math
        N_j\mathbb E T_k=
        \sum_{l_1+\cdots+l_k=j}\frac{j!}{l_1!\cdots l_k!}
                                  \prod_{i=1}^k N'_{l_i}.
~~~

Apply (4). The factorials cancel, the total cost of $-\ln(1-\delta)$ is $o(jH^2)$, and $k\ln(j+1)=o(jH^2)$ by (1). With (5) we obtain

~~~math
         \ln\mathbb E T_k\le kV_\sigma-J_\sigma+o(jH^2).
~~~

Since $k/u\to\lambda$, the [triangle lower bound (1)](replacing-opposite-pairs-by-coloured-cycles.md#a-lower-bound-for-all-primes) gives the reverse inequality with the same precision. That proof uses only the real transform, orthogonality and cycle insertion and applies verbatim on the character torus. This proves (2). The assertion on the least number of colours follows by monotonicity and testing fixed $\lambda$ on either side of $20/11$. The reduction statement follows since any nonzero difference of the sums has nonzero norm smaller in absolute value than $p$ under the stated inequality. This applies to every colour simultaneously.
