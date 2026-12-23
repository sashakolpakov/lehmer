# The exact cost of traversing a short cycle many times

## Two prices on the same cycle

Let $p$ be an odd prime of bit length $N$, let $P=\ln p$, and let $x$ have multiplicative order $r\ge2$ modulo $p$. Write $`Y_m=\sum_{i=0}^{m-1}X_i x^i`$ for independent fair bits and $`S_m=\ln|\mathop{\mathrm{supp}}Y_m|`$. Let $`H_\alpha(Y_m)`$ denote Rényi entropy in nats, with $`H_1`$ Shannon entropy and $`H_\infty`$ the negative log of the largest atom.

For $y\ge0$ let

~~~math
 \Lambda_m=\{a\in\mathbb Z^m:\sum_{i=0}^{m-1}a_i x^i=0\bmod p\},
 \qquad B_m(y)=\min_{M\subseteq\Lambda_m}
                \big(\ln\det M+(m-\mathrm{rank}\,M)y\big).
~~~

Use covolumes in the real spans, including $\det 0=1$. For subsets $A$ of the distinct primes dividing $r$, including the empty set, put

~~~math
      R_A=\prod_{\ell\in A}\frac{\ell}{\ell-1},\qquad
      S_A=\sum_{\ell\in A}\frac{\ln\ell}{\ell-1},\qquad
      T(y)=\min_A\frac{2y+S_A}{R_A}.
~~~

**Theorem.** For all these inputs,

~~~math
     \boxed{B_r(y)=\min(P,rT(y)/2).}                                   \tag{1}
~~~

Only initial segments of the increasing list of prime divisors are needed. If $N\le r\le 3N$ and $m/N\to\infty$, put $L=\ln(1+m/r)$. Uniformly for $1\le\alpha\le\infty$,

~~~math
 \boxed{\begin{aligned}
       S_m&=\min(P,rT(L)/2)+o(P),
       \\ H_\alpha(Y_m)&=\min(P,rT(L/2)/2)+o(P).
 \end{aligned}}                                                         \tag{2}
~~~

The prices differ by a factor of two. This can give a difference of order $P$ between log support and Shannon entropy, even if both are bounded away from saturation.

## Solving the weighted cut

The [divisor graph argument](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#from-the-cut-to-every-dual-sublattice) gives the following reduction if $`B_r(y)<P`$. Take a greatest-rank minimizing lattice. It is invariant under cyclic shift, hence spans an ideal in $\mathbb Q[T]/(T^r-1)$. It is saturated in $\mathbb Z^r$ since otherwise the saturation index would be $p$. Its active Fourier orders form a set $E$ of divisors of $r$ excluding $r$ itself, since the monic generator of the ideal must vanish at $x$ in positive rank. Write

~~~math
             h=\sum_{v\in E}\varphi(v),\qquad D=r-h .
~~~

Then $h$ is the rank. Join $v$ to $v\ell^a$ whenever both divide $r$, $\ell$ is prime and $a\ge1$, with capacity $\varphi(v)\ln\ell$. The [complementary resultant formula (3)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#a-determinant-on-the-divisor-graph) gives $2\ln\det M\ge W(E)$, the capacity crossing the cut.

We show $W(E)+2yD\ge rT(y)$. Set $\tau=T(y)\le2y$. For an ordering of the primes dividing $r$ put

~~~math
             v_\ell=\frac1{\ell-1}
                  \prod_{q\ \mathrm{before}\ \ell}\frac q{q-1}.
~~~

There is a distribution on orderings and nonnegative numbers $`z_\ell`$ with

~~~math
          \tau\mathbb E v_\ell\le\frac{\ln\ell}{\ell-1}+z_\ell,
                       \qquad \sum_\ell z_\ell\le2y-\tau .              \tag{3}
~~~

Indeed consider the convex hull of the vectors $\tau v$ plus the nonnegative orthant. If it missed the compact simplex of right sides, strict separation would give nonnegative weights for which the minimum on the hull exceeds the maximum on the simplex. Order the primes by decreasing weight. On each initial segment $A$ the sum of the entries of $\tau v$ telescopes to $`\tau(R_A-1)\le S_A+2y-\tau`$. Multiply these inequalities by the successive drops in weight, ending at zero. The excess allowed is the maximum weight times $2y-\tau$, exactly what the simplex permits. This contradicts separation.

Use the [routing on the divisor graph](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#routing-on-the-divisor-graph). Send mass $\tau\varphi(v)$ from every $v\in E$ to $r$ by raising each prime exponent directly to its maximum in the random order. The expected load on a jump from $v$ raising the exponent of $\ell$ is at most

~~~math
           \varphi(v)(\ell-1)\tau\mathbb E v_\ell
                \le\varphi(v)\big(\ln\ell+(\ell-1)z_\ell\big).
~~~

Each earlier prime $q$ contributes at most $q/(q-1)$ to the load ratio by summing the totients at all earlier possible exponents. Count only jumps from $E$ to its complement. At a fixed endpoint $w$ outside $E$, all predecessors jumping via $\ell$ have total totient at most $\varphi(w)/(\ell-1)$. Thus the additional allowance is at most $`D\sum_\ell z_\ell`$. Every path leaves $E$, giving

~~~math
                    \tau h\le W(E)+D(2y-\tau).
~~~

This proves the lower bound in (1).

The full kernel has determinant $p$. For each $A$, let $`s=\prod_{\ell\in A}\ell`$. Partition the $r$ positions into $r/s$ classes modulo $r/s$. On each take the relation lattice for a primitive complex $`s`$th root of unity. It lies in the modular kernel since $x^{r/s}$ has order $s$. Its codimension is $\varphi(s)$ and its log determinant is $`\varphi(s)S_A/2`$ by the [squarefree cycle calculation](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#matching-sublattices), also true at $s=1$. The orthogonal direct sum costs $`r(2y+S_A)/(2R_A)`$, proving equality. At a minimizing $A$, comparison with adding an omitted prime $\ell$ gives $`\ln\ell\ge 2y+S_A`$, and removing an included prime $q$ gives $`\ln q\le(1-1/q)(2y+S_A)`$. Hence $A$ is an initial segment.

## Repeated positions and the peak

Set $u=\ln\sqrt2$. For every positive integer $c$,

~~~math
               B_{cr}(u)=B_r(u+\tfrac12\ln c).                         \tag{4}
~~~

Indeed a greatest-rank minimizer contains every difference of coordinate vectors at repeated positions. If a difference were outside its span, adjoining it would cost at most $\ln\sqrt2-u=0$ and raise rank. Inside the span use primitivity in the kernel. These differences generate the kernel of summing each group of $c$ coordinates. Its determinant is $c^{r/2}$ since each group has basis $`e_i-e_c`$ for $`i<c`$ with Gram determinant $c$. The quotient is the lattice of group sums scaled by $1/\sqrt c$ in orthonormal coordinates. Thus the preimage of a rank-$`h`$ lattice $`M\subseteq\Lambda_r`$ has codimension $r-h$ and determinant $c^{(r-h)/2}\det M$. This proves (4).

Assume now $N\le r\le3N$. When $c\to\infty$, $`B_{cr}(u)/(cr)\le P/(cr)\to0`$. The [binary entropy estimate (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) gives

~~~math
             H_\alpha(Y_{cr})=B_r(u+\tfrac12\ln c)+o(P)               \tag{5}
~~~

uniformly between the two extreme entropies. We can change a price $y\to\infty$ by $o(y)$ at cost $o(P)$ since the minimizing codimension at the smaller price is at most $P$ divided by that price. Take $c=\lfloor m/r\rfloor$. Convolution cannot increase a peak or decrease Shannon entropy, so (5) at $c$ and $c+1$ proves the second line of (2).

## Recovering the support

For the upper bound take a minimizer at price $L$ on $r$ positions. Its codimension $k$ satisfies $k\le P/L$. Each position has digit in $[0,c+1]$. The [projected cube argument (11)](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#a-lower-bound-from-primorial-periods) gives

~~~math
       S_m\le \ln\det M+k\ln(c+2)+\tfrac12\ln\binom rk
                      \le B_r(L)+o(P).
~~~

Indeed projection off the minimizing span gives a lattice of covolume $`1/\det M_0`$ for the saturation $`M_0`$ in $\mathbb Z^r$. One projection accounts for at most $`[M_0:M]`$ residues. A fundamental region fits in the projected unit cube by rounding, and its translates lie in the projected cube of side $c+2$. The projected unit volume is at most $\binom rk^{1/2}$ by the zonotope formula and Cauchy–Binet.

For the reverse bound let $b=\lfloor c^2/(2\ln\ln c)\rfloor$ for large $c$. In $b$ full periods each site has an independent binomial digit with parameters $b,1/2$. By the exponential moment bound $\cosh(t/2)^b\le e^{bt^2/8}$, each lies within $c/2$ of its mean except with probability at most $2e^{-c^2/(2b)}\le2/\ln c$. The simultaneous event has probability at least $\exp(-O(r/\ln c))$. After a fixed translation, its readings all belong to the support of $`Y_{cr}`$. Thus

~~~math
       S_m\ge H_\infty(Y_{br})-O(r/\ln c)
                      =B_r(L)+o(P)
~~~

by (5) since $u+\tfrac12\ln b=L+o(L)$. This proves (2).

## Sharp minima at each bit length

Let $q=m/N\to\infty$, with $N\to\infty$. Take minima over all $N$-bit primes and multipliers of orders $N\le r\le3N$. Write $\sigma=e^{-\gamma}$ with $\gamma$ Euler's constant. Uniformly for $1\le\alpha\le\infty$,

~~~math
 \boxed{\begin{aligned}
    \min\frac{S_m}{P}
        &=\min\left(1,\frac{\sigma}{\ln2}
                     \left(\frac12+\frac{\ln q}{\ln\ln N}\right)\right)+o(1),
    \\ \min\frac{H_\alpha(Y_m)}{P}
        &=\min\left(1,\frac{\sigma}{\ln2}
                     \left(\frac12+\frac{\ln q}{2\ln\ln N}\right)\right)+o(1).
 \end{aligned}}                                                         \tag{6}
~~~

One choice of prime and multiplier at each $N$ realizes all these asymptotics. For example, when $q\sim(\ln N)^{1/4}$, the two normalized values approach $3\sigma/(4\ln2)$ and $5\sigma/(8\ln2)$.

For the lower bounds use the [uniform estimates (6) and (10)](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#the-small-primes-can-absorb-the-entire-deficit) for each admissible $A$,

~~~math
         S_A\ge \sigma R_A-O(1),\qquad
         R_A\le r/\varphi(r)\le e^\gamma\ln\ln N+O(1).
~~~

The small-prime correction in the cited (6) is bounded by an absolute constant. For $y=L$ or $L/2$ we obtain

~~~math
     \frac{2y+S_A}{2R_A}\ge
               \frac{\sigma}{2}+\frac{y-O(1)}{e^\gamma\ln\ln N+O(1)}.
~~~

Use (2), $L=\ln q+O(1)$ and $r\ge N$. If $\ln q/\ln\ln N$ is unbounded, the estimate is understood after clipping at one. Indeed above a sufficiently large fixed ratio both lower bounds already reach one up to $o(1)$.

For the matching upper bounds let $A$ consist of all primes through $(\ln N)/2$. Their product $s$ is $N^{1/2+o(1)}$ by the prime number theorem. Take $r=s\lceil N/s\rceil\sim N$. As in the [primorial construction](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#a-lower-bound-from-primorial-periods), Siegel–Walfisz in the dyadic interval supplies an $N$-bit prime $p\equiv1\bmod r$ for every sufficiently large $N$, since $r=O(N)$. Choose any $x$ of order $r$. The [Mertens estimates (5)](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#the-small-primes-can-absorb-the-entire-deficit) give $`S_A=\ln\ln N+O(1)`$ and $`R_A=e^\gamma\ln\ln N+O(1)`$. This $A$ is admissible in (1), using the $r/s$ groups of $s$ equally spaced sites. Substitution into (2) proves (6).
