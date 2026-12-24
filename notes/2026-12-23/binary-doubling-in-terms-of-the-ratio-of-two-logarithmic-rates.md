# Binary doubling in terms of the ratio of two logarithmic rates

## An estimate at the original prime

Let $n\ge3$ be an integer, let $p>2^{n-1}$ be prime and let $x$ have multiplicative order at least $n$ modulo $p$. Put

~~~math
  A_m(z)=\sum_{i=0}^{m-1}\{0,z^i\},\quad S_m(z)=\ln|A_m(z)|,
   \quad A=A_n(x),\quad s=S_n(x)/n,\quad L=\ln(1/s).
~~~

For integers $v\ge2$ let $r(v)$ be the minimum of $`S_v(z)/v`$ over all $v$-bit primes and multipliers of order at least $v$. Define

~~~math
   N=n\,2^{\lceil6\log_2\ln n\rceil},\qquad
   U=1+\frac{\ln(1/r(N))}{L},\qquad
   T=2S_n(x)-S_{2n}(x).
~~~

**Theorem.** For all these inputs with $s$ below a sufficiently small absolute constant, uniformly in integers $h\ge1$, $k\ge2$,

~~~math
       \boxed{\displaystyle
           \ln\frac{|khA|}{|hA|}
                  \ll \frac{T\ln k}{L}
                             \min\{1,s^{1/3}U^2\}.}                  \tag{1}
~~~

The implied constant is absolute. The sets $hA$ are sums of $h$ copies with repetitions. In particular if $`B=\ln(|A+A|/|A|)`$, then at **every** integer stride $t\ge2$,

~~~math
     \boxed{\displaystyle
       S_n(x)-\frac1t S_n(x^t)
                 \ge \frac T3
                 \gg B L\max\{1,s^{-1/3}/U^2\}.}                    \tag{2}
~~~

The first inequality follows from $`S_n(x^t)\le S_{tn}(x)`$ by grouping consecutive blocks of length $n$ into disjoint pairs. The estimates compare a single ordinary sumset with its multiples, without testing whether it attains any minimum.

There are three consequences for small $s$.

* If $s\le r(N)^\theta$ for **any fixed** $\theta>0$, then $U\le1+1/\theta$. Thus the factor $s^{1/3}$ in (1) is available with a constant depending only on $\theta$. The [two-sample argument](two-prime-samples-and-one-later-binary-minimum.md#a-test-on-finite-cyclic-groups) needed an exponent of $3/5$ with a small prefactor to get this same factor.
* Without computing $r(N)$ one can use $U\ll1+\ln\ln n/L$. In particular throughout $s\le(\ln n)^{-\epsilon}$, for every fixed $\epsilon>0$, the right side of (1) is $`O_\epsilon(Ts^{1/3}\ln k/L)`$.
* More generally for any fixed $`0<\delta<1/3`$, the factor $s^\delta$ in place of the minimum in (1) is valid throughout the range below.

~~~math
           s\le\left(\frac{\ln\ln\ln n}{\ln\ln n}\right)^{6/(1-3\delta)}.
~~~

Indeed here $L\gg\ln\ln\ln n$ and $s^{1/3-\delta}U^2\ll1$.

The second assertion uses $r(N)\gg(\ln\ln N/\ln N)^3$ from the [lower estimate for the binary rate](two-prime-samples-and-one-later-binary-minimum.md#a-test-on-finite-cyclic-groups). A later minimum far below the original rate is allowed in (1).

## The recurrence and the two degree estimates

Use the [recurrence at a fraction of the available length](a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length). Its construction up to the initial degree estimate uses no relative size condition on $L$ and $\ln\ln n$. In detail take a marked nontorsion minimal polynomial $P$ and the parameter $`0<X\le ns`$ in (3) there, with $X\ll T$ and $X\gg Ls^{-1/3}$. At a width $m$ between $\lceil cX/s\rceil$ and $2\lceil cX/s\rceil$ for a small fixed $c$, minimize the log lattice determinant plus $\sqrt s$ times the codimension among sublattices of the fitting multiples of $P$. One can choose $m$ so the minimizer consists of all fitting shifts of a monic integral multiple $G$ of $P$, with unit constant term and degree $D$. Write $g=m-D$. With $`H_G=\ln M(G)`$ and $`E_G(g)`$ the log volume of its $g$ shifts less $`gH_G`$,

~~~math
      g\asymp X/s,\qquad H_G\ll s,\qquad E_G(g)\ll X,\qquad D\ll X/L .
~~~

The last estimate uses $m/D\gg s^{-1/2}$ from the price term, then the disjoint power bases in the cited construction. In particular $`D<n`$. Factor $G=FC$, where $C$ contains all cyclotomic factors. Put $f=\deg F$, $a=\deg C$ and let $b$ count distinct positive absolute logarithmic heights among the roots of $G$.

Write $`h_n`$ for the minimum positive log Mahler measure of a unit of degree at most $n$. Every distinct irreducible factor of $F$ costs at least $`h_n`$ in $`H_G`$. The [prime realization comparison](two-prime-samples-and-one-later-binary-minimum.md#the-measure-condition-and-the-marked-factor) gives $`r(N)\le h_n+O(n\ln N/N)\le 2h_n`$ for large $n$. Consequently

~~~math
           1\le b\le H_G/h_n\ll s/r(N),\qquad
                     1+\frac{\ln b}{L}\ll U .                        \tag{3}
~~~

At ambient width $m$ the [sum over positive heights](the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#the-bound-for-any-collection-of-heights) gives $f\ll Xs^{1/3}U/L$. Since $P\mid F$, the comparison with the fitting shifts of $F$ gives

~~~math
               E_G(g)+(\sqrt s-H_G)a\le E_F(g+a).
~~~

In particular $`E_G(g)\le E_F(g+a)`$. Now the [estimate including all cyclotomic orders](monotone-density-increments-at-all-cyclotomic-orders.md#the-degree-of-a-minimizing-multiple) gives

~~~math
               D=f+a\ll (X/L)\min\{1,s^{1/3}U^2\}.                  \tag{4}
~~~

The [integer covering and volume comparison](a-logarithmic-factor-between-power-loss-and-doubling.md#returning-to-ordinary-sums) uses the bounds from the same minimization and $m/n\le 2c+o(1)$. For the binary reading $\mathcal A$ on the first $n$ power columns modulo $G$ it gives

~~~math
              \frac{|(k+1)h\mathcal A|}{|h\mathcal A|}
                             \le (103(k+1))^D .
~~~

Evaluation at $x$ maps $\mathcal A$ onto $A$ by an additive homomorphism. Adding a largest fiber over $hA$ to one lift per element of $khA$ gives distinct elements of $(k+1)h\mathcal A$. Thus $`|khA|/|hA|`$ is at most the displayed ratio, proving (1) by (4).

## What failure at a single input would require

Fix $`0<\delta<1/3`$. If for some $h,k$ we have

~~~math
                 \ln\frac{|khA|}{|hA|}>
                             \frac{T s^\delta\ln k}{L},
~~~

then (1) forces an exponentially small rate at the specified length $N$,

~~~math
       \boxed{\displaystyle
             r(N)\le\exp(-c L s^{-(1/3-\delta)/2}) .}                 \tag{5}
~~~

Here $c>0$ is absolute, and $s$ must be sufficiently small in terms of $\delta$. Indeed a violation requires $U\gg s^{-(1/3-\delta)/2}$. The same conclusion holds if (2) without its implicit constant is violated in the form $`S_n(x)-\tfrac1t S_n(x^t)<B L/s^\delta`$ for some $t\ge2$, with another absolute constant.

In particular suppose the uniform exponential lower bound fails. Fix any $\theta>0$, $K>0$. For all but

~~~math
                 O_{\delta,\theta,K}\big(\ln(2J)(1+\log^* J)\big)
                                                                         \tag{6}
~~~

indices $1\le j\le J$, at **every** length $`2^j\le n<2^{j+1}`$ and for every input with $s\le K r(n)^\theta$, neither violation occurs. Here $`\log^*`$ counts iterations of the natural logarithm until the value is at most one.

To prove this, write $`H_j=h_{2^j}`$, $`z_j=\ln(1/H_j)`$, $`w_j=\lceil6\log_2 j\rceil`$ and $`v_j=\lceil7\log_2 j\rceil`$. As in [the comparison over dyadic intervals (12)](two-prime-samples-and-one-later-binary-minimum.md#how-often-the-finite-test-can-fail), failure of uniform growth implies $`z_j\to\infty`$, and for all large $j$ throughout the interval,

~~~math
              r(n)\le 2H_{j-w_j},\qquad r(N)\ge H_{j+v_j}.
~~~

Thus $`L\ge\theta z_{j-w_j}-O_{\theta,K}(1)`$. If either violation occurs for such an input, (5) gives $`z_{j+v_j}\ge\exp(c' z_{j-w_j})`$ for some $c'>0$. The $`z_j`$ are nondecreasing. Two successive disjoint exceptional intervals $`[j-w_j,j+v_j]`$ therefore take the starting value $z$ at least to $\exp(c'\exp(c'z))\ge\exp z$ for large $z$. As $`z_{J+v_J}\ll\ln(2J)`$ by the degree bound, a disjoint collection has at most $`O_{\delta,\theta,K}(1+\log^* J)`$ members. Every exceptional interval meets a member of a maximal disjoint collection. Each member accounts for $O(\ln(2J))$ indices, proving (6).

At the endpoint $\delta=1/3$, with a constant in the estimate, the same argument gives $`O_{\theta,K}(\ln(2J)\ln\ln(4J))`$ exceptions. Indeed outside the intervals with $`z_{j+v_j}>2z_{j-w_j}`$, $U$ is bounded in terms of $\theta,K$. The number of disjoint intervals with this doubling property is $O(\ln\ln(4J))$.

The estimates bound the cost of adding copies relative to the loss from joining consecutive blocks. They allow both quantities to be small. They leave open whether $s$ itself has a uniform positive lower bound.
