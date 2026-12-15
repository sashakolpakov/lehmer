# How many collision factors can occur at a slow prime multiplier?

For an odd prime $p$, set $n=\lceil\log_2 p\rceil$. For $x\in\mathbb F_p^\times$, let $Y_n(x)$ be the number of subset sums of $1,x,\ldots,x^{n-1}$ and put $g=n^{-1}\log Y_n(x)$. Logarithms without a subscript are natural. Assume
~~~math
       \mathop{\mathrm{ord}}_p(x)\ge n .
~~~
The width counts every binary polynomial of degree at most $\log_2 p$. In particular the result applies at the published order threshold $(\log_2 p)\log_2\log_2\log_2 p$. All statements below apply at every sufficiently large prime, with absolute constants unless a dependence is indicated. [Breuillard and Varjú, definition of a bad prime and Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

This gives a positive exponent directly in the prime field. Fix $0<\eta<1$ and a sufficiently small fixed $\kappa>0$ depending on $\eta$. At every sufficiently large prime $p$, in **every** set $T\subseteq\mathbb F_p^\times$ of size at least $p^\kappa$, all but a fraction at most $p^{-\eta\kappa/2}$ of the multipliers $x\in T$ satisfy
~~~math
                Y_n(x)\ \ge p^{\,2(1-\eta)\sqrt{\kappa\log(1/\kappa)/\log2}} .
~~~
This includes any segment of at least $p^\kappa$ distinct consecutive powers of a group element, with arbitrary starting exponent. There is no order hypothesis on members of $T$.

For each fixed $A>2$ and sufficiently small $g>0$, there is a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$. Put $d=\deg P$, $H=\log M(P)$ and $v=\log(1/g)$. The same $P$ satisfies
~~~math
 \begin{aligned}
   H&\le g+O(e^{-c/g}),
   \\ H+\frac dn\big(v-\log v-C_A\big)&\le g+C_A g^A,
   \\ dH&\le\left(\frac14+O_A\!\left(\frac{\log v}{v}\right)\right)
                         \frac{ng^2}{v}.
 \end{aligned} \tag{1}
~~~
Moreover $P$ divides every modular signed collision at this width with at most $\exp(c/g)$ nonzero coefficients, for some absolute $c>0$. Larger collisions can combine different values at a complex root of $P$. For the logarithmic sliding-arc variance $\mathcal B(P)$ this gives
~~~math
               \mathcal B(P)\ \ge \left(\frac4{\pi^2\log 2}-o(1)\right)\log^2(1/g)
          \quad\text{as }g\to0 .                                      \tag{2}
~~~
In particular, for $Y_n(x)\le p^\delta$ one can use $g\le\delta\log 2$ in the measure and variance bounds. [Integral formula for $\mathcal B(P)$](what-the-variance-of-sliding-arc-counts-forces-in-a-prime-cycle.md#including-the-radial-coordinates-exactly)

For all sufficiently small $s>0$ the eligible multipliers with $g\le s$ at a prime of this width are covered by reductions of a list of at most
~~~math
                      \exp\!\left[\left(\frac18+o(1)\right)
                            \frac{ns^2}{\log(1/s)}\right]                \tag{3}
~~~
polynomials, uniformly in $n$ as $s\to0$. The list depends only on $n,s$, and the same bound counts the multipliers at any one prime. It counts possible choices of the factor witnessing (1). It gives no upper bound on the number of other polynomials having a specified reduction root. Enumeration at a fixed $n$ is finite, and the bound grows with $n$ for fixed $s$.

There is also a two-sided test for membership. Keep just the listed polynomials satisfying $Y_n(\alpha)\le\exp(n(s+E_s))$ at a complex root, where $E_s=C_0e^{-c_0/s}$ for suitable absolute constants. This additional comparison uses a finite count of residues of binary polynomials modulo $P$ and gives the same answer at every conjugate. For every prime of the indicated width, the eligible roots of the resulting list contain all eligible multipliers of rate at most $s$ and lie among the multipliers of rate at most $s+E_s$. The first inclusion follows from (4) below. The second follows because every equality modulo $P$ reduces to an equality at each reduction root.

## The exponent for almost every multiplier in a prescribed set

Set $s=2(1-\eta)\sqrt{(\log2)\kappa\log(1/\kappa)}$. Failure of the displayed lower bound on $Y_n(x)$ implies $g\le s$, since $\log p/n\le\log2$. As $\kappa\downarrow0$ with $\eta$ fixed one has $\log(1/s)\sim\frac12\log(1/\kappa)$. Also $n=(\log p)/\log2+O(1)$. Thus (3) bounds the number of failures with order at least $n$ by a power of $p$ whose exponent, divided by $\kappa$, is at most $(1-\eta)^2+o_{\kappa\to0}(1)+o_{p\to\infty}(1)$, taking $p$ large at fixed $\kappa$. There are at most $\sum_{j<n}j<n^2$ elements of order less than $n$, since $X^j-1$ has at most $j$ roots. As $(1-\eta)^2<1-\eta/2$, first choose $\kappa$ small and then $p$ large so that the sum of these two counts is at most $p^{(1-\eta/2)\kappa}$. Intersect with $T$ and divide by $|T|\ge p^\kappa$.

## Transfer at the full binary width

Let $b$ be the maximum size of a subset of the $n$ positions with all its binary sums distinct. Write $L=\log p$ and $S=ng$. Since $b\log 2\le S$, the measured-rank lifting theorem applies for small $g$. Its order condition is $`\mathop{\mathrm{ord}}_p(x)>Kb`$ for an absolute $K$. In the range above it holds for small $g$ because $Kb\le Kng/\log 2<n$. The theorem provides one marked nontorsion unit polynomial $P$ with $d=O(gn)$ and $H=O(g)$. Its proof uses the cutoff
~~~math
             w=(L-S)/b-\log\log(2n/b)-C
~~~
for an absolute $C$ at $n=\lceil(\log p)/\log 2\rceil$. Each modular binary fiber has at most $\exp(n\eta)$ different values at a complex root $\alpha$ of this $P$, with $\eta=O((1+w)e^{-2w})$. Every modular signed collision of weight at most $e^{2w}$ vanishes at $\alpha$. Native equalities reduce modulo $p$, so
~~~math
             g\le n^{-1}\log Y_n(\alpha)\le g+\eta .                    \tag{4}
~~~
In fact $U=n/b\ge(\log 2)/g$ and $w=U(L/n-g)-\log\log(2U)-C$. For sufficiently large $p$ one has $L/n\ge(\log 2)/2$. Hence $w\gg U\gg1/g$ for sufficiently small $g$, proving both the asserted weight threshold and $\eta=O(e^{-c/g})$. [Measured-rank lifting and the fiber estimate](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) · [Order condition in terms of $b$](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

At every width the fair binary collision bound gives $n^{-1}\log Y_n(\alpha)\ge H(1-C_0e^{-c_0/H})$ when $H$ is small. Indeed the inverse collision probability bounds $Y_n(\alpha)$ from below. Use (4) and $H=O(g)$ to obtain the first estimate of (1). The dyadic resultant estimate gives $\log(d/|\mathrm{disc}(P)|^{1/d})\ge (4/(\pi^2\log2)-o(1))\log^2(1/H)$ for $H\to0$. The variance integral equals this left side plus the nonnegative sum $d^{-1}\sum_{i<j}|\log|\alpha_i|-\log|\alpha_j||$ over distinct conjugates, proving (2). [All-width fair collision estimate, (3) with retention one](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites) · [Weighted dyadic resultant estimate, (1)](a-weighted-dyadic-discriminant-bound-from-the-path-laplacian.md)

## The simultaneous cost of the degree and measure

For every positive integer $u$ with $ud\le n$ and $uH\le t_0$, where $t_0$ is an absolute positive constant, the power-row estimate gives
~~~math
 n^{-1}\log Y_n(\alpha)
 \ \ge\ H-C_1H e^{-c_1/(uH)}
                +\frac dn\left(\log((u+1)/2)-t_0\right).              \tag{5}
~~~
Choose $u=\lfloor1/(K_A g v)\rfloor$ with $K_A$ a sufficiently large fixed constant. This is positive for $g$ sufficiently small. The rough lifting bounds $d\le C_2gn$ and $H\le C_2g$ give $ud/n\le C_2/(K_Av)$ and $uH\le C_2/(K_Av)$. Hence (5) applies, and increasing $K_A$ makes its first error $O_A(g^A)$. Also $\log((u+1)/2)\ge v-\log v-\log(2K_A)$. Insert (4) to obtain the second estimate of (1). Write $B=v-\log v-C_A>0$. Then $4H(d/n)B\le (H+(d/n)B)^2\le(g+C_Ag^A)^2$. Dividing by $4B$ proves the third estimate. [Counting ordinary endpoints on power rows, (4)](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#paying-for-the-pressure-error)

## Counting the candidate polynomials

Fix $A=3$. Put $V=\log(1/s)$, $B_s=V-\log V-C_3$, $s'=s+C_3s^3$ and $h_d=s'-(d/n)B_s$. For $g\le s$ sufficiently small, the second line of (1) gives $H\le h_d$, since $v-\log v$ increases for $v>1$. Take all monic irreducible nontorsion unit polynomials having $H\le h_d$ at their degree. The list is finite because $B_s>0$ forces $d<ns'/B_s$. At every contributing degree,
~~~math
                  d h_d\le\frac{n(s')^2}{4B_s}
                      =\left(\frac14+o(1)\right)\frac{ns^2}{V}.          \tag{6}
~~~
This is the maximum of the quadratic $d s'-d^2B_s/n$ over real $d$.

Every contributing degree tends to infinity uniformly as $s\to0$. At bounded degree and $M\le2$, finitely many minimal polynomials are possible by the coefficient bounds, and the nontorsion ones have $H>0$. For all sufficiently large contributing degrees, $1<e^{h_d}$ lies below the plastic number. Theorem (ii) of Dubickas and Konyagin bounds the number of normalized polynomials of measure at most $e^{h_d}$ by $\exp[(1/2+O(\log\log d/\log d))d h_d]$ when $h_d$ is at least $(9/4-\epsilon)(\log\log d/\log d)^3$, with any fixed sufficiently small $\epsilon>0$. Their cited Louboutin lower bound excludes nontorsion polynomials below this threshold for large $d$. The error in the exponent coefficient is therefore $o(1)$ uniformly over all contributing degrees. [Dubickas and Konyagin, introduction and Theorem (ii)](https://doi.org/10.4064/aa-86-4-325-342)

If there are contributing degrees, write $D$ for their maximum. Summing over degrees and counting at most $D$ reduction roots per polynomial at a fixed prime cost at most $D^2$. This factor has negligible log on the scale of (6). Indeed the same Louboutin lower bound at $D$ gives $\log D=o(Dh_D)$, and $Dh_D$ is bounded by (6). Multiplying the coefficient $1/2$ by the $1/4$ in (6) proves (3). For an empty list the upper bound holds directly. The number of primes carrying even one such root can still be large. A uniform positive lower bound for $g$ on high-order inputs remains open.
