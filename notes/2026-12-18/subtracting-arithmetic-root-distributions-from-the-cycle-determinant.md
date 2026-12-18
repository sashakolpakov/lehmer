# Subtracting arithmetic root distributions from the cycle determinant

Use the [integer direction histogram and determinant (3b)](one-chord-product-on-a-cycle-from-integer-counts-of-root-directions.md#summing-all-subsets-in-a-single-determinant) for the minimal polynomial $Q$ of a nontorsion unit, with $d=\deg Q$, $0<H=\ln M(Q)\le1$, $p=2d$. Write $N$ for its integer histogram, $Z$ for the determinant and
~~~math
 V_{ab}=-\ln D_{ab},\qquad
 B(u,v)=u^{\mathsf T}Vv,\qquad E(u)=B(u,u).
~~~
These are unnormalized sums on $C_p$, so $V_{aa}=\ln p$. We give an upper bound for the **whole** determinant with a subtraction for auxiliary integer polynomials. The auxiliary degrees need not divide $p$. The sign of the subtraction matters even when their directions have large energy.

## The bound

For a monic integer polynomial $R$ coprime to $Q$ let $\mu_R$ be the sum of the Poisson probability measures of its roots folded into the closed disk by $z\mapsto1/\bar z$ outside it. A point on the circle gives unit mass there. Use any finite nonnegative combination
~~~math
 \sigma=\sum_R c_R\mu_R,\qquad
 L=\max_{a\in C_p}\sigma([a/p,(a+1)/p)),\qquad
 H_0=\sum_R c_R\ln M(R).
~~~
Angles are in turns. Project $\sigma$ to a vector $M$ on $C_p$ by splitting each point linearly between the two endpoints of its grid cell, without rounding. In particular $0\le M_a\le2L$. There is an absolute constant $C$ such that
~~~math
 \boxed{\displaystyle
   \ln Z+E(M)+2\sum_R c_R\ln|\mathrm{Res}(Q,R)|
       \le E(N-M)+C(1+L)d+2dH_0 .}                                    \tag{1}
~~~
Every resultant log here is nonnegative. For an arbitrary mixture of full primitive root-of-unity orbits, $H_0=0$. In particular the bound works for mixtures of many different denominators, including ones which do not occur on the grid.

For small $H$ the [lower bound (3a)](one-chord-product-on-a-cycle-from-integer-counts-of-root-directions.md#just-one-cycle-of-size-twice-the-degree) therefore forces
~~~math
                     E(N-M)-E(M)\gg d H^{-1/3}                         \tag{2}
~~~
for every such choice with $L+H_0=o(H^{-1/3})$. Thus for a positive gap it would suffice to approximate each small-measure input by one distribution with $L+H_0=O(1)$ and $E(N-M)\le E(M)+O(d)$. No bound on the size of $E(M)$ itself is needed. We do not prove that these approximations always exist.

## The cycle form and a resultant

The constant vector is killed by $V$ since each row product of the chord lengths is one. At frequency $1\le l<p$ its eigenvalue is
~~~math
    \lambda_l=\frac12\int_0^1
           \frac{t^{x-1}+t^{-x}-2}{1-t}\,dt,
            \qquad x=l/p .
~~~
Indeed start with the kernel $-\ln|1-r e^{2\pi i a/p}|$ for $0<r<1$ and subtract its row sum $-\ln(1-r^p)$ at the diagonal. This converges entrywise to the desired kernel. Expanding in cosines leaves the two frequency classes $l,-l$ with multiplicity and subtracts the multiples of $p$. Integrating geometric series gives the displayed integral with upper limit $r^p$ before taking the limit. Consequently
~~~math
            0\le\lambda_l\ll p/\min(l,p-l).                            \tag{3}
~~~
For the upper bound, integrate on $[0,1/2]$ directly and use bounded first derivatives of the two powers on $[1/2,1]$.

For each half subset with indicator $U$, its term in $Z$ has logarithm $2B(N,U)-E(U)\le E(N)$ by (3). Since there are at most $4^d$ terms,
~~~math
         \ln Z\le d\ln4+E(N)
            = d\ln4+E(N-M)-E(M)+2B(N,M).                              \tag{4}
~~~
To bound the last term first place the actual angles of the roots of $Q$ on the circle. Write $\alpha=e^{v_\alpha}e^{2\pi i x_\alpha}$ for these roots. Define
~~~math
 g_\alpha(t)=-\ln|1-e^{-|v_\alpha|}e^{2\pi i(t-x_\alpha)}| .
~~~
For each $R$ we have
~~~math
  \sum_\alpha\int g_\alpha\,d\mu_R
       \le (\deg R)H+d\ln M(R)-\ln|\mathrm{Res}(Q,R)|.                 \tag{5}
~~~
In fact if $z,w$ are the folded roots corresponding to $\alpha,\beta$, the Poisson integral at $w$ is $-\ln|1-\bar z w|$. The boundary formula follows by continuity away from coincidence, which on the unit circle is excluded by coprimality. Also
~~~math
  |\alpha-\beta|\le\max(1,|\alpha|)\max(1,|\beta|)\,|1-\bar z w|.
~~~
This is equality when the roots lie on opposite sides. For the same side use $|1-\bar z w|^2-|z-w|^2=(1-|z|^2)(1-|w|^2)$. Multiplication over the pairs proves (5).

## Keeping the upper bound through discretization

Let $v$ be the fractional grid vector of the directions of $Q$ after the initial rounding to the $1/p^2$ grid and linear splitting, before the final prefix rounding. For each root $\alpha$, denote its contribution to $v$ by $v^{(\alpha)}$. We claim
~~~math
         B(v^{(\alpha)},M)
              \le \int g_\alpha\,d\sigma+C L(1+p|v_\alpha|).           \tag{6}
~~~
For clarity, push a single $t$ linearly to its grid endpoints and let $J(t)$ be its pairing with $v^{(\alpha)}$. Put $s=|v_\alpha|$ and $y=\mathop{\mathrm{dist}}(t,x_\alpha)$ on the circle. For $y\le 4/p$, use $J(t)\le\ln p$ and $|1-e^{-s}e^{2\pi i(t-x_\alpha)}|\le s+2\pi y$. Thus $J(t)-g_\alpha(t)\le\ln(C+ps)$ there, and these cells have total mass $O(L)$.

For $y>4/p$, all changes in the angular difference are at most $2/p+1/(2p^2)$, with average change at most $1/(2p^2)$ by linear splitting. The first and second derivatives of $-\ln|1-e^{2\pi i u}|$ are $O(1/y)$ and $O(1/y^2)$ in this range of changes. Hence
~~~math
         J(t)-g_\alpha(t)\le
                \frac{C}{p^2 y^2}+\tfrac12\ln(1+C s^2/y^2),
~~~
using $|1-e^{-s}e^{2\pi i u}|^2\le s^2+|1-e^{2\pi i u}|^2$. Each strip $j/p\le y<(j+1)/p$ has mass $O(L)$. Sum the bound using $\sum_{j\ge1}\ln(1+A^2/j^2)\ll A$ for $A\ge0$, by comparison with the integral over the positive half line. This proves (6).

The rounding error $e=N-v$ has a periodic primitive with all coordinates bounded by one. By (3) and Parseval, $\lVert Ve\rVert_2\ll\sqrt p$ since the multiplier of the first difference cancels $p/\min(l,p-l)$. Thus $|B(e,M)|\ll Lp$ by Cauchy–Schwarz. Summing (6) uses $\sum_\alpha |v_\alpha|=2H$ and $p=2d$. Also $\sum_R c_R\deg R\le pL$. We obtain from (5)
~~~math
        B(N,M)\le C Ld+d H_0-\sum_R c_R\ln|\mathrm{Res}(Q,R)|.
~~~
This proves (1) by (4).

## A family with a large subtraction

The term $E(M)$ in (1) can have order $d\ln d$ even for $L=O(1)$ and $H_0=0$. Here is an explicit construction at an unbounded sequence of degrees. For a large integer $Y$ select the more numerous of the two sign classes of the Möbius function on the squarefree integers up to $Y$. Call this set $\mathcal A$ and take each $R=\Phi_q$, $q\in\mathcal A$, with weight one. Put $d=\sum_{q\in\mathcal A}\varphi(q)$ and $p=2d$.

We have $d\asymp Y^2$. Indeed at least $(2-\pi^2/6)Y$ integers through $Y$ are squarefree by discarding multiples of each square $m^2$, $m\ge2$. Also $\sum_{q\le Y}q/\varphi(q)\ll Y$ by expanding $q/\varphi(q)=\prod_{l\mid q,\ l\ \mathrm{prime}}(1+1/(l-1))$ and using $\prod_{l\ \mathrm{prime}}(1+1/(l(l-1)))<\infty$. Hence a fixed positive proportion of $\mathcal A$ has both $q\gg Y$ and $\varphi(q)\gg q$. Distinct reduced fractions among the selected orbits have separation at least $Y^{-2}$, so $L=O(1)$.

No two distinct selected orders have ratio a prime power, since the orders are squarefree with the same Möbius sign. Thus distinct selected cyclotomic polynomials have absolute resultant one. To see this directly, a prime dividing a resultant would give a common root after reduction. In characteristic $l$ the roots of $\Phi_q$ have exact order $q$ with all $l$-powers removed, by separability of the factor of the order coprime to $l$ and the cyclotomic product identity. Consequently the two orders could differ only by a power of $l$.

For distinct points, replacing their original logarithmic kernel by the pairing of their linearly split grid vectors costs $O(d)$ in total. Indeed each point has $O(1)$ neighbors within $4/p$, where separation $\gg1/p$ makes the error $O(1)$. Farther away the absolute interpolation error is $O(1/(p^2y^2))$ as in (6). Each point's self-pairing is $\ln p+O(1)$. Distinct-orbit contributions before splitting vanish by the resultants. Within one orbit the sum over ordered distinct pairs is the negative log of the absolute discriminant, at least $-\varphi(q)\ln\varphi(q)$ by Hadamard. We conclude
~~~math
               E(M)\ge d\ln(p/Y)-O(d)\gg d\ln d .
~~~
In particular, (1) forces $E(N-M)\ge E(M)-O(d)$ for these distributions even without the small-height assumption, as long as $H\le1$. This excludes approximating such high-energy distributions by the directions of irreducible nontorsion units in this energy norm.
