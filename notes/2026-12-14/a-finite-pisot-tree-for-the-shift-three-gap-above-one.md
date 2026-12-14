# A finite Pisot tree for the shift-three gap above one

Let $P$ be the monic minimal polynomial of any Pisot number $\theta$, and write $`P^*(X)=X^{\deg P}P(1/X)`$. Every noncyclotomic factor of $`X^3P+P^*`$ or $`X^3P-P^*`$ has a positive real root greater than $11/10$. In particular, the interval $(1,1.1)$ omitted from Boyd's published shift-three search contains no outputs. Boyd searched $[1.1,1.3]$ and certified that the 22 associated Pisot polynomials there have degree at most 16. [Boyd, 1978, p. 1255](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

The regular-seed proof treats the infinite families. For the remaining seeds below $189/100$, an exact search visits 5,089 nodes and retains 630 distinct polynomials. The largest degree reached is 42. The search contains no depth cutoff. All 1,260 signed shift-three polynomials in that finite set have zero roots in $(1,11/10]$. [Regular families and large unit seeds](a-uniform-shift-three-bound-for-every-regular-pisot-seed.md) · [PARI/GP verifier](verify_irregular_pisot_shift_three.gp)

## Why a finite search below 1.89 suffices

Write $t=11/10$ and $b=189/100$. Every Pisot number exceeds $t$. For a unit seed $\theta\ge b$, the estimate in the regular-seed proof uses only the Pisot property and the norm. It gives $`|P^*(t)/P(t)|<t^3`$. Thus both monic hosts are negative at $t$ and positive at infinity. For a nonunit, discarding all interior-conjugate factors instead gives

~~~math
 \left|\frac{P^*(t)}{P(t)}\right|\le\frac{\theta t-1}{\theta-t}\lt t^3
 \quad\text{when}\quad
 \theta>\frac{t^4-1}{t^3-t}.
~~~

The threshold on the right is less than $21/10$. Norm of absolute value at least three gives $\theta\ge3$. For norm of absolute value two, use the integral series $`f=\mathop{\mathrm{sgn}}(P(0))P/P^*=\sum u_jX^j`$. The first Dufresnoy–Pisot bound gives $u_0=2$ and $u_1\ge3$. Equality gives $f=(2-X)/(1-2X)$ and $P=X-2$. Otherwise the lower extremal polynomial $D_2=-X^2+(u_1/3)X+2$ gives $\theta\ge(2+\sqrt{22})/3>21/10$. Reciprocal Pisot quadratics have norm one. For $P=X-2$, the negative-sign host is $(X-1)^3(X+1)$ and the positive-sign host is negative at $t$. [Dufresnoy–Pisot bounds in Boyd, 1978, §§2–3](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

Each monic host has at most one exterior root counting multiplicity. Indeed $`X^3P+s vP^*`$ has exactly one exterior root for $s=\pm1$ and $0<v<1$, by Rouché's theorem. Let $v$ increase to one. For $r>1$, the factor of $`|P^*(-r)/P(-r)|`$ contributed by $\theta$ is $(1+r\theta)/(r+\theta)<r$, and every interior-conjugate factor is less than one. Thus any exterior root is positive, since nonreal exterior roots would occur in pairs. Kronecker's theorem applies to all irreducible factors lacking the exterior root.

## The search tree

For $\theta\le b$ the absolute norm is one. A reciprocal Pisot polynomial in this interval would have degree two and roots $\theta,\theta^{-1}$, with $2<\theta+\theta^{-1}<3$, impossible. Thus the normalized rational function $`f=\mathop{\mathrm{sgn}}(P(0))P/P^*`$ determines $P$ and has $u_0=1$. At a node with prefix $u_0,\ldots,u_{n-1}$, the two extremal polynomials $D_n^-,D_n^+$ have leading coefficients $-1,+1$. Their normalized quotients $`D_n^\pm/(\pm(D_n^\pm)^*)`$ match the prefix. Their next coefficients $w_n^-,w_n^+$ bound $u_n$. Equality ends the branch. In the integral case the monic normalization of that extremal polynomial is the seed. The real bounds $\tau_n^-\le\theta\le\tau_n^+$ are the extremal roots, with lower bound one allowed. In particular $D_n^-(b)>0$ rules out this entire node. [Boyd, 1978, equations (1)–(5) and §3](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

The initialization covers $1\le u_1\le3$ and $u_2\ge u_1^2/2$. The endpoint $u_1=0$ would give the constant function one. At every step $u_j\le(u_{j-1}+1)b$ follows from Boyd's Parseval inequality. For interior choices the verifier solves for the initial polynomials of degrees three and four by matching coefficients. It then uses Boyd's two recurrences, equations (4) and (5), in exact rational arithmetic. Two further rules stop specified regular branches.

1. Let $`Q=F^*`$ for each polynomial $F$ in the following table. If the prefix agrees with the Taylor series of a listed $A/Q$ and $w_n^+-w_n^-<9/4$, every continuation is the limit function itself or a member of the associated regular family. Boyd's Lemmas 1 and 2 prove this by bounding the two choices at the first deviation and proving uniqueness of each continuation. [Boyd, 1978, pp. 1250–1251](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

   | $F$ | $A$ | First stopping levels, in order |
   | --- | --- | --- |
   | $X^2-X-1$ | $1$, $1-X^2$ | $18,3$ |
   | $X^3-2X^2+X-1$ | $1-X+X^2$, $(1-X)(1+X^2)$ | $26,19$ |
   | $X^3-X^2-X-1$ | $1+X$, $1-X^3$ | $24,11$ |

   For an explicit identification, set $A^\dagger=X^{\deg F}A(1/X)$. The two continuations at a first deviation of order $j$ are $(A\pm X^k F)/(Q\pm X^k A^\dagger)$, where $`k=j-\mathop{\mathrm{ord}}_0(FQ-AA^\dagger)`$. In table order, the first nonzero terms of $FQ-AA^\dagger$ are $-1,X^2,-1,X,-1,X^2$, so $k\ge1$ at the six stopping levels and afterward. These functions agree through order $j-1$ and realize the two unit deviations at order $j$. The table gives regular pairs with $|A|\le |Q|$ on the unit circle. Their quotients are normalized reciprocal ratios with at most one interior pole by Rouché and cancellation on the circle. The shared nonconstant prefix and constant term one force an interior pole by the maximum principle. This unique pole is real. If its value $v$ were negative, multiplying the quotient by $(X-v)/(1-vX)$ would give a disk map with derivative $1-v^2-vu_1>1-v^2$ at zero, contrary to Schwarz–Pick. Reversing their denominators gives the corresponding regular hosts, up to monomials. [Regular pairs and the circle estimates](a-uniform-shift-three-bound-for-every-regular-pisot-seed.md#the-regular-families-and-their-cyclotomic-factors)

2. Set $l=1.866750$ and $h=1.866762$. If $D_n^-(l)>0$ and $D_n^+(h)>0$, the extremal-root bounds put every seed of this branch inside $(l,h)$. Boyd identifies exact Pisot endpoints $\theta_1<l<h<\theta_2$ of degrees 23 and 42. Between them the only seeds are the root of $F=X^4-2X^3+X-1$ and the regular seeds of $X^m F\pm G$, for $G=X^3-X^2+1$, $X^3-X+1$ or $(X^3+1)(X-1)$. The verifier checks the two strict inclusions using Sturm counts on Boyd's endpoint polynomials. [Boyd, 1984, p. 594, equations (1.2)–(1.3)](https://doi.org/10.1090/S0025-5718-1984-0758207-9)

## Exact checks

The first rule stops six nodes and the second stops 22. The retained set includes regular seeds reached before either rule applies. Each retained polynomial is irreducible and has one root in $(1,b]$. A separate Graeffe check certifies that its remaining roots lie in the open unit disk. After at most 14 root-squarings, the absolute value of the coefficient at degree $\deg(P)-1$ exceeds the sum of the absolute values of all other coefficients. Rouché then counts $\deg(P)-1$ interior roots.

For every retained $P$ and both signs the verifier removes every $X-1$ factor before its exact Sturm count. It also tests the four individual limit seeds. As a positive control with the same 630 seeds, shift four gives exactly one hit in $(1,6/5]$. The seed $P=X^7-\sum_{i=0}^5X^i$ satisfies

~~~math
 X^4P-P^*=(X-1)(X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1).
~~~

The finite computation, the regular-family proof and the seed bound together cover both signs for every Pisot seed at shift three.
