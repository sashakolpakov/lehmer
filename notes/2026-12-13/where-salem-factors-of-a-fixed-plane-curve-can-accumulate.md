# Where Salem factors of a fixed plane curve can accumulate

Let $F$ be an integral Laurent polynomial in two variables with two-dimensional Newton polygon. Consider all integer pairs $(a,b)$ with $N=\max(|a|,|b|)>0$ for which $F(T^a,T^b)$ is nonzero. Both primitive and imprimitive pairs are allowed. For each edge $E$ form its univariate polynomial $A_E$ by reading coefficients in the primitive lattice direction from one endpoint. Use both orientations. Let $\mathcal R_F$ be the finite set of their real roots strictly greater than one.

For a Salem number $\tau$ of degree $d$ appearing in any of these sections, either $d$ is bounded in terms of $F$, or there are an edge $E$, its primitive tangent $u$, and $r\in\mathcal R_F$ such that

```math
 1\le l=|a u_1+b u_2|,\qquad
 l\ln\tau\le\ln\|F\|_1,\qquad
 |\tau^l-r|\le C_F e^{-c_F d}.
```

In particular, if the only positive roots allowed on the edges are at one, there are only finitely many distinct Salem numbers in **all** these sections. In general the accumulation points belong to $`\{1\}\cup\{r^{1/j}:r\in\mathcal R_F,\ j\ge1\}`$. There is a second necessary condition on the same edge: the projection of the unit-torus zeros of $F$ by $(U,V)\mapsto U^{u_1}V^{u_2}$ must cover the unit circle for that edge to occur at unbounded Salem degrees.

## Dominance near an edge

Write $`K=\|F\|_1`$. More generally, let $\rho>1$ be a positive real root of a monic irreducible integral factor $P$, and put $y=\ln\rho$, $d=\deg P$ and $H=\ln M(P)$. Multiplicativity of measure and the coefficient bound give $H\le\ln K$. Clearing the monomial in the section leaves a polynomial with at most $`s=|\mathop{\mathrm{supp}} F|`$ terms and degree at most $C_F N$. Dobrowolski's Lemma 1 gives $M(P)\ge1+0.31d/(s!C_FN)$, hence $NH\ge c_F d$. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3).

Normalize the direction $(a,b)$ by $N$. Outside fixed narrow neighborhoods of the outward edge normals, one vertex exceeds every other support point in projected exponent by at least $c_F N$, by compactness. The root equation then gives $Ny\le C_F$. Within a sufficiently narrow neighborhood of an edge normal, every off-edge exponent is at least $c_F N$ below **both** edge endpoints. The two largest exponents are on the edge, counting ties before collecting terms. Their gap is at least $l$, so the triangle inequality gives $ly\le\ln K$ whenever $l>0$. Orient the edge so that its projected exponents increase. Divide the root equation by the monomial at the lower endpoint. This gives

```math
       1\le\rho^l\le K,\qquad |A_E(\rho^l)|\le K e^{-c_F Ny}.
```

If $l=0$ then $(a,b)=h v$ with $h>0$ and $v$ one of a fixed finite list of primitive normals. The nonzero Laurent polynomial $F(T^{v_1},T^{v_2})$ has $\rho^h$ as a root. Its finite root bound gives $Ny\le C_F$, including directions in which the entire leading edge cancels.

## How much measure one real conjugate can carry

If the oriented edge polynomial has no root on $(1,\infty)$, it is $(T-1)^j B(T)$ with $B$ bounded away from zero on $[1,K]$. When $l\ge1$, we have $\rho^l-1\ge y$. The preceding estimate gives

```math
                  Ny\le C_F\big(1+\ln^+(1/y)\big).
```

If every edge has this property, then $y/H\le C_F\ln(2d)/d$. Indeed when $y\ge H/d$, Dimitrov's bound $H\ge(\ln 2)/(4d)$ gives $y\gg d^{-2}$, and we use $NH\ge c_Fd$. The complementary inequality $y<H/d$ suffices directly. For a nonunit the lower bound on $H$ also follows from its integral norm. If even the edge root at one is absent, the estimate improves to $y/H\le C_F/d$. [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545).

For a Salem number $y=H$, so $Ny\ge c_Fd$. At large degree the edge has $l\ge1$. Factoring its polynomial over $\mathbb C$ shows that $\rho^l$ is within $C_F e^{-c'_Fd}$ of some edge root, with the finite maximum edge degree absorbed into $c'_F$. The interval $[1,K]$ stays a positive distance from the finite set of nonreal roots and real roots less than one. Also $\rho^l-1\ge y\gg1/d$ excludes the root at one. This proves the estimate. Bounded degree and bounded measure give finitely many minimal polynomials by the elementary symmetric coefficient bounds. For accumulation above $1+\epsilon$, the allowed exponents satisfy $l\le\ln K/\ln(1+\epsilon)$, giving the stated limit set.

Both rates in the one-conjugate estimate are attained. On the curve $U-V-1=0$ take $(a,b)=(d,d-1)$ with even $d$. The section $T^d-T^{d-1}-1$ is irreducible by reciprocation, substitution of $-T$, and Selmer's theorem for $T^d-T-1$. Its positive root satisfies $e^{(d-1)y}(e^y-1)=1$, whence $y\sim\ln d/d$. Here $H$ is bounded above and below by positive absolute constants, and the edges have no positive root greater than one. For the sharper rate take $F=4+U^3+V^3-5UV$, whose edge coefficients are all positive. At $(a,b)=(d,d)$ the section is divisible by $T^d-2$. This Eisenstein factor gives $y/H=1/d$ exactly. [Selmer's irreducibility theorem](https://doi.org/10.7146/math.scand.a-10478).

## The rate at which a slope can approach its edge normal

For a Salem number of sufficiently large degree we also have $d\asymp_F N\ln\tau$ and $l/N\asymp_F 1/d$. To see the upper bound on $N\ln\tau$, use that $\tau^l$ has degree $d$, as proved below. It cannot be a root of the fixed edge polynomial $A_E$ once $d>\deg A_E$. The norm of $A_E(\tau^l)$ is then a nonzero integer. Each other conjugate of $\tau^l$ has modulus at most one. Hence

```math
       \|A_E\|_1^{-(d-1)}\le |A_E(\tau^l)|\le K e^{-c_F N\ln\tau}.
```

Together with the sparse degree estimate, this gives the first comparison. Also $l\ln\tau$ is bounded above and bounded away from zero because $\tau^l$ approaches the finite set $\mathcal R_F$. This proves the second comparison. It gives both an upper and a lower bound on the angular deviation, since the distance to the normal direction is comparable to $l/N$ in the chosen cone.

## A second test from the conjugates on the unit circle

Fix an edge occurring along a sequence of unbounded Salem degrees. Write $z=\tau^l$ for the power obtained above. Every positive power of $\tau$ has the same degree as $\tau$: an embedding over the field of that power must send $\tau$ to a conjugate of the same modulus, and $\tau$ is its unique conjugate of that modulus. Thus $z$ has degree $d$ and absolute logarithmic height $l\ln\tau/d\le\ln K/d$. By Bilu's theorem its conjugates equidistribute on the unit circle. Apart from the two real conjugates, each is the image of a unit-torus zero $(\tau_i^a,\tau_i^b)$ of $F$ under the tangent character, taking its inverse if necessary. The image of the unit-torus zero set is compact. A missing open arc contradicts equidistribution. In particular, it suffices to test the torus projection on the edges admitting positive nonunit roots. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1).

There is an arithmetic upper bound on how fast these powers can approach a particular edge root $r$. Along a sequence with $d\to\infty$ and $\tau^l\to r$, let $B$ be the primitive integral minimal polynomial of $r$. Then

```math
 \limsup_{d\to\infty}\frac{-\ln|\tau^l-r|}{d}\le
 \begin{cases}
 \tfrac12\ln M(B) & B \text{ reciprocal},
 \\ \ln M(B) & \text{otherwise}.
 \end{cases}
```

Indeed $B(\tau^l)$ is eventually nonzero and its norm has modulus at least one. Removing the distinguished conjugate from the logarithm of the norm costs $\ln|\tau^l-r|+O_B(1)$, since $r$ is a simple root. If $B$ is reciprocal, remove also the inverse conjugate, at the same cost up to $O_B(1)$. On the remaining conjugates bound $\ln|B|$ above by $\max(-L,\ln|B|)$ for fixed $L$. This continuous function is bounded on the fixed disk containing all conjugates. Removing one or two terms from its normalized sum has vanishing effect. Equidistribution bounds the remaining normalized sum by its truncated circle mean in the limit. Let $L\to\infty$ and apply Jensen's formula to obtain the stated inequality.

## An example with positive nonunit edge roots

Consider the fixed curve

```math
 F(U,V)=(U^2-3U+1)(V^2+1)+9UV.
```

Its horizontal edges have the root $(3+\sqrt5)/2$. On its unit-torus zeros, $(2\cos t-3)2\cos v=-9$ for $U=e^{it}$ and $V=e^{iv}$, so $\cos t\le-3/4$. The projection to $U$ misses an open arc. The vertical edge polynomial $V^2+1$ has no positive real roots. Thus the two tests together imply finiteness. In fact we can exclude **every** Salem number on this curve.

Suppose $\tau$ were one. Set $t=\tau^a+\tau^{-a}$ and $s=\tau^b+\tau^{-b}$. Then $(3-t)s=9$. If $a=0$ this gives $s=9$, and the power $\tau^{|b|}$ would have degree at most two. If $b=0$ the equation is inconsistent with $t\ge2$. Otherwise $2<t<3$. The trace $t$ has degree $D=d/2$ because its field lies in $\mathbb R$, the power $\tau^{|a|}$ satisfies a quadratic over it, and inversion induces a nontrivial automorphism fixing $t$. Every other conjugate of $t$ lies in $[-2,-3/2]$ by the unit-torus condition. Put $v=t+2$. Its distinguished value lies in $(4,5)$ and the other $D-1$ values in $[0,1/2]$. The nonzero integral norm of $v(1-2v)$ has absolute value less than or equal to $45(1/8)^{D-1}$, since $|v(1-2v)|\le1/8$ on the latter interval. Hence $D\le2$, and the Salem degree gives $D=2$.

The trace of $v$ must now be five and its norm $B$ must be one or two. Thus $5-v$ is its conjugate and $s=9/(5-v)$. The norm of $s$ equals $81/B$, excluding $B=2$ by integrality. At $B=1$, one has $t^2-t-5=0$ and $s=9(t+2)$. Over $k=\mathbb Q(t)=\mathbb Q(s)$ the two quadratic extensions obtained by adjoining the respective powers of $\tau$ must coincide, because both powers generate $\mathbb Q(\tau)$. Their square classes are $t^2-4$ and $s^2-4$. Their rational norms are $-3$ and $-875$, whose quotient is not a rational square. This contradiction excludes every slope.

The finite-group application requires a return of the indicated curve shape. At a mark with $`\mathop{\mathrm{ord}}_p(x)>(\log_2 p)^2`$, let $n=\lceil\log_2 p\rceil$ and $Y$ be the number of width-$`n`$ binary subset sums of its powers. If $\ln Y/n$ is small, the measured-rank result gives a nontorsion unit source of degree $O(\ln Y)$ and log measure $O(\ln Y/n)$. For a fixed $F$ and $N=O(n)$, a nonzero section vanishing at $x$ must vanish at that source once $\ln Y/n$ is sufficiently small: otherwise its nonzero integral norm, after trimming the monomial, is divisible by $p$ and has log at most $d\ln K+C_FNH$. Thus a curve passing the finiteness tests excludes arbitrarily slow marks with Salem sources on those sections. The existence of such a section, and the possible signatures of general sources, remain unrestricted in the full cyclic-group question. [Measured-rank theorem](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md).
