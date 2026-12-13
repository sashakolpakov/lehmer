# Separated trace indices cannot both have slow binary growth

Write $n=\lfloor\log_2p\rfloor$, $t_j=g^j+g^{-j}$, and let $K(y)$ be the inverse probability that two independent fair binary words of length $n$ have the same sum at $y$. Thus $|S_n(y)|\ge K(y)$. One may take $g$ in the multiplicative group of the prime field or in the norm-one group in its quadratic extension; both choices put $t_j$ in the prime field.

For each fixed $A>0$ there is a constant $B_A$ such that, on a set of primes of relative density one, simultaneously for all $1\le a<b\le n^A$ with $b\ge60a$, and all $g$ with $\mathrm{ord}(g^a)>10$,
```math
                      K(t_a)K(t_b)\gg p/n^{B_A}.                      \tag{1}
```
Reading the **same** binary word at $t_a$ and $t_b$ gives at least $p/n^{B_A}$ distinct ordered pairs up to an absolute constant. In particular all times $j\le n^A$ with $\mathrm{ord}(g^j)>10$ and $K(t_j)\le p^{1/2-\epsilon}$ lie in a single interval whose endpoints have ratio less than 60, for each fixed $\epsilon>0$ at all sufficiently large good primes. A reading with $|S_n(t_a)|=p^{o(1)}$ forces $|S_n(t_b)|=p^{1-o(1)}$ at every tested separated index.

There is also a direct statement about the original multiplier $x$, without an order assumption. Define $C_0=2$, $C_1=T$, and $C_{m+1}=TC_m-C_{m-1}$. For every $`x\notin\{0,1,-1\}`$ and $60\le m\le n^A$,
```math
                      K(x)K(C_m(x))\gg p/n^{B_A}.                     \tag{2}
```
One can take $g$ to be either root of $T^2-xT+1$. Its order is allowed to be small even when $x$ has large multiplicative order.

## A bound on all conjugates at the earlier index

Take any nonzero algebraic number $b$ and positive integers $i,j$ with $j\ge60i$. Put $y=b^i+b^{-i}$ and $z=b^j+b^{-j}$. Suppose there are nonzero signed polynomials vanishing respectively at $y$ and $z$. Unless $y=0$, it is an algebraic unit. Every conjugate $u$ of $y$ then satisfies $1/2<|u|<2$, by comparing the extreme term with the other terms, in both orientations. Also at every embedding $|z|<2$, including the case $z=0$.

Put $h=\ln(1+\sqrt2)$. At each embedding choose $w$ equal to the image of $b$ or its inverse with $|w|\ge1$. The inequality $|w|^j-|w|^{-j}\le2$ gives $\ln |w|\le h/j$. Since $u=w^i+w^{-i}$,
```math
 |\mathrm{Im}\,u|\le2\sinh(ih/j)<(9/5)i/j .
```
The last inequality follows by convexity at $i/j\le1/4$ and $8\sinh(h/4)<9/5$. For the integral element $v=y-y^{-1}$ this puts every conjugate in
```math
              |\mathrm{Re}\,v|\le 3/2,\qquad |\mathrm{Im}\,v|<3/20 .
```
Indeed the real part is bounded by $\big||u|-|u|^{-1}\big|$, and the imaginary part by $`(1+|u|^{-2})|\mathrm{Im}\,u|<5|\mathrm{Im}\,u|`$.

Throughout this closed rectangle $|v(v^2-1)(v^2-2)|<1$. Here is a rational certificate. Write $`s=(\mathrm{Re}\,v)^2\le9/4`$ and $`w=(\mathrm{Im}\,v)^2\le9/400`$. The squared modulus is
```math
     (s+w)\prod_{a=1,2}\big((s-a)^2+2(s+a)w+w^2\big).
```
Each factor increases in $w$. Bound it above with $w=9/400$ on successively bisected intervals of $s$, using the greater endpoint for the linear terms and the larger of the two endpoint squares for $(s-a)^2$. Eight terminal intervals suffice. The integer norm of the auxiliary value therefore has absolute value below one and must vanish. [Reproduce the interval check](verify_chebyshev_annulus_degree.py)

Consequently $v=0$, $v=\pm1$, or $v^2=2$. The last case has no signed word at $y$. Indeed $y^2=2\pm\sqrt3$ and $\mathbb Q(y)=\mathbb Q(\sqrt2,\sqrt3)$ from $y-y^{-1}=\pm\sqrt2$, $y+y^{-1}=\pm\sqrt6$. The even and odd powers of $y$ are independent over $\mathbb Q(y^2)$, and $2+\sqrt3>2$ separates all binary sums within each parity. The remaining cases have $y=\pm1$ or $`y\in\{\pm\varphi,\pm\varphi^{-1}\}`$. At $y=0$ the number $b^i$ has order four. At $\pm1$ its order is three or six, and at the golden values it has order five or ten. This proves that **every common algebraic root has $b^i$ of order at most ten**, independently of the lengths or supports of the signed polynomials. The same argument with $`\mathrm{Im}\,y=0`$ classifies all nonzero totally real signed-word roots.

## Counting exceptions at the prime

For nonzero signed words $U,V$ of degree below $n$, put
```math
 F(T)=T^{a\deg U}U(T^a+T^{-a}),\qquad
 G(T)=T^{b\deg V}V(T^b+T^{-b}).
```
The constant-polynomial cases give no common marked zero. Otherwise both polynomials have extreme coefficients of absolute value one. Let $F_0$ be the product of the monic irreducible factors of $F$ that do not divide $G$, once each. Every factor omitted from $F_0$ divides some $T^{aj}-1$ for $j\le10$ by the previous section. It cannot vanish at an eligible finite-field mark. Consequently an eligible simultaneous return forces the prime to divide the nonzero integer $\mathrm{Res}(F_0,G)$. Its log absolute value is $O((a+b)n^2)$: the degrees are at most $2an,2bn$, the coefficient one-norms are at most $n2^n$, and $M(F_0)\le M(F)\le n2^n$. The charge also applies to a common root in a quadratic extension.

Average these dyadic prime charges over two independent fair difference words, omitting the identically zero polynomials. Sum over the polynomially many choices of $a,b$. The total expected number of charged primes is at most a fixed power of $n$. Deleting $o(2^n/n)$ primes by Markov's inequality bounds the exceptional probability by $n^{B_A}/p$ at every remaining prime, simultaneously for all the marks and indices. Independence makes the ordinary simultaneous probability $1/(K(t_a)K(t_b))$; the omitted zero words cost at most $2^{1-n}$. This proves (1). Repeat the same charge with $V=U$ to bound the collision probability for the joint reading. The zero word then costs $2^{-n}$; Cauchy–Schwarz gives the stated joint support. Sum the dyadic exceptional counts to get relative natural density one.

For (2) the same proof works with $U(T)$ and $V(C_m(T))$. Their only possible nonzero common complex roots are $\pm1$ and the four golden roots, by writing $T=b+b^{-1}$ at a root. A reduction of a golden root has the same native binary partition for all large primes, since the nonzero norm of a signed difference is at most $n^2\varphi^n<p$. At either the original or a golden transformed root the even sites alone separate all binary sums, since one may use sign change and inversion and then $\varphi^2>2$. Conditioning on all remaining bits of both words gives $K\ge2^{\lceil n/2\rceil}$ there. When $5\mid m$ the transformed golden value is $\pm2$, with $K=2^n$ because $2^n<p$. Thus (2) holds even at golden residues. Equality in the joint reading can be more frequent there, for example when $C_m(x)=x$. [Golden reductions and exact counts](the-sharp-fibonacci-count-from-one-collision-at-a-chebyshev-trace.md)

Both estimates permit one unusually slow original multiplier. They bound the extent to which its slow growth can recur along these trace indices.
