# Equal degrees at sharp drops in the coset count

## Sharp dyadic drops

Use the [limiting coset count](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles). For $`0<\tau\le T=0.17`$ it is

~~~math
 C(\tau)=\sup_{m,F} V_{m,F}(\tau),\qquad
 V_{m,F}(\tau)=|F|\min\left(\frac1m,
                         \min_{z\in F}\frac{2(\tau-H_z)_+}{d_z}\right).
~~~

Here $m$ is a positive integer, $F$ is a finite nonempty set of distinct reciprocal nontorsion algebraic units with a common $m$-th power, $`d_z=\deg_{\mathbb Q} z`$ and $`H_z=\ln M(z)`$. The absolute logarithmic height $`h=H_z/d_z`$ is the same throughout $F$ because all ratios are roots of unity. Every positive supremum is attained.

**Theorem.** Fix $\delta>0$. At every sufficiently small $\tau$ with

~~~math
                     0\lt C(\tau),\qquad
                C(\tau/2)< C(\tau)^{1+\delta},                       \tag{1}
~~~

every maximizing set $F$ has just one degree and one log measure. After removing common radicals, the resulting set consists of **all** twists of one representative by roots of unity that give the minimum degree. For a resulting set with representative $z$, let $`m_*`$ be the least order making all the $`m_*`$-th powers equal. One can arrange

~~~math
 \begin{aligned}
       K&=\mathbb Q(z^{m_*}),\quad k=[K:\mathbb Q],\quad
       a=[K(z):K],\quad z\in K(\mu_{m_*}),
       \\ m_*&\le 2 B(k)^4,\qquad B(k)=10^{44}(\ln(2k))^4,
       \\ C(\tau)&=\frac{2J}k(\tau-H_z),\qquad
                  J=|F_{\rm red}|/a\in\mathbb Z_{>0}.
 \end{aligned}                                                       \tag{2}
~~~

Here $`\mu_m`$ denotes the $m$-th roots of unity, $`F_{\rm red}`$ the resulting set and $J$ the number of its Galois orbits over $K$. The cap $`1/m_*`$ in the score is strictly inactive. The original $F$ is the full inverse image of $`F_{\rm red}`$ under a common power map. In particular it is the effective order after removing the radicals that has the polylogarithmic bound.

If uniform exponential binary growth fails, then **for every**

~~~math
                          0<\delta<2^{1/3}-1
~~~

there are infinitely many $`\tau=T\,2^{-j}`$ satisfying (1). Indeed in that case $C$ is positive at every positive argument. Put $L(\tau)=\ln(1/C(\tau))$. The [decay bound (9)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#decay-near-zero) gives

~~~math
                       L(T\,2^{-j})\gg j2^{j/3}.
~~~

If (1) eventually failed on this sequence, iteration would give $`L(T\,2^{-j})=O((1+\delta)^j)`$, a contradiction.

Thus it would suffice to rule out maximizers with the structure (2) at all sufficiently small sharp drops. The theorem does not exclude them.

## Removing radicals in a fixed ambient field

Take an arbitrary maximizer $(m,F)$ in (1) and a representative $`z_0\in F`$. Choose a multiple $M$ of $m$ divisible by the orders of every root of unity occurring as a quotient of two conjugates of $`z_0`$. Use

~~~math
        K=\mathbb Q(z_0^M),\qquad k=[K:\mathbb Q],\qquad
        L_0=K(\mu_M),\qquad t=[L_0(z_0):L_0].
~~~

We enlarge only the ambient field. We keep $m$ in the score.

For every $j\ge1$ and every root of unity $\xi$ we have

~~~math
                        K\subseteq\mathbb Q(z_0^j\xi).                \tag{3}
~~~

Indeed any automorphism fixing $`z_0^j\xi`$ sends $`z_0`$ to a conjugate whose quotient by $`z_0`$ is a root of unity. It therefore fixes $`z_0^M`$. This proves (3) by taking a common normal closure.

The extension $`L_0(z_0)/L_0`$ is Galois, and the quotient of a conjugate of $`z_0`$ by $`z_0`$ embeds its Galois group into $`\mu_M`$. Thus $t\mid M$ and $`z^t\in L_0`$ for every $z\in F$. Since $`L_0(z)=L_0(z_0)`$, the polynomial $X^t-z^t$ gives

~~~math
                  [\mathbb Q(z):\mathbb Q(z^t)]=t,\qquad
                        d_{z^t}=d_z/t,\quad H_{z^t}=H_z.
~~~

The relative degree is at least $t$ by extension to $`L_0`$ and at most $t$ by the polynomial. The formulas for log measure follow from $h(z^t)=t h(z)$. The powers remain reciprocal and nontorsion.

Put $g=\gcd(m,t)$, $m'=m/g$ and $`F'=\{z^t:z\in F\}`$. The power map has fibers of size at most $g$ on the coset of $`\mu_m`$, so $`|F'|\ge |F|/g`$. The cap in the score is multiplied by $g$ and each degree term by $t\ge g$. Thus $(m',F')$ still attains $C(\tau)$. We keep the original ambient $`L_0`$ for now. Membership of the powers in $`K(\mu_{m'})`$ need not follow from the compression.

For every $y\in F'$ write $`a_y=[K(y):K]`$, so $`d_y=ka_y`$ by (3). Write $`a=\max_{y\in F'}a_y`$ and $`H_*=\max_{y\in F'}H_y`$. All the $y$ have the same height $`h'=H_*/(ka)`$. In particular

~~~math
                  C(\tau)\le \frac{2|F'|}{ka}(\tau-H_*).             \tag{4}
~~~

## The size of the compressed set

We recall the [abelian degree bound (6)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#removing-a-common-radical). It works in $`L_q=K(\mu_q)`$ for **any** multiple $q$ of $M$. Write $`s_q=[L_q:\mathbb Q(\mu_q)]`$, $`b_q=k/s_q`$. The group $`\mathop{\mathrm{Gal}}(L_q/K)`$ acts faithfully on $`\mu_q`$ with index $`b_q`$ in its full automorphism group. Since each $y\in F'$ generates a field containing $K$ and belongs to $`L_q`$, its degree over $`\mathbb Q(\mu_q)`$ equals $`s_q`$. Thus

~~~math
                          b_q a_y\le B(k).                           \tag{5}
~~~

If $y,y'\in F'$ have ratio of order $l$, the Galois orbit of their ratio has size at most $`a_y a_{y'}`$ and at least $`\varphi(l)/b_q`$. Hence $\varphi(l)\le B(k)^2$, so $l\le2B(k)^4$ by $\varphi(l)\ge\sqrt{l/2}$. Counting possible ratios to one fixed member gives

~~~math
           |F'|\le 3B(k)^8,\qquad C(\tau)\le 6\tau B(k)^8/k.         \tag{6}
~~~

These inequalities are uniform over the maximizing sets. As $\tau\downarrow0$ along (1), necessarily $k\to\infty$. Otherwise $`ka_y`$ would stay bounded by (5) while $`0<H_y<\tau`$, contrary to finiteness in bounded degree and measure. By (6),

~~~math
              \ln k\le (1+o(1)) L(\tau),\qquad
                      |F'|=O((1+L(\tau))^{32}).
~~~

In particular $`2|F'|C(\tau)^\delta<1`$ eventually.

## All twists of minimal degree

We first check reciprocity for every small unit used below. For a nonreciprocal monic irreducible polynomial $P$ of a unit, put $`P^*(X)=X^{\deg P}P(1/X)`$ and $H=\ln M(P)$. The two polynomials have no common root, and neither has a root on the unit circle. Let $B$ be a finite Blaschke product canceling exactly the poles of $`P/P^*`$ in the unit disc. Then $B$ and $`G=BP/P^*`$ have modulus one on the circle and both constant terms have modulus $e^{-H}$, by the product of the moduli of the poles. For any analytic function $f$ bounded by one in the disc, a coefficient of positive index $j$ has modulus at most $`1-|f(0)|^2`$. Average over the $j$-th root rotations, write the result as a function of $X^j$ and apply Schwarz–Pick at zero.

Now $`P/P^*`$ has integral power series coefficients and constant term $u=\pm1$. At its first nonconstant nonzero coefficient, the corresponding coefficient of $G-uB$ has modulus at least $e^{-H}$. Hence $e^{-H}\le2(1-e^{-2H})$, impossible for $H\le0.17$. This is the [improved disc estimate](inverse-moments-of-the-ordered-coset-exceptions.md#why-the-singular-weights-are-allowed). In particular all nontorsion units used below with log measure at most $`H_*`$ are reciprocal.

Fix $y\in F'$ of relative degree $a$. Consider **any** twist $w=y\xi$ by a root of unity and put $`a_w=[K(w):K]`$. We claim

~~~math
                              a\mid a_w.                             \tag{7}
~~~

By (3), $K\subseteq\mathbb Q(w)$. Both relative norms $`\mathrm N_{K(y)/K}y`$ and $`\mathrm N_{K(w)/K}w`$ are powers of $y$ times roots of unity, with exponents $a$ and $`a_w`$ respectively. Indeed a common power of $y,w$ lies in $K$, so each conjugate over $K$ differs from $y$ by a root of unity.

If (7) fails, put $`c=\gcd(a,a_w)\le a/2`$. Bézout applied to the two norms gives a unit $\lambda=y^c\xi'$ in $K$ for another root of unity $\xi'$. Its height is $ch'$, so $`0<H_\lambda\le kch'\le H_*/2`$. It is reciprocal by the disc estimate. The singleton candidate of order one therefore gives

~~~math
       C(\tau/2)\ge\frac{\tau-H_*}{k}
            \ge \frac{a}{2|F'|} C(\tau)> C(\tau)^{1+\delta},
~~~

using (4) and (6). This contradicts (1), proving (7).

Since all members of $F'$ are twists of $y$ of relative degree at most $a$, they all have degree $ka$ over $\mathbb Q$. Thus the original members of $F$ all have degree $tka$, and all have log measure $`H_*`$. Moreover (7) proves that $ka$ is the minimum degree over the whole twist class, even outside $`L_0`$. Every minimizing twist has the same log measure $`H_*`$ and hence is reciprocal.

## One common order for all the minimizing twists

The bounds on the individual ratio orders in (6) do not directly bound their least common multiple by a polynomial in $\ln k$. We obtain this stronger conclusion using the action on the whole coset.

Take a finite set $S$ of minimal twists containing $F'$. Choose $q$ divisible by $M$ and the orders of all ratios to $y$. Work in $`L_q`$ and let $`G=\mathop{\mathrm{Gal}}(L_q/K)`$. Identify $`y\mu_q`$ with $\mathbb Z/q\mathbb Z$ by choosing a primitive $\zeta$ and labeling $y\zeta^v$ by $v$. For $\sigma\in G$ the action is affine,

~~~math
                     v\longmapsto u_\sigma v+t_\sigma ,
        \quad \sigma\zeta=\zeta^{u_\sigma},\quad
                         \sigma y=y\zeta^{t_\sigma}.
~~~

This action is defined on the coset because $y^q\in K$. It is a commuting action since $G$ embeds into $(\mathbb Z/q\mathbb Z)^\times$. By (3) and (7), every orbit has size divisible by $a$ and each point of $S$ has orbit size $a$.

Use the coordinates $\mathbb Z/\ell^e\mathbb Z$ for the exact prime powers $\ell^e\parallel q$. If some $`u_\sigma`$ is different from one modulo $\ell$, that affine map has a unique fixed point on this coordinate. Commutation forces every element to fix that point. Call the other coordinates the set $P$, indexed by the primes $\ell$ where $`u_\sigma=1\bmod\ell`$ for all $\sigma$. The affine image on each such coordinate is an $\ell$-group, since its translations and its allowed linear parts are both $\ell$-groups. Hence only the Sylow $\ell$-subgroup of $G$ acts on it.

Let $`a_\ell`$ be the minimum orbit size in the $\ell$-coordinate for $\ell\in P$. The projected orbit size on $P$ is the product of the individual orbit sizes, since $G$ is the product of its Sylow subgroups. Thus $`\prod_{\ell\in P}a_\ell`$ is a lower bound for the size of every orbit. It is attained by combining minimizing coordinates on $P$ with the common fixed points elsewhere. It follows that

~~~math
                              a=\prod_{\ell\in P}a_\ell .
~~~

At every point of $S$ each projected orbit on $P$ has the minimum size and the full stabilizer equals the stabilizer of its projection on $P$. Indeed these stabilizers are nested and have the same index.

For $\ell\in P$ choose two coordinate values occurring in $S$ whose difference generates the subgroup of all differences in that coordinate. This is possible since the subgroups of a cyclic prime-power group are nested. If there is just one value take it twice. An affine map fixing both values fixes their entire affine span, including every value occurring in $S$. Their simultaneous stabilizer in the Sylow $\ell$-subgroup has index at most $`a_\ell^2`$.

Taking the product of these stabilizers, with unrestricted Sylow subgroups at the other primes, gives a subgroup of $G$ of index at most $a^2$ fixing all the projections on $P$. By the stabilizer equality it fixes all of $S$. In particular it fixes every ratio, hence fixes the roots of unity generated by those ratios pointwise. If their order is $`m_S`$, the index of $G$ in the full cyclotomic automorphism group and (5) give

~~~math
        \boxed{\varphi(m_S)\le b_q a^2\le B(k)^2,\qquad
                       m_S\le2B(k)^4.}                              \tag{8}
~~~

Here the restriction from the full automorphism group of $`\mu_q`$ to that of $`\mu_{m_S}`$ is surjective since $`m_S\mid q`$.

Every finite enlargement by minimal twists obeys (8), so there are finitely many of them. Use $S$ for their full set and $`m_*=m_S`$. We have

~~~math
                    \frac1{m_*}\ge\frac1{2B(k)^4}>
                          \frac{2(\tau-H_*)}{ka}
~~~

eventually because $k\to\infty$. Thus $`(m_*,S)`$ has score $`2|S|(\tau-H_*)/(ka)`$. By (4) and maximality this forces $S=F'$, with equality in (4). In particular no minimal twist is omitted.

## The original set and the final compression

Returning to the original maximizer, we have

~~~math
       C(\tau)\le |F|\frac{2(\tau-H_*)}{tka}
             \le |F'|\frac{2(\tau-H_*)}{ka}= C(\tau).
~~~

Thus $`|F|=t|F'|`$, so $t\mid m$ and every fiber consists of all $t$-th roots.

For $y\in F'$ we now have $`K=\mathbb Q(y^{m_*})`$. Indeed its conjugates over $K$ differ by roots of unity since $y^M\in K$. They have the same degree, so they all belong to $F'$. Consequently $`y^{m_*}`$ is fixed over $K$, and the other inclusion is (3). Also $`\mathbb Q(y^{m_*j})=K`$ for every $j\ge1$ by the same inclusions.

It remains to arrange membership in $`K(\mu_{m_*})`$. If $`t'=[K(\mu_{m_*},y):K(\mu_{m_*})]>1`$, take $t'$-th powers and replace $`m_*`$ by $`m_*/t'`$. This gives another maximizer by the same radical argument. Apply the preceding proof with ambient multiple $`m_*`$ to the maximizer before this step. Every root of unity that is a quotient of conjugates of $y$ already has order dividing $`m_*`$, since any such ratio is conjugate to one with denominator $y$, whose numerator is a minimal twist in $F'$. The resulting set again contains all minimal twists of its representative and is the image under a power map with full fibers. Its effective order is $`m_*/t'`$ since taking powers sends the group generated by the ratios onto the new ratio group. The base field stays $K$. Repeat if necessary. The orders strictly decrease, so the final $`F_{\rm red}`$ satisfies the membership in (2), with $a$ and $`m_*`$ now denoting its final relative degree and effective order. Composition preserves the full inverse image assertion.

The final set is a union of Galois orbits over $K$ of size $a$. This gives the integer $J$ and the score in (2). In the [classification of minimal twists](all-fields-of-minimal-degree-among-the-root-of-unity-twists.md#the-list-of-fields), the minimum relative degree $a$ equals the least positive power putting the representative in $`K^\times\mu_\infty`$. If $\mathcal E$ is its list of minimum fields and $`w_E`$ the number of roots of unity in $E$, the integer here is $`J=\sum_{E\in\mathcal E}w_E/a`$.

## Slopes in a neighborhood of a sharp drop

At a fixed sufficiently small $\tau$ satisfying (1), only finitely many candidate functions are needed in a neighborhood by the [finite cutoff](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#an-explicit-finite-approximation). Shrink the neighborhood so that only functions attaining the maximum at $\tau$ are needed. For each of them the reduction above gives a function dominating it throughout the neighborhood. Indeed its log measure is unchanged and its uncapped slope is preserved by the full fibers, while its new cap is strictly inactive at $\tau$. Hence $C$ is locally the maximum of finitely many affine functions with positive slopes $2J/k$ of the form (2). In particular it is locally convex there.

One can also select drops on shorter relative intervals. If $C$ is positive arbitrarily close to zero, fix $`0<\rho<1`$ and $A>33$. There are arbitrarily small $\tau$ such that, with $L=L(\tau)$,

~~~math
                    C((1-L^{-\rho})\tau)< L^{-A} C(\tau).             \tag{9}
~~~

Otherwise iterate $`\tau_{i+1}=(1-L_i^{-\rho})\tau_i`$, where $`L_i=L(\tau_i)`$, starting sufficiently small. Then $`L_{i+1}\le L_i+A\ln L_i`$, whence $`L_i=O((i+2)\ln(i+2))`$ by induction. But

~~~math
     \ln(\tau_0/\tau_i)\ge\sum_{j\lt i} L_j^{-\rho}
                              \gg i^{1-\rho}/(\ln i)^\rho
~~~

for large $i$. This contradicts the decay bound $`L_i\gg \tau_i^{-1/3}`$.

At any sufficiently small such drop the arguments above still apply because (9) gives $`C(\tau/2)<C(\tau)/(2|F'|)`$ by (6). In addition every attaining log measure is greater than $(1-2L^{-\rho})\tau$. Otherwise the singleton of largest compressed degree at $(1-L^{-\rho})\tau$ gives, by (4), a score at least $`L^{-\rho} C(\tau)/|F'|`$. This contradicts (9) since $A>32+\rho$ and $`|F'|=O((1+L)^{32})`$. This locates the winning log measures at selected scales. It still permits the slopes to approach zero.
