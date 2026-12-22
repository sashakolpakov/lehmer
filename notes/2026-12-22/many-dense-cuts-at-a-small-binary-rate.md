# Many dense cuts at a small binary rate

## The marked preimages

Let $\alpha$ be a nontorsion algebraic unit whose minimal polynomial $P$ has exponent gcd one. Write $`H_F=\ln M(F)`$ and $`d_F=\deg F`$ for monic integral polynomials with unit constant term. For an algebraic unit $\beta$ use $H(\beta)$ for the same log measure of its minimal polynomial. Put

~~~math
 H_\parallel(\alpha)=\min\{H(\beta):\beta\in\mathbb Q(\alpha),
                  \ \beta^a=\alpha^b\text{ for some }a,b\ge1\}.
~~~

The integers $a,b$ are positive and this minimum is positive by bounded degree and bounded measure. Use the log volume of the first $v$ coefficient shifts of $F$ minus $`vH_F`$ as $`E_F(v)`$. At shift count $v$ let $`\mathcal L_F(v)`$ be the capped maximum in (3) below. Abbreviate $`E_F=E_F(n)`$ and $`\mathcal L_F=\mathcal L_F(n)`$, and take zero quantities at $F=1$.

Fix $C\ge1$. For an integer width $n$ and a rate $t\to0$ put $\ell=\ln(1/t)$, $X=nt$. Let $G$ be monic integral with unit constant coefficient and $P\mid G$. Suppose

~~~math
 \begin{gathered}
   H_G\le Ct,\qquad D=d_G\le CX/\ell,\qquad E_G\le CX,
   \\ \Lambda=\min_{P\mid F\mid G}\mathcal L_F,\qquad \sigma=(\mathcal L_G-\Lambda)/X.
 \end{gathered}                                                       \tag{1}
~~~

All divisors are taken monic. We have $\sigma=0$ in particular under minimality of $`\mathcal L_G+nH_G`$ among these divisors, since $`H_F\le H_G`$.

Write $f(z)$ for multiplicity in $G$. Count the labels $(z,k)$ with $1\le k\le f(z)$ for which

~~~math
             \#\{w:w^q=z^q,\ f(w)\ge k\}\ge q^{1/12}.
~~~

Let $`U_q`$ denote this count. Cyclotomic roots are eligible on the same terms as all other roots.

**Theorem.** There is an absolute $\delta>0$ such that if
$`\ln(H_G/H_\parallel(\alpha))\le t^{-\delta}`$, then in either dyadic half of $[t^{-1/4},4t^{-1/4})$,

~~~math
 \boxed{\displaystyle
              U_q\ll_C (\sigma+t^\delta) X/\ell
       \qquad\text{except at }O(t^{-\delta})\text{ primes }q.}         \tag{2}
~~~

No Abel measurement or condition on $H(\alpha)$ at smaller degrees is used.

The [earlier descent](../2026-12-21/iterating-dense-fiber-removal.md#a-bound-on-a-list-of-dense-fibers) pays an error of order $X/\ell$ per step. We will keep the capped maximum throughout the descent, shorten the width of the retained divisor by a fraction at most $\sqrt t$, and pay for the interaction using the earlier layers of the discarded divisor. The resulting one-step error is $`O_C(t^\eta X)`$ with $\eta>0$ absolute. We also need the opposite cut direction when testing whether the marked root survives.

## Estimates for any divisor

In the proof put $Y=4CX$. Constants in $\ll$ are absolute for sufficiently small $t$ depending on $C$. Use turns on the circle of length one, the kernel $`V(x)=-\ln|2\sin\pi x|`$, its pairing $`\mathcal B(\rho,\mu)=\int(V*\mu)\rho`$ and energy $\mathcal E(\rho)=\mathcal B(\rho,\rho)$. Let $`\mu_F`$ sum the Poisson probabilities at the arguments of the roots $z$ with radii $`\exp(-|\ln|z||)`$, using point masses on the boundary. Recall the [circle formulas (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at $v$ large relative to $`d_F`$,

~~~math
 \begin{aligned}
  E_F(v)\le\mathcal L_F(v)
      &=\max_{0\le\rho\le v+d_F,\ \int\rho=d_F}
       \left(\mathcal B(\rho,\mu_F)-\tfrac12\mathcal E(\rho)\right)
                \le E_F(v)+d_F/2,
  \\ V*(\mu_F-\nu_F)&=h_F-\Delta_F,\quad h_F\ge0,\quad
   \Delta_F=\int h_F,\qquad
   v\Delta_F+\tfrac12\mathcal E(\nu_F)=\mathcal L_F(v) .
 \end{aligned}                                                       \tag{3}
~~~

Here $`\nu_F`$ is an optimizing density. In particular $`V*\nu_F\le V*\mu_F+\Delta_F`$ pointwise. Pairing $`\mu_F`$ with any nonnegative bounded density $\rho$ gives

~~~math
   -\sqrt{2\mathcal L_F(v)\mathcal E(\rho)}-\|\rho\|_1\Delta_F
      \le \mathcal B(\rho,\mu_F)
      \le\sqrt{2\mathcal L_F(v)\mathcal E(\rho)}+\|\rho\|_\infty\Delta_F.
                                                                         \tag{4}
~~~

For $A$ coprime to $F$ the folded resultant bound at the same link gives
$`\mathcal B(\nu_F,\mu_A)\le d_F H_A+d_A(H_F+\Delta_F)`$.

Set $s=\lfloor n\sqrt t\rfloor$. We have $s\gg D$ with $s/D\to\infty$ by (1). For every $J\mid G$ and integer $t^{-1/4}\le q\le4t^{-1/4}$,

~~~math
    d_J\ell\ll E_J,\qquad
    \mathcal L_J(s)\gg E_J,\qquad E_J(2qn)\ll E_J,\qquad
    \mathcal L_J(n-s)\ge(1-s/n)\mathcal L_J.                           \tag{5}
~~~

Indeed the [disjoint block and width estimates](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) apply with $\lfloor t^{-1/4}\rfloor$ blocks of length $`d_J`$ fitting at $s$. Their log volume lower bound is at least $`(d_J/2)\ln\lfloor t^{-1/4}\rfloor`$ at the total block width, and subtracting the linear term there costs at most $`C t^{3/4} d_J`$. For the width comparison $`\ln(s/d_J)\gg\ell`$ and $\ln(2qn/s)=O(\ell)$. The last bound in (5) follows by mixing the optimizer at $n$ with the constant density $`d_J`$ in proportions $1-s/n,s/n$. The objective is concave and zero at the constant density.

For any such stride $q$ use $`J_a`$ for the powered layer with multiplicity at $y$ the $`a`$th largest multiplicity in $J$ among all $q$ preimages under $z\mapsto z^q$, including zeros. These layers are integral by Galois invariance. Their degrees sum to $`d_J`$ and their log measures to $`qH_J`$. The [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives

~~~math
           \sum_a(E_{J_a}+d_{J_a})
              \le E_J(2qn)+d_J(1+qH_J)\ll E_J .                      \tag{6}
~~~

Here $`qH_J\le 4Ct^{3/4}`$. In particular there is no additive error involving the degree of $G$ in (6).

## A cut in either direction

Take any $F\mid G$ with $`\mathcal L_F\le Y`$. Fix a stride $q$ in the range of (5). Use the layers $`V_a=F_a`$ and put

~~~math
 \begin{gathered}
   W_a=E_{V_a}+d_{V_a},\qquad T_j=\sum_{a\ge j}W_a,\qquad T_1\ll Y,
   \\ A=V_j,\qquad R=\gcd(F,A(T^q)),\qquad B=F/R .
 \end{gathered}
~~~

Here $T$ in a polynomial is its variable. The roots in $R$ at level $k$ are exactly those in fibers of size at least $j$ at that level in $F$. The powered layers of $R$ are $j$ copies of $A$ followed by $`V_{j+1},V_{j+2},\ldots`$. Those of $B$ are $`V_a/A`$ for $`a<j`$ and ones thereafter. These identities follow by capping the multiplicities at the $`j`$th entry and taking their positive remainders. In particular

~~~math
     T_j\ll E_R,\qquad
     S(j):=\sum_{a\lt j} W_a\ll E_B+jW_j .                               \tag{7}
~~~

For the first use (6) on $R$. For the second write $`V_a=(V_a/A)A`$ at the earlier ranks. For any two such factors $U,V$ we have $`E_{UV}\ll E_U+E_V+d_U+d_V`$. Indeed test the optimizer of $UV$ in (4) against the two measures separately. Its density is at most $2n$. With $`M=\mathcal L_U+\mathcal L_V`$, (3) bounds its objective by $2\sqrt{M e}+2M-e/2\le4M$ where $e$ is its energy. This proves the product bound by (3). Apply (6) on $B$ and sum.

Choose $v=s$ or $v=n-s$ and let $\nu$ optimize for $B$ at $v$. Put $`\Delta=\Delta_B\ll E_B/s`$ at this width by (3) and (5). Write $\rho$ for the pushforward of $\nu$ by multiplication by $q$ on the circle. It has mass $`d_B`$ and density at most $`v+d_B\le n`$. The [kernel calculation (9)](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-interaction-across-the-cut) gives

~~~math
      V*\rho\le\sum_{a\lt j} V*\mu_{V_a/A}+q\Delta .
~~~

Indeed pushing raises the folded roots to the $`q`$th power and adds their multiplicities. Put $U=\sqrt{\mathcal E(\rho)}$. Integrate the inequality against $\rho$ and use (4) at $n$ for the powered layers of $B$. By (6),

~~~math
      U^2\ll U\sqrt{jE_B}+E_B+qD E_B/s,\qquad U^2\ll j E_B .           \tag{8}
~~~

For the second estimate $`qD/s\ll_C t^{1/4}/\ell`$.

The substitution identity $`\mathcal B(\nu,\mu_{A(T^q)})=\mathcal B(\rho,\mu_A)`$ follows by the same kernel calculation. Moreover $A(T^q)/R$ is coprime to $B$, has degree at most $qD$ and log measure at most $`qH_F`$. Its pairing with $\nu$ is bounded above by $`2qD H_G+qD\Delta`$. Test the maximum for $F$ by adding to $\nu$ the optimizer for $R$ at $n-v$. Masses and caps add, and the remaining cross term costs at most $`d_R\Delta`$. Thus

~~~math
 \mathcal L_B(v)+\mathcal L_R(n-v)
   \le\mathcal L_F+
      O\left(U\sqrt{W_j}+D W_j/n+qD H_G+qD E_B/s\right).              \tag{9}
~~~

The first two errors use the lower bound in (4) on $`\mathcal B(\rho,\mu_A)`$. Uniformly in the rank, the last three errors are $`O(t^{1/8}(Y+E_B))`$ by (1), (6) and the choice of $s$.

## Retaining the dense side at one stride

There are absolute $`c_0,\eta_0>0`$ such that at **every** integer stride in the indicated range there is a rank

~~~math
      q^{1/36}\le j\le q^{1/18},\qquad
      \boxed{\displaystyle
           \mathcal L_R+c_0 E_B\le\mathcal L_F+O(t^{\eta_0}Y).}         \tag{10}
~~~

Here $F$ can be any divisor as above. The same estimate holds for a rank in $[q^{1/12},q^{1/10}]$. The cut in (10) requires no lower bound on $`\mathcal L_F`$ and no retention of $\alpha$.

Fix a sufficiently small absolute $\varepsilon>0$. There is a rank in either prescribed range with

~~~math
                jW_j\le\varepsilon S(j)+q^{-\varepsilon/200}Y .
~~~

Otherwise $`S(j+1)=S(j)+W_j`$ implies that $S(j)+q^{-\varepsilon/200}Y/\varepsilon$ grows by a factor at least $1+\varepsilon/j$ at every step. The product is at least $q^{\varepsilon/120}$ for large $q$, by summing logarithms over the interval. This contradicts $`T_1\ll Y`$. By (7) we may therefore impose

~~~math
                  jW_j\le c_1 E_B+O(t^{\varepsilon/800}Y)
~~~

with $`c_1`$ as small an absolute constant as desired, by first choosing $\varepsilon$ small.

Now use $v=s$ in (9). By (8) the first error is $`O(\sqrt{jW_j E_B})`$. Bound this by a sufficiently small multiple of $`E_B`$ plus a fixed multiple of $`jW_j`$, and absorb using $`\mathcal L_B(s)\gg E_B`$ in (5). The other errors cost $O(t^{1/8}Y)$ after absorption. The remaining left side contains $`\mathcal L_R(n-s)\ge(1-s/n)\mathcal L_R`$. Dividing by $1-s/n$ costs $`O(\sqrt t\,Y)`$ since $`\mathcal L_F\le Y`$. This proves (10), with an absolute exponent independent of $C$.

## When the sparse side retains the mark

Suppose $F$ contains $P$ and $`\mathcal L_F\le\Lambda+\xi X`$ with $0\le\xi\le1$. Suppose also that $P$ is absent from $R$ for every rank

~~~math
                         q^{1/18}\le j\le q^{1/15}.
~~~

Then at some rank in this higher interval,

~~~math
                          E_R\ll_C(\xi+t^{\eta_1})X                     \tag{11}
~~~

for an absolute $`\eta_1>0`$. Apply [forward decay (3)](forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root) to the single input $F$ with $a=0.015$ and $b=0.016$. This interval lies inside the prescribed range for small $t$. At every tested rank, $P\nmid R$ and $P\mid F$ imply $`V_j(\alpha^q)\ne0`$ as required, including when $P$ occurs repeatedly in $F$.

## Iterating the dense cuts

Choose $`0<\delta<\min(\eta_0/3,\eta_1/2,1/8)`$. We can assume $\sigma\le1/2$, since otherwise (2) follows from $`U_q\le D`$. For a sufficiently large constant $K$ depending only on $C$, suppose there are $b=\lceil t^{-\delta}\rceil$ distinct primes $`q_i`$ in the specified half for which $`U_{q_i}>K(\sigma+t^\delta) X/\ell`$. Starting with $`F_0=G`$, apply (10) at $`q_i`$ to $`F_{i-1}`$ and keep $`F_i=R`$, writing $`B_i=F_{i-1}/F_i`$. By (3) and (1), $`\mathcal L_G\le Y/2`$. Hence the steps are defined throughout, since

~~~math
       \mathcal L_{F_i}+c_0\sum_{a\le i}E_{B_a}
               \le \mathcal L_G+O(b t^{\eta_0}Y)\le Y .              \tag{12}
~~~

We claim each $`F_i`$ contains $P$.

Suppose $`F_{i-1}`$ contains $P$. By (1), (12) and (5),

~~~math
   D-d_{F_{i-1}}=\sum_{a\lt i}d_{B_a}\ll_C(\sigma+b t^{\eta_0})X/\ell.
~~~

For every cut of $`F_{i-1}`$ at rank at most $`q_i^{1/15}`$, the dense divisor has degree at least $`U_{q_i}-2(D-d_{F_{i-1}})`$. Indeed at each multiplicity level an originally counted fiber falling below the cutoff has lost at least half of its labels, since $`q_i^{1/15}=o(q_i^{1/12})`$. Otherwise all its remaining labels are kept. This proves the bound by summing over fibers and levels.

If $`F_i`$ did not contain $P$, the dense divisor would miss it also at every rank in the higher interval because these divisors are nested. The sparse side would then contain it there. Apply (11) to $`F_{i-1}`$ with $`\xi=\sigma+O_C(b t^{\eta_0})`$ by (12). This gives a dense divisor of degree $`O_C((\sigma+b t^{\eta_0}+t^{\eta_1})X/\ell)`$ by (5). This contradicts the preceding lower bound for large enough $K$, since $`b t^{\eta_0}+t^{\eta_1}=o(t^\delta)`$. This proves the claim by induction.

Let $`a=\prod_{i=1}^b q_i`$. Each root of $`F_i`$ has at least $`q_i^{1/36}`$ distinct preimages in $`F_{i-1}`$ with the same $`q_i`$th power. Following $\alpha$ back through the cuts gives at least $a^{1/36}$ distinct roots $z$ of $G$ with $z^a=\alpha^a$. Indeed the successive ratios are roots of unity of pairwise coprime prime orders or one, so their product determines every ratio.

Finally use the [relative norm argument](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#testing-only-the-field-of-the-marked-unit). The selected primes are odd and no one divides another minus one. Thus $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^a)]$ divides $2\varphi(a)$ and is coprime to $a$, using the exponent gcd assumption. Combining the relative norm of $\alpha$ and $\alpha^a$ by Bézout yields a unit $\gamma\in\mathbb Q(\alpha^a)$ with $\gamma^a=\alpha^a$. Each irreducible factor contributing such roots contributes exactly its relative degree over $\mathbb Q(\alpha^a)$ of them. Its log measure is that degree times $H(\gamma)$ since the absolute logarithmic heights agree. Hence

~~~math
             H_G\ge a^{1/36}H(\gamma)
                     \ge a^{1/36} H_\parallel(\alpha).
~~~

Taking logs gives at least $b\ell/144$ for the log ratio, contrary to the hypothesis in (2). This proves the theorem. The cutoff on that ratio still permits the argument to miss units of extremely small log measure relative to the rate.
