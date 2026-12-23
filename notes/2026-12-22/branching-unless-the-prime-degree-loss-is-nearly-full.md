# Branching unless the prime degree loss is nearly full

Write $K=\mathbb Q(\gamma)$ for the field of a nontorsion unit whose minimal polynomial $P$ has exponent gcd one. Put

~~~math
 e_q=[K:\mathbb Q(\gamma^q)],\qquad
 \mathcal T=\{q\text{ prime}:e_q\ge q^{19/20}\}.
~~~

In the [ordinary prime-field experiment](branching-over-disjoint-lists-of-prime-strides.md#two-logarithms-in-the-number-of-related-factors) retain its notation $`n,p,x,S,R,\alpha,\gamma,h_0`$. The following bound uses only nearly full degree losses at individual primes, even when taking products of those primes causes additional degree losses.

~~~math
 \boxed{\displaystyle
          S\ll R\ln\big(2+|\mathcal T|+\ln(2+h_0)\big).}               \tag{1}
~~~

In particular the entire term $`|\mathcal T|`$ can be omitted when $`e_q<q^{19/20}`$ at all large primes, with a constant depending on the cutoff. Arbitrarily many torsion quotients of conjugates, including those of composite order, are allowed under this hypothesis. Every member of $\mathcal T$ occurs as an order of a quotient of two conjugates. We give a stronger local formulation below.

More generally $19/20$ can be replaced throughout by $1-\varepsilon$ for any fixed $`0<\varepsilon\le 1/20`$, with constants depending on $\varepsilon$.

We use two kinds of paths. At small fibres, a preliminary cut forces all branches that we need to change the prime. At large fibres we use rotations at the same prime. A resultant for the whole polynomial makes intermediate fibre sizes rare. We do not bound the number of nearly full losses in general, or the number of related factors, and (1) does not prove uniform exponential growth.

## Polynomial statement

Use the [notation and comparisons for a list of strides](branching-over-disjoint-lists-of-prime-strides.md#the-polynomial-statement). In particular $N$ is a positive integer, $t\to0$, $\ell=\ln(1/t)$, $X=Nt$, and $G$ is a monic integral polynomial with unit constant term divisible by $P$. For a monic divisor $F$ let $`d_F`$ denote its degree, $`H_F`$ its log Mahler measure, $`f_F(u)`$ the logarithm of the volume of its first $u$ shifts, and $`E_F(u)=f_F(u)-uH_F`$. Write $`E_F=E_F(N)`$ and $`L_F=\mathcal L_F(N)`$ for the [capped maximum](forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root). Assume with fixed implied constants

~~~math
 D=d_G\ll X/\ell,\qquad H_G\ll t,\qquad E_G\ll X,\qquad
 L_G-\Lambda\ll D,\qquad
 \Lambda=\min_{P\mid F\mid G} L_F.                                  \tag{2}
~~~

Let $h$ count the distinct irreducible factors of $G$ with a root $z$ satisfying $z^u=\gamma^v$ for some positive integers $u,v$.

**Theorem.** Put $Q=t^{-1/4}$. There are absolute $`c_*,\delta>0`$ such that

~~~math
 \boxed{\displaystyle
 \#\{q\in[Q,4Q]\text{ prime}:e_q\lt q^{19/20}\}\ge c_* Q/\ln Q,
 \qquad \ln(2+h)\le t^{-\delta}
 \quad\Longrightarrow\quad
                 D\ell\ll t^\delta X.}                              \tag{3}
~~~

One may take $`c_*`$ to be any sufficiently small fixed positive constant, with $\delta$ depending on that choice. To derive (1), use the [same summation over regular widths](branching-over-disjoint-lists-of-prime-strides.md#summation-at-the-original-multiplier), replacing the forbidden set there by $\mathcal T$. Indeed when $`|\mathcal T|+\ln(2+h_0)\le t^{-\delta}`$ the elementary prime count $\gg Q/\ln Q$ supplies (3). The pure substitution reduction to $\gamma$, (2) at those widths and $`h\le h_0`$ are unchanged.

## Two directions of a cut with coefficient one

For a list of $s\le t^{-0.16}$ primes $q\le4Q$ take inputs $`F_q\mid G`$ with $`L_{F_q}\ll X`$. As in the [forward cut](forward-decay-with-unequal-widths.md#widths-and-sorting), at each nonzero $y$ sort the multiplicities of all pairs $(q,z)$ with $z^q=y$, using the multiplicity of $z$ in $`F_q`$. Let $`V_i`$ have the $`i`$th largest multiplicity at each $y$, with zeros appended. At rank $j$ put

~~~math
                 R_q=\gcd(F_q,V_j(T^q)),\qquad B_q=F_q/R_q .
~~~

All polynomials use the monic sign. For any fixed $`0<A<B<1/4`$ there is a rank $t^{-A}\le j\le t^{-B}$ with

~~~math
        \sum_q(L_{R_q}+c E_{B_q})\le\sum_q L_{F_q}+O(t^\eta sX).     \tag{4}
~~~

There is also a possibly different rank in this interval with

~~~math
        \sum_q(L_{B_q}+c E_{R_q})\le\sum_q L_{F_q}+O(t^\eta sX).     \tag{5}
~~~

Here $c,\eta>0$ may depend on the fixed exponents. No mark is required. For all divisors $U\mid G$ we will use $`d_U\ell\ll E_U`$ and $`E_U\le L_U\le E_U+d_U/2`$ from [the width bounds (4)–(5)](forward-decay-with-unequal-widths.md#widths-and-sorting).

For (4) use the [dense side calculation](branching-over-disjoint-lists-of-prime-strides.md#retaining-the-dense-side-of-a-whole-list) at width $2sN$. Its input costs on the right before division by $1-\sqrt t$ are $`\sum_q L_{F_q}`$, since the test is made separately in each input. The only common upper bounds needed are $`d_{F_q}\le D`$, $`H_{F_q}\ll t`$, $`L_{F_q}\ll X`$. The errors $sD(4Q)/\lfloor N\sqrt t\rfloor$ are $O(t^{0.09})$. For clarity, with $`W_i=E_{V_i}(2sN)+d_{V_i}`$, $`Z=\sum_q E_{B_q}`$, that calculation uses

~~~math
 \sum_i W_i\ll sX,\qquad
 \sum_{i\lt j} W_i\ll Z+j W_j.
~~~

These follow for varying inputs directly from [sorting (6)](forward-decay-with-unequal-widths.md#widths-and-sorting) and the fact that the outputs of the $`B_q`$ are $`V_i/V_j`$ for $`i<j`$. The growth argument gives $`jW_j\ll\epsilon Z+O(t^\eta sX)`$ for any fixed sufficiently small $\epsilon>0$, since the sum of $1/j$ on this interval is $(B-A)\ell+O(1)$. This absorbs the cross term $`O(\sqrt{jW_j Z})`$ and proves (4).

To see (5), use the [interaction estimate just before (8)](forward-decay-with-unequal-widths.md#interaction-at-the-selected-rank), before comparing to a minimum. At each complete dyadic block $[2^a,2^{a+1})$ in the rank range choose $j$ with $`2^a W_j\le M_a`$, where

~~~math
 M_a=\sum_{2^a\le i<2^{a+1}}W_i,\qquad
 C_a=\sum_{r=0}^a 2^{-(a-r)/2}M_r,\qquad
 T_a=\sum_{i\ge2^{a+1}}W_i .
~~~

The [dyadic Cauchy bound](forward-decay-with-unequal-widths.md#quantitative-decay-of-the-tail) gives, with $\Gamma=sX$,

~~~math
 \sum_q(L_{B_q}+c_0 E_{R_q})\le
           \sum_q L_{F_q}+K C_a+O((t^{A/2}+\sqrt t)\Gamma).
~~~

Indeed the term $`O(\sqrt t\sum_q L_{B_q})`$ is first moved to the left, then one divides by $1-O(\sqrt t)$, using $`C_a\ll\Gamma`$. Also $`T_a\ll\sum_q E_{R_q}`$ by sorting the capped inputs. If $`K C_a\le(c_0/2)\sum_q E_{R_q}`$ at any such rank we are done. Otherwise $`T_a\ll C_a`$ throughout. The quantity $`T_a+C_a/2`$ decreases by at least a fixed positive multiple of $`C_a`$ from block $a-1$ to block $a$, by the two recurrences. It therefore decays geometrically on the complete blocks. There are $(B-A)\ell/\ln 2+O(1)$ of them and its initial value is $O(\Gamma)$. At the last block $`C_a\ll t^\eta\Gamma`$ for some $\eta>0$, proving (5). In particular a long iteration need not multiply the accumulated slack at each step.

## Intermediate fibres would give a large resultant

Write $\rho=1/400$. We argue by contradiction along inputs with $D\ell>t^\delta X$. Throughout, take $\delta$ sufficiently small compared with $\rho$ and with the finitely many positive error exponents from the cuts. Consider any $P\mid F\mid G$ satisfying

~~~math
              d_F\ge D/2,\qquad L_F-\Lambda=o(D\ell).               \tag{6}
~~~

In particular $`L_F\ll X`$. Let $`u_q`$ count the distinct roots of $F$ over $\gamma^q$ under the $`q`$th power map. We claim that fewer than $\lfloor t^{-0.16}\rfloor$ primes of $[Q,4Q]$ satisfy

~~~math
                       t^{-\rho}\le u_q\le Q t^\rho .               \tag{7}
~~~

For such a prime, apply (4) to $F$ alone at ranks from $t^{-\rho/3}$ to $t^{-2\rho/3}$. The retained $`R_q`$ contains $P$, so $`E_{B_q}=o(D\ell)`$ and $`d_{B_q}=o(D)`$. All but $o(D)$ labels of $F$, including multiplicity, are therefore over images with at least $t^{-\rho/3}$ distinct preimages in its support. Next apply (5) to $F$ alone at ranks from $Q t^{2\rho/3}$ to $Q t^{\rho/3}$. This time $`B_q`$ contains $P$, and $`d_{R_q}=o(D)`$. Each image has fewer than $Q t^{\rho/3}$ preimages in the support of this $`B_q`$.

The [quadratic multiplicity bound (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at width $N+D$ gives

~~~math
               R_2(F)=\sum_z\mathop{\mathrm{mult}}_F(z)^2
                        \le R_2(G)\ll X/\ell\ll D t^{-\delta}
~~~

where we used the assumed lower bound on $D$. There are at most $D/(Q t^{\rho/6})$ images with more than $Q t^{\rho/6}$ preimages in $F$. Over these images the second $`B_q`$ has at most $Dt^{\rho/6}$ distinct roots. By Cauchy their total multiplicity is $O(Dt^{\rho/12-\delta/2})=o(D)$. Including the discarded $`R_q`$ shows that at least $D/3$ labels of $F$ lie in fibres with support size between $t^{-\rho/3}$ and $Q t^{\rho/6}$. By Cauchy again they account for $\gg Dt^\delta$ distinct roots.

If (7) holds at $\lfloor t^{-0.16}\rfloor$ primes, dyadic pigeonholing now gives one size $I$ and a set of $s\gg t^{-0.16}/\ell$ of these primes, such that for each of them $\gg Dt^\delta/\ell$ distinct roots of $F$ lie in fibres of size in $[I,2I)$. Here $t^{-\rho/3}/2\le I\le Q t^{\rho/6}$. Use only these primes.

At each such $q$, let $`F_i`$ denote the $`i`$th powered layer of $F$ at this prime alone. There is an index $I/2\le i\le I$ with

~~~math
    f_{F_i}(\lceil N/q\rceil)\ll X/I,\qquad d_{F_i}\ll D/I,
                    \qquad R_2(F_i)\ll X/(I\ell).
~~~

Indeed the degrees and sums of squared multiplicities add to those of $F$ by sorting. Also the sum of these log volumes is $O(X)$ by [interleaving (7)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at common block width $2\lceil N/q\rceil$. All layer degrees are at most $D=o(N/q)$, and $`f_F(2q\lceil N/q\rceil)\ll X`$ by concavity, $`H_F\ll t`$ and $`E_F\le L_F\ll X`$. Average the three normalized quantities.

Write $`C_q=F_i(T^q)`$, $`C=\mathop{\mathrm{lcm}}_q C_q`$ and $U=sQ/I$. Substitution splits the shifts into $q$ orthogonal classes, and each root splits into $q$ roots. Thus

~~~math
   \sum_q f_{C_q}(N)\ll U X,\quad
   \sum_q d_{C_q}\ll U D,\quad R_2(C)\ll U X/\ell .                   \tag{8}
~~~

Put $M=\lceil t^{-2\delta}\sqrt U\rceil$, $J=\gcd(F^M,C)$. Since $U\ll t^{-0.41}$ and $(M+U)D=o(N)$, the common total width $N$ fits all least common multiples used here. With $`V_N(A)=f_A(N-d_A)`$ the [shift index and power inequalities (6), (8)](../2026-12-21/an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) give

~~~math
 \begin{aligned}
  \ln|\mathop{\mathrm{Res}}(F^M/J,C/J)|
        &\le V_N(F^M)+V_N(C)
        \\ &\le M^2(f_F(N)+d_F/2)+\sum_q V_N(C_q)
          \ll M^2 X.
 \end{aligned} \tag{9}
~~~

Here adjoining the $`C_q`$ successively costs at most the sum of their volumes in logarithms since the nonzero integer resultants have absolute value at least one.

Discard the roots of $F$ having multiplicity greater than $M/2$ in $C$. By (8) there are at most $`4R_2(C)/M^2\ll t^{4\delta}X/\ell\ll D t^{3\delta}`$ such roots. Every remaining root persists in $F^M/J$ with multiplicity at least $\lfloor M/2\rfloor$. For each prime of the chosen set, $\gg Dt^\delta/\ell$ of the selected roots still remain.

We describe the divisibility charged to a prime $q$. Group the selected images $y$ into Galois orbits. Each fibre with $`I\le r<2I`$ occupied points is incomplete since $2I=o(Q)$. It has a centre $\beta\in\mathbb Q(y)$ with $\beta^q=y$. Indeed one occupied point has degree $`a\le r<q`$ over $\mathbb Q(y)$, so taking its relative norm gives an element whose $`q`$th power is $y^a$. Now use Bézout. The points other than $\beta$ have form $`\beta\zeta_q^k`$, $k\ne0\bmod q$, with $`\zeta_q`$ a primitive $`q`$th root. All have degree $`b=[\mathbb Q(y,\zeta_q):\mathbb Q(y)]`$ over $\mathbb Q(y)$.

After also dropping the centres there remain $\gg Dt^\delta/\ell$ selected roots. Indeed before the multiplicity discard the centres represent at most $1/I$ of the selected roots. Keep the image orbits with a remaining noncentral occupied point. For each of these orbits choose one such point with minimal polynomial $A$. All missing noncentral points over the orbit belong to $`C_q`$, since $i\le I$, and hence to $C/J$ since they are absent from $F$. Their minimal polynomials $B$ and $A$ all have degree $b[\mathbb Q(y):\mathbb Q]$ and the same reduction modulo $q$. To see the latter, the polynomials obtained by raising all their roots to the $`q`$th power with multiplicity are each the minimal polynomial of $y$ to the power $b$. This operation preserves reduction by Frobenius.

Thus $`q^{d_B}`$ divides $`\mathop{\mathrm{Res}}(A,B)`$ by the [modular gcd bound](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#charging-the-degree-at-each-step). For each image orbit the total degree of these distinct missing factors is at least $(q-2I-1)[\mathbb Q(y):\mathbb Q]$. It is $\gg Q/I$ times the number of retained selected roots over that orbit. Different image orbits at the same prime use disjoint missing factors. Since $A^{\lfloor M/2\rfloor}\mid F^M/J$, adding the valuations over the primes gives

~~~math
 \ln|\mathop{\mathrm{Res}}(F^M/J,C/J)|
         \gg M s(Q/I) (D t^\delta/\ell)\ln Q
         \gg M U D t^\delta .
~~~

An irreducible missing at different primes may appear in these estimates at each of them, since the valuations are different. With (9) and $D\ell>t^\delta X$ we get $\sqrt U\ll t^{-4\delta}\ell$. This contradicts $U\ge s\gg t^{-0.16}/\ell$ for small enough $\delta$ and proves the claim.

## A list of small fibres

Suppose $F$ satisfies (6) and $m=\lfloor t^{-0.16}\rfloor$ distinct primes of the available interval have $`u_q<t^{-\rho}`$. Apply (5) to each prime separately, between ranks $t^{-2\rho}$ and $t^{-3\rho}$. Denote the sparse side by $`F_q`$. Then

~~~math
 P\mid F_q,\qquad L_{F_q}+cE_{F/F_q}\le L_F+O(t^\eta X),
 \qquad
         \#\{z:F_q(z)=0,\ z^q=y\}\lt t^{-3\rho}\quad\text{for all }y .
                                                                        \tag{10}
~~~

In particular $`d_F-d_{F_q}=o(D)`$ and $`L_{F_q}-\Lambda=o(D\ell)`$ uniformly.

Pool these $m$ inputs. Call $q$ bad if the number of incoming pairs at $\gamma^q$ is less than $t^{-0.04}$. As in the [pooled argument for losing the mark](branching-over-disjoint-lists-of-prime-strides.md#few-primes-can-lose-the-mark), there are fewer than $u=t^{0.02}m$ bad primes. Here are details for the varying inputs. If there are $s\ge u$ bad primes, keep just those inputs. Their marked outputs are absent at all ranks from $t^{-0.05}$ to $t^{-0.06}$. By (5) on this smaller list, at one such rank the total degree of the $`R_q`$ is $o(sD)$, since all the sparse sides retain $P$. But sorting these sparse sides gives fewer than $t^{-0.06}$ nonconstant outputs, each dividing the least common multiple of the first powered layers of $G$ at the $s$ primes. Its degree is $O(\sqrt{s}X/\ell)$ by the [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots), since $N/Q\gg\sqrt{s}X/\ell$ with ratio tending to infinity. Their total degree is therefore $O(t^{0.01}sX/\ell)=o(sD)$, whereas the input degrees sum to at least $(1/2-o(1))sD$. This contradicts preservation of the total degree.

Apply (4) on the full list at ranks between $t^{-0.02}$ and $t^{-0.03}$. At each good $q$ the dense side $`R_q`$ contains $P$. Add (10), omit the nonnegative bad contributions, and average over the good ones. At some such $q$, with $`F'=R_q`$,

~~~math
  P\mid F'\mid F,\qquad
            L_{F'}+c'\ell(d_F-d_{F'})\le L_F+O(t^{\eta'}X) .         \tag{11}
~~~

Here $\eta'>0$ may be decreased to $0.02$ and $c'>0$ uses the divisor degree bound twice. For every root $z$ of $F'$ there are at least $t^{-0.02}$ pairs $(r,y)$ in the list with $`F_r(y)=0`$ and $y^r=z^q$. Fewer than $t^{-3\rho}$ of them use $r=q$. Thus each $z$ has the identity option $(q,z)$ and a fixed other option with $r\ne q$, using a root of $F$.

## A large fibre and the effect of earlier rotations

At any available prime $q$ with $`u_q>Q t^\rho`$, apply (4) to $F$ alone between ranks $Q t^{3\rho}$ and $Q t^{2\rho}$. Its dense side $F'$ satisfies (11) and every root $z$ of $F'$ has at least $Q t^{3\rho}$ distinct choices $y$ in $F$ with $y^q=z^q$. This number exceeds $`e_q+1`$ for small $t$ because $`e_q<q^{19/20}\le 4 Q t^{5\rho}`$.

Consider a sequence of these steps at distinct primes from one dyadic interval $[Q',2Q')$, $Q'\ge Q$. Write $`M_0`$ for their product, $`E=\mathbb Q(\gamma^{M_0})`$ and $`K'=E(\mu_{M_0})`$, where $`\mu_j`$ denotes the $`j`$th roots of unity. The [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment) gives $\gamma\in K'$. The degree $[K':E]$ divides $`\prod_{q\mid M_0}(q-1)`$, which is coprime to $`M_0`$ since no two odd primes in this interval divide one another's predecessor. Using the norm to $E$ and Bézout as before gives

~~~math
             \gamma=\beta\prod_{q\mid M_0}\eta_q,
                \qquad \beta\in E,\quad\eta_q\in\mu_q .             \tag{12}
~~~

We will use primes selected so that, for a fixed small $\lambda>0$, the part of $q-1$ supported on primes $\le Q^\lambda$ is at most $Q^{1/100}$ and the remaining parts are pairwise coprime. For each prime with $`\eta_q\ne1`$ the orbit of $`\eta_q`$ under $`\mathop{\mathrm{Gal}}(K'/E)`$ has size at most

~~~math
                    Q^{1/100} e_q\ll Q^{0.96}=o(Q t^{3\rho}).         \tag{13}
~~~

Indeed the Galois group is a subgroup of $`\prod_{q\mid M_0}(\mathbb Z/q)^\times`$. Its projection to coordinate $q$ has small-prime part of order at most $Q^{1/100}$. The subgroup of this abelian group supported on the prime divisors of $q-1$ larger than $Q^\lambda$ acts only at $q$ and realizes the entire large-prime part of the projection. It fixes $\gamma^q$ by (12). Its action on $`\eta_q`$ is determined by its action on $\gamma$, so its image has size at most $`e_q`$. This proves (13) without a product formula for the field degrees.

Starting at $\gamma$, follow the steps backwards. At a node $`z=\beta\prod_r \xi_r`$ with $`\xi_r\in\mu_r`$ each unused coordinate still has $`\xi_r=\eta_r`$. At prime $q$ the available choices change only $`\xi_q`$. Choose the unchanged value and one outside the orbit of $`\eta_q`$. Such a choice exists by (13) when $`\eta_q\ne1`$, and the orbit of $1$ consists of a single point. Do this at every node. Two different paths have a first differing decision. At that coordinate their final values are in distinct orbits under $`\mathop{\mathrm{Gal}}(K'/E)`$. Their final roots cannot be conjugate over $\mathbb Q$, since any automorphism taking one to the other fixes their common $`M_0`$th power $`\gamma^{M_0}`$ and hence fixes $E$. It acts on $K'$ and preserves the prime components of the ratio to $\beta$ separately. In particular $b$ steps give at least $2^b$ distinct irreducible factors counted by $h$.

## Choosing the primes and the kind of path

First remove available primes whose predecessor has too large a part supported on small primes. To justify the cost, write $`v_l`$ for the exponent of a prime $l$. Then

~~~math
 \sum_{\substack{Q\le q\le4Q\\q\ {\rm prime}}}
       \ \sum_{\substack{l\le Q^\lambda\\l\ {\rm prime}}}
                   v_l(q-1)\ln l \ll \lambda Q+o(Q).
~~~

For $l^a\le\sqrt Q$ use [Brun–Titchmarsh](coprime-prime-strides-for-every-small-lift-on-a-density-one-set.md#proof) on $q\equiv1\bmod l^a$ and sum $O(Q\ln l/(\varphi(l^a)\ln Q))$. This is $O(\lambda Q)$ by $`\sum_{l\le Y}(\ln l)/l=O(\ln Y)`$ over primes, from the elementary Chebyshev upper bound by partial summation. For the remaining powers require divisibility by the first power above $\sqrt Q$. For each $l$ this costs $O(\sqrt Q)$ integers each contributing $O(\ln Q)$, giving $o(Q)$ when $`\lambda<1/4`$. Thus for $\lambda$ sufficiently small relative to $`c_*`$ there are still $\gg Q/\ln Q$ available primes satisfying the small-prime bound. Restrict to one dyadic half retaining this order of magnitude, omitting endpoints if necessary.

Choose $b=\lceil2t^{-\delta}\rceil$. In addition to the previous smallness requirements take $`\delta<\lambda/8`$ and $`3\delta<\eta'`$ for all the finitely many step exponents in (11). Start from $F=G$ and plan at most $2b$ steps. At any stage the sum of the inequalities (11) and $`L_F\ge\Lambda`$ give

~~~math
 L_F-\Lambda+c'\ell(D-d_F)\le O(D+b t^{\eta'}X)=o(D\ell).
~~~

Use the smallest of the step constants. This verifies (6) inductively.

While choosing large fibres, exclude the primes previously chosen and primes for which a prime $l>Q^\lambda$ dividing a previous predecessor also divides $q-1$. Each previous prime costs $`O_\lambda(Q^{1-\lambda})`$ exclusions by counting integers in arithmetic progressions, since a predecessor has $`O_\lambda(1)`$ such prime divisors. Even $b$ steps therefore leave $\gg Q/\ln Q$ available. Fewer than $m$ are intermediate by (7). If there is a large fibre, take one large step. Completion of $b$ such steps gives $h\ge2^b$ as above.

Otherwise at some stage there are at least $bm$ primes with $`u_q<t^{-\rho}`$, since $bm=o(Q/\ln Q)$. Fix $b$ disjoint lists of $m$ of them. Their marked fibres stay small on passing to divisors. Take one small-list step on each list. Follow just these last $b$ steps backwards from $\gamma$, choosing at each node either the identity or the fixed option changing the prime. If $z$ changes to $y$ with $y^r=z^q$, the absolute logarithmic height is multiplied by $q/r$. Since the lists are disjoint, the product of these fractions is in lowest terms, and its numerator records exactly the lists where the prime changed. Thus the $2^b$ decisions give distinct heights, as the starting height is positive. Each terminal root has a positive power equal to a positive power of $\gamma$ by composing the equalities. This again gives $h\ge 2^b$.

In both cases $\ln h\ge b\ln2>t^{-\delta}$, contradicting (3)'s hypothesis and completing the proof.

For the general exponent $1-\varepsilon$, take $\rho=\varepsilon/20$ and bound the small-prime part of $q-1$ by $Q^{\varepsilon/5}$, choosing $\lambda$ and then $\delta$ sufficiently small. The bound in (13) becomes $O(Q^{1-4\varepsilon/5})=o(Q t^{3\rho})$. All the rank intervals still have fixed positive exponent gaps, and $`3\rho<0.02`$ still holds.

## The cost of an exceptional interval

Return to the ordinary sums at a prime $p$ of bit length $n$. Fix $`0<\xi<1`$. There is a constant $`C_\xi`$ such that for every $Y\ge2$, outside a proportion

~~~math
                 O_\xi(e^{-(3-\xi)Y})+2^{-n+o(n)}                   \tag{14}
~~~

of these primes, **simultaneously** for all eligible multipliers with the lift and short prefix in (1),

~~~math
       S\le C_\xi R\ln\big(2+Y+\ln(2+h_0)\big).                      \tag{15}
~~~

Even at the exceptional primes, a violation of (15) forces a unit $\beta\in\mathbb Q(\gamma)$, differing from $\gamma$ by a root of unity, with

~~~math
   \frac{\deg\beta}{\deg\gamma}
        =\frac{H(\beta)}{H(\gamma)}
        \le e^{-(3-\xi)Y}.                                           \tag{16}
~~~

Here $H$ at a unit denotes the log Mahler measure of its minimal polynomial. In particular a violation at a large $Y$ forces a much smaller measure in the **same field**.

Take $\varepsilon>0$ sufficiently small in terms of $\xi$ in the general form of (3), and then $`c_*`$ sufficiently small. If the prime count in (3) holds throughout $Q\ge Y$, the [regular width summation](branching-over-disjoint-lists-of-prime-strides.md#summation-at-the-original-multiplier) gives (15). Indeed write $z=w/R$ there, and start applying (3) when $`z\ge C(2+Y+\ln(2+h_0))^A`$. The estimate $t\ll(1+\ln z)/z$ ensures both $Q=t^{-1/4}\ge Y$ and $`t^{-\delta}\ge\ln(2+h_0)`$ when $A,C$ are sufficiently large. The harmonic sum up to this threshold has the cost in (15), and the tail costs $O(R)$ by (3).

We may increase the threshold to require $Q$ sufficiently large in terms of $\xi$. Thus a violation supplies some $Q\ge Y$ at which the prime count fails. Write $\mathcal B$ for the primes in $[Q,4Q]$ with $`e_q\ge q^{1-\varepsilon}`$. By the prime number theorem, dropping at most $`c_* Q/\ln Q`$ primes from this interval leaves

~~~math
         \sum_{q\in\mathcal B}\ln e_q
          \ge (1-\varepsilon)\sum_{q\in\mathcal B}\ln q
          \ge (3-\xi/4)Q .
~~~

The [simultaneous removal of prime twists (6)](removing-prime-twists-at-the-first-drop.md#removing-all-remaining-prime-twists-simultaneously) applies because the exponent gcd of $P$ is one, hence $`e_q<q`$ for every prime. Its argument uses only this condition. It gives (16) with the stronger factor $`1/\prod_{q\in\mathcal B}e_q`$. The equality of ratios follows by taking all embeddings of the larger field, since twisting leaves the absolute values unchanged. In particular $Q\ll\ln n$ since $\deg\gamma\le n$.

Discard the [common discriminant exceptions](coprime-prime-strides-for-every-small-lift-on-a-density-one-set.md#proof), of proportion $2^{-n+o(n)}$. The polynomial $P$ has a root modulo $p$ by the lift, and $\mathbb Q(\gamma)$ has a place of residue degree one. Since $`e_q>1`$ for $q\in\mathcal B$, the relative norm argument puts a primitive $`q`$th root of unity in this field. Thus

~~~math
                  \prod_{q\in\mathcal B} q\mid p-1 .
~~~

For each integer $a=\lfloor Q\rfloor$ there are at most $\exp(O(a/\ln a))$ candidate sets $\mathcal B$ among the primes in $[a,4a+4]$. Each modulus $`b=\prod_{q\in\mathcal B}q`$ is at most $\exp(O(a))=n^{O(1)}$, with

~~~math
           \ln\varphi(b)=\sum_{q\in\mathcal B}\ln(q-1)
                        \ge\sum_{q\in\mathcal B}\ln e_q
                        \ge(3-\xi/4)a .
~~~

By the [Brun–Titchmarsh estimate](../2026-12-21/the-two-binary-minima-in-the-same-prime-cycle.md#how-many-primes-need-to-be-excluded) the proportion with $b\mid p-1$ is $O(1/\varphi(b))$ uniformly in this range. Summing over the candidate sets and all $a\ge\lfloor Y\rfloor$ proves (14). This count does not enumerate the possibly many choices of the multiplier.

For example, in any family with $`h_0`$ bounded, a ratio $S/R$ above $u$ requires an exceptional proportion at most $O(\exp(-\exp(cu)))+2^{-n+o(n)}$ for a fixed $c>0$ and sufficiently large $u$. This tail estimate still allows an unbounded number of related factors in the original problem.
