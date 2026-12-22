# A forest of prime strides and the first separating shift

## A finite alternative

Let $p$ be an $n$-bit prime, let $x$ have order at least $n$, and put

```math
 Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|Y|,\quad s=S/n,\quad L=\ln(1/s).
```

For each integer $w$ let $\sigma(w)$ be the minimum of $`w^{-1}\ln|Y_w|`$ using $w$ powers at a prime of **$`w^2`$ bits**, with the multiplier of order at least $w^2$. Use $a$ for any positive integer with $`|Y+2^aY|=|Y|^2`$.

**Theorem.** For sufficiently small $s$ at least one of the following holds, with absolute constants.

* Every separating shift satisfies $a\gg L s^{-1/3}$.
* At every integer $w\ge n\ln(2n)/L$ one has $\sigma(w)\ll s^{5/3}$.

In the second case we obtain a nontorsion unit of degree $\ll ns^{5/3}/L$ and log Mahler measure $\ll s^{5/3}$. In particular there is a purely finite test of the alternative at a single longer width. The power $5/3$ comes from counting **independent** collisions of prime powers. Several different irreducible factors, with repetitions and substitutions, can enter the same collision.

Here is a more precise version. Use the [cost and codimension notation](a-degree-bound-from-one-cut-across-all-powered-layers.md#a-condition-on-the-individual-lift) $`C_t(n),k_t(n)`$. Thus the cost is the minimum of log covolume plus $t$ times codimension over sublattices of the integral relations, and the codimension is taken at a greatest-rank minimizer. Write $F$ for the gcd of the minimizing rows at $u=\ln\sqrt2$, and $X=S-n\ln M(F)$, so $`0<X\le S`$ at small $s$. Either there is a unit as above with degree $\ll X s^{2/3}/L$, or

```math
       k_u(n)\ll Xs^{1/3}/L,\qquad
              a\gg\frac{S}{X}L s^{-1/3}.                            \tag{1}
```

The proof also applies to native readings at any nontorsion unit. We first prove a polynomial assertion allowing a specified root to be kept throughout the argument.

## Counting the prime labels

Take a monic integer polynomial $G$ of degree $D$ with unit constant term and a specified nontorsion root $\beta$. The minimal polynomial of $\beta$ has exponent gcd one. Put $h=\ln M(G)$. Let $\mathcal Q$ be a list of $m$ distinct odd primes in an interval $[Q,2Q)$, and $R$ their product. In particular $\gcd(R,\varphi(R))=1$.

We claim that either there is a nontorsion unit $\gamma$ with

```math
                 \deg\gamma\ll D/m,\qquad \ln M(\gamma)\ll h/m,       \tag{2}
```

or we can retain at least half the primes so that both properties below hold.

1. For distinct retained $q,r$, no $q$-th power of a nontorsion root is an $r$-th power of a nontorsion root.
2. At any retained $q$, a fiber of the $q$-th power map on distinct nontorsion roots is a singleton or consists of all $q$ preimages with equal multiplicity. The fiber of $\beta$ is a singleton.

Group the nontorsion roots $z$ according to the Galois orbit of $z^R$. In each group fix an output $y$ and write $K=\mathbb Q(y)$. The Galois group of the splitting field of $T^R-y$ over $K$ acts on the preimages by affine transformations of $\mathbb Z/R\mathbb Z$ after choosing a base point and a primitive $R$-th root of unity. Let $t$ be the order of its subgroup of translations. Thus every occupied translation coset is full with constant multiplicity. Let $`b_y`$ count the occupied cosets over this $y$.

For one preimage $z$ put $\xi=z^t$. Its orbit over $K$ has size $e$ dividing $\varphi(R)$ since translations fix it. With integers $u',v'$ satisfying $u'e+v'(R/t)=1$, put

```math
                 \gamma_y=N_{K(\xi)/K}(\xi)^{u'}y^{v'}.
```

Then $`\gamma_y^{R/t}=y`$. It is a nontorsion unit generating $K$, and its absolute logarithmic height is $t$ times that of $z$. Counting all conjugate outputs and ignoring repetitions gives

```math
   \sum_y b_y\deg\gamma_y\le D,\qquad
   \sum_y b_y\ln M(\gamma_y)\le h .                                   \tag{3}
```

Here there is one $y$ per group. Indeed one coset contributes $t[K:\mathbb Q]$ roots across the conjugate outputs, all of the same height. Thus if $`B=\sum_y b_y\ge m/8`$, averaging the sum of the two normalized costs gives (2).

Suppose $`B<m/8`$. There are at most $B$ distinct positive absolute heights of roots. Join two different such heights $`a_1,a_2`$ when $`q a_1=r a_2`$ for distinct primes of the list. Take a spanning forest and discard both labels of every forest edge. This discards at most $2B$ primes. For any other edge the ratio of its endpoints is the product of the ratios along the forest path. Unique factorization forces both prime labels to occur on that path. This proves property 1.

Within each group identify translation cosets with the coordinates modulo the primes dividing $R/t$. Join two occupied cosets when they differ in exactly one such coordinate. Select one edge for each distinct coordinate label. The selected edges form a forest since a coordinate changed just once cannot return to its original value around a cycle. Discard those labels in every group, losing at most $B$ primes. If two distinct preimages have equal $q$-th power they have equal $R$-th power. After conjugating to the chosen output, for $q\nmid t$ their cosets would differ only at the discarded coordinate $q$. For $q\mid t$ all $q$ preimages are translates, with equal multiplicities. If $\beta$ were in such a fiber, its conjugates would include that whole fiber. By conjugating again its minimal polynomial would be a polynomial in $T^q$, contrary to the exponent gcd. This proves property 2.

## The estimate at a specified root

For a monic integral $P$ with unit constant coefficient write $`d_P=\deg P`$, $`H_P=\ln M(P)`$ and $`E_P(v)`$ for the log Euclidean covolume of the first $v$ coefficient shifts minus $`vH_P`$. Use $`E_P=E_P(N)`$ at the width $N$ under consideration and $`V_N(P)=(N-d_P)H_P+E_P(N-d_P)`$. Use zero costs for $P=1$.

Keep $G,\beta,D,h$ as above. Suppose for a small $b>0$ and $\ell=\ln(1/b)$ that

```math
 h\le b,\qquad D+E_G\le Z_0\le Nb,\qquad
 V_N(G)+vD\le V_N(P)+v d_P\quad(P\mid G,\ P(\beta)=0)                \tag{4}
```

for some $v\ge0$. All divisors are monic. We show that either

```math
       D\ell\ll b^{1/3} Z_0
       \quad\text{or}\quad
       \deg\gamma\ll D b^{2/3},\qquad \ln M(\gamma)\ll h b^{2/3}       \tag{5}
```

for a nontorsion unit $\gamma$ in the second case.

By [the width comparison (4) and minimality bound (5)](a-degree-bound-from-one-cut-across-all-powered-layers.md#a-determinant-estimate), for divisors $P$ of $G$,

```math
  d_P\ell\ll E_P,\qquad E_P(w)\asymp E_P
       \quad(\lfloor N\sqrt b\rfloor\le w\le N/b^2),\qquad
  E_P(N-d_P)\ge E_G-O(Db)\quad\text{if }P(\beta)=0 .                  \tag{6}
```

The last assertion follows directly from (4) and concavity since $`DE_G/N\le Db`$. In particular $`D\ell\ll Z_0`$.

Take $Q=c\ell b^{-2/3}$ for a sufficiently small absolute $c>0$. Use the more populous of the two dyadic halves of $[Q,4Q)$, giving $m\asymp Q/\ell$ primes by the [prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). If (2) occurs it proves (5). Otherwise use the retained primes, renaming their number $m$. At each $q$ let $`G_{q,i}`$ have multiplicity at $y$ equal to the $i$-th largest multiplicity of the $q$ preimages of $y$ in $G$, including zeros. They are integral by Galois invariance. Let $U$ be the degree of the lcm of the first layers. Then

```math
                  U\ll\sqrt m\,Z_0/\ell,\qquad QU/N\ll1 .            \tag{7}
```

Indeed at $`N'=\lceil Z_0/b\rceil\le N`$ the log volume of the first $N'$ shifts is $`O(Z_0)`$. The [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives the first bound with $\min(N'/Q,U)$ on the left. Since $`\sqrt m\,Qb/\ell\ll c^{3/2}`$, choosing $c$ small excludes $N'/Q$ and proves both claims. Implicit constants from here onward may use this fixed $c$.

We will use the following sorting bound for arbitrary divisors $`P_q\mid G`$ on any subset of the retained primes. Sort all their powered layers together in decreasing multiplicity at each output, giving polynomials $`J_i`$. Then

```math
 \sum_i(E_{J_i}(2mN)+d_{J_i})\ll
            \sum_q E_{P_q}+m Z_0.                                    \tag{8}
```

This is [the sorting calculation (9)](a-degree-bound-from-one-cut-across-all-powered-layers.md#sorting-once-for-every-cutoff). Indeed interleaving at $4mN$ costs at most $`E_{P_q}(8qmN)+qD h`$ per prime and $8qm\le b^{-2}$. Sorting by gcd and lcm there costs at most $`U\sum_q qH_{P_q}\ll m Z_0`$ by (7) and $`\sqrt m\,Q b/\ell\ll1`$. Degrees sum to at most $mD$. For a single prime and no sorting we will also use $`\sum_i E_{G_{q,i}}\ll Z_0`$ by the same interleaving estimate.

## An interaction bound using the degree of the union

We give the error calculation because replacing the union degree in (7) by $mD$ could lose a power of $b$. Consider $M$ primes, either one or the full retained list. Write $`P_q=B_q R_q\mid G`$, with $`B_q(\beta)=0`$. Suppose the maps $z\mapsto z^q$ on the distinct roots of $`B_q`$ are injective with pairwise disjoint images across primes. Let $J$ be a common monic integral polynomial with unit constant term satisfying

```math
     R_q\mid J(T^q),\qquad \gcd(B_q,J(T^q)/R_q)=1,\qquad
                d_J\le D,\quad H_J\le4Qb .
```

Suppose $`W=E_J+d_J\ll Z_0`$ and $`E_{P_q}\ll Z_0`$. Put $`Z=\sum_q E_{B_q}`$. We claim

```math
 Z+c_0\sum_q E_{R_q}
      \le\sum_q E_{P_q}
        +O\left(MD+M\sqrt b\, Z_0+\sqrt{M Z_0 W}\right)               \tag{9}
```

with an absolute $`c_0>0`$.

Use [the variational estimates through (12)](a-degree-bound-from-one-cut-across-all-powered-layers.md#a-weighted-estimate-of-the-interaction) for the circle kernel $`V(x)=-\ln|2\sin\pi x|`$, its pairing $\mathcal B$, seminorm $`\|\cdot\|_V`$ and folded Poisson measures $`\mu_P`$. Give $`R_q`$ the shift count $\lfloor N\sqrt b\rfloor$ and $`B_q`$ the remaining count, with optimizing density $`\nu_q`$ for $`B_q`$ and potential error $`\delta_q\ll E_{B_q}/N`$ by (6). The sum $\rho$ of their pushforwards by multiplication by $q$ has mass at most $U$ and also at most $MD$. Its density is at most $2MN$.

The pushed potential satisfies $`V*\rho\le V*\mu_A+\sum_q q\delta_q`$ for the product $A$ of the powered $`B_q`$, retaining multiplicities. By disjointness it is their lcm. For $M=m$, (8) gives $`E_A(2MN)+d_A\ll Z+M Z_0`$. For $M=1$ this follows by interleaving without sorting. Integrating against $\rho$, the error costs $O(UQZ/N)=O(Z)$ by (7). The upper bound of the cited (12) thus gives

```math
  \|\rho\|_V^2\ll \|\rho\|_V\sqrt{Z+MZ_0}+Z+MZ_0,\qquad
                    \|\rho\|_V\ll\sqrt{Z+M Z_0}.
```

The lower bound of (12) at $J$ now gives

```math
  \sum_q\mathcal B(\nu_q,\mu_{J(T^q)})
       =\mathcal B(\rho,\mu_J)
        \ge -O\left(\sqrt{(Z+M Z_0)W}+MDW/N\right).
```

By the [folded resultant subtraction](the-global-binary-minima-agree-to-first-order.md#testing-the-common-layer), the pairing of $`\nu_q`$ against the measure of $`J(T^q)/R_q`$ is at most $`D H_J+4Qd_J(h+\delta_q)`$. Testing the variational formula for $`P_q`$ by the sum of the two optimizing densities gives

```math
 E_{P_q}+D/2\ge(1-\sqrt b)E_{B_q}
      +c_0 E_{R_q}+\mathcal B(\nu_q,\mu_{R_q})-D\delta_q .
```

Here concavity and (6) control the separate terms. The remaining cross term uses $`V*(\mu_{B_q}-\nu_q)\ge-\delta_q`$. Summing gives a total error on the right of the proposed (9), before simplification, of order

```math
     MD+\sqrt{(Z+M Z_0)W}
       +MDW/N+MQDb+(\sqrt b+QD/N)Z.
```

Since $Qb=o(1)$ and $QD/N=o(1)$, absorption first gives $`Z=O(M Z_0)`$. Thus $QD Z/N=O(MD)$ by $`Z_0\le Nb`$. This proves (9).

## Removing the full fibers and the roots of unity

For each retained $q$, the layers $`G_{q,2},\ldots,G_{q,q-1}`$ coincide. For nontorsion outputs this follows from property 2. For a root of unity of order divisible by $q$ the preimages all have the same order. For an order coprime to $q$ all but one preimage have the same order. Thus for $`J=G_{q,2}`$ we have $`E_J+d_J\ll Z_0/q`$ by interleaving and the sum of the degrees. Also $`H_J\le q h`$ by summing log measures over all layers. Set

```math
        F_q=G/\gcd(G,J(T^q)),\qquad
                    \Gamma=D+Z_0/\sqrt m .
```

The surviving roots power injectively, $\beta$ survives by property 2, and every remaining root of unity has order coprime to $q$. Apply (9) with one prime, $`P_q=G`$ and $`B_q=F_q`$. Coprimality follows by taking the gcd with all multiplicities. By (6),

```math
        E_{F_q}\le E_G+O(\Gamma),\qquad (D-d_{F_q})\ell\ll\Gamma .    \tag{10}
```

Write $`P_q^*`$ for the polynomial obtained by powering $`F_q`$ by $q$. Sort the $`P_q^*`$ and the $`F_q`$ separately, in descending multiplicity at each root. At every middle rank between $m/3$ and $2m/3$ the first polynomial is exactly the cyclotomic part of the second. Indeed the nontorsion powers are disjoint by property 1, while powering by $q$ permutes each surviving set of primitive roots of unity.

The first sorted list has total excess $`O(m Z_0)`$ by (8) and (10). Each polynomial $`T_i`$ in the second list still contains $\beta$ and divides $G$. By the [gcd and lcm volume inequality](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) at total width $N$, the sum of $`E_{T_i}(N-d_{T_i})`$ is at most $`\sum_q E_{F_q}+mDb`$. The linear terms at width $N$ cancel since products are preserved. Each fitting excess is at least $`E_G-O(Db)`$ by (6), and their total degree deficit is $O(m\Gamma/\ell)$ by product preservation. Thus at some middle rank we have polynomials $A,T$ with

```math
          E_A\ll Z_0,\qquad E_T\le E_G+O(\Gamma),\qquad
                        (D-d_T)\ell\ll\Gamma .
```

This uses averaging of the three nonnegative bounds, and concavity to restore the shift count $N$ at a cost $`O(DZ_0/N)`$ for $T$.

Put $`C_q=\gcd(T,F_q)`$. By the same volume inequality and (6) for the lcm, $`E_{C_q}\le E_G+O(\Gamma)`$. Also $`(D-d_{C_q})\ell\ll\Gamma`$. Write $`C_q=B_q R_q`$ with $`R_q`$ its entire cyclotomic part. Now $`B_q`$ may vary with $q$, but always contains $\beta$. Since $`R_q\mid A`$ and its orders are prime to $q$, $`R_q\mid A(T^q)`$. The quotient is coprime to $`B_q`$. Property 1 and injectivity on $`F_q`$ give disjoint images with no degree loss, so $`\sum_q d_{B_q}\le U`$. Apply (9) with $`P_q=C_q`$, $J=A$ and all $m$ primes. By (6) we get

```math
   \sum_q d_{R_q}\ell\ll\sum_q E_{R_q}\ll m\Gamma,\qquad
   mD\ell\ll m\Gamma+U\ell\ll mD+\sqrt m\, Z_0 .
```

Absorbing $mD$ proves (5).

## Returning to the finite counts

Apply the [passage to the original binary count](a-degree-bound-from-one-cut-across-all-powered-layers.md#passing-to-the-original-binary-count) at threshold $v=\sqrt s$. We detail the parameters. In the prime case take the exact lift there, which identifies the minimizing lattices through $u$. For the resulting unit $\alpha$ write its minimal polynomial as $P(T^r)$ with $r$ maximal. The relations split into the $r$ residue classes of positions at $\beta=\alpha^r$, whose minimal polynomial $P$ has exponent gcd one. The costs and codimensions through $u$ add over these classes. In class $i$ of length $`n_i`$ put $`X_i=C_{u,i}-n_i\ln M(F)\ge0`$, with $`\sum_i X_i\asymp X`$.

At threshold $v$ the last two consecutive equal codimensions in the upper half of that class, at $N,N+1$, give a polynomial $G$ of their common degree $`D_i`$ whose fitting multiples minimize the cost at $N$. In particular (4) holds for divisors retaining $\beta$. The estimates immediately before (16) of the cited argument give (4) with $`Z_0=C_1 X_i`$, $`b=C_2s`$, $v=\sqrt s$, and $`D_i L\ll X_i`$ for absolute constants $`C_1,C_2`$. Also $`k_u(n)\le k_v(n)\le\sum_i D_i`$ by monotonicity in each class.

If (5) gives a unit in even one class, it has degree $`\ll X_i s^{2/3}/L`$ and log measure $\ll s^{5/3}$. Otherwise summing (5) proves the codimension assertion of (1). For the shift bound one can project the digit cube directly. The [projected ball estimate](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-upper-bound) at the minimizing lattice for $v$, with $`k=k_v(n)`$, gives

```math
     \ln |Y+2^aY|\le C_v(n)+O\left(k\ln(en/k)+a k\right).
```

Indeed each input digit lies between zero and $1+2^a$. The index of the saturation handles any distinct readings with identical projection. By [the scalar bound (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) and Fourier inversion as in [the proof of (5)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#many-projected-values-near-any-admissible-mean), $`C_v(n)\le(1+o(1))S`$ in both cases. Indeed use auxiliary integer $\lfloor1/s\rfloor$ and compare the negative log peak of the fair bit sum to the log support. Since $k\ln(en/k)=O(Ss^{1/3})$, separation forces $ak\gg S$. This proves (1).

Finally a unit of degree $d$ and log measure $H$ has log support at width $w$ at most $wH+d\ln(6w)$. Cover its real embedding coordinates, using one pair of real coordinates per complex pair, by half-unit cubes in the box of radii $`w\max(1,|\sigma\gamma|)^w`$. Two different readings in one cube would have a nonzero integral difference of absolute norm below one. The [finite minimum theorem](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments) identifies $\sigma(w)$ with the native minimum at all sufficiently large widths. Since $L\le\ln(2n)$ and $\ln(6w)/w\ll L/n$ in the stated range, the unit alternative gives the asserted finite drop.

Neither the separation estimate nor the finite drop forces a positive lower bound for $s$ by itself.

## A summable bound with every dyadic index included

Suppose uniform exponential growth fails. At $n=2^j$ let $`s_j`$ now denote the minimum of $s$ at the **original** prime width $n$, and put $`L_j=\ln(1/s_j)`$. At each minimizing pair take $a$ to be the least positive shift with $`|Y+2^aY|\ge |Y|^{3/2}`$, taking $a=\infty$ if none exists. Let $`a_j`$ be the minimum over these pairs. We allow all positive shifts and require only this partial expansion.

For each $\eta>0$ we have

```math
    \boxed{\displaystyle
          \sum_{j\ \mathrm{large}}\frac{L_j^{1-\eta}}{a_j\ln j}
               <\infty .}                                             \tag{11}
```

In particular the sum with numerator one converges. The same conclusion holds if $`a_j`$ is instead the minimum number $a\ge1$ such that adding $2^a$ copies of $Y$ gives at least $`|Y|^{3/2}`$ distinct values, again taking the fastest minimizing pair. This version permits the full alphabet of digits from $0$ through $2^a$. We exclude no set of late indices.

To prove it, write $`b_j`$ for the least positive log measure of a unit through degree $2^j$, $`T_j=\ln(1/b_j)`$ and $`t_j=\lceil7\log_2 j\rceil`$. The [comparison at the original prime width](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices) gives

```math
      v_j=b_j\le s_j\le b_{j-t_j}+O(j^{-6})=u_j+O(j^{-6}),
         \qquad b_j\gg (\ln j/j)^3,\qquad b_j\to0 .
```

In particular $`L_j\ge T_{j-t_j}-o(1)`$. At any minimizing pair $`X/n\le s_j-v_j`$, since the gcd $F$ contains a nontorsion factor of degree below $n$. For the crude bound use [the repeated-sum estimate (1) and codimension estimate (3)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support). Increasing the cost threshold from $`u+L_j/2`$ by $`\ln(2^a+1)`$ costs at most $`O(aS/L_j)`$. Hence

```math
  \ln |(2^a+1)\cdot Y|\le S+O(S\ln L_j/L_j)+O(aS/L_j).
```

This sumset contains both sets being tested. Reaching $3S/2$ forces $`1/a_j\ll 1/L_j`$.

If $`v_j\ge u_j^{3/2}`$, the degree in the unit alternative is below $n$ and $`s_j^{5/3}=o(v_j)`$, so that alternative is impossible. Apply the projection estimate in the proof of (1) to the digits between zero and $`2^a+1`$. The error independent of $a$ is now $`O(Ss_j^{1/3})`$ and can be absorbed at the $3S/2$ crossing. This gives

```math
       \frac{L_j^{1-\eta}}{a_j}
         \ll_\eta (s_j-v_j)s_j^{-2/3}
         \ll u_j^{1/3}-v_j^{1/3}+j^{-2}.
```

For the final inequality factor the difference of cubes and use subadditivity of the cube root. If $`v_j<u_j^{3/2}`$, then $`T_j>(3/2)T_{j-t_j}`$, and the crude estimate gives

```math
       \frac{L_j^{1-\eta}}{a_j}
          \ll_\eta T_{j-t_j}^{-\eta}
          \ll_\eta T_{j-t_j}^{-\eta}-T_j^{-\eta}.
```

Both right sides sum after division by $\ln j$. Indeed each one-step decrease of either nonincreasing sequence $`b_j^{1/3},T_j^{-\eta}`$ appears in $O(\ln j)$ windows of comparable index. This proves (11), with tail from $J$ bounded by $`O_\eta(T_{J-t_J}^{-\eta})`$.

For example, with $r^\infty=0$, the positive series

```math
             P(r)=\sum_{j\ \mathrm{large}}
                      \frac{L_j^{1-\eta}}{\ln j}\,r^{a_j}
```

then has finite integral against $dr/r$ on $(0,1)$, and $(1-r)P(r)\to0$ by dominated convergence since $(1-r)r^a\le1/a$. A divergent integral would prove uniform growth. The argument gives no such divergence.
