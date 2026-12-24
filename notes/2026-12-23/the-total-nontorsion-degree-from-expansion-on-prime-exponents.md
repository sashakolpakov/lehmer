# The total nontorsion degree from expansion on prime exponents

## The bound for any collection of heights

For a monic polynomial $A$ of degree $`d_A`$ let $`t_W(A)`$ be the log volume of the coefficient vectors of the first $`W-d_A`$ shifts in the Hermitian norm. Write $`H_A=\ln M(A)`$ and $`t_W(A)=(W-d_A)H_A+E_A(W-d_A)`$. We use $`t_W(1)=0`$.

Let $G\in\mathbb Z[T]$ be monic of degree $1\le D\le W/2$, with $G(0)=\pm1$. Write $G=FC$, with $C$ its full cyclotomic part. Set

~~~math
              X=t_W(G),\qquad s=X/W,\qquad L=\ln(1/s).
~~~

For $h>0$ let $b(h)$ count the roots of $G$ of absolute logarithmic Weil height $h$, **including multiplicity**. Thus $`f=\deg F=\sum_h b(h)`$. For a root of a monic irreducible factor $P$, the height is $`H_P/d_P`$.

**Theorem.** For sufficiently small $s$ and every finite set of $r\ge1$ positive heights,

~~~math
      \boxed{\displaystyle
           \sum_{h\ \mathrm{listed}} b(h)
              \ll \frac{X s^{1/3}}{L}
                             \left(1+\frac{\ln r}{L}\right).}         \tag{1}
~~~

The constant is absolute. In particular $`f\ll_A Xs^{1/3}/L`$ if there are at most $s^{-A}$ distinct positive heights. The [single irreducible estimate](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) concerns the degree of one root. A height in (1) can contain many factors and arbitrarily many copies.

Here is a stronger assertion independent of $r$. Choose a sufficiently small absolute $c>0$ and set

~~~math
     Q=c Ls^{-2/3},\qquad \mathcal P=\{q\ \mathrm{prime}:Q\le q\le2Q\},
                  \qquad N=|\mathcal P|.
~~~

Then

~~~math
           \boxed{\displaystyle
             \sum_{y>0}\max_{q\in\mathcal P} b(y/q)
                       \ll N Xs^{1/3}/L .}                           \tag{2}
~~~

In both statements the sums are over finite supports. Indeed $D\ll X/L$ and $`H_G\le 2s`$. The latter follows from Jensen on the orthogonalized shifts. For the former use $2X\ge D\ln\lfloor W/D\rfloor$ from [disjoint consecutive power bases](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor), first to get $D\ll X$ and then the logarithmic factor.

To deduce (1), first restrict $b$ on the left of (2) to the listed heights. When $\ln r\le N^{3/4}$, the [expansion inequality (1)](expansion-of-height-sets-by-distinct-primes.md#expansion-of-height-sets-by-distinct-primes) bounds this sum below by a constant times $`N\sum_{\mathrm{listed}} b(h)/(1+\ln r/\ln N)`$, since $\ln(2+N/\ln(2r))\gg\ln N$. Here $N\asymp c s^{-2/3}$ and $\ln N\asymp L$ by the prime number theorem. For $\ln r>N^{3/4}$ use $f\le D\ll X/L$ and $s^{1/3}N^{3/4}/L\to\infty$.

## A matching at every place above the prime

For a prime $q$ form $`R_q`$ by [sorting the powered layers](sorting-the-powered-layers-through-all-cyclotomic-orders.md#iterating-the-sorting-operation) of $G$. First take all the $`q`$th powers, placing the multiplicities of the $q$ preimages of each point in decreasing order in columns $0,\ldots,q-1$. At stage $j$ multiply the roots of column $i$ by $`\zeta_{q^j}^i`$ for a chosen primitive $`q^j`$th root of unity and sort the multiplicities again at each position. Continue until only column zero remains, using [finite termination](the-cyclotomic-part-after-sorting-prime-rotations.md#the-multiplicities-at-each-step). Let $R$ denote the nontorsion part of $`R_q`$.

Fix a place above $q$ of a common finite Galois splitting field containing all rotations, and normalize its valuation by $v(q)=1$. There is a nonnegative matrix $M$ indexed by individual root copies of $F$ and $R$, with

~~~math
           \sum_z M_{zy}=1,\qquad \sum_y M_{zy}=1,\qquad
                         M_{zy}\le v(z-y).                           \tag{3}
~~~

Here $v(0)=+\infty$. In particular if we delete $a$ input copies and $b$ output copies in any way, the valuation of the resultant of the remaining polynomials is at least $f-a-b$. No invariance of the deletions under conjugation is required.

Work in the completion. For an input $x$ let $e(x)$ be the ramification index of $`\mathbb Q_q(x)`$ over $`\mathbb Q_q`$. For any unit $u$ write $[\bar u]$ for the unique root of unity of order prime to $q$ lifting its residue. It belongs to $`\mathbb Q_q(u)`$ by Hensel lifting. Hence

~~~math
                        v(x-[\bar x])\ge1/e(x).
~~~

First match the output copies bijectively to input copies so that a matched pair $y,x$ satisfies

~~~math
                          v(y-[\bar x]^q)\ge1/e(x).                    \tag{4}
~~~

Partition the input roots into classes whose ratios are roots of unity of $q$-power order. Powering and rotation keep different classes separate. Within one class sort just the inputs with $e(x)\le E$ for successive thresholds $E$. The resulting terminal multisets are nested, since each order statistic of the multiplicities is monotone and the same rotations are used throughout.

If the selected set is nonempty take a reference $`x_0`$ in it. The ratios to $`x_0`$ have residue one and valuation of the difference from one at least $1/E$. Write $q^j$ for their largest order. When $j\ge1$ we have $1/\varphi(q^j)\ge1/E$ by evaluating the cyclotomic polynomial at one, since all primitive $`q^j`$th roots have the same valuation of the difference from one. The selected outputs all lie in $`x_0^q\mu_{q^j}`$, where $`\mu_k`$ denotes the $`k`$th roots of unity. In fact all positions before stage $j$ lie in $`x_0^q\mu_{q^{j-1}}`$, so stage $j$ separates the columns completely. For $j=0$ a single input position gives just $`x_0^q`$ with its multiplicity. In either case the outputs have distance in valuation at least $1/E$ from $`[\bar x_0]^q`$. The number of new output copies at each threshold equals the number of new input copies. Matching these arbitrarily proves (4).

Let $\sigma$ lift Frobenius on the residue field, and let $I$ be inertia. For the pair in (4) send one unit of mass from column $y$ uniformly to the rows $\tau\sigma x$ for $\tau\in I$, preserving copy labels on repeated roots. These are rows of $F$ by Galois invariance of the root multiset. The orbit has size $e(x)$. Indeed its size is the index in $I$ of inertia over $`\mathbb Q_q(\sigma x)`$, so the assertion follows from multiplicativity of ramification indices. Every target row $z$ has residue $\bar x^q$ and $e(z)=e(x)$. Thus $v(z-y)\ge1/e(x)$, covering the entry. The matrix is an average of permutations between the two lists, proving (3). Summing the surviving entries proves the deletion assertion by the product formula for a resultant.

## Charging only new roots at each prime

Take the primes in (2) in any order and put $m=\lceil\sqrt N\rceil$. Begin with $A=G^m$. At the turn of $q$ put $`J=\gcd(A,R_q)`$, then replace $A$ by $`\mathop{\mathrm{lcm}}(A,R_q)`$. All polynomials are monic over algebraic integers. Let $`g_q`$ be the degree of the nontorsion part of $`R_q/J`$ and set $`Z=\sum_q g_q`$. Every output corresponding to an input of height $h$ has height $qh$. Hence

~~~math
                  \sum_{y>0}\max_q b(y/q)\le mf+Z .                  \tag{5}
~~~

Write $\langle\cdot\rangle$ for the mean over embeddings of the common Galois field. Just before the replacement we have

~~~math
  \left\langle\ln|\mathop{\mathrm{Res}}(A/J,R_q/J)|\right\rangle
               \ge \lfloor m/2\rfloor (g_q-2f/m)_+\,\ln q .           \tag{6}
~~~

To see this, assign to each distinct nontorsion input position $z$ its multiplicity $`a_z`$ in $F$. Delete all $`a_z`$ copies if $J$ has multiplicity greater than $`m a_z/2`$ there. There are at most $2f/m$ deletions since the total nontorsion degree of $J$ is at most $f$. The surviving polynomial to the power $\lfloor m/2\rfloor$ divides $A/J$ since $G^m\mid A$. On the other side retain the $`g_q`$ surviving nontorsion outputs. Apply (3) at every place above $q$. All other factors contribute nonnegative valuations, and the two quotients are coprime. Taking the absolute norm gives (6).

## Choosing the width from the actual degree increase

The [cyclotomic excess bound (2)](the-cyclotomic-part-after-sorting-prime-rotations.md#the-exact-excess) shows that the increase on torsion at each prime is at most $D/(q-1)$, since $C$ is already present. Use the common ambient width

~~~math
                     V=mD+Z+\lceil 2ND/Q\rceil .
~~~

This covers every lcm in the calculation. We have $V\le W$ for small $s$, since $Z\le Nf$ and $ND/W\ll s^{1/3}/L$. We keep $Z$ itself in the cost below.

At $`w_q=\lfloor W/q\rfloor`$ the sorting inequality gives

~~~math
               \langle t_{w_q}(R_q)\rangle\le X,\qquad
                  H_{R_q^\sigma}=qH_G\quad\text{for every }\sigma .
~~~

Indeed $`w_q/D\gg s^{-1/3}`$, and the proof of [the sorting inequality (1)](sorting-the-powered-layers-through-all-cyclotomic-orders.md#one-polynomial-for-a-prime) applies unchanged to torsion roots. All $D$ copies occur in the terminal column. The width $V$ can be larger than $`w_q`$. Use the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) on each embedded polynomial, from $`w_q-D`$ shifts to $W$ shifts. The quotient of logarithms is bounded absolutely since $`\ln((w_q-D)/D)\gg L`$ and $\ln q=O(L)$. By monotonicity of the excess,

~~~math
                 \langle t_V(R_q)\rangle\ll X+D+VQs .
~~~

The [finite power inequality (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) gives $`t_V(G^m)\le m^2(X+D/2)`$ since $V-mD\le W-D$. Sum the [volume comparison (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at the successive replacements and average. The running lcm terms telescope and the gcd costs are nonnegative. By (6),

~~~math
 \begin{aligned}
       m L Z &\ll N f L+m^2 X+N X+N V Qs
             \\ &\ll N X+N Qs Z .
 \end{aligned} \tag{7}
~~~

Here $fL\ll X$, $N/Q\ll1$, $mQs\ll L$, and rounding the width costs at most $O(NX)$. The implied constants can be taken absolute for each fixed $`0<c\le1`$ and sufficiently small $s$ depending on $c$. In fact $N\asymp c s^{-2/3}$, so

~~~math
                   \frac{NQs}{mL}\ll c^{3/2}.
~~~

Fixing $c$ sufficiently small absorbs the last term. Now $Z\ll N Xs^{1/3}/L$, and $mf$ satisfies the same bound by $f\le D$. This proves (2).

## The simultaneous degree bound at a finite multiplier

Take the [common polynomial at the original prime](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) for $p>2^{n-1}$ and $x$ of order at least $n$. Write $`S_n(x)`$ for the natural log of the number of binary subset sums of its first $n$ powers, $`u=S_n(x)/n`$, $\ell=\ln(1/u)$, $`T=2S_n(x)-S_{2n}(x)`$ and $`Y=S_n(x)-nH_G`$. For sufficiently small $u$ that construction gives

~~~math
             0\lt Y\ll T,\qquad D\ell\ll Y,\qquad E_G(n)\ll Y.
~~~

Take $W=\lceil Y/u\rceil$ so $2D\le W\le n$, using $Y\le nu$. Thus $`X=t_W(G)\ll Y`$ and $s\ll u$. Formula (1) gives, for any set of $r$ positive heights,

~~~math
        \boxed{\displaystyle
             \sum_{\mathrm{listed}} b(h)
               \ll \frac{T u^{1/3}}{\ell}
                         \left(1+\frac{\ln r}{\ell}\right).}         \tag{8}
~~~

This counts all the factors in these heights together, marked or unmarked. In particular if $u\le(\ln n)^{-\epsilon}$ for fixed $\epsilon>0$, **all** nontorsion factors together have degree $`O_\epsilon(Tu^{1/3}/\ell)`$. Indeed each distinct factor costs at least a constant times $(\ln\ln n/\ln n)^3$ in log measure by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), and $`H_G\le u`$. Thus $`\ln r=O_\epsilon(\ell)`$.

This argument places no restriction on substitutions, successive degree losses under powering, or intersections across primes. For the full polynomial the cyclotomic degree still needs separate control. A degree bound by itself does not supply a positive lower bound for $u$.
