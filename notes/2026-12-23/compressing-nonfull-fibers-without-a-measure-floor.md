# Compressing nonfull fibers without a measure floor

In the [first compression estimate](compressing-nonfull-fibers-before-averaging-prime-powers.md), a bound on the total log measure guaranteed that more than half the preimages in a nonfull fiber had zero multiplicity. A dense fiber can be handled as well. After its largest eligible multiplicity is retained, the **middle layers of the removed factors pay for the difference** between the middle layers of the original product and the full substitutions.

## A bound for an arbitrary list of primes

Let $N$ be a nonconstant monic integer polynomial with unit constant term, all of whose roots are nontorsion. Put $`d_F=\deg F`$, $`H_F=\ln M(F)`$, $`D=d_N`$ and $`H=H_N`$. Write $`h_D`$ for the least positive log measure of an algebraic unit through degree $D$. Put

~~~math
                            M=H/h_D\ge1 .
~~~

There is no assumed lower bound on $`h_D`$ and no size restriction on $M$ relative to the primes. One can replace $`h_D`$ in (1)–(8) by any smaller positive value, for example $`h_B`$ when $D\le B$.

Let $Q$ be sufficiently large, let $\mathcal P$ be any set of $m\ge1$ primes in $[Q,2Q]$, and take an integer width $W\ge D(2Q)^5$. Use $n\ge\ln W$. Write

~~~math
                   L_F=J_F(W)+d_F,
~~~

where $`J_F(W)`$ is the log covolume of the first $W$ coefficient shifts of $F$ minus $`WH_F`$. An irreducible is full at $q$ if it is a polynomial in $X^q$. Write

~~~math
                        N=E_q(X^q)U_q
~~~

with all factors full at $q$ in the first term, and all other factors in $`U_q`$. Multiplicities are included.

Use the [circle pairing and powered correlation estimates (2)–(4)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences). The measure $`\mu_F`$ is the sum of Poisson measures at the folded roots of $F$. Its optimizing density at width $W$ is $`\nu_F`$. For a measure $f$ write $`f_q`$ for pushforward under multiplication by $q$ on the circle in turns. The pairing $\mathcal B$ uses the kernel $`-\ln|1-e^{2\pi i x}|`$, and $`\|f\|^2=\mathcal B(f,f)`$.

Fix $`0<\eta<1`$. After discarding at most $\eta m$ primes, call the remaining set $\mathcal P'$. There are monic integer unit polynomials $`V_q`$ such that

~~~math
       (\mu_{V_q})_q=(\mu_{U_q})_q,\qquad
       d_{V_q}=d_{U_q},\qquad H_{V_q}=H_{U_q},
~~~

and powering by $q$ is injective on the distinct roots of $`V_q`$. Define

~~~math
          Y=m L_N+m^2 QD H+
                     \frac{n D M\ln^2(2M)}{\eta m}
                            +\frac{m^2}{W}.
~~~

For **every partition** of $\mathcal P'$ or of any subset of it into sets $I$,

~~~math
  \boxed{\displaystyle
      \sum_{q\in\mathcal P'} L_{V_q}
       +\sum_I\left\|\sum_{q\in I}(\nu_{V_q})_q\right\|^2
                                    \ll Y .}                        \tag{1}
~~~

Consequently, for a bounded real test $f$ and any subset $\mathcal A\subseteq\mathcal P'$,

~~~math
 \left|\sum_{q\in\mathcal A}\mathcal B((\mu_{U_q})_q,f)\right|
          \ll \sqrt Y\|f\|+\frac{QY}{W}\|f\|_\infty .                \tag{2}
~~~

All constants are absolute. Constant unit polynomials have zero costs and zero measures.

## The transfer in each fiber

For an irreducible factor $F$ of multiplicity $`m_F`$ in $N$, and a root $\alpha$ of $F$, write $`e_j(F)=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]`$. If $`\gcd(e_j(F),j)=1`$ there is a $`j`$th root of $\theta=\alpha^j$ in $\mathbb Q(\theta)$. Indeed the relative norm of $\alpha$ raised to $j$ is $`\theta^{e_j(F)}`$, so Bézout applies. This root is a unit generating the field. Its log measure is $`H_F/e_j(F)`$, since it has the same absolute logarithmic height as $\alpha$. In particular $`e_j(F)\le H_F/h_D`$. This applies to every factor of $`U_q`$ at $j=q$, since $`e_q(F)<q`$ by nonfullness.

Group the irreducibles of $`U_q`$ by the common minimal polynomial of their powered roots. In each group retain one factor of largest multiplicity among those with $`e_q=1`$. Retain none if there are no such factors. Let $`R_q`$ consist of the removed factors with multiplicities and write $`U_q=T_q R_q`$. For each removed $F$ add $`m_F e_q(F)`$ copies of the retained factor, or of the minimal polynomial of the root constructed above if there is no retained factor. In the latter case use the same replacement for the whole group. Call the added product $`A_q`$ and put $`V_q=T_q A_q`$.

By conjugacy each powered root in a group has $`e_q(F)`$ preimages in $F$. In the replacement it has just one distinct preimage. Hence $`R_q`$ and $`A_q`$ have the same powered list including multiplicities, the same degree and the same log measure. Folding commutes with powering. This proves the asserted properties of $`V_q`$.

We recall the entropy estimate on these transfers,

~~~math
                   \sum_q d_{R_q}\ll D\ln(2M),\qquad
                   \sum_q H_{R_q}/h_D\ll M\ln(2M).                 \tag{3}
~~~

Here the sums include the original list. Join distinct factors in a common group at $q$ by edges labelled $q$, with a loop on each factor with $`1<e_q<q`$. In a connected component let $b$ be the product of the distinct labels, or one if there are none. Every vertex is nonfull at all the labels of its component. To see this, along an edge labelled $q$ take roots differing by a $`q`$th root of unity. For $p\ne q$ in the interval, adjoining that root of unity to the field of a $`p`$th power has degree dividing $q-1$, prime to $p$ by parity and size. A relative degree $p$ therefore persists under the extension and holds at one end if and only if it holds at the other. Both ends of an edge labelled $p$ are nonfull there.

By [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md), $`e_b(F)`$ divides $\varphi(b)$, coprime to $b$. Thus $`e_b(F)\le H_F/h_D`$. All the $`b`$th powers in the component form one conjugacy class. Fix one such value $\theta$ and give every distinct root over it weight $`m_F`$ in its factor $F$. There is total weight $`\sum_F m_F e_b(F)\le M`$. These roots identify with a subset of the product of the groups of $`q`$th roots of unity for $q\mid b$, by dividing by a fixed $`b`$th root of $\theta$. In this product equal $`q`$th powers mean that all coordinates except $q$ agree.

Choose a point $Z$ with probability proportional to its weight. A point removed at $q$ has conditional probability at most $1/2$ given the other coordinates. There is either another preimage in its own factor, or a retained point of at least its weight. A removal always gives a label of the component. By the entropy chain rule,

~~~math
       (\ln2)\sum_{q\mid b}\Pr(Z\text{ removed at }q)
          \le \sum_{q\mid b}\mathsf H(Z_q\mid Z_{-q})
          \le\mathsf H(Z)\le\ln M .
~~~

The ratios $`d_F/e_b(F)`$ and $`H_F/d_F`$ are constant on this component. Thus removed probability equals the proportion of degree removed and also the proportion of log measure removed. Sum over components to get (3).

## Dense fibers and middle layers

For a polynomial $F$ let $`F_{q,j}`$ be the polynomial obtained by putting at each powered root the $`j`$th largest multiplicity among its $q$ preimages, using zeros as needed. These polynomials are integral by Galois invariance. We have

~~~math
          \sum_{j=1}^q d_{F_{q,j}}=d_F,\qquad
          \sum_{j=1}^q H_{F_{q,j}}=qH_F .
~~~

At each powered root the full part contributes equally at all preimages, giving

~~~math
                N_{q,j}=E_q (U_q)_{q,j}.
~~~

At most one preimage has positive multiplicity in $`T_q`$. Increasing just one of $q$ numbers can move the $`j`$th largest value to at most the previous $`(j-1)`$st largest for $j\ge2$. Thus $`(U_q)_{q,j}`$ divides $`(R_q)_{q,j-1}`$. For $`j>q/2`$ this gives

~~~math
          q\,d_{(U_q)_{q,j}}\le 3d_{R_q},\qquad
             H_{(U_q)_{q,j}}\le 3H_{R_q}.                            \tag{4}
~~~

This uses $j-1\ge q/3$ and the decrease of layer degrees and log measures. No bound on the number of occupied preimages is needed.

For any nontorsion product $F$ of degree at most $D$, every root multiplicity is at most $`H_F/h_D`$. The [multiplicity bound (4)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) yields

~~~math
                      L_F\ll n d_F H_F/h_D .
~~~

Indeed $`h_D\le1`$ by using the golden ratio and $D\ge2$. The proof of that bound uses only the cap, the nonzero integer product of differences and $\ln W\le n$. By (4),

~~~math
     L_{R_q}+L_{A_q}+qL_{(U_q)_{q,j}}\ll n d_{R_q}H_{R_q}/h_D
                        \qquad (j>q/2).                             \tag{5}
~~~

Apply [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at row length $2W$. The first layer has log measure at most $qH$. Width comparison and $W\ge D(2Q)^5$ imply

~~~math
              \sum_j L_{N_{q,j}}\ll L_N+qD H .
~~~

Choose $`j>q/2`$ of least cost there. By [product comparison (10)](the-cost-of-all-substitutions-at-a-first-success.md#what-a-cancelling-factor-must-supply), $`L_{E_q}\ll L_{N_{q,j}}+L_{(U_q)_{q,j}}`$. Also $`L_{E_q(X^q)}\le qL_{E_q}`$ by splitting the coefficient shifts into the orthogonal residue lists. Therefore

~~~math
      L_{E_q(X^q)}\ll L_N+qD H+n d_{R_q}H_{R_q}/h_D .                \tag{6}
~~~

Remove $`E_q(X^q)`$ and $`R_q`$ by product comparison to bound $`L_{T_q}`$. To bound $`L_{V_q}`$ after adding $`A_q`$, test $`\mu_{T_q}+\mu_{A_q}`$ against $`\nu_{V_q}`$. The upper potential errors are $`O(L_{T_q}+L_{A_q})`$ by the cap, and the optimizer pairing is bounded by Cauchy–Schwarz in the variational formula. Hence

~~~math
      L_{V_q}\ll L_N+qD H+n d_{R_q}H_{R_q}/h_D .                    \tag{7}
~~~

Discard the primes with $`H_{R_q}/h_D`$ larger than a sufficiently large constant times $M\ln(2M)/(\eta m)$. By (3) this discards at most $\eta m$ primes, and (7) gives $`\sum_{q\in\mathcal P'} L_{V_q}\ll Y`$.

## Different powers

For $q\ne r$ in $\mathcal P'$, count the common powered roots of $`V_q,V_r`$ with multiplicities, using the original powered lists of $`U_q,U_r`$. For a fixed pair of irreducibles $F,G$ of $N$, an equality $\alpha^q=\beta^r=\theta$ between their roots determines the ratio $q/r$ by the two positive absolute logarithmic heights. At most one ordered pair of distinct primes works. When the factors belong to $`U_q,U_r`$, the norm argument gives both a $`q`$th root and an $`r`$th root of $\theta$ in $\mathbb Q(\theta)$. Thus this field contains a $`(qr)`$th root, a unit generating it with log measure $`H_G/(q e_r(G))`$. For fixed $\alpha$ there are at most $`e_r(G)\le H_G/(qh_D)`$ partners in $G$. The total number of common pairs over the distinct primes is at most

~~~math
                  \sum_{F,G}\frac{m_F d_F m_G H_G}{Qh_D}=DM/Q .     \tag{8}
~~~

Apply [powered correlations (2)–(3)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences), with scale parameter $2Q$. On the diagonal the nonidentity coincidence term is zero. The sum of the squared norms in (1) is therefore at most a constant times

~~~math
        \sum_{q\in\mathcal P'} L_{V_q}
            +m^2QD H + \frac{mQD}{W}\sum_{q\in\mathcal P'} L_{V_q}
            +nDM/Q+m^2/W .
~~~

This works for every partition since the upper costs of the cross terms are nonnegative. As $m\le2Q$ this proves (1). Finally for a bounded test $f$, replacing the pushed optimizer by the root measure costs $`O(q\|f\|_\infty L_{V_q}/W)`$ by the potential bounds on the positive and negative parts of $f$. Summing and applying Cauchy–Schwarz proves (2).

## A scale allowing large increases in the passing stride

Suppose $1\le K\le t$ and

~~~math
      H\ll K/t,\qquad h_D\gg1/t,\qquad n\gg t^{1/3},\qquad
      Q=t^{1/3},\qquad m\gg Q/\ln t.
~~~

Take a fixed $\eta\in(0,1/2)$. Then (1) holds with

~~~math
             \frac{Y}{Q^2}\ll \frac{L_N}{Q}
                     + \frac{n D K}{t}\ln^3(2t)+\frac1W .           \tag{9}
~~~

Indeed $M\ll K$, $Q^3=t$, and $m^2 Q D H\ll DK\ll n D K/Q$.

Now use the actual minimum $`h_D`$ through degree $D$. For $`h_D`$ tending to zero and $H\ll1$, set $`\tau=1/h_D`$ and choose $Q=\tau^{1/3}$, still requiring $W\ge D(2Q)^5$ and $m\gg Q/\ln\tau$. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) applied to a unit attaining $`h_D`$ gives $n\ge\ln D\gg\tau^{1/3}$. Taking $t=\tau$ and $K=\min(M,\tau)$ in (9) gives

~~~math
             \frac{Y}{Q^2}\ll \frac{L_N}{Q}
                    + n D H\ln^3(2\tau)+\frac1W .
~~~

The last bound also holds for a smaller positive value in place of $`h_D`$ if one assumes $`n\gg\tau^{1/3}`$ separately. The estimate concerns the nonfull part of the test. The contributions from full substitutions and the other factors of a fitted multiple must still be bounded separately.
