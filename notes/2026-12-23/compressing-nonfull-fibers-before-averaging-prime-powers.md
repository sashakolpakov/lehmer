# Compressing nonfull fibers before averaging prime powers

For a prime $q$, call an irreducible polynomial full at $q$ if it is a polynomial in $X^q$. A nonfull factor can still have many roots with the same $`q`$th power. Many such factors can also have the same powered image. We replace their product by a polynomial with the **same powered list, including multiplicities**, on whose distinct roots powering by $q$ is injective. The cost is summed over an interval of primes using conditional entropy.

## Statement

Use $`d_F=\deg F`$, $`H_F=\ln M(F)`$, $`J_F(W)`$ for the log covolume of the first $W$ shifts less $`W H_F`$, and $`L_F=J_F(W)+d_F`$. Write $`h_B`$ for the least positive log measure of a unit of degree at most $B$. Use the [circle pairing and optimizer notation](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) at width $W$. Thus $`\mu_F`$ is the sum of Poisson measures at the folded roots, $`\nu_F`$ is the optimizing density, and $`f_q`$ is pushforward under multiplication by $q$.

Take $t$ sufficiently large and $`0<\delta<1/100`$ with $t^\delta\ge(\ln t)^{20}$. The parameter may vary with $t$. Assume

~~~math
 \begin{gathered}
    1\le D\le B,\qquad Dt^5\le W,\qquad \ln W\ll n,\qquad h_B\gg1/t,
    \\ 1\le K\le t^{2/3+\delta},\qquad
    t^{1/3+3\delta}\le Q\le t .
 \end{gathered}
~~~

Let $N$ be a monic integer polynomial with unit constant term, entirely nontorsion, with $`d_N\le D`$ and $`H_N\ll K/t`$. Write

~~~math
                   N=B_q U_q,\qquad B_q=E_q(X^q),
~~~

using all full factors at $q$ in $`B_q`$, with their multiplicities. Discard $O(Q t^{-2\delta}\ln t)$ primes from $[Q,1.1Q]$. For every retained $q$ there is an entirely nontorsion monic unit polynomial $`V_q`$ such that

~~~math
 \begin{gathered}
       d_{V_q}=d_{U_q},\qquad H_{V_q}=H_{U_q},\qquad
       (\mu_{V_q})_q=(\mu_{U_q})_q,
       \\ \text{the map }\beta\mapsto\beta^q
            \text{ is injective on the distinct roots of }V_q .
 \end{gathered}
~~~

For any subset $\mathcal P$ of the retained primes, put

~~~math
       Y=Q L_N+Q^3 D K/t+nDK\,t^{2\delta}\ln t/Q .
~~~

Then

~~~math
 \boxed{\displaystyle
      \sum_{q\in\mathcal P}L_{V_q}
       +\left\|\sum_{q\in\mathcal P}(\nu_{V_q})_q\right\|^2
                    \ll Y+Q^2/W .}                                  \tag{1}
~~~

Consequently for any real bounded test $f$ we have

~~~math
 \left|\sum_{q\in\mathcal P}\mathcal B((\mu_{U_q})_q,f)\right|
   \ll \|f\|\sqrt{Y+Q^2/W}+\|f\|_\infty QY/W .                       \tag{2}
~~~

The exclusions can be made simultaneously for $O(t^\delta)$ choices of $N$ at the cost of $o(Q/\ln Q)$ primes by taking the union. The remaining set still has order $Q/\ln Q$ by the prime number theorem.

For example, also assume

~~~math
 \begin{gathered}
       nK\le t^{1+\delta},\qquad D\le D_0t^\delta,\qquad D_0\ge1,
       \\ L_N\ll (X+D_0\sqrt K)t^\delta,\qquad
       X\ge D_0 t^{C\delta},\qquad QK/t\le t^{C\delta/2},\qquad C\ge20 .
 \end{gathered}
~~~

Then $Y+Q^2/W\ll Q^2 X t^{-9\delta}$. Indeed $\sqrt K/Q\le t^{-5\delta/2}$, $QDK/(tX)\le t^{-(C/2-1)\delta}$, and $nK/Q^3\le t^{-8\delta}$. In particular (2) gives $O(Xt^{-7\delta/2})$ for tests with $`\|f\|\ll t^\delta\sqrt X/Q`$ and $`\|f\|_\infty\ll W/Q^3`$.

## The choice in a single fiber

For an irreducible factor $F$ and any root $\alpha$ put

~~~math
         e_j(F)=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)] .
~~~

For a nonfull factor at $q$ the value $`e_q(F)`$ is less than $q$. Given $\theta=\alpha^q$, the relative norm $u$ of $\alpha$ to $\mathbb Q(\theta)$ satisfies $`u^q=\theta^{e_q(F)}`$. Bézout gives a unit $\beta\in\mathbb Q(\theta)$ with $\beta^q=\theta$. Since $\beta$ generates this field, its minimal polynomial has degree $`d_F/e_q(F)`$ and log measure $`H_F/e_q(F)`$. In particular

~~~math
                           e_q(F)\le H_F/h_B .                        \tag{3}
~~~

Group the irreducible factors $F$ of $`U_q`$ by the common minimal polynomial of their powered roots. Write $`m_F`$ for the multiplicity in $N$. Within each group, among the factors with $`e_q(F)=1`$, retain one with largest $`m_F`$, resolving ties once for the whole group. If none exist retain no factor. Let $`R_q`$ be the product of all removed factors with their multiplicities. Write $`U_q=T_q R_q`$.

In each group transfer the removed multiplicities to the retained factor. If none was retained, use the minimal polynomial of $\beta$ constructed above for one powered root of that group. The multiplicity to **add** there is

~~~math
                 \sum_{F\ \text{removed in the group}}m_F e_q(F).
~~~

Each powered root has exactly $`e_q(F)`$ preimages in $F$ by conjugacy. The added polynomial of the group has just one distinct preimage of each powered root. Let $`A_q`$ be the product of these additions, with only the added multiplicities, and put $`V_q=T_q A_q`$. The added product has the same degree, log measure and powered list as $`R_q`$. Indeed the absolute logarithmic heights are equal within each group. Folding the roots and then powering gives the same centers as powering and then folding. This proves the asserted properties of $`V_q`$.

## Summing the transfers

We claim

~~~math
          \sum_q H_{R_q}/h_B\ll K\ln t,\qquad
          \sum_q d_{R_q}\ll D\ln t,                                  \tag{4}
~~~

where the sums here run over the original prime interval. Use a graph on the distinct irreducible factors of $N$. Join factors in the same group at $q$ by edges labelled $q$. Include a loop at every nonfull factor with $`e_q(F)>1`$. Only labels from the prime interval are used.

For a connected component let $b$ be the product of its distinct labels, using $b=1$ for an isolated vertex without a loop. By [propagation of fullness and the norm bound (3)](many-distinct-factors-in-a-short-common-collision.md#the-primes-with-collisions-outside-full-substitutions), all its vertices are nonfull at all primes dividing $b$, and

~~~math
                           e_b(F)\le H_F/h_B .
~~~

In detail, along an edge of label $q$ there are roots of the two factors differing by a $`q`$th root of unity. For a different label $p$, adjoining that root of unity to the field of a $`p`$th power has degree dividing $q-1$, prime to $p$. A relative degree $p$ is preserved under this extension and hence holds at both ends if it holds at either. At a $p$ edge both ends are nonfull at $p$. The [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md) now gives $`e_b(F)\mid\varphi(b)`$, coprime to $b$ by the prime interval. The norm argument for (3) applies.

The roots of all the factors in the component have the same conjugacy class of $`b`$th powers. Fix a value $\theta$ in that class. The distinct roots over $\theta$ can be placed in a product of coordinate sets $`\prod_{q\mid b}\mu_q`$, where here $`\mu_q`$ denotes the group of $`q`$th roots of unity. Divide by a fixed $`b`$th root of $\theta$ and use the prime factorization of $b$. Two roots over $\theta$ have equal $`q`$th powers precisely when all coordinates other than $q$ agree.

Choose a random point $Z$ in this set of roots with weight $`m_F`$ per root in factor $F$. The total weight is

~~~math
          M=\sum_{F\ \text{in component}}m_F e_b(F)
                          \le H_N/h_B\ll K .
~~~

If a point in factor $F$ was removed at $q$, its conditional probability given the other coordinates is at most $1/2$. Indeed when $`e_q(F)>1`$ there is another point in its fiber with the same weight. Otherwise there is a retained point with at least that weight. Such a removal always has $q\mid b$. Thus with natural logarithms,

~~~math
 \sum_{q\mid b}\Pr(F(Z)\text{ removed at }q)\ln2
       \le\sum_{q\mid b}\mathsf H(Z_q\mid Z_{-q})
       \le\mathsf H(Z)\le\ln M.
~~~

Here $F(Z)$ denotes the factor containing the point, and $`Z_{-q}`$ all coordinates except $q$. The second inequality is the chain rule with conditioning on additional coordinates. Within the component $`d_F/e_b(F)`$ is constant, equal to the degree of $\theta$, and $`H_F/d_F`$ is constant by the height identity. Thus the conditional entropy estimate bounds the sum of the removed proportions for either degree or log measure by $O(\ln t)$ within each component. Multiplying by the component totals and adding proves (4).

Discard the primes with $`H_{R_q}/h_B>Kt^{2\delta}/Q`$. This gives the claimed exclusion count. At a retained prime the maximum root multiplicity in either $`R_q`$ or $`A_q`$ is at most $Kt^{2\delta}/Q$ because each factor costs at least $`h_B`$. Their degrees coincide. The [multiplicity estimate (4)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) and (4) yield

~~~math
       \sum_{q\in\mathcal P}(L_{R_q}+L_{A_q})
                    \ll nDK t^{2\delta}\ln t/Q .                     \tag{5}
~~~

In applying that estimate, $`H_{R_q}=H_{A_q}\le H_N\ll1`$. If $`Kt^{2\delta}/Q<1`$, both products are trivial at every retained prime.

## The middle layers

In any $`q`$th power fiber the distinct roots of $`U_q`$ number at most

~~~math
                 1+H_{R_q}/h_B\le 1+Kt^{2\delta}/Q\lt q/2
~~~

at a retained prime. Indeed the retained roots contribute at most one, and (3) bounds the others even with multiplicities. Sort the $q$ multiplicities in each power fiber of $N$ in decreasing order, including zeros. The polynomial formed from the $`j`$th multiplicities on the powered roots is exactly $`E_q`$ for every $`j>q/2`$. The full part contributes its multiplicity equally at all preimages and the other part affects fewer than half.

Apply the [interleaving estimate (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2W$. All layer degrees are at most $D$, the first layer log measure is at most $`q H_N`$, and [width comparison (7)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) gives $`J_N(2qW)\ll L_N`$. Consequently

~~~math
             q J_{E_q}(W)\ll L_N+q D H_N,\qquad
             L_{B_q}\ll L_N+q D H_N.                                 \tag{6}
~~~

For the second estimate use $`q d_{E_q}\le d_N`$ and split the shifts of $`E_q(X^q)`$ into the $q$ orthogonal residue lists. Each list has excess at most $`J_{E_q}(W)`$.

By [product comparison (10)](the-cost-of-all-substitutions-at-a-first-success.md#what-a-cancelling-factor-must-supply), removing the factors $`B_q,R_q`$ costs $`L_{T_q}\ll L_N+L_{B_q}+L_{R_q}`$. Adding $`A_q`$ gives $`L_{V_q}\ll L_{T_q}+L_{A_q}`$. For the latter inequality test $`\mu_{T_q}+\mu_{A_q}`$ against $`\nu_{V_q}`$. The upper potential errors total $`O(L_{T_q}+L_{A_q})`$ by the cap, and Cauchy–Schwarz absorbs half the squared norm in the variational expression. With (5)–(6) this gives

~~~math
                        \sum_{q\in\mathcal P}L_{V_q}\ll Y .          \tag{7}
~~~

## Common powered images at different primes

For distinct primes $q,r$ let $`I_{q,r}`$ count the pairs of roots of $`V_q,V_r`$ respectively with equal $`q`$th and $`r`$th powers, counting multiplicities. We claim

~~~math
                  \sum_{q\ne r\in\mathcal P} I_{q,r}\ll DK/Q .       \tag{8}
~~~

Count on the original $`U_q,U_r`$, which give exactly the same powered lists. Fix ordered irreducible factors $F,G$ of $N$. For $\alpha,\beta$ in these factors the equality $\alpha^q=\beta^r=\theta$ determines $q/r$ by the two positive absolute logarithmic heights. Thus at most one ordered pair of distinct primes works. Both factors are nonfull at the respective primes. By the norm argument for (3) there are both a $`q`$th and an $`r`$th root of $\theta$ in $\mathbb Q(\theta)$. Bézout supplies a $`(qr)`$th root in that field. This unit generates the field and has log measure $`H_G/(q e_r(G))`$, so

~~~math
                          e_r(G)\le H_G/(q h_B).
~~~

For fixed $\alpha$ there are at most this many partners in $G$. Sum $`m_F d_F m_G H_G/(Qh_B)`$ over ordered pairs of factors to prove (8).

Apply [powered correlations (2)–(3)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) to $`V_q,V_r`$. The nonidentity coincidence term on the diagonal vanishes by injectivity. The squared norm of the sum in (1) is therefore

~~~math
 \ll \sum_{q\in\mathcal P}L_{V_q}
    + Q^3 D K/t + \frac{Q^2 D}{W}\sum_{q\in\mathcal P}L_{V_q}
    + nDK/Q + Q^2/W .
~~~

This proves (1) by (7) and $W\ge Dt^5$. Finally use Cauchy–Schwarz on the optimizer pairing. Replacing a pushed optimizer by its root measure costs $`O(q\|f\|_\infty L_{V_q}/W)`$ in absolute value by the two potential bounds applied to the positive and negative parts of $f$. Equation (7) gives (2).
