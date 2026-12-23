# Many distinct factors in a short common collision

Take a success of the [fixed-cutoff test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md) with $t$ strides at width $B$. Use the notation of [prime powers in the extra factors](prime-powers-forced-in-a-short-common-collision.md#the-restriction). The lifted irreducible polynomial $P$ has degree $d$, logarithmic Mahler measure $H$ and no root of unity as quotient of two distinct roots. Write

~~~math
 Q=\prod_{i=1}^t P(X^i),\qquad G=QR,\qquad R=NC
~~~

for the gcd of the minimizing lattice there, with all cyclotomic factors of $R$ in $C$. Write $`H_N=\ln M(N)`$. Let $M$ be the number of **distinct** monic irreducible factors of $N$. Put $`H_N=\ln M(N)`$. We impose no restrictions on their multiplicities or on coincidences between powers of their roots.

For a unit polynomial $F$, let $`J_F(v)`$ be the log covolume of the first $v$ coefficient shifts less $v\ln M(F)$, where $M(F)$ denotes Mahler measure. Let $`h_B`$ be the least positive log measure of an algebraic unit through degree $B$. Set

~~~math
         w=Bt^9,\qquad W=Bt^{11},\qquad X=t^2 J_P(w).
~~~

**Theorem.** Fix $`0<\gamma<\eta\le 1`$. For sufficiently large $t$,

~~~math
 \boxed{\displaystyle
          X\ge Bt^\eta
       \quad\Longrightarrow\quad
          M\ln\frac{2H_N}{M h_B}\ge t^\gamma .}                                  \tag{1}
~~~

Take the left side of the conclusion to be zero when $M=0$. Since $`M\le H_N/h_B`$, the conclusion also implies $`H_N/h_B\gg t^\gamma`$ by boundedness of $x\ln(2/x)$ for $`0<x\le1`$.

In particular if $B=O(dt^2)$ and $t\ge(\ln B)^\epsilon$ for any fixed $\epsilon>0$, then $M\ge t^{1/3-o(1)}$. Indeed $X\gg dt^2 H^{-1/3}\ln t$ and $`tH<(\ln2)/150`$ by [the first-success estimate](the-cost-of-all-substitutions-at-a-first-success.md#the-restriction-on-an-extra-factor). Also $`\ln(2/h_B)=O(\ln\ln B)`$ by the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md).

The issue with applying the earlier prime test directly is that one factor of the form $`F_0(X^m)`$ could lose degree at every tested prime. We delete entire groups of such factors. A decrease in a quadratic energy pays for their collective effect, including the cyclotomic adjustments.

## The primes with collisions outside full substitutions

Write $`e_j(\beta)=[\mathbb Q(\beta):\mathbb Q(\beta^j)]`$. Call an irreducible factor **full at $p$** if it has the form $`F_0(X^p)`$, equivalently $`e_p(\beta)=p`$ for any root $\beta$. Indeed in case of equality the minimal polynomial of $\beta^p$ after substitution has exactly the required degree.

In a dyadic interval $[K,2K]$ with $K>2$, at most

~~~math
                          M+M\log_2\frac{H_N}{M h_B}                             \tag{2}
~~~

primes $q$ have two distinct roots of $N$ with equal $`q`$th powers, both in factors which are not full at $q$.

For each such prime draw just one edge between the corresponding factors, labelled by $q$. Loops and parallel edges are allowed. Along a $q$ edge fullness at every other prime $p$ in the interval is preserved. Indeed for representatives $\beta,\beta'$ with $\beta'/\beta$ a primitive $`q`$th root, put $E=\mathbb Q(\beta^p,(\beta')^p)$. This is the compositum of $\mathbb Q(\beta^p)$ with the $`q`$th cyclotomic field, of relative degree dividing $q-1$ and hence prime to $p$ by size and parity. Thus $`e_p(\beta)=p`$ implies $[E(\beta):E]=p$ and the same holds for $\beta'$ because $E(\beta')=E(\beta)$. Along a $p$ edge both ends are nonfull by construction.

In a connected component let $L$ be the product of the edge labels. All its factors are nonfull at every prime of $L$. The $`L`$th powers of the roots of each factor form the same conjugacy class. Fix one value $\theta$ in it. Write $`H_F=\ln M(F)`$ for the log measure of each factor. For each root $\beta$ of $F$ above $\theta$, the [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md) gives

~~~math
 e_L(\beta)\mid\varphi(L),\qquad (e_L(\beta),L)=1,\qquad
                           e_L(\beta)\le H_F/h_B .                 \tag{3}
~~~

For the first use coprimality of $L$ with the exponent gcd, and for the second the same size and parity argument. For the third take the relative norm of $\beta$ to $\mathbb Q(\theta)$. Its $`L`$th power is $`\theta^{e_L(\beta)}`$. By Bézout there is an $`L`$th root $\xi$ of $\theta$ in $\mathbb Q(\theta)$. It generates that field, so its log measure equals that of $\beta$ divided by $`e_L(\beta)`$, proving the estimate.

Choose a spanning tree, a base vertex and one root $\beta$ over $\theta$ at that vertex. Every walk from it can be lifted starting at $\beta$, taking each step by multiplication by a primitive root of the edge order. This follows by applying a Galois automorphism to a witnessing pair to match the current root. For each nontree edge take the closed walk from the base along the tree to one endpoint, across this edge and back along the tree. The final root is a conjugate of $\beta$ over $\theta$. Its ratio to $\beta$ has nontrivial component at this nontree prime and trivial components at all other nontree primes.

Write $\beta=\xi\zeta$ with $\zeta^L=1$. The automorphism fixing $\theta$ which sends $\beta$ to that final root fixes $\xi$. On the nontree coordinates of $\zeta$ it changes just the coordinate of the selected edge. Composing the automorphisms for arbitrary subsets gives distinct images of $\zeta$, since their actions on roots of unity commute. Thus $`2^r\le e_L(\beta)`$ for $r$ nontree edges. The base vertex was arbitrary. By (3), $r$ is at most the minimum of $`\log_2(H_F/h_B)`$ over the component. Summing over components, the total nontree count is at most

~~~math
        \sum_{F\mid N}\log_2(H_F/h_B)
          \le M\log_2\frac{H_N}{M h_B},
~~~

where the sum uses distinct irreducible factors, Jensen's inequality, and $`\sum_{F\mid N}H_F\le H_N`$. Adding at most $M$ tree edges proves (2).

We can discard at most $M$ further primes from any whole list to ensure that different remaining primes have disjoint powered images of the roots of $N$. Join primes $q,r$ when some $\beta^q=(\beta')^r$. Then $\ln q-\ln r$ is a difference of logarithms of absolute logarithmic heights of the factors. The differences along a spanning forest are rationally independent by independence of prime logarithms, so there are at most $M$ forest edges. Keep one prime per component.

## Energy estimates

Suppose (1) fails along a sequence. Choose constants

~~~math
       \gamma\lt a\lt b<\eta,\qquad K=t^a,\qquad T=t^b .
~~~

Use all primes $q$ in $[K,T]$ except those discarded above, applying (2) on consecutive dyadic intervals. The total excluded count is $O(t^\gamma\ln t)=o(K)$. Denote this set of retained primes by $\mathcal P$. In particular

~~~math
              \sum_{q\in\mathcal P}\frac1q\longrightarrow\ln(b/a)>0. \tag{4}
~~~

Use the [energy notation and estimates (4)–(6)](prime-powers-forced-in-a-short-common-collision.md#setting-up-the-contradiction) with kernel $`V(x)=-\ln|1-e^{2\pi i x}|`$ on the circle. Write $\mathcal B$ for the pairing, $`\|f\|^2=\mathcal B(f,f)`$, $`f_q`$ for pushforward by $q$ and $`q^*f(x)=qf(qx)`$. Thus $`\mathcal B(q^*f,g)=\mathcal B(f,g_q)`$ and $`\|q^*f\|^2=q\|f\|^2`$. Write $`\mu_F`$ for the sum of Poisson probabilities at the folded roots of $F$, $`d_F=\deg F`$, $`H_F=\ln M(F)`$ and $`L_F=J_F(W)+d_F`$. Whenever $`d_F\le B`$, its optimizing density $`\nu_F`$ at $W$ has mass $`d_F`$ and cap $`W+d_F`$, with

~~~math
 \begin{aligned}
 J_F(W)&\le\mathcal B(\mu_F,\nu_F)-\tfrac12\|\nu_F\|^2
          = W\delta_F+\tfrac12\|\nu_F\|^2\le J_F(W)+d_F/2,
 \\ -m\delta_F&\le\mathcal B(\mu_F-\nu_F,f)
                        \le (A_f-m)\delta_F,\qquad
 \delta_F\ll L_F/(W\ln t)
 \end{aligned}                                                       \tag{5}
~~~

for nonnegative $f$ of mass $m$ and cap $`A_f`$. The sharper upper error follows by integrating $`V*(\mu_F-\nu_F)=h_F-\delta_F`$ with $`h_F\ge0`$ of integral $`\delta_F`$. We also use (5) at shift counts at least $w$, replacing $W$ accordingly. For products of degree at most $B$ the [product comparison (10)](the-cost-of-all-substitutions-at-a-first-success.md#what-a-cancelling-factor-must-supply) gives $`L_F\ll L_{FJ}+L_J`$. Initially

~~~math
             L_R\ll X,\qquad L_G\ll B\ln t=o(X)                       \tag{6}
~~~

by that same comparison and the first-success estimates (1) and (9).

For $P$ take the optimizer $\nu$ at $w$, with $`\delta_P`$ at that width. Write $`A=\|\nu\|^2\sim 2X/t^2`$, $`\epsilon=d(H+\delta_P)`$ and $`\rho_j=\sum_{i\le j}i^*\nu`$. We use the estimates

~~~math
           Tt^3\epsilon=o(X),\qquad TBt\delta_P=o(X),\qquad
           TB=o(X).
~~~

These follow from $`tH<1`$, $dt^2\ll B$, $`\delta_P\ll A/w`$ and $T=t^b$ with $`b<\eta`$. The potential of $`\mu_Q-\rho_t`$ is bounded below by $`-t\delta_P`$ and its positive part has integral at most $`t\delta_P`$.

## One test for the whole prime interval

Use the nonnegative density

~~~math
       \chi=\sum_{q\in\mathcal P} q^*\rho_{\lfloor t/q\rfloor}
            =\sum_{i\le t}b_i\,i^*\nu,\qquad
           b_i=\#\{q\in\mathcal P:q\mid i\}\le 1/a .
~~~

Its mass is $O(B)$ and cap $O(W)$, allowing constants depending on $a,b$. For primes $l,r\le T$ we have the one-sided estimate

~~~math
      \mathcal B(\chi_l,\chi_r)
         \le O\left(X\frac{\min(l,r)}{\max(l,r)}\right)+o(X),
       \qquad  \|\chi\|^2\ll X .                                     \tag{7}
~~~

Indeed use the [pairwise calculation (14)](the-cost-of-all-substitutions-at-a-first-success.md#removing-arbitrary-cyclotomic-corrections) with the bounded nonnegative weights $`b_i b_j`$. The equal-power terms have weight at most a constant times $`\sum_{i\le t}i(l,i)\le2t^2`$ for $l=r$, and for $l\ne r$ a constant times $`\sum_{k\le t/\max(l,r)}lrk`$. The error is $O(Tt^3\epsilon)=o(X)$ uniformly. The unpowered bound follows with both indices one. Also, for any cyclotomic product $J$,

~~~math
        \mathcal B(\chi,\mu_J)
                        \le O\big(d_J(1+t\delta_P)\big) .                       \tag{8}
~~~

This uses the potential bound for each substitution and the folded resultant against $J$, with $`\sum b_i H=O(1)`$.

We claim

~~~math
                 \mathcal B(\mu_R,\chi)\le-cX                         \tag{9}
~~~

for some fixed $c>0$. By (5)–(6) the pairing against $`\mu_G`$ is at most $o(X)$. Against $`\mu_Q`$ it suffices to lower bound $`\mathcal B(\rho_t,\chi)`$ since the lower error is $`O(Bt\delta_P)`$. Write $`s_q=\lfloor t/q\rfloor`$. By the [common part calculation (7)](prime-powers-forced-in-a-short-common-collision.md#the-common-part-of-the-powered-lists),

~~~math
        (\rho_t)_q=q\rho_{s_q}+U_q,\qquad
        \|\rho_{s_q}\|^2\asymp X/q^2,\qquad
        \mathcal B(U_q,U_r)\le O(X)\mathbf1_{q=r}+o(X).
~~~

Here the squared norm estimate follows from [the substitution inequality (5)](the-cost-of-all-substitutions-at-a-first-success.md#a-quadratic-estimate-for-the-substitution-operator), since $`s_q\to\infty`$ uniformly, and the last error is $O(Tt^3\epsilon)$. Thus $`\sum q\|\rho_{s_q}\|^2\gg X`$ by (4).

For clarity we give the averaging step for any family $`V_q`$ with the same pairwise upper bound as $`U_q`$. Then

~~~math
         \sum_{q\in\mathcal P}\mathcal B(V_q,\rho_{s_q})=o(X).       \tag{10}
~~~

Partition into intervals $[u,(1+\tau)u)$ of fixed relative length $`0<\tau<1/2`$. In each nonempty interval replace all $`s_q`$ by their minimum $s$. The squared norm of the omitted sum of substitutions is $O(\tau X/u^2)+o(X/u^2)$ by the diagonal estimate in (5) of the substitution inequality, summing over $O(\tau t/u+1)$ indices with total error $O((t/u)^3\epsilon)$. The total replacement cost is $O(\sqrt\tau X)+o(X)$ by (4). For $m$ retained primes in one interval the sum with the common test is bounded in absolute value by

~~~math
                  O(\sqrt m X/u)+o(m X/u).
~~~

Sum the second terms by (4) and use $`\sum_u\sqrt m/u=O_\tau(K^{-1/2})`$ for the first. Let $\tau$ decrease to zero. This proves (10), and application to $`U_q`$ proves (9).

## Deleting a group of full substitutions

Starting with $R$, write the current product as $S=DC$ with $D$ entirely nontorsion and $C$ cyclotomic. Choose a retained prime $p$ with some full factor in $D$. Put

~~~math
       D=D_0(X^p)U
~~~

using every full factor with its multiplicity. Write $`c_j`$ for the multiplicity of the cyclotomic polynomial of order $j$ in $C$. Let $`C'_p`$ have multiplicities $`c_{pj}`$ at order $j$. Define $`C_+`$ and $`C_-`$ on $p$-coprime orders only, by the positive and negative parts of $`c_j-c_{pj}`$. Then

~~~math
       A_0=D_0 C'_p,\qquad S'=U C_+,\qquad
       S C_-=A_0(X^p) S'.                                           \tag{11}
~~~

In particular $`d_{S'}\le d_S`$, $`d_{C_-}\le d_{A_0}`$, $`p d_{A_0}\le 2B`$ and $`H_{S'}\le H_G`$. Powering by $p$ is injective on distinct roots of $S'$ by the choice of retained primes and the orders of $`C_+`$. It is also injective on $`C_-`$, which is coprime to $S'$.

We show with $`Y=L_S+pB`$ that

~~~math
       J_{S'}(W)+c_0 p L_{A_0}
                  \le J_S(W)+O(Y/p)                                 \tag{12}
~~~

for an absolute $`c_0>0`$. The factor $p$ on the left allows deletion of many groups.

First, the [interleaving estimate (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) sorts the $p$ preimages of every point by decreasing root multiplicity. The middle $p-2$ layers are $`A_0`$ and the last is $`A_0/C_-`$. Indeed $U$ contributes to just the first layer, while on torsion fibers the multiplicity is $`c_{pj}`$ except possibly at one preimage of order $j$ when $p\nmid j$. The sum of layer excesses at $W$ is $O(Y)$ by interleaving at width $2W$, [width comparison (7)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) up to $2pW$, and the first layer log measure at most $`pH_S`$. Consequently

~~~math
               L_{A_0}\ll Y/p,\qquad L_{C_-}\ll Y .                   \tag{13}
~~~

The second estimate uses the product comparison on the last layer. For $`F=S',C_-`$, the [rotation bound (8)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) on the diagonal gives

~~~math
              \|(\nu_F)_p\|^2\ll L_F+pB
~~~

by injectivity and $pB\ll W$.

Set $`Z=\|\nu_S-\nu_{S'}\|^2`$. Test (11) against $`\nu_{S'}`$ in (5). The upper bound for $S$ after subtracting half the squared norm of the test is at most

~~~math
 \begin{aligned}
   \tfrac12\|\nu_S\|^2-\tfrac12 Z+W\delta_S
                          \le J_S(W)+B/2-\tfrac12 Z ,
 \end{aligned}
~~~

because the test cap minus its mass is exactly $W$. The upper bound for $`C_-`$ is $`d_{C_-}(H_{S'}+\delta_{S'})`$ by coprimality and the resultant. The lower bound for $`A_0(X^p)`$ is at least
$`-O(\sqrt{L_{A_0}(L_{S'}+pB)}+B\delta_{A_0})`$ by testing $`A_0`$ against $`(\nu_{S'})_p`$. Together these give

~~~math
 J_{S'}(W)+\tfrac12 Z
       \le J_S(W)+O\left(B+\frac{B}{W}(Y+L_{S'})
                          +\sqrt{L_{A_0}(L_{S'}+pB)}\right).
~~~

Using (13) first gives $`L_{S'}\ll Y`$. Substituting back yields

~~~math
 J_{S'}(W)+\tfrac12 Z
        \le J_S(W)+O\big(Y/p+\sqrt{Y L_{A_0}}\big).                   \tag{14}
~~~

To recover the cost of the middle layer use its optimizer $f$ at $v=\lfloor W/p^2\rfloor$. The test $`p^*f`$ has cap $O(W/p)$ and mass at most $2B$. By (11) and (5),

~~~math
 \begin{aligned}
 p J_{A_0}(v)
    &\le \mathcal B(\mu_S-\mu_{S'}+\mu_{C_-},p^*f)
    \\ &\le O\left(\sqrt{p L_{A_0} Z}
               +\sqrt{Y L_{A_0}}+Y/p\right).
 \end{aligned}
~~~

Indeed the first two densities contribute the difference of optimizers. For $`C_-`$ use its pushed optimizer paired against $f$, with squared norm $O(Y)$ for that pushed optimizer. The two upper errors cost $`O((W/p)(\delta_S+\delta_{C_-}))`$ and the lower error costs $`O(B\delta_{S'})`$. Width comparison from $v\ge w$ to $W$ changes $`J_{A_0}+\deg A_0`$ by at most an absolute factor. Since $`p d_{A_0}\le 2B`$, absorption gives

~~~math
                        p L_{A_0}\ll Z+Y/p .
~~~

Thus the square root in (14) costs at most $Z/4+O(Y/p)$ including its implied constant. Retaining the other quarter of $Z$ proves (12).

The change of the pairing is also controlled. By (11), (7), (8) and (5),

~~~math
       \mathcal B(\mu_{S'},\chi)
         \le\mathcal B(\mu_S,\chi)
           + O\big(B(1+t\delta_P)+\sqrt{X L_{A_0}}+B\delta_{A_0}\big).
                                                                         \tag{15}
~~~

Here $`C_-`$ enters with the favorable upper sign, and $`A_0`$ is tested against $`\chi_p`$.

## Summing the losses and using the remaining powers

Each application of (11) removes at least one irreducible nontorsion factor. Stop when none of the remaining factors is full at any retained prime. Since $M=o(K)$ and $TB=o(X)$, iterating (12) from (6) gives

~~~math
            L_S\ll X \text{ at every step},\qquad
                     \sum_{\rm steps} p L_{A_0}\ll X .
~~~

Indeed $`Y/p\le J_S(W)/K+2B`$, so the accumulated multiplicative factor is at most $\exp(O(M/K))$, and then the decrements telescope. Hence

~~~math
           \sum_{\rm steps}\sqrt{X L_{A_0}}
                \ll X\sqrt{M/K}=o(X).
~~~

The other errors in (15) sum to $o(X)$ by $M\le T$, $`TBt\delta_P=o(X)`$ and (5), (13). Thus the final product, now written $S=UC$, satisfies

~~~math
                L_S\ll X,\qquad
                \mathcal B(\mu_S,\chi)\le -c X/2 .                   \tag{16}
~~~

Meanwhile on the distinct roots of $U$ every retained prime acts injectively and different primes have disjoint images.

We give the last energy comparison to specify exactly which primes are needed. Set $`Y=X+L_U`$, so $`L_C\ll Y`$ by the product comparison. By the distinct-power and rotation inequalities,

~~~math
      \mathcal B((\nu_U)_q,(\nu_U)_r)
         \le O(Y)\mathbf1_{q=r}+o(Y)
                              \qquad(q,r\in\mathcal P).
~~~

The error is $`O(TB(H_U+\delta_U))=o(Y)`$. We have

~~~math
                     \mathcal B(\mu_C,\nu_U)\ge-o(Y).                \tag{17}
~~~

Indeed for each $q\in\mathcal P$, $C$ divides $`C(X^q) C'_q(X^q)`$ with the same definition of $`C'_q`$ as before. The quotient is cyclotomic of degree $O(qB)$ and pairs against $`\nu_U`$ with upper bound $`O(TB(H_U+\delta_U))`$. By (13) applied to $C$ alone $`L_{C'_q}\ll Y/q`$. Thus

~~~math
      \mathcal B(\mu_C,\nu_U)
          \ge\mathcal B(\nu_C+\nu_{C'_q},(\nu_U)_q)-o(Y)
~~~

by (5). Average in $q$. The average of the pushed tests has squared norm $o(Y)$, and the terms involving $`\nu_{C'_q}`$ are individually $O(Y/\sqrt K)$ in absolute value. This gives (17). Test $`\mu_U=\mu_S-\mu_C`$ against $`\nu_U`$ in (5), using (16) and (17). We get $`J_U(W)\ll \sqrt{XY}+X+o(Y)`$, hence $`L_U+L_C\ll X`$.

The same cyclotomic comparison yields $`\mathcal B(\mu_C,\chi)\ge-o(X)`$ by averaging over primes $l\le T$ starting above $\sqrt T$ and separated by factors of at least two. There is such a list of length tending to infinity by Bertrand's postulate. The quotient upper bound is now $`O(TB(1+t\delta_P))=o(X)`$ by (8). The pushed tests $`\chi_l`$ have squared norms $O(X)$ and their average has squared norm $o(X)$ by (7) and geometric summation.

Finally apply (10) to $`V_q=(\nu_U)_q`$ with $Y\ll X$. This gives

~~~math
      \mathcal B(\nu_U,\chi)
         =\sum_{q\in\mathcal P}\mathcal B((\nu_U)_q,\rho_{s_q})
         =o(X).
~~~

The lower error for replacing $`\nu_U`$ by $`\mu_U`$ is $`O(B\delta_U)=o(X)`$. Together with the cyclotomic estimate this contradicts (16), proving (1). The argument permits many distinct factors, so it leaves open a width bound for arbitrary corrections.
