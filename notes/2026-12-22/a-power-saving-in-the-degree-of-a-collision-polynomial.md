# A power saving in the degree of a collision polynomial

## The estimate

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$ whose positive exponents have gcd one. Write $H(\beta)$ for the log Mahler measure of the minimal polynomial of an algebraic unit $\beta$. Put

~~~math
   H_\parallel(\alpha)=\min\{H(\beta):
      \beta\in\mathbb Q(\alpha),\quad \beta^a=\alpha^b
                         \text{ for some positive integers }a,b\}.
~~~

All candidates are nontorsion units. Bounded degree and bounded measure give finitely many minimal polynomials, so the minimum exists and is positive.

At $n$ shifts write $`E_F`$ for log covolume of the coefficient vectors of $F,TF,\ldots,T^{n-1}F$ minus $`nH_F`$, with $`H_F=\ln M(F)`$. Use the [capped maximum (3)](many-dense-cuts-at-a-small-binary-rate.md#estimates-for-any-divisor) at this width, so $`E_F\le\mathcal L_F\le E_F+d_F/2`$ for the degrees $`d_F=\deg F`$ used below.

Take a monic integral multiple $G$ of $P$ with unit constant term. Fix $C\ge1$, let $t\to0$ and write $X=nt$, $\ell=\ln(1/t)$. Assume

~~~math
       D=d_G\le CX/\ell,\qquad H_G\le Ct,\qquad E_G\le CX .
                                                                    \tag{1}
~~~

Measure the possible saving on passing to a monic divisor containing $P$ by

~~~math
    \Lambda=\min_{P\mid F\mid G}\mathcal L_F,\qquad
    \sigma=(\mathcal L_G-\Lambda)/X.
~~~

**Theorem.** There exists an absolute $\delta>0$ such that

~~~math
 \boxed{\displaystyle
       \ln\frac{H_G}{H_\parallel(\alpha)}\le t^{-\delta}
       \quad\Longrightarrow\quad
             D\ell\ll_C(\sigma+t^\delta)X .}                          \tag{2}
~~~

In particular if $`\mathcal L_F\ge\mathcal L_G-CD`$ for these divisors, then $`D\ll_C t^\delta X/\ell`$. Indeed the term $`O_C(D)`$ on the right is absorbed on the left for large $\ell$. This also works if the hypothesis on the divisors uses $E$ instead of $\mathcal L$, by changing $C$.

Even without this comparison, under the ratio condition one can pass to a divisor $`G_0`$ containing $P$ with

~~~math
     d_{G_0}\ll_C t^\delta X/\ell,\qquad H_{G_0}\le H_G,\qquad
                E_{G_0}\le E_G+D/2 .
~~~

Choose a divisor attaining $\Lambda$ and apply (2) to it with $\sigma=0$. It satisfies (1) with $2C$ and the ratio can only decrease.

The [earlier estimate for the first slope](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#a-smaller-degree-cutoff) required a log ratio $o(\ell^2)$ for a vanishing relative degree cost. The new argument uses the two directions of a cut at different ranks. It pays the original error $\sigma X$ once even when the number of successive cuts grows like a power of $1/t$.

## Removing dense preimages at each prime

Use a dyadic half $[Q,2Q)$ of $[t^{-1/4},4t^{-1/4})$ with $\asymp Q/\ell$ primes, by the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Let $`\delta_0<1/8`$ be the exponent of the [dense preimage theorem (2)](many-dense-cuts-at-a-small-binary-rate.md#the-marked-preimages). Assume the ratio condition in (2) with $`\delta\le\delta_0`$.

Discard primes $r$ for which $\alpha$ is an $`r`$th power in $\mathbb Q(\alpha)$. If $A$ is their product, Bézout gives $\beta$ in that field with $\beta^A=\alpha$. It generates the same field and $`A H_\parallel(\alpha)\le A H(\beta)=H(\alpha)\le H_G`$. Thus only $`O(t^{-\delta_0}/\ell)`$ primes are lost.

At each remaining prime $q$ label each root $z$ of $G$ once for each level $k$ up to its multiplicity. Let $`U_q`$ count labels for which at least $q^{1/12}$ distinct roots at that level have the same $`q`$th power. The dense preimage theorem allows us to discard another $`O(t^{-\delta_0})`$ primes and have

~~~math
                   U_q\ll_C(\sigma+t^{\delta_0})X/\ell               \tag{3}
~~~

at every remaining prime. Their number $m$ is still $\asymp Q/\ell$.

For this single prime sort the multiplicities of the preimages of each $y$ under $z\mapsto z^q$ in decreasing order, including zeros. Use the $`j`$th multiplicity at $y$ to form the monic polynomial $`V_j`$. The dense divisor $`R_j=\gcd(G,V_j(T^q))`$ decreases under divisibility as $j$ increases. Its degree is at most $`U_q`$ for $j\ge q^{1/12}$.

Suppose $`V_j(\alpha^q)=0`$ at some rank $j\ge q^{1/10}$. Then $`P\mid R_i`$ for every $q^{1/12}\le i\le q^{1/10}$. At one such rank the [estimate retaining the dense side (10)](many-dense-cuts-at-a-small-binary-rate.md#retaining-the-dense-side-at-one-stride) gives

~~~math
       \Lambda+c_0 E_{G/R_i}\le\mathcal L_{R_i}+c_0 E_{G/R_i}
                              \le\mathcal L_G+O_C(t^{\eta_0}X).
~~~

By the [block bound (5)](many-dense-cuts-at-a-small-binary-rate.md#estimates-for-any-divisor) each divisor $F$ of $G$ satisfies $`d_F\ell\ll E_F`$. Adding (3) proves (2) already if $`\delta\le\eta_0`$. Thus we may assume every such rank misses $\alpha^q$ at every remaining prime.

Apply [forward decay (3)](forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root) separately to $G$ at each prime with $a=0.027$, $b=0.030$. These ranks lie between $q^{1/10}$ and $q^{1/8}$ for small $t$. The error parameter is $\xi=\sigma$. We may take $\sigma$ smaller than any sufficiently small constant depending on $C$, since otherwise (1) gives (2). At the resulting rank take $`B_q=G/R_j`$. For some absolute $`\kappa_1>0`$,

~~~math
 \begin{gathered}
     P\mid B_q,\quad d_{B_q}\ge D-U_q,\quad
     \mathcal L_{B_q}\le\Lambda+O_C((\sigma+t^{\kappa_1})X),
         \\ \#\{z:B_q(z)=0,\ z^q=y\}\lt q^{1/8}\quad\text{for every }y.
 \end{gathered}                                                       \tag{4}
~~~

The last claim follows by subtracting the $`j`$th multiplicity from each entry with a floor at zero. Fewer than $j$ entries remain positive.

## Sorting all the remaining preimages together

For each $y$ now sort all incoming multiplicities from pairs $(r,z)$ with $z^r=y$, taking the multiplicity at $z$ in $`B_r`$. Denote the output polynomials by $`A_j`$. For $y=\alpha^q$ only the stride $q$ contributes positive entries. Indeed if $z^r=\alpha^q$ for a root of $`B_r`$ and $r\ne q$, its relative degree over $\mathbb Q(\alpha^q)$ is less than $r$ by (4), counting conjugates over this field. Taking the relative norm and using Bézout makes $\alpha^q$ an $`r`$th power there. By coprimality of $q,r$ this makes $\alpha$ an $`r`$th power in its own field, excluded above.

By (4) each $\alpha^q$ therefore has fewer than $`q^{1/8}<t^{-0.04}`$ positive entries. Apply forward decay again, now to the whole list with $a=0.04$, $b=0.08$. The error parameter from (4) is at most one for small enough $\sigma$ and $t$. For some $j\le t^{-0.08}$, writing

~~~math
       R_q'=\gcd(B_q,A_j(T^q)),\qquad S_q=B_q/R_q',
~~~

we get for an absolute $`\kappa_2>0`$,

~~~math
       \ell\sum_q d_{R_q'}\ll\sum_q E_{R_q'}
          \ll_C(\sigma+t^{\kappa_1}+t^{\kappa_2})mX .                 \tag{5}
~~~

To bound the remaining degrees use the lcm $J$ of the first powered layers of $G$ over our $m$ primes, using the maximum multiplicity in each fiber. The [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives

~~~math
     \min(n/Q,d_J)\ll
     \sqrt m\left(D+\frac{nH_G+E_G}{\ln Q}\right)
                                 \ll_C \sqrt m X/\ell .
~~~

Since $n/Q\gg X t^{-3/4}$, this bounds $`d_J`$. Each output for the list of $`S_q`$ divides $J$. Fewer than $j$ outputs are nonconstant by the subtraction rule, and sorting preserves total degree. Consequently

~~~math
       \sum_q d_{S_q}\le j d_J
          \ll_C t^{-0.08}\sqrt m X/\ell
          \ll_C t^{0.03}mX/\ell ,
~~~

using $m\asymp t^{-1/4}/\ell$. Adding (3) and (5) bounds $mD$ and proves (2) with any positive $`\delta\le\min(\delta_0,\eta_0,\kappa_1,\kappa_2,0.03)`$.

This proof still allows an exceptionally small unit in the marked field. It does not bound $t$ away from zero.
