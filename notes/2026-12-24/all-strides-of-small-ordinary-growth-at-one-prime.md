# All strides of small ordinary growth at one prime

For an odd prime $p$ let $`n=\lceil\log_2 p\rceil`$ and take $x$ of order at least $n$ modulo $p$. Write

~~~math
   S_J(x)=\ln\#\left\{\sum_{j\in J} b_jx^j:b_j\in\{0,1\}\right\},
   \quad k_q=\lfloor n/q\rfloor,\qquad
   g(q)=S_{\{0,q,\ldots,(k_q-1)q\}}(x)/k_q,\quad 1\le q\le n .
~~~

Let $H$ be log Mahler measure and $h(d)$ its least positive value on algebraic units of degree at most $d$, with $h(1)=+\infty$. Fix any $`0<\kappa<1`$. All asymptotic assertions below are uniform in the inputs.

**Simultaneous statement.** Suppose $\delta\to0$ and some $g(q)\le\delta$. There is one positive integer $s$ and one nontorsion unit $\gamma$ of degree $d$ with $sd\le n/20$. For each stride put $t(q)=q/\gcd(q,s)$. Then

~~~math
    \#\{t(q): g(q)\le\delta\}
       \ll_\kappa \frac{\delta}{h(d)A^{1-\kappa}},\qquad
          A=\frac{H(\gamma)}{h(d)},                                    \tag{1}
~~~

~~~math
   g(q)\le\delta,\quad t(q')=t(q)
       \quad\Longrightarrow\quad
         g(q')=g(q)\left(1+O\left(\frac{1}{\ln(1/\delta)}\right)\right).
                                                                          \tag{2}
~~~

Each class $t$ consists of the strides $ta\le n$ with $a\mid s$ and $\gcd(t,s/a)=1$. Every class meeting the cutoff includes its largest possible member $st$. Thus only $O(\delta/h(d))$ classes are needed and their members can all be tested by that one member per class up to the relative error in (2). If $A\to\infty$, the number of classes is $o(\delta/h(d))$.

Moreover if $L$ is the least common multiple of **all** the strides with $`g(q)\le\min(\delta,(2-\eta)h(k_q))`$ for fixed $\eta>0$, then $L\mid s$. For every $J\subseteq[0,n)\cap\mathbb Z$ and each $m\mid s$, including $m=L$, write $`J_i=\{j\in J:j\equiv i\bmod m\}`$. Then

~~~math
     0\le\sum_{i=0}^{m-1}S_{J_i}(x)-S_J(x)
          \le |J|\exp(-c\ln(1/\delta)/\delta).                          \tag{3}
~~~

This controls the loss in combining all those classes at once, independently of the number of strides.

## A uniform count for arbitrary units

We first prove the estimate underlying (1). Assume $\gamma$ is any nontorsion unit whose minimal polynomial has gcd one among its positive exponents. Let $d=\deg\gamma$, $A=H(\gamma)/h(d)$ and define

~~~math
      e_t=[\mathbb Q(\gamma):\mathbb Q(\gamma^t)],\qquad
      C(T)=\#\{t\ge1:H(\gamma^t)\le T h(d)\}
           =\#\{t\ge1:t\le T e_t/A\}.
~~~

The equality follows by counting embeddings. The sequence $`e_t`$ is periodic, with mean $\mu$. We will prove

~~~math
      C(T)\ll_\kappa T/A^{1-\kappa}
        \qquad (T>0),\qquad
      C(T)=\frac{\mu}{A}T+o(T)\qquad(T\to\infty).                        \tag{4}
~~~

The error in the second estimate is uniform even as the period and $A$ vary. This improves the [general divisor count](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md) and extends the [uniform asymptotic (13) for units close to the minimum](../2026-12-18/uniform-averages-of-the-degree-loss-over-all-powers.md#counting-powers-by-their-log-measure). Linear order is attained since every $1\le t\le T$ qualifies for a least-degree minimizer.

### One cyclic quotient

Take $N$ to be the lcm of the orders of the roots of unity among the quotients of conjugates of $\gamma$. Put $K=\mathbb Q(\gamma)$, $E=\mathbb Q(\gamma^N)$. The extension $K/E$ is abelian. Indeed let $F$ be obtained from $E$ by adjoining the roots of unity in $K$ and let $f=[K:F]$. The norm to $F$ of $\gamma$ divided by $\gamma^f$ is a root of unity in $K$, hence $\gamma^f\in F$. Therefore $[K:\mathbb Q(\gamma^f)]=f$, forcing the minimal polynomial to be a polynomial in $X^f$. Thus $f=1$ and $K=F$.

For $G=\mathrm{Gal}(K/E)$, the distinct ratios $`\xi_g=g(\gamma)/\gamma`$ realize all torsion quotient orders by conjugating one endpoint to $\gamma$. In particular $K$ contains $`\mu_N`$, the group of $`N`$th roots of unity. If $g$ acts on this group by the exponent $`a_g`$, then

~~~math
      \xi_{gh}=\xi_g\xi_h^{a_g},\qquad
      e_t=|\{g\in G:\xi_g^t=1\}|.
~~~

Indeed the conjugates with equal $`t`$th power give exactly these $E$-embeddings. This also proves periodicity.

When $4\mid N$ take $`G_0`$ to be the subgroup fixing $`\mu_4`$, otherwise take $`G_0=G`$. The index is at most two. Let $`N_0`$ be the lcm of the orders of $`\xi_g`$ for $`g\in G_0`$ and write $`N_0=BC`$ with coprime factors. Put into $B$ the full prime powers $\ell^v$ of $`N_0`$ for which $`G_0`$ acts trivially on $`\mu_\ell`$, and put the rest into $C$.

There is a surjection $\pi$ from $`G_0`$ to a cyclic group of order $B$ such that the order of $\pi(g)$ equals the order of the $B$-component of $`\xi_g`$. In fact for each $\ell^v\Vert B$, the kernel of the $\ell$-component of $\xi$ is a subgroup whose cosets are the fibers by the product formula above. Choose $g$ with component of order $\ell^v$. The component of $`\xi_{g^j}`$ has order $\ell^v/\gcd(j,\ell^v)$, since for $j\ge1$

~~~math
      v_\ell(1+a_g+\cdots+a_g^{j-1})=v_\ell(j).
~~~

Here $`a_g\equiv1\bmod\ell`$ and $`a_g\equiv1\bmod 4`$ if $\ell=2$ and $4\mid N$. The identity follows by factoring the sum into steps of prime length and expanding at one. For $2\Vert N$ choose the representative $`a_g\equiv1\bmod4`$. Consequently the quotient is cyclic of order $\ell^v$ and has the claimed order property. Combine the quotients of coprime orders.

Put $`R=|\ker\pi|`$. We have

~~~math
                          R\le A .                                     \tag{5}
~~~

Indeed for each $P^w\Vert C$ choose $`h\in G_0`$ acting nontrivially on $`\mu_P`$. There is a unique $`\zeta_P\in\mu_{P^w}`$ with $`\zeta_P^{a_h-1}=\xi_{h,P}^{-1}`$, using the $P$-component of $`\xi_h`$. Replacing $\gamma$ by $`\zeta_P\gamma`$ kills that component for $h$, hence for all of $`G_0`$ by commuting with $h$. Thus for $`\zeta=\prod_{P\mid C}\zeta_P`$ the unit $(\zeta\gamma)^B$ is fixed by $`G_0`$. Its degree is at most $d/(BR)$ and its absolute logarithmic height is $BH(\gamma)/d$, proving (5).

### The primes that accompany a large quotient

The action of $`G_0`$ on $`\prod_{P\mid C}\mu_P`$ is faithful. Otherwise take $g$ of prime order $r$ in the kernel. The preceding valuation calculation now applies to every prime dividing $`N_0`$, so $`\xi_g`$ has order $r$ and the powers of $g$ give all of $`\mu_r\gamma`$ as conjugates. Applying embeddings shows that the roots of the minimal polynomial are stable under multiplication by $`\mu_r`$, contradicting gcd one.

Identify $`G_0`$ with its image in $`\prod_{P\mid C}\mathop{\mathrm{Aut}}(\mu_P)`$ and regard $\pi$ as a character with values in $\mathbb Q/\mathbb Z$. Extend this character to the whole product, writing the extension as the sum of its coordinate characters $`\chi_P`$. This is possible by adjoining one generator at a time, choosing for its value a solution of $m y=\pi(mg)$ when $m$ is the order of the new generator $g$ modulo the current subgroup in additive notation.

For each $\ell^v\Vert B$ choose $`\sigma_\ell\in G_0`$ of $\ell$-power order whose projection under $\pi$ has order $\ell^v$. Fix a prime $`P_\ell\mid C`$ for which the value of $`\chi_{P_\ell}`$ on this element has order at least $\ell^v$. Such a prime exists since these character values all have $\ell$-power order and their sum has order $\ell^v$. In particular the action of $`\sigma_\ell`$ on $`\mu_{P_\ell}`$ has order at least $\ell^v$ and $`\ell^v\mid P_\ell-1`$.

For $a\mid B$ let $P(a)$ be the product of **distinct** primes assigned to the factors of $a$, including $P(1)=1$. Define

~~~math
      K(a)=\frac{1}{a}\prod_{P\mid P(a)}(P-1).
~~~

This integer bounds the size of the subgroup of $\ker\pi$ acting trivially at all primes outside $P(a)$. Indeed on the product of the selected coordinates the extended character has image of order divisible by $a$, by the choice of the primes. Its kernel there has size at most $K(a)$. This is the reason to extend the character before making the assignments.

We use the estimate

~~~math
    \sum_{\substack{a\mid B\\2^j\le aP(a)<2^{j+1}}}
          \frac{2^{\omega(a)}}{P(a)}
              \ll \frac{1+\ln(1+j)}{(1+j)^2}\qquad(j\ge0).              \tag{6}
~~~

Here $\omega$ counts distinct prime factors. This is the second endpoint of the [sieve and product estimates (10)–(11)](../2026-12-18/uniform-averages-of-the-degree-loss-over-all-powers.md#counting-by-the-forced-divisor). To see that the same proof applies, group the prime powers of $a$ by assigned prime $P$. Each nonempty group has product $`D_P\mid P-1`$, bin variable $`D_PP`$ and weight $`2^{\omega(D_P)}/P`$. Its smallest prime determines $P$, the only assignment condition in (10) there. Products have exactly the variable and weight in (6), so the convolution proof applies directly. In particular the tail with $aP(a)\ge Y\ge1$ is $O((1+\ln\ln(3Y))/\ln(2Y))$.

We also need a weighted version summed over all bins. For every $`0<\theta<1`$,

~~~math
                 \sum_{a\mid B}\frac{K(a)^\theta}{P(a)}\ll_\theta 1.    \tag{6a}
~~~

It suffices to sum the single-group weights $`((P-1)/D_P)^\theta/P`$ over all $`P,D_P`$, since the sum over products is at most the exponential of the single-group sum. Let $r$ be the smallest prime of $`D_P`$ and write $k=(P-1)/r$, determined by $r$. For $k\ge r$ there are at most $\tau(k)$ choices of $`D_P`$ since $`D_P/r\mid k`$. The weight sum for this $r$ is at most $`\tau(k)/(r k^{1-\theta})\ll_\theta r^{-1-(1-\theta)/2}`$ by the divisor bound.

For $`k<r`$ we have $`D_P=r`$. In the bins $`Y\le r<2Y`$, $`Z\le k<2Z`$ with $Y,Z$ powers of two and $J=\ln(2Y)$, the count of possible $r$ is

~~~math
                        \ll Y\min(1/J,Z/J^2).
~~~

These are the elementary prime count and the [two-prime sieve (8)–(9)](../2026-12-18/uniform-averages-of-the-degree-loss-over-all-powers.md) summed over $k$ in the bin. Each weight is at most $1/(YZ^{1-\theta})$. Summing over dyadic $Z$ on either side of $J$ gives $`O_\theta(J^{-2+\theta})`$, summable over dyadic $Y$. This proves (6a).

Let $U$ be **any** subgroup of $`G_0`$ whose ratios satisfy $`\xi_g^t=1`$. Put

~~~math
      b=|\pi(U)|,\qquad I=[\ker\pi:\ker\pi\cap U],\qquad
      f=\prod_{\substack{\ell^j\Vert b\\P_\ell\nmid t}}\ell^j,
      \qquad a=b/f .
~~~

Then

~~~math
             f\mid I,\qquad bP(a)\mid t,\qquad |U|=bR/I\le aR.         \tag{7}
~~~

Indeed $b\mid t$ by the order property. If $`P_\ell\nmid t`$ then all $g\in U$ have trivial $`P_\ell`$-component of $`\xi_g`$. Commuting with an element of $`G_0`$ having nontrivial such component shows that $U$ fixes $`\mu_{P_\ell}`$. For $\ell^j\Vert b$ and $\ell^v\Vert B$ the element $`\sigma_\ell^{\ell^{v-j}}`$ belongs to $U\ker\pi$ by cyclicity and acts with order at least $\ell^j$ on $`\mu_{P_\ell}`$. Thus $\ell^j\mid[U\ker\pi:U]=I$. Multiplying over the missing primes proves (7).

### Counting when the kernel can be large

Apply (7) with $`U=\{g\in G_0:\xi_g^t=1\}`$. Set $X=TR/A$. A counted $t$ must satisfy

~~~math
                 t\le 2Xb/I\le 2Xa,\qquad afP(a)\mid t .               \tag{8}
~~~

Fix $a,f$ in (8) and a generator of the subgroup of order $b=af$ in the image of $\pi$. Let $g$ range over the $R$ lifts of this generator. Write $`w_g`$ for the product of primes $P\mid C$ outside $P(a)$ on whose $`\mu_P`$ the element $g$ acts nontrivially. We claim that for every $\lambda>0$

~~~math
           \sum_g 1/w_g\ll_\lambda R^\lambda\min(R,K(a)).              \tag{9}
~~~

Project this coset of $\ker\pi$ onto the coordinates outside $P(a)$. Each fiber has size at most $\min(R,K(a))$ by the character argument. Expose the projected coordinates one by one. At coordinate $P$, after any choices so far, the options are a coset of a subgroup of some size $`r_P\le P-1`$ independent of the choices. Indeed that subgroup is the image of the kernel of projection onto all earlier coordinates. We have $`\prod r_P\le R`$. At most one choice at each step is the identity, so the total reciprocal weight of the distinct projected vectors is bounded by

~~~math
                      \prod_P (1+(r_P-1)/P)\ll_\lambda R^\lambda.
~~~

For all sufficiently large $P$ each factor is at most $`r_P^\lambda`$, since this holds for $`r_P\ge 2^{1/\lambda}`$ and then also for the bounded remaining values as $P$ grows. The finitely many small primes cost a bounded factor. This proves (9).

For $`2^j\le I<2^{j+1}`$ at least $R/2^{j+1}$ of these lifts belong to $U$. Each such lift requires $`bP(a)w_g\mid t`$ by (7) and the observation there that $P\nmid t$ forces trivial action on $`\mu_P`$. Also $t\le 2Xb/2^j$. Double counting therefore gives at most

~~~math
       \frac{2^{j+1}}{R}\sum_g\frac{2X}{2^j P(a)w_g}
         \ll_\lambda
            \frac{T}{A}\, R^\lambda\frac{\min(R,K(a))}{P(a)}
~~~

choices per $a,f,j$. Sum over $f\mid R$ and $`0\le j\le\log_2 R`$ at cost $`O_\lambda(R^\lambda)`$. For $`0<\lambda<1`$ use $\min(R,K(a))\le R^\lambda K(a)^{1-\lambda}$ and sum over $a$ by (6a). This gives $`C(T)\ll_\lambda (T/A)R^{3\lambda}`$. Since $R\le A$, choosing $\lambda$ sufficiently small proves (4)'s upper estimate.

### Uniformity of the asymptotic

For each fixed unit, counting in residue classes modulo $N$ gives $C(T)/T\to\mu/A$. Thus the bound just proved holds also for $\mu/A$ after dividing by $T$. Both terms are uniformly small when $A$ is large. It remains to prove uniform convergence for $A\le M$ with $M$ fixed, so that $R\le M$.

For a subgroup $V\le G$ put $`w_V=\mathrm{lcm}_{g\in V}\mathop{\mathrm{ord}}(\xi_g)`$. Then $V$ is contained in $`G(t)=\{g\in G:\xi_g^t=1\}`$ precisely for $`w_V\mid t`$. On the subgroup lattice define coefficients by

~~~math
       \mathbf1_{|W|=l}=\sum_{V\le W}c_l(V).
~~~

For each $V$ apply (7) at $`t=w_V`$ to $`U=V\cap G_0`$, obtaining $a,b,f,I$. We have

~~~math
       |V|\le 2aR,\qquad aP(a)\mid w_V,\qquad
       \sum_l |c_l(V)|\ll_M 2^{\omega(a)},\qquad
       c_l(V)=0\quad(l>|V|).                                         \tag{10}
~~~

To justify the coefficient bound, invert by inclusion and exclusion over the maximal proper subgroups of $V$. Indeed summing $`c_l`$ over the subgroups of any intersection gives the indicator for its order. Each intersection therefore contributes to just one $l$. The group $G$ has a cyclic subgroup of index at most $2R$, obtained by lifting a generator of the image of $\pi$. Each Sylow subgroup of $V$ at a prime $\ell\nmid 2R$ is cyclic and its prime divides $a$ since $f\mid R$. At primes dividing $2R$ the Sylow subgroup has a cyclic subgroup of index at most $2R$, so is generated by at most $`1+\log_2(2M)`$ elements. The number of maximal subgroups there is bounded in terms of $M$ by counting maps to a group of prime order. This proves (10).

Only $`O_M(1)`$ groups $V$ occur for each $a$. Indeed $f\mid R$ gives boundedly many $b$, and $U$ is determined by its intersection with $\ker\pi$ and one of the $R$ lifts of a specified generator of its image. For fixed $U$ the choices of $V/U$ have order at most two in $G/U$, which still has a cyclic subgroup of index at most $2R$. There are at most $4R$ elements killed by two, by counting in its cosets.

Count $`e_t=l`$ up to $Tl/A$ by the inversion above with $W=G(t)$. The main term obtained by replacing floors by their arguments is $T\mu/A$ by periodicity. By (10) the absolute error is at most

~~~math
 \begin{aligned}
      \sum_{V,l}|c_l(V)|\min(1,Tl/(Aw_V))
      &\ll_M \sum_{a\mid B}2^{\omega(a)}\min(1,T/P(a))
      \\ &\ll_M \sqrt T + T\frac{1+\ln\ln(3T)}{\ln(2T)}
                  \qquad(T\ge2).
 \end{aligned}
~~~

For $aP(a)\le\sqrt T$ use $1\le\sqrt T/P(a)$ and sum (6). For the rest use its tail. This proves (4).

## Returning to one prime and all its rows

Choose a stride attaining the minimum $`g_*=\min_q g(q)\le\delta`$. Use the [single-mask lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) on this row. We get one nontorsion unit $\beta$ reducing to $x$, with degree at most $n/20$, such that for every selection $J$ of the $n$ sites

~~~math
       0\le S_J(\beta)-S_J(x)\le\epsilon |J|,\qquad
       \epsilon\le\exp(-c\ln(1/g_*)/g_*).
~~~

The greatest-rank lattice optimizers at price nine on every selection vanish at this same $\beta$ by nesting. Consequently for every $g(q)\le\delta$ we have, with $`D_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]`$,

~~~math
       \frac{q}{\gcd(q,D_q)}h(k_q)
            \le H(\beta^q)\le(1+o(1))g(q).                             \tag{11}
~~~

This uses the [ordinary row estimate (6), (11)](one-sparse-integer-increment-in-the-original-prime-cycle.md#a-comparison-at-the-actual-row-count). To clarify uniformity, the rank and covolume estimates on each row use only that its price-nine optimizer vanishes at $\beta$. They give $`\deg(\beta^q)\ll k_qg(q)`$ and $H(\beta^q)\ll g(q)$. The collision comparison on that row then gives the upper estimate, and the norm argument gives the lower one. These arguments apply also at $q=1$ and do not use the carry statistic or the restriction $x\ne 2$.

Take $s$ to be the gcd of the positive exponents in the minimal polynomial of $\beta$, and $\gamma=\beta^s$. Then $`P_\beta(X)=P_\gamma(X^s)`$ for the monic minimal polynomials, and $\gamma$ satisfies the gcd condition of (4). For every $q$, putting $a=\gcd(q,s)$, $t=q/a$, we have

~~~math
                  D_q=a e_t,\qquad H(\beta^q)=H(\gamma^t).
~~~

Indeed an $`s`$th root of a conjugate $\gamma'$ can have $`q`$th power $\beta^q$ exactly when $(\gamma')^t=\gamma^t$, and there are then $a$ choices. This follows by taking one root and varying it by $`\mu_s`$, whose $`q`$th powers run through $`\mu_{s/a}`$. Counting embeddings proves the identities. Now (1) follows by (4) at $T=(1+o(1))\delta/h(d)$.

For the stated lcm, (11) forces $`D_q=q`$ since $`D_q\le q`$ and the integer on the left after dividing by $`h(k_q)`$ is less than two. Thus $`P_\beta(X)=P_{\beta^q}(X^q)`$, so $q\mid s$. For every divisor $m$ of $s$ the powers $1,\beta,\ldots,\beta^{m-1}$ are independent over $\mathbb Q(\beta^m)$ by this same polynomial form. Hence $`S_J(\beta)=\sum_i S_{J_i}(\beta)`$, which gives (3) by reduction and the common lift.

Finally fix a class $t$ and set $u=s/\gcd(s,q)$ for each member $q$. Its row splits modulo $s$ into $u$ rows of step $st$, each of length $l=\lfloor n/(st)\rfloor$ or $l+1$, allowing empty rows. Indeed $`k_q=\lfloor un/(st)\rfloor`$. If $l=0$ the rate at $\beta$ is $\ln2$, so the class cannot meet the cutoff. For $l\ge1$ let $`B_l`$ be the log support of the first $l$ powers starting at exponent zero of $\gamma^t$. Exact independence at $\beta$ gives for **every** member of the class

~~~math
            \frac{B_l}{l+1}\le g(q)+\epsilon,\qquad
            g(q)\le\frac{B_l+\ln2}{l}.
~~~

Since $`B_l\ge\ln(l+1)`$ by the distinct singletons and zero, one member of rate at most $\delta$ forces $l\gg1/\delta$. The upper and lower rates thus differ by a relative $O(1/\ln(1/\delta))$, using also $`\epsilon=o(g_*/\ln(1/g_*))`$. This proves (2).

The bounds constrain the multiplicity of slow rows and the loss in combining their residue classes. They leave open a positive absolute lower bound on $g(1)$.
