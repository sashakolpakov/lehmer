# How many exact orders share one endpoint ratio?

## A dichotomy for an integer count

Write $X=2^n$, $J=\ln n$, $L=\ln J$. At an $n$-bit prime $p$ use the [endpoint graph](the-multiplicity-of-one-endpoint-ratio-on-a-connected-set-of-generators.md#from-one-occurrence-to-a-positive-fraction-of-primes). More explicitly put

~~~math
 S_n(x)=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
 Q_{n,x}(t)=\frac{\displaystyle\sum_{\sum a_i x^i=x^n}t^{\#\{i:a_i\ne0\}}}
                  {\displaystyle\sum_{\sum a_i x^i=0}t^{\#\{i:a_i\ne0\}}},
 \qquad a_i\in\{-1,0,1\},\quad 0\le i\lt n .
~~~

Fix an integer $B\ge2$ and $`\tfrac12\le q<1`$. The vertices have order at least $n$ and satisfy $`Q_{n,x}(1/B)\ge q`$, $`S_n(x)<\sigma n`$, with the same sufficiently small absolute $\sigma$ as in the endpoint graph. The last condition is automatic for all sufficiently large fixed $B$. Join $x,y$ if $x^a=y^b$ for nonzero integers $a,b$ of absolute value at most $X^{1/3}\exp(-n/\sqrt J)$.

Count **distinct orders** $A$ for which some connected component contains at least $n/L$ generators of order $A$. Call this count $`U_p`$. The components can vary with $A$ and no agreement of the ratios is required. For $`0<\lambda\le1`$ fixed let $`V_\lambda`$ be the

~~~math
               \left\lceil X/n^{1+2\lambda}\right\rceil
                     \text{-th largest }U_p
~~~

at this bit length, padding with zeros. For every fixed $B,q$ there are just two possibilities.

* Eventually $`V_\lambda=0`$ for every fixed $\lambda$.
* For every fixed $\lambda$,

~~~math
       \boxed{\displaystyle
       \ln(1+V_\lambda)=(\lambda\ln 2+o(1))\,J/L.}                       \tag{1}
~~~

A **single vertex** at a sufficiently large prime outside [the exclusions (2)](the-multiplicity-of-one-endpoint-ratio-on-a-connected-set-of-generators.md#from-one-occurrence-to-a-positive-fraction-of-primes) forces the second case. The lower bound then holds with the following extra requirements.

* At each prime all the generators belong to **one** component. They are squares and at each order there are at least $cn$ of them, for a fixed $c>0$ depending on the original vertex.
* Across all these orders, primes and lengths, their rational functions $`Q_{n,x}`$ equal the function of that vertex.
* All the orders exceed $\sqrt p/n^2$. At each prime they include every $rd$ with $d\mid D$ for one integer $r$ and one squarefree $D$ with $(\lambda+o(1))J/L$ prime factors.

### Orders above the square root

Let $v$ be the solution of $v^3+v=1$ in $(0,1)$ and put $\theta=1/(3-2v)$. A single vertex as above also forces, at every sufficiently large bit length, at least $\lceil X/n^{2+\theta}\rceil$ primes with

~~~math
       \boxed{\displaystyle
       \exp\left((\ln(1/v)-o(1))J/L\right)
                 \text{ distinct orders in }(\sqrt p,(p-1)/2].}       \tag{2}
~~~

At every order we still have $cn$ generators with **the same function**, squares in one component. The coefficient $\ln(1/v)$ exceeds $0.38$. The upper coefficient from (1) at this prime count is $(1+\theta)(\ln 2)/2$. We have not matched it on the square-root interval.

If [uniform exponential growth of ordinary binary subset sums](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-integer-test-at-the-next-power) fails, the [construction under failure](one-ratio-of-three-digit-counts-shared-by-many-generators.md#the-stronger-conclusion-under-failure) supplies such a vertex for every fixed $B,q$. For the support requirement one can include a sufficiently small additional weight $1/B'$ in that construction, so the automatic support estimate applies. Thus a strict saving in either lower coefficient at even one fixed pair $B,q$ along any subsequence would prove growth. Conversely uniform growth excludes vertices for all sufficiently large fixed $B$ by the same support estimate.

## The upper bound allows different components at all orders

Use $h=\lfloor J^{1/10}\rfloor$. Outside the endpoint exclusions, the [row bound (3) and its proof](the-multiplicity-of-one-endpoint-ratio-on-a-connected-set-of-generators.md#reducing-the-row-length) show that at each counted order all but $O(n\ln^{24}(2h)/h)=o(n/L)$ generators in the chosen component have a row of length at most $h$. In particular some $x$ of order $A$ has $b=x^t$ with $1\le t\le n$ and a collision of two distinct binary words of width at most $h+1$ at $b$. The row is the reduction of a nontorsion unit annihilated by their signed difference.

Put $`I_b=(p-1)/\mathop{\mathrm{ord}}_p(b)`$. Then

~~~math
          A=\mathop{\mathrm{ord}}_p(b)\,g,\qquad
          g=\gcd(A,t)\le n,\qquad g\mid I_b .
~~~

There are at most $`h\,3^{h+1}`$ choices of $b$. The [medium prime factor bound](the-sharp-prime-count-for-large-classes-of-binary-partitions.md#the-number-of-medium-prime-factors) applies to all these nontorsion reductions. Outside $o(X/n^{1+2\lambda})$ primes, each $`I_b`$ has at most $(\lambda+o(1))J/L$ prime factors with multiplicity between $J/L^{10}$ and $\exp(L^4)$. The products of subsets of these factors have count at most $2^{(\lambda+o(1))J/L}$. For $g\le n$, the [small and large factors](the-sharp-prime-count-for-large-classes-of-binary-partitions.md#completing-the-upper-bound-with-no-common-order) contribute $\exp(o(J/L))$ choices after excluding another $o(X/n^{1+2\lambda})$ primes. The number of $b$ also fits this last factor. This proves the upper bound in (1).

## The row used at every order

Fix one original vertex outside the exclusions. By [the row identities (8)](the-multiplicity-of-one-endpoint-ratio-on-a-connected-set-of-generators.md#reducing-the-row-length) there is an integer $m\ge1$ and a nontorsion algebraic unit $\alpha$ satisfying

~~~math
       \min\left(S_m(\alpha)/m,S_{m+1}(\alpha)/(m+1)\right)<\sigma,
       \qquad Q_{m,\alpha}=Q_{\rm original}.
~~~

Here equalities at $\alpha$ are taken in its field. Fix a closed interval $`[a,b_*]`$ of positive length inside $(1/(m+1),1/m)$ on which

~~~math
 ((m+1)u-1)S_m(\alpha)+(1-mu)S_{m+1}(\alpha)<\sigma .
~~~

One exists by the endpoint values. There is a fixed integer $`P_0`$ such that for every $t$ with $`a n\le t\le b_* n`$ and no prime factor at most $`P_0`$, the following holds outside $\exp(4\sigma n+o(n))$ primes, simultaneously for all these $t$. Whenever $\alpha$ reduces to $b$ in the prime field, every $x$ of order at least $n$ with $x^t=b$ is a vertex with the original function. Indeed the [radical degree and binary partition argument](the-multiplicity-of-one-endpoint-ratio-on-a-connected-set-of-generators.md#realizing-every-row-on-the-finite-list) gives full degree $t$ and preserves all binary equalities through $(m+1)t$ positions. Here $`tS_{m+1}(\alpha)\le2\sigma n`$ by the smaller endpoint rate and $`S_{m+1}\le 2S_m`$. The row formula at $u=t/n$ gives the two vertex requirements. All these $x$ for the same $b$ are adjacent using exponents at most $n$.

## A common supply of primes and a coprimality condition

We need two choices of parameters. For (1) use $\xi=\lambda$, $\rho=0$. For (2) use $\xi=\theta$, $\rho=1-\theta$. In either case put

~~~math
       k=\left\lfloor\frac{\xi J-9L}{\ln(5J)}\right\rfloor .
~~~

Choose $D$ as a product of $k$ distinct primes in $[J,5J]$. When $\rho=0$ put $w=1$. Otherwise use primes $`n^\rho<w\le 2n^\rho`$. Write

~~~math
                R=Dw,\qquad D\le n^\xi/J^9,\qquad
                R\le 2n/J^9,\qquad \varphi(R)/R=1-o(1).
~~~

For one choice of $D$ and for all but at most one prime $w$ when $\rho>0$, we claim that there are

~~~math
                        \gg_\alpha X/(n R^2)                          \tag{3}
~~~

primes $p$ in the bit interval with a square reduction $b$ of $\alpha$, $`R\mid I_b`$. Moreover at these primes, for **every** $g\mid R$ we can require

~~~math
 \#\{j:an/g\le j\le b_* n/g,\ (j,p-1)=1,
                  \ j\text{ has no prime factor }\le P_0\}\gg n/g.      \tag{4}
~~~

Constants in (4) and the prime proportion with this extra requirement may depend on the fixed row.

### Avoiding the exceptional character

Let $\beta=\sqrt\alpha$, $K=\mathbb Q(\beta)$ and $`E_s=K(\mu_s)`$. We use the [cyclotomic and radical prime count](many-large-binary-classes-at-one-prime.md#a-primorial-with-at-most-one-deleted-prime), with the following choice of the cyclotomic part.

There are two disjoint choices $`D_1,D_2`$ from the interval by the prime number theorem. For $`s=D_1D_2`$ or $`s=D_i w_1 w_2`$ with two candidate primes $`w_j`$, we have $`\ln\mathcal Q(E_s/K)\ll_K J`$ in the conductor notation of that count. By [Thorner and Zaman, Theorem 3.1](https://arxiv.org/pdf/1803.02823#page=11), for fixed sufficiently small $`c_K>0`$, the product over the characters of $`E_s/K`$ has at most one real zero above $`1-c_K/J`$, counted with multiplicity. The same bound applies to divisors of $s$.

The cyclotomic coordinates at the indicated primes are independent over $K$ for large $n$. Indeed all are unramified in $K$, so its intersection with $`\mathbb Q(\mu_s)`$ is unramified at every finite prime and is $\mathbb Q$ by the discriminant bound. Thus the Galois group over $K$ is the product of the individual groups. If both $`E_{D_i}`$ had a zeta zero in this interval, the character responsible would have to factor through both projections by simplicity, hence be trivial. The fixed $`\zeta_K`$ has no such zero for large $n$. Choose $D$ giving no such zero. Likewise two distinct exceptional $`w_j`$ for $`E_{Dw_j}`$ would force a zero coming from $`E_D`$. This leaves at most one exception when $w$ varies.

For $`E=E_R`$ take $F=E(\beta^{1/R})$. The extension over $E$ is cyclic of odd degree at most $R$, and the [composite conductor bound](a-binary-collision-test-on-larger-composite-cosets.md#prime-supply-with-a-small-squarefree-part) gives $`\ln\mathcal Q(F/E)\ll_K RJ=o(n)`$. Any exceptional real character for $F/E$ is trivial, so the zero just excluded is the only possible obstruction near one. The identity-class count at $X$ and $X/2$ by [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) gives $\gg X/(nR)$ degree-one prime ideals of $E$ splitting completely. Indeed the possible real-zero term is negligible since $n/J\to\infty$, and higher residue degrees cost $`O_K(R\sqrt X)`$. Dividing by $`[E:\mathbb Q]\ll_K R`$ proves (3). At these primes $p\equiv1\bmod R$ and $\beta$ reduces to an $R$-th power, giving the claimed square $b$.

### Keeping a positive fraction of the row interval

Fix a large constant $`U\ge P_0`$. For a prime $\ell\le J^2$ with $\ell\nmid R$, the number of primes from (3) also satisfying $\ell\mid p-1$ is at most

~~~math
                          O_\alpha\left(\frac{X}{n R^2(\ell-1)}\right).
                                                                         \tag{5}
~~~

To see this use the [upper count for a prescribed divisor](the-sharp-prime-count-for-large-classes-of-binary-partitions.md#counting-a-specified-divisor-of-the-index) over $K$ with $u=R$, $z=R\ell$, and radical $\beta$. Only $p\equiv1\bmod z$ and an $R$-th root of the reduction of $\beta$ are needed for the splitting used there. In detail, take $`E=K(\mu_R)`$ and $`F'=K(\mu_z,\beta^{1/R})`$. The commutation and height argument there gives $`[F':K(\mu_z)]\gg_\beta R`$, since the base field and unit are fixed. Indeed any bounded-measure nontorsion unit in $K$ has log measure bounded away from zero. The abelian extension $F'/E$ has $`\ln\mathcal Q(F'/E)\ll_K R\ln(2z)=o(n)`$. The identity-class upper bound is $O(X/(n[F':E]))$ prime ideals. All $[E:K]$ extensions of a qualifying degree-one prime of $K$ split completely, and $`[F':K]\gg_\beta R\varphi(z)\gg R^2(\ell-1)`$. This proves (5).

Discard the $X n^{-6+o(1)}$ or fewer primes with more than $6J/L$ distinct prime factors of $p-1$ at most $n$, by the [factorial moment bound](the-sharp-prime-count-for-large-classes-of-binary-partitions.md#completing-the-upper-bound-with-no-common-order). This is negligible for each (3). The sum of $1/\ell$ over prime divisors of $p-1$ between $J^2$ and $n$ is now $o(1)$, as is the sum over $\ell\mid R$. By (5), on at least half the remaining primes in (3),

~~~math
               \sum_{\substack{U\lt\ell\le n,\ \ell\ {\rm prime}
                                \\ \ell\mid p-1}}\frac1\ell
                            \ll_\alpha 1/U+o(1).
~~~

In each row interval for $j$, exclusion of primes through $U$ leaves at least a constant times $`(b_*-a)n/(g\ln U)`$ integers, by [inclusion and exclusion and the product estimate](the-multiplicity-of-one-endpoint-ratio-on-a-connected-set-of-generators.md#realizing-every-row-on-the-finite-list). Its $`O_U(1)`$ error is negligible since $n/g\ge J^9/2$. The remaining exclusions cost at most $n/g$ times the last reciprocal sum. Taking $U$ sufficiently large proves (4) simultaneously.

## Passing to exact orders

Write $`r=\mathop{\mathrm{ord}}_p(b)`$ and assume $r>n$. For any $g\mid R$ and $j$ in (4), set $t=gj$. For sufficiently large $n$ the prime divisors of $R$ exceed $`P_0`$. All solutions of $x^t=b$ are squares since $t$ is odd and $b$ is a square. Exactly

~~~math
                   \frac{\varphi(rg)}{\varphi(r)}
                       \ge\varphi(g)\ge(1-o(1))g
~~~

solutions have order $rg$. Indeed $rg\mid p-1$ and the power map on generators of order $rg$ has equal fibers over all generators of order $r$, by surjectivity of reduction from the invertible classes modulo $rg$ to those modulo $r$. The factor $j$ permutes the generators. A given solution cannot occur at two different $t\le n$ since its order exceeds $n$. Thus (4) gives $\gg n$ generators of exact order $rg$ for every $g\mid R$, with a common endpoint function outside the row exclusions.

For $T\ge1$, the number of $n$-bit primes at which any reduction of $\alpha$ has order at most $T$ is $`O_\alpha(T^2/n)`$. Indeed the sum of log absolute norms of $\alpha^i-1$ for $1\le i\le T$ is $`O_\alpha(T^2)`$, and each prime costs at least $(n-1)\ln 2$.

For (1) take $w=1$ and $T=\sqrt X/n^2$. The cost is $`O_\alpha(X/n^5)`$, negligible against (3). The row exclusions are also negligible. We retain more than $X/n^{1+2\lambda}$ primes, each with all $2^k$ orders. This proves (1) in the presence of one original vertex. If no such vertex exists beyond the fixed starting length, the number of primes with any vertices is bounded by the endpoint exclusions, which proves the other half of the dichotomy.

## Averaging the extra large prime

For (2) use $\xi=\theta$, $\rho=1-\theta$. Sum (3) with (4) over the $\gg n^\rho/J$ available primes $w$. We already removed primes $p$ with more than $6J/L$ possible choices, since $w\mid p-1$ and $w\le n$. Hence the number of distinct $p$ is

~~~math
             \gg\frac{X}{n D^2 n^\rho J^2}
                \ge \frac{X J^{16}}{n^{1+2\theta+\rho}}
                =\frac{X J^{16}}{n^{2+\theta}} .
~~~

Here we can discard the primes with a reduction of order at most

~~~math
                        T=\sqrt X\,n^{-\theta-\rho/2}.
~~~

The cost is $`O_\alpha(X/n^{2+\theta})`$. After the row exclusions there are still more primes than required. At each one use $g=wd$ for products $d$ of exactly $`j_*=\lceil(v+1/\sqrt L)k\rceil`$ primes of $D$. We have

~~~math
        \ln g\ge \rho J+j_* L
              \ge (\rho+v\theta+\theta/(2\sqrt L))J
              >(\theta+\rho/2)J
~~~

for all sufficiently large $n$, using $\rho+v\theta=\theta+\rho/2$. Hence $rg>\sqrt p$. The square condition gives the upper endpoint $(p-1)/2$.

Finally Stirling's formula gives $`\ln\binom{k}{j_*}=(\theta\mathcal H(v)+o(1))J/L`$ with $\mathcal H(v)=-v\ln v-(1-v)\ln(1-v)$. The equation $1-v=v^3$ gives $\theta\mathcal H(v)=\ln(1/v)$. This proves (2). The gain from varying $w$ is that it costs one power of $n^\rho$ in the number of primes, while multiplying **every** selected order by at least $n^\rho$.
