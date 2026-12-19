# A linear count of powers of small measure at one unit

Let $\beta$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Let $h(K)$ be the least positive log Mahler measure of a unit in $K=\mathbb Q(\beta)$. This minimum exists by bounded degree and coefficient finiteness, since the field contains $\beta$. Assume $H<2h(K)$ and that the positive exponents of its minimal polynomial have gcd one. Put $E_q=\mathbb Q(\beta^q)$ and $e_q=[K:E_q]$.

**Theorem.** Uniformly in the unit, for all real $Y,T\ge1$,

~~~math
    \boxed{\displaystyle
     \sum_{1\le q\le Y}e_q\ll Y,\qquad
     \#\{q\ge1:\ln M(\beta^q)\le TH\}
                 =\#\{q\ge1:q/e_q\le T\}\ll T .}                     \tag{1}
~~~

The second count includes every $1\le q\le T$. It has no upper cutoff on the exponent. The sum and count use the simultaneous action on the powers of **one** unit. This is another proof of the [uniform power averages](../2026-12-18/uniform-averages-of-the-degree-loss-over-all-powers.md) in the form needed for a comparison within one field. A [twist argument](a-quadratic-bound-on-every-dense-list-of-powers.md#counting-all-the-exponents-at-once) treats a more general height normalization. The earlier [divisor list](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md) gives $T^{1+o(1)}$ for the count.

## A convergent sum over cyclic subgroups

Take $N$ to be the least common multiple of the orders of all roots of unity occurring as a conjugate of $\beta$ divided by $\beta$. By the [common group construction](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged), the group $G=\mathrm{Gal}(K/E_N)$ is abelian and contains $G_q=\mathrm{Gal}(K/E_q)$ of order $e_q$ for every $q$. We recall three properties proved there.

1. We have $e_q\mid q$. For every prime $p\mid e_q$ the field $E_q$ contains $\mu_p$, the roots of unity of order dividing $p$. Indeed the [factorization (3)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) has $ef/u=1$ by $H<2h(K)$, since the competitor unit in that proof belongs to $E_q\subseteq K$, so $e_q$ divides the part $A$ supported on these primes.
2. We have $K\subseteq E_q(\mu_D)$ with $`D=\mathop{\mathrm{rad}}(q)`$ if $4\nmid q$, and $`D=2\mathop{\mathrm{rad}}(q)`$ otherwise, by the same factorization proof.
3. The odd Sylow subgroups of $G$ are cyclic. The Sylow subgroup at two is cyclic or a product of a cyclic group and a group of order two. Thus $G$ has at most three cyclic subgroups of any given prime power order, and each $G_q$ has a cyclic subgroup of order at least $e_q/2$. See the [prime power subgroup count](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#one-prime-preserving-almost-every-index).

For a cyclic subgroup $W\le G$ write $b_W$ for the order of $\sigma(\beta)/\beta$ for a generator $\sigma$. This is independent of the generator because $W\subseteq G_q$ exactly when $b_W\mid q$. In particular $|W|$ divides $e_{b_W}$ and hence $b_W$. The trivial group has $b_W=1$. We claim

~~~math
                   \sum_{W\le G\ {\rm cyclic}}\frac{|W|}{b_W}
                                \ll 1 .                               \tag{2}
~~~

This proves both estimates. Indeed summing the orders of the cyclic subgroups of $G_q$ bounds its size from above since they cover it. Each $W$ occurs for at most $Y/b_W$ indices through $Y$. For the second estimate note $\ln M(\beta^q)=qH/e_q$ by summing over embeddings. If $q/e_q\le T$, choose a cyclic $W\le G_q$ with $|W|\ge e_q/2$. Then $b_W\mid q$ and $q\le2T|W|$, giving at most $2T|W|/b_W$ choices for this $W$.

## Primes forced by the action

To each cyclic $V\le G$ of prime power order $r^j>2$ assign one prime $p=p(V)$ as follows. With $b=b_V$, the field $K$ contains $\mu_b$, hence also $\mu_D$ of property 2 at $q=b$. Thus $K=E_b(\mu_D)$. A generator of $V$ fixes $E_b$ and acts with order $r^j$ on $\mu_D$. The action on fourth roots has order at most two. By the prime power order, on at least one $\mu_p$ with $p\mid b$ the action has order $r^j$. Choose such a $p$. In particular

~~~math
                           r^j\mid p-1 .
~~~

Whenever $V\subseteq G_q$, we have $p\mid b\mid q$ and $\mu_p$ is not contained in $E_q$, so $p\nmid e_q$ by property 1.

For a cyclic $W$ use the distinct primes assigned to its primary subgroups of order greater than two, taking just the full Sylow subgroup in $W$ for each prime. Each assigned prime divides $b_W$ and is coprime to $|W|$ by taking $q=b_W$. Their product therefore divides $b_W/|W|$.

Write $a_{p,r}$ for the number of subgroups of $r$-power order greater than two assigned to $p$. Put

~~~math
                         D_p=\prod_r(1+a_{p,r}).
~~~

Choosing a primary subgroup at each prime determines $W$. Allowing independent choices at the different assigned primes can only increase the sum, since this allows repetition of the same base prime $r$ at different $p$. The omitted primary subgroup of order two has at most three choices when present. Hence

~~~math
                   \sum_W\frac{|W|}{b_W}
                    \le4\prod_p\left(1+\frac{D_p-1}{p}\right).        \tag{3}
~~~


## Uniform convergence of the product

By property 3, $a_{p,r}\le3v_r(p-1)$, so $D_p\le\tau(p-1)^3$ with $\tau$ the divisor count. This is $O_\epsilon(p^\epsilon)$ for every $\epsilon>0$ by bounding each factor $(1+j)^3$ by $r^{\epsilon j}$ outside a finite set of primes and allowing a constant at each remaining prime.

In a dyadic block $P\le p<2P$, at most $3\sqrt{2P}$ primes receive an assignment of order $\le\sqrt{2P}$. Their total contribution to $\sum_p (D_p-1)/p$ is $O(P^{-1/4})$. Every remaining $p$ can receive assignments from at most one base $r$, since orders of distinct prime bases would be coprime divisors of $p-1$ with product exceeding $2P$. Thus $D_p-1$ for these primes counts the assignments exactly. The terms of order $r^j$, $j\ge2$, cost at most $\sum_r\sum_{j\ge2}3/r^j<\infty$ in all blocks.

For an assignment of order $r$ write $p=kr+1$. There are at most three assignments per $r$. Those with $k>\ln^2 r$ cost at most $\sum_{r\ge3}3/(r\ln^2 r)<\infty$. For a dyadic block $R\le r<2R$ and smaller $k$, use

~~~math
 \#\{R\le r<2R:r,\ kr+1\ {\rm both\ prime}\}
          \ll \left(\frac{k}{\varphi(k)}\right)^2\frac{R}{\ln^2 R}.   \tag{4}
~~~

For each pair there are at most three assignments. Summing (4) with weight $3/(kR)$ through $k\le\ln^2(2R)$ gives

~~~math
                 \ll\frac{(1+\ln\ln(2R))^4}{\ln^2 R}
~~~

for large $R$, since $(k/\varphi(k))^2\le\tau(k)^2\le\tau_4(k)$ and $\sum_{k\le K}\tau_4(k)/k\le(1+\ln K)^4$. Here $\tau_4$ counts ordered factorizations into four positive integers, and the pointwise bound follows on prime powers. The displayed estimate is summable over dyadic $R$. This proves (2) by (3).

## An elementary sieve for the two primes

Here is a proof of (4) to make uniformity in $k$ explicit. For large $R$ set $z=R^{1/10}$. Work with odd squarefree indices. Let $\nu_l$ count the roots of $x(kx+1)$ modulo $l$, extended multiplicatively from odd primes, where the count is two unless $l\mid k$, when it is one. Put $g(d)=\nu_d/d$ and use the multiplicative function $h$ given by $h(l)=g(l)/(1-g(l))$ on these primes. With $\mu$ the Möbius function, put

~~~math
      B=\sum_{f\le z} h(f),\qquad
      \lambda_d=\frac1{g(d)B}\sum_{\substack{f\le z\\d\mid f}}
                                  \mu(f/d)\mu(f)h(f)
             \qquad(d\le z).
~~~

We have $\lambda_1=1$ and $|\lambda_d|\le d$. When both numbers are prime the only divisor up to $z$ of their product is one. Thus the sum over all integers $x\in[R,2R)$ of $`(\sum_{d\mid x(kx+1),\,d\le z}\lambda_d)^2`$ bounds the desired count. Expanding the square gives

~~~math
       R\sum_{a,b\le z}\lambda_a\lambda_b g([a,b])+O(z^6)
                              = R/B+O(z^6).
~~~

Here $[a,b]$ denotes lcm. The counting error per pair before weights is at most $[a,b]$. For the equality use

~~~math
  g([a,b])=g(a)g(b)\sum_{m\mid(a,b)}\frac1{h(m)},\qquad
  \sum_{m\mid d,\ d\le z}g(d)\lambda_d=\mu(m)h(m)/B
~~~

for $m\le z$, by Möbius inversion.

For $f$ coprime to $2k$, $h(f)\ge2^{\omega(f)}/f$ where $\omega$ counts distinct prime factors. Count ordered factorizations $f=ab$ with $a,b\le\sqrt z$ and $(ab,2k)=1$. From their total harmonic weight remove pairs where either factor is divisible by the square of an odd prime or both are divisible by that prime. By scaling, the removed fraction is at most $3\sum_{j\ge3,\ j\ {\rm odd}}j^{-2}<1$. Every retained pair has squarefree product. Therefore

~~~math
 B\gg\left(\sum_{\substack{a\le\sqrt z\\(a,2k)=1}}\frac1a\right)^2
            \gg\left(\frac{\varphi(k)}{k}\ln z\right)^2.
~~~

For the last inequality remove primes dividing $2k$ one at a time, losing at most the reciprocal of that prime as a fraction of the current sum. This proves (4).
