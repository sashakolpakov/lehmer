# Removing the totient from the prime fractions of binary partitions

Use the [binary partition test (1)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md). Thus $v=D^{A\lceil\sqrt D\rceil}$, $m=v^2$, $\rho=(\ln 2)/b$ for sufficiently large fixed integers $A,b$. At an $m$-bit prime a multiplier of order at least $m$ passes when its first $v$ powers have at most $e^{\rho v}$ binary sums and the differences of words in each class, taken together, have rational rank $v-D$.

At large $D$ every passing input gives a monic irreducible polynomial of degree exactly $D$ by the [rank theorem (7)–(8)](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks). It is unique since it divides every signed relation and the span has codimension $D$. For a root $\alpha$ define

```math
                     e(\alpha)=\min_{j\ge1}\deg(\alpha^j).
```

For a fixed integer $B\ge1$, write $`q_D(B)`$ for the fraction of the $m$-bit primes admitting such an input with $e(\alpha)\le B$. At the finitely many initial degrees we may use zero if the polynomial is undefined. The fraction without this restriction is $`q_D`$. We count a prime just once, even if it admits many inputs from several different fields.

## The divisor expansion

There are real numbers $`a_B(k)`$ such that for every $`0\le t<1`$,

```math
 \boxed{\begin{gathered}
     \sum_{k\ge1}|a_B(k)|k^t<\infty,\qquad
     f_B(D)=\sum_{k\mid D}a_B(k),
      \\ \frac D{\varphi(D)}q_D(B)= f_B(D)+O_{B,N}(D^{-N})
                             \quad\text{for every fixed }N>0 .
 \end{gathered}}                                                       \tag{1}
```

Constants here and below may also depend on $A,b$. The support of $`f_B`$ is a finite union of sets of multiples. On that support $`f_B`$ is bounded above and bounded away from zero with bounds depending on $B$. In particular for arbitrary integers $X\ge0$, $T\ge1$,

```math
   \boxed{\displaystyle
       \sum_{X\lt D\le X+T}\frac D{\varphi(D)}q_D(B)
           = T\sum_{k\ge1}\frac{a_B(k)}k +O_B(1).}                    \tag{2}
```

This allows the interval to start arbitrarily far out. Moreover, for $`\mathop{\mathrm{Re}}s>1`$,

```math
   \sum_{D\ge1}\frac{q_D(B)}{D^s}
    =\frac{\zeta(s)}{\zeta(s+1)}
       \sum_{k\ge1}\frac{a_B(k)\varphi(k)}{k^{1+s}}
         \prod_{\ell\mid k}(1-\ell^{-1-s})^{-1}+E_B(s),                \tag{3}
```

where the product runs over primes. The series multiplying the zeta quotient is holomorphic on $`\mathop{\mathrm{Re}}s>-1`$ and $`E_B`$ is entire. No independence of the different fields is assumed.

## Reduction to finitely many polynomials

Write the minimal polynomial as $P(X)=R(X^n)$ for the largest possible $n$. Then $R$ is the monic irreducible polynomial of $\lambda=\alpha^n$, of degree $d=D/n$, and the gcd of its positive exponents is one. We have $e(\lambda)=e(\alpha)$ by taking common multiples of exponents. The log measures satisfy $`H(\lambda)=H(\alpha)<\rho`$ by the [strict threshold in (4)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#propagation-with-the-same-threshold).

For every $j\ge1$,

```math
              \mathbb Q^{\rm ab}(\lambda^j)=\mathbb Q^{\rm ab}(\lambda).
```

Indeed the extension from left to right is Galois and acts by a subgroup of the $`j`$th roots of unity on $\lambda$. If its order is $r>1$, all the rotations by $`r`$th roots of unity occur as conjugates. Conjugating this assertion gives the same property at each root, contrary to the gcd condition. Thus for $K=\mathbb Q(\lambda)$ the degree $d/[K\cap\mathbb Q^{\rm ab}:\mathbb Q]$ is at most $e(\lambda)$. The [abelian subfield estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives

```math
             d\ll B H(\lambda)
                    \left(\frac{\ln(2d)}{\ln\ln(5d)}\right)^3 .
```

This bounds $d$ in terms of $B$, hence leaves finitely many $R$ by the coefficient bounds for fixed degree and measure. Take the full finite list with $e(\lambda)\le B$, exponent gcd one and $`0<H(\lambda)<\rho`$.

At degree $D$, keep the members with $d\mid D$ and $R(X^{D/d})$ irreducible. These conditions depend only on the valuations of $D$ at finitely many primes, each truncated at a fixed height. Indeed the binomial irreducibility criterion over $K$ tests powers of $\lambda$ in $K$ at primes dividing $D/d$, and the single extra condition when $4\mid D/d$ [as in the cyclotomic containment proof](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment). There are only finitely many primes $\ell$ at which $\lambda$ is an $`\ell`$th power in $K$ since its root there is a nontorsion unit with log measure at most $H(\lambda)/\ell$.

For large $D$ the test for this list reduces exactly to having a root modulo the prime of at least one retained polynomial. To see this, the positive slacks $\rho-H(\lambda)$ are bounded below on the finite list. The [norm and rank calculation](the-prime-fraction-of-one-radical-family.md#when-the-preimages-pass-the-binary-test) applies to each reduction. Also none of the reduced roots can have order below $m$ since a nonzero norm of $\alpha^j-1$ for $`j<m`$ has logarithm at most $`D\ln2+jH(\lambda)<\ln p`$.

The degrees $D$ with at least one retained polynomial form a finite union of sets of multiples. Indeed for each member $\lambda$ choose $j$ with $`K_0=\mathbb Q(\lambda^j)`$ of degree $e(\lambda)$. It contains the norm of $\lambda$ from $K$, a nontorsion unit of log measure at most $H(\lambda)$ since the conjugates over $`K_0`$ differ by roots of unity. Take a unit $\eta$ of least positive log measure in $`K_0`$, choosing one of least degree $d'$ in case of ties. Thus $d'\mid e(\lambda)$ and $d'\mid d$. The exponent gcd for $\eta$ is one, since a substitution would give a power of the same measure in smaller degree. Also $e(\eta)\le d'\le B$, so $\eta$ occurs in the list. The [minimum-unit argument (5)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#propagation-with-the-same-threshold) shows that every radical of the chosen $\eta$ has full degree. Hence its polynomial is retained at every multiple of $d'$. These finitely many sets of multiples cover, and are contained in, the stated support.

## Galois probabilities

Let $`\mathcal E_D`$ be the event that a Haar random element of the absolute Galois group of $\mathbb Q$ fixes at least one root in the retained list at $D$. These are events on finite Galois groups, with the same random element used when comparing different exponents. Write $`Q(D)=\Pr(\mathcal E_D)`$. We have

```math
        q_D(B)=Q(D)+O_{B,N}(D^{-N})                                   \tag{4}
```

for each $N$. Indeed the compositum of the splitting fields is contained in a field obtained from the fixed splitting fields of the list by adjoining $`D`$th roots of unity and at most a fixed number of radicals of degrees dividing $D$. Thus the field degree, the root discriminant and the log discriminant are polynomially bounded in $D$, by the [derivative estimate (9)](the-prime-fraction-of-one-radical-family.md#passing-to-primes-with-a-growing-degree). They are negligible compared with any fixed positive power of $m$. In [Cojocaru, Fouvry and Murty, Theorem 2.4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/25D6EF9E08627D9EC8BE29188F4B84D8/S0008414X00025438a.pdf/div-class-title-the-square-sieve-and-the-lang-trotter-conjecture-div.pdf#page=7), the required lower bound on $\ln x$ is polynomial in $D$, and both errors divided by $x/\ln x$ are $`O_{B,N}(D^{-N})`$ at $x=2^{m-1},2^m$, including the possible real zero term. This proves (4) by counting the union of the relevant conjugacy classes. No primes in this dyad divide the individual polynomial discriminants for large $D$ by Hadamard. The fixed point condition then detects exactly the existence of a reduced root.

Set $`f_B(D)=DQ(D)/\varphi(D)`$. The [single polynomial bounds (1), (4), (5)](the-prime-fraction-of-one-radical-family.md#counting-fixed-points) compare the probability for an individual member with $\varphi(n)/n$ up to fixed positive factors, $n=D/d$. This is comparable with $\varphi(D)/D$ since $d$ is bounded. Take one member for the lower bound and sum over all for the upper bound. This proves both bounds on $`f_B`$ on its support.

We record an estimate with additional conditions on the cyclotomic action. Write $`u_\ell`$ for the multiplier of the random element on the roots of unity of $\ell$-power order, viewed in $`\mathbb Z_\ell^\times`$. In a fixed prime factorization of $D$, for any set $J$ of primes and positive integers $`h_\ell`$, the following event will be useful. Require a fixed root above a conjugate of $\lambda$ at exponent $n=D/d$, and $`u_\ell\equiv1\bmod\ell^{h_\ell}`$ for $\ell\in J$. Its probability is at most

```math
       C_B\prod_{\ell\in J}
       \frac{\ell^{-\min(h_\ell,v_\ell(n))}}{\varphi(\ell^{h_\ell})}.
                                                                         \tag{5}
```

Here $`v_\ell`$ denotes the $\ell$-adic valuation. For a specified conjugate condition first on fixing it. Take the group on all $`M`$th roots above that conjugate, with $M$ the least common multiple of $n$ and the prescribed prime powers. Its index in the full affine group is bounded by a constant for this fixed list, by the [affine index bound (3)](the-prime-fraction-of-one-radical-family.md#affine-action-and-a-bounded-index). Thus one may bound the probability in the full group and multiply by a constant. There the multiplier is uniform and independent of the uniform translation. The fixed point equation modulo $n$ requires divisibility of the translation by $\gcd(u-1,n)$, with $u$ the multiplier. This gives (5) by the Chinese remainder theorem and a sum over the finitely many conjugates.

## Mixed differences in the prime exponents

Choose a finite set $S$ of primes containing 2, all factors of the fixed degrees $d$, all primes involved in the retention conditions, and all primes ramified in the splitting fields of the original $R$. Define

```math
           b_0(D)=Q(D)\prod_{\ell\mid D,\ \ell\notin S}
                              (1-1/(\ell-1))^{-1}.
```

We use Möbius inversion, writing $`b_0(D)=\sum_{k\mid D}g(k)`$. We claim

```math
       |g(D)|\le C_B C_0^{\omega(D)}
          \prod_{\ell^a\parallel D} \ell^{-w(a)},\qquad
         w(1)=2,\qquad w(a)=2a-1\quad(a\ge2),                        \tag{6}
```

with $\omega(D)$ the number of distinct prime factors. The important point is that the estimate multiplies over all primes tested simultaneously.

Separate the primes $\ell\notin S$ with $\ell\parallel D$ into a set $J$. Take the first differences in their exponents from zero to one. If $`D_0`$ is coprime to the primes of $J$, adjoining those primes gives exactly

```math
   \sum_{I\subseteq J}(-1)^{|J|-|I|}
          b_0\left(D_0\prod_{\ell\in I}\ell\right)
      = \left(\prod_{\ell\mid D_0\prod_{p\in J}p,\ \ell\notin S}
                         (1-1/(\ell-1))^{-1}\right)
        \Pr\left(\mathcal E_{D_0\prod_{\ell\in J}\ell},
                      \quad u_\ell\equiv1\bmod\ell\ (\ell\in J)\right).
                                                                         \tag{7}
```

For one new prime $\ell$, when $`u_\ell\not\equiv1\bmod\ell`$, every fixed root at the old exponent has a fixed $`\ell`$th root above it. This follows by solving the affine fixed point equation modulo $\ell$. Conversely every new fixed root gives an old one by powering. The retained members are unchanged. The cyclotomic field of order $\ell$ is disjoint from the old splitting field since every nontrivial subfield ramifies at $\ell$ and the old field is unramified there, by the same derivative bound as in (4). Thus this part of the probability is exactly $(1-1/(\ell-1))$ times the old probability, also with all previously imposed congruences. Subtracting the normalized old probability isolates $`u_\ell\equiv1\bmod\ell`$. This proves (7) by induction.

Now take all remaining first differences from exponent $a-1$ to $a$ in (7). For $\ell\notin S$ with $a\ge2$ the normalizing factor is unchanged. If $`u_\ell\not\equiv1\bmod\ell^a`$, the indicator does not change either. Indeed the fixed point equation at a given conjugate has the same solvability modulo the two exponents, since the gcd of the multiplier minus one with the exponent has not increased. This is a pointwise assertion, valid with any other prime conditions. It follows that the whole mixed difference is supported where $`u_\ell\equiv1\bmod\ell^a`$ at **every** such prime.

For each $\ell\in S$ choose $`k_\ell`$ larger than the fixed retention thresholds and every $`v_\ell(d)`$. When $`a>k_\ell`$, the same argument requires $`u_\ell\equiv1\bmod\ell^{a-k_\ell}`$. Indeed the exponent in the affine equation is $D/d$ for a retained member of degree $d$ and its $\ell$-valuation at the upper choice is $`a-v_\ell(d)`$. The low valuations in $S$ impose no needed condition and are absorbed into $`C_B`$.

Expand those remaining differences on the intersection of these necessary conditions. There are at most $2^{\omega(D)}$ terms with normalizing factors at most $2^{\omega(D)}$. Apply (5) and sum over the fixed list. At $\ell\in J$ the upper exponent in (7) is present and the cost is $1/(\ell(\ell-1))$. At $\ell\notin S$ with $a\ge2$ the smaller exponent is still at least $a-1$ in valuation and the cost is at most $\ell^{1-a}/\varphi(\ell^a)$. For $\ell\in S$ of high valuation the cost is $`O_B(\ell^{-2a})`$. This proves (6).

## Summation and the remaining contribution

For $`t<1`$ the majorant in (6) gives a convergent product for $`\sum_D |g(D)|D^t`$, since for each prime its nonconstant terms are bounded by

```math
             C_0\left(\ell^{t-2}+
                     \frac{\ell^{2t-3}}{1-\ell^{t-2}}\right).
```

To change from $`b_0(D)`$ to $`f_B(D)`$ the extra factor at a prime outside $S$ dividing $D$ is

```math
                 \frac{1-1/(\ell-1)}{1-1/\ell}
                            =1-\frac1{(\ell-1)^2}.
```

At a prime in $S$ it is $\ell/(\ell-1)$. Therefore the extra product also has a divisor expansion absolutely summable with weight $k^t$ for $`0\le t<1`$. Multiplying divisor expansions combines indices $k,l$ by their least common multiple, whose $`t`$th power is at most $k^t l^t$. This proves (1) using (4). Counting multiples of each $k$ with error at most one gives (2). For (3) sum $\varphi(D)/D^{1+s}$ over multiples of $k$ by Euler products. On $`\mathop{\mathrm{Re}}s\ge-1+\epsilon`$ the finite product in (3) is $`O_{\epsilon,\eta}(k^\eta)`$ for every $\eta>0$ since its local factors tend uniformly to one. The indicated convergence follows from (1), and the prime transfer error gives the entire function.

In particular if $`q_D(B)`$ is the full $`q_D`$ for all sufficiently large $D$ at some fixed threshold, the normalized sum (2) has a bounded error at every length. The [contribution of growing degrees](the-contribution-of-small-degree-powers-on-short-intervals.md) is subject to a separate bound with a restricted range for $B$.

There is a test for uniform growth with **no** bound on $e(\alpha)$. Namely for one fixed sufficiently large $b$ it suffices to have

```math
       \liminf_{T\to\infty}\ \inf_{X\ge0}
           \frac1T\sum_{X\lt D\le X+T}\frac D{\varphi(D)}q_D=0            \tag{8}
```

over integers $X,T$. In fact, if growth fails then there is a fixed small unit at this threshold. Take $B$ to be its degree. For every sufficiently large multiple of the degree of a least-measure unit in its field, the corresponding $`f_B`$ is bounded below by a positive constant. Thus (2) gives a positive lower bound in (8). Conversely uniform growth gives eventual vanishing for one threshold by the [original criterion](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md). In (8) the length may grow arbitrarily slowly compared with the starting degree. Proving (8) remains open.
