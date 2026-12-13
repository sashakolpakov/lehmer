# The mean number and exponent distribution of short power preimages

Let $`P`$ be the minimal polynomial of a fixed nontorsion algebraic unit, with $`P(T^b)`$ irreducible for every $`b\ge1`$. Every nontorsion unit yields such a source of no larger Mahler measure by passing to a primitive unit on its line. For primes $`p\in[X,2X]`$, put $`f_p(b)=\#\{y\in\mathbb F_p^\times:P(y^b)=0\}`$. Write $`\mathbb E_X`$ for the uniform prime mean in the dyad. In this note $`B=B(X)\to\infty`$ and $`\limsup \log B/\log\log X\le1`$. In particular any fixed multiple of $`\log X`$ is allowed. [Primitive sources and binary support](binary-sums-at-power-preimages-of-a-fixed-unit.md).

The prime mean of the number of distinct high-order preimages with $`1\le b\le B`$ is $`(1+o(1))B`$. Its leading coefficient is one for every fixed source. This remains true after discarding any density-zero set of primes. Moreover the exponents are equidistributed *within each prime in prime-mean discrepancy*. With $`N_p(u)=\sum_{b\le uB} f_p(b)`$ for $`0\le u\le1`$,

```math
     \mathbb E_X\sup_{0\le u\le1}
            \frac{|N_p(u)-uN_p(1)|}{B}\longrightarrow0 .               \qquad (1)
```

The normalization $`N_p(1)/B`$ varies with $`p`$. It has a limiting probability law with finite mean one and unbounded support. The same random normalization governs every fixed subinterval of exponents. All statements refer to fixed $`P`$ as $`X`$ tends to infinity.

## Removing the large divisors of the exponent

Let $`c_p(t)=\sum_{v\mid t}\mu(t/v)f_p(v)`$. Fixing a primitive root modulo $`p`$ shows that $`f_p(b)=f_p(\gcd(b,p-1))`$. Möbius inversion then gives $`c_p(t)=0`$ unless $`t\mid p-1`$ (cancel the two adjacent valuations at a prime where $`t`$ exceeds $`p-1`$ in valuation). For $`v\mid p-1`$ let $`S_p(v)`$ count roots of $`P`$ that are $`v`$th powers. Then $`f_p(v)=vS_p(v)`$.

We use the cyclotomic splitting estimate from the [prime-mean upper bound](how-many-exceptional-multipliers-come-from-power-preimages.md#the-prime-mean-through-every-fixed-power-of-the-logarithm). For $`Y=c_P\log X/\log\log X`$, $`s\mid v\mid t\le B`$, and $`s\le Y`$, it gives

```math
   \mathbb E_X[\mathbf1_{t\mid p-1} v S_p(v)]
                         \ll_P \frac{v}{s\varphi(t)} .                 \qquad (2)
```

In fact each such root supplies $`s`$ distinct degree-one primes in the root field of $`P(T^s)`$ which split upon adjoining $`\zeta_t`$. This extension is abelian, of relative degree $`\gg_P\varphi(t)`$ and conductor dividing the ray modulus over $`t`$ with the infinite places included. The root field has log discriminant $`O_P(s\log(2s))`$. These are the hypotheses used for the identity-class upper bound in the linked proof. The factor $`v`$ in (2) stays outside the prime count. [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1606.09238#page=3).

The following absolute tail tends to zero in the iterated limit.

```math
   \lim_{T\to\infty}\limsup_{X\to\infty}
                  \sum_{T\lt t\le B}\frac{\mathbb E_X|c_p(t)|}{t}=0 .    \qquad (3)
```

Indeed (2), with $`t=vu`$ and $`\varphi(vu)\ge\varphi(v)\varphi(u)`$, bounds this sum by a constant times

```math
        \sum_{T\lt vu\le B}
          \frac{1}{s(v)\varphi(v)}\frac{1}{u\varphi(u)} ,
```

where $`s(v)`$ can be any divisor of $`v`$ up to $`Y`$. The restrictions from $`\mu(u)`$ can be dropped in this bound. For $`v\le Y`$ choose $`s(v)=v`$. This part is bounded by the tail of an absolutely convergent double series. For $`v>Y`$ with a prime factor $`q>Y`$, write $`v=qw`$. Eventually $`w<Y<q`$ because $`B<Y^2`$. Choose $`s(v)=w`$. The resulting bound is $`O(\sum_{Y<q\le B}1/(q-1))=o(1)`$ by Mertens' estimate and the specified scale of $`B`$. Finally, for $`Y`$-smooth $`v>Y`$, take $`R=(\log(2B))^2`$. If one prime factor is at least $`R`$, use that prime. Otherwise multiply factors until their product first reaches $`R`$. This gives $`R\le s(v)\le Y`$ since $`R^2<Y`$ eventually. The bound here is $`O(\log(2B)/R)=o(1)`$ using $`\sum_{v\le B}1/\varphi(v)\ll\log(2B)`$. The latter and $`\sum 1/(u\varphi(u))<\infty`$ follow from $`v/\varphi(v)=\sum_{h\mid v}\mu^2(h)/\varphi(h)`$ and the convergent Euler product for the resulting squarefree series. This proves (3).

## The arithmetic normalization at a single prime

For fixed $`T`$ set $`Z_{p,T}=\sum_{t\le T}c_p(t)/t`$. This is bounded independently of $`p`$, with a bound depending on $`P,T`$. Möbius inversion gives $`N_p(u)=\sum_{t\le uB}c_p(t)\lfloor uB/t\rfloor`$. Uniformly for all $`u\in[0,1]`$,

```math
      |N_p(u)/B-u Z_{p,T}|
           \le O_{P,T}(B^{-1})+\sum_{T\lt t\le B}|c_p(t)|/t .
```

Each fixed $`f_p(v)`$ has prime mean tending to one by Chebotarev and transitivity on the roots of the irreducible polynomial $`P(T^v)`$ (the mean number of fixed points is the number of orbits). Consequently $`\mathbb E_X Z_{p,T}\longrightarrow1`$. The preceding approximation and (3) yield the asserted mean and (1). They also prove uniform integrability of $`N_p(1)/B`$, by approximation in mean by bounded variables. Its mean contribution on a set of relative prime density tending to zero is therefore $`o(1)`$.

More explicitly, take a Haar-random element $`\sigma`$ of the Galois group of the compositum of all the splitting fields $`P(T^v)`$. Replace $`f_p(v)`$ in each fixed truncation by the number of roots fixed by $`\sigma`$, giving $`Z_T(\sigma)`$. Chebotarev identifies all joint laws at fixed truncations in the limit. Applying (3) first to any *finite* tail shows that $`Z_T`$ is Cauchy in $`L^1`$. Call the limit $`Z`$. The same bounded truncation argument gives convergence in distribution $`N_p(1)/B\Rightarrow Z`$, where $`Z\ge0`$ and $`\mathbb E Z=1`$. For any fixed primorial $`m`$, the primes splitting completely in the field of $`P(T^m)`$ have a positive lower proportion on which at least $`cB\tau(m)/\log z`$ preimages occur, where $`z`$ is the largest prime of $`m`$ enlarged to include the ramified primes of $`P`$. The fixed-wheel proof works at every $`B\to\infty`$. Since this coefficient is unbounded as $`m`$ grows, the limiting law gives positive mass above every fixed bound. [Fixed-wheel construction](how-many-small-ramified-fields-represent-residues-at-one-prime.md#how-many-arbitrary-exceptions-the-equivalence-permits).

These counts agree with counts of distinct multipliers of order at least $`(\log_2p)^2`$ off a set of $`(\log X)^{O_P(1)}`$ primes per dyad. Indeed different $`b`$ give distinct irreducibles $`P(T^b)`$. Their pairwise resultants have logarithms polynomial in $`B`$ by Hadamard's bound on the Sylvester matrices. If $`y`$ has small order then $`y^b`$ is a root of $`P`$ of small order, and the prime divides one of the nonzero resultants $`\mathrm{Res}(P,T^j-1)`$ for $`j\le(\log_2(2X))^2`$. The same pairwise argument separates finitely many sources whenever all their dilated irreducibles are distinct. Uniform integrability allows these primes to be discarded in the means.

## Within-prime discrepancy for every fixed power of the logarithm

Estimate (1) also holds when $`B\le(\log X)^{A_0}`$ tends to infinity for any fixed $`A_0>0`$. At this longer scale the limiting mean-one assertion above is asserted only in its original range. To prove the discrepancy estimate, use (2) in the polylogarithmic range of the linked prime-mean upper bound, taking $`c_{P,A_0}`$ in $`Y`$. The difference between $`\lfloor uB/t\rfloor`$ and $`u\lfloor B/t\rfloor`$ has absolute value at most one. Thus it suffices to bound $`B^{-1}\sum_{t\le B}\mathbb E_X|c_p(t)|`$. Relative to the proof of (3), each summand gains the factor $`t/B`$.

Write $`t=vw`$ and write $`v=hr`$, with $`h`$ its full $`Y`$-smooth part and $`r`$ having all prime factors larger than $`Y`$. When $`h>Y`$, take $`s(v)\ge R=(\log(2B))^2`$ as before. Using $`t/B\le1`$, this costs $`O(\log(2B)/R)=o(1)`$. When $`h\le Y`$, take $`s(v)=h`$. The remaining sum is bounded by a constant times

```math
    \sum_{w,h\ge1}\frac1{w\varphi(w)h\varphi(h)}
        \sum_{\substack{r\le L\\r\ {\rm is}\ Y{\rm\!-\!rough}}}
                  \frac{r}{L\varphi(r)},\qquad L=\frac B{wh},
```

where the inner sum is zero for $`L<1`$ and includes $`r=1`$ otherwise. The ratio $`r/\varphi(r)`$ is bounded uniformly since $`r\le B`$ has $`O_{A_0}(1)`$ prime factors above $`Y`$, counted with multiplicity. For each fixed $`w,h`$, first sieve $`r`$ by any fixed set of primes up to $`z`$. The limiting upper proportion left is at most $`\prod_{q\le z}(1-1/q)`$, which tends to zero. The outer weights are summable, so dominated convergence proves (1).

## The binary support distribution

Take $`B=A\log X`$, $`n=\lceil C\log p\rceil`$, with fixed positive $`A,C`$. Write $`s_j`$ for the number of binary sums at the source unit on $`j`$ sites. Let $`g`$ be the piecewise linear interpolation of $`j\mapsto\log s_j`$ for $`j\ge0`$, and set

```math
                       F(t)=\min(1,t g(C/t)), \qquad t>0 .
```

For any bounded continuous test function $`\psi`$ on $`[0,1]`$, the prime mean of the following absolute difference tends to zero, with the inner sum over roots of $`P(y^b)=0\bmod p`$:

```math
 \left|
    \frac{1}{\log X}\sum_{b\le A\log X}\sum_y
       \psi\!\left(\frac{\log|S_n(y)|}{\log p}\right)
       -\frac{N_p(1)}{A\log X}\int_0^A\psi(F(t))\,dt
 \right| .                                                            \qquad (4)
```

To prove this, restrict first to $`t=b/\log X\ge a>0`$. The [simultaneous support estimate (4)](binary-sums-at-power-preimages-of-a-fixed-unit.md#exact-equalities-and-support-size-after-reduction) identifies the support exponent with $`F(t)+o(1)`$ uniformly there off a density-zero prime set. Its contribution to the mean is negligible by uniform integrability. On $`[a,A]`$ continuous test functions of $`F(t)`$ can be approximated by step functions and (1) handles every interval. The omitted part has expected mass $`O(a)+o(1)`$ by (1); let $`a`$ decrease to zero. At any threshold $`0<\delta<1`$ with $`\{t:F(t)=\delta\}`$ of measure zero, the same conclusion holds for the indicator of support at most $`p^\delta`$ by continuous approximation. Thus the prime mean of the count divided by $`\log X`$ tends exactly to the length of $`\{0<t\le A:F(t)<\delta\}`$. In (4) the source and its finite block counts are fixed. A logarithmic bound uniform over all sources remains open.

The first $`\min(d,j)`$ powers of the source are rationally independent, where $`d=\deg P`$. Hence $`F(t)\ge\min(1,\log(2)\min(C,dt))`$. If $`\delta<\min(1,C\log2)`$, the leading mean contribution below this threshold from one fixed source is at most $`\delta/(d\log2)`$ per $`\log X`$. The same upper bound for the limit superior holds at an atom of the profile, by bounding the closed sublevel set. This bounds how much a single source can contribute to the small-support count on average, including when a positive proportion of primes have arbitrarily large fixed multiples of that mean.
