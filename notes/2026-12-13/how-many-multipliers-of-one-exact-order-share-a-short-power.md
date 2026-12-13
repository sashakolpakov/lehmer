# How many multipliers of one exact order share a short power

Let $`x`$ generate a cyclic group of order $`m`$. For an integer $`t\ge3`$, let $`U_m(t)`$ consist of the generators $`z`$ for which $`z^b=x^a`$ for some $`1\le a,b\le t`$. Uniformly for every $`m>t^2`$,

```math
  |U_m(t)|\gg \frac{t^2}{\ln t}
    \exp\!\left(\big[1+2\ln(\sqrt3-1)\big]
             \sum_{\substack{3\le q\le t\\q\nmid m}}\frac1q\right).    \tag{1}
```

All sums with index $`q`$ below run over primes. The bracket is positive. Thus there are at least $`c t^2/\ln t`$ distinct generators at the same exact order with absolute $`c>0`$.

## Disjoint reduced fractions and additive orders

Write $`z=x^u`$ with $`u\in(\mathbb Z/m)^\times`$. For each odd squarefree $`d\mid m`$ with $`d\le t`$, put $`J(d)=\prod_{q\mid d}(q-2)`$. Take positive coprime $`r,s\le t/d`$ with $`(rs,2m)=1`$ and let $`v=rs^{-1}\bmod m`$. Look at the units $`u=v+w`$ for which $`w`$ has exact additive order $`d`$. There are at least $`J(d)`$ such units. Indeed write $`w=(m/d)j`$ with $`j\bmod d`$ a unit. For a prime dividing $`m/d`$, the sum remains a unit at that prime. At each prime $`q\mid d`$ not dividing $`m/d`$, $`j`$ must avoid zero and one further residue. The Chinese remainder theorem proves the claim, also for $`d=1`$. Every such exponent satisfies $`(ds)u\equiv dr\bmod m`$.

Two constructions giving the same $`u`$ satisfy $`(dr)(d's')\equiv(d'r')(ds)\bmod m`$. Both positive products are at most $`t^2<m`$, so the fractions are equal as rationals. Coprimality determines $`r,s`$ uniquely, after which the additive order determines $`d`$. This proves disjointness even when several unreduced witnesses belong to the same generator.

## Coprime pairs in a divisor-closed family

Put $`c_0=\sqrt3-1`$. If $`R`$ is any finite divisor-closed set of squarefree integers and $`\omega(r)`$ counts distinct prime factors, then

```math
  |\{(r,s)\in R^2:(r,s)=1\}|
                         \ge\left(\sum_{r\in R}c_0^{\omega(r)}\right)^2.  \tag{2}
```

To prove this, write the indicator of coprimality as a product of one exclusion per prime. Sum over $`r,s\in R`$. Replace one prime exclusion at a time by the factor $`c_0^{\mathbf 1_{q\mid r}+\mathbf 1_{q\mid s}}`$. Conditional on every exponent at the other primes, the allowed exponents of $`q`$ on either side are empty, $`\{0\}`$ or $`\{0,1\}`$, by divisor closure. If both sides are nonempty and respectively zero, one or two sides allow the exponent one, the original pair counts are $`1,2,3`$, respectively. The replacement gives $`1,1+c_0,(1+c_0)^2`$, never larger. All other prime weights are constant during this replacement. After the last replacement the sum factors, proving (2).

## Combining the contributions of the divisors of the order

Apply (2) with $`R_d`$ the squarefree positive integers $`r\le t/d`$ coprime to $`2m`$. Write $`D`$ for the odd squarefree divisors of $`m`$ up to $`t`$. The disjoint families above and weighted Cauchy–Schwarz give

```math
 |U_m(t)|\ge\sum_{d\in D}J(d)
            \left(\sum_{r\in R_d}c_0^{\omega(r)}\right)^2
 \ge \frac{\displaystyle\left(\sum_{a\le t,\ a\ {\rm odd\ squarefree}}
                           c_0^{\omega_{\rm out}(a)}\right)^2}
           {\displaystyle\sum_{d\in D}J(d)^{-1}},                      \tag{3}
```

where $`\omega_{\rm out}(a)`$ counts the prime divisors of $`a`$ outside $`m`$. The second numerator uses the unique decomposition $`a=dr`$ with $`d=(a,m)`$ and $`r\in R_d`$. The denominator is bounded by

```math
  \prod_{\substack{3\le q\le t\\q\mid m}}\left(1+\frac1{q-2}\right)
        \ll \exp\!\left(\sum_{\substack{3\le q\le t\\q\mid m}}1/q\right),
```

since the difference of the individual log term and $`1/q`$ is $`O(q^{-2})`$.

Let $`S(y)`$ count the odd squarefree positive integers up to $`y`$. Möbius inversion on odd square divisors gives $`S(y)=C y+O(\sqrt y)`$ for $`y\ge1`$ with $`C=\frac12\prod_{q>2}(1-q^{-2})>0`$. For a uniform odd squarefree $`a\le t`$ the probability that $`q\mid a`$ is at most $`S(t/q)/S(t)`$ for odd $`q`$. Upon summing, the numerator errors are bounded by $`O(\sqrt t\sum_{j\le t}j^{-1/2})=O(t)`$. The denominator error contributes $`O(t^{-1/2}\ln\ln(3t))`$ after division. Thus uniformly in $`m`$,

```math
       \mathbb E\,\omega_{\rm out}(a)
                     \le \sum_{\substack{3\le q\le t\\q\nmid m}}1/q+O(1).
```

The function $`y\mapsto c_0^y`$ is convex and decreasing. Jensen's inequality bounds the numerator in (3) below by a constant times $`t^2\exp(2\ln c_0\sum_{q\nmid m,\,3\le q\le t}1/q)`$. Combining this with the denominator bound and Mertens' prime harmonic sum proves (1).

## How small this set can be in an actual prime field

For every sufficiently large integer $`t`$ there is a positive-density arithmetic progression of primes such that, for $`m=p-1>t^2`$,

```math
            |U_m(t)|\ll
                  \frac{t^2}{\ln t}\,\frac{\ln\ln t}{\ln\ln\ln t}.       \tag{4}
```

The progression can depend on $`t`$. In particular the minimum over all $`m>t^2`$ is $`t^2/(\ln t)^{1+o(1)}`$. This also describes the minimum when the cyclic groups are restricted to full multiplicative groups of prime fields. A generator of such a group has order $`p-1`$.

Put $`u=8\ln\ln t/\ln\ln\ln t`$ and $`y=t^{1/u}`$. At every prime $`q\le y`$ impose $`p\equiv1`$ modulo a power $`q^e>t`$. At every prime $`y<q\le t`$ impose $`p\equiv2\bmod q`$. For large $`t`$ the second range contains only odd primes. The Chinese remainder theorem gives a reduced residue class, of positive prime density by the prime number theorem in arithmetic progressions at this fixed modulus. Thus $`m`$ has no prime divisor between $`y`$ and $`t`$, and for every prime $`q\le y`$ its $`q`$-part exceeds $`t`$.

Write any relation for a generator exponent $`j`$ as $`g(vj-r)=0\bmod m`$, where $`g=\gcd(a,b)`$, $`a=gr`$, $`b=gv`$. Let $`d`$ be the additive order of $`vj-r`$ modulo $`m`$. Then $`d\mid g`$, $`d\mid m`$ and $`r,v\le t/d`$. Every prime factor of $`d`$ is at most $`y`$. Further, $`m/d`$ divides $`vj-r`$ and every prime $`q\le y`$ still divides $`m/d`$, since $`d\le t`$. As $`j`$ is a unit and $`(r,v)=1`$, this forces both $`r,v`$ to have no prime factor at most $`y`$. In fact $`v`$ is invertible modulo $`m`$ because every possible prime factor of $`v`$ is at most $`t`$. For fixed $`d,r,v`$, each additive element of order $`d`$ therefore determines at most one $`j`$. There are at most $`d`$ such elements.

For these particular orders the enumeration is exact. Let $`B(h,y)`$ count ordered coprime pairs $`1\le r,v\le h`$ whose product has no prime divisor at most $`y`$. Then

```math
              |U_m(t)|=\sum_{\substack{d\le t\\d\ {\rm has\ all\ prime\ divisors}\ \le y}}
                                \varphi(d)\,B(\lfloor t/d\rfloor,y).
```

Every such $`d`$ divides $`m`$. For each pair and each additive element $`w`$ of order $`d`$, set $`j=v^{-1}(r+w)`$ modulo $`m`$. Every prime dividing $`m`$ divides $`m/d`$, so $`w`$ vanishes modulo that prime. Both $`r`$ and $`v`$ are units, and consequently so is $`j`$. The witnesses $`a=dr`$ and $`b=dv`$ are allowed. Distinct reduced fractions cannot give the same exponent by cross multiplication and $`m>t^2`$. For one fraction the order of $`vj-r`$ recovers $`d`$, and its value recovers $`w`$. This proves the identity.

Let $`\Phi(h,y)`$ count the positive integers up to $`h`$ with no prime divisor at most $`y`$, and let $`\Psi(t,y)`$ count those up to $`t`$ with every prime divisor at most $`y`$. Both conventions include one. Summing the preceding bound gives

```math
   |U_m(t)|\ \le\sum_{\substack{d\le t\\d\ {\rm has\ all\ prime\ divisors}\ \le y}}
                         d\,\Phi(t/d,y)^2
             \ \ll\ \frac{t^2}{\ln y}+t\Psi(t,y).                        \tag{5}
```

For $`t/d\ge y`$, the upper sieve gives $`\Phi(t/d,y)\ll (t/d)/\ln y`$. The sum of $`1/d`$ over all positive integers supported on primes through $`y`$ is $`\prod_{q\le y}(1-1/q)^{-1}\ll\ln y`$. For $`t/d<y`$ the only possible numerator and denominator are one. [Uniform estimate for rough integers](https://arxiv.org/abs/2306.03347)

For completeness, set $`\delta=(\ln u)/(2\ln y)`$. For large $`t`$ one has $`\delta<1/4`$. Rankin's inequality gives

```math
   \Psi(t,y)\le t^{1-\delta}\prod_{q\le y}(1-q^{-1+\delta})^{-1}
      \ll t\ln y\,\exp\!\left(-\tfrac12u\ln u+O(\sqrt u)\right).
```

Indeed $`q^\delta-1\le(\sqrt u-1)\ln q/\ln y`$ by convexity, and $`\sum_{q\le y}(\ln q)/q\ll\ln y`$. Higher terms in the logarithm of the Euler product contribute $`O(1)`$ by comparison to $`\sum_{n\ge2}n^{-3/2}`$. Our choice of $`u`$ gives $`\tfrac12 u\ln u=(4+o(1))\ln\ln t`$ and hence $`\Psi(t,y)\ll t/(\ln t)^2`$. Substituting in (5) proves (4). [Rankin's inequality for smooth integers](https://www.numdam.org/item/JTNB_1993__5_2_411_0.pdf#page=5)

Iterating moves $`z_i^{b_i}=z_{i-1}^{a_i}`$, with $`1\le a_i\le b_i`$ and $`\prod_i b_i\le t`$, still gives a single relation of the form counted here by multiplying the exponents along the chain. Thus this upper example applies to all those iterated moves as well. It concerns how many generators the moves can reach. The binary sum size or the presence of a half product at those generators requires separate information.
