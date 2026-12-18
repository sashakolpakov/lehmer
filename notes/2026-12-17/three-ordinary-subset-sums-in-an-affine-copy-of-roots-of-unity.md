# Three ordinary subset sums in an affine copy of roots of unity

At a prime $`p`$ put $`n=\lceil\log_2p\rceil`$, take $`x\in\mathbb F_p^\times`$ of order at least $`n`$, and let $`A`$ be the set of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Put $`Y=|A|`$. For three distinct members and a center $`c`$ different from all three, define

~~~math
 h=\left|\left\langle\frac{a_1-c}{a_0-c},\frac{a_2-c}{a_0-c}\right\rangle\right|.
~~~

This is the least order of a multiplicative subgroup whose coset contains the three shifted points. It is at least three. The center and points may be chosen after seeing $`p,x`$. The result uses all ordinary endpoints, with arbitrary word weights.

**Three points suffice for a positive exponent.** Fix $`s>0`$ and $`\kappa>0`$ with $`3s+3\kappa<1`$. On a set of primes of relative natural density one, simultaneously for all sufficiently large eligible marks with $`Y\le p^s`$, let $`L`$ be the least common multiple of **all** observed orders $`h\le p^\kappa`$, taking $`L=1`$ for an empty set. Then

~~~math
             \varphi(L)\ll\frac{(\ln(2n))^4}{(\ln\ln(5n))^3}.            \tag{1}
~~~

In particular, three distinct endpoints in any one set $`c+tG`$ with $`t\ne0`$ and $`G`$ of **prime order** $`(\ln n)^5<|G|\le p^{1/4}`$ imply $`Y>p^{1/12-\epsilon}`$ for each fixed $`0<\epsilon<1/12`$, on a relative density-one set of primes depending on $`\epsilon`$. If $`a_0=0`$ is required in every observation, the theorem holds under $`2s+3\kappa<1`$ and $`s<1/2`$.

## Recovering the roots of unity from three points

Let $`1,\zeta,\xi`$ be distinct complex roots of unity, of joint order $`h`$ (the order of the group they generate). Set $`R=(\xi-1)/(\zeta-1)`$. Then

~~~math
 \mathbb Q(R)=\mathbb Q(\mu_h),\qquad
 \xi=\frac{R-1}{\overline R-1},\qquad
 \zeta=\xi\frac{\overline R}{R}.
~~~

Indeed $`\overline R/R=\zeta/\xi`$ and substitution gives the formulas. Complex conjugation preserves $`\mathbb Q(R)`$ because every subfield of the abelian cyclotomic extension is Galois over $`\mathbb Q`$. Thus $`\xi,\zeta`$ belong to it and generate the full cyclotomic field of order $`h`$. In particular $`R`$ cannot be real. Geometrically three distinct points of a circle cannot be collinear.

## Lifting the observed triples together

On a dyad $`X=2^{n-1}<p<2X`$, outside $`o(X/\ln X)`$ primes, each eligible mark with $`Y\le p^s`$ has a nontorsion unit source $`\alpha`$ on a common list of $`X^{o(1)}`$ minimal polynomials. Its degree $`d`$ is at most $`n`$, $`H=\ln M(\alpha)`$ is bounded absolutely, and reduction at a specified place of $`K=\mathbb Q(\alpha)`$ gives a bijection between its native binary support and $`A`$. Here we use $`s<1/2`$. Choose one complex root per polynomial. Keep its list of native endpoints only when its size is at most $`(2X)^s`$. [Catalogue and exact transfer of the binary support](multiplicative-orders-on-every-hamming-sphere-of-the-original-binary-word.md#the-list-of-centers-at-one-prime-width)

For native endpoints $`b_0,b_1,b_2`$ and each $`3\le h\le (2X)^\kappa`$, form the algebraic integer

~~~math
       W=(b_2-b_0)(\zeta-1)-(b_1-b_0)(\xi-1)
~~~

for pairs $`(\zeta,\xi)`$ of joint order $`h`$. For every nonzero $`W`$ delete primes dividing its absolute field norm. For fixed $`h`$ take one representative of each orbit over $`K`$. The sum of $`[K(\zeta,\xi):\mathbb Q]`$ over these representatives is at most $`dh^2`$ since each relative degree equals the orbit size. At an embedding extending $`\sigma:K\to\mathbb C`$ one has $`|W|\le4n\max(1,|\sigma\alpha|)^{n-1}`$ since each word difference has signed coefficients bounded by one. Thus the log weight of deleted primes for one triple at one order is at most

~~~math
                   h^2\big(d\ln(4n)+(n-1)H\big).
~~~

Summing over orders, endpoint labels and catalogue entries costs $`X^{3\kappa+3s+o(1)}`$ in the dyad, or $`X^{3\kappa+2s+o(1)}`$ with $`b_0=0`$. These losses have relative prime density zero under the respective hypotheses.

Fix a surviving mark and any observed triple. Since $`h\mid p-1`$, reduction identifies the complex $`h`$th roots of unity with the $`h`$th roots in the residue field at any extension of the specified place to $`K(\mu_h)`$. Lift both observed ratios at the same place. Their joint order stays $`h`$. Then $`W`$ vanishes on reduction and hence equals zero in characteristic zero, by the sieve. It follows that $`R=(b_2-b_0)/(b_1-b_0)\in K`$, whence $`\mu_h\subset K`$. The same $`K`$ works for every observation and every center. Thus $`\mu_L\subset K`$. A source admitting a real embedding has **no such triple**. More generally, writing $`w=|\mu(K)|`$, an intersection $`A\cap(c+tG)`$ with $`|G|\le p^\kappa`$ and at least three members has size at most $`\gcd(|G|,w)`$. Fix two points as anchors and apply the field identity to every third point, using compatible lifts inside $`\mu_{|G|}`$.

Apply the Amoroso–Delsinne relative height bound over $`\mathbb Q(\mu_L)`$. With $`D=d/\varphi(L)`$ it gives

~~~math
          H\gg\varphi(L)\frac{(\ln\ln(5D))^3}{(\ln(2D))^4}.
~~~

The reciprocal logarithmic factor is eventually increasing with $`D`$. Since $`1\le D\le n`$ and $`H`$ is bounded, enlarging an absolute constant for bounded $`D`$ gives (1). For prime $`|G|`$ the joint order of any three distinct points in the translated coset is $`|G|`$, and $`\varphi(h)\le\varphi(L)`$ for $`h\mid L`$. Taking $`s=1/12-\epsilon`$, $`\kappa=1/4`$ proves the stated lower bound. [Amoroso and Delsinne, Theorem 1.3, specialized to the rational base field](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

## A smaller exception set and an estimate at every marked prime

Fix $`0<\kappa<1/3`$ and $`\epsilon>0`$. With sufficiently small $`s=s(\kappa,\epsilon)>0`$, (1) also holds outside $`O_{\kappa,\epsilon}(X^{3\kappa+\epsilon})`$ primes up to $`X`$. For any fixed $`B>0`$ one may instead retain just $`h\le n^B`$ and obtain $`O_{B,\epsilon}(X^\epsilon)`$ exceptions. Use the all-prime inverse catalogue under $`Y\le p^s`$. It has size $`X^{O(s^2/\ln(1/s))}`$ on a dyad and includes a source of bounded measure, degree at most $`n`$, with at most $`Y^2`$ native endpoints. Choose one preimage per distinct endpoint at the marked prime. The count of native triples now costs at most $`(2X)^{6s}`$. Distinct reduced points have distinct native lifts, so the same norm and field arguments apply. Choose $`s`$ so the catalogue and endpoint exponents together are below $`\epsilon/2`$ and sum the dyads. This bounds the primes satisfying both small support and a violation of (1). Bounding primes with small support and no such violation remains open. [All-prime inverse and list size](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Native endpoint count at that source](multiplicative-orders-of-distinct-rational-images-of-ordinary-endpoints.md#a-power-saving-exceptional-count-for-orders-of-size-polynomial-in-the-support)

For a specified algebraic source there is an estimate at each marked prime. If $`x`$ is the reduction of any nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and $`\mu_h\not\subset\mathbb Q(\alpha)`$, a triple of joint order $`h`$ forces

~~~math
          \ln p\le\varphi(h)\big(d\ln(4n)+(n-1)\ln M(\alpha)\big).
~~~

Indeed $`W\ne0`$ by the field identity, $`p`$ divides its absolute norm, and $`[K(\mu_h):K]\le\varphi(h)`$. In particular, for a fixed Salem source and fixed $`h\ge3`$, occurrence at arbitrarily large prime roots implies $`\ln M(\alpha)\ge (\ln2)/\varphi(h)`$.

For the degree-ten Salem benchmark, $`M(\alpha)<1.1763<2^{1/4}`$. Thus at all sufficiently large prime roots its **entire** ordinary support has no triple of joint order $`3,4,5,6,8,10`$ or $`12`$, since each of these has totient at most four. These are examples with a positive growth rate. A uniform argument that forces one of those seven orders for every eligible multiplier would already fail on this family. [Measure of the benchmark and growth of its ordinary supports](exact-half-sum-displacements-and-partial-frobenius-orbits-of-a-salem-polynomial.md#the-benchmark-and-its-radicals)

The published finite-field reformulation uses a stronger quantifier on bad primes. For every $`\epsilon>0`$ one must find $`\delta>0`$ so that only $`O_\epsilon(X^\epsilon)`$ primes up to $`X`$ have a multiplier of order at least $`(\log p)\log\log\log p`$ with at most $`p^\delta`$ values of binary polynomials at every degree through $`\log p`$, with base-two logarithms in both cutoffs. The sets are nested in the degree. The power-saving estimate above supplies this type of exception bound for the indicated subclass when $`h`$ is at most a fixed power of the word length. It gives no such estimate for the whole bad-prime set. [Breuillard and Varjú, definition and Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## A family with original orders arbitrarily close to the full exponent

The three points $`0,1,1+z`$ map to $`1,z,z^2`$ under $`a\mapsto1+(z-1)a`$. Prescribing this shape reduces the number of root-of-unity labels. Squaring the multiplier places its order at most $`(p-1)/2`$.

Fix $`0<\epsilon,\delta<1/2`$. On a relative density-one set of primes, **every eligible** $`x=(1+z)^2`$ with $`m=\mathop{\mathrm{ord}}_p(z)\le p^{1/2-\epsilon}`$ and $`\varphi(m)>2n`$ satisfies $`Y>p^{1/2-\delta}`$. Use the same bounded-measure catalogue at the threshold $`p^{1/2-\delta}`$. For each source and each primitive $`m`$th root $`\zeta`$, exclude prime divisors of the norm of $`\alpha-(1+\zeta)^2`$. This is nonzero since $`[\mathbb Q((1+\zeta)^2):\mathbb Q]\ge\varphi(m)/2>d`$. For a dyad retain only $`m`$ with $`\varphi(m)>2n`$. Summing over orbits costs at most $`\varphi(m)(d\ln5+H)`$ in log weight per source and order. The total cost is $`X^{1-2\epsilon+o(1)}`$. Any surviving reduction with the stated shape would contradict this exclusion if its binary support were small.

These shapes occur inside the large-order interval itself. Fix $`0<\eta<1/2`$ and put $`v=\min(\eta/8,\delta/2)`$, $`a=1/2-v`$, $`b=1/2-v/2`$. A positive proportion of primes in every sufficiently large dyad $`(X,2X)`$ have a prime divisor $`X^a<\ell<X^b`$ of $`p-1`$. Indeed Bombieri–Vinogradov applies up to $`X^b`$. Summing incidences over prime moduli gives a count asymptotic to $`(\ln(b/a))X/\ln X`$ by partial summation in the prime number theorem. A given $`p-1`$ has boundedly many such divisors. On the density-one set in the preceding paragraph with $`\epsilon=1/2-b`$, every eligible square of the displayed shape has the asserted support. [Bombieri–Vinogradov theorem](https://kskedlaya.org/18.785/bombieri.pdf#page=1)

Take $`G`$ of order $`\ell`$ at such a prime. For a subgroup $`H_0`$ of order at most $`2p^{1-\eta}`$, the number of $`z\in G`$ with $`1+z\in H_0`$ is $`O((\ell |H_0|)^{1/3})`$ by Mit'kin's lemma for one pair of cosets, applied to $`-z+(1+z)=1`$. Its size hypotheses hold since $`\ell |H_0|<p^{3/2}`$ and $`\ell\to\infty`$. The number of subgroups of $`\mathbb F_p^\times`$ is $`p^{o(1)}`$ by the divisor bound. Thus the proportion of $`z`$ giving order at most $`2p^{1-\eta}`$ for $`1+z`$ is at most $`p^{(1-\eta-2a)/3+o(1)}=o(1)`$. There is an elementary way to get the support bound for almost all these squares at **every** prime with the indicated divisor. For independent fair binary words let $`F`$ be their polynomial difference. Over the entire prime field,

~~~math
       \sum_{x\in\mathbb F_p}\Pr(F(x)=0)\le p2^{-n}+n.
~~~

The zero polynomial has probability $`2^{-n}`$ and each other polynomial has at most $`n-1`$ roots. A multiplier with $`Y\le p^{1/2-\delta}`$ contributes at least $`p^{-1/2+\delta}`$ by Cauchy–Schwarz on its endpoint probabilities. Thus at most $`(p2^{-n}+n)p^{1/2-\delta}=o(\ell)`$ multipliers have such small support, since $`a>1/2-\delta`$. Each is the square of $`1+z`$ for at most two values of $`z`$.

Omit these exceptions, $`z=1`$, and any zero output. The remaining squares $`x=(1+z)^2`$ have

~~~math
         p^{1-\eta}<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2,
             \qquad Y_n(x)>p^{1/2-\delta}.
~~~

There are at least $`(1-o(1))\ell/2`$ distinct such multipliers, since squaring is at most two-to-one. This supplies a family inside the upper order range for each fixed $`\eta`$. General multipliers there need not have this prescribed shape. [Mit'kin's subgroup incidence bound, Lemma 13](https://arxiv.org/pdf/1508.03814#page=8)
