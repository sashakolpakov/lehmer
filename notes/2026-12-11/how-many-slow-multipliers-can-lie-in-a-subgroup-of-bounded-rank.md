# How many slow multipliers can lie in a subgroup of bounded rank

Fix an integer $`s\ge1`$. Write $`n=\lfloor\log_2p\rfloor`$ and let $`V_p(u)`$ consist of all $`y\in\mathbb F_p^\times`$ of order greater than $`p^{1/3}`$ for which the binary sums of $`1,y,\ldots,y^{n-1}`$ take at most $`e^{un}`$ values. Put $`k=s+1`$ and $`B=n^{k^2+2k+3}`$. Call a subset admissible if every selection of $`k`$ of its members has a nonzero integer relation

```math
                \prod_{i=1}^k y_i^{a_i}=1,\qquad |a_i|\le B .
```

Define $`W_{p,s}(u)`$ to be $`1/n`$ times the maximum cardinality of an admissible subset, with maximum zero for the empty vertex set. This statistic uses all multipliers passing the original binary test and only operations in the prime field. For each sufficiently small fixed $`u>0`$ depending on $`s`$, and every $`0<\sigma<1`$,

```math
            \limsup_{X\to\infty}\mathbb E_{X\lt p\le2X}
                             W_{p,s}(u)^\sigma <\infty .                 \tag{1}
```

The expectation gives equal weight to each prime in the dyad and uses the actual, uncapped count. Neither the subgroup nor its generating units are fixed in advance. Moreover, deleting every mark of stable degree below $`D`$ makes the remaining normalized maximum tend to zero in probability as $`D\to\infty`$ after the limit in primes. Stable degree here means the minimum algebraic degree attained by a positive power of its lift. Boundedly many prescribed degrees have only finitely many source units in the proof below. The first moment and the growth of the maximum as the permitted rank increases remain open.

## Reading multiplicative rank from one prime

Use the binary census at width $`n`$. Its proof works with the floor in place of the ceiling since the dyad still has boundedly many widths and $`n=(\ln p)/\ln2+O(1)`$. Write $`\delta=u/\ln2`$. Outside $`X^{3\delta+o(1)}`$ primes in the dyad, each mark has a unique algebraic unit lift $`\alpha`$ at a common place above $`p`$. Its degree is at most $`n`$ and its log Mahler measure is at most a fixed $`H_0`$, which can be taken below the logarithm of the real root of $`T^3-T-1`$ by choosing $`u`$ small. The dyadic catalogue has at most $`X^{\delta+o(1)}`$ polynomials. These statements apply also after imposing the higher order cutoff used here. [Exact binary census and height bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)

For each ordered tuple of at most $`k`$ catalogue polynomials and each vector of exponents through $`B`$, form the product of the nonzero values of $`\prod_i\alpha_i^{a_i}-1`$ over the ordered conjugate choices. This is a nonzero integer by integrality, also for negative exponents, and Galois invariance. Each factor has absolute value at most $`2e^{kBH_0}`$, and there are at most $`n^k`$ factors. Discard all dyadic prime divisors of all these integers. The number discarded is at most $`X^{k\delta+o(1)}`$, since the exponent cutoff and all individual log norms are polynomial in $`n`$. Thus every tested equality holds for the chosen lifts, simultaneously. Take $`\max(3,k)\delta<1`$.

Conversely, dependence of any $`j\le k`$ lifts gives a relation at this cutoff. Let $`F`$ be their compositum of degree at most $`n^k`$. Modulo torsion the logarithmic unit vectors lie in a lattice with absolute logarithmic Weil height as norm, half the normalized sum of absolute archimedean logs. Every nonzero lattice vector has norm at least $`c n^{-k}(\ln(3n^k))^{-3}`$ by Dobrowolski. If the rank is $`r<j`$, the vectors formed with coefficients between zero and $`b=\lceil n^{k^2+1}\rceil`$ lie in an $`r`$-dimensional ball of radius $`kbH_0`$. Packing disjoint balls of half the minimum separation bounds their number by $`(1+C_k b n^k(\ln(3n))^3)^r`$. This is smaller than $`(b+1)^j`$ for large $`n`$, since $`r\le k-1`$. Subtract two words with the same log vector. Their quotient is torsion of order at most $`2n^{2k}`$, by $`\varphi(v)\ge\sqrt{v/2}`$. Raising to its order gives an exact, nonzero relation within $`B`$. Consequently admissible subsets on the retained primes are exactly those whose lifts generate a group of rank at most $`s`$ modulo roots of unity. [Dobrowolski's height bound](https://doi.org/10.4064/aa-34-4-391-401)

At every prime, including the exceptions, an admissible subset has size $`O_s(B^{s+2})`$. Take a maximal tuple with no tested relation. Its size is at most $`s`$, and each further mark satisfies a tested relation with nonzero exponent on that mark. Fixing the exponents on the tuple and a nonzero last exponent $`j`$ gives at most $`|j|`$ possible marks. Summing the root bound over exponents proves the estimate. The exceptional primes above therefore contribute $`o(1)`$ to every fixed moment of the normalized maximum.

## Counting all the source units that can occur

Let $`d_\alpha`$ denote the stable degree of a lift. Group the lifts in one admissible subset by $`d\le d_\alpha<2d`$ with $`d=1,2,4,\ldots`$. Let $`K_0`$ be the field generated by a sufficiently divisible power of $`\alpha`$ and set $`e=[\mathbb Q(\alpha):K_0]\le n/d`$. The rank and height bounds give the following two different counts in this bin.

* Within any one admissible subset, the number of possible values $`\gamma=\alpha^e`$ is $`\ll_s(\ln(2d))^{C_s}`$. Indeed the relative norms $`\eta=N_{\mathbb Q(\alpha)/K_0}\alpha`$ have this bound modulo torsion by successive-minima packing in the rank-$`s`$ unit lattice. For each norm class the torsion factors of $`\gamma`$ relative to a representative have orders $`v`$ with $`\varphi(v)\ll_{H_0}(\ln(2d))^4`$. There are polynomially many in $`\ln(2d)`$ such roots of unity. The constants here include the fixed height cap. [Packing bound (5) and phase count](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#packing-the-directions-in-one-degree-range)
* Across all admissible subsets and all primes there is a catalogue of at most $`e^{C d}`$ values $`\gamma`$ in the bin, including conjugates. Each is $`\eta\xi`$, with $`\eta`$ of degree below $`2d`$ and log measure at most $`H_0`$, and $`\varphi(\mathrm{ord}(\xi))\ll_{H_0}(\ln(2d))^4`$. The phase bound applies with the actual norm as its own representative. The count of the norm polynomials follows from Dubickas and Konyagin at the fixed cap, with the finitely many small degrees absorbed in $`C`$. Multiplication by a root of unity preserves absolute height. Thus for every such $`\gamma`$ its degree $`D_\gamma\ll d(\ln(2d))^4`$ and its log measure is $`\ll(\ln(2d))^4`$. [Polynomial count at fixed measure](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials) · [Relative norm and phase bounds (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

If the reduction $`x`$ of a value $`\gamma`$ occurs, it lies in $`\mathbb F_p^\times`$. Put $`I_x=(p-1)/\mathrm{ord}_p(x)`$. For all positive $`a\le n/d`$ together, the number of roots of $`y^a=x`$ is at most

```math
       \frac nd\sum_{\substack{j\le n/d\\ j\mid I_x}}1 .               \tag{2}
```

Indeed group the exponents by $`j=\gcd(a,p-1)`$. There are at most $`n/(dj)`$ exponents in a group and each has exactly $`j`$ solutions if $`j\mid I_x`$. Keeping only $`\gcd(e,p-1)\le d_\alpha^{1-\epsilon}`$ gives an immediate $`O_{s,\epsilon}(n)`$ bound at the retained primes, since the dyadic sum of $`d^{-\epsilon}(\ln(2d))^{C_s}`$ converges.

## Prime divisors of the index for moving sources

Write $`N=\lfloor\log_2(2X)\rfloor`$, $`Y=N/(\ln N)^{10}`$. Fix $`0<b<1`$. For $`d\le(\ln N)^b`$, a prime $`q>e^{A_0d}`$, $`q\le Y`$ and any catalogue value $`\gamma`$, the dyadic probability that a scalar root of its minimal polynomial has $`q\mid I_x`$ is at most

```math
                             \frac{C D_\gamma}{q(q-1)}.                 \tag{3}
```

Here $`A_0`$ is a sufficiently large fixed constant. Put $`K=\mathbb Q(\gamma)`$. If $`\gamma`$ were a $`q`$th power in $`K`$, its unit root would have height $`h(\gamma)/q`$, which is below Dobrowolski's bound in degree $`D_\gamma`$ for this choice of $`A_0`$. For prime $`q`$ this gives irreducibility of $`T^q-\gamma`$ over $`K`$. For example, the norm from a root field of degree $`j<q`$ would give $`\gamma^j`$ a $`q`$th power in $`K`$, hence also $`\gamma`$ itself. The field $`E=K(\gamma^{1/q})`$ has degree $`qD_\gamma`$, and the relative degree of $`E(\zeta_q)/E`$ equals $`[K(\zeta_q):K]\ge(q-1)/D_\gamma`$ by coprimality.

Every root counted by (3) gives $`q`$ distinct degree-one primes of $`E`$ splitting in this last extension. Indeed the polynomial with roots the $`q`$th roots of all conjugates is irreducible by the degree and has squarefree reduction in the dyad: the possible exceptional primes divide $`q`$ or the discriminant of the minimal polynomial of $`\gamma`$, which has log absolute value $`O(D_\gamma(\ln(2D_\gamma)+(\ln(2d))^4))=o(\ln X)`$. Thorner and Zaman's Brun–Titchmarsh bound for the identity class in the abelian extension over $`E`$ now gives (3) with an absolute implied constant. The log discriminant of $`E`$ is $`O(qD_\gamma(\ln(2qD_\gamma)+(\ln(2d))^4))`$ by the polynomial discriminant inequality. The polynomial for the radical has the same Mahler measure as the minimal polynomial of $`\gamma`$. Its relative cyclotomic character conductors have log norm at most $`qD_\gamma\ln q`$, from the modulus $`q\mathcal O_E`$. These quantities and $`[E:\mathbb Q]\ln(2[E:\mathbb Q])`$ are $`o(\ln X)`$ uniformly for the stated range, as required. [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1606.09238#page=3) · [Cyclotomic conductor and root-ideal count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#the-prime-mean-through-every-fixed-power-of-the-logarithm)

Take $`A\ge A_0`$, increasing $`A_0`$ to absorb the size of the global catalogue. Summing (3) over its values and over $`e^{Ad}<q\le Y`$ costs $`O(e^{-Ad/2})`$ in each dyadic bin, uniformly in $`A`$. The single event $`\mathcal L`$ that any prime $`Y<q\le N`$ divides $`p-1`$ will be estimated with its weight. Off that event, except for the indicated probabilities, all prime divisors in (2) are at most $`\min(N,e^{Ad})`$ throughout the bins through $`(\ln N)^b`$.

## Fractional moments of the smooth part of the divisor count

For $`2\le Z\le N`$ write $`U_Z(p)=\prod_{q\le Z}(1+v_q(p-1))`$ over primes. For fixed $`0<r<1`$ put $`\lambda=2^r-1<r`$. Uniformly in this range,

```math
           \mathbb E_X U_Z^r\ll_r (\ln(2Z))^\lambda,\qquad
           \mathbb E_X[U_N^r\mathbf 1_{\mathcal L}]=o_r(1).           \tag{4}
```

Expand using the nonnegative multiplicative weight $`g(1)=1`$, $`g(q^j)=(j+1)^r-j^r\le1`$. Then $`U_Z^r=\sum_{h\mid p-1,\,P^+(h)\le Z}g(h)`$, including $`h=1`$. For $`h\le X^{1/3}`$ Brun–Titchmarsh bounds the relative prime frequency by $`O(1/\varphi(h))`$. The local factors of the resulting Euler product are $`1+\lambda/(q-1)+O(q^{-2})`$, giving the first bound by Mertens. For $`X^{1/3}<h\le2X`$ the integer count bounds the frequency by $`O((\ln X)/h)`$. Inserting $`(h/X^{1/3})^{1/\ln N}`$ and taking the Euler product costs at most

```math
               O\!\left((\ln X)\exp[-\ln X/(3\ln N)](\ln(2N))^{C}\right).
```

Indeed $`q^{1/\ln N}\le e`$ for $`q\le N`$, so the log of this last product is $`O(\sum_{q\le N}1/q+1)`$. This error remains negligible after multiplication by $`N`$.

For the second bound in (4), sum over primes $`Y<q\le N`$ and impose $`[h,q]\mid p-1`$, with brackets denoting the least common multiple. For $`h\le X^{1/3}`$ the modulus is at most $`X^{1/2}`$ and Brun–Titchmarsh applies. In the same Euler product, imposing divisibility by $`q`$ changes its local factor from $`1+O(1/q)`$ to $`O_r(1/q)`$, by replacing $`\varphi(q^j)`$ with $`\varphi(q^{\max(1,j)})`$. Sum over $`q`$. Partial summation and the prime counting upper bound give $`\sum_{Y<q\le N}1/q\ll(1+\ln\ln N)/\ln N`$. Since $`\lambda<1`$, the resulting contribution tends to zero. The integer bound for $`h>X^{1/3}`$ suffices after summing at most $`N`$ copies.

## Summing the degrees and removing the cutoffs

Fix $`\sigma<r<1`$ and pick $`\lambda/r<b<1`$. Let $`w_d=(\ln(2d))^{C_s}/d`$. On retained primes (2) always gives $`W_{p,s}\ll_s U_N\sum_d w_d\ll_s U_N`$. Thus $`\mathcal L`$ contributes $`o(1)`$ to its $`\sigma`$th moment by (4) with $`r=\sigma`$. For $`R\ge2`$ take $`A=A_0+6\ln R`$. Off $`\mathcal L`$ and the source exceptions of probability $`O(R^{-2})`$, the unrestricted maximum satisfies

```math
     W_{p,s}\ll_s \sum_{d\le(\ln N)^b}w_d\,U_{\min(N,e^{Ad})}
                + U_N \sum_{d>(\ln N)^b} w_d .
```

The sums are over dyadic $`d`$. For the first sum use $`(\sum z_i)^r\le\sum z_i^r`$ and (4). Its $`r`$th moment is at most $`C_{s,r}A^\lambda\sum_d w_d^r d^\lambda\ll_{s,r} A^\lambda`$ since $`\lambda<r`$. The second has $`r`$th moment $`O_{s,r}((\ln N)^{\lambda-br}(\ln\ln N)^{rC_s})=o(1)`$. Markov's inequality gives, uniformly for $`R\ge2`$ and all sufficiently large dyads,

```math
  \Pr_X(W_{p,s}>R,\ p\text{ retained},\ p\notin\mathcal L)
                   \ll_{s,r} R^{-r}(\ln(2R))^\lambda .                  \tag{5}
```

Integrate (5) against $`\sigma R^{\sigma-1}dR`$ and restore the two excluded prime sets to prove (1). If only stable degrees at least $`D`$ are kept, take $`A=A_0`$ and begin the first sum at $`d>D/2`$. The source exception is $`O(e^{-cD})`$ and the $`r`$th moment bound for the first sum is $`O_{s,r}(D^{\lambda-r}(\ln(2D))^{rC_s})`$. The remaining terms vanish with the prime limit. This proves the asserted approximation in probability by bounded stable degrees. It also gives convergence in every smaller positive moment by the uniform bound (1) at a larger order below one.

In particular, for any prescribed positive rate $`u(p)\to0`$, the left side of (1) at $`u(p)`$ equals zero. Use the same retained primes and catalogue as for a fixed sufficiently small upper rate. On these primes the lift has the same native binary support. Any dissociated subset of its first $`n`$ powers has at most $`nu(p)/\ln2`$ members, whereas the finite dissociation inequality gives a fraction at least $`\tfrac12\min(1,\ln M(\alpha)/(2\ln4))`$. Thus the log measure of each lift tends uniformly to zero. Its stable norm has the same measure. The nontorsion units of bounded degree and bounded measure form a finite set, so every fixed upper bound on stable degree eventually excludes all these marks. The convergence in smaller moments for the remaining degrees proves the claim. [Finite dissociation inequality](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#the-linear-lower-bound-at-small-measure)

## Allowing rank to grow within the degree ranges

There is also a native extension with an unbounded rank allowance. Work on the primes of the binary census, use their unique lifts, and put the statistic equal to zero on the exceptional primes. Fix $`0<\sigma<r<1`$ and $`\kappa\ge0`$ satisfying

```math
              26\kappa < 1-\frac{2^r-1}{r}.
```

In each dyadic stable-degree range $`[d,2d)`$, allow rank up to $`\kappa\ln d/\ln\ln d`$ for sufficiently large $`d`$, allowing every mark in the finitely many smaller ranges. Take the largest subset satisfying these separate conditions, divided by $`n`$. Its uncapped $`\sigma`$th dyadic prime moments are bounded, and its contribution from stable degrees at least $`D`$ tends to zero in probability. In particular every $`\kappa<(1-\ln2)/26`$ allows some positive moment. The ranks in different ranges may be unrelated. This increasing-rank statistic uses the native lifts on the retained census primes. Set it to zero on the exceptional primes, where those lifts need not be defined.

To bound the number of directions uniformly, choose one stable norm $`\eta`$ from each rational multiplicative line represented in the bin. Place all their unit log vectors in one common compositum, using the normalized height norm. They have norm at most $`H_0/d`$ and span a real space of dimension at most the permitted rank $`r_d`$. For two distinct lines, $`\eta_1,\eta_1/\eta_2`$ are independent and their joint field has degree at most $`4d^2`$. Pontreau's two-height inequality gives

```math
             h(\eta_1/\eta_2)\gg
                     \frac{1}{H_0 d(\ln(3d))^{26}} .
```

Packing disjoint balls of half this radius gives at most $`(1+C H_0^2(\ln(3d))^{26})^{r_d}`$ lines. On one line the stable fields agree: some signed powers of the norms are equal, and every nonzero power generates its norm's own field. Its degree is less than $`2d`$. Distinct norm classes on the line now have separation at least $`c/(d(\ln(3d))^3)`$ by ordinary Dobrowolski in this common field. The one-dimensional packing costs only $`O_{H_0}((\ln(3d))^3)`$ classes per line. Each class supplies polynomially many in $`\ln(3d)`$ possible phases by the relative torsion estimate already used above. Consequently the number of seed powers in the bin is at most $`d^{26\kappa+o(1)}`$. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3)

Choose $`26\kappa<v<1-(2^r-1)/r`$. Replace $`w_d`$ in the preceding proof by $`C d^{v-1}`$, and choose $`(2^r-1)/(r(1-v))<b<1`$. The catalogue of at most $`e^{C d}`$ possible seeds was already independent of the rank. The small-degree moment sum now converges by $`\sum_d d^{2^r-1-r(1-v)}<\infty`$ over dyadic $`d`$. The large-degree term tends to zero because $`br(1-v)>2^r-1`$. The threshold integration and deletion of bounded degrees follow as before.

## All fixed moments at a shrinking binary rate

Let $`q>0`$ be fixed. Put $`N=\lfloor\log_2(2X)\rfloor`$ and $`u_X=\sup_{X\lt p\le2X}u(p)`$. At fixed tested rank $`s`$, when $`u_X\to0`$, their stable degrees still have the uniform lower bound
```math
      d_\alpha\ \ge\ D_X=\exp\left(c\,u_X^{-1/3}\ln(1/u_X)\right)
```
on the retained primes, for an absolute $`c>0`$ and all sufficiently large $`X`$. Indeed fixed sufficiently small upper rate gives exact native full-width supports on those primes. Submultiplicativity and the algebraic growth theorem give $`\ln M(\alpha)\ll u_X`$. The relative norm has degree $`d_\alpha`$ and exactly that log measure. The full Dobrowolski inequality $`\ln M\gg(\ln\ln d_\alpha/\ln d_\alpha)^3`$, with bounded degrees excluded, implies the displayed bound by inversion. If $`D_X>N`$ there are no retained marks. [Algebraic binary growth, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

The first estimate in (4) by itself holds for **every** fixed $`q>0`$ as
$`\mathbb E_X U_N^q\ll_q(\ln(2N))^{2^q-1}`$. In its divisor expansion the prime-power weight is now $`(j+1)^q-j^q\ll_q(j+1)^q`$. The first term in the local factor is still $`(2^q-1)/(p'-1)`$ at a rational prime $`p'`$, and the rest sum to $`O_q((p')^{-2})`$. The same large-divisor argument works because the series over prime powers converges geometrically even after multiplying by a fixed power of $`j`$. Consequently (2), the polylogarithmic number of seeds per bin and the sum of the dyadic weights give
```math
 \mathbb E_X W_{p,s}(u(p))^q
  \ \ll_{s,q}\ (\ln(2N))^{2^q-1}
       \frac{(\ln(2D_X))^{C_s q}}{D_X^q}
       + O_{s,q}(X^{-c_s}).                                              \tag{6}
```
Here the power-saving exceptional-prime term follows from the polynomial bound for an admissible subset valid even there, choosing the fixed census rate sufficiently small in terms of $`s`$ before applying it. For $`D_X>N`$ that term alone suffices.

In particular, if $`u_X=o((\ln\ln\ln N/\ln\ln N)^3)`$, then $`D_X`$ grows faster than any fixed power of $`\ln N`$. For every fixed $`q>0`$ and $`A>0`$, the ordinary, uncapped prime mean of $`((\ln N)^A W_{p,s}(u(p)))^q`$ tends to zero. This covers the first and higher moments on a prescribed shrinking-rate scale. At a fixed positive rate the preceding argument only establishes uniform moments below one.
