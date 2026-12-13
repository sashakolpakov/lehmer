# Counting multipliers of one exact order from independent units

Fix $`K>0`$ and put $`n=\lceil K\log_2p\rceil`$. Let $`E_K(p,q)`$ count the elements $`x`$ of exact multiplicative order $`q`$ in $`\mathbb F_p^\times`$ for which $`1/2`$ is missing from $`A_n(x)A_n(x)-A_n(x)A_n(x)`$. The set $`A_n(x)`$ consists of ordinary binary sums of the first $`n`$ powers starting with one.

**Assume GRH for the number fields in the Artin index theorem.** There are constants $`h_K,c_K>0`$ depending only on $`K`$ with the following property. Take any finite multiplicatively independent set of algebraic units $`\alpha_1,\ldots,\alpha_r`$ of degrees $`d_i`$ and logarithmic Mahler measures $`0<H_i\le h_K`$. A positive proportion of the primes in every sufficiently large dyadic interval admit one order $`q>\sqrt p`$ such that

```math
 \frac{E_K(p,q)}{\ln p}\ \ge
       \ c_K\sum_{i=1}^r\frac{1}{H_i d_i\ln(2d_i)}.                       \tag{1}
```

The prime proportion and the starting dyad may depend on the units. The coefficient $`c_K`$ is independent of both. One can take $`q=(p-1)/h`$ with a positive integer $`h`$ fixed before the primes vary. The same conclusion holds when a miss refers to $`1/2\notin A_n(x)A_n(x)`$, since zero belongs to the binary word set.

For a Salem number of degree $`d`$ one can use $`d/2`$ of its conjugates in (1), all with $`H=\ln\alpha`$. Choose one from each reciprocal pair. In a multiplicative relation on these units, send the member of any chosen pair to the positive expanding root by a Galois automorphism. All other chosen units then have modulus one. Taking absolute values forces the exponent of the chosen member to vanish. Applying this to every member proves independence.

Consequently, under GRH, a density-one upper bound $`\max_{q>\sqrt p}E_K(p,q)\le B\ln p`$ would imply

```math
            \ln\alpha\ \ge\ \frac{c'_K}{(1+B)\ln(2d)}                    \tag{2}
```

for every degree-$`d`$ Salem number. For a general nontorsion unit the right side acquires the additional factor $`r/d`$, where $`r`$ is the multiplicative rank of its conjugates modulo torsion. Indeed a subset of $`r`$ conjugates is independent, and $`r\le d`$. Units of measure $`H>h_K`$ satisfy the stated bounds after decreasing $`c'_K`$. A degree-independent gap would require more. In particular, failure of Lehmer alone has not been shown to yield independent sets on which the sum in (1) becomes unbounded.

## Choosing the order with few excluded denominators

Let $`F`$ be a fixed finite Galois field over $`\mathbb Q`$ containing the units. For any sufficiently large fixed $`T`$, there is $`h`$ and a positive proportion of the primes on each sufficiently large dyad with a common degree-one place of $`F`$ at which the reductions $`y_i`$ satisfy

```math
  \mathop{\mathrm{ord}}(y_i)=U=(p-1)/h,\qquad
  \gcd\left(U,\prod_{\ell\le T}\ell\right)=1,\qquad
  \sum_{\ell\mid U}\frac1\ell\le\frac1{16}.                             \tag{3}
```

Here and throughout the products and sums indexed by $`\ell`$ in these sieve conditions run over rational primes. We prove (3) so that the proportion of denominators lost in (1) is bounded independently of the density of the synchronized primes.

Take the Kummer level $`N`$ from Järviniemi and Perucca, Lemma 3.3 and its proof, for the independent elements over $`F`$ and with trivial auxiliary extension. For each multiple of $`N`$, the possible cyclotomic and radical actions are precisely the lifts of the possible actions at level $`N`$ with invertible cyclotomic coordinate. In particular the fibers above the identity there have all the allowable coordinates. Require $`T`$ to exceed $`100(r+1)`$, all prime divisors of $`N`$, and the primes ramifying in $`F`$. Set $`h=N\prod_{\ell\le T}\ell`$, and let $`S`$ consist of prime ideals that fix the $`h`$th roots of these elements, split in $`F(\zeta_h)`$, and have cyclotomic coordinate $`1+h`$ modulo $`h\mathop{\mathrm{rad}}(h)`$. Splitting in the joint $`h`$th-root field and fixing that cyclotomic coordinate is a conjugacy-invariant finite condition. Its compatibility follows by lifting the identity at level $`N`$, so it has positive Chebotarev density. At residue degree one, $`v_\ell(p-1)=v_\ell(h)`$ for every $`\ell\le T`$. Each residual index is divisible by $`h`$. Its valuations at these small primes are already exact. [Järviniemi–Perucca, Lemma 3.3](https://doi.org/10.1007/s40993-022-00418-6)

At a fixed $`\ell>T`$ the possible Kummer and cyclotomic actions are independent of the finite condition defining $`S`$. This follows from the same full-fiber statement, applied to the product of the level of $`S`$ and $`\ell`$, using the Chinese remainder theorem. Conditional on $`S`$, the fraction for which $`\ell`$ divides a specified residual index is $`1/(\ell(\ell-1))`$. The cyclotomic coordinate must be one modulo $`\ell`$ and that unit's radical coordinate must be zero. Finite truncations therefore lose at most a fraction $`r\sum_{\ell>T}1/(\ell(\ell-1))\le r/\lfloor T\rfloor`$ to any larger prime factor of any residual index. Under GRH, Theorem 4.1 identifies the density for the exact index vector $`(h,\ldots,h)`$, with the auxiliary Frobenius condition $`S`$, as the limit of these finite truncations. Thus at least $`1-r/\lfloor T\rfloor`$ of $`S`$ has all the required exact indices. This limiting step is where GRH enters. [Järviniemi–Perucca, Theorem 4.1](https://doi.org/10.1007/s40993-022-00418-6)

The limiting mean of $`\sum_{\ell>T,\,\ell\mid p-1}1/\ell`$ on degree-one places in $`S`$ is at most $`1/\lfloor T\rfloor`$. For finitely many $`\ell`$ this follows from the cyclotomic coordinate alone. The contribution past a further cutoff $`T'`$ is $`O_F(1/T')`$ before conditioning, by Brun–Titchmarsh for $`T'<\ell\le\sqrt X`$ on the dyad $`X<p\le2X`$, with $`O(1/\sqrt X)`$ from larger factors. Each rational prime has at most $`[F:\mathbb Q]`$ degree-one places. Divide by the fixed density of $`S`$ and then send $`T'`$ to infinity. All prime ideals of higher residue degree together are negligible in the prime-ideal count. Markov's inequality and the exact-index bound now leave a positive fraction of degree-one places in $`S`$ satisfying (3). Each rational prime underlies at most $`[F:\mathbb Q]`$ such places. This proves the assertion on every sufficiently large rational-prime dyad. [Dyadic reciprocal-prime sieve](how-narrow-an-order-interval-can-contain-many-missing-half-determinants.md#coprime-exponents-with-a-uniform-constant)

## Counting the reduced fractions at this order

Write $`Q=\ln X`$. Choose $`h_K`$ small enough that $`nh_K<Q/20`$ for all large $`X`$. Put $`A_i=\lfloor h_K/H_i\rfloor`$ and $`D_i=\lfloor b_K Q/(d_i\ln(2d_i))\rfloor`$ with $`b_K>0`$ sufficiently small. Enlarge $`T`$ in (3) past all $`A_i`$. For every $`1\le a\le A_i`$ and $`1\le k\le D_i`$, each native word at a root $`\beta`$ of $`T^k-\alpha_i^a`$ splits into $`k`$ words at $`\alpha_i^a`$. At length $`m\ge1`$ the latter have log support at most $`maH_i+d_i\ln(3m)`$. This uses the degree-uniform embedding and norm-packing bound and $`\ln M(\alpha_i^a)\le aH_i`$. Empty lanes contribute no choices. Concavity bounds the combined log support by

```math
           naH_i+k d_i\ln(3+3n/k)\lt Q/5.                                 \tag{4}
```

Indeed $`k\ln(3+3n/k)`$ is increasing. At the upper limit the second term divided by $`Q`$ is bounded by $`C_K b_K(1+|\ln b_K|)`$ uniformly in $`d_i\ge1`$. The bound also holds at all conjugates. [Degree-uniform native word count](../../solved-conjectures/research/lehmer-mahler-measure/how-much-of-a-binary-word-survives-all-bounded-period-reductions.md#passing-from-quotient-size-to-original-binary-words)

If a native determinant is $`z`$, the integral element $`2z-1`$ has nonzero integer norm. A modular hit at any scalar reading forces the prime to divide this norm. There are fewer than $`X^{4/5}`$ native determinants per factor and width by (4), and only polynomially many factors and widths in $`Q`$ for the fixed list. The degree of each radical is at most $`kd_i`$, and its log measure is at most $`aH_i`$ by the substitution identity for the minimal polynomial of $`\alpha_i^a`$. Archimedean word bounds give log norm $`O_{F,K}(Q\ln(2Q))`$ for each $`2z-1`$. Thus outside $`o(X/\ln X)`$ primes every scalar solution of $`x^k=y_i^a`$ in this range misses the determinant target. [Simultaneous norm sieve for radicals](how-many-high-order-multipliers-must-miss-the-same-binary-determinant.md#why-one-small-source-produces-many-different-multipliers)

For the common order $`U`$ in (3), take pairs with $`\gcd(a,k)=1`$ and $`\gcd(k,U)=1`$. Since $`\gcd(a,U)=1`$, there is a unique solution of $`x^k=y_i^a`$ in the subgroup of order $`U`$ and it generates that subgroup. At least $`A_iD_i/4`$ pairs remain: pairs with a prime dividing both coordinates number at most $`A_iD_i\sum_{j\ge2}1/j^2`$, and divisibility of $`k`$ by any prime factor of $`U`$ removes at most $`A_iD_i/16`$ more. At one source, distinct reduced fractions give distinct roots because the nonzero cross difference $`ak'-a'k`$ has absolute value below $`U`$ for large $`X`$. For two different sources a common root would force the chosen prime to divide

```math
             N_{F/\mathbb Q}(\alpha_i^{ak'}-\alpha_j^{a'k}).
```

Multiplicative independence makes this integer nonzero. There are $`O_{F,K,\alpha_1,\ldots,\alpha_r}(Q^2)`$ tests, each with log norm $`O_{F,K,\alpha_1,\ldots,\alpha_r}(Q)`$. Their prime divisors on the dyad cost $`o(X/\ln X)`$ more primes. Summing the surviving pairs proves (1). This argument counts actual elements of one fixed cyclic subgroup at each prime.

## An unconditional bound for one source and its powers

For one nontorsion algebraic unit $`u`$, write $`d_a=[\mathbb Q(u^a):\mathbb Q]`$ and $`H_a=\ln M(u^a)`$. There is an unconditional quantitative bound on one exact order. On a positive proportion of each sufficiently large dyad some $`q>\sqrt p`$ satisfies

```math
 \frac{E_K(p,q)}{\ln p}\ge
 c''_K\sum_{\substack{a\ge1\\H_a\le h_K}}
       \frac{\varphi(a)}{a\,d_a\ln(2d_a)}.                              \tag{5}
```

The sum is finite since $`H_a=a d_a H_1/d_1`$. Its terms through $`a\le h_K/H_1`$ already imply a bound of order $`1/(H_1d_1\ln(2d_1))`$ when $`H_1\le h_K`$. This follows from $`H_a\le aH_1`$, $`d_a\le d_1`$ and the uniform lower bound for the mean of $`\varphi(a)/a`$ on initial intervals. The latter follows by deleting multiples of common primes from a rectangle, as above.

To prove (5), take the finite Chebotarev set $`S`$ constructed above using only $`u`$. Write $`U=\mathop{\mathrm{ord}}(y)`$ for the order of its reading. Every degree-one place in $`S`$ has $`U\mid(p-1)/h`$, hence $`U`$ is coprime to the primes through $`T`$. The unconditional reciprocal-sum estimate inside $`S`$ allows any prescribed positive upper bound on $`\sum_{\ell\mid U}1/\ell`$ by making $`T`$ sufficiently large before taking the dyad limit. The fixed-unit order estimate allows deletion of the density-zero set where a reading has order at most $`\sqrt p`$. No exact index of $`y`$ needs to be prescribed in this argument. [Fixed-unit order estimate](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks)

If the sum is nonempty, take $`T`$ larger than every listed $`a`$ and force the reciprocal sum below one quarter of the smallest $`\varphi(a)/a`$ in this fixed list. For each such $`a`$ use $`D_a=\lfloor b_K Q/(d_a\ln(2d_a))\rfloor`$ in (4), replacing $`aH_i,d_i`$ there by $`H_a,d_a`$. The number of $`k\le D_a`$ coprime to both $`U`$ and $`a`$ is at least $`D_a\varphi(a)/(2a)`$ for all sufficiently large $`X`$. Inclusion-exclusion counts the numbers coprime to $`a`$ with a bounded error at this fixed $`a`$, and the reciprocal sum bounds the loss from $`U`$. Distinct reduced fractions $`a/k`$ yield distinct elements of order $`U`$. Applying the same norm sieve and summing the counts proves (5).

## An upper bound for rational powers of one reading

There is a uniform obstruction to improving (5) by allowing arbitrarily many powers of one source. Let $`F_0`$ be the stable power field of $`u`$, of degree $`f`$. To construct it, take $`m`$ divisible by the orders of all roots of unity occurring as ratios of conjugates of $`u`$ and put $`F_0=\mathbb Q(u^m)`$. Two conjugates have equal $`m`$th powers precisely when their ratio is torsion. Thus $`\mathbb Q(u^{ma})=F_0\subseteq\mathbb Q(u^a)`$ for all nonzero integers $`a`$. In the free abelian group of units of $`F_0`$ modulo torsion, let $`\eta`$ represent a primitive generator of the saturation of the subgroup generated by $`u^m`$. Choose its sign in this free abelian group so that in the group of all algebraic units modulo torsion, tensored with $`\mathbb Q`$ and written additively,

```math
               [u]=\frac{b}{v}[\eta],\qquad b,v>0,\qquad \gcd(b,v)=1.
```

Some positive powers of $`u`$ and $`\eta`$ are equal. The field $`\mathbb Q(\eta)`$ contains $`F_0`$ by the stable field property, and $`\eta\in F_0`$, so $`\deg\eta=f`$.

More generally take any algebraic unit $`\beta`$ such that $`\beta^k=u^a`$ for integers $`k>0`$ and $`a\ne0`$. Write $`[\beta]=(i/j)[\eta]`$ in lowest terms, $`j\ge1`$. We have $`F_0\subseteq\mathbb Q(\beta)`$ and $`\beta^{km}\in F_0`$. For $`e=[\mathbb Q(\beta):F_0]`$ its relative norm therefore differs from $`\beta^e`$ by a root of unity. That norm is a unit in $`F_0`$ on the saturated line generated by $`\eta`$, so $`j\mid e`$. Absolute logarithmic Weil heights give the exact measure identity

```math
       \deg\beta=ef,\qquad
       \ln M(\beta)=\frac{e|i|}{j}\ln M(\eta)\ge |i|\ln M(\eta).          \tag{6}
```

Fix a scalar reading $`y`$ of $`u`$ of order $`U`$. In the subgroup of order $`U`$, count solutions $`x^k=y^a`$ with $`\gcd(k,U)=1`$ admitting any such native lift of degree at most $`D`$ and log measure at most $`H_*`$. The number of distinct solutions is at most

```math
      2\left\lfloor\frac{H_*}{\ln M(\eta)}\right\rfloor
       \left\lfloor\frac{D}{f}\right\rfloor .                            \tag{7}
```

Indeed (6) bounds the possible numerators and denominators $`i,j`$. Each rational $`i/j`$ fixes $`a/k=(v/b)i/j`$. Two expressions of the same rational value with denominators coprime to $`U`$ give the same exponent modulo $`U`$ and hence the same $`x`$. Dobrowolski gives $`f\ln M(\eta)\longrightarrow\infty`$ as $`f\to\infty`$. At bounded degree the minimum positive log measure is positive by Northcott. Consequently (7) is $`O_{H_*}(D)`$ uniformly over the original source, even when its permitted powers or the heights of the defining exponents are unlimited. Its coefficient tends to zero as $`f\to\infty`$. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

For example a native support bound $`|A_n(\beta)|\le X^{1/4}`$ on $`X<p\le2X`$ at $`K\ge1`$ enforces both cutoffs in (7). The first $`\min(n,\deg\beta)`$ powers are linearly independent, giving $`\deg\beta\le (\ln X)/(4\ln2)`$. The finite binary support lower bound $`\ln|A_n(\beta)|\ge n(1-e^{-2\ln M(\beta)})/2`$ gives $`\ln M(\beta)<\ln2`$ in this range. Thus every coprime-denominator construction from this one reading that first proves the stated native support bound yields at most an absolute multiple of $`\ln p`$ elements at its order. [Finite native binary support bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

One can see the boundedness directly in the power sum in (5). Put $`t=\gcd(a,v)`$ and write $`a=tj'`$. Applying the norm argument in (6) to $`u^a`$ gives $`d_a\ge fv/t`$ and $`H_a\ge bj'\ln M(\eta)`$. Also $`\varphi(tj')/(tj')\le\varphi(t)/t`$. Summing first over $`j'\le h_K/(b\ln M(\eta))`$ and then over $`t\mid v`$, and using $`\sum_{t\mid v}\varphi(t)=v`$, bounds the sum in (5) by $`h_K/(bf\ln(2f)\ln M(\eta))`$. This holds even when high powers generate fields of much smaller degree.

A prescribed order $`q`$ different from $`U`$ also has an elementary bound for **all reduced fractions** $`a/k`$, including exponents that act noninjectively. Write $`q/U=t/s`$ in lowest terms. The equation $`x^k=y^a`$ forces $`q/U=\gcd(q,k)/\gcd(U,a)`$. This last ratio is already reduced since $`\gcd(k,a)=1`$, so $`\gcd(q,k)=t`$. Each slope therefore has at most $`t`$ solutions in the unique subgroup of order $`q`$. The reduced denominator of $`a/k=vi/(bj)`$ divides $`bj`$. Thus $`t\mid bj`$ forces $`t/\gcd(t,b)\mid j`$. There are at most $`D\gcd(t,b)/(ft)`$ possible $`j`$ in (7), and the root bound of $`t`$ cancels this extra denominator. Using (6) for $`u`$ itself gives $`b\le\ln M(u)/\ln M(\eta)`$. Altogether the count is bounded by

```math
       \frac{2H_*D\gcd(t,b)}{f\ln M(\eta)}
       \ \le\ \frac{2H_*D\ln M(u)}{f(\ln M(\eta))^2}.                  \tag{8}
```

For bounded source measure, (8) is $`O_{H_*,M(u)}(D)`$ with a coefficient tending to zero as $`f\to\infty`$, by Dobrowolski. An existing bounded-rank theorem gives the qualitative $`O(D)`$ bound even for arbitrary torsion phases and unreduced exponents when the native lifts are compared at one place. Formulas (7) and (8) retain the height of the primitive unit and directly bound the rational fractions using their reduced coordinates. [Bounded-rank count at one exact order](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

## What splitting alone gives

A Frobenius orbit in an extension of a residue field consists of elements with equal order. Each scalar element in $`\mathbb F_p`$ is fixed individually. Complete splitting therefore does not synchronize distinct readings. For example the reciprocal Salem polynomial $`T^4-T^3-T^2-T+1`$ splits at $`43`$. Its scalar roots $`3,17,29,38`$ have orders $`42,21,42,21`$ respectively, all above $`\sqrt{43}`$. Reciprocal pairs always have equal order. Frobenius gives no equality between these two pairs.

For two rational inputs the Schinzel–Wójcik theorem supplies infinitely many primes of equal order. Pollack also obtains infinitude for two elements of a number field with a suitable auxiliary prime ideal. His subsequent unconditional bounded-index theorem treats multiplicatively dependent inputs or two elements whose absolute norms both differ from one. Independent units have absolute norm one, and the proof of (1) needs a positive prime proportion to survive the norm exclusions. The unconditional criterion with two varying prime valuations in a narrow order interval and the sufficient $`o(\ln p)`$ criterion at one exact order still apply. [Pollack, Theorem 1.2](https://www.pollack-math.net/SchinzelWojcik.pdf) · [Pollack, bounded-index Theorem 1.1](https://doi.org/10.1007/s40879-025-00819-8) · [Unconditional order-interval and exact-order results](how-narrow-an-order-interval-can-contain-many-missing-half-determinants.md)
