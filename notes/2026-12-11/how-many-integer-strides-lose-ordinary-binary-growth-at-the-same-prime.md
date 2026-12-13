# How many integer strides lose ordinary binary growth at the same prime?

Write $`S_m(y)`$ for the set of ordinary binary sums on $`1,y,\ldots,y^{m-1}`$ over $`\mathbb F_p`$, and $`c_m(y)`$ for the probability that two independent fair binary words give the same sum. Put $`n=\lfloor\log_2p\rfloor`$. Changing the multiplier to $`y^q`$ samples a stride in the powers of the same element. At every fixed $`A>1`$ and $`\eta>0`$, there are positive-relative-lower-density prime families in which at least $`\rho(A)-\eta-o(1)`$ of the integer strides $`(\ln n)^A\le q<2(\ln n)^A`$ have

```math
 |S_n(y^q)|\le p^{\log_2\lambda+o(1)},
```

while at least $`1-\rho(A)-o(1)`$ have $`|S_n(y^q)|=p^{1-o(1)}`$. Here $`\lambda`$ is Lehmer's degree-ten Salem number, $`\rho`$ is the Dickman function, and the base order is greater than $`p^{1/3}`$. All these cardinalities use the original logarithmic width. The distribution comes from which factors of a stride can be absorbed by algebraic conjugacies. For general multipliers there is also a near-full binary entropy conclusion on short arithmetic intervals *inside* the original exponent range, given below.

## A budget for degree losses at all integer strides

Let $`\alpha\ne0`$ have algebraic degree $`d`$, put $`d_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$ and fix any integer $`Q\ge1`$. There are nonnegative real numbers $`w_{\ell,j}`$ indexed by prime powers $`\ell^j\le Q`$ such that simultaneously for all $`q\le Q`$,

```math
 w_{\ell,j}\le\ln\ell,\qquad
 \sum_{\ell,j}w_{\ell,j}\le\ln d,\qquad
 \ln d_q\le\sum_{\ell^j\mid q}w_{\ell,j}.                                \tag{1}
```

Indeed write $`K_a=\mathbb Q(\alpha^a)`$. For $`g=\gcd(a,b)`$, Bézout's identity gives $`K_g=K_a K_b`$, and $`K_{[a,b]}\subseteq K_a\cap K_b`$. The elementary degree bound on a compositum gives $`d_a d_b\le d_g d_{[a,b]}`$. Order all the prime-power levels up to $`Q`$ so that each power of a given prime comes after its lower ones. Build $`\mathrm{lcm}(1,\ldots,Q)`$ from 1 by adjoining each level in this order, i.e., multiply the current index $`a`$ by the corresponding $`\ell`$. Give that level weight $`\ln(d_{a\ell}/d_a)`$, which belongs to $`[0,\ln\ell]`$ by adjoining an $`\ell`$th root. The total telescopes. Along the subchain of levels in a given $`q`$, the increment at each level is at most its weight by the degree inequality just proved: use the prior full index and the new partial index, whose gcd is the prior partial index. Summing gives (1). In particular at most $`\log_2 d`$ prime strides in any range have $`d_\ell>1`$.

For $`X\ge2`$, take $`Q=\lceil2X\rceil`$ and any $`z\ge2`$. Let $`L_z=\mathrm{lcm}(1,\ldots,\lfloor z\rfloor)`$ and let $`q_{>z}`$ be the product, with multiplicities, of the prime factors of $`q`$ greater than $`z`$. For any $`e>0`$, all but $`O(X\ln d/(ez))`$ integers $`X\le q<2X`$ have

```math
           q/d_q\ \ge\ e^{-e}\,q/\gcd(q,L_z)\ \ge\ e^{-e}\,q_{>z}.         \tag{2}
```

Each power $`\ell^j>z`$ in (1) divides at most $`3X/\ell^j`$ of the integers in the interval. Sum the excess weights and use Markov's inequality. The weights for $`\ell^j\le z`$ on a given $`q`$ total at most $`\ln\gcd(q,L_z)`$. This proof is uniform in the prime powers that occur among conjugate ratios.

## A finite-field collision bound and the lanes in the original word

Fix $`C\ge1`$. On a single relative-density-one set of primes, take any mark of order greater than $`2n^2`$ with $`K=|S_n(y)|\le 2^{n-1}`$. Set $`h_0=c(\ln\ln(3n)/\ln(3n))^3`$ for a sufficiently small absolute $`c>0`$ and write

```math
 I(t)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)],\qquad
 v=\sqrt{1-e^{-2t}} .
```

This is increasing to $`\ln2`$. There is a set of at most $`2\log_2 n`$ exceptional **primes** $`s`$, depending on the mark. Every multiple $`q\le n^C`$ of every other prime $`s`$ satisfies, for all $`1\le m\le n`$,

```math
 c_m(y^q)\le e^{-m I(s h_0)}+n^{O_C(1)}K/p .                              \tag{3}
```

Moreover for every $`X`$ with $`2X\le n^C`$, all but $`O(X\ln n/z)`$ integers $`q\in[X,2X)`$ satisfy the same inequality with $`s h_0`$ replaced by $`e^{-1}q_{>z}h_0`$. More generally one can replace $`q_{>z}`$ by $`q/\gcd(q,L_z)`$. The exceptional integers in this latter assertion can depend on $`X,z,y`$. A reciprocal collision probability is a lower bound on the support size.

Here are the transfer details. Draw $`F`$ as the nonzero or zero difference of two independent fair binary words on the original $`n`$ sites. Independently draw $`V`$ as their analogue on $`m`$ sites. Write $`U=\Pr(F\ne0,F(y)=0)=c_n(y)-2^{-n}\ge1/(2K)`$. For each $`F\ne0`$ trim any initial monomial and normalize its leading sign. For a given $`q`$ take the product $`D`$ of its distinct noncyclotomic monic irreducible factors that do **not** divide $`V(T^q)`$. Every nonempty product has degree at most $`n`$ and measure at most $`\sqrt n`$ by Parseval and Jensen. When $`F,V\ne0`$ charge all dyadic prime divisors of $`\mathrm{Res}(D,V(T^q))`$, taking the empty resultant as one. Zero draws have charge zero. Nonzero resultants have log absolute value at most $`n\ln n+qn\ln\sqrt n`$. Thus their average number of dyadic prime divisors is $`O((1+q)\ln n)`$. Sum the charge probabilities over $`q\le n^C,m\le n`$. Their total over all dyadic primes is $`n^{O_C(1)}`$. Removing at most $`O(2^n/n^3)`$ primes makes every individual charge probability at most $`n^{O_C(1)}/p`$, by Markov's inequality with a large enough polynomial exponent. These dyadic exclusions imply relative natural density zero through arbitrary cutoffs.

Given $`F\ne0,F(y)=0`$ choose any one marked factor $`P`$ of its trimmed polynomial. It is nontorsion since the order of a root of unity of degree at most $`n`$ is at most $`2n^2`$, and is a unit by the end coefficients. For a root $`\alpha`$, Dobrowolski gives $`\ln M(\alpha)\ge h_0`$, so $`\ln M(\alpha^q)\ge(q/d_q)h_0`$ by the height power law. When a prime $`s`$ preserves the degree, every multiple $`q`$ has $`q/d_q\ge s`$ because $`d_q\le(q/s)d_s`$. Conditional on the returning draw, the sum over prime $`s`$ of the conditional probabilities of a degree drop is at most $`\log_2 n`$ by (1). At most $`2\log_2 n`$ of them can have a drop probability greater than one half. For the remaining ones, retain returning draws with degree preserved. For general integers in a stride interval use (2) with $`e=1`$ and average first over the same conditional distribution of $`F`$, losing at most twice the indicated number of exceptional strides at coverage one half. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

Whenever a retained draw has $`\ln M(\alpha^q)\ge t`$, the native probability of $`V(\alpha^q)=0`$ is at most $`e^{-m I(t)}`$ by the finite binary largest-atom inequality applied to $`\alpha^q`$. The collision probability of two independent words is at most their largest atom. The independent second draw has modular return probability $`c_m(y^q)`$; subtracting the native probability leaves a lower bound on the probability of a nonnative modular return. On this event $`D`$ contains the chosen $`P`$ and the resultant is charged. At least $`U/2`$ mass of first draws qualifies. The charge budget gives (3) and its integer version. [Finite native largest-atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

In particular fix $`\delta<1`$ and suppose $`K\le p^\delta`$. For a prime outside the indicated set, with $`s h_0\to\infty`$ and $`s\le q\le n`$ a multiple of $`s`$, every residue class modulo $`q`$ in the original sites forms a binary list of length $`m=\lfloor n/q\rfloor`$ or $`\lceil n/q\rceil`$. If $`q=o(n)`$, each has collision entropy at least $`(\ln2-o(1))m`$ by (3). The second term is negligible against $`2^{-m}`$ since $`q\to\infty`$. All these ordinary lanes occur at the one marked $`y`$ in its original $`n`$ positions. At full width (3) gives $`|S_n(y^q)|\ge p^{1-\delta-o(1)}`$ in the same regime. To obtain a polynomial loss from $`p^{1-\delta}`$ it suffices that $`s h_0>\tfrac12\ln n`$: a nonzero signed word of width $`n`$ has Mahler measure at most $`\sqrt n`$, so a marked factor of larger measure admits no such native collision at all. If $`K=p^{o(1)}`$ the short lanes jointly support $`n\ln2-o(n)`$ nats of independent *lane* entropy before adding their endpoints; the endpoint of their total sum has entropy at most $`\ln K=o(n)`$. This identifies a loss across residue classes while leaving the absolute full-word binary lower bound open.

## How frequently the divisor condition can fail

For a degree $`d\le n`$ put $`z=\ln n\,\ln\ln n`$ in (2). On a proportion $`1-o(1)`$ of the integers in each interval, $`q/d_q\ge e^{-1}q_{>z}`$. Write $`X=(\ln n)^A`$, with $`A>1`$ fixed, and test $`q/d_q>(\ln n)^{B+o(1)}`$ for $`0<B<A`$. The upper asymptotic proportion failing is at most

```math
 \rho(A)+
 \sum_{1\le j\le B}\frac1{j!}
 \int_{\substack{v_i\ge1\\\sum_i v_i\le B}}
      \rho\!\left(A-\sum_i v_i\right)\,
      \frac{dv_1\cdots dv_j}{v_1\cdots v_j}.                             \tag{4}
```

For $`B\le1`$ the sum vanishes. To see the formula, write each integer as a $`z`$-smooth factor and its complementary $`z`$-rough part. A repeated prime in the rough part costs $`O(1/z)`$ in proportion. For a squarefree rough part with $`j`$ primes $`\ell_i=z^{v_i}`$ and product $`b\le(\ln n)^{B+o(1)}`$, the count of smooth complementary factors in $`[X/b,2X/b)`$ is $`(X/b)(\rho(A-\sum v_i)+o(1))`$ uniformly, by the uniform bounded-parameter Dickman estimate. The prime reciprocal sums converge on log scales to $`dv/v`$ by the prime number theorem and partial summation. The integration boundary has measure zero; for $`B=1`$ the endpoint contribution from a shrinking interval at one vanishes. Division by $`j!`$ removes the ordering, and rough part one supplies the first term. In particular a threshold of order $`\ln n`$ for a fixed parent has Dickman upper bound $`\rho(A)+o(1)`$. [Hildebrand and Tenenbaum on smooth numbers, §1](https://tenenb.perso.math.cnrs.fr/PPP/Survey_friables.pdf#page=5)

## An ordinary prime-field example attaining the Dickman proportion

Fix $`A>1`$ and $`\eta>0`$. Let $`K_0`$ be the normal closure of $`\mathbb Q(\lambda)`$. Choose a fixed prime cutoff $`Z`$ containing the primes ramified in $`K_0`$ and sufficiently large depending on $`\eta`$. Choose a fixed positive integer $`M`$ supported on the primes $`\ell\le Z`$, with each exponent so large that $`\sum_{\ell\le Z}\ell^{-1-v_\ell(M)}<\eta/20`$. Let $`K_*`$ be the normal splitting field of all $`M`$th roots of all conjugates of $`\lambda`$, including $`\mu_M`$. It is unramified outside primes at most $`Z`$: away from $`M`$ and the original ramification, the monic binomials have unit discriminant at each prime since all conjugates are algebraic units. For $`\ell>Z`$, $`K_*\cap\mathbb Q(\mu_\ell)=\mathbb Q`$ because the cyclotomic field is totally ramified at $`\ell`$. Write $`\Delta>0`$ for the splitting density of $`K_*`$.

At primes splitting in $`K_*`$ the mean of $`\sum_{Z<\ell\le z,\ \ell\mid p-1}1/\ell`$ over each dyadic interval has limiting upper bound $`O(1/Z)`$ for $`z=c\ln n`$, with any fixed $`0<c<1`$. Indeed for each fixed $`Y>Z`$ the conditional limiting sum through $`Y`$ equals $`\sum_{Z<\ell\le Y}1/[\ell(\ell-1)]`$ by Chebotarev and the field intersection just proved. For the remaining tail through $`z`$, Brun–Titchmarsh at moduli $`\ell\le z`$ bounds the unconditional dyadic mean by $`O(1/Y)`$, hence the conditional mean by $`O(1/(\Delta Y))`$. Let $`Y\to\infty`$ with $`K_*`$ fixed. Choose $`Z`$ large enough that on a positive fraction of split primes the tail is less than $`\eta/20`$, by Markov. The order of a reduction of $`\lambda`$ exceeds $`p^{1/3}`$ after a relative-density-zero exclusion, as follows from the norms of $`\lambda^i-1`$. [Brun–Titchmarsh inequality, Lemma 2.6](https://api.repository.cam.ac.uk/server/api/core/bitstreams/6d8f793e-1ea0-4b81-bb1c-ee3037f19c29/content#page=6)

At each retained prime fix a root $`w`$ of an $`M`$th root of $`\lambda`$ under reduction; thus $`w^M`$ is the chosen reduction. Set
```math
 R=\mathrm{lcm}\{\ell^j\le z:\ell>Z,\ \ell\nmid p-1\},\qquad T=MR.
```
By the prime number theorem $`T\le M\exp((1+o(1))z)=o(n)`$. The unique $`R`$th root $`y`$ of $`w`$ satisfies $`y^T=w^M`$, and its order exceeds $`p^{1/3}`$. In $`[X,2X)`$ the $`z`$-smooth numbers have asymptotic proportion $`\rho(A)`$ since $`\ln X/\ln z\to A`$. Among these smooth integers the loss from prime powers larger than the maximal allowed powers below $`z`$ is $`O(1/\sqrt z)`$. Indeed $`\sum_{\ell\le z}\ell^{-1-\lfloor\log_\ell z\rfloor}=O(1/\sqrt z)`$ by splitting at $`\sqrt z`$; the count of multiples in the dyad is at most $`2X`$ times that sum. The fixed small primes whose exponent exceeds that in $`M`$ cost at most $`\eta X/10`$. The medium primes omitted because they divide $`p-1`$ likewise cost at most $`\eta X/10`$. Thus at least $`(\rho(A)-\eta-o(1))X`$ integers in this interval divide $`T`$.

Each such $`q`$ makes $`y^q`$ a root reduction of index $`T/q=o(n)`$ of the same fixed $`\lambda`$. The fixed-unit support comparison gives $`\ln |S_n(y^q)|=n b_\gamma+o(n)`$ for a unit $`\gamma`$ in a fixed finite list with a positive power equal to $`\lambda`$, uniformly over the indices. Here $`b_\gamma`$ is its native ordinary binary growth rate. Native Minkowski packing gives $`b_\gamma\le\ln M(\gamma)\le\ln\lambda`$, the latter inequality by the degree and height power formulas. This proves the claimed slow side. [Simultaneous fixed-unit support formula](which-root-indices-of-one-fixed-unit-can-lose-exponentially-many-adjacent-endpoint-pairs.md)

For the complementary fast side choose any rational irreducible factor of $`P_\lambda(T^T)`$ marked at $`y`$ and a root $`\alpha`$ whose $`T`$th power is $`\lambda`$. If $`(\alpha')^q=\alpha^q`$ for a conjugate then $`|(\alpha')^T|=\lambda`$. The Salem number $`\lambda`$ is its only conjugate of this modulus. Thus $`(\alpha')^T=\lambda`$ and $`d_q\le\gcd(T,q)`$. The same fixed-unit Kummer argument gives independent index $`t\mid T`$ with $`T/t`$ bounded; hence $`\deg\alpha\ge t\deg\lambda`$ and $`\ln M(\alpha)\gg_\lambda1`$. Whenever $`q`$ has a prime factor greater than $`z`$, the height power formula now gives $`\ln M(\alpha^q)\gg_\lambda z`$. In particular the native collision probability at width $`n`$ is $`2^{-n+o(n)}`$ by the native bound $`I`$.

For completeness there is one relative-density-one prime set transferring this last estimate simultaneously for all $`T,q\le n`$. For each $`T`$ and its monic irreducible factors, average over two independent fair words at the exponents $`0,q,\ldots,(n-1)q`$. On nonnative differences charge the dyadic prime divisors of the nonzero resultant with the factor. Its log size is at most $`O_\lambda(n\ln n+nq)`$ since the degree is $`O_\lambda(n)`$ and the measure at most $`\lambda`$. The number of factors and parameters is polynomial in $`n`$; by the same Markov argument the modular collision probability is at most its native value plus $`n^{O(1)}/p`$ at every marked root on the retained primes. This proves $`p^{1-o(1)}`$ ordinary growth on every stride with a prime factor greater than $`z`$, a proportion $`1-\rho(A)+o(1)`$. Changing $`\eta`$ can change the positive-density prime set. The construction compares two populations of strides at a single genuine high-order multiplier and does not assume a counterexample to the Mahler gap.

