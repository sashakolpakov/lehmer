# A single collision test for a rectangular array of binary digits

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, $`\ell=\lceil\sqrt n\rceil`$, and $`L=2^\ell`$. For $`x\in\mathbb F_p^\times`$ of order at least $`n`$ let $`S_n(x)`$ be the sums of subsets of the first $`n`$ powers, starting with one.

**Finite-group problem.** Prove that for some absolute $`0<\epsilon<1`$, at every sufficiently large prime and every eligible $`x`$, with $`r=\lceil(1-\epsilon)n/\ell\rceil`$, there exist integers satisfying

~~~math
 \sum_{j=0}^{r-1} b_j x^j=L\sum_{i=0}^{n-1}e_i x^i\pmod p,\qquad
 |b_j|\lt L,\quad (b_0,\ldots,b_{r-1})\ne0,\quad e_i\in\{-1,0,1\}.       \tag{1}
~~~

With $`\epsilon=0`$ this follows by counting the possible low digits and ordinary endpoints. A fixed positive saving $`\epsilon`$ is equivalent to a uniform positive exponential lower bound for $`|S_n(x)|`$. The equivalence remains true if the relation may use **any** consecutive $`r`$ positions on the left among the $`n`$ sites. All quantities in (1) are specified by the prime and the proposed constant.

## What a missing relation counts

Consider the indexed array of sums $`\sum_{j<r}c_jx^{a+j}`$ with $`0\le c_j<L`$, for $`0\le a\le n-r`$. Each column consists of $`\ell`$ binary digits with scalar weights $`1,2,\ldots,2^{\ell-1}`$. For a digit cap $`K\ge1`$ on the right, say the block is recoverable if its entire digit vector is determined by the residue

~~~math
       \sum_{j\lt r}c_jx^{a+j}+Lz,\qquad z\in K S_n(x).
~~~

This is equivalent to absence of (1) for that block with $`|e_i|\le K`$. Every allowed digit difference can be realized on both sides. Recovering the low tuple also recovers $`z`$ since $`p`$ is odd. Consequently

~~~math
                 L^r|K S_n(x)|\le p                                      \tag{2}
~~~

at every recoverable block, even if distinct upper words have the same endpoint. A uniform binary exponent implies (1) on every placement by choosing $`\epsilon`$ smaller than that exponent divided by $`\ln2`$.

For a sharp formula put $`K_n=\lceil\ln\ln(n+3)\rceil`$. For each width $`n`$ maximize the recoverable length over its primes, eligible multipliers and placements, calling the result $`R_n`$. Let $`R_n^{\rm all}`$ instead require every placement of that length at the chosen prime and multiplier to be recoverable. Length zero is allowed. For $`h=\inf_\alpha\ln M(\alpha)`$ over nontorsion units,

~~~math
 \lim_{n\to\infty}\frac{\ell R_n^{\rm all}}{n}
 =\lim_{n\to\infty}\frac{\ell R_n}{n}=1-\frac{h}{\ln2}.                 \tag{3}
~~~

Both limits survive deletion of any fraction $`o(1)`$ of primes per dyad. The individual lower bound on $`\ln|K_n S_n(x)|/n`$ at order at least $`n`$ gives the upper bound in (3) by (2). The same reasoning works for any $`K_n\to\infty`$ with $`\ln K_n=o(\ell)`$, using (2) of the linked result. [Estimate at every prime](the-exact-subset-sum-exponent-as-the-order-cutoff-varies.md#a-lower-bound-at-each-individual-prime)

## Recovering the whole block at one multiplier in every large dyad

Fix a nontorsion unit $`\alpha`$ of degree $`d`$ with log measure $`H<\ln2`$, and fix $`0<\theta<1-H/\ln2`$. For each $`n`$ take a prime $`u\sim\theta n/(d\ell)`$, for example the first prime at least this number, and put $`D=du`$. If $`P`$ is the minimal polynomial of $`\alpha`$, then $`P(T^u)`$ is eventually irreducible. Indeed $`\alpha`$ is a $`u`$th power in $`\mathbb Q(\alpha)`$ for only finitely many primes $`u`$. Such a root in the field would itself be a degree-$`d`$ unit of log measure $`H/u`$, contrary to bounded-degree finiteness. For odd prime $`u`$ the binomial irreducibility criterion and the degree tower give the claim. Let $`\gamma^u=\alpha`$. Its degree is $`D`$ and its log measure is $`H`$. [Capelli's criteria](https://arxiv.org/pdf/0904.3057#page=27)

At a positive proportion of primes in every sufficiently large dyad, $`P`$ has a root $`x_0`$ and $`u\nmid p-1`$. Indeed primes splitting in the fixed normal closure have positive relative density in each dyad. Siegel–Walfisz shows that the relative proportion of primes $`1\bmod u`$ tends to zero, since $`u\asymp_{\theta,d}\sqrt n`$. Primes at which a root can have order below $`n`$ divide the product of the nonzero norms of $`\alpha^j-1`$ for $`1\le j<n`$. Its log absolute value is $`O_\alpha(n^2)`$. Discard these primes. The unique solution to $`x^u=x_0`$ has the same order as $`x_0`$. [Chebotarev's theorem](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=24) · [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chap-errorbounds2.html)

Every block of length $`D`$ is recoverable at $`x`$ for all sufficiently large $`n`$. In $`\mathbb Z[\gamma]`$ the first $`D`$ powers are an integral basis of the order as an abelian group. So are $`D`$ consecutive powers starting at any $`a\ge0`$, since $`\gamma`$ is a unit in this order. For $`(b_0,\ldots,b_{D-1})\ne0`$ with $`|b_j|<L`$, the sum $`\sum b_j\gamma^{a+j}`$ is nonzero modulo $`L\mathbb Z[\gamma]`$. Subtracting $`L`$ times an upper digit difference gives a nonzero algebraic integer. As long as the block stays within the $`n`$ sites, its norm has absolute value at most

~~~math
        \big(nL(K_n+1)\big)^D e^{(n-1)H}.
~~~

This follows by bounding the polynomial at every embedding. Its logarithm is at most $`(\theta\ln2+H+o(1))n<\ln p`$. Reduction at $`x`$ cannot make the difference zero. This holds simultaneously for every upper word and every placement. Since $`\ell D/n\to\theta`$, taking fixed $`H`$ down to $`h`$ and $`\theta`$ up to $`1-H/\ln2`$ proves the lower bound in (3).

For the original binary assertion, if uniform exponential growth fails, the individual-prime estimate for $`K S_n`$ gives $`h=0`$. Indeed if $`h>0`$, choose a fixed digit cap $`K`$ with error below $`nh/2`$ at order at least $`n`$. Then $`|K S_n|\le |S_n|^{\lceil\log_2(K+1)\rceil}`$ gives a fixed positive binary exponent. With $`h=0`$ and any proposed $`\epsilon`$, the construction with $`H<\epsilon\ln2/2`$ allows $`\theta>1-\epsilon`$. All length-$`r`$ blocks are recoverable on a positive proportion of primes in every sufficiently large dyad, even with the enlarged upper alphabet. This contradicts (1) with any allowed placement. The binary test may therefore be imposed on an arbitrary unbounded sequence of widths after deleting a fraction $`o(1)`$ of each tested dyad. The remaining question is the existence of an absolute saving in (1).
