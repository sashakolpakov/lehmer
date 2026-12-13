# How many multipliers can miss one half?

Fix $`C>0`$. At each odd prime put $`L=\log p`$ and $`n=\lceil CL\rceil`$. For $`x\in\mathbb F_p^\times`$ let $`b_p(x)`$ be the minimum of $`\max_j|a_j|`$ over all integer words with $`\sum_{j<n}a_jx^j=1/2\bmod p`$. Write $`N_p(m)`$ for the number of multipliers of order at least $`(\log_2 p)^2`$ with $`b_p(x)>m`$. Each such multiplier gives an even count in the subset-sum parity test. [The parity identity](a-single-rational-target-for-the-mahler-gap.md#a-parity-test-using-only-distinct-subset-sums)

Take $`m=\lceil L^3\rceil`$. **Lehmer's conjecture is equivalent to the existence of fixed $`C,K>0`$ for which $`N_p(m)\le K L/\log L`$ on a density-one set of primes.** The upper bound obtained unconditionally, for each fixed $`C>1/\log\vartheta`$ where $`\vartheta^3=\vartheta+1`$ and $`\vartheta>1`$, is

```math
       \log(1+N_p(m))\le
         \left(\frac{1}{24C}+o_C(1)\right)\frac{\log p}{\log\log p}
```

at every sufficiently large prime. The first statement allows an arbitrary fixed multiple of the indicated number of exceptions. The upper bound is on the logarithm of their number.

## Counting the polynomials forced by an even count

More generally, take $`m=m(p)`$ with $`\log m=o(L)`$ and $`\log\log(2n)=o(\log m)`$. If $`C>1/\log\vartheta`$ then

```math
       \log(1+N_p(m))\le
         \left(\frac{1}{8C}+o(1)\right)\frac{L}{\log m}.                 \tag{1}
```

Here the prime varies with fixed $`C`$. To see this, take

```math
      w=\log m-\tfrac12\log\log(2n)-2,\qquad U=L/w.
```

For large primes $`w\sim\log m`$, $`w>2L/n`$ and $`U\to\infty`$. Use the stable filtration of the evaluation lattices on successive prefixes. If any prefix of length $`t\le n`$ is entirely below slope $`w`$, the maximum-norm covering estimate puts a representative of every residue in the box of radius $`\sqrt{2\mathrm e/\pi}\, e^w\sqrt{2\log(2t)}<m`$. At a failure the last equal pair of positive codimensions therefore supplies an integer $`1\le k\le U`$ and a primitive irreducible noncyclotomic polynomial $`Q`$ vanishing at $`x`$. With $`d=\deg Q`$ and $`H=\log M(Q)`$ this gives

```math
            d\le k,\qquad (n-2k)H+wk\lt L,\qquad H\lt L/n\le1/C .             \tag{2}
```

The last strict inequality follows using $`w>2L/n`$. Eligibility excludes a cyclotomic marked factor. This step uses the covering theorem of Letwin, Reis and Rothvoss in the maximum norm. [The last equal pair](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair) · [Maximum-norm covering](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold) · [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Since $`U=o(n)`$, multiplying the bound for $`H`$ in (2) by $`d\le k`$ and using $`k(L-wk)\le L^2/(4w)`$ gives uniformly

```math
                         dH\le (1+o(1))\,\frac{U}{4C}.
```

For each fixed $`0<h<\log\vartheta`$, the Dubickas–Konyagin bound on the number of normalized degree-$`d`$ polynomials with nonzero constant and log measure at most $`h`$ is $`\exp((h/2+o_h(1))d)`$ as an upper bound. To apply it uniformly, partition $`[0,1/C]`$ into finitely many bins of length at most $`\eta`$, with positive upper endpoints strictly below $`\log\vartheta`$. At its bin endpoint $`h`$ each label satisfies $`dh\le dH+\eta U`$. Bounded degrees contribute finitely many labels. There are at most $`U`$ degrees and each polynomial supplies at most $`U`$ roots. Their polynomial factors contribute $`o(U)`$ to the logarithm. First take the prime limsup and then let $`\eta\downarrow0`$ to obtain (1). [Dubickas and Konyagin, Theorem (ii)](https://doi.org/10.4064/aa-86-4-325-342)

In particular, for every prescribed $`g(p)\to\infty`$ one can choose a budget $`m(p)=p^{o(1)}`$ so that $`N_p(m)\le g(p)`$ at **every** sufficiently large prime. For example take $`\log m\sim L/U_0`$ with $`U_0=\min(\sqrt L,\sqrt{\log(2+g(p))})`$. Then (1) gives $`\log(1+N_p(m))=O_C(U_0)=o(\log(2+g(p)))`$. This statement is unconditional at any fixed $`C>1/\log\vartheta`$; the freedom to enlarge the digit budget with the tolerated count matters here.

## How a missing target propagates to power preimages

Suppose a fixed nontorsion algebraic unit has primitive minimal polynomial $`P`$, degree $`d`$ and log measure $`H<1/C`$. Put $`a=(1-CH)/d>0`$. For any digit budget $`m=m(p)\ge1`$ with $`\log(2nm+1)=o(L)`$, let $`V=L/\log(2nm+1)`$. For every fixed $`A>0`$ there is a set of primes of positive lower density where, for all sufficiently large primes in the set,

```math
  N_p(m)>A V,\qquad
  \sum_{x\ \mathrm{eligible}}
    \frac{1}{L}\left(\log\frac{2n b_p(x)+1}{2nm+1}\right)_+
       >A\log V .                                                       \tag{3}
```

Fix an integer $`J`$ and take primes splitting completely in the splitting field of $`P(T^{2^J})`$. At each such prime choose a root $`x_0`$ of $`P`$. Outside a density-zero set it has the required order by the norm sieve for $`\alpha^j-1`$. Each $`t=2^j`$ with $`0\le j\le J`$ divides $`p-1`$, and $`x_0`$ is a $`t`$th power. If $`\gcd(u,p-1)=1`$, then $`y^{tu}=x_0`$ has exactly $`t`$ solutions. Distinct exponents $`b=tu\le aV/2`$ have disjoint solution sets, since a shared solution would have order at most their difference, while its order is at least that of $`x_0`$. Also the decomposition of such an exponent into $`t,u`$ is unique since $`u`$ is odd.

At any such $`y`$, the polynomial $`P(T^b)`$ has degree $`bd`$ and measure $`e^H`$. All its roots are algebraic integers, so it shares no root with $`2F-1`$ for any integral polynomial $`F`$. If $`2F(y)=1`$ and $`\deg F<n`$, their nonzero integral resultant is divisible by $`p`$. Its upper bound from the product over the complex roots gives

```math
          \frac{\log(2n b_p(y)+1)}L\ \ge\ \frac{a}{b}.                  \tag{4}
```

In particular $`b_p(y)>m`$ when $`b\le aV/2`$, and each such $`y`$ contributes at least $`a/(2b)`$ to the sum in (3).

The following uniformity in $`J`$ is needed to make the constant in (3) arbitrary. There is $`c_P>0`$ independent of $`J`$ such that on a positive lower density of the selected split primes,

```math
 \#\{1\le u\le B:\gcd(u,p-1)=1\}\ge c_P B
```

for every $`B\ge B_0(P)`$. To verify this, choose a fixed $`z`$ larger than every prime divisor of $`2\,\mathrm{disc}(P)`$. The splitting fields of $`P(T^{2^J})`$ are unramified outside these same primes for all $`J`$, by the polynomial discriminant and the unit constant. For a prime $`q>z`$ the cyclotomic field of conductor $`q`$ is therefore disjoint from the splitting field by total ramification at $`q`$. Among completely split primes the limiting expectation of $`\sum_{q>z,\,q\mid p-1}1/q`$ is $`\sum_{q>z}1/(q(q-1))\le 1/\lfloor z\rfloor`$. For each fixed $`J`$ the tail exchange follows from Brun–Titchmarsh up to the square root of the dyadic prime bound, and the elementary bound for the larger divisors. The conditioning density may depend on $`J`$ and is fixed before the tail limit. On a positive lower density of those primes the sum is at most $`3/\lfloor z\rfloor`$. Sieving $`1\le u\le B`$ first by the fixed primes through $`z`$ retains $`B\prod_{q\le z}(1-1/q)+O_z(1)`$ candidates. The remaining prime divisors remove at most $`3B/\lfloor z\rfloor`$. Taking $`z`$ sufficiently large gives the claimed $`c_P`$. [Prime-average sieve for power preimages](how-many-small-ramified-fields-represent-residues-at-one-prime.md#how-many-arbitrary-exceptions-the-equivalence-permits)

For each fixed $`t`$ use $`B=aV/(2t)`$. The number of solutions is at least $`t c_P B=c_P a V/2`$. Partial summation gives $`\sum_{u\le B,\,\gcd(u,p-1)=1}1/u\ge c_P\log B-O_P(1)`$. After summing over the $`t`$ roots at each exponent, (4) contributes at least $`(a/2)(c_P\log B-O_P(1))`$ for this $`t`$. Sum over $`J+1`$ choices and take fixed $`J`$ sufficiently large for both bounds in (3). The permitted starting prime can depend on $`J`$. The same prime set works for every choice of budget with $`V\to\infty`$.

With $`m=\lceil L^3\rceil`$ one has $`V\sim L/(4\log L)`$. If $`Ch_{\mathrm M}<1`$ there is a source as in (3), contradicting any proposed $`O(L/\log L)`$ allowance on density-one primes. If $`Ch_{\mathrm M}\ge1`$, the logarithmic diameter theorem gives $`N_p(m)=0`$ for all eligible multipliers at every sufficiently large prime. Here $`h_{\mathrm M}`$ is the infimum of $`\log M`$ over nontorsion algebraic units. This proves the opening equivalence including the critical width when the infimum is positive. Whether the upper bound in (1) can be brought down to the scale in (3) at some fixed $`C`$ remains open.

## When the digit exponent is fixed first

There is a stronger lower bound in a different order of limits. Fix a source $`P`$ with $`CH<1`$ as above and fix $`0<\eta<1`$. For every sufficiently small **fixed** $`\epsilon>0`$, take $`m=\lfloor p^\epsilon\rfloor`$. On a positive density of primes one has

```math
       N_p(m)\ \ge\ d\sum_{b=1}^{B} b,\qquad
       B=\left\lfloor\frac{(1-\eta)(1-CH)}{d\epsilon}\right\rfloor .            \tag{5}
```

Take primes splitting the finitely many $`P(T^b)`$ through this $`B`$. The roots for distinct $`b`$ are disjoint over the complex numbers since their positive absolute logarithmic heights are $`h(\alpha)/b`$. Omit the finitely many primes dividing their pairwise resultants or discriminants. There are $`bd`$ distinct reduced roots for each exponent. They are eligible outside a density-zero set by applying the order sieve to this fixed family. Each has $`\log(2n b_p(y)+1)/L\ge (1-CH)/(bd)\ge\epsilon/(1-\eta)`$ by (4), whereas $`\log(2nm+1)/L=\epsilon+o(1)`$. This proves (5).

Thus if $`Ch_{\mathrm M}<1`$, removing any density-zero prime set, even one chosen separately for each fixed $`\epsilon`$, leaves, after letting $`\eta\downarrow0`$,

```math
   \liminf_{\epsilon\downarrow0}\epsilon^2
       \limsup_{p\to\infty} N_p(\lfloor p^\epsilon\rfloor)
       \ \ge\ \frac{(1-CH)^2}{2d}>0 .
```

Above or at the global threshold every inner limit superior is zero by the diameter theorem. A uniform estimate of order $`o(\epsilon^{-2})`$ in these ordered limits would therefore suffice for the gap. Formula (5) uses splitting conditions depending on $`\epsilon`$; it makes no quadratic-scale assertion on a positive-density prime set for the cubic logarithmic digit budget.


For these same fixed exponents, the prime **mean** of the number of distinct roots supplied by $`P(T),\ldots,P(T^B)`$ is between $`B`$ and $`c_\alpha B`$. Indeed each rational irreducible factor contributes one root on average by Chebotarev and the orbit-counting lemma. The number of factors of $`P(T^b)`$ is bounded independently of $`b`$. For each factor choose a root $`\beta`$ with $`\beta^b=\alpha`$ by conjugacy. If $`e=[\mathbb Q(\beta):\mathbb Q(\alpha)]`$, its relative norm differs from $`\beta^e`$ by a root of unity. This norm has positive height $`e h(\alpha)/b`$ in the fixed field $`\mathbb Q(\alpha)`$; Northcott's theorem gives a positive lower bound there. Consequently each factor has degree $`ed\gg_\alpha bd`$, proving the bound on their number. Distinct exponents have disjoint roots as above. Removing a density-zero set does not affect these bounded averages at fixed $`B`$. Thus, taking the prime mean first, even $`o(1/\epsilon)`$ as an upper bound for the mean of $`N_p(\lfloor p^\epsilon\rfloor)`$ would suffice for Lehmer at some fixed $`C`$. [Mean number of roots in power preimages](how-many-exceptional-multipliers-come-from-power-preimages.md#the-average-number-of-preimages)
