# The critical width for losing half the even–odd subset-sum pairs

Let $`S_n(z)`$ be the set of binary sums of $`1,z,\ldots,z^{n-1}`$, and put $`s_n(z)=|S_n(z)|`$. For a nontorsion algebraic unit $`\alpha`$ let $`h(\alpha)=\inf_n n^{-1}\log s_n(\alpha)`$ and $`h_*=\inf_\alpha h(\alpha)`$. Concatenation makes the first infimum a limit. Fix $`D>0`$ and $`n=\lceil D\log p\rceil`$. A multiplier $`x\in\mathbb F_p^\times`$ is eligible here if its order is odd and at least $`(\log_2p)^2`$. Define

```math
       R_p(x)=\frac{s_{2n}(x)}{s_n(x^2)^2}.
```

The denominator counts pairs of distinct class values, chosen independently for the even and odd positions. The numerator counts the different totals after those values are added with weights $`1,x`$. In particular, $`R_p(x)>1-\eta`$ implies that fewer than a fraction $`2\eta`$ of the pairs belong to nonsingleton fibers. Each fiber of size $`k\ge2`$ contributes $`k-1\ge k/2`$ to the loss.

There are two exact thresholds. For the binary set itself the threshold for losing half the pairs measures its least native growth rate. With a slowly growing number of ordinary sumset copies, the threshold for one mixed collision recovers the logarithmic Mahler infimum itself at every sufficiently large prime. [The Mahler threshold for ordinary sumsets](#recovering-the-mahler-infimum-itself-using-ordinary-sumsets)

**The cutoff for $`R_p(x)\le1/2`$ is exactly $`D h_*=1/2`$, with the endpoint included on the collision side.** More precisely, the following assertions hold.

- If $`D h_*<1/2`$, there are constants $`c,\kappa>0`$ such that in every sufficiently large dyad a positive proportion of the primes have at least $`c\log p`$ eligible multipliers with $`R_p(x)\ge1-p^{-\kappa}`$.
- If $`D h_*=1/2`$, write $`q=e^{h_*}`$. Apart from $`O_D(Xe^{-u\log X/\log\log X})`$ prime–multiplier pairs on $`X<p\le2X`$, for some $`u>0`$, one has $`R_p(x)\le 4(1-q^{-1})^2+o(1)<0.09`$. In particular the mean number of eligible multipliers retaining more than half of the pairs tends to zero. The estimate also holds simultaneously at every eligible multiplier on a density-one set of primes.
- If $`D h_*>1/2`$, the same exceptional-pair bound gives $`R_p(x)\le\exp(-u\log p/\log\log p)`$ away from those pairs, decreasing $`u`$ if necessary.

Lehmer's conjecture is equivalent to $`h_*>0`$ by the binary support growth bound and the native embedding-box upper bound. Thus proving the half-pair estimate for one fixed $`D`$ would give the conjecture. The threshold above identifies the value that governs this test. Its positivity remains open. The upper numerical bound uses $`q\le1.176281`$ from Lehmer's degree-ten Salem example. [Binary growth and Mahler measure](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [The degree-ten upper bound](bounded-degree-at-the-critical-binary-growth-rate.md)

## Recovering the growth rate from prime averages

Equivalently, let $`N_p(D)`$ count the eligible $`x`$ with $`R_p(x)>1/2`$. Write $`\mathbb E_X`$ for the mean over the primes in the dyad. Then the **value** of the smallest native binary growth rate is

```math
       h_*=\frac{1}{2\inf\{D>0:\liminf_{X\to\infty}
                  \mathbb E_X N_p(D)/\log X=0\}},
```

with value zero when the set in the denominator is empty. The conclusion concerns cardinalities of sets. Sampling fair digit strings weights each distinct class value by its number of binary representations.

Write $`h_{\mathrm M}`$ for the infimum of logarithmic Mahler measure over nontorsion units. If it is positive, the critical coefficient for forcing just one mixed collision on density-one primes, defined as an infimum, lies between $`1/(2h_{\mathrm M})`$ and $`1/(2h_*)`$. The lower end uses norm lifting below the Mahler threshold. The upper end follows from the fraction bound, which forces a collision at the endpoint. The native one-digit routing estimate at $`s_0=h_{\mathrm M}`$ gives $`0\le h_{\mathrm M}-h_*\ll h_{\mathrm M}^{-1/2}\exp(-\pi/(2h_{\mathrm M}))`$ in the small-measure regime, with an absolute constant there. Indeed in that estimate one takes binary digits, the scale is comparable to $`\sqrt{s_0}`$ and the exponent is $`-\pi/(2(e^{s_0}-1))=-\pi/(2s_0)+O(1)`$. This compares the widths of the two tests and leaves the positivity of both infima open. [Subcritical obstruction for one collision](one-binary-collision-tests-the-mahler-gap.md#obstructions-from-small-units) · [Binary routing bound at all larger measures](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#several-consecutive-digits)

## A mixed collision with seventeen pairs

Near-perfect survival can coexist with a mixed collision. For example, take $`p=16777199=4^{12}-17`$, $`x=2`$ and $`n=12`$. The even bits have all $`2^{12}`$ distinct values since their largest integer sum is $`(4^{12}-1)/3<p`$. The combined words run through all integers from zero to $`4^{12}-1`$. Exactly 17 pairs of distinct words collide, while $`R_p(2)=1-17/4^{12}`$. Here $`p\equiv7\bmod8`$ gives odd order, and direct modular powering for exponents through 576 verifies eligibility. The same phenomenon occurs with $`R_p(2)\to1`$ at the fixed coefficient $`D=1/(2\log2)`$. For each fixed positive relative interval length, the prime number theorem in the progression $`7\bmod8`$ gives $`\gg 4^n/n`$ primes in that interval immediately below $`4^n`$. Removing divisors of the product of $`2^j-1`$ for $`j\le4n^2`$ costs only $`O(n^4)`$ primes. Letting the relative length decrease along a sequence gives the assertion.

## Comparing a small support with the characteristic-zero count

We need a uniform statement about the number of exceptional *pairs*, since one prime can have many multipliers. For **every fixed** $`D\ge1/\log 2`$ put $`W=\log X/\log\log X`$. There is a sufficiently small $`u=u(D)>0`$ for which the following holds simultaneously for all $`X<p\le2X`$ and all $`z`$ of order at least $`(\log_2 p)^2`$, apart from $`O_D(Xe^{-uW})`$ pairs. If $`s_n(z)\le\sqrt p\, e^{uW}`$, then some root $`\alpha`$ of a monic irreducible nontorsion unit polynomial $`P`$ satisfies

```math
 P(z)=0\bmod p,\qquad
 s_n(z)\le s_n(\alpha)\le(1+e^{-uW})s_n(z).                          \tag{1}
```

This removes the large-width assumption in the square-root inverse for completeness of the cardinality comparison. The argument does not require a size bound on the whole list of full-width native small supports. [Earlier square-root inverse](root-at-the-square-root-support-threshold.md)

Take $`k=\lfloor n/2\rfloor`$, $`M=\sqrt X\,e^{-4uW}`$ and $`T=\sqrt{2X}\,e^{uW}`$. On one dyad there are $`O_D(1)`$ possible widths. If $`s_k(z)\le M`$, draw independent fair binary words of width $`k`$ and condition their difference $`F`$ to be nonzero. Since $`2^{-k}=o(1/M)`$ even at $`D=1/\log2`$, the return probability at $`z`$ is at least $`1/(2M)`$. The averaged resultant estimate implies that, except for $`O_D(M^2\log(2k))`$ prime–root pairs, $`z`$ is a root of an irreducible factor $`P`$ with $`\Pr(P\mid F)\ge1/(4M)`$. There are at most $`4kM`$ such factors because each word has degree below $`k`$. Discard the factor $`T`$ corresponding to the zero root. Each remaining factor is monic up to sign, has constant coefficient $`\pm1`$, degree at most $`k`$ and $`M(P)\le\sqrt k`$. Here and below $`M(P)`$ denotes multiplicative Mahler measure. [Averaged resultant estimate, (3)](counting-small-binary-supports-at-a-fixed-positive-exponent.md#a-short-list-of-factors-on-the-full-window)

If $`s_k(z)>M`$ and $`s_n(z)\le T`$, write $`A=S_k(z)`$. The set is centrally symmetric and $`|A+z^k A|=s_{2k}(z)\le T`$. Ruzsa's triangle inequality gives $`|A+A|/|A|\le(T/M)^2`$. Thus $`R=\max(1,\lceil7\log_2(|A+A|/|A|)\rceil)\le(70u/\log2+o(1))W`$. Apply the growing-doubling inverse at width $`k`$ with $`\epsilon=2/5`$, choosing $`u`$ small enough that $`R\log\log p\le\epsilon\log p/1000`$. It gives a marked primitive irreducible polynomial $`P`$ of degree $`O_D(W)`$ and bounded Mahler measure depending only on $`D`$. The number of polynomials of degree at most $`d`$ at any fixed measure ceiling is $`\exp(O_D(d))`$, so this second list contains $`\exp(O_D(W))=X^{o(1)}`$ labels. All cyclotomic labels from either list are excluded at the stated order cutoff for sufficiently large primes by the totient bound. [Growing-doubling inverse and polynomial count](an-all-prime-inverse-for-binary-power-supports-with-growing-doubling.md#recovering-the-recurrence)

For each listed $`P`$ sample two independent uniform elements of the **distinct native values at width $`n`$** and choose one binary representative per value. The difference $`G`$ of unequal native values has nonzero resultant with $`P`$, of log absolute value at most $`(\deg P)\log n+n\log M(P)`$. Across the dyad it can vanish at only $`O_D(\log(2n))`$ marked prime–root pairs. To count multiple roots of $`P`$ shared with $`G`$ at a single prime, a degree-$`r`$ common factor modulo $`p`$ gives rank defect at least $`r`$ in the Sylvester matrix and hence divisibility of its determinant by $`p^r`$. The leading coefficient of $`P`$ is below $`p`$, and a nonconstant signed $`G`$ has unit leading coefficient.

The extra collision probability summed over the marked pairs is therefore $`O_D(\log(2n))`$ per label. If (1) fails at a root with $`s_n(z)\le T`$, Cauchy–Schwarz bounds that probability below by
```math
       1/s_n(z)-1/s_n(\alpha)\ \gg\ e^{-uW}/T .
```
The first list costs $`O_D(kMT e^{uW}\log(2n))=O_D(Xe^{-uW})`$ pairs and the second costs $`X^{1/2+o(1)}`$. The initial resultant exceptions satisfy the same claimed bound. At any surviving small root, (1) gives $`s_n(\alpha)<2^n`$, hence a nonzero signed polynomial relation at $`\alpha`$. Its trimmed extremal coefficients are units, so its irreducible factor $`P`$ is a unit polynomial even if the second list initially allowed nonmonic factors. This proves (1). [Native representative norm count](counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support)

## At and above the critical width

If $`Dh_*\ge1/2`$ then $`D>1/\log 2`$ by the degree-ten upper bound. At the endpoint $`q>1`$. The shared-digit inequality for native words gives
```math
 s_n(\alpha)\ge F_n(q),\qquad
 F_n(q)=\frac{q^{n+1}-(2-q)^{n+1}}{2(q-1)}
       =\left(\frac{q}{2(q-1)}+o(1)\right)q^n .
```
Indeed $`F_n`$ is increasing for $`1\le q\le2`$ by expansion about one, and the native rate at $`\alpha`$ is at least $`\log q`$. At equality $`q^n\ge\sqrt p`$. Apply (1) at $`z=x^2`$ when its support is below the indicated threshold. Otherwise the support already exceeds $`\sqrt p\,e^{uW}`$. Since squaring is a bijection of the odd-order subgroup, the prime–root pair count also bounds the prime–multiplier pair count. Now $`s_{2n}(x)\le p`$ proves the endpoint assertion. Strictly above the critical width the lower bound $`s_n(\alpha)\ge e^{nh_*}`$ rules out every surviving $`z`$ with $`s_n(z)\le\sqrt p\,e^{uW}`$. [Shared-digit lower bound](one-shared-digit-in-binary-subset-sums.md)

There is a stronger structural conclusion at equality. For every fixed $`K`$, away from the same pair exceptions, every $`z`$ with $`s_n(z)\le K\sqrt p`$ belongs to a finite list of native minimizers with $`h(\alpha)=h_*`$. Indeed the bound $`s_n(\alpha)\ge(3/2)^d e^{(n-d)h_*}`$ for degree $`d\le n`$ gives $`d\le\log(2K)/(\log(3/2)-h_*)`$ there. Any native value below the cutoff has a signed relation, hence all its conjugates have modulus below two. This bounds the coefficients at the bounded degree. Each candidate of strictly larger rate is excluded eventually. If the infimum is unattained, then for each fixed $`\eta>0`$ every $`R_p(x)\ge\eta`$ costs only the stated error in the whole dyad, including at the endpoint. [Degree bound for critical native supports](bounded-degree-at-the-critical-binary-growth-rate.md)

## Below the critical width

Choose a nontorsion unit with $`h(\alpha)<1/(2D)`$. Replacing it by a fixed iterated square root preserves that strict inequality, since the support at a square root at length $`2m`$ is at most the square of the support at its square at length $`m`$. Choose the new base beyond the last degree-one step of a compatible square-root tower. Its minimal polynomial $`P`$ then has $`P(T^2)`$ irreducible. This uses the positive height minimum in the fixed starting field applied to the relative norms of the radicals. [Normalization in the square-root tower](when-binary-power-sums-separate-by-residue-class.md#why-a-small-unit-produces-a-linear-number-of-classes-on-many-primes)

Only finitely many odd primes $`\ell`$ have $`\alpha`$ an $`\ell`$th power in $`\mathbb Q(\alpha)`$, by the same positive height minimum. Let $`L`$ be their product times two. For every $`b`$ coprime to $`L`$, $`P(T^{2b})`$ is irreducible by the binomial irreducibility criterion, since $`4\nmid 2b`$. Let $`\beta^{2b}=\alpha`$ and put $`V=s_{2n}(\beta)=s_n(\beta^2)^2`$. The equality follows by quadratic independence over $`\mathbb Q(\beta^2)`$. In the base field fix $`h(\alpha)<h'<1/(2D)`$. Submultiplicativity gives $`s_j(\alpha)\le K e^{jh'}`$ at all lengths. Splitting the $`2n`$ sites into $`2b`$ residue classes therefore gives $`V\le K^{2b}e^{2nh'}\le X^{1-\eta}`$ for all $`b\le a\log X`$, with $`a,\eta>0`$ depending on the source and $`D`$. [Binomial irreducibility criterion](https://arxiv.org/pdf/0904.3057#page=27)

For each $`b`$ and width take uniform representatives of these $`V`$ distinct native sums. A nonzero difference has log norm at most $`2b(\deg P)\log(2n)+2n\log M(P)`$. As above the total extra collision probability over prime–root pairs is $`O_{\alpha,D}(\log(2n))`$ per stride and width. At any reduction $`x`$ with $`s_{2n}(x)<(1-p^{-\kappa})V`$ the excess is $`\gg X^{-\kappa}/V`$. The number of affected primes after summing all strides and widths is $`O_{\alpha,D}(X^{1-\eta+\kappa}(\log X)^2)=o(X/\log X)`$ for $`0<\kappa<\eta`$. Every remaining root satisfies $`R_p(x)\ge1-p^{-\kappa}`$ because $`s_n(x^2)\le s_n(\beta^2)`$.

Take a positive proportion of dyadic primes where $`\alpha`$ reduces to an eligible odd-order $`z`$. On a positive subproportion there are $`\gg_{\alpha,D}\log p`$ integers $`b\le a\log X`$ coprime to $`L(p-1)`$. In the coprime-exponent sieve one includes the finitely many primes dividing $`L`$ in the initial fixed product. Take the unique odd-order $`x`$ with $`x^{2b}=z`$. These multipliers have the order of $`z`$ and are distinct, since a repetition would force that order to divide a nonzero $`2(b-b')`$ of size $`O(\log p)`$. After the norm exclusions they prove the subcritical assertion. The comparison uses the binary rate itself throughout the construction, even if the number of distinct signed differences grows faster. [Odd-order primes and the coprime-exponent sieve](one-binary-collision-tests-the-mahler-gap.md#counting-the-exceptional-multipliers)

## Recovering the Mahler infimum itself using ordinary sumsets

Put $`L(p)=\lceil20\sqrt{\log\log p}\rceil`$ for sufficiently large primes, and let $`A=L(p)S_n(x^2)`$ be the sum of $`L(p)`$ copies of the original binary subset-sum set. This uses digits from zero through $`L(p)`$ at each position. Put $`R_{p,L}(x)=|A+xA|/|A|^2`$. For this test the critical coefficient is **exactly $`1/(2h_{\mathrm M})`$**, where $`h_{\mathrm M}`$ is the infimum of log Mahler measure over all nontorsion units. It is infinite if $`h_{\mathrm M}=0`$.

- If $`2Dh_{\mathrm M}\ge1`$, at **every** eligible multiplier of **every** sufficiently large prime, **each** residue $`y`$ admits at least four distinct ordered pairs $`(a,b)\in A^2`$ with $`a+xb=y`$. In particular $`R_{p,L}(x)\le1/4`$. This includes the critical width itself.
- If $`2Dh_{\mathrm M}<1`$, in every sufficiently large dyad a positive proportion of primes have $`\gg\log p/\log(2L(p))`$ distinct eligible multipliers at which the map $`(a,b)\mapsto a+xb`$ is injective. The constant and the prime proportion may depend on the small unit chosen for $`D`$.

Thus testing for even one mixed collision, testing whether half the class pairs survive, and demanding four representations of every residue all have the same sharp critical coefficient with this digit allowance. For example, let $`N_{p,L}(D)`$ count eligible marks at which there is no mixed collision. Then
```math
 h_{\mathrm M}=
 \frac{1}{2\inf\{D>0:\liminf_{X\to\infty}
   \mathbb E_X N_{p,L}(D)\,\log(2L(X))/\log X=0\}} .                 \tag{2}
```
The same formula holds with $`N_{p,L}(D)`$ counting the marks where the four-representation conclusion fails.

For the all-prime implication, set $`N=2n`$. When $`Nh_{\mathrm M}\ge\log p`$, the coefficient lattice of returns at $`x`$ has a prefix of length $`t\le N`$ whose dual is weakly stable after scaling by $`e^w`$, for any $`w>2\log p/N`$. Otherwise the last pair of equal positive codimensions gives a marked irreducible noncyclotomic factor of log measure strictly below $`(\log p)/N\le h_{\mathrm M}`$. Its nonzero extremal integer coefficients are units since its measure is below two. The order cutoff excludes cyclotomic factors. The cube covering bound at that prefix shows that all residues have representatives of width $`N`$ in the signed box of radius
```math
      r=\left\lceil e^w\sqrt{(4e/\pi)\log(2N)}\right\rceil.
```
Choose $`w=2\log p/N+0.01`$. Since $`e^{h_{\mathrm M}}\le1.176281`$, this gives $`r\le3\sqrt{\log\log p}`$ for all sufficiently large primes at fixed $`D`$. Translating the signed box gives full coverage with digits from zero through $`2r`$. [Prefix filtration and determinant inequality](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair) · [Cube covering from the weakly stable dual](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold) · [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Here the remaining argument uses only addition in $`\mathbb F_p`$. Write $`B=2rS_n(x^2)`$. The coverage statement is $`B+xB=\mathbb F_p`$, hence $`|B|\ge\lceil\sqrt p\rceil`$. Cauchy–Davenport gives $`|B+B|\ge\min(p,2|B|-1)`$. For large $`p`$ the number of ordered pairs in $`(B+B)^2`$ is therefore greater than $`3p`$. Some residue $`y_0`$ has at least four distinct representations from these pairs. For any target $`y`$ write $`y-y_0=u+xv`$ with $`u,v\in B`$. Adding the same pair $`(u,v)`$ preserves distinctness and represents $`y`$ with both coordinates in $`3B\subseteq A`$, since $`6r\le L(p)`$. This proves the all-prime assertion. The argument only requires that $`x`$ itself meet the order cutoff. Odd order is used below to count the subcritical examples.

For the converse choose a nontorsion unit of log measure $`H<1/(2D)`$ and normalize it without increasing $`H`$ so that its polynomial $`P`$ has every $`P(T^j)`$ irreducible. Put $`L_X=\lceil\log\log(2X)\rceil`$, $`B=\lfloor a\log X/\log(2L_X)\rfloor`$ and $`N=2\lceil D\log(2X)\rceil`$. At $`\beta^{2b}=\alpha`$, signed full words with digit sizes at most $`L_X`$ have at most
```math
 \exp\!\left(NH+O_\alpha\!\left(b\log(2+L_X(1+N/b))\right)\right)
```
distinct native values. Indeed each of the $`2b`$ class words at the fixed base has its embeddings bounded by the class width times $`L_X`$ times the respective exponential expansion. The fixed lattice cell count gives the displayed bound after multiplying over classes. For $`1\le b\le B`$ the error is maximized at $`B`$ and is $`O_\alpha(a\log X)`$ for all sufficiently large $`X`$ at fixed $`a`$. Choose $`a>0`$ small enough to bound the total by $`X^{1-\eta}`$ with a fixed $`\eta>0`$. Each nonzero value has norm with log absolute value at most $`2b(\deg P)\log(NL_X)+(N-1)H`$. Over all strides, excluding all its prime divisors in the dyad costs $`o(X/\log X)`$ primes. At any remaining reduction, a return lifts and both parity classes vanish separately by quadratic independence. The preceding odd-order and coprime-exponent count applies with $`B`$ in place of $`a\log X`$. It gives $`\gg B`$ distinct eligible marks on a positive proportion of the primes. [Full-degree normalization and prime sieve](one-binary-collision-tests-the-mahler-gap.md#counting-the-exceptional-multipliers)
