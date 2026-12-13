# How many sites a difference of two products of binary words needs

Fix an integer $`m\ge2`$. Each factor is an ordinary binary subset sum of $`1,x,\ldots,x^{r-1}`$ in $`\mathbb F_p`$. Take two products of $`m`$ such factors and subtract them. On a density-one set of primes, the first width at which this expression attains $`1/2`$ and the first width at which it attains **every** residue both equal

```math
                 (1+o(1))\frac{\ln p}{m\ln M(\alpha)} .                 \tag{1}
```

Here $`x`$ is any scalar reduction of a nontorsion algebraic unit $`\alpha`$ of degree $`d`$. The estimate holds along every sequence with $`H=\ln M(\alpha)\to0`$ and $`d\ln(2+(\ln p)/H)=o(\ln p)`$. It also holds **unconditionally for each fixed Salem number** $`1<\alpha\le2`$ as $`p`$ tends to infinity through its scalar reductions in this density-one set. In particular this applies to Lehmer's degree-ten number. The fixed-source assertion concerns the widths of actual binary representations.

There is a distributional version. In the varying-source regime choose $`2m`$ independent words with genuinely fair bits. For fixed $`\epsilon>0`$ and $`L>1/m+\epsilon`$, at any width with $`1/m+\epsilon\le rH/\ln p\le L`$ every residue has probability at least $`(1-p^{-c})/p`$ for some $`c=c(m,\epsilon,L)>0`$. Condition each word on being nonzero in characteristic zero. The output then has probability $`(1+O(p^{-c}))/p`$ at every residue. For $`m=2`$, and also for every fixed $`m`$ if $`\alpha`$ has a positive real conjugate, the same two-sided bound holds with all bits fair and no conditioning.

The corresponding conclusions at odd palindrome width $`N=2r+1`$ hold with (1) multiplied by two. At even width $`N=2r`$ the same first-order threshold holds. In this version write each palindrome as $`s_N`$ times a trace-field integer after reduction, where $`s_{2r+1}=x^r`$ and $`s_{2r}=x^{r-1}(1+x)`$. Use $`s_N^m/2`$ as the prescribed target. Widths in (1) refer to the number of ordinary positions or the number of positive palindrome radii. For a nonsplit reciprocal reduction the same normalized palindrome statement holds in the scalar trace field.

## A direct bound for the original prime problem

Here $`p`$ is any odd prime and there is no algebraic source. Put $`\ell=\lceil(\log_2p)/2\rceil+s`$ with integer $`s\ge3`$. Except for at most $`(\ell-1)2^s\sqrt p`$ nonzero multipliers, **simultaneously for every ordinary width $`n\ge 2\ell`$**, four independent uniform binary words satisfy

```math
        p\Pr(AD-BC=t)\ge1-5\cdot4^{1-s}\qquad(t\in\mathbb F_p).          \tag{a}
```

Furthermore, with probability at least $`1-10\cdot4^{1-s}`$ over the first two fair words $`A,B`$, the two values are nonzero and every target has conditional probability between $`1/(2p)`$ and $`3/(2p)`$ under the remaining two words. In particular $`aA_n(x)-bA_n(x)=\mathbb F_p`$ for some fixed $`a,b\in A_n(x)`$, where $`A_n(x)`$ is the original positive binary subset-sum set. For $`s=4`$, at most $`16(\ell-1)\sqrt p`$ multipliers are excepted, every target receives at least $`59/(64p)`$, and the width is at most $`\lceil\log_2 p\rceil+9`$.

To see this, let $`\kappa(x)`$ be the collision probability of one width-$`\ell`$ fair word. Identical bit strings contribute $`2^{-\ell}`$. Each unequal pair gives a nonzero polynomial of degree at most $`\ell-1`$ over $`\mathbb F_p`$, hence has at most that many scalar roots. Therefore

```math
        \sum_{x\ne0}\bigl(\kappa(x)-2^{-\ell}\bigr)\le\ell-1.
```

Outside the stated exceptional set the excess is at most $`2^{-s}/\sqrt p`$. Split the ordinary width into two independent consecutive blocks of length $`\ell`$, assigning any extra positions to the second block. The second block starts with a nonzero scaling of the first block's law, and independent extra digits only decrease its collision probability. Thus $`q=p\kappa_0\kappa_1\le4^{1-s}`$. The elementary slope averaging inequality gives (a) and the probability statement for a fixed first row. [Slope averaging and fair-word bound](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#counting-four-fair-words-at-every-target)

At the same prime the palindrome version holds simultaneously for both parities and all $`N\ge4\ell-1`$, outside at most $`16\ell 2^s\sqrt p`$ multipliers. At each of widths $`4\ell-1`$ and $`4\ell`$ there are exactly $`2\ell`$ free bits. Divide them into two groups of $`\ell`$. For each differing pair in a group, the formal difference remains a nonzero polynomial of degree at most $`4\ell-1`$, since each free bit has its own site or reflected pair of sites. Apply the preceding root count to the four groups and take their union of exceptions. Increasing the width by an even amount shifts the centered window by a power of $`x`$ and introduces independent outer bits. This preserves both collision bounds. Formula (a) follows for the actual fair palindrome law and the same probability bound holds for the first row. In particular $`x^{N-1}/2`$ is attained.

These exceptional-set estimates hold separately at each prime and do not use an order condition. The conjecture requires a statement for **every** high-order multiplier on a density-one set of primes. The estimates leave room for exceptional high-order multipliers at every prime.

The short window has genuine high-order exceptions. At Lehmer's degree-ten Salem number $`\tau`$, the first ordinary width for $`1/2`$ as a determinant equals $`\ln p/(2\ln\tau)+O_\tau(\ln\ln p)`$ at every sufficiently large scalar reduction. High-order scalar reductions occur at a positive proportion of primes. Hence the coefficient of $`\log_2 p`$ in any uniform ordinary determinant theorem must be at least $`\ln2/(2\ln\tau)=2.13463099\ldots`$. For the reflected target $`x^{N-1}/2`$ the corresponding necessary coefficient is $`4.26926198\ldots`$. [Fixed-source width](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#a-fixed-salem-source) · [High-order reductions](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks)

## A logarithmic window leaving only a subpower number of possible exceptions

For any fixed $`0<h\le1/8`$ there is $`K_h=O(h^{-1}\ln(2/h))`$ such that the following holds at **every sufficiently large prime**, simultaneously for all widths $`N\ge K_h\ln p`$. Outside at most $`\exp(O(\ln p/\ln\ln p))`$ nonzero multipliers, the product of **two** ordinary fair words of width $`N`$ satisfies

```math
           p\Pr(AB=t)=1+O(p^{-1/4})\qquad(t\ne0).                       \tag{b}
```

The same conclusion holds for two independent uniform binary palindromes of width $`N`$. Both single product sets contain the whole field. For either alphabet, four independent fair words also satisfy $`p\Pr(AD-BC=t)=1+O(p^{-1/2})`$ at every residue, and two fixed coefficients suffice for full determinant coverage. One list of possible exceptions works for both alphabets and all the widths. Every high-order multiplier on that list is a scalar root of an irreducible monic integer polynomial of degree at most $`2\ln p`$ and logarithmic Mahler measure in $`(0,h]`$, or its inverse is such a root. Here high order means greater than $`\sqrt p`$.

Indeed put $`Q=\ln p`$ and $`t_0=\lceil(4+3/h)Q\rceil`$. Exclude $`x=\pm1`$ and use the evaluation lattice for the distinct marks $`x,x^{-1}`$, at filtration cutoff one. The joint lattice estimate gives the following dichotomy. Either some full low prefix has width $`t\le t_0`$, or an irreducible integer polynomial of degree at most $`2Q`$ vanishes at one of the marks and has log measure below $`2Q/(t_0-4Q)\le h`$. Its extreme coefficients make it a unit polynomial after normalization. A cyclotomic factor at a high-order mark would have degree exceeding $`2Q`$, by the totient bound on the order. The number of monic irreducible polynomials of degree through $`2Q`$ and measure at most two is $`\exp(O(Q/\ln Q))`$ by the bounded-measure count. Counting all their scalar roots and inverses, including the cyclotomic ones, preserves this estimate. This counts potential exceptions even at primes where several different polynomials acquire the same root. [Joint filtration dichotomy](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles) · [Bounded-measure count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

In the full-prefix case put $`a=1/(\pi\mathrm e^3)`$. Choose an integer $`j=O(\ln(2/h))`$ with $`(5+3/h)[-\ln(1-e^{-aj})]\le1/8`$. The joint law of a fair word at $`x,x^{-1}`$ at width $`jt`$ has peak at most $`p^{-2}(1-e^{-aj})^{-t}\le p^{-15/8}`$. Projection by any nonzero linear functional has fibers of size $`p`$, so its peak is at most $`p^{-7/8}`$. Put $`b=jt_0`$ and use any $`N\ge4b`$, increasing the constant in $`K_h`$ to allow for rounding. Use one block of $`jt`$ low positions starting at each of $`0,b`$. For ordinary words each block is a projection of the joint law, up to scaling. For palindromes include also the reflection of each block about $`(N-1)/2`$. Each block again reads as a nonzero linear projection of the joint law, and the two groups of free bits are disjoint. Allocate all additional independent bits to either group. Both mask laws have peak at most $`p^{-7/8}`$. [Joint fair-word estimate](../../solved-conjectures/research/lehmer-mahler-measure/one-binary-collision-tests-the-mahler-gap.md#obstructions-as-the-polynomial-varies) · [Gaussian lattice estimate, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

Let $`\mu`$ be the resulting full law, the convolution of the two mask laws. By additive Parseval and Cauchy–Schwarz, $`\sum_u|\widehat\mu(u)|\le p^{1/8}`$. At $`t\ne0`$ the independent product law $`\rho(t)=\sum_{z\ne0}\mu(z)\mu(t/z)`$ is estimated by additive Fourier expansion and the complete Kloosterman bound. The two zero frequencies give $`(p-1)/p^2`$. All the others together give relative error at most $`2p^{-1/2}(\sum|\widehat\mu|)^2\le2p^{-1/4}`$. This proves (b). At zero, $`\rho(0)\le2p^{-7/8}`$, and zero itself has a binary representation. Thus $`p\sum_t|\rho(t)-1/p|^2=O(p^{-1/2})`$. Convolving the centered product law with its reflection proves the determinant estimate uniformly at every target. Fixed first rows follow from the preceding fair-word slope inequality with $`q\le p^{-3/4}`$. [Product formula and Kloosterman bound](when-one-product-of-two-palindromic-binary-sums-reaches-a-prescribed-residue.md#the-product-probabilities)

## Word probabilities and the number of native factorizations

Put $`X<p\le2X`$ and $`Q=\ln X`$. For ordinary words take $`F=\mathbb Q(\alpha)`$ and use radii $`U_\sigma=(2r+2)\max(1,|\sigma\alpha|)^r`$ at the embeddings of $`F`$. For reciprocal palindromes take $`F=\mathbb Q(\alpha+\alpha^{-1})`$, and let $`w_\sigma=\max(|\tau\alpha|,|\tau\alpha|^{-1})`$ at either extension of $`\sigma`$. Then $`\sum_\sigma\ln w_\sigma=H`$. The ordinary and the two normalized palindrome alphabets lie in their respective integer rings. At odd width the normalized letters are the center bit and the trace powers $`\alpha^i+\alpha^{-i}`$. At even width the letters with $`0\le i<r`$ are

```math
       \frac{\alpha^{i+1}+\alpha^{-i}}{1+\alpha}
       =\alpha^{-i}(\alpha^{2i}-\alpha^{2i-1}+\cdots-\alpha+1).
```

They are integral Laurent polynomials fixed by inversion, hence integral polynomials in $`\alpha+\alpha^{-1}`$. Both palindrome alphabets fit in the radii $`U_\sigma=(2r+2)^2w_\sigma^r`$. Write $`k=[F:\mathbb Q]`$. In each case $`\sum_\sigma\ln U_\sigma\le rH+O(d\ln(2r))`$, counting both complex embeddings.

For fair bits the largest native point probability of an ordinary word is at most $`\exp(-rI(H))`$ with $`I(H)=H+O(H^2)`$. Folding costs at most $`(2r+1)^{d/2}`$ in this bound. Indeed write $`U=\sum_{i=0}^{r-1}b_i\alpha^i`$ at even width. A difference $`v`$ of ordinary endpoints in a fiber satisfies $`\iota v=-\alpha v`$ under $`\iota\alpha=\alpha^{-1}`$. At contracting and neutral embeddings directly bound $`|v|\le r`$. At an expanding embedding use $`|v|=|\iota v|/|\alpha|\le r`$. At odd width use exponents from one to $`r`$, with $`\iota v=-v`$, and convolve with the independent center bit. In either case the differences lie in a real subspace of dimension $`d/2`$, because their solutions in the field form a line over $`F`$. The normalized Euclidean distance between distinct integral points is at least one by the field norm and AM–GM. Packing balls of radius one half proves the fiber estimate. Thus the largest native atom is $`\le\exp(-rH+o(Q))`$ uniformly in the stated width band. [Finite binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For a fixed Salem source the following explicit choice gives the same peak bound, with error $`O_\alpha(\ln(2r))`$, for all three alphabets. In the real embedding $`1<\alpha\le2`$, realize each integer $`0\le j<\lfloor\alpha^r\rfloor`$ to within one from below by successively subtracting the largest fitting power until the remainder is below one. The exponents are distinct since $`\alpha\le2`$. The intervals $`(j-1,j]`$ are disjoint, so uniform choice of $`j`$ gives distinct ordinary words of peak $`1/\lfloor\alpha^r\rfloor`$. Use the same words for folding, including a shift by one site when needed and a zero center bit if desired. The preceding fiber bound applies. All words used here have binary digits.

Consider the product of $`m`$ independently chosen normalized words, conditioning each factor to be nonzero in characteristic zero. Let $`\nu`$ be its native law. Each nonzero product $`z`$ has $`\exp(o(Q))`$ possible ordered factorizations into endpoint values. Here and below $`m,L`$ are fixed. Indeed $`\ln|N_{F/\mathbb Q}z|\le m\sum_\sigma\ln U_\sigma=O_{m,L}(Q)`$. For $`Z=\sqrt{Q/(k\ln(2Q))}\to\infty`$ there are at most $`kZ`$ prime ideals of norm at most $`Z`$. Their exponents in a divisor of $`(z)`$ cost $`O(kZ\ln(2Q))=o(Q)`$ in log count. The sum of all larger prime exponents is $`O(Q/\ln Z)=o(Q)`$, so their divisor count is also $`\exp(o(Q))`$. Choose the factor ideals among these divisors.

For each ideal, a possible generator $`a`$ satisfies $`|\sigma a|\le U_\sigma`$. All the nonnegative logarithmic deficits $`\ln(U_\sigma/|\sigma a|)`$ are $`O(Q)`$ because their sum is at most $`\sum_\sigma\ln U_\sigma`$. There are $`\exp(O(k\ln(2Q)))`$ vectors of integer parts. Within one such vector all ratios to a fixed generator are integral units with every conjugate at most $`\mathrm e`$ in modulus. There are at most $`C^k`$ such units, by covering the embedding box with cells of diameter less than one at each place and taking norms of differences. This proves the factorization estimate, including its uniformity in the field. Conditioning changes word probabilities by a factor $`1+O(\exp(-rH+o(Q)))`$. Consequently

```math
     \|\nu\|_2^2\le\|\nu\|_\infty\le e^{-mrH+o(Q)},\qquad
     V=\prod_\sigma U_\sigma^m\le e^{mrH+o(Q)} .                        \tag{2}
```

Here $`V`$ is the product of coordinate radii of a box for the product law in the real embedding space. [Divisors and generators in a varying field](how-few-consecutive-powers-are-ratios-of-short-integral-words.md#removing-cancellation-and-counting-factorizations)

## Projecting the products to finite fields

The rectangular number-field large sieve gives

```math
 \sum_{X\lt p\le2X}\sum_{N\mathfrak p=p}\sum_{t\ne0}
     |\widehat\nu_{\mathfrak p}(t)|^2
    \le C^k(V+|\mathop{\mathrm{disc}}F|X^2)\|\nu\|_2^2 .
```

The discriminant of the ordinary minimal polynomial is at most $`d^d e^{2(d-1)H}=e^{o(Q)}`$ by the Vandermonde bound. In the reciprocal case, writing $`P(T)=T^{d/2}R(T+T^{-1})`$ gives $`|\mathop{\mathrm{disc}}P|=|R(2)R(-2)|\,|\mathop{\mathrm{disc}}R|^2`$. This bounds the field discriminant and ensures all the dyadic scalar readings arise from degree-one maximal-order primes. The marks $`x=\pm1`$ are impossible eventually by the norms of $`\alpha\mp1`$. By (2) the sieve sum is at most $`\exp(\max(0,2Q-mrH)+o(Q))`$. Once $`rH\ge(1/m+\epsilon)\ln p`$ this saves a fixed power over $`X`$. [Rectangular sieve, discriminants and scalar readings](../../solved-conjectures/research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible)

This saving holds simultaneously over the inputs asserted above. For fixed $`m,\epsilon,L`$ first impose $`H\le\delta`$ and $`d\ln(2+Q/H)\le\delta Q`$ with $`\delta>0`$ sufficiently small. The errors divided by $`Q`$ in (2) are bounded by quantities tending to zero with $`\delta`$, including $`O_{m,L}(\sqrt\delta+1/\ln(1/\delta))`$ for the ideal divisors. Dobrowolski's bound in degrees $`d\le Q`$ makes the number of possible widths polynomial in $`Q`$. The number of source polynomials of degree at most $`O(Q/\ln Q)`$ and measure at most two is $`\exp(o(Q))`$. Thus Markov's inequality excludes $`O(X^{1-c'})`$ primes and bounds the Fourier sum for each remaining projected law by $`p^{-c}`$ for some $`c,c'>0`$. The same argument includes any prescribed finite list of fixed Salem sources using the greedy distribution. Exhaust all fixed Salem sources, integer upper bounds $`L`$, positive rational slacks and fixed product lengths by a diagonal choice on dyads. At dyad $`X`$ retain a growing initial list sufficiently slowly that the union of its exceptional sets costs at most $`X/(\ln X)^2`$. This gives one set of prime density one, with an eventual bound for every fixed set of parameters and every varying-source sequence as in (1). [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

For two independent conditioned products the finite-field difference law is $`\nu_{\mathfrak p}*\check\nu_{\mathfrak p}`$. Fourier inversion therefore gives $`\max_t|p\Pr(D=t)-1|\le\sum_{a\ne0}|\widehat\nu_{\mathfrak p}(a)|^2\le p^{-c}`$. In particular the conditioned product alone differs from uniform in total variation by at most $`p^{-c/2}/2`$. The unconditional law contains the good conditioned difference with weight at least $`1-O_m(e^{-rH+o(Q)})`$. This gives the claimed pointwise lower bound for fair words with a possible decrease in $`c`$.

For $`m=2`$ the **unconditioned** product law also satisfies the squared-norm bound (2), since its zero atom is at most $`2e^{-rH+o(Q)}`$ and enters the squared norm squared. Apply the same sieve to that law for the two-sided estimate. If there is a positive real conjugate, each normalized letter is positive there and zero occurs only for the all-zero word. The atom of the unconditioned product at zero is at most $`m2^{-r}`$. Since $`H\to0`$, its square fits in (2) for every fixed $`m`$. For the fixed Salem result the specified greedy words give the claimed coverage by the conditioned argument, without any assertion about the rate of the fair-bit law for that fixed source.

## Lower bound for the first width

In the native field the normalized difference $`D`$ is integral and $`2D-1\ne0`$. A modular representation of $`1/2`$ forces $`p\mid N_{F/\mathbb Q}(2D-1)`$. The archimedean word bounds give

```math
                 \ln p\le mrH+O_m(d\ln(2r)).
```

This excludes every earlier width below $`(1/m-\epsilon)(\ln p)/H`$, at every reducing prime, and proves (1) together with the upper bound. More generally the box for $`D`$ contains at most $`\exp(mrH+O_m(d\ln(2r)))`$ algebraic integers by the same cell argument. Below threshold even the fraction of reachable targets tends to zero. Above threshold the four-word determinant is the case $`m=2`$. [Every-prime covering theorem for a single determinant](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md)

In this family increasing the fixed number of factors divides the needed width by that number. The total length of one product stays asymptotic to $`\ln p/H`$. A width bound by an absolute multiple of $`\ln p`$ for a fixed number of factors at every high-order mark on a density-one set remains open.
