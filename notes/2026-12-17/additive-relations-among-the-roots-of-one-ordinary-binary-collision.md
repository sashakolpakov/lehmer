# Additive relations among the roots of one ordinary binary collision

At an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$. Draw two independent fair binary words of length $`n`$ as polynomials $`U,V`$ and set $`F=U-V`$. At every sufficiently large prime outside a set of at most $`O_\epsilon(X^\epsilon)`$ primes in each dyad $`X<p\le2X`$, the following holds. Except with probability at most $`\exp(-c_\epsilon n)`$, either $`F=0`$ or **every nonzero sum of two nonzero roots of $`F\bmod p`$ determines its unordered pair**, counting pairs with repetition. All roots in the algebraic closure of the prime field are tested simultaneously. In particular three distinct nonzero roots in arithmetic progression are exponentially unlikely. For a progression whose middle term is nonzero this follows by comparing its two end terms with two copies of its middle term. The pair sum zero allows arbitrary opposite pairs.

This controls actual scalar subset growth. Suppose a fraction $`\eta`$ of the fair pairs colliding at a multiplier $`x`$ have a nonzero difference with even one violation of this pair-sum property. Then $`Y_n(x)\ge\eta\exp(c_\epsilon n)`$ at the indicated primes, where $`Y_n(x)`$ counts the distinct ordinary subset sums. Indeed $`\Pr(F(x)=0)\ge1/Y_n(x)`$. A fraction $`\exp(-o(n))`$ suffices. The conclusion applies with a single violating pair of pairs even if all the roots involved are simple. [A different all-prime estimate for linearly many simple roots related by powers](power-related-roots-of-one-ordinary-binary-collision.md)

## Simultaneous relations with rational right-hand sides

Fix $`0<\epsilon<1`$. There are absolute $`c,c_*>0`$. Uniformly outside $`O_\epsilon(X^\epsilon)`$ primes in the dyad, take any integer

~~~math
                  1\le D\le c_*\left(\frac{n}{(\log(2n))^2}\right)^{1/3}.
~~~

All logs in estimates are natural. Consider the following experiment with the **same** nonzero word $`F`$. In its nonzero residue roots, choose any nonempty signed sum $`A`$ of Laurent monomials. Each monomial is a product of roots and inverse roots with repetitions allowed. Count every factor in every monomial separately, with at least one per term and at most $`D`$ factors in total. Let $`A^\vee`$ replace every occurrence of a root by its inverse, preserving the signs. Test every reduced rational $`a/b`$ with $`b\ge1`$ and $`\max(1,|a|)b\le X^{\epsilon/4}`$. For large $`X`$ the denominator is prime to $`p`$. The probability that $`F\ne0`$ and **any** test has

~~~math
        A=a/b\bmod p,\qquad
        \text{but } b>1\ \text{or }\ |a|>2^D\ \text{or }\ A^\vee\ne a/b\bmod p
                                                                         \tag{1}
~~~

is at most $`\exp(-cn/D)+X^{-\epsilon/4}`$. The exceptional set is the same for every allowed $`D`$. The conjunction in (1) means that the displayed equality holds and at least one of the three failures occurs. A signed term needs no extra factor for its sign.

For $`D=4`$, take $`A=y+z-u-v`$ and $`a=0,b=1`$. If $`y+z=u+v=s\ne0`$, the reciprocal equality gives $`s/(yz)=s/(uv)`$. Equality of sums and products gives equality of the unordered pairs over the field. For $`D=2`$, two distinct roots differing by a tested nonzero rational can only give native pairs of orders at most six, outside the same probability bound. Indeed such a difference lifts to an integer $`a`$, and the reciprocal equality in characteristic zero forces the product of the pair to equal $`-1`$. One root then satisfies $`T^2-aT+1=0`$. For $`|a|\ge3`$ one conjugate has modulus greater than two and the other less than one half; neither can be a root of a signed unit polynomial. At $`|a|=1,2`$ the solutions and their partners have orders dividing six or two. Reduction preserves these order bounds.

## Bounding the heights of every native root

Trim initial zeros from a nonzero word and normalize its leading sign. Its resulting polynomial $`W`$ is monic with constant coefficient a unit. Its nonzero roots are algebraic units, and all their complex absolute values and inverses are at most two by the coefficient bound, also applied in reverse. The total log Mahler measure of $`W`$ is at most $`(\log n)/2`$ by Jensen and Parseval. For an algebraic unit $`\alpha`$ of degree $`s`$ write $`h(\alpha)=\log M(\alpha)/s`$ for its absolute logarithmic height. Set $`h_0=\tfrac12\log((1+\sqrt5)/2)`$.

Except with probability at most $`\exp(-cn/D)`$, no nonzero word has a root of height at least $`h_0/D`$ in the stated range of $`D`$. Any such root has degree at most $`D\log n/(2h_0)`$. The coefficients of its monic minimal polynomial have absolute values at most $`\sqrt n\binom{s}{j}`$ at the corresponding positions, by the elementary symmetric functions. There are consequently at most $`\exp(C D^2\log^2(2n))`$ possible minimal polynomials, uniformly for $`D\ge1`$. Each has a conjugate $`\beta`$ with $`\log|\beta|\ge h_0/D`$, by the definition of height. For $`L=\lceil D\log2/h_0\rceil`$, all binary choices on sites $`0,L,2L,\ldots<n`$ give distinct evaluations at $`\beta`$: the largest differing power exceeds the sum of the preceding moduli since $`|\beta|^L\ge2`$. Conditional on all bits of $`V`$ and the remaining bits of $`U`$, divisibility of $`F`$ by this candidate has probability at most $`2^{-\lceil n/L\rceil}`$. A union bound gives the assertion by choosing the absolute $`c_*`$ sufficiently small. The zero word may be excluded before testing divisibility.

If all native roots have height strictly below $`h_0/D`$, every such signed sum of monomials that equals a rational $`a/b`$ is an integer, as each term is an algebraic integer. Its absolute value is at most $`2^D`$, by the root bounds and $`\sum_i2^{j_i}\le2^{\sum_i j_i}`$ for positive term lengths $`j_i`$. Moreover the sum of heights of the signed monomials is strictly below $`h_0`$, by subadditivity, invariance under inversion, and the total factor budget. Beukers and Zagier proved that if nonzero algebraic numbers sum to a rational integer and their reciprocals have a different sum, the sum of their logarithmic heights is at least $`h_0`$. Applying this result to the signed monomials gives the reciprocal identity. Repeated terms and a right-hand side of zero are allowed. [Beukers and Zagier, Corollary 2.1](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=3)

## Lifting all the tested relations in one word

For each fixed nonzero integer word, each term pattern and each $`a/b`$, form the product of every **nonzero** value of $`bA-a`$ on ordered tuples of native roots. An empty product is one. These are algebraic integers since all roots are units, and the list of nonzero factors is invariant under Galois, so the product is a nonzero rational integer. If $`p`$ does not divide it, choose a prime over $`p`$ in the splitting field. Every nonzero residue root lifts to a native root there, since $`W`$ splits into monic linear factors. Every tuple giving $`A=a/b`$ in characteristic $`p`$ must already give that equality in characteristic zero at its lifts. The integer right-hand side and the reciprocal identity therefore pass to the residue field even if some of the native factors vanish identically in the test.

Use dyads $`X=2^{n-1}`$ so the word distribution is identical at all their primes. The same estimates apply to an arbitrary dyad by splitting at a power of two. For at most $`D_{\max}=\lfloor c_*(n/\log^2(2n))^{1/3}\rfloor`$ occurrences the total number of term patterns and root tuples is at most $`(C n)^{D_{\max}}`$, allowing both inverse choices and signs and all splits into monomials. Every conjugate of every factor has modulus at most $`X^{\epsilon/4}(2^{D_{\max}}+1)`$. There are $`O(X^{\epsilon/4}\log(2X))`$ candidate rationals by summing over denominators. Consequently the sum of the logarithms of the absolute products over all tests is at most $`X^{\epsilon/4+o(1)}`$, uniformly in the fixed word. At most this many primes in the dyad can admit any extra relation for it. Weight the words by their probabilities and reverse the order of summation. The sum over primes of the probability of an extra relation in a nonzero word is at most $`X^{\epsilon/4+o(1)}`$. Outside $`O(X^{\epsilon/2+o(1)})`$ primes that probability is at most $`X^{-\epsilon/4}`$. Combine this with the native height estimate. For arbitrary large $`X<p\le2X`$ one may use the common upper height cap $`(2X)^{\epsilon/4}`$ on each width segment and the threshold $`X^{-\epsilon/4}`$, which gives the stated dyadic bounds.

## Joint observations at specified multipliers

The same theorem gives an unconditional lower bound if the violating configuration is specified directly at nonzero multipliers $`x_1,\ldots,x_r`$. Let $`J_n`$ be the number of distinct tuples $`(U(x_1),\ldots,U(x_r))`$ obtained from one ordinary binary word. If a relation using these multipliers meets (1), every nonzero joint collision has the forbidden root configuration. Therefore

~~~math
 \prod_{j=1}^r Y_n(x_j)\ \ge\ J_n\ \ge
       \ \big(2^{-n}+\exp(-cn/D)+X^{-\epsilon/4}\big)^{-1}.              \tag{2}
~~~

The zero word difference has probability exactly $`2^{-n}`$, and the reciprocal joint collision probability is a lower bound for $`J_n`$. For example any three distinct nonzero multipliers in arithmetic progression satisfy this exponential joint bound with $`D=4`$. It also applies to any single nonzero pair sum with two genuinely different representations among the multipliers. Earlier results give affine restrictions on the set of small-support marks and sharper density-one bounds for two individual counts at a rational distance. Here the restriction holds on the root set of one realized difference, with a power-sized exceptional prime count, and (2) uses the joint reading. A uniform exponential bound for each individual eligible multiplier remains open. [Prior restrictions for small-support multipliers](../../research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md) · [Two individual counts at a rational difference](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md)

## A single multiplier tested against a cyclic subgroup

For every $`D`$ in the theorem one may enlarge the root set in (1) to include the **whole group of $`m`$th roots of unity**, with any $`m\le X^{\epsilon/(4(D+1))}`$. The prime set and the probability bound remain as stated after enlarging the exceptional set. Indeed the native torsion factors have height zero. At fixed $`D`$ every product-pattern tuple of roots can now be chosen from the native roots of the word and the complex $`m`$th roots of unity. These choices still constitute Galois-invariant lists. The total count for each $`D`$ increases by at most a factor $`C^D\sum_{m\le N}m^D\le C^D N^{D+1}`$ with $`N=X^{\epsilon/(4(D+1))}`$, bounded by $`X^{\epsilon/4+o(1)}`$. Sum over all $`D`$ through the cap. Every $`m`$ is prime to $`p`$, so its roots in characteristic $`p`$ all lift. With the rational-height cost included, the sum over primes of the probability of any extra relation on a nonzero word is now at most $`X^{\epsilon/2+o(1)}`$. Markov discards $`O(X^{3\epsilon/4+o(1)})`$ primes.

In particular take $`D=3`$, and suppose $`x=u+v`$ with $`u^m=v^m=1`$, $`m\le X^{\epsilon/16}`$ and $`\mathrm{ord}_p(x)>2m`$. If the inverse relation held, then $`(u+v)(u^{-1}+v^{-1})=1`$ would force $`(u/v)^2+u/v+1=0`$. In characteristic greater than three it follows that $`u+v=-v(u/v)^2`$ has order dividing $`2m`$. Thus every nonzero difference colliding at $`x`$ violates (1) on the enlarged set. In particular $`Y_n(x)\ge p^{c_\epsilon}`$ unconditionally for **this individual input** outside the stated exceptional prime set. The two roots need not lie in the prime field.

There is a more general direct bound, which also covers sparse equations preserved by inversion. Fix positive integers $`s,k`$. Outside $`O_{\epsilon,s,k}(X^\epsilon)`$ primes, suppose $`x\in\mathbb F_p^\times`$ satisfies a **nonzero polynomial equation over the residue field**

~~~math
       \sum_{i=1}^k b_i u_i x^{j_i}=0,\qquad
       0\le j_i\le s,\quad |b_i|\le X^{\epsilon/(4k)},\quad
       u_i^m=1,\quad m\le X^{\epsilon/(4(k+1))}.                     \tag{3}
~~~

The coefficients $`b_i`$ are rational integers. Nonzero means that after collecting terms by $`j_i`$ at least one coefficient remains nonzero in $`\overline{\mathbb F}_p`$. Zero terms and repeated exponents are allowed. If $`\mathrm{ord}_p(x)>2s^2m`$, then $`Y_n(x)\ge p^{c_{s,\epsilon}}`$ for all sufficiently large primes in this set. The exponent may be chosen independently of $`k`$ for fixed $`k`$. For example $`s=1`$ allows a quotient of two bounded-length weighted sums of torsion elements, with nonzero denominator.

For a nonzero word use exactly the lifting proof with values $`\sum b_i u_i\alpha^{j_i}`$ for native roots $`\alpha`$ and complex $`m`$th roots $`u_i`$. Across the $`k`$ coefficient choices the integer-coefficient cost is $`O_k(X^{\epsilon/4})`$, and the sum over $`m`$ and its torsion entries costs $`O(X^{\epsilon/4})`$. There are at most $`n`$ choices of $`\alpha`$ and $`(s+1)^k`$ exponent patterns. Thus the sum of the logarithms of the absolute nonzero products is $`X^{\epsilon/2+o_{s,k}(1)}`$, using $`|\alpha|\le2`$. For products over all the torsion tuples the choice of $`b_i,j_i,m`$ is fixed, which ensures Galois invariance. The probability of gaining an extra relation is at most $`X^{-\epsilon/4}`$ off $`O_{\epsilon,s,k}(X^\epsilon)`$ primes.

In a lifted relation (3) the native coefficient polynomial is nonzero because one reduced coefficient is nonzero. Thus $`\alpha`$ has degree at most $`s`$ over the abelian field $`\mathbb Q(\zeta_m)`$. If $`\alpha`$ were a root of unity of order $`l`$, then with $`t=\mathrm{lcm}(l,m)/m`$ one would have $`\varphi(t)\le\varphi(mt)/\varphi(m)\le s`$. The first inequality follows factor by factor in Euler's formula. Since $`\varphi(t)\ge\sqrt{t/2}`$, we get $`l\le 2s^2m`$, contradicting the order of its reduction. For nontorsion $`\alpha`$ of degree at most $`s`$ over any abelian extension of $`\mathbb Q`$, the relative height theorem gives $`h(\alpha)\ge h_s>0`$ with $`h_s`$ depending only on $`s`$. The native superincreasing-stride estimate above, now with threshold $`h_s`$, bounds the chance the word has any such native root by $`\exp(-c_sn)`$. Adding the accidental-prime bound and the zero probability $`2^{-n}`$ and applying Cauchy–Schwarz gives the stated individual growth. [Amoroso and Zannier, *A relative Dobrowolski lower bound over abelian extensions*](https://archive.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=2) · [Earlier density-one bound for power-related sums from a prime-field subgroup](../2026-12-16/an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md)

## Every eligible order in the sparse-equation test

In (3) the hypothesis $`\mathrm{ord}_p(x)>2s^2m`$ can be replaced by the exact order cutoff in the published finite-field problem,

~~~math
         r=\mathrm{ord}_p(x)\ge(\log_2p)\log_2\log_2\log_2p .
~~~

No comparison between $`r`$ and $`m`$ is needed in this version. Indeed if a nonzero word has a characteristic-zero torsion root of order $`l`$ reducing to $`x`$, then $`r\mid l`$, and $`\Phi_l`$ divides its trimmed polynomial. Thus $`\varphi(l)<n`$ and $`l\le2n^2`$. Moreover $`\varphi(l)\ge\varphi(r)`$. Uniformly for $`r`$ satisfying the published cutoff and $`r\le2n^2`$, one has

~~~math
          \varphi(r)\ge (a_0-o(1))n,\qquad
                    a_0=\frac{e^{-\gamma_{\mathrm E}}}{\log 2}.
~~~

Here $`\gamma_{\mathrm E}`$ denotes Euler's constant. In fact $`r/\varphi(r)\le(e^{\gamma_{\mathrm E}}+o(1))\log\log(2n^2)`$ and the cutoff divided by $`n`$ is $`(\log\log n+O(1))/\log2`$. The raw $`F\bmod2`$ is uniform over all binary polynomials of degree below $`n`$ because the difference bits reduce to independent fair XORs. Each prescribed monic $`\Phi_l\bmod2`$ of degree $`\varphi(l)<n`$ divides that raw polynomial with probability $`2^{-\varphi(l)}`$. Therefore the probability of any nonzero word containing a possible torsion lift of an eligible multiplier is at most $`2n^2\,2^{-(a_0-o(1))n}=p^{-a_0+o(1)}`$. This bound absorbs the torsion branch in (3); the nontorsion estimate and accidental-prime argument are unchanged. [Totient bound of Rosser and Schoenfeld, (3.42)](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=9) · [Order cutoff in Theorem 4 of Breuillard and Varjú](https://arxiv.org/pdf/1810.13363#page=3)

For order alone one gets an explicit tradeoff. For fixed $`\theta,\delta>0`$ with $`2\theta+\delta<1`$, apart from $`O_{\theta,\delta}(X^{2\theta+\delta+o(1)})`$ primes in $`(X,2X]`$, every published-eligible multiplier of order at most $`X^\theta`$ satisfies

~~~math
                       Y_n(x)\ge p^{\min(a_0,\delta)-o(1)} .            \tag{4}
~~~

For each word $`F\ne0`$ form the product of the nonzero values $`F(\zeta)`$ over all complex roots of unity of order at most $`X^\theta`$. It is a nonzero integer with log absolute value at most $`O(X^{2\theta}\log(2n))`$ by the coefficient norm. Away from its prime divisors, any root of $`F\bmod p`$ of one of these orders lifts to a true torsion root of $`F`$: reduce a primitive root of its order to the specified $`x`$ at a suitable prime of the cyclotomic field. The order is prime to $`p`$. Reversing the finite sums, outside the stated number of primes a random nonzero word produces any extra root of these orders with unconditional probability at most $`X^{-\delta}`$ (that is, the probability includes the condition $`F\ne0`$). Add $`2^{-n}`$ and the bound for true torsion lifts and apply the scalar collision inequality. No prior knowledge of the gcd of colliding differences is needed.
