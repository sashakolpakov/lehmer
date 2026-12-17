# The variance of the logarithmic Fourier magnitudes of the ordinary word

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x`$ a multiplier of order at least $`n`$ in $`\mathbb F_p^\times`$. For the number $`Y`$ of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ put $`g=(\ln Y)/n`$. Write $`e_p(t)=\exp(2\pi it/p)`$ and define

~~~math
 R(a)=\prod_{j=0}^{n-1}|1+e_p(ax^j)|,\qquad
 V=\frac1{p-1}\sum_{a\ne0}\ln^2 R(a).
~~~

These are the absolute Fourier values of the actual representation counts. Their logarithms have mean zero on nonzero frequencies because $`(1+z)=(1-z^2)/(1-z)`$ and multiplication by two permutes the frequencies. They are also logarithms of cusp magnitudes of the word's level-$`2p`$ Siegel unit after its stated normalization. Write $`\ln_i`$ for the $`i`$th iterated natural logarithm where it is defined and $`c_*=\zeta(2)e^{-\gamma}`$ with Euler's constant $`\gamma`$. [Siegel-unit cusps](../2026-12-15/a-siegel-unit-counting-ordinary-binary-sums-in-one-prime-cycle.md#two-sets-of-cusps-of-the-same-unit)

**Theorem.** At every sufficiently large prime, $`Y\le e^{n/55}`$ implies

~~~math
 V\ \ge\ (c_*^2-o(1))\frac{n}{(\ln_2 n)^2}.
 \tag{1}
~~~

The error is uniform in the multiplier. A variance below this threshold by a fixed relative margin thus proves exponential growth. If the order exceeds $`4n`$ and $`V=o(n/[(\ln n)(\ln_2 n)^2])`$, then $`Y=p^{1-o(1)}`$.

There is an asymptotic with no logarithmic loss at smaller growth rates. For every fixed $`0<\epsilon<\ln2`$, uniformly among eligible inputs with

~~~math
 g\ \le\ (\ln2-\epsilon)\frac{\ln_4 n}{\ln_2 n},
 \qquad \frac Vn=\frac{\pi^2}{12}+o_\epsilon(1).
 \tag{2}
~~~

In (2) the inequality is the hypothesis and the equality is the conclusion. Thus if $`V/n`$ stays any fixed distance from $`\pi^2/12`$, then $`\ln Y\ge(\ln2-o(1))n\ln_4 n/\ln_2 n`$. This applies to deviations on either side. Earlier a band of fixed width for $`\ln R`$ on a positive proportion of frequencies gave a bounded signed root of two at high order. Equation (1) instead permits growing root mean square at the scale $`\sqrt n/\ln_2 n`$. A variance near $`\pi^2 n/12`$ is compatible with the conditions here. [Fixed-band theorem](../2026-12-16/ordinary-subset-sums-when-complex-fourier-values-occupy-one-annulus.md)

## Character transform of the word

Write $`\Gamma=\mathbb F_p^\times/\{\pm1\}`$, with order $`N=(p-1)/2`$, and take $`A`$ to be the multiset of the $`n`$ power classes. Let $`b`$ be the multiplicity function of $`2A`$ minus that of $`A`$, with $`2A`$ denoting multiplication by two. Use unnormalized transforms $`B_\chi=\sum_{v\in\Gamma}b(v)\chi(v)`$ and $`A_\chi=\sum_{0\le j\lt n}\chi(x)^j`$. For even Dirichlet characters modulo $`p`$ one has $`B_\chi=(\chi(2)-1)A_\chi`$. The multiplicative Fourier expansion of $`\ln R`$ gives

~~~math
 V=\frac{p}{(p-1)^2}\sum_{\substack{\chi\bmod p\\\chi(-1)=1,\ \chi\ne1}}
                     |B_\chi|^2 |L(1,\chi)|^2 .
 \tag{3}
~~~

Indeed put $`l(t)=\ln|1-e_p(t)|`$ on $`\Gamma`$, so $`\ln R(a)=\sum_v b(v)l(av)`$. The nonprincipal normalized Fourier coefficient of $`l`$ has modulus $`\sqrt p\,|L(1,\chi)|/(p-1)`$. Expand $`-\ln|1-r e_p(t)|`$ in its cosine series, apply the Gauss-sum identity on the nonzero residues to the even character, and let $`r`$ increase to one by Abel's theorem. Conjugating the character does not change the modulus. The principal coefficient is killed by $`\sum b=0`$. Parseval gives (3), with $`\sum_\chi|B_\chi|^2=N\sum_v b(v)^2`$.

## An Euler product on the characters carrying the variance

Put $`y=(\ln n)(\ln_2 n)^8`$, $`z=(\ln p)^4`$, and $`L_y(\chi)=\prod_{\ell\le y}(1-\chi(\ell)/\ell)^{-1}`$ with prime indices. Outside $`O(p/n^8)`$ characters modulo $`p`$, uniformly,

~~~math
 |L(1,\chi)-L_y(\chi)|=o(1),\qquad
 |L(1,\chi)|\ge\frac{c_*-o(1)}{\ln_2 n}.
 \tag{4}
~~~

Indeed the short Euler product theorem to $`z`$ gives a relative error $`O(1/\ln_2 p)`$ outside $`p^{1/2+o(1)}`$ primitive characters of conductor at most $`p`$, so it applies at each prime modulus. Include the principal character among the exceptions. For $`k=\lceil10\ln n\rceil`$, the average over all characters of $`|\sum_{y<\ell\le z}\chi(\ell)/\ell|^{2k}`$ is at most $`k!(\sum_{\ell>y}\ell^{-2})^k\le(k/(y-1))^k`$. Indeed $`z^k<p`$ eventually, so the two $`k`$-fold products in character orthogonality must agree as integers, and prime factorization gives at most $`k!`$ matches. Markov's inequality with threshold $`(\ln_2 n)^{-2}`$ makes the exceptional proportion $`O(n^{-8})`$. All the higher prime-power terms of the tail logarithm cost $`O(1/y)`$ absolutely. Thus the relative error between $`L_y`$ and $`L(1,\chi)`$ is $`O((\ln_2 n)^{-2}+1/\ln_2 p)`$. Mertens' theorem bounds $`|L_y|`$ between $`(c_*-o(1))/\ln y`$ and $`O(\ln y)`$, and $`\ln y\sim\ln_2 n`$. This proves both assertions. [Granville–Soundararajan short Euler product, stated in Lamzouri, Proposition 2.4](https://arxiv.org/pdf/1503.07196#page=7) · [Mertens' product theorem](https://dlmf.nist.gov/27.12)

There are at most $`2n`$ occupied classes in $`b`$. Thus $`|B_\chi|^2\le2n\sum b(v)^2`$, and the exceptional characters in (4) carry an $`O(n^{-7})`$ fraction of its total squared transform whenever $`b\ne0`$. In particular

~~~math
 V\ \ge\ \frac{c_*^2-o(1)}{2(\ln_2 n)^2}\sum_v b(v)^2 .
 \tag{5}
~~~

At a slow input $`g\le1/55`$, its order exceeds $`70n`$ by the known order bound. The fixed-scale inverse supplies a marked nontorsion algebraic unit with minimal polynomial $`P`$, $`P(x)=0\bmod p`$, degree $`d\le(\ln p)/12`$ and log measure $`H<3/160`$. There is no relation $`x^j=\pm2`$ with $`0<|j|<n`$. Otherwise take the binomial with exponents $`0,|j|`$ and end coefficients of absolute values $`1,2`$ that vanishes at $`x`$. Its resultant with $`P`$ is nonzero, since a power of an algebraic unit cannot equal $`\pm2`$ or $`\pm1/2`$. Its absolute value is divisible by $`p`$ and at most $`3^d e^{nH}<p`$ for large $`p`$. Hence $`A`$ and $`2A`$ are disjoint, with $`n`$ distinct entries each, proving (1). [Fixed-scale inverse and order bound](../2026-12-15/the-order-threshold-for-unit-total-cusp-energy.md#exponential-growth-of-the-binary-sums-on-order-intervals)

At order above $`4n`$ the class of $`x`$ in $`\Gamma`$ has order above $`2n`$. If $`\sum b^2<2n`$, intersection of the intervals $`A`$ and $`2A`$ gives $`x^j=\pm2`$ with $`0<|j|<n`$ and $`\sum b^2=2|j|`$. Thus the little-oh hypothesis in the near-full assertion and (5) imply $`k=|j|=o(n/\ln n)`$. Reversing the entire word preserves its cardinality up to a scalar and allows $`j=k>0`$. After complementing some bits, the first $`k\lfloor n/k\rfloor`$ sites give up to translation all digit polynomials in $`x`$ of degree below $`k`$ with digits from zero through $`2^{\lfloor n/k\rfloor}-1`$. This also holds at $`x^k=-2`$, since individual negatives can be translated to positive binary choices. Let $`m=\lfloor2^{\lfloor n/k\rfloor}/(4\sqrt k)\rfloor`$. All $`m^k`$ such digit vectors with digits strictly below $`m`$ have distinct values modulo $`p`$. For a nonzero difference $`W`$ the resultant with $`T^k\mp2`$ is nonzero by Eisenstein irreducibility. On its complex roots of radius $`2^{1/k}`$, the discrete Fourier identity gives $`k^{-1}\sum|W|^2\le4km^2`$. The geometric mean then gives $`|\mathrm{Res}|\le(2\sqrt k m)^k\le2^n/2^k<p`$ for odd $`p`$, ruling out a collision. Now $`\ln m^k\ge n\ln2-O(k\ln(2k))=(1-o(1))\ln p`$.

## The asymptotic when the original support grows slowly

Fix a small $`\delta>0`$ and put $`B=\ln y`$, $`C=\ln B`$, $`D=\ln C`$. Set $`M=\lceil\exp((1+\delta)BC/D)\rceil`$. The finite Euler product has a short Dirichlet polynomial approximation uniform in all characters, including the principal one,

~~~math
 L_y(\chi)=\sum_{\substack{m\le M,\ P^+(m)\le y}}
                   \frac{\chi(m)}m+o_\delta(1).
 \tag{6}
~~~

Here $`P^+(m)`$ is the largest prime factor with $`P^+(1)=1`$. For a proof, choose a fixed $`0<\eta<1`$ with $`(1-\eta)(1+\delta)>1`$, and put $`\sigma=(1-\eta)D/B`$. The absolute tail costs at most
$`M^{-\sigma}\prod_{\ell\le y}(1-\ell^{-1+\sigma})^{-1}`$. For large $`y`$ the logarithm of the product is at most $`C+o(C)`$. Indeed Mertens gives $`\sum_{\ell\le y}1/\ell=C+O(1)`$ and the terms of prime-power order at least two cost $`O(1)`$ for $`\sigma\le1/4`$. The remaining difference is at most
$`\sigma e^{\sigma B}\sum_{\ell\le y}(\ln\ell)/\ell=O(D C^{1-\eta})=o(C)`$ by Chebyshev's bound and partial summation. Subtracting $`\sigma\ln M\ge(1-\eta)(1+\delta)C`$ proves (6).

At an input as in (2), $`g\to0`$. With $`v=\ln(1/g)`$, the varying-scale inverse supplies the same kind of marked unit, now satisfying

~~~math
 H\le g+O(e^{-c/g}),\qquad H+(d/n)(v-\ln v-O(1))\le g+O(g^3).
~~~

In particular $`v\ge(1-o(1))\ln_3 n`$ uniformly under (2). We have $`B\sim\ln_2 n`$, $`C\sim\ln_3 n`$ and $`D\sim\ln_4 n`$. Choose $`\delta`$ so small that $`(1+\delta)(\ln2-\epsilon)<\ln2`$. The two inverse bounds give $`d\ln(4M)+nH<\ln p`$ for all sufficiently large $`p`$. For $`1\le s,t\le2M`$ and $`0\le i,j<n`$, any equality $`s x^i=\pm t x^j`$ would yield, when $`i\ne j`$, a binomial resultant bounded by $`(4M)^d e^{nH}<p`$ and divisible by $`p`$. It is nonzero because a power of a nontorsion algebraic unit cannot be a rational number. When $`i=j`$ we have $`s=t`$ and a positive sign since $`4M<p`$. Consequently all the classes $`s x^i`$ for these ranges are pairwise distinct in $`\Gamma`$. [Simultaneous degree and log-measure inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Multiply the polynomial in (6) by $`1-\chi(2)`$ and write the result as $`\sum_{s\le2M}w_s\chi(s)`$. At every fixed $`s`$, for all large $`n`$ the coefficient is $`1/s`$ for odd $`s`$ and $`-1/s`$ for even $`s`$. Also $`|w_s|\le 3/s`$ throughout, so $`\sum_s w_s^2\to\zeta(2)`$. By the distinctness just proved, character orthogonality gives the *exact* identity

~~~math
 \frac1N\sum_{\chi(-1)=1}
       \left| A_\chi\sum_{s\le2M}w_s\chi(s)\right|^2
                 =n\sum_s w_s^2.
~~~

The normalized squared norm of $`A_\chi`$ alone is $`n`$. Replacing the polynomial times $`1-\chi(2)`$ by $`(1-\chi(2))L(1,\chi)`$ in this norm costs $`o(\sqrt n)`$ in root mean square on the good characters by (4) and (6). Define the expression at the principal character to be zero. On the exceptional set the cost is also $`o(\sqrt n)`$, using $`|A_\chi|\le n`$, $`\sup |L_y|\ll\ln y`$, the exceptional proportion $`O(n^{-8})`$, and $`|L(1,\chi)|\ll\ln p=O(n)`$ for nonprincipal characters. The last estimate follows by cutting its series at $`p`$ and summing by parts with the trivial character-sum bound $`p`$. Thus (3) gives $`V/n=(pN/(p-1)^2)(\zeta(2)+o(1))=\pi^2/12+o(1)`$, as claimed.
## A positive exponential test at one interior height of the modular unit

Fix a real nome $`0<q<1`$ and define

~~~math
 T_q(a)=2\sum_{0\le j\lt n}\sum_{k\ge1}\ln|1+q^k e_p(ax^j)|,\qquad
 J(q)=2\sum_{m\ge1}\frac{q^{2m}}{m^2(1-q^m)^2},
 \qquad V_q=\mathop{\rm Var}_{a\ne0}T_q(a).
~~~

At every sequence of eligible inputs with $`g\to0`$, one has $`V_q/n\to J(q)`$. Consequently for every fixed $`\delta>0`$, a deviation $`|V_q/n-J(q)|\ge\delta`$ forces $`Y\ge\exp(c(q,\delta)n)`$ with $`c(q,\delta)>0`$ at every sufficiently large prime. At $`q=1/2`$ the fixed-scale conclusion $`Y>e^{n/55}`$ holds whenever

~~~math
                  |V_{1/2}/n-J(1/2)|\ge 2^{-2^{300}+10}
~~~

at every sufficiently large prime. The same constant applies to deviations of larger size.

The statistic uses one interior height and the corresponding cusp leads of the same Siegel unit. In the notation of the linked unit take $`z`$ imaginary with $`e^{2\pi iz}=q`$. For each $`a\ne0`$ choose a matrix with bottom row $`(2p,d)`$ where $`d`$ is odd and congruent to $`a`$ modulo $`p`$. The transformed characteristics in the numerator have first coordinate zero modulo one and second coordinate $`1/2+ax^j/p`$ modulo one. The denominator has second coordinate $`1/2`$. The Siegel product formula, after division by its absolute leading value and taking the logarithm divided by the unit's defining power, gives $`T_q(a)-2n\sum_{k\ge1}\ln(1+q^k)`$. Its variance is $`V_q`$. [Characteristics and product formula](../2026-12-15/a-siegel-unit-counting-ordinary-binary-sums-in-one-prime-cycle.md#two-sets-of-cusps-of-the-same-unit)

Write $`F_m(a)=\sum_{0\le j\lt n}\cos(2\pi amx^j/p)`$ and $`c_m=2(-1)^{m-1}q^m/[m(1-q^m)]`$. Absolute convergence gives $`T_q=\sum_{m\ge1}c_mF_m`$. Once $`g\le1/55`$ the powers are distinct even up to sign by the order bound. On uniform $`a\in\mathbb F_p`$ each $`F_m`$ for $`p\nmid m`$ has mean zero and squared norm $`n/2`$ by additive orthogonality. On nonzero $`a`$ its centered norm is at most $`\sqrt{pn/(2(p-1))}`$. For $`p\mid m`$ the function is constant. Thus truncating at $`m=M`$ costs at most $`\sqrt{pn/(2(p-1))}\sum_{m>M}|c_m|`$ in centered root mean square, uniformly in the multiplier.

For every fixed $`M`$ the varying-scale inverse gives $`d\ln(2M)+nH<\ln p`$ whenever $`g\to0`$ at sufficiently large $`p`$. As in the preceding binomial argument, the classes $`m x^j`$ are distinct up to sign across $`m\le M`$, $`j<n`$. Hence the truncated squared norm over all frequencies equals $`(n/2)\sum_{m\le M}c_m^2`$. Removing the zero frequency and centering changes the normalized variance by $`O_q(n/p)`$ because $`|\sum_{m\le M}c_m|\le\sum_m|c_m|`$. Sending $`M`$ to infinity gives $`J(q)`$.

For the explicit conclusion use the fixed-scale mark of degree $`d<n/316`$ and measure $`H<3/160`$. At $`M=2^{300}`$ one has $`d\ln(2M)+nH<n(301\ln2/316+3/160)<\ln p`$ for sufficiently large $`p`$. At $`q=1/2`$ the coefficients satisfy $`|c_m|\le4\cdot2^{-m}`$. The sums of their absolute values and of the discarded terms are therefore at most $`4`$ and $`4\cdot2^{-M}`$ respectively. Applying the centered norm estimate and then squaring shows $`|V_q/n-J(q)|\le 100\cdot2^{-M}+O(n/p)`$, giving the stated threshold. [Fixed-scale degree bound](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

The same limit occurs at most fast inputs as well. For $`M=\lceil\ln n\rceil`$, failure of distinctness among the signed classes $`s x^i`$, $`s\le M`$, $`i<n`$, requires $`s x^k=\pm t`$ for $`s,t\le M`$ and $`1\le k<n`$ once $`2M<p`$. The union has at most $`O(M^2n^2)`$ multipliers by the polynomial root bound. The norm estimate therefore gives $`V_q/n=J(q)+o_q(1)`$ outside this set. Moreover, averaged over uniform nonzero $`x`$ and independent fair words, the probability of an equal pair of binary sums is at most $`2^{-n}+n/(p-1)`$. Indeed any unequal pair gives a nonzero signed difference of degree below $`n`$, with at most $`n-1`$ roots. Markov's inequality and inverse collision probability give $`Y\ge p/n^3`$ outside an $`O(n^{-2})`$ fraction of multipliers. Thus convergence to $`J(q)`$ alone does not distinguish small support from near-full support. The sufficient test uses a deviation.
