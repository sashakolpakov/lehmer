# Sieving cyclotomic relations at the original binary width

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have multiplicative order $`r\ge n`$. For independent fair bits $`\xi_j`$ write

~~~math
 E=-\log\max_t\Pr\left(\sum_{j=0}^{n-1}\xi_jx^j=t\right),\qquad
 Y=\left|\left\{\sum_{j=0}^{n-1}\epsilon_jx^j:\epsilon_j\in\{0,1\}\right\}\right|.
~~~

For every fixed $`C,K,\epsilon>0`$ there is $`c>0`$ with the following property at **every prime**. Suppose $`\varphi(r)\le Cn`$ and $`W(x)=0`$ for some nonzero integer polynomial whose coefficient one-norm is at most $`K`$ and whose largest and smallest occupied exponents differ by at most $`n/(\log n)^\epsilon`$. Then $`E\ge cn`$, and hence $`Y\ge e^{cn}`$. The exponents may depend on the prime. The number of terms can be any fixed constant.

There is a criterion using just observed binary sums. Let $`E_w`$ and $`Y_w`$ refer to the first $`w`$ positions and put $`h=E/n`$. Under $`\varphi(r)\le Cn`$ one has, simultaneously at every $`1\le w\le n/(10\log n)`$,

~~~math
               0\le\log2-E_w/w\ll_C\exp(-c_C/h).                       \tag{A}
~~~

Thus a fixed deficit $`E_w/w\le\log2-\eta`$ at any one such prefix implies $`E\gg_{C,\eta}n`$. The observable inequality $`\log Y_w\le(\log2-\eta)w`$ suffices. In the other direction, for sufficiently small $`h`$ every prefix through $`\min(n/(10\log n),e^{c_C/(2h)})`$ has all of its binary sums distinct.

Without the relation $`W`$, the following bounds still hold with absolute implied constants. Put $`f=r/n`$, $`L=\log\log(3r)`$ and $`F=L\varphi(r)/n`$. Then

~~~math
 \frac{\log Y}{n}\ \ge\ \frac E n\ \gg
 \max\left\{ \frac1f\prod_{\substack{\ell\mid r,\ \ell\le f^{1/20}\\\ell\ {\rm prime}}}
       (1-1/\ell)^{-1},\quad \frac{\log(2+F)}{1+F}\right\}.             \tag{1}
~~~

Consequently $`\varphi(r)\le Cn`$ gives $`E/n\gg_C (\log\log\log n)/(\log\log n)`$ for large $`n`$. If $`f\to\infty`$ and every prime through $`f^{1/20}`$ divides $`r`$, the first bound gives $`E/n\gg (\log f)/f`$. Taking a single cyclotomic polynomial at a product of primes through $`(\log f)/3`$ previously gave $`(\log\log f)/f`$ when these primes divide $`r`$. The estimates in (1) still tend to zero in some order ranges. [Earlier order and divisor estimates, equations (1), (5) and (6)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

## An integer polynomial from upper sieve weights

Let $`y\ge2`$ and let $`s`$ be the product of any collection of primes at most $`y`$, including the empty product. There exists $`B\in\mathbb Z[T]`$ all of whose roots are roots of unity, vanishing on every primitive $`s`$-th root, such that

~~~math
             \deg B\ll\varphi(s),\qquad
             \log\|B\|_1\ll y^8\log(2y).                              \tag{2}
~~~

Here is a direct choice of the integer weights. Partition the prime divisors of $`s`$ into intervals $`(y^{2^{-j-1}},y^{2^{-j}}]`$ for $`j\ge0`$. Give a divisor $`d\mid s`$ weight $`\lambda_d=\mu(d)`$ if it has at most $`2(j+1)`$ prime factors in each interval $`j`$, and give it weight zero otherwise. Every divisor of nonzero weight satisfies $`d\le y^8`$, since $`\sum_{j\ge0}2(j+1)2^{-j}=8`$. For a divisor $`m\mid s`$, the sum $`\sum_{d\mid m}\lambda_d`$ factors over the intervals. When $`m`$ has $`k`$ prime factors in interval $`j`$, that interval contributes $`\sum_{i=0}^{2(j+1)}(-1)^i\binom ki`$. This is one for $`k=0`$ and equals $`\binom{k-1}{2(j+1)}`$ for $`k>0`$, with oversized binomial coefficients zero. In particular, every such sum is a nonnegative integer, and the value at $`m=1`$ is one.

The weights also satisfy

~~~math
                  \sum_{d\mid s}\frac{\lambda_d}{d}
                  \ll \prod_{\ell\mid s}(1-1/\ell).                    \tag{3}
~~~

Indeed, in each interval $`j`$ take independent events of probabilities $`1/\ell`$ for its selected primes. Their reciprocal-prime sum is bounded by an absolute $`A`$ by Mertens' estimate for the interval $`(\sqrt z,z]`$. The probability $`V_j`$ of no event is at least $`e^{-2A}`$ since $`\ell\ge2`$. The even Bonferroni sum bounds $`V_j`$ above, with excess at most $`A^{2j+3}/(2j+3)!`$ by the following odd Bonferroni sum. Multiplication over $`j`$ costs at most the absolute factor $`\prod_{j\ge0}(1+e^{2A}A^{2j+3}/(2j+3)!)`$. This proves (3). [Mertens' estimates for primes](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/)

Take the rational function $`B(T)=\prod_{d\mid s}(T^{s/d}-1)^{\lambda_d}`$. A primitive $`v`$-th root for $`v\mid s`$ has multiplicity $`\sum_{d\mid s/v}\lambda_d`$, which is nonnegative and equals one when $`v=s`$. All numerator and denominator factors are products of monic integral cyclotomic polynomials. Thus $`B`$ is a monic integer polynomial, and $`\deg B=s\sum_{d\mid s}\lambda_d/d\ll\varphi(s)`$. On the circle $`|T|=e^{1/s}`$ one has $`1/d\le |T^{s/d}-1|\le1+e`$. There are at most $`y^8`$ nonzero weights. Hence $`\log\max |B(T)|\ll y^8\log(2y)`$ on this circle. Cauchy's coefficient estimate bounds $`\|B\|_1`$ by that maximum times $`(1-e^{-1/s})^{-1}\ll s`$. As $`\log s\le y\log(2y)`$, this proves (2). The empty product of primes gives $`s=1`$ and $`B=T-1`$.

## The modular unit of the sieve polynomial

Write $`D=\deg B`$, $`a=\sum_{d\mid s}\lambda_d`$ and $`q=e^{2\pi i\tau}`$. The integer $`a\ge0`$ is precisely the multiplicity of $`1`$ in $`B`$. The normalized discriminant $`\Delta(\tau)=q\prod_{m\ge1}(1-q^m)^{24}`$ gives the exact identity

~~~math
 \prod_{d\mid s}\left(\frac{\Delta((s/d)\tau)}{\Delta(\tau)}\right)^{\lambda_d}
 =q^{D-a}\prod_{m\ge1}\left(\frac{B(q^m)}{(q^m-1)^a}\right)^{24}.
~~~

The left side is a modular unit on $`X_0(s)`$. Indeed each quotient has the same weight in numerator and denominator, transforms trivially under $`\Gamma_0(s)`$ by the usual oldform substitution, and its zeros and poles are confined to cusps since $`\Delta`$ has no zeros in the upper half-plane. The product identity follows by substituting the product for each discriminant. For $`s>1`$ its order at infinity is $`D-a\ge\varphi(s)`$ since $`B/(T-1)^a`$ contains $`\Phi_s`$. This cusp order records the degree after removing the root at one. The level depends on the prime divisors chosen for the sieve. The identity supplies the modular unit for each individual polynomial and leaves the first drop of the minimum-score generating function open. [Zagier, discriminant product and weight](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=19)

## Applying the polynomial at the original prime

Write $`h=E/n`$. The all-prime inverse estimate gives an absolute $`c_0>0`$ such that if $`h<c_0`$ and $`n`$ is sufficiently large, some monic irreducible nontorsion unit polynomial $`P`$ has $`P(x)=0\pmod p`$, degree $`d\ll nh`$ and logarithmic Mahler measure $`H\ll h`$. Indeed the observed-atom lift gives the stronger $`d\ll nh/\log(2+1/h)`$, and a cyclotomic lift forces $`E\gg n`$ since $`r\ge n`$. If an integer polynomial $`G`$ vanishes at $`x`$ and is coprime to $`P`$, its nonzero resultant with $`P`$ is divisible by $`p`$. Evaluating it at the complex roots of $`P`$ gives

~~~math
                    \log p\le d\log\|G\|_1+H\deg G.                   \tag{4}
~~~

The same $`P`$ is used for every choice of $`G`$ in (4). [Observed-atom lift, cyclotomic alternative and resultant, equations (3) and (4)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Choose $`s`$ as the product of the primes dividing $`r`$ up to $`y`$. Set $`U=\prod_{\ell\mid s}(1-1/\ell)^{-1}`$. The polynomial $`G(T)=B(T^{r/s})`$ vanishes at $`x`$ because $`x^{r/s}`$ has order exactly $`s`$ and $`p\nmid s`$. Every root of $`G`$ is a root of unity, so we can apply (4). By (2),

~~~math
                \deg G\ll r/U,\qquad \log\|G\|_1\ll y^8\log(2y).
~~~

For $`f`$ large take $`y=f^{1/20}`$. Since $`U\ll\log(2y)`$ by Mertens, $`y^8\log(2y)\ll f/U`$. Thus (4) gives $`1\ll h f/U`$, proving the first part of (1). For bounded $`f`$ the existing order bound $`E\gg n\min(1,1/f)`$ gives the claim.

For the second part use the uniform tail estimate

~~~math
 \prod_{\substack{\ell\mid r,\ \ell>y\\\ell\ {\rm prime}}}(1-1/\ell)^{-1}
       \ll\max\{1,L/\log(2y)\}.                                      \tag{5}
~~~

Primes between $`y`$ and $`\log(3r)`$ satisfy the bound by Mertens. The product over larger prime divisors is bounded since their number is at most $`\log r/\log\log(3r)`$ and each inverse prime is at most $`1/\log(3r)`$. In particular $`f\ll F`$. For bounded $`F`$ the order bound suffices again. For large $`F\le(\log(3r))^{10}`$ take $`y=F^{1/20}`$. Equation (5) yields $`r/(nU)\ll F/\log F`$ and the coefficient cost $`y^8\log(2y)`$ is also $`O(F/\log F)`$. Apply (4) again. If $`F>(\log(3r))^{10}`$, the unconditional estimate $`E/n\gg (\log\log n/\log n)^3`$ already exceeds the claimed bound since $`r\ge n`$. Finally, $`\varphi(r)\le Cn`$ implies $`r\ll_C n\log\log(3r)`$ by (5), hence $`L\sim\log\log n`$ as $`n\to\infty`$. [Unconditional all-prime largest-atom bound](../../research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

## A short observed relation gives a positive exponent

Under the hypotheses in the opening paragraph remove the initial monomial of $`W`$ and consider sufficiently small $`h`$, depending on $`K`$. If $`P`$ did not divide $`W`$, (4) applied to $`W`$ would give $`\log p\ll nh\log(2K)+nh`$, an impossibility since $`\log p\asymp n`$. Thus $`d\le n/(\log n)^\epsilon`$. In the preceding construction choose $`y=(\log(3r))^\delta`$ with $`\delta=\min(1/2,\epsilon/20)`$. Now (5) bounds the omitted prime product by $`O_\epsilon(1)`$, giving $`\deg G\ll_\epsilon\varphi(r)\ll_{C,\epsilon}n`$. Since $`\log r\sim\log n`$, the coefficient term $`d\log\|G\|_1\ll_\epsilon n(\log n)^{8\delta-\epsilon}\log\log n`$ is $`o(n)`$. From (4) we obtain $`H\gg_{C,\epsilon}1`$, hence $`h\gg_{C,\epsilon}1`$. The finitely many smaller primes are absorbed by lowering the constant, as the first fair bit already has largest atom $`1/2`$.

## A short prefix measured with all of its digits

Fix a width $`w`$ in (A). If all words there are distinct, $`E_w=w\log2`$. Otherwise trim the zero ends of a nonzero signed difference witnessing a collision and normalize its leading sign. The resulting polynomial is monic with unit constant, so it has a monic irreducible unit factor $`P`$ marked by $`x`$. Write $`d=\deg P<w`$ and $`H=\log M(P)\le(\log w)/2`$, using Jensen and Parseval. The factor is nontorsion for all large $`n`$. A cyclotomic factor $`\Phi_k`$ would have $`r\mid k`$ and $`d=\varphi(k)\ge\varphi(r)\gg r/\log\log(3r)\gg n/\log\log n`$, contradicting the cap on $`w`$.

Every modular collision at this prefix also holds at a complex root $`\alpha`$ of $`P`$. Otherwise (4) applied to the signed difference gives $`\log p\le d\log w+wH\le 3w\log w/2\le3n/20`$. Conversely every native collision holds modulo $`p`$, by monic divisibility. The complete partitions of the fair words therefore agree. More generally they agree at width $`k=\lfloor n/(3(1+H))\rfloor`$, since $`d\log k+kH\le n/10+n/3<\log p`$ for large $`n`$. Here $`k\gg n/(1+H)`$ by $`H\le(\log n)/2`$. [Exact partition criterion](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

Use (2) and (5) with $`y=(\log(3r))^{1/20}`$. They give $`\deg G\ll_C n`$ and $`d\log\|G\|_1\ll_C n(\log n)^{-3/5}\log\log n=o(n)`$. The nontorsion factor $`P`$ is coprime to $`G`$, so (4) yields $`H\gg_C1`$.

At each native width $`j`$ the peak entropy is at least $`j I(H)`$, where $`I(H)=\psi(\sqrt{1-e^{-2H}})`$ and $`\psi(u)=((1+u)\log(1+u)+(1-u)\log(1-u))/2`$. This follows from the finite determinant bound since every Gram ratio is at least $`M(P)^2`$. In particular $`I(H)\gg_C1`$ under the lower bound for $`H`$ just proved. At width $`k`$ the partitions agree, so adding the remaining independent bits gives $`h\ge E_k/n\gg_C1/(1+H)`$. Also $`\log2-I(H)\ll(1+H)e^{-2H}`$, by the binary entropy formula at probability $`(1-\sqrt{1-e^{-2H}})/2`$. The partitions at $`w`$ agree as well, giving $`\log2-E_w/w\le\log2-I(H)\ll_C e^{-c_C/h}`$. The bounds for small $`n`$ follow by enlarging the constants. A colliding prefix satisfies $`w\log2-E_w\ge\log2`$, since its largest fiber contains at least two words. This proves the exact distinctness consequence, and $`E_w\le\log Y_w`$ gives the support criterion. [Finite native peak bound and the Gram ratios](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)
