# Binary growth from one projective image of a fractional power

For a prime $`p`$ put $`n=\lceil\log_2 p\rceil`$. Let $`Y(x)`$ be the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ and $`K(x)`$ the inverse probability that two independent fair binary words have the same sum. Thus $`Y(x)\ge K(x)`$. Take $`x,y\in\mathbb F_p^\times`$ with $`x^a=y^b`$ for positive integers $`a,b`$.

**For every integer shift $`|t|\ge3`$ in a prescribed subpower window, $`K(x)K(y+t)\ge p^{1-o(1)}`$ on density-one primes.** Both $`a`$ and $`b`$ may also range over any prescribed subpower window. Thus at least one original binary list has $`p^{1/2-o(1)}`$ distinct endpoints. If $`Y(x)=p^{o(1)}`$, every tested fractional power has nearly full inverse collision probability at all these translates. One repeated unordered pair sum of powers at $`y+3`$, with all four exponents in a prescribed subpower window, already forces $`K(x)\ge p^{1-o(1)}`$ there. These results are uniform in the two multipliers and apply to $`y=x`$. Prime density is relative to the primes.

There is also a positive growth result for generic rational fractional-linear maps, including a single translate $`y+1`$ or $`y-1`$. It allows either one sparse relation or a fixed deficit in $`K`$ at the image. Its input from the original word is the order condition $`\mathop{\mathrm{ord}}_p(x)\ge n`$. [Earlier sparse test on the fractional power itself](one-sparse-collision-at-a-fractional-power-forces-ordinary-binary-growth.md)

## A product bound from two fair words

For $`a,b\le p^\kappa`$, $`3\le |t|\le p^\eta`$ and $`3\kappa+\eta<1`$, the product bound is $`K(x)K(y+t)\ge p^{1-3\kappa-\eta-o(1)}`$. Prescribed subpower factors may multiply the three caps. More generally use any rational map $`f(T)=(AT+B)/(CT+D)`$ in integer coordinates, invertible modulo $`p`$ and defined at $`y`$, satisfying

~~~math
                       |B|-|A|\ge2(|C|+|D|)>0.
~~~

For coefficient magnitudes at most $`p^\eta`$ the product $`K(x)K(f(y))`$ has the same bound with $`4\eta`$ in place of $`\eta`$, when $`3\kappa+4\eta<1`$.

Choose two independent pairs of fair words of length $`n`$ and let $`U,W`$ be the respective difference polynomials. Condition first on both being nonzero. Every complex root of $`W`$ has modulus strictly less than two, by domination of the leading monomial at each radius at least two. Write $`s=\deg W`$ and form $`V(T)=(CT+D)^sW(f(T))`$. It has no algebraic unit root. At least one conjugate $`z`$ of a unit satisfies $`|z|\le1`$, where the coefficient inequality gives $`|f(z)|\ge2`$ if finite. At a pole the homogenized value is nonzero by invertibility and the nonzero leading coefficient of $`W`$. This applies in particular to $`f(T)=T+t`$ for $`|t|\ge3`$.

The resultant $`J(X)=\mathop{\mathrm{Res}}_T(V(T),T^b-X^a)`$ has no unit roots either, since a root with $`\alpha^a=\beta^b`$ is a unit exactly when $`\beta`$ is. It has degree at most $`as`$ and $`M(J)=M(V)^b`$, where $`M`$ includes the leading coefficient. These facts follow by multiplying the linear factors over the roots of $`V`$ and also hold for a nonzero constant $`V`$. Remove the initial monomial from $`U`$ to get $`U_0`$. Its end coefficients are $`\pm1`$, so all its roots are units. The nonzero resultant of $`J,U_0`$ has absolute logarithm at most

~~~math
 a s\log n+n b\left(\log n+s\log(2\max(|A|,|B|,|C|,|D|))\right).
~~~

This follows by multiplying $`|U_0(\alpha)|\le n\max(1,|\alpha|)^{n-1}`$ over the roots of $`J`$, and using $`M(V)\le\|V\|_1`$. A nonzero constant difference has magnitude one and cannot cause a modular collision. When both word pairs collide at the two given readings, the prime divides the resultant. These implications allow $`f(y)=0`$ since the target test $`W`$ was kept untrimmed.

On a dyad $`X<p\le2X`$ with $`X`$ a power of two, the sum of these log bounds over maps and exponents is $`X^{v+o(1)}`$ for every pair of nonzero difference polynomials, where $`v=3\kappa+4\eta`$ or $`3\kappa+\eta`$ for translates. Thus the expected number of primes admitting any simultaneous pair of nonidentical collisions is at most $`X^{v+o(1)}/\log X`$. At each prime the probability of this union majorizes $`(K(x)^{-1}-2^{-n})(K(f(y))^{-1}-2^{-n})`$ for every permitted pair of readings, by independence. Markov's inequality bounds all these products by $`X^{-1+v+o(1)}`$ off a vanishing fraction of dyadic primes. One can choose the error exponent tending to zero sufficiently slowly to dominate the deterministic subpower factors. Restoring identical word pairs adds at most $`2\cdot 2^{-n}`$, proving the claim.

## One relation at an integer translate

Fix an integer $`w\ge2`$. Suppose $`|t|\ge w+1`$ and $`W(y+t)=0`$ for a nonzero integer polynomial of coefficient one-norm at most $`w`$. At a nonzero reading, remove the initial monomial and let $`s`$ be the resulting span. At a zero reading take $`W(T)=T`$ and $`s=1`$. We consider $`p>w`$, so a nonzero constant cannot pass the test. Allow $`a,b\le p^\kappa`$, $`s\le p^\theta`$ and $`|t|\le p^\eta`$, each bound also allowing a prescribed factor $`p^{o(1)}`$. If $`v=3\kappa+w\theta+\eta<1`$, then uniformly on density-one primes

~~~math
                         K(x)\ge p^{1-v-o(1)}.
~~~

At **every** prime and for every integer $`1\le l\le n`$ with

~~~math
 a s\log l+(l-1)b\big(\log w+s\log(1+|t|)\big)<\log p,
~~~

all $`2^l`$ binary words in the first $`l`$ powers of $`x`$ are distinct. This gives an explicit positive exponential rate for bounded $`b,s,|t|`$ even as $`a=o(n/\log n)`$ grows.

Indeed every root of $`W`$ has modulus at most $`w-1`$. For a root of modulus at least one this follows by bounding the leading term by the sum of the remaining terms and dividing by the next lower power. Hence every root $`\beta`$ of $`V(T)=W(T+t)`$ has $`|\beta|\ge2`$. Form the integer polynomial

~~~math
                      J(X)=\mathop{\mathrm{Res}}_T(V(T),T^b-X^a).
~~~

It has degree $`as`$, reduces to zero at $`x`$ modulo $`p`$, and every complex root has modulus at least $`2^{b/a}>1`$. Thus none is an algebraic unit, since a unit has the product of its conjugate moduli equal to one. If $`M`$ denotes Mahler measure including the leading coefficient, the product over the roots of $`V`$ gives $`M(J)=M(V)^b\le[w(1+|t|)^s]^b`$. Any nonzero binary difference of length $`l`$ has only unit roots after removing its initial monomial, since its two end coefficients are $`\pm1`$. The absolute log resultant bound for the trimmed difference $`D`$ is

~~~math
  \log|\mathop{\mathrm{Res}}(J,D)|\le(\deg J)\log\|D\|_1+(\deg D)\log M(J).
~~~

The resultant is a nonzero integer. A modular collision at nonzero $`x`$ forces divisibility by $`p`$. This proves the every-prime bound.

For the density statement take a dyad $`X<p\le2X`$ with $`X`$ a power of two, so $`n`$ is constant there. There are $`X^{(w-1)\theta+o(1)}`$ trimmed tests, since at most $`w-1`$ positive exponents are free. Summing the displayed norm bound at $`l=n`$ over all tests, $`a,b`$ and shifts costs $`X^{v+o(1)}`$ in total log per nonzero difference. Hence the expected number of primes supporting any such accidental collision for a fair pair of words, excluding identical words, is at most $`X^{v+o(1)}/\log X`$. At each prime this union bounds the excess fair collision probability for every qualifying multiplier. Deleting a vanishing fraction of dyadic primes by Markov gives a uniform excess at most $`X^{-1+v+o(1)}`$, choosing the vanishing exponent to dominate the catalogue errors. Identical words contribute $`2^{-n}\le1/p`$.

A difference of distinct unordered pair sums has norm at most four, and its complex roots have modulus at most two, even with repeated indices. After cancellation, if all coefficients have magnitude at most one, leading-term domination suffices. A doubled leading term dominates above radius one. For degree $`k`$ and a doubled term at or below $`k-2`$, the sum of the lower term magnitudes at radius $`r>2`$ is bounded by $`r^{k-1}+2r^{k-2}<r^k`$. The remaining case, up to sign, is $`T^k-2T^{k-1}+T^i`$ with $`i<k-1`$. Dividing by $`T^i(T-1)`$ gives $`T^{k-1-i}-\sum_{j=0}^{k-2-i}T^j`$, which has no root of modulus at least two. Finally $`2`$ itself cannot be a root because the sum of two powers of two determines their unordered pair, including a repeated power. Consequently every root of $`W(T+3)`$ lies **strictly** outside the unit disk, and the same argument proves the sparse assertion at $`t=3`$. It also works for every $`|t|\ge4`$.

## Which projective maps preserve reciprocal radial distributions

Write $`f(T)=(AT+B)/(CT+D)`$ in primitive integer coordinates, with nonzero determinant. Put

~~~math
 \rho(f)=\frac{|A^2+C^2-B^2-D^2|+\big||AC|-|BD|\big|}
                   {A^2+B^2+C^2+D^2}.
~~~

For each $`\delta>0`$ and $`H_0<\infty`$ there is a uniform bound on the degree of every nonzero algebraic number $`\beta`$ such that some positive power of $`\beta`$ is conjugate to its inverse, $`f(\beta)`$ is finite and nonzero, $`\log M(f(\beta))\le H_0`$, and $`\rho(f)\ge\delta`$. This includes varying maps of arbitrarily large height. For a fixed map the coefficient condition just excludes $`\{|A|,|C|\}=\{|B|,|D|\}`$ as multisets. Every integral translate $`f(T)=T+t`$ with $`t\ne0`$ has $`\rho(f)\ge1/3`$.

To prove the degree bound, suppose the degrees tend to infinity. The images $`r=f(\beta)`$ have the same degrees and their absolute logarithmic heights tend to zero, so their conjugates approach Haar measure on the unit circle. Normalize each real coefficient vector to Euclidean norm one and pass to a convergent subsequence. Write $`A,B,C,D`$ for its limit. Away from the possible common zero of $`Dz-B,A-Cz`$ the inverse maps converge locally uniformly in the sphere to their limiting quotient. Any such exceptional point has Haar mass zero, so the limiting law of the squared conjugate moduli of $`\beta`$, on the compact interval $`[0,\infty]`$, is that of

~~~math
 R(u)=\frac{D^2+B^2-2BDu}{A^2+C^2-2ACu},\qquad u=\cos(2\pi U),\quad U\text{ uniform on }[0,1].
~~~

For each source the actual radial law is invariant under inversion. Indeed the uniformly counted conjugates of $`\beta^b`$ have this symmetry for any power witnessing reciprocity, and taking the positive $`b`$th root preserves it. The limiting law inherits the symmetry as inversion is continuous on the compactified interval. An identically zero or infinite limiting quotient lacks this symmetry. For the other limits, $`R`$ is monotone on $`(-1,1)`$, including the constant case. The functions $`R(u)`$ and $`1/R(-u)`$ have the same monotonicity and distribution for the continuous arcsine law with full interval support. Their quantiles therefore give $`R(u)R(-u)=1`$. Comparing constant and quadratic coefficients yields $`A^2+C^2=B^2+D^2`$ and $`|AC|=|BD|`$, contradicting $`\rho\ge\delta`$. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

## Applying the degree bound in the prime field

Require $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $`\rho(f)\ge\delta>0`$. Use maps that are invertible modulo $`p`$ with $`f(y)`$ defined, bound their coefficient magnitudes by $`p^\eta`$, and retain $`a,b\le p^\kappa`$. Prescribed subpower factors in these caps are allowed. On density-one primes either of the following hypotheses implies $`Y(x)>p^{c}`$ for some $`c>0`$ depending only on the fixed parameters.

* One nonzero sparse test at $`f(y)`$ has norm at most $`w`$ and span at most $`p^\theta`$, with the same trimming convention, and $`4\eta+3\kappa+w\theta<1`$.
* The inverse fair collision probability satisfies $`K(f(y))\le p^{1-\epsilon}`$ for fixed $`0<\epsilon<1`$ and $`4\eta+3\kappa<\epsilon`$.

In both cases there is a fixed $`B_0`$ such that $`b/\gcd(a,b)>B_0`$ gives the stronger conclusion $`Y(x)>p^{3/8}`$. For translations alone, replace $`4\eta`$ in either budget by $`\eta`$, since there is only one parameter to count.

Indeed if $`Y(x)\le p^{3/8}`$, the density-one inverse estimate gives a reciprocal nontorsion algebraic unit label $`\alpha`$ reducing to $`x`$, of degree $`d\le n`$ and log measure $`H(\alpha)=\log M(\alpha)<\log(13/10)`$. The possible minimal polynomials on the dyad form a catalogue of size $`X^{o(1)}`$. Along any sequence with $`(\log Y(x))/n\to0`$ one may moreover choose $`H(\alpha)\to0`$. [Catalogue and explicit reciprocity threshold](the-shortest-bilinear-relation-between-two-slow-prime-multipliers.md#applying-the-finite-calculation-at-primes) · [Small-support inverse estimate](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Put $`L(Z)=\prod_{\alpha'}(Z^b-(\alpha')^a)`$ over the conjugates of a label. This monic polynomial has degree $`bd`$, log measure $`aH(\alpha)`$ and vanishes at $`y`$ modulo $`p`$. For an integer test $`W`$ of degree $`s`$ put $`V(Z)=(CZ+D)^s W(f(Z))`$. Its degree is at most $`s`$ and $`\|V\|_1\le\|W\|_1(2\max(|A|,|B|,|C|,|D|))^s`$. Summed over the distinct irreducible factors $`S`$ of $`L`$ not dividing $`V`$, the log absolute resultants are at most $`bd\log\|V\|_1+saH(\alpha)`$. In the sparse test, summing over all labels, maps, exponents and tests costs $`X^{4\eta+3\kappa+w\theta+o(1)}`$. After deleting the prime divisors of the nonzero resultants, every factor of $`L`$ reducing to zero at $`y`$ divides the qualifying native test. Each root $`\beta`$ of such a factor is a nontorsion unit with $`\beta^b=(\alpha')^a`$ for a conjugate $`\alpha'`$. It cannot be a zero or pole of the rational map, since these are rational numbers or infinity. Hence the native image has $`H(f(\beta))\le\log w`$. A zero modular reading with the test $`W(T)=T`$ is thereby excluded on these retained primes.

For the fair test average the same resultant bound with $`s<n`$ and $`\|W\|_1\le n`$ over nonidentical binary words. The total log per word is $`X^{4\eta+3\kappa+o(1)}`$. Markov as in the translation argument gives a uniform additive collision error $`o(p^{-1+\epsilon})`$ for comparison with any chosen native factor reducing to zero at $`y`$. Thus the native collision probability at its image exceeds $`p^{-1+\epsilon}/2`$. It exceeds $`2^{-n}`$ eventually, so the nonzero image is an algebraic unit. The native bound $`2^{-n}(\sum_{j\in\mathbb Z} 2^{-M(f(\beta))^2j^2})^n`$ forces $`H(f(\beta))\le H_0(\epsilon)`$. [Gaussian bound for fair binary words](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

In both tests some power of $`\beta`$ is reciprocal because $`\alpha'`$ is. The projective degree bound gives $`\deg\beta\le D_0`$. Write $`K_0=\mathbb Q((\alpha')^a)`$. The relative norm $`\nu=N_{\mathbb Q(\alpha')/K_0}(\alpha')`$ is a unit of degree at most $`D_0`$ with $`H(\nu)\le H(\alpha')`$. Its $`a`$th power is a nonzero power of $`(\alpha')^a`$, so it is nontorsion. In bounded degree all nontorsion units have log measure bounded below by a positive constant, by finiteness in bounded coefficient boxes. This excludes every sequence with $`H(\alpha')\to0`$ and proves the positive exponent.

Finally the common-power norm lemma supplies a nontorsion unit $`\lambda\in K_0`$ of degree $`m\le D_0`$ with $`m H(\lambda)\le(\deg\beta)H(\alpha')\gcd(a,b)/b`$. The same bounded-degree lower bound and $`H(\alpha')<\log(13/10)`$ bound $`b/\gcd(a,b)`$ at the $`p^{3/8}`$ source threshold. This argument imposes no lower bound on the numerator of the fractional power. The original growth problem still allows multipliers without either image witness. [Common-power norm lemma, inequality (1)](one-sparse-collision-at-a-fractional-power-forces-ordinary-binary-growth.md#a-small-unit-in-the-common-power-field)
