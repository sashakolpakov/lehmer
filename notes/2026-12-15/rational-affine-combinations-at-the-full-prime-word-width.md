# Binary sums at rational affine combinations of two multipliers

At an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$. Write $`Y_p(x)`$ for the number of sums of subsets of $`1,x,\ldots,x^{n-1}`$ in the prime field, and $`C_p(x)`$ for the probability that two independent fair binary words have equal sums. Thus $`Y_p(x)\ge1/C_p(x)`$. Call a multiplier eligible when its multiplicative order is at least $`n`$.

Let $`B=B(p)\ge2`$, with $`B\le p^{1/2}`$, be a prescribed height bound. On a set of primes of relative density one the following holds for **every pair** of eligible $`x,y`$ satisfying

~~~math
         Y_p(x),Y_p(y)\le p^{3/8},\qquad y\ne x,-x .
~~~

For a reduced fraction $`a/b`$ with $`2\le b\le B`$, $`|a|\le B`$, let $`z_{a/b}=x+(a/b)(y-x)`$. The fraction can be outside the real interval $`[0,1]`$. Uniformly over these pairs and fractions,

~~~math
 C_p(z_{a/b})\ \le\ 2^{-n}+B^2 p^{-1+o(1)} .                  \tag{1}
~~~

In particular **all** these multipliers have $`p^{1-o(1)}`$ binary endpoints at any prescribed $`B=p^{o(1)}`$. At $`B=p^{\theta}`$ with fixed $`0<\theta<1/2`$, every such output has at least $`p^{1-2\theta-o(1)}`$ endpoints. Even at $`B=\lfloor\sqrt p\rfloor`$ all but a $`p^{-\epsilon+o(1)}`$ fraction of the fractions give at least $`p^{1-\epsilon}`$ endpoints for every fixed $`\epsilon>0`$. Fractions are counted as rational numbers, so different fractions inducing the same residue are counted separately. The proof extends the shorter-word affine-combination test to nonintegral rational coefficients and the original word width. [Shorter-word theorem for integer coefficients](../2026-12-13/dissociated-affine-combinations-of-two-failing-multipliers-at-the-same-prime.md)

There is a separate consequence for **one original multiplier**. Fix $`\theta,\sigma\ge0`$ with $`2\theta+3\sigma<1`$. On density-one primes, let $`x`$ be eligible. If some three distinct powers among $`1,x,\ldots,x^T`$ have a difference ratio of rational height at most $`p^\theta`$, then $`Y_p(x)>p^{3/8}`$. Here $`T=p^{\sigma+o(1)}`$ may be prescribed, so the result includes $`T=n`$ at $`\sigma=0`$. The difference ratio of an ordered triple $`u,v,w`$ is $`(w-u)/(v-u)`$ and its rational height is the minimum of $`\max(|a|,b)`$ over all reduced representatives $`a/b`$ in the field with $`b>0`$. In particular three distinct powers in any translate of any dilation of an integer interval of length at most $`p^\theta`$ suffice. Both the interval and its nonzero dilation may be chosen after seeing the powers.

## A denominator obstruction over the integers

Use the full-width inverse theorem at the exponent $`3/8`$. On a set of primes of density one, every eligible input with at most $`p^{3/8}`$ endpoints has a nontorsion monic irreducible unit label $`P`$ of degree at most $`n`$ with $`M(P)<13/10`$. On $`X<p<2X`$, $`X=2^h`$, the number of possible roots of all these polynomials in characteristic zero is $`X^{o(1)}`$. The reciprocal conclusion follows from Smyth's bound at the plastic number. Every such root has degree at least four. Indeed an irreducible reciprocal polynomial of odd degree would have a root $`1`$ or $`-1`$. A quadratic reciprocal unit outside the unit circle and its inverse have real trace an integer of absolute value at least three, so its measure exceeds $`13/10`$. [Catalogue and explicit measure bound](the-shortest-bilinear-relation-between-two-slow-prime-multipliers.md#applying-the-finite-calculation-at-primes)

Choose roots $`\alpha,\beta`$ mapping to $`x,y`$ respectively at one common place of the splitting field above $`p`$. This is possible by reducing the complete monic factorizations at that place. The unit $`\gamma=\beta/\alpha`$ is not rational since $`y\ne\pm x`$. Put $`D=[\mathbb Q(\gamma):\mathbb Q]\ge2`$ and use absolute logarithmic height. Then

~~~math
          h(\gamma)\le h(\alpha)+h(\beta)
                 < \tfrac12\log(13/10).
~~~

Suppose $`\xi=\alpha+(a/b)(\beta-\alpha)`$ were an algebraic integer. Division by the unit $`\alpha`$ shows that $`a(\gamma-1)/b`$ is integral. Bézout's identity gives $`\eta=(\gamma-1)/b\in\mathcal O_{\mathbb Q(\gamma)}`$. This element generates the same field as $`\gamma`$. Their polynomial discriminants satisfy $`|\mathop{\mathrm{disc}}(\gamma)|=b^{D(D-1)}|\mathop{\mathrm{disc}}(\eta)|`$, where the second factor is at least the absolute field discriminant. Hadamard's inequality on the rows of the conjugate Vandermonde, with row norms at most $`\sqrt D\max(1,|\gamma_j|)^{D-1}`$, now gives

~~~math
 b\le \left(\frac{D^D}{|\mathop{\mathrm{disc}}\mathbb Q(\gamma)|}\right)^{1/(D(D-1))}
         \exp(2h(\gamma)) <2 .
~~~

For the strict bound, the first factor is at most $`5^{1/4}<3/2`$ when $`D\ge5`$, since $`D^{1/(D-1)}`$ decreases. In degrees two, three and four the field discriminant has absolute value at least three by Minkowski's discriminant bound. The first factor is then at most $`3/2`$ in each case. The exponential is smaller than $`13/10`$. This contradicts the assumed denominator $`b\ge2`$. [Minkowski's discriminant bound](https://math.mit.edu/classes/18.785/2021fa/LectureNotes14.pdf)

It follows that every nonzero difference of distinct binary words has nonzero value at $`\xi`$. After removing an initial monomial and choosing a sign, such a word difference is monic with unit constant coefficient. Its roots and zero are all algebraic integers.

## An averaged estimate for the collision probabilities

Retain the labels just constructed. To deal with an arbitrary prescribed $`B(p)`$, prove the estimate simultaneously for every power-of-two height $`2\le B\le 2\sqrt{2X}`$, and round up. For each ordered pair $`\alpha,\beta`$ from the catalogue with $`\gamma\notin\mathbb Q`$ and each fraction under consideration, the degree of $`K=\mathbb Q(\alpha,\beta)`$ is at most $`n^2`$. Fix two distinct words and let $`W`$ be their nonzero difference. The nonzero algebraic integer $`b^{n-1}W(\xi)`$ has absolute norm whose logarithm is at most

~~~math
   n^2\left(\log n+n\log(4B) + n\log(13/10)\right).
~~~

Indeed every conjugate of either label has modulus at most $`13/10`$, and $`|b-a|+|a|\le3B`$. Homogenize each term of $`W`$ to degree $`n-1`$ in $`b`$ and $`(b-a)\alpha+a\beta`$. Any prime of the dyad where the two words agree at a reduction of $`\xi`$ divides this norm, since $`b<p`$. Thus the total number of such primes is $`(\log X)^{O(1)}`$, uniformly for all the indicated pairs, fractions and words.

Now average over the two independent uniform words, excluding the identical pairs. For each pair of labels and fraction this bounds the sum over primes of the probability of a collision at **any** reduction of $`\xi`$ by $`(\log X)^{O(1)}`$. For each prime and fraction this probability bounds the off-diagonal collision probability at each individual reduction. Sum over the $`X^{o(1)}`$ pairs and $`O(B^2)`$ fractions. Markov's inequality, with a power of $`\log X`$ to cover the dyadic height choices, leaves $`o(X/\log X)`$ exceptional primes. At the remaining primes, uniformly for each eligible input pair in the statement,

~~~math
       \sum_{a/b} \big(C_p(z_{a/b})-2^{-n}\big)
                  \le B^2 p^{-1+o(1)} .                               \tag{2}
~~~

The $`o(1)`$ is uniform since the size of the label catalogue is independent of $`B`$. Summing the excluded prime counts over dyads proves the density assertion. Nonnegativity yields (1). There are $`\gg B^2`$ reduced fractions in the box for large $`B`$, by the elementary coprime-pair estimate. For $`C_p(z)>p^{-1+\epsilon}`$ the excess over $`2^{-n}`$ is at least $`p^{-1+\epsilon}/2`$ eventually. Thus (2) proves the stated fraction bound. This argument uses genuinely distinct native endpoints in the numerator and allows collisions introduced by reduction.

## A rational ratio among three powers

Suppose $`Y_p(x)\le p^{3/8}`$, and use the reciprocal label $`\alpha`$. For distinct integers $`i,j,k`$ the native ratio

~~~math
             R=\frac{\alpha^k-\alpha^i}{\alpha^j-\alpha^i}
~~~

is nonzero. The field automorphism carrying $`\alpha`$ to its inverse carries $`R`$ to $`\alpha^{j-k}R`$. Nontorsion and $`j\ne k`$ show that $`R`$ cannot be rational. For any integers $`a,b`$ representing the supposed modular ratio, the polynomial $`b(X^k-X^i)-a(X^j-X^i)`$ therefore has nonzero value at $`\alpha`$. Remove the power of $`X`$ corresponding to the least exponent. The resulting polynomial has span at most $`T`$ and coefficient one-norm at most $`4p^\theta`$. Its norm at $`\alpha`$ has logarithm bounded by $`n\log(4p^\theta)+T\log(13/10)`$.

After the common shift there are $`O((T+1)^2)`$ choices of exponents, and there are $`O(p^{2\theta})`$ possible coefficient pairs. Over a whole dyad replace these bounds by their dyadic upper envelopes. Summing the log norm bounds over all these choices and the label catalogue costs $`X^{2\theta+3\sigma+o(1)}=o(X)`$. A prime witnessing even one modular relation costs at least $`\log X`$, leaving a density-zero exception. Any three distinct elements of an affine copy of an integer interval give a ratio of two differences of indices, which has the stated height. This proves the assertion at the original multiplier.

## Quadratic and cubic relations on the ratio

In the last theorem let $`1\le h\le3`$ and allow the residue ratio to satisfy **any nonzero integral polynomial** of degree at most $`h`$ and coefficient height at most $`p^\theta`$. The same conclusion $`Y_p(x)>p^{3/8}`$ holds if $`(h+1)\theta+3\sigma<1`$.

Indeed put $`s=[\mathbb Q(R):\mathbb Q]`$ for the native ratio. The element $`\alpha^{j-k}`$ is a quotient of distinct conjugates of $`R`$, so it has degree at most $`s(s-1)`$ by counting ordered pairs. The unit $`\nu=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^{j-k})}(\alpha)`$ has degree at most $`s(s-1)`$ and is nontorsion, since $`\nu^{j-k}`$ is a nonzero power of $`\alpha^{j-k}`$. If the relative degree is $`e`$, then $`h(\nu)=e h(\alpha)`$ and $`M(\nu)\le M(\alpha)`$. The published small-measure census excludes every degree at most six for nontorsion units of measure below $`13/10`$. Thus $`s>3`$. [Low-degree comparison and census reference](the-shortest-bilinear-relation-between-two-slow-prime-multipliers.md#applying-the-finite-calculation-at-primes) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

A polynomial $`Q`$ from the test cannot vanish at this native ratio. Homogenize $`Q`$ at the two differences. After a monomial shift, its degree is at most $`hT`$ and its one-norm is at most $`(h+1)2^h p^\theta`$. There are $`O_h(p^{(h+1)\theta})`$ polynomials and $`O((T+1)^2)`$ normalized triples. The same norm budget is now $`X^{(h+1)\theta+3\sigma+o(1)}`$. For any other fixed $`h`$ the conclusion still gives $`Y_p(x)>p^{\delta_h}`$ for some $`\delta_h>0`$. Otherwise pass to a sequence with $`(\log Y_p(x))/n\to0`$. The inverse theorem then gives a label with $`\log M(\alpha)\to0`$ as well. The units $`\nu`$ of degree at most $`h(h-1)`$ and measure at most $`13/10`$ form a fixed finite list by the elementary symmetric coefficient bounds. Their positive log measures have a positive lower bound, a contradiction. [Inverse theorem with a varying exponent](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

The cubic test has an explicit version at **every prime**. If $`T\le n`$ and the ratio of three distinct powers satisfies a nonzero integral polynomial of degree at most three and coefficient height at most $`1000`$, then $`Y_p(x)>e^{n/55}`$. For $`n\le255`$ the elementary bound $`Y_p(x)\ge n+1`$ suffices. Otherwise $`Y_p(x)\le e^{n/55}`$ gives a reciprocal unit label with $`d\le(\log p)/12`$ and $`H(\alpha)<0.019`$ by the all-prime inverse. The degree obstruction just proved applies. The nonzero native norm therefore has logarithm at most
$`((\log32000)/12)\log p+0.057n<\log p`$, using $`\log p>0.68n`$ at $`n\ge256`$. This contradicts divisibility by the prime. No averaging over primes or coefficients enters this statement. [All-prime inverse with the fixed constants](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts)

## Binary growth at a ratio of three powers of the same multiplier

Prescribe any $`U(p)=p^{o(1)}`$ with $`U(p)\ge1`$. There is a density-one prime set on which the following holds simultaneously. Take an eligible $`x`$ and any three distinct powers $`x^i,x^j,x^k`$ with $`0\le i,j,k\le U(p)`$. Write $`z=(x^k-x^i)/(x^j-x^i)`$, $`l=|j-k|`$ and $`g=(\log Y_p(x))/n`$.

* For every fixed $`c,\epsilon>0`$, if $`l\ge cn`$ and $`1/C_p(z)\le p^{1-\epsilon}`$, then $`Y_p(x)>p^{\delta(c,\epsilon)}`$ for some $`\delta(c,\epsilon)>0`$ at every sufficiently large retained prime.
* If $`V=n/l\to\infty`$ along a sequence with that same fixed deficit at $`z`$, then
  ~~~math
        g\ \ge\ \left(\frac{1}{32}-o(1)\right)
                \left(\frac{\log\log V}{\log V}\right)^3 .
  ~~~
* Consequently if $`g\to0`$, every such ratio with $`|j-k|\ge cn`$ simultaneously has $`1/C_p(z)=p^{1-o(1)}`$, and hence $`Y_p(z)=p^{1-o(1)}`$. This remains true when $`i`$ is very close to either of the other exponents.

It suffices to rule out a contrary sequence with $`g\to0`$. The inverse theorem at the original multiplier then provides a reciprocal nontorsion unit $`\alpha`$ of degree $`d\le n`$, with $`H(\alpha)=\log M(\alpha)\le(1+o(1))g`$. All such labels belong eventually to the same subpower census of bounded measure used above. Let $`R=(\alpha^k-\alpha^i)/(\alpha^j-\alpha^i)`$ at this lift. For two independent fair words we have uniformly on a density-one set of primes

~~~math
                    C_p(z)\le C_{\rm native}(R)+p^{-1+o(1)} .
~~~

Indeed, if the difference word $`W`$ of degree below $`n`$ is nonzero at $`R`$, clear its denominator with $`(\alpha^j-\alpha^i)^{n-1}`$. The resulting integer polynomial at $`\alpha`$ has degree at most $`(n-1)U(p)`$ and coefficient one-norm at most $`n2^{n-1}`$. Its nonzero norm has logarithm $`p^{o(1)}`$. Whenever the modular ratio exists, a new collision requires the prime to divide this norm. On a dyad there are only $`X^{o(1)}`$ triples and catalogue roots. Averaging over pairs of words, summing over those tests and applying Markov's inequality over primes yields the bound. A native collision here is a collision of the actual fair words at $`R`$.

If $`C_p(z)\ge p^{-1+\epsilon}`$, then $`C_{\rm native}(R)\ge p^{-1+\epsilon}/2`$ eventually. This exceeds $`2^{-n}`$, so $`R`$ is a root of a nonzero signed difference and is an algebraic unit. The native Gaussian bound $`C_{\rm native}(R)\le 2^{-n}\vartheta(M(R)^2\log2)^n`$, with $`\vartheta(s)=\sum_{v\in\mathbb Z}e^{-s v^2}\to1`$, shows that $`H(R)\ll_\epsilon1`$. [Gaussian estimate for the native collision probability](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

Set $`\beta=\alpha^{j-k}`$, $`t=\deg\beta`$, $`s=\deg R`$, $`e=d/t`$, and $`m=\deg\nu`$ for the relative norm $`\nu`$ above. Inversion gives $`\beta=\iota(R)/R`$, so $`t\le s(s-1)`$ and $`h(\beta)\le2H(R)/s`$. We have $`m\le t`$, $`h(\nu)=e h(\alpha)=e h(\beta)/l`$ and $`me\le d`$. They give

~~~math
 H(\nu)\le H(\alpha),\qquad
 \sqrt m\,H(\nu)\le\frac{2dH(R)}l\frac{\sqrt m}{s}
                         \le\frac{2dH(R)}l .
~~~

Voutier's height bound gives $`H(\nu)\gg 1/\log^3(3m)`$. Thus bounded $`n/l`$ bounds $`m`$ uniformly, impossible as $`H(\nu)\to0`$ among nontorsion units. If $`V\to\infty`$, then $`m\ll_\epsilon V^2\log^6(3V)`$, by eventual monotonicity of $`\sqrt m/\log^3(3m)`$. Along a sequence with $`g\to0`$, the degrees $`m`$ tend to infinity. Voutier's stronger inequality $`H(\nu)>(1/4)(\log\log m/\log m)^3`$ and the last upper bound on $`m`$ give the claimed asymptotic with constant $`1/32`$. Uniformity follows by choosing a violating sequence if necessary. [Voutier's explicit height theorem](https://arxiv.org/abs/1211.3110) · [Relative norm for a pair of power-related binary words](a-degree-bound-for-two-binary-words-related-by-a-growing-power.md)
