# The number of expanding conjugates and the growth above a fifth-power row

For a nontorsion algebraic unit $`\alpha`$ let $`Y_n(\alpha)`$ count the distinct values of sums of subsets of $`1,\alpha,\ldots,\alpha^{n-1}`$. Suppose $`\beta=\alpha^5`$ is reciprocal, meaning its set of conjugates is invariant under inversion. Write $`d=\deg\beta`$, let $`r`$ be the number of conjugates of $`\beta`$ outside the unit circle, and put $`\theta=2r/d`$. Thus $`1-\theta`$ is the fraction of its conjugates on the unit circle. Define

~~~math
 j=\lfloor n/5\rfloor,\qquad K=Y_j(\beta),\qquad
 b=j\ln2-\ln K,\qquad A=\ln(Y_n(\alpha)/K),\qquad
 v=\ln(n/(1+b)).
~~~

All the bounds below hold along sequences with $`n\to\infty`$ and $`b=o(n)`$, allowing the algebraic unit to vary. Write $`T=M(\beta)`$ for its Mahler measure and $`D=[\mathbb Q(T):\mathbb Q]`$. For $`0\lt t\lt 1`$ set $`f(t)=-t\ln t-(1-t)\ln(1-t)+t\ln2`$ and extend it continuously to the endpoints.

* If $`1-\theta\ge\delta`$ for some fixed $`0\lt \delta\lt 1`$, then
  ~~~math
   \liminf\frac{A}{v\ln v}\ \ge\ \frac{\delta}{f(1-\delta)} .
   \tag{1}
  ~~~
  If $`\theta\to0`$, then $`A/(v\ln v)\to\infty`$.
* If $`r\le R`$ for a fixed positive integer $`R`$, then
  ~~~math
   \liminf\frac{A}{v^{1+1/R}}\ \ge \frac12\left(\frac{R!}{\ln2}\right)^{1/R}.
   \tag{2}
  ~~~
* If $`D\le(C+o(1))d`$ for a fixed $`C>0`$ and $`\liminf(1-\theta)\ge\delta>0`$, then $`\liminf A/v^2\ge\delta/(2C\ln4)`$. If $`r=o(d)`$ the bound improves to $`1/(2C\ln2)`$. In particular one gets the Salem constant for any such family with $`T\in\mathbb Q(\beta)`$ and $`r=o(d)`$.

## The measure field and the neutral coordinates

It suffices throughout to consider subsequences with $`A=O(v^2)`$, since $`v\to\infty`$ and all the normalizing functions are $`O(v^2)`$. At these widths the wide-digit estimate gives $`d=O(v^2)`$ and

~~~math
        |2-T|\le \exp(-v+O(\ln(2v))).
~~~

Here the real number $`T`$ is an algebraic unit. Up to a fixed sign it is the product of the $`r`$ exterior conjugates, since those off the real axis come in complex conjugate pairs. In particular $`T\ne2`$, so $`d\to\infty`$ by bounded degree and bounded Mahler measure. [Wide-digit estimate and its finite-width proof](the-support-gain-from-wide-digit-sums-on-a-fifth-power-row.md)

A conjugate of this product chooses $`r`$ of the $`d/2`$ unordered inverse pairs of roots and exactly one member of each chosen pair. Indeed automorphisms preserve inversion and distinctness. Every conjugate $`T'`$ then has $`1/T\le|T'|\le T`$ by bounding the subset product and its inverse. Consequently

~~~math
 D\le2^r\binom{d/2}{r}
      \le \exp\big((d/2) f(\theta)\big),\qquad
 1\le |N_{\mathbb Q(T)/\mathbb Q}(2-T)|
      \le |2-T|(2+T)^{D-1}.
 \tag{3}
~~~

The binomial bound follows by taking the term with $`r`$ successes in the binomial expansion with success probability $`\theta`$, with endpoints understood by continuity. The norm bound gives $`D\ge(1-o(1))v/\ln4`$.

If $`r=o(d)`$, this last constant improves to $`D\ge(1-o(1))v/\ln2`$. In fact the absolute logarithmic Weil height satisfies $`h(T)\le r h(\beta)=r\ln T/d=o(1)`$. Bilu's theorem applied to the nontorsion numbers $`T`$ gives angular equidistribution of their conjugates. The hypotheses hold because $`D\to\infty`$ and the only proper algebraic subgroups of the one-dimensional torus are finite. The Haar mean of the bounded continuous function $`z\mapsto\ln|2-z/|z||`$ is $`\ln2`$ by the mean-value property. Moreover, uniformly for $`1/T\le|z|\le T`$ with $`T\to2`$,

~~~math
 \ln|2-z|\le \ln|2-z/|z||+O(|\ln|z||).
~~~

This follows by the triangle inequality and $`|2-z/|z||\ge1`$. Since $`T`$ is a unit, the mean of $`|\ln|T'||`$ is exactly $`2h(T)`$. Bound all terms in the logarithmic norm apart from the distinguished factor $`\ln|2-T|`$ by the preceding inequality. Omitting that one term of the angular test changes its mean by $`O(1/D)`$. The upper bound for the norm becomes $`\ln|2-T|+D(\ln2+o(1))`$, proving the improvement. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

For the geometric lower bound, (3) and (4) of the neutral-coordinate packing estimate retain $`s\ge d-2r-o(d)`$ separated unit-circle conjugates. Indeed $`d=O(v^2)=O((\ln n)^2)`$ and $`T=O(1)`$ imply that the separation loss is $`O(d\ln(2d)/\ln n)=o(d)`$. Whenever $`d-2r`$ is a positive fraction of $`d`$, these coordinates give

~~~math
 A\ \ge\ s\left(\frac12\ln\frac{j}{b+\ln(4s)}
                        -\ln(16s)\right)-\ln2
     \ \ge\ (d-2r-o(d))\big(v/2-O(\ln(2v))\big)-\ln2 .
 \tag{4}
~~~

For the last step use $`j\asymp n`$, $`b+\ln(4s)\le(1+b)(1+\ln(4s))`$ and $`\ln s=O(\ln(2v))`$. The packing hypotheses $`j>d^2`$ and $`4s\le\sqrt j`$ hold eventually. [Separation and packing, equations (3) and (4)](neutral-conjugates-and-the-deficit-of-a-fifth-power-row-at-a-salem-number.md#separating-sums-in-the-unit-circle-coordinates)

Taking logarithms in the lower and upper bounds on $`D`$ gives $`(d/2)f(\theta)\ge\ln v-O(1)`$. On any subsequence with $`\theta`$ converging to a limit in $`(0,1)`$, (4) therefore gives $`\liminf A/(v\ln v)\ge(1-\lim\theta)/f(\lim\theta)`$. This bound tends to infinity as the limit tends to zero, and if $`\theta\to0`$ the very same inequalities give divergence. The function $`(1-t)/f(t)`$ decreases on $`(0,1)`$ since $`f(t)+(1-t)f'(t)=\ln(2/t)>0`$. This proves (1). If $`r\le R`$, the pair-count in (3) gives $`D\le(1+o(1))d^R/R!`$ as $`d\to\infty`$. Combining the improved norm bound with (4) proves (2). The bounds for $`D\le(C+o(1))d`$ follow directly by substituting the respective lower bounds for $`d`$ in (4).

## How many conjugates can be close to the circle without lying on it

For every reciprocal nontorsion unit $`\beta`$ there is a simultaneous bound on the distances of all its exterior conjugates from the circle,

~~~math
 \sum_{|z|>1}\ln^+\frac{1}{d(1-|z|^{-2})}
          \le \frac d2\ln d+(d-1)\ln T .
 \tag{5}
~~~

For each such root, $`w=1/\bar z`$ is a distinct interior conjugate at the same angle. These pairs are disjoint. In the Vandermonde matrix of the conjugates, subtract the row at $`w`$ from the row at $`z`$ whenever $`d(1-|z|^{-2})\lt 1`$. The difference at power $`h`$ is $`z^h(1-|z|^{-2h})`$, of modulus at most $`|z|^{d-1}d(1-|z|^{-2})`$ for $`0\le h\lt d`$. The other rows have norm at most $`\sqrt d\max(1,|z|^{d-1})`$. Hadamard's inequality and the nonzero integral discriminant give (5).

In particular, for each fixed $`t>0`$, the number of off-circle roots satisfying $`|\ln|z||\le n^{-t}`$ is $`o(d)`$ on sequences with $`A=O(v^2)`$. Indeed each such exterior root contributes at least $`t\ln n-\ln(2d)`$ to the left of (5), and there is exactly one interior partner per exterior root. Use $`d=O((\ln n)^2)`$ and $`T=O(1)`$. Thus a positive fraction in this shrinking annulus already gives the same lower asymptotic fraction of roots lying exactly on the circle.

## What a prime-field exception forces

At an odd prime $`p`$ take $`n=\lceil\log_2p\rceil`$ and an $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Use the same $`Y_j`$ for ordinary subset sums in this field. Take the superpolynomial threshold

~~~math
      L_n=\left\lceil \exp\big((\ln n)\sqrt{\ln\ln n}\big)\right\rceil
~~~

for $`n`$ sufficiently large. On the density-one set of the faithful endpoint sieve, suppose $`Y_n(x)^5/Y_{5n}(x)\lt L_n`$. For every faithful source $`\alpha`$ of this word we have $`K=Y_j(x^5)`$ and $`Y_n(\alpha)=Y_n(x)`$, since the stride-five sites belong to the original word. The inequality $`Y_{5n}(x)\le p`$ yields

~~~math
        A\le b+\tfrac15\ln L_n+\ln2 .
~~~

If the source has reciprocal $`\beta`$ with neutral fraction at least $`\delta`$, the same lower bound (1) therefore holds with $`A/(v\ln v)`$ replaced by $`b/((\ln n)\ln\ln n)`$. If $`r\le R`$, (2) holds with $`A/v^{1+1/R}`$ replaced by $`b/(\ln n)^{1+1/R}`$. For each claim it suffices to take subsequences where its normalized deficit stays bounded. Then $`b`$ is polylogarithmic in $`n`$, $`v\sim\ln n`$, and the chosen $`\ln L_n`$ is little-oh of the corresponding normalizer. The five-block criterion admits this choice of $`L_n`$. [Faithful sources and superpolynomial thresholds](the-rate-of-the-ratio-of-two-consecutive-block-subset-counts.md)

For the larger threshold $`L_n=\lceil\exp((\ln(2n))^2)\rceil`$ one must subtract $`1/5`$ from a square-log constant. For instance if $`r=o(d)`$ and $`T\in\mathbb Q(\beta)`$, then every sequence of such exceptions has $`\liminf b/(\ln n)^2\ge1/(2\ln2)-1/5`$. This includes the case of a single exterior nonreal conjugate pair when both members belong to the same conjugate of the degree-$`d`$ field, because then their product $`T`$ has degree at most $`d`$. The general conclusions constrain exceptions having many neutral roots or low measure-field degree. Sources with few neutral roots and fifth rows with sufficiently large deficits can still occur in the reduction. A uniform exponential lower bound for the original words remains open.
