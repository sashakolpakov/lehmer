# The first coefficient of a modular form for cyclic subset collisions

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, $`a_j=x^j\bmod p`$ for $`0\le j<n`$, and $`Y_p(x)`$ the number of sums of subsets of this list in $`C_p`$. Write $`C_p(x)`$ for the probability that two independent fair binary words on the list have the same endpoint. Put $`m=2n`$, $`h=(a,-a)\in\mathbb F_p^m`$ and $`q=e^{2\pi iz}`$. Consider the series

~~~math
 F_x(q)=\sum_{\substack{v\in(2\mathbb Z+1)^m\\h\cdot v=0\bmod p}}
              q^{\|v\|^2}.
~~~

This is a holomorphic modular form of integral weight $`n`$. Its first nonzero coefficient, at $`q^{2n}`$, is exactly $`R_x=4^nC_p(x)`$. Its Eisenstein contribution at this coefficient is, uniformly in $`x`$ as $`p`$ tends to infinity,

~~~math
 E_x=\frac{4+o(1)}{p\sqrt{2\pi n}}
                  \left(\frac{\pi e}{2}\right)^n .
~~~

For any family of prime–multiplier pairs tending to infinity, a uniform positive exponential rate for the ordinary subset sums is **equivalent** to a strict saving in the exponent of this one cusp coefficient. Precisely, there is an $`\epsilon>0`$ with $`Y_p(x)\ge e^{\epsilon n}`$ eventually throughout the family if and only if there is an $`\eta>0`$ with

~~~math
                |R_x-E_x|\le 4^n e^{-\eta n}
~~~

eventually throughout the family. All the modular forms in this statement arise directly from the given residues. Their weights and levels vary. The Eisenstein estimate leaves the cusp coefficient for the actual geometric progression to be bounded.

## The coefficient and the subset count

Every odd vector has squared length at least $`m`$. Equality forces all coordinates to be $`\pm1`$. Writing the two halves as $`2u-1,2v-1`$ gives a bijection between this shell and pairs of binary words with the same sum, since two is invertible at $`p`$. The diagonal pairs guarantee $`R_x\ge2^n`$. To see modularity, expand the condition that all entries are odd by inclusion and exclusion on the coordinates that are even. Each term is the ordinary theta series of a full-rank integral sublattice of $`\mathbb Z^m`$ with norm form $`\|v\|^2`$, hence a holomorphic modular form of weight $`m/2`$. All terms have a common congruence level, since there are finitely many and each lattice contains $`2p\mathbb Z^m`$. [Lattice theta series and modularity, Elkies](https://swc-math.github.io/aws/2009/09ElkiesPD_Dec15.pdf)

Let $`b`$ be the maximum number of sites on which all subsets have distinct sums. Conditioning on the remaining bits bounds every atom of the fair word law by $`2^{-b}`$. Cauchy–Schwarz and the representative version of Sauer–Shelah give

~~~math
      1/Y_p(x)\le C_p(x)\le2^{-b},\qquad
      Y_p(x)\le\sum_{j=0}^b {n\choose j}.
~~~

For the last inequality take the lexicographically first representative of every endpoint. Any shattered set of coordinates is dissociated, since otherwise a representative realizing the larger of two equal-sum patterns there could be improved while leaving its other coordinates fixed. Thus positive normalized log support forces $`b/n`$ bounded away from zero. Conversely, an exponential upper bound for $`C_p(x)`$ immediately gives exponential support. The estimate for $`E_x/4^n`$ below decays at exponential rate $`\log(16/(\pi e))>0`$. This proves the claimed equivalence, with no restriction on the orders required for these comparisons. [Dissociated rank and representative bound](near-complete-equal-partitions-of-sampled-power-positions.md)

In particular the published ordinary-word formulation uses the order threshold $`(\log_2 p)\log_2\log_2\log_2 p`$. For odd $`p`$, the polynomial degree cutoff $`\lfloor\log_2p\rfloor`$ there gives exactly these $`n`$ positions. Theorem 4(c) says that for every $`\epsilon>0`$ some $`\delta>0`$ makes the number of primes $`p\le X`$ admitting a multiplier above this order threshold with $`Y_p(x)\le p^\delta`$ at most $`O_\epsilon(X^\epsilon)`$. It is equivalent to the same statement counting primes admitting $`|R_x-E_x|>4^n e^{-\eta n}`$, for some $`\eta=\eta(\epsilon)>0`$. In both directions one may decrease the positive constant to absorb threshold equality. A uniform cusp saving for every multiplier above the threshold on a density-one set of primes would already imply the conjecture by Theorem 4(b), since a sufficiently large very bad prime with a sufficiently small parameter would then also have an ordinary small-support mark. [Finite-field theorem and exact definitions](https://arxiv.org/pdf/1810.13363#page=3)

## The Eisenstein coefficient

Write $`K=m=2n`$, taking $`p>K`$ throughout the asymptotic. Apply Siegel's representation formula to each lattice theta series in the inclusion-exclusion above. In ambient coordinates the real density is $`\pi^{m/2}K^{m/2-1}/\Gamma(m/2)`$. At each prime use ambient Haar measure assigning measure one to $`\mathbb Z_\ell^m`$, impose the local coordinate restrictions, and take the local density as $`\lim_{t\to\infty}\ell^t`$ times the measure with $`\|v\|^2=K\bmod\ell^t`$. These ambient normalizations already include the inverse index of each sublattice. All terms have the same restrictions away from two, so inclusion-exclusion at two imposes exactly the odd-coordinate condition. The genus-mean theta series give the Eisenstein part and the differences are cusp forms on a common level. [Siegel's representation formula, Theorem 17](https://mathweb.tifr.res.in/Documents/Publications/Lectures/tifr03.pdf#page=174)

* At two the density is exactly $`8/2^m`$. For $`t\ge3`$ choose the first $`m-1`$ odd coordinates arbitrarily modulo $`2^t`$. The remaining square is prescribed to be one modulo eight because $`K=m`$. Every such residue has exactly four odd square roots modulo $`2^t`$.
* At an odd prime $`\ell\ne p`$ the ordinary sum-of-squares density equals $`1+O(\ell^{1-m/2})`$, uniformly in $`K`$ for $`m\ge6`$. Indeed the primitive additive characters of conductor $`\ell^j`$ contribute in absolute value at most $`\ell^{j(1-m/2)}`$ after taking the $`m`$th power of the normalized quadratic Gauss sum of modulus $`\ell^{-j/2}`$. The product of these local factors is $`1+O(3^{1-m/2})`$ as $`m\to\infty`$. [Quadratic Gauss sums at odd moduli](https://link.springer.com/article/10.1007/s40687-025-00544-4)
* At $`p`$ count the solutions of $`\|v\|^2=K`$ in the hyperplane $`h^\perp`$ modulo $`p`$. Every solution is a nonsingular point of the ambient norm equation because $`K\ne0\bmod p`$. Each has $`p^{(t-1)(m-1)}`$ ambient lifts solving the equation modulo $`p^t`$, and all its lifts still obey the hyperplane condition modulo $`p`$. The restricted quadratic form on the hyperplane has rank at least $`m-2`$, since its radical has dimension at most one. Additive-character orthogonality and the quadratic Gauss bound therefore give $`p^{m-2}(1+O(p^{1-(m-2)/2}))`$ solutions there. The resulting ambient density is $`(1+o(1))/p`$ for both isotropic and anisotropic normal lines.

Multiplying and applying Stirling's formula at $`m=2n`$ gives the stated $`E_x`$. In particular

~~~math
        \frac1n\log\frac{4^n}{E_x}\longrightarrow
                         \log\frac{16}{\pi e}.
~~~

The equivalence even allows the positive cusp contribution to exceed the genus mean by an exponential factor with any fixed exponent strictly below this threshold, in natural logarithms per binary position.

## What the genus can distinguish

For every marked geometric progression there are slow and fast comparison lists with the same entire Eisenstein series, even if one asks that their entries be distinct, nonzero, and obey the same high-order recurrence on almost every adjacent pair.

To match the local data, first prescribe $`n-3`$ distinct nonzero entries of the new list. The last three entries must represent the remaining square sum $`D`$ modulo $`p`$. Choose the first of the three, $`c`$, nonzero and outside the prescribed entries, with $`c^2\ne D`$. The equation $`u^2+v^2=D-c^2`$ has $`p-\chi_p(-1)`$ solutions, where $`\chi_p`$ is the quadratic character. Indeed $`\sum_u\chi_p(u^2-d)=-1`$ for $`d\ne0`$ by counting $`(u-z)(u+z)=d`$. Excluding coordinates that are zero or coincide with a previous choice, and excluding $`u=v`$, removes only $`O(n)`$ solutions. Thus the entries can all be chosen distinct and nonzero for large $`p`$.

For the fast list use the first $`n-3`$ powers of two as the prefix. They have $`2^{n-3}`$ distinct subset sums, since their total is less than $`p`$. For the slow list prescribe any integer $`B=B(n)\to\infty`$, however slowly, with $`B\le n-3`$. Split the prefix into $`B`$ nonempty blocks of lengths at most $`\lceil n/B\rceil`$. In block $`j`$, $`1\le j\le B`$, take the first powers of two multiplied by $`2j+1`$. Their integer odd parts distinguish blocks, and every entry is at most $`(2B+1)2^{\lceil n/B\rceil}=e^{o(n)}`$. Thus they remain distinct modulo $`p`$, and the number of prefix subset sums is at most one plus the sum of these positive integers, also $`e^{o(n)}`$. The final three sites multiply that count by at most eight. Both comparison lists have radix two on all but at most $`B+3`$ adjacent pairs, and $`\mathop{\mathrm{ord}}_p(2)\ge n`$ since $`p\mid 2^{\mathop{\mathrm{ord}}_p(2)}-1`$. Choosing $`B=o(n)`$ gives the asserted density of adjacent matches. The slow list has $`R\ge4^n e^{-o(n)}`$, whereas the fast list has $`R\le4^n2^{-(n-3)}`$.

Their doubled normal vectors and the marked vector $`h`$ are nonzero with the same quadratic norm modulo $`p`$. Witt's extension theorem takes one to the other by an orthogonal transformation over $`\mathbb F_p`$, including the isotropic case. Such a transformation lifts to an orthogonal matrix over $`\mathbb Z_p`$. Given $`U`$ orthogonal modulo $`p^j`$, correct it on the right by $`I+p^jA`$ with $`A+A^{\mathsf T}=-(U^{\mathsf T}U-I)/p^j\bmod p`$, using invertibility of two. At the other primes the coordinate conditions are identical. All the local densities therefore agree at every positive index, and the Eisenstein series agree, including their zero constant term at infinity. [Witt's extension theorem](https://encyclopediaofmath.org/wiki/Witt_theorem)

Boundedly many breaks do preserve a positive rate. For any fixed integer $`b`$ and a list in at most $`b`$ contiguous nonzero scalar multiples of progressions of the same radix $`x`$, some block has length at least $`s=\lceil n/b\rceil`$. The original $`n`$ powers can be split into at most $`b`$ runs of length at most $`s`$, so $`Y_n(x)\le Y_s(x)^b`$. Consequently the piecewise progression has at least $`Y_n(x)^{1/b}`$ subset sums. This also proves that a uniform positive exponent in the cyclic problem is equivalent to the analogous bound allowing any *fixed* number of breaks, with an exponent depending on that number. The slow list above shows exactly where extending this statement to growing numbers of breaks fails.

There is also a direct estimate of the actual first coefficient over geometric progressions, at every prime. For two distinct words the difference is a nonzero polynomial over $`\mathbb F_p`$ of degree at most $`n-1`$, so it vanishes at at most $`n-1`$ multipliers. Consequently

~~~math
 \frac1{p-1}\sum_{x\ne0}R_x
       \le 2^n+\frac{(n-1)(4^n-2^n)}{p-1}.
~~~

The average is exponentially smaller than the Eisenstein contribution. By Markov's inequality the fraction of nonzero $`x`$ with $`R_x\ge E_x`$ is at most $`O(n^{3/2}(8/(\pi e))^n)`$. Every remaining multiplier has $`Y_p(x)\ge 4^n/E_x=\exp((\log(16/(\pi e))+o(1))n)`$. The requested uniform growth on density-one primes also concerns the exceptional multipliers of large order, which this average by itself leaves untreated.

## A cusp bound at a specified geometric progression

There is a class on which the required cusp saving holds at every sufficiently large prime, including when the multiplier is selected after seeing the prime. Assume $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Suppose that for three distinct powers $`u,v,w`$ among $`1,x,\ldots,x^n`$, the ratio $`(w-u)/(v-u)`$ satisfies a nonzero integer polynomial of degree at most three and coefficient height at most 1000. Then

~~~math
             |R_x-E_x|\le 4^n 2^{-n/400}.
~~~

Indeed the difference-ratio theorem gives $`\log Y_p(x)>n/55`$. If $`b\le n/400`$, then $`\log Y_p(x)\le b\log(en/b)\le n\log(400e)/400<n/55`$. Hence $`C_p(x)\le2^{-n/400}`$, and $`E_x/4^n`$ is smaller for sufficiently large $`n`$. For any fixed $`0<\epsilon<1/4`$, on a density-one prime set the coefficient height in this test may be as large as $`p^{1/4-\epsilon}`$. The support bound in that case is $`p^{3/8}`$, which gives the stronger cusp bound $`4^n 2^{-7n/100}`$ for large $`n`$ since the binary entropy of $`7/100`$ in natural logarithms is strictly below $`(3/8)\log 2`$. The general problem includes multipliers for which none of these ratios pass the test. [Cubic ratio theorem](rational-affine-combinations-at-the-full-prime-word-width.md#quadratic-and-cubic-relations-on-the-ratio)
