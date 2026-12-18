# A rational growth bound from disjoint ordinary collisions

Let $`p`$ be an odd prime, $`x\in\mathbb F_p^\times`$, and $`Y`$ the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. A collision support is the set of nonzero coefficients of a nonzero signed row $`\sum_{i<n} e_i x^i=0`$, where $`e_i\in\{-1,0,1\}`$. Let $`\nu`$ be the largest number of pairwise disjoint collision supports. Equivalently, $`\nu`$ is the largest dimension of an affine subspace over $`\mathbb F_2`$ contained in a single fiber of the binary subset-sum map. Disjoint signed rows can be oriented simultaneously and flipped independently. For the converse, Walsh expansion on an affine subspace gives one compatible signed collision on each nonempty nonzero column class of its direction matrix. Those columns span the parameter space. [Affine Boolean cubes in an ordinary subset-sum fiber](../2026-12-12/affine-boolean-cubes-in-an-ordinary-subset-sum-fiber.md#the-independent-signed-sums-on-the-direction-classes)

**Theorem.** Suppose $`\nu\le k`$ for an integer $`k\ge1`$. Define $`a_n(k)`$ by the rational generating function

~~~math
          \sum_{n\ge0} a_n(k)z^n=\frac{1}{1-z-z^{2k+1}}.
~~~

Then $`Y\ge a_n(k)/(1+\lfloor n/(2k+1)\rfloor)`$. If $`\lambda_k>1`$ satisfies $`\lambda_k^{2k}(\lambda_k-1)=1`$, every family with $`n\to\infty`$ and $`\nu\le k`$ satisfies $`\liminf n^{-1}\ln Y\ge\ln\lambda_k>0`$. This applies at the original prime and width $`n=\lceil\log_2 p\rceil`$. In fact the counting argument works for any list of weights in any abelian group, using the disjoint-support definition of $`\nu`$.

## Counting after removing short collisions

Fix $`r\ge1`$ and remove the supports of a maximal collection of disjoint collisions of weight at most $`2r`$. If $`m`$ sites remain, all their subsets of size at most $`r`$ have distinct sums. An equality between different subsets would give another disjoint collision of weight at most $`2r`$. At most $`2kr`$ sites have been removed. Hence $`Y\ge\binom{n-2kr}{r}`$ whenever $`(2k+1)r\le n`$. The term for $`r=0`$ is also a lower bound. Summing these inequalities and dividing by the number of terms proves the theorem, since

~~~math
 \sum_{n\ge0} z^n \sum_{0\le r\le n/(2k+1)}\binom{n-2kr}{r}
   =\sum_{r\ge0}\frac{z^{(2k+1)r}}{(1-z)^{r+1}}
   =\frac{1}{1-z-z^{2k+1}}.
~~~

The first $`2k+1`$ coefficients are one. Thereafter $`a_n(k)=a_{n-1}(k)+a_{n-2k-1}(k)`$, so induction gives $`a_n(k)\ge\lambda_k^{n-2k}`$ for every $`n`$.

The same removal gives a support coverage estimate without assuming a bound on $`\nu`$. Since $`Y\ge\binom mr\ge(m/r)^r`$ if $`m\ge r`$, at most $`rY^{1/r}`$ sites remain for any $`r\ge1`$. One can require every selected support to be inclusion-minimal by choosing only minimal supports at each step. Thus a single fiber contains independently flippable rows of weight at most $`2r`$ covering at least $`n-rY^{1/r}`$ sites. For instance, put $`g=(\ln Y)/n`$, $`v=\ln(1/g)`$, and $`r=\lceil ng/v\rceil`$. If $`g\to0`$ and $`ng/v\to\infty`$, these rows cover $`(1-o(1))n`$ sites and there are at least $`(1/2-o(1))v/g`$ of them.

## A stronger rate from successive shortest collisions

Remove a shortest collision on the remaining sites until none remain, measuring length by the number of nonzero coefficients. The selected lengths are nondecreasing. At a step where $`j`$ of the eventual selections remain, including the current one of length $`s`$, there are at least $`js`$ sites still present. Put $`r=\lfloor(s-1)/2\rfloor`$. For $`r>0`$ the subsets of size $`r`$ on those sites give at least $`\binom{js}{r}\ge(2j)^r`$ distinct sums. Thus $`s\le2+2\ln Y/\ln(2j)`$, also valid for $`r=0`$. All subsets of the final leftover sites give different sums, so there are at most $`\ln Y/\ln 2`$ such sites. Adding the bounds and using $`\nu\le k`$ gives

~~~math
 n\le 2k+\ln Y\left(\frac1{\ln 2}+2\sum_{j=1}^k\frac1{\ln(2j)}\right).
~~~

The reciprocal of the bracket is another lower bound on $`\liminf n^{-1}\ln Y`$ for each fixed $`k`$. As $`k\to\infty`$ it is asymptotic to $`\ln(2k)/(2k)`$, by comparison of the sum with the integral of $`1/\ln(2t)`$. A uniform positive exponent for inputs with unbounded disjoint packing remains open.
