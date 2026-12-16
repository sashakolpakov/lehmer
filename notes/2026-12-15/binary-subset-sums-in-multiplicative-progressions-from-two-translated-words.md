# Binary subset sums in multiplicative progressions from two translated words

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`\operatorname{ord}_p(x)\ge n`$. For independent fair bits write $`W(x)=\sum_{j=0}^{n-1}\epsilon_jx^j`$. Its number of distinct values is $`Y`$, and $`K=1/\Pr(W(x)=W'(x))\le Y`$ for an independent copy. Put $`L=\lfloor c_0 n(\log\log n/\log n)^3\rfloor`$ for a sufficiently small absolute $`c_0>0`$. All asymptotic statements concern large primes.

On one set of primes of relative natural density one, the following **sufficient conditions for $`Y\ge e^{n/16}`$** hold for every eligible multiplier. Fix $`\epsilon>0`$ and an integer $`d\ge0`$. A multiplicative coset progression $`Q`$ of rank at most $`d`$ is a translate of a subgroup times a product of $`d`$ finite geometric progressions. Its size $`V=|Q|`$ counts distinct residues. The generators and subgroup may depend on the prime and multiplier.

* If $`V\le p^{1-\epsilon}`$, it suffices that $`\Pr(W(x)\in Q)>\exp(-c_\epsilon L)`$.
* For **any additive translate** $`a+Q`$, if $`V\le p^{1/2-\epsilon}`$, it suffices that $`\Pr(W(x)\in a+Q)>\exp(-c_\epsilon L)`$.

Here $`c_\epsilon>0`$ is independent of $`p,x,a,Q`$, and the starting prime may depend on $`d,\epsilon`$. In particular the second test applies to the multiplicative orders of the shifted sums: for every $`a\in\mathbb F_p`$, a fraction exceeding $`\exp(-c'_\epsilon L)`$ of words with $`0\ne W(x)-a`$ of order at most $`p^{1/2-\epsilon}`$ suffices. At $`a=0`$ the order threshold increases to $`p^{1-\epsilon}`$. Indeed the low-order set is covered by at most $`\tau(p-1)=n^{O(1)}`$ subgroups on a density-one set. The result applies to word probabilities, including words with the same value. [Divisors of shifted primes and the earlier order estimate](multiplicative-orders-of-almost-all-ordinary-subset-sums.md#from-cosets-to-the-order-of-an-individual-endpoint)

## Two translated copies of a set of binary sums

Let $`\alpha`$ be a nontorsion algebraic unit of degree below $`n`$. At least $`L`$ of its first $`n`$ powers are dissociated, meaning their binary sums are all distinct. The uniform dissociation estimate gives a fraction at least $`\tfrac12\min\{1,\log M(\alpha)/(2\log4)\}`$. Dobrowolski's degree bound and bounded-degree finiteness give the stated $`L`$ with absolute $`c_0`$. [Uniform dissociation, inequality (2)](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For an absolute $`c>0`$, take $`\eta=e^{-cL}`$. For all $`\beta\in\mathbb C`$, $`g\in\mathbb C^\times`$ and all subgroups $`\Gamma\le\mathbb C^\times`$ of rank at most $`cL`$, one has

~~~math
              \Pr(W(\alpha)\in\beta+g\Gamma)\le\eta .
~~~

The maximum atom is at most $`2^{-L}`$ by conditioning outside the dissociated positions. For the coset estimate reserve $`b=\lfloor L/8\rfloor`$ of these positions and write the word as $`X+U`$. The $`2^b`$ offsets $`U`$ are equiprobable and distinct. The complementary sum $`X`$ has maximum atom at most $`2^{-(L-b)}`$. For distinct fixed offsets $`u,v`$, having both $`X+u-\beta`$ and $`X+v-\beta`$ in $`g\Gamma`$ gives a solution to

~~~math
 \frac{X+u-\beta}{u-v}-\frac{X+v-\beta}{u-v}=1.
~~~

The ordered pair with the sign included lies in a subgroup of rank at most $`2\operatorname{rank}\Gamma+1`$, obtained by adjoining one pair of scalars to $`\Gamma^2`$. Distinct values of $`X`$ give distinct solutions. Beukers and Schlickewei bound their number by $`2^{8(2\operatorname{rank}\Gamma+2)}`$. A union over fewer than $`2^{2b}`$ offset pairs bounds the probability that two offsets work. Otherwise at most one of $`2^b`$ works. Adding these two bounds proves the estimate with an absolute small $`c`$. It includes groups enlarged by all roots of unity or by taking all their multiplicative roots, since their rank stays the same. [Beukers and Schlickewei, Theorem 1.1](https://webspace.science.uu.nl/~beuke106/s-units.pdf#page=1)

## A uniform estimate at one progression

For $`1\le k\le cL`$, put $`T=\lceil(4\cdot2^n)^{1/k}\rceil`$, $`t=k(T-1)`$. Write $`\rho=\Pr(W(x)\in a+Q)`$. On one density-one set there is an absolute $`C`$ such that, with $`u_+=\max(u,0)`$,

~~~math
 \begin{aligned}
 (\rho-\eta)_+^{k+1}
       &\le \frac{K n^C}{p}\,t^{d+1}V &&(a=0),\\
 (\rho-3t\eta)_+^{2k+2}
       &\le \frac{K n^C}{p}\,t^{2d+2}V^2 &&(a\in\mathbb F_p).
 \end{aligned}                                                    \tag{1}
~~~

We can decrease $`c`$ in the definition of $`\eta`$ and the range of $`k`$ once to absorb small absolute factors. The set of primes is independent of all progression parameters and $`k`$. If $`Y<e^{n/16}`$, the factor $`K n^C`$ on either line can also be replaced by $`\exp(C n/\log n)`$.

Work on a dyadic interval $`X<p<2X`$ with $`X`$ a power of two, so $`n`$ is constant. Draw the difference $`D`$ of two independent fair words. At an eligible $`x`$ the chance of a nonidentical-word collision is $`K^{-1}-2^{-n}`$. After trimming an initial monomial and normalizing its sign, any nonzero difference is a monic unit polynomial. Retain the density-one primes where every divisor $`r\ge n`$ of $`p-1`$ has $`\varphi(r)>n`$. At each collision some nontorsion irreducible factor $`P`$ of the difference vanishes at $`x`$ modulo $`p`$. Indeed a cyclotomic factor of degree below $`n`$ has conductor at most $`2n^2<p`$ and reduces to roots of that exact order. For the distinct factors, $`\sum\deg P<n`$ and $`\sum\log M(P)\le\tfrac12\log n`$ by Jensen and Parseval. [Density-one sieve and norm bounds for word differences](multiplicative-orders-of-almost-all-ordinary-subset-sums.md#one-word-relation-and-one-independent-center)

Fix such a factor when testing $`p,x,D`$, and denote the image of the variable in $`\mathbb Q[T_0]/(P(T_0))`$ by $`\alpha`$. There is a reduction $`\mathbb Z[\alpha]\to\mathbb F_p`$ sending $`\alpha`$ to $`x`$. Sample $`k+1`$ new fair word polynomials with native values $`w_0,\ldots,w_k`$. For a uniform exponent vector $`e\in\{0,\ldots,T-1\}^k`$ define

~~~math
 B_e(Z)=(w_0-Z)^{t-\sum_i e_i}\prod_{i=1}^k(w_i-Z)^{e_i}.
~~~

When all sampled words land in $`a+Q`$ modulo $`p`$, the reductions $`B_e(a)`$ belong to $`Q^{(t)}`$, the products of exactly $`t`$ elements of $`Q`$. They occupy at most $`S=\min(p,t^d V)`$ residues. In fact the dilation of each parameter interval in a coset progression can be covered by $`t`$ translates of the initial interval. This covers the product set by $`t^d`$ translates of $`Q`$ and holds even for a noninjective progression parametrization. For independent uniform $`e,f`$ the probability of a modular equality with $`e\ne f`$ is at least $`1/S-T^{-k}\ge1/(2S)`$.

When $`a=0`$, sample the anchor and then the other words successively, requiring a modular hit at each step and native independence of the ratios $`w_i/w_0`$ modulo roots of unity. A zero anchor costs at most $`2^{-L}`$. Subsequent native failures lie in a multiplicative coset of rank below $`k`$, or at zero. The preceding bounds, with slack in $`c`$, put each loss at most $`\eta`$. Given the past, therefore, the next success has probability at least $`(\rho-\eta)_+`$. On all successes, every $`e\ne f`$ gives $`B_e(0)-B_f(0)\ne0`$ natively. A modular equality makes $`p`$ divide its absolute integer norm.

## Eliminating the unknown additive shift

For general $`a`$, in the first sample only require modular hits and distinct native $`w_i`$. Each trial loses at most $`k2^{-L}`$ to previous native values. If $`e\ne f`$, the polynomial $`F(Z)=B_e(Z)-B_f(Z)`$ is nonzero by uniqueness of factorization at the distinct linear factors. A modular equality gives $`\overline F(a)=0`$.

Sample an independent second tuple of $`k+1`$ words and two new exponent vectors. At every complex root $`\beta`$ of $`F`$ require all shifted values in this tuple to be nonzero and their ratios to its shifted anchor to be multiplicatively independent. For each $`\beta`$, the next bad value lies in a translate of a multiplicative coset, or at one point. There are at most $`t`$ possible roots, already fixed before drawing the new words. The conditional loss at each trial is at most $`t(\eta+2^{-L})`$. If the second tuple also has all modular hits, its exponent pair has chance at least $`1/(2S)`$ of a modular equality with distinct vectors. Its difference polynomial $`G`$ then vanishes at $`a`$ on reduction. It is nonzero at every native root of $`F`$ by the imposed ratio independence.

If $`F`$ is nonconstant, the resultant $`\operatorname{Res}_Z(F,G)`$ is a nonzero algebraic integer in $`\mathbb Z[\alpha]`$ reducing to zero. Divisibility follows from the polynomial Bézout identity for the resultant, including when a degree drops on reduction. If $`F`$ is a nonzero constant, use that constant directly. The conditional probability of obtaining such a witness given a marked factor is at least $`(\rho-3t\eta)_+^{2k+2}/(4S^2)`$. This eliminates the shift without summing over the $`p`$ possible residues $`a`$.

## The prime average and the fixed exponential cutoff

All words and exponent vectors are drawn before counting primes. For each possible factor $`P`$, form the appropriate nonzero witness whenever defined. At an embedding $`\sigma`$, each word is bounded by $`n\max(1,|\sigma\alpha|)^n`$. Each polynomial $`F,G`$ in the shift has degree at most $`t`$ and coefficient one-norm at most $`2(1+n\max(1,|\sigma\alpha|)^n)^t`$. Hadamard's bound on the Sylvester determinant and the preceding sums over factors give total log norm $`O(nt^2\log(2n))`$ in the two-tuple case. For a nonzero constant first witness this bound holds directly. In the one-tuple case the corresponding cost is $`O(nt\log(2n))`$.

Average over the random choices. For $`j=1,2`$ the sum of $`\log p`$ times the probability that any witness is divisible by $`p`$ is $`O(nt^j\log(2n))`$. By Markov, outside prime log weight $`O(X/n^3)`$ at each $`k,j`$, the probability at each individual prime is at most $`n^C t^j/p`$ with an absolute $`C`$. The union over at most $`2n`$ choices still has log weight $`o(X)`$. For any qualifying $`x,a,Q`$, the fixed-residue success probability above times $`K^{-1}-2^{-n}`$ is bounded by this same probability of *some* witness. If $`K\le p/2`$ that factor is at least $`1/(2K)`$. If $`K>p/2`$ both bounds in (1) are immediate. This proves the uniform assertion.

For the alternate factor when $`Y<e^{n/16}`$, use the deterministic list of all monic irreducible nontorsion unit polynomials of degree below $`n`$ and log Mahler measure below $`7/25`$. The all-prime lifting theorem gives at least one marked factor on this list at every eligible multiplier with that support bound. The list has size $`\exp(O(n/\log n))`$ on the dyadic interval. Repeat both witness counts with all these factors in place of the random difference. There is now a marked factor with certainty and the total log norm bound gains at most $`\exp(O(n/\log n))`$. This yields the alternate estimate, on a common density-one set. [All-prime lift at the fixed cutoff](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime) · [Catalogue size](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

Finally take $`k=\lceil C_1 n/L\rceil`$ for a sufficiently large fixed $`C_1`$. This is in the allowed range, and $`\log t\le cL/4`$ for all large $`n`$. If $`\rho>e^{-c_\epsilon L}`$, the losses in (1) are at most $`\rho/2`$ by choosing $`c_\epsilon`$ small. The logarithmic cost from the left side is at most $`(2k+2)(c_\epsilon L+\log2)<\epsilon\log p/2`$. For fixed $`d`$ the logarithms of $`t^{2d+2}`$ and the catalogue size are $`o(\log p)`$. The alternate bound is therefore impossible when $`Y<e^{n/16}`$ and $`V\le p^{1-\epsilon}`$ on the first line or $`V\le p^{1/2-\epsilon}`$ on the second. This proves the stated sufficient conditions. Establishing such concentration for every remaining multiplier, or obtaining exponential support by a different property there, remains open.
