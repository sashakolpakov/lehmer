# The full Mahler rate at small total digit cost

For a monic $`P\in\mathbb Z[T]`$ of positive degree, let $`W_n(P,c)`$ be the set of residues in $`\mathbb Z[T]/(P)`$ of integer words $`\sum_{j=0}^{n-1}a_jT^j`$ with $`\sum_j|a_j|\le cn`$. Write $`M=M(P)`$ and $`H=\log M`$. Denote by $`\Phi`$ the standard normal distribution function and put

```math
 b(M)=2\sum_{j=1}^{\infty}
     \Phi\left(-\frac{j-1/2}{M\sqrt{e/(2\pi)}}\right),
 \qquad b_0(M)=\frac{\sqrt e}{\pi}M.
```

**For every $`c\ge b(M)`$, the limit of $`n^{-1}\log|W_n(P,c)|`$ is exactly $`H`$. If the digits must also sum to zero, the same holds for $`c\ge b_0(M)`$.** Both costs are independent of the degree. The proof includes repeated factors, cyclotomic factors and zero roots. In particular an average digit cost of one suffices whenever $`M\le\pi/\sqrt e`$, even with zero digit sum. For an irreducible source with $`H\to0`$, the full rate already holds at average cost $`(e^{3/2}/\pi+o(1))H`$ with zero digit sum. The last section compares width with the word length that charges for shifts as well as digits.

## A lattice in the sum-zero hyperplane

Choose a prime $`l`$ with $`\Phi_l\nmid P`$, where $`\Phi_l`$ is the cyclotomic polynomial. Set $`O=\mathbb Z[\zeta_l]`$, $`J=P(\zeta_l)O`$, and $`R=|O/J|`$. In $`V=\mathbf 1^\perp\subset\mathbb R^l`$ let $`A=V\cap\mathbb Z^l`$. A vector of $`A`$ evaluates at $`\zeta_l`$ into $`(1-\zeta_l)O`$, and every element of this ideal is obtained. Indeed an integral polynomial vanishing at one is divisible by $`T-1`$, and an arbitrary multiple can be reduced modulo $`T^l-1`$ without changing that vanishing. The image of $`A`$ in $`O/J`$ has order $`R/g`$, where $`g=|O/(J+(1-\zeta_l)O)|=\gcd(l,P(1))`$.

Let $`\Lambda`$ be the kernel on $`A`$. The basis $`e_i-e_l`$ of $`A`$ gives $`\det A=\sqrt l`$. Thus the root determinant of $`\Lambda`$ in dimension $`l-1`$ is

```math
 D_l=(\sqrt l\,R/g)^{1/(l-1)}.
```

The cyclic permutation preserves $`\Lambda`$ and its dual. On the rational augmentation space its characteristic polynomial is the irreducible $`\Phi_l`$. Hence the dual of $`\Lambda/D_l`$ is stable: its covolume is one and every sublattice has covolume at least one. Here is the elementary slope argument. Among nonzero primitive sublattices minimize the logarithm of the covolume divided by the rank, choosing a minimizer of largest rank. The minimum is attained by finiteness of bounded integral wedges. This minimizer is unique. For two distinct maximal-rank minimizers, the sum and intersection of their rational spans have total log covolume at most the sum of the two old log covolumes, using orthogonal projection and saturation; the zero-dimensional covolume is one. Since ranks add, the sum would be a minimizer of larger rank. The unique minimizing span is cyclically invariant. Rational irreducibility forces it to be the whole space, with slope zero. The rational space here is the same for the dual lattice before multiplying by the common scalar $`D_l`$.

Letwin, Reis and Rothvoss give a symmetric, strongly log-concave random vector $`X`$ in $`V`$ whose class modulo $`\Lambda`$ is Haar uniform. After scaling, its log-concavity parameter is $`2\pi/(eD_l^2)`$. Each coordinate has the absolute-value tail dominated by that of $`N(0,\sigma_l^2)`$, with $`\sigma_l=D_l\sqrt{e/(2\pi)}\sqrt{1-1/l}`$. Indeed the coordinate functional on $`V`$ has norm $`\sqrt{1-1/l}`$. Its marginal is an even log-concave function times the Gaussian density of the indicated variance, by integration of the strongly log-concave density in the orthogonal directions. The density ratio is decreasing on the positive half-line, giving the tail comparison by normalization. [Letwin–Reis–Rothvoss, Theorem 1.1 and Lemma 2.1](https://arxiv.org/pdf/2610.29238#page=3)

## Rounding with no degree-dependent cost

Round each coordinate of $`X`$ to its nearest integer to get $`Y`$. For every $`a\in A`$ this rounding commutes with adding $`a`$, up to ties of measure zero. The cyclotomic residue of $`Y`$ is a function on $`V/\Lambda`$, and its law is invariant under the image of $`A`$. Each atom therefore has probability at most $`g/R`$. The tail estimate gives

```math
 \frac1l\mathbb E\|Y\|_1
 \le 2\sum_{j\ge1}\Phi\left(-\frac{j-1/2}{\sigma_l}\right).
```

For the zero-sum version use a single independent uniform $`U\in[0,1)`$. With $`S_i=\sum_{j\le i}X_j`$, take $`Y_i=\lfloor U+S_i\rfloor-\lfloor U+S_{i-1}\rfloor`$, starting with $`S_0=0`$ and coordinates numbered from one. These integers sum to zero. For each fixed $`U`$ the rounding is $`A`$-equivariant, so the residue is uniform on the image of $`A`$. Conditional on $`X`$, each rounded coordinate takes the two neighboring integers with mean $`X_i`$. Those integers have the same weak sign. Consequently

```math
 \frac1l\mathbb E\|Y\|_1
 =\frac1l\mathbb E\|X\|_1
 \le \frac{\sqrt e}{\pi}D_l\sqrt{1-1/l}.
```

For fixed $`P`$, the prime-conductor resultants satisfy $`\log R/(l-1)\to H`$, so $`D_l\to M`$. For each nonzero nontorsion irreducible factor this is Stewart's Theorem 1.1. A zero root contributes one. For a fixed root of unity different from one, $`\Phi_l(z)=(z^l-1)/(z-1)`$ ranges over finitely many nonzero values for all sufficiently large primes, while $`\Phi_l(1)=l`$. Multiplicities are included by multiplicativity. This also accounts for the finitely many excluded prime conductors. [Stewart, *Exceptional units and cyclic resultants, II*, Theorem 1.1](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/exceptional_units-5_0.pdf#page=3)

If $`c`$ strictly exceeds the respective limiting cost, Markov's inequality gives a positive probability of cost at most $`cl`$, uniformly at large primes. The atom bound then supplies a fixed positive fraction of $`R/g`$ distinct residues. Since $`P(\zeta_l)=0`$ in $`O/J`$, distinct residues certify distinct native words. For any fixed $`0<\theta<\min(1,c/b(M))`$, choose primes $`l\sim\theta n`$ by the prime number theorem and pad the words with zeros. This gives

```math
 \liminf_{n\to\infty}\frac{\log|W_n(P,c)|}{n}
 \ge H\min(1,c/b(M)).
```

The zero-sum version uses $`b_0`$ in place of $`b`$. Taking $`\theta`$ up to its endpoint proves the assertion even at the stated cost threshold. For the opposite bound, put multiplication by $`T`$ in real Jordan coordinates of $`\mathbb R[T]/(P)`$. Each coordinate in a block with root $`z`$ is bounded in modulus by $`O_{P,c}((1+n)^{\deg P+1}\max(1,|z|)^n)`$. The image of the integral power basis is a fixed full lattice. Counting points by disjoint translates of a bounded fundamental cell gives $`\log |W_n(P,c)|\le nH+O_{P,c}(\log(2n))`$, with two real coordinates per complex coordinate.

## Sparse positions at small Mahler measure

Now take $`P`$ irreducible with nonzero root $`\alpha`$ and $`H>0`$. For an integer stride $`k`$, write $`r=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]`$ and $`t=k/r`$. The normalized logarithmic height gives $`\log M(\alpha^k)=tH`$. The $`r`$ residue classes $`0,\ldots,r-1\bmod k`$ support independent native choices over $`\mathbb Q(\alpha^k)`$ because $`1,\ldots,\alpha^{r-1}`$ are linearly independent over that field. Use words of width $`\lfloor n/k\rfloor`$ separately on each of these classes. Their product achieves rate $`(r/k)tH=H`$ in width $`n`$, at average cost $`b(e^{tH})/t`$, or $`b_0(e^{tH})/t`$ with zero digit sum.

The available $`t`$ approximate any growing target $`T`$ within a factor tending to one, uniformly in the source. Doubling the stride either preserves $`t`$ or doubles it, since the additional field degree is one or two. The ratio eventually grows without bound along these doublings because $`r\le\deg P`$. Thus every dyadic multiple of an available ratio is also available. Starting instead from stride one and repeatedly tripling, each actual increase of the ratio multiplies it by $`3`$ or $`3/2`$. After $`j`$ increases it is $`3^j2^{-b_j}`$ with $`0\le b_j\le j`$, and every $`j`$ is attained. Use $`0\le j\le\frac12\log_3 T`$, so each starting ratio is at most $`\sqrt T`$. Their base-two logarithms modulo one are exactly $`j\log_2 3\bmod1`$. Irrational rotation makes the largest gap of these points tend to zero. Suitable subsequent doublings give the asserted approximation. The actual strides can depend on the degree; each is held fixed while the word width tends to infinity.

Taking $`T=s/H`$ for any fixed $`s>0`$ shows that along every sequence $`H\to0`$ the full-rate cost is at most

```math
 \left(\inf_{s>0}\frac{b(e^s)}{s}+o(1)\right)H.
```

For zero-sum words take $`s=1`$ to obtain $`(e^{3/2}/\pi+o(1))H`$. This is a cost per available position for integer digits of either sign.

## When shifts also count toward word length

For a nontorsion unit let $`\omega_\alpha`$ be the logarithmic growth per letter of the ordinary affine-group ball, with the generators $`x\mapsto x+1`$, $`x\mapsto\alpha x`$ and their inverses. A width-$`n`$ coefficient vector with cost $`cn`$ gives an affine word of length at most $`(1+c)n`$, taking the powers in order. Any full-rate cost $`c`$ above therefore yields $`\omega_\alpha\ge H/(1+c)`$. In particular $`\omega_\alpha\ge H-O(H^2)`$ as $`H\to0`$.

There is a different upper constraint for this metric. If the least and greatest exponents visited by a length-$`N`$ word span $`n-1`$, at least $`n-1`$ letters are shifts. The remaining digit cost is at most $`N-n+1`$. The two endpoints of the interval and the final exponent have only polynomially many choices. With $`c=(N-n+1)/n`$, the number of integer digit vectors is at most $`e^{nF(c)}`$, where

```math
 F(c)=\mathop{\mathrm{arsinh}}c+c\,\mathop{\mathrm{arsinh}}(1/c),\qquad F(0)=0 .
```

Indeed the partition function of a single absolute digit is $`(1+u)/(1-u)`$ for $`0<u<1`$; minimize $`\log((1+u)/(1-u))-c\log u`$. Independently, the native Jordan-box argument above gives at most $`\exp(nH+O_P(\log(2N)))`$ values throughout this range, using total digit cost at most $`N`$. It follows that

```math
 \omega_\alpha\le \sup_{c\ge0}\frac{\min(H,F(c))}{1+c}\lt H .
```

The strict inequality follows by continuity, $`F(0)=0`$, and decay of the displayed ratio as $`c\to\infty`$. Thus the full rate for the fixed-width digit budget and the growth per affine-group letter have distinct normalizations.
