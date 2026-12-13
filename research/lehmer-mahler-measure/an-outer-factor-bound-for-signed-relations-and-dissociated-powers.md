# An outer factor bounds signed relations and binary collisions

Let $`P`$ be the primitive integral minimal polynomial of a nonzero algebraic number $`\alpha`$, and let $`M=M(P)`$ be its Mahler measure. For any nonempty finite set $`U`$ of distinct nonnegative exponents, put $`l=|U|`$ and define

```math
 r=l-\dim_{\mathbb Q}\mathop{\mathrm{span}}\{\alpha^j:j\in U\},
 \qquad \vartheta(v)=\sum_{k\in\mathbb Z}e^{-vk^2}.
```

Let $`C_U`$ be the probability that two independent fair binary subsets of $`U`$ have the same sum of powers. Let $`b_U`$ be the largest fraction of the sites one can retain with all binary sums distinct. For every $`a>0`$,

```math
 1\le 2^l C_U\le\vartheta(M^2\log2)^r,
 \qquad
 b_U\ge e^{-a}-2\sqrt{(r/l)\log\vartheta(aM^2)}.                  \tag{1}
```

The collision entropy per site is at least $`\log2-O(2^{-M^2})`$ as $`M\to\infty`$. At most a fraction $`(4\log M+O(1))/M^2`$ of the sites need to be erased. These bounds are uniform in degree, field signature and the choice of exponents. A family of irreducible unit polynomials attains the erasure rate up to absolute constants and the collision rate up to constants in the exponent. Every nontorsion algebraic unit also satisfies

```math
             b_U\ge\tfrac12\min\{1,(\log M)/(2\log4)\}.              \tag{2}
```

The right side tends to zero with $`\log M`$. A uniform positive lower bound over nontorsion units remains equivalent to Lehmer's conjecture. [Periodic dissociated sets and the earlier entropy proof](periodic-dissociated-powers-and-the-mahler-gap.md). [Random selection and erasure](randomly-selecting-geometric-powers-with-almost-no-erasures.md). [How many support-minimal relations a small dissociated fraction forces](how-many-minimal-signed-relations-small-dissociation-forces.md).

## A triangular Gaussian sum

Identify coefficient vectors with polynomials, using the Euclidean coefficient norm. Let $`\Lambda_U\subseteq\mathbb Z^U`$ be the lattice of relations $`F(\alpha)=0`$. For any real polynomial $`A`$, including nonintegral translates, one has

```math
        \sum_{F\in\Lambda_U} e^{-a\|A+F\|_2^2}
             \le \vartheta(aM^2)^r.                                   \tag{3}
```

Choose the real polynomial $`B`$ with $`B(0)=M`$ obtained by reflecting every root of $`P`$ in the open unit disk. In its factorization replace each such factor $`z-\gamma`$ by $`1-\bar\gamma z`$, then normalize the overall sign. This gives $`|B(z)|=|P(z)|`$ on the unit circle. The cofactor lattice of all $`Q=F/P`$ is integral by Gauss's lemma and has rank $`r`$. Choose an integral basis $`Q_1,\ldots,Q_r`$ with increasing first nonzero coefficient positions $`j_1,\ldots,j_r`$ and positive integer pivots $`m_i`$. Take the positive generator of the earliest nonzero coordinate image and continue in its kernel.

Multiplication by $`B/P`$ on the unit circle is an isometry in normalized $`L^2`$, with its value at the finitely many zeros immaterial. It carries $`A+F`$ to $`(B/P)A+\sum_i k_i BQ_i`$ for integral basis coordinates $`k_i`$. Keep just the Fourier coefficients at the $`r`$ pivot positions. By Bessel's inequality their squared norm is at most the full one. At $`j_i`$ the coefficient has the form $`Mm_i k_i+c_i(k_1,\ldots,k_{i-1})`$. Sum in reverse pivot order. Each scalar sum is at most $`\vartheta(aM^2m_i^2)\le\vartheta(aM^2)`$, because Poisson summation bounds a shifted one-dimensional Gaussian sum by the centered sum. An imaginary part of a shift only reduces the sum. This proves (3), including rank zero. The same pivot minor applied to an integral basis of any rank-$`k`$ sublattice gives covolume at least $`M^k`$ in its span.

## Exact collision and a dissociated mask

Let $`Z_U(z)=\sum_F z^{|\mathrm{supp}(F)|}`$ over signed words $`F\in\{-1,0,1\}^U`$ vanishing at $`\alpha`$, including zero. Their squared norms are their support sizes, so (3) bounds $`Z_U(e^{-a})`$ by $`\vartheta(aM^2)^r`$. A fixed signed word of weight $`s`$ occurs as a difference of two fair words with probability $`2^{-l-s}`$. Hence $`2^l C_U=Z_U(1/2)`$, giving the first part of (1). Cauchy–Schwarz also bounds the number of distinct binary sums below by $`1/C_U`$.

Independently keep each position with probability $`p`$, producing a random mask $`W`$. Take a maximal disjoint family of nonzero signed relations supported on $`W`$. The leftover is dissociated, so their union supports a signed word with at least $`|W|-lb_U`$ sites. If $`0\lt p\lt z\lt1`$, then

```math
 (1-p+z)^l(p/z)^{lb_U}
 \le {\mathbb E}\sum_{F:\,\mathrm{supp}(F)\subseteq W}
                         (z/p)^{|\mathrm{supp}(F)|}
 = Z_U(z),
```

where the sum is over signed relations. For $`b=b_U\lt z`$ take $`p=b(1+z)/(1+b)`$. The logarithm of the left side divided by $`l`$ becomes

```math
 (1+b)\log((1+z)/(1+b))+b\log(b/z)\ge (z-b)^2/4.
```

As a function of $`b`$ its value and first derivative vanish at $`z`$, and its second derivative is $`1/[b(1+b)]\ge1/2`$. This proves the second part of (1), also immediate for $`b\ge z`$. With $`a=(4\log M+2)/M^2`$ and $`M\ge2`$, use $`1-e^{-a}\le a`$ and $`\log\vartheta(v)\le2/(e^v-1)`$ to obtain the asserted erasure bound.

## The linear lower bound at small measure

At $`M\ge4`$ put $`a=(\log2)/2`$ in (1), so $`b_U\ge1/\sqrt2-2\sqrt{2/255}>1/2`$. For a nontorsion unit with $`H=\log M>0`$, take the first dyadic $`k`$ such that $`\log M(\alpha^k)\ge\log4`$. With $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]`$, counting embeddings gives $`\log M(\alpha^k)=kH/e`$. At each doubling $`k/e`$ stays put or doubles. It eventually grows without bound since $`e\le\deg P`$. Some $`e`$ cyclically consecutive residue classes modulo $`k`$ contain at least $`el/k`$ sites of $`U`$, by averaging. Retain at least half the sites in each of them using (1) at $`\alpha^k`$. Across these classes the $`e`$ representative powers are independent over $`\mathbb Q(\alpha^k)`$, since $`1,\ldots,\alpha^{e-1}`$ are a basis. Wrapping around the residue cycle just multiplies some basis entries by a nonzero power of $`\alpha^k`$. The union is therefore dissociated. Minimality of the dyadic $`k`$ gives (2). If distinct conjugates of $`\alpha`$ have no root-of-unity ratio, all these relative degrees are one. When $`0\lt H\le\log4`$, using the integer $`k=\lceil(\log4)/H\rceil`$ instead gives $`b_U\ge1/(2k)`$.

## Finite checks

For $`\alpha^2=\alpha+1`$ and $`U=\{0,2,3,5,6,9,12,13\}`$, evaluating in the integral basis $`1,\alpha`$ gives $`Z_U(z)=1+2z^4`$. Enumerating all 256 binary words independently gives 240 distinct values and 288 ordered equal-value pairs, as predicted by $`2^8Z_U(1/2)=288`$. Seven of the eight exponents are dissociated. On the nine consecutive sites from 0 through 8 there are 143 values and 2,264 ordered equal-value pairs, and the largest dissociated subset has five sites. The signed enumeration gives

```math
 Z_U(z)=1+14z^3+10z^4+6z^5+42z^6+24z^7+8z^9 .
```

High measure can coexist with a collision. Let $`P=1+T+\cdots+T^{36}-2\sum_{j\in J}T^j`$, with

```math
 J=\{2,3,4,7,8,10,11,17,19,21,23,26,28,30,31,32,33,34\}.
```

Its reduction modulo two is the 37th cyclotomic polynomial, irreducible since two has order 36 modulo 37. An exact resultant computation gives $`|\mathop{\mathrm{Res}}(P,T^{128}-1)|\ge2^{293}`$ (the integer has 294 binary digits). The root product bounds this resultant by $`2^{36} M(P)^{128}`$, so $`M(P)>4`$. The product of the exterior root moduli computed at 60 decimal digits is $`4.88201494942588623205\ldots`$. On its first 37 consecutive positions the only nonzero signed relations are $`\pm P`$. Hence $`Z_U(z)=1+2z^{37}`$ and $`b_U=36/37`$ exactly.

## Both large-measure scales are attained

There are irreducible unit polynomials of arbitrarily large measure for which every dissociated subset of arbitrarily long intervals misses a fraction at least $`c(\log M)/M^2`$, with $`c>0`$ absolute. Start with a random subset $`D\subseteq\{0,\ldots,d\}`$, independently chosen at density one half. Set $`k=\lfloor(\log_2d)/2\rfloor`$. We will choose $`D`$ such that every set $`E\subseteq\{0,\ldots,2d-1\}`$ of $`k`$ erasures misses some translate $`D+j`$ with $`0\le j\lt d`$.

For a fixed $`E`$ consider the sets $`(E-j)\cap\{0,\ldots,d\}`$. Two can intersect only if their shift difference belongs to $`E-E`$. Greedy selection gives at least $`d/(k^2+1)`$ pairwise disjoint sets. Each has probability at least $`2^{-k}`$ to avoid $`D`$, and these events are independent. The probability that even one choice of $`E`$ meets every translate is at most

```math
       (2d)^k\exp\bigl(-d\,2^{-k}/(k^2+1)\bigr)=o(1/d).
```

The probability that $`|D|\lt d/3`$ is exponentially small. The binary polynomial with support $`D`$ is monic and irreducible of degree $`d`$ with probability $`(1+o(1))/(2d)`$. Indeed its distribution is uniform on $`2^{d+1}`$ polynomials, while the count of monic irreducibles of degree $`d`$ is $`d^{-1}\sum_{m\mid d}\mu(m)2^{d/m}`$. Hence there is a support $`D`$ with all three properties. It contains both endpoints for $`d>1`$.

For this fixed support use independent random signs and normalize $`f=\sum_{j\in D}\epsilon_j e^{ij t}/\sqrt{|D|}`$. The logarithmic integrability theorem for Rademacher Fourier series bounds the mean over signs and the circle of $`|\log|f||^2`$ by an absolute constant. Cauchy–Schwarz and averaging yield one signing for which the circle mean of $`\log|f|`$ is at least $`-C`$. Thus its signed polynomial $`P`$ satisfies $`e^{-C}\sqrt{|D|}\le M(P)\le\sqrt{|D|}`$, the upper bound by Parseval and Jensen. Reduction modulo two ensures irreducibility for this signing. After multiplying by its leading sign it is a monic unit polynomial, with $`M^2\asymp d`$. [Nazarov, Nishry and Sodin, Corollary 1.2](https://arxiv.org/pdf/1301.0529#page=3).

In every block of $`2d`$ consecutive positions a dissociated set must omit more than $`k`$ sites. Otherwise, extending its erasures to $`k`$ sites still leaves a translate of the support of $`P`$. Repeating in disjoint blocks gives the lower bound $`(k+1)/(2d)\gg(\log M)/M^2`$ on the erased fraction. In an interval of length $`l`$ divisible by $`d+1`$, independently putting zero or either sign of $`P`$ on disjoint blocks of length $`d+1`$ gives $`Z_U(1/2)\ge(1+2^{1-|D|})^{l/(d+1)}`$. The deficit of the collision entropy per site from $`\log2`$ is therefore at least $`(d+1)^{-1}\log(1+2^{1-|D|})\ge\exp(-O(M^2))`$. Together with (1), this identifies the order of the worst erasure fraction and the quadratic exponential scale of the collision deficit.
