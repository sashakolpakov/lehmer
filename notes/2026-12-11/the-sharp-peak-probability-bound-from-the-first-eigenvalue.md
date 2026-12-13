# The sharp peak probability bound from the first eigenvalue

Let $`p`$ be prime, $`y\in\mathbb F_p^\times`$ and $`n=\lfloor\log_2p\rfloor`$. Give each subset of the indexed powers $`1,y,\ldots,y^{n-1}`$ probability $`2^{-n}`$. Write $`\mu_n`$ for the law of its sum and set

```math
 A_n=-\frac1n\ln\max_z\mu_n(z),\qquad
 \lambda_n=\min_{a\ne0}\frac1n\sum_{i\lt n}\sin^2(\pi a y^i/p),\qquad
 U=\ln(1/\lambda_n).
```

Uniformly over these multipliers,

```math
   A_n\gg\frac{\ln(2+U)}{1+U},\qquad
   A_n\ge (\ln 2-o(1))\frac{\ln U}{U}\quad (U\to\infty).                 \tag{1}
```

The constant $`\ln2`$ in the peak estimate is optimal over all multipliers. The same lower bounds apply to the normalized collision entropy and the normalized log cardinality of the ordinary subset sums, since these quantities dominate $`A_n`$. In particular, any sequence with $`A_n\to0`$ satisfies

```math
       \ln(1/\lambda_n)\ge (\ln2-o(1))\frac{\ln(1/A_n)}{A_n}.
```

## Digit sets and a fractional translate bound

For an integer $`q\ge2`$ let $`Y_q(m)`$ count the sums of digits from zero through $`q-1`$ on the first $`m`$ sites. A mask $`D`$ of those sites is $`s`$-dissociated when all $`s^{|D|}`$ sums with digits zero through $`s-1`$ on the mask are distinct. Equivalently it admits no nonzero relation with coefficients of absolute value at most $`s-1`$. If $`b_s(m)`$ is the largest size of such a mask, digit-box compression gives, for $`q\ge s\ge2`$,

```math
             Y_q(m)\le Y_s(m)(q-s+1)^{b_s(m)}.                           \tag{2}
```

Also $`Y_s(m)\le Y_2(n)^{\lceil\log_2s\rceil}`$ by binary expansion. Set $`r=b_2(n)`$. Conditional on the digits off a largest binary mask, every sum has probability at most $`2^{-r}`$, so $`r\le n A_n/\ln2`$. The binary representatives selected by taking the lexicographically first word for each sum can shatter only dissociated masks. Indeed a later pattern on a mask could be replaced in any representative by an earlier pattern of equal sum. Thus the binary Sauer bound gives $`Y_2(n)\le\sum_{j\le r}\binom nj`$. In particular $`\ln Y_2(n)/n\ll A_n\ln(e/A_n)`$ when $`A_n\to0`$. [Digit-box compression, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md#starting-with-any-smaller-digit-box)

Let $`D`$ be an $`s`$-dissociated submask of size $`b\ge1`$ in the first $`m`$ positions. Write $`l=n-m+1`$. Whenever $`1\le k=\lfloor l/(2b)\rfloor\lt s`$, one has

```math
             \max_z\mu_n(z)\le
              \left(4^{-k}\binom{2k}{k}\right)^b
                     \le (1+k)^{-b/2}.                                  \tag{3}
```

To prove this, let $`f_i(a)=|\cos(\pi a y^i/p)|`$. Fourier inversion gives the bound $`\mathbb E_a\prod_{i\lt n} f_i(a)`$ for any atom. Each site occurs at most $`b`$ times in the $`l`$ translates $`u+D`$, $`0\le u\lt l`$. Since $`0\le f_i\le1`$, the integrand is bounded above by $`\prod_{u\lt l}(\prod_{i\in D}f_{i+u})^{1/b}`$. Hölder with all exponents $`l`$ bounds its mean by $`\mathbb E_a\prod_{i\in D} f_i(a)^{l/b}`$, using the permutation $`a\mapsto ay^u`$ in each factor. Decreasing the exponent to $`2k`$ increases the integrand. The Fourier support of $`\cos^{2k}(\pi t)`$ is the integer interval from $`-k`$ through $`k`$. The only frequency tuple contributing to the product average is zero, by $`s`$-dissociation. Its weight is the first bound in (3). The second follows by induction on $`k`$ using the consecutive-coefficient ratio $`(2k+1)/(2k+2)`$.

## An almost uniform wide-digit endpoint

Choose independent digits $`X_i`$ on $`\{0,\ldots,q-1\}`$ with probabilities proportional to $`\sin^2(\pi(j+1)/(q+1))`$. Let $`\nu_m`$ be the law of $`\sum_{i\lt m}X_i y^i`$ and write $`g=\sqrt{\nu_n}`$. Shifting one digit by one gives Hellinger affinity $`\cos(\pi/(q+1))`$ in its coordinate, by the first Dirichlet sine vector. Pushing the product laws forward increases affinity by Cauchy–Schwarz. For the lazy walk with Fourier eigenvalues $`1-n^{-1}\sum_{i\lt n}\sin^2(\pi a y^i/p)`$, the Dirichlet energy of $`g`$ is consequently $`O(q^{-2})`$. Thus the squared norm of its component orthogonal to constants is at most $`C e^U/q^2`$. Its affinity with the uniform law is the constant component's norm. Cauchy–Schwarz applied to the difference of the two probability densities as a difference of squares gives

```math
       \|\nu_n-\mathrm{Unif}\|_{\rm TV}\le C e^{U/2}/q.                 \tag{4}
```

If this distance is at most $`\delta\le1/2`$, the Shannon entropy of $`\nu_n`$ is at least $`(1-\delta)\ln p-\ln2`$. Indeed couple a uniform variable to the endpoint with error probability $`\delta`$, then condition on the error indicator. For every $`1\le m\le n`$,

```math
          \ln Y_q(m)\ge H(\nu_m)\ge (m/n)H(\nu_n).                      \tag{5}
```

The entropy increment $`H(\nu_{j})-H(\nu_{j-1})`$ equals the information the width-$`j`$ endpoint carries about $`X_0`$, since conditioning on $`X_0`$ leaves a translate of the shorter sum dilated by $`y`$. The next endpoint adds independent noise, so these increments decrease by data processing. Their prefix averages decrease as well.

## Choice of mask and sharpness

To prove the second assertion of (1), take any sequence $`U\to\infty`$. It suffices to consider subsequences with $`A_n=O(\ln U/U)`$. We have $`U\le 2\ln p+O(1)=O(n)`$, since each nonzero character reads nonzero residues at every site. Take

```math
      q=\lceil e^{U/2}\ln U\rceil,\qquad s=\lceil 10(1+U)\rceil,
      \qquad m=n-\lfloor n/\ln U\rfloor.
```

For large $`U`$ these satisfy $`q>s\ge2`$. By (4) and (5), $`\ln Y_q(m)\ge(1-o(1))\ln p`$. The binary mask and word-count bounds give $`\ln Y_s(m)/n\ll (\ln U)^3/U=o(1)`$. Consequently (2) gives an $`s`$-dissociated mask with

```math
      (2\ln2-o(1))\,n/U\le b_s(m)\le b_2(n)
                            \le O(n\ln U/U).                             \tag{6}
```

Apply (3) to this mask itself. The upper bound in (6) and $`l\ge n/\ln U`$ give $`k\gg U/(\ln U)^2\to\infty`$. The lower bound in (6) gives $`k\lt s`$. These checks also cover bounded $`n/U`$, where rounding the size of a mask down could lose a positive proportion. Now $`\ln(1+k)\ge(1-o(1))\ln U`$, and the first inequality in (6) proves the desired coefficient in (1).

For the bounded-$`U`$ part of (1), fix $`U\le U_0`$ and suppose $`A_n\to0`$. This forces $`n\to\infty`$ because a single nonzero fair digit already bounds every atom by $`1/2`$. Choose a fixed $`q\ge2`$ large enough that (4) is at most $`1/4`$. Equations (4) and (5) give $`\ln Y_q(n)\gg n`$, whereas binary expansion and the binary mask bound give $`\ln Y_q(n)=o(n)`$. This contradiction supplies the required positive lower bound on each compact interval of $`U`$. Combined with the uniform asymptote it yields the first assertion of (1).

Finally take $`y=1`$. Then $`\lambda_n=\sin^2(\pi/p)`$ and $`U=2n\ln2+O(1)`$. The endpoint is an ordinary binomial variable because $`n\lt p`$, with maximum mass $`2^{-n}\binom{n}{\lfloor n/2\rfloor}\asymp n^{-1/2}`$. Thus $`A_n U/\ln U\to\ln2`$. This establishes sharpness on the class of all multipliers. The example has multiplicative order one.

### Sharpness with growing multiplicative order

The coefficient in (1) is attained even along a sequence on which both the order and $`n/U`$ tend to infinity. Fix a power of two $`d`$ and take $`y`$ of order $`2d`$ modulo an arbitrarily large prime $`p`$. Such primes exist by choosing an even integer $`B`$ divisible by any prescribed finite set of primes. Each prime divisor of $`B^d+1`$ is new and $`B`$ has order $`2d`$ at it. Assume $`n^d\lt p`$ and $`n\ge2d`$.

Writing the powers in their $`d`$ signed directions gives independent translated binomial counts with group sizes $`m_j=n/d+O(1)`$. Their joint values remain distinct after reduction modulo $`p`$. Indeed any difference of two such values is represented by $`F(X)=\sum_{j\lt d}c_jX^j`$ with $`\sum_j|c_j|\le n`$. For a nonzero difference, the product of $`F(\zeta)`$ over the complex roots of $`X^d+1`$ is a nonzero integer, since $`X^d+1`$ is irreducible. Its absolute value is at most $`n^d`$, and $`F(y)=0`$ in the residue field would make it divisible by $`p`$. The product formula for binomial peaks now gives

```math
              n A_n=\tfrac d2\ln(n/d)+O(d).
```

For a nonzero frequency let $`z_j`$ be the centered integer representing $`ay^j`$ for $`0\le j\lt d`$, and put $`G(X)=\sum_{j\lt d}z_jX^j`$. At every root $`v`$ of $`X^d+1`$ modulo $`p`$ except $`v=y^{-1}`$, one has $`G(v)=a\sum_{j\lt d}(yv)^j=0`$ in the field. Multiplication by $`G`$ on the rank-$`d`$ integer ring $`\mathbb Z[X]/(X^d+1)`$ has rank one modulo $`p`$ by evaluation at the $`d`$ distinct roots. Its nonzero determinant is therefore divisible by $`p^{d-1}`$. Applying the arithmetic-geometric mean inequality and Fourier orthogonality on the complex roots gives

```math
   p^{d-1}\le\prod_{\zeta^d=-1}|G(\zeta)|
       \le\left(d^{-1}\sum_{\zeta^d=-1}|G(\zeta)|^2\right)^{d/2}
       =\left(\sum_{j\lt d}|z_j|^2\right)^{d/2}.
```

Every direction occurs at least $`\lfloor n/d\rfloor`$ times, so $`\lambda_n\gg d^{-1}p^{-2/d}`$ by the elementary sine lower bound on centered residues. In the other direction, partition the unit $`d`$-cube into $`\lfloor(p-1)^{1/d}\rfloor^d`$ equal boxes and use the difference of two of the $`p`$ frequency tuples in the same box. Its energy is $`O(p^{-2/d})`$ whenever $`p^{1/d}\ge4`$. Consequently $`U=2\ln(p)/d+O(\ln(2d))`$. Taking $`d\to\infty`$ and choosing primes with $`d\ln n=o(n)`$ gives $`A_n U/\ln U\to\ln2`$ and $`n/U\sim d/(2\ln2)`$. These explicit multipliers have order $`2d\ll\ln p`$.
