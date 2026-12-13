# Separating the factors of a short signed recurrence at a prime

Let $`P`$ be a monic irreducible integer polynomial of degree $`d`$ with $`1<M(P)\le m_0<2`$, where $`M`$ is the Mahler measure. There is a monic multiple $`Q`$ of $`P`$ with coefficients in $`\{-1,0,1\}`$, constant term of absolute value one, and degree at most $`k\asymp_{m_0}d\log(2d)`$. For every other monic irreducible factor $`A`$ of $`Q`$ of degree $`j`$,

```math
 \log|\mathrm{Res}(P,A)|\ll_{m_0} k+d\log(k+1)+\sqrt{dj}\log(k+1).       \tag{1}
```

Thus the reductions of $`P`$ and $`A`$ have disjoint root sets in $`\overline{\mathbb F}_p`$ if the right side, with its implied constant, is less than $`\log p`$. This separates every factor for $`d(\log(2d))^{3/2}=o(\log p)`$. For the factors of a recurrence realized on a low-energy window of powers modulo $`p`$, its degree supplies another bound on $`j`$. In that application $`d=o(\log p/\log\log p)`$ suffices, with arbitrary multiplicities in $`Q`$.

## A mixed resultant from two root sets

For $`z\in\mathbb C`$ write $`u(z)=z/\max(1,|z|)^2`$. If $`0<\rho<1`$, then

```math
 |z-w|\le\max(1,|z|)\max(1,|w|)\,|1-u(z)\overline{u(w)}|
 \le\max(1,|z|)\max(1,|w|)\frac{2}{1+\rho}
                    |1-\rho u(z)\overline{u(w)}|.                       \tag{2}
```

When exactly one point lies outside the disk the first inequality is an equality. With both points inside, squaring gives the difference $`(1-|z|^2)(1-|w|^2)\ge0`$. Reflection gives the case of two exterior points. For the second inequality the maximum of $`|(1-t)/(1-\rho t)|`$ on the closed disk occurs at $`t=-1`$.

For a monic squarefree integer polynomial $`F`$ of degree $`a`$, put $`h_F=\log M(F)`$. For $`k\ge2`$ set $`\rho=1-1/k`$ and define

```math
 E(F)=\sum_{m\ge1}\frac{\rho^m}{m}
                   \left|\sum_{F(z)=0}u(z)^m\right|^2 .
```

Expanding the logarithm expresses this as $`-\sum_{z,w}\log|1-\rho u(z)\overline{u(w)}|`$. The diagonal contributes at most $`a\log k`$. Summing (2) over the ordered pairs of distinct roots bounds the off-diagonal contribution by $`2(a-1)h_F+a(a-1)/k-\log|\mathrm{disc}(F)|`$, since $`\log(2/(1+\rho))\le1/k`$. The discriminant is a nonzero integer, so

```math
 E(F)\le 2(a-1)h_F+a(a-1)/k+a\log k.                                  \tag{3}
```

Now let $`H=\log M(P)`$ and $`G=\log M(A)`$. Summing (2) on the two different root sets and bounding the mixed logarithmic series by Cauchy–Schwarz gives

```math
 \log|\mathrm{Res}(P,A)|\le jH+dG+dj/k+\sqrt{E(P)E(A)}.                  \tag{4}
```

All series used here converge absolutely. The two discriminants in (3) can be used separately even when either polynomial occurs repeatedly in a larger polynomial.

## Choosing the signed multiple

At each archimedean embedding a binary sum $`\sum_{i<t}b_i\alpha^i`$ at a root of $`P`$ has modulus at most $`t\max(1,|\alpha|)^{t-1}`$. Two distinct sums cannot lie in the same product of real-coordinate cubes of side $`1/2`$, since their difference would have absolute norm strictly between zero and one. Counting cubes bounds the number of sums by $`(8t)^dM(P)^t`$. Choose $`k\ge2`$ comparable to $`d\log(2d)`$ with a sufficiently large constant depending only on $`m_0`$. Then $`2^k>(8k)^d m_0^k`$. Subtract two binary words with equal sums, remove the initial power of $`X`$ and normalize the leading sign. The resulting $`Q`$ has the specified endpoints and $`P\mid Q`$, since $`P(0)\ne0`$.

Jensen's inequality on the unit circle and Parseval give $`M(A)\le M(Q)\le\sqrt{k+1}`$. As $`d,j\le k`$, equation (3) gives $`E(P)\ll_{m_0}d\log(k+1)`$ and $`E(A)\ll j\log(k+1)`$. Substitution in (4) proves (1). If $`P`$ occurs just once, differentiating $`Q=P R`$ gives the sharper elementary bound

```math
 \log|\mathrm{Res}(P,A)|\le kH+2d\log(k+1).
```

Indeed $`\prod_{P(z)=0}Q'(z)`$ equals the product of the signed discriminant of $`P`$ and $`\mathrm{Res}(P,R)`$, nonzero integers whose product is divisible by $`\mathrm{Res}(P,A)`$. Each derivative has magnitude at most $`(k+1)^2\max(1,|z|)^k`$.

Multiplicity and common reductions both occur for signed words. For $`P=X^3-X-1`$ and $`A=X^2-X+1`$, the product $`P^2 A=X^8-X^7-X^6+X^4-X^3+X+1`$ has signed coefficients. The resultant is $`7`$, and both factors vanish at $`5\bmod 7`$. Indeed $`P\equiv-X-2\bmod A`$ and $`A(-2)=7`$.

## The rank of the observed recurrence

Let $`x\in\mathbb F_p^\times`$ be a root of $`P`$, and let $`z_i`$ be the centered integer representative of $`\xi x^i`$ for $`\xi\ne0`$. Suppose $`n>2k`$ and $`S=\sum_{i=0}^{n-1}(z_i/p)^2\le1/[4(k+1)]`$. Every shifted recurrence with coefficients of $`Q`$ in this window holds exactly over the integers by Cauchy–Schwarz and divisibility by $`p`$. Extend by $`Q`$ to a bilateral rational sequence and write $`D`$ for its monic minimal recurrence, of degree $`r`$. It divides $`Q`$ and has $`D(x)=0\bmod p`$. The determinant of the two shifted Hankel matrices gives

```math
 1\le M(D)^{\,n-2r+1}\le p(2\sqrt S)^r
         \le p(k+1)^{-r/2},\qquad r\le\frac{2\log p}{\log(k+1)}.        \tag{5}
```

For the middle inequality, each column in the determinant pencil has Euclidean norm at most $`2p\sqrt S`$ on the unit circle, and its integer coefficients have a common factor $`p^{r-1}`$. The primitive power resultant divides the pencil after removing this factor. [Proof of the determinant inequality](the-relative-kazhdan-constant-of-translation-and-one-dilation.md#uniform-control-when-the-multiplier-varies).

At least one irreducible factor $`A`$ of $`D`$ vanishes at $`x`$. If $`A\ne P`$, then $`p\mid\mathrm{Res}(P,A)`$. Take $`j\le r`$ from (5) in (1). The resulting upper bound is

```math
 \log|\mathrm{Res}(P,A)|\ll_{m_0}
     k+d\log(k+1)+\sqrt{d\log p\log(k+1)}.                              \tag{6}
```

Whenever $`d\log(2d)=o(\log p)`$ the right side is $`o(\log p)`$. In particular this holds for every sequence $`d=o(\log p/\log\log p)`$. Thus $`P\mid D`$ and (5) forces $`(n-2r+1)H\le\log p`$. More quantitatively the same divisibility holds for $`d\log(2d)\le c(m_0)\log p`$ with a sufficiently small positive constant $`c(m_0)`$. The argument uses only the individual factor resultants and also covers primes dividing the discriminant of $`Q`$.
