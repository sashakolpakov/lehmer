# How the degree of a lift bounds the unshifted matrix diameter at each prime

Let $`n=\lceil\log_2 p\rceil`$, $`Q=\ln p`$, and let $`A`$ be the binary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbf F_p`$. Write $`L=\ln|A|`$ and $`h=L/n`$. For $`c\in\mathbf F_p`$ let $`D_c`$ be the undirected diameter of $`{\rm SL}_2(\mathbf F_p)`$ for the letters $`g_{c+a}=\left(\begin{smallmatrix}c+a&-1\\1&0\end{smallmatrix}\right)`$, $`a\in A`$. Take an absolute $`\kappa>1`$ such that a ball of radius $`s`$ containing $`p^\eta`$ points gives $`D_c\ll s\eta^{-\kappa}`$ for $`0<\eta\le1`$ and sufficiently large balls. The same $`\kappa`$ occurs throughout. Repeated applications of Helfgott's product theorem give such an exponent. [Helfgott, Theorem 1.1](https://arxiv.org/pdf/1303.0239#page=3)

At every sufficiently large prime and every multiplier of order greater than $`p^{1/3}`$, put $`R=\ln n/\ln\ln n`$ and $`F(v)=v^{3/2}/\sqrt{\ln v}`$ for $`v\ge3`$. For sufficiently small $`h`$ all offsets satisfy

```math
 D_c\ll h^{-1}\min\left\{h^{-1},\ 1+\frac{\ln(2n)}{F(\ln(1/h))}\right\}^{\kappa-1}.      \tag{1}
```

For $`h`$ bounded below the diameters are bounded. In particular, at all these marks, uniformly in $`c`$,

```math
 D_c\ll R^{\kappa+2}
          \left(\frac{\ln\ln R}{\ln R}\right)^{(\kappa-1)/2}.                                  \tag{2}
```

Direct tripling from the alphabet and Dobrowolski's inequality give $`O(R^{3\kappa})`$ with the same tripling exponent. Formula (1) applies at individual primes, including exceptions to estimates averaged over primes or offsets. It still allows unbounded diameter.

## Degree and height in an individual characteristic

Suppose a monic irreducible integral polynomial $`P`$ of degree $`d\le n`$ has $`P(x)=0\pmod p`$. Take a complex root $`\alpha`$, set $`H=\ln M(P)`$, and put $`S=L+nH+d\ln(2n)`$. Then uniformly in these data,

```math
 D_c \ll \frac{Q}{L}
         \min\left\{\frac{Q}{L},\frac{S}{L}\right\}^{\kappa-1}.                                  \tag{3}
```

To prove this, use all digits $`b=\sum_{j=0}^{n-1}e_j\alpha^j`$ with integer coefficients $`0\le e_j\le k`$, where $`k`$ is a sufficiently large absolute constant. Their set $`B`$ contains at least $`|A|`$ elements by reduction. The first $`d`$ powers are linearly independent over $`\mathbb Q`$, so $`|B|\ge(k+1)^d`$. At every embedding label each digit as exterior if its modulus is at least four, and otherwise by a cell of diameter less than one in a fixed partition of that disk. There are at most $`C^d`$ joint label vectors with absolute $`C`$. Taking $`k+1\ge C^2`$ yields one class with at least $`|B|^{1/2}`$ digits. Their native continued fractions of each fixed length have distinct projective values. At exterior embeddings the modulus of each nonempty tail is at least three by induction. Equality of two continued fractions would put their leading digits at distance at most $`2/3`$ there, and at distance below one at all other embeddings. Their difference must vanish by the integral norm. An exterior embedding exists whenever the class has at least two digits, by the same norm argument. One cancels the common first letter and repeats. [Native continued-fraction separation](the-diameter-of-the-matrix-group-generated-by-binary-sums-and-inversion.md#unshifted-continued-fractions-at-a-small-unit)

At an embedding $`\sigma`$ each letter matrix has maximum row-sum norm at most $`(1+kn)\max(1,|\sigma\alpha|)^{n-1}`$. For two words of length $`m\ge1`$ and any nonzero entry difference $`w`$ of their matrices this gives

```math
 \ln|N(w)|\le d\ln 2+m[(n-1)H+d\ln(1+kn)]\le C_1 m S .
```

If $`S\le Q/(4C_1)`$, take $`m=\lfloor Q/(2C_1 S)\rfloor\asymp Q/S`$. Distinct words remain distinct as matrices at the marked prime, since a nonzero difference divisible at the mark has norm divisible by $`p`$. Every chosen letter costs at most $`2k+6`$ original graph steps, for any offset. In fact its digit reduces to a sum of $`k`$ binary digits, each upper unipotent with binary parameter costs two steps using $`0\in A`$, and $`g_0`$ costs six using $`0,1\in A`$. The radius $`O(m)`$ ball therefore contains at least $`\exp(mL/2)`$ elements. Applying the product theorem with $`\eta\asymp L/S`$ yields $`D_c\ll(Q/L)(S/L)^{\kappa-1}`$. At every prime the radius-one ball gives $`D_c\ll(Q/L)^\kappa`$. If $`S>Q/(4C_1)`$ the latter estimate is within an absolute constant of the minimum in (3). The ball count gives $`D_c\gg Q/L`$ throughout.

At high order and sufficiently small $`h`$, the inverse estimate supplies a marked irreducible polynomial with $`H\ll h`$ and $`d\ll nh/F(\ln(1/h))`$. Its original width is $`\lfloor\log_2p\rfloor`$, where the log support is at most $`L`$ and the width differs by at most one. Using a constant multiple of $`h`$ for the rate changes $`F(\ln(1/h))`$ by a bounded factor. Its degree bound gives $`d\le n`$ for small enough $`h`$. Substitution in (3) gives (1). [Marked degree and height estimate](../2026-12-11/how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)

The mark is nontorsion in characteristic zero, so $`H\ll h`$ and Dobrowolski's lower bound give $`h^{-1}\ll R^3`$. If $`h^{-1}\le R`$ then (1) is $`O(R^\kappa)`$. Otherwise $`F(\ln(1/h))\ge F(\ln R)`$, and $`\ln n=O(R\ln R)`$ gives $`1+\ln(2n)/F(\ln R)\ll R\sqrt{\ln\ln R/\ln R}`$. This proves (2). [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

## Multipliers with sublinear period

There is a pointwise sharp bound in another range. Fix $`0<u<1`$. Whenever the multiplicative order $`r`$ of $`x`$ satisfies $`r\le n^u`$, every sufficiently large prime and every offset satisfy

```math
                         D_c\asymp_u Q/L.                                                        \tag{4}
```

Lift $`x`$ to a primitive $`r`$th root $`\zeta`$, whose cyclotomic polynomial has degree $`d=\varphi(r)\le r`$ and log measure zero. Every binary digit in this field has all conjugates of modulus at most $`n`$. The norm of a nonzero digit difference is at most $`(2n)^d<p`$ since $`n^u\ln(2n)=o(Q)`$. Thus native digits inject. Each of the first $`d`$ powers of $`\zeta`$ occurs at least $`\lfloor n/r\rfloor`$ times, and the powers are linearly independent over $`\mathbb Q`$. Hence $`L\ge d\ln(1+\lfloor n/r\rfloor)\ge (1-u)d\ln n`$. Formula (3) now gives (4). The argument includes $`x=1`$, where $`|A|=n+1`$.
