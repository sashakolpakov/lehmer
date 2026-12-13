# Native directions and reflected blocks of Salem trace sums

Let $`\alpha`$ be a nontorsion algebraic unit with reciprocal irreducible minimal polynomial of degree $`2d`$. Write $`K=\mathbb Q(\alpha)`$, $`F=\mathbb Q(\alpha+\alpha^{-1})`$, $`\iota(\alpha)=\alpha^{-1}`$ and $`H=\log M(\alpha)`$. Put $`S_n(u)=\{\sum_{j=0}^{n-1} e_j u^j:e_j\in\{0,1\}\}`$ for $`n\ge1`$. At a nonsplit reduction $`\alpha\mapsto x\in\mathbb F_{p^2}\setminus\mathbb F_p`$ with $`x^p=x^{-1}`$, shifting the starting exponent rotates the kernel of the scalar trace. Below an explicit width all these kernels preserve the native directions of word differences. For a fixed Salem number less than two, a window centered at exponent zero attains half the unshifted support exponent.

## Simultaneous lifting of directions

Let $`\mathcal D_n=S_n(\alpha)-S_n(\alpha)`$. If
```math
                     (n-1)H+d\log(2n^2)\lt\log p,
```
all nonzero elements of $`\mathcal D_n`$ have nonzero reductions. For any two such differences $`U,V`$, their reductions are proportional over $`\mathbb F_p`$ precisely when $`U,V`$ are proportional over $`F`$. This holds at every nonsplit reduction satisfying the inequality, in all archimedean signatures.

Indeed $`W=U\iota(V)-V\iota(U)`$ vanishes precisely when $`U/V\in F`$. Modular proportionality puts $`W`$ in the kernel of the surjection $`\mathbb Z[\alpha]\to\mathbb F_{p^2}`$. For nonzero $`W`$ its principal ideal in this order has index $`|N_{K/\mathbb Q} W|`$, divisible by $`p^2`$. At an embedding with $`z=\sigma(\alpha)`$ the signed words give
```math
 |\sigma W|\le 2n^2\max(|z|,|z|^{-1})^{n-1},\qquad
 \log |N_{K/\mathbb Q}W|\le 2d\log(2n^2)+2(n-1)H .
```
The width inequality rules this out. The same argument for $`U`$ alone uses $`|N_{K/\mathbb Q}U|\le n^{2d}e^{(n-1)H}`$. Conversely a vanishing native determinant reduces to zero, which gives proportionality since $`\iota`$ reduces to Frobenius on this order.

For every starting phase $`a`$, two binary sums have the same scalar trace after multiplication by $`x^a`$ exactly when their difference reduces to the line $`\ker(v\mapsto x^a v+x^{-a}v^p)`$. If any nonzero native difference $`V`$ is killed, the entire equality partition is given by differences lying in $`FV`$. Otherwise the projection is injective on the distinct native sums. This statement is simultaneous over a full period, irrespective of the size of $`a`$.

If $`q`$ is the order of $`x`$, a nonzero reduced difference $`u`$ is killed only at $`x^{2a}=-u^p/u`$. Thus at most $`\gcd(2,q)(|\mathcal D_n|-1)`$ of the $`q`$ phases lose any native value. In fact
```math
                       |\mathcal D_n|\ll_\alpha n^{2d} e^{(n-1)H}.
```
In the Minkowski embedding each real coordinate and each real or imaginary part at a complex place has absolute value at most $`n\max(1,|z|)^{n-1}`$. Cover the box by cubes of side $`1/2`$. Two distinct algebraic integers in one cube would have difference of absolute value less than one at every embedding, contradicting its integer norm. Multiplication of the coordinate bounds gives the estimate.

## The support of a reflected Salem window

Suppose $`\alpha=\lambda`$ is a fixed Salem number with $`1\lt\lambda\lt2`$, so $`H=\log\lambda`$. At **any** reduction of the trace order $`\mathbb Z[\lambda+\lambda^{-1}]`$ to $`\mathbb F_p`$, write $`C_j`$ for the image of $`\lambda^j+\lambda^{-j}`$. For $`0\le k\lt n`$ set $`L=\max(k,n-1-k)`$. Uniformly over these primes, reductions and positions,
```math
 \log\left|\left\{\sum_{j=-k}^{n-1-k}e_j C_j:e_j\in\{0,1\}\right\}\right|
   =\min(LH,\log p)+O_\lambda\big(\log(2+\min(n,\log p))\big).
```
The statement includes both split and nonsplit reductions. Only the direction theorem above requires the nonsplit hypothesis.

Write $`T_j`$ for the native binary support of the positive traces through $`j`$, with $`T_0=\{0\}`$. At the expanding real embedding the successive positive terms $`c_j=\lambda^j+\lambda^{-j}`$ satisfy $`\sup_j(c_j-\sum_{i=1}^{j-1}c_i)\lt\infty`$, because $`\lambda\lt2`$. In passing from $`T_{j-1}`$ to its union with $`c_j+T_{j-1}`$, the largest gap is bounded by the maximum of the previous largest gap and $`c_j-\sum_{i=1}^{j-1}c_i`$ (start at $`j=1`$). The span is at least $`\lambda^j`$, so $`|T_j|\gg_\lambda\lambda^j`$.

A nonzero difference in $`T_j-T_j`$ has absolute norm in $`F`$ at most $`(2j)^d\lambda^j`$. It therefore survives every reduction to $`\mathbb F_p`$ when $`jH+d\log(2j)\lt\log p`$. The window contains the reduced $`T_j`$ for every $`j\le L`$, by retaining the longer side of zero. Put $`s=\min(L,(\log p)/H)`$. Taking the nonnegative part of $`\lfloor s-(d/H)\log(2+2s)-1\rfloor`$ for $`j`$ gives the claimed lower bound, using $`T_0`$ when $`j=0`$.

For the upper bound each positive index through $`L`$ occurs at most twice after reflection, and the zero term contributes an optional $`2`$. The native values have magnitude $`O_\lambda(\lambda^L)`$ at the expanding trace place and $`O(L+1)`$ at each of the remaining $`d-1`$ real places. Covering this box by cubes of side $`1/2`$ bounds the support by $`O_\lambda(\lambda^L(L+1)^{d-1})`$. Its reduction also has at most $`p`$ values. These estimates yield the stated error on both sides of $`LH=\log p`$.

For $`n=\lceil C\log p\rceil`$ with fixed $`0\lt CH\lt1`$, the window beginning at zero has support $`p^{CH+o(1)}`$, while centering it at zero gives $`p^{CH/2+o(1)}`$. At a nonsplit reduction, the ordinary binary support has size $`p^{CH+o(1)}`$ as well. Its scalar image gives the lower bound, and the embedding box for $`S_n(\lambda)`$ gives the upper bound. Thus the square-root loss in recovering an ordinary support from scalar projections is attained by an actual logarithmic window. The general comparison uses the two adjacent trace windows, which differ by just their end terms. [Trace-power comparison](binary-subset-sums-of-the-reciprocal-trace-powers.md#comparing-the-two-finite-field-counts)

There are eligible primes exhibiting both this loss and generic injectivity. For a fixed reciprocal $`\alpha`$, Frobenius inversion gives nonsplit reductions on a positive proportion of primes in every large dyadic interval $`(X,2X]`$. Among them only $`O_\alpha(X/\log^3 X)`$ primes can have order below $`\sqrt X/\log X`$. Indeed such a prime divides one of the norms $`N_{K/\mathbb Q}(\alpha^j-1)`$ up to that cutoff, and the sum of their logarithms is $`O_\alpha(X/\log^2 X)`$. If $`CH\lt1/2`$, the direction count at every surviving reduction leaves a proportion $`1-o(1)`$ of phases injective on the distinct native sums. For Salem $`\lambda`$, the single centered phase still has the half exponent. The estimates fix the source before sending $`p`$ to infinity. The exponent itself involves $`H`$, so varying the starting phase supplies no positive lower bound uniform over Salem numbers. [Frobenius inversion and the every-prime Lehmer criterion](testing-lehmer-on-the-nonsplit-norm-one-tori.md#trace-and-frobenius)
