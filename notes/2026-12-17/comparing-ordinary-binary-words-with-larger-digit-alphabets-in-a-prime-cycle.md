# Comparing ordinary binary words with larger digit alphabets in a prime cycle

Write $`Y_m(x)`$ for the number of sums of subsets of $`1,x,\ldots,x^{m-1}`$ in $`\mathbb F_p`$, where $`x\ne0`$. For $`s\ge1`$ and an integer $`b\ge0`$ define

~~~math
 Q_b(s,x)=\left\{\sum_{i=0}^{s-1} c_i x^i: 0\le c_i\le b,\ c_i\in\mathbb Z\right\}.
~~~

**Theorem.** At every prime and all integers $`k,s\ge1`$,

~~~math
 \ln Y_{ks}(x)\ \ge\ \ln |Q_b(s,x)|
                      -s\ln\left(1+\frac{4b}{k+1}\right).                 \tag{1}
~~~

In particular, the number of distinct sums with digits $`0,\ldots,k`$ on a short block is at most $`5^s`$ times the number of distinct ordinary binary sums on the $`k`$ consecutive blocks. This holds for any number of collisions among the digit words. For $`k`$ large relative to $`b`$, the logarithmic loss per site is at most $`4b/(k+1)`$.

More generally, take any homomorphism $`\phi:\mathbb Z^s\to G`$ into a finite abelian group and put $`C=\phi(\{0,1\}^s)`$ and $`Q_b=\phi(\{0,\ldots,b\}^s)`$. Inequality (1) holds with the sum of $`k`$ automorphic images of $`C`$ in place of the ordinary support. In the prime cycle these automorphisms are multiplication by $`x^{js}`$ for $`0\le j<k`$. Translates of an arbitrary pattern of exponents work whenever the $`k`$ copies occupy disjoint positions in the original word.

## A local Brunn–Minkowski inequality

Let $`A\subseteq G`$ be nonempty. Fix any positive integer $`L`$. For $`t\in G`$ pull $`A`$ back to the integer box by setting

~~~math
 S_t=\{z\in\{0,\ldots,L-1\}^s:t+\phi(z)\in A\},\qquad n_t=|S_t|.
~~~

Then $`\sum_t n_t=|A|L^s`$. For every nonempty $`S_t`$,

~~~math
 |S_t+\{0,1\}^s|\ge(n_t^{1/s}+1)^s .
~~~

Indeed the union of unit cubes $`S_t+[0,1]^s`$ has volume $`n_t`$. Adding another unit cube gives $`S_t+[0,2]^s`$, which is the union of the unit cubes indexed by $`S_t+\{0,1\}^s`$ with disjoint interiors. Apply the continuous Brunn–Minkowski inequality to the first union and the unit cube. Every index of this enlarged box maps under $`z\mapsto t+\phi(z)`$ into $`A+C`$. Summing the number of such indices over $`t`$ costs at most $`|A+C|(L+1)^s`$, including when many indices have the same image. [Brunn–Minkowski for compact sets, Theorem 1.41](https://sites.math.washington.edu/~rothvoss/lecturenotes/AsymptoticConvexGeometry.pdf#page=30)

Let $`M_L`$ be the largest number of points of $`\{0,\ldots,L-1\}^s`$ with any one image under $`\phi`$. Then $`n_t\le |A| M_L`$. Thus the displayed lower bound for each nonempty slice is at least $`n_t(1+(|A|M_L)^{-1/s})^s`$. Summing and taking roots yields

~~~math
 |A+C|^{1/s}\ge\frac{L}{L+1}\left(|A|^{1/s}+M_L^{-1/s}\right).           \tag{2}
~~~

Choose one representative of each image in $`Q_b`$ from its defining integer box. Adding each representative to a single fiber of size $`M_L`$ gives disjoint sets of integer points, since the images of these translates in $`G`$ differ. All the points are in $`\{0,\ldots,L-1+b\}^s`$. Consequently

~~~math
                   M_L |Q_b|\le (L+b)^s .                                \tag{3}
~~~

This is the step that permits arbitrary folding of the large digit box.

## Iterating with the size of each box chosen separately

Write $`q=|Q_b|^{1/s}`$ and let $`y_j`$ be the $`s`$th root of the support size after adding $`j`$ images of $`C`$, divided by $`q`$. Automorphisms preserve the bounds (2) and (3). Starting from the singleton zero gives

~~~math
 y_0=1/q,\qquad
 y_{j+1}\ge \frac L{L+1}\left(y_j+\frac1{L+b}\right)
 \quad\text{for every integer }L\ge1 .
~~~

For $`b\ge1`$ we claim $`y_j\ge t/(t+4b)`$ with $`t=j+1`$. The initial bound follows from $`q\le b+1`$. For the induction choose $`L=\lfloor(t+3b)/2\rfloor`$. Substitution reduces the claim at the next step to

~~~math
       (t+3b)^2-(2L-t-3b)^2-(t+1)(t+4b)\ge0.
~~~

The left side is at least $`(2b-1)t+9b^2-4b-1>0`$. Taking $`j=k`$ gives (1). The case $`b=0`$ follows from $`|Q_0|=1`$.

## Application to an injective block

When $`\phi`$ is injective on $`\{0,\ldots,L-1\}^s`$, (2) has $`M_L=1`$. Iterating with this same $`L`$ gives

~~~math
 Y_{ks}(x)^{1/s}\ge L-(L-1)\left(\frac L{L+1}\right)^k .
~~~

In particular the right side is $`(1-o(1))(k+1)`$ when $`k/L\to0`$. This also follows by writing it as $`1+\sum_{j=1}^k (L-1)L^{j-1}/(L+1)^j`$. For the earlier restricted prime class take

~~~math
 s=\left\lfloor\frac{m}{(\ln m)^2\ln\ln m}\right\rfloor,\qquad
 k=\lfloor m/s\rfloor,\qquad L=m+1 .
~~~

The digit sums are distinct on these $`s`$ positions. Dropping any unused final positions gives the direct lower bound

~~~math
             \ln Y_m(x)\ge (2-o(1))\frac{m}{(\ln m)^2}.                   \tag{4}
~~~

The earlier Fourier collision argument gave leading coefficient one here. Even if the $`0,\ldots,m`$ digit box has only $`(m+1)^s e^{-E}`$ distinct images, (1) gives the same right side in (4) less $`E`$. Indeed its per-site lower bound before subtracting $`E/s`$ is $`\ln(m+1)-\ln(1+4m/(k+1))=\ln k-O(1)`$. [Restricted class and earlier lower bound](the-natural-prime-cycle-minimum-at-almost-every-range-of-ordinary-widths.md#an-unconditional-lower-bound-on-the-restricted-class)

## A necessary condition inside a slow prime cycle

Suppose $`p>m`$ and $`g=(\ln Y_m(x))/m\to0`$ along a sequence. Set $`v=\ln(1/g)`$, $`s=\lfloor mg/\sqrt v\rfloor`$ and $`k=\lfloor m/s\rfloor`$. Here $`mg\ge\ln(m+1)`$ because each nonzero summand grows a proper subset of the prime cycle by at least one. In particular $`s\to\infty`$ and $`k\sim\sqrt v/g`$. By (1),

~~~math
 |Q_k(s,x)|\le 5^s Y_m(x)=\exp((1+o(1))mg).
~~~

At least one fiber among the $`(k+1)^s`$ digit vectors has size at least $`(k+1)^s/|Q_k(s,x)|`$. If its affine span over $`\mathbb Q`$ has dimension $`r`$, some $`r`$ coordinate projections determine every point of that span. The fiber has at most $`(k+1)^r`$ points. There are therefore at least $`r`$ rationally independent coefficient differences vanishing at $`x`$, each with entries of magnitude at most $`k`$, where

~~~math
              s-r\le\frac{mg+s\ln 5}{\ln(k+1)}
                   \le (1+o(1))\frac{mg}{\ln(1/g)}.                      \tag{5}
~~~

These relations all come from one fiber in the short block. The proof applies to every pattern of $`s`$ positions admitting $`k`$ disjoint translates in the original word. Inequality (4) still has a vanishing exponent after division by $`m`$. The desired absolute positive exponent on the restricted class remains open.
