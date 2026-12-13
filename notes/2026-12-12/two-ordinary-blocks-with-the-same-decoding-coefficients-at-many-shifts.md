# Two ordinary blocks with the same decoding coefficients at many shifts

Write $`S_w(x)`$ for the binary subset sums of $`1,x,\ldots,x^{w-1}`$ at a nonzero element of the prime field $`\mathbb F_p`$. Let $`m,l\ge1`$, $`N=ml`$ and put

```math
A=S_m(x),\qquad B=S_l(x^m),\qquad M=|A||B|.
```

At every integer delay $`j\ge N`$, the ordinary window satisfies

```math
                 |S_{j+N}(x)|>\tfrac12\min(M,p).                   \tag{1}
```

The endpoints counted in (1) use only the two length-$`N`$ windows starting at $`0`$ and $`j`$. In particular $`M>p`$ implies $`S_{4N}(x)=\mathbb F_p`$.

There is also an exact result with one choice of coefficients for an entire interval of delays. Let $`D_A=(A-A)\setminus\{0\}`$, $`D_B=(B-B)\setminus\{0\}`$, $`R=D_A/D_B`$, and $`h=\mathop{\mathrm{ord}}_p(x)`$. If an integer $`L\ge1`$ satisfies $`(L+1)|R|\le h`$, there are fixed $`a\in D_A`$ and $`b\in D_B`$ such that **every** map

```math
            (u,v)\longmapsto bu+x^j av,\qquad (u,v)\in A\times B,
            \qquad 1\le j\le L,                                    \tag{2}
```

is injective. At each $`N\le j\le L`$ a translate of its image lies in the two ordinary windows. The hypothesis holds, for example, if $`(L+1)3^{m+l}\le h`$, since each signed word on $`k`$ sites takes at most $`3^k`$ values. One can also use $`|R|<M^2`$. Thus at a mark with $`h\ge p^c`$ and $`M=p^{o(1)}`$, the same coefficients work at every positive delay through $`p^{c-o(1)}`$.

## Fitting a signed multiple in an ordinary window

Write $`b=\sum_{k<l}\delta_kx^{mk}`$ with $`\delta_k\in\{-1,0,1\}`$. For $`u=\sum_{i<m}\epsilon_i x^i`$ with binary digits, each coefficient of $`bu`$ is $`\delta_k\epsilon_i`$ at its own site $`mk+i`$. Adding the fixed sum of $`x^{mk+i}`$ over all $`i`$ in the rows with $`\delta_k=-1`$ makes every digit binary. Thus $`bA`$ translates into $`S_N(x)`$. For $`a\in D_A`$, the same proof, complementing columns corresponding to negative digits of $`a`$, translates $`aB`$ into $`S_N(x)`$. It suffices to fix one signed representation of each coefficient. The conclusion holds for every representation of the variable endpoints.

For $`j\ge N`$ the two sets of sites are disjoint. Consequently a translate of $`bA+x^j aB`$ lies in the ordinary support on these two windows for every $`(a,b)\in D_A\times D_B`$. No averaging has taken place in this inclusion.

## Averaging the determined directions

For a nonzero $`s`$ let $`E(s)`$ count the ordered pairs of points of $`A\times B`$ with the same value of $`u+sv`$. The diagonal contributes $`M`$. Each ordered choice with $`u\ne u'`$ and $`v\ne v'`$ collides for exactly one nonzero $`s`$. For $`K=|R|`$ and any $`t\in\mathbb F_p^\times`$ this gives

```math
 \sum_{s\in tR}(E(s)-M)\le M(|A|-1)(|B|-1).
```

Take $`t=x^j`$ and choose $`s=t a/b`$ with at most the mean number of collisions. Cauchy–Schwarz and the two-window inclusion give the more precise bound

```math
          |S_{j+N}(x)|\ge\frac{M K}{K+(|A|-1)(|B|-1)}.             \tag{3}
```

If $`M<p`$, the Cartesian direction theorem of Di Benedetto, Solymosi and White, with horizontal and vertical directions removed, gives $`K\ge M-\min(|A|,|B|)>(|A|-1)(|B|-1)`$. Both sets contain $`0`$ and $`1`$. If $`M>p`$, pigeonholing $`u+sv`$ shows $`R=\mathbb F_p^\times`$. In this case $`(|A|-1)(|B|-1)/(p-1)<M/p`$, since $`p(|A|+|B|-1)>M`$. Equation (3) exceeds $`pM/(p+M)>p/2`$. The equality $`M=p`$ is impossible because $`p`$ is prime and the factors are at least two. This proves (1). For $`j=N`$ in the case $`M>p`$, the sets $`S_{2N}(x)`$ and $`x^{2N}S_{2N}(x)`$ each occupy more than half the field, so their sum covers it. [Di Benedetto, Solymosi and White, Theorem 1](https://arxiv.org/abs/2001.06994)

An earlier coverage argument also averages projections for $`M>p`$. It clears the resulting signed coefficients using distinct root-of-unity multiples of the product generators. Here the positions $`mk+i`$ and their delayed copies give binary digits at one prescribed multiplier. [Coverage with distinct products](../../solved-conjectures/research/lehmer-mahler-measure/full-prime-field-coverage-from-exceptional-binary-multipliers.md#covering-with-distinct-products)

## One pair for successive delays

Choose any coset of $`\langle x\rangle`$ that meets $`R`$. Its $`r`$ occupied sites have cyclic successive gaps summing to $`h`$, including the wraparound gap and using the gap $`h`$ if $`r=1`$. Some gap has length at least $`h/r\ge L+1`$. At the occupied endpoint before that gap, write the element as $`a/b`$. Then $`x^ja/b\notin R`$ for $`1\le j\le L`$. A collision between distinct points in (2) would give

```math
                      x^j a/b=(u-u')/(v'-v)\in R.
```

Both differences would be nonzero. This proves simultaneous injectivity. For a single prescribed delay $`j\ge N`$ it suffices that $`x^jR\ne R`$, which holds in particular if $`\mathop{\mathrm{ord}}_p(x^j)>|R|`$. Finiteness then gives an $`a/b\in R`$ with $`x^ja/b\notin R`$.

## The gain at a logarithmic word length

At physical width $`n=2ml`$ the exact product contributes at most $`\log 2\sqrt{n/2}`$ to the logarithmic lower bound beyond the larger individual support. Indeed the gain is $`\min(\log|A|,\log|B|)\le (\log 2)\min(m,l)`$. The dimension bound is attained when $`x=2`$, $`m=l`$ and $`2^{2m^2}<p`$. Both axis words are injective by binary expansion before reduction, so the two logs equal $`m\log 2`$. The explicit choice $`a=b=1`$ at $`j=N`$ gives an injective map since the two inputs occupy disjoint binary positions below $`2N`$. One may take $`m=\lfloor\sqrt{(\log_2p-1)/2}\rfloor`$, giving a logarithmic-scale ordinary window. More generally, any layout that assigns a different ordinary site to every sum of an axis position from $`I`$ and one from $`J`$ uses at least $`|I||J|`$ sites. It obeys the same square-root bound up to the number of copies of the layout.

Consequently an application of (1) or (2) to a single layout can supply a uniform positive linear coefficient in $`\log|S_n(x)|`$ only if an individual axis already supplies one. The exact statement at many delays describes independent decoding for the two inputs at each delay. Several simultaneously tested projections may still have a relation when their inputs are all added together. For example, at a root of $`x^2=x+1`$ and with all three input alphabets $`\{0,1\}`$, any nonzero signed difference from each alphabet is $`\pm1`$. Changing the sign of a binary input only translates its two choices. The three-site sum still has a collision, while all three two-site sums are injective when $`x,x^2\notin\{1,-1\}`$. For every fixed $`0<c<1/2`$, this example occurs with order exceeding $`p^c`$ at a positive proportion of the primes in every sufficiently large dyad $`(X,2X]`$. The primes $`p\equiv 1\bmod 5`$ split $`T^2-T-1`$ by quadratic reciprocity. For each $`k`$ the nonzero integer $`R_k=\mathop{\mathrm{Res}}(T^2-T-1,T^k-1)`$ has $`\log|R_k|=O(k)`$ by the two real roots. A root of order at most $`(2X)^c`$ makes $`p`$ divide the product of the $`R_k`$ through that cutoff. At most $`O(X^{2c}/\log X)`$ primes in the dyad divide the product, whereas the fixed progression contributes asymptotically $`X/(4\log X)`$ primes. [Prime number theorem in fixed arithmetic progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf)
