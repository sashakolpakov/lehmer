# Disjoint sets of sites for correcting arbitrary sparse words

## A finite bound for one input

Let $`x`$ be nonzero in a prime field, or in any field. Put

~~~math
 A_j=\sum_{i=0}^{j-1}\{0,x^i\},\qquad A=A_n,\qquad
 S=\ln|A|,\qquad Q=2S-\ln|A_{2n}|,\qquad \kappa=\ln|3A|-S ,
~~~

where $`3A=A+A+A`$. Use the parameters

~~~math
 R=\lceil S\rceil,\quad 8R\le m\le n,\quad
 L=\ln(m/R),\quad
 k=\left\lceil 8\left(1+\frac{Q+2\kappa}{L}\right)\right\rceil .
~~~

Here $`m`$ is an integer. No hypothesis on multiplicative order is needed.

**Theorem.** For every positive integer $`r`$ there are disjoint sets $`D_1,\ldots,D_r`$ of positions in $`[0,n)`$, each of size less than $`m`$, such that for every $`j`$ outside their union $`D`$ and **each** $`a=1,\ldots,r`$,

~~~math
        \boxed{\displaystyle
        x^j=\sum_{i\in D_a}v_i x^i,\qquad
         v_i\in\{0,\pm1\},\qquad |\mathrm{supp}\,v|\le 2k .}          \tag{1}
~~~

The sets can be fixed before choosing any targets. In particular, every integer word $`w`$ supported off $`D`$ with $`\|w\|_1\le r`$ can be corrected to zero by changing at most $`2kr`$ sites in $`D`$ from zero to $`\pm1`$. Indeed, give each signed occurrence of a target a separate set, even when one target occurs repeatedly. The corrections cannot overlap.

For $`r=1`$ this yields at least $`n-m+1`$ linearly independent signed relations of weight at most $`2k+1`$, since on the unreserved positions they have an identity submatrix. For larger $`r`$, each unreserved site admits $`r`$ such relations with pairwise disjoint supports away from that site.

## Forcing a collision among any $`m`$ positions

List any $`m`$ of the powers in increasing order of position. For any cut in this list, consider the prefix sums of all signed words with total zero. Let $`K`$ be the largest number of distinct sums at one cut. Then

~~~math
                         \ln K\le Q+2\kappa .                         \tag{2}
~~~

In fact pad each word with zeros to length $`n`$, and place the cut before position $`c`$ in the full word. Multiplying by $`x^{n-c}`$ places the two parts in two consecutive blocks of length $`n`$. Every prefix sum, after this invertible scaling, is the first entry of a pair in $`(A-A)^2`$ with shifted total zero, where the shifted total of $`(u,v)`$ is $`u+x^n v`$. Add each such pair to one fixed representative in $`A^2`$ of each member of $`A_{2n}`$. This is injective since the total recovers the representative. The output is in $`(A+A-A)^2`$, and $`-A`$ is a translate of $`A`$. This gives (2).

Use the same prefix counts as in the [finite collision transition](a-finite-transition-for-colliding-subsets-on-every-dense-mask.md#a-bound-from-the-binary-count-and-the-possible-prefix-readings), but work inside one large class of equal sums. Among the $`R`$-subsets of the list there is a class of size

~~~math
                N_R\ge e^{-S}\binom mR\ge e^{R(L-1)} .                \tag{3}
~~~

Fix one member as an anchor. At each cut the prefix sums within the class have at most $`K`$ possible values. Subtracting the anchor gives exactly the type of signed return used to define $`K`$.

We claim there is a nonempty signed return on the list of weight at most $`2k`$. Suppose otherwise. Each member of the class has its $`R`$ occupied positions in increasing order. Split them into consecutive groups of $`k`$ occupied positions, allowing the last group to be shorter. For each of the $`b=\lceil R/k\rceil-1`$ groups before the last, record its final position and the prefix sum through that position. The total is fixed, so the data recover the sum of each group. Each sum identifies its subset uniquely since two different subsets of at most $`k`$ sites with the same sum would give the forbidden return.

Hence $`N_R\le\binom mb K^b`$. This already contradicts (3) when $`b=0`$. Otherwise, since $`b\le R/k`$ and $`v\ln(emK/v)`$ increases up to $`m`$,

~~~math
      R(L-1)\le\ln N_R\le (R/k)(1+L+\ln k+\ln K).
~~~

By (2) and the choice of $`k`$ this implies $`kL/2\le 1+\ln k+kL/8`$, impossible for $`k\ge8`$, $`L\ge\ln8>2`$. Recording the cuts in increasing order avoids a factor of $`\ln m`$ per cut.

On the available sites choose an inclusion-maximal set having no nonempty signed return of weight at most $`2k`$. By the claim it has size less than $`m`$. Every other available site would create such a return on adjoining it, necessarily with coefficient $`\pm1`$ at that site. This proves (1). Remove the chosen set from the available sites and repeat $`r`$ times. All positions outside the final union were available at every step.

## The two-block loss on its own

Now take any prime $`p>2^{n-1}`$, any $`x`$ of order at least $`n`$ modulo $`p`$, and suppose $`s=S/n\to0`$. Put $`\ell=\ln(1/s)`$. Then

~~~math
                   \kappa=o(Q),\qquad Q/\ell\gg s^{-1/3}.             \tag{4}
~~~

Indeed the [common lift (1) and (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives a unit $`\beta`$ reducing to $`x`$, with native log count $`S'`$, fitted excess $`X'`$ and degree $`d\ge1`$ satisfying

~~~math
              S'-S=o(X'),\qquad X'\ll Q,\qquad d\ell\ll s^{1/3}Q .
~~~

Here $`X'`$ is $`S'-nH_G`$ there. In particular $`S'/n\to0`$. By the [native sumset estimate (25)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps), the log cardinality of the triple sumset at $`\beta`$ is at most $`S'+o(X')`$, since the degree of the fitted polynomial is $`o(X')`$ by (3) there. Reduction cannot increase cardinality, proving (4).

In particular, $`m=8R`$ gives one set of $`O(S)`$ sites on which every other power can be written with $`O(Q)`$ signed digits. When $`m/S\to\infty`$, the bound $`2k`$ in (1) can be improved to

~~~math
                    (2+o(1))\,Q/\ln(m/S).                            \tag{5}
~~~

Indeed $`L\to\infty`$ and $`L\le\ell=o(Q)`$. Any integer $`k\ge1`$ for which a list of $`m`$ positions has no return of weight at most $`2k`$ must satisfy $`k(L-2)\le 1+L+Q+2\kappa`$ by the class argument and $`\ln k\le k`$. Use the smallest integer above this bound on $`k`$ and repeat the construction. Taking $`m=n`$ in particular shows that a single nonempty signed return of weight at most $`(2+o(1))Q/\ell`$ is forced at every such input.

## Consequences for the original minimizing prime

Assume uniform exponential growth fails. Use the exceptional bands of the [linear mask theorem (1)](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length), whose indices have summable reciprocals. Outside them take any sufficiently large $`n`$ and any minimizing pair among primes of bit length $`n`$ and multipliers of order at least $`n`$. Then $`s\to0`$ and the [band bound (5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) gives $`Q\ll S s^{33/100}`$.

With $`m=8R`$ one can reserve $`O(rS)`$ sites and correct **every** integer input off these sites of coefficient one-norm at most $`r`$, using $`O(rQ)`$ signed digits. For example, take $`r=\lfloor s^{-1/6}\rfloor`$. The reserved fraction is $`O(s^{5/6})`$ and the weight of a correction is $`O(Ss^{49/300})`$, since $`33/100-1/6=49/300`$.

The estimate on $`Q`$ still allows the number of correcting digits to diverge. Uniform exponential growth remains open.
