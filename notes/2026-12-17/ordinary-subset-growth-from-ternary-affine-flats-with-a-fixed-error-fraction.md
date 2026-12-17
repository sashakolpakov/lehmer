# Ordinary subset growth from ternary affine flats with a fixed error fraction

Let $`p>3`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`Y`$ count the binary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. For $`u\in\mathbb F_3`$ take its centered integer representative $`[u]\in\{-1,0,1\}`$. Set

~~~math
       f(t)=\sum_{j=0}^{n-1}x^j[t_j]\pmod p,\qquad R=\{t:f(t)=0\}.
~~~

Write $`D`$ for the coordinatewise difference of two independent fair binary words, reduced modulo three. Let $`s`$ be the least support size of a nonzero return in $`R`$. If none exists then $`Y=2^n`$. Define

~~~math
                   \gamma_s=\ln2-\frac{\ln(1+2^{1-s})}{s}.
~~~

**Theorem.** Suppose $`K`$ affine flats in $`\mathbb F_3^n`$ together capture at least a fraction $`\eta>0`$ of the probability of $`D\in R`$. Suppose that on each flat a uniform point fails to belong to $`R`$ with probability at most $`\epsilon`$. For every integer $`k\ge1`$ with $`\epsilon<(2/3)4^{-k}`$,

~~~math
             \ln Y\ \ge\ n\,\frac{k}{k+1}\,\gamma_s-\ln(K/\eta).              \tag{1}
~~~

In particular at every multiplier of order at least $`n`$, one percent errors on each flat allow any fixed $`\kappa<3\gamma_5/4=0.51076669\ldots`$ in $`K/\eta\le e^{\kappa n}`$. The resulting positive exponent is at least $`\min(1/55,3\gamma_5/4-\kappa)`$. Indeed $`1/100< (2/3)4^{-3}`$, and a nonzero return of size at most four already gives $`Y>e^{n/55}`$. As $`\epsilon\to0`$ at any rate, the bound approaches the exponent $`\gamma_s`$ of the exact-flat estimate. The capture probability uses the binary difference law, while the error fraction uses uniform measure on each individual flat. [Exact-flat estimate and earlier approximate bound](how-many-ternary-affine-subspaces-can-describe-the-ordinary-collisions.md) · [All-prime short-return estimate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## Isolating one varying direction

Parametrize a flat $`U`$ by an affine injection from $`\mathbb F_3^d`$. Group the nonconstant coordinate functions by proportionality of their nonzero linear parts. In a group for the projective direction $`L`$, each coordinate has the form $`\pm(L(t)+c_j)`$, where a representative linear form $`L`$ is fixed for this group. The group's contribution to $`f`$ is a function $`h_L(L(t))`$. Call $`L`$ active if $`h_L`$ is nonconstant. Suppose there are $`M`$ active directions spanning dimension $`r>0`$. For any $`y\in\mathbb F_p`$, the uniform error probability on the flat satisfies

~~~math
               \Pr_U(f\ne y)\ \ge\ \frac23\,2^{-2\lfloor M/r\rfloor}.         \tag{2}
~~~

To see this, put $`b=\lfloor M/r\rfloor`$. Make $`b`$ successive passes through the active directions, removing a basis of the span of the remaining ones at each pass. After the passes, the remaining span $`F`$ has rank less than $`r`$. Otherwise each removed basis and the remaining set would have at least $`r`$ elements, exceeding $`M`$. Fix an original active direction $`L`$ outside $`F`$.

All other active directions can be covered by at most $`2b`$ linear hyperplanes of the dual parameter space which avoid $`L`$. Cover $`F`$ by one such hyperplane. In the removed basis containing $`L`$, one hyperplane suffices for the other directions. In each other removed basis $`A`$, one suffices if $`L`$ lies outside its span. Otherwise the expression of $`L`$ in $`A`$ has at least two nonzero coefficients, since the original directions were projectively distinct. Place two such basis members in different parts of a partition of $`A`$. Neither part spans $`L`$, giving two hyperplanes. Empty parts cause no difficulty.

For each covering hyperplane choose a parameter vector $`w`$ whose annihilator it is. Apply the commuting differences $`\Delta_w F(t)=F(t+w)-F(t)`$ to $`f(t)-y`$. A single difference kills every term whose linear form lies in its hyperplane. For $`L`$ the parameter change $`L(w)`$ is nonzero. On the space of mean-zero functions $`\mathbb F_3\to\mathbb F_p`$, taking the difference at either nonzero step is invertible: its kernel consists of constants, and a mean-zero constant is zero since $`p>3`$. Thus the resulting function is nonzero, has mean zero and depends only on $`L(t)`$. One may include a hyperplane avoiding $`L`$ if all the other groups are absent, ensuring at least one difference. A nonzero mean-zero function on three points is nonzero on at least two of them. Each difference can at most double the support size, which proves (2).

It follows that any flat meeting the hypothesis of (1) has $`r\le M/(k+1)\le n/(k+1)`$, including the case $`r=0`$. More precisely $`U\cap R`$ is a disjoint union of at most $`3^r`$ affine flats contained in $`R`$, by fixing the values of a basis of active forms. The probability estimate can retain a smaller factor than this count.

## Sharing hyperplanes between independent sets

In (2) one can replace the exponent $`2b`$ by

~~~math
                  L(b)=\min\{2b,\ b+1+\lceil\log_3 b\rceil\}.
~~~

For a removed independent set which excludes $`L`$ but spans it, call the $`h\ge2`$ basis members occurring in its expansion candidates. Choose a uniform parameter vector $`w`$ subject to $`L(w)=1`$. The values of the candidate forms, multiplied by their nonzero expansion coefficients, are uniform subject to their sum being one. The probability they are all nonzero is $`(2^h-(-1)^h)/3^h\le1/3`$. Indeed the counts of strings of $`h`$ signs in $`\mathbb F_3`$ with sum one or minus one are equal, and the count at one is $`(2^h-(-1)^h)/3`$, by the two-state recursion for the zero and nonzero sums. For $`h=2,3`$ the probability is exactly $`1/3`$ and it decreases thereafter.

There are at most $`b-1`$ such independent sets. With $`a=\lceil\log_3 b\rceil`$ independent choices of $`w`$, the expected number of sets in which no candidate vanishes on any choice is at most $`(b-1)3^{-a}<1`$. The corresponding $`a`$ hyperplanes can therefore jointly cover a candidate from every such set. On removing that candidate, the remaining basis members fit in one hyperplane avoiding $`L`$. Each of the $`b`$ removed bases now costs at most one additional hyperplane, and $`F`$ costs one. The same difference argument proves the refinement.

Thus (1) even holds when $`\epsilon<(2/3)2^{-L(k)}`$, since $`L(b)`$ is nondecreasing. At $`k=3`$ the new threshold is $`1/48`$, so a two percent error still gives the cover exponent $`3\gamma_5/4`$. As $`\epsilon\to0`$, write $`T=\log_2(2/(3\epsilon))`$. On any inexact flat with that error bound the refined (2) implies $`b\ge T-O(\ln(2+T))`$, hence $`r/n\le(1+o(1))/T`$.

## Binary difference mass of an approximate flat

Each inactive group contains at least $`s`$ physical sites. In detail, let $`A_j`$ be the sum of the signed weights at the sites with offset $`j\in\mathbb F_3`$ in that group. Its one-variable contribution is $`\sum_j A_j[u+j]`$. This has mean zero, and if it is constant, evaluating its three values gives $`A_0=A_1=A_2`$. If the common sum is zero, an occupied offset class gives a nonempty signed return. Otherwise subtract two offset classes to get one. This yields the stated site count.

Choose $`r`$ active directions forming a basis of their span and extend them to a dual basis of all $`d`$ parameters using inactive coordinate groups. This is possible by injectivity of the parametrization. The joint values of this basis run through $`\mathbb F_3^d`$ exactly once. The $`D`$-mass of a point $`u`$ is $`2^{-n}2^{-|\mathop{\mathrm{supp}}u|}`$. Drop the nonzero-entry penalties outside the chosen groups. On a chosen group of size $`a`$ with offset counts $`a_0,a_1,a_2`$, summing the penalties over its three values costs

~~~math
           2^{-a}(2^{a_0}+2^{a_1}+2^{a_2})\le1+2^{1-a}.
~~~

The upper bound follows by concentrating all $`a`$ offsets in one class. Each active basis group therefore costs at most two. Each inactive basis group costs at most $`1+2^{1-s}`$, and there are at most $`(n-r)/s`$ of them by their disjoint sets of sites. Multiplying gives

~~~math
                       \Pr(D\in U)\le \exp(-\gamma_s(n-r)).                 \tag{3}
~~~

The collision probability $`\Pr(D\in R)`$ is at least $`1/Y`$ by Cauchy–Schwarz. Sum (3) over the $`K`$ flats and use their captured fraction $`\eta`$ and the rank bound from (2) to obtain (1). The argument also holds for an arbitrary list of nonzero prime-field weights with its own $`s`$. A uniform positive rate for every eligible multiplier would still require control of the number, capture and error of flats describing its actual returns.
