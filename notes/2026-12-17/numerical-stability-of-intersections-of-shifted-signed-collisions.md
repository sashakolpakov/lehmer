# Numerical stability of intersections of shifted signed collisions

At a prime $`p`$, fix $`x\ne0`$ and any width $`n\ge1`$. Write $`Y_n(x)`$ for the number of ordinary subset sums from $`1,x,\ldots,x^{n-1}`$. An observed signed collision is the difference $`c\in\{-1,0,1\}^n`$ of two different binary words with equal endpoint. Given complex weights $`v=(v_0,\ldots,v_{n-1})`$ with $`\max_i|v_i|=1`$, measure every pair of observed collisions, allowing the same collision twice, by

~~~math
                       \left|\sum_{i=0}^{n-1}v_i c_i c'_i\right|.
~~~

**Theorem.** If all these measurements are strictly below $`\exp[-2000(\ln(2n))^2]`$, then

~~~math
                           Y_n(x)\ge 2^{\lfloor n/3\rfloor+1}.          \tag{1}
~~~

This holds at every prime and needs no order restriction. The required precision grows quadratically in the logarithm of the width. The result also holds for subset sums along an automorphism orbit of a nonzero element of an abelian group. The earlier exact theorem used parity checks on intersections of unsigned masks. The weights and measurements here are archimedean, and the signs of the two collisions enter each measurement. [Exact binary span theorem](when-bitwise-intersections-of-collision-masks-span-the-binary-cube.md)

If all binary sums are distinct then (1) already holds. Otherwise let $`s`$ be the least span of a collision, counting the difference of its largest and smallest changed indices. Shift a shortest collision to start at zero. Its coefficient word $`c_0,\ldots,c_s`$ has $`|c_0|=|c_s|=1`$ and will be continued by zero outside $`[0,s]`$. All its translates fitting inside the word are observed collisions. If $`n<3s`$, then $`Y_n(x)\ge2^s`$ proves (1), by injectivity on the first $`s`$ sites. For $`n\ge3s`$ we prove the following uniform stability estimate for **every** signed coefficient word with these endpoint conditions and every $`v\in\mathbb C^n`$:

~~~math
 \|v\|_\infty\le\exp\!\big(2000(\ln(2s))^2\big)E,\qquad
 E=\max_{0\le h,h'\le n-1-s}
       \left|\sum_{i=0}^{n-1}c_{i-h}c_{i-h'}v_i\right|.                \tag{2}
~~~

Taking $`\|v\|_\infty=1`$ proves the theorem. Only measurements of translates of this one word are needed for (2).

## Analytic identities for the overlaps

Set $`W(T)=\sum_{j=0}^s c_jT^j`$ and $`G_k(z)=\sum_{j\ge0}c_j c_{j+k}z^j`$ for $`k\ge0`$. For $`0<t\le1/16`$ put $`R=1-t`$ and $`K=\lceil8\ln(8/t)/t\rceil`$. There are holomorphic functions $`B_k(z)=\sum_{a\ge0}b_{k,a}z^a`$ on $`|z|<R`$ satisfying

~~~math
 \sum_{k=0}^K B_k(z)G_k(z)=1,\qquad
 \sum_{k=0}^K\sum_{a\ge0}|b_{k,a}|(1-2t)^a\le t^{-34}.              \tag{3}
~~~

To see why a simultaneous inverse is possible, expand the product

~~~math
 W(T)W(z/T)=G_0(z)+\sum_{k\ge1}\big(T^k+(z/T)^k\big)G_k(z).
~~~

For $`|z|\le R`$ take $`|T|=\sqrt R`$. The mean of the logarithm of the modulus of each of the two factors on this circle is nonnegative by Jensen's formula and $`|W(0)|=1`$. This includes $`z=0`$, when the second factor is constant. Thus the maximum of the product modulus is at least one. On the other hand $`|G_k(z)|\le t^{-1}`$, and the part with $`k>K`$ has modulus at most $`4t^{-2}e^{-tK/2}\le1/2`$, since $`1-\sqrt R\ge t/2`$. The sum of the absolute weights of the terms through $`K`$ is at most $`5/t`$. We obtain $`\max_{0\le k\le K}|G_k(z)|\ge t/10`$ throughout this disk.

For completeness, write $`D(z)=\sum_{k=0}^K|G_k(z)|^2`$ and $`f_i=\overline{G_i}/D`$. Then $`\sum G_i f_i=1`$. For a continuous function $`u`$ on the closed disk of radius $`R`$ put

~~~math
 \mathcal Tu(z)=\frac1\pi\int_{|w|\lt R}\frac{u(w)}{z-w}\,dA(w).
~~~

This operator has supremum norm at most four because the translated disk is contained in the disk of radius two about zero. The Cauchy–Pompeiu formula gives $`\bar\partial\mathcal Tu=u`$ in the open disk, in distributions. Set

~~~math
 B_i=f_i-\sum_jG_j\mathcal T(f_j\bar\partial f_i-f_i\bar\partial f_j).
~~~

Since $`\sum G_j\bar\partial f_j=0`$, each $`B_i`$ has vanishing distributional $`\bar\partial`$ and is holomorphic. Antisymmetry in $`i,j`$ gives $`\sum G_iB_i=1`$. [Cauchy–Pompeiu formula](https://math.berkeley.edu/~avizeff/complex_analysis_S26/lecture_12.html)

Here are explicit norm bounds. On $`|z|\le R`$ one has $`K+1\le t^{-4}`$, $`|G_i'|\le t^{-2}`$, $`D^{-1}\le100t^{-2}\le t^{-4}`$, and $`|\bar\partial D|\le t^{-7}`$. These give $`|f_i|\le t^{-5}`$, $`|\bar\partial f_i|\le t^{-6}+t^{-16}\le t^{-17}`$ and $`|B_i|\le t^{-5}+8t^{-27}\le t^{-29}`$. Cauchy's coefficient bound on disks increasing to radius $`R`$ yields $`|b_{i,a}|\le t^{-29}R^{-a}`$. Summing the geometric weights and using $`K+1\le t^{-4}`$ proves (3).

## Recovering both ends of the finite word

The two translates starting at $`h,h+s`$ intersect at the single index $`h+s`$. Hence $`|v_i|\le E`$ on $`s\le i\le n-1-s`$. In particular the interval from $`s`$ to $`2s-1`$ is known to this accuracy when $`n\ge3s`$.

Start with $`M=s`$, $`B=E`$. Suppose all entries from $`M`$ through $`2s-1`$ have absolute value at most $`B\ge E`$. For $`M\ge M_0=2^{16}`$ choose $`t=64\ln(2M)/M`$. Then $`t\le1/16`$, $`K\le M/2`$, and $`(1-2t)^{-M}\le(2M)^{192}`$. For the bound on $`K`$, use $`\ln(8/t)\le\ln(2M)`$. The bound on the power uses $`-\ln(1-2t)\le3t`$.

Truncate $`v`$ to $`v^{\lt M}=(v_0,\ldots,v_{M-1})`$. Let $`S`$ be the forward shift on this vector, extending it by zeros at indices at least $`M`$. For $`\lceil M/2\rceil\le j<M`$ and $`0\le k\le K`$, the two translates with starts $`j-k,j`$ fit: the first start is nonnegative and the second is at most $`s-1`$. Their full measurement is the modulus of $`\sum_a c_a c_{a+k}v_{j+a}`$. Every omitted index upon truncation lies between $`M`$ and $`2s-1`$. Therefore

~~~math
          |(G_k(S)v^{\lt M})_j|\le E+(s+1)B .
~~~

Substitute the nilpotent shift in (3), using Taylor coefficients only through degree $`M-1`$. To recover index $`j\ge\lceil M/2\rceil`$, the forward shifts in $`B_k(S)`$ only use indices at least $`j`$. Thus the recovered entries are bounded by

~~~math
 t^{-34}(1-2t)^{-M}(E+(s+1)B)\le (2s)^{229}B .
~~~

The hypothesis on the known tail is now valid with $`M`$ replaced by $`\lceil M/2\rceil`$ and this enlarged $`B`$. There are at most $`1+\log_2s`$ such stages.

At the final $`M<M_0`$ use $`G_0`$ alone, whose constant coefficient equals one. In descending order, each new entry has magnitude at most $`E+(s+1)B`$ plus the sum of the magnitudes already recovered between its index and $`M-1`$. This last stage costs at most the factor $`2^M(s+2)`$. Altogether the logarithm of the loss is at most

~~~math
             229(1+\log_2s)\ln(2s)+\min(s,M_0)\ln2+\ln(s+2)
             \le 2000(\ln(2s))^2 .
~~~

For the last inequality the first term is $`229(\ln(2s))^2/\ln2`$. For $`s\ge4`$ the function $`s/(\ln(2s))^2`$ is increasing, and the ratio $`\min(s,M_0)\ln2/(\ln(2s))^2`$ is below $`400`$ by evaluating at $`M_0`$. The three smaller integers also satisfy the bound.

This controls the left edge. Reverse both $`c`$ and $`v`$. The starting index $`h`$ of a translate becomes $`n-1-s-h`$, so reversal preserves $`E`$. The same argument controls the right edge with the identical loss. Together with the known central interval this proves (2). The conclusion leaves the uniform subset-sum question open for multipliers where every normalized weight vector yields larger measurements.
