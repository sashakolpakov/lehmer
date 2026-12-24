# The cost of random coefficient parities at one prime

## A question about finite cyclic groups

Let $p$ be an odd prime of bit length $n$, $`x\in\mathbb F_p^\times`$, and $v$ a positive integer. Sample $\epsilon$ uniformly from $`\{0,1\}^v`$. Define

~~~math
       D_v(\epsilon)=\min\left\{\|a\|_2:
          a\in\mathbb Z^v,\quad a_i\equiv\epsilon_i\bmod 2,\quad
          \sum_{i=0}^{v-1}a_i x^i=0\bmod p\right\}.
~~~

There is always a solution since $p$ is odd. The question is whether the mean square of the coefficients can be kept bounded for a positive fraction of parity patterns.

For example let $p=7,x=2,v=3$. The squared minimum is zero for the all-even pattern and three for the all-odd pattern, using $1+2+4=7$. For each pattern with one odd coordinate it is five, attained by a cyclic shift of $(1,0,-2)$. For each pattern with two odd coordinates it is six, attained by a cyclic shift of $(1,-1,2)$. Cyclic shifts preserve vanishing since $2^3=1\bmod7$, and no shorter choice works since neither a single signed power nor two distinct signed powers sum to zero.

**Criterion.** The following assertions are equivalent.

1. For some $c>0$, for every sufficiently large $p$ and every $x$ of order at least $n$, the first $n$ powers have at least $e^{cn}$ distinct binary sums.
2. For some integer $A\ge1$ and constants $B,\delta>0$, for every sufficiently large $p$ and every $x$ of order at least $n^2$,

~~~math
                \Pr\{D_{An}(\epsilon)\le B\sqrt{An}\}\ge\delta .      \tag{1}
~~~

3. The same test holds with $\delta=1$ for some $A,B$.

We give quantitative estimates in both the original and an enlarged interval. Write

~~~math
  S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
       s=S/n,\quad L=\ln(1/s).
~~~

For inputs with $x$ of order at least $n$ and $s\to0$, take the [scale at the original width](the-common-scale-for-a-binary-translation-and-mixing.md#a-threshold-measured-at-the-original-width)

~~~math
   \tau=\max_R\frac{\ln p-t_n(R)}{\deg R},\qquad b=(\ln p)/\tau .
~~~

Here $R$ runs over monic integer polynomials of degree in $[1,n)$ with unit constant term and $R(x)=0\bmod p$, and $`t_n(R)`$ is the log volume of its fitting coefficient shifts. We have $\tau\gg L/s$ and $b\to\infty$ as justified below.

**Theorem.** For any fixed $A\ge1$ and all $n\le v\le An$, uniformly in this range,

~~~math
       \Pr\left\{D_v(\epsilon)\le\sqrt v\,
                       \exp(c_A L/s)\right\}\le \exp(-c_A b).        \tag{2}
~~~

In the [larger digit range (1)](separating-the-cyclotomic-part-with-an-individual-correction-at-each-prime.md#large-digits-at-one-multiplier), $L/s$ in the left side can be replaced by $L/s^{4/3}$. At $v=n$ we also have $`D_n(\epsilon)\ll \sqrt b\,e^\tau`$ for **every** pattern.

The following more precise result applies when $s^{4/3}\ln n/L\to0$. It includes the cubic scale $s=O((\ln\ln n/\ln n)^3)$. Let $d$ be the least degree of a nontorsion algebraic unit of log Mahler measure at most one whose minimal polynomial vanishes at $x$. Put $u=(\ln p)/d$. Then $b\sim d$, $\tau\sim u$ and $u/\ln n\to\infty$. For any fixed $`0<\eta<1`$ and any $`B_n`$ satisfying $`\ln B_n/\ln n\to\infty`$ and $`\ln B_n\le(1-\eta)u`$,

~~~math
 \boxed{\begin{aligned}
 \Pr\{D_v(\epsilon)\le B_n\}
      &=2^{-d-O_A(d\ln n/\ln B_n)},
 \\ \Pr\{D_v(\epsilon)\le\exp((1+\eta)u)\}&=1
                          \qquad\text{eventually}.
 \end{aligned} \tag{3}
~~~

The error in the first exponent is subtracted and nonnegative. Thus below the indicated transition almost exactly $d$ bits of information are lost, even if the allowed coefficient norm varies by many orders of magnitude.

## Parity classes of a general lattice

Let $\Gamma$ be a rank-$`v`$ lattice in Euclidean space. We recall a construction of its filtration. Among its positive rank sublattices minimize log determinant divided by rank and choose a largest-rank minimizer. It is primitive, and existence follows by discreteness of exterior powers. Project orthogonally off its span and repeat on the projected lattice. The resulting orthogonal blocks have dimensions $`r_i`$ and log determinants $`r_i\lambda_i`$ with $`\lambda_i`$ strictly increasing. In fact the lift of a sublattice from the quotient adds both rank and log determinant to those of the previous minimizer. A next slope no larger than the preceding one would contradict its choice.

Each projected block lattice $`L_i`$ scaled by $`e^{-\lambda_i}`$ has determinant one and is weakly stable, meaning every sublattice has determinant at least one. Its dual has the same property by the determinant formula for primitive annihilators. For any sublattice $M\subseteq\Gamma$ of rank $v-k$,

~~~math
             \ln\det M\ge \text{sum of the smallest }v-k
                              \text{ slopes, with repetitions}.      \tag{4}
~~~

Indeed, projecting off the first block splits off $M$ intersected with that block. The determinant of $M$ is at least the product of the determinant of the intersection and that of the projection, since projection off the whole block contracts at least as much as projection off just the intersection. Iterate and use weak stability. Equality is attained at the filtration cuts.

Let $D$ be the shortest length in a uniform class of $\Gamma/2\Gamma$. Write $`\lambda_1',\ldots,\lambda_v'`$ for the repeated slopes in increasing order. We claim, with absolute constants,

~~~math
 \begin{aligned}
      D^2&\le C\sum_{j=1}^v e^{2\lambda_j'}\qquad\text{always},
   \\ \Pr\left\{D^2\le c\sum_{j=1}^{v-k}e^{2\lambda_j'}\right\}
        &\le e^{-c k}\qquad (1\le k\lt v).
 \end{aligned} \tag{5}
~~~

For the first line the [covering theorem of Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4) in the Euclidean ball gives covering radius at most $`C\sqrt{r_i}e^{\lambda_i}`$ for $`L_i`$, using the Gaussian mean norm at most $`\sqrt{r_i}`$. To find a representative reduce successively by $2\Gamma$ starting at the last block. At each step subtract a lift of the required vector of $`2L_i`$ without changing any later component. The squared bounds add by orthogonality.

For the second line take any collection of classes of fraction $\delta>0$. Choose shortest representatives and let $V$ be uniform on them. Write $`V_i`$ for its orthogonal components. The projection onto any suffix of blocks $i\ge l$ has entropy at least

~~~math
                  \left(\sum_{i\ge l}r_i\right)\ln2-\ln(1/\delta)
~~~

because the projection onto the suffix lattice is surjective, also modulo two. Each projected class has the same number of preimages among all classes.

For a sufficiently large absolute $a$, the Gaussian sum over the projected suffix with weight $`\exp(-a\sum_{i\ge l} e^{-2\lambda_i}\|V_i\|^2)`$ is at most $`\exp((\ln2)\sum_{i\ge l}r_i/2)`$. Indeed sum first over the earliest remaining component with the later components fixed. Its values form a translate of $`L_l`$, and the centered sum is maximal by Poisson summation. Repeat and use the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on the scaled blocks. Comparing entropy with cross entropy against the normalized Gaussian gives, for every suffix,

~~~math
         \sum_{i\ge l}e^{-2\lambda_i}\mathbb E\|V_i\|^2
                \ge c_0\sum_{i\ge l}r_i-a^{-1}\ln(1/\delta),
                \qquad c_0=(\ln2)/(2a).
~~~

If $\ln(1/\delta)\le k(\ln2)/2$, the right side can be replaced by $`c_0(\sum_{i\ge l}r_i-k)_+`$. Multiply these inequalities by $`e^{2\lambda_l}-e^{2\lambda_{l-1}}`$ with the initial preceding exponential taken to be zero, and sum. The left side becomes $`\mathbb E\|V\|^2`$. The right side becomes $`c_0\sum_{j=1}^{v-k}e^{2\lambda_j'}`$. This proves (5), taking $c$ strictly smaller than $`c_0`$.

There is a reverse count at every filtration cut. If the $k$ largest slopes consist of whole blocks, the fraction with $`D^2\le C\sum_{j=1}^{v-k} e^{2\lambda_j'}`$ is at least $2^{-k}$. Indeed apply the first part to the initial sublattice of rank $v-k$. It is primitive, so its classes inject into $\Gamma/2\Gamma$.

## The lattice of the prime and its largest slope

Take $`\Gamma_v=\{a\in\mathbb Z^v:\sum a_i x^i=0\bmod p\}`$. It has determinant $p$. Reduction modulo two identifies $`\Gamma_v/2\Gamma_v`$ with the full binary cube since the index is odd. Thus (5) applies to $`D_v`$. The slopes are nonnegative, since the first is nonnegative by integrality, and their sum with multiplicities is $\ln p$.

The last slope is the smallest price $T$ making the whole lattice a minimizer of $`\ln\det M+(v-\mathop{\mathrm{rank}}M)T`$, by (4) and equality at cuts. By the [upper threshold proof](the-common-scale-for-a-binary-translation-and-mixing.md#above-the-threshold), it is at most $\tau+16$ at width $n$, and hence at all widths $v\ge n$ by the two padding inclusions. Indeed the two paddings of a full-rank minimizer span the next ambient space, and saturation in the relation lattice then gives the whole lattice. By convexity on $[0,\tau+16]$,

~~~math
                 \sum_{j=1}^v e^{2\lambda_j'}
                   \le v+\frac{e^{2(\tau+16)}-1}{\tau+16}\ln p .
~~~

The first line of (5) gives the asserted upper bound and the same bound for $v\le An$ with a constant depending on $A$.

Here $b\to\infty$. Otherwise some maximizing $R$ would have bounded degree since $`t_n(R)\ge0`$. Its log measure is at most $`(\ln p)/(n-\deg R)<1`$ eventually by Jensen on orthogonal residuals, so only finitely many polynomials can occur. Take a fixed irreducible factor vanishing at $x$ along a subsequence. It is nontorsion by the order condition. At width $\lfloor n/4\rfloor$ every binary relation lifts to this factor by the norm bound $`n/4+O(\ln n)<\ln p`$ for the log absolute norm. A fixed nontorsion unit has exponentially many binary readings since a conjugate has modulus greater than one and every $`k`$th position is dissociated for a sufficiently large fixed $k$. This contradicts $s\to0$.

## Excluding a cheap fraction at every slow input

For $n\le v\le An$ there is a sublattice of $`\Gamma_v`$ of codimension $f$ with log determinant $`O_A(ns)`$ where

~~~math
      f\ll ns/L,\qquad
      f\ll ns^{4/3}/L\quad\text{under the additional rate bound}.    \tag{6}
~~~

For the first assertion take the fitting shifts of the [common polynomial with excess estimate (6)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). For the second use the [polynomial without cyclotomic factors in (16)](separating-the-cyclotomic-part-with-an-individual-correction-at-each-prime.md#back-to-the-prime-cycle) and the width comparison there. Both polynomials have log measure at most $s$.

By (4) the $f$ largest slopes sum to at least $`\ln p-O_A(ns)`$. Delete the largest $k=\lfloor b/8\rfloor$ of them. Each costs at most $\tau+16$, so for small $s$ we have $`1\le k<f`$ and the remaining $f-k$ slopes in this group sum to at least $(\ln p)/2$. Jensen's inequality gives

~~~math
           \sum_{j=1}^{v-k}e^{2\lambda_j'}
                 \ge(f-k)\exp\left(\frac{\ln p}{f-k}\right).
~~~

Since $f=o(n)$ and $\ln p\asymp n$, the right side is at least $v\exp(c n/f)$ for a fixed $c>0$ and sufficiently small $s$ depending on $A$. The second line of (5) yields (2) and its improvement. This proof allows the rate to go to zero arbitrarily slowly.

## The number of missing parity bits

Suppose now $s^{4/3}\ln n/L\to0$. The [degree estimate (1)](a-three-sevenths-bound-for-binary-prefixes.md#two-consequences-for-subset-sums) gives $d=o(n/\ln n)$. Let $P$ attain $d$, write $H=\ln M(P)$, and take a root $\alpha$. We have $H=o(1)$. Indeed all binary collisions of width $\lfloor n/4\rfloor$ lift by the norm estimate since $H\le1$. The log binary count divided by this width tends to zero there, so the [algebraic small-rate bound used in (8)](the-common-scale-for-a-binary-translation-and-mixing.md#size-of-the-binary-denominator-in-this-quotient) gives $H=o(1)$. The Vandermonde estimate gives

~~~math
                  t_v(P)\le vH+(d/2)\ln v=o(n).
~~~

Consequently $\tau\ge(1-o(1))u$. The maximizing polynomial has degree at most $b\le(1+o(1))d=o(n/\ln n)$ and log measure below one. A cyclotomic factor through $x$ is excluded by the [degree cost](the-degree-correction-in-the-finite-prime-bound.md#the-degree-cost-in-a-single-binary-word). Thus its degree is at least $d$, which gives $\tau\sim u$ and $b\sim d$. In particular the upper bound in (5) already proves the second assertion in (3).

For $`\|a\|_2\le B_n`$ the logarithm of any nonzero absolute norm of $`\sum a_i\alpha^i`$ is at most

~~~math
          vH+d\ln(\sqrt v B_n)
              \le o(n)+(1-\eta)\ln p<\ln p .
~~~

Hence a modular relation of this size is divisible by $P$ over the integers. Its reduction modulo two is among $2^{v-d}$ possibilities since $P$ is monic. This proves the upper probability bound in (3).

For the reverse inequality use the rank $v-d$ lattice $\mathcal T$ of fitting multiples of $P$ at width $v$. Every rank-$`j`$ sublattice has log determinant at least $jH$. In fact, by integer basis changes put the multiplier polynomials in echelon form with strictly increasing degrees. Each successive orthogonal residual is a multiple of $P$ with leading coefficient a nonzero integer, so has norm at least $e^H$ by Jensen and Parseval. Thus every slope of $\mathcal T$ is at least $H$ and their total excess above $H$ is at most

~~~math
                t_v(P)-(v-d)H\le dH+(d/2)\ln v .
~~~

Discard the blocks of slope above $`(\ln B_n)/2`$. Their total rank is $`O_A(d\ln n/\ln B_n)`$. The retained initial sublattice is primitive in $\mathcal T$ and hence in $\mathbb Z^v$ by monicity. Its parity classes therefore give distinct binary patterns. By the first part of (5) every class has a representative of squared length at most $`CvB_n\le B_n^2`$ eventually. Counting those classes proves (3).

## Why the criterion is equivalent

Write $`H_*`$ for the infimum of the positive log Mahler measures of nontorsion algebraic units. If $`H_*>0`$, take an integer $A$ with $`AH_*>\ln2`$. The [diameter threshold argument](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter) gives full optimality of the relation lattice at some width at most $An$ for a bounded price, for every $x$ of order at least $n^2$. Explicitly choose $`1/H_*<C<A/\ln2`$ and apply that argument at width $\lceil C\ln p\rceil$ with price $1+2/C$. The order hypothesis there is satisfied. By padding, the largest slope at $An$ is bounded. Equation (5) gives assertion 3.

If $`H_*=0`$, fix proposed $A,B,\delta$ and take a nontorsion unit of degree $d$ and log measure $`H<(\ln2)/(2A)`$ with $`2^{-d}<\delta`$, possible by bounded-degree finiteness. There are arbitrarily large primes with a reducing root $x$ of order at least $n^2$. Indeed the prime ideal theorem in the fixed field gives $\gg X/\ln X$ degree-one prime ideals of norm in $[X,2X]$. Primes of smaller order divide one of the nonzero norms of $\alpha^j-1$ for $`1\le j\le(\log_2(2X)+1)^2`$. The sum of their log absolute norms is $`O_\alpha((\ln X)^4)`$ by the bound $d\ln2+jH$ per term. At these high-order reductions every relation of width $An$ and norm at most $B\sqrt{An}$ lifts for large $p$, since $`AnH+d\ln(BAn)<\ln p`$. Modulo two its polynomial is divisible by the fixed monic minimal polynomial. The fraction in (1) is at most $2^{-d}$, contradicting assertion 2.

Finally $`H_*>0`$ is equivalent to assertion 1. If assertion 1 fails the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) produces units of arbitrarily small positive log measure. Conversely, for a fixed unit of log measure $H$ the [zonotope and Vandermonde bounds](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) give at most $`\exp(nH+O_\alpha(\ln n))`$ binary sums. Reduction at the primes just described can only decrease the count. This proves the criterion and leaves (1) itself open.
