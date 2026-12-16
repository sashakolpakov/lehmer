# Equal sums on geometric blocks with different index centers

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Let $`Y_n(x)`$ count the distinct subset sums of $`1,x,\ldots,x^{n-1}`$, and put $`g=(\log Y_n(x))/n`$.

A box of indices is a proper generalized arithmetic progression

~~~math
       A=\left\{a+\sum_{i=1}^{r} v_i d_i:0\le v_i<h_i\right\}
                   \subseteq\{0,\ldots,n-1\}
~~~

with positive integer steps $`d_i`$ and integer lengths $`h_i\ge2`$. Proper means that all choices have different indices. A singleton has rank zero. Write $`U_A(T)=\sum_{j\in A}T^j`$ and $`s_A=\min A+\max A`$, twice the index center.

Suppose two boxes $`A,B`$ of total rank $`R`$ satisfy $`U_A(x)=U_B(x)`$ and $`s_A\ne s_B`$. The common residue may be zero. Then

* At every prime, if $`R\le14`$, then $`Y_n(x)>e^{n/55}`$. In particular two geometric sums of **arbitrary lengths and possibly different strides** with different index centers give this bound as soon as their residues agree.
* For arbitrary rank, put $`L=\min\{\log n,(R+1)\log2\}`$. There is an absolute $`c>0`$ such that $`g\ge c\log(2+L)/(1+L)`$. More precisely, along every sequence of such collisions with $`L\to\infty`$,

  ~~~math
                     \liminf\frac{gL}{\log L}\ge\log2.                   \tag{1}
  ~~~

Consequently bounded total rank gives a positive exponential rate. Even with unrestricted rank the rate is at least $`(\log2-o(1))\log\log n/\log n`$ as $`n\to\infty`$. These tests use two observed ordinary words at the original multiplier. A prior result treats general nonzero palindromic values of small multiplicative order on a density-one set of primes. [Order of a palindromic subset sum](../2026-12-13/when-one-palindromic-subset-sum-of-small-order-forces-binary-growth.md)

## Two integer polynomials for the same equality

At any nontorsion algebraic unit $`\alpha`$, the factorization

~~~math
        U_A(T)=T^a\prod_{i=1}^r\frac{1-T^{h_i d_i}}{1-T^{d_i}}
~~~

shows that $`U_A(\alpha)\ne0`$. Also $`U_A(T^{-1})=T^{-s_A}U_A(T)`$ because reversing every box coordinate reflects its index. If $`\alpha^{-1}`$ is conjugate to $`\alpha`$, an equality $`U_A(\alpha)=U_B(\alpha)`$ therefore implies $`\alpha^{s_A-s_B}=1`$. This is impossible. In particular the integer polynomial $`F=U_A-U_B`$ is nonzero. It vanishes at $`x`$, has span below $`n`$ and has coefficient one-norm at most $`n`$, by properness.

For the second polynomial multiply $`F`$ by $`Q(T)=\prod(1-T^d)`$ over all steps of both boxes, with their multiplicities. In each of the two terms of $`QF`$, the geometric sums cancel their own denominators, leaving a monomial times $`R`$ binomials. Thus $`\|QF\|_1\le2^{R+1}`$. In either box $`\sum_i d_i\le\sum_i(h_i-1)d_i=\max A-\min A\le n-1`$, with the corresponding formula for $`B`$. Hence $`QF`$ has span at most $`3(n-1)`$. It vanishes at $`x`$ as a polynomial identity, even if a denominator would vanish there, whereas $`Q(\alpha)F(\alpha)\ne0`$ at every reciprocal nontorsion unit. Choosing between $`F`$ and $`QF`$ gives a polynomial $`V`$ of span at most $`3(n-1)`$ and $`\log\|V\|_1\le L`$.

## The all-prime estimates

If $`g\le1/55`$, the all-prime fixed-scale inverse at order at least $`n`$ gives $`n\ge256`$ and a monic irreducible reciprocal nontorsion unit polynomial $`P`$ with $`P(x)=0`$ modulo $`p`$, $`d=\deg P\le(\log p)/12`$ and $`H=\log M(P)<19/1000`$. Trimming any initial monomial from $`V`$ preserves its modular zero and its nonzero value at a root of $`P`$. Thus its nonzero integral resultant with $`P`$ is divisible by $`p`$, and

~~~math
                 \log p\le dL+3(n-1)H .                                \tag{2}
~~~

Here the norm estimate uses $`|V(z)|\le\|V\|_1\max(1,|z|)^{\operatorname{span}V}`$ for the trimmed polynomial. For $`R\le14`$ the right side of (2) divided by $`\log p`$ is strictly below $`15\log(2)/12+0.057/\log(2)<1`$, using $`(n-1)\log2<\log p`$. This proves the explicit claim. [Degree, height and small-width cases in the fixed-scale inverse](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts)

On any sequence with $`g\to0`$, the varying-scale inverse at the same order threshold gives a marked nontorsion unit with $`H\le g+o(g)`$ and $`d/n\le(1+o(1))g/\log(1/g)`$. It is reciprocal eventually by Smyth's nonreciprocal gap. Thus (2), divided by $`n`$, gives

~~~math
                  \log2-o(1)\le(1+o(1))\frac{gL}{\log(1/g)}+O(g).
~~~

This prevents $`g\to0`$ at bounded $`L`$. For $`L\to\infty`$, any subsequence on which $`gL/\log L`$ stays bounded has $`g\to0`$ and $`\log(1/g)\ge(1-o(1))\log L`$. This proves (1) and the asserted uniform bound after decreasing $`c`$ to cover the bounded ranges. The unrestricted-rank estimate follows using $`L\le\log n`$ and the eventual decrease of $`(\log L)/L`$. The remaining question is whether every slow multiplier admits such a collision. [Varying-scale degree and measure inequalities (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's nonreciprocal gap](https://doi.org/10.1112/blms/3.2.169)
