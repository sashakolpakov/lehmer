# Ordinary subset growth from many shifts in one common container

At an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$ and $`A=\{\sum_{i<n}e_i x^i:e_i\in\{0,1\}\}\subset\mathbb F_p`$, with positions starting at zero. Write $`Y=|A|`$. Fix $`k\ge2`$, choose $`1\le J<n`$ and assume $`\mathop{\mathrm{ord}}_p(x)>2J`$. Suppose one nonempty set $`B\subset\mathbb F_p`$, of size $`b`$, has the following property. For each $`(j_1,\ldots,j_k)\in\{0,\ldots,J\}^k`$, there is a translation $`c`$ such that

~~~math
                     c+x^{j_1}B+\cdots+x^{j_k}B\subseteq A.
~~~

**Theorem.** There are absolute constants $`b_0,c_0>0`$ and a constant $`c_k>0`$ depending only on $`k`$ such that every such prime satisfies at least one of the three inequalities below.

~~~math
           b\le b_0,\qquad Y\ge c_0 p,\qquad
           \frac{Y}{b}\ge c_k(J+1)^{(k-1)/2}.                           \tag{1}
~~~

For $`J=\lfloor\theta n\rfloor`$ with fixed $`0<\theta<1`$, a shared set with $`b\to\infty`$ and $`Y/b=o((\ln p)^{(k-1)/2})`$ therefore forces positive density in the whole field. For instance, at $`k=2`$ the threshold is $`\sqrt{\ln p}`$ and at $`k=3`$ it is $`\ln p`$. This applies to the symmetric, rotation-invariant sets in the common-shift reduction. That reduction currently guarantees only $`b\ge Y^{1-\theta-\eta}`$ for its specified $`\eta>0`$, which permits a larger loss. [Common set for every short shift](one-symmetric-set-at-every-short-power-shift-of-ordinary-subset-sums.md)

## Counting the slopes

Put $`h=k-1`$ and $`Q=J+1`$. Form the set $`D_h`$ of sums of $`h`$ distinct powers among $`1,x,\ldots,x^J`$. For fixed $`h`$,

~~~math
                  0\le \binom Qh-|D_h| \ll_h Q^{h-1}.                   \tag{2}
~~~

For $`h=1`$ the $`Q`$ powers are distinct. In general consider a pair of different $`h`$-subsets giving the same sum. Cancel their common $`h-u`$ sites. The resulting zero sum has $`2u`$ distinct sites, with a prescribed sign at each. Partition it into minimal nonempty vanishing subsums by successively removing one. Every block has at least three sites. A single term is nonzero. Two distinct sites could cancel only if $`x^a=\pm x^b`$, which would make the order of $`x`$ divide the nonzero integer $`2(a-b)`$ of absolute value at most $`2J`$. In particular $`u=1`$ cannot occur.

For each block fix the position of one labeled site. The remaining $`j`$ signed powers must sum to the negative of that anchored term, a specified nonzero field element. No nonempty subsum of the remaining terms vanishes. The finite-field prescribed-target estimate bounds the number of labeled solutions by $`\exp(Cj^5\ln(2j))(1+Q/\ln p)^j`$ for an absolute $`C`$, uniformly in the signs and the target. Its hypotheses hold because the exponents run over an interval of length $`Q\le\mathop{\mathrm{ord}}_p(x)`$ and $`Q\le n\le 1+(\ln p)/\ln2`$. This is $`O_h(1)`$. The unary prescribed-target equation also has at most one solution by distinctness of the powers. [Logarithmic-window prescribed-target estimate, equation (4)](../../research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

There are $`O_h(1)`$ choices of labels, signs and block partition. Allowing free choices of the common sites and one anchor per block costs at most $`Q^{h-u+\lfloor2u/3\rfloor}\le Q^{h-1}`$. This bounds the total number of colliding pairs. A sum with $`v`$ representations accounts for $`v-1\le\binom v2`$ lost distinct values, proving (2).

For each distinct slope $`t=\sum_{i=1}^h x^{a_i}\in D_h`$, take the tuple $`(0,a_1,\ldots,a_h)`$. Choose the same element of $`B`$ on the last $`h`$ summands while letting the first summand vary independently. There is therefore a $`c_t`$ with $`c_t+B+tB\subseteq A`$. This also works if a chosen $`a_i`$ is zero. A zero slope may be discarded, costing at most one slope. Thus for all sufficiently large $`Q`$ depending on $`k`$ there are $`D\gg_k Q^{k-1}`$ distinct nonzero slopes.

## Incidences in the common set

The following estimate applies to any sets $`B,A\subseteq\mathbb F_p`$ satisfying the last containment at $`D`$ distinct slopes. Put $`K=Y/b\ge1`$. There is an absolute constant $`C\ge1`$ such that, if $`b>2C`$ and $`Y<c_0p`$, then $`D\ll K^2`$.

Choose $`d`$ slopes. For each take the $`b`$ lines $`v=t u+c_t+b'`$ indexed by $`b'\in B`$. All $`db`$ lines are distinct, and each meets $`B\times A`$ at exactly $`b`$ points. The Cartesian incidence theorem of Stevens and de Zeeuw applies when $`b\le Y`$, $`bY^2\le(db)^3`$ and $`db^2\le p^2`$. It gives

~~~math
             d b^2 \le C\bigl(b^{3/4}Y^{1/2}(db)^{3/4}+db\bigr).
~~~

For $`b>2C`$ this implies $`d\le(2C)^4 K^2`$. To satisfy both size hypotheses, set $`L=(2C)^4+1`$ and $`d=\lceil LK^2\rceil`$. If fewer slopes exist, $`D\le (L+1)K^2`$ already. Otherwise $`K^2\le d^3`$ gives the first size condition, while $`db^2\le(L+1)Y^2\le p^2`$ holds with $`c_0=(L+1)^{-1/2}`$. The resulting incidence bound contradicts the choice of $`d`$. [Stevens and de Zeeuw, Theorem 4](https://arxiv.org/pdf/1609.06284#page=3)

Combining $`D\ll K^2`$ with (2) gives (1). The finitely many smaller values of $`Q`$ are covered by $`K\ge1`$ after decreasing $`c_k`$. In the ordinary application with $`\mathop{\mathrm{ord}}_p(x)>\sqrt p`$, all $`n`$ singleton powers are distinct for large $`p`$, so $`b\ge Y^\delta`$ for any fixed $`\delta>0`$ eventually excludes the small-$`b`$ alternative.

## When the number of available shifts grows

There is a version with absolute constants at every allowed number of summands. Retain the notation $`Q=J+1`$ and suppose $`b>b_0`$ and $`Y<c_0p`$. For each $`1\le h\le k-1`$ with $`2^{h+1}\le Q`$, one has

~~~math
                 2\ln(Y/b)\ge h\ln Q-C h^5\ln(2h)                       \tag{3}
~~~

for an absolute $`C`$. Use the same variable element of $`B`$ on $`h`$ of the last $`k-1`$ inputs and fix all remaining inputs to constants in $`B`$. Each slope given by a sum of $`h`$ powers again has a translate of $`B+tB`$ inside $`A`$. These tuples may repeat positions.

Of the $`Q^h`$ tuples at most $`(2^h-1)Q^{h-1}`$ have a nonempty subsum equal to zero. For each specified subsum the exponent in one of its slots is determined, if it exists, by all the other entries, since the powers are distinct in this window. At least half the tuples therefore give nondegenerate representations of a nonzero slope. For a single target the prescribed-target estimate (4) in the linked source bounds their number by $`\exp(C_1h^5\ln(2h))`$, uniformly in $`h`$, since $`Q\le n`$. Thus there are at least $`Q^h\exp(-C_2h^5\ln(2h))`$ available slopes. The incidence bound gives (3).

Take $`h`$ the integer part of $`c(\ln Q/\ln\ln Q)^{1/4}`$ with $`c>0`$ sufficiently small. Whenever $`Q`$ is sufficiently large and $`k\ge h+1`$, (3) yields

~~~math
                  \ln(Y/b)\gg\frac{(\ln Q)^{5/4}}{(\ln\ln Q)^{1/4}}.
~~~

For $`J`$ proportional to $`\ln p`$, the resulting ratio $`Y/b`$ exceeds every fixed power of $`\ln p`$ as $`p`$ grows. The common-shift reduction establishes its containment hypothesis for each fixed $`k`$. Applying the growing-$`k`$ estimate there would also require that many summands at the same prime.
