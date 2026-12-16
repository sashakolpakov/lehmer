# Adding reversal ratios to the original cyclic subset sums

Let $`p\ge5`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`W`$ for a binary polynomial on the first $`n`$ sites, $`W^*(T)=T^{n-1}W(1/T)`$ for its reversal, and

~~~math
 S=\{W(x)\},\qquad R=\{W(x)/W^*(x):W(x)W^*(x)\ne0\},\qquad
 Y=|S|,\quad r=|R|.
~~~

On a set of primes of relative density one, simultaneously at every eligible multiplier with $`Y\le p^{3/8}`$,

~~~math
                 \min_{h\in\mathbb F_p^\times}|S+hR|\gg Y^{29/22}.       \tag{1}
~~~

Thus for every fixed $`\delta<7/22`$, finding even one nonzero scale $`h`$ with $`|S+hR|\le Y^{1+\delta}`$ proves $`Y>p^{3/8}`$ at all sufficiently large retained primes. The scale can be chosen after the sets are known. The divergence $`Y\ge n+1`$ absorbs the absolute constant.

There are two further consequences at the same slow marks. For every fixed $`\epsilon>0`$, on a density-one set of primes,

~~~math
 |3R|\gg r^{5/2},\qquad
 |kR|\gg\min\{r^{3-2^{2-k}},p^{1-\epsilon}\}
              \quad (2\le k\le 2+\lceil\log_2\log(3r)\rceil).             \tag{2}
~~~

Here $`kR`$ allows repetitions. At the upper endpoint there are $`\gg\min(r^3,p\exp(-C\log p/\log\log p))`$ distinct sums for an absolute $`C`$. With $`\mu`$ the law of the original fair word and $`b`$ the largest number of positions on which all subset sums are distinct, we also have

~~~math
 \sup_a\mu(a+R)\ll 2^{-b/3}+ r p^{-1/2+\epsilon},\qquad
 \sup_{a,\ h\ne0}\mu(a+hR)\ll 2^{-b/3}+ r p^{-1/3+\epsilon}.           \tag{3}
~~~

In particular any translate capturing fair mass at least $`\exp(-n^{1-\eta})`$, for fixed $`0<\eta<1`$, forces $`Y>p^{3/8}`$ at sufficiently large retained primes. Allowing any nonzero dilation as well forces $`Y>p^{1/3-\kappa}`$ for every fixed $`\kappa>0`$. These conclusions leave open the multipliers with large mixed sumsets and small mass on each affine copy.

## Incidences before reduction

At a reciprocal algebraic unit $`\alpha`$ let $`K=\mathbb Q(\alpha)`$ and $`\sigma\alpha=\alpha^{-1}`$. The native sets $`S_0,R_0`$ are defined by the same word evaluations. Every $`u\in R_0`$ satisfies $`\sigma u=u^{-1}`$. Fix an embedding $`\iota:K\hookrightarrow\mathbb C`$ and use the additive injection

~~~math
                \Phi(z)=\big((\iota z+\iota(\sigma z))/2,
                                  (\iota z-\iota(\sigma z))/(2i)\big).
~~~

The first coordinate plus $`i`$ times the second recovers $`\iota z`$. Their squared sum is $`\iota(z\sigma z)`$. Thus a translate of $`R_0`$ lies on a complex unit circle defined by $`(Z_1-c_1)^2+(Z_2-c_2)^2=1`$. This derivation applies to every embedding. Given $`m`$ points and $`N`$ distinct complex unit circles, Zahl's theorem bounds their incidences by $`O(m^{2/3}N^{2/3}+m+N)`$ uniformly in both sizes. [Zahl, Corollary 1.4](https://arxiv.org/pdf/1203.4600#page=3)

Put $`Y_0=|S_0|`$ and $`r_0=|R_0|\le Y_0`$, since a native endpoint determines its reversal. For any $`h\in K^\times`$, let $`m_z`$ count representations of $`z\in h^{-1}S_0+R_0`$. At every such point there are at least $`m_z`$ incident circles centered in $`\Phi(h^{-1}S_0)`$. Applying the incidence bound to the points of multiplicity at least $`j`$ yields

~~~math
     \#\{z:m_z\ge j\}\ll Y_0^2/j^3+Y_0/j
~~~

for $`j`$ above an absolute constant. Also $`m_z\le r_0`$ and $`\sum m_z=Y_0r_0`$. Split the second moment at a sufficiently large absolute multiple of $`\sqrt{Y_0/r_0}`$. Below the split use $`\sum m_z`$, and above it sum the displayed tail with weight $`2j`$. This gives

~~~math
                            \sum_z m_z^2\ll Y_0^{3/2}r_0^{1/2}.          \tag{4}
~~~

For iterated ratios put $`A_j=|jR_0|`$. Inversion makes $`A_2\gg r_0^2`$: a nonzero sum determines its product by applying $`\sigma`$, hence determines its unordered pair. Each of the $`A_j`$ circles centered at $`\Phi(jR_0)`$ contains $`r_0`$ points of $`\Phi((j+1)R_0)`$. The incidence bound gives

~~~math
            A_{j+1}\gg\min(r_0 A_j,r_0^{3/2}\sqrt{A_j}).
~~~

This holds for bounded $`r_0`$ too after decreasing the absolute constant, since $`A_{j+1}\ge A_j`$. As $`A_j\ge r_0`$, the second term is the smaller one. Iterating gives $`A_j\ge c r_0^{3-2^{2-j}}`$ with one absolute $`c>0`$ for every $`j\ge2`$: take $`c`$ smaller than the square of the recurrence constant and than the initial constant.

## Transferring an estimate for all scales

On a dyad $`X<p\le2X`$ with $`X`$ a power of two, write $`B=(2X)^{3/8}`$. Apart from $`o(X/\log X)`$ primes every eligible slow mark is covered by a list of $`X^{o(1)}`$ reciprocal nontorsion sources of degree at most $`n`$ and bounded logarithmic Mahler measure. Stop at the first width with more than $`B`$ native endpoints, or at $`n`$ if there is no crossing. Norm comparisons among the at most $`2B`$ representative endpoints give full endpoint injectivity at surviving noncrossing slow marks. Comparing every pair of the at most $`B`$ native ratios then gives ratio injectivity as well. Thus $`Y_0=Y`$, $`r_0=r\le Y`$ and fair word weights transfer exactly. Four pencils through the binary translates obtained by varying the first two bits give $`r\gg Y^{6/11}`$. [Endpoint and ratio transfer, four-pencil bound](four-pencils-and-additive-growth-of-the-full-word-reversal-ratios.md)

The following count will also be used for fair word samples. Evaluate a nonzero polynomial comparison at a fixed source and take its absolute norm. If its degree is $`O(kn)`$ and coefficient one-norm at most $`(2n)^{O(k)}`$, its log absolute norm is $`O(kn\log n)`$. The number of its prime divisors on the dyad is therefore $`O(k\log n)`$. Rational comparisons are cleared of their word denominators, which are nonzero at the marked roots where they are used. Here $`k=O(\log n)`$ suffices. For comparisons with total nonnegative weight $`V`$ this bounds the sum over dyadic primes of the weight of divisibilities by $`O(Vk\log n)`$. For any fixed $`\xi>0`$, removing primes where this weight exceeds $`V X^{-1+\xi}`$ costs $`X^{1-\xi+o(1)}`$ across the catalogue. The count permits polynomially many additional families in $`n`$.

At one source form the multiset of nonzero slopes

~~~math
              (s-s')/(u'-u),\qquad s\ne s'\in S_0,\quad u\ne u'\in R_0.
~~~

Write $`w_\lambda`$ for each multiplicity and $`T=\sum w_\lambda\le Y^2r^2`$. Equation (4) gives $`\max w_\lambda\ll Y^{3/2}r^{1/2}`$. Represent each distinct slope once. Compare each pair of distinct slopes with weight $`w_\lambda w_{\lambda'}`$, totaling at most $`T^2`$. These are rational expressions of fixed degree in word values, hence their cleared differences satisfy the norm bound above. For any nonzero modular scale $`h`$, let $`D_h`$ be the sum of multiplicities reducing to $`h`$. At a retained mark

~~~math
       D_h^2\le (\max w_\lambda)D_h+T^2 X^{-1+\xi}.
~~~

Including the $`Yr`$ identical pairs, the mixed additive energy at scale $`h`$ is $`Yr+D_h`$. Cauchy–Schwarz now yields, simultaneously for all $`h\ne0`$,

~~~math
                  |S+hR|\gg_\epsilon
                      \min\{Y^{1/2}r^{3/2},\ p^{1/2-\epsilon}\},
~~~

where $`\xi`$ can be taken smaller than $`2\epsilon`$. The first bound is $`\gg Y^{29/22}`$. The second is at least $`Y^{29/22}`$ if $`\epsilon<1/176`$, because $`(3/8)(29/22)=87/176`$. This proves (1).

For (2) select in advance one representation of each of any $`J=\min\{A_k,\lfloor X^{1-\epsilon}\rfloor\}`$ distinct native values of $`kR_0`$. Compare all pairs of representatives. After clearing at most $`2k`$ denominators these differences satisfy the norm bound above. With $`\xi<\epsilon`$ the total number of collisions is at most $`J^2X^{-1+\xi}=o(J)`$. At least $`(1-o(1))J`$ different values thus remain. This applies simultaneously to all stated $`k`$, and gives (2). For $`k=3`$ take $`\epsilon<1/16`$ in this argument since $`r^{5/2}\le p^{15/16}`$.

More precisely, with $`L=\log X`$ the catalogue has at most $`\exp(C_0L/\log L)`$ members for an absolute $`C_0>0`$. In the preceding count take $`X^\xi=\exp((C_0+2)L/\log L)`$ and retain up to $`\lfloor X\exp(-(C_0+3)L/\log L)\rfloor`$ native values. Across all sources and all $`O(\log n)`$ widths the omitted prime count is $`O(Xe^{-L/\log L})`$, and the fraction of the selected values lost is $`O(e^{-L/\log L})`$. At $`k=2+\lceil\log_2\log(3r)\rceil`$, we have $`2^{2-k}\log r<1`$ and hence $`A_k\ge (c/e)r^3`$. Together these estimates give the claimed near-prime bound. [Dyadic catalogue size](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

## Fair mass under a translate or a dilation

Over $`K`$, each affine copy $`a+hR_0`$ has native fair word mass $`\ll 2^{-b/3}`$, uniformly in $`a,h\in K`$, $`h\ne0`$. Indeed split $`b`$ dissociated sites into two groups of sizes differing by at most one, and condition on the other bits. Their two independent sums have uniform supports of sizes comparable to $`D=2^{b/2}`$. After scaling by $`h^{-1}`$, incidences between the first support and unit circles centered at translates of the negated second support bound the number of admissible pairs by $`O(D^{4/3})`$. Division by the number of pairs gives the claim. The largest native atom is at most $`2^{-b}`$ by the same conditioning on all $`b`$ sites.

For translations compare $`s_1-u_1=s_2-u_2`$ over all native ratio choices and independent fair endpoint choices. Give each comparison its endpoint probability, with total weight at most $`r^2`$. Skip native equalities. At retained primes the weight of the remaining modular equalities is at most $`r^2 X^{-1+\xi}`$. Fix a modular translate and let $`\rho`$ be its mass. For each endpoint in the translate its assigned ratio is unique. Group these weighted pairs by their native difference, with masses $`q_c`$. Then

~~~math
              \rho^2\le\sum_c q_c^2+r^2X^{-1+\xi}
                      \ll 2^{-b/3}\rho+r^2X^{-1+\xi}.
~~~

For arbitrary affine copies compare the collinearity determinant of three pairs $`(u_i,s_i)`$, again taking fair weights in the endpoints and all ratio choices. The total weight is at most $`r^3`$. Each cleared comparison has bounded degree in the word values. At every retained mark its nonnative vanishing has weight at most $`r^3 X^{-1+\xi}`$. On a chosen copy of mass $`\rho`$, three independent samples belonging to that copy have total weight $`\rho^3`$. If the first two endpoints coincide this contributes at most $`2^{-b}\rho^2`$. Otherwise their native pairs determine a line of finite nonzero slope by injectivity on both coordinates. If the third pair is on this native line its weighted contribution, after the first two choices, is at most $`O(2^{-b/3})`$. Thus

~~~math
                  \rho^3\ll 2^{-b/3}\rho^2+r^3X^{-1+\xi}.
~~~

Taking $`\xi`$ small proves (3) after summing the exceptional sets over dyads. Finally $`b\gg n(\log\log n/\log n)^3`$ at the slow marks by the native dissociated sublist and full endpoint injectivity. For translates use $`r\le p^{3/8}`$ in (3), and for arbitrary dilations use $`r\le Y\le p^{1/3-\kappa}`$ in a proof by contradiction. This gives the fair-mass tests. [Native rank estimate](the-multiplicative-diameter-generated-by-ordinary-subset-sums.md)
