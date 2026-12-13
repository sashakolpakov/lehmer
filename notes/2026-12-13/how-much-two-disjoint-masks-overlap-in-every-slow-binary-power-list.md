# How much two disjoint masks overlap in every slow binary power list

Let $`x`$ be a nonzero element of a field. For $`M\subseteq I=\{0,\ldots,n-1\}`$ let $`A_M`$ be the distinct binary subset sums of the powers indexed by $`M`$. Put $`Y=|A_I|`$, $`h=\ln(Y)/n`$ and

```math
             G_n=\max_{M\subseteq I}\frac{|A_M||A_{I\setminus M}|}{Y} .
```

The ratio counts the average number of representations of an ordinary endpoint by a pair of **distinct partial values**, one per mask. Uniformly in $`x`$ and $`n`$,

```math
       \ln G_n\ge \frac{\ln2-h}{(2-1/n)\ln 6+\ln2-h}\,\ln Y.          \tag{1}
```

Thus at any sequence with $`h\to0`$ some partition has average overlap at least $`Y^{c-o(1)}`$, where $`c=\ln2/(2\ln6+\ln2)>0.16`$. Conversely, at any mark where every partition has average at most $`Y^\eta`$ with $`0\le\eta<1`$, one has $`h\ge\ln2-(2-1/n)(\ln6)\eta/(1-\eta)`$. This gives an ordinary exponential support lower bound whenever $`\eta<c`$ is fixed. There is no algebraic lift, multiplicative order or field size hypothesis.

## Projecting one representative of each ordinary value

Write $`\mathcal F`$ for the lexicographically first binary word at each endpoint. For any $`D\subseteq I`$, distinct patterns in $`\pi_D\mathcal F`$ have distinct partial sums. Otherwise a later projected pattern could be replaced by an earlier one at the same partial sum in a full representative. In particular $`|\pi_D\mathcal F|\le |A_D|`$. For a uniformly sampled representative let $`e_i`$ be its bit entropy at site $`i`$ conditional on all earlier bits. Then $`\sum_i e_i=\ln Y`$, and $`\ln |A_D|\ge\sum_{i\in D}e_i`$ by the entropy chain rule and conditioning. This uses uniform sampling of **distinct endpoints**. [Complementary support estimate](../../solved-conjectures/research/lehmer-mahler-measure/tensor-overlap-moments-for-the-original-binary-support.md#an-estimate-for-signed-differences-on-specified-sites)

Let $`r`$ be the largest number of sites with all their binary sums distinct. Take such a set $`D`$ with span of width $`w\le n`$, and translate its minimum to zero. For $`-(w-1)\le t\le n-1`$ take $`M_t=(D+t)\cap I`$. Every mask $`M_t`$ has $`2^{|M_t|}`$ sums since a shift multiplies all evaluations by the same nonzero scalar. Hence its log average overlap is at least $`\sum_{i\in M_t}(\ln2-e_i)`$. Each original site occurs exactly $`r`$ times over the shifts, giving

```math
                  \ln G_n\ge \frac{r(n\ln2-\ln Y)}{n+w-1}.             \tag{2}
```

## Compressing the representative family

Identify binary patterns with subsets of $`I`$. To compress one coordinate, replace the two slices of a family by their union at zero and their intersection at one. Its size stays fixed, and no coordinate projection increases in size. For a projection retaining the compressed bit, the projected intersection lies in the intersection of the projected slices, while the projected union is their union. Projections omitting the bit stay unchanged. Repeating strict compressions terminates because the total number of occupied positions in the family strictly decreases. The resulting hereditary family $`\mathcal H`$ thus has size $`Y`$ and $`|\pi_M\mathcal H|\le |A_M|`$ simultaneously for all $`M`$. Each $`D\in\mathcal H`$ has size at most $`r`$, since heredity gives all $`2^{|D|}`$ projected patterns on $`D`$.

Color the sites independently in two equiprobable colors, writing $`M`$ for the first color. For a hereditary family, $`|\pi_M\mathcal H|`$ counts its members contained in $`M`$. Consequently

```math
 \mathbb E |\pi_M\mathcal H|\,|\pi_{I\setminus M}\mathcal H|
      =\sum_{D,E\in\mathcal H,\ D\cap E=\varnothing}2^{-|D|-|E|}.
```

For fixed $`D`$, group all $`E\in\mathcal H`$ by $`E'=E\setminus D`$. The sum of their weights $`2^{-|E|}`$ above $`E'`$ is at most $`2^{-|E'|}(3/2)^{|D|}`$. All such $`E'`$ still belong to $`\mathcal H`$. The displayed expectation is therefore at least $`(\sum_D 3^{-|D|})(\sum_E 2^{-|E|})\ge Y^2 6^{-r}`$. In particular $`\ln G_n\ge\ln Y-r\ln6`$. Combining with (2) using $`w\le n`$ proves (1).

## Equal-size masks and genuine growth between two widths

At width $`n`$ the average estimate also gives an exactly balanced partition with a large **single** fiber. Start with a maximizing partition and a total $`s`$ having at least $`G_n`$ pairs of partial values. From each pair take its value on the larger mask $`J`$, and represent this value by its first word on $`J`$. These words are distinct because the total fixes the other partial value. Uniform sampling gives entropy at least $`\ln G_n`$. For a uniformly random $`J'\subset J`$ of size $`\lfloor n/2\rfloor`$, the mean joint entropy of the projected bits is at least $`(\lfloor n/2\rfloor/|J|)\ln G_n`$, by the same conditional-bit chain rule. Distinct projected patterns have distinct partial values. For some such $`J'`$, at least $`G_n^{\lfloor n/2\rfloor/n}`$ values lie in $`A_{J'}\cap(s-A_{I\setminus J'})`$. This common translate supplies the set used in the determinant projection, still at the original width. The argument bounds the size of this particular fiber for the balanced partition.

For the **average** with exactly balanced masks one can instead use width $`2n`$. Write $`Y_m`$ for the ordinary full support size at width $`m`$. Use one maximizing mask $`M`$ and its complement $`J`$ in the first block of a width-$`2n`$ word. In the second block exchange the colors. The two equally sized mask supports are $`A_M+x^nA_J`$ and $`A_J+x^nA_M`$, each of size at least $`\max(|A_M|,|A_J|)`$. Hence

```math
  \max_{|D|=n}\frac{|A_D||A_{[0,2n)\setminus D}|}{Y_{2n}}
                       \ge \frac{Y_n G_n}{Y_{2n}} .                     \tag{3}
```

For example along any slow sequence, either $`Y_{2n}\ge Y_n^{1+c/2-o(1)}`$ or a genuinely balanced partition at width $`2n`$ has average overlap at least $`Y_n^{c/2-o(1)}`$. When $`Y_n=p^{o(1)}`$ the unconditional overlap in (1) still lies below the $`3\sqrt p`$ sufficient threshold for determinant coverage. A uniform exponential lower bound for the ordinary support at logarithmic width remains open. [Common intersections and determinant coverage](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#two-disjoint-masks-in-a-binary-cube)
