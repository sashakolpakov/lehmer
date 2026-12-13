# How many successors are needed after the last sites of a primitive part are recovered

Order the $`m`$ sites of a fixed signed word in an abelian group. Suppose there is no nonempty signed zero sum on fewer than $`g`$ of those sites, allowing either sign, where $`2\le g\le s`$. Let $`Z_{s,k}`$ count unordered partitions into $`k`$ primitive parts respecting the word's signs, each of size at most $`s`$. Draw an edge $`i\to j`$ if $`j`$ immediately follows $`i`$ in at least one such allowable primitive part, whether or not that part extends to a partition of the whole word. Let $`d_i`$ be the number of distinct successors of $`i`$ in this graph.

For any integer $`0\le a\le\lfloor(g-1)/2\rfloor`$, put $`L=m-(a+1)k`$. With $`F(0)=1`$ and $`F(d)=(d!)^{1/d}`$ for $`d\ge1`$, whenever $`Z_{s,k}>0`$ we have

```math
 Z_{s,k}\le\binom mL^2
       \left(\frac1m\sum_{i=1}^m F(d_i)\right)^L.                 \tag{1}
```

Indeed, two different supports of size at most $`a`$ cannot have the same signed sum under the prescribed signs. Subtracting their sums gives a nonempty signed return on at most $`2a<g`$ sites. Delete the final $`a`$ sites of each part, retaining only the successor edges of its prefix. Every prefix has at least $`g-a\ge2`$ sites. Its edges therefore identify it as one of the nontrivial directed paths in the retained edge set. The omitted sites of each path are uniquely determined by the negative of its prefix sum, including the empty tail when $`a=0`$.

The $`L`$ retained edges give a matching between the outgoing and incoming copies of the sites. Let $`A`$ be their full successor adjacency matrix. The number of matchings of size $`L`$ is the sum of $`\mathop{\mathrm{per}}(A_{I,J})`$ over all $`L`$-element row and column sets. For fixed $`I,J`$ the Brégman–Minc inequality gives an upper bound $`\prod_{i\in I} F(d_i)`$, since $`F`$ is nondecreasing and a zero row gives permanent zero. The average of these products over $`I`$ is at most $`(m^{-1}\sum_i F(d_i))^L`$ by Maclaurin's inequality. Counting the two index sets proves (1). [Brégman's theorem, statement and proof](https://academicweb.nd.edu/~dgalvin1/pdf/bregman.pdf)

In particular, with maximum degree $`D`$ and mean degree $`\bar d`$, the base inside parentheses in (1) is at most both $`F(D)`$ and $`(\bar d+C\ln(2+\bar d))/e`$. The latter follows from Stirling's bound $`F(d)\le(d+C\ln(2+d))/e`$ for every integer $`d\ge0`$, followed by concavity of the logarithm.

For the [finite power-word lower bound](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md), suppose $`h\to0`$ and $`\sum_k Z_{s,k}\ge (1/(22h))^n`$ on $`m\le n`$ occupied sites. With $`a=\lfloor(g-1)/2\rfloor`$, write $`\lambda=1-(a+1)/s`$. Since $`k\ge m/s`$, we have $`L\le\lambda m`$. Summing (1) using $`\binom mL^2\le4^m`$, $`m+1\le2^m`$ and $`F(d)\ge1`$ gives

```math
 \frac{\bar d+C\ln(2+\bar d)}e
 \ \ge\ \left[\frac18\left(\frac1{22h}\right)^{n/m}\right]^{1/\lambda}.
```

Thus some absolute $`c>0`$ gives $`\bar d\ge(c/h)^{1/\lambda}`$ for all sufficiently small $`h`$. In particular the exponent stays strictly above one if $`s/g`$ stays bounded. Without that extra assumption, if $`g\to\infty`$, taking $`a=0`$ in (1) gives $`\bar d\ge(e-o(1))(1/(22h))^{n/m}`$ because then $`k\le m/g`$ and the sum of $`\binom mk^2`$ over the allowed $`k`$ is $`\exp(o(m))`$. These necessary conditions hold separately in every ordering. The finite lower bound does not require its size cap to be comparable to $`g`$, and a uniform upper bound for the successor degrees of consecutive powers remains open.
