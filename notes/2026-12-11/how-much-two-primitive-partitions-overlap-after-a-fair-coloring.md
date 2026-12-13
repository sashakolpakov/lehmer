# How much two primitive partitions overlap after a fair coloring

Two primitive partitions of the same signed power word always have some common readings after a red-blue coloring. The connected components of their overlap graph give coincidences for **every** coloring. If the shortest signed return has size $`g`$, the graph packs $`\lfloor g/2\rfloor`$ edge-disjoint spanning trees in each component. This bounds the other coincidences under independent fair coloring. Pooling readings from a large family then gives a lower bound approaching $`(3/2)\bar b\ln 3`$ for collision entropy on ordinary binary endpoints, where $`\bar b`$ is the mean number of parts. All logarithms are natural.

## Counting coincidences for two partitions

Fix an odd prime $`p`$, a nonzero multiplier $`y`$, and the powers at positions $`0,\dots,n-1`$. A word chooses occupied sites and signs $`v_i=\pm y^i`$ there. Assume every nonempty relation on distinct occupied sites with coefficients in $`\{-1,1\}`$ has size at least $`g\ge2`$. This includes relations that change the prescribed signs. A primitive part respects the word's signs, sums to zero, and has no proper nonempty zero subsum.

Use any $`a>0`$ such that the maximum atom of a fair signed binary sum on each mask $`E`$ of occupied sites is at most $`e^{-a|E|}`$. For example, if $`d`$ of the original positions have distinct binary sums, take $`a=(\ln2)d/(2n-1)`$. Some exponent translate of these positions meets $`E`$ in at least $`d|E|/(2n-1)`$ positions. Multiplication by a power of $`y`$ preserves dissociation. Conditional on all other bits, the remaining signed sums are distinct and equiprobable. [Uniform mask bound and extraction of the dissociated positions](independent-colored-sums-inside-primitive-partitions-of-an-ordinary-prime-power-list.md)

Give each site a fair independent red indicator $`X_i`$. Write $`z_B=\sum_{i\in B}X_i v_i`$ for the red sum of a part. Use either of the following coefficient alphabets of size $`q`$.

| Alphabet | Readings from each part | $`\lambda`$ |
| --- | --- | --- |
| $`q=2`$, $`\{0,1\}`$ | Empty or red | $`a`$ |
| $`q=3`$, $`\{-1,0,1\}`$ | Blue, empty or red | $`a/2`$ |

The blue sum is $`-z_B`$. Every reading obtained by choosing one coefficient per part is a signed subset sum of the word. Adding the fixed sum of the unsigned powers at its negative sites converts it to an ordinary binary sum of the original powers, irrespective of the partition and coloring.

For two complete primitive partitions $`\Pi,\Theta`$, form a bipartite multigraph $`G`$ with one vertex for each part on either side and one edge for each site between its two parts. Let $`v`$ count vertices and $`c`$ count connected components. Write $`N_X(\Pi,\Theta)`$ for the number of ordered pairs of coefficient assignments, one to each partition, giving equal readings at coloring $`X`$. Set

```math
 k=\lfloor g/2\rfloor,\qquad C=1+(q-1)e^{-\lambda k}.
```

Then

```math
 q^c\ \le\ \mathbb E_X N_X(\Pi,\Theta)\ \le\ q^c C^{v-c}.                 \tag{1}
```

An assignment constant on each component, with independently chosen values on different components, agrees coefficient by coefficient at every site. This accounts for $`q^c`$ assignment pairs, including when different pairs give the same endpoint. These are exactly the pairs whose readings agree for every coloring, as is seen by making just one site red in turn.

For an arbitrary assignment pair let $`d_G`$ count the edges whose endpoints have unequal coefficients. The difference of readings is a fair sum of the signed powers on these edges with coefficient magnitudes one or two. For two coefficient choices all nonzero magnitudes are one. For three choices at least half the disagreeing edges have the same magnitude. Condition on all other bits, then divide by the common magnitude, which is nonzero modulo the odd prime. The probability of equality is at most $`e^{-\lambda d_G}`$. Thus the expected multiplicity is at most the sum of these weights over assignments. Equivalently this sum is $`\mathbb E_F q^{c(F)}`$ for the spanning random subgraph retaining each edge independently with probability $`1-e^{-\lambda}`$. For a fixed assignment its weight is the probability that no disagreeing edge survives.

Orient all edges from left to right and give the site edge $`i`$ value $`v_i`$. At each vertex the signed divergence is zero. Summing over one side of a nontrivial cut in a connected component gives a signed return on exactly the crossing site indices. Each cut therefore has at least $`g`$ edges. In a partition of that component into $`r\ge2`$ vertex classes, summing their cut sizes counts every interclass edge twice. The number of such edges is at least $`gr/2\ge k(r-1)`$. The spanning-tree packing theorem gives $`k`$ edge-disjoint spanning trees. Combining the trees across components gives $`k`$ edge-disjoint spanning forests $`T_j`$, each with $`c`$ components. [Nash-Williams, *Edge-disjoint spanning trees of finite graphs*](https://doi.org/10.1112/jlms/s1-36.1.445)

Use $`d_G\ge\sum_j d_{T_j}`$ and apply Hölder to the sum over all coefficient assignments $`A`$. This gives

```math
 \sum_A e^{-\lambda d_G(A)}
 \le \prod_{j=1}^k
       \left(\sum_A e^{-k\lambda d_{T_j}(A)}\right)^{1/k}
 =q^c C^{v-c}.
```

Indeed a forest root has $`q`$ choices. Given its parent, every other vertex has one matching choice of weight one and $`q-1`$ different choices of weight $`e^{-k\lambda}`$. This proves (1).

## Pooling readings from all partitions

Fix a collection of allowable primitive parts of the word. For each subword $`V`$ let $`Z(V)`$ count its complete partitions into parts from that collection, and set $`Z(\varnothing)=1`$. Choose a nonempty subword $`W`$ maximizing $`R=Z(W)^{1/|W|}`$, assuming at least one nonempty subword has a partition. For a uniform partition of $`W`$ let $`b_\Pi`$ be its number of parts and $`\bar b=\mathbb E b_\Pi`$. Put $`u=q/C>1`$ and $`w=u^{3/4}`$.

There is a single coloring $`X`$ with the following property. Draw a partition of $`W`$ with probability proportional to $`w^{b_\Pi}`$, then draw its part coefficients independently and uniformly. Let $`\mu_X`$ be the distribution of its reading. Its collision entropy satisfies

```math
 -\ln\sum_{z\in C_p}\mu_X(z)^2
 \ \ge\ \bar b\left[
     \frac32\ln u-\ln\big(1+(\sqrt u-1)R^{-g}\big)\right].            \tag{2}
```

In particular the same expression is a lower bound on the logarithm of the number of ordinary binary endpoints.

To prove this, first take two independent **uniform** partitions. If $`t`$ is their number of identical parts, those parts give exactly $`t`$ two-vertex components. Any other component uses at least two parts on each side. Otherwise a primitive part on one side would contain one of the opposite parts as a proper zero subsum. Hence

```math
                   c\le \frac{v+2t}{4}.
```

For fixed $`\Pi`$, the probability that $`\Theta`$ contains every part of a chosen subfamily $`J\subseteq\Pi`$ equals $`Z(W\setminus\bigcup J)/Z(W)\le R^{-|\bigcup J|}`$. The subword maximality is used here. Expanding the product of the shared-part indicators yields, for every $`z\ge1`$,

```math
 \mathbb E_\Theta[z^t\mid\Pi]
 \le \prod_{B\in\Pi}\big(1+(z-1)R^{-|B|}\big)
 \le \big(1+(z-1)R^{-g}\big)^{b_\Pi}.
```

For fixed $`X`$, sample twice independently from the weighted procedure in (2). Conditional on their partitions, the collision probability is $`N_X(\Pi,\Theta)/q^v`$. Express the partition weights relative to the uniform pair and apply (1). Since $`(w/q)^v C^v u^{v/4}=1`$, the result is

```math
 \mathbb E_X\sum_z\mu_X(z)^2
 \le \frac{\mathbb E_{\Pi,\Theta}(\sqrt u)^t}
           {(\mathbb E_\Pi w^{b_\Pi})^2}
 \le \frac{\mathbb E_\Pi (w')^{b_\Pi}}
           {(\mathbb E_\Pi w^{b_\Pi})^2},
 \qquad w'=1+(\sqrt u-1)R^{-g}.
```

Here $`1\le w'\le\sqrt u\le w`$. Concavity of the power with exponent $`\ln w'/\ln w`$ bounds the numerator by $`(\mathbb E w^{b_\Pi})^{\ln w'/\ln w}`$. Jensen gives $`\mathbb E w^{b_\Pi}\ge w^{\bar b}`$. Thus the mean collision probability is at most the exponential of the negative right side of (2). At least one coloring attains at most that mean. Translation to ordinary endpoints preserves collision probabilities, and Cauchy–Schwarz bounds the support size from below by their reciprocal.

## A check with unequal part counts

At $`p=73`$, the width $`\lfloor\log_2p\rfloor=6`$ and $`y=9`$ give the six powers $`1,9,8,-1,-9,-8`$. Use positive signs on every site and allow all primitive parts. The full word has two partitions. The first, $`P`$, pairs opposite values. The second, $`Q`$, takes the even and odd exponents as its two parts. Every proper subword has at most one partition, so $`R=2^{1/6}`$ and $`\bar b=5/2`$. The cross graph is connected and has no shared part. The table gives the exact mean numbers of matching assignment pairs from all $`64`$ red masks. For each mask these are the dot products of the endpoint multiplicity vectors of the indicated partitions.

| Alphabet size | $`P,P`$ | $`P,Q`$ | $`Q,Q`$ |
| --- | --- | --- | --- |
| $`2`$ | $`109/4`$ | $`173/16`$ | $`53/8`$ |
| $`3`$ | $`873/4`$ | $`771/16`$ | $`177/8`$ |

When $`ag\to\infty`$ and $`R^{-g}\to0`$, the bracket in (2) tends to $`(3/2)\ln q`$. The mean part count still satisfies $`\bar b\le |W|/g`$. Averaging independent fair site colors gives one fixed coloring with growth on this part-count scale. A uniform positive exponent on the original width remains open. [Lehmer research PR and the finite partition lower bound](https://github.com/1337isnot1337/solved-conjectures/pull/1332)
