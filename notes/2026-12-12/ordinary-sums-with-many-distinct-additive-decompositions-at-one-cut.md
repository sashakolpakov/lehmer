# Ordinary sums with many distinct additive decompositions at one cut

Let $S_j$ be the ordinary binary sums on the first $j$ powers of a nontorsion algebraic unit $\alpha$ of degree $d$. Write $K_j=|S_j|$ and $H=\log M(\alpha)$. The number of interest here is
```math
 L_m=\max_z|\{(a,b)\in S_m^2:a+\alpha^m b=z\}|.
```
It counts different pairs of endpoint **values** at a single target. Any number of binary representations of an individual $a$ or $b$ still contribute just one such pair. At the prescribed minimizing primes the original labeled partition through width $n$ agrees with its native partition. Thus the conclusions below hold for the modular ordinary endpoints at every cut of total width at most $n$. [Faithful reduction at the minimizing prime](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

Suppose $H\to0$ at these minimizers. The following bounds hold already at $m=d^3$ for all sufficiently large marks, and hold with $m=\lfloor n/2\rfloor$ as well.
```math
 \frac{\log L_m}{d}\ \ge\ \log(1/H)-1-o(1).
```
For independent fair binary words with block endpoints $U,V$ at width $m$, the ambiguity of their endpoint values has the lower bound
```math
 \frac1d\,\mathsf H(U,V\mid U+\alpha^m V)
 \ \ge\ \frac12\left(\log\frac{\pi}{2H}-1\right)-o(1).
```
Here $\mathsf H$ denotes discrete Shannon entropy in nats. Both lower bounds survive in all signatures. The number of distinct ordinary endpoints at the original width that admit at least $L_{d^3}$ decompositions at the **same middle cut** is at least $K_n/K_{2d^3}$. Its logarithm divided by $\log K_n$ tends to one. Consequently a small-measure sequence would require many different ordinary endpoints with a growing number of genuine additive decompositions, visible within a short central window. A positive lower bound on $H$ remains open.

## A finite inequality for the largest additive fiber

For any adjacent blocks of respective lengths $u,v\le m$, a fiber of $(a,b)\mapsto a+\alpha^u b$ embeds in a fiber of the balanced $m,m$ map. Multiply all its values by $\alpha^{m-u}$ to pad the first block at the low end and the second at the high end. This requires only an invertible multiplier and applies in a prime field. For integers $b\le m$ and $r=\lfloor m/b\rfloor$, sequentially joining $r$ blocks of width $b$ therefore gives
```math
 K_m\ge K_{rb}\ge K_b^r/L_m^{r-1}.
```
In particular $L_m\ge K_b/K_m^{1/r}$, including $r=1$.

At $b=td$ use the $t$ disjoint power bases, giving $K_b\ge(t+1)^d$. For completeness the subset sums of a list in characteristic zero number at least as many as its linearly independent sublists. Deleting a nonzero vector loses at least one endpoint on every occupied line parallel to it. Those lines are the binary endpoints after projection along the vector. Induct on the list using deletion and projection, exactly as for counting independent sublists. In the $t$ bases, an independent $i$-tuple has at least $t(d-i)$ extensions, because its span contains at most $i$ elements of each basis. Count ordered extensions and divide by the factorial to get at least $\binom di t^i$ independent subsets of size $i$. Summing gives the claim. Consequently
```math
 \log L_m\ge d\log(t+1)-\frac{\log K_m}{\lfloor m/(td)\rfloor}
 \qquad(1\le td\le m).
```
This is a finite inequality measuring what the cardinality at one width forces at an actual target in the doubled width. [Independent subsets of several consecutive bases](../2026-12-11/the-rank-of-binary-relations-for-consecutive-powers-in-a-prime-field.md#counting-independent-subsets-over-a-finite-field)

The finite estimate implies a direct exponential lower bound at a single cut, without using a measure estimate:
```math
 \log K_m\ge\frac{(\log2)m}{6L_m^{1/d}}
 \qquad(m\ge1).
```
Indeed choose $t=\lceil2L_m^{1/d}\rceil\le3L_m^{1/d}$. If $td>m$ then $\min(m,d)\ge m/t$ and the initial independent powers already give the claim. Otherwise $r=\lfloor m/(td)\rfloor\ge m/(2td)$ and $(t+1)^d/L_m\ge2^d$. The sequential join estimate gives $K_m\ge 2^{dr}$. Thus a degree-independent bound on the $`d`$th root of the maximum at an unbounded sequence of full middle cuts would give a positive exponential rate at the original widths. The same argument works for any finite field mark whose ordinary partition through the cut lifts to a unit of degree $d$.

The embedding box gives $\log K_m\le mH+d\log(1+2m)$. Indeed the bound on the $\sigma$ coordinate of a word is $m\max(1,|\sigma\alpha|)^{m-1}$, and distinct algebraic integers have maximum distance at least one over their embeddings by the integral norm. The house bound gives $H\gg1/d$, and $d\to\infty$ on a small-measure sequence by finiteness for bounded degree and bounded measure. Set $m=d^3$ and $t=\lfloor1/H\rfloor$. Then $td/m=o(1)$ and $d\log(1+2m)/(mH)=o(1)$. Inserting the box estimate into the finite inequality gives the claimed $d(\log(1/H)-1-o(1))$. Padding makes $L_m$ nondecreasing in $m$. Since $d\le\log n$, the local window fits the original middle cut for large $n$. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

## Conditional Shannon entropy at the same cut

Write $h_j$ for the entropy of the fair ordinary sum at width $j$. Its increments are nonnegative and decreasing. In fact $h_{j+1}-h_j$ is the information the entire sum gives about its first bit. Adding another independent digit to its far end can only reduce that information. The conditional entropy at a join of two independent consecutive blocks of lengths $u,v$ is $h_u+h_v-h_{u+v}$. The decreasing increments make this quantity nondecreasing in each length. They also give $h_{m+b}-h_m\le b h_m/m$.

For $b=td$, the independent-bases Fourier bound on the collision probability of the fair output gives
```math
 h_b\ge -d\log\left(4^{-t}\binom{2t}t\right).
```
Indeed the collision probability is an integral over the character torus of $\mathbb Z[\alpha]$ of the product of the $\cos^2$ factors for all the positions. Apply Hölder over the $t$ bases. On each individual basis the phases are independent uniform circle variables. Their $2t$-th cosine moment is $4^{-t}\binom{2t}t$. Shannon entropy dominates collision entropy. For $b\le m$ this gives
```math
 2h_m-h_{2m}\ge h_b+h_m-h_{b+m}
 \ge -d\log\left(4^{-t}\binom{2t}t\right)-\frac{td}{m}\log K_m .
```
Use $m=d^3$, $t=\lfloor1/(2H)\rfloor$ and Stirling's formula. The first term divided by $d$ is $\tfrac12\log(\pi t)+o(1)$, and the second divided by $d$ has magnitude at most $1/2+o(1)$. This proves the second bound. Monotonicity transfers it to longer joins. [Entropy increment](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#a-test-using-larger-digits) · [Finite independent-bases Fourier estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-finite-horizon-for-independent-binary-blocks-in-a-repeating-basis.md#a-collision-estimate-with-a-finite-number-of-independent-bases)

## Many rich targets in the original set

Take $m=d^3$, put $c=\lfloor n/2\rfloor$, and center a length-$`2m`$ window at $c$. Fix one value $z$ of the window with $L_m$ decompositions. For each distinct endpoint $y$ obtained from the sites outside the window, the ordinary full word has the endpoint $y+\alpha^{c-m}z$. Fix one outside word for each $y$. The $L_m$ choices give distinct pairs of endpoints at the split $c$ by injectivity of translation and multiplication by the common nonzero scalar. The number of outside endpoints is at least $K_n/K_{2m}$ since there are $K_{2m}$ possible window endpoints. Moreover $\log K_{2m}=O(d^3 H+d\log(2d))=o(nH)$ since $d\le\log n$ and $H\gg1/d$. The native entropy bound gives $\log K_n\ge0.44nH$ at sufficiently small $H$, yielding the stated normalized count. For every one of these targets, if $F$ is its set of legal lower-block values then the same split also places a translate of the whole difference set $F-F$ inside $S_n$, by choosing the low part of one decomposition and the high part of another. [Native entropy lower bound, Theorem 1](https://arxiv.org/pdf/1810.13363#page=2)

At the local target the different low-block values span many rational directions. Normalize each by $\alpha^{-m}$ and subtract a fixed reference value. The differences lie in the intersection of the positive and negative signed length-$`m`$ word boxes. Every conjugate then has magnitude at most $m$, using the positive box at contracting or neutral places and the negative box at expanding places. Distinct values have maximum conjugate distance at least one by the norm. If their affine dimension over $\mathbb Q$ is $a$, a disjoint-ball volume comparison in their $a$-dimensional real span bounds their number by $(1+2m)^a$. Minkowski embedding identifies the rational affine rank with that real dimension. Thus a single additive fiber contains at least $d(\log(1/H)-1-o(1))/\log(1+2d^3)$ rationally independent difference directions. This tends to infinity. The bound concerns one fiber with common ordinary endpoint and fixed cut, whereas the entire carry set collects differences over all endpoints. [Entire carry set at a two-block split](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md)
