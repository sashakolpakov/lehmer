# Counting equal sums of two disjoint subsets modulo a prime

## Problem

For a prime $p$, put $L=\lceil\log_2p\rceil$, $a=\lfloor\log_2 L\rfloor$, $m=\lfloor a/4\rfloor$ and $n=4m$. Take any nonzero $x$ modulo $p$ whose multiplicative order is at least $L$. Choose an ordered pair $(U,V)$ uniformly from the disjoint $m$-subsets of $`\{0,\ldots,n-1\}`$. Prove that there are absolute constants $c>0$ and $p_0$ such that for every prime $p\ge p_0$ and every such $x$,

```math
 \Pr\!\left(\sum_{i\in U}x^i=\sum_{i\in V}x^i\pmod p\right)\le e^{-cn}.
```

Equivalently, among the $\binom{4m}{m}\binom{3m}{m}$ ordered pairs, at most an $e^{-4cm}$ fraction may have equal sums. Only the first $4m$ powers and the residue zero of the difference enter the count. The constant must be independent of the prime and the multiplier.

## Why this count suffices

Write $Y$ for the number of distinct subset sums on these $n$ positions. Color each $2m$-subset by its sum. One color occupies at least a $1/Y$ fraction of that layer. Among pairs $(A,B)$ in the layer with $|A\cap B|=m$, deleting the common intersection gives precisely the uniform experiment above. Each ordered disjoint pair arises in $\binom{2m}{m}$ ways.

If $Y=e^{o(n)}$ along any sequence of inputs, the largest color occupies an $e^{-o(n)}$ fraction of the layer. Frankl–Rödl supersaturation then places an $e^{-o(n)}$ fraction of these prescribed-intersection pairs inside that color. So the proposed bound forces $Y\ge e^{c'n}$ for some absolute $c'>0$. Restoring the at most three discarded sites changes the number of subset sums by at most a factor of eight. [Frankl–Rödl supersaturation, Theorem 1.1 as stated by Keevash and Long](https://people.maths.ox.ac.uk/keevash/papers/fvvi.pdf#page=1)

There is an explicit conversion. At every sufficiently large eligible input, if $\ln Y\le n/60$, the fraction of equal pairs is at least $Y^{-32}$. Consequently proving the proposed upper bound with constant $c$ guarantees $\ln Y\ge n\min(c/32,1/60)$. The lower bound follows by coloring four finite subset graphs by their partial sums. Each graph contributes a pair of vertices of equal color, and the four prescribed difference sizes add to exactly $m$.

Conversely, exponential growth of $Y$ implies a linear-size set of positions with distinct subset sums. Take the lexicographically first word for each sum and apply the Sauer–Shelah inequality. Any set of coordinates on which these words realize all binary patterns has distinct subset sums, since replacing a later equal-sum pattern by an earlier one would contradict the choice of representative. If such a set has size $D$, two independent random subsets have equal sums with probability at most $2^{-D}$. Conditioning their difference to have exactly $m$ positive and $m$ negative entries costs a factor $O(n)$ and gives the experiment in the problem.

## A finite bound and an example

Let $r$ be the maximum number of positions among the even powers $1,x^2,\ldots,x^{n-2}$ with distinct subset sums. At this input the probability in question is at most $(3/4)^r$. Pair each retained even position with its next odd neighbor. Whenever exactly one site in such a pair belongs to $U\cup V$, swapping it with its neighbor supplies a fair choice with increment $\pm(1-x)x^{2i}$. The selected increments have distinct subset sums. With $J$ such pairs the return probability is at most $2^{-J}$. Its average is the central coefficient of $(1+z+z^2)^r(1+z)^{n-2r}$ divided by $\binom n{n/2}$. After normalizing each polynomial at one, replacing two fair bits by one uniform digit in $`\{0,1,2\}`$ can only lower the central probability, since the remaining distribution is symmetric and unimodal. The normalization contributes $(3/4)^r$.

For $x=2^{86}+17$ and the prime $p=x^3-x-1$, the order condition holds and $n=8$. Exactly 12 of the 420 ordered disjoint pairs have equal sums, giving probability $1/35$. One is $`U=\{0,4\}`$ and $`V=\{2,3\}`$, since $1+x^4=x^2+x^3$ modulo $p$. A bound with one positive exponent valid at every sufficiently large input remains open.
