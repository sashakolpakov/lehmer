# Collision entropy of a growing number of disjoint interval sums

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y$ for the number of ordinary subset sums on sites $0,\ldots,n-1$. Choose $2k$ boundary positions $e_1<\cdots<e_{2k}$ from $0,\ldots,M-1$, where $M\le n+1$. The corresponding ordinary mask consists of the $k$ intervals $[e_1,e_2),\ldots,[e_{2k-1},e_{2k})$. Its residue is $V(E)=\sum_{j\text{ in the mask}}x^j$, where $E$ is its boundary set.

Use either of the following uniform distributions on a family $\Omega$ of masks.

* Choose any $2k$ of the $M$ boundary positions. Then $N=|\Omega|=\binom M{2k}$.
* Fix $k$ ordered, disjoint blocks of boundary positions, each lying entirely before the next and having $m_i\ge\max(2,\eta M/k)$ sites for fixed $\eta>0$. Choose an unordered pair uniformly and independently in each block. Here $N=\prod_i\binom{m_i}{2}$, and $V$ is a sum of $k$ independent interval values.

Let $M\to\infty$. In both models take

~~~math
                 1\le k\le c\left(\frac{\log M}{\log\log M}\right)^{1/4} .    \tag{1}
~~~

One may choose $c>0$ absolute; implicit constants for the block law may depend on $\eta$. Let $R(E)$ count **all different masks of at most $k$ runs** on the same boundary window with value $V(E)$, including masks outside $\Omega$ and the empty mask when applicable. Then

~~~math
 \mathbb E R(E)\ll
 \begin{cases}
 k^3/M, & M\le \min\{j\ge1:x^j=1\text{ or }x^j=-1\}\ \text{in }\mathbb F_p,\\
 k^3/M^2, & Y\le\exp(n/55),\quad M\le n+1 .
 \end{cases}                                                            \tag{2}
~~~

The first line is unconditional throughout the first $\lfloor n/2\rfloor$ boundary positions at every eligible prime. In the second line one may use all $n+1$ positions, including $n$ as the right endpoint of a run. With $E'$ an independent draw from $\Omega$, define $H_2(V)=-\log\Pr(V(E)=V(E'))$. If $D$ denotes the bound on the right of (2), then

~~~math
          0\le \log N-H_2(V)\le \log(1+\mathbb E R(E))\ll D .             \tag{3}
~~~

In particular the entropy loss tends to zero in absolute nats even when $k$ grows as in (1). The conditional Shannon entropy of the chosen mask given its residue is also at most $\log N-H_2(V)$, since $H(V)\ge H_2(V)$. In the block model the difference between the sum of the individual collision entropies and the collision entropy of their sum is between zero and the same bound. Thus a loss exceeding $C_\eta k^3/(n+1)^2$ on the full window certifies $Y>e^{n/55}$. These estimates concern unions of intervals with an unbounded number of independent choices. Earlier results count individual progression masks or near-direct sums of translated blocks sampled at random starts. [Individual progression counts](how-many-arithmetic-progression-masks-can-share-an-ordinary-subset-sum.md) · [Randomly placed blocks](../2026-12-15/dissociated-unions-of-short-blocks-at-polynomially-long-strides.md)

## Which signed relations can occur

The boundary sum is

~~~math
                    (1-x)V(E)=\sum_{i=1}^{2k}(-1)^{i-1}x^{e_i}.          \tag{4}
~~~

For $s\ge2$, the number of ordered minimal vanishing signed sums of $s$ powers with exponents in $[0,M)$ is at most

~~~math
                         M\exp(C s^5\log(2s)).                             \tag{5}
~~~

Minimality means that no nonempty proper subsum of the labeled terms vanishes. Repeated exponents are allowed. The all-prime estimate (5) applies for $M\le\operatorname{ord}_p(x)$ and $M=O(\log p)$, with an absolute $C$ in our range. One can also obtain its factor $M$ by fixing the least exponent and applying the prescribed-target bound to the other terms, allowing all choices of signs and label order. [Uniform bound (2) for minimal signed sums](../../research/lehmer-mahler-measure/sparse-subsets-in-the-original-prime-cycle-window.md#counting-signed-relations-with-repetitions) · [Prescribed-target bound](../../research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

In the first line of (2) different sites give powers distinct up to sign. After canceling pairs at identical sites with opposite coefficients, every remaining minimal block consequently has at least three terms.

Under the second hypothesis the minimum size improves to five. The fixed-scale inverse supplies a reciprocal nontorsion unit $\alpha$ specializing to $x$, of degree $d\le(\log p)/12$ and log Mahler measure $H<3/160$. Every modular signed relation of at most four terms with sites in $[0,n]$ lifts to $\alpha$: otherwise its nonzero norm would be divisible by $p$ but have log absolute size at most $d\log4+nH<\log p$. The inverse theorem rules out the slow hypothesis for $n\le255$, so these inequalities apply. In particular $x^j\ne\pm1$ for $1\le j\le n$, giving $n+1\le\operatorname{ord}_p(x)$ as needed for (5). [Fixed-scale inverse at the original width](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

The involution $\alpha\mapsto\alpha^{-1}$ acts on every signed power by $u\mapsto u^{-1}$. A relation $u+v=w$ with signed powers would give $uv=w^2$ after applying this involution. Then $u/w$ satisfies $t+t^{-1}=1$, impossible since a ratio of signed powers is either $\pm1$ or nontorsion. If $u+v=w+z\ne0$, equality of the corresponding sums of inverses gives $uv=wz$. The unordered pairs must agree. A zero pair sum is already a two-term cancellation. Thus after canceling opposite terms at identical sites no minimal block of size at most four remains.

## Counting all alternatives

Both sampling laws satisfy

~~~math
       \Pr(J\subseteq E)\le (C_\eta k/M)^{|J|}                          \tag{6}
~~~

for any prescribed distinct boundary sites $J$. For the first law use sampling without replacement. For the block law, the probability for $j$ prescribed sites in a block of size $m_i$ is $(2)_j/(m_i)_j\le(2/m_i)^j$ for $j\le2$, with zero probability for more. Multiply over blocks, treating a prescribed site outside them as impossible.

Subtract (4) for an alternative and cancel common sites with identical signs in the two original sums. Let $b$ of the sampled boundary occurrences remain. At most $b$ occurrences of the alternative remain because it started with at most $2k$ sites. At a shared site of opposite original signs, the two surviving terms in the difference have the same sign; we keep them separately with their origin labels. The difference is nonempty for a different mask. A minimal-block partition of it has at most $\lfloor2b/s_0\rfloor$ blocks, where $s_0=3$ or $5$ for the two cases above. In particular $b\ge\lceil s_0/2\rceil$.

All the ordered residual lists, with terms assigned to the sampled mask or its alternative, number at most

~~~math
                 M^{\lfloor2b/s_0\rfloor}\exp(C' b^5\log(2b)).
~~~

Indeed apply (5) separately to each block, use $\sum s_i^5\le(2b)^5$, and absorb the choices of block sizes, order, signs and term origins into the exponential. For each list the sampled mask must contain its $b$ designated, distinct boundary sites. Once it does, deleting those sites and inserting the listed alternative sites determines at most one competing boundary set. No count of the common endpoints is needed. Thus

~~~math
 \mathbb E R(E)\le
 \sum_{b=\lceil s_0/2\rceil}^{2k}(C_\eta k)^b
                 M^{-b+\lfloor2b/s_0\rfloor}\exp(C'b^5\log(2b)).          \tag{7}
~~~

Choose $c$ in (1) sufficiently small that $C'b^5\log(2b)\le(b/24)\log M$ throughout $b\le2k$, since $b^4\log(2b)=O(c^4\log M)$. Also $C_\eta k\le M^{1/24}$ eventually. For $b\ge8$ the summands in (7) are at most $M^{-b(1-2/s_0-1/12)}$, whose sum is $O(M^{-2})$ for $s_0=3$ and $O(M^{-4})$ for $s_0=5$. For $b\le7$ the exponential is an absolute constant. The terms of order $M^{-1}$ for $s_0=3$ occur only at $b=2,3$, and the term of order $M^{-2}$ for $s_0=5$ occurs only at $b=3$. The remaining bounded-$b$ terms fit (2) because $k$ grows at most polylogarithmically.

Finally let $m_z$ be the multiplicity of $z$ inside $\Omega$. We have $m_{V(E)}-1\le R(E)$ and $N\Pr(V(E)=V(E'))=\mathbb E m_{V(E)}$, proving (3). For independent blocks, collision in every block implies collision of their sum, giving the upper bound by the sum of their collision entropies. There are at least $N/(1+\mathbb E R(E))$ distinct residues by Cauchy–Schwarz. If there are $Q$ of them, each has probability at least $1/N$, so the overlap of the output law and the uniform law on those $Q$ residues has mass at least $Q/N$. Coupling this common mass gives disagreement probability at most $1-Q/N\le\mathbb E R(E)$. The bounds thus describe the actual distribution as well as its support. At the present range of $k$ the number of masks is subexponential in $n$; unrestricted exponential growth remains open.
