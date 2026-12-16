# Shared erasures for every prescribed partition in a large binary fiber

Fix a list $u_0,\ldots,u_{n-1}$ in an abelian group. Send a binary word $b$ to $S(b)=\sum_i b_i u_i$ and write $Y$ for the size of its image. Give the words equal probabilities. Fix an attained target $y$ and put $D_y=-\ln\Pr(S=y)$. Partition the sites in advance into $t\ge1$ nonempty classes $I_1,\ldots,I_t$. Draw $B$ uniformly in the single fiber $S^{-1}(y)$. Let $E(B)$ be the fewest sites to erase to obtain

~~~math
          \sum_{i\in I_j\ {\rm retained}}(1-2B_i)u_i=0
                    \qquad(1\le j\le t).
~~~

Only erasures are allowed. On each class the surviving signs and their positions are those of the sampled word. Flipping all surviving bits in any collection of classes keeps the endpoint equal to $y$. For every $v>0$,

~~~math
 \Pr\!\left(E(B)>\sqrt{2n\big(D_y+(t-1)\ln Y+2v\big)}\ \middle|\ S=y\right)
              \le 2e^{-v},
 \qquad
 \mathbb E(E(B)\mid S=y)\le\sqrt{2n\big(D_y+(t-1)\ln Y\big)}.
~~~

Every largest fiber has $D_y\le\ln Y$. In particular, if for one such fiber and one prescribed partition a fraction $\eta>0$ of its words require at least $\delta n$ erasures, then

~~~math
             \ln Y\ \ge\ \frac{\delta^2 n}{2t}-\frac{2}{t}\ln(2/\eta).
~~~

This follows by taking $v>\ln(2/\eta)$ and then taking the limit from above. The expectation bound also gives $\ln Y\ge \eta^2\delta^2 n/(2t)$. In particular one fixed positive fraction and one bounded number of classes suffice for exponential growth. For $K$ partitions specified before sampling, each with at most $t$ classes, one can replace $v$ by $v+\ln K$ to get the tail estimate for all partitions simultaneously. Each partition can use its own erasure set. [Related near-complete partitions with flexible signs and parts](../2026-12-15/near-complete-equal-partitions-of-sampled-power-positions.md)

## Keeping the signs and all the partial endpoints

For a full word $b$, let $R(b)$ be the tuple of its $t$ partial endpoints. A cell $A=R^{-1}(a)$ is a product of fibers on the prescribed classes. Put $\bar b_i=1-b_i$. Then, in ordinary Hamming distance,

~~~math
                 E(b)=\operatorname{dist}(\bar b,R^{-1}(R(b))).
~~~

In fact a word at distance $s$ from $\bar b$ agrees with $b$ on exactly $s$ sites. Keeping those $s$ bits fixed and flipping every other bit preserves each partial endpoint exactly when its signed sum on the flipped sites vanishes. The product structure allows these switches independently.

Here are both estimates for any nonempty fixed cell $A$. Put $l=-\ln(|A|/2^n)$, let $U$ be uniform on the full cube and let $f(U)=\operatorname{dist}(\bar U,A)$. Changing one bit changes $f$ by at most one. The bounded-differences inequality gives $\mathbb E\exp(\lambda(f-\mathbb E f))\le\exp(n\lambda^2/8)$ for all real $\lambda$, and either tail is at most $\exp(-2a^2/n)$ at deviation $a$. Indeed the successive conditional expectations on revealing the bits have increments of conditional mean zero and conditional range at most one. Apply Hoeffding's lemma at each step. Since $\Pr(f=0)=e^{-l}$, the lower tail gives $\mathbb E f\le\sqrt{nl/2}$. [Bounded differences, Boucheron, Lugosi and Massart, Chapter 6](https://doi.org/10.1093/acprof:oso/9780199535255.001.0001)

For $U$ conditioned to belong to $A$, the exponential moment bound and Jensen give $\mathbb E(f\mid A)\le\mathbb E f+l/\lambda+n\lambda/8$ for $\lambda>0$. Minimizing in $\lambda$ gives $\mathbb E(f\mid A)\le\sqrt{2nl}$, including $l=0$ by a limit. Also

~~~math
 \Pr\big(f>\sqrt{2n(l+v)}\mid A\big)\le e^{-v}.
~~~

Indeed the displayed threshold exceeds $\mathbb E f+\sqrt{n(l+v)/2}$ or equals it. The upper tail in the full cube costs $e^{-l-v}$ and conditioning costs at most $e^l$.

A partial endpoint ranges over at most $Y$ values since it is a full sum with zeros outside the class. With total endpoint $y$ the final subtotal is determined by the others. Thus at most $Y^{t-1}$ cells contribute. If $B$ is uniform subject to $S=y$, its cell has $l=D_y-\ln\Pr(R(B)=a\mid S=y)$. Its conditional mean is $D_y+H(R(B)\mid S=y)\le D_y+(t-1)\ln Y$. Averaging the cell mean bound and using concavity of the square root proves the expectation claim. Cells with $l>D_y+(t-1)\ln Y+v$ have combined conditional probability at most $e^{-v}$ by their count. The cell tail bound on the remaining cells proves the stated tail.

## Signed division at the original prime multiplier

At a prime $p$ take $n=\lceil\log_2 p\rceil$, $u_i=x^i$ and $x\in\mathbb F_p^\times$. For a signed word $B$ write $F_B(T)=\sum_{i<n}(1-2B_i)T^i$. For $1\le t\le n$, the least number of terms of $F_B$ to erase so that

~~~math
                        T^t-x^t\ \mid\ F_{B,\rm retained}(T)
                                \quad\text{in }\mathbb F_p[T]
~~~

is exactly $E(B)$ for the partition into residues modulo $t$. Reduction modulo $T^t-x^t$ sends the coefficient at $T^r$ to the sum of surviving terms $\sum_{i\equiv r\pmod t}(1-2B_i)x^{i-r}$. Vanishing of these $t$ remainders is the collection of signed return equations above. Equivalently the one erased polynomial vanishes at all $\zeta x$ with $\zeta^t=1$ in an algebraic closure, since $t<p$ for odd $p$ at this width. The common erasure budget counts each erased position just once.

Hence at every eligible multiplier with $g=(\ln Y)/n\to0$, for any predetermined $t=t(p)$ with $tg\to0$, a uniformly sampled word in any chosen largest fiber admits this simultaneous division after $o(n)$ erasures with probability tending to one. One may let $t$ tend to infinity, or test a predetermined family of $e^{o(n)}$ partitions with the same maximum class count. Conversely if at a prescribed multiplier a fixed positive proportion of a largest fiber fails the division test at a fixed fractional erasure budget and a bounded $t$, the quantitative lower bound above applies to the ordinary sums at that multiplier. It remains open to prove such failures for all the high-order inputs needed in the finite cyclic problem.
