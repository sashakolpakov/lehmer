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

## The signed Hamming shells around one endpoint

Take $n=\lceil\log_2 p\rceil$, $\operatorname{ord}_p(x)\ge n$, and $g=(\ln Y)/n$. Let $\phi(v)=\sum_{j<n}v_j x^j$ for $v\in\mathbb Z^n$, and put $\Lambda_h=\{v:\sum_j|v_j|\le h\}$. The signed shell consists of the $2^h\binom nh$ vectors supported on exactly $h$ sites with coefficients of modulus one. The previous cardinality-layer bounds give near uniqueness for unsigned sums on long windows at selected primes. Here the estimates concern all sign choices on the original sites, allowing multiple flips from different lifts of the same endpoint, at every sufficiently slow multiplier. [Previous cardinality-layer estimates](../../research/lehmer-mahler-measure/ordinary-sums-of-a-fixed-number-of-powers-at-a-slow-multiplier.md) · [Long-window near uniqueness](../2026-12-15/near-unique-sums-and-products-on-long-prime-power-windows.md)

For each fixed $h\ge1$, along every sequence with $g\to0$, all sufficiently large inputs satisfy

~~~math
 \#\{(u,v)\in\Lambda_h^2:u\ne v,\ \phi(u)=\phi(v)\}
                                      \le C_h n^{h-2}.                 \tag{1}
~~~

For $h\le2$ there are zero such pairs. The same conclusions hold at every $g\le 1/55$ whenever

~~~math
       \frac{(1/55+10^{-7})\ln(2h)}{\ln 2}+\frac3{160}<\frac{11}{16}.
                                                                        \tag{2}
~~~

To prove this, the inverse at a slow input supplies a reciprocal nontorsion algebraic unit $\alpha$, of degree $d=o(n)$ and log measure $H=o(1)$, whose minimal polynomial vanishes at $x$ modulo $p$. Any nonzero native value of a difference in (1) has norm divisible by $p$ and log absolute norm at most $d\ln(2h)+(n-1)H$. This is $o(n)$ at fixed $h$. Under (2) the fixed-scale inverse gives $d\ln2/n\le1/55+10^{-7}$ and $H<3/160$, and $\ln p>(11/16)n$. At widths below $256$ the fixed rate hypothesis is impossible. Thus all comparisons lift to one $\alpha$ in either case. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Fixed-scale bounds](ordinary-binary-growth-from-collisions-on-lattice-triangles-and-grids.md#norms-for-a-collision-observed-on-the-plane)

Expand $u$ and $v$ into signed occurrences, and cancel all common signed occurrences. If $\ell$ occurrences were canceled from each side, the residual equation has at most $2t$ terms for $t=h-\ell$. Take the minus sign for the second side. At each occupied exponent the remaining terms all have the same sign, including when a coefficient is repeated. Consequently no pair can be opposites, since $\alpha$ has infinite order. In any vanishing subsum with signed terms $z_i$, reciprocity also gives $\sum_i z_i^{-1}=0$. For three terms the first two elementary symmetric functions vanish, so their cubes are equal. Their quotients would then be cube roots of unity. For signed powers of a nontorsion $\alpha$ this forces identical exponents and identical signs, which cannot sum to zero. For four terms the first and third elementary symmetric functions vanish, so their multiset is stable under negation, again impossible. These arguments include multiplicities. Thus every minimal vanishing block has at least five terms.

Partition the residual occurrences into minimal vanishing blocks. In a block of size $m$, divide by a fixed signed term. With signs fixed this gives a nondegenerate unit equation in at most $m-1$ variables and rank at most $m-1$, since each variable is an integral power of $\alpha$. The unit-equation bound gives at most $\exp((12h)^{6h}(2h+1))$ lists of relative exponents in a block. Each such list has at most $n$ translations into the original interval. There are at most $\lfloor 2t/5\rfloor$ blocks and the canceled occurrences have at most $(2n)^\ell$ choices even if some coincide. The signs, term labels, counts and partitions cost only $\exp(O(h\ln(2h)))$ in total outside the unit-equation bounds. A nontrivial row requires $t\ge3$. Its power of $n$ is therefore at most

~~~math
          h-t+\lfloor 2t/5\rfloor\le h-2 .
~~~

This proves (1) with $\ln C_h\le O(h^2)(12h)^{6h}+O(h\ln(2h))$, with absolute implied constants. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

For an endpoint $y$ and a nonempty set $K\subset S^{-1}(y)$, let $N_h(K)$ be all endpoints obtained by toggling exactly $h$ bits in any member of $K$, and set $D_K=n\ln2-\ln|K|$. For $h\le n$ in either range of (1),

~~~math
         |N_h(K)|\ \ge\ 2^h\binom nh e^{-hD_K/n}-C_h n^{h-2}.          \tag{3}
~~~

Indeed for each $h$-set $I$ the signed increments in those positions are indexed by the distinct projections $\pi_I(K)$, with sign $1-2b_i$ at each flipped coordinate. Summing their cardinalities counts all the increment vectors before evaluation. For uniform $B$ on $K$, the average over $I$ of $\ln|\pi_I(K)|$ is at least $(h/n)\ln|K|$. To see this, expand the entropy of each projection by the chain rule in increasing coordinate order and condition each bit on all its preceding coordinates. Each coordinate occurs in a fraction $h/n$ of the projections, and extra conditioning can only decrease its entropy. Jensen's inequality gives the stated lower bound before the at most $C_hn^{h-2}$ lost evaluations.

In particular, suppose that for one largest fiber $K$ the union $N_h(K)$ occupies at most a fraction $1-\delta$ of $2^h\binom nh$, with $h$ fixed and $0<\delta<1$. Along any such sequence with $n\to\infty$ one has $\liminf g>0$. Under (2) the explicit lower bound is $\min(1/55,-\ln(1-\delta)/h)$ for this lower limit. Indeed $D_K\le ng$ and $C_hn^{h-2}/(2^h\binom nh)=O_h(n^{-2})$. There is no requirement on how many independent eight-site cubes occur in the word.

For any finite nonempty list of subsets $K_j\subset S^{-1}(y_j)$, remove from the signed shell every vector taking the same value as a different shell vector. Equation (1) removes at most $C_h n^{h-2}$ vectors. On the rest $\phi$ preserves arbitrary intersections, and their images are disjoint from the removed images. This yields, uniformly in the number of sets,

~~~math
 \left|\bigcap_j(N_h(K_j)-y_j)\right|
     = \sum_{|I|=h}\left|\bigcap_j\pi_I(K_j)\right|+O(C_h n^{h-2}).
~~~

For two individual words in one fiber at Hamming distance $s$, the overlap of their two endpoint shells is consequently $\binom{n-s}{h}+O(C_h n^{h-2})$, with the binomial zero for $n-s<h$. For addition, take any integer vector sets $U,V\subset\Lambda_h$ and apply (1) at radius $2h$ whenever that radius lifts. Since $U+V\subset\Lambda_{2h}$, one obtains the uniform two-set bound

~~~math
       0\le |U+V|-|\phi(U)+\phi(V)|\le C_{2h}n^{2h-2}.
~~~

Finally one may allow $h$ to grow under $hg\to0$, $g\to0$ and $\limsup 6h\ln(2h)/\ln\ln n<1$. The varying inverse bound gives $d/n=O(g/\ln(1/g))$ and $H=o(1)$, hence $d\ln(2h)+(n-1)H=o(n)$. The explicit estimate on $C_h$ gives $C_h=n^{o(1)}$, and $h!=n^{o(1)}$. Thus the relative loss against the full signed shell is $n^{-2+o(1)}$. At a largest fiber (3) occupies a fraction $1-o(1)$ of that shell. The uniform growth problem still requires a reason for some fixed-radius deficit, or another source of growth outside these sparse neighborhoods.
