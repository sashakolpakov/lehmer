# When random masks retain a common algebraic factor

Fix a nonzero algebraic number $\alpha$, a density $0<t<1$, and $r\ge2$. Among the first $m$ powers of $\alpha$, sample a uniform mask of $\lfloor tm\rfloor$ labeled positions. Let $B_m$ be the largest number of sampled positions covered by $r$ disjoint parts of equal sum and equal size. Let $A_m$ be the same maximum with the sizes unrestricted. Empty parts are allowed. For independent Bernoulli selection at probability $t$, write $\mathbb E_t$ for expectation.

Both $A_m/m$ and $B_m/m$ converge in probability to the same number,

~~~math
          \rho_r(\alpha,t)=\sup_{L\ge1}\frac{\mathbb E_t A_L}{L}.          \tag{1}
~~~

For the three-part test, $\rho_3>t/2$ therefore makes the sampled mask pass with probability tending to one, while $\rho_3<t/2$ makes it fail with probability tending to one. The same conclusions hold simultaneously on any fixed number of uniform, mutually disjoint masks of that size whenever they fit. If $\alpha$ is an algebraic integer with no conjugate on the unit circle, (4) below gives two-sided computable bounds for this number, with geometric error. For factors with conjugates on the unit circle, (5)–(7) give a two-sided estimate at sufficiently small positive densities. For every fixed nontorsion algebraic unit the expansion at density zero can be computed to any specified finite order. [Three-mask test](three-position-sets-that-test-cyclic-subset-sum-growth-at-all-large-primes.md)

## Balancing cardinalities across blocks

Split any mask into consecutive blocks of length $L$, ignoring the final incomplete block. In each complete block maximize the covered size using equal-sum parts. Their sums remain equal after translating a block of exponents, since the translation multiplies each sum by the same nonzero scalar. Sort the $r$ part sizes and classify blocks by the differences of the larger $r-1$ sizes from the smallest. There are at most $(L+1)^{r-1}$ types. Group blocks of each type in batches of $r$. Assign the locally sorted parts to the global parts in cyclic order within a batch, with a different cyclic rotation in each block. Every global part gets the same total size. Indeed the smallest size in each block contributes to every part, and each of the $r$ differences, including zero, occurs once per part across the batch. The sums remain equal block by block. Thus for every mask

~~~math
 B_m\ge\sum_{j=1}^{\lfloor m/L\rfloor} A_L(J_j)-(r-1)L(L+1)^{r-1},       \tag{2}
~~~

where $J_j$ is the restriction in block $j$. This bounds the cost of balancing independently optimized blocks even when their masks are all different.

For an infinite iid Bernoulli mask, the interval maxima $A$ are stationary under shifting all exponents. They are superadditive by adjoining parts, and bounded by the interval length. Kingman's theorem applied to their negatives gives almost surely $A_m/m\to\sup_L\mathbb E_t A_L/L$. At each fixed $L$ the terms in (2) are iid, so their average converges to $\mathbb E_t A_L$. Taking the countable intersection over $L$ and using $B_m\le A_m$ proves the same limit for $B_m$. A witnessing $L$ in (1) gives an exponentially small lower-deviation probability at every strictly smaller coverage, by the bounded independent block variables in (2). [Kingman's theorem](https://galton.uchicago.edu/~lalley/Courses/Graz/Kingman.pdf)

Both maxima increase when sites are added. For an upper-deviation event, its probability on the uniform $k$-layer is at most the iid probability divided by $`\Pr(\mathop{\mathrm{Bin}}(m,t)\ge k)`$. For a lower deviation, divide by $`\Pr(\mathop{\mathrm{Bin}}(m,t)\le k)`$. This follows by coupling uniform layers as prefixes of a random permutation. At $k=\lfloor tm\rfloor$ the two denominators tend to $1/2$. This proves (1) for the stated sampling scheme. Each marginal of uniformly chosen disjoint masks has this law, so a finite union bound suffices.

## A finite upper estimate when no conjugate has modulus one

Suppose $\alpha$ is an algebraic integer with no conjugate of modulus one. Read a coloring from highest to lowest exponent. To test equality of all $r$ sums, keep $r-1$ differences against the last part, each updated by $v\mapsto\alpha v+c$ with $`c\in\{-1,0,1\}`$. Along a word starting and ending at zero, every such coordinate belongs to the finite set

~~~math
 \mathcal V=\{v\in\mathbb Z[\alpha]:
           |\sigma(v)|\le 1/\big||\sigma(\alpha)|-1\big|\text{ for every embedding }\sigma\}.
                                                                            \tag{3}
~~~

For contracting embeddings sum the earlier digits as a geometric series, and for expanding ones sum the remaining digits backwards from zero. The order $\mathbb Z[\alpha]$ is a lattice in its real and complex embedding space. An integer $h\ge|\mathcal V|$ is computable by bounding the coefficients in the power basis using the inverse embedding matrix and rational upper bounds. A block of $h$ consecutive absent sites forces all carries to be zero at both ends. Otherwise $v,\alpha v,\ldots,\alpha^h v$ are distinct elements of $\mathcal V$, since $\alpha$ is nonzero and nontorsion. Consequently the unequal-cardinality maximum $A$ is exactly additive over the segments between these empty blocks. [Finite carries for geometric powers](../../research/lehmer-mahler-measure/the-exact-density-of-dissociated-powers-from-a-finite-carry-graph.md)

Split an iid mask into blocks of length $h$, and put $q=(1-t)^h$. Write $\pi_t(C)=t^{|C|}(1-t)^{h-|C|}$ for the probability of a block mask $C$. If $C_1,\ldots,C_j$ are nonempty blocks, let $A(C_1\cdots C_j)$ be the finite maximum on their concatenation. For $k\ge0$ put

~~~math
 R_k=\frac{q^2}{h}\sum_{j=1}^k
   \sum_{C_1,\ldots,C_j\ne\varnothing}
                   A(C_1\cdots C_j)\prod_{i=1}^j\pi_t(C_i).
 \qquad
 0\le\rho_r(\alpha,t)-R_k\le(1-q)^{k+1}(1+kq).                          \tag{4}
~~~

In the infinite block sequence, each run of $j$ nonempty blocks bracketed by two empty blocks contributes its local maximum exactly once. Its expected contribution per position gives the $`j`$th term. Boundary runs in a window have bounded expected length in blocks, since they stop at the first empty block with geometric waiting time. Finally each run contributes at most $hj$. The omitted terms are bounded by $q^2\sum_{j>k}j(1-q)^j$, giving (4). All terms of the finite sum are computable by reducing integer polynomials modulo the minimal polynomial of $\alpha$. The value of $h$ can depend on the degree and on the distances of individual conjugates from the unit circle.

The resulting function of density is real analytic on $0<t<1$. In a complex neighborhood of any such $t$, the sum of the absolute nonempty-block weights is $(|z|+|1-z|)^h-|1-z|^h<1$, by continuity from its value $1-q$ on the real axis. The renewal series then converges locally uniformly. As $t\downarrow0$, its terms with $j\ge3$ total $O_\alpha(t^3)$ by (4) with $k=2$. For $j=1,2$, a mask with at most two sites contributes zero. Two distinct powers of a nonzero nontorsion number cannot coincide or be negatives of each other. Thus $\rho_r(\alpha,t)=O_\alpha(t^3)$ near zero. In particular $\rho_r(\alpha,t)=t/2$ occurs at only finitely many densities on any closed subinterval of $(0,1)$.

As an example of (2), at the real root of $X^3-X-1$ the three sums $\alpha^2+\alpha^3$, $1+\alpha^4$ and $\alpha^5$ agree. Whenever a six-site block contains the five indicated positions, it supplies coverage five with local sizes $2,2,1$. Rotating their assignments in batches of three gives $\rho_3(\alpha,t)\ge5t^5/6$ for the equal-size test at every density.

## A computable renewal bound allowing conjugates on the unit circle

Let $\alpha$ be a nontorsion algebraic unit, put $H=\log M(\alpha)>0$, and count its $u$ conjugates of modulus one, counting a complex pair twice. The same limiting coverage has two-sided finite estimates throughout

~~~math
                         u\log(1/(1-t))\lt H.                                 \tag{5}
~~~

Choose a rational $R$ between $(1-t)^{-u}$ and $e^H$, and a rational $C\ge1$ bounding the product of $1/\big||\sigma(\alpha)|-1\big|$ over the embeddings off the unit circle. For $j\ge1$ let $g(j)$ be the smallest positive integer such that $R^{g(j)}>Cj^u$. These choices and $g(j)$ can be computed by algebraic comparisons at rational $t$. Suppose the upper portion of a word of length at most $j$ is separated from its lower portion by $g(j)$ empty sites. In each coordinate of an equal-sum coloring write its vanishing difference as $A(\alpha)+\alpha^{a+g(j)}B(\alpha)=0$, with $\deg A<a$ and upper word $B$ of length at most $j$. At expanding embeddings use the lower word to obtain $|B(z)|\le |z|^{-g(j)}/(|z|-1)$; at contracting embeddings the upper word gives $|B(z)|\le1/(1-|z|)$; at the remaining embeddings $|B(z)|\le j$. Hence $`|\mathop{\mathrm{Norm}}B(\alpha)|\le Cj^u e^{-Hg(j)}<1`$. The norm is integral, so the upper and lower portions have equal sums separately. [Norm separation of power blocks](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

Read an iid mask from high to low exponents. Stop at the first index $T=j$ such that $j\ge g(j)$ and the last $g(j)$ sites are empty. The word read at this stop can be detached from every returning coloring of the remaining positions. Conversely separately equal-sum colorings can always be joined. Restart the rule at index one on the unread lower sites. The successive lengths and rewards are iid. Write $U_T$ for the maximum covered size of the stopped word, assigning the powers in the high-to-low order in which that word was read. For every $L$ the disjoint $g(L)$-site windows within the first $L$ sites give

~~~math
   \Pr(T>L)\le a_L:=\big[1-(1-t)^{g(L)}\big]^{\lfloor L/g(L)\rfloor}.
                                                                            \tag{6}
~~~

An empty such window would trigger a stop no later than its end, since $g$ is nondecreasing. Put $\theta=u\log(1/(1-t))/\log R<1$. We have $g(L)\le1+\log(CL^u)/\log R$ and $(1-t)^{g(L)}\ge (1-t)^{1+\log C/\log R}L^{-\theta}$. Thus (6) is bounded by $\exp(-cL^{1-\theta}/\log(2L))$ for all sufficiently large $L$, with effective constants. In particular $T$ has finite moments of every order. The strong law applied to successive cycle lengths and rewards, with the unfinished cycle negligible after division by $m$, gives

~~~math
                \rho_r(\alpha,t)=\frac{\mathbb E_t U_T}{\mathbb E_t T}.
                                                                            \tag{7}
~~~

Reversing an iid window for the high-to-low scan leaves its law unchanged. Both expectations truncated to $T\le L$ can be enumerated exactly at rational $t$. Each tail is at most $L a_L+\sum_{j\ge L}a_j$, which has an effective summable majorant from (6). This decides strict comparisons in (5), including for individual Salem numbers. The density range can shrink when the degree increases or $H$ decreases.

For each fixed unit, the expansion of (7) at $t=0$ **to any prescribed finite order** is computable. Fix $t_0$ in (5) and keep its choices of $R,C,g$ at all $t\le t_0$. Coupling by common uniform random numbers gives $T(t)\le T(t_0)$, so these second moments are uniformly bounded. Given an order $q$, choose a fixed $L$ with $\lfloor L/g(L)\rfloor\ge2(q+1)$. By (6) and $1-(1-t)^{g(L)}\le g(L)t$, the probability of $T>L$ is $O_L(t^{2(q+1)})$. Cauchy–Schwarz bounds each expectation lost there by $O_{\alpha,L}(t^{q+1})$. The truncated numerator and denominator are finite polynomials in $t$, and the denominator has positive constant term because the all-empty word stops by this $L$. Formal division therefore gives the expansion through order $q$.

In particular, if $k$ is the least support size of any nonempty union of $r$ disjoint equal-sum parts, then $\rho_r(\alpha,t)$ has exact order $t^k$ at zero. A fixed width-$`w`$ witness gives the lower bound $kt^k/w$ by (1). For the upper bound use the preceding truncation with $q=k$; a stopped word of length at most $L$ can only contribute when at least $k$ of the first $L$ sites are present. If there is no witness then (1) is identically zero. These are pointwise statements in the polynomial: they supply finite coefficients of each individual expansion, without controlling its error uniformly across degrees.

## What finite quotients and small measures can force

The cyclic-shift inequality gives a direct obstruction to testing native equalities in a small finite quotient. In any abelian group of order $G$, a mask with $D$ sites omitted by an optimal equal-size, equal-sum packing satisfies

~~~math
        \log G\ge\frac{D}{r-1}\log\frac r{r-1}-\log(D+1).
~~~

If $\log G=o(m)$, every density-$`t`$ mask consequently has coverage $tm-o(m)$, for every list. The same argument applies to a product of simultaneous quotients using the order of that product. [Cyclic-shift inequality](near-complete-equal-partitions-of-sampled-power-positions.md#how-many-sites-a-maximal-partition-misses)

There is also a deterministic retention range directly at an algebraic integer. Write $H=\log M(\alpha)$ and $d=\deg\alpha$. The full binary support at length $m$ has logarithm at most $mH+O(d\log(2m))$, by bounding each conjugate coordinate and separating distinct algebraic integers by the norm of their difference. Applying the cyclic-shift inequality to the unused sites therefore gives

~~~math
 \rho_r(\alpha,t)\ge t-\frac{(r-1)H}{\log(r/(r-1))}.
~~~

In particular, for $r=3$ and $t>4H/\log(3/2)$, **every** mask of size $\lfloor tm\rfloor$ has a packing covering at least half its sites for all sufficiently large $m$ at that fixed source. Additional masks, even if selected adaptively, retain the common native factor in this range. The renewal formula supplies upper certificates for individual factors away from the unit circle. The variable-gap estimate also treats individual factors in (5). A uniform exclusion at one positive density for the unrestricted factors remains open. [Native support bound](../2026-12-09/the-crossover-in-binary-doubling-on-a-rare-random-mask.md#from-radial-packing-to-algebraic-and-prime-endpoints)
