# How many nonzero residues have several disjoint equal-size representations?

Put $n=\lceil\log_2 p\rceil$, and take $x\in\mathbb F_p^\times$ of order greater than $\sqrt p$. Let $E=-\ln\Pr(X=X')$ for two independent fair binary sums on $1,x,\ldots,x^{n-1}$. Suppose $E=o(n)$ along a sequence of such primes. For each fixed $r\ge2$, there is a single cardinality $k$ such that **more than any fixed power of $n$** distinct nonzero residues have $r$ pairwise disjoint $k$-site representations. All use ordinary positive binary subsets of the original $n$ sites.

More precisely, take an integer $L=\lceil C_r(E+\ln(n+1))\rceil$ with a sufficiently large constant depending only on $r$. For each integer
$$
 1\le t\le\min\left\{\frac{n}{2L},\ c\left(\frac{\ln n}{\ln\ln n}\right)^{1/4}\right\},          \tag{1}
$$
there is a common size $k$ at which at least
$$
 (1-o(1))\binom{n-(L-1)t}{t}-1                                            \tag{2}
$$
distinct nonzero residues have the required representations. Here $c>0$ is an absolute small constant. At **every** $1\le t\le n/(2L)$, including the larger values beyond (1), the logarithm of the number of nonzero endpoints on one size layer is at least $t(\ln n-O(\ln\ln n))$. Consequently at some size there are at least $\exp(c_r(n/E)\ln n)$ such residues. This leaves a gap to a lower bound with logarithm proportional to $n$.

## Obtaining one nonzero sum on a short interval

It suffices to use the next even number of rows if $r$ is odd. Write $B_r$ for a fixed-petal sunflower base for $r\ge3$ and, for $r=2$, take $B_2=2$. We recall the short argument so that the prime and width quantifiers are explicit. Suppose there are no $r$ disjoint equal-size representations of any nonzero endpoint on the first $L$ powers. Call a nonempty zero-sum subset primitive if none of its proper nonempty subsets sums to zero. The number of primitive $j$-subsets through a specified pivot is at most $B_r^{j-1}$. Otherwise deleting that pivot gives an $r$-sunflower of $(j-1)$-sets. Restoring the pivot gives a common nonempty core; it is proper in each primitive set, so its sum is nonzero. The disjoint petals all have the same positive size and their common sum is the negative of the core sum. For $r=2$, any two distinct sets through a pivot already give such petals. [Fixed-petal sunflower theorem, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/An-exponential-bound-for-sunflowers-November-24-2026/README.md)

Retain each site with probability $u=1/(4B_r)$. Since no one-site set sums to zero, the expected number of surviving primitive sets is at most $Lu\sum_{j\ge2}(B_ru)^{j-1}=Lu/3$. Deleting one site from each surviving primitive leaves, for some choice, a zero-sum-free list of size $m\ge 2Lu/3$. On this list there is no $r$-way equal-size packing at any endpoint. The cyclic-shift matrix inequality for an even $r<p$ then gives
$$
 m\ln(r/(r-1))\le (r-1)[2E+\ln(m+1)].
$$
Here the collision exponent of the retained list is at most $E$ by convolution. This inequality contradicts our choice of $C_r$ for all large $p$. Thus some $s\ne0$ has $r$ such representations of one size $k_0$ on the first $L$ sites. [Cyclic-shift inequality, (7)](how-many-disjoint-positive-representations-can-share-one-value.md#a-cyclic-shift-matrix-for-genuinely-disjoint-representations)

## Translating those representations without losing endpoints

Take any $t$ starting positions in $[0,n-L]$ separated from each other by at least $L$. Translate all $r$ rows of the short representation to each start, then unite the copies row by row. The resulting $r$ disjoint rows all have size $tk_0$ and common sum $s\sum_{i\in I}x^i$. There are exactly $\binom{n-(L-1)t}{t}$ admissible start sets $I$, by subtracting $0,L-1,\ldots,(t-1)(L-1)$ from their ordered positions.

We count nontrivial collisions even on the larger family of all $t$-sets in $[0,n)$. For two distinct sets with the same sum and common part of size $t-j$, the signed difference has $2j$ distinct positions. Split it into minimal nonempty vanishing signed subsums. Their sizes $s_i$ are at least three: powers at distinct positions are distinct, and none are opposites since $\operatorname{ord}_p(x)>2n$ for large $p$. For each size $b$ there are at most $n\exp(Cb^5\ln(2b))$ positioned signed minimal relations. This is the finite-prime circuit estimate on logarithmic windows, valid uniformly in the mark. It follows by lifting short intervals to characteristic zero and applying the bound for nondegenerate linear equations in a multiplicative group. [Finite-prime circuit count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-minimal-signed-relations-small-dissociation-forces.md) · [Unit-equation theorem](https://annals.math.princeton.edu/2002/155-3/p04)

There are at most $\lfloor 2j/3\rfloor$ components and $\sum_i s_i^5\ln(2s_i)\le (2j)^5\ln(4j)$. Choosing the common part, the component sizes, and then the positioned signed components bounds the number of ordered colliding pairs with that $j$ by
$$
 \binom{n}{t-j} n^{\lfloor2j/3\rfloor}\exp(C' j^5\ln(2j)).
$$
The exponential absorbs all ordered compositions of $2j$. Divide by $\binom nt$ and use $\binom{n}{t-j}/\binom nt\le (2t/n)^j$. For $c$ in (1) sufficiently small the quotient is at most $n^{-j/6}$ uniformly. Summing over $j\ge1$ gives $O(n^{-1/6})\binom nt$ colliding pairs. In (1) the number of admissible sets is at least $3^{-t}\binom nt$ for all large $n$, by comparing the $t$ factors with $n-(L-1)t\ge n/2$. Since $3^t=n^{o(1)}$, deleting every admissible set involved in a nontrivial collision costs a vanishing fraction. The remaining sums are distinct after multiplication by $s\ne0$. Discarding a possible zero endpoint proves (2).

## One independent choice of translation per block

For the full range $1\le t\le n/(2L)$ divide the first $tW$ sites into blocks of width $W=\lfloor n/t\rfloor$. In each one there are $b=W-L+1\ge W/2$ possible starts for the short representation. Let $D$ be a maximal dissociated subset of $1,x,\ldots,x^{b-1}$, meaning that its binary sums are distinct. Each original power is a signed sum of elements of $D$ by maximality. The full binary support on these $b$ sites is therefore at most $(2b+1)^{|D|}$. The all-prime support estimate applied to this interval gives $|D|\gg b/(\ln(2n))^4$. The collision form of the same estimate on all $n$ sites gives $E\gg n/(\ln(2n))^3$, so $t\ll (\ln(2n))^3$ and $\ln|D|\ge\ln n-O(\ln\ln n)$. [All-prime mask estimate, (4)](what-one-slow-mask-forces-at-every-prime.md#size-of-the-remaining-loss)

Independently in each block choose a start whose local power is uniform on $D$. All resulting endpoints have $r$ disjoint representations of size $tk_0$. Write $f(y)=|D|^{-1}\sum_{v\in D}\exp(2\pi i v y/p)$. By Fourier inversion the collision probability for their common endpoint is the uniform mean over $y\in\mathbb F_p$ of $\prod_{j<t}|f(sx^{jW}y)|^2$. Hölder bounds this by the mean of $|f(y)|^{2t}$ since all the multipliers are nonzero.

For completeness let $F=|D|f$. For each of the four real projections $Z=\pm\Re F,\pm\Im F$, the chord bound $e^{vz}\le\cosh v+z\sinh v$ on $[-1,1]$ gives $\mathbb E e^{vZ}\le(\cosh v)^{|D|}\le e^{|D|v^2/2}$. Indeed every nonconstant product in the expansion has mean zero by dissociation and character orthogonality. Consequently $\Pr(|F|>a)\le4\exp(-a^2/(4|D|))$ and $\mathbb E|f|^{2t}\le(Ct/|D|)^t$ by integration. The support has at least $(|D|/(Ct))^t$ points by Cauchy–Schwarz. Removing zero and inserting the bounds for $|D|,t$ proves the full-range claim. The choices in separate blocks need no joint dissociation. Their Fourier moments agree after dilation, which is enough for the collision estimate.

In particular, an upper bound $n^A$ for the number of such residues at each individual size, for some fixed $r,A$ uniformly over the eligible marks, would imply a uniform positive lower bound for $E/n$. The full-list hypothesis of that implication is false: the negative of Lehmer's number gives exponentially many such residues for every fixed $r$ on a positive proportion of high-order reducing primes. Allowing a dense, multiplier-dependent choice of signed sites gives an equivalent criterion for the entropy gap that still permits $n^A$ exceptional residues at every size. [Counterexample on the full list](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md) · [Signed-mask equivalence](how-many-nonzero-disjoint-packing-targets-survive-an-arbitrary-signed-mask.md)
