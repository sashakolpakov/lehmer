# Lifting small binary supports at logarithmic width at every prime

Write $`S_N(x)`$ for the subset sums of $`1,x,\ldots,x^{N-1}`$ in $`\mathbb F_p`$, and $`m_N(x)`$ for the largest probability of a residue when the digits are independent fair bits. Fix $`C>0`$ and put $`N=\lceil C\log p\rceil`$. There is a $`\delta_0(C)>0`$ with the following property. For each fixed $`0<\delta<\delta_0(C)`$, at every sufficiently large prime, suppose

```math
 \mathop{\mathrm{ord}}_p(x)\ge(\log_2 p)^2,\qquad m_N(x)\ge p^{-\delta}.
```

This includes every eligible $`x`$ for which $`|S_N(x)|\le p^\delta`$. There is a monic, irreducible, noncyclotomic unit polynomial $`Q`$ with $`Q(x)=0\bmod p`$ and $`\deg Q\le 8\delta\log_2 p`$. Put $`w=(\log 2)/(8\delta)`$ and $`E(w)=K(1+w)e^{-2w}`$ with $`K`$ an absolute constant. At any complex root $`\alpha`$ of $`Q`$, each modular residue at the **original width** $`N`$ contains at most $`\exp(NE(w))`$ distinct algebraic word values. In particular

```math
 |S_N(x)|\le |S_N(\alpha)|\le e^{NE(w)}|S_N(x)|,\qquad
 m_N(\alpha)\ge e^{-NE(w)}m_N(x).                               \tag{1}
```

Every signed relation on at most $`e^{2w}`$ occupied positions in that window holds at $`x`$ exactly when it holds at $`\alpha`$. In particular this one polynomial works simultaneously for all these choices of positions. The proof uses the lattice covering and Gaussian-mass results of Letwin, Reis and Rothvoss. [October 2026 preprint, Theorem 1.2 and Corollary 4.4](https://arxiv.org/pdf/2610.29238)

It follows that Lehmer's conjecture is equivalent to a bound $`|S_{\lceil C\log p\rceil}(x)|\ge p^\epsilon`$ for all eligible multipliers at every sufficiently large prime, for some fixed positive $`C,\epsilon`$. Under Lehmer this holds for each fixed $`C>0`$ with an $`\epsilon`$ depending on $`C`$. The published finite-field equivalence bounds the number of exceptional primes. An unconditional positive uniform exponent remains open. [Breuillard and Varjú, Theorems 1 and 4](https://arxiv.org/pdf/1810.13363#page=2)

The same assigned polynomials control every subset of positions and every simultaneous choice of multipliers, with a single fiber bound. Passing to the quadratic norm-one torus also gives a criterion stated entirely in terms of a second-order recurrence in the prime field. [Simultaneous lifting](simultaneous-lifting-of-binary-subset-sums-on-every-mask.md) · [Binary sums of traces](binary-subset-sums-of-the-reciprocal-trace-powers.md) · [The nonsplit norm-one criterion](testing-lehmer-on-the-nonsplit-norm-one-tori.md)

## Following the congruence lattice as the word grows

Identify a coefficient vector of length $`t`$ with a polynomial of degree below $`t`$. Its evaluation kernel $`L_t\subset\mathbb Z^t`$ modulo $`p`$ has index and covolume $`p`$. Give the coefficient space its ordinary Euclidean metric. For a lattice $`L`$, take the lower convex hull of the least log covolume of a sublattice of each rank, starting at zero. The successive slopes are in increasing order. Let $`V_t`$ be the rational subspace spanned by the initial part of this filtration through all slopes at most $`w`$, and set $`k_t=t-\dim V_t`$. The primitive lattice in the low subspace has largest slope at most $`w`$. Every rank-$`j`$ sublattice of the orthogonal projection of $`L_t`$ off $`V_t`$ has determinant at least $`e^{wj}`$, strictly greater for $`j>0`$. These statements follow by taking inverse images of projected sublattices and factoring covolumes at the vertex of the polygon. The cutoff including all slopes equal to $`w`$ may be taken at a slightly larger generic level for each fixed lattice. All slopes of $`L_t`$ are nonnegative by integrality of exterior vectors, and their sum is $`\log p`$. Thus $`k_t\le (\log p)/w`$. [Lattice filtration and determinants](lattice-slopes-and-sparse-returns-of-binary-powers-at-every-prime.md#lattice-slopes-under-an-automorphism)

Both padding maps $`f\mapsto f`$ and $`f\mapsto Tf`$ send $`L_t`$ isometrically into $`L_{t+1}`$. Both send $`V_t`$ into $`V_{t+1}`$. Indeed, compose either map on the low lattice with orthogonal projection to the target high quotient. If its image has positive rank $`j`$, that image is a sublattice of determinant greater than $`e^{wj}`$. But its determinant is at most that of the source modulo its primitive kernel, by contraction. This last determinant is at most $`e^{wj}`$ by the upper bound on the source slopes. It follows that

```math
                    V_t+TV_t\subseteq V_{t+1}.                       \tag{2}
```

A nonzero finite-dimensional space $`V`$ of polynomials satisfies $`\dim(V+TV)\ge\dim V+1`$ by looking at the largest degree. Equality forces $`V=P\mathbb Q[T]_{<\dim V}`$ for one polynomial $`P`$. Indeed $`U=\{f\in V:Tf\in V\}`$ has codimension one in $`V`$. When $`\dim V>1`$, we have $`U+TU=V`$ by the same dimension bound. Induction from dimension one proves the assertion. Hence $`k_t`$ cannot increase once $`V_t\ne0`$. If $`k_{t+1}=k_t>0`$ there, the equality case gives such a $`P`$ for $`V_t`$, of degree at most $`k_t`$. Choose its coefficients primitive and integral.

When $`k_t>0`$, every integer polynomial in $`V_t`$ already vanishes at $`x`$. Otherwise the kernel on $`V_t\cap\mathbb Z^t`$ has index $`p`$, so $`\det(L_t\cap V_t)\ge p`$. The high quotient has determinant greater than one when $`k_t>0`$, contradicting $`\det L_t=p`$. In particular $`P(x)=0`$.

## Keeping a positive high rank

Put $`b=\lfloor(\log p)/w\rfloor`$. For $`\delta`$ sufficiently small in terms of $`C`$, $`b+1<N`$, so $`V_N\ne0`$. We show $`k_t>0`$ for $`N\le t\le N+b+1`$. If $`k_t=0`$, then $`e^w L_t^*`$ is weakly stable, meaning every nonzero sublattice has determinant at least one. This follows by duality from the upper slope bound. The Euclidean covering bound gives a representative of each of the $`p`$ integral cosets in a ball of radius $`A e^w\sqrt t`$, for an absolute $`A`$, since a standard Gaussian vector has expected length at most $`\sqrt t`$. Select one per coset. Their $`\ell_1`$ norms are at most $`R=A e^w t`$. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Take the uniform integer digit cube $`[0,q-1]^t`$ where $`q=2^j`$. The translates of any single modular fiber by our $`p`$ representatives are disjoint. Place disjoint unit cells at the translated integer points. They fit inside a cube of side $`q`$ enlarged by an $`\ell_1`$ ball of radius $`R`$. Its volume is bounded by

```math
 q^t\sum_{i=0}^t {t\choose i}\frac{(2R/q)^i}{i!}
 \le q^t\exp\big(2\sqrt{2tR/q}\big).
```

The sum is obtained by choosing the coordinates outside the cube and integrating a simplex in each sign orthant. The inequality follows from $`{t\choose i}\le t^i/i!`$ and the exponential series. Thus the maximum probability for $`q`$ digits is at most $`p^{-1}\exp(2t\sqrt{2Ae^w/q})`$. Choose the least power of two $`q\ge A_C e^w`$ with $`A_C`$ large enough that this is at most $`p^{-3/4}`$ for $`t\le 2N`$. For all sufficiently small fixed $`\delta`$, $`j\le 2w/\log2`$. The uniform $`q`$-digit sum is a sum of $`j`$ independent scaled binary sums, so its maximum probability is at least $`m_t(x)^j`$. Hence $`-\log m_t(x)\ge 3\delta\log p`$. On the other hand $`m_t(x)\ge m_N(x)^2\ge p^{-2\delta}`$ for $`N\le t\le2N`$, by splitting into two blocks and choosing a most probable value in each. This contradiction proves the high-rank assertion.

The nonincreasing positive integers $`k_t`$ now have an equal consecutive pair with $`N\le t\le N+b`$. Work with the polynomial $`P`$ found at that width, padding the original $`N`$ digits with zeros.

## How many algebraic values can share a modular sum?

Let $`\pi`$ be orthogonal projection off $`V_t`$, and put $`\Gamma=\pi L_t`$. The lattice $`e^{-w}\Gamma`$ is weakly stable. Inside any one modular fiber the projected words lie on a translate of $`\Gamma`$. All of them lie in the ball of radius $`\sqrt N/2`$ about the projection of the word with its first $`N`$ entries equal to one half and all other entries zero. Let $`\rho_s(G)=\sum_{v\in G} e^{-\pi\|v\|^2/s^2}`$, where the $`\pi`$ in the exponential denotes the usual constant. For any translate the Gaussian sum is bounded by the centered one, by Poisson summation. The number of distinct projected points in this fiber is therefore at most

```math
 \exp\!\left(\frac{\pi N}{4s^2}\right)
 \left(1-\exp\!\left[-\frac{e^{2w}}{2e s^2}\right]\right)^{-k_t}.
```

Here the second factor bounds $`\rho_s(\Gamma)`$ by the weakly stable Gaussian-mass theorem. Take $`s^2=e^{2w}/(4e(w+1))`$. Since $`k_t\le N`$, the log of the displayed quantity is at most $`NE(w)`$. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

The most probable modular fiber has at least $`2^Np^{-\delta}`$ words, which exceeds $`e^{NE(w)}`$ for small fixed $`\delta`$. Two distinct words in that fiber have the same projection. Their signed difference belongs to $`V_t`$, so is divisible by $`P`$. After removing its initial monomial it has leading and constant coefficients $`\pm1`$. Consequently all nonmonomial irreducible factors of $`P`$ can be normalized to monic integral unit polynomials. Since $`P(x)=0`$ and $`x\ne0`$, at least one such factor $`Q`$ vanishes at $`x`$. Its degree is at most $`k_t\le b`$. It is noncyclotomic since a marked cyclotomic factor $`\Phi_j`$ would give $`\mathop{\mathrm{ord}}_p x\mid j`$ and $`\varphi(\mathop{\mathrm{ord}}_p x)\le\deg Q`$. For large $`p`$ the order hypothesis makes this totient greater than $`b`$, by $`\varphi(a)\gg a^{3/4}`$.

Two words with the same projection differ by a multiple of $`Q`$, so they give the same algebraic value. Conversely each algebraic value has a unique reduction. This proves (1). Any signed modular return of squared length at most $`e^{2w}`$ projects to zero, since every nonzero vector of $`\Gamma`$ has length strictly greater than $`e^w`$. This proves the exact sparse-relation assertion.

## Consequence for the gap

Write $`h_*`$ for the infimum, over nontorsion units, of the limiting log support size per digit. The characteristic-zero entropy comparison gives $`h_*>0`$ exactly when Lehmer holds. Subadditivity gives $`\log|S_N(\alpha)|\ge Nh_*`$ for every such unit. Thus under Lehmer choose $`\delta`$ with $`\delta/C+E(w)<h_*`$. Formula (1) prevents any eligible modular support of size at most $`p^\delta`$ at every sufficiently large prime. In the other direction, if Lehmer fails, take a fixed unit of arbitrarily low support rate. A positive density of primes admit a root of its polynomial. On a dyadic interval $`[X,2X]`$ discard primes dividing its norms of $`\alpha^j-1`$ through $`j\le(\log_2(2X))^2`$. The log of their product is $`O_\alpha((\log X)^4)`$, so the remaining root primes still have positive density in those intervals. At any such reduction the modular count is bounded above by the native count. This proves the equivalence. [Characteristic-zero comparison and reduction at root primes](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy)

One can also read the height of the recovered polynomial directly from a large modular atom. For $`H=\log M(Q)`$, let $`v=\sqrt{1-e^{-2H}}`$ and $`I(H)=v\,\mathop{\mathrm{arctanh}}(v)-H`$. The native largest-atom estimate and (1) give $`I(H)\le\delta\log p/N+E(w)`$. Since $`I(0)=0`$, $`I`$ increases and $`I'(0)=1`$, these recovered measures approach one whenever the modular exponent approaches zero, in the fixed-parameter limit. [Native binary atom estimate](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Comparing the finite minima directly

Let $`b_N`$ be the minimum of $`|S_N(\alpha)|`$ over all nontorsion algebraic units. For every $`N\ge1`$, odd prime $`p`$, and multiplier with $`\varphi(\mathop{\mathrm{ord}}_p x)\ge N`$, one has

```math
 \frac{\log |S_N(x)|}{N}\ge \frac{\log b_N}{N}
       -E\!\left(\frac{\log p}{2N+1}\right).                       \tag{3}
```

In this argument use $`w=(\log p)/(2N+1)`$. The determinant $`p`$ forces $`k_t>0`$ for all $`t\le 2N`$, since otherwise $`\log p\le tw`$. If $`V_N=0`$, the projected points are all the binary words and the same Gaussian calculation bounds each modular fiber by $`e^{NE(w)}`$. If $`V_N\ne0`$, its codimension is less than $`N`$. There is a pair of equal successive codimensions between $`N`$ and $`2N`$. At that width the fiber bound again applies with $`k_t<N`$. If the projections of the padded words are distinct, this already gives (3) since $`2^N\ge b_N`$. Otherwise the signed collision produces a marked irreducible unit factor of degree below $`N`$, which the totient hypothesis makes noncyclotomic. Its counts in (1) give (3).

Consequently for **every** choice of integers $`N=N(p)\to\infty`$ with $`N=o(\log p)`$, the limit inferior over primes of the minimum rate over eligible multipliers equals $`h_*`$. Indeed $`E((\log p)/(2N+1))\to0`$ and $`(\log b_N)/N\to h_*`$. Fixed units at eligible root primes give the reverse inequality as above. This comparison does not assume the gap. [The characteristic-zero limit](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy)

## Counting the exceptional multipliers at each prime

Let $`B_p(C,\delta)`$ denote the eligible multipliers with $`|S_N(x)|\le p^\delta`$. The leading small-exponent estimate for the count now holds over **all** primes. With $`C`$ fixed,

```math
 \limsup_{\delta\downarrow0}\ \frac{8C\log(C/\delta)}{\delta^2}
 \limsup_{p\to\infty}\frac{\log\max(1,|B_p(C,\delta)|)}{\log p}\le 1.   \tag{4}
```

To see this put $`u=\delta/C+E(w)`$. By (1) every multiplier counted is a root of a native irreducible unit polynomial with $`\log |S_N(\alpha)|\le Nu`$. For such polynomials the native independent-sublists and translate-packing estimates give

```math
 \frac{(\deg Q)\log M(Q)}{N}
       \le (1+o_{u\downarrow0}(1))\frac{u^2}{4\log(1/u)}.
```

This is the degree-times-measure bound used for the native polynomial count. The Dubickas–Konyagin bound, sliced into fixed measure intervals and then letting the mesh tend to zero, supplies the factor $`1/2`$ in the polynomial-count exponent. There are at most $`N`$ degrees and at most $`N`$ roots per polynomial. Taking the prime limit first and using $`E(w)=o_C(\delta^j)`$ for every fixed $`j`$ gives (4). In the previous count the density restriction entered in finding the native polynomials. [Native tradeoff and count, equation (6)](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#packing-disjoint-translates-of-an-entire-shorter-support) · [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)
