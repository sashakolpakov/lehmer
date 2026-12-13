# How a compressed prefix controls two simultaneous Fourier windows

Let $`v_i`$ be a finite list in an abelian group, indexed by $`I`$. For a mask $`U\subset I`$, let $`K(U)`$ count its binary subset sums. Give each site an integer cap $`c_i\ge1`$ and let $`W`$ count the endpoints with independent digit ranges $`0,\ldots,c_i`$. For $`s\ge1`$ write $`U_s=\{i:c_i\ge s\}`$. Then

```math
 \ln W\ \le\ \ln K(I)+\int_1^{\max c_i}\log_2 K(U_s)\,\frac{ds}{s+1}. \tag{1}
```

With cap $`k`$ on a sparse mask $`U`$ and cap $`l\le k`$ elsewhere, this becomes

```math
 W\le K(I)^{\log_2(l+1)} K(U)^{\log_2((k+1)/(l+1))}.                 \tag{2}
```

The right side depends on the observed binary support of $`U`$. The estimate is exact for a coordinate basis. A high-order prime-field example below shows that replacing this mask-specific cost by its fraction of the full-width log support can fail by an unbounded factor.

## Increase the caps on the observed masks

Choose the lexicographically first binary representative of each endpoint, forming a family $`\mathcal B`$ of $`K(I)`$ vertices of the binary cube. For each lexicographically first wide-digit representative $`v`$ take the binary face of words $`b`$ such that $`0\le v_i-b_i\le c_i-1`$. The face lies in $`\mathcal B`$. Replacing any $`b`$ by an earlier binary representative of its own value would improve $`v`$ within the wide box. For a face with free-coordinate set $`J`$, at most $`\prod_{i\in J}(c_i-1)`$ such vectors give that face. Thus $`W`$ is bounded by the sum $`\Psi`$ of these weights over all faces contained in $`\mathcal B`$, with point faces weighted one. [The uniform-cap face argument](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

Give the free coordinates in $`U`$ a common weight $`w\ge0`$ and fix arbitrary nonnegative weights on the rest. Then

```math
                (w+2)\frac{\partial \Psi}{\partial w}
                                      \le \log_2 K(U)\,\Psi.             \tag{3}
```

To prove this, fix an outside face. Its compatible inside vertices form the family $`\mathcal C`$ of words that belong to $`\mathcal B`$ at every outside vertex of the face. Fixing just one such outside vertex shows $`|\mathcal C|\le K(U)`$, by the uniqueness of each binary representative. Let $`f_j`$ count its $`j`$-faces. For each $`j`$-element direction set $`J\subset U`$, the positions of faces with that direction set form a family in the complementary cube of size at most $`K(U)/2^j`$, since the faces are disjoint. Every edge in this family gives a $`(j+1)`$-face in $`\mathcal C`$. Each such face is counted for its $`j+1`$ possible direction deletions.

A family of $`a`$ vertices in a binary cube induces at most $`(a/2)\log_2 a`$ edges. Induct on the number of coordinates by splitting the family into slices, with at most the smaller slice size in crossing edges. The induction inequality follows from binary entropy being at least $`2x`$ for $`0\le x\le1/2`$, by concavity. Applying the edge bound to the direction families gives

```math
         2(j+1)f_{j+1}\le (\log_2 K(U)-j)f_j .
```

Multiply by $`w^j`$ and sum. The result is (3) on the fixed outside face. Summing with its weights gives (3) for $`\Psi`$. Start with all weights zero, when $`\Psi=K(I)`$. At time $`s\ge1`$ assign each site weight $`\min(c_i,s)-1`$. Between successive cap levels precisely $`U_s`$ varies, with $`w=s-1`$. Integrating (3) proves (1), including the fractional exponents in (2).

## Retaining the dissociated rank of a compressed mask

Set $`q=\log_2 K(U)`$ and let $`r`$ be the largest number of positions in $`U`$ having distinct binary subset sums. Then $`r\le q`$. On any interval where only the common cap on $`U`$ increases from $`c`$ to $`c'`$, the factor $`((c'+1)/(c+1))^q`$ in (1) can be replaced by

```math
 \frac{T_{q,r}(c'-1)}{T_{q,r}(c-1)},\qquad
     T_{q,r}(w)=\sum_{j=0}^r\binom qj(w/2)^j.                            \tag{7}
```

Indeed the free coordinates of every face in $`\mathcal B`$ are dissociated. Otherwise two of its binary representatives give the same endpoint. On each compatible inside family the numbers $`f_j`$ vanish above $`r`$. The preceding edge inequality also shows $`f_j/(2^{-j}\binom qj)`$ is nonincreasing through $`r`$. For $`w>0`$ tilt both coefficient sequences by $`w^j`$ and normalize to probability distributions on $`0,\ldots,r`$. The mean of $`j`$ for the first distribution is at most the mean for the second, since weighting by a nonincreasing function cannot increase a mean. Dividing this inequality by $`w`$ compares the logarithmic derivatives of the two polynomials. Integrate between the two weights, taking continuity at zero, then sum over outside faces. The same comparison with the untruncated bound follows from $`(w+2)T'_{q,r}(w)\le qT_{q,r}(w)`$, by the coefficient recurrence. Thus (7) has the smaller of the two bounds whenever the truncation contributes a strict gain. For fixed $`q>r`$ its growth in the final cap has power $`r`$.

## Two simultaneous cutoff conditions in one prime cycle

Set $`I=\{0,\ldots,n-1\}`$ and $`v_i=x^i`$ in $`\mathbb F_p`$, with any prime $`p`$, any nonzero $`x`$ and any nonempty mask $`U\subset I`$. Define

```math
 E_V(a)=|V|^{-1}\sum_{i\in V}\sin^2(\pi a v_i/p),\qquad
 N=\#\{a:E_I(a)\le \pi^2/(l+2)^2,\ E_U(a)\le \pi^2/(k+2)^2\}.
```

Both conditions refer to the same character. At every such prime and multiplier,

```math
 \frac{p}{2N}\le K(I)^{\log_2(l+1)} K(U)^{\log_2((k+1)/(l+1))}.       \tag{4}
```

To see it, at each site with cap $`c`$ take the digit law proportional to $`\sin^2(\pi(j+1)/(c+2))`$ on $`0\le j\le c`$. Its affinity with its translate by one equals $`\cos(\pi/(c+2))`$ by the first Dirichlet sine eigenvector. Let $`\nu`$ be the endpoint law and $`g=\sqrt\nu`$. Pushing forward the laws increases affinity by Cauchy–Schwarz. In the unitary Fourier transform this yields

```math
 \sum_a |\widehat g(a)|^2\sin^2(\pi a v_i/p)
   =\tfrac12(1-\langle g,g(\,\cdot-v_i)\rangle)
                     \le\frac{\pi^2}{4(c_i+2)^2}.
```

Average first over $`I`$, then over $`U`$. Markov's inequality and a union bound put at least half of the Fourier mass $`\sum_a|\widehat g(a)|^2=1`$ in the joint window. Each squared coefficient is at most $`W/p`$ by Cauchy–Schwarz on the support. Thus $`p/(2N)\le W`$, proving (4). For example if only the zero frequency qualifies and $`U`$ is a prefix, (4) gives a lower bound on the full binary support in terms of the measured cost of widening precisely that prefix. The bound also applies when each cutoff individually contains nonzero frequencies. It requires an upper estimate on the number in their intersection to give an exponential lower bound at every high-order multiplier. [Single-window sine-digit argument](the-sharp-peak-probability-bound-from-the-first-eigenvalue.md#an-almost-uniform-wide-digit-endpoint)

## A sparse mask can cost more than its fraction of the full entropy

Let $`\phi=(1+\sqrt5)/2`$ and take primes $`p`$ with a root $`x`$ of $`X^2-X-1`$, putting $`n=\lfloor\log_2p\rfloor`$. Give site zero cap $`k=n`$ and every other site cap one. Then

```math
       W\ge \lfloor (k+2)/3\rfloor K(I),\qquad
       \lim_{p\to\infty}\frac{\log_2 K(I)}n=\log_2\phi<1.               \tag{5}
```

Work first over $`\mathbb Z[\phi]`$. In the other real embedding, with $`\phi'=-1/\phi`$, the diameter of the ordinary binary endpoints is at most $`\sum_{j\ge0}|\phi'|^j=\phi^2<3`$. The translates $`3h+S_n(\phi)`$ for $`0\le 3h\le k-1`$ are disjoint and belong to the wide-digit set. In the original real embedding the binary attractor using digits on $`1,\phi^{-1},\ldots`$ is an interval, since the two images of its convex hull cover that hull. Its cover by $`n`$-digit prefixes gives $`K_n(\phi)\ge\phi^n`$. For the matching upper bound, distinct sums differ in that real coordinate by at least $`1/3`$, since the absolute norm of a nonzero difference is at least one and its other conjugate has modulus below three. The binary sums lie in an interval of length $`O(\phi^n)`$, hence $`K_n(\phi)\ll\phi^n`$.

For any two wide endpoints their nonzero difference has absolute norm at most $`C(k+1)(\phi^n+k)`$, which is below $`p`$ for large $`p`$ because $`\log_2\phi<1`$ and $`k=n`$. The prime-field reduction therefore preserves every distinct wide endpoint and proves (5). The splitting primes have positive density (they are the primes $`p\equiv\pm1\pmod5`$, apart from five). For every fixed $`B>0`$, outside a density-zero set of these primes each root has $`\mathrm{ord}_p(x)>(\ln p)^B`$. Indeed any excluded dyadic prime divides a nonzero norm $`N(\phi^j-1)`$ at $`j\le(\ln(2p))^B`$, and the sum of log norms up to $`j\le L`$ is $`O(L^2)`$.

In particular the power $`\log_2 K(U)`$ governing growth with $`k`$ in (2) is one for this one-site mask, and (5) attains that power. Replacing it by the mask's fraction of the full log support would give $`(\log_2 K(I))/n\to\log_2\phi`$ and fails even with a fixed multiplicative constant. The example concerns the two-scale comparison at the natural prime width; its full binary support already grows exponentially.

The same obstruction occurs below the full-support cutoff $`p^{1/4}`$. Let $`\tau=1.176280818\ldots`$ be Lehmer's degree-ten Salem unit. Its conjugates have one expanding coordinate, one contracting coordinate $`\tau^{-1}`$ and eight neutral coordinates. Along primes with a scalar root $`x`$, at $`k=n=\lfloor\log_2 p\rfloor`$ one has

```math
 K(I)=p^{\log_2\tau+o(1)}\lt p^{1/4},\qquad
 W\ge \lfloor(k+6)/7\rfloor K(I).                                   \tag{6}
```

Indeed the contracting-coordinate diameter is at most $`\tau/(\tau-1)\lt7`$. The translates of the original binary endpoints by $`7h`$, $`0\le 7h\le k-1`$, are therefore disjoint. The expanding-coordinate interval cover gives $`K_n(\tau)\ge\tau^n`$. Distinct binary points in this coordinate are separated by $`\gg n^{-8}`$ by their nonzero integral norm, since the contracting difference is bounded and the eight neutral differences are each at most $`n`$. This gives $`K_n(\tau)\ll\tau^n n^8`$. For wide differences the absolute norm is at most $`C(\tau^n+k)(1+k)(n+k)^8=o(p)`$, proving (6) after reduction. The same norm count on $`\tau^j-1`$ up to $`j\le(2X)^{1/3}`$ excludes at most $`O(X^{2/3}/\ln X)`$ primes in a dyad at which some scalar root has order at most $`p^{1/3}`$. One may even require that $`x`$ is a square by taking primes split completely in the fixed normal closure of $`\mathbb Q(\sqrt\tau)`$. Such primes have positive density by Chebotarev. This is an assertion about individual slow square residues; the signed mean on Lehmer's division lines at this rate is zero. [Lehmer's conjugates and the exact signed mean on its division lines](the-exact-quadratic-excess-on-lehmers-entire-division-line.md)
