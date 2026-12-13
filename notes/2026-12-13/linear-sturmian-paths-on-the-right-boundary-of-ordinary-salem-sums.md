# Linear Sturmian paths on the right boundary of ordinary Salem sums

Fix a Salem number $`1<\beta<\sqrt2`$, put $`\lambda=\beta^{-1}`$, $`T=(1-\lambda)^{-1}`$ and $`T_n=(1-\lambda^n)T`$. Let $`O=\mathbb Z[\beta]`$, let $`S_n`$ be the binary sums on exponents $`0,\ldots,n-1`$, and let $`Y_n`$ be the endpoint of $`n`$ independent fair bits. For $`y\in O`$, write $`y_+`$ for its usual real value, $`y_-`$ for its value at $`\lambda`$, and $`v(y)`$ for the vector of its nonreal embeddings, one per conjugate pair.

Put $`E_n=\{z\in S_n:z+1\notin S_n\}`$. Join $`z\in E_n`$ to each point of $`E_n`$ equal to $`z+\beta`$ or $`z+\beta-1`$. Every vertex has at most one successor and one predecessor because two consecutive points cannot both be in $`E_n`$. There are constants $`a,b>0`$ depending on the fixed $`\beta`$ such that, except on an event of probability $`O_\beta(e^{-bn})`$, the right endpoint of the unit run through $`Y_n`$ lies on a directed path with vertices

```math
B_t=Y_n+t\beta+\lfloor T_n-(Y_n)_--t\lambda\rfloor,\qquad
                  -\lfloor an\rfloor\le t\le\lfloor an\rfloor.       \tag{1}
```

The successive choices between $`\beta`$ and $`\beta-1`$ form a mechanical word of irrational slope $`\lambda`$. Every directed path has length at most $`n/\max_\zeta|\Im\zeta|`$, where $`\zeta`$ ranges over the neutral conjugates of $`\beta`$. Thus the linear scale in the binary width is sharp. These statements transfer to the genuine cyclic graph at every sufficiently large reducing prime of the fixed source, with $`n=\lceil\log_2 p\rceil`$.

## Filling exponentially close to the two real boundaries

For some constants $`c,\kappa>0`$, all sufficiently large $`n`$, and every $`y\in O`$, the following conditions imply $`y\in S_n`$:

```math
(y_-,\lambda^{n-1}y_+)\in[e^{-\kappa n},T-e^{-\kappa n}]^2,
   \qquad \|v(y)\|\le cn.                                            \tag{2}
```

Here each of the two normalized real coordinates belongs to the displayed interval. For odd $`N=2j+1`$, the existing native box theorem gives an interval $`J=[h-r,h+r]\subset(0,T)`$ and $`c_0>0`$ such that every order point with both normalized real coordinates in $`J`$ and neutral norm at most $`c_0 N`$ belongs to $`S_N`$, for all sufficiently large odd $`N`$. Indeed multiplying the centered box for exponents $`[-j,j]`$ by $`\beta^j`$ carries both real intervals to the same fixed interval after the stated normalization, and rotates the neutral coordinates. Shrinking the native box gives the asserted constants. [Native box theorem, equation (5) and its proof](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

Choose $`0<\delta<T/(2\beta+2)`$. For every sufficiently large $`m`$ and every $`x\in[\delta,T-\delta]`$ there is a binary word $`w`$ of length $`m`$ whose inward contraction sum $`s_w=\sum_{i<m}w_i\lambda^i`$ satisfies

```math
|(x-s_w)/\lambda^m-h|\le r/4.                              \tag{3}
```

In fact $`x-\lambda^m h`$ ranges over a fixed compact subinterval of $`(0,T)`$. Reversing the digits and multiplying by $`\beta^{m-1}`$ converts (3) to approximation of a target in the real interior of the length-$`m`$ expanding sum interval with fixed absolute error $`r/(4\beta)`$. This is the finite real mesh for ordinary binary digits. Fix one $`m`$ for which (3) holds at both lengths $`m,m+1`$. [Finite mesh proof](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#a-real-mesh-inside-the-native-covering) · [Feng, Theorem 1.4](https://arxiv.org/abs/1109.1407)

First bring each coordinate $`x`$ in (2) into $`[\delta,T-\delta]`$. If $`x<\delta`$, choose the least $`k`$ with $`\beta^k x\ge\delta`$ and prescribe $`k`$ leading zeroes in the inward reading direction. The residual belongs to $`[\delta,\beta\delta]`$. If $`x>T-\delta`$, apply the same choice to $`T-x`$ and prescribe $`k`$ ones. Their sum is $`T(1-\lambda^k)`$, so the new residual belongs to $`[T-\beta\delta,T-\delta]`$. Otherwise choose $`k=0`$. At either end $`k\le \kappa n/\ln\beta+O_\beta(1)`$.

Follow these clipped words at the two ends by the fixed steering words from (3), varying one of the lengths between $`m,m+1`$ to leave an odd core. Let the total lengths prescribed at the low and high ends be $`l,u`$ and put $`N=n-l-u`$. Upon removing both ends and dividing the remaining target by $`\beta^l`$, its low normalized coordinate is

```math
\lambda^{-l}(y_- -s_{\rm low})-\lambda^N s_{\rm high,rev},
```

where $`s_{\rm high,rev}`$ is the sum of the high bits read in increasing exponent after removing their common factor. The high normalized coordinate has the same formula with the ends exchanged and reversed appropriately. In each coordinate the last term is at most $`T\lambda^N`$. Consequently both core coordinates are in $`J`$ for large $`N`$. The core target belongs to $`O`$ because $`\beta`$ is a unit. The cost in neutral norm of both end words is at most $`(l+u)\sqrt{(\deg\beta-2)/2}`$. First choose $`\kappa>0`$ sufficiently small that $`N\ge n/2`$ and that this cost is at most $`c_0n/4`$ for large $`n`$. Then take $`c\le c_0/4`$. Division by $`\beta^l`$ rotates the neutral coordinates, so the core target obeys the native box theorem. This proves (2).

## Scalar anti-concentration and the directed path

There are constants $`C,b_0>0`$ such that every interval of length $`4e^{-\kappa n}`$ has probability at most $`Ce^{-b_0 n}`$ under $`(Y_n)_-`$. The normalized expanding value $`\lambda^{n-1}(Y_n)_+`$ has the same distribution by reversal. To prove the bound, take $`q`$ with $`\rho=\lambda^q<1/3`$ and expose all bits except those at $`0,q,\dots,(j-1)q`$, with $`j=\lfloor\epsilon n\rfloor`$. The possible values of the unexposed part have pairwise separation at least $`(1-2\rho)\rho^{j-1}/(1-\rho)`$ by the first differing digit. Choose $`\epsilon>0`$ so small that $`q\epsilon<1`$ and $`\epsilon q\ln\beta<\kappa`$. At most one unexposed string can then hit the given interval.

In particular both normalized real coordinates of $`Y_n`$ are farther than $`2e^{-\kappa n}`$ from $`0,T`$, with exponentially high probability. At each neutral conjugate the mean of the fair-bit sum is bounded by the geometric-series formula. Hoeffding's inequality on its real and imaginary parts then gives $`\|v(Y_n)\|\le cn/2`$ except on an event of probability $`O_\beta(e^{-b_1 n})`$.

For $`|t|\le an`$, the displacement in (1) has neutral norm at most $`C_\beta(1+|t|)`$, and expanding absolute value at most the same bound. Fix $`a>0`$ sufficiently small that the neutral cost fits within $`cn/2`$ for large $`n`$. The expanding cost after normalization is $`O_\beta(n\lambda^{n-1})<e^{-\kappa n}`$, taking $`\kappa<\ln\beta`$ as we may. The contracting coordinate of $`B_t`$ is $`T_n-\{T_n-(Y_n)_--t\lambda\}`$. It lies above $`T_n-1`$ and below $`T`$. It is at least $`e^{-\kappa n}`$ away from $`T`$ unless that fractional part is at most $`e^{-\kappa n}`$. For each $`t`$ this exceptional event is contained in $`O_\beta(1)`$ intervals of the anti-concentration scale for $`(Y_n)_-`$, since that variable lies in $`[0,T]`$. A union bound over $`O(n)`$ indices still costs only $`O_\beta(e^{-bn})`$. Equation (2) gives $`B_t\in S_n`$ simultaneously. The point $`B_t+1`$ violates the upper scalar bound $`T_n`$, so every $`B_t`$ belongs to $`E_n`$. The floor difference gives the two asserted steps.

On the same event all $`Y_n+j`$ with integer $`0\le j\le\lfloor T_n-(Y_n)_-\rfloor`$ satisfy (2), by the same expanding and neutral estimates and the contracting bounds at their endpoints. Thus $`B_0`$ is the right end of the run through $`Y_n`$. The corresponding assertion at the left end follows by complementing the bits, and the scalar bounds exclude further integer shifts. In particular the probability that *every* feasible integer shift is present is $`1-O_\beta(e^{-bn})`$.

For a directed path of length $`L`$, its endpoint displacement is $`L\beta-k`$ for an integer $`0\le k\le L`$. At each neutral conjugate $`\zeta`$, its imaginary part is $`L\Im\zeta`$. It is also the difference of two word values, of absolute value at most $`n`$. This proves the path upper bound and excludes cycles.

At a reducing root $`x\bmod p`$, equality of two word values, or of a word and a second word shifted by $`1,x,x-1`$, lifts to equality in $`O`$. A nonzero native difference of the indicated form has absolute norm $`O_\beta(\beta^n(n+2)^{\deg\beta-2})<p`$ for $`n=\lceil\log_2p\rceil`$ and $`p`$ sufficiently large, whereas reduction to zero forces divisibility by $`p`$. The map therefore gives an isomorphism of the two marked boundary graphs including the right endpoint and the word distribution.

## Counting boundary eigenvalues up to the path scale

Let $`d=\deg\beta`$, $`u=d-2`$, and let $`A_n`$ be the symmetric adjacency matrix of $`E_n`$ giving each edge weight $`1/2`$ and each diagonal entry zero. There is a constant $`C_\beta>0`$ such that for all large $`n`$ and $`C_\beta/n^2\le\epsilon\le1/2`$,

```math
\#\{\theta\in{\rm Spec}(A_n):1-\epsilon\le\theta\le1\}
                 \asymp_\beta\beta^n n^u\sqrt{\epsilon}.               \tag{4}
```

Eigenvalues are counted with multiplicity. Moreover $`1-\max {\rm Spec}(A_n)\asymp_\beta n^{-2}`$. Both assertions hold at the reducing primes above for the symmetrized boundary graph.

To count distinct vertices supporting long paths, choose all order points $`y`$ with $`y_-\in[T-3/4,T-1/2]`$, $`\lambda^{n-1}y_+\in[T/4,T/2]`$, and $`\|v(y)\|\le cn/4`$. Their number is $`\asymp_\beta\beta^n n^{d-2}`$. Indeed put $`l=\lfloor(n-1)/2\rfloor`$, $`r=n-1-l`$. Center the order lattice by multiplying by the unit $`\beta^{-l}`$. Applying the diagonal normalization $`(\beta^{-r},\beta^{-l},n^{-1})`$ to its real and neutral coordinates gives a lattice of covolume $`\Delta_\beta\beta^{1-n}n^{2-d}`$, where $`\Delta_\beta`$ is the unscaled covolume. The neutral coordinates have undergone a harmless rotation. A fixed bounded fundamental cell then has normalized widths $`O_\beta(\beta^{-r}),O_\beta(\beta^{-l}),O_\beta(n^{-1})`$. Covering the fixed box by these cells and comparing with boxes expanded and contracted by those widths proves the count.

For $`|t|\le an`$ discard $`y`$ with $`\{T_n-y_- -t\lambda\}\le e^{-\kappa n}`$. In the contracted coordinate this excludes a union of $`O_\beta(n)`$ intervals, each of length $`O_\beta(e^{-\kappa n})`$. The cells meeting them inside the fixed box occupy volume $`O_\beta(n(e^{-\kappa n}+\beta^{-l}))=o(1)`$. Thus $`\gg_\beta\beta^n n^{d-2}`$ points remain. Each is itself $`B_0`$ in (1), since $`0<T_n-y_-<1`$. The deterministic proof of (1) applies to it, so every such vertex lies on a path of length at least $`2\lfloor an\rfloor`$. The whole support has $`O_\beta(\beta^n n^{d-2})`$ points by the same lattice comparison applied to the full bounded normalized embedding box. Since no component has length exceeding $`O_\beta(n)`$, the number of components of length at least $`2\lfloor an\rfloor`$ is $`\asymp_\beta\beta^n n^{d-3}`$.

A component with $`m`$ vertices has eigenvalues $`\cos(j\pi/(m+1))`$, $`1\le j\le m`$, by diagonalizing on the discrete sines. Its contribution to (4) is $`\lfloor(m+1)\arccos(1-\epsilon)/\pi\rfloor`$ in the indicated range. Summing over the disjoint components gives the upper estimate because $`\arccos(1-\epsilon)\asymp\sqrt\epsilon`$. Every long component contributes $`\gg_\beta n\sqrt\epsilon`$ if the constant in the lower cutoff is sufficiently large. This proves (4), and applying the largest-eigenvalue formula to a longest path proves the edge location.

## All finite changes of one infinite fair word

Use the same infinite tape to define every $`Y_n`$ and put $`Z=\sum_{i\ge0} b_i\lambda^i`$. Then almost surely

```math
\bigcup_{n\ge1}(S_n-Y_n)
             =\{h\in O:0\lt Z+h_-\lt T\}.                                   \tag{5}
```

The sets on the left increase because the same next bit can be used on both words. Every finite change gives a valid infinite binary sum after appending the unchanged tail, so its contracting value belongs to $`[0,T]`$. The scalar limit $`Z`$ is nonatomic by the sparse-digit argument above, applied conditionally on its independent tail. Thus almost surely no $`h`$ in the countable order gives either endpoint. Conversely, fix $`h`$ and a tape with $`Z+h_-\in(0,T)`$. As $`n`$ grows, the contracting value $`(Y_n+h)_-`$ eventually stays a positive distance from both endpoints. The exponential estimates and the first Borel–Cantelli lemma show that almost surely the normalized expanding value of $`Y_n`$ eventually stays at distance $`2e^{-\kappa n}`$ from both endpoints and its neutral norm is at most $`cn/2`$. Adding fixed $`h`$ costs $`o(e^{-\kappa n})`$ in the normalized expanding coordinate and bounded neutral norm. Equation (2) then gives $`Y_n+h\in S_n`$ for all sufficiently large $`n`$. Intersecting the resulting full measure events proves (5).

A measure-theoretic consequence is local quasi-invariance of the Bernoulli convolution $`\mu=\mathrm{law}(Z)`$ under each translation $`h_-`$ with $`h\in O`$. More precisely, for any Borel $`A\subset(0,T)\cap(h_-+(0,T))`$, we have $`\mu(A)=0`$ if and only if $`\mu(A-h_-)=0`$. If $`\mu(A)=0`$, the set of tapes mapping to $`A`$ is null. Its preimages under the countably many fixed finite bit flips are still null, since each such flip preserves the fair product measure. By (5), almost every tape mapping to $`A-h_-`$ can be flipped into this null set. This proves one implication, and replacing $`h`$ by $`-h`$ gives the converse.

Thus the exact right boundary at a fixed small Salem source supports coherent steps in the power and integer directions out to the largest possible order of length in the width. The constants and the onset in (2) depend on the source. The proof supplies no positive uniform lower bound on $`\ln\beta`$.
