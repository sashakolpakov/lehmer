# How short random-walk returns detect products with vanishing eigenvalues

Let $A$ be a nonempty subset of a finite abelian group, and let $P(A)$ be the largest number of ordered pairs of elements of $A$ with a given product. Let $\mu$ be a symmetric step distribution on the group and $\rho$ the largest eigenvalue of its convolution operator restricted to $A$, with zero exterior values. At every integer $s\ge1$,
```math
                  P(A)\ge \frac{\rho^{2s}}{\mu^{*2s}(1)} .
```
The denominator is the probability that the unrestricted walk returns to the identity after $2s$ steps. The estimate permits relations of arbitrary length among the directions. For a nonnegative normalized top vector $f$, the density $F=|\widehat f|^2$ integrates to one on the dual group with normalized Haar measure. Its expectation of $\widehat\mu$ is $\rho$. Jensen and Cauchy–Schwarz give
```math
    \rho^{2s}\le\left(\int F|\widehat\mu|^s\right)^2
            \le\left(\int F^2\right)\mu^{*2s}(1).
```
Parseval gives $`\int F^2=\sum_t |(f*f)(t)|^2\le P(A)`$ by Cauchy–Schwarz on each product fiber. In fact, writing $r_{(j)}$ for the $j$-th largest fiber size, and padding with zeros, one gets $`r_{(j)}\ge\rho^{2s}/\mu^{*2s}(1)-(j-1)`$. Each of the first $j-1$ terms of the convolution energy is at most one. The remaining terms contribute at most $`r_{(j)}\sum_t(f^2*f^2)(t)=r_{(j)}`$. The proof also works for a finite set in a finitely generated discrete abelian group by integration on its compact dual. [One-vector Fourier entropy bound](product-multiplicities-from-the-fourier-entropy-of-one-graph-vector.md)

## Many directions at a fixed Salem radical

Fix a Salem number $1<\lambda<\sqrt2$, a positive integer $q$, and a root $\alpha^q=\lambda$. Put $K=\mathbb Q(\alpha)$ and $H=\log M(\alpha)>0$. Let $A$ be the nonzero binary subset sums of the first $n$ powers of $\alpha$. At a degree-one reduction to $\mathbb F_p$ use the image of this set at $n=\lfloor\log_2p\rfloor$. For every fixed real $D\ge1$ there are $k=\lfloor n^D\rfloor$ directions such that the symmetric uniform walk on them and their inverses satisfies
```math
       \rho=(1+o(1))\sqrt{\frac{nH}{Dk\log n}},\qquad
       \log\frac{\rho^{2s}}{\mu^{*2s}(1)}
          =(1+o(1))\frac{nH}{D\log n}
```
for an explicit $s\sim nH/(D\log n)$. These estimates hold natively and at every sufficiently large degree-one reduction of the fixed source. In particular for $D>1$ the direction count exceeds $\log_2(p-1)$ at the reducing primes. Long relations there are inevitable. The construction uses the short returns and an eigenvalue tending to zero. All constants and the onset of the asymptotics may depend on the fixed source and $D$.

Take $X=C_K k\log(2k)$, with $C_K$ sufficiently large, and choose $k$ distinct narrow-principal prime ideals of norms in $[X,2X]$. The prime ideal theorem for the narrow identity class supplies them. Choose totally positive generators $a_i$ with every archimedean log modulus equal to $d^{-1}\log X+O_K(1)$, where $d=[K:\mathbb Q]$. This uses the unit lattice, with the complex logs counted twice in the norm. Use the directions $a_i$ and set
```math
     L=\frac{nH}{\log X},\qquad
     s=\lfloor(1-(\log n)^{-1/3})L\rfloor,\qquad
     v=\lfloor\sqrt{s}\rfloor .
```
There is one nonzero $g$ such that every $g\prod_{i\in I} a_i$ with $s-v\le |I|\le s$ lies in $A$. To apply the common scalar construction for a single layer to this collection, use the same center $B=(s/d)\log X$ for all archimedean logs. Their errors are bounded by $E=O_K(s+v\log X+1)$ throughout. The argument with a variable starting site and word length requires only these coordinate bounds, positivity at the real places, and sufficient margin in $nH-dB$. Concretely, in the positive-lift case use its end allowance $J=\lceil E/(\log\lambda)\rceil+3$ and shrink the nondistinguished lifts by $4E+O_K(1)$ in logarithmic coordinates. In the zero-centered case shrink all radii by $E+O_K(1)$. The scalar target then has log norm at least $nH-dB-O_K(E+1)\to+\infty$ since $E=o(n/(\log n)^{1/3})$. In the first case the separate shift and width for each vertex absorb both distinguished log errors. The proof for the fixed layer now applies verbatim to these vertices. [Construction and the two width adjustments](which-entire-layers-of-a-multiplicative-cube-fit-inside-the-ordinary-salem-sums.md#normalizing-all-products-in-one-layer)

The normalized indicators of successive layers have matrix entries at least $\sqrt{(j+1)(k-j)}/(2k)$ between levels $j$ and $j+1$. Indeed each lower vertex has $k-j$ upper neighbors and each upper vertex has $j+1$ lower neighbors. Uniformly in this range the entries are $(1+o(1))\sqrt{s/k}/2$. The positive sine vector on the path of $v+1$ levels gives $\rho\ge(1-o(1))\sqrt{s/k}$. All these vertices are distinct by their prime ideal factorizations.

For the reverse inequality, stratify *every* endpoint $u$ by $j=\sum_i v_{(a_i)}(u)$. Integrality gives nonnegative valuations, and the word norm bound gives $j\le L+O_K(\log n/\log X)$ because each selected prime ideal has norm at least $X$. Multiplication by $a_i$ raises this sum by one. The map between consecutive levels has at most $k$ upward neighbors per lower vertex and $j+1$ downward neighbors per upper vertex. Cauchy–Schwarz bounds the norm of its unnormalized incidence matrix by $\sqrt{k(j+1)}$. Writing the quadratic form as the sum between consecutive levels and applying $2ab\le a^2+b^2$ gives $\rho\le(1+o(1))\sqrt{L/k}$. At the prime, all the edges lift. If $u,w$ are ordinary native lifts and $w=a_i u$ after reduction, a nonzero difference has norm at most $\exp(nH+\log X+O_K(\log n))<p$, which excludes an accidental edge. The same bound without the generator preserves distinct nonzero vertices. Here $H\le\log\lambda<(\log2)/2$. This proves the eigenvalue asymptotic.

Finally a modular return in $2s$ steps compares two products of at most $2s$ generators each, with the total number of factors at most $2s$. If their difference is nonzero its norm is at most $2^d\exp(2s\log X+O_K(s))<p$. Thus all such returns pair the increments into opposite steps along the same generators, as in the free abelian group on $k$ directions. Taking all pair partitions gives an upper bound; restricting to returns using $s$ distinct directions gives the lower bound
```math
   \frac{(2s-1)!!}{(2k)^s}\frac{k(k-1)\cdots(k-s+1)}{k^s}
         \le\mu^{*2s}(1)\le\frac{(2s-1)!!}{(2k)^s}.
```
Since $s=o(k)$, the extra factor is $\exp(-o(s))$. Stirling's formula gives $`\log\mu^{*2s}(1)=s\log(s/(e k))+o(s)`$. Combining this with $\rho^2=(1+o(1))s/k$ proves the assertion.

At high-order prime marks, a walk and time with $`\rho^{2s}/\mu^{*2s}(1)\ge\exp(bn/\log n)`$ for an absolute $b>0$ would suffice at marks having fewer than $\exp(an)$ ordinary subset sums, for an absolute $a>0$. This follows from the two-factor criterion. The construction above supplies $H/D$ in the logarithmic coefficient at a fixed source. Obtaining a positive coefficient uniformly at the remaining marks is open. [Finite two-factor criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)
