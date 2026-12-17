# First representation of a power as a ratio of two ordinary palindromes

For a prime $`p`$ and $`x\in\mathbb F_p^\times`$, put $`Q=\ln p`$, $`n=\lceil\log_2 p\rceil`$ and $`g=n^{-1}\ln|S_n(x)|`$, where $`S_n`$ is the set of binary subset sums on $`1,x,\ldots,x^{n-1}`$. For $`1\le j\le n`$, let $`L_j`$ be the least $`W`$ for which $`x^j=U(x)/V(x)`$ with $`V(x)\ne0`$ and $`U,V`$ ordinary binary polynomials supported on $`[0,W-1]`$, both symmetric about $`(W-1)/2`$. Set $`L_j=\infty`$ if there is no representation. These ratios use two actual binary words. The earlier first-width result uses ratios of two differences, which can involve four words. [Difference-ratio theorem](../2026-12-16/when-differences-of-palindromic-binary-sums-realize-every-slope.md)

**Theorem.** Fix $`0<\eta<1/4`$. Let $`\alpha`$ be a fixed reciprocal nontorsion algebraic unit with $`0<H=\ln M(\alpha)`$ sufficiently small in terms of $`\eta`$, and let $`x`$ run through the degree-one reductions of $`\alpha`$. For every sufficiently large dyad $`X=2^k<p\le2X`$, outside $`O_{\alpha,\eta}(X^{1-c})`$ rational primes for some $`c>0`$, simultaneously for all these reductions and all $`1\le j\le n`$,

~~~math
                  (1-\eta)\frac{Q}{g}\lt L_j\le(1+\eta)\frac{Q}{g}.
~~~

The lower bound holds at every sufficiently large degree-one reduction. On the upper side, fair independent palindromes with their middle bits set to zero provide the ratios. Moreover every representing pair of width at most $`(1+\eta)Q/g`$ at the nonexceptional primes has more than $`(1-\eta)Q/\ln(1/H)`$ runs of ones in the two words combined.

In particular if the Mahler gap fails, this conclusion holds at original rates $`g`$ arbitrarily close to zero. It also holds on the positive proportion of high-order square marks with the simultaneous ordinary-growth and disjoint-block properties, by removing these same exceptional rational primes. On these reductions the lower bound on the number of runs diverges with the prime. For the fixed source the earlier sufficient run budget stays bounded because the original rate tends to a positive constant. [Disjoint ordinary sets and the growth certificate for a cheaper ratio](small-and-large-dilates-of-the-same-set-of-disjoint-ordinary-word-endpoints.md#a-single-power-among-palindromic-ratios-forces-original-growth)

## The obstruction at small widths

Let $`E=\mathbb Q(\alpha)`$, $`d=[E:\mathbb Q]`$, $`\iota(\alpha)=\alpha^{-1}`$, and $`F=E^\iota`$. The support growth exponent $`h=\lim_l l^{-1}\ln |S_l(\alpha)|`$ exists by subadditivity and satisfies $`I(H)\le h\le H`$, where $`I(z)=z+O(z^2)`$ as $`z\to0`$. Here $`I(z)`$ bounds the negative log of the largest native fair-word atom per digit from below. At natural width $`n`$, every nonzero difference of native endpoints has log absolute norm at most $`nH+d\ln(2n)<Q`$ for sufficiently small $`H`$ and large $`p`$. Thus $`g\to h`$ uniformly over all degree-one reductions. [Native atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Native box bound and reduction at the original width](ordinary-and-reflected-subset-sums-at-the-width-determined-by-the-original-rate.md)

In a representing pair, $`V(\alpha)\ne0`$ because $`V(x)\ne0`$. Symmetry about the common center makes $`U(\alpha)/V(\alpha)`$ fixed by $`\iota`$, whereas $`\alpha^j`$ is not fixed. Reduction therefore makes a nonzero algebraic integer $`U(\alpha)-\alpha^j V(\alpha)`$ vanish. Its log absolute norm is at most $`(W+j)H+d\ln(2W)`$. For $`W\le(1-\eta)Q/g`$ and $`j\le n`$, this bound divided by $`Q`$ is at most $`(1-\eta)H/h+H/\ln2+o_\alpha(1)<1`$, choosing $`H`$ sufficiently small. This proves the lower bound for both parities of $`W`$.

A sharper lower bound applies to the combined cost $`W+j`$. The native high-moment atom bound gives $`h/H\ge 1-Ce^{-c/H}`$ for absolute $`c,C>0`$. The same norm inequality gives, at every sufficiently small fixed $`H`$, uniformly in $`j\le n`$ and all representations of width $`W=O_\alpha(Q)`$,

~~~math
       \frac{(W+j)g}{Q}\ \ge\ \frac{h}{H}-o_\alpha(1)
                         \ \ge\ 1-Ce^{-c/H}-o_\alpha(1).
~~~

Larger widths, for instance $`W>2Q/h`$, already exceed this lower bound. Fix $`0<\kappa<1`$ and set $`\mu(u)=\exp(-u^{-\kappa/4})`$. First choose $`H`$ sufficiently small that $`Ce^{-c/H}<\mu(h)/2`$, which is possible since $`h/H\to1`$. Then take the primes sufficiently large for that fixed source. Every representation satisfies $`W+j>(1-\mu(g))Q/g`$, even with arbitrary numbers of runs. This locates the obstruction on the lower side of the measured time with the same margin as the earlier all-prime growth certificate. It does not distinguish $`W+j=Q/g`$ from arbitrarily small departures on either side. [Native high-moment atom estimate (5)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

## Two independent masks in the trace coordinates

For an even multiple $`m`$ of the power-basis length specified below, take independent fair bits and set

~~~math
        T_m=\sum_{i=1}^m\epsilon_i(\alpha^i+\alpha^{-i}),\qquad
        Z_j=T_m-\alpha^j T_m',
~~~

where $`T_m'`$ uses fresh bits. Multiplication of each trace word by $`\alpha^m`$ gives an ordinary palindrome of width $`2m+1`$, with middle bit zero. Both traces belong to $`F`$. For every $`j\ge1`$ the map $`(u,v)\mapsto u-\alpha^jv`$ on $`F^2`$ is injective because $`\alpha^j\notin F`$.

Starting at $`\alpha`$, square as long as the degree halves. This gives a power of two $`e`$ with $`\lambda=\alpha^e`$, $`[E:\mathbb Q(\lambda)]=e`$ and $`\mathbb Q(\lambda^2)=\mathbb Q(\lambda)`$. Thus $`\ln M(\lambda^2)=2H`$, and $`1,\alpha,\ldots,\alpha^{e-1}`$ are linearly independent over $`\mathbb Q(\lambda^2)`$. Write $`m=2eL`$. Split each period of $`2e`$ positive radii into two masks of $`e`$ consecutive radii. In the first mask the corresponding ordinary sum of positive powers has the representation

~~~math
              \alpha\sum_{r=0}^{e-1}\alpha^r
                       \sum_{s=0}^{L-1}\epsilon_{1+r+2es}(\lambda^2)^s .
~~~

The second mask has the same law up to a factor $`\alpha^e`$. Each of the $`e`$ independent coordinates has maximum atom at most $`\exp(-L I(2H))`$. Their vector is determined by the sum, by linear independence. Thus the ordinary sum in either mask has maximum atom at most $`\exp(-mI(2H)/2)`$.

The trace projection $`u\mapsto u+\iota u`$ puts at most $`O_\alpha((1+m)^d)`$ ordinary endpoints in any fiber. Indeed each difference in a fiber has a signed expression in positive powers and one in negative powers with the opposite coefficients. At every archimedean embedding one expression has absolute value at most $`m`$, so the fiber bound follows by lattice counting. Therefore the trace on either mask has maximum atom at most $`O_\alpha((1+m)^d)\exp(-mI(2H)/2)`$. Use independent bits on the same mask in the two trace words defining $`Z_j`$. Injectivity on $`F^2`$ makes the maximum atom of their combined law the product of the two individual maxima. In particular the squared $`\ell^2`$ norm of either combined mask law $`a`$ satisfies

~~~math
                    \sum_{z\in\mathcal O_E} a(z)^2
                     \ll_\alpha(1+m)^{2d} e^{-mI(2H)} .
~~~

The two combined masks are independent. [Stride split and trace projection for a single word](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md)

## Finding two nonzero palindromes at the same target

Take $`\delta=\eta/8`$ and let $`m`$ be the largest multiple of $`2e`$ at most $`(1+\delta)\ln X/I(2H)`$. For sufficiently small fixed $`H`$, $`2m+1\le(1+\eta)Q/g`$ at every sufficiently large mark. This follows from $`2H/I(2H)\to1`$ and $`g\to h\le H`$.

Apply the rectangular additive large sieve in $`E`$ to either combined mask. At each embedding $`\sigma`$ put $`R_\sigma=\max(|\sigma\alpha|,|\sigma\alpha|^{-1})`$. An element of a combined mask is bounded there by $`4m R_\sigma^m\max(1,|\sigma\alpha|)^j`$. The real rectangle with these half-widths, using two real coordinates per complex place, has volume up to a fixed factor at most

~~~math
                 (4m)^d e^{2mH+jH}.
~~~

Indeed the product of all $`R_\sigma`$ over complex embeddings counted with multiplicity is $`e^{2H}`$ as $`\alpha`$ is a unit. For $`j\le n`$ the exponential term divided logarithmically by $`\ln X`$ is at most $`2(1+\delta)H/I(2H)+H/\ln2+o_\alpha(1)<2`$ for sufficiently small $`H`$. Thus the large-sieve volume term is $`O_\alpha(X^2)`$ simultaneously for every tested $`j`$.

For a degree-one prime ideal $`\mathfrak p`$ over $`p`$, write $`\widehat a_{\mathfrak p}(\chi)`$ for the expectation of the additive character $`\chi`$ under reduction of a combined mask law $`a`$. The rectangular sieve and the preceding atom estimate give

~~~math
       \sum_{\mathfrak p,\ X\lt p\le2X}\ \sum_{\chi\ne1}
            |\widehat a_{\mathfrak p}(\chi)|^2
             \ll_{\alpha,\eta} X^{1-\delta+o(1)}
~~~

for each $`j`$ and either mask, uniformly in $`j`$. Removing rational primes where either mask has nontrivial squared Fourier energy at any ideal, for any of the $`n=O(\ln X)`$ slopes, exceeding $`X^{-\delta/4}`$ costs $`O_{\alpha,\eta}(X^{1-c})`$ primes for some positive $`c`$. At each other mark the two masked laws convolve to the full law of $`Z_j`$. Fourier inversion and Cauchy–Schwarz bound the relative pointwise error by the geometric mean of their nontrivial squared Fourier energies. Consequently $`p\Pr(Z_j=0\bmod\mathfrak p)=1+o(1)`$, uniformly in the ideal and $`j`$. [Rectangular large sieve, inequality (2)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#a-rectangular-additive-large-sieve)

The all-zero pair of endpoints must be excluded. Differences between distinct native traces in $`F`$ have log absolute norm at most $`mH+O_\alpha(\ln(2m))`$. Here the product of the $`R_\sigma`$ over the embeddings of $`F`$, choosing either lift of each, is $`e^H`$, since each $`F`$ embedding has two reciprocal extensions. This norm bound is less than $`\ln X`$ for small $`H`$ and large $`X`$, so reduction on trace endpoints is injective. Before reduction the full trace-word maximum atom is at most $`O_\alpha((1+m)^d)e^{-mI(H)}`$ by the same fiber bound applied to the entire ordinary word on positive powers. Therefore

~~~math
       \Pr(T_m=T'_m=0\bmod\mathfrak p)
          \ll_\alpha (1+m)^{2d} e^{-2m I(H)}=o(1/p).
~~~

The strict inequality $`2(1+\delta)I(H)/I(2H)>1`$ holds for all sufficiently small $`H`$ at the fixed $`\delta`$. Thus some pair counted at $`Z_j=0`$ has nonzero endpoints. After the common multiplication by $`x^m`$, it is a representing pair of binary palindromes. The same width works for all $`j`$, establishing the upper bound.

## How many runs a representation can require

Put $`R_1=(1-\eta)\ln(2X)/\ln(1/H)`$ to cover the claimed threshold for every prime in the dyad. Since $`g\to h`$ and $`h/H\to1`$ at small $`H`$, all widths up to $`(1+\eta)Q/g`$ are eventually at most $`2\ln X/H`$. A palindrome of width $`W`$ is specified by the initial bit and the changes of bit in its first $`\lceil W/2\rceil`$ positions. The number of changes in that half is at most the total number of runs of ones in the whole palindrome, because every change in the half is paired with a reflected change. Thus for each $`W`$ the number of word pairs with total run count at most $`R_1`$ is bounded by $`4\sum_{r\le R_1}\binom Wr`$. Uniformly through the width cap its logarithm is at most

~~~math
           R_1\ln\!\left(\frac{2e\ln X}{H R_1}\right)+O(\ln\ln X)
                        \le (1-\eta/2)\ln X
~~~

when $`H`$ is sufficiently small in terms of $`\eta`$ and $`X`$ is sufficiently large. One can use the binomial bound at the largest integer width, where $`R_1`$ is smaller than half the width.

For each pair and $`j`$ contributing a representation, $`U(\alpha)-\alpha^jV(\alpha)`$ is nonzero as before and has log norm $`O_{\alpha,\eta}(\ln X)`$ on this full range of widths. Each candidate can therefore account for only $`O_{\alpha,\eta}(1)`$ rational primes in the dyad. Pairs with $`V(\alpha)=0`$ never represent a ratio and may be discarded. Summing over the $`O_{\alpha,\eta}((\ln X)^2)`$ choices of width and $`j`$ leaves only $`O_{\alpha,\eta}(X^{1-c'})`$ more exceptional primes. This proves the run lower bound on all remaining marks.

The estimates allow any fixed relative window $`\eta`$ after choosing a sufficiently small source. The position of the first ratio within this window, in particular its side of the measured time $`Q/g`$, remains undetermined. At the constructed marks, the run bound excludes every fixed run budget throughout the window.
