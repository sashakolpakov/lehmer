# A uniform count at all degrees for binary sums with neutral conjugates

## The number of distinct sums

Let $\alpha$ be a nontorsion algebraic unit with degree $d$ and $H=\ln M(\alpha)\le 1/100$. Write $\nu$ for its number of conjugates on the unit circle, counting both members of a pair. Let $`S_N`$ denote the log number of distinct binary sums on $1,\alpha,\ldots,\alpha^{N-1}$.

**Theorem.** With an absolute error constant, for all $N\ge1$,

~~~math
                  \boxed{\displaystyle
                  S_N=NH+\nu\ln N+O(d\ln(2d)).}                     \tag{1}
~~~

One may replace $\nu$ by the number $`\nu_N`$ in the closed annulus $`e^{-1/N}\le|z|\le e^{1/N}`$. In particular

~~~math
           2S_N-S_{2N}=\nu\ln N+O(d\ln(2d)).                         \tag{2}
~~~

The two ordinary counts in (2) cancel the unknown measure. Dividing by $d\ln N$ recovers the proportion $\nu/d$ up to $O(\ln(2d)/\ln N)$. The same conclusion holds in a prime cycle when the binary partitions transfer at these two lengths, for instance at a reduction with $\ln p>d\ln(2N)+2NH$ by the norm bound on differences.

The [earlier estimate (1)](the-neutral-contribution-to-the-scalar-length-series.md) has a positive degree term and is useful for a fixed number of marked conjugates. Here we seek the coefficient of $\ln N$ when the number marked can be the full neutral count. We first discard very close pairs with a charge to the discriminant. On the remaining list a geometric sum bound on each block replaces the loss exponential in the number of rows.

## The cost of close pairs

Let $P$ be the minimal polynomial of $\alpha$. Use the squarefree union of its roots and their inverses, the roots of the monic least common multiple of $P$ and its monic reciprocal. This polynomial has degree $D\le 2d$ and log measure at most $2H$. Let $`z_1,\ldots,z_D`$ be the roots. For **any disjoint pairs** $(i,k)$ with $`|z_i-z_k|\le 1`$ one has

~~~math
          \sum_{(i,k)}\ln\frac1{|z_i-z_k|}\ll d\ln(2d).              \tag{3}
~~~

Indeed the absolute Vandermonde determinant is at least one by integrality of the nonzero discriminant. For each pair subtract row $k$ from row $i$. With $`R_i=\max(1,|z_i|)`$ the new row has norm at most $`D^{3/2}|z_i-z_k|(R_i R_k)^{D-1}`$ by factoring the difference of each power. Other rows have norm at most $`\sqrt D\,R_i^{D-1}`$ with the appropriate index. Hadamard gives (3) since $`\sum\ln R_i\le2H`$ and every index is used in at most one pair.

Pairing each nonneutral $z$ with $1/\bar z$ makes disjoint pairs if duplicates are counted only once. For $`|\ln|z||`$ sufficiently small and nonzero the distance is comparable to $`|\ln|z||`$. Thus

~~~math
            \sum_{|\beta|\ne1}\ln^+\frac1{|\ln|\beta||}
                    \ll d\ln(2d),\qquad
            (\nu_N-\nu)\ln N\ll d\ln(2d),                             \tag{4}
~~~

where $\beta$ runs through the conjugates of $\alpha$. The second claim follows from the first by retaining just the nonneutral conjugates in the annulus.

At $\beta$ the binary sums have absolute values at most $`\max(1,|\beta|)^N`$ times $N$ if neutral, and times $`1/(1-e^{-|\ln|\beta||})`$ otherwise. Apply the [norm packing estimate (3)](the-joint-support-of-several-scalar-shifts.md#an-integer-matrix-on-the-coefficients) and (4) to prove the upper bound in (1).

If $N\le (100d)^{10}$ the lower bound follows from $`S_N\ge NH`$ by the [contracting volume estimate (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain). From now on take $N>(100d)^{10}$. Among the neutral points retain a conjugation-invariant list of $m$ points separated by $N^{-1/2}$, with

~~~math
                        (\nu-m)\ln N\ll d\ln(2d).                   \tag{5}
~~~

To do so, choose a maximal disjoint collection of pairs at distance less than $N^{-1/2}$. Delete their endpoints and the conjugates of their endpoints. Equation (3) bounds the cost, and maximality gives separation. The case $m=0$ now follows by volume alone.

## Separating every retained row from the contracting rows

On the retained nodes form $`u_i=\sum_{\mu}c_\mu\mu^i`$ with conjugate-symmetric coefficients, normalized by $`\sum_\mu |c_\mu|^2=1`$. This is a real sequence. Every integer interval $I$ of length $l$ satisfies

~~~math
          \left|\sum_{i\in I}|u_i|^2-l\right|\le 2m\sqrt N,
                   \qquad |u_i|\le\sqrt m.                          \tag{6}
~~~

Indeed each off-diagonal geometric series has absolute value at most $2\sqrt N$, and $`\sum|c_\mu|\le\sqrt m`$. In particular intervals of length at least $4m\sqrt N$ have squared norm at least $l/2$.

We need the distance from $`u_i\mathbf 1_{i<N}`$ in $`\ell^1(\mathbb Z_{\ge0})`$ to any linear combination $`v_i`$ of at most $d$ contracting geometric sequences. Uniformly in the coefficients,

~~~math
             \sum_{i\ge0}|u_i\mathbf 1_{i\lt N}-v_i|
                            \gg N/d^3 .                             \tag{7}
~~~

Use the [triangular matrix compression](the-neutral-contribution-to-the-scalar-length-series.md#a-truncated-row-and-a-rank-obstruction) with entries $`w_{N-1-i+k}`$ for $`0\le i,k<N`$. The operator norm is at most $`\|w\|_1`$ by summing the diagonals. The matrix for $v$ has rank at most $d$ and that for the truncated $u$ is lower triangular with norm at most $2N$ by (6) and Cauchy–Schwarz.

Take $q=2(d+1)$ consecutive diagonal blocks of side $b=\lfloor N/q\rfloor$. In each block take the rectangle of rows $2l,\ldots,3l-1$ and columns $0,\ldots,l-1$ in local numbering, $l=\lfloor b/3\rfloor$. It has rank at most $m$ since truncation does not occur there. Each difference of indices from $2l$ through $2l+\lfloor l/2\rfloor-1$ appears at least $l/2$ times. This interval has length at least $4m\sqrt N$ by our choice of $N$. Hence the squared Frobenius norm is $\gg b^2$ by (6), so each identical diagonal block has operator norm $`a_0\gg b/\sqrt m`$.

Compress to one pair of unit singular vectors per block attaining $`a_0`$. The compressed matrix is lower triangular with absolute determinant $`a_0^q`$. Its $(d+1)$-st singular value is at least $`a_0^2/(2N)`$ by bounding the first $d$ singular values by $2N$ and the others by the $(d+1)$-st. The compressed matrix for $v$ has rank at most $d$, so their difference has norm at least this large. This proves (7) since $b\gg N/d$ and $m\le d$.

## Keeping the loss polynomial in each coordinate

Let $T$ act by multiplication by all contracting conjugates on their real coordinate space of dimension $a$, and let $e$ denote the vector of ones. For real bounded sequences $v$ define $`P_0(v)=\sum_{i\ge0}v_i T^i e`$. Choose an orthonormal basis of the real $m$-dimensional coefficient space used in (6) and form $U(v)$ with the corresponding rows $u$ truncated at $N$. Set

~~~math
            Z=P_0([-1,1]^{\mathbb N_0}),\qquad
            K=(P_0,U)([-1,1]^{\mathbb N_0}).
~~~

As in the [slice argument (8)](the-neutral-contribution-to-the-scalar-length-series.md#rounding-and-measuring-the-joint-image), the support function of the slice of $K$ over $`P_0=0`$ in any unit direction is the $\ell^1$ distance to the span of the contracting rows. This is duality for distance to a subspace, since the unit ball in the annihilator is the intersection of the input cube with $`\ker P_0`$. By (7) the slice contains a ball of radius $`R=c_0 N/d^3`$ for some absolute $`c_0>0`$. Taking midpoints shows

~~~math
                         |K|\ge 2^{-a}|Z|(R/\sqrt m)^m .              \tag{8}
~~~

We give the size of the rounding error explicitly. For any point of $K/32$ choose its input $v$ of sup norm at most $1/32$. Use the [rounding construction (9)–(10)](the-neutral-contribution-to-the-scalar-length-series.md#rounding-and-measuring-the-joint-image). Its triangular convolution matrix $C$ comes from the product of the normalized Blaschke factors of the contracting conjugates, with constant coefficient one. The coefficient one-norm is $O(d)$ by (9) there. Hence the entries of $UC$ are $O(d\sqrt m)$ by (6). In the block matrix with extra rows $`(UC/Q,I_m)`$ one can take $`Q=C_1dm`$ with $`C_1`$ a large absolute constant. Each squared column norm below the diagonal is then at most

~~~math
                      e^{2H}-1+10^{-4}<67/3200 .
~~~

The triangular rounding theorem and passage to an infinite sign sequence as in the cited proof give signs with exact $`P_0`$ reading and error at most $51Q$ per truncated row. After keeping only the first $N$ signs, the first coordinate changes by a vector in $T^N Z$ and the other coordinates remain unchanged. Each vector of finite sign readings is determined by the ordinary sign sum at $\alpha$. The count of these sums is $`e^{S_N}`$ by affine change from bits. Thus

~~~math
             32^{-a-m}|K|\le
                      e^{S_N-NH}|Z|(102Q)^m .
~~~

Using (8) now gives $`S_N\ge NH+m\ln N-O(d\ln(2d))`$, since $R\gg N/d^3$ and $Q\ll d^2$. Equation (5) finishes the proof of (1).

## A wider range for measuring the neutral proportion

The [limit for the neutral proportion (2)](two-exact-limits-for-counting-conjugates-on-the-unit-circle.md#the-finite-counts) now holds for **any** $g=g(N)\to\infty$ with $\ln g=o(\ln N)$. Use the length and shift from that theorem. For each sufficiently large fixed $j$,

~~~math
                \boxed{\displaystyle
                \lim_{N\to\infty}\frac{N}{g\ln N}
                      (1-b_j(N,g))=\rho_j.}                           \tag{9}
~~~

In the upper bound proof the prime $b\sim Hg/d$ still tends to infinity and is $N^{o(1)}$. The Brun–Titchmarsh exclusion, coefficient norm bound and pair count are unchanged. The ordinary support estimate there uses $\ln(2N/b)\sim\ln N$, which also holds. Thus each $\nu/d$ in the defining set is still an upper bound for the limsup.

For the lower bound work on any subsequence with the expression bounded. Write $`\epsilon=1-b_j(N,g)`$ and $t=s/N$ at the maximizing input. The [two short polynomial inequalities (5)–(6)](two-exact-limits-for-counting-conjugates-on-the-unit-circle.md#two-inequalities-on-the-same-short-polynomial) with zero marked rows show

~~~math
                d\ll Nt\epsilon\ll tg\ln N,
                 \qquad \ln(2d)=o(\ln N).
~~~

We also have $`H<c/j`$ and $d\ge (1-o(1))tg$ as in (8) there since $\epsilon=O(g\ln N/N)=o(1/\ln N)$. This precludes the empty case. Apply (1) to the lifted word to obtain

~~~math
             Nt\epsilon\ge \nu\ln N-O(d\ln(2d))-o(d)
                            \ge(\rho_j-o(1))d\ln N .
~~~

When $`\rho_j>0`$ this gives the required lower bound. When $`\rho_j=0`$ the first inequality with zero marked rows already gives nonnegativity. This proves (9). It does not decide whether the defining set of units is empty at some fixed order.
