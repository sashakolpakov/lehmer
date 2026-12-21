# The neutral contribution to the scalar length series

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Write $\nu$ for the number of its conjugates of modulus one, counting both members of a complex pair. More generally write $`\nu_N`$ for the number in $`e^{-1/N}\le |z|\le e^{1/N}`$. Put

~~~math
           Y_N=\#\left\{\sum_{i=0}^{N-1}\epsilon_i\alpha^i:
                                   \epsilon_i\in\{0,1\}\right\}.
~~~

**Theorem.** There are absolute $`H_*,c,C>0`$ such that if $`H\le H_*`$, then for all $N\ge1$ and all integers $`0\le m\le\nu_N`$,

~~~math
  \boxed{\displaystyle
        \ln Y_N\ge NH+c\min(d,N)+m\ln N-Cm^2\ln(2m+2).}               \tag{1}
~~~

No separation of the arguments of the conjugates is assumed. In particular one can let $m$ grow. At a fixed unit in this range, $`\ln Y_N=NH+\nu\ln N+O_\alpha(1)`$ by taking $m=\nu$ and using the embedding box upper bound below.

Here is a consequence for the [scalar length series (4)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#two-abel-tests). Put

~~~math
    m_*=\lim_{\sigma\downarrow0}\min\{\nu(\alpha):0\lt H(\alpha)\le\sigma\},
                     \qquad \min\varnothing=+\infty ,
~~~

over the nontorsion algebraic units. If $`m_*`$ is finite, then **every sufficiently large fixed order** $j$ satisfies

~~~math
                           a_{j,N}\asymp_j N^{-m_*}                  \tag{2}
~~~

as $N\to\infty$. If $`m_*=\infty`$, for each $r\ge0$ all sufficiently large fixed orders have finite $r$-th radial derivative at one. More precisely, for each integer $r\ge0$,

~~~math
 \boxed{\displaystyle
    \exists j\ge150:\ G_j^{(r)}(1^-)<\infty
       \quad\Longleftrightarrow\quad
    \inf_{\nu(\alpha)\le r+1} H(\alpha)>0 .}                          \tag{3}
~~~

In particular finiteness at order of differentiation zero for one $j$ tests the gap for hyperbolic units, since $\nu$ is even. Proving all the derivatives finite at the **same** $j$ remains open.

## A truncated row and a rank obstruction

We first prove a real linear estimate. Let $m\ge1$ and let $`u=(u_i)_{i\in\mathbb Z}`$ be real, a linear combination over $\mathbb C$ of the $m$ sequences $\mu^i$ at distinct points in $`e^{-1/N}\le|\mu|\le e^{1/N}`$, with $N\ge M$. Assume $`\sum_{0\le i<M}u_i^2=M`$. Throughout the proof $`B_m`$ denotes a positive bound of the form $\exp(Cm\ln(2m+2))$ with absolute $C$ allowed to increase.

For any interval $I\subset[0,M)$ of $b\ge2m$ integer positions we have

~~~math
           \sum_{i\in I}u_i^2\ge B_m^{-1} M (b/M)^{2m-1}.             \tag{4}
~~~

Indeed on any arithmetic progression of nonzero step $q$ with $`|q|\le M/m`$, including a negative step, write $`v_t`$ for the values in order starting at $t=0$. For $`0\le t\le M/|q|`$,

~~~math
                 |v_t|\le B_m(t+1)^{m-1}\max_{0\le h\lt m}|v_h| .
~~~

Multiply the generating series by $`\prod_\mu(1-\mu^q z)`$. The numerator has degree below $m$ and each coefficient is bounded by $e2^m$ times the initial maximum. The reciprocal denominator has coefficients bounded by $e\binom{t+m-1}{m-1}$ in the indicated range. Indeed every relevant product of powered nodes involves total exponent of absolute value at most $M$. This works even if the powers coincide. For (4) take step $\lfloor b/m\rfloor$ and group $[0,M)$ by residues modulo this step. Every group has $m$ consecutive positions of its progression inside $I$, and at most $1+2mM/b$ positions in total. Apply the estimate in both directions from those $m$ values and sum squares.

We also have

~~~math
                 \max_{0\le i\lt M+L}|u_i|\le B_m
                       \quad (M\ge100m,\ 0\le L\le M/(8m)).          \tag{5}
~~~

For $`i<M/2`$ use the recurrence expressing $`u_i`$ in terms of the next $m$ values with step $q$, and otherwise in terms of the preceding $m$, for every integer $q$ between $M/(5m)$ and $M/(4m)$. All comparison indices belong to $[0,M)$. Each appears at most $m$ times as $q$ and the offset vary. The recurrence coefficients are bounded by $e^2 2^m$, since every product of a subset of the powered nodes has modulus between $e^{-1}$ and $e$. Squaring and summing over these steps gives (5).

Let $`v_i`$ be any linear combination of at most $d$ geometric sequences on $i\ge0$ with nonzero ratios of modulus less than one. For $M\ge 200m(d+1)$ we claim

~~~math
      \sum_{i\ge0}|u_i\mathbf 1_{i\lt M}-v_i|
                      \ \ge\ \frac{M}{B_m(d+1)^{2m}} .              \tag{6}
~~~

For a summable list $w$ form the $M$ by $M$ matrix with entries $`w_{M-1-i+j}`$, $`0\le i,j<M`$. Its operator norm is at most $`\|w\|_1`$ by summing the diagonals. The matrix of $v$ has rank at most $d$. The matrix $T$ of $`u_i\mathbf 1_{i<M}`$ is lower triangular and has norm at most $M$ by Cauchy–Schwarz.

Use $q=2(d+1)$ consecutive diagonal blocks in $T$ of size $b=\lfloor M/q\rfloor$, omitting any remainder. These blocks are identical. Their common operator norm $a$ satisfies

~~~math
                        a\ge M B_m^{-1}(b/M)^m .                     \tag{7}
~~~

To see this let $l=\lfloor b/3\rfloor$. Take the rectangle of rows $2l,\ldots,3l-1$ and columns $0,\ldots,l-1$ within a block. The list has no truncation in this rectangle, whose rank is therefore at most $m$. For every row minus column index from $2l$ through $2l+\lfloor l/2\rfloor-1$ the rectangle has at least $l/2$ entries with this difference. Apply (4) on the corresponding consecutive positions. The squared Frobenius norm is at least $`B_m^{-1} bM (b/M)^{2m-1}`$. Division by $m$ gives a lower bound for the squared operator norm, proving (7).

Compress $T$ to the $q$ matched pairs of unit singular vectors realizing $a$ on the diagonal blocks, one pair in each block. The resulting matrix is lower triangular with determinant $a^q$ and norm at most $M$. If $\sigma$ is its $(d+1)$-st singular value in decreasing order, $a^q\le M^d\sigma^{q-d}$. Hence $\sigma\ge a^2/M$. The compressed matrix of $v$ still has rank at most $d$, so the norm of the difference is at least $\sigma$ by restriction to its kernel on the first $d+1$ right singular directions. As $b/M\ge1/(4(d+1))$, this proves (6). The use of the truncation is important even when a contracting ratio is extremely close to one of the neutral points.

## Rounding and measuring the joint image

Use all contracting conjugates $\lambda$ of $\alpha$. In real coordinates, with a plane per complex pair, let $T$ now denote multiplication by these conjugates and $e$ the vector of ones. Put $a=\dim T$, so $1\le a\le d$ and $`|\det T|=e^{-H}`$. Define

~~~math
       P(v)=\sum_{i\ge0}v_i T^i e,\qquad
       Z=\{P(v): |v_i|\le1\}.
~~~

The body $Z$ is compact, centrally symmetric, convex, and of positive volume by cyclicity. Choose any conjugation-invariant sublist of $m\ge1$ conjugates in the indicated annulus. We call their real evaluation rows the extra rows below. A selected node may already belong to the contracting list, since (6) distinguishes truncated from infinite rows even in that case. Take a real basis $u^{(1)},\ldots,u^{(m)}$ of the real sequences from these $m$ points orthogonal on $[0,M)$ with squared norm $M$ per vector. The first $m$ positions already have full rank by Vandermonde. Define

~~~math
       U(v)_r=\sum_{i=0}^{M-1}u^{(r)}_i v_i,\qquad
       K=\{(P(v),U(v)): |v_i|\le1\}.
~~~

Assume $M\ge 200m(d+1)$ and $L\le M/(8m)$. For $`R=M/(B_m(d+1)^{2m})`$, the slice of $K$ over $P(v)=0$ contains the Euclidean ball of radius $R$ in the last $m$ coordinates. In fact for a unit vector $w$ the support in direction $w$ of this central slice equals the $\ell^1$ distance of the truncated row $`\sum_r w_r u^{(r)}`$ to the real span of the coordinate rows of $P$. This is the dual norm formula for distance to a subspace of $\ell^1$, since its annihilator in $\ell^\infty$ is exactly $\ker P$. The distance is bounded below by (6) independently of $w$. All images of the cube here are compact by absolute convergence. Over every point of $Z/2$ the slice contains a translate of half this ball by taking midpoints. In particular,

~~~math
              |K|\ge 2^{-a}|Z|\,(R/\sqrt m)^m .                      \tag{8}
~~~

We next round all points of $K/32$ while controlling the first $M$ terms of each of the extra rows. Suppose $H\le1/100$. Use the symbol

~~~math
             f(z)=\prod_\lambda\frac{1-z/\lambda}{1-\bar\lambda z}
                         =\sum_{i\ge0} f_i z^i .
~~~

It has real coefficients, $`f_0=1`$, $f(T)=0$, and modulus $e^H$ on the circle. Thus $`\sum_{i\ge1} f_i^2=e^{2H}-1`$ by Parseval. We will use the bound

~~~math
                           \sum_{i\ge0}|f_i|\ll 1+a .                 \tag{9}
~~~

Here are details to ensure uniformity in the roots. The normalized integral of $`|f'|`$ on the circle is $a e^H$, since each Blaschke factor has increasing argument with derivative the Poisson kernel and total argument increase $2\pi$. For $g=f'$, divide out a finite Blaschke product for its zeros in the open disk and take an analytic square root of the remaining zero-free function there. Multiplying one copy of this square root back by the Blaschke product gives $`g=g_1g_2`$, with both factors having squared $H^2$ norm equal to the normalized integral of $`|g|`$. This follows by radial integration, since the divided function is bounded and continuous on the closed disk. Writing $`g_i(z)=\sum_l b_{i,l}z^l`$ gives

~~~math
    \sum_{l\ge1}|f_l|\le
       \sum_{k,l\ge0}\frac{|b_{1,k}b_{2,l}|}{1+k+l}
                          \ll \|g_1\|_{H^2}\|g_2\|_{H^2}.
~~~

The last bound follows by weighted Cauchy–Schwarz with weights $`w_l=(l+1)^{-1/2}`$, since $`\sum_l w_l/(1+k+l)\ll w_k`$ by splitting at $l=k$. This proves (9).

Given $`|v_i|\le1/32`$ we claim there are signs $`s_i`$ with

~~~math
          P(s)=P(v),\qquad
              \|U(s)-U(v)\|_\infty\le B_m(d+1).                      \tag{10}
~~~

For any length $t\ge M$ use the lower triangular Toeplitz matrix $`C=(f_{i-l})_{0\le i,l<t}`$, setting $`f_i=0`$ at negative indices. Regard $U$ as a matrix on these $t$ positions by padding the rows with zeros. In

~~~math
                        \begin{pmatrix}
                           C&0\\ UC/Q&I_m
                         \end{pmatrix}
~~~

each entry of $UC$ has absolute value at most $`B_m(d+1)`$ by (5) and (9). Choose $`Q=100\sqrt m B_m(d+1)`$. Each squared column norm strictly below the diagonal is at most $`e^{2H}-1+10^{-4}<67/3200`$. Apply [triangular rounding (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) with inputs the first $t$ values of $v$ and $m$ zeros. It gives signs with $s-v=Cw$ on the first $t$ positions, $`\|w\|_\infty\le50`$, and $`\|U(s-v)\|_\infty\le51 Q`$ by the last $m$ rows. Take a diagonal subsequence as $t$ tends to infinity. The convolution in the limit has zero image under $P$ by absolute convergence and $f(T)=0$. Enlarging $`B_m`$ proves (10).

## Appending an earlier word

Take $N=M+L$. For each target in $K/32$ use the first $M$ signs from (10), then append every length-$`L`$ sign word. Extend the $m$ extra rows to read the full $N$ sites for this count. Each resulting vector of a contracting reading and $m$ such extra readings is determined by the ordinary sign sum at $\alpha$, by evaluating at the relevant conjugates. The appended words give exactly $`Y_L`$ distinct readings since even one contracting conjugate detects equality at $\alpha$, and the sign and binary counts are equal by an affine change.

For any one of these readings the target lies within its translate of

~~~math
           T^M(2Z)\ \times\ [-B_m(d+1+L),B_m(d+1+L)]^m .
~~~

Indeed the actual and substituted tails in (10) both have contracting reading in $T^M Z$. For the extra readings use (5) to bound the extra contribution of the last $L$ signs. Integrate the multiplicity of these translated bodies over $K/32$ and use (8). This gives

~~~math
  Y_L\,32^{-a-m}2^{-a}|Z|(R/\sqrt m)^m
         \le Y_N\, e^{-MH}2^a|Z|\,(2B_m(d+1+L))^m.
~~~

Consequently, for a fixed large absolute integer $`C_0`$ and $`L=C_0d`$,

~~~math
   \ln Y_N\ge NH+\ln Y_L-LH-d\ln128
                    +m\ln N-O_{C_0}(m^2\ln(2d+2)).                   \tag{11}
~~~

Here $M\ge N/2$ by the assumptions on $M,L$, and $m\le d$. Use the [additive gain (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#choosing-the-width) first at $L$. Choose $`C_0`$ sufficiently large and then $`0<H_*\le1/100`$ sufficiently small that $`\ln Y_L-LH\ge(\ln128+3)d`$ whenever $`H\le H_*`$. These choices are independent of $m$. For any fixed $C'$ we have

~~~math
             C'm^2\ln(2d+2)\le d+O_{C'}(m^2\ln(2m+2))
~~~

by maximizing the difference over $d$. This proves (1) in the range of (11).

To cover all shorter lengths, decrease $`H_*`$ further so $`C_0 H_*\le(\ln2)/2`$. For $`N\le C_0d`$ use the independence of the first $\min(N,d)$ powers. For $`N\ge C_0d`$ the same additive gain applies directly at $N$. Thus for all $N$ we have $`\ln Y_N\ge NH+c'\min(d,N)`$ with absolute $c'>0$. This proves (1) when $m=0$. When $m>0$ and the conditions on $M,L$ used for (11) fail, $`N\ll_{C_0} m(d+1)`$. Then $m\ln N\le (c'/2)\min(d,N)+O(m^2\ln(2m+2))$, by maximizing the logarithmic expression as above, separately when $`N<d`$ and $N\ge d$. This proves (1) for every available conjugation-invariant sublist. To cover any $m>0$ up to $`\nu_N`$, add whole real singletons or conjugate pairs until the count first reaches $m$. If it reaches $m+1$, increase the constant in the error since $(m+1)^2\ln(2m+4)\ll m^2\ln(2m+2)$.

For the matching upper bound at a fixed $\alpha$, each binary reading is bounded by $`O_\alpha(\max(1,|\beta|^N))`$ at each nonneutral conjugate $\beta$ by geometric summation, and by $N$ at neutral conjugates. The nonzero integer norm of a difference separates the readings in unit boxes of sufficiently small side. Counting boxes gives

~~~math
                         Y_N\ll_\alpha e^{NH}N^\nu .                  \tag{12}
~~~

## Coefficients of the length series

Use the notation of [the scalar weighted sums](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#two-sets-in-the-same-prime-cycle). For $n=N^3$ take an $n$-bit prime $p$ and $x$ with $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$. Write $s$ for the log support of the first $N$ unweighted powers and $`W_j`$ for the log support on the first $n$ powers with site weights $(2^{\lfloor n/4\rfloor}+i)^{j-1}$. Thus

~~~math
      D_j=s-NW_j/(jn),\qquad
      a_{j,N}=\mathbb E_p\max_x e^{-D_j},\qquad
      G_j(z)=\sum_{N\ge2}a_{j,N}z^N ,
~~~

with the prime average uniform at that length and empty maxima set to zero.

Put $`\rho(\sigma)=\min_{0<H(\alpha)\le\sigma}\nu(\alpha)`$, with the same empty-set convention. For an absolute $`\sigma_*>0`$, all $`0<\sigma\le\sigma_*`$, all integers $j\ge2(\ln2)/\sigma$ and all $0\le m\le\rho(\sigma)$,

~~~math
  \boxed{\displaystyle
       a_{j,N}\ll e^{-N\sigma/2}
               + \exp(Cm^2\ln(2m+2))\, N^{-m}.}                     \tag{13}
~~~

The constants are absolute. In fact the bound holds for each $`e^{-D_j}`$ and any polynomial weights of degree below $j$. When $\rho(\sigma)=\infty$ the second term may be omitted for large $N$.

Indeed if $s>N\sigma$, use $`W_j\le n\ln2`$ to obtain $`D_j\ge N\sigma/2`$. Otherwise choose $`\sigma_*\le\min(H_*,(\ln2)/150)`$. Since $s\ge\ln2$ we have $N\ge150$. The [short lift and inequalities (6)–(7)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#the-strict-inequality-at-every-finite-input) give a unit of degree $`d<N`$ with $`\ln Y_N=s`$ and $`0<H\le s/N\le\sigma`$. For $j\le N$ the same packing estimate gives

~~~math
          D_j\ge s-NH-\frac{d}{N^2}(\ln8+3j\ln N)
                    \ge s-NH-o(d)
~~~

uniformly as $N\to\infty$. For $j>N$ use $`D_j\ge s-\ln2`$. Now (1) proves (13), retaining a positive multiple of $d$ in the lower bound on $`D_j`$ at large $N$. Bounded smaller $N$ are covered by increasing the absolute implied constant since $`D_j>0`$. In particular (13) permits both $j$ and $m$ to vary. If $\rho(\sigma)\ge b\ln N/\ln\ln N$ for some fixed $b>0$, choosing $m$ a sufficiently small positive multiple of $\ln N/\ln\ln N$ with integer rounding makes the second term at most $`\exp(-c_b(\ln N)^2/\ln\ln N)`$ for large $N$.

Conversely for any one fixed nontorsion unit with $jH\le1/50$ and $j\ge150$ we have

~~~math
                           a_{j,N}\gg_{\alpha,j} N^{-\nu}.           \tag{14}
~~~

Use the [scalar encoding (9)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#preserving-all-orders-in-one-scalar-sum) for this fixed unit. The argument there also works at $jH\le1/50$. Indeed the log norm bound for a nonzero Euler coefficient is $`nH+O_{\alpha,j}(\ln n)<d\lfloor n/4\rfloor\ln2`$ for large $N$, so successive division by the shift recovers all $j$ coefficients. The number of ternary coordinate lists is at most $`\exp(njH+O_{\alpha,j}(\ln n))`$, and each nonzero scalar value excludes only $`O_{\alpha,j}(1)`$ primes. This leaves a positive proportion of the primes at every large $N$ with a marked root in the required order interval, preserving the full order-$`j`$ reading. Its log support is at least $njH$ by [the contracting volume estimate (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain). At those inputs $`s\le\ln Y_N`$, so (12) gives $`D_j\le\nu\ln N+O_\alpha(1)`$. This proves (14).

If $`m_*<\infty`$, then $`\rho(\sigma)=m_*`$ for some fixed sufficiently small positive $\sigma$, since these are integers. Apply (13) with $`m=m_*`$ for all sufficiently large $j$. For each such fixed $j$ choose a unit of neutral count $`m_*`$ with $H$ sufficiently small for (14). This proves (2). If $`m_*=0`$ the series then grows comparably to $(1-z)^{-1}$ as $z\uparrow1$. If $`0<m_*<\infty`$, the first divergent derivative has order $`m_*-1`$ and grows comparably to $\ln(1/(1-z))$ by comparison with the harmonic series.

Finally if the infimum in (3) is zero, for every fixed $j\ge150$ one can apply (14) with $\nu\le r+1$. Thus the $r$-th derivative diverges. If the infimum is positive take $\sigma$ smaller than it and use $m=r+2$ in (13) with all sufficiently large fixed $j$. The $r$-th derivative is then finite by comparison with $`\sum_N N^{-2}`$. The order $j$ needed here can depend on $r$. The estimates do not rule out arbitrarily small log measures with a bounded number of neutral conjugates, nor do they imply a gap when the neutral counts must tend to infinity.
