# How full runs in two directions constrain the ordinary Salem word fibers

Let $`1<\lambda<2`$ be a Salem number. Write $`S_j`$ for the distinct binary sums of its first $`j`$ powers and $`Y_j=|S_j|`$. In each of the two steps $`\lambda^j`$ and $`\lambda^{-1}`$ split $`S_j`$ into maximal runs of consecutive points. Put $`s=\lambda-1`$, $`L=\lceil1/s\rceil`$. Every run in either direction has at most $`L`$ points. Fix $`0<\theta<1`$ and choose $`j`$ uniformly from $`\lceil\theta n\rceil`$ through $`n-1`$. For each such $`j`$ choose a run uniformly from the runs in the designated direction. Its length $`\ell`$ satisfies
```math
 \limsup_{n\to\infty}\mathbb E(L-\ell)\le L-1/s<1 .                 \tag{1}
```
The same bound holds if one chooses a uniform **distinct endpoint** and takes its run. This controls the number of missing positions in a full-length run even when $`L`$ is large.

Let $`m_j(z)`$ be the number of binary words giving $`z`$. If Salem numbers can tend to one, they satisfy
```math
 \liminf_{\lambda\downarrow1}\,(\log\lambda)\,
 \liminf_{n\to\infty}\mathbb E_j\left[
    \log(2^j/Y_j)-\frac1{Y_j}\sum_{z\in S_j}\log m_j(z)\right]\ge\frac23 .
 \tag{2}
```
The bracket is the logarithm of the arithmetic mean of the fiber sizes divided by their geometric mean. The averages in (1) and (2) also apply to ordinary sums at degree-one reductions with $`n=\lfloor\log_2p\rfloor`$ for each fixed $`\lambda`$ and all sufficiently large primes. The bounds give a necessary condition for an arbitrarily small Salem measure.

## Counting runs at each end of the word

Write $`z^+`$ for the real embedding where $`\lambda>1`$, and $`z^-`$ for the conjugate embedding where $`\lambda`$ maps to $`\lambda^{-1}`$. Define
```math
 U=s\lambda^{-j}z^+,\qquad V=(1-\lambda^{-1})z^-.
```
Both lie in $`[0,1-\lambda^{-j}]`$. An addition of $`\lambda^j`$ changes $`(U,V)`$ by $`(s,t_j)`$ and an addition of $`\lambda^{-1}`$ changes it by $`(t_j,s)`$, where $`t_j=s\lambda^{-j-1}`$. Hence a run of length $`h`$ in either step has $`(h-1)s<1`$, so $`h\le L`$.

Both directions have $`c_j=Y_{j+1}-Y_j`$ runs. This follows from the identities $`S_{j+1}=S_j+\{0,\lambda^j\}=\lambda S_j+\{0,1\}`$, since a union with one step adds the endpoint of each run. The native counts satisfy $`\log Y_j=j\log\lambda+O_\lambda(\log(2j))`$. Indeed the consecutive gaps in the increasing real sums are at most one, by induction using $`\lambda^j\le1+\sum_{i<j}\lambda^i`$. This gives the lower bound. In the conjugate embeddings all endpoints lie in a box of size $`O_\lambda(\lambda^j)`$ in the expanding coordinate, $`O_\lambda(1)`$ in the contracting coordinate, and $`O(j)`$ per compact coordinate. In a common cubic cell of side $`1/3`$ a difference would have all conjugates below one in modulus, which is impossible for a nonzero algebraic integer. This gives the upper bound. [Run identities in the prime cycle](../../solved-conjectures/research/lehmer-mahler-measure/how-many-intervals-can-contain-a-small-binary-power-sumset.md)

Put $`g_j=\log(Y_{j+1}/Y_j)>0`$. The mean run length at width $`j`$ is $`Y_j/c_j=1/(e^{g_j}-1)`$. The mean of $`g_j`$ over the prescribed interval tends to $`\log\lambda`$ by telescoping. The function $`g\mapsto1/(e^g-1)`$ is convex, so Jensen proves (1). Size bias can only increase the conditional mean run length, giving the endpoint version.

## Joint distribution of the two real readings

Let $`\nu_j`$ be uniform on distinct endpoints, projected to $`(U,V)`$. With transport cost $`|u-u'|+|v-v'|`$, write $`W_1`$ for Wasserstein distance and $`m_\square`$ for uniform measure on the unit square. Then
```math
 \limsup_{n\to\infty}\mathbb E_j W_1(\nu_j,m_\square)
          \le \tfrac53(\lambda-1).                                  \tag{3}
```
For each horizontal run of $`h`$ points choose uniform $`T\in[0,1]`$. Its $`U`$ coordinate in increasing order is $`a+ks`$, so use $`k=\lfloor hT\rfloor`$ (ignoring $`T=1`$, a null event). Comparing first to $`a+(h-1)sT`$ costs at most $`s/3`$ on average. Indeed for $`h\ge2`$ integration over the $`h`$ intervals gives $`\mathbb E|\lfloor hT\rfloor-(h-1)T|=(2h-1)/(6h)`$, and for $`h=1`$ the expression vanishes. Comparing the latter point to $`T`$ costs at most $`(1-(h-1)s)/2`$ on average, since $`0\le a\le1-(h-1)s`$ and the expected absolute displacement is convex in $`a`$ with this common bound at the two extreme offsets.

Choose the horizontal run by its endpoint weight, independently of $`T`$. The $`V`$ coordinate from an independently resampled index in this run is independent of $`T`$, has its original marginal, and differs from the first $`V`$ by at most $`Lt_j`$. This couples $`\nu_j`$ to the product of a uniform first coordinate and its original second marginal. The vertical run argument bounds the remaining marginal distance by the same one-dimensional expression. The mean over $`j`$ of the size-biased length in each case has limit inferior at least $`1/s`$ by (1), and $`Lt_j`$ tends to zero uniformly. The two one-dimensional costs are each at most $`s/3+s/2`$ in limit superior. This proves (3).

## Comparing a fair word with a uniform endpoint

Under fair independent bits, both normalized coordinates have mean $`b_j=(1-\lambda^{-j})/2`$. Put $`r=1/\lambda`$ and $`v_s=(1-r)/(4(1+r))=s/(4(2+s))`$. In the expression for $`V`$ the independent bits have weights $`(1-r)r^k`$ for $`0\le k<j`$. The same list reversed gives the weights for $`U`$. For any vector $`t\in\mathbb R^2`$, writing $`X=(U-b_j,V-b_j)`$, the inequality $`\cosh y\le e^{y^2/2}`$ gives
```math
 \mathbb E_{\rm fair}e^{t\cdot X}\le e^{(v_s+d_j)|t|^2/2},\qquad
 d_j=j(1-r)^2 r^{j-1}/4.
```
Indeed the two diagonal variance terms are bounded by $`v_s`$, and the cross term has covariance $`d_j`$. Integrating over $`t`$ equal to $`\sqrt{2a}`$ times a two-dimensional standard Gaussian gives $`\mathbb E_{\rm fair}e^{a|X|^2}\le(1-2a(v_s+d_j))^{-1}`$ whenever the denominator is positive.

The bracket in (2) is $`D_j=D(\nu^{\rm end}_j\,\|\,\mu^{\rm end}_j)`$ for the uniform and fair laws on endpoints. The entropy variational inequality gives $`D_j\ge a\,\mathbb E_{\nu_j}|X|^2-\log\mathbb E_{\rm fair}e^{a|X|^2}`$. On the unit square the function $`(u-1/2)^2+(v-1/2)^2`$ is one-Lipschitz for the stated cost and has uniform mean $`1/6`$. Replacing $`1/2`$ by $`b_j`$ costs $`O(\lambda^{-j})`$. Thus (3) gives $`\liminf_n\mathbb E_j\mathbb E_{\nu_j}|X|^2\ge1/6-5s/3`$. Use $`a=(1-\sqrt s)/(2v_s)`$. At fixed $`0<s<1`$ the log moment upper bound has limit superior at most $`-\log\sqrt s`$. This proves
```math
 \liminf_{n\to\infty}\mathbb E_j D_j
 \ge \frac{1-\sqrt s}{2v_s}\left(\frac16-\frac53s\right)+\log\sqrt{s}.
```
Since $`\log(1+s)/s\to1`$, (2) follows.

The conditional variances also give a useful bound at fixed $`\lambda`$. On a horizontal run of $`h`$ points the variance of $`U`$ is $`s^2(h^2-1)/12`$. Its second moment about $`b_j`$ is at least this variance. The corresponding vertical assertion holds for $`V`$. Jensen on the size-biased run length and (1) therefore give $`\liminf_n\mathbb E_j \mathbb E_{\nu_j}|X|^2\ge(1-s^2)/6`$. Set $`q=(1-s^2)(2+s)/(3s)`$. When $`q>1`$, choosing $`a=(1-1/q)/(2v_s)`$ in the entropy inequality proves
```math
                  \liminf_{n\to\infty}\mathbb E_j D_j\ge q-1-\log q .
```
For Lehmer's degree-ten number $`s<0.1763`$, this exceeds $`\log(4.97)`$. Thus at that fixed source the geometric average over these widths of the arithmetic/geometric fiber-size ratio exceeds $`4.97`$ in limit inferior. The verifier checks the margin by interval arithmetic.

## The exact lower constant from the two boundary readings

The right side of (2) can be sharpened to
```math
 C=2\int_0^\infty
       \left(\frac{\log(2/(1+e^{-t}))}{t}\right)^2dt,\qquad
                 1.038\lt C<1.040.
```
Write $`H=\log\lambda`$. Keeping $`H`$ fixed, the first and last half words are independent. Truncating each normalized reading to the half carrying its large coefficients changes it by at most $`r^{\lfloor j/2\rfloor}`$. Thus the limiting scaled log moment generating function of $`(U,V)`$ at slopes $`a,b`$ is $`\Lambda_H(a)+\Lambda_H(b)`$ with
```math
 \Lambda_H(a)=H\sum_{k\ge0}\log\frac{1+\exp(a(1-r)r^k/H)}2 .
```
As $`H\downarrow0`$, this is a Riemann sum on $`Hk\in[0,\infty)`$ tending to $`\Lambda(a)=\int_0^1\log((1+e^{az})/2)\,dz/z`$. The tails are uniform for a fixed slope because the log summand is bounded in absolute value by $`|a|(1-r)r^k/H`$.

For any finite set $`T`$ of slopes containing zero use $`f(u)=\max_{a\in T}\{au-\Lambda(a)\}`$. Apply the relative entropy inequality with $`(f(U)+f(V))/H`$. In the fair exponential moment replace the maximum by a sum over pairs of slopes. After taking the width limit and multiplying its log by $`H`$, that term is at most $`2H\log |T|+2\max_{a\in T}|\Lambda_H(a)-\Lambda(a)|`$. It vanishes as $`H\downarrow0`$. The uniform-endpoint average of $`f(U)+f(V)`$ converges in the successive limits to $`2\int_0^1 f(u)\,du`$ by (3), since the slopes are fixed. Exhaust a countable dense set of slopes containing zero. Monotone convergence bounds the left side of (2) below by $`2\int_0^1\Lambda^*(u)\,du`$ for the Legendre transform $`\Lambda^*`$.

For $`t>0`$, $`u(t)=\Lambda'(t)=\log((1+e^t)/2)/t`$ increases from $`1/2`$ to $`1`$. The transform is symmetric about $`1/2`$ and vanishes there. Its derivative on $`(1/2,1)`$ is the inverse $`t(u)`$. Integrating $`t(u)`$ twice, or using Tonelli on its subgraph, gives $`\int_0^1\Lambda^*(u)\,du=\int_0^\infty (1-u(t))^2dt`$, proving the formula. For a numerical enclosure, $`A(t)=\log(2/(1+e^{-t}))`$ increases to $`\log2`$ and $`A(t)/t`$ decreases from $`1/2`$ since $`A'(t)=1/(1+e^t)`$ decreases. The first integral up to $`14`$ is bracketed by monotone Riemann sums of step $`1/512`$, and the remaining integral of $`(A(t)/t)^2`$ by $`A(14)^2/14`$ and $`(\log2)^2/14`$. [Interval arithmetic for the constant](verify_salem_end_run_saturation.py)

At a fixed Salem number the probability of attaining the maximal run length is at least $`1-L+1/s`$ in limit inferior, for either of the two ways of sampling in (1). For a uniform endpoint the two directions therefore attain it simultaneously with limiting lower probability $`\max(0,1-2L+2/s)`$. For Lehmer's degree-ten number $`L=6`$ and the latter bound exceeds $`0.34`$, using $`1.176<\lambda<1.1763`$. This is a lower frequency over widths and endpoints, including arbitrarily large widths.

## Six consecutive ordinary endpoints at width thirty

For Lehmer's degree-ten number put $`t=\lambda^{-1}`$ and $`F=\sum_{i=1}^{30}t^i`$. The following words satisfy $`\sum_{i=1}^{30}(2b_i-1)t^i=k`$ with the first printed bit at $`t^1`$.

| $`k`$ | Word |
| --- | --- |
| 5 | `111111111111100111011011001010` |
| 3 | `111011100110101111111111101000` |
| 1 | `001111100011111111111111110000` |

Complementing gives the three negative targets. Thus the six consecutive field elements $`(F-5)/2+a`$ for $`0\le a\le5`$ are ordinary binary sums on $`t,t^2,\ldots,t^{30}`$. Multiplication by $`\lambda^{30}`$ gives a length-six run in step $`\lambda^{30}`$ inside $`S_{30}`$. The verifier reduces the integers' signed polynomials in all ten coordinates modulo the minimal polynomial. The three witnesses also give six distinct modular endpoints at every reducing prime $`p>5`$ without a norm threshold.

This is the first width for the symmetric certificate with all three odd signed targets. Reducing any of its identities modulo two requires the minimal polynomial modulo two to divide $`1+T+\cdots+T^n`$. The residue of $`T`$ in this quotient has exact order 31 and $`T+1`$ is invertible. The verifier checks the order by powering, using primality of 31. Hence $`31`$ divides $`n+1`$.

For every $`j\ge60`$ the set $`S_j`$ contains at least $`Y_{j-60}`$ disjoint six-by-six grids in steps $`\lambda^{-1}`$ and $`\lambda^j`$. Indeed reversal on the first 30 sites acts as $`z\mapsto \lambda^{29}z^-`$ and turns its run into one with step $`\lambda^{-1}`$. Shift the original run to the last 30 sites. Each of the $`Y_{j-60}`$ middle endpoints yields a translate of their sum, which is a grid with 36 distinct vertices since $`\lambda^{j+1}`$ is irrational. Any intersecting pair of these grids has the same maximal horizontal and vertical runs through a shared point. The step coordinates along those directed runs determine the same grid corner, hence the grids coincide and their middle translates are equal. It follows that at least $`36Y_{j-60}`$ distinct endpoints at each such width lie on full runs in both boundary directions.

For prime transfer, the absolute norm of each nonzero ordinary signed difference of width at most $`n`$ is at most $`n^{[\mathbb Q(\lambda):\mathbb Q]}\lambda^{n-1}<p`$ eventually. Thus the whole ordinary partition transfers, with its exact fiber sizes. Adjacency in each of the two run directions for $`j<n`$ is itself an equality at width $`j+1`$, using the two recursions. The run lengths are consequently preserved as well. Taking the prime limit at the fixed algebraic source preserves the order of limits. A uniform lower bound for $`\log\lambda`$ remains open. [Exact finite checks](verify_salem_end_run_saturation.py)
