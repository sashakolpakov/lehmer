# How degree changes the outer annulus on one list and its strides

Write $F_a(x)$ for the fraction of $v\in\mathbb F_p$ with
```math
            \left|\sum_{j\lt a}e_p(vx^j)\right|\ge a-1,
       \qquad e_p(t)=\exp(2\pi i t/p).
```
At the prescribed width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, suppose $x$ has order at least $\lceil\log_2p\rceil$ and there is a signed return among the first $a$ powers. Take its marked nontorsion unit $\alpha$ of degree $d\le a-1$ and logarithmic Mahler measure $H$. There is an absolute constant $C$ such that
```math
                            F_a(x)\le (C/\sqrt a)^d.                     \tag{1}
```
In fact, for each fixed $B>0$ and $0<\epsilon<1$, writing $n=a-1$,
```math
       -\ln F_a(x)\ge (1-\epsilon)n\min(H,B)
                       +\frac d2\ln n-O_{B,\epsilon}(d).                \tag{2}
```
All sufficiently large widths work uniformly. The constant in (1) can be enlarged to include the bounded widths. At any scalar reduction of any nontorsion unit the proofs also apply with $D=\min(d,n)$ replacing $d$, provided the finite polynomial comparisons specified below are faithful. [Original prime lifting](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Measuring degree on the actual prime cycle

For any frequency in the annulus rotate the phases $z_j=e_p(vx^j)$ to a common mean direction $u$. Then $\sum_{j<a}|z_j-u|^2\le2$. By the squared triangle inequality,
```math
       \sum_{j\lt n}\left[1-\Re e_p((x-1)vx^j)\right]
           =\tfrac12\sum_{j\lt n}|z_{j+1}-z_j|^2\le4 .
```
Put $f(y)=1-(1-\cos(2\pi y))/4$, which lies in $[1/2,1]$. The chord bound for $\ln f$ in the variable $1-\cos(2\pi y)$ gives $\ln f(y)\ge-(\ln2)(1-\cos(2\pi y))/2$. Consequently the product of $f^L$ over any of the indicated difference sites is at least $e^{-2L\ln2}$ on the annulus.

Set $s=\lfloor n/D\rfloor$. Use $L=D$ and partition the first $sD$ difference sites into $s$ consecutive blocks of length $D$. Hölder bounds the mean of the product above by the product of the $s$ block means of the $s$-th powers, each taken to the power $1/s$. The blocks have identical means since one is obtained from another by nonzero frequency scaling. Each block mean is exactly $`(\int_0^1 f(y)^{Ds}\,dy)^D`$. In fact the nonconstant Fourier modes would require a modular relation of degree below $D$ with coefficients of absolute value at most $Ds\le n$. None exists because there is no such relation at $\alpha$, and its nonzero norm has absolute value at most $(Dn)^d e^{(D-1)H}<p$. The integral is $O(1/\sqrt{Ds})$ since $`f(y)\le\exp(-2\|y\|^2)`$ with distance to the nearest integer. Together with $Ds\ge n/2$ this proves (1).

To prove (2), use $L=\lceil A D\rceil$ on all $n$ difference sites with $A$ fixed in terms of $B,\epsilon$ below. The prime mean of the product equals its native Haar mean on the character torus of $\mathbb Z[\alpha]$. Every Fourier term involves a polynomial of degree below $n$ and coefficient height at most $L$. A nonzero native evaluation has norm bounded by $(nL)^d e^{(n-1)H}<p$. On the original schedule these norm bounds hold since $d\le a-1$, $e^H\le\sqrt a$ and $\ln p\gg 2^a$. The factor $x-1$ permutes prime frequencies.

The native integrand is at most $`\exp(-g\sum_{j<n}\|y_j\|^2)`$ with $g=2L$. For an integer $r\ge1$ the Gaussian progression estimate bounds the negative logarithm of this integral below by
```math
 nJ+R\ln\Theta(t e^{2rH}),\qquad
 J=\frac1r\ln\frac{\Theta(t)}{\Theta(t e^{2rH})},\quad
 R=\min(d,n/r),\quad t=\frac{\pi^2}{gr},
 \quad\Theta(v)=\sum_{j\in\mathbb Z}e^{-v j^2}.
```
This expression increases with $H$, since the coefficient of $\ln\Theta(te^{2rH})$ is $R-n/r\le0$. Set $h=\min(H,B)$ and take $r=\max(1,\lfloor\min(n/D,1/h)\rfloor)$. Then $R=D$, $rh\le\max(1,B)$ and $r\gg\min(n/D,1/h)$. Poisson summation gives $J=h+r^{-1}\ln[\Theta(gr)/\Theta(gr e^{-2rh})]$ at $H=h$. For $A$ sufficiently large the second term is at least $-\epsilon h/2$: the supremum of $|v\Theta'(v)/\Theta(v)|$ on $v\ge2A e^{-2\max(1,B)}$ tends to zero as $A$ grows, and the logarithmic interval has length $2rh$. Again by Poisson summation the rank term is at least $D(\tfrac12\ln(gr/\pi)-rh)$. Now $gr\gg n/\max(1,nh/D)$. The cost $2L\ln2$ on the annulus is $O_{B,\epsilon}(D)$, and $\ln^+ w\le\epsilon w+O_\epsilon(1)$ absorbs the remaining logarithmic loss. These inequalities give (2). [Rank-retaining Gaussian integral](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## What one decimated count proves about the full binary support

For any stride $r$ with $m=1+\lfloor(a-1)/r\rfloor\ge2$, let $T=-\ln F_m(x^r)$, $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^r)]$, and $d_r=d/e$. With an absolute $C$, the original unit satisfies
```math
 H\ge\frac{e}{r(m-1)}
       \left[T-\ln2-\frac{d_r}2\ln\big(Cm(1+T)\big)\right]_+.          \tag{3}
```
The index is the actual field index at the chosen stride. Formula (3) requires no condition on the exponents occurring in any minimal polynomial. If its right side is at least $c>0$ for one stride, the original $a$ positions have at least $\exp(a j(c))$ ordinary subset sums, where $j(c)=\ln[\Theta(\pi^2/4)/\Theta(e^{2c}\pi^2/4)]>0$. Indeed each original fair-bit characteristic factor is bounded by $`\exp(-4\|y\|^2)`$, using $`|\cos(\pi y)|\le\exp(-\pi^2\|y\|^2/2)`$. The preceding native estimate at $r=1$ bounds every fair endpoint atom by $e^{-a j(c)}$. All binary equalities agree at the original mark.

For (3), let $k=\lceil m(1+T)\rceil$. The collision probability $M(k)$ of $k$ independent draws with replacement from the $m$ labelled powers of $x^r$ obeys $M(k)\le F_m(x^r)+(1-1/m)^{2k}\le 2e^{-T}$ by Fourier inversion. Its negative logarithm is at most the Shannon entropy of the corresponding native walk at $\beta=\alpha^r$, because reducing can only merge endpoints and the collision entropy is at most the Shannon entropy.

At a conjugate $z$ of $\beta$, each real coordinate of the native sum has standard deviation at most $\sqrt k\max(1,|z|)^{m-1}$. Partition each real coordinate, using both real and imaginary coordinates for each complex pair, into intervals of length $1/3$. Two distinct integral endpoints in the same product box would have a nonzero integral norm of their difference of absolute value less than one. A real random variable of standard deviation $\sigma$ has quantized entropy at most $\ln(C(1+\sigma))$ on these intervals. To see this, add independent uniform noise on $[0,1)$ to the integer bin index. Its differential entropy equals the discrete entropy of that index, and the standard deviation is at most $3\sigma+2$. Apply the maximum-entropy property of a Gaussian with fixed variance. Subadditivity of entropy now gives
```math
              -\ln M(k)\le(m-1)\ln M(\beta)+(d_r/2)\ln(C k).
```
Since $\ln M(\beta)=rH/e$, this proves (3).

At $r=1$, (2) and (3) together characterize slow outer counts on an arbitrary sequence of these signed-return lists:
```math
       -\ln F_a(x)=o(a)\quad\Longleftrightarrow\quad
                        H=o(1)\ \text{and}\ d\ln a=o(a).                \tag{4}
```
For the reverse implication use the elementary bound $T\le(a-1)\ln\lceil2\pi\sqrt a\rceil$: some box of that reciprocal mesh in the $a-1$ phase differences contains at least the mean number of frequencies. Subtraction from one frequency in that box puts all of them in the annulus. This controls the logarithm in (3). [Finite-box bound](balanced-returns-forced-by-one-outer-annulus-on-the-original-list.md#the-sharp-generic-count-on-every-sufficiently-large-family-of-multipliers)

## Any prescribed excess in the outer count at the original prime width

Fix **any** nontorsion unit $\beta$ of degree $d_0$ and logarithmic measure $H$, and any real $\tau>0$. Let $s(\beta)=\lim_{m\to\infty}m^{-1}\ln Y_m(\beta)$, where $Y_m$ counts ordinary binary endpoints. This limit exists by subadditivity. There are eligible original primes, multipliers $x$, and strides $h$ along which, with $a=hm$,
```math
 \frac{\ln Y_a(x)}a\longrightarrow s(\beta),\qquad
 \frac{-\ln F_a(x)}a\longrightarrow H+\tau,\qquad
 \frac{-\ln F_m(x^h)}m\longrightarrow H .                            \tag{5}
```
The degree contribution measured by (2) is sharp on these lists. Their binary support rate is fixed while the excess $\tau$ is arbitrary.

Let $P$ be the minimal polynomial of $\beta$ and $K$ its splitting field. Choose an odd prime $l$ unramified in $K$ such that $\beta$ is not an $l$-th power in $\mathbb Q(\beta)$. Only finitely many primes fail the latter condition: such an in-field root would be an integral unit of degree $d_0$ and logarithmic measure $H/l$. The coefficients of its monic minimal polynomial are bounded in terms of $d_0,H$ by the elementary symmetric functions, so there are only finitely many such roots and primes. For $h=l^j$, Capelli's binomial criterion gives irreducibility of $P(T^h)$ over $\mathbb Q$. Its root $\gamma$ with $\gamma^h=\beta$ has degree $d=h d_0$ and logarithmic measure $H$. [Capelli's binomial criterion, Lang, Theorem VI.9.1](https://web.math.utk.edu/~finotti/s12/m552/Lang-Algebra-V-VI.pdf#page=77)

Take $m=\lfloor d_0\ln h/(2\tau)\rfloor$ and $a=hm$. For all sufficiently large $j$ choose a prime $p$ in the dyad with $\lceil\log_2 p\rceil=2^a$ which splits completely in $K$ and satisfies $p\equiv2\pmod l$. Indeed $K$ and $\mathbb Q(\zeta_l)$ are disjoint, since every nontrivial subfield of the latter is ramified at $l$. Chebotarev for their fixed compositum gives a positive proportion of primes in every sufficiently large dyad with the two specified Frobenius conditions. With $X=2^{2^a}$ remove all prime divisors of the nonzero product of the norms of $\beta^i-1$ for $1\le i\le\lceil\log_2 X\rceil$. There are $O_\beta((\ln X)^2)$ such primes by the conjugate bound for the product. The remaining splitting primes admit a root $y$ of $P$ of order at least $\lceil\log_2p\rceil$. As $l\nmid p-1$, the unique solution $x$ of $x^h=y$ has the same order and reduces $\gamma$. Thus all lists in (5) have the required actual width and order. [Splitting-prime and order estimates](the-outer-annulus-count-on-the-original-short-power-list.md#attainment-in-each-dyad)

The elements $1,\gamma,\ldots,\gamma^{h-1}$ form a basis over $\mathbb Q(\beta)$. The $h$ binary rows of length $m$ therefore give $Y_m(\beta)^h$ distinct native sums. Their nonzero differences have norm at most $a^d e^{aH}<p$, so the count at $x$ is identical. This proves the first limit. The lower estimate (2) applies by the same norm bound for coefficient heights $O(d)$ and $d\ln(a-1)/(2a)\to\tau$. First fixing $\epsilon$, then letting it decrease to zero gives the lower limit $H+\tau$ for the original annulus rate.

For the matching upper estimate write $T_a=-\ln F_a(x)$ and take $k=\lceil a(1+T_a)\rceil\le C a^2\ln(2a)$. Each draw with replacement picks one of the $h$ rows uniformly and one of its $m$ positions uniformly. In row $b$, at any conjugate $z$ of $\beta$, the real and imaginary coordinates of the sum in its own $\beta$ basis have standard deviation at most $\sqrt{k/h}\max(1,|z|)^{m-1}$. This follows by inserting a zero whenever the draw chooses another row and adding variances of the independent draws. The entropy of the joint row vector is at most the sum of coordinate entropies after the same quantization used in (3). The prime endpoint is a function of that vector. Therefore
```math
          T_a\le \ln2+h(m-1)H+(d/2)\ln\big(C(1+k/h)\big).
```
Since $m\asymp_{\beta,\tau}\ln h$, we have $\ln(1+k/h)\le\ln a+O_{\beta,\tau}(\ln\ln a)$ and $d\ln\ln a=o(a)$. This gives the matching upper limit. Applying (2) and the entropy upper estimate at the single $m$-site row of the **fixed** source $\beta$ gives the third limit since $d_0\ln m=o(m)$. The needed bounded-coefficient comparisons at that row follow from $(C m d_0)^{d_0} e^{mH}<p$.

For an explicit comparison take the real root of $T^3-T-1$ and the golden ratio $\varphi$. For the former $s(\beta)\le H<\ln(4/3)$ by the embedding box for binary endpoints, since the two nonreal conjugates have modulus below one. For the latter $s(\varphi)=\ln\varphi$: the binary words without consecutive ones have distinct sums. At their highest differing digit the leading power dominates the alternating geometric series of all permitted smaller digits in the other word. The number of such words is Fibonacci, and the embedding bound gives the matching upper limit. Thus for any fixed rate above $\ln\varphi$, (5) realizes that same original annulus rate at two different original binary support rates. Both sources have signed returns.

More generally, if nontorsion units with $H\to0$ exist, (5) and $s(\beta)\le H$ give a diagonal sequence with binary rate tending to zero and the original annulus rate tending to any prescribed positive constant. Conversely, such a binary rate would force $H\to0$ on the marked signed-return lists by the fair-bit estimate following (3). The actual value of the uniform gap remains open.

## A logarithmically longer count certifies growth on the original positions

At **every** eligible original mark, including those with all binary sums distinct, take any integer $b\ge a\ge2$. Measure $T_b=-\ln F_b(x)$ on the first $b$ powers at the **same prime and multiplier**. There is an absolute $c>0$ with
```math
           \frac{\ln Y_a(x)}a\ge
             c\,\frac{\min(1,T_b/b)}{1+(a/b)\ln(2b)}.                  \tag{6}
```
In particular $b=\lceil a\ln(2a)\rceil$ makes the denominator bounded. Exponential decay of the annulus fraction at this one width proves exponential subset growth on the requested $a$ sites, with a positive absolute proportion of the measured rate up to rate one. This test requires neither a degree estimate nor identification of a special stride. No restriction on the order at the longer width is needed.

To prove (6), put $U=\ln Y_a(x)/a$. It equals $\ln2$ in the dissociated case. Otherwise there is a marked signed-return unit as above. All first $d$ power-basis sites are binary independent at the original prime, so $d\le aU/\ln2$. The fair-bit bound following (3) gives $U\ge j(H)\ge c_0\min(1,H)$. Indeed $j(0)=0$, $j'(0)>0$ by termwise differentiation of the convergent theta series and $j$ is strictly increasing. The entropy bound used in (3) applies to the $b$-site walk at any scalar reduction of $\alpha$, including when the longer walk gains additional modular relations. The box lower bound gives $T_b\ll b\ln(2b)$, whence
```math
                           T_b\le bH+C d\ln(2b).
```
When $H\le1$, substitute the two bounds in terms of $U$. When $H>1$, already $U\ge c_0$. This proves (6).

There is also a direct uniform estimate at every signed original mark. For each fixed $A>1$, uniformly for $a\le b\le a^A$,
```math
                      \left|T_b-bH\right|\le C a\ln(2b)                \tag{7}
```
for sufficiently large $a$ in terms of $A$, with absolute $C$. In particular one measurement at $b=a^2$ recovers $H$ to absolute error $O(\ln a/a)$ after division by $b$. The upper bound was just proved. For the lower bound apply the finite kernel on $b-1$ adjacent differences with $L=\lceil a\ln(2b)\rceil$. All Fourier coefficients are within the norm cutoff $((b-1)L)^d e^{bH}<p$, since $e^{2H}\le a$ and the width is polynomial in $a$. The unstrided Gaussian estimate gives $T_b\ge(b-1)J-2L\ln2$, where $J\ge H-\ln\Theta(2L e^{-2H})\ge H-O(b^{-2})$. This proves (7).

The extension length in (6) separates a genuine degree obstruction. Suppose nontorsion units with measures tending to one exist, and prescribe **any** integer schedule $a\le b(a)=o(a\ln a)$ and any $c_1>0$. Then eligible original lists exist with
```math
              \ln Y_a(x)/a\longrightarrow0,\qquad
              \liminf T_{b(a)}/b(a)\ge c_1 .                           \tag{8}
```
For a fixed source $\beta$ of degree $d_0$ choose $l$ as in (5). For each large $a$ take the least power $h$ of $l$ with $d=d_0h\ge 2c_1 b(a)/\ln b(a)$. Then $d<2l c_1 b(a)/\ln b(a)$ eventually, so $d=o(a)$, and $m=\lfloor a/h\rfloor\to\infty$. The same fixed-field dyad construction realizes the radical at the prescribed $a$. Its original rows have lengths $m$ or $m+1$ and independent native readings, with the same finite equality partition. Thus $\ln Y_a(x)/a\to s(\beta)$. At the measured width $b(a)$ the norm cutoffs in (1) hold and $d\le b(a)-1$. Hence
```math
          \frac{T_{b(a)}}{b(a)}
             \ge \frac{d\ln b(a)}{2b(a)}-O\big(d/b(a)\big)
             \ge c_1-o(1).
```
First take sufficiently large $a$ for each fixed source, then take a diagonal sequence of sources with $H\to0$. Because $s(\beta)\le H$, this yields (8). Thus the individual longer-width criterion (6) continues to work at $a\ln a$ even under this hypothetical failure, while every smaller order of extension admits the indicated conditional obstruction.
