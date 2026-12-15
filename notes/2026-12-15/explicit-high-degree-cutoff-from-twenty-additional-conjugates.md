# An explicit high-degree cutoff from twenty additional conjugates

Let $x$ be a nontorsion reciprocal algebraic unit of degree $d\ge2^{4000}$ and Mahler measure $M(x)<1.177$. Let $m=R_1R_2$ be the product of the two largest conjugate moduli, with multiplicities. Let $Y_n(x)$ count distinct binary sums on the first $n$ powers. If $m\ge1.17628$, then

~~~math
               Y_n(x)>2^{-24000}m^n n^{10}\qquad(n\ge44).                 \tag{1}
~~~

In particular, writing $\tau=1.176280818\ldots$ for Lehmer's number, every such unit with $m\ge\tau$ satisfies $Y_n(x)>Y_n(\tau)$ at all $n\ge 2^{13000}$. Indeed $Y_n(\tau)\le43n^8\tau^n$ and $2^{-24000}n^2\ge2^{2000}>43$. All decimals in the proof are rational bounds. [Two-largest-moduli theorem and the count at $\tau$](a-finite-degree-tail-from-the-two-largest-conjugate-moduli.md)

## A perturbation with explicit degree and coefficient bounds

Suppose $Q(0)=1$, $\deg Q\le12$ and $`\|Q-1\|_1<1.952`$, where the norm sums the absolute values of the coefficients. Assume $Q$ vanishes at each reciprocal strong root $1/g$ on a prescribed list of one or two noncontracting roots closed under complex conjugation. Suppose also that $Q$ has a zero at $`\zeta\in\{1,-1,i\}`$. Polynomials in this argument are real. Set $h=1$ at the real phases and $h=2$ at $i$, and write $`\sigma=\zeta^{-h}\in\{1,-1\}`$. Set $N=2^{40}$, $t=20/h$ and

~~~math
 B(z)=1-\sigma z^h,\qquad
 D(z)=\frac1N\sum_{j=1}^N(\sigma z^h)^j,\qquad F(z)=Q(z)(1-D(z))^t .
~~~

Since $B$ divides $Q$, the geometric series for $1/B$ gives $`\|Q/B\|_1\le13\|Q\|_1<39`$. The product $BD$ has two coefficients of size $1/N$. Thus $`\|QD\|_1<78/N`$. Using $`\|D\|_1=1`$ in the binomial expansion gives $`\|F-Q\|_1<(2^t-1)78/N<1/1000`$. In particular $`\|F\|_1<3`$. The degree is at most $12+20N<2^{45}$.

The multiplier $(1-D)^t$ contains $B^t$, whose twenty normalized linear factors all have the form $1-\lambda z$ with $|\lambda|=1$. Their parameters are all the real phase, or ten copies each of $i,-i$. Hold $G=F/B^t$ fixed. This preserves divisibility by every original strong-root factor, even if one coincides with one of the factors being moved. At each division by a linear unit factor the geometric series bounds the norm of the quotient by $(1+\deg F)$ times the norm of the dividend. Consequently $`\|G\|_1<3(2^{46})^{20}<2^{922}`$.

Replace the twenty factors by $1-g_jz$ with $|g_j-\lambda_j|<2^{-1000}$, in conjugate pairs. A telescoping product bounds the change in the coefficient norm by $2^{922}\cdot20\cdot3^{19}2^{-1000}<1/100$. The resulting real filter has constant one, degree $L<2^{45}$, all the requested reciprocal zeros, and margin $`\delta=2-\|Q_{\rm new}-1\|_1>1/64`$.

## Locating the additional conjugates

Put $w=2^{-1004}$. Within the upper half-plane choose an interval of arguments of length $w$ at distance between $w$ and $2w$ from the argument of the upper seed $1,-1$, or $i$. Its normalized length is greater than $w/8$. The Baker–Masser angular discrepancy is at most $8000(\log M(x)/d)^{1/3}<2^{-1008}$. Thus the interval contains more than $`d\,2^{-1008}`$ conjugates. Fewer than $2/w$ conjugates fall outside the annulus $|\log |g||\le w$, by reciprocity and the definition of $M$. In the annulus the angle-preserving involution $g\mapsto1/\bar g$ supplies at least half as many representatives with $|g|\ge1$. At $d\ge2^{4000}$ there are more than ten of these after excluding all prescribed strong roots. Choose ten and include their conjugates. Each is within $(e^w-1)+2w<4w<2^{-1000}$ of its seed. This supplies the perturbations simultaneously. [Baker and Masser, Theorem 1.10](https://doi.org/10.1093/imrn/rnac197)

## Counting with the filters

The one-real-root, real-pair and nonreal-pair filters from the two-largest-moduli theorem all have degree at most twelve, margin greater than $2-1.952$, and a prescribed zero at $1,-1$ or $i$. For the one-real-root filter in its quoted range $t=(u-1)/(1-u^{-7})<1/3$, so its coefficient tail $1+2t$ meets this same bound. The real-pair arcs include the exact seeds, and the nonreal-pair certificate uses taps of degree at most eleven. [Strong-root filters](a-finite-degree-tail-from-the-two-largest-conjugate-moduli.md#the-strong-conjugates) · [Real-pair polynomials](short-binary-rounding-filters-for-a-real-expanding-pair.md) · [Nonreal-pair rational verifier](verify_quadratic_binary_rounding.py)

For a conjugation-closed strong list of dimension at most two, append twenty conjugates as above. Write $I$ for the strong list and $J$ for the additional dimensions. The count below also applies to the mixed-case cubic filter alone, for which $|I|=3$, $J$ is empty, $L\le15$, and $\delta>1/64$. In all these applications $s=|I|+|J|\le22$, $R=\max_i|g_i|<2$, and the inverse monomial basis bounds the endpoint error by $E_-<2^{s+1}(L+s)^s<2^{1035}$. For $n\ge44$, the resulting lower bound for $Y_n(x)$ is

~~~math
 \left(\frac{\delta}{2\sqrt{s}E_-}\right)^s
      R^{-2s|I|}(2s)^{-|J|}
      \left(\prod_{i\in I}|g_i|\right)^n n^{|J|}.
~~~

Its prefactor exceeds $2^{-24000}$ since $22(6+4+1035)+2\cdot22\cdot3+6\cdot20=23242<24000$. With one real exterior root, two real roots or one complete nonreal pair giving the top-two product, this proves the stronger power $n^{20}$ in (1). [Inverse-basis rounding and volume](uniform-binary-rounding-and-volume-for-companion-blocks.md#a-polynomial-cost-at-every-filter-length-for-exterior-roots)

In the remaining case $m=ur$, where $u$ is a real conjugate's modulus and $r>1$ is the modulus of a nonreal pair. As $ur^2\le M<1.177$ and $m\ge1.17628$, we have $1<r<1.001$ and $1.175<u<1.177$. Reflect all conjugates if the real root is negative. The extra-root estimate gives $Y_n(x)>2^{-24000}u^n n^{20}$. The three-root cubic filter gives $Y_n(x)>2^{-24000}(ur^2)^n$. Their geometric mean gives (1). [Cubic filter and rational certificate](verify_mixed_cubic_feedback.py)

## Keeping the contribution from the first five power bases

For the same units with $d\ge2^{4000}$ and $n>18d$, a stronger estimate holds.

~~~math
    Y_n(x)>2^{-3000}d^{-484}\,2^d m^n n^{10}.                           \tag{2}
~~~

Put $l=5d$. The first $l$ sites give at least $6^d$ distinct endpoints in the full number field by the independent-sublist bound on five successive power bases. This holds with signed digits as well, by affine equivalence with binary digits. For each of the filters used above write $A$ for multiplication by $T$ on the quotient by its chosen roots, and $v$ for the constant vector. Compare two complete words after multiplying their projected difference by $A^{-l}$. The prefix difference now lies in an inverse monomial coordinate cube of radius

~~~math
 B=2^{s+1}\binom{l+s}{s}.
~~~

Indeed it is a sum of vectors $A^{-j}v$, $1\le j\le l$, with coefficients of magnitude at most two. Apply the inverse-power bound $2^s\binom{j+s-1}{s-1}$ and sum. [Counting the first five power bases](binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight) · [Inverse-power bound](uniform-binary-rounding-and-volume-for-companion-blocks.md#a-polynomial-cost-at-every-filter-length-for-exterior-roots)

The signed endpoints on the projected suffix of width $n-l$ cover its continuous zonotope to maximum-norm error $E_-$. Choose a maximal subset of these suffix endpoints with pairwise distance strictly greater than $B$. Every projected suffix endpoint lies within $B$ of a selected one. Thus the selected endpoints cover the zonotope to error $E_-+B$, and their number is at least its volume divided by $(2(E_-+B))^s$. Choose one suffix word per selected point. Two different choices cannot cancel a difference of normalized prefixes. With the suffix fixed, distinct prefixes in the full field remain distinct there, even if their projections coincide. Consequently the volume estimate at width $n-l$ can be multiplied by $6^d$ on replacing $E_-$ by $E_-+B$.

For $s\le22$ we have $E_-+B<2^{24}(6d)^{22}<2^{90}d^{22}$, since $E_-<2^{1035}<d$, $l+s<6d$, and $6<2^3$. Also $n-l>n/2$. For $V=\prod_{i\in I}|g_i|$, the resulting estimate for each individual filter is

~~~math
 Y_n(x)>
 2^{-3000}d^{-484}
 \left(\frac{6}{V^5}\right)^d V^n n^{|J|}.
~~~

The prefactor before $d^{-484}$ exceeds $2^{-3000}$ because $22(6+4+90)+2\cdot22\cdot3+6\cdot20+20=2472$. In every application $V\le M<1.177$ and $1.177^5<3$, so $6/V^5>2$. For the conjugation-closed top list $V=m$ and $|J|=20$. For the mixed case use the individual estimate for both $V=u$, $|J|=20$ and $V=ur^2$, $|J|=0$. Taking the geometric mean keeps the same $2^d$ factor and gives $m^n n^{10}$. This proves (2).

Suppose now that $n\ge262144$ and $Y_n(x)\le Y_n(\tau)$. The width and measure comparison implies $d<n/18$, reciprocity and $M<1.177$. If $d\ge2^{4000}$ and $m\ge1.17628$, (2) yields

~~~math
                m^n<2^{-d/2}\tau^n n^{-2}.                               \tag{3}
~~~

Indeed $43\cdot2^{3000}d^{484}<2^{d/2}$, using $\log_2d\le\sqrt d$ and $3006+484\sqrt d<d/2$. In particular no unit with $m\ge\tau$ and $d\ge2^{4000}$ can compete at any such width. At $4\le n<262144$ every restricted minimizer has a collision because the tribonacci unit belongs to the class $m\ge\tau$ and collides at width four. Hence its degree is below $n$. The single degree bound $d<2^{4000}$ applies to every restricted minimizer from width four onward. [Width, reciprocity and measure comparison](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md) · [Tribonacci comparison](a-finite-degree-tail-from-the-two-largest-conjugate-moduli.md#numerical-cutoffs-for-the-restricted-class)

There is also an estimate across the threshold $m=1.17628$. For $d\ge2^{4000}$ and $Y_n(x)\le Y_n(\tau)$ at $n\ge262144$ we have

~~~math
                m^n < e^{-d/10^6}\tau^n n^{-2}.                           \tag{4}
~~~

Only the case $m<1.17628$ needs consideration after (3). Evaluating the Salem polynomial at $1.1762807$ gives a negative rational value. Since its unique real root above one is $\tau$, this gives $\log(\tau/1.17628)>(1.1762807-1.17628)/1.177>1/(2\cdot10^6)$. The remaining estimate is $d/10^6+2\log n<n/(2\cdot10^6)$, which follows from $n>18d$, $\log n\le\sqrt n$ and $n>2^{4000}$.
