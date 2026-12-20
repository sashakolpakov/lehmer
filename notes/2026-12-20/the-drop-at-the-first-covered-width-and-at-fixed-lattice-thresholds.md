# The drop from the first slope change at half the width and from fixed lattice thresholds

## Two consequences for ordinary returns

Use the [ordinary walk and crossing](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#one-walk-at-the-same-prime). Thus $p$ is an $n$-bit prime, the multiplier $x$ has order at least $n$, $m=\lfloor n/2\rfloor$, and a step is $x^I-x^J$ with independent uniform indices in $[0,m)$. Write $M_j$ for the return probability at time $j$ and put

~~~math
 q=\min\{j\ge1:M_j\ge(2j)!/(2j)^{2j}\},\qquad
 L=\ln(m/q),\qquad \Delta_j=1-M_{j+1}/M_j .
~~~

Work along any sequence with $q/m\to0$. Let $\Lambda_w$ be the integer relation lattice on the first $w$ sites. At threshold $t$ choose a greatest-rank minimizer $U_w(t)$ in

~~~math
 B_w(t)=\min_{U\subseteq\Lambda_w}
              \big((w-\mathop{\mathrm{rank}}U)t+\ln\det U\big),
 \qquad b_w(t)=w-\mathop{\mathrm{rank}}U_w(t).
~~~

The determinant is covolume in the span. Put $`t_0=\min\{t:U_{\lfloor m/2\rfloor}(t)\ne0\}`$. This uses the first change of slope at half the width. It satisfies $t_0\ll qL/m$. The first relation lattice there and its translates together use every site of the original word.

**Theorem.** At the original width one has

~~~math
 \boxed{\begin{aligned}
  \Delta_j &\ge (1-o(1))\,\frac{b_m(t_0)}{2j}
                         &&(qL=o(j),\quad j=o(m)),
  \\ \Delta_m &\ge 0.45\,\frac{b_m(3)}m
                         &&\text{eventually}.
 \end{aligned}}                                                       \tag{1}
~~~

In the first line the same estimate therefore holds for every $t\ge t_0$. In the second line $3$ can be replaced by any threshold tending to infinity and $0.45$ by $1/2-o(1)$. The [fixed threshold bound for general lists](one-return-drop-controls-the-growth-of-every-larger-digit-alphabet.md#a-fixed-threshold-for-the-dimension) uses a larger threshold and a comparison of two separated times. Here we estimate the variance lost in the Laplacian directly at one time.

There is also an exponential estimate for the typical return. For $t_0\le t\le4L$ write $U=U_m(t)$, $r=b_m(t)$, and let $P$ project orthogonally off the span of $U$. At time $h$ let $W$ be the difference of the two vectors of slot counts, $s=h/m$, and $M_h^U=\Pr(W\in U)$. If $qL=o(h)$ and $e^{2t}/s\to\infty$, then for an absolute $c>0$,

~~~math
 \boxed{\displaystyle
    \ln\frac{M_h}{M_h^U}
       +\frac1{2s}\mathbb E\big(\|PW\|^2\mid W\in\Lambda_m\big)
       \ll r\exp\left(-c\min\left\{\frac{e^{2t}}s,\frac{h}{qL}\right\}\right).}
                                                                        \tag{2}
~~~

For example, at $t_0$ and $h=\lceil\sqrt{mqL}\rceil$, the exponent in (2) is at most $-c'\sqrt{m/(qL)}$. If $\ln r=o(\sqrt{m/(qL)})$ the conditional probability that a return belongs to $U$ tends to one. In general (2) implies $\Delta_j\ge(1-o(1))b_m(t)/(2j)$ throughout $qL=o(j)$, $j=o(me^{2t})$. The estimate also applies at $h=m$, $t=L/2$, with exponent at most $-c'm/(qL)$.

In the [two-count comparison (9)](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#only-two-integers-are-needed), a failure with $K\to\infty$ now forces $b_m(3)<(20/9)m2^{-K}$. The argument allows this fixed-threshold dimension to remain very small relative to the width, so the comparison is still open in general.

## A bound for the conditional variance of projected counts

The next argument works with any relation lattice $\Lambda\subseteq\mathbb Z^m$ and $U\subseteq\Lambda$ satisfying $U=\Lambda\cap\mathop{\mathrm{span}}U$. Use the same slot counts, $M_h=\Pr(W\in\Lambda)$, $P$, $r$, $s$ and $M_h^U$ as above. Let $J=P\Lambda$, $\ell=\max_i P_{ii}$ and suppose $r>0$. Work with conditional probability given $W\in\Lambda$, writing $y=PW$ and

~~~math
 R=\ln(M_h/M_h^U),\qquad V=\mathbb E\|y\|^2/(2s),\qquad
 \delta=-h^{-1}\ln M_h^U .
~~~

For $h\ge2$, $\delta\to0$ and $\ell/s\to0$, and any fixed $0<v<1$ and $0<\epsilon<1-v$, we claim that eventually

~~~math
    R+\frac{1-v-\epsilon}2 V
       \le\ln\sum_{z\in J}\exp(-v\|z\|^2/(4s))
                          +C_\epsilon r\exp(-c_\epsilon s/\ell).        \tag{3}
~~~

If every rank-$`k`$ sublattice of $J$ has determinant at least $\sigma^k$, the logarithm on the right is at most

~~~math
          -\mathop{\mathrm{rank}}(J)
               \ln\big(1-\exp(-v\sigma^2/(8\pi\mathrm e s))\big)       \tag{4}
~~~

by the [stable Gaussian bound (4)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound). Thus the cost per dimension is exponentially small in the squared lattice scale when both quantities $\sigma^2/s$ and $s/\ell$ are large. The factor $s/\ell$ comes from controlling the exceptional coordinates of the projection.

### Exponential moments with a prescribed reading

For $\lambda\in\mathbb R^m$ put

~~~math
 A(\lambda)=m^{-2}\sum_{i,l}\big(\cosh(\lambda_i-\lambda_l)-1\big).
~~~

For a lattice $D$ equal to $U$ or $\Lambda$ write $M_h^D=\Pr(W\in D)$. In this paragraph take expectations before conditioning. For any coset $a+D$,

~~~math
   \mathbb E\big(e^{\lambda\cdot W}\mathbf1_{W\in a+D}\big)
       \le M_h^D\exp\big(h (M_h^D)^{-1/h} A(\lambda)\big).               \tag{5}
~~~

Indeed take Haar characters of $\mathbb Z^m/D$ with values $z_i$ on the coordinate vectors. Set $Z_\pm=m^{-1}\sum_i z_i e^{\pm\lambda_i}$ and $Y=|m^{-1}\sum_i z_i|^2$. Fourier extraction and the triangle inequality bound the expectation by the integral of $|Z_+Z_-|^h$. Now

~~~math
   |Z_+Z_-|\le (|Z_+|^2+|Z_-|^2)/2\le Y+A(\lambda).
~~~

Use the triangle inequality in $L^h$ and $\int Y^h=M_h^D$ to obtain (5). For $`\|\lambda\|_\infty\le a_0\le1`$ one has
$`A(\lambda)\le (1+C a_0^2)\|\lambda\|^2/m`$ by Taylor expansion.

On returning to conditional expectations, we will also need

~~~math
     \mathbb E\big(|W_i|e^{\lambda\cdot W}\big)
                    \le C s\exp(C s\|\lambda\|^2)
                           \qquad (\|\lambda\|_\infty\le1).           \tag{6}
~~~

Bound $|W_i|$ by the total number of slots at $i$ in the two lists. Fix one such slot, paying $1/m$, and sum over its $2h$ possible locations. In Fourier extraction for $D=\Lambda$ the remaining unmatched factor and the fixed exponential have product of modulus at most $e^2$. The other factors are bounded by $(Y+A(\lambda))^{h-1}$. Its integral is at most $(M_h^{1/h}+A(\lambda))^{h-1}$ by monotonicity of probability-space norms. Divide by $M_h$ and use $M_h^{-1/h}\le e^\delta$ to prove (6).

### Choosing a different tilt at every projected value

Write $p_z=\Pr(y=z\mid W\in\Lambda)$ with the original probability in this definition. Each projected value $z\in J$ specifies a single coset of $U$ within $\Lambda$. Conditional Jensen and (5) for $U$ give

~~~math
    \ln p_z + R +\mathbb E(\lambda\cdot W\mid y=z)
                           \le h e^\delta A(\lambda)                  \tag{7}
~~~

on the conditional support. Fix a small constant $a_0>0$ and at this value choose

~~~math
         \lambda_i=\frac{z_i}{2s}\mathbf1_{\{|z_i|\le2a_0s\}} .
~~~

In (7) the right side is at most $`(1+C a_0^2)e^\delta\|z\|^2/(4s)`$. Without the cutoff the averaged linear term would be exactly $V$, since $`y\cdot W=\|y\|^2`$. We show that the loss from the cutoff is at most $C_{a_0}r\exp(-c_{a_0}s/\ell)$.

Put $\ell_i=P_{ii}$ and skip the zero diagonals, at which $y_i=0$. Choose $b_i=c_1 a_0/\sqrt{\ell_i\ell}$ with $c_1$ a sufficiently small positive absolute constant. The choice $\lambda=\pm b_i P e_i$ in (6) has maximum entry in absolute value at most $c_1a_0$ by $|P_{ij}|\le\sqrt{\ell_i\ell_j}$. Thus

~~~math
 \begin{aligned}
    \mathbb E\big(|y_i W_i|\mathbf1_{\{|y_i|>2a_0s\}}\big)
       &\le \frac{C s}{b_i}
                    \exp(C s b_i^2\ell_i-a_0s b_i)
       \le \frac{C s}{b_i}e^{-a_0s b_i/2}.
 \end{aligned}                                                        \tag{8}
~~~

Here $u\mathbf1_{u>2a_0s}\le C b_i^{-1}e^{b_i u-a_0s b_i}$ for $u\ge0$, and $b_i\ell_i\le c_1 a_0$. After division by $2s$ the last bound is at most $C_{a_0}\ell_i e^{-c_{a_0}s/\ell}$. Indeed with $z=\sqrt{\ell/\ell_i}\ge1$ the extra factor $z$ in $1/b_i$ is absorbed in $\exp(-c a_0^2 z s/\ell)$ since $s/\ell\ge1$ eventually. Sum using $\sum_i\ell_i=r$.

Average (7) over $z$ and choose $a_0$ sufficiently small in terms of $\epsilon$. For all sufficiently small $\delta$ we obtain

~~~math
 R+(1-\epsilon)V/2
      \le \mathsf H(y)+C_\epsilon r\exp(-c_\epsilon s/\ell).
~~~

The entropy is in nats under the conditional law. Comparison with Gaussian weights on $J$ bounds it by $vV/2$ plus the logarithm in (3). This proves the claim.

## The Laplacian with the projected variance retained

Use $h=j+2$, and now take Haar characters of $\mathbb Z^m/\Lambda$. As above $Y$ is the squared modulus of the mean phase. Let $Q$ project onto $\mathop{\mathrm{range}}P\cap\mathbf1^\perp$ and let $\mathcal L$ be the sum of the second derivatives along an orthonormal basis there, using phase coordinates in radians. The [directional calculation (8)](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#the-derivative-on-the-lifted-torus) uses only $Q_{ii}\le\ell$, $Q\mathbf1=0$ and $\mathop{\mathrm{rank}}Q\ge r-1$ to give

~~~math
     \mathcal L Y\le\frac2m\big(-(r-1)+(1+m\ell)(1-Y)\big),
     \qquad \|Q\nabla Y\|^2\le4(1-Y)/m .
~~~

The directions here need not generate any translations of the character group. Instead Fourier extraction gives
$`-\int\mathcal L Y^h=M_h\mathbb E\|QW\|^2\le 2sM_h V`$.
The product rule and $0\le Y\le1$ imply

~~~math
  (r-1)M_{j+1}
      \le (1+m\ell+2(j+1))(M_j-M_{j+1})+M_h V .
~~~

Consequently the exact inequality is

~~~math
               r-1\le (r+m\ell+2(j+1))\Delta_j+V .                   \tag{9}
~~~

## Checking the parameters at the original prime

Write $u=\ln\sqrt2$. The [profile and lift construction (4)](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#a-lift-that-retains-the-return-probabilities) gives $B_{2m}(4L)\ll qL$, and provides an optimizer at width $w\ge m$ and threshold $T\ge4L$ whose span consists of multiples of a polynomial of degree tending to infinity. By [nesting of minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), for $t\le4L$ our $U=U_m(t)$ embeds into that span. Its codimension $r$ therefore tends to infinity. By monotonicity in width $B_m(t)\ll qL<\ln p$ eventually, so $U$ is saturated in $\mathbb Z^m$, $\ln\det U\ll qL$, and (4) applies with $\sigma=e^t$ by lifting a basis from $J$ and adjoining it to $U$.

Let $a=\lfloor m/2\rfloor$. We have $t_0\le B_a(u)/a\ll qL/m$, since $B_a(u)<au$ eventually and the zero lattice costs $at$. At $t_0$ the greatest-rank minimizer $U_a(t_0)$ is nonzero and uses both endpoints. If it missed either, shifting it by one towards the missing endpoint would give another minimizer, impossible by uniqueness and the finite nonempty support. Each index of $[0,m)$ is an endpoint of a block of length $a$. The corresponding copy of $U_a(t_0)$ belongs to $U_m(t)$ for every $t\ge t_0$. The projection of a coordinate vector at that endpoint onto the span of the copy has norm at least $e^{-t_0}$. Indeed the orthogonal quotient by the kernel of this coordinate has length at most $e^{t_0}$ by minimality and a generator takes a nonzero integer value there. Hence

~~~math
         \ell\le 1-e^{-2t_0}\ll qL/m,\qquad r\le m\ell\ll qL .         \tag{10}
~~~

For completeness, $\delta=o(1)$ whenever $qL=o(h)$. To see this, let $Z$ be the nonnegative slot counts of one list of length $h$. Then $PZ$ is supported on $\Gamma=P\mathbb Z^m$, with covariance bounded by $sP$. Its collision probability equals $M_h^U$ by saturation. The Gaussian sum of $`\exp(-\|z-\mathbb E PZ\|^2)`$ over $\Gamma$ is at most $\det U\exp(O(r))$. Indeed $\det\Gamma=1/\det U$ by completion of a basis of $U$, and $\Gamma^\vee=\mathbb Z^m\cap\mathop{\mathrm{range}}P$. Poisson summation bounds the sum by $\pi^{r/2}\det U$ times the sum of $`\exp(-\pi^2\|z\|^2)`$ over $\Gamma^\vee$. Restricting to $r$ independent coordinates embeds this last lattice injectively in $\mathbb Z^r$ by a contraction, giving the bound. Comparing with normalized Gaussian weights and using Jensen yields

~~~math
       -\ln M_h^U\le \mathsf H(PZ)\le sr+\ln\det U+O(r)=o(h).
~~~

Now (3)–(4) at $v=1/2$, $\epsilon=1/4$, together with (10), give (2). At $h=j+2$ with $qL=o(j)$ and $j=o(me^{2t})$ this proves $V=o(r)$, so (9) gives the stated drop, including the first line of (1) at $t=t_0$. For $j=m$, $t=3$ take $v=3/4$ in (3), apply (4) and let $\epsilon$ tend to zero after taking the upper limit. This gives

~~~math
       \limsup V/r
           \le -8\ln\left(1-\exp\left(-\frac{3e^6}{32\pi\mathrm e}\right)\right)
           <0.097 .
~~~

Use (9)–(10) again to obtain the second line of (1). For any threshold tending to infinity first cap it at $4L$ and use (2), then use monotonicity of the codimension. This finishes the proof.

## The dimension close to the first slope change for a small-degree lift

Suppose a nontorsion algebraic unit $\alpha$ reducing to $x$ has degree $d$, log measure $H\to0$, and $d\ln m=o(m)$. Then for each fixed $0<c<1/100$,

~~~math
       \boxed{\begin{aligned}
           H&\le t_0\le H+O(d\ln m/m),
           \\ b_m(t_0)&\ll_c d\ln m + m\sqrt H\,e^{-c/H}.
       \end{aligned}}                                                 \tag{11}
~~~

In particular the exponentially small fraction of surviving dimensions applies even at a threshold tending to zero. For the [selected lifts](calibrating-disjoint-returns-by-ordinary-walks-at-every-harmonic.md#why-the-exponentially-small-improvement-suffices) with $d\le\ln n$ and $1/H=o(\ln m)$ the second term absorbs the first.

First $M_m\ge e^{-mH}(10m)^{-d}$ by [norm packing](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) for one ordered list and Cauchy–Schwarz, so $q/m\to0$ by the factorial test and monotonicity. The [extension of the profile at small degree](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#extending-the-threshold-at-small-degree) gives integer spanning vectors in $U_a(t_0)$ with one-norm at most $a^{3/2}e^{t_0}$. They vanish at $\alpha$ since the log absolute norm of any nonzero reading is at most $d(\tfrac32\ln a+t_0)+aH=o(\ln p)$ and the norm would be divisible by $p$. Thus $\ln\det U_a(t_0)\ge H\mathop{\mathrm{rank}}U_a(t_0)$ by Jensen and Parseval on an echelon basis. At the first threshold the left side equals $t_0\mathop{\mathrm{rank}}U_a(t_0)$. Conversely test all fitting shifts of the minimal polynomial at width $a$. Their log volume is at most $(a-1)H+(d/2)\ln a$ by the [shift determinant upper bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices). Divide by $a-d$ to bound the first threshold from above.

For the second line take $j=\lfloor m/200\rfloor$, $h=j+2$, $t=t_0$ in (3)–(4). At $v=7/10$, taking the upper limit and then sending $\epsilon$ to zero gives

~~~math
 \limsup V/r\le -\frac{20}3
       \ln\big(1-\exp(-140/(8\pi\mathrm e))\big)<0.93
~~~

because $\sigma\ge1$. Thus $b_m(t_0)\ll m\Delta_j$ by (9)–(10). Choose a constant $\beta$ with $c/2<\beta<1/200$ and $l=\lfloor\beta m\rfloor$. Returns through time $m$ agree at $\alpha$ by the norm bound $d\ln(2m)+mH=o(\ln p)$. The [Gaussian estimate (15)](calibrating-disjoint-returns-by-ordinary-walks-at-every-harmonic.md#why-the-exponentially-small-improvement-suffices) at $l$ gives

~~~math
       \ln M_l\le -mH+O_\beta(m\sqrt H e^{-c/H}+\ln m).
~~~

Finally log convexity gives $\Delta_j\le(\ln M_l-\ln M_m)/(j+1-l)$. This proves (11).
