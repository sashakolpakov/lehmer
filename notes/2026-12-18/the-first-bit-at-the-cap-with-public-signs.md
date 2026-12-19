# The first bit at the cap with public signs

At an odd prime $p$ take $n=\lceil\log_2 p\rceil$ and $x$ of multiplicative order at least $n$ modulo $p$. Call this an eligible pair. Uniform ordinary exponential growth means there exists $c>0$ such that $a\ge c$ at every eligible pair for all sufficiently large $p$, where $a$ is defined below. For independent fair bits $B_i$ put

~~~math
       a=\frac1n\ln\left|\mathrm{supp}\sum_{i=0}^{n-1}B_i x^i\right|,
       \qquad L=\ln2,\qquad T_M=M(M+1)/2 .
~~~

Keep the original multiplier and the same bits in all coordinates. Modify the [first-bit experiment](a-fixed-abel-value-for-the-first-bit-at-the-original-multiplier.md) by choosing independent uniform signs $`\epsilon_{iq}\in\{-1,1\}`$, independent of the bits and revealed to the observer. Use nats and set

~~~math
 \begin{aligned}
    V_M&=\left(\sum_{i=0}^{n-1}\epsilon_{iq} B_i x^{iq}\right)_{q=1}^M,
       &J_M&=\mathsf I(B_0;V_M\mid\epsilon),
    \\ \Phi(z)&=\frac{(1-z)^3}{a}\sum_{M=1}^n J_M z^{M-1},
       &D&=1-\Phi(1/2).
 \end{aligned}
~~~

For each sign table this is a count of words in fibers with a prescribed first bit. Average the information over the tables. In the generating function we set the coefficients $J_M$ to zero for $M>n$. This keeps the experiment finite. The signs in one coordinate only translate its support, by complementing the bits with negative coefficients. In particular each signed support has the ordinary cardinality. The joint partition can change.

## A sharp scale for the deficit

Write $\kappa=L\sqrt{2L}$ and

~~~math
     W(a)=a^{-1/2}\exp(-\kappa/\sqrt a),\qquad
     D_{\rm cap}(a)=\frac18\sum_{M\ge1}2^{1-M}(T_M-L/a)_+ .
~~~

**Theorem.** At every eligible pair,

~~~math
                      D\ge D_{\rm cap}(a)\asymp W(a).                 \tag{1}
~~~

If the uniform exponential lower bound for the ordinary subset count fails, then at **every sufficiently large bit length** one can choose an eligible pair, with $a\to0$ along the choices, satisfying

~~~math
                              D\ll W(a).                             \tag{2}
~~~

All constants are absolute. Thus in the vanishing-rate case one can attain the order of the deficit forced just by the one-bit bound on information.

In particular, ordinary uniform exponential growth is equivalent to the existence of a sequence of bit lengths tending to infinity along which every sequence of eligible pairs with $a\to0$ has $D/W(a)\to\infty$. This follows directly from (2) and the absence of any such pairs with vanishing $a$ under uniform growth. For example, fix any positive continuous $f$ on $(0,L]$ tending to infinity at zero. A single equivalent target is that there exists $c_f>0$ such that at infinitely many bit lengths every eligible pair satisfies

~~~math
                        D\ge c_f f(a) W(a).
~~~

If growth is uniform, $f$ is bounded on the range left by the growth bound and (1) applies. Otherwise (2) contradicts the target. Even $f(a)=\ln(2/a)$ remains open. The lower estimate for $J_M$ used in (2) concerns the average over public signs. It does not give the corresponding estimate with all signs positive.

## First-bit information and the cap

For an arbitrary positive width $w$ and fixed $M$ use the same experiment up to site $w-1$. Let $s_w$ be the entropy of its vector conditional on the signs, and set $s_0=0$. Given $B_0$ the vector is a translate of an invertible diagonal rescaling of a width-$`(w-1)`$ vector with the shifted sign table. The shifted table has the original law. Hence $s_w-s_{w-1}$ is exactly the conditional first-bit information at width $w$. These increments decrease by data processing, since adding an independent site with its new signs can be simulated from the previous vector and its sign table. This argument works also for a nonzero algebraic multiplier, in the additive group of its field.

At width $n$ in the prime field,

~~~math
             J_M\le \min(L,s_n/n)\le \min(L,a T_M)
                           \qquad(1\le M\le n).                       \tag{3}
~~~

Indeed the $`q`$th individual log support is at most $qna$ by translating away the signs, inserting zeros and cutting the resulting word of length $qn$ into $q$ blocks. Since $\sum_{M\ge1} T_M z^{M-1}=(1-z)^{-3}$,

~~~math
                    D=\frac18\sum_{M\ge1}2^{1-M}(T_M-J_M/a).
~~~

This proves the inequality in (1). For the comparison put $m=\sqrt{2L/a}$. The term at $M=\lceil m\rceil$ in the cap has $T_M-L/a\ge m/2$. All contributing terms have $M>m-1$ and $T_M-L/a\ll m(1+|M-m|)^2$. Summing the geometric tail proves (1).

## A bound for the algebraic experiment

Let $\beta$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H>0$, with no quotient of distinct conjugates a root of unity. Write $J^{\rm alg}_M(w)$ for the conditional first-bit information at $\beta$ at width $w$ without truncation. Every $\beta^j$, $j\ge1$, has degree $d$ and log measure $jH$. Put

~~~math
       h=HT_M,\qquad t=3/4,\qquad k=\lfloor t/(MH)\rfloor .
~~~

For sufficiently small $H$ and every $M\ge1$ with $h\le L$, we claim that at **all** widths $w\ge1$,

~~~math
 \boxed{\displaystyle
    h-J^{\rm alg}_M(w)
       \le \frac1k\left[
           e^{-k(L-h)}+Ck^{40}e^{-kL+0.341M}
                          +CM e^{-0.40k}\right].}                    \tag{4}
~~~

The signs let the proof use the measure $qH$ of one power at a time, even though the number of readings grows. The main price comes from a site that makes no contribution to any of the coordinates after applying Hölder.

### Splitting the Fourier integral

For two independent bit words using the same sign table, let $P_w$ be the probability of equality of the two algebraic vectors, averaged over the signs. In coordinate $q$ integrate over a Haar character of the additive group $\mathbb Z[\beta^q]$, independently across coordinates. This is a torus since the group is free abelian of rank $d$. Denote the phase in turns at $\beta^{iq}$ by $y_{iq}$. At position $i$ the two bits agree with probability $1/2$, and otherwise the signs give independent symmetric choices in the coordinates. Fourier inversion therefore writes $P_w$ as the integral of $\prod_{0\le i\lt w} f_i$, with

~~~math
                     f_i=\frac{1+\prod_{q=1}^M\cos(2\pi y_{iq})}{2}.
~~~

Apply Hölder to the $k$ products on the residue classes of positions modulo $k$, with exponent $k$. In each resulting integral use

~~~math
             f_i^k\le \mathbb E_{r_i}
                    \prod_{q=1}^M|\cos(2\pi y_{iq})|^{r_i},
              \qquad r_i\sim\mathrm{Bin}(k,1/2)
~~~

independently across its positions. The term with $r_i=0$ is one. Once the $r_i$ are fixed, the coordinates separate. In a residue class one can remove the initial invertible factor and use powers of $\beta^{qk}$. Doubling all phases preserves Haar measure. Equivalently the zero relation on the progression is unchanged by either scalar factor.

### Gaussian summation with different variances

Fix a class and a coordinate. Retain the $u$ positions with $r_i>0$ in this class. Write

~~~math
       l=qkH,\quad b=(\pi^2/2)e^{-2l},\quad
       C_b=2/(1-e^{-3b}),\quad \sigma_i=\sqrt{r_i}/2 .
~~~

Here $l\le t$, so $b>1.10$. We prove that the coordinate integral is at most

~~~math
     \exp\left(ld-lu+
             C_b\sum_{i:r_i>0}
              \left(e^{-b}\mathbf1_{r_i\le40}
                         +e^{-b r_i}\mathbf1_{r_i>40}\right)\right).  \tag{5}
~~~

Use $D_z=\sum_{v\in\mathbb Z}\exp(-v^2/(2z^2))$. The [periodic Gaussian majorant](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at phase $2y_{iq}$ bounds the absolute cosine to power $r_i$ by the characteristic function of the normalized discrete Gaussian with parameter $\sigma_i$. Thus the integral is at most

~~~math
               \frac{\sum_{\lambda\in\Lambda}
                          \exp(-\|W\lambda\|^2/2)}
                    {\prod_i D_{\sigma_i}},\qquad
                     W=\mathrm{diag}(1/\sigma_i),
~~~

where $\Lambda$ consists of integer relations on the retained powers of $\beta^{qk}$ and the products are over retained sites. Its rank is $u-d'$ for $0\le d'\le d$.

Take an integer lattice basis in echelon form, ordered by increasing leading degree. Its Gram–Schmidt vectors in the ordinary metric are $\ell_j v_j$ for orthonormal $v_j$ and $\ell_j\ge e^l$. Indeed each orthogonalization leaves a multiple over the reals of the minimal polynomial of $\beta^{qk}$, with leading coefficient a nonzero integer. Jensen and Parseval give the norm bound even when positions are missing.

Write $s_j$ for the Gram–Schmidt lengths of the transformed basis in $W\Lambda$. Using the old projection as a candidate gives $`s_j\le\ell_j\|Wv_j\|`$. Also

~~~math
                 \prod_j s_j\ge
                      \prod_j\ell_j\prod_i\sigma_i^{-1}\,2^{-d'} .
~~~

To see this, complete the matrix $V$ of columns $v_j$ to an orthogonal matrix $[V,V_\perp]$. The squared volume multiplier is $\det(V^{\mathsf T}W^2V)=\det(W^2)\det(V_\perp^{\mathsf T}W^{-2}V_\perp)$ by complementary minors, and $W^{-2}\ge I/4$.

By summing integer basis coefficients successively along the orthogonalized directions, the numerator is at most $\prod_j D_{1/s_j}$, since any translate of a one-dimensional Gaussian lattice sum is bounded by the centered sum. With $\theta(v)=\sum_{m\in\mathbb Z} e^{-vm^2}$, Poisson summation gives $`D_z=\sqrt{2\pi}z\,\theta(2\pi^2 z^2)`$. Consequently the quotient is at most

~~~math
      (2/\sqrt{2\pi})^{d'}\prod_j
              \ell_j^{-1}\theta\left(
                     \frac{2\pi^2}{\ell_j^2\|Wv_j\|^2}\right).
~~~

Each factor decreases with $\ell_j$ by Poisson summation again, so use $\ell_j=e^l$. The corresponding log theta term is at most

~~~math
            C_b e^{-b/y_j},\qquad y_j=\sum_i |v_{ij}|^2/r_i,
~~~

where $v_{ij}$ is entry $i$ of $v_j$. Indeed $`\|Wv_j\|^2=4y_j`$ and $\ln\theta(v)\le2e^{-v}/(1-e^{-3v})$.

On $[0,1]$ the function $g(y)=e^{-b/y}$, with $g(0)=0$, has a convex majorant equal to $g$ through $y_0=1/40$, followed by the chord from $y_0$ to $1$. For $b\ge2$ this follows by convexity. Otherwise $g$ is convex up to $b/2$ and concave thereafter. The chord slope is at most $e^{-b}/(1-y_0)<g'(1)$, so the chord dominates on $[b/2,1]$ by the tangent at $1$. Convexity gives domination on $[y_0,b/2]$ and the slope at $y_0$ is at most the chord slope. Jensen with weights $|v_{ij}|^2$ now bounds $e^{-b/y_j}$ by their weighted average of $e^{-b}$ for $r_i\le40$ and $e^{-b r_i}$ for $r_i>40$. Sum over $j$, using $\sum_j |v_{ij}|^2\le1$ and $2/\sqrt{2\pi}<1$. This proves (5), including the empty mask.

### Averaging the binomial counts

Multiply (5) over $q$. Since $\sum_q l=kh$, the dimension factor for this class is at most $e^{dkh}$, and a retained site contributes $e^{-kh}$ times an error factor. For $1\le r_i\le40$ its log error is at most $0.341M+1$. Indeed the upper bounds for $C_b e^{-b}$ in the four successive quarters of $q/M$ are

~~~math
                         0.068,\quad 0.195,\quad 0.407,\quad 0.691 .
~~~

These follow by substituting $b=(\pi^2/2)e^{-2t j/4}$ for $j=1,2,3,4$ at the right endpoints. For a rational check use $\pi>3.14159$ and bound $e^{-3j/8}$ below by its Taylor polynomial through degree $13$. At the resulting lower value $b_0$ take $z=\sum_{i=0}^{14}b_0^i/i!$. Then $C_b e^{-b}\le 2z^2/(z^3-1)$, giving the four strict bounds. The average of the four bounds is less than $0.341$, and rounding the three breakpoints costs less than one by telescoping successive differences. For $r_i>40$ the log error is at most $2.1 M e^{-1.10 r_i}$.

Relative to $e^{-kh}$, a deleted site costs $e^{kh}$. Taking expectations over $r_i$, the factor relative to $e^{-kh}$ is at most

~~~math
          1+R,\qquad
          R=e^{-k(L-h)}+C k^{40}e^{-kL+0.341M}+CM e^{-0.40k}.        \tag{6}
~~~

The first two errors use the binomial probabilities of $r_i=0$ and $1\le r_i\le40$. For the third use $e^v-1\le ve^v$. The excess from $r_i>40$ is bounded by

~~~math
     2.1M\exp(2.1M e^{-44})
                     \left(\frac{1+e^{-1.10}}{2}\right)^k.
~~~

Since $M/k\le 2L/(t-MH)<2$ for small enough $H$, and $\ln(2/(1+e^{-1.10}))>0.405$, this gives the stated bound.

The $r_i$ are independent across sites. Multiplying the $k$ class estimates after taking $`k`$th roots gives

~~~math
                       P_w\le e^{dkh-wh}(1+R)^{w/k}.
~~~

Shannon entropy at each table is at least the negative log collision probability there. Jensen over the tables therefore gives $s_w\ge-\ln P_w$ in the algebraic experiment. Taking the lower limit of $s_w/w$ as $w$ increases gives at least $h-R/k$. For fixed $H,M$ and degree $d$ the dimension term vanishes in this limit. Each increment bounds the limiting average from above by monotonicity, proving (4).

## Summing up to the one-bit bound

Suppose uniform ordinary growth fails. By the [ordinary growth equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) and [removal of torsion quotients](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) we can take units $\beta$ as above with $H$ arbitrarily small. Fix one such unit for the moment. Write

~~~math
       m_0=\sqrt{2L/H},\qquad M_0=\max\{M:HT_M\le L\}=m_0+O(1).
~~~

For every sufficiently large bit length take a [prime reduction](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial) of this fixed unit of order at least $n$. We require $n>M_0$. For every sign table and $q\le M_0$ equality of outputs is preserved in both directions. In fact the log absolute norm of a nonzero difference at $\beta^q$ is at most $d\ln n+nqH<\ln p$, since the coefficients of each difference are in $`\{-1,0,1\}`$ and $M_0 H\le\sqrt{2LH}$. Thus $J_M=J_M^{\rm alg}(n)$ through $M_0$.

We may arrange, with absolute $c>0$,

~~~math
                      a\le H(1+e^{-1/H}),\qquad
                      a\ge H(1-Ce^{-c/H}).                            \tag{7}
~~~

The upper bound follows by taking $n$ large enough depending on the fixed unit, since the [embedding count](when-the-abel-limit-commutes-with-growing-prime-size.md) gives $a\le H+O_\beta(\ln n/n)$. The lower bound follows from $a\ge J_1$ and (4) with $k=\lfloor t/H\rfloor$. In particular $W(a)\sim W(H)$ as $H\to0$.

Use (4) for $M\le M_0$. The contribution from replacing $a$ by $H$ in the denominator of $J_M/a$ is bounded in absolute value after summation by $O(e^{-c'/H})$ using (3) and (7). It remains to bound

~~~math
               \sum_{M=1}^{M_0}\frac{2^{-M}}{kH}
                       \left[e^{-k(L-h)}+
                             Ck^{40}e^{-kL+0.341M}
                                      +CM e^{-0.40k}\right].          \tag{8}
~~~

Here $1/(kH)\ll M$. For the first term,

~~~math
 \begin{aligned}
     ML+k(L-h)&\ge (L-t/2)M+\frac{tL}{MH}-O(1)
               \\ &\ge Lm_0+(t-L)(m_0-M)-O(1).
 \end{aligned}
~~~

The first line uses $k\ge t/(MH)-1$ and $h=HM(M+1)/2$. The second uses the tangent to the convex function of $M$ in the first line at $m_0$. Since $t>L$ and $M_0\le m_0$, geometric summation gives $O(m_0 e^{-Lm_0})=O(W(H))$. For the other terms the arithmetic-geometric mean inequality gives

~~~math
 \begin{aligned}
       (L-0.341)M+kL &\ge 2\sqrt{(L-0.341)tL/H}-O(1),
       \\ ML+0.40k &\ge 2\sqrt{0.40tL/H}-O(1).
 \end{aligned}
~~~

Both constants multiplying $1/\sqrt H$ strictly exceed $\kappa$ since $2t(L-0.341)>L^2$ and $2t(0.40)>L^2$. These margins absorb all polynomial factors in (8).

Finally $J_{M_0}\ge L-O(\sqrt H)$ by (4), since $L-HT_{M_0}<H(M_0+1)$, $k\asymp H^{-1/2}$ there, and $kL-0.341 M_0=(t/2-0.341)M_0+O(1)$. Adding coordinates cannot decrease the information, using a common sign table throughout. Thus for $M_0<M\le n$, by (7),

~~~math
          T_M-J_M/a \ll m_0(1+M-M_0)^2 .
~~~

The weighted tail through $n$ is $O(W(H))$. The discarded terms beyond $n$ contribute $O(n^2 2^{-n})$, which is at most $W(H)$ after raising the bit-length threshold for this unit.

This proves (2) for the chosen unit at all sufficiently large bit lengths with absolute constants. Take units with $H$ tending to zero, assign them strictly increasing thresholds satisfying the proof, and at each bit length use the latest unit whose threshold has been reached. This gives the asserted choices at every sufficiently large length.
