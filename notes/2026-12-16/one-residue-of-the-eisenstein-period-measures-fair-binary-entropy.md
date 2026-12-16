# One residue of the Eisenstein period measures fair binary entropy

For a multiplier $x\ne0$ at a prime $p$, let $h_m$ be the Shannon entropy in nats of $\sum_{j<m}\epsilon_jx^j$ with independent fair zero-one digits. Put $n=\lceil\log_2p\rceil$, $a=\delta\log p$ with fixed $0<\delta<1$, $c_m=(a-h_m)_+$, and $h_0=0$. Use $\min(a,h_m)$ in the Lambert series and form its period under inversion,

~~~math
 L(z)=\sum_{m\ge1}(a-c_m)\frac{q^m}{1-q^m},\quad
 q=e^{2\pi iz},\qquad \Psi(z)=L(z)-z^{-1}L(-1/z).
~~~

At the single reduced fraction $\lambda=(2n+1)/n$ measure the real number

~~~math
        G=\log\lambda-\frac{2\pi i n}{a}
                                \operatorname{Res}_{z=\lambda}\Psi .
~~~

Then the following inequalities hold **at every prime and multiplier**:

~~~math
 (2\log2-1)\min(1,h_n/a)
       \ \le\ G\ \le\ (\log2+1/n)\min(1,h_n/a).                         \tag{1}
~~~

In particular, a positive lower bound on this one difference implies a positive exponential rate for the number $Y_n$ of ordinary subset sums. A uniform positive support rate also forces $G$ to stay bounded below. The lower bound by an absolute positive constant at all required high-order marks is open.

## Entropy as a mixture of linear functions

The increments $h_m-h_{m-1}$ are nonnegative and nonincreasing. Indeed the increment is the mutual information between the first digit and the total at width $m$, since conditioning on that digit leaves a scaled copy of the width-$(m-1)$ word. Adding the next independent summand can only decrease this information. Entropy increases to $\log p$: over each full period of the powers of $x$ the Fourier transform of the sum has modulus less than one at every nonzero frequency, so repeated periods converge to the uniform law. Thus $c_m$ is convex, nonincreasing and eventually zero. Put

~~~math
      \mu_T=\frac{T}{a}(c_{T-1}-2c_T+c_{T+1}),\qquad T\ge1 .
~~~

These are probabilities and $c_m/a=\sum_T\mu_T(1-m/T)_+$ by telescoping twice, including at $m=0$. In particular $\min(1,h_n/a)=\sum_T\mu_T\min(1,n/T)$. [Entropy increments for binary power walks](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md)

For any finite nonnegative sequence $c_m$, the period residue is given by $2\pi i\operatorname{Res}_{u/v}\Psi=r_v-(u/v)r_u$, where $r_j=\sum_{k\ge1}c_{jk}/(jk)$. This follows by subtracting the rational correction from the continued divisor Eisenstein period. Apply the formula one ramp at a time with $u=2n+1$, $v=n$, $s=T/n$. Its contribution to $G$ is

~~~math
 D_\lambda(s)=\log\lambda-J(s)+J(s/\lambda)
            =\int_{s/\lambda}^{s}\frac{\{y\}}{y^2}\,dy,
 \qquad J(s)=\sum_{k\ge1}\frac{(1-k/s)_+}{k}.
~~~

Indeed $J$ is continuous and $J'(s)=\lfloor s\rfloor/s^2$ away from the integers. Every integrand is nonnegative. [Residue formula](the-eisenstein-period-and-the-pole-mass-of-ordinary-cyclic-subset-sums.md#the-eisenstein-component-and-the-rational-correction)

## The uniform constants

At $0<s\le1$, $D_\lambda(s)=\log\lambda$. At $s\ge1$, increasing the ratio from $2$ to $\lambda=2+1/n$ increases $sD_\lambda(s)$ by at most $1/n$, by replacing $\{y\}$ by one in the added interval. It remains to bound $sD_2(s)$ for $s\ge1$. This function is affine between consecutive integers by the formula $J(s)=H_{\lfloor s\rfloor}-\lfloor s\rfloor/s$. At $s=2k$ its value is $2k I_k$ for $k\ge1$; at $s=2k+1$ it is $(2k+1)I_k$ for $k\ge0$, where

~~~math
 I_k=\log2-H_{2k}+H_k=\int_0^1\frac{t^{2k}}{1+t}\,dt .
~~~

This identity follows by polynomial division or the alternating harmonic series. With $U$ uniform on $[0,1]$, the even values are $\mathbb E[V/(1+V)]$ at $V=U^{1/(2k)}$, so they increase from $2\log2-1$ to $1/2$. The odd values are $\mathbb E[1/(1+V)]$ at $V=U^{1/(2k+1)}$, so they decrease from $\log2$ to $1/2$. Mixing the bounds over $T$ proves (1).

For $n\ge9$ the sharp constants over all such convex deficit profiles are $2+\lambda\log\lambda-3\lambda/2$ on the left and $\log\lambda$ on the right, attained by the ramps $T=2n+1$ and $T=n$. Indeed on $1\le s\le3$ the three slopes of $sD_\lambda(s)$ are $\log\lambda-1$, $\log\lambda-3/2$ and $\log\lambda-1/2$, with changes at $2,\lambda$. They follow by writing $sJ(s)=sH_{\lfloor s\rfloor}-\lfloor s\rfloor$. Its extremal candidates on this interval therefore occur at $1,\lambda,3$. For $s\ge3$, the even and odd endpoint bounds just proved give $4I_2\le sD_\lambda(s)\le3I_1+1/9$. The upper bound is below $\log2$. The lower exceeds $2+(11/5)\log(11/5)-3(11/5)/2$, which bounds the proposed minimum from above since $2\le\lambda\le2+1/9$ and $2+x\log x-3x/2$ increases there. These strict inequalities follow, for example, from $0.6931<\log2<0.6932$ and $\log(11/5)<0.789$. For $s<1$ the normalized ratio is $\log\lambda$, completing the sharpness proof.

To see the converse for ordinary support, choose a largest set of $b$ positions whose subset sums are distinct. Conditioning on the remaining bits gives $h_n\ge b\log2$. Lexicographically first binary representatives for the $Y_n$ endpoints can shatter only sets of such independent positions: two equal-sum assignments on shattered positions would allow the larger assignment to be replaced by the smaller within one representative. Thus $Y_n\le\sum_{j\le b}\binom nj$ by Sauer–Shelah. A positive lower bound on $n^{-1}\log Y_n$ forces $b/n$ bounded below, uniformly. In the forward direction $h_n\le\log Y_n$. These implications justify using the Shannon period for the ordinary subset-sum objective. [Binary representatives and dissociation](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

For all sufficiently large $p$ and every $x$ of order at least $n$, the established all-prime dissociation bound gives $b\gg n(\log\log n/\log n)^3$. Conditioning and (1) therefore imply $G\gg_\delta(\log\log n/\log n)^3$ for this single pole. [Dissociation bound at logarithmic width](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

## The ordinary counts at the same pole

There is a comparison without replacing the support by Shannon entropy. Let $G_{\rm supp}$ be defined at the same fraction with $c_m=(a-\log Y_m)_+$. On any sequence with $g=n^{-1}\log Y_n\to0$,

~~~math
                 |G_{\rm supp}|\ll_\delta g(1+\log(1/g)).                 \tag{2}
~~~

Indeed decompose $c_m=\int_0^a \mathbf1_{\log Y_m<t}\,dt$. Put $W_t=\max\{m\ge0:\log Y_m<t\}$ for $t>0$, with $Y_0=1$. The integrand contributing to $G_{\rm supp}$ is $\log\lambda-H_{\lfloor W_t/n\rfloor}+H_{\lfloor W_t/(2n+1)\rfloor}$. It is bounded absolutely by a constant, and by $O(n/W_t)$ when $W_t\ge n$. From $\log Y_m\le(m+n)g$ we obtain $W_t\gg t/g$ for $t\ge 4ng$. Integrating the constant bound first and then $O(ng/t)$ gives (2) after division by $a$. Conversely, a uniform positive support rate gives $G_{\rm supp}=\log\lambda$ at a sufficiently small fixed $\delta$, since all deficits from $n$ onward are then zero. Thus a positive lower bound on the absolute raw difference at some fixed cap is itself equivalent to uniform exponential growth.

For a short collision one can evaluate the signed difference. Suppose $\operatorname{ord}_p x\ge n$ and two binary words agree within $B\le\lfloor\log_2 n\rfloor$ sites. Let $H$ be the log Mahler measure of the unique marked factor at sufficiently large $p$. Along $H\to0$,

~~~math
              G_{\rm supp}=\frac{(n+1)g}{2a}+O_\delta(g^2).              \tag{3}
~~~

The same formula holds for $G$. To verify it, fix $\delta<\delta'<1$. The short-collision estimates protect all partitions through $K=\lfloor\delta' Q/H\rfloor$, $Q=\log p$. At those widths both log support and fair entropy lie between $mH(1-Ce^{-c/H})$ and $mH+d\log(6m)$, where $d<B$ is the degree. The lower bound holds even for the negative log of the largest atom. At $K$ both quantities exceed $a$. Comparing either sequence of deficits with $(a-mH)_+$ in the pole formula costs $O_\delta((e^{-c/H}+d\log(6K)/a)(1+\log(1/H)))$ after normalization: all terms past $K$ vanish, and the harmonic sums at multiples of $n$ and $2n+1$ extend through $O_\delta(1/H)$ terms. This error is $o_\delta(H^2)$ by $n\ge2^B$ and $1/H\ll\log^3(3B)$. For the model put $s=a/(nH)$. Since $\{y\}-1/2$ has a bounded primitive, integration by parts gives $D_\lambda(s)=(\lambda-1)/(2s)+O(1/s^2)$ uniformly for $2\le\lambda\le3$. Finally $g=H(1+O(e^{-c/H}))$ at the protected natural width. This proves (3) and identifies the sign in this regime. [Short-collision theorem and finite native bounds](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md)

For example, if $Y_B\le e^{B/8}$ within this short window, then as $B\to\infty$ one has
~~~math
 G\ge\left(\frac{9}{8\delta\log2}-o_\delta(1)\right)
             \left(\frac{\log\log B}{\log B}\right)^3 .
~~~
In this case $H\le(\log(4/3))/2<\log2$, so the natural width is protected for all sufficiently large primes by $d\log n+(n-1)H<\log p$. If $H$ is bounded away from zero, the native largest-atom estimate gives $h_n\ge n(1-e^{-2H})/2$ and (1) gives a positive lower bound independent of $B$. Along $H\to0$, apply (3) for $G$, $g/H\to1$ and Louboutin's bound $H\ge(9/4-o(1))(\log\log B/\log B)^3$. The two alternatives give the asserted uniform asymptotic lower bound. [Height estimate and protected width](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)
