# The entropy gain from smoothing in every direction

Take the first $n$ powers $x_i=x^i$ of an element of order at least $n$ in the field of an $n$-bit prime $p$. Let $A$ be the binary subset sums, $Y=mA$, $m\to\infty$, $L=\ln m=o(n)$ and $D=\ln p/L$. Suppose the normalized Abel average tends to one,

~~~math
       \frac1D\sum_{j\ge1}\frac jm e^{-j/m}
                   \ln\frac{|(j+1)A|}{|jA|}\to1 .
~~~

In particular $\ln(|\lfloor cm\rfloor A|/|Y|)=D\ln c+o(D)$ for each fixed $c>0$ by the [Abel interval converse](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime).

Let $U$ be uniform on $Y$. For independent uniform digits $J_i$ on $0,\ldots,m$ independent of $U$, we will show

~~~math
       H\left(U+\sum_i J_i x_i\right)-H(U)=o(D).                     \tag{1}
~~~

Here $H$ denotes entropy in nats. Thus while the whole sumset grows by a factor $\exp((\ln2+o(1))D)$, this digit distribution gains only $o(D)$ entropy. We give a finite bound for general noise, a consequence for sign prediction, and a single probability on frequencies controlling the phases of **all** displacements.

## A projected distance on the cycle

Use [the projection and Lewis coordinates (4)–(7)](long-gaps-from-lifts-in-lewis-coordinates.md#small-coordinate-projections). We recall the notation. The lattice $\Lambda$ is the integer kernel of the list and $M$ a greatest-rank minimizing sublattice for the cost $`\ln\det M+(L-10\ln L)(n-\mathop{\mathrm{rank}}M)`$. Write $`E=\mathop{\mathrm{span}}M`$, $`d=n-\mathop{\mathrm{rank}}M\sim D`$. The projection $P$ onto $E^\perp$ is followed by an invertible linear map $T$ to $\mathbb R^d$. Put

~~~math
   v_i=TPe_i,\qquad \omega_i=\|v_i\|_2,\qquad
   K=\sum_i[-v_i/2,v_i/2],\qquad \Gamma=TP\Lambda .
~~~

The weights satisfy $\sum_i\omega_i=d$ and $\max_i\omega_i=o(1)$. The field maps to $\mathbb R^d/\Gamma$ by sending $x_i$ to $v_i\bmod\Gamma$. Denote this homomorphism by $\phi$ and the distance of $\phi(z)$ to zero by $\ell(z)$, using the quotient Euclidean metric.

For noise $Z$ independent of $U$ choose any center $z_0$ on this torus and set

~~~math
             R=\frac{\mathop{\mathrm{dist}}(\phi(Z),z_0)}{m\sqrt d}.
~~~

Uniformly in the noise and center, for an absolute constant $C$ we have

~~~math
     \boxed{\displaystyle
           0\le H(U+Z)-H(U)
                 \le b_n+C d\,\mathbb E R^{2/3},\qquad b_n=o(d).}     \tag{2}
~~~

The lower bound is conditioning on $Z$. We prove the upper bound by counting all the residues that can occur within a specified distance.

## Tube counts and shell entropy

Write $N(H)=|\Gamma\cap H|$ for a region $H$ and $B_2$ for the Euclidean unit ball. For $0<h\le1$ put

~~~math
   b(h)=\ln\frac{(\det M)\,((1+2h)m+1)^d\mathop{\mathrm{vol}} K}
                   {|\det T|\,N(2hmK)\,|Y|}.
~~~

For any translate on the torus of the image of $mK+s m\sqrt d B_2$, let $X(s)$ consist of all residues mapping into that translate. Then

~~~math
     |X(s)|\le |Y|\exp(b(h))
                   \frac{\mathop{\mathrm{vol}}(K+s\sqrt d B_2)}
                        {\mathop{\mathrm{vol}}K} .                        \tag{3}
~~~

Indeed the union of integer unit cells based at these residues in $\mathbb R^n/\Lambda$ has volume $|X(s)|$. Its projection lies in a translate of the image of $(m+1)K+s m\sqrt d B_2$. The factor for lifting projected volume to full fiber volume is $(\det M)/|\det T|$ by $M=E\cap\Lambda$ and disintegration along $E/M$. In the projected region before taking the quotient, select one representative for each point of the image. Its translates by the $N(2hmK)$ different lattice points are disjoint and lie in a translate of

~~~math
                 ((1+2h)m+1)K+s m\sqrt d B_2 .
~~~

Dividing that volume by $N(2hmK)$ proves (3). In particular $b(h)\ge0$ by taking $s=0$ and the translate containing the projection of $Y$.

We have $\inf_{0<h\le1} b(h)=o(d)$. In fact write $V(u)$ for the volume of $uK$ modulo $\Gamma$. Integrating the multiplicity on $hmK$ gives $`N(2hmK)V(hm)\ge(hm)^d\mathop{\mathrm{vol}}K`$. The [count and volume comparison (3)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio), with the fixed change of metric at this input, gives

~~~math
    |Y|=\frac{\det M}{|\det T|}V(m)\exp(o(d)),\qquad
    V(hm)/V(m)=h^d\exp(o(d))
~~~

for fixed $h>0$, using the assumed ratios of counts. Thus $b(h)\le d\ln(1+2h+1/m)+o_h(d)$. Take the upper limit after dividing by $d$, then send $h$ to zero.

For a finite entropy bound take the shell label $J=\lfloor dR\rfloor$. Conditional on $J=j$, the output $U+Z$ belongs to $X((j+1)/d)$ centered at $z_0+\sum_i m v_i/2$. Consequently (3) and the [volume estimate (7)](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric) give

~~~math
    H(U+Z)-H(U)\le
       b(h)+H(J)+\ln(d+1)+C_0 d\,\mathbb E\left[\left((J+1)/d\right)^{2/3}\right],           \tag{4}
~~~

where the expectation in the last term is of the $2/3$ power. Comparing the law of $J$ with masses proportional to $(1+j)^{-2}$ gives

~~~math
    H(J)\le\ln 2+2\mathbb E\ln(1+J)
            \le\ln2+2\ln(d+1)+3\mathbb E R^{2/3}.
~~~

Here $\ln(1+u)\le(3/2)u^{2/3}$ for $u\ge0$. Use $((J+1)/d)^{2/3}\le R^{2/3}+d^{-2/3}$ in (4). This proves (2), for instance with $C=C_0+3$ and

~~~math
        b_n=\inf_{0\lt h\le1} b(h)+\ln 2+3\ln(d+1)+C_0 d^{1/3}.
~~~

## All the directions can carry independent noise

For arbitrary independent integer digits $J_i$ of finite variance take $Z=\sum_i J_i x_i$. Using the center $\sum_i(\mathbb E J_i)v_i$ and the second moment before passing to the torus gives

~~~math
      \mathbb E R^{2/3}\le
       \left(\frac{\sum_i\omega_i^2\mathop{\mathrm{Var}}(J_i)}
                          {m^2d}\right)^{1/3}.                        \tag{5}
~~~

Since $\sum_i\omega_i^2=o(d)$ this proves (1). It also applies to any such digits of standard deviations uniformly $O(m)$.

Sample uniformly among pairs $(i,y)$ with $d_i(y)=1_Y(y+x_i)-1_Y(y)\ne0$. The sign of $d_i(y)$ can be predicted with error $o(1)$ from $(i,y+Z)$ whenever $\mathbb E R^{2/3}=o(1)$, with $Z$ independent of the pair. Indeed the [entropy price for sign errors (7)](an-entropy-price-for-reducing-the-edge-boundary.md#at-a-maximal-abel-average) would otherwise force an entropy gain of order $D$ along a subsequence. This assertion uses the optimal decision for the given law of the noise. It includes the sum of all the independent digits in (1).

## A simultaneous constraint on every phase

Let $\Pi$ be the spectral probability of $Y$,

~~~math
          \Pi(r)=\frac1{p|Y|}
                    \left|\sum_{y\in Y} e^{2\pi\mathrm i ry/p}\right|^2.
~~~

For each $\tau>0$ put $B_\tau=b_n+C d\tau^{1/3}$. There exists **one** probability $Q$ on the same frequencies with

~~~math
 \boxed{\begin{aligned}
      Q(r)&\le e^{B_\tau}\Pi(r) &&\text{for every }r,
      \\ \mathbb E_Q[1-\cos(2\pi r z/p)]
            &\le\frac{B_\tau}{2\tau d}\frac{\ell(z)^2}{m^2}
                                      &&\text{for every }z .
 \end{aligned}}                                                       \tag{6}
~~~

In particular this increases each spectral weight by at most a subexponential factor in $D$ whenever $\tau\to0$. The bound includes all possible suffix displacements in the [unknown shift problem](recovering-the-sign-of-a-boundary-edge-after-any-suffix-shift.md#one-rule-for-all-shifts).

For any law of $Z$ let $\widehat\mu(r)=\mathbb E\exp(2\pi\mathrm i rZ/p)$. The collision entropy of $U+Z$ is at most its Shannon entropy. By Parseval this gives

~~~math
     \mathbb E_\Pi|\widehat\mu|^2
         =|Y|\sum_y\Pr(U+Z=y)^2
         \ge\exp(H(U)-H(U+Z)).                                       \tag{7}
~~~

Choose arbitrary nonnegative rates $a_z$ with $\sum_z a_z\ell(z)^2\le\tau m^2d$. For every $z$ take a Poisson number of independent jumps, with mean count $a_z$ and each jump equal to $z$ or $-z$ equally likely. Use independence between all sites and let $Z$ be the sum. Choosing shortest torus representatives with opposite signs for opposite jumps, the centered lift has second moment $\sum_z a_z\ell(z)^2$. Thus (2) with center zero bounds the entropy gain by $B_\tau$. The Poisson generating function in (7) gives

~~~math
     \mathbb E_\Pi e^{-F(r)}\ge e^{-B_\tau},\qquad
     F(r)=2\sum_z a_z(1-\cos(2\pi r z/p)).
~~~

The rate vectors with $a_0=0$ form a compact convex polytope, since $\phi$ is injective. Indeed its kernel is a subgroup of the prime cycle and the whole cycle cannot map to zero. Otherwise $e_0$ would differ from an element of $\Lambda$ by an integral vector in $E$, contradicting integer saturation as in the [Lewis construction](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric). More explicitly, $M=\Lambda\cap E$ and its index in $E\cap\mathbb Z^n$ divides $p$ and is below $p$ since $\det M<p$.

On this polytope maximize $\Phi(a)=-\ln\mathbb E_\Pi e^{-F_a}$, where $F_a$ denotes the function above at rates $a$. At a maximum $`a^*`$ set

~~~math
         Q(r)=\Pi(r)\exp(\Phi(a^*)-F_{a^*}(r)).
~~~

Since $`\Phi(a^*)\le B_\tau`$ this gives the claimed pointwise domination. The directional derivative of $\Phi$ from $`a^*`$ toward any admissible $a$ is nonpositive, so

~~~math
     \mathbb E_Q F_a\le\mathbb E_Q F_{a^*}
                 =\Phi(a^*)-D_{\rm KL}(Q\Vert\Pi)\le B_\tau .
~~~

Spending the budget on one displacement at a time proves (6), including zero trivially.

Thus the same noise distribution gives both the sign and phase constraints. In fact let $f$ be the probability mass function of $U+Z$ for the maximizing rates. By (7), $Q$ is its normalized squared Fourier spectrum. In particular

~~~math
       \frac{\sum_y|f(y+z)-f(y)|^2}{2\sum_y f(y)^2}
                      =\mathbb E_Q[1-\cos(2\pi r z/p)] .
~~~

If $\tau\to0$, the entropy gain is $o(D)$, so the sign error under this noise tends to zero as proved above.

## An exceptional set that cannot be exponentially small

Take $\tau=\sqrt{\max_i\omega_i}$ in (6). Then $B_\tau=o(d)$. Since $\ell(x_i)\le\omega_i$,

~~~math
    m^2\mathbb E_Q\sum_i(1-\cos(2\pi r x_i/p))
       \le \frac{B_\tau}{2\tau d}\sum_i\omega_i^2=o(d).
~~~

It follows by Markov's inequality and $`1-\cos(2\pi u)\ge8\|u\|_{\mathbb R/\mathbb Z}^2`$ that for some $\eta_n\to0$,

~~~math
   \boxed{\displaystyle
    \Pi\left\{r:m^2\sum_i\|r x_i/p\|_{\mathbb R/\mathbb Z}^2
                                  \le\eta_n D\right\}\ge e^{-o(D)} .} \tag{8}
~~~

The set in (8) has at least $(p/|Y|)e^{-o(D)}$ distinct elements since $\Pi(r)\le |Y|/p$. This lower bound grows faster than $e^{cD}$ for every fixed $c$, by applying the assumed count ratio with arbitrarily large fixed $c'$ and using $|\lfloor c'm\rfloor A|\le p$.

On this exceptional set at most $\eta_n D$ phases exceed $1/m$ in distance from zero. Yet the [angular law (12)](long-gaps-from-lifts-in-lewis-coordinates.md#counting-phases-outside-a-shrinking-arc) gives an expected number $(1/\pi^2+o(1))D$ under $\Pi$. Thus an exponential lower-tail bound at speed $D$ would suffice. More precisely take $m=\lfloor n/\ln n\rfloor$. It would be enough to prove for some fixed $c>0$, at infinitely many bit lengths and for every eligible input, that either the normalized expectation differs from $1/\pi^2$ by at least $c$, or the probability of seeing at most $cD$ phases beyond $1/m$ is at most $e^{-cD}$. The maximal Abel construction would violate both alternatives if uniform exponential binary growth failed. Establishing this separation remains open.
