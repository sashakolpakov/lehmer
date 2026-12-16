# Ordinary subset sums at the critical sparse cardinality

Let $n=\lceil\log_2p\rceil$, $f=(\ln n/\ln\ln n)^3$ and $a=9/4$. Choose uniformly an $s$-element subset $I$ of $\{0,\ldots,n-1\}$. Write $E_s(x)=-\ln\max_y\Pr(\sum_{i\in I}x^i=y)$ in $\mathbb F_p$. In particular there are at least $\exp(E_s(x))$ distinct ordinary endpoints using exactly $s$ powers.

At **every sufficiently large prime**, the following conclusions hold for **all** $x$ of order at least $n$ and $1\le s\le n/2$:

* If $sf/n\longrightarrow\infty$, then $E_s(x)\ge(a-o(1))n/f$.
* If $sf/n\longrightarrow\lambda\in(0,\infty)$, then $\liminf f E_s(x)/n\ge \Phi_a(\lambda)>0$, where $\Phi_a$ is the explicit function below.

The conclusions refer to every sequence with the indicated limits. Complementation gives the same claims for subsets of size $n-s$. The first coefficient at orders above $2n^2$ was already known at all primes. Here the critical-cardinality formula retains the actual Gaussian theta quotient and permits the full order range at every prime. [Earlier all-prime prescribed-block theorem](../2026-12-13/how-the-sparser-symbol-in-each-prescribed-block-controls-ordinary-prime-sums.md)

Set $D_z=\sum_{k\in\mathbb Z}\exp(-k^2/(2z^2))$ for $z>0$. Then

~~~math
 \begin{split}
 B_a(v,u)&=\frac1u\ln\frac{D_\sigma}{D_{\sigma e^{-au}}},
       \qquad \sigma^2=\frac{4vu}{\pi^2},\\
 \Phi_a(\lambda)&=\sup_{v,u>0}
       \left\{B_a(v,u)-v+\lambda-\lambda\ln(\lambda/v)\right\}.
 \end{split}
~~~

For positivity take $v=\lambda$ and any $u>0$. In particular $\Phi_a(\lambda)\gg_a\lambda$ for $0<\lambda\le1$ by taking $u=1/\lambda$. One has $\Phi_a(\lambda)\to a$ as $\lambda\to\infty$. The nonnegative tilt cost and Poisson summation give $\Phi_a\le a$, and using $v=\lambda,u=1$ gives the limiting lower bound. Equality in this lower estimate at critical cardinality is open.

For example, at $s\sim n/f$ the result gives $E_s>(5/8)s$ eventually. Set $v=2$, $u=1/2$ at $\lambda=1$. Poisson summation gives $D_{2/\pi}\ge\sqrt{8/\pi}$, and the denominator of the ratio is at most $1+2/(e^{10}-1)$ since $\pi^2e^{9/4}/8>10$ and $k^2\ge k$ for positive $k$. Hence $\Phi_{9/4}(1)\ge\ln(16/\pi)-1-4/(e^{10}-1)>5/8$.

## Either the sparse layer already spreads or all its fibers lift

Let $b$ be the maximum number of positions with distinct binary subset sums, and let $B=2n/b$. At every $x$ and every $1\le s\le n/2$ there are two finite estimates
~~~math
  E_s(x)\ge\frac{s}{2}\ln\frac{b}{2e s},\qquad
  E_s(x)\ge c\min(s,b)-O(\ln n).                                      \tag{1}
~~~
For the first, choose one dissociated set of $b$ positions. Its $2n-1$ translates by exponents $1-n,\ldots,n-1$, clipped to the $n$ original positions, each remain dissociated because translation scales all power values by an invertible scalar. Include one empty mask so there are $2n$ masks. Every position occurs exactly $b$ times in the family.

For $0<z<1$, Fourier extraction for the endpoint and the prescribed weight bounds the maximum number of representations by
~~~math
      z^{-s}\left(\frac{(1+z)^B+(1-z)^B}{2}\right)^{n/B}
      \le z^{-s}\exp(nBz^2/2).
~~~
Indeed apply Hölder over the masks with exponent $2n$, after distributing each site's factor equally to its $b$ masks. On each mask the $B$th power of each factor $|1+z\exp(2\pi i u)|$ is bounded by the chord of $(1+z^2+2zv)^{B/2}$ at $v=\cos(2\pi u)$, by convexity since $B\ge2$. In the product of these affine chords all nonconstant terms integrate to zero: the frequencies are the distinct dissociated powers with signs, even when a common angle for the weight is added at every site. Summing the mask sizes gives $nb$. The last inequality follows from $(1\pm z)^B\le e^{\pm Bz}$ and $\cosh u\le e^{u^2/2}$. Set $z=\sqrt{s/(nB)}$ and divide by $\binom ns\ge(n/s)^s$.

For the second estimate use independent Bernoulli bits with $q=s/n$ and put $\theta=\min(q(1-q),1/B)$. Each Fourier factor has modulus at most $\exp[-\theta(1-\cos(2\pi u))]$. The chord for the exponential on each mask bounds its cosine exponential moment by the corresponding power of $\cosh(B\theta)$. Hölder therefore gives an integrated modulus at most $\exp[-n\theta+(n/B)\ln\cosh(B\theta)]\le e^{-n\theta/2}$. Conditioning at the mean costs $O(\ln n)$ in log probability. This proves (1). [Clipped translates and the cosine moment](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md) · [Previous sparse-layer estimates](../2026-12-13/how-the-sparser-symbol-in-each-prescribed-block-controls-ordinary-prime-sums.md)

On a sequence with $bf/n\to\infty$, either inequality of the theorem holds with $fE_s/n\to\infty$: use the first inequality in (1) at critical cardinality and the second at supercritical cardinality. Thus it suffices, by passage to subsequences, to consider $b=O(n/f)$.

Every power is a signed sum of members of the chosen maximal dissociated mask. Otherwise adjoining that power would preserve dissociation. The coefficients of the sum of any subset in this spanning description lie in $[-n,n]$, giving $g=n^{-1}\ln|S_n(x)|\le b\ln(2n+1)/n=O(\ln n/f)$. Here $S_n$ uses every ordinary subset size. The all-prime small-support inverse at order at least $n$ supplies a marked nontorsion unit polynomial $P$ of degree at most $n$ dividing all signed modular collisions of weight at most $\exp(c/g)$, with absolute $c>0$. Since $f/(\ln n)^2\to\infty$, eventually $\exp(c/g)>n$. Consequently every equality of binary words holds at $x$ exactly when it holds at a root of $P$ in characteristic zero. In particular each individual fiber on the prescribed cardinality is preserved. [All-prime inverse and common factor, following (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## The native theta quotient with a free choice of bias

Put $H=\ln M(P)$. Uniformly for all these degrees $H\ge(a-o(1))/f$ by Louboutin, with bounded degrees treated by finiteness. On the dual of the additive group $\mathbb Z[\alpha]$ of a root $\alpha$ of $P$, independent Bernoulli digits of parameter $q$ have Fourier modulus at most $\exp[-8q(1-q)\sum_{i<n}\|\chi(\alpha^i)\|^2]$, with distance measured in turns. The native finite Gaussian inequality gives an upper bound $\exp(-n\gamma)$ for its integral, where for any positive integer $r$,

~~~math
      \gamma=\frac1r\ln\frac{D_\sigma}{D_{\sigma e^{-rH}}},
             \qquad \sigma^2=4rq(1-q)/\pi^2 .
~~~

This exponent is increasing in $H$. Fourier inversion bounds each atom by the integral. Conditioning on total weight $s$ costs the reciprocal of $\binom ns q^s(1-q)^{n-s}$, and yields exactly uniform sampling on the desired slice. [Native finite Gaussian inequality, equation (3)](../../research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md#fourier-contraction-just-after-the-native-saturation-time) · [Louboutin's constant as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

At critical cardinality fix $v,u>0$ independently of $p$ and use $q=v/f$ and $r=\lceil uf\rceil$. Stirling's formula bounds the negative log of the conditioning probability by $nD_{\rm KL}(s/n\Vert q)+O(\ln n)$ for the Bernoulli relative entropy. After multiplication by $f/n$ this tends to $v-\lambda+\lambda\ln(\lambda/v)$. The Gaussian ratio yields $\liminf f\gamma\ge B_a(v,u)$ by continuity and the height lower bound. Taking the supremum proves the asserted function. In the supercritical case instead take $r=\lceil f\rceil$ and $q=s/n$, so the conditioning costs $O(\ln n)$. Here $\sigma^2\to\infty$. In the denominator replace $H$ by its lower proxy $(a-o(1))/f$ before using $D_z\sim\sqrt{2\pi}z$ from Poisson summation. This gives $f\gamma\ge a-o(1)$.

## Full coverage with the cardinality prescribed

Write $Q=\ln p$, $D(Q)=(\ln Q/\ln\ln Q)^3$. Fix $0<\eta<1/2$. Outside $X^{o(1)}$ primes per dyad, all orders at least $n$ admit the following uniform conclusion at the longer width $m=(4/9+o(1))QD(Q)$. Every integer weight $\eta m\le w\le(1-\eta)m$ yields the relative pointwise bound

~~~math
       \max_z\left|p\Pr\!\left(\sum_{j\in I}x^j=z\,\middle|\, |I|=w\right)-1\right|
                 \le Q^{-1}
~~~

for a uniform $w$-subset of the $m$ positions. More generally, start with independent Bernoulli bits of biases in $[\eta,1-\eta]$. Prescribe a tuple $\sum_{j<m}\epsilon_j P_i(j)$ for any finite list of integer-valued polynomials of degree below a fixed $h$. The same bound holds if the specified tuple has probability at least $Q^{-C}$, for any fixed $C$. The estimates are uniform over coefficients, values and admissible biases.

Indeed Fourier inversion for the tuple adds a real polynomial $P(j)$ of degree below $h$ to each Fourier phase $\xi x^j/p$. Its $h$th forward difference vanishes. For $v_j=\xi x^j/p+P(j)$ in $\mathbb R/\mathbb Z$, the triangle inequality and the binomial coefficients of the difference operator give

~~~math
      \sum_{j<m-h}\|\xi(x-1)^h x^j/p\|^2\le 4^h\sum_{j<m}\|v_j\|^2.
~~~

Apply Cauchy–Schwarz with the binomial weights to each difference and sum over starting positions. Consequently the nonzero-frequency Fourier moduli are bounded by $\exp[-c_\eta4^{-h}\sum_{j<m-h}\|\xi(x-1)^h x^j/p\|^2]$. The multiplier $(x-1)^h$ permutes the nonzero frequencies. The interlacing proof bounds the sum of these Gaussian majorants by $Q^{-C-1}$ for any fixed $C$ at the same leading width: at stable prefixes the required number of intact classes is a constant times $\ln(2tQ^{C+1})$, and the full-period estimate already permits every fixed accuracy power. Increasing the width by $h$ absorbs the endpoints. Integrate over the tuple phases, subtract the zero-frequency term, then divide by the stipulated event probability. For the exact weight choose the common bias $w/m$. The binomial mass at its mean is $\gg m^{-1/2}\ge Q^{-1}$ for large $p$. [Interlacing and Gaussian estimates](interlacing-powers-for-pointwise-mixing-of-ordinary-binary-sums.md) · [Periodic orders](pointwise-binary-mixing-at-small-totient-orders.md)
