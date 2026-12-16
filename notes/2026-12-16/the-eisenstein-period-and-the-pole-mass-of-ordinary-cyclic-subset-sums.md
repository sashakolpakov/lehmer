# The Eisenstein period and the pole mass of ordinary cyclic subset sums

Let $Y_m$ count the distinct subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$, with $x\ne0$. Fix $0<\delta<1$, write $Q=\log p$, $n=\lceil\log_2p\rceil$, $a=\delta Q$, and let $w$ be the first index with $Y_w\ge p^\delta$. The Lambert series built from $\min(\log Y_m,a)$ has an explicit Eisenstein component and a rational correction. The correction has a pole at every primitive root of order less than $w$. The total squared pole mass at orders above $n$ gives a criterion for exponential growth that allows an unbounded number of poles.

## The Eisenstein component and the rational correction

Set $c_m=(a-\log Y_m)_+$, $q=e^{2\pi iz}$ and $d(j)=\sum_{m\mid j}1$. Directly grouping the powers of $q$ gives

~~~math
 \begin{aligned}
 L(z)&=\sum_{m\ge1}\min(\log Y_m,a)\frac{q^m}{1-q^m}
        =aD(z)-R(q),\\
 D(z)&=\sum_{j\ge1}d(j)q^j,\qquad
 R(q)=\sum_{m<w}c_m\frac{q^m}{1-q^m}.                                  \tag{1}
 \end{aligned}
~~~

Every addition of a nonzero power increases the support by at least one until it is the whole field. Indeed equality in $|A+\{0,u\}|\ge|A|$ makes $A$ invariant by the generator $u$ of the additive group. Hence $w$ is finite, and the $c_m$ are strictly positive exactly for $1\le m<w$. The decomposition also holds at $\delta=1$, which uses the full uncapped counts. On the Dirichlet-series side (1) gives

~~~math
 \sum_{j\ge1}\frac{[q^j]L}{j^s}
     =a\zeta(s)^2-\zeta(s)P(s),\qquad P(s)=\sum_{m<w}c_m m^{-s}.
~~~

Thus the coefficient of $(s-1)^{-1}$ is $2\gamma a-P(1)$, where $\gamma$ is Euler's constant. The coefficients $d(j)$ occur with the $K_0$ Bessel kernel in the **completed** weight-zero level-one Eisenstein series at spectral parameter $1/2$. The holomorphic series $D$ has a classical period: Bettin and Conrey prove that $D(z)-z^{-1}D(-1/z)$ continues holomorphically across the positive real axis. [Zagier, Fourier expansion (14)](https://people.mpim-bonn.mpg.de/zagier/files/scanned/EisensteinRiemannZeta/fulltext.pdf#page=4) · [Bettin and Conrey, Theorem 1 and equation (6)](https://arxiv.org/pdf/1111.0931#page=6)

For any primitive $h$th root $\xi$ define

~~~math
 r_h=\lim_{\rho\uparrow1}(1-\rho)R(\rho\xi)
     =\sum_{h\mid m}\frac{c_m}{m}.                                      \tag{2}
~~~

Every pole is simple, and positivity gives $r_h>0$ exactly for $h<w$. Thus the reduced denominator of $R$ over the reals, up to a scalar, is $\prod_{h<w}\Phi_h(q)$. In particular its degree is $\sum_{h<w}\varphi(h)$. There is also a direct readout on the positive real axis of the modular parameter. At a reduced rational $u/v>0$ the meromorphic continuation of $L(z)-z^{-1}L(-1/z)$ has residue

~~~math
                \frac{r_v-(u/v)r_u}{2\pi i}.
~~~

Indeed $R(e^{2\pi iz})$ has residue $-r_v/(2\pi i)$ at $u/v$; composition with $-1/z$ introduces the derivative $1/z^2$. The Eisenstein period is holomorphic there. Once $u\ge w$, the period has a pole at $u/v$ exactly when $v<w$. If $w>1$, the largest denominator of such poles is $w-1$. The three-term period relation itself holds for every periodic input $L$ by substituting in $L(z)-z^{-1}L(-1/z)$ and using $L(z+1)=L(z)$.

## The pole mass from large denominators

Set $g=(\log Y_n)/n$ and define

~~~math
                 E=\sum_{h>n}\varphi(h) r_h^2 .                             \tag{3}
~~~

This is also a regularized boundary integral. Subtract from $R$ the terms $r_h/(1-q/\xi)$ for all primitive $\xi$ of orders $h\le n$, and call the difference $R_>$. Then

~~~math
 E=\lim_{\rho\uparrow1}\frac{1-\rho^2}{2\pi}
                  \int_0^{2\pi}|R_>(\rho e^{i\theta})|^2\,d\theta .
~~~

For each fixed input the partial fraction expansion has a constant polynomial part. The normalized squared norm of each remaining pole kernel is one. Cross terms for distinct roots vanish in the limit by the geometric series, as do all terms involving the constant. The limit is taken for each fixed $p,x$ before varying the inputs.

At **every** sequence of multipliers with $g\to0$ and at each fixed $\delta$,

~~~math
           \liminf\frac{E}{a^2\log^3(1/g)}\ \ge\ \frac{2}{\pi^2}.            \tag{4}
~~~

To see the constant, first use the model $c_m=A(1-m/T)_+$ with $T>n$. In (2) its mass at $h<T$ is $(A/h)(H_j-jh/T)$, where $j=\lfloor T/h\rfloor$ and $H_j=\sum_{k=1}^j1/k$. The bracket equals $\log(T/h)+O(1)$ uniformly. The elementary estimate $\sum_{h\le t}\varphi(h)/h^2=(6/\pi^2)\log t+O(1)$ follows from $\varphi(h)/h=\sum_{d\mid h}\mu(d)/d$ by harmonic summation. Partial summation therefore gives the model energy

~~~math
 A^2\left(\frac{2}{\pi^2}\log^3(T/n)
                      +O\big((1+\log(T/n))^2\big)\right).                \tag{5}
~~~

For the lower bound, cut an ordinary word into blocks of length at most $n$. Then $\log Y_m\le\lceil m/n\rceil ng\le (m+n)g$. Use the model as a coefficientwise lower bound with $A=a-ng$ and $T=A/g$. Along $g\to0$, $A/a\to1$ and $\log(T/n)=\log(1/g)+O_\delta(1)$. All terms in (2) are nonnegative, proving (4).

Consequently, for any specified family of prime-field multipliers, a uniform positive lower bound on $g$ is **equivalent** to $E=O_\delta(a^2)$ for some fixed $\delta>0$. A bounded energy rules out every sequence with $g\to0$ by (4). Conversely, given a positive lower bound on $g$, choose $\delta$ small enough that $Y_n\ge p^\delta$ uniformly. Then $w\le n$ and $E=0$. The upper bound on (3) for every required high-order multiplier is open.

The constant in (4) is attained asymptotically along any sequence with $g\to0$ and $w/n\le g^{-1+o(1)}$. Indeed (2) gives $r_h\le(a/h)H_{\lfloor w/h\rfloor}$ for $h<w$. The same partial summation as in (5) gives the matching upper leading coefficient. In particular, the short-collision theorem gives precisely this conclusion along its sequences with marked log measure tending to zero, since there $w\sim a/g$. This is a conditional asymptotic along such sequences; the existence of units of arbitrarily small positive log measure is open. [Short-collision rate and protected widths](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md)

There is an unconditional upper bound at **every** high-order multiplier. For $\operatorname{ord}_p(x)>\sqrt p$ and $0<\delta\le1/2$, uniformly as $p\to\infty$,

~~~math
        \frac{E}{a^2}\le\left(\frac{54}{\pi^2}+o(1)\right)
                                     (\log\log\log p)^3 .                \tag{6}
~~~

Indeed the palindromic subset of the ordinary words already exceeds $\sqrt p$ at some width $O(Q(\log Q)^3/(\log\log Q)^{5/2})$. Its totient hypothesis holds since $\varphi(r)\ge\sqrt{r/2}$ for $r=\operatorname{ord}_p(x)>\sqrt p$. Thus $\log^+(w/n)\le(3+o(1))\log\log Q$. Use the preceding bound by $H_{\lfloor w/h\rfloor}/h$ on $r_h/a$ and sum as in (5). Reducing the right side of (6) to a constant would suffice on the high-order family. [All-prime width for the square-root threshold](a-uniform-width-for-realizing-every-slope-with-palindromic-binary-sums.md)

One can restrict this last target further. Prescribe any integer $B=B(p)\to\infty$ with $B\le\lfloor\log_2 n\rfloor$ and keep only the high-order marks with $Y_B\le e^{B/8}$. At every such mark and each fixed $0<\delta\le1/2$,

~~~math
          E/a^2\le (54/\pi^2+o(1))(\log\log B)^3 .
~~~

Indeed this prefix has a collision, and the short-collision width bound under precisely this support hypothesis gives $w/Q\ll_\delta(\log B/\log\log B)^3$. Apply the same summation. A constant upper bound on this restricted family on a density-one set of primes would imply a positive uniform Mahler gap. Otherwise fix units of arbitrarily small positive log measure $H<1/8$ before letting the prime grow. For each fixed source of degree $d$, the native binary count through width $j$ is at most $(6j)^d e^{jH}$, so all its sufficiently large scalar reductions pass the prefix test and have $g\le H+o(1)$. Each sufficiently small fixed source has scalar reductions of order greater than $\sqrt p$ on a positive proportion of primes, by the prime-ideal and norm estimate in the cited order reduction. Choosing successively smaller fixed sources gives a sequence on the retained primes with $g\to0$, contradicting (4). The proved bound still depends on the growing $B$. [Prefix estimate](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-first-reaching-width-and-the-cubic-valuation) · [High-order scalar reductions](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval)

## What holds on average at every prime

For any fixed $0<\delta<1$, uniformly at each prime,

~~~math
    \frac1{p-1}\sum_{x\in\mathbb F_p^\times}\frac{E(p,x)}{a^2}
                \ll_\delta p^{\delta-1}(1+\log p)^4 .
~~~

In fact all but at most $(n+1)p^\delta$ multipliers have $E=0$. Draw two independent fair binary words of width $n$. Equal words occur with probability $2^{-n}$; otherwise their nonzero difference polynomial has at most $n-1$ roots. Thus the sum of the modular collision probabilities over $x$ is at most $(p-1)2^{-n}+n-1\le n+1$. Each mark with $Y_n<p^\delta$ contributes more than $p^{-\delta}$ by Cauchy–Schwarz. At every other mark $w\le n$. At the exceptional marks $w\le p$ and $r_h\le(a/h)(1+\log(p/h))$ for $h\le p$, so $E/a^2\ll(1+\log p)^3$. Multiplying the two estimates gives the stated mean. This average permits exceptional high-order multipliers.

## The residue at one

Writing $w_t$ for the first width reaching $p^t$, integration of the positive deficits gives $P(1)=Q\int_0^\delta H_{w_t-1}\,dt$, with $H_0=0$. Thus the residue deficit measures the logarithms of the reaching widths over an interval of thresholds. For any family a positive uniform growth rate is equivalently the bound $P(1)/a\le\log n+O_\delta(1)$ for some fixed $\delta>0$. In the forward direction take $w_\delta\le n$. Conversely, $w_t\ge tQ/\log 2$ and $H_{j-1}\ge\log j$ for $j\ge1$. Integrating this lower bound for $0<t<\delta/2$, and $\log w_{\delta/2}$ on the remaining half, gives $w_{\delta/2}=O_\delta(n)$ under the stated bound. Subadditivity of $\log Y_m$ gives a uniform positive rate at $n$.

In the short-collision regime of the cited theorem there is a more precise evaluation. With $B\le\lfloor\log_2 n\rfloor$ the collision width, let $d<B$ and $H$ be the degree and log measure of its marked unit $\alpha$. Along $H\to0$, for each fixed $C>0$,

~~~math
        \frac{P(1)}a=\log(a/g)+\gamma-1+o_{\delta,C}(e^{-C/g}).
~~~

Indeed let $b=\lim_{j\to\infty}\log Y_j(\alpha)/j$ and fix $\delta<\delta'<1$. Every width up to $K=\lfloor\delta'Q/H\rfloor$ is protected by the norm bound, $b\sim H$, and $Y_K>p^\delta$ eventually. The finite carry bound gives $0\le\log Y_j(\alpha)-jb\le d\log(6j)$. Comparing the positive parts up to $K$ therefore changes $P(1)/a$ by $O(d\log^2(6K)/a)$, and both positive parts vanish beyond $K$. At $T=a/b$, the model gives $H_{\lfloor T\rfloor}-\lfloor T\rfloor/T=\log T+\gamma-1+O(1/T)$. Since $n$ is also protected, replacing $b$ by $g$ in the logarithm costs $O(d\log(6n)/(nb))$. The short-collision degree bound gives $1/H\ll(\log(3B))^3$ and $n\ge2^B$; all three errors are $o(e^{-C/g})$ for every fixed $C$. [Finite carry bound, equation (2)](../../research/lehmer-mahler-measure/finite-block-tests-for-the-degree-average.md#an-explicit-error-for-each-degree)

## Which coefficients admit a scalar Maass completion

If some $c_m>0$, the full coefficients $A(j)=a d(j)-\sum_{m\mid j}c_m$ cannot be the positive $K_0$ Fourier coefficients, in the $\sqrt y K_0(2\pi j y)$ normalization, of a moderate-growth weight-zero Maass eigenfunction of eigenvalue $1/4$ on any $\Gamma_1(N)$. To see this, choose $M$ divisible by every index with $c_m>0$ and a prime $\ell\equiv1\pmod N$ coprime to $M$. Then $A(M\ell^k)=a d(M)(k+1)-\sum_m c_m$ for all $k\ge0$.

On the space of such eigenfunctions let $H$ be the normalized good-prime Hecke operator at $\ell$ and let $\lambda$ extract the coefficient at $M$. The space is finite dimensional: recording the two possible constant-term coefficients at each cusp has a finite-dimensional cusp eigenspace as kernel. The good-prime formula $a_j(Hf)=a_{\ell j}(f)+a_{j/\ell}(f)$, with zero at a noninteger index, follows by summing the $\ell+1$ branches on the Fourier expansion. The congruence on $\ell$ removes the diamond operator. Since $\ell\nmid M$, its recursion gives $V(T)=\sum_{k\ge0}a_{M\ell^k}(f)T^k=\lambda((I-TH+T^2I)^{-1}f)$. Thus $V$ is rational and $V(1/T)=T^2V(T)$. The proposed coefficients give instead $V(T)=a d(M)/(1-T)^2-(\sum_m c_m)/(1-T)$, which satisfies that identity only when $\sum_m c_m=0$. This obstruction allows arbitrary negative Fourier coefficients. The positive-real-axis period in (1) still has the explicit meromorphic continuation proved above.
