# The full Salem posterior and a superexponential entropy bound

For $H>0$ put $r=e^{-H}$ and let $X_0,X_1,\ldots$ be independent fair signs. Write
~~~math
       S_m=\sum_{j=0}^{m-1}r^j X_j,\qquad S=\sum_{j\ge0}r^j X_j,\qquad
       U(S)=\mathbb E[X_0\mid S],\qquad h_S=I(X_0;S).
~~~
All entropies use natural logarithms. There are absolute constants $`c,H_*>0`$ such that, for $`0<H<H_*`$, the error
~~~math
       \varepsilon(H)=e^{-c E_H},\qquad E_H=\frac{(\ln(1/H))^{3/2}}{H}
~~~
has the following properties.

* For every $m\ge1$,
~~~math
 \begin{aligned}
    \sup_y\Pr(S_m=y)&\le e^{-m(H-\varepsilon(H))},
    \\ \sup_y\Pr\big(|S_m-y|\le r^m/\sqrt H\big)
                    &\ll e^{-m(H-\varepsilon(H))}.
 \end{aligned} \tag{1}
~~~
* A positive function $g$ on $[-1/(1-r),1/(1-r)]$, constructed below by Gaussian smoothing and a small correction, gives a predictor $\widetilde U$ satisfying
~~~math
       0\le H-h_S,\qquad
       H-h_S+\tfrac12\mathbb E|U(S)-\widetilde U(S)|^2
                                      \le\varepsilon(H).                \tag{2}
~~~
The joint posterior of the first $m$ signs has an approximation from the same $g$ with expected relative entropy at most $m\varepsilon(H)$.

These estimates hold for **every** real contraction $r$ sufficiently close to one. When $r^{-1}$ is a Salem number, $h_S$ is the entropy rate of the exact algebraic sums, and $U(S)$ is their limiting first-bit prediction. Thus the approximation includes the nonlinear part of the [algebraic predictor](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#a-nonlinear-lower-bound-from-the-linear-projection). The exponent improves the [scalar smoothing estimate](../2026-12-13/multiplicities-at-macroscopic-integer-translates-of-a-fair-salem-sum.md) by a factor of order $(\ln(1/H))^{3/2}$. It gives an upper bound on the entropy defect. The existence of a positive uniform log measure gap remains open.

## The infinite contracting observation

First take any nontorsion algebraic unit $\alpha$. Let $Y_m=\sum_{j<m}X_j\alpha^j$ and take one coordinate for each real contracting conjugate and one complex coordinate for each contracting conjugate pair. On these coordinates put
~~~math
                  \mathcal S_z=\sum_{j\ge0}z^jX_j,\qquad
                  \mathcal S=(\mathcal S_z)_{|z|<1}.
~~~
Counting a complex pair twice, let $u$ be the number of conjugates of modulus one. We have
~~~math
 \begin{aligned}
        0\le \mathsf H(Y_m)-mI(X_0;\mathcal S)
                        &\le u\ln(m+1)+O_\alpha(1),
        \\ \mathbb E[X_0\mid Y_m]&\longrightarrow
                  \mathbb E[X_0\mid\mathcal S]\quad\text{in }L^2.
 \end{aligned} \tag{3}
~~~
Indeed the chain rule gives $I(X_0,\dots,X_{m-1};\mathcal S)=mI(X_0;\mathcal S)$. Given a prefix, subtract its contribution and divide in each coordinate by the corresponding power to obtain a fresh observation of the remaining signs. Also the observation depends on the first $m$ signs only through $Y_m$ and independent tail terms. Hence the entropy difference in (3) equals $\mathsf H(Y_m\mid\mathcal S)$.

For fixed $\mathcal S$ consider the compatible endpoints in their conjugate coordinates, multiplying each coordinate at $z$ by $z^{-m}$. At $|z|<1$ the scaled coordinate is within $1/(1-|z|)$ of $z^{-m}\mathcal S_z$. At $|z|>1$ its absolute value is at most $1/(|z|-1)$, and at $|z|=1$ it is at most $m$. Distinct scaled endpoints are separated by at least one in the maximum of the coordinate moduli, since their difference is the conjugate vector of a nonzero algebraic integer $\alpha^{-m}(Y_m-Y'_m)$. Packing gives $O_\alpha((m+1)^u)$ possible endpoints, proving the entropy inequality.

The fields $\mathcal F_m=\sigma(Y_m,X_m,X_{m+1},\ldots)$ decrease and contain $\sigma(\mathcal S)$. Conditioning the first sign on $\mathcal F_m$ gives the predictor from $Y_m$ by independence. By backwards martingale convergence it converges in $L^2$ to a variable $U_\infty$. With
~~~math
       \psi(v)=\tfrac12\big((1+v)\ln(1+v)+(1-v)\ln(1-v)\big)
~~~
and $0\ln0=0$, the expectation of $\psi$ of the predictor at $m$ is $I(X_0;Y_m)=\mathsf H(Y_m)-\mathsf H(Y_{m-1})$. These increments decrease, hence converge to the entropy rate $I(X_0;\mathcal S)$ just proved. Thus $U_\infty$ and its conditional mean given $\mathcal S$ have the same expectation of the strictly convex function $\psi$. Equality in conditional Jensen gives the second assertion of (3).

For a Salem number $\alpha>1$ the only contracting conjugate is $r=\alpha^{-1}$. The observation is precisely $S$, and conjugation preserves the partition into equal sums at every finite length. Replacing signs by bits amounts to an invertible affine change of each endpoint.

## Uniform cancellation on many frequency intervals

Write $N=\lceil1/H\rceil$ and $K=\lfloor b\sqrt{\ln N}\rfloor$, with a sufficiently small absolute $b>0$. For all sufficiently large $N$,
~~~math
           \left|\frac1N\sum_{j=0}^{N-1}\exp(2iu r^j)\right|
                      \le\frac12\qquad(N\le u\le N^K).                 \tag{4}
~~~
We use the [Vinogradov estimate in Tao, Theorem 2(ii), equations (3) and (6)](https://terrytao.wordpress.com/2015/02/07/254a-notes-5-bounding-exponential-sums-and-the-zeta-function/). For an interval of length at most $N$, $2\le N\ll T\le N^k$, and phases with
~~~math
               |f^{(j)}(x)|=\exp(O(j^2))\,T N^{-j}\quad(j\ge1)
~~~
in the two-sided sense, the normalized exponential sum with phase $2\pi f$ is bounded by $C N^{-c_1/k^2}$. Here $C,c_1>0$ are uniform in $k$ for fixed absolute constants in the hypotheses. In particular the proof there uses a bilinear estimate with a fixed proportion of controlled coefficients and a mean-value bound with loss $\exp(O(\ell^2))$ before taking a $2\ell^2$-th root, with $\ell$ a fixed multiple of the square of the polynomial degree. The size restriction $N\ge\exp(C_1 k^2)$ used in that proof is met by decreasing $b$.

For $f(x)=u e^{-Hx}/\pi$, $T=u$ and $0\le x\le N-1$, the ratio of $|f^{(j)}(x)|$ to $T N^{-j}$ is $e^{-Hx}(NH)^j/\pi$, between $e^{-1}/\pi$ and $2^j/\pi$. Thus the constants are absolute. Use $k=K$ and choose $b$ so that $C\exp(-c_1/b^2)\le1/2$. This proves (4).

Let $\mu$ denote the law of $S$, with characteristic function $\widehat\mu(s)=\prod_{j\ge0}\cos(sr^j)$. Equation (4) implies $\sum_{j<N}\sin^2(u r^j)\ge N/4$. Since $|\cos a|\le e^{-\sin^2(a)/2}$, each such block contributes at most $e^{-N/8}$ in absolute value. For every $|s|\ge N^K$, start at the first $j\ge0$ with $|s|r^j\le N^K$. Its logarithm exceeds $K\ln N-H$. Successive starts spaced $N$ indices apart decrease that logarithm by $NH\le2$. Thus at least a constant times $(\ln N)^{3/2}$ disjoint blocks have starting arguments in $[N,N^K]$. We obtain, for an absolute $c_0>0$,
~~~math
             |\widehat\mu(s)|\le e^{-c_0 E_H}
                                   \qquad (|s|\ge N^K).                 \tag{5}
~~~
The right side is a uniform bound in this range for each $H$. No further decay in $s$ is required.

## A positive function for the transfer operator

Let $f_\sigma$ be the density of $S+\sigma Z$ for an independent standard normal $Z$. Set
~~~math
 \sigma=e^{-c_0 E_H/10},\qquad \delta=e^{-c_0 E_H/8},\qquad
 Tf(x)=\frac{f((x-1)/r)+f((x+1)/r)}{2r}.
~~~
Self-similarity gives $Tf_\sigma=f_{r\sigma}$. Fourier inversion gives
~~~math
            \|Tf_\sigma-f_\sigma\|_\infty
               \ll \sigma^2 N^{3K}+\sigma^{-1}e^{-c_0 E_H}
               \le \delta                                               \tag{6}
~~~
for all sufficiently small $H$, absorbing the absolute implicit constant. Indeed up to frequency $N^K$ the Gaussian multiplier difference is $O(\sigma^2s^2)$, and above it use (5) with Gaussian damping. Here $K\ln N=o(E_H)$.

We will use the local limit
~~~math
       \sup_{y\in\mathbb R}
       \left|\frac{f_\sigma(y/\sqrt H)}{\sqrt H}
                       -\pi^{-1/2}e^{-y^2}\right|=o(1).                 \tag{7}
~~~
At each fixed $t$, the characteristic function at $`\sqrt H\,t`$ tends to $e^{-t^2/4}$ by expanding the log cosines, since $H/(1-r^2)\to1/2$ and $H^2/(1-r^4)\to0$. On $|s|\le1$ the absolute product is at most $e^{-c_2s^2/H}$ by summing the squared arguments. On $1\le |s|\le N^K$ there are $\gg1/H$ arguments in $[1/2,1]$ in absolute value, giving $e^{-c_3/H}$. After the change $`s=\sqrt H\,t`$ this middle range has integral $O(H^{-1/2}N^K e^{-c_3/H})=o(1)$. Above $N^K$ the integral with Gaussian damping is $O(H^{-1/2}\sigma^{-1}e^{-c_0 E_H})=o(1)$. These bounds give convergence in $L^1$ of the rescaled characteristic functions and hence (7).

Put $R=1/(1-r)$ and define
~~~math
       w(x)=e^{-Hx^2/2},\qquad
       g(x)=\mathbf1_{[-R,R]}(x)\big(f_\sigma(x)+\sqrt\delta\,w(x)\big).
~~~
We claim, after decreasing the absolute constant $c$ in $\varepsilon(H)$ if necessary, that
~~~math
                       Tg\le(1+\varepsilon(H))g.                       \tag{8}
~~~
Outside $[-R,R]$ the left side vanishes. Inside this interval we can upper bound it by omitting the truncation. For the untruncated correction,
~~~math
 \begin{aligned}
     \ln(Tw/w)
        &= H-\frac{H}{2r^2}-\frac{H(r^{-2}-1)x^2}{2}
                            +\ln\cosh(Hx/r^2)
        \\ &\le H/2-\frac{H}{2}(r^{-2}-1-Hr^{-4})x^2
         \le H/2-H^2x^2/4,
 \end{aligned}
~~~
using $\ln\cosh z\le z^2/2$ and $r^{-2}-1-Hr^{-4}=H+O(H^2)$. For $|x|\ge3/\sqrt H$ this gives $Tw\le(1-c_4 H)w$. As $R\le2/H$, the bound $w\ge e^{-2/H}$ on $[-R,R]$ gives $`c_4 H\sqrt\delta\,w\ge\delta`$ there for small $H$. This absorbs the error in (6) in the outer region. On $|x|\le3/\sqrt H$ we have $g\gg\sqrt H$ by (7), while $Tg-g\le\delta+O(\sqrt\delta)$. Hence (8) follows, for example with $c=c_0/32$ at all sufficiently small $H$.

## Endpoint probabilities at every finite width

By (7), $`\|g\|_\infty\ll\sqrt H`$ and $g(x)\gg\sqrt H$ on $|x|\le1/\sqrt H$. Positivity and (8) imply
~~~math
       r^{-m}\mathbb E\,g((y-S_m)/r^m)=T^mg(y)
            \le(1+\varepsilon(H))^m g(y).
~~~
This proves the interval estimate of (1). The maximum atom $p_m$ satisfies $p_{jm}\ge p_m^j$ by concatenating $j$ independent maximizing blocks. Apply the interval bound at $jm$, take $j$-th roots, and send $j$ to infinity. This proves the first line of (1) without a prefactor.

The same interval bound for $S$ follows by conditioning on the independent tail. In particular for every $a>0$,
~~~math
          \sup_y\Pr(|S-y|\le a)
                   \ll (a\sqrt H)^{1-\varepsilon(H)/H}.                \tag{9}
~~~
For $a\sqrt H<1$ choose $m=\lfloor H^{-1}\ln(1/(a\sqrt H))\rfloor$, using the trivial bound for $m=0$. For larger $a$ the right side is at least one.

## Posterior probabilities and powers

For every $x\in[-R,R]$ define a sign law and its mean by
~~~math
        Q_g(b\mid x)=\frac{g((x-b)/r)}{2r\,Tg(x)},\qquad
        \widetilde U(x)=\sum_{b=\pm1}b\,Q_g(b\mid x).
~~~
The denominator is positive since the two intervals $\pm1+r[-R,R]$ cover $[-R,R]$ for $r\ge1/2$. For the true sign $X_0$, the new state $(S-X_0)/r$ has the same law as $S$. Thus the actual branch has positive $Q_g$ probability almost surely. The logs of $g$ and $Tg$ are bounded on the interval at each fixed $H$. With $P$ denoting the true posterior, stationarity gives
~~~math
       H-h_S+\mathbb E D\big(P(\cdot\mid S)\,\|\,Q_g(\cdot\mid S)\big)
             =\mathbb E\ln\frac{Tg(S)}{g(S)}
             \le\ln(1+\varepsilon(H)).                                 \tag{10}
~~~
Indeed the expected log ratio of $P(X_0\mid S)$ to $1/2$ is $h_S$, while the corresponding expectation for $Q_g$ is $H+\mathbb E\ln g(S)-\mathbb E\ln Tg(S)$.

For completeness $h_S\le H$ for every $r$. For Gaussian smoothing at any scale $\tau>0$, self-similarity gives
~~~math
     I(X_0;S+\tau Z)
          =H+\mathsf h(f_\tau)-\mathsf h(f_{\tau/r})\le H
~~~
where $\mathsf h$ is differential entropy. The last density is the first convolved with an independent Gaussian, which can only increase differential entropy by conditioning on that added noise. All these entropies are finite since $S$ is bounded. As $\tau\downarrow0$ the posterior mean from the smoothed observation converges in $L^2$ to $U(S)$. Indeed it is the conditional mean of $U(S)$ given $S+\tau Z$. Approximate $U$ in $L^2(\mu)$ by a bounded continuous function and evaluate the approximation at $S+\tau Z$ to see the minimal squared prediction error tends to zero. Continuity of $\psi$ gives the information limit. This proves $h_S\le H$ and (10) now implies (2) by Pinsker.

For a block of $m$ signs, apply $Q_g$ successively, updating the state by $x\mapsto(x-b)/r$. At a true prefix the conditional distribution of the next sign is exactly the one-step true posterior at the updated state. The updated states have law $\mu$ under the true experiment. Hence the expected divergence of the joint posterior from this procedure is $m$ times the one-step expected divergence in (10), as claimed.

For a positive integer $k$, put $S^{(k)}=\sum_{j\ge0}r^{kj} X_{kj}$ and write $U_k,\widetilde U_k$ for the two predictors at $r^k$. Independence of the other residue classes gives
~~~math
         U(S)=\mathbb E[U_k(S^{(k)})\mid S].
~~~
It follows, by conditional $L^2$ contraction and (2), that whenever $`kH<H_*`$,
~~~math
         \mathbb E\left|\widetilde U(S)
             -\mathbb E[\widetilde U_k(S^{(k)})\mid S]\right|^2
                \le4\big(\varepsilon(H)+\varepsilon(kH)\big).           \tag{11}
~~~
For a Salem number all its powers retain the degree, since no other conjugate has the modulus of its unique expanding conjugate. In particular the bounds compare the algebraic predictions at the original number and its powers via (3).

## Variance and the prime transition

Take a Salem number $\alpha=e^H$ and write $h=h_S$ and $v$ for the limiting variance per site of the endpoint information, as in the [variance argument with one group erased](an-exponentially-narrow-first-bit-transition.md#variance-after-erasing-one-group). At an even width $m$, erase either parity. The other parity has $m/2$ sites at ratio $r^2$, up to scaling and conjugation, so its entropy is at least $(m/2)(2H-\varepsilon(2H))$ by (1). Applying the binary variance inequality to the two groups, dividing by $m$ and passing to the limit gives
~~~math
                v\le 4(h-H)+2\varepsilon(2H)
                     \le 2\varepsilon(2H)\le e^{-c_5 E_H}               \tag{12}
~~~
for sufficiently small $H$ and an absolute $c_5>0$.

Consequently, if Salem numbers approach one, for every sufficiently large fixed $L$ a positive proportion of primes have a tested multiplier with
~~~math
       \max_{Ln\le j\le 2Ln}D_j
             >\frac{\exp(c_6 L(\ln L)^{3/2})}{\sqrt n}                  \tag{13}
~~~
for an absolute $c_6>0$, and the same holds for $J_j$. Here $n$, the tested multipliers, and the two coefficients are defined in the [first-bit transition note](an-exponentially-narrow-first-bit-transition.md). Indeed by taking a power of a sufficiently small Salem number we can arrange $0.6(\ln2)/L<H<0.7(\ln2)/L$. Inequality (2) then places $h$ strictly between $(\ln2)/(2L)$ and $(\ln2)/L$. Apply the [coefficient bound (8)](an-exponentially-narrow-first-bit-transition.md#the-size-of-a-coefficient-in-the-transition) with $V=e^{-c_5 E_H}$. Since $E_H\gg L(\ln L)^{3/2}$, the factor $h^{5/2}$ costs only $O(\ln L)$ in the logarithm. The source is fixed before taking the prime limit. Thus (13) is conditional on accumulation at one and makes no assertion that such a Salem sequence exists.
