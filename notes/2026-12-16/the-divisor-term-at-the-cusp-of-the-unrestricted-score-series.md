# The divisor term at the cusp of the unrestricted score series

Let $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$, where $P$ ranges over the minimal polynomials of nontorsion algebraic units, $P^{[m]}$ raises its roots to their $m$th powers with multiplicity, and the norm sums the absolute coefficients. Write $g_m=\ln G_m$ and $h=\inf_P\ln M(P)$. For a weight sequence $a$ use the level-31 Lambert sum
~~~math
 L_a(q)=\sum_{31\nmid m} a_m\,\frac{q^m}{1-q^m},\qquad |q|<1,\quad m\ge1 .
~~~
Two choices of weights have classical interpretations. With $a_m=m$, the series $L_m$ is the nonconstant part of the weight-two form $(31E_2(31z)-E_2(z))/24$, where $q=e^{2\pi iz}$. With $a_m=1$, write $D_{31}=L_1$. Its coefficient at $q^n$ is $d(n)-\mathbf1_{31\mid n}d(n/31)$, where $d$ counts divisors. These are the positive Fourier coefficients of a level-31 real-analytic Eisenstein series at spectral parameter $1/2$, in the Fourier basis with radial factor $\sqrt y K_0(2\pi n y)$ and up to a common normalization. Indeed the completed level-one Eisenstein series at $1/2$ has the coefficients $d(n)$ in this basis. Subtract $31^{-1/2}$ times its dilation $z\mapsto31z$. The holomorphic generating function $D_{31}$ uses the same numbers with radial factor $e^{-2\pi n y}$. [Fourier expansion of the completed Eisenstein series, §6.4](https://nilsmatthes.github.io/MF_ETH.pdf#page=28)

## An unconditional obstruction at a single cusp

For every sufficiently small $t>0$,
~~~math
 \frac{\ln(1/t)}{t}\ll L_g(e^{-t})-hL_m(e^{-t})=o(t^{-2}).
 \tag{1}
~~~
In particular, adding a constant or a rational function of $q$ to the unrestricted $L_g$ cannot give any finite sum of finite-depth weakly holomorphic quasimodular forms of integral weights on finite congruence levels. This includes arbitrary finite mixtures of weights and levels.

For the proof, a degree-$d$ competitor of log measure $H$ has log score in $[mH+d\ln2,mH+2d\ln2]$. Every competitor has $d\ge2$. Thus $g_m-mh\ge2\ln2$, while testing each fixed competitor gives $g_m-mh=o(m)$. Sum the lower bound over $m\le1/t$ with $31\nmid m$, using $1/(e^{tm}-1)\gg1/(tm)$. For the upper bound discard a fixed initial segment at cost $O(1/t)$, bound the remaining weights by $\epsilon m$, and use $\sum m/(e^{tm}-1)=O(t^{-2})$ by integral comparison. Let $\epsilon$ decrease to zero.

At the cusp zero a finite sum of the indicated forms has a finite power expansion in integral powers of $t$, up to exponentially decaying terms, once exponentially growing polar terms have been removed. This follows by transforming to infinity, using one common cusp width and the finite-depth transformation laws. Each growing exponential is multiplied by a finite Laurent polynomial in $t$, so polynomial growth of the sum forces all such coefficients to cancel. Rational functions of $e^{-t}$ have ordinary Laurent expansions there. Subtracting $hL_m$ preserves this property. The upper bound in (1) removes all poles of order at least two, while the lower bound exceeds every constant multiple of $1/t$. [Cusp expansion for finite depth](../2026-12-15/the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md#the-cusp-expansion-excludes-every-finite-depth-after-a-drop) · [Quasimodular transformation laws, §5.3](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=59)

## The second term and the first drop

Put $b_m=2g_m-g_{2m}$. These weights use only the integer minima. The degree-ten benchmark is $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. A first drop means its first strict loss at a dyadic width starting at 64. The arithmetic comparison with that benchmark and the degree census give the following alternatives. [First-drop comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Torus integral and bounds on the constant](../2026-12-15/the-cusp-limit-of-the-dyadic-defect-of-the-score.md#separation-at-the-degree-ten-benchmark)

* If there is no drop, there is a single $C$ with $11\ln2\le C<16\ln2$. At every fixed root of unity $\xi$ of order $k$,
  ~~~math
  t\big(L_b-CD_{31}\big)(\xi e^{-t})
    =\sum_{\substack{k\mid m\\31\nmid m}}\frac{b_m-C}{m}
       +O_k(t^\delta),\qquad t\downarrow0,                         \tag{2}
  ~~~
  for some $\delta>0$. The series on the right converges in increasing order. It vanishes when $31\mid k$. The same statement holds for $L_g-hL_m-CD_{31}$, with $g_m-mh-C$ in the sum.
* After any first drop, $b_m\ge56\ln2$ at every sufficiently large ordinary width. Consequently at the real cusp
  ~~~math
  \liminf_{t\downarrow0}\frac{L_b(e^{-t})}{D_{31}(e^{-t})}
       \ \ge\ 56\ln2 .                                                \tag{3}
  ~~~
  Without a drop the ratio tends to $C$. Thus an independent upper bound strictly below $56\ln2$ along one sequence $t\downarrow0$ would rule out a drop. That upper bound remains open for the unrestricted minima.

Here is the estimate underlying (2). Write $w_j=e^{i\theta_j}$, $1\le j\le4$, for one root from each neutral conjugate pair of the benchmark. In the no-drop case the benchmark realizes the ordinary scores for $m\ge4096$. Its inside and outside roots give exponentially small errors after normalizing by its measure to the $m$th power. With coordinatewise powers on the four-torus, define
~~~math
 f(v)=10\ln2+\ln\left\|\prod_{j=1}^4(X-v_j)(X-\overline v_j)\right\|_1.
~~~
Then $g_m-mh=f(w^m)+O(e^{-c m})$ on the tail, and $b_m=2f(w^m)-f(w^{2m})+O(e^{-c m})$. The coefficient norm is Lipschitz on the compact torus and is at least two. Both observables are therefore Lipschitz. Their common torus mean is $C=\int f$, since squaring preserves Haar measure. The benchmark's four roots are multiplicatively independent modulo torsion. To check this, send any one of them to the real root greater than one by a splitting-field automorphism. Its paired inverse then goes to the inverse real root, so all other selected roots go to the unit circle. Absolute values in a torsion relation force each exponent to vanish. [Benchmark comparison and torus proof](../2026-12-15/the-cusp-limit-of-the-dyadic-defect-of-the-score.md#separation-at-the-degree-ten-benchmark)

For either centered weight $a_m=b_m-C$ or $a_m=g_m-mh-C$, and for every fixed modulus $l$, this gives
~~~math
 \sum_{\substack{m\le X\\m\equiv r\bmod l}}a_m=O_l(X^{1-\delta}).
 \tag{4}
~~~
For a nonzero integral character vector $j$ with $\|j\|_\infty\le R$, the Baker–Wüstholz bound gives $|1-\prod w_i^{l j_i}|\gg_l R^{-A}$ with fixed $A$. Indeed subtract the nearest multiple of $2\pi i$ from the linear form in the four logarithms, using $\log(-1)=i\pi$ for that multiple. The resulting form is nonzero, its integer coefficients are $O(lR)$, and its absolute value is comparable to the distance on the circle. Thus the character sum on the progression is $O_l(R^A)$. Convolution with the product of four Fejér kernels of order $R$ approximates each Lipschitz observable uniformly with error $O(\ln(2R)/R)$, by the first absolute moment of the one-dimensional kernel. The approximant has $O(R^4)$ bounded Fourier coefficients and retains the mean. The error in the unnormalized sum is $O_l(X\ln(2R)/R+R^{A+4})$. Taking $R=\lfloor X^{1/(2A+10)}\rfloor$ proves (4) with one $\delta\in(0,1)$ depending only on the fixed benchmark. [Baker–Wüstholz theorem for fixed algebraic logarithms, §5.2](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2)

For (2), split the indices modulo $\operatorname{lcm}(31,k)$. In a resonant class, $\xi^m=1$. Equation (4) and partial summation give convergence of the corresponding $\sum a_m/m$ and a tail $O_k(X^{-\delta})$. Writing $K(u)=u/(e^u-1)$, the scaled Lambert sum in that class is $\sum (a_m/m)K(tm)$. Its difference from the limit is $O_k(t^\delta)$ by integration against the tails, since $K(0)=1$ and $\int_0^\infty u^{-\delta}|K'(u)|\,du<\infty$. In a nonresonant class, use partial summation on $a_m$ with the kernel $t/(\xi^{-m}e^{tm}-1)$. As a function of $tm$ the denominator's reciprocal has bounded derivative near zero and exponential decay at infinity. The resulting integral is $O_k(t^\delta)$ by (4). This proves (2). Finally $D_{31}(e^{-t})\sim(30/31)t^{-1}\ln(1/t)$ by splitting at $m=1/t$ and summing the harmonic weights. The nonnegative tail comparison for $b_m$ proves (3).

## A positive average at the other level-31 cusps

For a primitive $31$st root $\zeta$, define a quantity entirely in the score variable,
~~~math
 A(t)=-\frac{31t}{30\ln31}\sum_{a=1}^{30} L_b(\zeta^a e^{-t})
     =\frac{31t}{30\ln31}\sum_{31\nmid m} b_m
          \left(\frac1{e^{mt}-1}-\frac{31}{e^{31mt}-1}\right).
 \tag{5}
~~~
The roots-of-unity filter proves the identity, or equivalently one can use just $L_b(e^{-t})-31L_b(e^{-31t})$ for the unnormalized difference on the right. The kernel in parentheses, as a function $J(u)$ of $u=mt$, is positive by strict convexity of the exponential. It has finite value $15$ at zero and decays exponentially. Its integral is $\ln31$, by integrating the derivative of $\ln((1-e^{-u})/(1-e^{-31u}))$. Hence the weights of $b_m$ in (5) sum to $1+O(t)$ by Riemann summation on the 30 progressions. A fixed prefix carries $O(t)$ of the mass. For $0<\alpha<\beta<\infty$, the mass between $\alpha/t$ and $\beta/t$ tends to $\int_\alpha^\beta J(u)\,du/\ln31$. This averaging measure samples widths of order $1/t$.

If the benchmark persists then $A(t)=C+O(t^\delta)$ by (4) and partial summation, using the bounded derivative of $J$ near zero. In fact each individual $tL_b(\zeta^a e^{-t})$ tends to $-C\ln31/31$. For the weights one, integrate each nonresonant kernel along its progression. Its integral at residue $j$ is $-\log(1-\zeta^{aj})$ by the power series continued radially. Conjugate pairs give the real sum $-\ln31$ by $\prod_{j=1}^{30}(1-\zeta^{aj})=31$. The centered weights contribute $O(t^\delta)$ by (2). After a drop, positivity in (5) instead gives $\liminf_{t\downarrow0}A(t)\ge56\ln2$. Thus the same strict inequality test now uses a bounded kernel, with explicit positive weights and with no unknown leading coefficient to subtract.

The same positive kernel also tests a prescribed lower bound $\lambda>0$ on log measure. Replace $g_m$ by $\min(g_m,\lambda m)$ before forming $b_m$ and call the resulting average $A_\lambda(t)$. Clipping preserves $b_m\ge0$ because $g_{2m}\le2g_m$. For $h\ge\lambda$ every clipped weight is $\lambda m$ and the average vanishes. For $h<\lambda$ clipping changes only finitely many ordinary scores, since $g_m/m\to h$. Then $b_m\ge2\ln2$ throughout the tail and $\liminf A_\lambda(t)\ge2\ln2$. If $h=0$, winning degrees tend to infinity by bounded-degree finiteness, so $b_m\to\infty$ and $A_\lambda(t)\to\infty$ for every fixed $\lambda>0$. Thus boundedness along one sequence at one positive cap suffices for a positive gap. An upper bound strictly below $2\ln2$ there would prove the specified bound $h\ge\lambda$ itself.

## The Fourier–Bessel expansion

The approximation also passes to the radial kernel of the genuine spectral Eisenstein series. For $F(q)=\sum_{n\ge1}a_n q^n$ of polynomial coefficient growth, put
~~~math
 {\cal K}F(\xi,t)=\sum_{n\ge1}a_n\xi^n K_0(nt)
                 =\int_1^\infty F(\xi e^{-tu})\,\frac{du}{\sqrt{u^2-1}}.
~~~
The equality is the integral representation of $K_0$ applied to each term, justified by absolute convergence at fixed $t>0$. The usual real Eisenstein expansion pairs the positive and negative frequencies and multiplies by $\sqrt{t/(2\pi)}$, with its constant terms added separately. [Bessel integral, (10.32.8)](https://dlmf.nist.gov/10.32.E8)

If (2) holds with limit $S_k$ then $t{\cal K}(L_b-CD_{31})(\xi,t)=(\pi/2)S_k+O_k(t^\delta)$. In the displayed integral apply (2) for $1\le u\le1/t$, using $\int_1^\infty du/(u\sqrt{u^2-1})=\pi/2$ and $\delta<1$ for the error. The tail $u>1/t$ costs $O_k(t)$ by exponential decay of the positive-index series away from the unit circle. This gives a comparison with the nonconstant Eisenstein wave itself at every fixed rational cusp after choosing the radial basis of its Fourier expansion.

## The double pole in the Dirichlet series

There is a corresponding test directly on the Fourier coefficients. Set
~~~math
 Z(s)=\sum_{n\ge1}\frac{[q^n]L_b}{n^s}
     =\zeta(s)\sum_{31\nmid m}\frac{b_m}{m^s}.
~~~
The equality holds by absolute convergence for $\Re s>2$. At real $s>1$ give either side the extended value $+\infty$ if its positive sum diverges. Positivity follows from $G_{2m}\le 2^{-d}G_m^2$ on testing a degree-$d$ winner and using $\|P^{[2m]}\|_1\le\|P^{[m]}\|_1^2$.

Without a drop, (4) gives a holomorphic $V(s)=\sum_{31\nmid m}(b_m-C)m^{-s}$ on $\Re s>1-\delta$, by partial summation uniformly on compact subsets. Hence
~~~math
 Z(s)=C(1-31^{-s})\zeta(s)^2+\zeta(s)V(s)
~~~
throughout that half-plane by continuation. At $s=1$ it has a double pole with leading coefficient $30C/31$. After a drop, the lower limit of $(s-1)^2 Z(s)$ as $s\downarrow1$, with the stated extended-value convention, is at least $(30/31)56\ln2$, by (3)'s coefficient bound. The Dirichlet test uses actual sums on the real axis. A value assigned after continuation through an intervening singularity need not equal their limit.
