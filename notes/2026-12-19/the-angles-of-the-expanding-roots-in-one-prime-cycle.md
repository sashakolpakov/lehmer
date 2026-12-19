# The angles of the expanding roots in one prime cycle

The [one-dimensional normal limit](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#a-fourier-consequence-in-the-same-field) has a joint version on the orbit under multiplication by $y$. Its covariance recovers the angular distribution of the roots off the unit circle, weighted by their radial contributions. This also gives a uniform estimate for translations by polynomials with a growing number of terms. The estimate uses a single probability law on the original prime field.

## The correlation and the angular measure

Assume failure of uniform growth. Use exactly the graph $E=C_M$ and stationary law $\pi$ in the [Gaussian test](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit). Its weights for the three moves $z\mapsto yz+c$ are $1/4,1/2,1/4$ before the Perron change of measure. Write $h$ for minus the log Perron root. We have $h\to0$, $H/h\to1$ for $H=\ln M(\beta)$ of the unit lifting $y$, and $\ln |E|\ll nh/j$ at bit length $n=2^j$.

Take $f=\sqrt\pi$ extended by zero, and set

~~~math
  C(a)=\sum_{z\in\mathbb F_p} f(z)f(z+a),\qquad
  \mu=\frac1{2H}\sum_{\sigma}
     |\ln|\sigma\beta||\,\delta_{\sigma\beta/|\sigma\beta|},\qquad
  m_k=\int z^k\,d\mu(z).
~~~

The measure on the unit circle has mass one by the unit condition. Its moments are real and even by conjugation. For a reciprocal unit the contracting and expanding contributions are identical after summation, so one may just use the expanding roots with denominator $H$.

**Theorem.** For any fixed $R>0$ and integers $L\ge0$ with $Lh\to0$, uniformly over integral Laurent polynomials $P=\sum_{|i|\le L} b_i X^i$ with $\sqrt h\sum_i |b_i|\le R$,

~~~math
  \boxed{\displaystyle
         C(P(y))=
         \exp\left(-h\int |P(z)|^2\,d\mu(z)\right)+o(1).}             \tag{1}
~~~

The uniformity permits the exponents to be chosen after inspecting the graph. For instance if $k=o(1/h)$ and $q$ is the nearest integer to $1/\sqrt h$, then

~~~math
    C(q(1+y^k))=e^{-2-2m_k}+o(1),\qquad
    C(q(1-y^k))=e^{-2+2m_k}+o(1).
~~~

In particular the product tends to $e^{-4}$ with no angular parameter. In the case of a Salem unit with positive real expanding root one would have $C(P(y))=e^{-hP(1)^2}+o(1)$ on the entire range in (1).

## An approximate symmetry under multiplication

Write $q_0,q_0^-$ for the probabilities of zero in the forward and reverse chain. The [transition estimates (4)](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#the-two-moment-estimates) give $`\|q_0-1/2\|_{L^2(\pi)},\|q_0^--1/2\|_{L^2(\pi)}\ll h`$. Since

~~~math
                    \pi(x)q_0(x)=\pi(yx)q_0^-(yx),
~~~

taking square roots and comparing both sides to $f/\sqrt2$ in their own coordinates gives

~~~math
           \|f(y\,\cdot)-f\|_2\ll h,\qquad
           \|f(y^i\,\cdot)-f\|_2\ll |i|h .                           \tag{2}
~~~

Here $`\|\cdot\|_2`$ uses counting measure. Use $|\sqrt q-1/\sqrt2|\le\sqrt2|q-1/2|$ and that multiplication permutes the field. In particular shifts of the exponents by at most $L$ cost $o(1)$ in total variation for the associated probabilities.

## The additive part of the bias

Use $w_+$ and $w_-$ for the [two filter observables](the-transition-law-on-a-finite-graph-of-carries.md#an-additive-observable-of-the-current-state), at $\beta$ and $\beta^{-1}$, respectively. For $x\in\mathbb Z[\beta]$ put

~~~math
       A_i(x)=\frac{w_+(\beta^{-1-i}x)+w_-(\beta^{1-i}x)}{\sqrt h}.
~~~

Write $\widetilde x$ for the canonical lift of a vertex $x\in E$ from the [finite graph](the-perron-root-on-the-states-of-returning-words.md#the-size-and-the-lifting-of-the-graph). On the field write $D_i(x)=A_i(\widetilde x)$ on $E$ and zero elsewhere. The sign in the sum comes from using the state $-\beta X$ for the reverse process and subtracting its bias.

For $x$ drawn from $\pi$,

~~~math
              D_i(x)=U(y^{-i}x)-V(y^{-i}x)+o_{\Pr}(1)
                     \qquad (|i|\le L) .                             \tag{3}
~~~

Here $U,V$ are the [two scaled biases](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit), extended arbitrarily off the support of the zero-digit law. The error is uniform for each choice of $i$. Indeed the law of $y^{-i}x$ is within $o(1)$ in total variation of $\pi$, hence also of the zero-digit law. The additive approximation in [the transition theorem (2)](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set) has mean square $o(h)$ before rescaling in either direction. The identity of lifts whenever the indicated vertices belong to the graph follows by the norm test. In fact all the equalities below involving boundedly many shifts of vertices by $O(L)$ powers and integer coefficients $O(1/\sqrt h)$ lift whenever both sides are vertices. Clear negative exponents. The log norm bound for a nonzero difference is at most

~~~math
     (M+O(L)+O(1))H+d\ln\big(C_0(M+1)/\sqrt h\big)<\ln p .
~~~

Here $C_0$ is a sufficiently large fixed constant, $M=\lfloor n/(8\rho)\rfloor$, $H\sim\rho=\ln|B_n|/n$, $d\ln n=o(n)$ and $1/h$ is at most a fixed power of $j$.


### Evaluating the observable on a short power

We need the following precise normalization for $|k|\le2L$,

~~~math
   w_+(\beta^{k-1})+w_-(\beta^{k+1})
            = -4H m_k+O((1+|k|)H^2).                                \tag{4}
~~~

To see it, let $B$ be the Blaschke product for $\beta$ and let $b_0=e^{-H}$. For each expanding conjugate write $(\sigma\beta)^{-1}=a=e^{-r-i\theta}$ with $r>0$. We have $\sum r=H$. Write $1-b_0 B(z)=\sum_a d_a/(1-a z)$ as in the filter proof. Then $w_+(\beta^{k-1})=-\sum_a d_a a^{-k}$. At $k=0$ this is $-(1-e^{-2H})$. At $k<0$ it is minus the coefficient of $z^{-k}$ in $1-b_0 B(z)$. At $k>0$ it is the coefficient of $z^k$ in $1-b_0 B(1/z)=1-b_0/B(z)$ expanded at zero.

For $1\le s\le2L$, the coefficient of $z^s$ in $\ln(B(z)/b_0)$ is

~~~math
           -\sum_a\frac{a^{-s}-\bar a^s}{s}
              =-2\sum_a r\cos(s\theta)+O(s^2 H^3).
~~~

This follows by expanding the factors at zero, using $sH=o(1)$ and pairing conjugates. Exponentiating the log series or its negative adds an error $O(sH^2)$ beyond the linear contribution. Indeed the coefficients through $s$ are $O(H)$ in absolute value, so the terms of order $b\ge2$ are bounded by $(CH)^b\binom{s-1}{b-1}/b!$ before summing. This gives $w_+(\beta^{k-1})=-2\sum_a r\cos(k\theta)+O((1+|k|)H^2)$. The second functional is the same calculation at $\beta^{-1}$ and exponent parameter $-k$. It contributes the contracting conjugates, proving (4).

## Composing a fixed number of translations

For $|i|\le L$ and an integer $b$ with $b\sqrt h\to t$ finite, write $a=b y^i$ in the prime field. We claim that for $x$ of law $\pi$,

~~~math
       \ln\frac{\pi(x+a)}{\pi(x)}
                    =2t D_i(x)-4t^2+o_{\Pr}(1).                       \tag{5}
~~~

All log ratios in this proof are used on events of probability tending to one where the endpoints have positive mass. Also a translate of $x$ by either sign of $a$ lies with probability tending to one in any sequence of sets with $\pi$-probability tending to one.

Here are the details for the change of law. In the coordinate $z=y^{-i}x$ the mass function $\omega(z)=\pi(y^i z)$ differs by $o(1)$ in total variation from the zero-digit law $m$ by (2). Under $m$, the likelihood ratio $m(z+b)/m(z)$ converges in distribution to $\exp(2tD-4t^2)$ with $D$ normal of variance two by [the Gaussian test (3)](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit). Its limiting mean is one, and the means are at most one. Thus the ratios are uniformly integrable and their means tend to one, by truncation. This also shows that the mass of the translated distribution outside the support of $m$ is $o(1)$. The same applies for $-b$. Consequently $m$-rare sets remain rare after either translation, by uniform integrability. Since $\omega/m\to1$ in $m$-probability, the same replacement is valid at $z+b$. This proves (5) using (3) and supplies the asserted preservation of events. Any fixed number of these translations can be composed by induction.

For $|l|\le L$ the change of the additive observable at this step is, with probability tending to one,

~~~math
    D_l(x+b y^i)-D_l(x)
               = b A_l(\beta^i)=-4t m_{i-l}+o(1),                    \tag{6}
~~~

by the norm test and (4). No inversion of a matrix of angular moments is required.


Take a fixed number $s$ of exponents $i_j$, repetitions allowed. Along a subsequence let $m_{i_j-i_l}\to C_{jl}$, and let the vector of $D_{i_j}$ converge in law to $D$. Further subsequences with these properties exist by boundedness and marginal tightness. For any fixed real parameters $t_j$ choose integers $b_j$ with $b_j\sqrt h\to t_j$. Apply (5) at each successive start, using (6) for all previous translations. Adding the log ratios gives, for $a=\sum_j b_j y^{i_j}$,

~~~math
    \ln\frac{\pi(x+a)}{\pi(x)}
       \ \Longrightarrow\  2 t^{\mathsf T}D-4t^{\mathsf T}C t .        \tag{7}
~~~

The likelihood ratios have means tending to one and are uniformly integrable. Indeed the translated law assigns $o(1)$ to the complement of the support. On any event of vanishing $\pi$-probability the integral of the ratio is bounded by the translated probability of that event, which vanishes by the finite composition assertion. Apply this to ratios above thresholds tending to infinity, using their mean bound.

Taking expectations of the ratios in (7) gives

~~~math
                 \mathbb E e^{2t^{\mathsf T}D}=e^{4t^{\mathsf T}C t}.
~~~

The subsequence for the vector is fixed independently of $t$. Thus $D$ is centered normal with covariance $2C$, including possible degeneracy. Taking expectations of the square roots in (7) gives $C(a)\to\exp(-t^{\mathsf T}C t)$, using $C(a)$ for the scalar correlation and $C$ for the limiting matrix. This proves (1) for every bounded number of terms by subsequence extraction.

With the probability law $\nu(r)=|\widehat f(r)|^2$ in the [unitary Fourier convention](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#a-fourier-consequence-in-the-same-field), write $\theta_r\in[-\pi,\pi)$ for the angle of $e^{2\pi i r/p}$. Parseval expresses $C(a)$ as $\mathbb E_\nu e^{i\theta_{ar}}$. Consequently

~~~math
       (\theta_{y^{i_j}r}/\sqrt h)_{j=1}^s
                  \ \Longrightarrow\ \mathcal N(0,2C)                \tag{8}
~~~

along any sequence with the indicated matrix limit. Indeed each unscaled angle tends to zero in probability by the bounded-term result with coefficient one, so rounding the $t_j/\sqrt h$ has vanishing effect on the joint characteristic function.

## Removing the bound on the number of terms

First we show

~~~math
                     \mathbb E_\nu\theta_r^2=O(h).                    \tag{9}
~~~

Under the stationary law, conditional on label $c$, the departure and arrival distributions have densities $q_c/\mathbb E_\pi q_c$ and $q_c^-/\mathbb E_\pi q_c$ with respect to $\pi$. Both densities differ from one by $O(\sqrt h)$ in $L^2(\pi)$, by [the bias and occupancy estimates (4)](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#the-two-moment-estimates) for both directions. Their square roots differ from one by at most as much in the same norm. The affine permutation $x\mapsto yx+c$ sends the first conditional law to the second. Thus transporting $f$ by that permutation changes it by $O(\sqrt h)$ in Euclidean norm. Compare $c=0$ and $c=1$ to obtain $`\|f(\cdot+1)-f\|_2^2=O(h)`$. Parseval gives (9) since $|e^{i\theta}-1|\ge 2|\theta|/\pi$.

Put $g=|\widehat f|$. From (2) and Parseval, $`\|g(y\,\cdot)-g\|_2\ll h`$. Summing successive differences and using the triangle inequality in Euclidean norm gives

~~~math
       \left\|\max_{|i|\le L}|g(y^i\,\cdot)-g|\right\|_2
                                 \ll Lh=o(1).
~~~

Outside a set of $\nu$-mass $o(1)$ we therefore have $g(y^i r)\ge g(r)/2$ **simultaneously** for all $|i|\le L$. Let $G$ be this good set. Changing variables on the field and using (9) gives

~~~math
            \sup_{|i|\le L}\mathbb E_\nu
                  {\bf1}_G\,\theta_{y^i r}^2=O(h).                   \tag{10}
~~~

This common exception is important when the coefficient list grows.


Given $P$ in (1), let $B_1=\sum |b_i|$, assumed positive. Draw $s$ independent indices $I_j$ with probabilities $|b_i|/B_1$ and approximate $P$ by

~~~math
         P_s(X)=\sum_{j=1}^s b\,\mathrm{sgn}(b_{I_j}) X^{I_j},
              \qquad b=\lfloor B_1/s\rfloor .
~~~

With the real coefficient $B_1/s$ in place of $b$, the expectation is $P$. Sampling variance in $L^2(\mu)$, then rounding, gives

~~~math
            \mathbb E\|\sqrt h(P_s-P)\|_{L^2(\mu)}
                      \le R/\sqrt s+s\sqrt h .
~~~

The map $`v\mapsto e^{-\|v\|^2}`$ on a Hilbert space is Lipschitz with absolute constant. Hence the expected absolute error on the right of (1) is $O(R/\sqrt s+s\sqrt h)$.

For the left side use the same argument in $`L^2({\bf1}_G\,d\nu)`$ with vectors $\theta_{y^i r}$ of norm $O(\sqrt h)$ by (10). For integer coefficients the exponential of $i$ times the resulting linear combination of angles is exactly the character at $P(y)$ or $P_s(y)$. The exponential on real phases is Lipschitz, and discarded frequencies cost at most $2\nu(G^c)$. Thus

~~~math
         \mathbb E |C(P_s(y))-C(P(y))|
                \ll R/\sqrt s+s\sqrt h+o(1).
~~~

Now apply the bounded-term result to $P_s$ uniformly for fixed $s$. Let the bit length tend to infinity and then let $s\to\infty$. This proves (1).

## A parameter-free comparison of four translations

In particular, for $P_1,P_2$ in the same range, put $a=P_1(y)$ and $b=P_2(y)$. The parallelogram identity in $L^2(\mu)$ gives

~~~math
    \boxed{\displaystyle
       C(a+b)C(a-b)= C(a)^2 C(b)^2+o(1).}                            \tag{11}
~~~

The error is uniform since the two new polynomials qualify with $2R$. The construction gives a concrete sufficient inequality using only the finite graph. In the [graph test](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#a-single-number-it-suffices-to-separate) it suffices to find fixed $R,\epsilon,\delta>0$ such that for every sufficiently large eligible graph with $h\le\epsilon$, one can choose two polynomials in (1) with $L=\lfloor1/(h\ln(1/h))\rfloor$ for which the absolute difference in (11) is at least $\delta$. One may assume $\epsilon<1/2$. Neither this exclusion nor the spectral gap has been proved.
