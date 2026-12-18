# A positive theta kernel for the dyadic winning degrees

A positive integral over the diagonal ray recovers the two-height theta average of the dyadic score series. Centering the average at a prescribed width gives upper and lower bounds for the degree of any winner at that width. The center is chosen so that the average reproduces affine functions of the width exactly.

For a nontorsion algebraic unit with minimal polynomial $P$, put $d=\deg P$ and let $P^{[m]}$ raise its roots to their $m$th powers with multiplicities. Write

~~~math
 m_j=64\cdot2^j,\quad
 g_j=\min_P\ln(2^d\|P^{[m_j]}\|_1),\quad
 E(z)=\sum_{u\ge1,\ u\ {\rm odd}}\sigma_1(u)e^{2\pi iuz},\quad
 F(z)=\sum_{j\ge0}g_jE(2^jz).
~~~

The norm sums absolute coefficients, and $\sigma_1$ sums positive divisors. A polynomial with log Mahler measure $H$ has log score between $mH+d\ln2$ and $mH+2d\ln2$. Thus $g_j=O(2^j)$. If $d_j$ wins at $m_j$, root squaring gives $\Delta_j=2g_j-g_{j+1}\ge d_j\ln2$. [Score comparisons and root squaring](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A positive integral of the diagonal values

For $t,y>0$ put

~~~math
 \Phi(t)=E(it)-4E(2it),\qquad
 W_y(t)=\frac{8y^2t}{\pi}
   \left(\frac1{y^4+t^4/4}-\frac1{y^4+4t^4}\right).
~~~

Both kernels are strictly positive. For $W_y$ this follows from the denominators. For $\Phi$ use $64t^2 E(it)=\vartheta_4(0\mid i/(2t))^4$ and the strictly increasing theta product on the positive imaginary axis. The integral identity is

~~~math
 -\int_0^\infty W_y(t)\operatorname{Re}F((1+i)t)\,dt
   =F(iy)-4F(2iy)
   =\sum_{j\ge0}g_j\Phi(2^j y).                              \tag{1}
~~~

The same identity holds for any real coefficients $g_j=O(2^j)$. To see it, set $H(z)=F(z)-4F(2z)$. In the closed wedge $\pi/4\le\arg z\le3\pi/4$, the Fourier series gives exponential decay of $E(z)-4E(2z)$ at infinity. At zero this difference is $O(|z|^{-2}e^{-c/|z|})$. Indeed $E=(-E_2(z)+3E_2(2z)-2E_2(4z))/24$. The weight-two transformation gives a leading term $-1/(64z^2)$, and the coefficients of $1/z$ cancel. The dilation difference also cancels $z^{-2}$. Hence summing dyadically against $g_j=O(2^j)$ gives $H(z)=O(|z|^{-1})$ at zero, uniformly in the wedge. On the diagonal itself $\operatorname{Re}F((1+i)t)=O(1/t)$, since the leading $z^{-2}$ term of $E$ is purely imaginary there. [Diagonal estimate and Eisenstein transformations](the-diagonal-cusp-limit-of-the-score-series-at-every-modular-level.md)

The map $w=-z^2$ sends the wedge to the right half-plane and $iy$ to $y^2$. The real part of $H$ in this coordinate has growth $O(|w|^{-1/2})$ at zero and decays at infinity. The half-plane Poisson formula therefore has no extra boundary-pole term. For example, in the Cauchy integral for this holomorphic function the small semicircle contributes $O(\sqrt\epsilon)$ at radius $\epsilon$ and the large semicircle contributes $o(1)$. The two boundary rays give equal real values by the real Fourier coefficients. Writing $|\operatorname{Im}w|=2t^2$, so that $d|\operatorname{Im}w|=4t\,dt$, gives

~~~math
 H(iy)=\frac8\pi\int_0^\infty
       \frac{y^2t\,\operatorname{Re}H((1+i)t)}{y^4+4t^4}\,dt.
~~~

Insert $H(z)=F(z)-4F(2z)$ and change variables from $t$ to $2t$ in the second term. The factor four cancels the change in $t\,dt$, leaving the difference of denominators in (1) with its displayed sign. Both integrals before the change are absolutely convergent by the diagonal bound. The equality to the positive series follows by normal convergence on the imaginary axis.

## Centering at the winning width

The bilateral identities for this theta kernel are

~~~math
 \sum_{j\in\mathbb Z}\Phi(2^jy)=\frac18,\qquad
 \sum_{j\in\mathbb Z}2^j\Phi(2^jy)=\frac1{8\pi y},\qquad
 \sum_{j\in\mathbb Z}4^j\Phi(2^jy)=\frac1{64y^2}.
~~~

The first follows from the four-square theta difference, the second from the two cusp terms of $\sum_{j\ge0}2^jE(2^jz)$, and the last by telescoping the defining dilation difference. Exponential decay at both ends of the dyadic sum justifies all three. [Three-height theta identities and inversion on a dyadic ray](../2026-12-16/the-first-drop-from-three-heights-at-one-theta-cusp.md)

Take $J\ge0$ and $y_J=1/(\pi 2^J)$. Give $j\in\mathbb Z$ probability $p_J(j)=8\Phi(2^j y_J)$. The random variable $X=2^{j-J}$ has mean one and second moment $\pi^2/8$. For negative $j$ extend the scores by $g_j=2^jg_0$ and put

~~~math
 \widehat g_J=\sum_{j\in\mathbb Z}p_J(j)g_j,\qquad
 C_J=2\widehat g_J-\widehat g_{J+1}.
~~~

The negative-index contribution is explicitly $8g_0\sum_{j<0}2^j\Phi(2^jy_J)$. Thus (1) gives $\widehat g_J$ from the diagonal and this known correction. The extension has zero doubling loss at every negative index, including $j=-1$. Shifting the summation index gives

~~~math
 C_J=\sum_{j\ge0}p_J(j)\Delta_j,\qquad
 \frac{(\widehat g_J-g_J)_+}{\ln2}
       \le d_J
       \le \frac{C_J}{(3-\pi^2/4)\ln2}.                        \tag{2}
~~~

For the lower degree bound, test the winner of degree $d_J$ and log measure $H_J$ at every width. This gives $g_j\le m_jH_J+2d_J\ln2$ also for the extension, by multiplying the bound at zero index by $2^j\le1$. Since $\sum_j p_J(j)m_j=m_J$, one obtains $\widehat g_J\le m_JH_J+2d_J\ln2\le g_J+d_J\ln2$. For the upper degree bound keep the term at $J$ in $C_J$. At dyadic $X$ the product $(X-1/2)(X-2)$ is nonnegative except at $X=1$, where it equals $-1/2$. Taking expectations gives $p_J(J)\ge 3-\pi^2/4>0$. Then $\Delta_J\ge d_J\ln2$ proves (2).

## A first-drop test at the same width

If the degree-ten benchmark always wins, its coefficient estimate below gives $\Delta_j<23\ln2$ and therefore $C_J<23\ln2$ for every $J$. If a first drop has occurred by width $m_J$, then every winner at and after that width has degree at least 56. Hence

~~~math
 C_J\ge56\ln2\sum_{j\ge J}p_J(j)
     \ge56\left(\frac73-\frac{\pi^2}{6}\right)\ln2
     >38\ln2.                                                   \tag{3}
~~~

For the tail estimate use $\mathbf1_{X<1}\le(4/3)(X-1)(X-2)$ on the dyadic support and take expectations. The exact theta tail improves $38$ to $40$ at this same center. Telescoping the four-square identity $8\Phi(t)=\vartheta_4(0\mid4it)^4-\vartheta_4(0\mid2it)^4$ gives

~~~math
 \sum_{j\ge J} p_J(j)=1-\vartheta_4(0\mid2i/\pi)^4>\frac57 .
~~~

Indeed the alternating theta series gives $\vartheta_4(0\mid 2i/\pi)<1-2e^{-2}+2e^{-8}<731/1000$. For the last inequality, $36/5<e^2<37/5$ follows by summing through degree five and bounding the remaining exponential series by its first term times $1/(1-2/7)$. Thus $e^8>2500$ and $1-10/37+1/1250<731/1000$. Finally $(731/1000)^4<2/7$.

Consequently $C_J\le40\ln2$ certifies persistence through $m_J$, and a proof of this bound along an unbounded sequence of $J$ would exclude every drop. The degree threshold of 56 uses the established low-degree census. The integral identities use no enumeration. Bounding the actual integrals from above along such a sequence remains open. [Persistence and the degree threshold](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## A coefficient bound when the benchmark wins twice

Let $P_0=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. At every integer width $m\ge64$, its power polynomials $Q_m=P_0^{[m]}$ satisfy

~~~math
 \frac{\|Q_m\|_1^2}{\|Q_{2m}\|_1}<2^{13}.                    \tag{4}
~~~

The real roots of $P_0$ are $\tau,\tau^{-1}$ with $\tau>1$, and the eight remaining roots form four conjugate pairs on the unit circle. Write $r=\tau^m$ and $c_i=\cos(m\theta_i)$ for these four pairs. We have $r>64$, since $P_0(11/10)=-10741979489/10^{10}<0$ and $(11/10)^{64}>64$. Factor

~~~math
 Q_m=(T^2-(r+r^{-1})T+1)C_m,\qquad
 C_m=\prod_{i=1}^4(T^2-2c_iT+1).
~~~

The factor at $2m$ uses $2c_i^2-1$ in place of $c_i$. Put $x_i=|c_i|$. Submultiplicativity gives $\|C_m\|_1\le\prod_i 2(1+x_i)$. For $0<t<1$ the doubled factors at $-t$ are strictly positive, with product $C_{2m}(-t)=\prod_i((1-t)^2+4t x_i^2)$. To convert this evaluation into a norm bound, write $C_{2m}=\sum_{h=0}^8 u_h T^h$. Reciprocity gives $u_h=u_{8-h}$, so

~~~math
 C_{2m}(-t)\le\sum_{h=0}^8 |u_h|t^h
   =\frac12\sum_{h=0}^8 |u_h|(t^h+t^{8-h})
   \le\frac{1+t^8}{2}\|C_{2m}\|_1 .
~~~

The last inequality uses $(1-t^h)(1-t^{8-h})\ge0$. Cauchy–Schwarz gives

~~~math
 \frac{4(1+x)^2}{(1-t)^2+4t x^2}\le\frac4{(1-t)^2}+\frac1t.
~~~

At $t=1/4$ the right side is $100/9$. Taking the product over the four pairs bounds $\|C_m\|_1^2/\|C_{2m}\|_1$ by $(1+4^{-8})(100/9)^4/2$. The sharp bound for these four unit-circle pairs also follows from the earlier extremal norm calculation. [Sharp circle-pair bound](../2026-12-15/the-sharp-coefficient-norm-ratio-for-circle-pairs.md) · [The unit-circle factors at two consecutive widths](../2026-12-17/the-return-to-one-of-the-hecke-generating-function.md#a-two-width-bound-for-the-benchmark)

For the real pair, $\|Q_m\|_1\le(r+2+r^{-1})\|C_m\|_1$. Applying the reverse triangle inequality to the middle term of the quadratic at $2m$ gives

~~~math
 \|Q_{2m}\|_1\ge(r^2+r^{-2})\|TC_{2m}\|_1-\|(1+T^2)C_{2m}\|_1
   \ge (r-r^{-1})^2\|C_{2m}\|_1.
~~~

The resulting ratio of real factors is $((r+1)/(r-1))^2<(65/63)^2$. Together the estimates give (4), since

~~~math
 \frac{1+4^{-8}}{2}\left(\frac{100}{9}\right)^4
             \left(\frac{65}{63}\right)^2
    =\frac{108161650390625}{13332791808}<8192 .
~~~

If $P_0$ attains both minima at $m_j$ and $2m_j$, then $\Delta_j=10\ln2+\ln(\|Q_{m_j}\|_1^2/\|Q_{2m_j}\|_1)<23\ln2$. This includes ties at either width. Under persistence, summing against $p_J(j)$ gives the asserted bound for $C_J$. The scaled error of the level-four fit also satisfies $g_j e_j=\sum_{k\ge1}4^{-k}\Delta_{j+k-1}<(23/3)\ln2$, since the weights sum to $1/3$. [Positive formula for the scaled modular error](the-accumulated-error-of-a-level-four-modular-fit-to-the-dyadic-scores.md)
