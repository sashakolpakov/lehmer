# Disjoint equal sums on the full periodic group

For a nontorsion algebraic unit $\alpha$ write $P$ for its monic minimal polynomial, $d=\deg P$ and $H=\ln M(P)$. Put

~~~math
   R=\mathbb Z[\alpha],\qquad A_m=R/(\alpha^m-1)R,\qquad
   B_m=|A_m|=|\mathop{\mathrm{Res}}(P,X^m-1)|.
~~~

The last equality follows by taking the determinant of multiplication by $\alpha^m-1$ on the power basis. Use the whole additive group $A_m$ and write $a_i$ for the class of $\alpha^i$ there. Multiplication by $\alpha$ permutes the list cyclically. This will turn an estimate on the **average** phase into a bound at **every** position.

## Periods and coefficients

Suppose $H\to0$, $N\to\infty$ and

~~~math
                            d\ln(2N)=o(NH).
~~~

At each input one can omit $o(N/\ln N)$ integers $m$ from $[N/2,N]$ so that all the following statements hold along every choice of remaining periods. In particular they hold for all but a vanishing fraction of the prime periods there by the prime number theorem. Take the characters $y$ of $A_m$ in turns, with uniform probability. Then

~~~math
 \boxed{\displaystyle
   \ln B_m=(1+o(1))mH,\qquad
   \ln\mathbb E_y\exp\left(H\sum_{i\lt m}\cos(2\pi y(a_i))\right)=o(mH).}
                                                                         \tag{1}
~~~

The $m$ positions are distinct. For disjoint $h$-sets $U,V\subseteq[0,m)$ sampled uniformly among ordered pairs, put

~~~math
          D_h(b)=\Pr\left(\sum_{i\in U}a_i-\sum_{i\in V}a_i=b\right),
          \qquad D_h=D_h(0).
~~~

Thus the denominator of the count is $\binom m{2h}\binom{2h}h$. For $2h/(mH)\to\lambda\in(0,\infty)$ and $u=\min(\lambda,1)$,

~~~math
 \boxed{\displaystyle
        \frac{\ln D_h}{mH}\longrightarrow\lambda\ln u-u,\qquad
        \frac{D_{h+1}}{D_h}\longrightarrow u^2 .}                     \tag{2}
~~~

If $\lambda\ge1$, then for every fixed positive integer $b_0$,

~~~math
 \boxed{\displaystyle
      \max_{b}\left|\frac{D_h(b)}{D_h}-1\right|\longrightarrow0,}      \tag{3}
~~~

where $b$ ranges over sums of at most $b_0$ differences $a_i-a_j$. Indices may repeat. The conclusion holds also if any bounded number of sites are forbidden in the numerator, with the sampling denominator adjusted to the remaining pool.

These conclusions apply in particular to the units and widths $N=n$ on the [sequence forced by failure of uniform binary growth](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition). The period average below controls possible losses from conjugates very close to roots of unity. Formula (3) concerns the periodic quotient. Uniformity at every pair of positions in the original prime interval remains open.

## Two estimates for cyclic resultants

Here assume only $H\le1$ and $2\le d\le N$. Put $L=\ln(2N)$ and

~~~math
        L_q=\ln|\mathop{\mathrm{Res}}(P,\Phi_q)|,\qquad
        g_m=\ln B_m-mH .
~~~

The resultants are nonzero integers, so $L_q\ge0$ and $g_m\ge-mH$. We prove the absolute bounds

~~~math
 \begin{aligned}
     \frac1N\sum_{m\le N}|g_m|&\ll dH+\sqrt d\,L^{5/2},
     \\ \sum_{q\le N}\frac{(L_q-\varphi(q)H)_+}{q}
                         &\ll\sqrt d\,L^{7/2}.
 \end{aligned}                                                        \tag{4}
~~~

All period and divisor sums start at one, including the factor $\Phi_1=X-1$.

For each conjugate $z$ put $w=z$ if $|z|\le1$ and $w=1/\overline z$ otherwise. Index the resulting list by $w_i$, $1\le i\le d$. Let $S_j=\sum_i w_i^j$ and $\rho=\exp(-N^{-8})$. The [discriminant estimate for these points](../2026-12-19/action-at-arbitrary-long-periods.md#a-resultant-bound-with-multiplicities) gives

~~~math
       \sum_{j\ge1}\frac{\rho^j}{j}|S_j|^2
          =-\sum_{i,l}\ln|1-\rho w_i\overline{w_l}|\ll dL .
~~~

Indeed the diagonal terms cost at most $d\ln(1/(1-\rho))$. For the others use
$|1-\rho v|\ge\rho|1-v|$ for $|v|\le1$ and
$|z_i-z_l|\le\max(1,|z_i|)\max(1,|z_l|)|1-w_i\overline{w_l}|$.
The off-diagonal contribution is at most $2(d-1)H+d(d-1)N^{-8}$ since $`|\mathop{\mathrm{disc}}P|\ge1`$.

For the divisor count $\tau(j)$ we have

~~~math
                    \sum_{j\ge1}\frac{\rho^j}{j}\tau(j)^2\ll L^4 .
~~~

In fact $\tau(j)^2$ is at most the number of ordered factorizations into four positive factors, by the prime-power inequality $(a+1)^2\le\binom{a+3}3$. Through $N^9$ use four harmonic sums, and above this use $\tau(j)\le j$ and exponential decay.

We have $g_m=\sum_i\ln|1-w_i^m|$. Replace the $w_i$ by $\rho w_i$ to get $g_m(\rho)$. Expansion of the logarithm and Cauchy–Schwarz give

~~~math
       \sum_{m\le N}\frac{|g_m(\rho)|}{m}
            \le\sum_{j\ge1}\frac{\rho^j}{j}\tau(j)|S_j|
            \ll \sqrt d\,L^{5/2}.                                    \tag{5}
~~~

For the primitive factors set

~~~math
       U_q(\rho)=\sum_i\sum_{\mathop{\mathrm{ord}}(\zeta)=q}
                                      \ln|1-\rho w_i\overline\zeta|.
~~~

At $\rho=1$ this is $L_q-\varphi(q)H$, by factoring out the moduli above one. Thus $L_q-\varphi(q)H\le U_q(\rho)+d\varphi(q)N^{-8}$. In its power series the primitive sum contributes the Ramanujan sum

~~~math
      c_q(j)=\sum_{a\mid(q,j)}a\mu(q/a),\qquad
      \sum_{q\le N}\frac{|c_q(j)|}{q}\le(1+\ln N)\tau(j).
~~~

The identity follows by Möbius inversion of the sum over all $q$-th roots, and the bound by summing over $q=ab$ for each $a\mid j$. Thus $\sum_{q\le N}|U_q(\rho)|/q$ is bounded by the right side of (5) times $1+\ln N$. The extra regularization error is at most $dN^{-7}$. This proves the second estimate of (4).

## Removing the radial regularization

Write

~~~math
        E_{mi}=\ln|1-\rho^m w_i^m|-\ln|1-w_i^m|.
~~~

Always $E_{mi}\ge-mN^{-8}$. If $|1-w_i^m|\ge N^{-3}$, the change in the complex number is at most $mN^{-8}$, hence $|E_{mi}|\ll N^{-4}$. For a fixed $i$ consider the remaining periods. If there is any, the argument of $w_i$ in turns is within $O(N^{-3}/m)$ of a fraction with denominator $m$. All such fractions are the same modulo one for sufficiently large $N$, since distinct fractions of denominators at most $N$ differ on the circle by at least $N^{-2}$. Write $q_i$ for their common reduced denominator, which divides every such $m$.

Put $q=q_i$, $a=m/q$. We have $|1-w_i^q|\ll N^{-3}$ since the angular error after multiplication by $q$ is $O(N^{-3})$ and $1-|w_i|^q\le1-|w_i|^m$. The same estimate holds for $\rho^q w_i^q$. Factoring both differences of $a$-th powers yields

~~~math
                       E_{mi}=E_{qi}+O(N^{-2}).
~~~

Indeed each geometric sum divided by $a$ differs from one by $O(aN^{-3})$. This also covers $q=1$.

Let $\mathcal Q$ be the set of assigned denominators. At most $N/q_i$ periods use the exceptional estimate at site $i$. Since $E_{qi}\ge-qN^{-8}$, we get

~~~math
 \begin{aligned}
   \frac1N\sum_{m\le N}\sum_i |E_{mi}|
     &\le\sum_{q\in\mathcal Q}
          \frac{g_q(\rho)-g_q+2dqN^{-8}}q+O(dN^{-2})
     \\ &\le\sum_{q\le N}\frac{|g_q(\rho)|}{q}
                    +dH+O(dN^{-2}).
 \end{aligned}
~~~

Here we enlarged each inner sum of absolute errors to all $d$ roots and used $|\mathcal Q|\le d$ and $g_q\ge-qH$. Equation (5) now proves the first estimate of (4).

## Short characters in a periodic kernel

Identify the character group $K_m$ of $A_m$ with the characters of $R$ annihilating $(\alpha^m-1)R$. A character of $R$ is determined by its values on $1,\ldots,\alpha^{d-1}$, so $K_m$ lies in a torus of dimension $d$. Put

~~~math
        M_m=\#\{y\in K_m:\max_{i\lt m}\|y(a_i)\|\le m^{-2}\},
~~~

where the norm is distance to the nearest integer. We claim

~~~math
              \frac1N\sum_{N/2\le m\le N}\ln M_m
                                    \ll\sqrt d\,L^{7/2}.              \tag{6}
~~~

For a counted character let $\theta_i$ be the real representative of $y(a_i)$ of absolute value at most $m^{-2}$, extended periodically. If $T$ shifts the sequence forward, $P(T)\theta$ is integral. Use the [Fourier argument for periodic integral recurrences](../2026-12-19/action-at-arbitrary-long-periods.md#the-orders-visible-in-the-phase-vector). Explicitly, for $\zeta^m=1$ the unnormalized transform $\sum_{i<m}\theta_i\zeta^{-i}$ has modulus at most $m^{-1}$. Multiplication by $P(\zeta)$ gives the transform of the integral sequence. If the latter is nonzero at a root of order $q$, it is nonzero throughout that primitive class and the product of its moduli there is at least one, by the integer norm. Since $P$ has no root of unity, every occupied order therefore satisfies

~~~math
                           L_q\ge\varphi(q)\ln m .
~~~

Let $F$ be the product of the $\Phi_q$ over divisors $q\mid m$ meeting this bound. Then $F(T)\theta=0$ by Fourier inversion. Reducing modulo one shows that the character annihilates $F(\alpha)R$, since it vanishes there on all power multiples. Thus

~~~math
       \ln M_m\le\ln|\mathop{\mathrm{Res}}(P,F)|
                   =\sum_{\substack{q\mid m\\L_q\ge\varphi(q)\ln m}}L_q
                   \le2\sum_{q\mid m}(L_q-\varphi(q)H)_+
~~~

for sufficiently large $N$, as $H\le1$. The empty product gives only the zero character. Summing over periods and applying (4) proves (6).

## From Haar pressure to periodic pressure

Return to $H\to0$ and $d\ln(2N)=o(NH)$. We have $d\to\infty$ by finiteness in bounded degree and measure. The [angular energy bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $H\gg L^{-3}$ for large $N$, since $d\le N$. Hence $`dH+\sqrt d\,L^{7/2}=o(NH/L)`$. By (4), (6) and Markov's inequality we can remove $o(N/L)$ periods to ensure

~~~math
                    \ln B_m=mH+o(mH),\qquad \ln M_m=o(mH)
                                                                         \tag{7}
~~~

uniformly on the remaining ones. Indeed if the mean of $(|g_m|+\ln M_m)/(NH)$ is $\epsilon_N/L$ with $\epsilon_N\to0$, use the threshold $\sqrt{\epsilon_N}$, omitting nothing when $\epsilon_N=0$. If two sites coincided, the order $b$ of the unit $\alpha$ in the quotient would properly divide $m$. Then $B_m\le B_b\le 2^d e^{bH}$, since $(\alpha^b-1)R\subseteq(\alpha^m-1)R$. This contradicts (7) as $b\le m/2$ and $d=o(mH)$.

In the full character torus with Haar probability $\nu$ put

~~~math
       C_m(y)=\sum_{i\lt m}\cos(2\pi y(\alpha^i)),\qquad
       V=\{y:\max_{i\lt m}\|y(\alpha^i)\|\le m^{-3}\}.
~~~

We need $\nu(V)\ge\exp(-mH-O(d\ln(2m)))$. Here are the details of the [maximal minor argument](../2026-12-19/joint-spectral-counts-on-several-intervals.md#counting-strings-of-small-phases). In the power basis write the $m$ powers as the rows of an integer matrix $A$, and choose $d$ rows forming a matrix $U$ of maximum absolute determinant. Its determinant is nonzero since $m\ge d$. Evaluating at the conjugates and applying Hadamard to the columns gives $|\det U|\le d^{d/2}e^{mH}$, since the absolute Vandermonde determinant is at least one. All entries of $AU^{-1}$ have modulus at most one by row replacement. For a lift of $y$, write $Uy=b+v$ with $b$ integral and $v\in[0,1)^d$. Record $b$ modulo $U\mathbb Z^d$ and the grid box of $v$ of side $1/(dm^3)$. Two characters with the same record differ by an element of $V$. Translate a largest class by one of its members with negative sign to obtain the claimed lower bound from at most $|\det U|(dm^3)^d$ records.

Every torus point belongs to at most $M_m$ translates $y+V$ with $y\in K_m$, since the difference of two such centers has all distances at most $2m^{-3}$. On $y+V$ the change in $C_m$ is at most $2\pi m^{-2}$. Thus

~~~math
      \mathbb E_{y\in K_m}e^{HC_m(y)}
            \le \frac{e^{2\pi H/m^2} M_m}{B_m\nu(V)}
                         \int e^{HC_m(y)}\,d\nu(y).
~~~

The log integral is $o(mH)$ by the [full limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) and supermultiplicativity at the fixed unit. The prefactor has log at most $o(mH)$ by (7). Nonnegative Fourier expansion bounds the mean below by one. This proves (1).

## The balanced coefficients

Write $k=2h$, $M=mH$ and $\beta_j=2^{-j}\binom j{j/2}$ for even $j$. With $y$ uniform on $K_m$ and $\psi$ independent uniform in turns, use

~~~math
      c_i=\cos(2\pi(y(a_i)+\psi)),\qquad
      v=\left|\frac1m\sum_{i\lt m}c_i\right|,\qquad
      F_j=\binom mj^{-1}\sum_{|I|=j}\prod_{i\in I}c_i .
~~~

For $q_j(b)=\beta_jD_{j/2}(b)$ we have

~~~math
                 q_j(b)=\mathbb E[e^{-2\pi\mathrm i y(b)}F_j].
                                                                         \tag{8}
~~~

Integration in $\psi$ forces equally many plus and minus signs. Each particular assignment on the chosen set originally has weight $2^{-j}$. We abbreviate $q_j(0)$ to $q_j$.

The logarithmic upper bound follows as in the [single transform estimate](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#upper-bound-from-a-single-transform). In detail, for $t=\max(1,\lambda)H$ the mean of $\prod_i(1+t c_i)$ contains $\binom mk t^k q_k$ and only nonnegative terms after integration. Its mean can only increase on setting $\psi=0$ before integration, by Fourier expansion. Using $1+t c_i\le e^{t c_i}$ and (1) gives

~~~math
        \ln\left(\binom mk t^k q_k\right)\le m(t-H)_++o(M).
~~~

Since $k/M\to\lambda$ and $k=o(m)$, Stirling's formula gives $\ln q_k\le M(\lambda\ln u-u)+o(M)$.

For the lower bound first restrict all flips to the first $l=\lfloor um\rfloor$ positions. This has probability $\binom lk/\binom mk=\exp(k\ln u+o(M))$. The ordinary subset sums there have log support at most $lH+O(d\ln(2m))=uM+o(M)$. Indeed it suffices to count before reduction. At a conjugate $z$ every reading has modulus at most $m\max(1,|z|^l)$. Partition the real coordinates and both components of one representative from each complex pair into intervals of length $1/4$. Two different integral readings in one box would have difference of absolute norm below one.

Color fair binary words on these $l$ sites by sum and cardinality. The [negative eigenvalue estimate at even distances](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances) bounds the probability of matching colors after flipping $k$ random sites from below by

~~~math
                   (l+1)^{-1}e^{-uM-o(M)}-(Ck/l)^{k/2}
                                   \ge e^{-uM-o(M)} .
~~~

Indeed the constant eigenvector contributes at least the reciprocal of the number of colors. Here $\ln m=o(M)$ and $k/l\to0$. A color match is exactly a balanced return, so this proves the matching lower bound for $q_k$. As $\ln\beta_k=O(\ln k)$ it gives the first limit of (2).

## Concentration and uniformity at all positions

By (1) and nonnegative Fourier expansion with the free phase,

~~~math
                     \mathbb E e^{Mv}\le 2e^{o(M)} .
~~~

In fact replacing the absolute sum by either sign costs a factor two by symmetry in $\psi$, and setting $\psi=0$ bounds the positive exponential mean above. Fix $\gamma\in(0,u/2)$ sufficiently small that $\lambda\ln(e^2\gamma)<\lambda\ln u-u$. For $v<\gamma$, the circle estimate in the [elementary symmetric polynomial proof](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#an-elementary-symmetric-polynomial-at-adjacent-degrees) gives $|F_j|\le(e^{1+o(1)}\gamma)^j$ at $j=k,k+2$. This contributes $o(q_k)$. For $v\ge\gamma$ the deletion identity there applied after orienting the signs gives

~~~math
             F_k=v^k e^{O_\gamma(k^2/m)}>0,\qquad
             F_{k+2}/F_k=v^2+O_\gamma(k/m).
~~~

The same proof works for each fixed $\gamma>0$, since $k/m\to0$. On a closed subset $E$ of $[\gamma,1]$, the integral of $F_k$ there is bounded by

~~~math
          \exp\left(M\sup_{z\in E}(\lambda\ln z-z)+o(M)\right).
~~~

The exponent has unique maximum $\lambda\ln u-u$ at $u$, including $\lambda=1$. Thus under the probability $\mu$ proportional to $`F_k\mathbf{1}_{v\ge\gamma}`$ we have $v\to u$ in probability, and the normalizing integral is $(1+o(1))q_k$. This gives $q_{k+2}/q_k\to u^2$ and hence (2), since $\beta_{k+2}/\beta_k=(k+1)/(k+2)$.

Now suppose $\lambda\ge1$. The law $\mu$ is invariant under multiplication of the character argument by $\alpha$, because this permutes all $m$ positions cyclically. With $\sigma$ the sign of the mean of the $c_i$, it follows that at **each** position

~~~math
       \mathbb E_\mu\left|e^{2\pi\mathrm i(y(a_i)+\psi)}-\sigma\right|^2
                         =2\mathbb E_\mu(1-v)=o(1).
~~~

For a difference $a_i-a_j$ the phase $\psi$ cancels and the product of the two orientations is one. The triangle inequality on the unit circle and Cauchy–Schwarz therefore give $\mathbb E_\mu|1-e^{2\pi\mathrm i y(b)}|=o(1)$ uniformly over all the stated targets. Formula (8) proves (3).

Finally, deleting any bounded number of sites from the normalized $F_k$ multiplies it by $1+O_\gamma(k/m)$ on $v\ge\gamma$, by the one-site deletion formula in the same proof. At $v<\gamma$ the remaining absolute mean is at most $\gamma+O(1/m)$, so its contribution is still $o(q_k)$ by the circle estimate. This proves the claimed version with forbidden sites.

## Prescribing which side contains each marked site

For $\lambda\ge1$, fix any bounded number $b$ of distinct positions and prescribe for each a side $U$ or $V$ of the disjoint pair. Write $b_+$ and $b_-$ for the two counts. Uniformly over all these choices, conditionally on equal sums the probability of all prescriptions is

~~~math
                      (1+o(1))\frac{(h)_{b_+}(h)_{b_-}}{(m)_b},
~~~

with falling factorials. In particular the signs can be unbalanced on the marked sites.

Indeed use the signed $k$-set experiment before imposing balance. For signs $\epsilon_i=\pm1$ assigned to the marked set $J$, the probability of satisfying the prescriptions and returning with balance equals

~~~math
     \frac{(k)_b}{2^b(m)_b}\,
        \mathbb E\left[
           e^{2\pi\mathrm i\sum_{i\in J}\epsilon_i(y(a_i)+\psi)}
                                      F_{k-b}^{[0,m)\setminus J}\right],
~~~

where the superscript denotes the pool for the normalized polynomial. On $v\ge\gamma$ the ratio of this polynomial to $F_k$ is $\sigma^b v^{-b}(1+O_{\gamma,b}(k/m))$ by the deletion and consecutive-degree formulas after orienting the list. Under $\mu$ the exponential differs from $\sigma^b$ by $o(1)$ in mean absolute value by the single-site estimate, and $v^{-b}\to1$ in mean. The integral on $v<\gamma$ is again $o(q_k)$. Thus the expectation is $(1+o(1))q_k$. Divide by $q_k$ and use $`(k)_b/2^b\sim(h)_{b_+}(h)_{b_-}`$ to get the assertion.
