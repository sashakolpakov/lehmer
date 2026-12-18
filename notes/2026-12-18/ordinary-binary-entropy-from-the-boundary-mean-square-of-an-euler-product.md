# Ordinary binary entropy from the boundary mean square of an Euler product

Fix a prime $p$, a nonzero $x$ in its prime field, and independent fair bits $B_0,B_1,\ldots$. Let $H_m$ be the entropy in nats of $S_m=\sum_{j<m} B_jx^j$, with $H_0=0$, and put $u_m=(H_m-H_{m-1})/\ln2$. Write $Y_n$ for the number of possible values of $S_n$. Two integrals of the Euler product of the $u_m$ give bounds on $H_n$ at every width and order. The second pairs its logarithm with the logarithm of one fixed level-31 modular unit after removing its leading monomial.

The weights satisfy $1=u_1\ge u_2\ge\cdots\ge0$. Indeed $H(S_m\mid B_0)=H_{m-1}$ for $m\ge1$, since after fixing $B_0$ the remaining sum is a translate of $x$ times a copy of $S_{m-1}$. Thus $u_m\ln2$ equals the mutual information between $B_0$ and $S_m$. Adding the independent last term to $S_m$ gives $S_{m+1}$, so data processing gives the stated monotonicity.

## Sharp bounds on the whole circle

For any decreasing nonnegative weights $u_1,\ldots,u_n$, extend them by zero and put

~~~math
 V(u)=\int_0^1\left(\sum_{m=1}^n u_m\ln|1-e^{2\pi i m s}|\right)^2 ds.
~~~

Writing $C=\zeta(2)\zeta(3/2)^2/(2\zeta(3))$, one has

~~~math
 \frac{\zeta(2)}2\sum_m u_m^2\ \le\ V(u)\ \le\ C\sum_m u_m^2.
~~~

Both constants are sharp over these weights. The radial logarithm of one factor has the $L^2$ boundary series $-\sum_{r\ge1}\cos(2\pi mrs)/r$. Its inner product with the boundary series for index $k$ receives contributions exactly at the common multiples of $m$ and $k$. Orthogonality gives

~~~math
 2V(u)=\zeta(2)\sum_{m,k}\frac{\gcd(m,k)^2}{mk}u_m u_k
      =\zeta(2)\sum_{\gcd(a,b)=1}\frac{1}{ab}\sum_{g\ge1}u_{ga}u_{gb}.
~~~

The diagonal gives the lower bound with equality for a single nonzero weight. For the upper bound, monotonicity gives $a\sum_g u_{ga}^2\le\sum_m u_m^2$ by grouping successive blocks of $a$ terms. Cauchy–Schwarz bounds each inner sum by $(ab)^{-1/2}\sum_m u_m^2$. The sum of $(ab)^{-3/2}$ over coprime $a,b$ is $\zeta(3/2)^2/\zeta(3)$ by removing the common divisor. For sharpness use $u_m=m^{-1/2}$ through $n$. For each fixed $a,b$, the ratio of the inner sum to $\sum_m u_m^2$ tends to $(ab)^{-1/2}$ by the harmonic series. The summable upper bound just proved allows passage to the limit.

For the entropy weights let $h_n=H_n/\ln2$. Then $h_n^2/n\le\sum_m u_m^2\le h_n$ by Cauchy–Schwarz and $0\le u_m\le1$. In particular $V(u)\ge c n$ implies $Y_n\ge 2^{cn/C}$, since $H_n\le\ln Y_n$. Conversely $h_n\ge c n$ gives $V(u)\ge\zeta(2)c^2 n/2$. These inequalities use the full angular mean and require no choice of cusp. [Earlier individual cusp estimates](reading-ordinary-subset-sum-entropy-at-the-level-31-cusps.md)

## A linear comparison with the level-31 modular unit

Use logarithms vanishing at $q=0$ and define

~~~math
 A(q)=-\sum_{\substack{1\le m\le n\\31\nmid m}}u_m\log(1-q^m),
 \qquad B(q)=-\sum_{\substack{k\ge1\\31\nmid k}}\log(1-q^k).
~~~

For $q=e^{2\pi iz}$ one has $e^{-24B(q)}=q^{30}\Delta(z)/\Delta(31z)$. With $q_s=e^{2\pi i s}$, set

~~~math
 J_n=\int_0^1 A(q_s)\overline{\big(B(e^{-1/n}q_s)-B(e^{-2/n}q_s)\big)}\,ds.
~~~

The first factor has an $L^2$ boundary value and the other two converge absolutely. At every prime, multiplier and width, $J_n$ is real and

~~~math
 \frac{30}{31}\left(\ln(1+e^{-1})-\frac{\ln2}{31}\right)h_n
    \ \le\ J_n\ \le\ \zeta(2)^2\ln2\,h_n .
~~~

Indeed writing $b_l=[q^l]B$, we have $0\le b_l\le\sigma_{-1}(l)=\sum_{d\mid l}1/d$, with $b_l\ge1$ whenever $31\nmid l$. The contribution per unit of weight at eligible $m$ is the positive kernel

~~~math
 K_m=\sum_{r\ge1}\frac{b_{mr}}r(e^{-rt}-e^{-2rt}),\qquad t=m/n.
~~~

For the lower bound retain $31\nmid r$. Summing the logarithms gives $K_m\ge\ln(1+e^{-t})-\ln(1+e^{-31t})/31$. For the upper bound, $\sigma_{-1}(mr)\le\sigma_{-1}(m)\sigma_{-1}(r)$ by prime factorization. Summing first over the divisors of $r$ gives $K_m\le\sigma_{-1}(m)\sum_{d\ge1}d^{-2}\ln(1+e^{-dt})\le\sigma_{-1}(m)\zeta(2)\ln2$. Finally $d\sum_j u_{dj}\le h_n$ by monotonicity. This bounds the weight at multiples of 31 by $h_n/31$ and gives $\sum_m\sigma_{-1}(m)u_m=\sum_d d^{-1}\sum_j u_{dj}\le\zeta(2)h_n$. Together with $0<t\le1$, these estimates prove both bounds. [Discriminant quotient and first-drop parity](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

In particular $J_n\ge c n$ would give $Y_n\ge\exp(cn/\zeta(2)^2)$. The comparison identifies a fixed modular function whose logarithm measures the actual entropy with universal constants. A linear lower bound at $n=\lceil\log_2 p\rceil$ for the required high-order multipliers remains open.
