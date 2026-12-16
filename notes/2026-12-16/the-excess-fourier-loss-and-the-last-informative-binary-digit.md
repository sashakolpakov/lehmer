# The excess Fourier loss and the last informative binary digit

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $Y_m$ count the ordinary sums of subsets of $1,x,\ldots,x^{m-1}$. Write $h_m$ for the Shannon entropy in nats when the subset is uniformly random. Set $g=(\ln Y_n)/n$, $\Delta_m=h_{m+1}-h_m$, and

~~~math
 E=-\ln\!\left(\frac1p\#\left\{\xi\in\mathbb F_p:
 \left|\sum_{j<a}\exp(2\pi i\xi x^j/p)\right|\ge a-1\right\}\right),
 \qquad R=E-ag.
~~~

Consider **any** sequence of such marks with $p\to\infty$, $g\to0$, and $\limsup E/a<\ln 2$. In particular the results apply to the joint obstruction $E=o(a)$, for which the argument below gives $g\to0$ automatically. There is an absolute constant $c>0$ such that, writing $\zeta=\exp(-c/g)$, eventually

~~~math
 \begin{aligned}
 (1-\zeta)g\le\Delta_m\le g
    &\qquad\left(n\le m\le(1-\zeta)Q/g\right),\\
 0\le\Delta_m\le\zeta g
    &\qquad\left(m\ge(1+\zeta)Q/g\right).
 \end{aligned}                                                        \tag{1}
~~~

Before the first bound's upper endpoint, even an arbitrarily sparse choice of earlier positions gives a gain of at least $(1-\zeta)g$ from appending the next bit. In particular every mask $J$ in an interval of length at most $(1-\zeta)Q/g$ has masked Shannon entropy at least $(1-\zeta)|J|g$ and at least $\exp((1-\zeta)|J|g)$ subset sums. These statements allow the mask to depend on $p,x$. The center $Q/g$ and the width in (1) use only the ordinary count at its original $n$ positions. An earlier logarithmic growth profile used a marked unit and fixed relative tolerances. [First extra collision and native support profile](../2026-12-15/the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md#locating-the-first-new-collision)

There is also a sharper lower bound for the original binary rate from the excess $R$. Put $F(t)=(\ln t/\ln\ln t)^3$ for large $t$ and $\mathcal D=\liminf_{\deg\alpha\to\infty} F(\deg\alpha)\ln M(\alpha)$ over nontorsion algebraic units. One has $\mathcal D\ge9/4$. On the same sequences,

~~~math
 R\longrightarrow\infty,\qquad
 U=\min\!\left(\frac{2E}{\ln a},\frac{2R}{\ln R}\right)\longrightarrow\infty,
 \qquad \liminf F(U)g\ \ge\ \mathcal D .                             \tag{2}
~~~

The same inequality holds with $\Delta_n$ in place of $g$. If $\mathcal D$ is finite, examples below attain it while $F(2E/\ln a)/F(U)\to\infty$. Thus subtracting the part of the Fourier loss explained by the full binary count can substantially reduce the degree that enters the lower bound. [Earlier bound from the total loss](independent-short-fourier-phases-at-unusually-slow-binary-multipliers.md#a-sharper-bound-when-the-observed-fourier-count-is-subexponential-in-loss) · [Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2)

## Transferring the binary word up to its measured entropy capacity

At the counted frequencies, the product of the squared cosines on the $a-1$ adjacent phase differences is at least $e^{-4}$. Rescaling the frequency by $x-1$ and averaging gives a fair binary collision probability of at least $e^{-E-4}$ at width $a-1$. Under the stated limit superior this exceeds the diagonal probability $2^{-(a-1)}$ eventually. Choose a nonzero signed return, remove the lowest monomial and take a monic irreducible factor $P$ marked at $x$. Both extreme coefficients of the trimmed return are units, hence a root $\alpha$ of $P$ is an algebraic unit. Its degree $d<a$ excludes cyclotomic factors because $\varphi(\operatorname{ord}_p x)\ge\sqrt{n/2}>a$. Initially $H=\ln M(\alpha)\le(\ln a)/2$ by the circle mean-square estimate. All binary equalities through $a-1$ lift, since a nonzero norm of a signed return at $\alpha$ has log absolute value at most $d\ln a+aH<Q$. Conversely native equalities reduce. [Adjacent differences and the short signed return](independent-short-fourier-phases-at-unusually-slow-binary-multipliers.md#a-sharper-bound-when-the-observed-fourier-count-is-subexponential-in-loss)

For the native fair binary word the peak probability at width $b$ is at most $e^{-b I(H)}$, where $I$ is increasing, positive for $H>0$ and tends to $\ln 2$ as $H\to\infty$. Here $I(H)=((1+s)\ln(1+s)+(1-s)\ln(1-s))/2$ with $s=\sqrt{1-e^{-2H}}$. Thus $(a-1)I(H)\le E+4$ bounds $H$ by a constant depending only on the fixed limit superior. It also gives $H\to0$ directly if $E=o(a)$. For bounded $H$, all binary equalities lift on the first $\lfloor c_1 n\rfloor$ sites for a fixed $0<c_1<1$, since $d\ln n+c_1nH<Q$ after taking $c_1$ small enough. The peak bound there now gives $ng\ge\lfloor c_1 n\rfloor I(H)$, so $g\to0$ forces $H\to0$ in the general case. Bounded-degree finiteness yields $d\to\infty$. [Native peak bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Consequently the exact transfer extends through $n$. At small $H$ the native collision bound at every width $b$ is $\exp[-bH(1-Ce^{-c_2/H})]$ with absolute $C,c_2>0$. Its Shannon entropy is at least the negative logarithm of the collision probability. Its support logarithm is at most $bH+d\ln(6b)$ by the conjugate embedding boxes. At $b=n$ this proves

~~~math
 H(1-Ce^{-c_2/H})\le g\le H+d\ln(6n)/n.                             \tag{3}
~~~

In particular under $E=o(a)$ the upper bound gives $g\to0$ without that additional assumption. Louboutin's bound at $d<a$ gives $1/H=O(F(a))=o(a)$. Since $2^a\le n<2^{a+1}$, the dimension error in (3), even divided by $H$, is $\exp(-\Omega(a))$. Hence $g/H\to1$. With the absolute $c$ in $\zeta$ sufficiently small, eventually $|H/g-1|\le\zeta^4$, $Ce^{-c_2/H}\le\zeta^4$, and $d\ln(2Q/g)/Q\le\zeta^4$. [Fair native collision estimate, equation (3) at retention one](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites) · [Conjugate box count](counting-slow-multipliers-without-sparse-returns-across-all-subfull-orders.md#a-signed-return-at-a-bounded-stable-degree)

Set $L=\lfloor(1-4\zeta^4)Q/g\rfloor$. At this width every signed return lifts by $d\ln L+(L-1)H<Q$. Thus the full binary partitions, their probability laws up to relabeling, and all restricted partitions agree with those at $\alpha$. At the native unit the consecutive Shannon increments decrease. Indeed the gain from a fresh bit equals the mutual information between that bit and the new sum, and convolution with independent earlier digits can only reduce it. Shifting all earlier sites by one is an invertible scaling. The limiting increment equals the entropy rate and is at least $H(1-Ce^{-c_2/H})$ by the all-width collision estimate. The same lower bound holds when any subset of previous sites is omitted, by the same data-processing inequality. This proves the early lower bound and the mask statement. In the prime group the full increments also decrease, giving $\Delta_m\le h_n/n\le g$ for $m\ge n$.

Summing the early lower bound in its stronger form gives $h_L\ge (1-O(\zeta^4))Q$, since $L$ positions each supply at least $(1-O(\zeta^4))g$. For $m\ge(1+\zeta)Q/g$, monotonicity gives $(m-L)\Delta_m\le h_m-h_L\le Q-h_L$. It follows that $\Delta_m\le O(\zeta^3)g\le\zeta g$ eventually. This proves (1). It controls the information in a single additional bit; the entropy conclusion allows some residues to remain unoccupied.

## Subtracting the observed binary contribution to the Fourier loss

For the same mark, the short-block projection gives $d\le(2E+O(1))/\ln((a-1)/(8\pi e))$. The estimate which adds the degree and measure terms gives

~~~math
 E\ge (a-1-d)H+\frac d2\ln\left(\frac{2d}{\pi e}\right)+\ln(1-1/a).
~~~

Both apply eventually since $d\to\infty$, $H\to0$ and $d<a$. In the second estimate the Fourier labels of bounded height lift by the nonzero norm test $d\ln(a\lceil e^{10a}\rceil)+aH<Q$. Subtract $ag$ and use the upper half of (3). The resulting error $ad\ln(6n)/n$ tends to zero, so $R\ge(d/2)\ln d-O(d)$. Inverting the increasing function $d\ln d$ gives $d\le(1+o(1))2R/\ln R$. Combined with the projection estimate, this gives $d\le(1+o(1))U$. Eventual monotonicity and $F((1+o(1))t)\sim F(t)$ now prove (2), including divergence when $\mathcal D=+\infty$. [Block projection and additive degree cost, equations (1) and (2)](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#adding-the-degree-and-measure-terms)

## How far apart the two degree bounds can be

Suppose $\mathcal D<\infty$. Choose units of degrees $d\to\infty$ and log measures $H$ with $F(d)H\to\mathcal D$. Put $a=\lceil\exp((\ln d)^2)\rceil$, $n=2^a$. The effective degree-one prime estimate applied in this dyadic width gives a prime $2^{n-1}<p<2^n$ at which the chosen unit has a scalar reduction $x$ of order at least $n$. The field-size requirement is $O(1+d\ln(2d)+dH)=o(n)$, as in the earlier prescribed-width construction. All binary equalities through $n$ lift to this particular unit by the norm bound. Thus (3) holds with its $d,H$. The translated conjugate ellipsoid gives $E\le(a-1)H+(d/2)\ln(ad)+O(d)$, hence $E=o(a)$. The additive lower bound just used applies directly to the same marked polynomial. Since $\ln a=o(1/H)$ we have $aH e^{-c_2/H}=o(1)$. Together the bounds give

~~~math
 \tfrac d2\ln d-O(d)\ \le\ R\ \le\ O(d(\ln d)^2),\qquad E\sim aH .
~~~

In particular $\ln U\sim\ln d$, while $\ln(2E/\ln a)\sim(\ln d)^2$. Hence $F(U)g\to\mathcal D$ and the same holds for $F(U)\Delta_n$ by (1). [Prime choice and ellipsoid estimate](independent-short-fourier-phases-at-unusually-slow-binary-multipliers.md#realizing-the-constant-at-the-prescribed-fourier-width)
