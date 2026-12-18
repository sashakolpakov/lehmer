# The quadratic mean of the error in the first-drop eta product

For a nontorsion algebraic unit with monic minimal polynomial $P$, let $P^{[j]}$ have the $`j`$th powers of its roots with multiplicity. Set $`G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1`$, where the norm sums the absolute coefficients. Use the original linear sequence of widths. With $\ell=31$, put

~~~math
 A=\{m\ge1:\ell\nmid m\},\qquad S=\{m\ge1:G_{4096m}/1024\text{ is odd}\},\qquad
 U_S(q)=q^{-30}\prod_{m\in S}(1-q^m)^{24}.
~~~

Write $U_A$ for the same product on $A$. For $q=e^{2\pi i z}$ it is the level-31 modular unit $\Delta(z)/\Delta(31z)$. The arithmetic comparison gives $S=A$ when the degree-ten benchmark has minimum Mahler measure. If a unit of smaller measure exists, $S$ is a finite subset of $A$. In that case write $M=\min(A\setminus S)$ and $K=|S\cap[M,\infty)|$. The bound for the winner at $4096M$ gives $K=o(M)$ for a hypothetical late first omission. [Parity and score comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Uniform survivor bound for the original linear widths](the-cusp-profile-of-the-original-first-drop-product.md)

## The scale of the departure from the eta quotient

For $t>0$ put $q_x=e^{-t+2\pi i x}$ and define

~~~math
 E(t)=t\int_0^1\left(\log\left|\frac{U_S(q_x)}{U_A(q_x)}\right|\right)^2dx,
 \qquad \delta=1-1/\ell .
~~~

**Theorem.** The error vanishes identically at the benchmark. At every finite first omission, uniformly for $u$ in any compact subinterval $J$ of $(0,\infty)$,

~~~math
 E(u/M)=\Psi(u)+O_J((K+1)/M),\qquad
 \Psi(u)=144\delta\!\sum_{\substack{(a,b)=1\\\ell\nmid ab}}
 \frac{\mathop{\mathrm{Li}}_3(e^{-2u\max(a,b)})}{a^2b^2} .           \tag{1}
~~~

Here $`\mathop{\mathrm{Li}}_s(v)=\sum_{k\ge1}v^k/k^s`$. The profile decreases strictly from $C$ to zero, where

~~~math
 C=144\delta\,\zeta(3)\frac{\zeta(2)^2}{\zeta(4)}
                      \frac{1-\ell^{-2}}{1+\ell^{-2}} .             \tag{2}
~~~

For every fixed finite omission, $E(t)\to C$ as $t\downarrow0$. In particular, $\liminf_{t\downarrow0}E(t)<C$ would suffice for benchmark optimality. If $`u_*`$ is the unique solution of $`\Psi(u_*)=C/2`$, the largest height $`t_*`$ with $`E(t_*)=C/2`$ satisfies $`Mt_*=u_*+O((K+1)/M)`$ at a late first omission. The real-radius analysis gives a dilogarithm at a single angle. Here the whole-circle quadratic mean counts pairs of parts at a common Fourier frequency. [Real-radius profile](the-cusp-profile-of-the-original-first-drop-product.md) · [Earlier square-mean and Rankin formulas for the sixth-power selector](../2026-12-15/a-rankin-series-and-a-real-oscillation-test-for-the-first-graeffe-drop.md)

## The common frequencies

For any $B\subseteq A$, write $f_B(x)=24\sum_{m\in B}\log|1-q_x^m|$. Expanding each logarithm into cosines and using orthogonality gives, for any $B,B'\subseteq A$,

~~~math
 \int_0^1 f_B(x)f_{B'}(x)\,dx
 =288\!\sum_{\substack{(a,b)=1,\ g\ge1\\ga\in B,\ gb\in B'}}
          \frac{\mathop{\mathrm{Li}}_2(e^{-2tgab})}{ab}.                \tag{3}
~~~

Indeed, the common frequencies for the parts $ga,gb$ with $(a,b)=1$ are the multiples of $gab$. At frequency $jgab$ the two denominators in the logarithms are $jb$ and $ja$, and the cosine square integrates to $1/2$. For $t>0$ all logarithmic expansions converge absolutely.

Take $B=B'=A\setminus S$ in (3) and multiply by $t$. Both parts must be at least $M$. First allow all eligible parts at least $M$. For each coprime pair $(a,b)$ prime to $\ell$ the new sum runs over $g\ge M/\min(a,b)$ prime to $\ell$. At most $2K$ values of $g$ were inserted for this pair, since each of the two parts determines $g$. With $t=u/M$, every inserted dilogarithm is at most $\zeta(2)e^{-2u\max(a,b)}$.

The counting function of the positive integers prime to $\ell$ differs from $\delta x$ by a bounded amount. Thus the sum of a positive decreasing function on these integers above a real lower endpoint differs from $\delta$ times the corresponding integral by at most a constant times its value at the endpoint. Using

~~~math
 \int_{M/\min(a,b)}^\infty \mathop{\mathrm{Li}}_2(e^{-2tgab})\,dg
 =\frac{\mathop{\mathrm{Li}}_3(e^{-2u\max(a,b)})}{2tab}
~~~

gives (1). The total error is bounded by a constant times $t(K+1)\sum_{a,b\ge1}e^{-2u\max(a,b)}/(ab)$. This proves the asserted uniformity on $J$.

The full normalized energy $`E_A(t)=t\int_0^1 f_A(x)^2\,dx`$ tends to $C$ as $t\downarrow0$. In (3), for each $(a,b)$ the sum over $g$ prime to $\ell$, multiplied by $t$, tends to $\delta\zeta(3)/(2ab)$ by the same integral comparison from zero. It is dominated by $\zeta(3)/(2ab)$ by integrating the decreasing function from zero without the primality restriction. The remaining coprime sum of $(ab)^{-2}$ is $\zeta(2)^2/\zeta(4)$ with the local factor $(1+\ell^{-2})/(1-\ell^{-2})$ removed. For fixed finite $S$, (3) bounds $\int f_S^2$ uniformly in $t$ by replacing all dilogarithms by $\zeta(2)$. The triangle inequality applied to $\sqrt{t} f_A$ and $\sqrt{t} f_S$ now gives $E(t)\to C$.

The derivative of $\Psi$ is strictly negative on $(0,\infty)$ by termwise differentiation, and the endpoint values follow by dominated convergence. To control the largest crossing, use (3) and $2tgab\ge u+tgab$ whenever $ga,gb\ge M$. This gives $E(u/M)\ll e^{-u}$ uniformly, since $t\sum_{g\ge1}e^{-tgab}\le1/(ab)$. On a compact neighborhood of $`u_*`$, (1) and continuity give a crossing for a late omission. Every crossing in that neighborhood satisfies the claimed estimate by the nonzero derivative. Uniform exponential decay and (1) on the intervening compact interval exclude all larger crossings outside that neighborhood.

## The logarithmic correction at zero

There is also a coefficient at a fixed endpoint that records the retained indices. For fixed finite $S$,

~~~math
 \lim_{t\downarrow0}\frac{C-E(t)}{t\log(1/t)}=
 144\log\ell\,\frac{\ell-1}{\ell+1}
 +576\zeta(2)\delta\sum_{m\in S}\sum_{a\mid m}\frac{\varphi(a)}{a^2}.   \tag{4}
~~~

To see the first term, the full energy is $288t\sum_{n\ge1}A_n^2e^{-2nt}$ with $`A_n=n^{-1}\sum_{d\mid n,\,\ell\nmid d}d`$. The Dirichlet series of $A_n^2$ is

~~~math
 Z(s)=\frac{\zeta(s)\zeta(s+1)^2\zeta(s+2)}{\zeta(2s+2)}
       \frac{(1-\ell^{-s})(1-\ell^{-s-1})^2}{1-\ell^{-2s-2}}.
~~~

This follows from the local divisor-square identity, replacing the factor at $\ell$ by $1/(1-\ell^{-s-2})$. The residue at $s=0$ is $-(\log\ell)(\ell-1)/(2(\ell+1))$ since $\zeta(0)=-1/2$. Shift the inverse Mellin integral with integrand $288t\Gamma(s)(2t)^{-s}Z(s)$ from $\Re s=2$ to $-1/4$. In this strip the inverse zeta factor is bounded by its absolutely convergent series, and the gamma factor gives exponential decay on horizontal lines against the polynomial growth of the zeta factors. Only $s=1$ and $s=0$ contribute. The first residue gives $C$ and the double pole at zero gives $E_A(t)=C-144(\log\ell)(\ell-1)t\log(1/t)/(\ell+1)+O(t)$. [Euler factors of the full product](../2026-12-15/a-rankin-series-and-a-real-oscillation-test-for-the-first-graeffe-drop.md#the-real-residue-and-the-first-nonreal-pole)

For a single retained $m$, its contribution to $\int f_S f_A$ in (3) is

~~~math
 288\sum_{a\mid m}\frac1a\sum_{(b,a\ell)=1}\frac{\mathop{\mathrm{Li}}_2(e^{-2tmb})}{b} .
~~~

In the inner sum the coprime positive integers have density $\delta\varphi(a)/a$ and bounded discrepancy for fixed $a$. Up to $b\le1/(2tm)$ replacing the dilogarithm by $\zeta(2)$ costs $O(1)$ in the sum, by $`\zeta(2)-\mathop{\mathrm{Li}}_2(e^{-v})\ll\sqrt v`$ for $0<v\le1$, obtained by splitting its series at $1/v$. The terms beyond that cutoff total $O(1)$ by exponential decay. Partial summation therefore gives $\zeta(2)\delta\varphi(a)\log(1/t)/a+O_m(1)$ for the inner sum. Equation (4) follows from $E_A-E=2t\int f_S f_A-t\int f_S^2$ and the bounded energy of fixed finite $S$.

Thus a late finite omission is compatible with close agreement on every fixed interior circle. Formula (1) identifies the heights where the first omission causes a definite mean-square error. An independent upper estimate below (2) along arbitrarily small heights for the unrestricted scores is still needed to exclude that omission.
