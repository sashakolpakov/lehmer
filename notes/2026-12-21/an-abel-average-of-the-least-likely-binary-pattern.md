# An Abel average of the least likely binary pattern

At $n=2^j$, $j\ge2$, let $`W_j`$ be the smallest number of distinct subset sums of the first $n$ powers of $x$ among all $n$-bit primes $p$ and multipliers $x$ of order at least $n$. Put

~~~math
       s_j=\ln(W_j)/n,\qquad T_j=\ln(1/s_j),\qquad
       k_j=\min\{n/2,\max\{1,\lfloor T_j s_j^{-5/6}\rfloor\}\}.
~~~

Use any minimizing pair. Choose $`k_j`$ sites $D$ in the middle half before sampling a uniform subset. Let $Y$ be its sum and let $`X_D`$ specify its pattern on $D$. Define the number $`a_j`$ and its Abel average by

~~~math
     a_j=\max_{p,x,D}\mathbb E\left[
        \left(1-2^{k_j}\min_e\Pr(X_D=e\mid Y)\right)^2\right],
       \qquad A(r)=(1-r)\sum_{j\ge2}a_jr^j,\quad 0\lt r<1.
~~~

The maximum runs only over the minimizing pairs and prescribed sets just described. The minimum runs over all patterns. In particular $`0\le a_j\le1`$. These numbers require only counts in finite cyclic groups. The size $`k_j`$ uses the full scale at which the [density estimate for prescribed bits](prescribed-deletions-and-uniform-patterns-near-the-minimum.md#what-one-learns-after-erasing-specified-positions) stops giving convergence to zero.

## Many strict records or a vanishing average

Let $`h_d`$ be the least positive log Mahler measure of a unit of degree at most $d$. Call $d$ a strict record when $`h_d<h_{d-1}`$, setting an empty minimum equal to infinity. Write $f(J)=(\ln J/J)^3$.

**Theorem.** Suppose uniform exponential growth fails. If $`\limsup_{r\uparrow1}A(r)>0`$, there are constants $c>0$, $`C<\infty`$ and arbitrarily large integers $J$ with the following property. At least $cJ$ distinct indices $j\in[cJ,J]$ give strictly increasing record degrees $`m_j`$ satisfying

~~~math
 \boxed{\displaystyle
      c\frac{2^j f(J)}{J^2}\le m_j\le C\frac{2^j f(J)}{J^2},
      \qquad c f(J)\le h_{m_j}\le C f(J).}                            \tag{1}
~~~

In fact, for each selected $j$ and **every** degree $M$ with $`C\le R=|\log_2(M/m_j)|\le cJ`$,

~~~math
       \mathop{\mathrm{sgn}}(M-m_j)(h_{m_j}-h_M)\asymp R f(J)/J.                     \tag{2}
~~~

In particular, after spacing the indices a sufficiently large fixed distance apart, $`h_{m_j}-h_{m_l}\asymp(l-j) f(J)/J`$ for all selected $`j<l`$. Thus one needs a positive fraction of the logarithmic degree intervals to contain records at this scale. If instead there are only $o(J)$ such records through degree $2^J$ with $`h_d\le C f(J)`$ for every fixed $C$, then under failure $A(r)\to0$. In particular, a positive Abel limsup and that sparsity estimate together would prove uniform growth.

If $`\liminf_{r\uparrow1} A(r)>0`$, the record conclusions hold for **every** sufficiently large $J$. In this case under failure $`s_j\asymp f(j)`$ at all large indices. For the [original series](an-abel-test-on-arcs-away-from-the-real-axis.md) the conclusion is

~~~math
 \boxed{\displaystyle
 F(r)=(1-r)\sum_{j\ge2}r^j
           \ln\frac{2^j}{\min\{2^j,300\lceil\log_2 W_j\rceil\}}
       =3\ln\frac1{1-r}-3\ln\ln\frac e{1-r}+O(1).}                  \tag{3}
~~~

We do not know the needed lower bound on $A$ or the sparsity estimate.

## From the Abel average to indices

The passage from a positive Abel average to a positive proportion of individual deviations uses the two bounds $`0\le a_j\le1`$. If $A(r)\ge\delta>0$, truncate at $J=\lceil B/(1-r)\rceil$ with $B$ fixed so large that $e^{-B}\le\delta/4$. The tail is at most $\delta/4$. Terms with $`a_j<\delta/4`$ contribute at most $\delta/4$. Each other term contributes at most $1-r$. Hence at least $`c_\delta J`$ indices $j\le J$ have $`a_j\ge\delta/4`$ as $r\uparrow1$. For a positive liminf we can take $r=1-B/J$ at every large integer $J$. Conversely if there are at least $\epsilon J$ indices $j\le J$ with $`a_j\ge\epsilon`$, then $A(e^{-1/J})\gg\epsilon^2$.

There is a spectral sufficient condition for these deviations. If a minimizing partition is realized by a unit with $b$ conjugates of modulus in $[e^{-1/n},e^{1/n}]$, then by [the exact transfer (5a)](eigenvalues-near-the-circle-and-the-influence-of-a-single-site.md#exact-transfer-for-prescribed-bits) and Jensen,

~~~math
                       a_j\gg\min(1,k_j^2 b/n).
~~~

The proof below does not assume that the deviations come from these conjugates.

## Paying for a deviation at one width

Write $`\sigma_j`$ for the least log count per site among nontorsion algebraic units at length $2^j$. This sequence is nonincreasing by concatenation. Under failure it tends to zero. The [degree lower bound (3)](the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant) and the [small-rate comparison (4)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) imply $`\sigma_j\ge h_{2^j}\gg f(j)`$ for all large $j$.

Outside a density-zero set the [regularity used in the dyadic sum](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima) gives $`s_j=\sigma_j\le(1+\eta)h_{2^j}`$ with identical minimizing partitions, taking $\eta$ as small as needed for the prescribed deletion theorem. At such an index take a pair attaining $`a_j`$ and a native minimizer with its partition. Write $`d_j,H_j`$ for the degree and log measure of this unit. We have

~~~math
 \begin{aligned}
 d_j &\ll 2^j(\sigma_j-H_j)\sigma_j^{1/3}/T_j,
 \\ 0\le \sigma_j-H_j &\ll \sigma_j-\sigma_{j+1},
 \\ a_j &\ll T_j\sigma_j^{-4/3}(\sigma_j-H_j+\sigma_j^4).
 \end{aligned}                                                       \tag{4}
~~~

The first two bounds are [the native excess estimates (6)](a-larger-range-for-the-box-of-middle-powers.md#fitting-this-width-inside-a-word-of-small-excess), since the next native minimum is no larger than the rate at the same unit. For the third, use the [unmasked squared maximum estimate (2)](prescribed-deletions-and-uniform-patterns-near-the-minimum.md#what-one-learns-after-erasing-specified-positions) with no deletions. At the given unit one may use $`W=(\sigma_j-H_j+\sigma_j^4)\sigma_j^{1/3}/T_j`$ directly, before bounding its excess by the next drop. The equality of partitions transfers the predictions. If $`k_j\sqrt W`$ exceeds the small constant in that estimate use $`a_j\le1`$ instead. For small $`\sigma_j`$ we have $`k_j\asymp T_j\sigma_j^{-5/6}`$ by the degree lower bound.

Set $`P_j=\ln(1/\sigma_j)\sigma_j^{-1/3}`$. The second and third lines of (4) give

~~~math
                    a_j\le C(P_{j+1}-P_j)+o(1)
~~~

on regular indices, by differentiating $\ln(1/u)u^{-1/3}$. In the list of at least $`c_\delta J`$ deviations found above, discard irregular indices and the finitely many small indices. Each remaining deviation costs at least a fixed positive increase of $P$. After dropping the first half of this list we still have a set $G$ of $`\gg_\delta J`$ indices. On the whole interval $`I_0=[\min G,J]`$ we have $`j\gg_\delta J`$ and $`P_j\gg_\delta J`$. Consequently

~~~math
                  \sigma_j\asymp_\delta f(J)\qquad(j\in I_0).
~~~

Indeed the lower bound has already been proved and $`\ln(1/\sigma_j)\le 3\ln J+O(1)`$, which gives the upper bound. Put $w=f(J)/J$ and $`\Delta_j=\sigma_j-\sigma_{j+1}`$. At every $j\in G$ the third line of (4) implies $`\sigma_j-H_j\gg_\delta w`$, since $`T_j\asymp\ln J`$. Thus $`\Delta_j\gg_\delta w`$ there. We have $`\sum_{j\in I_0}\Delta_j\ll_\delta Jw`$.

## Controlling the full interval around a selected index

In $`I_0`$ discard the union of all integer intervals $I$ with $`|G\cap I|<\epsilon|I|`$. Also discard the union of those with $`\sum_{j\in I}\Delta_j>B' w|I|`$. Each union separately has a subcover of multiplicity at most two. In a minimal subcover no interval contains another, and of three sharing a point the middle one in left endpoint order would be redundant. Hence the first discard removes at most $2\epsilon J$ members of $G$ and the second at most $`O_\delta(J/B')`$. Fix $\epsilon$ sufficiently small and $B'$ sufficiently large. Discard positions within $`c_1 J`$ of the ends of $`I_0`$ for sufficiently small $`c_1>0`$. There are still $`\gg_\delta J`$ survivors in $G$.

Every interval $`I\subseteq I_0`$ containing a survivor satisfies $`\sum_{l\in I}\Delta_l\asymp_\delta w|I|`$. In particular for each survivor $j$, (4) gives

~~~math
      \sigma_j-H_j\asymp_\delta w,\qquad
                 d_j\ll_\delta 2^j w/J .                             \tag{5}
~~~

For $`2\le |u|\le c_1 J`$ with $`j+u\in I_0`$,

~~~math
    \mathop{\mathrm{sgn}}(u)(\sigma_j-\sigma_{j+u})
                       \asymp_\delta |u|w
                         \qquad (|u|\ge C_\delta).                  \tag{6}
~~~

For $`u<0`$ include $j$ in the interval and subtract $`\Delta_j=O_\delta(w)`$. The argument also applies to any two survivors sufficiently far apart, regardless of their distance to the ends.

## Passing to actual degree records

For each survivor $j$ let $`m_j`$ be the least $m$ with $`h_m\le H_j`$. Thus $`m_j\le d_j`$ is a strict record. For all $`l\in I_0`$ and all $M$ with an attaining unit the [packing upper bound](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#one-length-and-one-rank-per-degree) gives

~~~math
               \sigma_l\le h_M+\frac{M\ln(8\cdot 2^l)}{2^l}.         \tag{7}
~~~

At $l=j$, $`M=m_j`$ we have $`\sigma_j-h_{m_j}\ge\sigma_j-H_j\gg_\delta w`$, giving the missing lower bound on $`m_j`$ in (1). The same packing bound and (5) give $`\sigma_j-h_{m_j}=O_\delta(w)`$, hence the bounds on $`h_{m_j}`$. By (6), spacing the selected indices a sufficiently large fixed distance apart gives the asserted comparison for every pair of survivors kept, and in particular strict increase of their degrees.

We verify (2) between these records as well. For $`l=j+u\in I_0`$ the interval with ends $j,l$ gives $`\Delta_l\ll_\delta(1+|u|)w`$. At any native minimizer of length $2^l$ the [general degree bounds (4) and (8)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) give degree

~~~math
        d\ll 2^l\Delta_l\sigma_l^{1/3}/\ln(1/\sigma_l)
               \ll_\delta 2^u(1+|u|)m_j.
~~~

This step does not require $l$ to be regular. If this upper bound is at most $M$ then $`h_M\le\sigma_l`$. Conversely (7) gives $`h_M\ge\sigma_l-O_\delta(2^{-u}(M/m_j)w)`$.

If $`M=2^R m_j`$, use $u=\lfloor R/2\rfloor$ for the upper bound on $`h_M`$ and $u=\lceil 2R\rceil$ for the lower bound. If $`M=2^{-R}m_j`$, use $u=-\lceil 2R\rceil$ for the upper bound and $u=-\lfloor R/2\rfloor$ for the lower bound. In each case the upper bound applies for sufficiently large $R$, while the error in the lower bound is $`O_\delta(w)`$. Taking $`R\le c_1 J/4`$ keeps both indices inside $`I_0`$. Equation (6) and $`h_{m_j}=\sigma_j+O_\delta(w)`$ prove (2).

## Returning to the original generating function

With a positive Abel liminf the argument applies at every sufficiently large $J$. Equation (1) then gives $`h_{2^J}\ll f(J)`$, while the degree bound gives the opposite inequality. The [comparison with a monotone sequence (3)–(4)](a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#comparison-with-a-monotone-sequence) sandwiches the coefficients inside the average defining $F$ between

~~~math
      \ln(\rho/h_{2^{j-l(j)}})-O(j^{-4})
        \quad\text{and}\quad \ln(\rho/h_{2^j}),
      \qquad l(j)=\lceil8\log_2 j\rceil,\quad \rho=(\ln2)/300,
~~~

for large $j$. Both equal $3\ln j-3\ln\ln j+O(1)$, also proving $`s_j\asymp f(j)`$ since rounding costs $O(2^{-j})$ in the rate and the cap is eventually inactive. This is the Tauberian part of the argument.

For the Abelian part let $N=1/(1-r)$. We have $`(1-r)\sum_{j\ge2}r^j|\ln(j/N)|=O(1)`$ by summing below $N$ against $1/N$ and above $N$ against $e^{-j/N}/N$. The function $\ln t$ has bounded derivative on $[\ln2,\infty)$, so the same bound holds for the absolute difference between $\ln\ln j$ and $\ln\ln N$. Averaging the coefficient formula gives (3).
