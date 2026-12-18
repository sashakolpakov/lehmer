# A stopping rule for binary arc counts of the root directions

At each bisection of an arc we pay the squared difference of the two counts. We stop when the arc becomes too crowded. This prevents a very tight group of roots from incurring costs at scales finer than the determinant can resolve.

## The finite calculation

Let $Q$ be monic of degree $d$ with constant coefficient of modulus one. Write
~~~math
 H=\ln M(Q),\qquad D(n)=\tfrac12\ln\det A_n(Q),\qquad E(n)=D(n)-nH
~~~
where $A_n$ is the Gram matrix of the coefficient vectors of the first $n$ shifts of $Q$. Let $\mu$ place one unit mass at each root direction on the circle of length one, counting multiplicity. Use half-open intervals and let $m_I=\mu(I)$.

Fix a cap $b\ge A d$ for a sufficiently large absolute integer $A$. Start from any cut $\tau$ of the circle. Bisect intervals successively from the root $[\tau,\tau+1)$, stopping at empty intervals or at the first interval on each path satisfying
~~~math
                              m_I>b|I|/2 .                            \tag{1}
~~~
The nonempty stopped intervals are called leaves. They satisfy $b|I|/2<m_I\le b|I|$ by the parent test. Below length $2/b$ every nonempty interval stops. Set
~~~math
  S_b(\tau)=\sum_{\rm leaves}m_I^2,\qquad
  T_b(\tau)=\sum_{\rm split\ I}
                      (m_{I_{\rm left}}-m_{I_{\rm right}})^2 .
~~~
Write $`T_b^*=\min_\tau T_b(\tau)`$. This is a finite calculation since the counts can change only when a boundary through the last possible level meets a root direction.

**Theorem.** With $b=n+d\ge Ad$,
~~~math
 \boxed{\begin{aligned}
    D(n)+d &\asymp nH+d+T_b^*
             \asymp nH+d+\int_0^1 T_b(\tau)\,d\tau,
    \\ E(n)&\ll T_b(\tau)+dH\quad\text{for every cut},
    \\ S_b(\tau)\ln(b/d)&\ll T_b^*\quad\text{for every cut}.
 \end{aligned}}                                                       \tag{2}
~~~
In particular, at $b=Ad$ for $d\ge2$ and $H\le1$,
~~~math
              d+\ln Z\asymp d+T_{Ad}^*                                \tag{3}
~~~
for the [determinant on the cycle of length $2d$](one-chord-product-on-a-cycle-from-integer-counts-of-root-directions.md#summing-all-subsets-in-a-single-determinant). The log maximum of the subset ratios there differs from $\ln Z$ by at most $d\ln4$. Apply comparison (4) there and concavity of $E$ to change between any two fixed positive multiples of $d$. The proof of that comparison itself needs just the bound on $H$ and the constant term condition, so repeated roots are allowed.

## A density constrained by the width

Let $V(t)=-\ln|1-e^{2\pi i t}|$. For any positive measure $\sigma$ of mass $d$ put
~~~math
 \begin{aligned}
   B(\sigma,u)&=\int (V*u)\,d\sigma,\qquad
   \mathcal E(u)=B(u,u)=\sum_{l\ge1}|\widehat u_l|^2/l,
   \\ L_b(\sigma)&=\sup_{0\le u\le b,\ \int u=d}
                    \{B(\sigma,u)-\mathcal E(u)/2\}.
 \end{aligned}
~~~
Write $\mu_f$ for the folded measure, replacing each point by the Poisson probability distribution there with radius $\exp(-|\ln|\alpha||)$ for the corresponding root $\alpha$. By the [density comparison (4) and (7)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),
~~~math
                E(n)\le L_b(\mu_f)\le E(n)+d/2 .
~~~
Passage to unsmoothed measures in the supremum follows from $L^1$ convergence of the Poisson averages of $V$ and the bound $u\le b$.

For $s\ge0$ put $V_s(t)=-\ln|1-e^{-s}e^{2\pi i t}|$. Since $|1-e^{-s}z|^2-e^{-s}|1-z|^2=(1-e^{-s})^2$ on the unit circle, $V_s-V\le s/2$. The difference has mean zero, so its negative part has integral at most $s/2$. Using $\sum_\alpha |\ln|\alpha||=2H$ gives
~~~math
        E(n)-dH\le L_b(\mu)\le E(n)+d/2+bH .                           \tag{4}
~~~
Thus an angular upper bound controls the excess with just a $dH$ error even at large $n$.

## Smearing each leaf

Here (5)–(8) work for **any** positive measure $\mu$ of mass $d$. Spread the mass of each leaf uniformly on that leaf, retaining the measure off the leaves. This gives a density $\nu$ between zero and $b$. Indeed the restriction to the complement has mass at most $b|I|/2$ in every dyadic interval, since an interval either lies inside a leaf or passed the stopping test.

We claim uniformly in the cut that
~~~math
          L_b(\mu)\asymp\mathcal E(\nu),\qquad
          S_b(\tau)\ln(b/d)\ll\mathcal E(\nu).                         \tag{5}
~~~
For the second assertion use the [Poisson argument for saturated intervals](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals). Let $P_t$ have multipliers $e^{-t|l|}$. Integrating $`\|P_t\nu-d\|_2^2`$ from zero to infinity gives $\mathcal E(\nu)$. For $|I|\le t\le c b|I|/d$ within distance $t$ of a leaf $I$, its contribution to $P_t\nu$ is $\gg m_I/t$, hence at least $2d$ for $c$ sufficiently small. Indeed $t\le2c$ and the kernel is $\gg1/t$ within distance $2t$. At each point the squared centered total is at least a quarter of the sum of squares of the qualifying contributions. Integration proves the second assertion.

For real $|u|\le b$, let $`g=V*u`$. Its fractional seminorm satisfies
~~~math
 [g]_I^2=\int_I\int_I\frac{|g(x)-g(y)|^2}{|x-y|^2}\,dx\,dy,\qquad
                   [g]_{\rm circle}^2\ll\mathcal E(u),                 \tag{6}
~~~
where the circle uses circular distance. By Parseval the integral of the squared difference at offset $t$ is $\sum_l|\widehat g_l|^2 |1-e^{2\pi ilt}|^2$. Integrating against $dt/t^2$ up to half a turn bounds the seminorm squared by $C\sum_l |l||\widehat g_l|^2$. Use $\widehat g_l=\widehat u_l/(2|l|)$ for $l\ne0$.

For each leaf we have
~~~math
                \mathop{\rm osc}_I g\ll b |I|+[g]_I .                 \tag{7}
~~~
In fact $|g(x+t)+g(x-t)-2g(x)|\ll b|t|$. To see this the $L^1$ norm of the same second difference of $V$ is $O(|t|)$. For small $t$ integrate within distance $2|t|$ of the singularity by scaling, since the constant $-\ln|t|$ cancels and the three rescaled logarithms are integrable. Farther away integrate $O(t^2/\mathop{\rm dist}(x,\mathbb Z)^2)$ by the second derivative bound. Larger $t$ use $V\in L^1$. Convolution proves the assertion. Interpolating $g$ on the endpoints of $I$ and then successively inserting the midpoints changes the interpolant by at most $Cb|I|2^{-j}$ at refinement $j$. Since $g$ is continuous it differs from its original secant by $O(b|I|)$. The oscillation of a linear function is twice the absolute difference of its two half means. For $g$ the absolute difference of these means is at most $2[g]_I$ by Cauchy–Schwarz. This proves (7) using only pairs inside $I$.

By the disjoint leaves, $b|I|\le2m_I$ there, and (6)–(7),
~~~math
  |B(\mu-\nu,u)|\le\sum_I m_I\mathop{\rm osc}_I g
       \ll S_b(\tau)+\sqrt{S_b(\tau)\mathcal E(u)} .                   \tag{8}
~~~
For $u=\nu$ this is at most $\mathcal E(\nu)/4$ on increasing the absolute constant $A$, by the second part of (5). Thus $L_b(\mu)\ge\mathcal E(\nu)/4$. For the upper bound use (8) and $B(\nu,u)\le\sqrt{\mathcal E(\nu)\mathcal E(u)}$ before subtracting $\mathcal E(u)/2$ and maximizing. This proves (5).

## The two bounds for integer counts

Return to atomic $\mu$. For an interval $I$ let $\Delta_I\sigma$ be the difference of the masses in its two halves. In the fixed tree the density $\nu$ is constant on each leaf. Expanding its integral against $`g=V*\nu`$ by the successive half averages gives
~~~math
          \mathcal E(\nu)=\frac12\sum_{\rm split\ I}
              (\Delta_I\mu)(g_{I_{\rm left}}-g_{I_{\rm right}}),
~~~
where subscripts on $g$ denote means and the global mean is zero. The squared difference of means is at most four times the integral in (6) restricted to pairs in opposite halves. These pair domains are disjoint over nodes since each pair separates only once. Cauchy–Schwarz proves $\mathcal E(\nu)\ll T_b(\tau)$, hence $`L_b(\mu)\ll T_b^*`$.

For the other direction keep $\nu$ fixed while translating the counting tree by a new uniform cut. For the full translated tree, with no stopping, one has
~~~math
                 \mathbb E\sum_I|\Delta_I\nu|^2\ll\mathcal E(\nu).
~~~
Indeed at length $h=2^{-j}$ the expectation equals the mean square over starting points divided by $h$. The difference of two half integrals has Fourier multiplier bounded by $C\min(|l|h^2,1/|l|)$ at $l\ne0$, and zero at zero. The sum over dyadic $h$ of the squared bound divided by $h$ is $O(1/|l|)$, proving the claim by Parseval.

On split intervals in the translated tree, the remaining squared errors have expected sum $O(S_b)$ for the **fixed** leaves. Only fixed leaves $J$ containing an endpoint or midpoint of the translated $I$ can contribute to $\Delta_I(\mu-\nu)$, at most three per interval. For $h\ge |J|$ the contribution is at most $2m_J$ in absolute value and the expected number of such incidences is at most $3|J|/h$. Summation costs $O(m_J^2)$. For $h<|J|$ the contribution on a split interval is at most $\mu(I)+\nu(I)\le 3bh/2$. There are at most $C|J|/h$ such intervals meeting $J$. Summing costs $O(b^2|J|^2)=O(m_J^2)$. This proves the error bound.

Together with (5) this gives
~~~math
             T_b^*\le\int_0^1 T_b(\tau)\,d\tau
                   \ll L_b(\mu)\ll T_b^* .                            \tag{9}
~~~
Equations (4), (5) and (9) imply (2).
