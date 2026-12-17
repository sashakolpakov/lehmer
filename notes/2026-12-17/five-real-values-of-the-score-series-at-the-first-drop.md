# Five real values of the score series at the first drop

For each integer width $`m\ge1`$, let $`g_m`$ be the minimum of $`d\ln2+\ln\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Here $`d=\deg P`$, the roots of $`P^{[m]}`$ are the $`m`$th powers with multiplicity, and the norm sums absolute coefficients. Write $`h=\inf_P\ln M(P)`$, where $`M`$ is Mahler measure. Define

~~~math
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad
 D(t)=B(e^{-t})-\frac{B(e^{-t/2})+B(-e^{-t/2})}{2}.
~~~

Replacing $`g_m`$ by $`m`$ gives the nonconstant part of the weight-two Eisenstein series $`(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$. Its coefficient at $`2n`$ equals its coefficient at $`n`$, so its $`D`$ vanishes. The actual series has a positive defect. [Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html) · [Coefficient identity for the actual minima](whole-circle-eisenstein-approximation-from-three-real-score-values.md#controlling-every-angle)

For real $`N\ge2`$ put $`r=e^{-1/N}`$ and define

~~~math
 J_N=\frac{2}{N^2}\big(D(1/N)-2D(2/N)\big).
~~~

This uses just $`B(r),B(-r),B(r^2),B(\sqrt r),B(-\sqrt r)`$. The extended real limit of $`NJ_N`$ exists. If the degree-ten benchmark is optimal, it lies in $`[11(\ln2)^2,16(\ln2)^2)`$. If some unit has smaller measure, it is at least $`56(\ln2)^2`$. It is infinite exactly when the infimum is unattained. A limit inferior strictly below $`56(\ln2)^2`$ would exclude a first drop. Any finite upper bound along an unbounded sequence would prove attainment and a positive gap.

Indeed put $`u_m=2g_m-g_{2m}`$. Expansion over odd cofactors gives

~~~math
 NJ_N=\frac1N\sum_{m\ge1}u_m L(m/N),\qquad
 L(z)=\frac1{\sinh z}-\frac2{\sinh(2z)}=\frac{1-1/\cosh z}{\sinh z}>0.
~~~

The kernel is $`O(z)`$ near zero and decays exponentially. Its integral is $`\ln2`$, since integrating from $`a`$ to infinity gives $`\int_a^{2a} dz/\sinh z`$. For a bounded sequence with Cesàro mean $`U`$, step-function approximation on compact intervals gives the limit $`U\ln2`$ with uniformly small tails. If $`u_m\to\infty`$, retaining $`N\le m\le2N`$ proves divergence. At an attained infimum the $`u_m`$ are bounded with a Cesàro mean. On the benchmark branch this mean belongs to $`[11\ln2,16\ln2)`$ by a four-torus integral. After a drop the low-degree census and root squaring imply $`u_m\ge56\ln2`$ eventually. At an unattained infimum the winning degrees and $`u_m`$ tend to infinity. [Cesàro theorem and torus integral](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md) · [Low-degree census](https://doi.org/10.1080/10586458.2008.10128872)

## A relative estimate on every interval of scales

Define a positive integral from values of the same series on the real radius,

~~~math
 Q_N=4\int_N^{2N}\big(B(e^{-1/v})-B(e^{-2/v})\big)\frac{dv}{v^3}.
~~~

For all real $`Y\ge A\ge2`$ one has, with an absolute error constant,

~~~math
 \ln\frac{Q_A}{Q_Y}=\int_A^Y\frac{J_v}{Q_v}\frac{dv}{v}
        +O\!\left(A^{-2/5}(\ln(2A))^{19/5}\right).                     \tag{1}
~~~

All heights $`t`$ used here in arguments $`\pm e^{-t}`$ are between $`1/(2Y)`$ and $`2/A`$. The error is uniform in the upper endpoint. Set $`s=e^{-1/(2N)}`$. Differentiation at the two endpoints gives

~~~math
 NQ'_N+J_N=-V_N/N^2,\qquad V_N=B(-s)+B(s^2)-2B(-s^2).
~~~

Expansion at the three real arguments gives exactly

~~~math
 V_N=\sum_{m\ge1}(-1)^m g_m K(m/N),\qquad
 K(z)=\frac1{e^{z/2}+1}-\frac1{e^z+1}.
~~~

The alternating partial sums of $`g_m`$ through $`x`$ are $`O(x^{8/5}(\ln(2x))^{4/5})`$, by the mean error estimate for the concave envelope of the scores. Partial summation, using the bounded derivative of $`K`$ at zero and exponential decay at infinity, gives $`|V_N|\ll N^{8/5}(\ln(2N))^{4/5}`$. [Alternating partial-sum estimate](parity-twisted-mellin-values-and-the-small-eigenvalues-of-the-score-series.md#ordinary-convergence-at-the-sample-points)

Write $`\rho(v)=\min_P(\ln M(P)+d\ln2/v)`$. For $`N\le m<2N`$ one has $`g_m\ge N\rho(N)`$ by monotonicity of $`v\rho(v)`$. The difference of the two summand weights in $`Q_N`$ is bounded below by a positive constant in this range for $`N\le v\le2N`$. Hence $`Q_N\gg\rho(N)\gg(\ln(2N))^{-3}`$. The latter inequality uses the degree-height bound and the fact that envelope minimizers have degree $`O(N)`$. Divide the differential identity by $`Q_N`$ and integrate. The absolute tail of the error is $`O(\int_A^\infty v^{-2/5}(\ln(2v))^{19/5}\,dv/v)`$, proving (1). [Degree-height bound for the envelope](a-positive-cusp-integral-for-the-remaining-decrease-of-the-minimum-score.md#why-the-number-in-the-dyadic-average-is-exact)

Finally $`B(e^{-1/v})/v^2\to h\pi^2/12`$ by $`g_m/m\to h`$ and the integrable kernel $`z/(e^z+1)`$. Consequently $`Q_N\to(\pi^2\ln2/4)h`$. Putting $`I_N=\int_N^\infty J_v\,dv/v`$ and integrating the differential identity without dividing by $`Q_N`$ gives

~~~math
 Q_N-I_N=\frac{\pi^2\ln2}{4}h+O\!\left(N^{-2/5}(\ln(2N))^{4/5}\right).
~~~

Thus $`I_N/Q_N\to1`$ at every scale if $`h=0`$ and tends to zero at every scale if $`h>0`$. A uniform upper bound on the positive integral in (1) at one fixed lower endpoint and all finite upper endpoints would give a positive lower bound on $`h`$. The upper estimate for the unrestricted scores remains open. [Earlier integral and dyadic average](a-positive-cusp-integral-for-the-remaining-decrease-of-the-minimum-score.md)
