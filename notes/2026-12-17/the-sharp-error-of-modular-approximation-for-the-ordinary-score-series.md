# The sharp error of modular approximation for the ordinary score series

For a minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ have the $`m`$th powers of its roots with multiplicity. Write $`M(P)`$ for its Mahler measure, $`d`$ for its degree and $`\|\cdot\|_1`$ for the sum of absolute coefficients. Set

~~~math
 g_m=\ln\min_P 2^d\|P^{[m]}\|_1,\qquad h=\inf_P\ln M(P),\qquad
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m}.
~~~

The level-two Eisenstein series $`E(z)=(2E_2(2z)-E_2(z))/24`$ has nonconstant part $`E_0(q)=\sum_{m\ge1}m q^m/(1+q^m)`$, with $`q=e^{2\pi iz}`$. The actual scores determine how closely any fixed classical modular form can approximate $`B`$, over the entire circle as it approaches the boundary. Three real values give the exact leading error. [Weight-two Eisenstein series, Stein](https://wstein.org/books/modform/modform/eisenstein.html)

## The three values

For $`X\ge2`$ put $`r=e^{-1/X}`$ and define

~~~math
 D(X)=2B(r^2)-B(r)-B(-r)
     =\sum_{m\ge1}\frac{2g_m-g_{2m}}{\sinh(2m/X)}.                         \tag{1}
~~~

The same expression for $`E`$ vanishes identically. Its coefficients satisfy the level-two equation $`U_2 E=E`$, where $`U_2`$ takes the coefficient at $`2n`$ to index $`n`$. In general, if $`b_n=[q^n]B`$ and $`n=2^v w`$ with $`w`$ odd, expanding the Lambert kernel gives

~~~math
 b_n-b_{2n}=\sum_{e\mid w}(2g_{2^v e}-g_{2^{v+1}e}).
~~~

Multiply by $`2r^{2n}`$ and sum. The odd cofactors sum to $`1/\sinh(2m/X)`$, proving (1). All rearrangements converge absolutely. Testing a winner of degree $`d_m`$ at the doubled width gives $`2g_m-g_{2m}\ge d_m\ln2`$: the product of the polynomial at $`T`$ and $`-T`$ has coefficient norm at most the square of its original norm.

**Theorem.** Write $`\|L\|_r=\sup_{|q|=r}|L(q)|`$. The following extended limit exists and equals the best asymptotic error among fixed modular models,

~~~math
 \lim_{X\to\infty}\frac{D(X)}{X\ln X}
 =\inf_F\liminf_{X\to\infty}\frac{\|B-F\|_r}{X\ln X}
 =\lim_{X\to\infty}\frac{\|B-hE\|_r}{X\ln X}.                            \tag{2}
~~~

The infimum may include finite sums of integral-weight, finite-depth quasimodular forms on fixed congruence subgroups, holomorphic on the upper half-plane and at their cusps, with period one for the sum. This includes constants. Replacing the lower limit by an upper limit gives the same infimum.

* If no unit has smaller measure than the degree-ten Lehmer polynomial, the value in (2) lies in $`[\,\tfrac{11}{2}\ln2,\,8\ln2\,)`$.
* If any unit has smaller measure, the value is at least $`28\ln2`$.
* It is finite exactly when some unit attains $`h`$. In that case the radius-by-radius error obeys $`\|B-hE\|_r=D(X)+O(d_0X)`$, where $`d_0`$ is the least attaining degree and the implied constant is absolute.

An analytic bound $`D(X)/(X\ln X)\le K`$ along any unbounded sequence gives a finite degree cutoff. Indeed, once attainment is known, every sufficiently late winner has measure $`e^h`$ and degree at least $`d_0`$, so its excess $`g_m-mh`$ lies between $`d_0\ln2`$ and $`2d_0\ln2`$. The odd mean in the proof below gives $`d_0\le\lfloor 2K/\ln2\rfloor`$. Testing degrees through this bound then suffices to find the global minimum. In particular a bound strictly below $`28\ln2`$ excludes every first drop. The arithmetic upper bound for unrestricted winners remains open.

The numerical separation uses the earlier torus integral and the low-degree census. The new assertions identify the positive average with the failure of the level-two identity for $`B`$ and show that it gives the sharp approximation error over the entire circle. [Benchmark integral and ordinary-width comparison](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#the-degree-ten-value) · [Mossinghoff, Rhin and Wu, Minimal Mahler Measures](https://www.tandfonline.com/doi/abs/10.1080/10586458.2008.10128872)

## A finite-radius bound from root squaring

Suppose $`0\le a_m\le A`$ and $`a_{2m}\le 2a_m`$ at every index. Write $`L_a(q)=\sum_{m\ge1}a_m q^m/(1+q^m)`$. With absolute implied constants,

~~~math
 \|L_a\|_r
 =-L_a(-r)+O(AX)
 =X\sum_{\substack{\ell\le X\\ \ell\ {\rm odd}}}\frac{a_\ell}{\ell}
       +O(AX).                                                             \tag{3}
~~~

At $`-r`$ the odd terms are $`-a_m/(e^{m/X}-1)`$ and the even terms contribute $`O(AX)`$. On $`m\le X`$ one has $`1/(e^{m/X}-1)=X/m+O(1)`$. The tail $`m>X`$ costs $`O(AX)`$ at every phase.

For the upper bound put $`q=r e^{i\theta}`$ and call $`m\le X`$ resonant when its angular distance $`\mathop{\mathrm{dist}}(m\theta,\pi+2\pi\mathbb Z)`$ is at most $`\sqrt{m/X}`$. Outside these arcs the absolute kernel is $`O(\sqrt{X/m})`$. Indeed $`|e^{m/X}+e^{im\theta}|^2`$ equals $`\big(e^{m/X}-1\big)^2+2 e^{m/X}(1+\cos(m\theta))`$. All nonresonant terms together cost $`O(AX)`$.

Partition the resonant indices by their odd part $`\ell`$. If $`m_0=2^k\ell`$ is the first one in its chain, its contribution is at most $`Xa_{m_0}/m_0\le Xa_\ell/\ell`$. For any later resonant index $`m=2^j m_0`$, with $`j\ge1`$, doubling sends $`\pi`$ to zero modulo $`2\pi`$. Thus the distance of $`m\theta`$ from zero is at most $`2^j\sqrt{m_0/X}`$. Resonance also makes this distance at least $`\pi-\sqrt{m/X}\ge\pi-1`$. In particular $`2^j\ge(\pi-1)\sqrt{X/m_0}`$. Summing $`AX/(2^j m_0)`$ over the remaining indices costs $`O(A\sqrt{X/m_0})`$ in this chain. Summing over all $`\ell\le X`$ costs $`O(AX)`$ because $`m_0\ge\ell`$. This proves (3), including uniformity in the angle.

Equation (1) works for $`L_a`$ with $`u_m=2a_m-a_{2m}`$. Here $`0\le u_m\le2A`$. Replacing $`1/\sinh(2m/X)`$ by $`X/(2m)`$ on $`m\le X`$ and dropping the tail costs $`O(AX)`$. The harmonic sum telescopes,

~~~math
 \sum_{m\le X}\frac{u_m}{2m}
 =\sum_{\substack{m\le X\\m\ {\rm odd}}}\frac{a_m}{m}
   -\sum_{\substack{X\lt n\le 2X\\n\ {\rm even}}}\frac{a_n}{n}.
~~~

The last sum is $`O(A)`$. This proves that the three evaluations also give (3) up to $`O(AX)`$, without any hypothesis about averages of the $`a_m`$.

## Applying the estimate to the minima

The elementary bounds $`m\ln M(P)\le\ln\|P^{[m]}\|_1\le m\ln M(P)+d\ln2`$ give $`g_m/m\to h`$. Put $`a_m=g_m-mh`$. Then $`a_m\ge d_m\ln2`$ and $`a_{2m}\le2a_m`$. At all possible values of $`h`$, one has $`\|B-hE\|_r=o(X^2)`$. Indeed $`a_m=o(m)`$, $`\sum m/(e^{m/X}-1)=O(X^2)`$, and a fixed initial segment costs $`O(X)`$.

If $`d_0`$ attains the infimum, testing its polynomial gives $`a_m\le2d_0\ln2`$ for every $`m`$. The constant term $`h/24`$ changes the circle error by at most $`h/24=O(1)`$. Applying (3) proves the stated finite-radius estimate. The odd subsequence of $`a_m`$ has a Cesàro mean $`C_{\rm odd}`$: the finite pool of eventual winners gives $`a_m=f(m\theta)+O(\rho^m)`$ for a continuous function on a torus and $`0<\rho<1`$. Odd multiples are equidistributed on the translate by $`\theta`$ of the closure of the even multiples. Harmonic summation in (3) now makes the value in (2) exactly $`C_{\rm odd}/2`$. [Finite-pool formula and equidistribution](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#why-the-limit-exists-at-every-attained-infimum)

On the benchmark branch the torus is connected and the odd mean equals the benchmark integral, between $`11\ln2`$ and $`16\ln2`$ with a strict upper endpoint. After a drop every sufficiently late winner has log measure below the benchmark, by testing one fixed smaller unit at large widths. Such a winner has degree at least 56 by the low-degree comparison. This gives the lower bound on the odd mean. If $`h`$ is unattained then $`d_m\to\infty`$: a bounded-degree subsequence of winners would have bounded measure and hence range over a finite coefficient box, giving a recurring polynomial attaining $`h`$. In this case $`2g_m-g_{2m}\to\infty`$ and (1) divided by $`X\ln X`$ tends to infinity, since the sum of the kernel is $`\tfrac12 X\ln X+O(X)`$.

## A lower bound for the first-drop width from one radius

Write $`t_m=\ln(2^{10}\|P_0^{[m]}\|_1)`$ for the benchmark scores, $`\lambda=\ln M(P_0)`$ and $`u_m^0=2t_m-t_{2m}`$. For $`u_m=2g_m-g_{2m}`$ the excess $`u_m-u_m^0`$ is nonnegative at every ordinary width $`m\ge4096`$. Indeed, if $`g_m=t_m`$, then $`g_{2m}\le t_{2m}`$ suffices. At a strict loss the ordinary low-degree comparison forces a winning degree at least 56, so $`u_m\ge56\ln2`$. The benchmark bounds $`m\lambda+10\ln2\le t_m\le m\lambda+20\ln2`$ give $`u_m^0\le30\ln2`$. Thus every strict loss at these widths contributes at least $`26\ln2`$ to the excess. [Ordinary-width comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

Define the corrected difference from the benchmark at the same radius by

~~~math
 R(X)=\sum_{m\ge4096}\frac{u_m-u_m^0}{\sinh(2m/X)} .
~~~

Equivalently, subtract the benchmark version of (1) from the actual three values and remove the first 4095 terms. If there is a first dyadic loss at width $`n\ge64`$, put $`M=\max(4096,4n)`$. Then at every $`X\ge2`$,

~~~math
                R(X)\ge 13(\ln2) X\ln\coth(M/X).                         \tag{4}
~~~

To see the onset at ordinary widths, take a winner at $`n`$ of degree $`d`$ and log measure $`H`$. The dyadic comparison gives $`d\ge56`$, while $`nH+d\ln2\le g_n<t_n\le n\lambda+20\ln2`$. Therefore at each integer $`m\ge4n`$ testing this unit gives $`g_m\le mH+2d\ln2<m\lambda`$, since $`4(d-20)>2d`$. All such widths lose to the benchmark. Retain the terms $`m\ge M`$ in the positive excess and integrate the decreasing kernel from $`M`$ to infinity to obtain (4). [Dyadic first-loss degree](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

In particular a bound $`R(X)\le A X`$ with $`A>0`$ at a **single** radius places any first dyadic loss at

~~~math
 n\ge \frac X4\mathop{\mathrm{arctanh}}
            \left(\exp[-A/(13\ln2)]\right)
~~~

whenever the right side exceeds 1024. This conclusion concerns the index of an actual loss. Obtaining an upper bound of this size on an unbounded sequence of radii remains open.

## Optimality among fixed modular forms

At either rational cusp $`q=1,-1`$ the radial expansion of any allowed $`F-hE`$ is a finite Laurent polynomial in $`X`$ up to an exponentially small error. This follows by taking its finite-depth transformation to that cusp and using its holomorphic Fourier expansions there. A subsequence with $`\|B-F\|_r=O(X\ln X)`$ therefore forces $`F-hE=O(X)`$ radially at both cusps, since $`B-hE=o(X^2)`$ uniformly. [Quasimodular transformations, Zagier, §5.3](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=59)

In the attained case the value at $`-r`$ in (3) already forces the lower limit for every such $`F`$ to be at least $`C_{\rm odd}/2`$. The fixed model $`hE`$ achieves it uniformly on the circle. In the unattained case, the two evaluations of the residual satisfy

~~~math
 (B-hE)(r)-(B-hE)(-r)
 =\sum_{m\ {\rm odd}}\frac{a_m}{\sinh(m/X)}.
~~~

Here $`a_m\to\infty`$, so the right side divided by $`X\ln X`$ tends to infinity by the odd harmonic sum. The $`O(X)`$ terms of a modular model cannot absorb this difference. This proves (2) in every case. In particular the ordinary log-score series has a genuine leading Eisenstein approximation, while its positive secondary error excludes exact classical quasimodularity.
