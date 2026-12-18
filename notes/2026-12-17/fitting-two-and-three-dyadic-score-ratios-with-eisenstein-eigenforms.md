# Fitting two and three dyadic score ratios with Eisenstein eigenforms

Let $`P`$ run over the minimal polynomials of nontorsion algebraic units. Let $`P^{[n]}`$ have the $`n`$th powers of its roots with multiplicity, and let $`\|\cdot\|_1`$ sum the absolute coefficients. Write $`G_n`$ for the minimum of $`2^{\deg P}\|P^{[n]}\|_1`$, and $`T_n`$ for the score of the degree-ten Lehmer polynomial alone. Put

~~~math
 u_n=G_n/T_n,\qquad h=\inf_P\log M(P),\qquad
 \delta=\log\tau-h,
~~~

where $`\tau`$ is the benchmark's Mahler measure. The arithmetic inputs are $`\log u_n=-\delta n+o(n)`$ and eventual equality $`u_n=1`$ when $`\delta=0`$. A first drop on the dyadic grid occurs exactly when $`\delta>0`$. [Score asymptotics and benchmark equality](modular-and-holonomic-tests-for-the-benchmark-normalized-score-series.md#arithmetic-input) · [Dyadic comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Take the normalized holomorphic Eisenstein eigenforms of integral weight $`k\ge1`$ and odd level given by the primitive-character divisor formula. For $`n=2^j`$, $`j\ge1`$, let $`K_j`$ be the infimum over these forms $`f=\sum a_m q^m`$ and scalars $`c>0`$ of

~~~math
 \max_{0\le i\le2}
 \max\left\{\frac{c|a_{2^i n}|}{u_{2^i n}},
            \frac{u_{2^i n}}{c|a_{2^i n}|}\right\}.
~~~

A zero at any sampled index gives infinite error. The form, its weight and level, and its scale may change with $`j`$.

**Theorem.** For any two positive targets at $`n,2n`$, the infimum of their multiplicative fitting error is one. For the three score ratios at $`n,2n,4n`$,

~~~math
 \lim_{j\to\infty}2^{-j}\log K_j=\frac{\delta}{2}.
~~~

If $`\delta=0`$, then $`K_j\to1`$. If $`\delta>0`$, the sharper asymptotic is $`K_j=(1+o(1))\sqrt{u_n/(2u_{2n})}`$. Thus an independent bound $`\liminf_j 2^{-j}\log K_j<(\log\tau)/2`$ would give a positive gap. An independent bound $`\log K_j=o(2^j)`$ along an unbounded sequence would exclude a first drop. Both estimates for the actual scores remain open.

## The Hecke recurrence gives the lower bound

For primitive characters $`\chi,\psi`$ of odd conductors with the required parity, the normalized positive coefficients are $`a_m=\sum_{d\mid m}\chi(m/d)\psi(d)d^{k-1}`$. Write $`\alpha=\chi(2)`$ and $`\beta=2^{k-1}\psi(2)`$. Then $`A_j=a_{2^j}=\sum_{b=0}^j\alpha^{j-b}\beta^b`$, hence $`A_{j+2}=(\alpha+\beta)A_{j+1}-\alpha\beta A_j`$. Since $`|\alpha|=1`$ and $`|\beta|\ge1`$,

~~~math
 |A_j|\le2|A_{j+1}|+|A_{j+2}|,\qquad
 K_j^2\ge\frac{u_n}{2u_{2n}+u_{4n}}.
~~~

The same inequality applies after multiplying by $`c`$. Under a first drop $`u_{4n}/u_{2n}\to0`$. [Eisenstein eigenforms and their positive coefficients, Stein](https://wstein.org/books/modform/modform/eisenstein.html)

## Weight one attains the asymptotic rate

Use the weight-one form induced by the trivial character and an odd primitive character $`\psi`$. With $`\psi(2)=e^{2i\theta}`$ its dyadic coefficient magnitudes are $`s_j(\theta)=|\sin((j+1)\theta)/\sin\theta|`$. The available angles are dense modulo $`\pi`$. Indeed, for each $`m\ge3`$, the residue $`2`$ has order $`m`$ modulo $`2^m-1`$, and $`-1`$ lies outside its cyclic subgroup since its positive powers up to exponent $`m-1`$ are smaller than $`2^m-2`$. Prescribe any $`m`$th root of unity at $`2`$ and $`-1`$ at $`-1`$. This character on the subgroup extends to the entire finite abelian group by adjoining generators one at a time and taking roots of unity for their values. Its inducing primitive character retains both values and has odd conductor. [Weight-one Eisenstein series, Diamond and Im, Example 2.2.4](https://wstein.org/msri06/stein/Diamond-Im-Modular_forms_and_modular_curves.pdf#page=8)

Between $`\theta=\pi/(j+2)`$ and $`\pi/(j+1)`$ the continuous ratio $`s_{j+1}/s_j`$ runs from zero to infinity. Density and rescaling give the two-target assertion. If $`\delta=0`$, the three targets are eventually one. At $`\theta=\pi/(2(j+2))`$ both outer magnitudes are $`\cos\theta`$ times the middle one. Rescaling gives $`1\le K_j\le(\cos\theta)^{-1/2}\to1`$.

For $`\delta>0`$ set $`\theta_0=\pi/(j+3)`$ and $`x=(j+3)(\theta-\theta_0)`$. At $`x=0`$ the three magnitudes are $`2\cos\theta_0,1,0`$. Throughout $`0\le x\le\theta_0/8`$ the first two stay bounded above and below by positive absolute constants, since their numerators are $`\sin(2\theta-x)`$ and $`\sin(\theta-x)`$. The third is $`\sin x/\sin\theta`$. Choose the scale

~~~math
 c(\theta)=\sqrt{\frac{u_nu_{2n}}{s_j(\theta)s_{j+1}(\theta)}}.
~~~

Now $`u_{4n}/\sqrt{u_nu_{2n}}\to0`$. Continuity gives an $`x`$ in the displayed interval with $`c(\theta)s_{j+2}(\theta)=u_{4n}`$, since $`s_{j+2}`$ is bounded below at its right endpoint. At such an $`x`$ we have $`x/\theta_0\to0`$, so $`s_j/s_{j+1}\to2`$. The first two errors are balanced by the scale and both equal $`\sqrt{u_n s_{j+1}/(u_{2n}s_j)}`$ for all large $`j`$. Approximation by available character angles preserves this upper bound for the infimum. Together with the recurrence inequality it gives the sharp asymptotic.
