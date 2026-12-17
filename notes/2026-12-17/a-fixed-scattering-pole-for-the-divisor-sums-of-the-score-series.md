# A fixed scattering pole for the divisor sums of the score series

The benchmark for the first-drop Lambert series is a weight-two Eisenstein series of level 31. A late omission can make the two series exponentially close on every fixed disk inside the unit disk. At one fixed resonance of the modular surface, a quadratic expression in the actual series separates the possibilities uniformly. Its value is zero if every eligible index survives. If $`M`$ is the first missing index, its value lies between $`M^2/144`$ and $`16M^2`$. The same bounds apply to ordinary score thresholds at odd widths.

## The two sets of indices

Let $`G_n`$ minimize $`2^{\deg P}\|P^{[n]}\|_1`$ over the minimal polynomials of nontorsion algebraic units. Here $`P^{[n]}`$ raises every root to its $`n`$th power with multiplicities, and the norm sums the absolute coefficients. Write $`A_p=\{m\ge1:p\nmid m\}`$. Use either of the following sets $`S\subseteq A_p`$.

- For the degree-ten benchmark take $`p=31`$ and retain $`m`$ if $`G_{64m^6}/1024`$ is odd. If no smaller measure exists then $`S=A_{31}`$. Otherwise $`S`$ contains every eligible index below its first omission $`M`$ and $`\max S<(17/6)^{1/6}M<6M/5`$. The first omission in this sampling occurs at score width $`64M^6`$. A finite omission exists exactly when the benchmark loses somewhere on the original dyadic grid beginning at 64. [Parity, width and transition bound](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)
- For a fixed log-measure threshold $`0<h\le\log2`$ take $`p=2`$ and retain each odd $`m`$ with $`G_m\ge e^{hm}`$. Every nontorsion unit has log measure at least $`h`$ exactly when $`S=A_2`$. Otherwise $`S`$ is finite. At the first omission $`M`$ a winner of degree $`d`$ and log measure $`H`$ satisfies $`2^de^{MH}\le G_M<e^{hM}`$. At every $`j\ge2M`$ the same polynomial scores at most $`4^de^{jH}<e^{hj}`$, so $`\max S<2M`$. These bounds follow from $`\mathcal M(P^{[j]})\le\|P^{[j]}\|_1\le2^d\mathcal M(P^{[j]})`$. [Ordinary odd widths and the score bounds](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md)

Both sets contain one. For $`q=e^{2\pi iz}`$ define the actual Lambert series

~~~math
 L_S(z)=\frac{p-1}{24}+\sum_{m\in S}\frac{mq^m}{1-q^m}.
~~~

For $`S=A_p`$ this is exactly $`(pE_2(pz)-E_2(z))/24`$. Its weight is two on $`\Gamma_0(p)`$. For finite $`S`$ it is a rational function of $`q`$. On $`|q|\le r<1`$ the maximum absolute difference from the benchmark lies between $`Mr^M`$ and $`C_rMr^M`$. Evaluate at $`q=r`$ for the lower bound. For the upper bound sum $`m r^m/(1-r)`$ over $`m\ge M`$. Thus closeness on a compact disk alone gives no uniform cutoff. [The level-31 transformation and the cusp expansion of the finite series](../2026-12-15/the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md)

## A nonnegative quantity at a fixed frequency

Fix the first nontrivial zeta zero $`\rho=1/2+i\gamma`$ with positive ordinate, $`\gamma=14.1347\ldots`$. Any critical-line zero with positive ordinate works, with the same bounds below. For each positive integer $`r`$ set

~~~math
 F_{S,r}(t)=\sum_{\substack{m\in S\\r\mid m}}\frac{m}{e^{mt}-1},\qquad
 I_{S,r}=\frac{\int_0^\infty t^\rho\big(F_{S,r}(t)-4F_{S,r}(2t)\big)\,dt}
 {(1-2^{1-\rho})\Gamma(1+\rho)\zeta(1+\rho)},\qquad
 J_S=\sum_{r\ge1}r^2|I_{S,r}|^2 .
~~~

These use precisely the part sizes and weights of $`L_S`$. In particular its positive Fourier coefficients $`a_n=\sum_{m\mid n}m\mathbf1_S(m)`$ recover the retained parts by ordinary Möbius inversion. [Location of the first zero](https://www.lepp.cornell.edu/~leclair/Riemann_Colloq.pdf#page=11)

For $`\Re w>1`$ let $`D_{S,r}(w)=\sum_{m\in S,\,r\mid m}m^{-w}`$. In the finite case this is entire. In the full case it is zero for $`p\mid r`$ and otherwise equals $`r^{-w}(1-p^{-w})\zeta(w)`$. In both cases,

~~~math
 I_{S,r}=D_{S,r}(\rho).
~~~

Indeed, the Mellin integral for $`F_{S,r}(t)`$ with weight $`t^w`$ equals $`\Gamma(1+w)\zeta(1+w)D_{S,r}(w)`$ for $`\Re w>1`$. Subtracting the dilation introduces $`1-2^{1-w}`$. For finite $`S`$ the difference is $`O_{S,r}(t^{-1})`$ near zero. For full $`S`$ with $`p\nmid r`$, use $`F_{A_p,r}(t)=r F_{A_p,1}(rt)`$. The weight-two transformation gives $`F_{A_p,1}(t)=(1-1/p)\zeta(2)t^{-2}+O_p(1)`$ at zero, and the dilation cancels the leading term. All the integrands decay exponentially at infinity. This continues the subtracted identity to $`\Re w>0`$ with any removable singularity filled in. Its denominator is nonzero at $`\rho`$. Each displayed integral defining $`I_{S,r}`$ converges absolutely. [Eisenstein transformation formula](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20)

At the benchmark every $`I_{S,r}`$ vanishes, by the zeta factor. After a drop, all but finitely many vanish and

~~~math
       \max\{1,M^2/144\}\ \le\ J_S\ \le\ 16M^2.                       \tag{1}
~~~

For the lower bound, take an eligible $`r`$ in $`[2M/3,M)`$. It belongs to $`S`$. At level 31 its next multiple is at least $`4M/3>\max S`$. At level two its next *odd* multiple is at least $`2M>\max S`$. In either case $`I_{S,r}=r^{-\rho}`$, so this divisor contributes exactly $`r`$ to $`J_S`$, independently of the phase. The interval contains at least $`M/6-1`$ eligible integers because one of every two consecutive integers is eligible. For $`M\ge12`$ these contributions sum to at least $`M^2/18`$. For every finite $`S`$ the divisor $`r=\max S`$ also contributes exactly $`r\ge1`$, covering smaller $`M`$ in (1). For the upper bound, every divisor that contributes is below $`2M`$ and

~~~math
 |I_{S,r}|\le r^{-1/2}\sum_{k\le 2M/r}k^{-1/2}
                    \le 2\sqrt{2M}/r .
~~~

Each term of $`J_S`$ costs at most $`8M`$. This proves (1) for arbitrary behavior between the first omission and the last survivor.

## The same quantity in the Eisenstein constant term

For $`\Re w,\Re v>2`$ form the absolutely convergent series

~~~math
 B_S(w,v)=\sum_{r\ge1}r^2D_{S,r}(w)D_{S,r}(v)
         =\sum_{m,n\in S}\frac{\sum_{r\mid\gcd(m,n)}r^2}{m^w n^v}.
~~~

For finite $`S`$ it is entire. For full $`S=A_p`$ it equals

~~~math
 (1-p^{-w})(1-p^{-v})\zeta(w)\zeta(v)
 (1-p^{2-w-v})\zeta(w+v-2).
~~~

Both continuations are regular at $`(w,v)=(\rho,\bar\rho)`$ and give exactly $`J_S`$ there. In particular $`w+v-2=-1`$ at that point.

Let $`E(z,s)`$ be the primitive, weight-zero Eisenstein series on the full modular group, normalized so that the first term of its constant Fourier coefficient is $`y^s`$ for $`y=\Im z`$. Multiply it by $`B_S(2s,2s-2i\gamma)`$. The resulting family is invariant in $`z`$ for either set of scores. The coefficient multiplying $`y^{1-s}`$ is

~~~math
        B_S(2s,2s-2i\gamma)\,
        \frac{\Lambda(2s-1)}{\Lambda(2s)},\qquad
        \Lambda(w)=\pi^{-w/2}\Gamma(w/2)\zeta(w).
~~~

At $`s=\rho/2`$ the numerator $`\Lambda(\rho-1)=\Lambda(2-\rho)`$ is nonzero. If $`S`$ is full, the zeta factors of $`B_S`$ cancel the scattering pole. If $`S`$ is finite, (1) shows that the pole persists with its full multiplicity. The ratio of its leading Laurent coefficient to that of the unweighted scattering coefficient is exactly $`J_S`$. This proves an all-width test at a single prescribed pole, including early first omissions. The varying object is the arithmetic coefficient of the Eisenstein series. The modular surface and its own scattering coefficient are fixed. [Müller, equations for the constant term and completed zeta function](https://www.math.uni-bonn.de/people/mueller/papers/zeros.pdf#page=2)

There is also a direct lattice sum for this family. Set $`v=2s-2i\gamma`$ and $`g=\gcd(|c|,|d|)`$. In the domain of absolute convergence it is

~~~math
 \frac12\sum_{\substack{(c,d)\ne(0,0)\\g\in S}}
       \frac{y^s}{|cz+d|^{2s}}
       \sum_{n\in S}\frac{\sum_{r\mid\gcd(g,n)}r^2}{n^v}.
~~~

An integral unimodular change of basis preserves $`g`$. Factoring $`g`$ out of each vector leaves the primitive Eisenstein series and gives the multiplier $`B_S(2s,v)`$ above.

## A sufficient bound for a positive gap

Write $`J(h)`$ for the quantity at the ordinary odd widths. If there is a positive log-measure gap then $`J(h)=0`$ for all sufficiently small positive $`h`$. If the infimum is zero, every such threshold has an omission, and

~~~math
 \liminf_{h\downarrow0}
 \frac{h^{1/3}\log J(h)}{\log(1/h)}
 \ \ge\ \frac{2}{3\sqrt[3]{4}} .
~~~

Indeed take a winner at the first missing odd width. Its log measure $`H<h`$ and its degree $`d`$ tends to infinity as $`h\downarrow0`$ by finiteness in bounded degree and measure and Kronecker's theorem. We have $`Mh>d\log2`$. Voutier's lower bound gives $`\log d>(4h)^{-1/3}\log\log d`$ for large $`d`$. First using $`\log\log d\ge1`$ yields $`\log\log d\ge \tfrac13\log(1/h)-O(1)`$. Substituting this back and using $`\log J(h)\ge 2\log M-\log144`$ proves the bound. [Voutier's effective height bound](https://arxiv.org/abs/1211.3110)

Consequently a bound $`J(h_j)=O(h_j^{-C})`$ for any fixed $`C\ge0`$ along even one sequence $`h_j\downarrow0`$ would prove a positive gap. For the sharp degree-ten benchmark, $`J_S<1`$ would suffice. The known Eisenstein transformation law supplies the zero on the full set of indices. An independent upper bound for these integrals of the unrestricted minima remains open.
