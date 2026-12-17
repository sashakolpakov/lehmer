# The ordinary score series at rational cusps on every scale

The Lambert series of the actual minimum log scores has two radial profiles at roots of unity, distinguished by the parity of their order. Both estimates hold on every sufficiently large scale, including when the infimum of the log measures is zero. Comparing two points on the same circle gives a sufficient inequality for a positive gap. That inequality remains open.

Let $`G_m=\min_P2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The powered polynomial retains the multiplicities of the powered roots. Put $`g_m=\ln G_m`$, $`h=\inf_P\ln M(P)`$ and

~~~math
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad
 D(q)=\sum_{m\ge1}g_m\frac{q^m}{1-q^m},\qquad
 E(q)=\sum_{m\ge1}m\frac{q^m}{1+q^m}.
~~~

With $`q=e^{2\pi iz}`$, adding $`1/24`$ to $`E`$ gives the weight-two Eisenstein series $`(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$, by expansion of the divisor sums. [Weight-two Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html) · [Score inequalities](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## Transfer between cusps

Take $`X\ge2`$, $`|t|\le1`$, $`v=1-it`$, $`z_X=e^{-v/X}`$, and any primitive $`c`$th root of unity $`\xi`$. Uniformly in these choices,

~~~math
 B(\xi z_X)=
 \begin{cases}
 B(z_X^c),&c\ \mathrm{odd},
 \\ -D(z_X^c),&c\ \mathrm{even}
 \end{cases}
 +O\!\left(X^{8/5}\ln^{4/5}(2X)+cX\ln(2X)\right).                  \tag{1}
~~~

For $`E`$ the same formula with weights $`m`$ has error $`O(cX\ln(2X))`$. For each fixed $`0<\epsilon<1/5`$ the first estimate gives a relative power saving at $`t=0`$ uniformly through $`c\le X^{1/5-\epsilon}`$. In fact $`B(\xi z_X)`$ has no zeros anywhere on the indicated arcs for these denominators and all sufficiently large $`X`$. Every root of unity is a singularity of $`B`$, so the unit circle is a natural boundary in the Fourier variable.

To prove (1), expand the plus kernel as a sum over $`j\ge1`$ with sign $`(-1)^{j-1}`$. The terms with $`c\mid j`$ give the displayed main term exactly. For the others use the increasing concave envelope

~~~math
 F(x)=\min_P\big(x\ln M(P)+(\deg P)\ln2\big),\qquad e_m=g_m-F(m)\ge0.
~~~

The phase estimate for the unrestricted minima gives $`\sum_{M\le m<2M}e_m\ll M^{8/5}\ln^{4/5}(2M)`$. It allows the winning polynomial to change at every width. The total error over the remaining terms is at most $`\sum_m e_m/(e^{m/X}-1)\ll X^{8/5}\ln^{4/5}(2X)`$. A dyadic block below $`X`$ costs $`O(X M^{3/5}\ln^{4/5}(2M))`$ and the blocks above $`X`$ have exponential decay. [Unconditional phase estimate and proof](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#estimating-all-the-switching-minima-on-a-dyadic-interval)

The envelope satisfies $`F(m)=O(m)`$ and its nonnegative first differences are bounded by concavity. For $`j\le X`$ the sequence $`F(m)e^{-jvm/X}`$ has total variation $`O(X/j)`$ by differencing its factors and summing geometric series. For $`c\nmid j`$ the partial sums of $`\xi^{jm}`$ have modulus $`O(c)`$. Partial summation and the harmonic sum over $`j\le X`$ give the second error in (1). The terms with $`j>X`$ cost $`O(X)`$ even in absolute value by $`F(m)=O(m)`$. Taking $`F(m)=m`$ gives the assertion for $`E`$.

Put $`Y=X/c`$ and $`P_*(Y)=(\ln\ln Y/\ln Y)^3`$ for large $`Y`$. Both real main terms have absolute value $`\gg Y^2P_*(Y)`$. In fact every winning degree is $`O(m)`$ by comparison with one fixed polynomial. Louboutin's degree bound, together with positive separation from one in bounded degree, gives $`g_m/m\ge(9/4-o(1))P_*(m)`$. Restricting to $`Y\le m\le2Y`$ suffices. The error divided by this lower bound decays as a power of $`X`$ in the stated range. At each fixed root the radial values diverge in modulus. The roots are dense. [Louboutin's bound in Smyth's survey, section 4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## The full complex arcs

Write $`S`$ for $`B`$ or $`D`$. For $`Y\ge2`$ one has

~~~math
 \Re\!\left(v^2 S(e^{-v/Y})\right)
 \ge S(e^{-1/Y})-O\!\left(Y^{8/5}\ln^{4/5}(2Y)\right).              \tag{2}
~~~

For weights $`F(m)`$ the error here is only $`O(Y\ln(2Y))`$. Write the nonnegative nonincreasing differences $`F(m+1)-F(m)`$ as the sum of their limit and the tails of their successive drops. This gives $`F(m)=F(0)+b m+\sum_{s\ge1} b_s\min(m,s)`$ with $`b,b_s\ge0`$ and $`b+\sum b_s=O(1)`$. The constant costs $`O(Y\ln(2Y))`$. For a truncated linear weight, geometric summation gives the rotated kernel, to absolute error $`O(Y)`$ uniformly in $`s`$,

~~~math
 Y^2\sum_{j\ge1}\frac{\epsilon_j}{j^2}(1-e^{-jvs/Y}).
~~~

Here $`\epsilon_j=1`$ for $`D`$ and $`\epsilon_j=(-1)^{j-1}`$ for $`B`$. Indeed the generating series of $`\min(m,s)`$ at $`u`$ is $`u(1-u^s)/(1-u)^2`$. Replace $`e^{-w}/(1-e^{-w})^2`$ by $`w^{-2}`$ at $`w=jv/Y`$. The difference is bounded for $`j\le Y`$ by the expansion at zero, and the summed absolute cost for $`j>Y`$ is $`O(Y)`$. Sending $`s`$ to infinity gives the linear weight.

The real part of the last series is minimized at $`t=0`$. For $`D`$ this holds term by term. For $`B`$ put $`r=e^{-s/Y}`$. The derivative in $`\theta`$ of $`\sum_{j\ge1}(-1)^{j-1}r^j(1-\cos j\theta)/j^2`$ is $`\arg(1+re^{i\theta})`$. It is nonnegative on $`[0,\pi]`$, and the series is even and periodic. Summing over the positive mixture proves the envelope estimate. Restoring $`g_m`$ on both sides costs the phase error in (1). Equations (1) and (2) give a positive rotated real part on odd-order arcs and a negative one on even-order arcs throughout the stated range.

## A sufficient inequality at two points of one circle

Put $`R=B/E`$ wherever the denominator is nonzero. Start with $`X_0=32`$. Given $`X_{j-1}`$, take $`c_j`$ to be a nearest odd integer to $`\max(3,X_{j-1}^{1/4}/\ln^3 X_{j-1})`$, taking the larger in a tie, and set $`X_j=c_jX_{j-1}`$. Put $`r_j=e^{-1/X_j}`$ and $`\xi_j=e^{2\pi i/c_j}`$. Then $`X_j\sim X_{j-1}^{5/4}/\ln^3 X_{j-1}`$ and $`\ln X_j/\ln X_{j-1}\to5/4`$. The angular difference obeys

~~~math
 h=0\quad\Longrightarrow\quad
 \limsup_{j\to\infty}
 \frac{\Re R(\xi_j r_j)-R(r_j)}{P_*(X_j)}
 \ \ge\ \frac{549}{256}.                                             \tag{3}
~~~

In particular a one-sided upper bound $`\Re R(\xi_jr_j)-R(r_j)\le K/(\ln X_j)^3`$ for all sufficiently large $`j`$, with any fixed $`K`$, proves a positive gap. A two-radius test at a fixed scale ratio required a fourth logarithmic power. The two angles in (3) sample scales with a growing ratio. [Fixed-ratio test](fitting-the-first-drop-score-at-three-real-arguments.md#a-weaker-estimate-at-two-positive-arguments-suffices-for-a-positive-gap)

For the proof write $`A(X)=R(e^{-1/X})`$. The real denominator is asymptotic to $`(\pi^2/12)X^2`$ by Riemann summation. Since $`g_m=O(m)`$ the ratio is bounded. Applying (1) to numerator and denominator gives

~~~math
 R(\xi_jr_j)=A(X_{j-1})+
 O\!\left((\ln X_j)^{-4}\right).
~~~

Indeed the first error in (1) divided by the real denominator is of order at most $`(\ln X_j)^{-4}`$ and the second is smaller. In particular the denominator is nonzero eventually. Also $`A(X)\to h`$ since $`g_m/m\to h`$ and every finite prefix has vanishing probability under weights proportional to $`m/(e^{m/X}+1)`$. The same averaging gives $`\liminf A(X)/P_*(X)\ge9/4`$ by retaining $`\delta X\le m\le X/\delta`$ and then sending $`\delta`$ to zero.

If $`h=0`$, the sum of $`A(X_{j-1})-A(X_j)`$ over $`j>k`$ telescopes to $`A(X_k)`$. The successive ratios of $`P_*(X_j)`$ tend to $`(4/5)^3`$, so their tail beyond $`k`$ is asymptotic to $`P_*(X_k)/((5/4)^3-1)`$ by geometric comparison. A limsup strictly smaller than $`(9/4)((5/4)^3-1)=549/256`$ would contradict the lower bound for $`A(X_k)`$. The power-saving error between the angular and radial readings is negligible at this scale.

The cusp estimate controls the angular error. The remaining difference in (3) measures how much the actual minimum changes between two widths. An upper bound of the stated size would establish positivity of $`h`$. The next estimate treats the specific degree-ten benchmark using the Hecke operator at three. [First-drop threshold for the actual Hecke defect](how-closely-the-ordinary-score-series-satisfies-the-level-two-hecke-equation.md)

## A finite-width certificate for the first drop

Let $`P_0`$ be the degree-ten Lehmer polynomial, $`\lambda=\ln M(P_0)`$, $`t_m=\ln(2^{10}\|P_0^{[m]}\|_1)`$, and $`C`$ the same Lambert series as $`B`$ with weights $`t_m-g_m\ge0`$. Write $`k_m(s)=s^m/(1+s^m)`$. For $`0<s<1`$ and $`\omega=e^{2\pi i/3}`$ define

~~~math
 \begin{aligned}
 L(s)&=\frac13\sum_{a=0}^2 C(\omega^a s^{1/3})-C(s),
 \\ w_m(s)&=k_m(s)-k_m(s^3),\qquad Z(s)=\sum_{m\ge1}w_m(s),
 \\ W(s)&=3\,\frac{\sum_{m\ge1}m w_m(s)}{Z(s)} .
 \end{aligned}
~~~

Only the four readings defining the trace use the scores. The other quantities are explicit. At each individual radius the following implication holds.

~~~math
        L(s)\le42(\ln2) Z(s)
        \quad\Longrightarrow\quad
        \text{the first dyadic drop, if it exists, has width greater than }W(s)/4.
                                                                    \tag{4}
~~~

In particular the bound along any sequence $`s\uparrow1`$ rules out a first drop. Taking $`s=e^{-1/X}`$ gives $`W(s)\sim \pi^2 X/(3\ln2)`$. Thus the excluded interval of widths grows linearly with $`X`$.

To verify the extraction, expand the kernel in a second index $`j`$. Averaging over the three cube roots keeps precisely $`3\mid jm`$. Terms with $`3\mid j`$ give $`C(s)`$. The rest have $`3\mid m`$ and give the exact positive identity

~~~math
 L(s)=\sum_{m\ge1}(t_{3m}-g_{3m})w_m(s).
~~~

Replacing the log scores in the uncentered series by their Eisenstein weights $`m`$ gives $`3(E(s)-E(s^3))`$ under the same extraction. This is the weight-two Hecke relation at three. The asymptotic for $`W`$ follows by Riemann summation using $`\int_0^\infty (e^u+1)^{-1}du=\ln2`$ and $`\int_0^\infty u(e^u+1)^{-1}du=\pi^2/12`$.

Suppose the first loss on the dyadic grid starting at 64 is at $`D_0`$. Let a winner there have degree $`d`$ and log measure $`H`$. The established degree comparison gives $`d\ge56`$. Since $`G_{D_0}\ge2^d e^{D_0H}`$ and the benchmark score is at most $`2^{20}e^{D_0\lambda}`$, strict loss gives $`D_0(\lambda-H)>(d-20)\ln2`$. At every width $`k`$, testing this same winner gives $`g_k\le kH+2d\ln2`$, while $`t_k\ge k\lambda+10\ln2`$. The positive extraction gives

~~~math
 \frac{L(s)}{Z(s)}
 \ge W(s)(\lambda-H)+(10-2d)\ln2
 >\left((d-20)\frac{W(s)}{D_0}+10-2d\right)\ln2 .
~~~

If $`D_0\le W(s)/4`$ the expression in parentheses is at least $`2d-70\ge42`$, proving (4). If the benchmark persists, the weights $`t_k-g_k`$ vanish for every $`k\ge4096`$ by the ordinary-width comparison. The positive expression then gives $`L(e^{-1/X})=O(1/X)`$, since each remaining fixed-index kernel difference is $`O(1/X)`$. An independent upper estimate for the unrestricted scores in (4) remains open. [First-drop degree comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Ordinary-width benchmark comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

There is an exact leading term for the trace with no assumption on the outcome:

~~~math
 \lim_{X\to\infty}\frac{L(e^{-1/X})}{X^2}
             =\frac{2\pi^2}{9}(\lambda-h).                            \tag{5}
~~~

Indeed $`(t_{3m}-g_{3m})/(3m)\to\lambda-h`$ by the score bounds. In the positive identity for $`L`$ a fixed prefix has vanishing mass after normalizing by $`3\sum m w_m`$, whose ratio to $`X^2`$ tends to $`2\pi^2/9`$. Thus an independent proof that this single trace grows subquadratically along an unbounded sequence would already settle benchmark optimality. The stronger linear upper bound in (4) certifies a specific range from each radius at which it is proved.

The part of this estimate coming from the powered conjugate phases already has a power saving. Uniformly for $`X\ge2`$,

~~~math
 L(e^{-1/X})=\sum_{m\ge1}\big(3m\lambda-F(3m)\big)w_m(e^{-1/X})
                  +O\!\left(X^{8/5}\ln^{4/5}(2X)\right).
~~~

The benchmark satisfies $`t_{3m}=3m\lambda+O(1)`$. Also $`w_m(e^{-1/X})\le e^{-m/X}`$ and $`e_{3m}\ge0`$. The sum of $`e_{3m}`$ on a dyadic block is bounded by the phase estimate for the full interval of indices at three times that scale. Summation with the exponential weight proves the formula. At the quadratic scale of (5), it is the possible change of the winning degree and measure in $`F`$ that still needs an arithmetic bound.
