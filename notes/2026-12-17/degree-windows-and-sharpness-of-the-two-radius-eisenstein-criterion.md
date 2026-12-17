# Degree windows and sharpness of the two-radius Eisenstein criterion

Let $`H_P=\ln M(P)`$ over minimal polynomials of nontorsion algebraic units, let $`B_D=\min_{\deg P\le D}H_P`$ for $`D\ge2`$, and put $`h=\inf_P H_P`$. Write $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$ for the minimum log score, where the roots are powered with multiplicity and the norm sums absolute coefficients. For sufficiently large arguments define

~~~math
 P_*(X)=\left(\frac{\ln\ln X}{\ln X}\right)^3,\qquad
 W(X)=\frac{(\ln\ln X)^3}{(\ln X)^4},\qquad
 A(X)=\frac{\sum_{m\ge1}g_m/(e^{m/X}+1)}
            {\sum_{m\ge1}m/(e^{m/X}+1)}.
~~~

The gap test compares $`A(X/2)`$ and $`A(X)`$ at powers of two. If $`h=0`$ the constant in its lower bound for the normalized loss can be strengthened to involve the worst gaps in the supply of small-height units:

~~~math
 \limsup_{X=2^j\to\infty}\frac{A(X/2)-A(X)}{W(X)}
       \ \ge\ 3\ln2\limsup_{D\to\infty}\frac{B_D}{P_*(D)} .             \tag{1}
~~~

Both sides allow positive infinity. Louboutin's asymptotic degree bound gives a right side at least $`(27/4)\ln2`$. At equality with this numerical threshold, the zero-gap possibility requires near-extremal algebraic units in **every** sufficiently large logarithmic degree window, as specified below. An explicit nonalgebraic score model shows that the numerical constant cannot be improved from the degree bounds, concavity of the affine envelope, score integrality and the powering inequalities below. [Two-radius criterion](fitting-the-first-drop-score-at-three-real-arguments.md#a-weaker-estimate-at-two-positive-arguments-suffices-for-a-positive-gap) · [Louboutin's bound in Smyth's survey, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## What the genuine radial values measure

For either extremum $`\mathcal L=\liminf`$ or $`\mathcal L=\limsup`$, one has the exact identity

~~~math
        \mathcal L_{X=2^j\to\infty} \frac{A(X)}{P_*(X)}
            =\mathcal L_{D\to\infty} \frac{B_D}{P_*(D)}.                  \tag{2}
~~~

For each $`m`$ a minimizing degree is $`O(m)`$ by comparison with one fixed polynomial and the degree penalty. Thus $`g_m/m\ge B_{\lceil C m\rceil}`$ with an absolute $`C`$. The weights proportional to $`m/(e^{m/X}+1)`$ give probability $`1-o(1)`$ to $`m\le X\ln X`$ by exponential decay and normalization of order $`X^2`$. Conversely, testing a polynomial attaining $`B_D`$ gives $`g_m\le m B_D+2D\ln2`$. With $`D_-(X)=\lfloor X/(\ln X)^5\rfloor`$ and $`D_+(X)=\lceil C X\ln X\rceil`$ we obtain

~~~math
 (1-o(1))B_{D_+(X)}\le A(X)\le B_{D_-(X)}+O((\ln X)^{-5}).
~~~

Both $`P_*(D_\pm(X))/P_*(X)`$ tend to one. This proves the lower bound for the lower limit and the upper bound for the upper limit. For the other two directions, given $`D`$ take a dyadic $`X`$ between $`D/(\ln D)^2`$ and $`2D/(\ln D)^2`$, so $`D_+(X)\le D`$, and also a dyadic $`X'`$ between $`2D(\ln D)^5`$ and $`4D(\ln D)^5`$, so $`D_-(X')\ge D`$. The same inequalities and $`P_*(X)\sim P_*(X')\sim P_*(D)`$ prove (2).

At $`h=0`$ the tail of the dyadic losses from $`j=k+1`$ onward sums to $`A(2^k)`$, and the corresponding tail of $`W(2^j)`$ is asymptotic to $`P_*(2^k)/(3\ln2)`$ by integral comparison. The upper limit of the ratios of the individual terms bounds the upper limit of the ratios of the tails, by summation of one-sided inequalities. Using (2) proves (1).

In particular suppose $`h=0`$ and the left side of (1) is at most $`(27/4)\ln2`$. At each large cutoff $`D`$ take a minimizing unit of degree $`d\le D`$. Then $`H_P\le(9/4+o(1))P_*(D)`$, so $`d\to\infty`$ by bounded-degree finiteness. Louboutin gives $`H_P\ge(9/4-o(1))P_*(d)`$. As $`P_*`$ eventually decreases, these inequalities force $`H_P\sim(9/4)P_*(D)`$ and $`\ln d/\ln D\to1`$: for every fixed $`\epsilon>0`$, $`d\le D^{1-\epsilon}`$ would give $`P_*(d)/P_*(D)\ge(1-\epsilon)^{-3}+o(1)`$. Thus the existence of just one sequence of cutoffs violating this degree-window requirement would exclude equality with the numerical threshold on a zero-gap branch.

## Sharpness for abstract integer scores

Fix $`c\ge9/4`$ and any finite width through which the genuine score data are to be preserved. The following abstract competitors have positive assigned log heights $`H_d`$ at even degrees $`d`$. They realize

~~~math
 h_{\rm model}=0,\qquad
 \frac{A_{\rm model}(X/2)-A_{\rm model}(X)}{W(X)}\longrightarrow 3c\ln2
       \qquad(X\to\infty).                                               \tag{3}
~~~

This holds for all real radii. The model competitors need not be polynomials.

For all sufficiently large real $`t`$ put $`F(t)=ctP_*(t)`$. This function is positive, increasing and strictly concave there. Indeed for $`z=\ln t`$ and $`\phi(z)=c(\ln z/z)^3`$ one has $`F'=\phi+\phi'`$, $`F''=(\phi'+\phi'')/t`$ with $`\phi'\sim-3\phi/z`$ and $`\phi''=O(\phi/z^2)`$. The tangent intercept $`b(t)=F(t)-tF'(t)=-t\phi'(\ln t)`$ increases to infinity, with $`b(t)\sim3ct W(t)`$. At each sufficiently large even degree $`d`$ take the unique $`t_d`$ with $`b(t_d)=d\ln2`$ and assign $`H_d=F'(t_d)`$. Then $`H_d>0`$ decreases to zero, $`\ln t_d\sim\ln d`$ and $`H_d\sim cP_*(d)`$.

Assign that competitor at width $`m`$ the integer score $`2^d\lceil e^{mH_d}\rceil`$. It obeys the usual score bounds between $`2^de^{mH_d}`$ and $`4^de^{mH_d}`$. At every positive integer power $`k`$ its score at $`km`$ is at most $`2^{-(k-1)d}`$ times the $`k`$th power of its score at $`m`$, by rounding up to integers. Every affine cost $`d\ln2+tH_d`$ lies above $`F(t)`$ eventually by concavity on the common tail. For a given sufficiently large $`t`$ choose the smallest $`d`$ with $`t_d\ge t`$. Its slope is at most $`F'(t)`$ and its intercept exceeds $`b(t)`$ by at most $`2\ln2`$. Thus the affine minimum differs from $`F(t)`$ by at most $`2\ln2`$ on the tail. Logarithmic rounding costs at most a further $`\ln2`$. In particular the model's total phase error on every sufficiently late dyadic interval is $`O(m)`$ when the interval has length $`m`$, so the mean error is bounded.

To preserve a finite prefix, include the genuine polynomials realizing its minima, and start the artificial degrees so late that their penalties alone exceed its largest score in logarithmic units. Any additional fixed finite set of genuine polynomials may also be retained. They all have positive log measure and eventually lose to the model minimum since $`F(m)/m\to0`$. Hence in the combined family the log minimum remains $`F(m)+O(1)`$ for all sufficiently large $`m`$. The construction is compatible with any finite initial score verification and the asymptotic lower bound $`H_d\ge(9/4-o(1))P_*(d)`$.

To compute its transform, extend $`F`$ on a fixed initial interval as a nonnegative increasing Lipschitz function with $`F(0)=0`$. Replacing the model log score by $`F(m)`$ costs $`O(1/X)`$ after normalization. Replacing the sums in the numerator and denominator by their integrals has the same normalized error. Indeed $`F`$ has bounded derivative and $`F(t)=O(t)`$, so the total variation of $`F(t)/(e^{t/X}+1)`$ on the positive axis is $`O(X)`$ by the product rule and direct integration. The same argument works with $`F(t)=t`$ in the denominator. Consequently, with $`\kappa=\int_0^\infty u/(e^u+1)\,du`$, the smoothed difference is

~~~math
 \frac1\kappa\int_0^\infty\frac{u}{e^u+1}
 \left(\frac{F(Xu/2)}{Xu/2}-\frac{F(Xu)}{Xu}\right)du+O(1/X).
~~~

For fixed $`u>0`$ the bracket divided by $`W(X)`$ tends to $`3c\ln2`$ using $`-\phi'(\ln X)\sim3cW(X)`$. On $`X^{-1/2}\le u\le X^{1/2}`$ the normalized bracket is bounded absolutely by the same derivative estimate, uniformly since the logarithms of the arguments are comparable to $`\ln X`$. Outside this range the mass of the integrable weight is $`O(1/X)`$ and $`F(t)/t`$ is bounded. Dominated convergence proves (3).

At $`c=9/4`$ the abstract scores attain the exact numerical lower threshold along every dyadic radius, and the model has arbitrarily large winners and zero limiting log height. Thus a strict improvement in the dyadic upper estimate for the actual scores must use a constraint beyond the listed degree and coefficient-size bounds, even with the observed mean phase error strengthened to a bounded pointwise error. Whether the required improvement holds for the actual integer polynomials remains open.
