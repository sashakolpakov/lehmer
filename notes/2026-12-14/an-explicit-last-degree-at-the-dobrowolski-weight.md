# An explicit last degree at the Dobrowolski weight

Write $L=\ln d$, $l=\ln\ln d$ and $x=L/l$. For a nontorsion algebraic unit of degree $d$ with no root-of-unity quotient between distinct conjugates, the following effective estimate holds:

~~~math
             l\ge10^6\quad\Longrightarrow\quad
             \ln M(\alpha)>1.99\,x^{-3}.
~~~

This is an explicit onset for a coefficient just below the classical asymptotic Cantor–Straus coefficient two. Its use here is a last-degree calculation. A degree-ten trial beats the resulting asymptotic tail for the Gram ratio at weight $(\ln d/\max(1.1,\ln\ln d))^3$. A second degree-ten trial does the same for the ordinary binary support rate at weight $(\ln d/\max(1,\ln\ln d))^3$. These weights equal $(\ln d/\ln\ln d)^3$ from degrees 21 and 16 onward, respectively. [Cantor–Straus estimate and subsequent improvements, discussed by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

## Explicit constants in the determinant inequality

Use multiplicity $k=\lfloor x\rfloor$ at one, and multiplicity one at each of the first $s=\lfloor x^2/2\rfloor$ primes $p_i$. The confluent determinant bound applies with the trivial root-discriminant estimate $\delta=0$. Dropping all its nonnegative volume improvements gives, with $T=k+s$ and $U=k+\sum_{i=1}^s p_i$,

~~~math
  2TU\ln M(\alpha)\ge
       2k\sum_{i=1}^s\ln p_i-(k^2+s)\ln(dT).                         \tag{1}
~~~

The distinct-node and integer resultant assumptions follow from the stated quotient condition. [Confluent determinant proof](a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-determinant-with-multiplicities-on-prime-powers-of-the-slope)

Put $\varepsilon=1/10000$. For $l\ge10^6$, the following bounds are useful:

~~~math
 k\ge(1-\varepsilon)x,\quad s\ge(1-\varepsilon)x^2/2,\quad
 \ln s-1\ge(2-\varepsilon)l,\quad
 \ln(dT)\le(1+\varepsilon)L,\quad T\le(1+\varepsilon)x^2/2.
~~~

Indeed $x=\exp(l)/l\ge2/\varepsilon$ and increases. The lower bound on $\ln s-1$ follows from $2\ln l+\ln2+1-\ln(1-\varepsilon)\le \varepsilon l$, true at $10^6$ and thereafter by differentiation. The upper bound for $T$ follows from $k\le x$, and then $\ln T\le2l\le \varepsilon L$.

The lower prime sum obeys $\sum\ln p_i\ge\ln(s!)\ge s(\ln s-1)$. For the upper sum use $p_i<i(\ln i+\ln\ln i)$ for $i\ge6$. Since $\ln s\le2l$ and $\ln(2l)\le \varepsilon l$, every $i\le s$ satisfies $p_i\le i(2+\varepsilon)l$, including $i\le5$ by direct inspection. As $s(s+1)\le(1+\varepsilon)x^4/4$ and $x\le \varepsilon lx^4/4$, this gives $U\le(1+5\varepsilon)lx^4/4$. [Rosser and Schoenfeld, inequality (3.13)](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=6)

Now $k^2+s\le3x^2/2$ and $L=xl$. Substitution into (1) gives the rational lower bound

~~~math
 x^3\ln M(\alpha)\ge
 \frac{4\big((1-\varepsilon)^2(2-\varepsilon)-\tfrac32(1+\varepsilon)\big)}{(1+\varepsilon)(1+5\varepsilon)}
           >1.9962>1.99 .
~~~

Thus this use of a near-asymptotic coefficient requires no unknown starting degree. No estimate on primes beyond the cited elementary bounds enters the calculation.

## A finite determinant optimization at the critical weight

For the original admissible list let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ and $g(d)=L/\max(11/10,l)$. The degree-ten Lehmer polynomial has $g(10)^3\ln R(P_{10})<3.65$, by its exact determinant. At $l\ge10^6$ one has $g=x$, and the height inequality just proved gives $g(d)^3\ln R(P)>3.98$. Thus only degrees $d<\exp(\exp(10^6))$ enter the exact expression for the minimum. Each remaining Gram ratio is rational and its degree list has the prescribed finite coefficient bounds. This supplies a finite minimum of computable real numbers, and arbitrarily accurate certified intervals for it. Equality testing between costs at different degrees with the unrounded logarithmic weights requires a separate argument. [Degree-ten determinant and the complete degree restrictions](the-first-switch-in-the-degree-weighted-gram-determinant.md)

There is also a truly decidable exact ordering at this asymptotic scale. Use $u_d=\lceil10g(d)\rceil$, with weight $(u_d/10)^3$. The trial cost is $(21/10)^3\ln R(P_{10})<3.68$, still below $3.98$. Computing the ceiling terminates by interval refinement. On the constant branch $g(d)$ is irrational since $\ln d$ is transcendental. On the other branch, if $g(d)=a/b$ were rational then $(\ln d)^a=d^b$, again impossible. Selecting the branch also terminates: $l=11/10$ cannot occur for integral $d$, as $20<\exp(\exp(11/10))<21$. The same tail cutoff now leaves only exact comparisons of positive rationals $R(P)^{u_d^3}$. The common factor $10^{-3}$ enters only the final logarithm. Both normalized minimizers remain to be evaluated. An integer search ceiling such as $2^{2^{2000000}}$ dominates the displayed real cutoff and can be specified without a transcendental equality test.

## Finite native degrees for a binary improvement

Let $`s(\alpha)=\lim_{m\to\infty}m^{-1}\ln|\{\sum_{j=0}^{m-1}\epsilon_j\alpha^j:\epsilon_j\in\{0,1\}\}|`$ for a nontorsion unit, and let $f(d)=L/\max(1,l)$ for $d\ge8$. At $P_{10}$ the rate equals $\ln\lambda$, where $\lambda$ is the degree-ten Lehmer number. In particular $f(10)^3s(\lambda)=(\ln10)^3\ln\lambda<1.983$. Strict improvement on this trial requires a member of the following finite polynomial list:

~~~math
     8\le d<\exp(\exp(10^6+1)),\qquad
     M(P)<1.35,\qquad |[X^i]P|<1.35\binom di .
~~~

The lower atom estimate gives $s(\alpha)\ge I(H)=(1-e^{-2H})/2$ with $H=\ln M(\alpha)$. The equality at $\lambda$ also follows directly from the usual polynomial-times-$`M^m`$ upper count and the fact that binary expansions in the real base $1<\lambda<2$ cover an interval up to bounded gaps. The function $f$ is nondecreasing: after the denominator branch changes, the derivative of $L/\ln L$ is nonnegative. Thus a competitor satisfies $I(H)<1.983/(\ln8)^3$, which gives $M(P)\le(1-2\cdot1.983/(\ln8)^3)^{-1/2}<1.35$. [Binary atom bound and polynomial-times-measure upper count](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#why-taking-larger-primes-as-strides-recovers-the-infimum)

For the degree bound, in the stable case $l\ge10^6$ gives $f(d)^3 I(H)\ge1.99/(1+3.98/x^3)>1.983$, using $I(h)\ge h/(1+2h)$. For a general unit, if powering lowers its degree then pass to its relative norm over the field generated by that power. The new unit remains nontorsion, has smaller degree and has measure at most the old measure by the height power law. Iterate to a stable unit of degree $b\le d$. If $\ln\ln b\ge10^6$, apply the stable result and monotonicity of $f$. [Degree descent by the relative norm](which-integer-strides-have-two-dilate-cost-on-the-square-root-scale.md#the-height-of-the-relative-norm)

If $\ln\ln b<10^6$, write $x_0=\exp(10^6)/10^6$. Then $H\ge1/(4x_0^3)$ by Voutier's degree estimate for $b\ge16$ and the elementary low-degree lower bound $M>7/6$ for $b<16$. Indeed the function $\ln b/\ln\ln b$ increases for $b\ge16$. At $l\ge10^6+1$ we have $x/x_0\ge\exp(1)10^6/(10^6+1)>2.6$, whence $x^3 I(H)\ge 2.6^3/(4+2/x_0^3)>1.983$. [Voutier, Theorem](https://arxiv.org/pdf/1211.3110#page=3) · [Low-degree measures](which-integer-strides-have-two-dilate-cost-on-the-square-root-scale.md#the-height-of-the-relative-norm)

There is a finite common word length for **any prescribed additive precision**. Take an integer degree bound $D$ dominating the cutoff and include all nontorsion monic irreducible units of degrees 8 through $D$ with $M\le1.35$. This finite superset contains the degree-ten trial and all possible improvements. If $Y_m(P)$ is the number of distinct words at width $m$, the block concatenation bound, using $|\mathrm{disc}(P)|\ge1$, gives for $m\ge D$

~~~math
 0\le f(d)^3\left(\frac{\ln Y_m(P)}m-s(\alpha)\right)
  \le \frac{f(D)^3D}{m}\left[\ln(2\sqrt{6\exp(1)}\,m)
                      +\tfrac12\ln D+\ln(1.35)\right].
~~~

Select $m$ by doubling until the right side is below the desired precision. Minimizing the finite-word estimates over the coefficient lists provides an interval of that width for the *global* weighted optimum. In particular this optimum is a computable real number, including the possibility of ties. This approximation supplies no word length at which the exact limiting rate must be attained and no general equality test for a candidate rate against the trial. The unweighted lower bound for ordinary cyclic subset sums remains open. [Explicit block concatenation error, equation (1)](how-much-ordinary-subset-sum-growth-survives-block-concatenation.md)
