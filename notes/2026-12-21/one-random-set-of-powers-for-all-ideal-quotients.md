# One random set of powers for all ideal quotients

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$, order $\mathcal O=\mathbb Z[\alpha]$ and $H=\ln M(P)\to0$. For $m\ge d$ let $`V_m`$ have the first $m$ powers as columns in the power basis, and write

~~~math
   D_m=\tfrac12\ln\det(V_m V_m^{\mathsf T}),\qquad
   E_P(w)=D_{w+d}-wH.
~~~

By complementary minors $`D_m`$ is the log covolume of the fitting multiples of $P$. Take any reference width $n\ge d$ such that

~~~math
           X=d+E_P(n)=o(nH).
~~~

All asymptotics below are along any such sequence of units and reference widths. In particular $nH/d\to\infty$. We work with the law of a uniform binary word. In particular large fibers count with their full multiplicity. This complements the [bounds for the uniform law on distinct sums](the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#a-finite-estimate).

## The whole transition

Put independent uniform marks in $[0,1]$ on the nonnegative integers. For $m\ge1$ and $0\le q\le1$ keep the positions below $m$ marked at most $q$. Given this set, draw a uniform subset of it. Read its sum at $\alpha$ modulo an ideal $I$ of $\mathcal O$, allowing $I=0$. Write

~~~math
 \lambda_I=\ln[\mathcal O:I],\qquad L=\min(mH,\lambda_I),\qquad
       \delta=H+\frac X{nH}+\frac{\mathcal P_\alpha(H)}H=o(1),
~~~

with infinite index allowed. Here $`\mathcal P_\alpha(t)`$ is the limiting log moment per position of the exponential of $t$ times the sum of the real parts of the characters, under Haar probability on the characters of $\mathcal O$. We use the [critical pressure bound (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement).

**Theorem.** With probability at least $1-e^{-cX}$ over the marks, simultaneously for **every** width $m$, ideal $I$ and indicated density $q$, the law $\mu$ of the reading given the mask satisfies

~~~math
 \boxed{\begin{aligned}
   -\ln\sum_y\mu(y)^2&=L+O(X+\delta L) &&(q\ge2H),
   \\ -\ln\max_y\mu(y)&=L+O(X+\delta L) &&(q\ge4H).
 \end{aligned}}                                                      \tag{1}
~~~

Shannon entropy has the first estimate. In particular a single thinning of density $4H$ works for all these quotients, with relative error $o(1)$ as soon as $L/X\to\infty$. We give a prime-cycle application below. No restriction on the number of ideals or their prime factors enters the error.

## A Gaussian bound at every ideal

Fix $m\ge 4X/H$. The inequalities $`E_P(w)\ge0`$ and $`E_P(w)\le(1+w/n)E_P(n)`$ follow from orthogonalization, Jensen and concavity. Hence

~~~math
       D_m\le mH+(1+m/n)X\ll mH,\qquad D_{m+d}-D_m\ll dH .
~~~

Use the row space $E$ of $`V_m`$ and its orthogonal projection $\Pi$. Every $`\rho_i=\|\Pi e_i\|^2`$ is $O(H)$. Indeed put the site at the end of an interval of length $\lfloor m/2\rfloor$. Restricting the fitting relations to that interval only increases the squared length. The endpoint formula bounds it by $`1-e^{-2(D_l-D_{l-1})}`$ at $l=\lfloor m/2\rfloor$ by unimodularity and the matrix determinant lemma. The increment is $O(H)$ by concavity and the bound on $`D_m`$.

Write $`\Lambda_m`$ for the lattice of integer words with reading in $I$, $`T_P(m)`$ for the fitting multiples, and $`\Gamma=\Pi\Lambda_m`$. The latter is a lattice since $\Pi$ identifies the quotient by $`T_P(m)`$ with a full lattice on $E$ when applied to all integer words. For every $b>0$ and fixed $`c_0>0`$ we have

~~~math
    \boxed{\displaystyle
       \ln\sum_{\gamma\in\Gamma} e^{-c_0\|\gamma\|^2/b^2}
          \le (D_m+d\ln b-\lambda_I)_++O_{c_0}(d).}                  \tag{2}
~~~

This includes $I=0$, when the sum is one. For $I\ne0$ consider widths $m\le w\le m+d+1$. Minimize

~~~math
           \ln\det B+v(w-\mathop{\mathrm{rank}}B),\qquad v=\ln b,
       \qquad T_P(w)\subseteq B\subseteq\Lambda_w ,
~~~

taking greatest rank at ties. Here $\det$ is covolume in the span. The [nesting argument for two readings](a-totient-obstruction-at-minimizing-multipliers.md#growth-of-the-two-readings-at-the-boundary) holds for either sign of $v$. For clarity, pad a smaller minimizer at either end. Its sum with the larger minimizer is a trial at the larger width, and their intersection, unpadded, is a trial at the smaller width. This uses invertibility of $\alpha$ modulo $I$ for a left padding. The product of the two covolumes cannot increase under sum and intersection by orthogonal projection, and the rank terms cancel. Thus both padded copies lie in the larger minimizer by the tie rule. The same argument within a width gives uniqueness.

The codimensions are nonincreasing and at most $d$, so two consecutive ones agree. At the lower such width $w$ the span gains exactly one dimension on adjoining its shift. Indeed the gain is positive by the last nonzero coordinate and at most one by nesting. The [equal-codimension argument](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) identifies the span with the fitting multiples of a divisor of $P$, since it contains all fitting multiples of $P$. Irreducibility leaves only two choices. In the proper span the lattice must be $`T_P(w)`$ by saturation of that kernel. In full rank the cheapest lattice is $`\Lambda_w`$, of index $`e^{\lambda_I}`$ since the first $d$ powers form a basis. The minimum thus equals $`\min(D_w+dv,\lambda_I)`$.

For any sublattice $B'$ of $\Gamma$, take its full inverse image in $`\Lambda_m`$. It has determinant $`\exp(D_m)\det B'`$ and rank $`m-d+\mathop{\mathrm{rank}}B'`$. Pad to $w$ and adjoin the missing $w-m$ shifts of $P$. The codimension stays fixed by the new end coordinates. The log determinant increases by at most $`D_w-D_m`$, since projecting these shifts off a larger space only decreases volume. Comparing with the minimum at $w$ gives

~~~math
             \ln\det(B'/b)\ge
                  -(D_m+dv-\lambda_I)_+-O(d).
~~~

Choose a sublattice of $\Gamma/b$ with least determinant, including determinant one at rank zero. It is primitive. Every sublattice of its orthogonal quotient has determinant at least one, by lifting, and the same holds for the dual of the chosen sublattice since all its orthogonal quotients have determinant at most one. Use [the weakly stable Gaussian bound (2) and quotient inequality (3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), with Poisson summation on the chosen sublattice. This bounds the log Gaussian sum by minus the minimum log determinant plus $`O_{c_0}(d)`$, proving (2).

## Smoothing the finite set of characters

For collision take $q=2H$, $\epsilon=H$. For the maximum atom take $q=4H$, $\epsilon=1/2$. For the retained sites $U$ put

~~~math
       g_U(y)=\prod_{i\in U}(1-(1-\epsilon)\sin^2(\pi y_i)).
~~~

Use the character torus $\mathbb T=E/(E\cap\mathbb Z^m)$ of the additive group $\mathcal O$. The turn at site $i$ is $`y_i\bmod1`$. Fourier inversion shows that the probability to be bounded above is at most the integral of $`g_U`$ over the annihilator of $I$, with Haar probability there. For collision this uses $`\cos^2(\pi y_i)`$ on each site. For the maximum atom use $`|\cos(\pi y_i)|\le1-\tfrac12\sin^2(\pi y_i)`$.

Convolve that Haar probability with the image on the torus of a centered Gaussian on $E$ with covariance $`(\epsilon/q)I_E`$. By the lower bound $-C/\epsilon$ on the second derivative of $\ln(1-(1-\epsilon)\sin^2(\pi t))$ and Jensen, replacing the integral by its smoothed version costs at most a factor

~~~math
                         \exp\left(\frac Cq\sum_{i\in U}\rho_i\right).
~~~

Indeed the mean of each linear term is zero and the displacement in coordinate $i$ has variance $`\epsilon\rho_i/q`$. For the derivative bound use $`|f'|^2\ll f`$, $`|f''|\ll 1`$ and $f\ge\epsilon$ for the factor $f$ inside the logarithm.

Since the first $d$ columns of $`V_m`$ form the identity, $`E\cap\mathbb Z^m=V_m^{\mathsf T}\mathbb Z^d`$. Under the dual identification $`z\mapsto V_m^{\mathsf T}(V_mV_m^{\mathsf T})^{-1}z`$, the ideal maps exactly to $\Gamma$. The Fourier coefficients of the smoothed law vanish off $\Gamma$ and equal $`e^{-2\pi^2(\epsilon/q)\|\gamma\|^2}`$ on $\Gamma$. Its density relative to Haar probability on $\mathbb T$ is therefore at most the sum in (2) with $b^2=q/\epsilon$.

The resulting upper bound on the probability of interest is

~~~math
     \exp((D_m+\tfrac d2\ln(q/\epsilon)-\lambda_I)_++O(d))\ Z_U,
     \qquad Z_U=\exp\left(\frac Cq\sum_{i\in U}\rho_i\right)
                                    \int_{\mathbb T}g_U(y)\,dy.       \tag{3}
~~~

Crucially $`Z_U`$ is the same for every ideal. The argument applies with arbitrary $q,\epsilon\in(0,1]$ for collision and with $\epsilon\ge1/2$ for the maximum atom.

## The expected bound and the uniform event

The two factors in $`Z_U`$ are respectively increasing and decreasing in the independent mask variables. Hence the expectation of their product is at most the product of their expectations, by conditioning one variable at a time. The first has expectation at most $e^{O(d)}$, since $`\max_i\rho_i/q=O(1)`$ and $`\sum_i\rho_i=d`$. In the second the averaged integrand is

~~~math
    \prod_{i\lt m}(1-t+t\cos(2\pi y_i)),
           \qquad t=q(1-\epsilon)/2\in[H-H^2,H].
~~~

Its integral is at most $`\exp(-mt+m\mathcal P_\alpha(H))`$, by $1+x\le e^x$, the monotonicity of the pressure from nonnegative Fourier coefficients, and supermultiplicativity of the unnormalized exponential integrals. Thus

~~~math
              \mathbb E Z_U\le \exp(-mH+O(d)+m\delta H).
~~~

Except with probability $e^{-X-mH^2}$ this expectation bound holds pointwise with an additional factor $e^{X+mH^2}$. Sum these probabilities for $m\ge4X/H$ and for both choices of $q$. The result is at most $e^{-cX}$ since $X\ge d$ and $d/\ln(1/H)\to\infty$ by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant).

On the resulting event (3) bounds the negative log probability below by

~~~math
                     \min(mH,\lambda_I)-O(X+m\delta H),
~~~

since $q/\epsilon\le2$. If $`\lambda_I<mH`$, use this bound at $`\lfloor\lambda_I/H\rfloor`$ and add the remaining independent summands. When this earlier width is below $4X/H$ the claimed lower bound is trivial. This replaces $mH$ in the error by $L$. The same monotonicity applies to increasing $q$ with the coupled marks, since convolution with a probability measure cannot increase a maximum atom or a collision probability.

Finally Shannon entropy is at most $`\lambda_I`$ and at most $`D_m+O(d)`$ at $m\ge d$ even with the mask fixed. For the latter apply the [basis noise argument](thinning-the-binary-word-measures-its-linear-rank.md#the-upper-bound-by-adding-noise-in-one-basis) with conditional covariance bounded above by $`I_d/4`$. Use the bound on $`D_m`$ and the trivial $m\ln2$ for $`m<d`$. Shannon entropy dominates both negative log probabilities. This proves (1).

## The sharp density for a typical mask

For an asymptotic with unspecified rate of convergence one can reach the information threshold. Fix integers $B\ge1$ and $2\le a\le B+1$. At each retained site choose **any** $a$ distinct digits in $`\{0,\ldots,B\}`$ after seeing the mask and use independent uniform selections from the alphabets. For every fixed $\tau>0$ there is $`c_{\tau,B}>0`$ such that with probability at least $`1-\exp(-c_{\tau,B}X)`$, simultaneously over all widths, ideals, alphabets and densities $q\ge H/\ln a$,

~~~math
   \boxed{\displaystyle
       \left|-\ln\max_y\mu(y)-L\right|
                  \le \tau L+O_B(X).}                                \tag{4}
~~~

The same holds for every Rényi entropy, including the log support. At widths $m$ with $mH/X\to\infty$, when $`\lambda_I\ge mH`$, no smaller fixed fraction of $H/\ln a$ can give the same leading term, since the number of realized words is at most $`a^{|U|}`$.

To verify (4), take $m\ge4X/H$. The log number of distinct native readings in one ideal class is at most

~~~math
   (D_m+\tfrac d2\ln(m/d)-\lambda_I)_++O_B(d)
       \le (mH-\lambda_I)_++O_B(X+(H+X/(nH))mH).
~~~

Indeed subtract one representative and project. Each resulting point in $\Gamma$ has length at most $B\sqrt m$, so contributes at least $e^{-B^2d}$ in (2) with $`c_0=1`$ and $b^2=m/d$. Also $d\ln(1/H)\ll X$. To see this, concatenate $\lfloor1/H\rfloor$ consecutive power bases. Each basis matrix has determinant of modulus one. Concavity of log determinant applied to the average of their Gram matrices gives $`D_{d\lfloor1/H\rfloor}\ge(d/2)\ln\lfloor1/H\rfloor`$. Use monotonicity of $`E_P`$ and $n\gg d/H$. Now $\ln(m/d)\le 2\ln(1/H)+mH^2/d$ proves the bound. The same argument for $I=\mathcal O$ bounds the entire native support.

Use [the largest native fiber estimate (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) at the unit with the full interval as the pool and $\sigma=H$. It applies to the increasing sets of positions in order of their marks and bounds the worst choice of alphabets. At $q=H/\ln a$, binomial concentration gives $`|U|\ln a\ge (1-\tau/4)mH`$ except with probability $`e^{-\Omega_{\tau,B}(mH)}`$ for $`0<\tau\le1`$. Thus the native maximum atom for every $q$ above the threshold is at most $\exp(-(1-\tau/2)mH)$ with the same type of exception. Only the upper bound on the atom is used, which has no condition on $d\ln(6m)$. The theorem applies uniformly over the widths here since $mH\ge4X\to\infty$.

Multiply the native probability bound by the number of possible native readings in one ideal class. The log support has the upper bound from the preceding paragraph capped by $`\lambda_I`$. For $`m<4X/H`$, extend the digit choices to width $\lceil4X/H\rceil$ and fix the added digits to one possible choice each. The longer support bound then gives $`O_B(X)`$ also at the original width. Sum the exceptional probabilities over widths and shorten to $`\lfloor\lambda_I/H\rfloor`$ when needed, as in (1). When shortening, keep the already chosen alphabets on the shorter prefix. The event controls all choices there. Taking $H$ small enough for the fixed tolerance proves (4).

## Resolving smaller differences near saturation

At the reference width assume in addition the hypotheses of [the thinning theorem](thinning-the-binary-word-measures-its-linear-rank.md#a-rank-estimate-from-two-entropies) with the marked unit $\alpha$, rate $s\asymp H$ and error $W$. Then with probability at least $1-e^{-c nW}$, simultaneously for all ideals and all $s^{4/5}\le q\le1$, the binary law satisfies

~~~math
      \boxed{\displaystyle
       -\ln\max_y \mu(y)
          =\min\{\lambda_I,D_n+\tfrac d2\ln q\}+O(nW).}              \tag{5}
~~~

This also holds for all Rényi orders from one to infinity.

Indeed take $\epsilon=1/2$ in (3). The averaged torus integral in $`Z_U`$ is exactly the native averaged collision probability at density $q/2$. As $q/2\ge s^{9/10}$ for sufficiently small $s$, (1) of the thinning theorem and negative correlation as above give $`\mathbb E Z_U\le\exp(-D_n-(d/2)\ln q+O(nW))`$, using $d\ll nW$. Markov gives the lower bound on the negative log atom with failure probability at most $e^{-nW}$. Also $`\sum_{i\in U}\rho_i\ll q nW`$ with the same failure bound, by the exponential moment used in (3). The noise argument for Shannon entropy at this fixed mask now gives

~~~math
    \mathsf H(\mu)\le D_n+
         \tfrac d2\ln\big(C(q nW/d+s)\big)
              \le D_n+\tfrac d2\ln q+O(nW).
~~~

Reduction to the ideal cannot increase entropy. Apply both bounds on a grid containing the endpoints with successive ratios at most two and $O(1+\ln(1/s))$ points. This costs at most $e^{-c nW}$ in total probability since $nW\gg d$. Monotonicity in the coupled masks gives (5) between grid points, at cost $O(d)$.

## At a single prime

Suppose $s\to0$ and $`s/h_n\to1`$ in the [ordinary prime experiment](thinning-the-binary-word-measures-its-linear-rank.md). The lift there has $H\le s$, $H\sim s$, and $`E_P(n)+d\ll n(s'-H)=o(ns)`$, so it meets our hypotheses. Take any list of $t$ distinct roots of this $P$ at the given prime $p$, and use the **same** digits at all roots. The resulting quotient has index $p^t$ by polynomial interpolation. In particular one may use $x$ and $x^{-1}$, since $P$ is reciprocal by the [small-measure criterion](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#an-all-prime-bound-using-divisors-of-the-order) and these roots are distinct for large $n$.

With probability tending to one, the log support, Shannon entropy, negative log collision probability and negative log maximum mass are all

~~~math
                     (1+o(1))\min(ms,t\ln p)                          \tag{6}
~~~

uniformly for all these lists, $m\ge n$ and $q\ge s/\ln a$ with the alphabets of (4). Indeed $\ln p\gg n$ and $X=o(ns)$, and the fixed tolerances in (4) can tend to zero by a diagonal choice. This applies at the original minimizing pairs on a set of dyadic indices of density one under failure of uniform growth. It places no condition on the totient of the order. A uniform contradiction to (6) on a positive upper density of those original widths would suffice for the gap. We have not proved that contradiction.
