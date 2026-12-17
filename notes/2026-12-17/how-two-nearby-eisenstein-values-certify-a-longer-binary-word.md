# How two nearby Eisenstein values certify a longer binary word

For a minimal polynomial $`P`$ of a nontorsion unit write $`d_P=\deg P`$ and $`H_P=\ln M(P)`$. Put $`g_m=\min_P\ln(2^{d_P}\|P^{[m]}\|_1)`$, with powered roots counted with multiplicity and the coefficient one-norm. At a positive radius set

~~~math
 k(t)=\frac1{e^t+1},\qquad Z_X=\sum_{m\ge1}m k(m/X),\qquad
 A(X)=\frac{\sum_{m\ge1}g_m k(m/X)}{Z_X},\qquad
 r(t)=\min_P\left(H_P+\frac{d_P\ln2}{t}\right).
~~~

Here $`A(X)`$ is the ratio of the actual score series to the nonconstant part of its level-two Eisenstein model at $`q=e^{-1/X}`$. A small one-sided difference at a **single pair** of positive radii gives a lower bound for $`r(t)`$ at widths exceeding both radii by a growing factor. This implies a binary sumset bound at a still longer width. [Two-radius normalization](fitting-the-first-drop-score-at-three-real-arguments.md#a-weaker-estimate-at-two-positive-arguments-suffices-for-a-positive-gap)

**Two choices of precision.** In either row, for $`X\to\infty`$ and a fixed implied constant in the assumption, we have $`r(T)\ge A(X)-o(1)`$:

| Observed upper bound on $`A(X)-A(2X)`$ | Width $`T`$ |
| --- | --- |
| $`O((\ln X)^{-4})`$ | $`\lfloor 8X\ln\ln X\rfloor`$ |
| $`O(X^{-2/5})`$ | $`\lfloor (4/5)X\ln X\rfloor`$ |

Both conclusions also hold when the two input ratios are evaluated by truncating **both** their numerators and denominators at a common integer $`M=T+O(X\ln(2+T/X))`$ specified below. The lower bound then uses the truncated value at $`X`$. No comparison at intermediate radii is assumed.

For a sufficiently small fixed $`\lambda>0`$ suppose additionally that the measured value at $`X`$ is at least $`\lambda`$. Write $`v_\lambda=\ln(1/\lambda)`$. For every sufficiently large odd prime, every multiplier of order at least $`n=\lceil\log_2 p\rceil`$, and every $`n`$ satisfying

~~~math
           n\le\frac{T}{\ln2}\big(v_\lambda-2\ln v_\lambda-C\big),
~~~

the number of distinct ordinary subset sums of the first $`n`$ powers obeys

~~~math
                \frac{\ln Y_n(x)}n
             \ \ge\ \lambda-Ce^{-c v_\lambda^2}-o(1).
                                                                    \tag{1}
~~~

The constants $`c,C>0`$ are absolute, and the final error tends to zero with $`X`$ at fixed $`\lambda`$ and defect implied constant. At the upper end of the allowed prime widths the largest score index in the finite test is smaller than $`n`$ by a factor asymptotic to $`v_\lambda/\ln2`$ as $`\lambda`$ decreases, taking $`X`$ large first. The radii themselves are shorter by the additional factor $`T/X`$. A positive lower bound for the observed values at unbounded radii remains unproved.

## A finite inequality for the envelope

Give the positive integers probabilities $`p_X(m)=m k(m/X)/Z_X`$ and let $`F_X(j)=\sum_{m\le j}p_X(m)`$. Write $`R(X)=\sum_m p_X(m)r(m)`$. There is an absolute constant in

~~~math
 0\le A(X)-R(X)\le E_X,\qquad
 E_X=C_1 X^{-2/5}(\ln(2X))^{4/5}\quad(X\ge2).                        \tag{2}
~~~

Indeed $`g_m-mr(m)\ge0`$, and the sum of these differences over any dyadic interval $`[L,2L)`$ is $`O(L^{8/5}(\ln(2L))^{4/5})`$. Weight by $`k(m/X)`$, sum the inner dyads geometrically and the outer dyads with exponential decay, and divide by $`Z_X\asymp X^2`$. [Mean error for the actual scores, equation (1)](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#estimating-all-the-switching-minima-on-a-dyadic-interval)

For integers $`T\ge2`$ set $`D_X(T)=F_X(T-1)/(F_X(T-1)-F_{2X}(T-1))`$. Then

~~~math
 r(T)\ge A(X)-E_X
        -D_X(T)\big(A(X)-A(2X)+E_{2X}\big).                            \tag{3}
~~~

For the proof, the likelihood ratio $`p_{2X}(m)/p_X(m)`$ is strictly increasing: apart from its positive normalizer it is $`(1+y^2)/(1+y)`$ for $`y=e^{m/(2X)}>1`$. Its lower truncated mean $`F_{2X}(j)/F_X(j)`$ is therefore increasing and strictly below its overall mean one. Since $`\Delta_j=r(j)-r(j+1)\ge0`$ and $`h=\lim_j r(j)`$, summation of nonnegative terms gives

~~~math
 R(X)=h+\sum_{j\ge1} F_X(j)\Delta_j,\qquad
 R(X)-R(2X)=\sum_{j\ge1}(F_X(j)-F_{2X}(j))\Delta_j .
~~~

In $`R(X)-r(T)`$ every term at $`j\ge T`$ has coefficient $`F_X(j)-1\le0`$. On the remaining indices $`F_X(j)\le D_X(T)(F_X(j)-F_{2X}(j))`$ by the truncated-mean comparison. Thus $`r(T)\ge R(X)-D_X(T)(R(X)-R(2X))`$. Substituting (2) gives (3). For arbitrary nonnegative decreasing profiles this multiplier of the difference is exact, as the profile $`\mathbf1_{m<T}`$ shows. This last example concerns the averaging inequality alone.

## Extrapolation and the finite score cutoff

Put $`T=\lfloor2XU\rfloor`$ for $`U\to\infty`$. Write $`\kappa=\int_0^\infty t k(t)\,dt=\pi^2/12`$. For the two choices of $`U`$ in the table,

~~~math
 D_X(T)\sim \frac{\kappa e^U}{1+U}.
~~~

In fact the tail $`1-F_{2X}(T-1)`$ is asymptotic to $`(1+U)e^{-U}/\kappa`$. On this tail one can replace $`k(t)`$ by $`e^{-t}(1+O(e^{-U+O(1/X)}))`$. Summing $`m e^{-m/(2X)}`$ from $`T`$ or comparing with its integral gives the asymptotic after division by $`Z_{2X}\sim 4\kappa X^2`$. The analogous tail at $`X`$ has ratio tending to zero to the one at $`2X`$. This proves the formula for $`D_X(T)`$.

The table takes $`U=4\ln\ln X`$ or $`U=(2/5)\ln X`$, respectively. In both cases $`A(X)-A(2X)\le O(e^{-U})`$ by assumption and $`E_{2X} e^U/(1+U)=o(1)`$. For the second row the latter estimate is $`O((\ln X)^{-1/5})`$. Equation (3) now gives the two conclusions.

For a finite test take $`M=\lceil2X(U+2\ln(2+U))\rceil`$. The global upper bound $`g_m/m=O(1)`$ follows by testing a fixed polynomial. The ratios formed by summing only through $`M`$ therefore differ from their infinite versions by $`O((1+M/(2X))e^{-M/(2X)})=O(e^{-U}/(1+U))`$ at each of the two radii. This follows by bounding the omitted probability tail at the larger radius; the smaller radius has a smaller tail. After multiplication by $`D_X(T)`$ the truncation still costs $`o(1)`$.

Finally write $`g=\ln Y_n(x)/n`$. If $`g<\lambda`$, a marked unit at this multiplier has degree $`d`$ and log measure $`H`$ satisfying, with $`v=\ln(1/g)`$,

~~~math
          H+\frac dn(v-2\ln v-C)\le g+Ce^{-c v^2}.
~~~

The estimate is uniform at eligible sufficiently large primes with $`g`$ small. Our width condition gives $`d\ln2/T\le (d/n)(v-2\ln v-C)`$ since $`v\ge v_\lambda`$. The definition of the envelope now gives $`r(T)\le g+Ce^{-c v_\lambda^2}`$. Combine this with its observed lower bound to obtain (1). [Marked estimate with superpolynomial error, equation (2)](how-many-prime-field-digits-one-short-graeffe-score-certifies.md#paying-for-the-degree-at-the-shorter-width)
