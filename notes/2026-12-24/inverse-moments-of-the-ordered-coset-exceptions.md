# Inverse moments of the ordered coset exceptions

## A series determined by cyclic groups

Fix $T=0.17$. At each bit length $n$ take the [coset counts](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles) $`N_n(\tau)`$ on $0\le\tau\le T$. In each multiplicative coset of size at most $\sqrt n$ modulo an $n$-bit prime, sort the values $D(x)/n$ on its members of order at least $n$ in increasing order. For $1\le i\le\lfloor\sqrt n\rfloor$ let $`v_{n,i}`$ be the least $i$-th value over all the lists, using $+\infty$ for a missing value. In particular $`N_n(\tau)`$ counts the $`v_{n,i}\le\tau`$.

For each positive integer $j$ put

~~~math
       a_{n,j}=\frac1{j\sqrt n}
              \sum_i\big(v_{n,i}^{-j}-T^{-j}\big)_+ .
~~~

The following conclusions also hold if the numbers sorted are $`\ln|E(x)|/n`$. This version uses just cardinalities of sets of sums.

**Theorem.** The limits $`a_j=\lim_{n\to\infty}a_{n,j}`$ exist and are positive. Write $L$ for the infimum of the positive log Mahler measures of nontorsion algebraic units. Then

~~~math
  \boxed{\begin{aligned}
     \lim_{j\to\infty}a_j^{1/j}&=1/L,
     \\ \sup_{n\ {\rm sufficiently\ large}}a_{n,j}^{1/j}
                   &\le (12e^{-3}+o(1))
                          \left(\frac{j}{\ln j}\right)^3 .
  \end{aligned}}                                                       \tag{1}
~~~

Use $1/0=+\infty$. The starting length in the supremum is absolute, independent of $j$. Thus the radius of the power series with coefficients $`a_j`$ equals $L$. Uniform exponential binary growth asks for any exponential upper bound on these moments in place of the second estimate in (1).

## Why the singular weights are allowed

Put $`C(\tau)=\lim N_n(\tau)/\sqrt n`$. The finite domination [inequality (4)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#all-the-exceptions-in-one-coset-lift-together) and [decay estimate (9)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#decay-near-zero) give

~~~math
 \begin{aligned}
 a_{n,j}&=\int_0^T\frac{N_n(\tau)}{\sqrt n}\frac{d\tau}{\tau^{j+1}},
 \\ a_j&=\int_0^T C(\tau)\frac{d\tau}{\tau^{j+1}},\qquad
 a_{n,j}\le\left(1+O\left(\frac{\ln n}{\sqrt n}\right)\right)a_j .
 \end{aligned}                                                        \tag{2}
~~~

The first formula is direct integration of the steps. The bound on the counts by twice the limiting function holds for all sufficiently large $n$ and every $\tau$ in the interval. The decay makes that dominating function integrable against every displayed weight, proving the second formula. Uniform convergence of the original counts alone would not justify these integrals.

The [degree-ten example](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-positive-value-and-the-remaining-zero-test) gives $`L<T`$ and $C(T)>0$. A nonreciprocal unit has log measure at least $\ln(5/4)/2$ by the elementary disc estimate. To cover the whole interval here one can strengthen that estimate as follows. In the [unit-disc proof](one-short-nonzero-sum-of-forward-and-reverse-powers.md#why-the-reverse-powers-are-useful) the two functions bounded by one have constant terms of modulus $e^{-H}$. For any analytic function $g$ bounded by one on the disc, its coefficient of degree $k\ge1$ has modulus at most $`1-|g(0)|^2`$. Average over the $k$-th root rotations, write the average as a function of $z^k$ and use Schwarz–Pick at zero. Thus the first differing coefficient after multiplication by a sign gives $e^{-H}\le2(1-e^{-2H})$ for a nonreciprocal unit. This is impossible at $H\le T$.

Consequently [the formula for the limit](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles) gives $C(\tau)>0$ exactly for $\tau>L$ in this interval. The first limit in (1) now follows from (2) by taking the limiting power mean of $1/\tau$ under the finite positive measure $`C(\tau)\,d\tau/\tau`$. Its essential supremum is $1/L$, including when infinite.

## The quantitative upper bound

If $L>0$ the upper bound follows at once. Otherwise set $Z=(9/(4\tau))^{1/3}$. For any fixed $\delta\in(0,1)$, the decay estimate gives $C(\tau)\le\exp(-(1-\delta) Z\ln Z)$ for sufficiently large $Z$. In (2) the integral becomes

~~~math
          3(4/9)^j\int_{(9/(4T))^{1/3}}^\infty
                             Z^{3j-1} C(9/(4Z^3))\,dZ .
~~~

Up to $`Z_0=j/(\ln j)^2`$ use $C\le1$, giving a $j$-th root $`O(Z_0^3)`$. Above $`Z_0`$ the integral including its prefactor is bounded by

~~~math
            3(4/9)^j\frac{\Gamma(3j)}
                       {((1-\delta)\ln Z_0)^{3j}} .
~~~

Stirling's formula, then $\delta\downarrow0$, gives $(4/9)(3/e)^3=12e^{-3}$ as asserted. Apply (2) to obtain the uniform statement.

## An analytic criterion with no assumed convergence at zero

Define the regularized integral off $[0,T]$ by

~~~math
                  F(z)=\int_0^T\frac{C(\tau)}{\tau-z}\,d\tau .
~~~

It is the limit of the same integrals for the normalized finite counts, locally uniformly off that interval. All derivatives from the negative real axis exist at zero, and $`F^{(j)}(0^-)/j!=a_j`$ for $j\ge1$ by (2). In particular these derivatives have been identified even if their series has radius zero.

A sufficient and necessary condition for a positive gap is that $F$ satisfy **some nontrivial homogeneous linear differential equation with coefficients analytic near zero**, on a negative interval ending at zero. The leading coefficient may vanish at zero. This allows singular differential equations as well.

Indeed if $L>0$, then $F$ extends analytically across zero and is positive there, so one can take the first-order equation with logarithmic derivative $F'/F$. Conversely, suppose $L=0$. The limit $C$ is locally piecewise linear with finitely many pieces on every compact subinterval of $(0,T]$ by the [finite cutoff](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#an-explicit-finite-approximation). It is positive and decays faster than every power at zero. Thus there are genuine changes of slope arbitrarily close to zero, since otherwise it would be affine near zero and hence zero there.

At an interior change of slope $b$ with jump $J\ne0$, subtract the affine part on a small interval $[b-h,b+h]$. The remainder there is $`J(\tau-b)_+`$. Integration gives a contribution to $F$ of

~~~math
             J\left[h+(z-b)
                \big(\log(b+h-z)-\log(b-z)\big)\right].
~~~

The affine integral continues locally across $b$ from the upper half-plane, as does the integral outside that interval. The displayed term has a genuine logarithmic singularity at $b$. On the other hand the leading coefficient of any proposed equation, chosen not identically zero, is nonzero on a sufficiently small punctured disk. The equation continues from the negative interval to the upper half of this disk by the identity theorem. Its solutions continue analytically across each ordinary point $b$ there on the positive real axis, contradicting these singularities.

No such equation has been established. This criterion isolates the missing analytic input without assuming that a smooth one-sided expansion converges.

## A recurrence on bounded powers with exponentially small error

Set $`w_{n,i}=(1-\min(T,v_{n,i})/T)`$ and use the bounded moments

~~~math
       b_j=\lim_{n\to\infty}
           \frac1{(j+1)\sqrt n}\sum_i w_{n,i}^{j+1}
          =\int_0^T (1-\tau/T)^j C(\tau)\,\frac{d\tau}T,
                      \qquad j\ge0 .                                  \tag{3}
~~~

The equality follows by integrating the finite counts and using bounded convergence. A nontrivial polynomial-coefficient linear recurrence for this **one sequence** would suffice. Even an exponentially small error would suffice. More precisely,

~~~math
 \boxed{\begin{aligned}
 L>0 \quad\Longleftrightarrow\quad
 &\text{there are fixed polynomials }P_0,\ldots,P_r
                 \text{, not all zero, and }0\lt q<1
 \\ &\text{such that }\quad
              \sum_{i=0}^r P_i(j)b_{j+i}=O(q^j).
 \end{aligned}}                                                        \tag{4}
~~~

If $L>0$, then $`b_j\le(1-L/T)^j`$, so the bound follows even for $`P_0=1`$ alone. Suppose $L=0$. Write $`G(w)=\sum_{j\ge0} b_jw^j`$. For $`0<|w|<1`$,

~~~math
                   G(w)=\frac1w F\left(T(1-1/w)\right).
~~~

Consequently continuation from the upper half-plane has genuine singularities at $w=T/(T-b)$ for every interior change of slope $b$. These points approach one from above.

Multiplying the recurrence in (4) by $w^{j+r}$ and summing gives an inhomogeneous differential equation for $G$. The operator on the left is

~~~math
               \sum_{i=0}^r w^{r-i}P_i(w\,d/dw-i).
~~~

It is nonzero, since its different shifts give distinct powers of $w$ on any monomial of sufficiently large degree. The right side consists of a polynomial of initial terms and a series analytic for $`|w|<1/q`$. The equation extends by the identity theorem to the upper half of that disk, using the displayed formula for $G$. There the solution must continue analytically across each real point in $(1,1/q)$ where the leading polynomial is nonzero. Only finitely many points can fail this test, a contradiction.

The error in (4) could also be any sequence whose generating function extends analytically from the unit disk through a neighborhood of one, by the same argument. A recurrence for each finite list separately does not imply (4). For fixed $n$ the sequence multiplied by $j+1$ is a finite linear combination of geometric sequences. The number of terms can increase with $n$.
