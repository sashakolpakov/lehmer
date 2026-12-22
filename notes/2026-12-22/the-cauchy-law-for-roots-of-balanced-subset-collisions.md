# The Cauchy law for roots of balanced subset collisions

For an odd prime $p$ let $`n=\lceil\log_2 p\rceil`$ and let $x$ have multiplicative order at least $n$. Write $\Sigma$ for the binary subset sums of the powers $x^i$, $`0\le i<n`$, and put

~~~math
             g=\frac1n\ln|\Sigma|,\qquad
             \delta=g+\frac{\ln(n+1)}n\le 2g.
~~~

The last inequality follows by adding one nonzero power at a time. Until the whole field is reached each addition increases the size by at least one.

Let $`N_j`$ count ordered pairs of disjoint $j$-sets of positions whose sums agree modulo $p$. Include $`N_0=1`$. Use

~~~math
     Z(w)=\sum_j N_j w^{2j},\qquad
     Q(z)=z^n Z(1/z)=\prod_{i=1}^n(z-\xi_i).
~~~

Count every root with its multiplicity, including any at zero. The following results use just these counts. The [earlier circle law](../2026-12-20/a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md) concerns a different polynomial counting quadruples of supports.

## What a small support forces

Write $`N(T)=\#\{i:|\xi_i|>T\}`$, and define the logarithmically averaged count and the mean radius by

~~~math
     J(R)=\frac Rn\int_R^\infty N(t)\frac{dt}{t},
                     \qquad A=\frac1n\sum_i|\xi_i|.
~~~

**Theorem.** Along every sequence of eligible inputs with $g\to0$ the empirical distribution of the roots converges weakly to the Cauchy law on the imaginary axis,

~~~math
      \frac1n\sum_i\delta_{\xi_i}\ \longrightarrow
                         \ \frac{2\,dy}{\pi(4+y^2)}\quad(z=iy).
                                                               \tag{1}
~~~

There is also a uniform estimate at moving radii. For $R\ge4$ with $Rg\le1$,

~~~math
 \boxed{\displaystyle
      \frac{R N(R)}n=\frac4\pi
           +O\big((Rg)^{1/3}+R^{-2}\big),\qquad
      J(R)=\frac4\pi+O\big((Rg)^{2/3}+R^{-2}\big).}                \tag{2}
~~~

In particular every annulus $`R<|z|\le bR`$ with fixed $b>1$, $R\to\infty$ and $Rg\to0$ contains $(4/\pi+o(1))(1-1/b)n/R$ roots.

At every input, with absolute constants,

~~~math
 \boxed{\displaystyle
     \frac4\pi\ln(1/g)-O(1)\ \le\ A
                   \ \le\ \frac4\pi\ln(1/\gamma)+O(1).}             \tag{3}
~~~

Here $\gamma$ is the minimum of $1/100$ and the log Mahler measures of nontorsion algebraic units of degree at most $n/20$ reducing to $x$, using just the cap if there are none. The [calculation at the end of the tail](two-tangent-circles-at-the-end-of-the-cauchy-tail.md#the-additive-constant-in-the-first-moment) gives $A=(4/\pi)\ln(2/g)+o(1)$ on the long reductions available under failure of growth.

## Two equivalent tests

Uniform exponential growth means $`\inf_{p,x}g>0`$ over the eligible inputs. By (3) it is equivalent to the following bound on roots of explicit monic integer polynomials,

~~~math
                     \sup_{p,x}\frac1n\sum_i|\xi_i|<\infty .        \tag{4}
~~~

Indeed under growth $\gamma$ is bounded below, since units with log measures tending to zero would give [arbitrarily long prime reductions with vanishing support rate](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs). A second test is

~~~math
       \boxed{\displaystyle
          \lim_{R\to\infty}\sup_{p,x}J(R)=
          \begin{cases}
               0 & \text{under uniform growth},
               \\ 4/\pi & \text{under failure of growth}.
          \end{cases}}                                              \tag{5}
~~~

For the unsmoothed counts, **any fixed saving** from $4/\pi$ in the uniform upper bound for $RN(R)/n$ along even one unbounded sequence of radii would suffice, by (2). Neither that saving nor (4) is proved here. We do not need an equality for the supremum of the unsmoothed counts.

## The complex upper bound and its real deficit

Write $\mathbb E$ for the average over a uniform $k$ modulo $p$ and an independent uniform angle $y$. Expansion gives

~~~math
     Q(z)=\mathbb E\prod_{i=0}^{n-1}
           \big(z+2\cos(y+2\pi k x^i/p)\big).
~~~

Indeed the angle imposes equal cardinalities and the character imposes equal sums. By convexity of the modulus,

~~~math
      U(z)=\frac1n\ln|Q(z)|\le V(z)=\ln\max(|z+2|,|z-2|).
                                                                    \tag{6}
~~~

On the real axis $0\le V(z)-U(z)\le\delta$ for $`|z|\ge2`$. To see this take two independent subsets sampled with the same retention probability $\theta$. Put $w=\theta(1-\theta)/(\theta^2+(1-\theta)^2)$, which covers $[0,1/2]$. The probability that their sizes and sums agree is

~~~math
            \frac{Z(w)}{(1+2w)^n}\ge \frac1{(n+1)|\Sigma|}.
                                                                    \tag{7}
~~~

This is the sum of squares of probabilities on at most $`(n+1)|\Sigma|`$ outcomes. Take $`w=1/|z|`$ and use evenness of $Z$.

## Integration all the way to the imaginary axis

The deficit $G=V-U$ is nonnegative and superharmonic on each open half-plane, since $V$ is harmonic there. For every $R\ge2$,

~~~math
             \int_{|z|\le 2R} G(z)\,d^2 z\le C R^2\delta .           \tag{8}
~~~

In the right half-plane set $w=(z-R)/(z+R)$. The inverse sends the disk to the half-plane and its center to $R$. The angular average of the pulled-back deficit on every concentric circle of radius below one is at most $G(R)\le\delta$ by the superharmonic mean inequality. Its integral on the unit disk is thus at most $\pi\delta$. On the part corresponding to $`|z|\le2R`$ the inverse derivative has modulus $`|z+R|^2/(2R)\le9R/2`$. This proves (8) on the right, and reflection gives the other half. The estimate includes arbitrarily thin neighborhoods of the axis.

At any fixed radius (8) gives $U\to V$ in local $L^1$ as $g\to0$. The distributional Laplacian of $`\ln|z-\xi|`$ is $`2\pi\delta_\xi`$, by integration around a small circle. Across the imaginary axis the jump of the derivative of $V$ in the direction of increasing real part is $4/(4+y^2)$. Integration by parts therefore gives (1) against smooth compactly supported tests. The limiting mass is one, giving weak convergence.

## Removing the radial average

Let $M(R)$ be the circle average of $U$ at radius $R$, and $`M_0(R)`$ the corresponding average of $V$. The average of $`\ln|Re^{i\theta}-\xi|`$ is $`\ln\max(R,|\xi|)`$, so

~~~math
   M(R)=\ln R+J(R)/R,\qquad
   J(R)=\frac Rn\,\mathop{\rm mean}_\theta
                           \ln|Z(e^{i\theta}/R)|.
                                                                    \tag{9}
~~~

Define $`J_0(R)=R(M_0(R)-\ln R)`$. For the comparison law in (1) the tail is $`T_0(R)=(2/\pi)\arctan(2/R)`$. The derivative of $`M_0(R)`$ with respect to $\ln R$ is the mass of the disk, by integrating the Laplacian of $V$ as above. Since $`M_0(R)-\ln R\to0`$,

~~~math
       J_0(R)=R\int_R^\infty T_0(t)\frac{dt}{t}
                     =4/\pi+O(R^{-2}),\qquad
       0\le J(R)\le J_0(R)\le4/\pi.                                 \tag{10}
~~~

For fixed $R\ge4$ set $f(s)=R(M(Re^s)-\ln(Re^s))$ and let $`f_0`$ be defined with $`M_0`$. Then $f$ is convex, $`f'_+(0)=-RN(R)/n`$, and $`0\le f_0''(s)\le C`$ on $[-1/2,1/2]$ by the formula for $`T_0`$. By polar integration of (8),

~~~math
       f_0-f\ge0,\qquad \int_{-1/2}^{1/2}(f_0-f)\,ds\le C R g .
                                                                    \tag{11}
~~~

Take $a=(Rg)^{1/3}/8$. There exists $t\in[a,2a]$ with $`(f_0-f)(t)\ll Rg/a`$. Convexity gives $f(0)\ge 2f(t)-f(2t)$, so

~~~math
           0\le f_0(0)-f(0)\ll a^2+Rg/a\ll (Rg)^{2/3}.
~~~

The secant slopes from zero to $\pm a$ bound $`f'_+(0)`$ from both sides. Replacing the values at $\pm a$ by their upper bounds $`f_0(\pm a)`$ only weakens the bounds. Hence $`|f'_+(0)-f'_0(0)|\ll a`$. Now use $`f'_0(0)=-R T_0(R)`$ and (10) to obtain (2). This is the Tauberian step. It needs no regularity assumption on individual coefficients or root spacings.

## Integrating the tail

The elementary identity $`\int_0^r\ln(r/R)\,dR=r`$ and (9) give

~~~math
                       A=\int_0^\infty J(R)\frac{dR}R .              \tag{12}
~~~

The lower bound of (3) follows by integration from $4$ to $1/g$ when $g\le1/4$. Both error terms of (2) integrate to $O(1)$ with this weight.

For the upper bound use $J(R)\le R\ln(1+2/R)$ near zero and (10) from $1$ through $2/\gamma$. For $R\ge2/\gamma$ the [sparse signed count (1)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle) with $\lambda=2/(\gamma R)$ gives

~~~math
     \frac{J(R)}R
          \le\frac{\ln Z(1/R)}n
          \le C\big(\gamma\exp(-c(\gamma R)^3)+R^{-2}\big).          \tag{13}
~~~

The first inequality uses nonnegative coefficients and the second drops the equal-size restriction. This last interval contributes only $O(1)$, proving (3).

When $\gamma$ is bounded below, (13) gives $J(R)=O(1/R)$ uniformly. Under failure, at each large $R$ we can choose $g\le R^{-4}$, so (2) and (10) give (5). In all cases, monotonicity of $N$ and (10) give the useful bound

~~~math
                    N(T)/n\le e J(T/e)/T\le 4e/(\pi T).              \tag{14}
~~~

In particular under growth the counts themselves satisfy $N(T)/n=O(T^{-2})$.
