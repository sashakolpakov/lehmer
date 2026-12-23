# The exact Abel deficit at a fixed binary row

The deficit for two overlapping rows has a length limit. Its excess over the neutral dimension term is strictly positive and comparable to the log volume lost at the neutral boundary. For Salem numbers of large degree $d$ and small log measure $H$ the excess has order $dH^2$. We first give a uniform formula for all the shifts, including bounded ones where the endpoints contribute.

## The overlap profile

Let $\beta$ be a nontorsion algebraic unit of degree $d$ with $H=\ln M(\beta)\le1/100$ and $b>0$ conjugates on the unit circle, counting both members of a complex pair. Put

~~~math
 B_m=\sum_{i=0}^{m-1}\{0,\beta^i\},\qquad
 f_{m,j}=\ln\frac{|B_m+\beta^j B_m|}{|B_m|}
                    \qquad (0\le j\le m).
~~~

Use the [volume limit](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) with $\theta=\beta$. Let $K$ and $`K_2`$ be the visible neutral bodies for digits $`\{0,1\}`$ and $`\{0,1,2\}`$ respectively. For the binary row let $`E_-,E_+`$ be its contracting and reversed expanding attractors, with contractions $T,S$. Write $J$ for the limiting convex hull of all normalized binary neutral readings. Use the same real coordinates for all three neutral bodies. Define

~~~math
 \begin{aligned}
   \Phi(t)&=\ln\frac{|tK+(1-t)K_2/2|}{|K|}\qquad (0\le t\le1),
   \\ L_j&=\ln\frac{|E_-+T^j E_-|\,|E_++S^j E_+|}{|E_-|\,|E_+|},
             \qquad \Delta=\ln\frac{|J|}{|K|}.
 \end{aligned}
~~~

Sums of sets are Minkowski sums and bars on bodies denote real volume. The function $\Phi$ is continuous by continuity of convex volume. Also $`L_j\to0`$ by compactness and contraction, since both attractors contain zero and have positive volume.

**Theorem.** At each fixed $\beta$, uniformly for $0\le j\le m$ as $m\to\infty$,

~~~math
       \boxed{f_{m,j}=jH+L_j+b\ln2+\Phi(j/m)+o_\beta(1).}           \tag{1}
~~~

For the [Abel deficit](../2026-12-21/the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#the-abel-deficit) put $`r_m=1-1/m`$ and

~~~math
       D_m=m\,\frac{\sum_{j=1}^m r_m^{j-1}f_{m,j}}
                        {\sum_{j=1}^m j r_m^{j-1}}-f_{m,m}.
~~~

Then

~~~math
     \boxed{\displaystyle
       \mathcal E=\lim_{m\to\infty}D_m-\frac{b\ln2}{e-2}
                  =\frac{\int_0^1 e^{-t}\Phi(t)\,dt}{1-2/e},\qquad
       0<\frac{\Delta}{2(e-2)}
          \le\mathcal E\le\frac{e-1}{e-2}\Delta .}                  \tag{2}
~~~

## Reading the limit in prime cycles

Take any prime $p$ and any root $x$ of the minimal polynomial of $\beta$ modulo $p$. In the additive group $`C_p`$ form

~~~math
       B_m(x)=\left\{\sum_{i=0}^{m-1}a_i x^i\bmod p:
                                   a_i\in\{0,1\}\right\}.
~~~

If $`2mH+d\ln(4m)<\ln p`$, then every count defining $`f_{m,j}`$ agrees exactly with the corresponding count of $`B_m(x)`$ or $`B_m(x)+x^j B_m(x)`$, simultaneously for $0\le j\le m$. Indeed each nonzero difference has log absolute norm at most $2mH+d\ln(4m)$ by the triangle inequality in every embedding. A difference killed by the reduction has norm divisible by $p$. The same test on $\beta^i-1$ gives $`\mathop{\mathrm{ord}}_p(x)>2m`$.

In particular take $`m=\lceil\log_2 p\rceil`$ and let $p$ tend to infinity through such primes. The norm condition holds eventually at fixed $\beta$, and (1) and (2) hold in these cycles for **every** choice of root. There are infinitely many such primes. Otherwise evaluating the minimal polynomial at a large multiple of all of them gives an integer of absolute value greater than one, coprime to them all since the constant term is $\pm1$. Any prime divisor then gives a new root.

## Proof for all shifts

Write $N=m+j$. The overlap uses consecutive blocks of binary, ternary and binary digits of lengths $j,m-j,j$. First suppose $j,m-j\to\infty$ and $j/m\to t$. The [product limit](the-volume-of-consecutive-blocks-with-different-alphabets.md#the-product-limit) has the same two endpoint factors and lattice $\mathbb Z[\beta]$ as the ordinary row. Its neutral body with normalization by $m$ instead of $N$ is $`2tK+(1-t)K_2`$. Hence

~~~math
       e^{-jH}\frac{|B_m+\beta^j B_m|}{|B_m|}
               \longrightarrow
       \frac{|2tK+(1-t)K_2|}{|K|}=2^b e^{\Phi(t)} .                 \tag{3}
~~~

For $j\to\infty$ with $m-j$ bounded, the same conclusion holds at $t=1$. Indeed the overlap contains $`B_N`$. Enlarge the middle block by $s=\lfloor\sqrt m\rfloor$ sites on each side, retaining total length $N$. This gives the upper set $`B_{m+s}+\beta^{j-s} B_{m+s}`$. Both bounds, divided by $`|B_m|e^{jH}`$, tend to $2^b$ by the volume limit and (3).

For fixed $j$ put $l=m-j$ and $`A_l=\sum_{i=0}^{l-1}\beta^i\{0,1,2\}`$. The overlap is a finite union of translates of $`\beta^j A_l`$, with independently chosen left and right binary blocks of length $j$. Use the normalized coordinates $`U_n z=(z_-,z_0/n,S^{n-1}z_+)`$ of the volume limit. Passing from $`U_l z`$ to $`U_N\beta^j z`$ acts by

~~~math
           \mathop{\mathrm{diag}}\big(T^j,(l/N)R^j,S^j\big),
~~~

where $R$ is multiplication by the neutral conjugates. This map takes the normalized lattice at length $l$ onto that at length $N$ because $\beta$ is a unit. Use its image of a fundamental tiling with vanishing mesh at $l$ for every translate. By convergence in volume of symmetric difference, the union of the cells for the middle block tends to

~~~math
     T^j(E_-+E_-)\ \times\ K_2\ \times\ S^j(E_++E_+).
~~~

Here $`R^jK_2=K_2`$, and the ternary endpoints are sums of two independent binary endpoints. The linear maps converge to an invertible map at fixed $j$, so the assertion follows also for the varying maps by continuity in volume under small linear changes.

The translations converge to all choices of a binary length-$`j`$ prefix on each endpoint, with zero neutral displacement in this scaling. Indeed the distant block at either endpoint tends to zero, and the right block is read in reverse. Write $`P_j`$ for the contracting prefixes. Then $`P_j+T^j E_-=E_-`$, so the resulting contracting union is $`E_-+T^jE_-`$. The reversed endpoint gives $`E_++S^jE_+`$ in the same way. Convergence in volume persists under finitely many converging translations and their union. Thus the normalized cells of the entire overlap tend to

~~~math
             (E_-+T^jE_-)\ \times\ K_2\ \times\ (E_++S^jE_+).
~~~

Each such cell has volume $`e^{-(N-1)H}N^{-b}\mathop{\mathrm{covol}}(\mathbb Z[\beta])`$. Comparing with the volume limit for $`B_m`$ and using $N/m\to1$ yields (1) at fixed $j$. Every sequence of shifts has a subsequence covered by one of the preceding cases. This proves uniformity.

## The strict excess

The [two neutral body inclusions and support bound](a-strict-two-row-limit-from-one-neutral-plane.md#two-neutral-bodies) applied with both weights one give

~~~math
          K\subseteq (K+J)/2\subseteq K_2/2\subseteq J,\qquad
          \Delta>0.
~~~

Indeed $`K_2\subseteq 2J`$ by adding the two binary readings. In a unit direction on one neutral plane the support of $K$ is below that of $J$ by at least $H^2/4$ in ordinary real and imaginary coordinates. Since $J$ has interior this costs positive volume. Brunn–Minkowski and the weighted arithmetic-geometric mean inequality now give

~~~math
      \tfrac12(1-t)\Delta\le (1-t)\Phi(0)
                               \le\Phi(t)\le\Phi(0)\le\Delta .
~~~

The terms $jH$ cancel exactly in $`D_m`$, and the weighted mean contribution of $`L_j`$ tends to zero. The remaining sums in (1) give Riemann integrals, since $`r_m^{j-1}=e^{-j/m}+o(1)`$ uniformly. Using $\Phi(1)=0$ and

~~~math
        \int_0^1 te^{-t}\,dt=1-2/e,\qquad
        \int_0^1(1-t)e^{-t}\,dt=1/e
~~~

gives (2). For Salem numbers the [neutral volume deficit estimate](the-order-of-the-neutral-volume-deficit-for-salem-units.md#the-estimates) with $q=k=1$ therefore yields, for large $d$ with absolute constants,

~~~math
        \frac{3}{2\pi(e-2)}bH^2-O(1)
                    \le\mathcal E\ll bH^2.
~~~

Here $b=d-2$ and $bH^2\to\infty$ by the [degree estimate](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). The limit in length is taken before varying the degree.

## Recovering the profile from counts or from Abel averages

For a width $n$ put $m=\lfloor\sqrt n\rfloor$ and take the same shift $m$ in two different rows. Then

~~~math
 \boxed{\displaystyle
     \ln\frac{|B_n+\beta^m B_n|\,|B_m|}
                  {|B_n|\,|B_{2m}|}
          = f_{n,m}-f_{m,m}\longrightarrow \Phi(0),\qquad
                \frac{\Delta}{2}\le\Phi(0)\le\Delta .}              \tag{4}
~~~

This uses just four counts. Both the linear term and the dimension term cancel. In particular for the Salem case above the limit has order $dH^2$ for large $d$. For $b=0$ and $H\le1/400$ put $\Phi=0$. The [hyperbolic endpoint estimate](../2026-12-21/the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#the-coefficient-for-a-fixed-unit) gives $`f_{l,j}=jH+o_\beta(1)`$ whenever $j\to\infty$ and $j\le l$, so (4) gives zero in this case.

All counts here transfer to a single $n$-bit prime as above. In particular under [the two prime-cycle bounds (1)](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-theorem-in-one-prime-cycle), only a [finite list of lifts](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-finite-list-of-lifts) is needed at each fixed doubling bound. Thus the four-count log ratio is uniformly $o(1)$ on inputs with a hyperbolic lift and bounded below by a positive constant on those with a neutral lift, for sufficiently large $n$. The constant and starting length can depend on the doubling bound.

More generally $`f_{l,m}-f_{m,m}\to\Phi(t)`$ if $m\to\infty$, $m\le l$ and $m/l\to t$. The integer $b$ is itself recovered by rounding

~~~math
                    \frac{2f_{m,m}-f_{2m,2m}}{\ln2}
~~~

for all sufficiently large $m$, by (1) or the hyperbolic estimate. These counts also transfer when $2m\le n$. By the [Minkowski volume polynomial, formula (1.1)](https://web.math.princeton.edu/~rvan/yairb190305.pdf#page=1), $P(t)=\exp\Phi(t)$ is a polynomial of degree at most $b$ with $P(1)=1$. Thus the limits at any $b$ additional distinct points of $[0,1)$ determine the entire profile by interpolation.

There is a converse from Abel averages alone once $b$ is known. For $\lambda>0$ define the excess at that parameter by

~~~math
 R(\lambda)=\lim_{l\to\infty}\frac1l\sum_{j=1}^l
        e^{-\lambda j/l}\left(f_{l,j}-\frac jl f_{l,l}
                                  -(1-j/l)b\ln2\right)
          =\int_0^1 e^{-\lambda t}\ln P(t)\,dt.                      \tag{5}
~~~

The last equality follows from (1) because $`L_j\to0`$, or from the hyperbolic estimate and the boundedness of the finitely many small-shift gains at fixed $\beta$. In particular $R(1)=(1-2/e)\mathcal E$ and

~~~math
             \frac{\Phi(0)}{e-2}\le\mathcal E
                           \le\frac{e-1}{e-2}\Phi(0).
~~~

**Any $b$ distinct positive parameters in (5) determine the whole polynomial $P$.** Suppose $`P_1,P_2`$ are two candidates positive on $[0,1]$ and equal to one at $1$. Unless identical, the difference of their logs changes sign at $s\le b-1$ interior points since its sign equals that of $`P_1-P_2`$. Take a nonzero linear combination of $s+1$ of the exponentials vanishing at those $s$ points. It has no further zeros and all the prescribed zeros are simple. Indeed a nontrivial combination of $s+1$ distinct real exponentials has at most $s$ zeros counted with multiplicities, by induction after dividing by one exponential and differentiating, using Rolle's theorem. After a choice of sign its product with the log difference is nonnegative everywhere and positive on an interval. The integral cannot vanish, contradicting equality of the $s+1$ averages. When $b=0$ the polynomial is already one.

This inversion concerns the limiting profile. It gives no rate uniform in the degree for taking the limits in (4) or (5).
