# Sharp affine overlaps and the Poisson kernel at the Abel minimum

## A test using a single intersection

For a nonempty set $W$ in a prime field and a nonzero multiplier $x$, put

~~~math
 S=W+xW,\qquad a_l(W)=\ln\frac{|S-x^l S|}{|W|},\qquad
 A_t(W)=t^2\sum_{l\ge1}(1-t)^{l-1}a_l(W).
~~~

Fix $`0<t\le1/24`$. Use sequences with $`|W|,p/|W|,\mathop{\mathrm{ord}}_p(x)\to\infty`$ on which $`A_t(W)`$ tends to its smallest possible limiting value $G(t)$. Call these minimizing sequences at $t$. They are defined entirely by the four additive summands above. At a given prime the sum is evaluated over one period by a geometric series.

For each positive integer $r$ let

~~~math
 L_r(t)=\sup\ \limsup\ \max_{b\in\mathbb F_p}
                   \frac{|W\cap(b+x^r W)|}{|W|}
~~~

over these sequences. Let $`H_t`$ be the least log Mahler measure among the finite list of units minimizing the [exact Abel score (1)](abel-averages-of-four-dilates-in-prime-cycles.md#exact-formulas-and-a-tauberian-comparison), and $h$ the infimum of positive log measures of algebraic units. Then

~~~math
       \boxed{\displaystyle L_r(t)=L_1(t)^r=e^{-rH_t},
             \qquad \lim_{t\downarrow0} L_1(t)=e^{-h}.}               \tag{1}
~~~

All the suprema are achieved simultaneously, with $b=0$, even if $`|W|\le\sqrt p`$ and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ are imposed. For any fixed list of nonnegative exponents including zero, the same maximum for a common intersection of translates of the corresponding dilates is given by (1) at the largest exponent.

Consequently it suffices to show that **a fixed positive fraction leaves $W$ in one multiplication step** at arbitrarily small fixed $t$, for all minimizing sequences. One can set $b=0$ for this test. Equivalently one can require a uniform bound on the spectral density at frequency zero, as shown below. The uniformity in $t$ is open. Unconditionally, as $t\downarrow0$,

~~~math
    \boxed{\displaystyle
    1-L_1(t)\ge \left(\frac94-o(1)\right)
             \left(\frac{\ln\ln(1/t)}{\ln(1/t)}\right)^3 .}           \tag{2}
~~~

Indeed $`h\le H_t\le G(t)\to h`$ by the exact Abel score. Its minimizing degrees are less than $1/t$. If $`H_t\to0`$, the degrees tend to infinity by finiteness at bounded degree and bounded measure, so the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md) implies (2) by eventual monotonicity of $(\ln\ln d)/\ln d$. A positive limiting $`H_t`$ gives (2) directly.

## An inclusion at two different lags

Put $U=W\cap(b+x^{-r}W)$. The maximum fraction over $b$ is unchanged on reversing the sign of $r$, by multiplying the intersection by $x^r$ and translating. Since $U\subseteq W$ and $x^r U\subseteq x^r b+W$, we have for every $l\ge1$

~~~math
       (U+xU)-x^{l+r}(U+xU)
          \subseteq -x^{l+r}(1+x)b+S-x^l S .
~~~

In particular for nonempty $U$,

~~~math
                     \ln(|U|/|W|)\le a_l(W)-a_{l+r}(U).             \tag{3}
~~~

This finite inequality compares two different sets using the same multiplier. The point of the Abel minimum is to make the large-$`l`$ subtraction sharp.

Pass to a subsequence realizing a positive limiting overlap and apply the [simultaneous lifting argument](abel-averages-of-four-dilates-in-prime-cycles.md#simultaneous-lifting-to-one-number-field). It applies because $`A_t(W)\ge t\ln(|S|/|W|)`$. It gives a fixed algebraic multiplier $\alpha$. For any fixed finite list of lags its lift is pointwise injective and preserves the sumset equalities also on every subset of $W$, so the same lift works for $U$.

By the [four-dilate lower bound (5)](abel-averages-of-four-dilates-in-prime-cycles.md#the-sharp-lower-bound-for-the-four-terms) and minimality, $\alpha$ is a minimizing unit. Denote the logarithms of its conjugate moduli by $`u_i`$, its log measure by $H$, and put

~~~math
     f(v)=\sum_i\ln(1+e^{v u_i})
            =vH+\sum_i\ln(1+e^{-v|u_i|})\qquad(v\ge0).
~~~

At every fixed $l\ge1$ we have both

~~~math
        a_l(W)\longrightarrow f(1)+f(l),\qquad
                   \liminf a_{l+r}(U)\ge f(1)+f(l+r).               \tag{4}
~~~

For the first assertion each coefficient has the corresponding lower bound. If one exceeded it by a fixed amount on a subsequence, its strictly positive weight and the lower bounds at all the other lags would contradict optimality by Fatou's lemma. The second assertion uses the same lower bound on the lift of $U$, whose size tends to infinity because the overlap has positive limit. It does not require $U$ to be optimal.

From (3) and (4) the limiting log overlap is at most $f(l)-f(l+r)$ for every fixed $l$. As $l\to\infty$ the bounded part of $f(l)$ tends to the number of neutral conjugates times $\ln2$. We get the upper bound $`-rH\le-rH_t`$. Taking a subsequence as above suffices for a uniform upper bound on the original upper limit.

For equality use the [embedding boxes attaining all coefficients](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients) at a unit with $`H=H_t`$. In the product of real intervals and complex discs of radius $\ln p$, intersection with the image under $\alpha^r$ multiplies each radius by $`\min(1,e^{ru_i})`$, once per real coordinate and twice per complex pair in the volume product. Multiplication by the unit preserves the lattice. The intersection of lattice point sets thus has relative size tending to

~~~math
                         \prod_i \min(1,e^{ru_i})=e^{-rH_t}.
~~~

Reduction is injective on the original box, so at least this fraction survives. The intermediate dilates contain the intersection coordinate by coordinate. This proves all the claims in (1).

## The sharp spectral bound

On the space of complex functions on the prime field with counting measure take $`v=\mathbf1_W/\sqrt{|W|}`$ and the unitary permutation $Tf(y)=f(x^{-1}y)$. Its spectral measure at $v$ is a probability on the circle, with moments

~~~math
               \langle T^r v,v\rangle=\frac{|W\cap x^r W|}{|W|}.
~~~

Equivalently, put mass at each eigenvalue equal to the squared norm of the corresponding orthogonal projection of $v$. For each fixed $t$, **every** weak limit of these probabilities on a minimizing sequence has a real analytic density $w$ with respect to angular probability $d\theta/(2\pi)$. Put $`q=e^{-H_t}`$. Then

~~~math
      \boxed{\displaystyle
          \|w\|_\infty=w(0)\le\frac{1+q}{1-q}=\coth(H_t/2).}         \tag{5}
~~~

Indeed by (1) its Fourier coefficients are real, symmetric and between zero and $`q^{|r|}`$. Their series converges absolutely, also in the open strip $`|\mathop{\mathrm{Im}}\theta|<H_t`$ locally uniformly. Its sum represents the limiting probability by uniqueness of Fourier coefficients, is largest at zero and satisfies (5). The same conclusion applies to affine permutations $y\mapsto xy+b$ because their iterates are affine with slopes $x^r$, even with $b$ depending on the input.

Equality in (5) forces every coefficient to attain its bound. The boxes above achieve precisely this density,

~~~math
          w(\theta)=1+2\sum_{r\ge1}q^r\cos(r\theta)
                     =\frac{1-q^2}{1-2q\cos\theta+q^2}.
~~~

In particular the extremal spectral measures tend to a point mass at one if uniform growth fails. The angular scale can be specified without knowing $`H_t`$. For example the supremum of the upper limiting values of

~~~math
       1+2\sum_{r\ge1}(1-t)^r\frac{|W\cap x^r W|}{|W|}
~~~

at the same $t$ equals

~~~math
        \boxed{\displaystyle \frac{1+(1-t)e^{-H_t}}{1-(1-t)e^{-H_t}}.} \tag{6}
~~~

Geometric domination justifies the upper bound and equality. This statistic too is a single finite sum over one period after division of the nonconstant part by the geometric denominator. In (6) one may keep only $r\le\lceil1/t\rceil$ without changing whether the upper bounds remain finite as $t\downarrow0$. Indeed, the omitted fraction of the maximal nonconstant part is $((1-t)q)^{\lceil1/t\rceil}\le e^{-1}$.

By (2) the right sides of (5) and (6) are each at most

~~~math
          \left(\frac89+o(1)\right)
             \left(\frac{\ln(1/t)}{\ln\ln(1/t)}\right)^3 .
~~~

A constant upper bound along even one sequence $t\downarrow0$ would prove the desired positive rate. Nothing here assumes a spectral gap on all vectors of a cyclic permutation. Only normalized indicators at the stated additive minima are used.

## Keeping a single coefficient instead of the series

Fix an integer $j\ge24$ and now minimize just $`a_j(W)/j`$, with asymptotic minimum $g(j)$. Write $`L_r^*(j)`$ for the analogous maximal overlap. The same argument at $l=j$ gives, with both extrema over the minimizing units for this coefficient,

~~~math
   \exp(-r\min_\alpha H_\alpha)
       \le L_r^*(j)\le
        \exp\left(-\min_\alpha\big(f_\alpha(j+r)-f_\alpha(j)\big)\right).
                                                                         \tag{7}
~~~

The lower bound uses the boxes. Each minimizing unit has degree $d$ with $d/j=o(1)$ uniformly as $j\to\infty$, because $d\ln2/j\le g(j)-h\to0$. As $`0\le H_\alpha-f_\alpha'(v)\le d/(ev)`$ by $y e^{-y}\le1/e$ for $y\ge0$, (7) gives

~~~math
                      \lim_{j\to\infty}L_r^*(j)=e^{-rh}
~~~

for every fixed $r$. Thus the one-step test also works if the optimization is over a single count of four summands.

There is an unconditional estimate at each such scale. With $`z_i=|u_i|/2`$ we have $`\sum_i z_i=H_\alpha`$, and $\tanh y\ge y/(1+y)$ for $y\ge0$ by $e^{2y}\ge1+2y$. Therefore

~~~math
   f_\alpha'(j)=\sum_i z_i\tanh(jz_i)
          \ \ge\ \sum_i\frac{jz_i^2}{1+jz_i}
          \ \ge\ \frac{jH_\alpha^2}{d+jH_\alpha}.
~~~

Use $d/j\le g(j)/\ln2$, $`H_\alpha\le g(j)`$ and the degree estimate used in (2) for every minimizer at $j$. Convexity of $`f_\alpha`$ and (7) give for all large $j$ and all integers $r\ge1$,

~~~math
           L_r^*(j)\le
            \exp\left(-\frac{c r}{g(j)}
                        \left(\frac{\ln\ln j}{\ln j}\right)^6\right)
~~~

with an absolute $c>0$. The bounds here are taken at fixed $j,r$ before varying the lags.
