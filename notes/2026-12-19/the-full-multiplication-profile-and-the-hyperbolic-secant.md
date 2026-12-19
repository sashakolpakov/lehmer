# The full multiplication profile and the hyperbolic secant

The [small graph test](the-perron-root-on-the-states-of-returning-words.md#a-test-with-no-subset-sums-in-the-statement) asks whether the Perron root $e^{-h}$ can approach one on a small part of a prime cycle. If uniform growth fails, there must be graphs with a prescribed profile through $R/h$ multiplications for **every** fixed $R$. The extremal profile is the hyperbolic secant. Its Abel transform gives a necessary spectral mass bound on arcs of width comparable to $h$.

## The overlap formula

Use the [selected law and matrices](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time). Write $f=\sqrt\pi$ on the field, extended by zero. Fix $R>0$. Take an integer $k$ and an integral Laurent polynomial $P(X)=\sum_i m_i X^i$ with

~~~math
      |k|\le R/h,\qquad |i|\le R/h\quad(m_i\ne0),\qquad
                    \sqrt h\sum_i |m_i|\le R .
~~~

Define

~~~math
 \begin{aligned}
    Sx&=y^{-k}x+P(y),&
    D&=L^k=\mathop{\mathrm{diag}}(A^k,A^{-k}),
    \\ t&=\sum_i m_i (A^{-i}c,-A^i b),&
    C(k,P)&=\sum_{x\in\mathbb F_p} f(x)f(Sx).
 \end{aligned}
~~~

Put $r_j=-\ln s_j(A^{|k|})$, where $s_j$ are all the singular values with multiplicity. These numbers are nonnegative and $\sum_j r_j=|k|H$ by the contraction and determinant identities.

**Theorem.** Under failure of growth, uniformly over these choices on the selected sequence,

~~~math
 \boxed{\displaystyle
   C(k,P)=
   \left(\prod_j\frac1{\cosh r_j}\right)
   \exp\left(-\frac12\,t^*(I+DD^*)^{-1}t\right)+o(1).}                \tag{1}
~~~

In particular

~~~math
 \begin{gathered}
   C(0,P)=\exp\left(-\frac{\|t\|^2}4\right)+o(1),
   \\ 1\ge C(k,0)\ge\frac1{\cosh(kh)}-o(1).
 \end{gathered}                                                       \tag{2}
~~~

The lower bound follows by $\cosh(a+b)\ge\cosh(a)\cosh(b)$ for nonnegative arguments and $H/h\to1$. Equality up to $o(1)$ holds with exactly one expanding conjugate, necessarily real, in particular for Salem lifts. If that root is $\beta=e^H$ then $A=e^{-H}$ in dimension one and

~~~math
   C(0,P)=\exp\left(-\frac{(e^{2H}-1)P(\beta)^2+
               (1-e^{-2H})P(\beta^{-1})^2}4\right)+o(1).
~~~

## Changing the law in a quadratic expression

Let $X=(Z,W)$ under $\pi$, and let $G$ be a centered real normal vector of covariance $I/2$ in the same space. Put

~~~math
                    F(v)=\|v\|^2-\|Dv+t\|^2 .
~~~

We claim that $F(X)$ and $F(G)$ differ by $o(1)$ in bounded Lipschitz distance. This step is needed because the number of coordinates is unbounded.

For $k\ge0$ the purely quadratic part of $F(X)$ telescopes as

~~~math
 \|X\|^2-\|DX\|^2
   =\gamma^{-2}\sum_{l=0}^{k-1}
     \big((b^*A^{l+1}Z)^2-(b^*A^{-l}W)^2\big).
~~~

Indeed $`I-A^*A=\gamma^2cc^*`$ and $`b^*A=\gamma^2 c^*`$. For negative $k$ interchange the two components and use $|k|$. Thus the quadratic part is a linear combination of squares of the [scaled rows (4)](two-independent-gaussian-projections-at-the-inverse-decay-time.md#rows-needed-for-multiplication), with total absolute coefficient $O_R(1)$ since $|k|h\le R$. Using (4) there with $2R+1$ in place of $R$, the linear part $`-2t^*DX`$ is a combination of those rows with total absolute coefficient $O_R(1)$ since $\sqrt h\sum |m_i|\le R$. The constant term is bounded by the same power estimates.

Truncate each scaled projection to $[-B,B]$. By uniform integrability of the squares the resulting mean absolute error tends to zero as $B\to\infty$, uniformly along the sequence for either law. For fixed $B$ use independent sampling with probabilities proportional to absolute coefficients to approximate the combination of clipped terms by $N$ terms. The expected absolute error is $O_{R,B}(N^{-1/2})$ under both laws. For fixed $N,B$ the comparison for finite lists of rows applies to the resulting bounded Lipschitz tests, uniformly over the samples. Send $N$ and then $B$ to infinity to prove the claim.

## Evaluating the Gaussian integral

By [the walk formula (3)](transport-of-the-perron-law-through-an-inverse-decay-time.md#arbitrary-coefficient-lists) the log mass ratio equals $F(X)+o_{\Pr}(1)$ outside an event of vanishing probability. Apply the preceding comparison to $\min(e^{v/2},B)$ as a function of a real argument $v$. The expected mass ratio is at most one, and $\mathbb E\exp F(G)=1$ by $|\det D|=1$. Thus the two discarded tails for the square roots cost at most $2/B$. This proves

~~~math
       C(k,P)=\mathbb E\exp\big(F(G)/2\big)+o(1).
~~~

In dimension $m$ the Gaussian expectation is

~~~math
 \begin{aligned}
  &\pi_{\rm circ}^{-m/2}
    \int_{\mathbb R^m}\exp\left(-\tfrac12(\|v\|^2+\|Dv+t\|^2)\right)\,dv
  \\ &\qquad =
    \det\left(\frac{I+D^*D}{2}\right)^{-1/2}
             \exp\left(-\tfrac12 t^*(I+DD^*)^{-1}t\right).
 \end{aligned}
~~~

Here $\pi_{\rm circ}$ denotes the circle constant. Complete the square and use $`I-D(I+D^*D)^{-1}D^*=(I+DD^*)^{-1}`$. The singular values of $D$ occur in pairs $e^{r_j},e^{-r_j}$, giving the product in (1).

## An Abel bound and a bound for a sharp arc

Let $\sigma_h$ be the spectral probability of $Mf(x)=f(y^{-1}x)$ at $f$, with angles $-\pi<\theta\le\pi$. Thus an eigenangle gets the squared norm of the projection of $f$ onto its eigenspace and

~~~math
             C(k,0)=\int e^{ik\theta}\,d\sigma_h(\theta).
~~~

In this section $\pi$ denotes the circle constant. For each fixed $s>0$ the Abel estimate is

~~~math
 \boxed{\displaystyle
 \liminf_{h\to0}(1-e^{-sh})\sum_{k\ge0} e^{-skh} C(k,0)
        \ \ge\ s\int_0^\infty \frac{e^{-su}}{\cosh u}\,du .}         \tag{3}
~~~

Indeed truncate at $R/h$, use (2) in the Riemann sum and then send $R\to\infty$. The discarded part is bounded in absolute value by $e^{-sR}$. For one expanding root there is a limit and equality.

For a sharp arc we can get a linear lower bound at small fixed widths. For every $a>0$,

~~~math
 \boxed{\displaystyle
 \liminf_{h\to0}\sigma_h([-ah,ah])
     \ \ge\ \int_{-a}^a
              \frac{1-|v|/a}{2\cosh(\pi v/2)}\,dv .}                \tag{4}
~~~

The right side is $a/2+O(a^3)$ as $a\downarrow0$. We next show that the lower bound to first order holds even for widths shrinking with the graph.

To prove this, the laws of $\theta/h$ are tight by the [multiplication energy](two-generator-energies-of-the-square-root-of-the-stationary-law.md#the-finite-test) and $|\theta|\le(\pi/2)|e^{i\theta}-1|$. On a weakly convergent subsequence let $\tau$ be the limiting law. For any real $u$ take $k$ nearest to $u/h$. By tightness we may replace $kh$ by $u$ in the characteristic function of the scaled angle at a cost $o(1)$. Thus

~~~math
       \widehat\tau(u)\ge\frac1{\cosh u}
          =\int_{\mathbb R}\frac{e^{iuv}}{2\cosh(\pi v/2)}\,dv .
~~~

For the integral identity integrate the exponential divided by $2\cosh(\pi v/2)$ around a rectangle of height $2i$ with its one pole at $i$. The vertical sides vanish in the limit and the bottom and top combine to multiply the integral by $1+e^{-2u}$, giving $2e^{-u}$ by the residue.

The triangular function $`(1-|v|/a)_+`$ has nonnegative integrable Fourier transform $a(\sin(au/2)/(au/2))^2$. Fourier inversion therefore compares its expectations in the required direction. This continuous minorant of the arc indicator proves (4) along every subsequence. With one expanding real root the full scaled law converges to the displayed density by equality of the characteristic functions. Then the arc probability tends to the integral of that density over $[-a,a]$ without the triangular factor.

## Shrinking arcs down to one eigenangle

In fact for **every** positive sequence $a_h\to0$,

~~~math
       \boxed{\displaystyle
       \liminf_{h\to0}\frac{\sigma_h([-a_hh,a_hh])}{a_h}
                       \ge\frac12 .}                                 \tag{5}
~~~

Weak convergence alone would not justify a shrinking interval. Here we use the signs of the Fourier coefficients on both sides of the comparison. Put $\delta=a_hh$ and periodize $`(1-|\theta|/\delta)_+`$ with period $2\pi$. Its Fourier coefficients are

~~~math
      \frac{\delta}{2\pi}
          \left(\frac{\sin(k\delta/2)}{k\delta/2}\right)^2,
~~~

using the continuous value at zero. They are absolutely summable for each $\delta>0$. Since $C(k,0)\ge0$ for every integer $k$, retaining only $|k|\le R/h$ in the integral of this tent against $\sigma_h$ gives a lower bound. On these terms the squared factor tends uniformly to one. Divide by $a_h$ and use (2) in the Riemann sum to get a liminf at least

~~~math
                 \frac1{2\pi}\int_{-R}^R\frac{du}{\cosh u}.
~~~

Let $R\to\infty$ to prove (5). The same truncation works in (3) if $s=s_h\to0$ after dividing both sides by $s_h$. The resulting lower bound for the liminf of the normalized Abel average divided by $s_h$ is $\pi/2$. Equality for fixed $s$ in the one-root case does not imply equality for this moving parameter.

For example take $`m=\mathop{\mathrm{ord}}_p(y)`$. We have $mh\to\infty$ by $m\ge n=2^j$ and $h\gg(\ln j/j)^3$. The eigenangles are multiples of $2\pi/m$. Taking $\delta=(1-h)2\pi/m$ isolates the eigenvalue one. Thus

~~~math
 \boxed{\displaystyle
   m\sigma_h(\{0\})=
    m f(0)^2+\sum_{\mathcal O\ne\{0\}}
              \left(\sum_{x\in\mathcal O} f(x)\right)^2
       \ \ge\ \frac{\pi-o(1)}{h},}                                   \tag{6}
~~~

where the sum runs over the nonzero orbits of multiplication by $y$. This follows from the formula for orthogonal projection onto the functions constant on each orbit. Equivalently the left side is $\sum_{k=0}^{m-1} C(k,0)$, so one may also prove (6) directly by using the two ends of the period.

The uniform upper bound excluding these profiles on the selected small sets remains open.
