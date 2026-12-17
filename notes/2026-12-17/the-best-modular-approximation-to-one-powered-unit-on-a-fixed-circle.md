# The best modular approximation to one powered unit on a fixed circle

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit with conjugates $`\alpha_1,\ldots,\alpha_d`$. Set $`h_j=\ln|\alpha_j|`$ and $`H=\ln M(P)=\sum_{h_j>0}h_j`$. At integer width $`m\ge1`$ form the products

~~~math
 F(q)=\prod_{n\ge1}\prod_{j=1}^{d}(1-\alpha_j^m q^n),
                  \qquad W(q)=\frac{F(q)}{F(q^2)^2}.
~~~

Write $`q=e^{2\pi iz}`$. Use as models all finite products $`A(z)=\prod_s U(z+s)^{a_s}`$, where $`s\in\mathbb Q`$, $`a_s\in\mathbb Z`$ and $`U(z)=\Delta(z)\Delta(3z)/\Delta(2z)^2`$. Here $`\Delta`$ is the modular discriminant. These are modular units on congruence subgroups, with $`A(i\infty)=1`$ and level allowed to vary. At a circle $`|q|=r=e^{-t}<1`$ with $`r>0`$ on which both $`F(q)`$ and $`F(q^2)`$ are nonzero, put

~~~math
 E_m(r)=\inf_A\,\sup_{|q|=r}\big|\ln|W(q)|-\ln|A(z)|\big|.
~~~

Then the exact distance is

~~~math
 2E_m(e^{-t})
    =\sum_{h_j>0}\big(mh_j-\mathop{\mathrm{dist}}(mh_j,2t\mathbb Z)\big).
                                                                    \tag{1}
~~~

Each model logarithm has circle mean zero since $`A`$ is holomorphic and nonvanishing throughout the disk and equals one at the origin. Conversely, approximate any continuous real zero-mean function on the circle by a zero-mean trigonometric polynomial. This polynomial is the real part of a holomorphic polynomial in $`q`$ with zero constant term, after rescaling its coefficients by the powers of $`r`$. The compact-disk approximation by integer products of the translates of $`U`$ approximates its real part uniformly by model logarithms. Subtracting the mean of $`\ln|W|`$ therefore shows that $`E_m(r)`$ equals the absolute value of that mean. [Density of the normalized modular units](modular-approximation-on-compact-disks-and-at-two-cusps-of-the-first-drop-selector.md#approximation-inside-the-disk)

Jensen's formula gives the circle mean of $`\ln|F|`$ as $`\sum_{j,n}(mh_j-nt)_+`$, where $`(v)_+=\max(v,0)`$. All but finitely many summands vanish, and the tail of the log product converges uniformly on the circle. Subtract twice the mean at radius $`e^{-2t}`$. For $`a=mh_j>0`$, the contribution to the difference is

~~~math
 \sum_{k\ge1}\big[(a-(2k-1)t)_+-(a-2kt)_+\big]
                  =\tfrac12\big(a-\mathop{\mathrm{dist}}(a,2t\mathbb Z)\big).
~~~

This identity follows on the two halves of each interval between successive multiples of $`2t`$. Each term is nonnegative, giving (1). [Annular Jensen calculation](../2026-12-16/the-graeffe-score-and-two-annular-means-of-one-jacobi-product.md#the-annular-mean-and-the-regularized-zero-count)

## The circle of radius one half

The radii $`1/2`$ and $`1/4`$ are free of zeros of $`F`$. A zero would make $`(\alpha_j\overline{\alpha_j})^m`$ a positive integral power of two, whereas it is an algebraic unit. If $`P`$ is reciprocal, at most $`d/2`$ conjugates satisfy $`h_j>0`$. Every distance to $`2t\mathbb Z`$ is at most $`t`$. In particular, choosing $`m=d^2`$ in (1) gives

~~~math
       0\le H-\frac{2E_{d^2}(1/2)}{d^2}\le\frac{\ln 2}{2d}.           \tag{2}
~~~

For nontorsion units of degree $`d\ge3`$, Voutier's lower bound for $`H`$ gives $`2E_{d^2}(1/2)/d^2>\tfrac14(\ln\ln d/\ln d)^3-(\ln2)/(2d)`$ in (2). The lower bound is positive for all sufficiently large $`d`$ and tends to zero. A uniform positive lower bound on the normalized distance for large reciprocal degrees is equivalent by (2) to a positive measure gap in those degrees. [Voutier's degree-dependent height bound](https://arxiv.org/abs/1211.3110)

For the first-drop comparison take a dyadic $`m\ge64`$. Write $`H_0`$ for the logarithmic measure of the degree-ten Lehmer polynomial $`P_0`$ and $`S_m(P)=2^d\|P^{[m]}\|_1`$ for the score, where $`P^{[m]}`$ retains the powered conjugates with multiplicity. At a fixed reciprocal degree $`d`$ formula (1) gives

~~~math
 \begin{aligned}
 H\ge H_0 &\quad\Longrightarrow\quad 2E_m(1/2)\ge mH_0-(d/2)\ln 2,
 \\ S_m(P)\lt S_m(P_0) &\quad\Longrightarrow\quad 2E_m(1/2)\lt mH_0-(d-20)\ln 2.
 \end{aligned}
~~~

The second implication uses $`2^d e^{mH}\le S_m(P)\lt S_m(P_0)\le2^{20}e^{mH_0}`$ and $`2E_m(1/2)\le mH`$. At a first drop every winner is reciprocal and has degree at least 56 by the benchmark comparison and the nonreciprocal measure bound. The two thresholds for twice the distance then differ by $`(d/2-20)\ln2\ge8\ln2`$, giving at least $`4\ln2`$ for the distance itself. Excluding a first drop still requires a lower estimate for the actual candidate distances at these dyadic widths. [Dyadic benchmark and degree comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Score comparison at the two radii](../2026-12-16/the-graeffe-score-and-two-annular-means-of-one-jacobi-product.md#two-fixed-radii-at-a-possible-first-drop)
