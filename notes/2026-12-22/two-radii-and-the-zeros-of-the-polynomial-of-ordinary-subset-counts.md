# Two radii and the zeros of the polynomial of ordinary subset counts

Take an $n$-bit prime $p$ and $x$ of order at least $n$. For $`A\subseteq F=\{0,\ldots,n-1\}`$ put

~~~math
 \begin{aligned}
       Y_A&=\#\left\{\sum_{j\in U}x^j\bmod p:U\subseteq A\right\},
          &B&=\log_2 Y_F,\quad b=B/n,
       \\ G(z)&=\sum_{A\subseteq F}Y_A z^{|A|},
          &J(z)&=\sum_{A\subseteq F}Y_A^{-1}z^{|A|}.
 \end{aligned}
~~~

$G$ has positive integer coefficients. $J$ takes the reciprocals **before** summing. Write $`N_G(u)`$ for the number of zeros in $`|z|\le u`$, counting multiplicity. Throughout, $\ln$ denotes the natural logarithm. The radii below use the base-two normalization in $B$.

## One sufficient strict inequality

Uniform exponential growth means that $B\ge c n$ for some absolute $c>0$ at every sufficiently large eligible input. It is equivalent to the following test.

There exist fixed $u>0$ and $\eta>0$ such that at infinitely many bit lengths, every eligible input satisfies

~~~math
                         N_G(u)\le(1-\eta)B.                         \tag{1}
~~~

If growth fails we can select one input **at every sufficiently large bit length**, with order greater than $p^{1/3}$, such that $b\to0$, $B\to\infty$ and

~~~math
 \boxed{\displaystyle
       \frac{N_G(tb)}{B}\longrightarrow 1
                   \qquad\text{for every }1/2\lt t<1.}                  \tag{2}
~~~

On any closed subannulus between these two scales there are only $o(B)$ zeros. Moreover, the geometric mean of the moduli of the zeros in the disk in (2) is $(1+o(1))b/(2\mathrm e)$. In contrast to a bound requiring a disk free of zeros, (1) permits a positive proportion of $B$ zeros. We do not have the strict inequality.

For the easy direction, Jensen's formula and $G(0)=1$ give

~~~math
          N_G(u)\le\ln G(\mathrm e u)
            \le n\ln(1+2\mathrm e u)\le 2\mathrm e n u .
~~~

Under growth take $u$ sufficiently small. Conversely (2) contradicts (1), since $`tb<u`$ eventually. This also proves the equivalence if only orders above $p^{1/3}$ are tested.

## The real argument and the two changes of curvature

Use the [long lifts at every bit length](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) under failure. They preserve the equality partition of the full binary cube at units of degree $d$ and log measure $H\to0$, with $M=nH\to\infty$ and $d\ln(6n)=o(M)$. The [random subset and fractional moment laws (1)–(2)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) give $B\ln2\sim M$. For a uniform $k$-subset $A$ with $k/B\to y>0$, they also give

~~~math
              B^{-1}\ln\mathbb E_k Y_A\longrightarrow
                               \min(y,1)\ln 2 .
~~~

Indeed this holds for $`B^{-1}\ln Y_A`$ in probability, and the deterministic upper bound $`Y_A\le 2^{\min(k,B)}`$ suffices for the expectation. For any $s>0$, Stirling's formula therefore gives the limiting normalized log contribution of layer $k$ to $G(bs)$ as

~~~math
                 y(1+\ln(s/y))+\min(y,1)\ln2.
~~~

Taking the maximum over $y$ is valid. For the upper bound use $\binom nk\le(\mathrm e n/k)^k$ with the deterministic bound above, including the value zero for the normalized log at $k=0$. The number of layers has log $o(B)$. For the lower bound keep a single maximizing layer rounded to an integer.

The maximizing $y$ equals $2s$, then $1$, then $s$, in the three successive intervals below. Thus

~~~math
 \boxed{\displaystyle
 \lim\frac{\ln G(bs)}{B}=g(s)=
 \begin{cases}
        2s & 0\lt s\le1/2,
        \\ 1+\ln(2s) & 1/2\le s\le1,
        \\ s+\ln2 & s\ge1 .
 \end{cases}}                                                       \tag{3}
~~~

The convergence is uniform on compact real intervals in $(0,\infty)$ by monotonicity and continuity. At both endpoints the first derivative matches and the second derivative changes. The same calculation gives exponential concentration of $`|A|/B`$ at the stated maximizer under weights $`Y_A(bs)^{|A|}`$, since excluding a fixed neighborhood strictly lowers the maximum.

## Counting the zeros inside the annulus

On $`1/2<|z|<1`$ the radial upper bound in (3) is harmonic. More precisely

~~~math
 U(z)=B^{-1}\ln |G(bz)|\le 1+\ln(2|z|)+o(1)
~~~

uniformly on compact subannuli, with equality to within $o(1)$ on the positive radius. Consequently $U$ tends to $`1+\ln(2|z|)`$ locally in $L^1$ on the annulus.

We use [subharmonic compactness, Theorem 2.4.8](https://people.math.harvard.edu/~demarco/Math274/DinhSibony_Introduction.pdf#page=28). For a locally upper bounded sequence of subharmonic functions on a connected open set, every subsequence has a further subsequence tending locally uniformly to minus infinity or converging locally in $L^1$ to a subharmonic function. The value of the limit at a fixed point is at least the limsup of the values, by the disk mean inequality and then shrinking the disk. A continuous upper bound up to $o(1)$ passes to the limit by the same inequality. In the present case the value at $3/4$ excludes the first alternative. The limit attains the harmonic upper bound there, so the strong maximum principle gives equality throughout.

Let $j(v)$ denote the circular mean of $U$ at radius $e^v$. Jensen's formula gives

~~~math
           j(v)=\frac1B\sum_{G(\zeta)=0}
                         \left(v-\ln\frac{|\zeta|}b\right)_+ .
~~~

These functions are convex. Their local $L^1$ convergence to $1+\ln2+v$ on $(-\ln2,0)$ implies local uniform convergence there. Indeed from any subsequence take pointwise convergence on a full measure set and squeeze intermediate values by neighboring secants. Bounding both one-sided derivatives by secants now gives $`j'_\pm(v)\to1`$ at every interior point. The right derivative is $`N_G(be^v)/B`$. This proves (2), including that a possible boundary circle contributes $o(B)$. Substitution back into the formula for $j$ gives the asserted geometric mean.

## How many zeros approach each positive endpoint

For $t=1/2$ or $1$ let $`D_G(t,R)`$ be the number of zeros in $z=bt e^w$ with $`|w|<R`$. For every fixed $`0<R\le1/8`$,

~~~math
       \boxed{\displaystyle
        2^{-45}R^2\le\liminf\frac{D_G(t,R)}B
                 \le\limsup\frac{D_G(t,R)}B\le 6R^2.}                 \tag{4}
~~~

In particular zeros are compulsory in each of the two narrow sectors, even for the polynomial with integer coefficients and no test on the structure of collisions. The constant in the lower bound is deliberately conservative.

Subtract the affine part in log radius, writing

~~~math
        v(w)=B^{-1}\ln |G(bt e^w)|-1-\ln(2t)-\Re w .
~~~

For $`|w|\le2R`$, (3) gives $v(w)\le(\Re w)^2+o(1)$ since $e^x-1-x\le x^2$ on $`|x|\le1/4`$. On the real interval the limiting function is zero on the side inside the annulus and $e^x-1-x$ on the other side. In particular $v(0)\to0$. Jensen on the disk with radius $2R$ now gives the upper bound $4R^2/\ln 2$ in (4).

Write $`\mu=D_G(t,R)/B`$. If $\mu>R^2$ the desired lower bound is automatic. Otherwise remove the logarithms of the zeros $`a_j`$ in $w$ coordinates from $v$,

~~~math
                 h(w)=v(w)-\frac1B\sum_j\ln\frac{|w-a_j|}{2R}.
~~~

The function $h$ is harmonic in $`|w|<R`$ and $h(0)\ge-o(1)$. Taking means on circles of radius $R/4$ about points of $`|w|\le R/2`$ gives $h(w)\le R^2+\mu\ln8+o(1)\le 4R^2$ eventually, by the circle mean formula for the logarithm.

Take $\alpha=2^{-16}$, $`d_0=\alpha R`$, and $`P_3(y)=(5y^3-3y)/2`$. Define

~~~math
                 T(f)=\int_{-1}^1 P_3(y) f(d_0y)\,dy .
~~~

The test annihilates quadratics. Since $`\int_0^1 P_3(y)y^2\,dy=1/24`$ and $`|P_3|\le1`$, the one-sided Taylor expansion on the real line gives

~~~math
         |T(v)|\ge d_0^2/48-e^{d_0}d_0^3/24-o(1)\ge d_0^2/60
~~~

eventually, for either side. In contrast $`|T(h)|\le d_0^2/200`$ eventually. Indeed the real Taylor coefficient of degree $j\ge1$ of $h$ is bounded by $10R^2(2/R)^j$, by taking the cosine coefficient of $4R^2-h$ at radius $R/2$, a nonnegative function of mean at most $5R^2$. The integral of the tail from degree three is bounded by $`20R^2(2\alpha)^3/(1-2\alpha)<d_0^2/200`$.

Each removed logarithm contributes at most $`2(1+\ln(2/\alpha))<26`$ in absolute value to the integral before division by $B$. In fact the integral of the negative logarithm increases upon replacing a zero by its real part and is largest for a real zero at the center. Hence $`26\mu\ge d_0^2/100`$, giving (4).

## Taking reciprocals gives a linear count and an exact constant

For $J$ let $`t_*=2\ln2`$. Write $`D_J(t_*,R)`$ for the corresponding number of zeros in $`bt_* e^w`$, $`|w|<R`$. Along the same sequence,

~~~math
   \boxed{\displaystyle
        \lim_{R\downarrow0}\limsup_{n\to\infty}
          \left|\frac{D_J(t_*,R)}{BR}-\frac{\ln2}{\pi}\right|=0.}      \tag{5}
~~~

The same count holds in any fixed double sector about the imaginary axis in the $w$ coordinate. Only $o(BR)$ zeros are left outside it in these successive limits.

For a positive real $s$,

~~~math
             \frac1B\ln J(bs)\longrightarrow j_*(s)
                           =\max(s/2,s-\ln2).                        \tag{6}
~~~

Indeed $J(bs)\ge\max((1+bs/2)^n,2^{-B}(1+bs)^n)$. In the other direction $`Y_A^{-1}`$ is at most the collision probability $C(A)$ of two independent fair binary words on $A$, by Cauchy–Schwarz. Hence

~~~math
              J(bs)\le(1+bs)^n\mathbb E_q C(A),\qquad
                    q=\frac{bs}{1+bs}
~~~

with independent retention of probability $q$. We have $q/H\to s/\ln2$. The [fractional moment law (2)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) at order one bounds the normalized log by $s-\min(s/2,\ln2)+o(1)$. As before the convergence is locally uniform.

Take any $`R_l\downarrow0`$ and inputs far enough out at each step that the uniform error in (6) on $`[t_*/2,2t_*]`$ is $`o(R_l)`$. Put $`R=R_l`$ and consider

~~~math
             W(z)=\frac{\ln |J(bt_*e^{Rz})|/B-\ln2}{R}.
~~~

Since coefficients are positive, the upper bound on compact sets is

~~~math
             W(z)\le\max((\ln2)\Re z,(2\ln2)\Re z)+o(1)
~~~

with equality up to $o(1)$ on the real line. The upper bound is harmonic separately on each open half plane. The compactness argument for (2) on the whole plane and the maximum principle using $-1$ and $1$ imply convergence locally in $L^1$ to the displayed maximum. Its distributional Laplacian is $\ln2$ times length on the imaginary axis. Since $`\Delta\ln|z-a|=2\pi\delta_a`$, the local zero measures with weight $1/(BR)$ converge to $(\ln2)/(2\pi)$ times that length. The boundary of the unit disk and the sector boundaries have zero limiting mass. This proves (5), since a violation in the stated order of limits could be selected with the required uniform error.

In particular for any fixed $`0<\theta<\pi/2`$ let $`N_J(u,\theta)`$ count the zeros of modulus at most $u$ and argument of absolute value less than $\theta$. The limit

~~~math
                   \lim_{u\downarrow0}\sup_{p,x}
                        N_J(u,\theta)/B=0
~~~

would prove uniform growth by taking $`R<\theta`$ small in (5). Conversely under growth this bound follows from $J(u)\le(1+u)^n$ and Jensen. The count uses only the numbers of **distinct** sums on the masks.

A [single list of rational biases](the-angular-distribution-of-zeros-from-biased-binary-sums.md#the-finite-polynomial) gives an integer polynomial with a dense family of annuli of the type used in (2). This determines the limiting radial and angular distribution outside an explicit first radius.
