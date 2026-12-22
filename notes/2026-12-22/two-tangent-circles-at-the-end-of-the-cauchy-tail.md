# Two tangent circles at the end of the Cauchy tail

Let $\beta$ range over nontorsion algebraic units, $d=\deg\beta$ and $H=\ln M(\beta)$. Assume

~~~math
                     H\longrightarrow0,\qquad
                     d\ln(6n)=o(nH).                                \tag{1}
~~~

Use the first $n$ powers starting at one. As in [the prime-cycle calculation](the-cauchy-law-for-roots-of-balanced-subset-collisions.md#what-a-small-support-forces), let $`N_j`$ count ordered pairs of disjoint $j$-sets with equal sums. Write

~~~math
  Z(w)=\sum_j N_jw^{2j},\qquad Q(z)=z^n Z(1/z)=\prod_{i=1}^n(z-\xi_i),
    \qquad g=\frac{\ln|\Sigma|}{n},
~~~

where $\Sigma$ denotes ordinary binary subset sums. All statements transfer to an $n$-bit prime reduction if one is used. Indeed the absolute norm of a nonzero signed difference is at most $`e^{nH}n^d<p`$ eventually, whereas reduction to zero would make it divisible by $p$. Such [long prime reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) with multiplier order above $p^{1/3}$ are available if uniform exponential growth fails.

## The limiting measure

Let $`C_+`$ and $`C_-`$ be the two unit circles centered at $1$ and $-1$. With $d\ell$ denoting arclength, we have weak convergence of finite measures on the plane,

~~~math
        \boxed{\displaystyle
        \frac Hn\sum_{i=1}^n|\xi_i|^2\,\delta_{H\xi_i}
                  \ \longrightarrow
                \ \frac1\pi\,d\ell\big|_{C_+\cup C_-}.}                \tag{2}
~~~

In particular, writing $`A=n^{-1}\sum_i|\xi_i|`$ and $`B=n^{-1}\sum_i|\xi_i|^2`$, we get

~~~math
     \boxed{\displaystyle
            g\sim H,\qquad gB\to4,\qquad
            A=\frac4\pi\ln(2/g)+o(1).}                              \tag{3}
~~~

Thus the support rate on these reductions can be recovered to relative error tending to zero from either $4/B$ or $2\exp(-\pi A/4)$. The last formula needs the constant term as well as the coefficient of the logarithm.

## From the real pressure to complex zeros

Averaging over a Haar character $\chi$ of the additive group $\mathbb Z[\beta]$ and an independent uniform angle $y$ gives

~~~math
       Z(w)=\mathbb E\prod_{i=0}^{n-1}
                       (1+2w\cos(y+\arg\chi(\beta^i))).
~~~

Define $`v(z)=(nH)^{-1}\ln|Z(Hz)|`$. We prove the following local $L^1$ limit on the whole plane,

~~~math
                      v(z)\longrightarrow
                      V_*(z)=(2|\Re z|-1)_+.                         \tag{4}
~~~

First, uniformly on any fixed compact set, $`v\le V_*+o(1)`$. Indeed each factor has modulus at most $\exp(2H\Re z\cos(y+\arg\chi(\beta^i))+O(H^2))$. When averaging the resulting exponential, a negative real part may be handled by translating $y$ by $\pi$. Dropping the phase average and setting $y=0$ then gives an upper bound. The series of $\exp(t\cos u)$ has nonnegative Fourier coefficients for $t\ge0$, by expanding $\exp(te^{iu}/2)\exp(te^{-iu}/2)$. The phase average keeps only a subset of the terms surviving the character average. Thus

~~~math
       v(z)\le H^{-1}P_\beta(2H|\Re z|)+O(H)
                       \le V_*(z)+o(1)
~~~

by supermultiplicativity and the [limiting pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). Here $`P_\beta(t)`$ is the limit per site of the log character average of $`\exp(t\sum_i\Re\chi(\beta^i))`$.

For the lower bound on the real axis, [counting embedding boxes](one-parity-deletion-at-the-same-word-length.md#how-little-support-can-be-lost) gives $g\le H+O(d\ln(6n)/n)$. For every fixed real $z$, the empty term and [the biased subset inequality (7)](the-cauchy-law-for-roots-of-balanced-subset-collisions.md#the-complex-upper-bound-and-its-real-deficit) give

~~~math
              v(z)\ge\max\left(0,
          \frac{\ln(1+2H|z|)-g-\ln(n+1)/n}{H}\right).
~~~

The probability argument there holds for arbitrary lists. Hence $`v\to V_*`$ on the real axis, and comparison with the upper bound at $z=1$ gives $g/H\to1$.

Here are details justifying (4) in the presence of zeros. On each of the three open strips separated by the lines $\Re z=\pm1/2$, the function $`V_*`$ is affine. On bounded subregions add a constant tending to zero to $`V_*-v`$ to obtain a nonnegative superharmonic function. Its integral on each closed disk in the strip centered at a fixed real point is $o(1)$ by the mean inequality. This estimate extends to every compact subset of the strip by a finite chain of disks. In detail, follow a polygonal path from a real point, using steps of length at most $r$ with disks of radius $4r$ contained in the strip. If the integral on the disk of radius $2r$ about one point is $o(1)$, a center within $r/2$ of the next point has value $o(1)$ by averaging. Its disk of radius $3r$ covers the next disk of radius $2r$. A finite cover proves the assertion.

For a band of width $2a$ about either line inside a fixed compact set take $`a<1/16`$. Use $O(1/a)$ disks of radius $5a$ with nominal centers at distance $2a$ to the right of the line and vertical spacing $a$. Each center can be adjusted by at most $a/2$ to give deficit $o(1)$ for fixed $a$, by the interior result. The disks still cover the band. On each disk the integral of the nonnegative deficit is $O(a^3)+o(1)$ by the submean inequality for $v$ and the Lipschitz bound on $`V_*`$. Letting $a$ tend to zero proves (4).

The jump of the horizontal derivative in (4) is two at each line. Taking distributional Laplacians and dividing by $2\pi$ gives convergence on compactly supported continuous tests,

~~~math
      \frac1{nH}\sum_{\xi_i\ne0}\delta_{1/(H\xi_i)}
                \longrightarrow
          \frac1\pi\sum_{\pm}d\ell\big|_{\Re z=\pm1/2}.              \tag{5}
~~~

Indeed the Laplacian calculation first gives convergence against smooth tests, and positivity bounds the masses on compact sets by smooth majorants.

## The two ends after inversion

Set $`r_i=H|\xi_i|`$ and $`D(y)=(nH)^{-1}\#\{i:r_i>y\}`$. By the [elementary count (14)](the-cauchy-law-for-roots-of-balanced-subset-collisions.md#integrating-the-tail), which only uses the product bound,

~~~math
                         D(y)\le 4e/(\pi y).                         \tag{6}
~~~

If the list has no nonzero signed binary relation of cost below $K\ge2$, we also have with absolute constants

~~~math
          D(y)\le\frac{\ln Z(eH/y)}{nH}
                 \le\frac C y\left(\frac{C K}y\right)^{K-1}
                         \qquad (y\ge C'K).                         \tag{7}
~~~

Indeed each counted root contributes at least one in the unnormalized circle mean of $`\ln|Z|`$ at radius $eH/y$ by the factorization. Bound that mean by its real value there. Dropping balance allows the [contour bound with linear dependence on the excluded cost](merging-several-neighbors-at-once-in-the-return-polynomial.md). The choice $K=3$ always works at a nontorsion unit. In particular $D(y)\ll y^{-3}$ for large $y$.

Inverting (5) gives convergence away from zero and infinity in the coordinate $w=H\xi$. Inversion sends the two lines to $`C_\pm`$ with the common point zero omitted. Its arclength factor is $`|w|^2`$. Thus weighting the image by $`|w|^2`$ gives exactly the measure in (2) on compact annuli. At the small end the omitted weight below $\epsilon$ is bounded by $`\int_0^\epsilon 2yD(y)\,dy=O(\epsilon)`$. Above $T$ the omitted weight is $`T^2 D(T)+\int_T^\infty 2yD(y)\,dy=O(1/T)`$. This proves (2) including convergence of total mass to four.

More generally, for each fixed $a>1$ and fixed excluded cost $K>a$ the same argument gives

~~~math
          \frac{H^{a-1}}n\sum_i|\xi_i|^a
                  \longrightarrow\frac2\pi
                       \int_{\mathbb R}(1/4+y^2)^{-a/2}\,dy .         \tag{8}
~~~

Under failure of growth one may arrange [excluded costs tending to infinity](a-single-power-removes-all-short-signed-relations.md#prescribing-the-support-rate-and-the-cost-independently), and then (8) holds for every fixed $a>1$ on the same sequence. If $`K_*`$ is an available exclusion, choosing $`K=\lfloor c_1 y\rfloor`$ in (7) gives $D(y)\ll y^{-1}e^{-c y}$ for sufficiently large $y$ through $`K_*/c_1`$ with a small absolute $`c_1>0`$.

## The additive constant in the first moment

Use $`J,J_0,T_0`$ from [the radial average calculation](the-cauchy-law-for-roots-of-balanced-subset-collisions.md#removing-the-radial-average). All its analytic estimates apply at the unit as well, with $\delta\sim g\sim H$ by (1) and (3)'s already proved first assertion. From (4) we get for each fixed $s>0$,

~~~math
       J(s/H)\ \longrightarrow
           \ L(s)=\mathop{\rm mean}_\theta (2|\cos\theta|-s)_+.       \tag{9}
~~~

Indeed $J(s/H)$ is $s$ times the circle average of $v$ at radius $1/s$. Local $L^1$ convergence gives convergence of the averages in $L^1$ on closed log-radius intervals. The averages are nondecreasing in log radius by factorization. Squeezing between averages on neighboring intervals gives pointwise convergence to the continuous limit. Also $`J(s/H)=s\int_s^\infty D(y)\,dy/y=O(s^{-2})`$ for large $s$, by (7).

For fixed small $\epsilon>0$ put $T=\epsilon/H$. The part of the first moment through $T$ satisfies

~~~math
          \int_0^T (J_0(R)-J(R))\frac{dR}R
                        = O(\epsilon^{2/3})+o(1).                  \tag{10}
~~~

On $[4,T]$ use the bound $`J_0-J\ll (Rg)^{2/3}`$ proved before expanding $`J_0`$ in the radial calculation. Through radius four the same integral tends to zero by (8) of that calculation on any annulus bounded away from zero, and $`J_0(R)/R\le \ln(1+2/R)`$ near zero.

For a variable $r$ with tail $`T_0`$ the density on $(0,\infty)$ is $4/(\pi(4+r^2))$. Integrating $\ln^+(r/R)$ up to $T$ therefore gives

~~~math
   \begin{aligned}
     \int_0^T J_0(R)\frac{dR}R
       &=\int_0^T\frac{4r\,dr}{\pi(4+r^2)}
          +\int_T^\infty\frac{4T(1+\ln(r/T))\,dr}{\pi(4+r^2)}
       \\ &=\frac4\pi(\ln T-\ln 2+2)+o(1).
   \end{aligned}                                                     \tag{11}
~~~

In the second integral substitute $r=Tu$ and use $`\int_1^\infty(1+\ln u)u^{-2}\,du=2`$. For the remaining part, (9), the uniform tail bound and $J\le4/\pi$ give

~~~math
   \begin{aligned}
      \int_T^\infty J(R)\frac{dR}R
         &=\int_\epsilon^\infty L(s)\frac{ds}s+o(1)
         \\ &=\frac4\pi\big(\ln(1/\epsilon)+2\ln2-2\big)
                                    +O(\epsilon)+o(1).
   \end{aligned}                                                     \tag{12}
~~~

For the second equality put $`b=2|\cos\theta|`$. Integrating first in $s$ gives the average of $`\mathbf1_{b>\epsilon}(b\ln(b/\epsilon)-b+\epsilon)`$. We have $\mathbb E b=4/\pi$ and $\mathbb E(b\ln b)=(4/\pi)(2\ln2-1)$, since $`\int_0^{\pi/2}\cos u\ln\cos u\,du=\ln2-1`$ by substitution of $\sin u$. Removing the cutoff in the average costs $O(\epsilon)$.

Adding (10) through (12) and sending $\epsilon$ to zero after the sequence limit gives $A=(4/\pi)\ln(2/H)+o(1)$. As $g/H\to1$ this finishes (3).

## What the limit would rule out

For example, an absolute bound $gB\le4-\eta$ for any fixed $\eta>0$ at all sufficiently large eligible prime inputs of sufficiently small $g$ and order above $p^{1/3}$ would imply uniform exponential growth. So would $A\le(4/\pi)\ln(2/g)-\eta$ on the same range. The two formulas in (3) show why a fixed deficit would suffice. Establishing one remains open.
