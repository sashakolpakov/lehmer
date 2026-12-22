# The endpoint transition at every multiplier

Take an $n$-bit prime $p$, a multiplier $x$ of order at least $n$,
and $`0\le k<n`$. Choose a uniform $k$-element subset of
$`\{1,\ldots,n-1\}`$, and let $\mu$ be the law of a sum of independent
fair bits times the corresponding powers of $x$, conditional on the set.
Use the [fixed-size quantities](one-endpoint-on-a-uniform-set-of-fixed-size.md)

~~~math
 d_k=\mathbb E\frac12\sum_y|\mu(y)-\mu(y-1)|,\qquad
 j_k=\mathbb E\left[\mathsf H_2\left(\frac{\mu+\mu(\cdot-1)}2\right)
                                  -\mathsf H_2(\mu)\right].
~~~

Here $`\mathsf H_2`$ is Shannon entropy in bits. Thus $`d_k`$ is the
unmatched fraction and $`j_k`$ is the information about a forced fair
bit at position zero. Both decrease weakly in $k$ by adding independent
noise, and $`1\ge d_k\ge j_k`$.

Let $`h_n`$ be the least positive log Mahler measure of a unit of
degree at most $n$, and $s$ the log support of the full binary reading
on $[0,n)$ divided by $n$. Logs are natural except for information
explicitly measured in bits.

## The lower curves

Suppose $`h_n\to0`$. This is the regime that would arise under failure
of uniform exponential growth. We impose **no minimizing condition** on
the prime or multiplier. Write

~~~math
 t=\frac{k+1}{n h_n},\qquad
 J(t)=\min\{1,1/(t\ln2)\},\qquad
 C(t)=\mathop{\mathrm{erf}}(2/\sqrt t)
               -\frac{\sqrt t}{2\sqrt\pi}(1-e^{-4/t}),
 \qquad B(t)=\max\{J(t),C(t)\} .
~~~

Both curves are extended by one at zero. Uniformly for bounded $t$,

~~~math
 \boxed{\displaystyle j_k\ge J(t)-o(1),\qquad d_k\ge B(t)-o(1).}       \tag{1}
~~~

Moreover, for every compact subinterval $K$ of $(0,\infty)$ there is
$`\epsilon_K>0`$ such that, for all sufficiently large $n$ with $t\in K$,

~~~math
                          d_k\ge C(t)+\epsilon_K.                    \tag{2}
~~~

The information bound in (1) is sharp on sequences with $`s/h_n\to1`$ by
the [fixed-size profile (5)](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-sharp-profile-near-the-minimum).
In particular on every eligible sequence almost all subsets remain
unmatched for $`k+1\le (1+o(1))nh_n/\ln2`$. This uses the full information
threshold at the degree minimum. For larger $t$, $C(t)$ eventually
dominates $J(t)$ since

~~~math
              C(t)=\frac{2}{\sqrt{\pi t}}(1+O(1/t))
                              \qquad(t\to\infty).
~~~

There is a relative bound beyond compact ranges. If
$`\limsup s<(\ln2)/3`$, then **at every $k$**, including $n-1$,

~~~math
          j_k\ge(1-o(1))J(t),\qquad d_k\ge (1-o(1))B(t).             \tag{3}
~~~

The constant for $`d_k`$ at large $t$ is sharp by the
[endpoint asymptotic (6)](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-sharp-profile-near-the-minimum)
when $`s/h_n\to1`$. At $s\to0$ we can strengthen (1)–(3) by replacing
$`h_n`$ in $t$ by the following scale depending on $`r=\mathop{\mathrm{ord}}_p x`$,

~~~math
 h=\max\left\{h_n,\frac{2\ln p}{r}
         \max_{\substack{a\mid r\\\varphi(a)\le1/s}}\frac a{\varphi(a)}
       \right\}.
~~~

This is a variant of the [order-divisor bound in the small deficit
estimate](a-lower-bound-for-every-small-endpoint-deficit.md#a-contracting-observation).
For the proof below take $`h=h_n`$ by default, using the larger choice
only along sequences where $s\to0$. Write $t=(k+1)/(nh)$ accordingly.

## Averaging consecutive lengths before passing to the prime

We have $`n h_n\to\infty`$ by the
[degree lower bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant).
Along any subsequence with $s$ bounded away from zero the additive
dimension $`R_0`$ is $\gg n$, by $`ns\le R_0\ln(en/R_0)`$. For bounded $t$ we
then have $`d_k\ge j_k\ge1-2(k+1)/R_0=1-o(1)`$ by the
[finite rank bound (1)](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-fixed-size-estimate).
Since $C$ is strictly below one on $(0,\infty)$, this suffices there.
It remains to treat $s\to0$.

Put $\ell=\lfloor(\ln2)/(2s)\rfloor$, $N=\ell n$, $T=\ln(1/s)$.
The [weighted lift (1)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement)
and its initial estimates (2) give a nontorsion algebraic unit
$\alpha$ reducing to $x$, of degree below $n$ and log measure $H$ with

~~~math
                            h_n\le H\le s .
~~~

Indeed its minimal polynomial divides the polynomial $G$ there with
log measure at most $s$. In fact $H\ge(1-o(1))h$, so also $h\to0$.
To check the additional term in $h$, the lift has degree
$d\ll ns^{4/3}$ by the same theorem. It is reciprocal by the
[small-measure criterion](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#an-all-prime-bound-using-divisors-of-the-order).
For each divisor $a$ in the maximum, the nonzero norm of
$`\Phi_a(\alpha^{r/a})`$ is divisible by $p^2$ since the two distinct roots
$x,x^{-1}$ of the reduced minimal polynomial have $r/a$-th powers
of exact order $a$. Equivalently the multiplication map on the order
modulo $p$ has cokernel dimension at least two by evaluation there.
The coefficient one-norm of $`\Phi_a`$ is at most $2^{\varphi(a)}$ since
its roots have modulus one. Thus

~~~math
      2\ln p\le (r/a)\varphi(a)H+d\varphi(a)\ln2
                    \le (r/a)\varphi(a)H+o(n).
~~~

For every mask $A\subseteq[0,N)$, the number of
distinct readings at $\alpha$ in each prime fiber is at most

~~~math
               \exp(\xi|A|),\qquad \xi=\exp(-cT/s)
~~~

for some absolute $c>0$, since the parameter $U$ of that estimate
satisfies $U\gg \ell\ln\ell$. The loss in Shannon entropy in nats under
reduction is at most $`\xi|A|`$.

Take independent retention with probability $`0<z\le1`$. For $m\le N$
write $`f_m^*,f_m^p`$ for the expected Shannon entropies in nats at the
unit and prime on the retained sites of $[0,m)$. Let $`I_m^*,I_m^p`$ be
the informations in nats about a forced endpoint bit at zero when only
the other positions are sampled, with the mask known. Then

~~~math
 0\le f_m^*-f_m^p\le \xi m z,\qquad
 f_m^\bullet-f_{m-1}^\bullet=z I_m^\bullet,
                         \qquad I_m^*\ge I_m^p.                      \tag{4}
~~~

The increment identity uses the shift by one and invertibility of the
multiplier. Data processing gives the last inequality. Both informations
are nonincreasing in $m$ since extending the right end adds independent
noise.

Let $`D_m^*,D_m^p`$ denote the unmatched fractions with these same
independent masks on the other positions. Each is the expected absolute
conditional mean of the sign of the forced bit, given the corresponding
sum and the mask. Conditional Pinsker gives

~~~math
                0\le D_m^*-D_m^p\le\sqrt{2(I_m^*-I_m^p)} .
~~~

Indeed the information difference is the mean divergence of the
posterior at the unit from that at the prime. Since the signs have two
values, the absolute difference of the posterior means is twice their
total variation distance. Sum (4) from $n+1$ to $2n$ and use monotonicity
of $`D_m^p`$ under addition of noise. This gives

~~~math
           D_n^p\ge \frac1n\sum_{m=n+1}^{2n}D_m^*-2\sqrt\xi .          \tag{5}
~~~

Crucially, division by $z$ in this argument leaves an error independent
of the density. No agreement of all prime and native fibers is required.

## The information curve from a longer interval

For $z\ge H/\ln2$ the native entropy satisfies

~~~math
                             f_N^*\ge (1-o(1))NH .
~~~

To see this, first use $z=H/\ln2$. The number of sites is concentrated
at $(1+o(1))NH/\ln2$ since $NH\to\infty$. Apply the
[largest native fiber estimate (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass)
to a random ordering of the $N$ positions, with $a=2$, digit bound
one and $\sigma=H$. At each fixed tolerance this bounds the largest
atom and hence gives the entropy lower bound, with probability tending
to one. Increasing the density only increases entropy.

For $z/H$ bounded above and $z\ge H/\ln2$, use (4), $`f_n^p\le nz\ln2`$
and monotonicity in length to obtain

~~~math
  I_n^p\ge\frac{f_N^p-f_n^p}{(N-n)z}
        \ge(1-o(1))H/z .
~~~

Here $\ell\to\infty$ absorbs the initial entropy. For $`z<H/\ln2`$
decrease the noise from density $H/\ln2$. Thus whenever $z/h$ is
bounded, $`I_n^p/\ln2\ge J(z/h)-o(1)`$.

## A bounded test with nonnegative Fourier transform after averaging the sign

For the native observation use the
[contracting conjugate functional (4)](the-sharp-unmatched-fraction-at-an-endpoint.md#a-linear-observation-of-the-endpoint-sign).
This is purely linear algebra and holds without the near-minimum
assumptions of that note. Explicitly let $`u_j`$ be the column of
$j$-th powers of the contracting conjugates, and let
$`R=\sum_{j\ge0}u_j u_j^*`$. Define

~~~math
 \rho=u_0^*R^{-1}u_0=1-e^{-2H},\qquad
 w_j=\rho^{-1}u_0^*R^{-1}u_j,\qquad
 w_0=1,\quad |w_j|\le1,\quad \sum_{j\ge0}w_j^2=1/\rho.
~~~

Indeed the matrix is positive definite by Vandermonde. With $Q$ diagonal
on the contracting conjugates, $`R-u_0u_0^*=QRQ^*`$. The determinant lemma
and $`|\det Q|=e^{-H}`$ give $\rho$, and $R^{-1/2}QR^{1/2}$ is a
contraction. This proves the absolute bound, and inserting $R$ gives
the square sum. The coefficients are real by conjugate pairing.

For independent fair signs $`X_j`$ and independent Bernoulli marks $`B_j`$
of mean $z$, the observation at the unit and the mask determine

~~~math
              X_0+W,\qquad W=\sum_{j=1}^{m-1}w_j B_j X_j .
~~~

Indeed apply the functional defining $`w_j`$ to the centered sum and
multiply by two. The covariance of $`X_0`$ with any test of this real
observation bounded in absolute value by one is at most $`D_m^*`$.
Use the test $g(v)=\max(-1,\min(1,v))$. Then

~~~math
       D_m^*\ge\mathbb E\frac{g(W+1)-g(W-1)}{2}
                     =\mathbb E(1-|W|/2)_+ .                         \tag{6}
~~~

For $z\to0$ the characteristic function of $W$ is nonnegative,
and uniformly in real $u$,

~~~math
 \phi_W(u)=\prod_{j=1}^{m-1}\big(1-z(1-\cos(u w_j))\big)
      \ge \exp\left(-\frac{z u^2}{2(1-2z)\rho}\right).               \tag{7}
~~~

Use $\ln(1-v)\ge-v/(1-2z)$ on $[0,2z]$. The kernel in (6) has
integrable Fourier transform $2(\sin u/u)^2$ for frequencies in radians.
By Fourier inversion the right side of (6) is therefore bounded below
by the same expectation on a centered normal variable of variance
$z/((1-2z)\rho)$. For variance $t/2$ this expectation is

~~~math
    \frac{2}{\sqrt{\pi t}}\int_0^2(1-v/2)e^{-v^2/t}\,dv=C(t).
~~~

In particular it decreases strictly with $t$. Equations (5)–(7) give
the lower curve $C(z/h)-o(1)$ for bounded $z/h$.

### Why the comparison is strict

For any sequence with $z/h\to t\in(0,\infty)$ and
$`n<m\le 2n`$, we claim $`\liminf D_m^*>C(t)`$. Otherwise pass to a
subsequence of equality in the limit and take further limits

~~~math
       z/H\to a\le t,\qquad z\sum_{1\le j\lt m}w_j^2\to v\le a/2,
                   \qquad z\sum_{1\le j\lt m}w_j^4\to b\ge0 .
~~~

If $`v<t/2`$, use the actual square sum in (7) to get the strictly larger
lower bound $C(2v)$. If $v=t/2$ and $b>0$, on $1/2\le u\le1$ the
inequality $`1-\cos(u w_j)\le u^2 w_j^2/2-c u^4w_j^4`$ improves the
lower bound on $`\liminf\phi_W(u)`$ there to
$\exp(-tu^2/4+c b u^4)$. The Fourier weight in (6) is positive throughout
this interval. Fatou's lemma gives a strict gain.

Finally if $v=t/2$ and $b=0$, the characteristic functions converge
to $\exp(-tu^2/4)$ at every fixed $u$, by expanding the cosine to
second order and the logarithm to first order. The errors are bounded
by $`O_u(z\sum w_j^4+z^2\sum w_j^2)=o(1)`$ with both sums over $`1\le j<m`$.
In this case use the sign test in place of the clipped test in (6).
It gives $`D_m^*\ge\Pr(|W|<1)`$, which tends to
$`\mathop{\mathrm{erf}}(1/\sqrt t)`$. This is strictly larger than $C(t)$,
because a centered normal has larger density at $v$ than at $2-v$
for $`0<v<1`$. This exhausts the possibilities and proves the claim.
By subsequence compactness the gain is uniform for $z/h$ in a
fixed compact subinterval of $(0,\infty)$, and (5) transfers it to
the prime.

## The long tail up to the last site

We verify (3) at $t\to\infty$. This uses the
[small endpoint deficit proof](a-lower-bound-for-every-small-endpoint-deficit.md#extending-the-observation-until-a-lift-is-accurate)
with a different starting upper bound on entropy. That change allows
sampling fractions tending to one under the stated rate condition,
without a further lower bound on $r$.

Suppose one of the relative lower bounds fails by a fixed fraction.
Then $`d_k=O(1/\sqrt t)`$, using $`d_k^2\le 2(\ln2)j_k`$ if necessary.
Use the notation of that proof, with a fixed $\epsilon>0$ and the
retention capped at one,

~~~math
 \begin{gathered}
 D=\max(d_k,1/n),\quad L=\ln(1/D),\quad
 z=\min(1,(1+\epsilon)k/(n-1)),
 \\ z_0=\max(z,L^{-3}),\quad
 w=\lfloor n/\sqrt D\rfloor,\qquad v=D^{1/16}.
 \end{gathered}
~~~

In particular $D^2=O(1/t)$ since $nh\to\infty$. The
[estimates through (2)](a-lower-bound-for-every-small-endpoint-deficit.md#extending-the-observation-until-a-lift-is-accurate)
there still apply. In particular $k\gg n/\ln^4 n$ follows from $`d_k\to0`$ and the
rank and support bounds, and the binomial comparison has no error
when capped. Thus for all widths at least $n$ and all densities at
least $z$ the mean unmatched fraction is at most
$`d_k+e^{-c_\epsilon k}`$. Use the full log support bound
$`f_n^p(z_0)\le ns`$ for the starting interval. Since each subsequent
entropy increment costs at most $`(d_k+e^{-c_\epsilon k})\ln2`$, we get

~~~math
                f_w^p(z_0)\le ns+o(n).
~~~

Here we have indicated the density explicitly on $f$. In the notation
of the cited proof, $`B_0=C_v(w)`$ is the minimum lattice cost at
threshold $v$, the log covolume plus $v$ times codimension. The scalar
estimate there gives $`B_0\le ns+o(n)`$, so $`B_0<wv/4`$ eventually. The
codimension $b$ satisfies $`1\le b\ll B_0/L=o(n)`$. If $w\ge r$ the
full-cycle comparison there would give

~~~math
       n(\ln2)/3\le\min\{r(\ln2)/3,\ln p\}
              \le C_1(w)\le B_0+b\le ns+o(n),
~~~

contrary to $`\limsup s<(\ln2)/3`$. Thus $`w<r`$ and there is a fixed
positive fraction of $\ln p$ left over in $`\ln p-B_0`$. These are the
two uses of the strict margins in that proof.

Apply its [lift and entropy loss estimates (5)–(7)](a-lower-bound-for-every-small-endpoint-deficit.md#entropy-lost-in-reduction)
with $`U=(\ln p-B_0)/(4b)`$. The auxiliary bound
$U\gg L+\ln(1/z)$ there still holds since it uses the rank bound
and subadditivity when $`z<D`$. We get a possibly different unit, of
log measure $H\to0$ and degree $d\le b$, and some $n\le m\le w$
such that

~~~math
           I_m^*-I_m^p=o(D^2),\qquad D_m^*-D_m^p=o(D).
~~~

For the larger choice of $h$ when $s\to0$, the new unit also has
$H\ge(1-o(1))h$. Indeed its relation minimizers through threshold $U$
agree with the prime ones on every mask in $[0,w)$ by the
[lifting lemma (12)–(13)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field).
In particular it annihilates all rows of the original width-$`n`$
minimizer at $\ln\sqrt2$. That lattice has codimension
$O(ns/\ln(1/s))$ by the
[active-coordinate bound (3)](../2026-12-21/ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-low-threshold-activates-every-coordinate).
Since the first $d$ native columns are linearly independent, $d$ is
at most this codimension. Thus $d\varphi(a)=o(n)$ throughout the same
divisor range, and the preceding norm argument applies.

As $`D_m^*\to0`$, the [contracting observation (8) and its normal
limit](a-lower-bound-for-every-small-endpoint-deficit.md#a-contracting-observation)
give $z/H\to\infty$ and $`D_m^*\ge(2/\sqrt\pi-o(1))\sqrt{H/z}`$.
For information we can use the very same observation $`X_0+W`$. Its
covariance with $`X_0`$ is one and its second moment is at most
$1+z/\rho$. Conditional Cauchy and binary divergence give

~~~math
        2 I_m^*\ge
        \mathbb E\big(\mathbb E[X_0\mid\text{mask, native sum}]\big)^2
                  \ge\frac1{1+z/\rho}\sim 2H/z .
~~~

Both mean quantities at the prime are at most the respective fixed-size
quantities at $k$ (in nats for information) plus $`O(e^{-c_\epsilon k})`$,
by the same binomial comparison. Since $z/h\le(1+\epsilon+o(1))t$,
the stated losses are $o(1/t)$ for information and $o(1/\sqrt t)$
for distance. Taking $\epsilon$ arbitrarily small contradicts either
fixed fractional failure in (3).

## Fixed sizes and the cubic Abel average

If $k\to\infty$ use retention $z=\min(1,(1+\epsilon)k/(n-1))$
for fixed $\epsilon>0$. The binomial count of other sites is at least
$k$ except with probability $`\exp(-\Omega_\epsilon(k))`$, or certainly
if capped. By monotonicity both $`d_k`$ and $`j_k`$ are at least their
respective independent-mask averages minus that exceptional probability.
For $t$ in a compact subinterval of $(0,\infty)$ this proves the
bounds of (1) by letting $\epsilon$ decrease to zero. For (2) use the uniform gain
on a slightly larger compact interval before decreasing $\epsilon$.
When $t\to0$ use monotonicity and the result at $t\to1$, below $1/\ln2$. This proves (1)–(3).

One consequence for the
[cubic Abel average (3)](one-endpoint-on-a-uniform-set-of-fixed-size.md#a-rational-abel-average-and-its-converse)
at $z=1-1/n$, with the default scale $`h_n`$, is

~~~math
 \boxed{\displaystyle
   \liminf_{n\to\infty}\frac1{n h_n}\sum_{k=0}^{n-1}z^k d_k^3
        >\int_0^\infty B(t)^3\,dt>\frac3{2\ln2}.}                    \tag{8}
~~~

Indeed on bounded intervals of $t$ the weights approach one uniformly
and the mesh is $`1/(nh_n)`$. Use (1) and retain the fixed extra gain
in (2) on one compact interval where $C>J$. Let the integration range
increase. Both cubed curves are integrable and the integral of $J^3$
alone is $3/(2\ln2)$. These comparisons give no absolute positive
lower bound on $`h_n`$ or on the unmatched fraction at a fixed linear
index.
