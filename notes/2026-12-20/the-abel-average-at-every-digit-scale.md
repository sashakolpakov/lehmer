# The Abel average at every digit scale

Fix an integer $L\ge68$ and write $u=(\ln 2)/L$. Let $d_L$ be the least degree of a nontorsion algebraic unit of log measure below $u$, using infinity if none exists. We determine the dependence of the [finite deletion counts](one-abel-average-of-finite-deletion-counts.md#finite-coefficients) on the digit bound. This gives the exact radius of convergence at every exponential digit scale.

## The two terms in each coefficient

Use $R_t=2^{t^3}$, or any larger integer, and the primes in $[R_t,2R_t]$. Keep the same size window, frequency lists and weights. For any integer $w\ge1$ change only the digit bound to $512w$ and the interval bound at every frequency to $2048kw$. Write $Y_w$ for the resulting set of readings. In full, with $m=r-t$ and $b=\ln|G|$,

~~~math
   A_w=\ln|Y_w|-\frac mr b,\qquad
   a_L(t,w)=\frac1{|\mathcal P_t|}\sum_{r\in\mathcal P_t}
             \max_{G,T,a,k,\xi}\frac{2^{-k^3}}{1+\exp A_w}.
~~~

Here $\mathcal P_t$ is the set of primes in the interval. Set $a_L(t,w)=0$ for $t<16$. In particular $a_L(t,1)=a_L(t)$.

**Theorem.** Uniformly for all $w\ge1$ and all sufficiently large $t$ in terms of $L$,

~~~math
       \boxed{\displaystyle
            a_L(t,w)\asymp_L e^{-tu/2}+w^{-d_L}.}                    \tag{1}
~~~

Omit the second term when $d_L=\infty$, including at $w=1$. The constants are independent of the choice of periods in the stated range. The [shorter period estimate](#polynomial-periods-for-growing-digits) allows $R_t=t^3$ when $w\ge t$. The first term comes from the lower endpoint of the size window. The exponent of the second is an integer determined by the least degree, even when all units of that degree below the cutoff have log measure less than $u/2$.

## The upper bound

When $Y_w=G$, the size window gives $A_w=tb/r\ge tu/2$. In a failure we claim that the [uniform estimate (4)](an-upper-bound-for-the-abel-average-in-terms-of-the-first-degree.md#from-the-determinant-to-the-average) improves to

~~~math
       \ln\frac{|G|}{|Y_w|}
            \le th-d\ln w-d/4+C k^2,\qquad
        h\lt u,\quad d\ge d_L,\quad t(b/r-h)\ge-1.                     \tag{2}
~~~

To see this, in the [proof with two zero margins](removing-the-logarithmic-loss-at-fixed-frequencies.md#a-norm-with-two-zero-margins) minimize with $\ln(32w)$ in place of $\ln32$. The new projected lattice $J_j$ divided by $32w$ is weakly stable, and so is $32w$ times the dual of the minimizing lattice. In the lifted coordinates the fiber radius is now $32\pi w$. Use radius $8w$ on the projected space. Scaling by $w$ in the Gaussian argument gives volume at least $(6w)^{d_j}$ modulo $J_j$. After taking differences and reducing once in the fiber, the sup norm is at most $(16+32\pi)w<117w$, which suffices for both word bounds. Thus (5) there becomes

~~~math
               \ln\frac{|G|}{|Y_w|}
                       \le\ln\det J_j-d_j\ln(6w).
~~~

If a minimizing span has full rank the words cover $G$. Likewise the saturation at the last equal pair cannot read onto $G$, since the fiber bound alone would then give coverage.

In the rest of the comparison the only change to the lower bound on the projected determinant is the strengthening from $32^{d_j}$ to $(32w)^{d_j}$. The nesting argument uses the same new penalty at each width. All bounds on the codimensions, the degree, the measure and the complementary minor are uniform over the resulting spans. In particular the [estimates making the period effective](an-upper-bound-for-the-abel-average-in-terms-of-the-first-degree.md#making-the-period-bound-uniform) use no upper bound on the penalty. Retaining the extra $-d\ln w$ gives (2).

A failure is therefore impossible when $d_L=\infty$. Otherwise in a failure

~~~math
       \frac{2^{-k^3}}{1+\exp A_w}
          \le w^{-d_L}\exp(1-d_L/4+Ck^2-k^3\ln2)
          \ll e^{-d_L/4}w^{-d_L}.                                    \tag{3}
~~~

The cubic penalty absorbs the quadratic error with an absolute constant. This proves the upper bound in (1).

## Reaching the first term

For every prime period $r$, [Linnik's theorem on the least prime in a progression](https://arxiv.org/abs/0906.2749) gives a prime $\ell\equiv1\bmod r$ with $\ln\ell=O(\ln r)$. Put

~~~math
           n=\left\lceil\frac{ru}{2\ln\ell}\right\rceil,\qquad
           G=\mathbb F_\ell^n .
~~~

For large $r$ we have $n<r-1$. Choose $n$ distinct nonidentity $`r`$th roots of unity in $\mathbb F_\ell$, take $T$ diagonal with these entries, and take $a$ to be the vector of ones. The first $n$ orbit vectors form a Vandermonde basis, so the orbit generates the additive group. The orbit sum is zero, $T^r=1$, and $r$ is coprime to the group order. The size is admissible since

~~~math
                          b=ru/2+O(\ln r).
~~~

Choose $k=2$. At every $w$, $|Y_w|\le |G|$ gives $A_w\le tb/r=tu/2+o(1)$ uniformly over the prime interval. Hence $a_L(t,w)\gg e^{-tu/2}$.

## Reaching the least degree

Suppose $d=d_L<\infty$. Choose a unit $\beta$ of this degree with $0<h_0=\ln M(\beta)<u$. Let $q$ be the largest integer strictly less than $u/h_0$. As in the [size window argument](one-abel-average-of-finite-deletion-counts.md#from-one-small-unit-to-every-large-index), $u/2<q h_0<u$. Crucially, **raising this particular unit to the power $q$ preserves its degree**.

Indeed if $d'=[\mathbb Q(\beta^q):\mathbb Q]$ then

~~~math
                  \ln M(\beta^q)=(d'/d)q h_0 .
~~~

This follows by extending each embedding of the smaller field in $d/d'$ ways. Thus $\beta^q$ is nontorsion with log measure below $u$, and minimality forces $d'=d$. Its minimal polynomial $P$ now has degree $d$ and log measure $h=q h_0$ inside the required window.

Use the [fixed list and prime construction](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#approximating-every-neutral-conjugate-on-one-grid) for $P$. There is a fixed $k$ and a positive proportion of the primes in the interval at each sufficiently large $t$ for which the orbit in $\mathbb Z[X]/(P,\Phi_r)$ has $b=rh+O_P(1)$ and is eligible. Before reduction modulo $\Phi_r$, each word evaluation at a root $\gamma$ of $P$ has modulus

~~~math
                  O_{P,k}\big(w\max(1,|\gamma|)^m\big).
~~~

For neutral roots use summation by parts at the rounded frequency, with the new interval bound linear in $w$. For the other roots sum the geometric progression. The order $\mathbb Z[X]/(P)$ embeds as a full lattice using the real roots and one plane per complex pair. Packing translates of a fixed bounded fundamental cell in the enlarged box gives

~~~math
                |Y_w|\ll_{P,k} w^d e^{mh}.
~~~

The constant is independent of $w\ge1$, since adding the diameter of the cell to any side of the box costs only a fixed factor. This gives $A_w\le d\ln w+O_{P,k}(1)$, so the fixed choice of $k$ gives $a_L(t,w)\gg_L w^{-d}$ on averaging. Together with the first term this proves (1).

## Polynomial periods for growing digits

For each fixed $\epsilon>0$, formula (1) also holds for every $R_t\ge t^3$ and every $w\ge t^\epsilon$, with constants and a starting index allowed to depend on $L,\epsilon$. The lower bounds above only require $r\ge t^3$. Here is a shorter-period proof of the upper bound.

For $d_L=\infty$ use [eventual full coverage at scale one](one-abel-average-of-finite-deletion-counts.md#the-upper-size-cutoff-makes-the-implication-strict) and inclusion. Suppose $d_L<\infty$ and put $v=\ln w$. In a failure it is enough to consider inputs giving a summand greater than $w^{-d_L}$. Such an input satisfies

~~~math
                         k^3\ln2\le d_L v,\qquad A_w\le d_L v.        \tag{4}
~~~

Use the same scaled minimization leading to (2). At $r\ge t^3$ the [cyclic comparison through (6)](removing-the-logarithmic-loss-at-fixed-frequencies.md#comparing-the-same-span-in-the-cyclic-norm) already gives the last equal pair $j,j+1$ of codimension $d<t/4$, with $m-j\le d$. The elementary size comparison up to the [second inequality of (4)](an-upper-bound-for-the-abel-average-in-terms-of-the-first-degree.md#the-size-window) uses only $t\ln r=o(r^{2/3}u)$ at fixed $L$. It gives $d\ge d_L$, $h<u$ and $t(b/r-h)\ge-1$.

At this pair, projecting and using the cyclic bound gives

~~~math
     \ln\frac{|G|}{|Y_w|}
          \le(t+2d)\frac{b+2k}{r-1}
                      +\ln V_{r-j}-d\ln(6w).
~~~

The [partial fraction proof for the margin volume](removing-the-logarithmic-loss-at-fixed-frequencies.md#bounding-the-product-across-the-circle) applies to $V_{r-j}$ and gives $\ln V_{r-j}\ll k^2+k\ln(2t)$, since $r-j\le2t$. Subtracting from $tb/r$ and using $2(b+2k)/(r-1)<\ln6$ yields

~~~math
 \begin{aligned}
            dv&\le d_L v+O(k^2+k\ln(2t)+1),
             \\ d&\ll_{L,\epsilon} 1+(\ln t)^{1/3}.
 \end{aligned}                                                       \tag{5}
~~~

For the second line use (4) and $v\ge\epsilon\ln t$. In fact the first line gives $d\le d_L+O_L(v^{-1/3}+(\ln t)v^{-2/3})$ for $v\ge1$. The key point is that the degree is now small compared with $\sqrt{\ln r}$.

We can therefore use the [minor estimate (10)](removing-the-logarithmic-loss-at-fixed-frequencies.md#the-finite-convolution-determinant) directly, without localizing the neutral roots. Indeed the discriminant estimate in the [uniform proof](an-upper-bound-for-the-abel-average-in-terms-of-the-first-degree.md#separating-the-roots) gives separation at least $\exp(-O(d^2))$ for distinct roots and the same lower bound on the absolute logarithmic radii of roots off the circle. The minor has order $2(m-j)+d\le3d$. The same expansion, allowing repeated neutral roots, gives a scaled leading term of modulus at least $\exp(-O(d^4))$ and total error at most

~~~math
              \exp\big(O(d^2\ln r)-c r\exp(-C d^2)\big).
~~~

This is negligible by (5). Here the active width is $r-O(t)$, so exponents in the right block are still at least $r/2$ for the purpose of scaling the unstable rows.

Bound the cross product in (10) simply by $2^{d^2}$ and $V_{m-j}$ by $4^d$. No simplicity condition is needed. Discarding cyclotomic factors before evaluating the resultant gives $\ln |G/F(T)G|\le rh+d\ln2$ since the remaining polynomial has nonzero integer value at one. The determinant identity (9) there now gives

~~~math
           A_w\ge t(b/r-h)+dv-O(d^2)\ge dv-O(d^2).
~~~

By (5), $d=o(v)$ uniformly. If $d\ge2d_L$ then this is at least $d_L v$ for all large $t$. Otherwise $d$ is bounded in terms of $L$ and we get $A_w\ge d_L v-O_L(1)$. This proves the upper bound in (1) for these periods. The same proof works for $\ln w\ge(\ln t)^{3/4+\eta}$ for any fixed $\eta>0$, since the refined estimate after (5) still gives $d^2=o(\ln r)$ and $d=o(v)$.

## The generating function

For the next two conclusions $R_t\ge t^3$ suffices. For $\gamma>0$ set $w_t=\lceil e^{\gamma t}\rceil$ and let $\mathcal R_L(\gamma)$ be the radius of convergence of $\sum_{t\ge1}a_L(t,w_t)z^t$. Then

~~~math
          \boxed{\displaystyle
                \ln\mathcal R_L(\gamma)
                   =\min\{u/2,\gamma d_L\}.}                         \tag{6}
~~~

Indeed (1) determines the limit of the $`t`$th roots, including at equality of the two rates. The sum at $z=x\mathcal R_L(\gamma)$ has order $(1-x)^{-1}$ as $x\uparrow1$.

For $w_t=t$, put $F_L(z)=\sum_{t\ge1}a_L(t,t)z^t$. When $d_L$ is finite,

~~~math
             a_L(t,t)\asymp_L t^{-d_L},\qquad
             F_L^{(d_L-1)}(x)\asymp_L\ln\frac1{1-x}
                                  \quad(x\uparrow1).
~~~

The falling factorial of order $d_L-1$ converts the coefficients to order $1/t$. All lower derivatives have finite limits by summability. When $d_L=\infty$ the radius is $e^{u/2}$.

For $R_t\ge2^{t^3}$ and any integer scales $w_t\to\infty$ with $\ln w_t=o(t)$, the limit of $-\ln a_L(t,w_t)/\ln w_t$ equals $d_L$ in the extended sense. This follows directly from (1).

Thus a positive gap would follow from $\liminf_{\gamma\downarrow0}\mathcal R_L(\gamma)>1$ for one fixed $L$. Formula (6) proves a radius greater than one at **each** positive $\gamma$. The required uniform bound as $\gamma$ tends to zero remains open.

## Where a first drop could occur

Sample (6) at $\gamma_N=u/(2N)$, for positive integers $N$, and normalize by the largest possible log radius. We get

~~~math
            s_L(N)=\frac{2}{u}\ln\mathcal R_L(\gamma_N)
                   =\frac{\min(N,d_L)}{N}.                           \tag{7}
~~~

Thus the first strict drop, if present, occurs at $N=d_L+1$. Each individual value is determined by a finite calculation through degree $N-1$. Indeed the coefficients of any candidate minimal polynomial of degree $j$ are bounded by $2^j e^u$, and monicity, irreducibility, unit constant term and $1<M(P)^L<2$ are exact algebraic tests.

There is an unconditional initial interval. For every $0<c<(12\ln2)^{-1/3}$ and all sufficiently large $L$,

~~~math
       s_L(N)=1\qquad
       \left(1\le N\le \exp(c L^{1/3}\ln L)\right).                 \tag{8}
~~~

For finite $d_L$ use the [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2), in the form $u>(9/4-o(1))(\ln\ln d_L/\ln d_L)^3$. First $\ln d_L\gg L^{1/3}$, then $\ln\ln d_L\ge(\ln L)/3-O(1)$. Substitution gives $\ln d_L\ge((12\ln2)^{-1/3}-o(1))L^{1/3}\ln L$, proving (8).

The outer Abel average removes the unknown magnitude of the coefficient lower bound in the small-unit case. For $0<x<1$ put $J_L(x)=(1-x)\sum_{N\ge1}s_L(N)x^{N-1}$. Then

~~~math
          \lim_{x\uparrow1}J_L(x)=
          \begin{cases}
             1& d_L=\infty,
             \\ 0& d_L<\infty .
          \end{cases}                                               \tag{9}
~~~

In the first case $J_L$ is identically one. In the second the tail of $s_L(N)$ equals $d_L/N$, so $J_L(x)\sim d_L(1-x)\ln(1/(1-x))$. Thus **any positive upper limit** in (9) at one fixed $L$ would suffice. The lower bound $J_L(x)\ge 1-x^K$ from an initial interval of length $K$ tends to zero for each finite $K$, including the one in (8).
