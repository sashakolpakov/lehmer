# Choosing a grid step for the remaining projection

Suppose a group of contracting roots lies on a grid of denominator at most $H^{-1+c}$ with parameter at most $H^c$, where $c>0$ is fixed. On the remaining roots we need small projection coefficients at each fixed positive multiple of the grid step. We first give a choice of step without changing either group, assuming a bound on the mass in certain finer grids.

We then remove this extra mass assumption for the ordinary mask bound. We may move some roots onto a finer grid and discard an arbitrarily small fraction of the total log mass. The key point is that **every subset of a spread projection still has small fourth sum** on the original scale.

## A choice without moving roots

Use radians and write $d(t)$ for distance to $2\pi\mathbb Z$. For a set $U$ of contracting roots write $h_z=-\ln|z|$, $\theta_z=\arg z$, $h(U)=\sum_{z\in U}h_z$. Use the [grid parameter](avoiding-resonances-on-the-remaining-conjugates.md#statement)

~~~math
  \beta_m(U)=\max_{z\in U}d(m\theta_z)
                      +3m\max_{l\bmod m}\sum_{z\in U:\ l(z)=l}h_z ,
~~~

where $l(z)$ denotes the nearest grid index and the empty set has parameter zero. We use small parameters, so ties do not occur.

Let $H\to0$ be the total log mass. Take disjoint conjugation-invariant groups $Y,Z$ with masses $h,g$ respectively. For $Z$ let $\Pi$ be the orthogonal projection onto the real span of real and imaginary parts of the sequences $(z^j)_{j\ge0}$ in $\ell^2(\mathbb N_0)$. Write $b=\Pi e_0$, $a=b_0=1-e^{-2g}$. Suppose

~~~math
                  m\le H^{-1+c},\qquad \beta_m(Y)\le H^c .
~~~

**Step selection.** If no grid of parameter at most $H^{c/5}$ captures more than $o(H)$ log mass of $Z$, one can choose an integer $D$ with

~~~math
 \boxed{\begin{aligned}
        m'&=Dm\le H^{-1+c/2}, & \beta_{m'}(Y)&\le H^{c/2},\\
        b_{jm'}&=o(H) &&\text{for every fixed integer }j\ge1 .
 \end{aligned}}                                                       \tag{1}
~~~

Here and below the grid test takes the maximum over conjugation-invariant subsets. In fact it suffices to test denominators $qjm$ with $1\le q\le 33 H^{-c/5}$ for each fixed $j$. No fourth moment hypothesis is needed for (1).

In particular, if $g\asymp H$ and the maximum is $o(H)$ over **all** denominators for every fixed positive power of $H$, the [large fourth moment theorem](a-grid-piece-from-a-large-fourth-moment.md#statement) also gives $\rho=a^{-3}\sum_k b_k^4\to0$. A fixed constant factor in the grid parameter there is absorbed by decreasing its exponent. Thus these assumptions supply both projection conditions in the [combined mask estimate](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#statement).

## A finite estimate on multiples

For $0<\sigma<1/4$ and positive integer $r$ let $G_r(\sigma)$ be the maximum of $h(U)$ over conjugation-invariant $U\subseteq Z$ with $\beta_{qr}(U)\le\sigma$ for some integer $1\le q\le33/\sigma$. Also let $A_m(s)$ be the maximum mass of a subset of $Z$ lying for some $t$ in

~~~math
              d(m\theta_z-t)\le s ,
~~~

with selected mass at most $s/m$ in each of the $m$ component arcs. Here we do not impose conjugation symmetry. These maxima exist because the root set is finite.

For all positive integers $m,j,N$ with $N\sigma^2\ge 4000$,

~~~math
 \boxed{\displaystyle
 \frac1N\sum_{D=1}^N |b_{Djm}|^2
    \ll g\left(g^2+\frac{g}{N\sigma^2}
           +\min\{G_{jm}(\sigma),\,2j A_m(\sigma^2)\}\right).}         \tag{2}
~~~

There is no size restriction on $m$ in (2).

Let $B$ be the finite Blaschke product of $Z$ with constant term $\gamma=e^{-g}$. The [spectral measure of the projection](avoiding-resonances-on-the-remaining-conjugates.md#the-spectral-measure-of-the-discrete-projection) is

~~~math
 d\nu(y)=|1-\gamma B(e^{\mathrm i y})|^2\frac{dy}{2\pi}
          =\left((1-\gamma)^2+\gamma|1-B(e^{\mathrm i y})|^2\right)
                                                     \frac{dy}{2\pi}.
~~~

It has mass $a\le2g$ and Fourier coefficients $b_{|k|}$. Push it forward by multiplication by $r=jm$ to a measure $\nu_r$. The Fejér kernel of order $2N$ has Fourier coefficients at least $1/2$ through order $N$, and is bounded above by $C N/(1+N^2d(t)^2)$. Indeed it is the squared modulus of the geometric sum of length $2N$ divided by $2N$. Integrating this kernel at the difference of two points against $\nu_r\otimes\nu_r$, and summing over successive arcs of length $1/N$ around the first point, gives

~~~math
       \frac1N\sum_{D=1}^N|b_{Dr}|^2
                  \ll g\sup_t\nu\{y:d(ry-t)\le1/N\}.                 \tag{3}
~~~

### From a translated arc to a grid

We adapt the [transfer from the circle to the roots](avoiding-resonances-on-the-remaining-conjugates.md#charging-a-union-of-exceptional-arcs-only-once) to an arbitrary center $t$. Write $s=\sigma^2/1000$. About each of the $r$ centers $(t+2\pi l)/r$ take a short arc of radius $1/(Nr)$ and a large arc of radius $s/r$. Discard a cell whose large arc contains more than $s/r$ log mass. At most $gr/s$ cells are discarded. Since $|1-B|\le2$, their short arcs cost $O(g/(Ns))$ in the integral of $|1-B|^2$.

Let $U$ be the roots in all retained large arcs together with their conjugates. We have $h(U)\le2j A_m(\sigma^2)$. Indeed before reflection the $r$ large arcs form $j$ groups of $m$ arcs with centers satisfying $m y=(t+2\pi l)/j$ modulo $2\pi$, $0\le l<j$. Each has radius $s/r\le\sigma^2/m$ and retained mass at most $s/r$. We also have $h(U)\le G_r(\sigma)$. In fact among the first $Q=\lceil32/\sigma\rceil$ positive multiples of $t$ there is one with $d(qt)\le2\pi/Q$, by placing $0,t,\ldots,Qt$ in $Q$ equal arcs. Every retained large arc satisfies $d(qry)\le2\pi/Q+qs$. Its nearest index modulo $qr$ is $ql$ plus the nearest integer to $qt/(2\pi)$, so these indices are distinct as $l$ varies. Including the reflected arcs at most doubles the cell mass bound. Therefore

~~~math
                    \beta_{qr}(U)\le2\pi/Q+7qs\le\sigma .
~~~

Factor $B=B_1 B_2$ according to $U$ and its complement, each factor normalized at zero. The integral of $|1-B_1|^2$ is $2(1-e^{-h(U)})\le2h(U)$. Put $F=|1-B_2|^2$. Let $I$ be the retained short arcs and $J$ the corresponding arcs of radius $s/(2r)$. All root angles for $B_2$ are at distance at least $s/(2r)$ from $J$. The angular derivative of one Blaschke factor has modulus at most $C h_z/(h_z^2+d(y-\theta_z)^2)$. Thus by the product rule and integration, $\int_J |F'|\ll gr/s$. Bounding $F$ on each short arc by its average on the corresponding arc in $J$ plus the variation there gives

~~~math
       \int_I F\ll \frac1{Ns}\int_J F+\frac1{Nr}\int_J |F'|
                       \ll \frac{g}{Ns}.
~~~

Here circle integrals use normalized measure and $\int F\le2g$. Using $|1-B|^2\le2|1-B_1|^2+2F$ and $(1-\gamma)^2\le g^2$ in (3) proves (2).

### Choosing a common multiplier

Take $N=\lfloor H^{-c/2}\rfloor$, $\sigma=H^{c/5}$. Under the assumption of (1) the left side of (2) is $o(H^2)$ for each fixed $j$. The same is true of the sum over $1\le j\le J$ for $J\to\infty$ sufficiently slowly by a diagonal choice. Some $D$ in the upper half of $[1,N]$ therefore satisfies $b_{Djm}=o(H)$ simultaneously through $J$. The old grid satisfies $\beta_{Dm}(Y)\le D\beta_m(Y)$ because each nearest old index becomes its $D$-fold multiple. This proves (1).

More generally one may take any $N\to\infty$ and $\sigma\to0$ with $N\sigma^2\to\infty$, $N\beta_m(Y)\to0$, and either term of the minimum in (2) equal to $o(H)$ for each fixed $j$. The conclusions become $m'\le Nm$, $\beta_{m'}(Y)\le N\beta_m(Y)$ and the same coefficient bound. For instance when $mH\to0$ and $\beta_m(Y)\le H^c$, take

~~~math
       N=\left\lfloor\min\{(mH)^{-1},H^{-c/2}\}\right\rfloor,
                 \qquad \sigma=N^{-1/3}.
~~~

This gives $m'\le1/H$ and $\beta_{m'}(Y)\le H^{c/2}$ even when $mH$ tends to zero arbitrarily slowly. The local mass assumption at this slower scale must be checked separately.

## Fourth sums after removing arbitrary roots

Write $b^W=\Pi_W e_0$ for the projection from any conjugation-invariant $W\subseteq Z$, and $a_W=b^W_0$. We have the uniform inequality

~~~math
       \boxed{\displaystyle
          \sum_{k\ge0}|b^W_k|^4
               \le a_W^2\left(2\sum_{k\ge0}|b_k|^4\right)^{1/3}.}      \tag{4}
~~~

In particular if the rightmost fourth sum is $o(H^3)$ and $h(W)\asymp H$, then the normalized fourth moment of $W$ tends to zero, with no restriction on how $W$ was chosen.

To see this, work on the complexified sequence space in Hardy coordinates. Write $U$ for multiplication by $B$. This is an isometry, and $\Pi=I-UU^*$ by the [projection identity](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections). Let $T$ be the Toeplitz matrix with entries $b_{|i-j|}$, whose symbol is the density of $\nu$. We have

~~~math
       T=(1+\gamma^2)I-\gamma(U+U^*),\qquad
       T-\Pi=(U-\gamma I)(U-\gamma I)^*\succeq0 .
~~~

Since $\Pi_W\preceq\Pi$, every finitely supported $f$ satisfies

~~~math
  |\langle b^W,f\rangle|^2
       \le a_W\langle f,\Pi_W f\rangle
       \le a_W\langle f,Tf\rangle
       \le a_W\left(2\sum_{k\ge0}|b_k|^4\right)^{1/4}\|f\|_{8/7}^2 .
~~~

For the last inequality extend $f$ by zero to the integer line and apply Young's convolution inequality from $\ell^4*\ell^{8/7}$ to $\ell^8$, followed by Hölder. By duality this bounds $\|b^W\|_8^2$ by the same coefficient of $\|f\|_{8/7}^2$. Now $\|b^W\|_4\le\|b^W\|_2^{1/3}\|b^W\|_8^{2/3}$ and $\|b^W\|_2^2=a_W$, proving (4).

### Initial square sums are also inherited

Suppose $R\to\infty$ satisfies $\sum_{1\le k\le R}|b_k|^2=o(H)$. For every $W\subseteq Z$ as above and every $R'=o(R)$ we have

~~~math
                 \sum_{1\le k\le R'}|b_k^W|^2=o(H).                  \tag{5}
~~~

To see this take $r=\exp(-1/\sqrt{RR'})$ for $R'\ge1$, and let $B_W,B_{Z\setminus W}$ be the two Blaschke factors. Since both have modulus at most one inside the disk,

~~~math
           1-|B|^2\le (1-|B_W|^2)+(1-|B_{Z\setminus W}|^2).
~~~

Integrate at radius $r$ and use Parseval. Writing $\gamma_W=e^{-h(W)}$ gives

~~~math
 \begin{aligned}
      \gamma_W^{-2}\sum_{k\ge1}r^{2k}|b_k^W|^2
           &\le a_W+a_{Z\setminus W}-a
                     +\gamma^{-2}\sum_{k\ge1}r^{2k}|b_k|^2\\
           &\le a_W a_{Z\setminus W}
                 +\gamma^{-2}\left(o(H)+a r^{2R}\right)=o(H).
 \end{aligned}
~~~

The omitted square sum for $Z\setminus W$ has favorable sign. Since $r^{2R'}\to1$, this proves (5).

## Removing the additional mass assumption

Suppose $h,g\asymp H$, $h+g\sim H$, and for some fixed $c>0$ we have

~~~math
           \beta_m(Y)\le H^c,\qquad
           \sum_{k\ge0}b_k^4=o(H^3),\qquad
                 \sum_{1\le k\le mH^{-c}} b_k^2=o(H).                \tag{6}
~~~

This applies whenever $\beta_m(Y)\le H^{c_1}$, $\rho\to0$ and $mH\rho\le H^{c_1}$ for a fixed $c_1>0$, by taking $c=c_1/2$ and using Cauchy–Schwarz on the last sum. In particular it applies with the original restriction $m\le H^{-1+c_1}$ and a spread projection on the complement. It also admits $m>1/H$ when the fourth moment is small enough.

Consider any subsequence. For each fixed $\epsilon>0$ we can pass to a further subsequence on which one of the following holds.

* A grid with parameter tending to zero carries at least $(1-\epsilon)H$ mass.
* There are disjoint conjugation-invariant groups $Y',Z'$ carrying at least $(1-\epsilon)H$ in total, each of mass comparable to $H$. At a common step $m'$ the grid and projection conditions of the [combined estimate with an initial square sum bound](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#recovering-the-sum-of-the-masses) hold, with the projection taken on $Z'$. In fact $m'=o(m H^{-c})$ and $\beta_{m'}(Y')\le H^{c'}$ for some fixed $c'>0$.

The exponent may depend on the chosen subsequence and $\epsilon$.

### Enlarging a nearly maximal grid

On the given subsequence let $\theta$ be the supremum of subsequential limits of $h(Y')/H$ over conjugation-invariant sets $Y\subseteq Y'\subseteq Y\cup Z$ with a grid of denominator $m_0\le m H^{-c+c_0}$ and parameter at most $H^{c_0}$ for some fixed $0<c_0\le c$. The exponent must be fixed along each candidate sequence. There is at least one candidate by (6). If $\theta=1$, the first alternative follows. Otherwise fix

~~~math
                   0<\delta<\min\{\epsilon/4,(1-\theta)/4\}.
~~~

Pass to a subsequence and choose $Y',m_0,c_0$ as above with $h(Y')/H$ converging to a value larger than $\theta-\delta$. Write $Z_0=(Y\cup Z)\setminus Y'$. Put $s_0=H^{2c_0/5}$.

For any fixed positive integer $K$, consider $K$ subsets of $Z_0$ as in the definition of $A_{m_0}(s_0)$. Each subset lies in a set of arcs

~~~math
                d(m_0\theta_z-t_l)\le s_0,\qquad 1\le l\le K,
~~~

and has at most $s_0/m_0$ mass in each component arc. We claim that their union including their reflections has mass at most $2\delta H$ eventually, uniformly in the choices.

Otherwise we could add all those roots to $Y'$ on a further subsequence. Indeed put $Q=\lfloor H^{-c_0/(5K)}\rfloor$. Among the multiples numbered $0,\ldots,Q^K$ of the vector of centers, two fall in the same one of $Q^K$ equal boxes on the $K$-torus. Their index difference $q$ satisfies

~~~math
             1\le q\le H^{-c_0/5},\qquad d(qt_l)\le 2\pi/Q .
~~~

At denominator $qm_0$ the angular error for the added roots is at most $2\pi/Q+q s_0$, and for the old ones at most $qH^{c_0}$. For each center the component arcs have distinct new indices, exactly as in the proof of (2). Hence the cell-mass term is at most $qH^{c_0}+6Kq s_0$, allowing also the reflections. Since $qm_0\le m H^{-c+4c_0/5}$, the new grid meets both power bounds with, for example, exponent $c_0/(10K)$. Its mass fraction would have a limit greater than $\theta$ after passing to a subsequence, a contradiction.

### Removing the remaining concentrations

Choose integers $K\to\infty$ slowly enough that the preceding bound still holds. From $Z_0$ remove a subset attaining $A_{m_0}(s_0)$ and its reflection, recompute the maximum on the remaining roots, and continue for $K$ steps. This costs at most $2\delta H$ in all. Call the residual set $Z'$. Its maximum is at most $H/K$, since each step removed at least that much. In particular $A_{m_0}(s_0)=o(H)$ for $Z'$.

We have $h(Z')\asymp H$ by the choice of $\delta$. Inequality (4) applies since $Z'\subseteq Z$. Now use (2) with $m_0$, $\sigma=H^{c_0/5}$ and $N=\lfloor H^{-c_0/2}\rfloor$. For each fixed $j$ the second term in the minimum is $o(H)$. Choosing $D$ as before gives $m'=Dm_0\le m H^{-c+c_0/2}$, $\beta_{m'}(Y')\le H^{c_0/2}$ and $b^{Z'}_{jm'}=o(H)$ for every fixed $j\ge1$. Apply (5) with $R=mH^{-c}$ and $R'=C m'$ for each fixed positive integer $C$. This proves the second alternative.

## Consequence for ordinary masks

At the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) let $M$ be the log number of ordinary binary sums at all $n$ sites, with $H\sim M/n$ the log measure of the lift. For the initial sets $J_k$ of a uniform permutation write $C(J_k)$ for the fair binary collision probability and $L=\ln2$.

**Corollary.** Under (6) with $h,g\asymp H$ and $h+g\sim H$, simultaneously over all $k$ in probability,

~~~math
           -\ln C(J_k)=\min(kL,M)+o(M).                               \tag{7}
~~~

There is no condition on the grid mass of $Z$ or on the individual $b_{jm}$. One may also use the inverse unit.

In the first alternative use the [single-grid theorem](ordinary-random-masks-on-an-angular-grid-of-unbounded-size.md#the-estimate). In the second use the [combined bound for the retained masses](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#recovering-the-sum-of-the-masses), with the initial square sum condition just established. Both give

~~~math
       -\ln C(J_k)\ge\min(kL,n(1-\epsilon)H)-o(M)
~~~

simultaneously in probability on the further subsequence. The upper bound is always $\min(kL,M)$. Since every subsequence admits such a further subsequence for each fixed $\epsilon>0$, the normalized maximum deficit tends to zero in probability. This proves (7).
