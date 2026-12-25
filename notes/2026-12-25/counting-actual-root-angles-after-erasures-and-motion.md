# Counting actual root angles after erasures and motion

## A growth bound from a single placement

Take the [prime, multiplier and winning polynomial](many-small-derivatives-in-one-short-arc.md#a-test-for-exponential-growth-in-the-prime-cycle) selected by binary coincidences. Thus $n=\lceil\log_2p\rceil$, the order of $x$ is at least $n$, and $g$ denotes the negative log of the largest atom divided by $n$ for the sum of the first $n$ powers of $x$ with independent fair binary coefficients.

Use the following test on a reciprocal nontorsion winner $P$ of degree $d$. Write $z_i$ for its roots, $b_i=\max(1,|z_i|)$. Choose **any** nonzero integral polynomial $A$ of degree $m\le d/2$, including $A=1$ or the difference of two binary words. Put $q=d-m$. For $t\ge0$, erase any $h$ indices and keep the remaining indices satisfying

~~~math
                    d\, b_i^{q-2}|A(z_i)|\ge e^t |P'(z_i)| .         \tag{1}
~~~

Count each kept index at its **actual argument**, including every off-circle root. Two roots on the same ray count twice. Allow the kept angles to be moved individually by a total distance $E$ in radians, using shortest paths on the circle.

Suppose that after the moves every closed arc of length $(1+\eta)2\pi K/q$ contains at most $K$ kept indices, where $0<\eta\le1$ and $K\ge1$ is an integer. As usual count periodically for arcs longer than a turn. Then

~~~math
 \boxed{\begin{aligned}
    B&=1+t+K\ln(2/\eta)+\eta^{-1/4}
                          +\frac{E+h^2/d}{\eta},
    \\ \frac1n\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|
                    &\ge g\gg B^{-3}.
 \end{aligned}}                                                       \tag{2}
~~~

The constant is absolute. If the list is empty or the winner cyclotomic or nonreciprocal, $g\gg1$ by the same vote comparison. We have not proved a bounded $B$ exists for all inputs.

Here are two consequences for the roots of **any** monic minimal polynomial $P$ of a nontorsion algebraic unit. Write $H=\ln M(P)$ and $U=H^{-1/3}$. Assume $H$ sufficiently small. There are absolute constants $c,c'>0$ with the following properties, simultaneously for all $A$ as above.

* Take an integer $1\le K\le c U/\ln U$. Even after erasing $\lfloor c\sqrt d/U\rfloor$ indices and moving the others by a total of $c/U^2$, **some arc of length $(1+U^{-3})2\pi K/q$ contains at least $K+1$ indices** satisfying (1) with $t=c'U$. Thus the excess over $K$ mean spacings for $A=1$ is $o(1/d)$.
* For $1\le K\le\sqrt U$ the same conclusion holds with $t=c'U\ln U$ and with erasures $\lfloor c\sqrt d/U^{3/2}\rfloor$ and motion $c/U^3$.

In both assertions one can use fewer erasures and less motion. Taking $A=1$ for reciprocal $P$ tests whether the smaller derivative magnitude at $z_i$ and $1/\bar z_i$ is at most $d e^{-t}$. For a fixed placement of all the angles one may successively erase the groups already found, producing disjoint groups of indices until the erasure allowance runs out. Their arcs need not be disjoint.

The [interpolation proof](many-small-derivatives-in-one-short-arc.md#concentration-for-every-integral-polynomial-of-smaller-degree) allows much smaller $\eta$ for roots on the circle. The argument here gives a count at the actual angles in every signature, including when many conjugates are off the circle.

## A finite pair count without searching over moves

There is a direct version of (2). Keep the same $A,t$ and erased set. List the $s$ surviving marked arguments in increasing order with ties allowed, extending the list by $\alpha_{i+s}=\alpha_i+2\pi$ if $s>0$. Count

~~~math
    N=\#\{(i,j):1\le i\le s,\ 1\le j\lt s,
                       \ q(\alpha_i-\alpha_{i-j})\le 6\pi j\}.
~~~

For $s\le1$ take $N=0$. For every winning factor covered by the test,

~~~math
          \boxed{\displaystyle
                g\gg\left(1+t+\frac{N+h^2}{d}\right)^{-3}.}         \tag{2a}
~~~

For example, without erasures it suffices to find just one $A$ and a bounded $t$ with $N=O(d)$. For an integer threshold $e^t$ the marks and all the comparisons defining $N$ are exact algebraic tests. To compare a directed angle with $6\pi j/q<2\pi$, compare the rotation on the unit circle with a root of unity, accounting for the lift if the endpoints have the same argument. Larger thresholds accept automatically.

The count needs only $O(s\ln(2+s))$ comparisons. Sort the scores $q\alpha_k-6\pi k$ on two consecutive periods, retaining tied ranks. At each $i$ query how many of the preceding $s-1$ scores are at least the current score, updating a balanced tree of rank counts by one deletion and one insertion. This is exactly the displayed inequality. In sorting, compare the angle difference on the lift to the corresponding rational multiple of $2\pi$, subtracting whole turns first.

To prove this assume $q\ge2$. Bounded $d$ is harmless since any sequence with $g\to0$ forces $H\to0$ and $d\to\infty$ by the bounds below. If $0<s\le q/2$, put $a=4\pi/q$ and move each point forward to

~~~math
               \beta_i=\max_{0\le j\lt s}(\alpha_{i-j}+ja).
~~~

These points have the same periodicity and gaps at least $a$. Indeed in the maximum for $\beta_{i-1}+a$ the extra term with $j=s$ is at most $\alpha_i$ since $sa\le2\pi$. If a maximizing $j$ moves point $i$ strictly forward, put $r=(\alpha_i-\alpha_{i-j})/a<j$. Every integer $k$ with $r<k\le j$ contributes to $N$ at $i$, since $\alpha_i-\alpha_{i-k}\le ar$. There are at least $j-r$ such integers. Thus the total angular motion is at most $aN$. Now apply (2) with $K=1$ and $\eta=1/2$, since $3\pi/q<a$. The empty list of marks needs no motion.

If $s>q/2$, the average over $i$ of $\alpha_i-\alpha_{i-j}$ is $2\pi j/s<4\pi j/q$. At least a third of the indices contribute to $N$ for each $j$. Thus $N\ge s(s-1)/3\gg d^2$. Erasing all roots in (2) gives $g\gg(1+d)^{-3}$, which suffices in this case.

For a putative sequence with $g\to0$, (2a) forces $N+h^2\gg d g^{-1/3}$ simultaneously for every integral $A$ of degree at most $d/2$ and every $t=o(g^{-1/3})$. This is a count of ordered pairs in the sorted list of marked roots. The threshold depends on the number of marked positions between them.

## Analytic estimate

Use normalized measure on the circle. Write

~~~math
       P_s(y)=\frac{1-e^{-2s}}{|1-e^{-s+iy}|^2},\qquad s>0,
~~~

for the Poisson kernel at depth $s$. The subscript of $P_s$ is a real depth throughout. Suppose $S$ is the set in (1) outside the erased set $J$, with $h=|J|$. Write $\theta_i=\arg z_i$, $u_i=|\ln|z_i||$. Denote the new angles of the indices in $S$ by $\phi_i$, so $`\sum_{i\in S}\mathop{\mathrm{dist}}(\phi_i,\theta_i)=E`$. Assume for $L\ge1$ and $0<\delta\le1/2$ that

~~~math
         \sup_y\sum_{i\in S} P_{L/d}(y-\phi_i)\le(1-\delta)q .
                                                                         \tag{3}
~~~

For an absolute $T_0>1$, every $T_0\le T\le U^4$ then satisfies

~~~math
   \boxed{\displaystyle
   U\ln T\ll t+\ln(T/\delta)+
               T\left(1+L+\frac{H+E+h^2/d}{\delta}\right).}          \tag{4}
~~~

All estimates assume $H$ sufficiently small. It suffices to prove this when $h\le\delta q/16$ provided also $\delta\ge d^{-1/4}$. Indeed $U\ln U\ll\ln d$ by the [degree bound used in the energy estimate](many-small-derivatives-in-one-short-arc.md#energy-at-the-chosen-scale). If $\delta<d^{-1/4}$ the log term alone suffices, and otherwise $h>\delta q/16$ gives $h^2/(d\delta)\gg d^{3/4}$.

To deduce the assertions, the [periodic spacing inequality (5)](many-small-derivatives-in-one-short-arc.md#from-poisson-density-to-ordinary-arcs) gives (3) whenever the arc test in (2) succeeds, with

~~~math
         \delta=\frac{\eta}{2(1+\eta)},\qquad
         L=(1+\eta)\frac d q K\ln(1+4/\eta).
~~~

At $T=T_0$, (4) gives $U\ll B+U^{-3}/\eta$, hence $U\ll B$ since $B^4\ge1/\eta$. Now on any sequence defeating (2) we would have $g\to0$, and the [vote and peak comparison](negative-weights-after-deleting-the-largest-terms.md#a-growth-test-on-the-original-roots) gives $H\ll g$ and $H\to0$ for every winner. This contradicts $U\ll B$. The two root assertions follow directly from (4). In the first take $T=T_0$, so the right side is $O((c+c^2+c')U+\ln U)$ for $\eta=U^{-3}$. In the second take $T=\epsilon\sqrt U$ with a sufficiently small absolute $\epsilon>0$. Then $TL\ll\epsilon U\ln U$ and the left side is asymptotic to $\tfrac12 U\ln U$. Choose $c,c'$ small enough in both estimates.

## A majorant with a lower bound on its radial derivative

We prove the auxiliary inequality that lets the angles move. Let $\mathcal D$ multiply Fourier coefficient $k$ by $|k|$. Take $b>0$ with $\sum_{i\in S} P_b(y-\phi_i)\le 2d$ everywhere. Define the mean-zero function

~~~math
   V(y)=\sum_{i\in S}\ln
       \frac{|1-e^{-b-u_i+i(y-\theta_i)}|}
            {|1-e^{-b+i(y-\phi_i)}|},
         \qquad E_0=\sum_{i\in S}\left(u_i+
                   \mathop{\mathrm{dist}}(\theta_i,\phi_i)\right)\le2H+E .
~~~

For $0<\lambda\le d$ there is a real trigonometric polynomial $G$ with

~~~math
        G>V,\qquad \mathcal D G>-\lambda,\qquad
                       \int G\ll 1+d E_0/\lambda.                  \tag{5}
~~~

First bound the dual expression. For smooth $\psi\ge0$ with $\mathcal D\psi\le1$, write $`\psi_s=P_s*\psi`$. The log series gives

~~~math
     \int V(1-\mathcal D\psi)=
          \tfrac12\sum_{i\in S}
                     (\psi_{b+u_i}(\theta_i)-\psi_b(\phi_i)).
~~~

Set $`\Delta_i=\mathop{\mathrm{dist}}(\theta_i,\phi_i)`$ and $l_i=u_i+\Delta_i$. As $\partial_s\psi_s\ge-1$, we can replace $b+u_i$ by $b+l_i$ in this upper estimate at cost at most $\Delta_i$ per term. Join $(b,\phi_i)$ to $(b+l_i,\theta_i)$ along a segment of horizontal speed at most one per unit depth, choosing a shortest lift. Ignore zero lengths. Let $y_i(s)$ be its angle at depth $b+s$.

For $r=(b+s)/2$ the full gradient in angle and depth at depth $2r$ is the Poisson average at depth $r$ of the gradient at depth $r$. By Jensen,

~~~math
    \sum_{i:l_i\ge s}|\nabla\psi_{b+s}(y_i(s))|^2
                              \ll d\|\nabla\psi_r\|_2^2 .
~~~

In fact $P_r(y-y_i(s))\ll P_{2r}(y-\phi_i)$ since the shift is at most $s\le2r$. Compare the periodizations of $2r/(r^2+y^2)$ term by term. The latter sum over $i$ is at most $2d$ by the semigroup property. Parseval gives

~~~math
       \int_0^\infty\|\nabla\psi_r\|_2^2\,dr
                      =\int\psi\,\mathcal D\psi\le\int\psi .
~~~

Cauchy–Schwarz on all the segments, with total depth $E_0$, now gives

~~~math
     \int V(1-\mathcal D\psi)-\lambda\int\psi
         \le E_0+C\sqrt{d E_0\int\psi}-\lambda\int\psi
         \le C_1 d E_0/\lambda .                                       \tag{6}
~~~

For completeness, if no $G$ satisfies the first two strict inequalities in (5) and $\int G<R$, separate the affine set

~~~math
          (G-V,\mathcal D G+\lambda,R-\int G)
~~~

for real trigonometric polynomials $G$ from the open positive cone of the product of two real continuous function spaces on the circle and $\mathbb R$. Hahn–Banach separation supplies positive measures $\mu,\nu$ and a nonnegative scalar $a$, not all zero, with

~~~math
       \mu+\mathcal D\nu=a,\qquad
                  \int V\,d\mu-\lambda\nu(\mathbb T)\ge aR .
~~~

The first identity is on trigonometric tests with $a$ denoting constant density. If $a=0$, the constant test forces $\mu=0$ and then the inequality forces $\nu=0$. Normalize $a=1$. Smooth both measures by $P_s$ so that $`\psi=P_s*\nu\ge0`$ and $`1-\mathcal D\psi=P_s*\mu\ge0`$. Let $s$ tend to zero in (6), using continuity of $V$. This contradicts the choice $R=1+C'dE_0/\lambda$ for sufficiently large $C'$, proving (5).

## Reflection across the circle

We now assume (3), $\delta\ge d^{-1/4}$ and $h\le\delta q/16$. Let

~~~math
   v=\delta/100,\quad R=e^{v/d},\quad R_0=R^2,\quad
   D=\frac{32dh}{\delta q},\qquad I=S\cup J .
~~~

For $i\in S$ put $s_i=L/d$ and $\gamma_i=e^{-s_i+i\phi_i}$. For $i\in J$ put $s_i=(L+D)/d$ and $\gamma_i=e^{-s_i-u_i+i\theta_i}$. Define

~~~math
 \begin{aligned}
    O(X)&=\prod_{i\in I}(1-\bar\gamma_i X),&
    O_0(X)&=\prod_{i\in I}(1-e^{-s_i-u_i-i\theta_i}X),
    \\ P_I(X)&=\prod_{i\in I}(X-z_i),&
    Q(X)&=P(X)/P_I(X).
 \end{aligned}
~~~

The extra Poisson density from $J$ is at most $h(1+2d/D)\le\delta q/8$ when $h>0$. For any depth $s\ge L/d$, changing it by at most $2v/d$ increases the kernel by a factor of at most $1+\delta/10$. Indeed $|\partial_s\ln P_s(y)|\le1/\sinh s\le1/s$ by the formula $P_s(y)=\sinh s/(\cosh s-\cos y)$. Thus the hypothesis of (5) holds at $b=(L-2v)/d$ and the sum of the kernels for $e^a\gamma_i$, $i\in I$, is at most $(1-\delta/2)q$ whenever $|a|\le v/d$.

Use (5) with $\lambda=\delta q/16$. Choose an analytic polynomial $p_0$ with real part $G$ on $|X|=R_0$ by doubling the positive frequencies and rescaling the variable. Its outward derivative in log radius there is $\mathcal D G$. Since $V=\ln|O_0/O|$ on the same circle, harmonic extension gives throughout the closed disk of radius $R_0$

~~~math
  \begin{aligned}
      Z(X)&=\Re p_0(X)-\ln|O_0(X)/O(X)|\ge0,
      \\ \Re(Xp_0'(X))&\ge-\lambda,\qquad
      \int_{|\zeta|=1} Z(\zeta)\ll 1+(H+E)/\delta .
  \end{aligned}                                                       \tag{7}
~~~

Both products are zero-free there and their ratio equals one at zero.

Write $`C^*(X)=X^a\overline{C(1/\bar X)}`$ for reversal in degree $a$, using degrees $m,d-|I|,|I|$ for $A,Q,O$ respectively. Consider the pair

~~~math
        F=\frac{e^{-p_0} A}{QO},\qquad
        F_1=\frac{e^{-p_0} A^*}{Q^*O},\qquad B_0=O^*/O .
~~~

For $|\zeta|=1$, the ratio $|F(R\zeta)|/|F_1(\zeta/R)|$ away from zeros and poles equals

~~~math
       R^{-q}|B_0(R\zeta)|
             \exp(\Re(p_0(\zeta/R)-p_0(R\zeta))).
~~~

The same identity holds with $F,F_1$ exchanged. The log of the middle factor is half the integral from $-v/d$ to $v/d$ of the sum of Poisson kernels for the points $e^a\gamma_i$, with integration variable $a$. This follows from the log series for each factor of $B_0$. The last log is at most $2\lambda v/d$ by (7). Since $q\ge d/2$, we get

~~~math
     |F(R\zeta)|\le e^{-\delta v/8}|F_1(\zeta/R)|,\qquad
     |F_1(R\zeta)|\le e^{-\delta v/8}|F(\zeta/R)| .                  \tag{8}
~~~

## Residues and circular means

Each function has only simple possible poles inside or on $|X|=R$. For each function separately their residues have total absolute value at most

~~~math
           M=\exp\left(t+H+\frac{|I|L+hD}{2d}\right).                \tag{9}
~~~

To see this, put $a_i=e^{-u_i+i\theta_i}$. For $|y|\le R$, $r=e^{-s_i}$, both $|y-a_i|$ and $|1-\bar a_i y|$ are at most $r^{-1/2}|1-r\bar a_i y|$, by squaring and using $r|y|^2\le1$. Thus both $|P_I(y)|$ and $`|P_I^*(y)|`$ are at most

~~~math
           |O_0(y)|\exp\left(H+\tfrac12\sum_{i\in I}s_i\right).
~~~

Indeed each original or reversed factor has one of these two moduli times $b_i$. By (7), $|e^{-p_0}/O|\le1/|O_0|$. For $F$ the remaining factor at $y=z_j$, $j\notin I$, is $|A(z_j)/P'(z_j)|\le w_j$, where $w_j=b_j^{q-2}|A(z_j)|/|P'(z_j)|$. For $F_1$ at $y=1/\bar z_j$ the remaining factor is

~~~math
       \left|\frac{A^*(y)}{(P^*)'(y)}\right|
         =|z_j|^{q-2}\left|\frac{A(z_j)}{P'(z_j)}\right|\le w_j .
~~~

In both cases $w_j< e^t/d$. Summing proves (9). This step allows the marks at $z_j$ and $1/\bar z_j$ to be different.

For a sum $C(X)=\sum_j c_j/(X-y_j)$ of principal parts with $\sum_j|c_j|\le M$, on any circle of radius $a\in[1/R,R]$ we have

~~~math
                    \int |C(a\zeta)|^{1/2}\ll M^{1/2}.              \tag{10}
~~~

Split the poles into $|y_j|\le a$ and the others. In the first sum factor out $\bar\zeta/a$ and use the kernels $1/(1-(y_j/a)\bar\zeta)$. In the second use coefficients $-c_j/y_j$ and kernels $1/(1-(a/y_j)\zeta)$. Split each list of coefficients into the four nonnegative parts along the real and imaginary axes. For any resulting nonzero positive combination $f$ of the kernels in a disk variable, $\Re f>0$. Thus $|f|^{1/2}\le\sqrt2\Re\sqrt f$, whose mean on interior circles is $\sqrt{2f(0)}$. Fatou and subadditivity give (10), including poles on the circle.

Write $N(a)=\int (|F(a\zeta)|^{1/2}+|F_1(a\zeta)|^{1/2})$. Subtracting the principal parts through radius $R$ leaves analytic remainders. Their half-power means are nondecreasing by subharmonicity. Adding the parts back and using (10) at the two radii gives

~~~math
         N(a)\le N(R)+O(M^{1/2})\qquad (1/R\le a\le R).
~~~

By (8), $N(R)\le e^{-\delta v/16}N(1/R)$. Consequently

~~~math
                       N(1)\ll \delta^{-2}M^{1/2}.                   \tag{11}
~~~

## The arithmetic lower bound

Use the [common density for arbitrary integral numerators (1)](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#a-common-test-for-the-ratios) with denominator $P$, numerator $A$, degree allowance $d$ and log radius zero. Its assumptions hold for $T_0$ sufficiently large, since $\deg A<d$. The resultant is a nonzero integer. Thus there is a probability density $w\le2T$ such that

~~~math
                        \int w\ln|A/P|\gg U\ln T .
~~~

On the unit circle,

~~~math
             \ln|A/P|=\ln|F|+Z+\ln|O_0/P_I| .
~~~

Jensen and (11) give $\int w\ln|F|\le 2\ln(2T N(1))\le\ln M+O(\ln(T/\delta))$. The $Z$ term costs $O(T(1+(H+E)/\delta))$ by (7). For each $i\in I$, the boundary modulus of the original factor is $b_i|1-\bar a_i\zeta|$. The positive part of the log change to $|1-e^{-s_i}\bar a_i\zeta|$ has integral at most $s_i/2$. Indeed the log change without $b_i$ has mean zero and is at least $-s_i/2$ by $`|1-rv|\ge\sqrt r\,|1-v|`$ for $|v|\le1$. Therefore the last weighted integral is at most $T\sum_{i\in I}s_i\le T(L+hD/d)$. Together with (9) and $hD/d\ll h^2/(d\delta)$ this proves (4).

The remaining issue in (2) is whether a choice with bounded cost exists for every winning factor. The estimates force simultaneous crowding for all the tests on a hypothetical slow sequence. They do not exclude that sequence.
