# The cost of close pairs in the degree bound

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit,
with roots $`\alpha_i`$ and degree $d$. Set

~~~math
 H=\ln M(P),\qquad Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad
 D=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|.
~~~

We take $H\to0$. The results allow roots whose ratios are roots of unity.
Let $`\theta_{ij}`$ denote the shorter angular distance between the
arguments of $`\alpha_i,\alpha_j`$, in radians. We use

~~~math
 \begin{aligned}
 \Delta(z,y)&=\frac{|z-y|}{\max(1,|z|)\max(1,|y|)},\qquad
 \Delta_{ij}=\Delta(\alpha_i,\alpha_j),
 \\ N_i(\rho)&=\#\{j\ne i:d\min(\theta_{ij},\Delta_{ij})\le\rho\}.
 \end{aligned}
~~~

In particular the counts include every angular neighbor within
$\rho/d$, regardless of its distance from the unit circle.

## Two exclusions

**At the leading coefficient.** If $D/(ZL)\to1$, then for every fixed
$\delta>0$,

~~~math
                \sum_i N_i(Z^{-\delta})=o(dZ).                     \tag{1}
~~~

In fact, for $b=D/(ZL)$ bounded we prove

~~~math
 \boxed{\displaystyle
  D\ge (b^{-1/2}-o(1))ZL+
       \frac1d\sum_{i\ne j}\ln_+\frac1{\min(d\Delta_{ij},d\theta_{ij}+H)} .} \tag{2}
~~~

The sum is ordered and $`\ln_+ x=\max(0,\ln x)`$. For example, if the
count in (1) is at least $\eta dZ$, then $b\ge b^{-1/2}+\min(\delta,3)\eta-o(1)$.
If $`b_0`$ is the positive solution of $`b_0=b_0^{-1/2}+\min(\delta,3)\eta`$, this
raises the lower bound for $H(\ln d/\ln\ln d)^3$ to
$`9b_0^3/4-o(1)`$. Indeed $`\ln d\ge D\ge (b_0-o(1))ZL`$, also if
$b$ tends to infinity, and $t/\ln t$ increases for large $t$.

**At the next term.** Put

~~~math
 D_0=Z\left[L+\tfrac12\ln L+\tfrac12\ln(4/3)-25/36\right].
~~~

If $`D\le D_0+o(Z)`$, then

~~~math
 \boxed{\begin{aligned}
   \limsup\frac1{dZ}\sum_i N_i(\rho)&\le\frac{\rho}{\ln5}
                                     &&(\rho>0\text{ fixed}),
   \\ \frac1{dZ}\sum_i\sup_{\rho\ge0}
       \left[N_i(\rho)-c Z\rho\right]&\longrightarrow0
                     &&\left(c>\frac{\sqrt2}{2\ln3}\right).
 \end{aligned}}                                                     \tag{3}
~~~

The second estimate lets every root choose its own radius. In
particular the number of ordered pairs at angular distance $o(1/d)$ is
$o(dZ)$ for any prescribed vanishing factor. The hypotheses in (1)
and (3) can use $\ln d$ in place of $D$ since $D\le\ln d$ and the
proof below gives $`D\ge D_0-o(Z)`$.

For actual arguments on the circle, (1) excludes a fixed positive
fraction of the roots each having $\gg Z$ neighbors within
$1/(dZ^\delta)$ turns, and (3) excludes the same pattern at any
width $o(1/d)$. These are restrictions on the
[cluster alternative](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#clustering-well-above-the-equality-value)
at small $D$. They leave open larger values of $D$.

## A separate damping at every root

Write $`D(F)=\ln\deg F-\ln|\mathop{\mathrm{disc}}F|/\deg F`$ for a
squarefree monic polynomial. Take $`B_1=P`$, $`h_1=1`$. For any finite
set of primes $q$ use monic squarefree integer polynomials $`B_q`$ with

~~~math
 \deg B_q=d h_q,\quad \ln M(B_q)=q h_q H,\quad
 D(B_q)\le D+1,\qquad |\mathop{\mathrm{Res}}(P,B_q)|\ge q^{d h_q}.
~~~

The lists are pairwise disjoint. If all chosen prime exponents
preserve the degree, take the roots $`\alpha_i^q`$ and
$`h_q=1`$. In general write $P(X)=A(X^e)$ with $e$ maximal and use the
[tests (6) over the rationals](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md#a-polynomial-for-every-unramified-prime)
for $A$, composing each test with $X^e$. Indeed pure substitution
preserves log measure and the discriminant defect by the derivative
product, and raises the absolute resultant of two polynomials to the
$`e`$th power. Disjointness and squarefreeness persist since the original
lists are disjoint and have no zero root.

Use real weights $`u_1=1`$, $`u_q\ge0`$. In sums over $m$ include index
one and all chosen primes, and reserve $q$ for primes. Put

~~~math
 W=\sum_m u_m,\qquad U=\sum_m m u_m,\qquad
 S=\sum_m u_m^2,\qquad S'=\sum_m u_m^2/h_m.
~~~

Give each root $z$ of $`B_m`$ weight $`\lambda_z=u_m/h_m`$ and its own
parameter $`t_z>0`$. Write $`x_z=z/\max(1,|z|)^2`$.
The basic inequality is

~~~math
 \begin{aligned}
 S'D\ \ge\ &
  2\sum_q u_q\ln q-2HWU
     +\sum_{q}\frac{u_q^2}{h_q}(\ln h_q-1)
     +\frac1d\sum_z\lambda_z^2\ln t_z
     -\frac W{2d}\sum_z\lambda_z t_z
 \\ &+\frac1{2d}\sum_{z\ne y}\lambda_z\lambda_y
        \ln\left(1+\frac{(t_z+t_y)^2}{4d^2\Delta(z,y)^2}\right).
 \end{aligned}                                                      \tag{4}
~~~

In the degree-preserving case the $-1$ in the term with $`\ln h_q`$
may be omitted since each power order is contained in the original
order and has the same rank.

To prove (4) start from

~~~math
  0\le\frac1d\sum_{j\ge1}\frac1j
       \left|\sum_z\lambda_z e^{-jt_z/(2d)}x_z^j\right|^2
     =-\frac1d\sum_{z,y}\lambda_z\lambda_y
       \ln|1-e^{-(t_z+t_y)/(2d)}\overline{x_z}x_y| .
~~~

The series converges absolutely. The diagonal logarithm with its
minus sign is at most $`\ln d-\ln t_z+t_z/(2d)`$ by
$1-e^{-v}\ge v e^{-v/2}$. For different roots put
$`v=(t_z+t_y)/(2d)`$ and $`w=\overline{x_z}x_y`$. Then

~~~math
 \begin{aligned}
 |1-e^{-v}w|^2
 &=e^{-v}|1-w|^2+(1-e^{-v})(1-e^{-v}|w|^2)
 \\ &\ge e^{-v}\left(\Delta(z,y)^2+v^2\right).
 \end{aligned}
~~~

Here $`|1-w|\ge\Delta(z,y)`$ follows by folding the two roots.
There is equality in this last comparison on opposite sides of
the circle. On the same side use the disk identity
$`|1-\bar a b|^2-|a-b|^2=(1-|a|^2)(1-|b|^2)`$.

Thus all linear errors $v/2$, including those on the diagonal, sum
to $`W\sum_z\lambda_z t_z/(2d)`$. Replacing $-\ln\Delta$ off the
diagonal by $`-\ln|z-y|`$ costs at most $2HWU$ since
$`\sum_z\lambda_z=d W`$ and $`\sum_z\lambda_z\ln_+|z|=H U`$.
The same-list logarithms of distances give the discriminants.
Combining them with the diagonal $\ln d$ terms gives

~~~math
             \sum_m\frac{u_m^2}{h_m}\left(D(B_m)-\ln h_m\right).
~~~

Different lists give resultants. Retain the stated lower bound
against $P$ and use integrality and disjointness for the rest.
Rearrangement gives (4).

## A local bound simultaneous over powers

The two-variable gain in (4) can be shared between its endpoints.
For $x\ge0$ put

~~~math
    f(x)=\min\{\ln(1+x^2),\tfrac12\ln(1+4x^2)\}.
~~~

Then $`f(x)\ge\ln_+(2x)`$ for $x>0$, and

~~~math
                  \ln(1+(x+y)^2)\ge f(x)+f(y)
                                 \quad(x,y\ge0).                    \tag{5}
~~~

For $x,y\le\sqrt2$ use $xy\le2$. For $x,y\ge\sqrt2$ use concavity
of $\ln(1+4x^2)$ there. If $x\ge\sqrt2$ and $0\le y\le\sqrt2$,
the derivative in $y$ of $\ln(1+(x+y)^2)-\ln(1+y^2)$ has the sign of
$1-y(x+y)$. The minimum of the difference is at an endpoint, and the inequalities at
zero and $\sqrt2$ follow respectively from the definition and the
concavity case.

For each root in the combined list define

~~~math
 G_z=\sup_{s\ge0}\left[
     \sum_{y\ne z}\lambda_y f\left(\frac{s}{2d\Delta(z,y)}\right)
                     -\frac W2 s\right] \ge0 .
~~~

The supremum is attained since the loss is linear and the sum grows
at most logarithmically. When $H$ is small, $D>0$ by the
[original discriminant bound (1)](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md).
For any $`0<\epsilon\le1`$, (4) implies

~~~math
 \boxed{\displaystyle
 SD\ge 2\sum_q u_q\ln q-2HWU
       +\frac1d\sum_z\lambda_z G_z
       - S(1+\ln(1/\epsilon))-\frac{W^2\epsilon}{2}.}                \tag{6}
~~~

Indeed choose each maximizing $s$ and replace it by
$`t_z=\max(s,\epsilon)`$. Apply (5) to the last sum in (4).
The gains only increase, and the extra linear cost is at most
$W^2\epsilon/2$. Use $S'\le S$.

## From distances to angles

Set $`a_i=|\ln|\alpha_i||`$. We have $`\sum_i a_i=2H`$ and

~~~math
                         \Delta_{ij}\le\theta_{ij}+a_i+a_j .
~~~

Indeed use the path from each root to its unit direction and the
shorter circular arc, dividing by the normalizing product in $\Delta$.
Each radial part costs at most $`1-e^{-a_i}\le a_i`$.

In (4) use $`t_z=Z^{-3}`$ on the prime lists. On the original roots
choose

~~~math
          t_{\alpha_i}=1+2d a_i/H .
~~~

The arithmetic mean of these parameters is five. For every distinct
pair in the original list,

~~~math
    \frac{t_{\alpha_i}+t_{\alpha_j}}{2d\Delta_{ij}}
         \ge\frac1{\min(d\Delta_{ij},d\theta_{ij}+H)} .
~~~

Indeed $`(1+d(a_i+a_j)/H)(d\theta_{ij}+H)\ge d\Delta_{ij}`$.
This avoids any loss of pairs involving roots far from the circle.

## Optimizing the leading term

Apply (4) with these parameters. Its final term dominates the
ordered sum in (2), including the factor $1/d$. The linear cost
is at most $5W/2+W^2 Z^{-3}/2$. The logarithms of the parameters
cost at most $3LS$. Replace $S'$ on the left by $S$ and take

~~~math
        u_q=\frac{v}{Z}\left(1-\frac q{cZ^2 L}\right)_+
~~~

with fixed $c,v>0$. By the
[prime sums in the two-width calculation](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#arithmetic-input-at-two-widths),

~~~math
 \begin{aligned}
  W&\sim vcZ/4,& U&\sim vc^2 Z^3 L/12,
  \\ S-1&\sim v^2 c/6,& \sum_q u_q\ln q&\sim vc ZL/2 .
 \end{aligned}
~~~

Move $(S-1)D$ to the right in (4). Besides the ordered sum, the
resulting right side divided by $ZL$ is at least

~~~math
               vc-v^2\left(\frac{cb}{6}+\frac{3c^3}{32}\right)-o(1).
~~~

The earlier original discriminant bound keeps $b$ away from zero.
On any subsequence where $b$ has a finite limit, choose $c=4\sqrt b/3$
and $v=3/(2b)$ using the limiting value. The displayed expression
tends to $1/\sqrt b$, proving (2). Every pair in (1) contributes
at least $\min(\delta,3)L-O(1)$ before division by $d$.
This proves (1).

## The cost at the next term

Use the moving weights $`u_q`$ of the
[prime calculation (7)](the-next-term-in-the-prime-cycle-growth-bound.md#from-prime-weights-to-the-implicit-bound).
To keep the normalizations distinct, put $a=\sqrt{3/2}$ and
$Z'=Z/a$, the quantity called $Z$ at that link. Let $R$ be the
large solution of $e^R=(Z')^2R$ and let $`C_*`$ be the
[solution in (3)](the-next-term-in-the-prime-cycle-growth-bound.md#a-lower-bound-given-by-four-scalar-equations).
Then for an absolute $`c_1>0`$,

~~~math
 \begin{aligned}
 W&\sim Z/2,\quad S\to3/2,
 \\ \frac{2\sum_q u_q\ln q-2HWU}{S}
       &=D_*+O(ZL e^{-c_1\sqrt L}),\qquad
 D_*=Z'R C_*(1/R)=D_0+o(Z).
 \end{aligned}                                                      \tag{7}
~~~

Indeed the limiting weight profile there is $`a(1-x)_+`$, with integral
$a/2$ and squared integral $a^2/3=1/2$. The quotient follows from
the variational identity (5) and the sums (7) at that link. Finally

~~~math
 R=2L+\ln L+\ln(4/3)+o(1),\qquad
 C_*(1/R)=\frac a2\left(1-\frac{25}{18R}+O(R^{-2})\right)
~~~

by the defining equation and the
[expansion (8)–(10)](the-next-term-in-the-prime-cycle-growth-bound.md#computing-the-corrections).
In particular (6) with $\epsilon=Z^{-3}$ gives

~~~math
 \boxed{\displaystyle D\ge D_* + \frac1{d S}\sum_z\lambda_z G_z
                              -O(ZL e^{-c_1\sqrt L}).}               \tag{8}
~~~

This includes the gains at every prime list as well as between
different lists. For example, let $`N_z^\lambda(\rho)`$ be the total
weight of all $y\ne z$ with $d\Delta(z,y)\le\rho$. Taking
$s=2\sqrt2\rho$ and $f(\sqrt2)=\ln3$ gives

~~~math
      G_z\ge\sup_{\rho\ge0}
            \big[(\ln3)N_z^\lambda(\rho)-\sqrt2 W\rho\big].
~~~

Under $`D\le D_0+o(Z)`$ the weighted sum of these nonnegative
suprema, divided by total weight $dW$, tends to zero.

### Allowing a different angular radius at every root

Assume $`D\le D_0+o(Z)`$. In (4) set $`t_z=Z^{-3}`$ on the prime lists
and use arbitrary $`t_{\alpha_i}\ge Z^{-3}`$ on the original list.
Write $`t_i=t_{\alpha_i}`$ and $`\bar t=d^{-1}\sum_i t_i`$. By (7),
uniformly over all these choices,

~~~math
    \frac1{2d}\sum_{i\ne j}\ln\left(
            1+\frac{(t_i+t_j)^2}{4d^2\Delta_{ij}^2}\right)
                \le \frac W2 \bar t + o(Z).                          \tag{9}
~~~

Indeed the omitted logarithms of the parameters cost $O(L)$ at
most, and the linear cost outside this list is $O(W^2 Z^{-3})$.

For fixed $\rho>0$ take $`t_i=2\rho+4d a_i`$. Every counted ordered
pair has $`(t_i+t_j)/(2d\Delta_{ij})\ge2`$ by the angular comparison
above, and $\bar t=2\rho+8H$. Thus (9) gives the first part of (3).
One may replace $2$ in this choice by any $v>0$, scaling the
coefficient $4$ to $2v$. The resulting bound is
$\rho v/(2\ln(1+v^2))$.

For arbitrary radii $`\rho_i\ge0`$ take

~~~math
              t_i=Z^{-3}+2\sqrt2(\rho_i+2d a_i).
~~~

An unordered pair counted from one endpoint has
$`(t_i+t_j)/(2d\Delta_{ij})\ge\sqrt2`$. If counted from both endpoints
the ratio is at least $2\sqrt2$. In fact a selected radius is at least
$`d\Delta_{ij}-d(a_i+a_j)`$, and all radii are nonnegative. Thus the
logarithm for an unordered pair pays at least $\ln3$ per selection
since $\ln9=2\ln3$. As $`\bar t=2\sqrt2\sum_i\rho_i/d+O(H+Z^{-3})`$,
(9) yields

~~~math
          \frac1d\sum_i\big[(\ln3)N_i(\rho_i)-\sqrt2 W\rho_i\big]
                                                       \le o(Z).
~~~

The radii may be optimized independently since the error is uniform.
Use $W/Z\to1/2$ to obtain the second part of (3).

## Each harmonic peak must spread over many indices

There is a further restriction on the
[limiting harmonic pattern (2)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#the-lower-bound).
It does not assume an upper bound on $D$. Write
$`s_n=\sum_i x_{\alpha_i}^n`$ and $J=\lfloor e^{ZL/4}\rfloor$.
Uniformly for **every** integer $m\ge1$,

~~~math
 \boxed{\displaystyle
     \sum_{j=1}^J\frac{|s_{mj}|^2}{d^2 j}
                  \le(2+o(1))\frac{mH}{d}+e^{-ZL/2}.}                \tag{10}
~~~

To see this, let $`P_m`$ be the minimal polynomial of $`\alpha_1^m`$,
$`d_m=\deg P_m`$ and $`H_m=\ln M(P_m)`$. Partition the original roots
into classes having torsion quotient. The products over classes form
one Galois orbit of nontorsion units and different products have
nontorsion quotient. Indeed the classes have equal size and a product
is the corresponding power of any member times a root of unity.
The polynomial of these products has log measure $H$, since the
moduli agree within classes. Thus the number of classes is at least
$\exp((1-o(1))ZL)$ by (7)–(8) applied to that polynomial. Distinct
classes cannot merge under powering, so this also bounds $`d_m`$ below,
uniformly in $m$.

Each powered root occurs $`d/d_m`$ times, giving $`H_m/d_m=mH/d`$ and
$`s_j(P_m)/d_m=s_{mj}/d`$. Apply the series calculation in the proof
of (4) to the single polynomial $`P_m`$ with parameters all one,
retaining the series and dropping the distance gain. After division
by $`d_m`$ it gives

~~~math
      \sum_{j\ge1}e^{-j/d_m}\frac{|s_{mj}|^2}{d^2j}
             \le\frac{\ln d_m+1/2}{d_m}+\frac{2mH}{d}.
~~~

Multiplying by $`e^{J/d_m}=1+o(1)`$ proves (10).

For the harmonic pattern let $K=\lfloor d/(\gamma Z)\rfloor$ with
$\gamma$ as in the linked result. Fix a positive integer $r$.
If a set $I$ of indices $m=(r+o(1))K$ carries
$`\sum_{m\in I}|s_m|^2/d^2=1-o(1)`$, then

~~~math
                    |I|\ge\left(\frac{2\gamma}{9r}-o(1)\right)Z^4 .
~~~

Indeed the first term of (10) bounds each summand by
$(9r/(2\gamma)+o(1))Z^{-4}$. Under the harmonic limit such windows
exist by taking their relative widths to zero sufficiently slowly.
No bounded list of traces can supply even one limiting atom.

There is also a spatial consequence. For any $m\asymp d/Z$, multiply
the actual root arguments in turns by $m$ and reduce modulo one.
The discrepancy on all circular arcs is $O(Z^{-2}\sqrt L)$.
To prove this, let $`\mu_m`$ denote their empirical probability.
Its normalized Fourier coefficient at $j$ differs from $`s_{mj}/d`$
by at most $2jmH/d$, using $1-e^{-t}\le t$ on each radius.

Take $M=\lfloor Z^2\rfloor$. Enlarge a test arc by $1/M$ on
each side and convolve its indicator twice with the uniform
probability on $[-1/(2M),1/(2M)]$. The result majorizes the
indicator of the original arc. Its constant coefficient is at most
the original length plus $2/M$, and its other coefficients have
absolute value $`O(b_j)`$ with $`b_j=\min(1/j,M^2/j^3)`$ for positive
$j$ and the same bound at $-j$, by integrating the exponentials.
The nonconstant terms cost

~~~math
 \begin{aligned}
   \sum_{j\ge1} b_j|\widehat\mu_m(j)|
   &\le \sqrt{\sum_{j\le J} j b_j^2}
           \sqrt{\sum_{j\le J}\frac{|s_{mj}|^2}{d^2j}}
       +\frac{2mH}d\sum_{j\le J}j b_j+\sum_{j>J} b_j
   \\ &\ll Z^{-2}\sqrt{\ln M}+MmH/d+M^2/J^2
     \ll Z^{-2}\sqrt L
 \end{aligned}
~~~

by (10). Applying the upper estimate also to the complementary arc
gives the discrepancy bound. In particular, even
if the roots cluster sharply in individual cells of the $K$-grid,
their positions modulo the cell width must be equidistributed.
This allows different cells to have different offsets. It does not
exclude the harmonic pattern at arbitrary $D$.
