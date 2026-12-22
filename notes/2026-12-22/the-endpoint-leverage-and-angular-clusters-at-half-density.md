# The endpoint leverage and angular clusters at half density

Let $p$ be an $n$-bit prime and $x$ a multiplier of order at least
$n$ in $`\mathbb F_p^\times`$. Let
$`\delta=d_{\lfloor n/2\rfloor}`$ be the [mean unmatched fraction at step
one](matching-at-half-the-positions-and-the-entropy-of-210-roots.md#a-single-test-with-no-sampling-parameter).
Thus we choose a uniform set of $\lfloor n/2\rfloor$ positions among
$1,\ldots,n-1$ and measure the total variation distance of the fair
subset sum on that set from its translate by one. Assume $n\to\infty$ and $\delta\to0$.

## The finite determinant

There is a monic $G\in\mathbb Z[X]$ with $`|G(0)|=1`$, having a
nontorsion factor through $x$ modulo $p$. We can take the **whole**
polynomial in the consecutive-width argument of the
[small deficit lift](a-lower-bound-for-every-small-endpoint-deficit.md#extending-the-observation-until-a-lift-is-accurate),
before passing to an irreducible factor. Write $d=\deg G$,
$H=\ln M(G)$ and $`u_j=\ln|\alpha_j|`$ for the roots of $G$ counted with
multiplicity. For $l\ge d$ let $`V_l`$ consist of the first $l$ power
columns in the basis $1,X,\ldots,X^{d-1}$ modulo $G$, and set

~~~math
                         D_l=\tfrac12\ln\det(V_l V_l^{\mathsf T}).
~~~

There is an integer $m=(1+o(1))n$, $m\ge n$, such that

~~~math
 \boxed{\displaystyle
   \left(\frac\pi8+o(1)\right)\delta^2
       \ \ge\ D_m-D_{m-1}
       \ \ge\ H+\frac1{2m}\sum_{j=1}^d
                              \ln(1+e^{-2m|u_j|}) .}                 \tag{1}
~~~

In particular

~~~math
             \boxed{\displaystyle
                d\le\left(\frac{\pi}{4\ln2}+o(1)\right)n\delta^2 .}  \tag{2}
~~~

The two terms on the right of (1) are important together. If $`h_n`$
is the least positive log Mahler measure of a unit of degree at most
$n$ and $`\delta\sim\sqrt{8h_n/\pi}`$, then $`H\sim h_n`$ and
$`d=o(nh_n)`$. In that case $G$ has just one nontorsion irreducible
factor, with multiplicity one.

We also give an angular restriction at the same scale. Divide the
circle into $n$ equal half-open arcs in any rotation. Write $`t_j`$ for
the numbers of arguments in them, and $`t'_j`$ for the counts restricted
to roots with $`|\ln|\alpha||\le 1/n`$. Then

~~~math
 \boxed{\displaystyle
  \sum_j t_j^2\ll n\delta^2,\qquad
  \sum_j (t'_j)^2\ll n(D_m-D_{m-1}-H).}                               \tag{3}
~~~

Thus near the preceding sharp constant the second sum is $`o(nh_n)`$.
All comparisons include multiplicities, even for repeated cyclotomic
factors.

### The lift and the interval of comparison

The [half-density theorem (1)](matching-at-half-the-positions-and-the-entropy-of-210-roots.md#a-single-test-with-no-sampling-parameter)
gives $`\mathop{\mathrm{ord}}_p(x)/n\to\infty`$ and
$\delta\gg(\ln\ln n/\ln n)^{3/2}$. Take

~~~math
   w=\lfloor n/\sqrt\delta\rfloor,\qquad
   v=\delta^{1/16},\qquad L=\ln(1/\delta).
~~~

In the notation of [the small deficit proof through (5)](a-lower-bound-for-every-small-endpoint-deficit.md#extending-the-observation-until-a-lift-is-accurate),
take its fixed sampling slack, for instance $1/10$. At width $w$ the
minimum $B$ of log determinant plus $v$ times codimension for prime
relations satisfies $B\le (0.55+o(1))\ln p$. Its greatest-rank
minimizer has codimension $1\le b\ll n/L$, and
$U=(\ln p-B)/(4b)\gg L$. The same proof shows that $w$ is
strictly smaller than the order of $x$.

Use the [equal codimensions in the proof of (12)–(13)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field)
at threshold $U$. At a width in $[w,w+b)$ the saturated minimizing
lattice consists of the fitting shifts of a primitive polynomial $G$
of degree $d\le b$ with $G(x)=0\bmod p$. The whole minimizer at width
$w$ and threshold $U$ is divisible by $G$, as is the minimizer at $v$.
In particular both end coefficients of $G$ are nonzero. The
orthogonalization and Jensen argument there applies to this entire
primitive divisor. Each successive residual of a basis in increasing
top positions has norm at least $M(G)$, by Gauss's lemma on the
leading coefficient before orthogonalization. Thus
$(w-b)H\le B-bv\le(w-b)v$. For small $\delta$ this gives $`H<\ln2`$,
so the end coefficients have modulus one. The same lifting lemma gives
a nontorsion factor vanishing at $x$. In particular $d=o(n)$ and
$`H\ge h_n`$.

For any mask in $[0,w)$, the entropy in nats of the fair binary sum
modulo $G$ differs from its entropy at $x$ by at most

~~~math
                          O(w\exp(-c e^{2U})).                       \tag{4}
~~~

Indeed the projection in the
[entropy loss estimate (6)](a-lower-bound-for-every-small-endpoint-deficit.md#entropy-lost-in-reduction)
determines the remainder modulo $G$, since the minimizing span consists
of multiples of $G$. The remainder in turn determines the prime sum,
so the same bound on the loss applies. This is why all the roots of
$G$ can be kept.

Now sample each position independently at density
$z=1/2+n^{-1/4}$. At width $l$ write $`I_l^*,I_l^p`$ for information
in nats about a forced fair bit at zero when the other $l-1$ sites
are sampled and the mask known, for readings modulo $G$ and at the
prime. Multiplication by $X$ is invertible modulo $G$. Hence in both
readings the increment of masked entropy in the length is $z$ times
this information. Each difference $`I_l^*-I_l^p`$ is nonnegative by data
processing. Summing and using (4) gives

~~~math
              z\sum_{l=n}^w (I_l^*-I_l^p)\ll w\exp(-c e^{2U}).
~~~

Let $`a_l^*,a_l^p`$ be the respective mean unmatched fractions. As in
[the same entropy argument](a-lower-bound-for-every-small-endpoint-deficit.md#entropy-lost-in-reduction),
conditional Pinsker gives $`a_l^*\le a_l^p+\sqrt{2(I_l^*-I_l^p)}`$.
Both fractions are nonincreasing in $l$ since extension adds independent
noise. On the first $n-1$ unforced sites the binomial count is at
least $\lfloor n/2\rfloor$ except with probability $e^{-\Omega(\sqrt n)}$.
Thus $`a_l^p\le\delta+e^{-\Omega(\sqrt n)}`$ for all $l\ge n$.

Put $h=\lceil n/\sqrt L\rceil$, and let $m=n+3h$. Averaging over
$`n\le l<n+h`$ and using monotonicity gives

~~~math
  a_m^*\le a_{n+h}^*\le \delta+e^{-\Omega(\sqrt n)}
                  +O\left(\sqrt{(w/h)\exp(-c e^{2U})}\right)
                 \le (1+o(1))\delta.               \tag{5}
~~~

Here $w/h\ll\sqrt{L/\delta}$, $U\gg L$ and $`m<w`$ eventually.

### The best linear observation at finite length

Let $`\Pi_l`$ be orthogonal projection onto the real row space of $`V_l`$.
Write $`\rho_l=(\Pi_l)_{00}`$. The determinant lemma on removing column
zero gives

~~~math
                 \rho_l=1-\exp(-2(D_l-D_{l-1}))\qquad(l>d).
~~~

Indeed the other columns form a translate of $`V_{l-1}`$ by multiplication
by $X$, with determinant of modulus one on the underlying space. Also
$`\rho_l`$ is nonincreasing with $l$, since it is the maximum of
$`|u_0|^2/\|u\|^2`$ over nonzero rows in the span and restricting to
a shorter length only reduces the denominator when $`u_0\ne0`$.
Thus the increments of $`D_l`$ are nonincreasing.

At each width use the weights $`c_i=(\Pi_l)_{i0}/\rho_l`$. We have
$`c_0=1`$ and $`\sum_i c_i^2=1/\rho_l`$. With independent fair signs $`X_i`$
and mask indicators $`B_i`$, the noise

~~~math
                         Z_l=\sum_{i=1}^{l-1} B_i c_i X_i
~~~

is a real linear observation of the centered remainder after multiplying
by two, given the mask. Translation of the remainder by one changes
the observation by two. For every positive integer $a$ this implies

~~~math
              a\,a_l^*\ge\Pr(-a\lt Z_l\le a),\qquad
              \mathop{\mathrm{Var}}(Z_l)=z(1/\rho_l-1).                \tag{6}
~~~

Indeed apply the triangle inequality to translation by $a$, test a
half-line and average. Taking $`a=\lceil 2\sqrt{z/\rho_l}\rceil`$ in
(6) and using Chebyshev and (5) proves
$`\rho_{n+h}=O(\delta^2)`$.

We need all the diagonal entries of $`\Pi_m`$ to tend uniformly to zero.
For any site inside an interval of length $l\le m$, its diagonal entry
is bounded above by that at its offset in $`\Pi_l`$. This follows by
restricting to that interval in the same variational formula, since
any consecutive list of columns differs from the initial one by an
invertible linear map. Both endpoints in $`\Pi_l`$ have diagonal entry
$`\rho_l`$ by the determinant formula. Thus every site within $h$ steps
of either end at width $m$ has diagonal entry $O(\delta^2)$ by
placing a window of length $n+h$ with that site at an endpoint.
For any other site, restricting to $h$ consecutive positions places
it at every offset. Averaging over the $h$ restrictions bounds its
entry by $d/h\ll1/\sqrt L$. In particular

~~~math
              \max_i c_i^2\rho_m\le\max_i(\Pi_m)_{ii}=o(1)
~~~

by Cauchy–Schwarz. Consequently $`Z_m/\sqrt{z/\rho_m}`$ converges in law
to a standard normal by the bounded triangular array central limit
theorem. For any fixed $t>0$ use
$`a=\lfloor t\sqrt{z/\rho_m}\rfloor`$ in (6). With $\Phi$ the standard
normal distribution function this yields

~~~math
             \liminf a_m^*\sqrt{z/\rho_m}\ge(2\Phi(t)-1)/t .
~~~

Let $t$ decrease to zero. By (5) and $z\to1/2$ we obtain
$`\rho_m\le(\pi/4+o(1))\delta^2`$. This proves the upper bound in (1).

### Radial costs in the second block

Let $Q$ be multiplication by $X$ and $`A=V_m V_m^{\mathsf T}`$.
The next $m$ columns have covariance matrix $Q^m A(Q^m)^{\mathsf T}$.
Put $B=A^{-1/2}Q^m A^{1/2}$. By concavity,

~~~math
  m(D_m-D_{m-1})\ge D_{2m}-D_m
      =\tfrac12\ln\det(I+BB^*)\ge
           \tfrac12\sum_{j=1}^d\ln(1+e^{2m u_j}).
~~~

For the last inequality put $B$ in complex upper triangular form
unitarily. The determinant is the sum of the squared moduli of all
minors, including the empty minor. Retaining just the principal ones
gives the product over the diagonal entries, which are the eigenvalues
$`\alpha_j^m`$. This also works for repeated roots. Extracting the
positive logs proves (1). Alternatively, since $`\sum_j u_j=0`$, the
last expression is

~~~math
           \frac d2\ln2+\frac12\sum_j\ln\cosh(m u_j).
~~~

This proves (2). In the stated sharp case the sum of
$`\ln(1+e^{-2m|u_j|})`$ is $`o(nh_n)`$. If $d$ were at least a fixed
positive multiple of $`nh_n`$, the mean of $`m|u_j|`$ would be bounded,
since $`\sum_j |u_j|=2H`$. Jensen would give a positive lower bound on the
mean of the logarithmic terms, a contradiction. Each nontorsion factor
costs at least $`h_n`$, proving uniqueness with multiplicity.

### Counting roots near a short arc

Write $`\Delta=D_m-D_{m-1}`$. Take the polynomial $F$ of degree less
than $m$ whose coefficient vector is

~~~math
                       \frac{(I-\Pi_m)e_0}{1-\rho_m}.
~~~

It is divisible by $G$ over the reals, has constant term one, and
by Parseval its squared circle norm is $`1/(1-\rho_m)=e^{2\Delta}`$.
Since $`|G(0)|=1`$, the quotient has Mahler measure at least one.
Use $`F_0=e^{-H}F`$. The circle mean of $`\ln|F_0|`$ is nonnegative,
and with probability measure $d\theta/(2\pi)$ on the circle,

~~~math
 E=\int \big(|F_0|^2-1-2\ln|F_0|\big)
                  \le e^{2(\Delta-H)}-1\ll\Delta-H.                 \tag{7}
~~~

Put $`g=(\ln|F_0|)_+`$ and $`f=(-\ln|F_0|)_+`$. The integrand in (7) is
nonnegative, dominates $2g^2$ and for every fixed $\eta>0$ dominates
a positive constant times $`f\,\mathbf 1_{f\ge\eta}`$.

Let $Mg$ denote the supremum of averages of $g$ over arcs centered at
the given point, including the full circle. Then $\int(Mg)^2\ll E$.
Indeed, if $Mg>t$ then $`M(g\mathbf 1_{g>t/2})>t/2`$. Cover any
compact subset of the latter level set by finitely many witnessing arcs
and select successively longest disjoint ones, discarding intersecting
arcs after each selection. The threefold enlargements cover the compact
set, so its measure is $`\ll t^{-1}\int_{g>t/2}g`$. Integrating the
level bound against $`2t\,dt`$ gives the assertion.

For $`0<a\le1/20`$ let $N(\theta,a)$ count the roots of $G$ in the
closed disk of radius $a$ centered at $`z_0=e^{i\theta}`$. We claim
there is an absolute constant $`C_0`$ and a single nonnegative function
$R$ such that, almost everywhere simultaneously in $a$,

~~~math
          N(\theta,a)\le C_0ma+R(\theta),\qquad
                         \int R\ll E .                              \tag{8}
~~~

First use Jensen's formula centered at $`z_0`$, omitting the finitely
many centers where $`F_0(z_0)=0`$. Each root counted contributes at
least $\ln2$ for radii between $2a$ and $3a$. Averaging the formula
with area weight over this annulus gives

~~~math
              N(\theta,a)\ln2\le f(\theta)+3ma+C Mg(\theta).         \tag{9}
~~~

Here are details of the area estimate. Inside the unit disk the log
modulus of $`F_0`$ is bounded above by the Poisson extension of $g$.
Outside, apply the same fact to
$`z^{m-1}\overline{F_0(1/\bar z)}`$ at the reflected point. The extra
term is at most $m\ln(1+3a)\le3ma$. For the nonnegative Poisson terms
enlarge the region of integration to the disk of radius $3a$ about
$`z_0`$. In polar coordinates we have $`|r-1|\le3a`$ and angular distance
from $\theta$ at most $Ca$ for an absolute $C$. For each radius
different from one, the Poisson kernel has parameter $\min(r,1/r)$.
Integrate first over the angles within $Ca$ of $\theta$. Boundary
data within $2Ca$ of $\theta$ contribute $O(a Mg(\theta))$, since
the kernel has mass one. For data at distances in
$[2^j Ca,2^{j+1}Ca)$ with $j\ge1$, the kernel is
$O(a/(2^j a)^2)$ and the integral of the boundary data is
$O(2^j a Mg(\theta))$. The contribution after angular integration is
$O(a2^{-j}Mg(\theta))$. Sum in $j$, integrate in $r$ and divide by
the annulus area to obtain (9).

Choose $`C_0`$ large enough that $`N>C_0ma`$ implies
$f+C Mg\ge(\ln2)N/2$. Since $N$ is then at least one, it is bounded
by a constant times

~~~math
          f\mathbf 1_{f\ge(\ln2)/4}+(Mg)^2 .
~~~

This multiple works as $R$, by (7) and the maximal function bound.
The same function works at every radius, proving (8).

### From the local count to the squared counts

Consider any subcollection of the roots, with counts $`c_j`$ in the
$n$ arcs. Suppose each retained root in arc $j$ satisfies

~~~math
                      |u|\le 1/n+\epsilon c_j/n
~~~

where $u$ is its log modulus. We prove that for suitable absolute
$`A_0`$ large and $\epsilon>0$ small,

~~~math
                       \sum_{j:c_j\ge A_0}c_j^2\ll nE.               \tag{10}
~~~

Make a tree of consecutive arcs by repeatedly splitting an interval
into two halves rounded down and up, stopping at individual arcs.
Write $`|I|`$ for the number of arcs in a node $I$, and $c(I)$ for
the total retained count in it. Select the maximal nodes with
$`c(I)\ge A_0|I|`$. The root of the tree fails this test since $d=o(n)$.
The selected nodes are disjoint and cover the arcs with $`c_j\ge A_0`$.
Each has $`c(I)<3A_0|I|`$ by its parent's failure.

For any angle in a selected node, every retained root in the node
lies within distance

~~~math
                        a=(10|I|+2\epsilon c(I))/n
~~~

of the corresponding point of the circle. Indeed the angular
separation is at most $`2\pi |I|/n`$ and $`|e^u-1|\le2|u|`$ for our
roots. This $a$ is uniformly $o(1)$ since $`|I|\le c(I)/A_0\le d/A_0`$.
Choose $`A_0`$ sufficiently large and $\epsilon$ sufficiently small
that $`C_0ma\le c(I)/2`$ whenever $m\le2n$. By (8) we have
$R\ge c(I)/2$ almost everywhere in the node. Its integral there is
at least $`c(I)^2/(6A_0 n)`$. Summing over the selected nodes proves
(10) since $`\sum_{j\in I}c_j^2\le c(I)^2`$.

Apply (10) first to $`t'_j`$. The remaining small counts have squared
sum at most $`A_0\sum_j t'_j\ll n(\Delta-H)`$ by (1), since every
retained root contributes a fixed positive amount to the sum in
that bound. This proves the second assertion of (3).

For $`t_j`$ consider the arcs in which at least half the roots have
$`|u|>\epsilon t_j/(2n)`$. Their squared counts sum to $O(nH)$ by
$`\sum |u|=2H`$. In the other arcs retain just the roots satisfying
$`|u|\le\epsilon t_j/(2n)`$. Then $`c_j\ge t_j/2`$ and the hypothesis
of (10) holds. The heavy retained counts have squared sum $O(nE)$
and the light ones contribute $O(d)$. Now (1), (2) and (7) prove
the first assertion of (3).

These bounds apply to every order for which the half-density deficit
tends to zero. They still allow many distinct, well-separated roots
at degrees much smaller than $n\delta^2$. They give no positive
absolute lower bound on $\delta$ in that regime.
