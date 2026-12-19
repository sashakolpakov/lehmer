# The loss on common inputs to several affine maps

If several affine maps send the **same** large part of a binary sumset
back into the sumset, the one loss in log size pays for the projective
height of all their slopes together. The error depends only logarithmically
on the number of maps. For the subset products of a list of slopes this
charges the **sum** of their heights. We also give a common lift at a
prime and a matching estimate for a fixed unit with a conjugate on the
unit circle.

## The bound for ordinary binary sums

Let $\beta$ be a nontorsion algebraic unit and $K=\mathbb Q(\beta)$ of
degree $d$. Write

~~~math
 B=\left\{\sum_{j=0}^{m-1}\epsilon_j\beta^j:
                         \epsilon_j\in\{0,1\}\right\},
 \qquad S=\ln|B|,\quad Q=2S-\ln|B+\beta^m\cdot B|,
 \qquad \rho=S/m,\quad T=\ln(1/\rho),\quad E=\frac{\ln(2+T)}{1+T}.
~~~

Assume $\rho$ is below a sufficiently small absolute constant. For
$L\ge2$, $a_0=1$ and $a_1,\ldots,a_{L-1}\in K^\times$, set

~~~math
 U(\mathbf a)=\max_{z_1,\ldots,z_{L-1}}
   \#\{v\in B:z_i+a_i v\in B\text{ for all }1\le i\lt L\}.
~~~

Use the following degree-weighted projective height,

~~~math
 \begin{aligned}
 \mathcal H_K(\mathbf a)
    &=\sum_{\sigma:K\hookrightarrow\mathbb C}\ln\max_i|\sigma a_i|
                  +\ln[\mathcal O_K:\mathfrak b],
 \\ \mathfrak b&=\{v\in\mathcal O_K:a_i v\in\mathcal O_K\text{ for all }i\}.
 \end{aligned}
~~~

Here $\mathcal O_K$ is the ring of integers. Each complex conjugate
counts separately. Equivalently sum the logarithms of the local maxima
over all places, with the finite absolute values given by prime ideal
norms. In particular $\mathcal H_K(1,a)=d h_{\rm W}(a)$ for absolute
logarithmic Weil height $h_{\rm W}$.

Use the full gcd $F$ and $f=\deg F$ from
[the single-dilate proof (7)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#choosing-a-small-native-model).
Thus $d\le f\ll Q/T$.

**Theorem 1.** With absolute constants, uniformly in $L$ and the slopes,

~~~math
 \boxed{\displaystyle
 \ln U(\mathbf a)>C f
 \quad\Longrightarrow\quad
 \ln U(\mathbf a)+\mathcal H_K(\mathbf a)
                   \le S+O\big(EQ+f\ln(2L)\big).}                    \tag{1}
~~~

There is no assumption on any sumset of the slopes. For $\ln L=o(T)$
the error is $o(Q)$ as $\rho\to0$.

Taking all subset products of $u_1,\ldots,u_l\in K^\times$, including
the empty product, gives for the corresponding common input count $U$

~~~math
 \boxed{\displaystyle
     \ln U>C f\quad\Longrightarrow\quad
     d\sum_{i=1}^l h_{\rm W}(u_i)
            \le S-\ln U+O(EQ+lf).}                                  \tag{2}
~~~

Indeed at each place the maximizing product takes all factors of
absolute value above one. Repeated slopes are allowed. For example,
on the geometric list $1,u,\ldots,u^l$ one obtains the same charge
$l d h_{\rm W}(u)$ with error $O(EQ)$ by retaining just the endpoints.

### Near equality in two directions

Suppose the slopes $a_i$ and, separately, their inverses have common
input counts with logarithms at least $S-A>C f$. Suppose further that
$d h_{\rm W}(a_i)\ge A-\epsilon$ for every $i>0$. Then for every $i,j>0$,

~~~math
             d h_{\rm W}(a_i/a_j)
                 \le 2\epsilon+O(EQ+f\ln(2L)).                         \tag{3}
~~~

Indeed, the sum over places of the absolute difference of the positive
parts of $`\ln|a_i|_v`$ and $`\ln|a_j|_v`$ equals
$2\mathcal H_K(1,a_i,a_j)-d h_{\rm W}(a_i)-d h_{\rm W}(a_j)$.
Use (1), and do the same for negative parts by applying (1) to the
inverses. Half the sum of the two absolute differences over all places
gives the left side by the product formula. For a single pair one can
take $L=3$ in the error by discarding the other slopes.

## The same inequality at one prime

Take an odd prime $p$, $1\le m\le\lceil\log_2 p\rceil$ and a residue $y$
of order at least $m$. Define $B,S,Q,\rho,T,E$ with $y$ in place of
$\beta$. Again assume $\rho$ sufficiently small. Use $F,f$ from the
same [choice of a native model](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#choosing-a-small-native-model)
at this prime. These data are independent of the dilates.

**Theorem 2.** There are absolute $c,C>0$ and a nontorsion unit $\beta$
reducing to $y$ such that, for $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$,

~~~math
       m\ln M(\beta)+c d T\le S,\qquad d\le f\ll Q/T .
~~~

There is one choice of lifts $b_a\in K$ of all nonzero scalars $a$
whose individual intersection has log size greater than $C f$.
They reduce at the same prime, with $b_1=1$. For **every** tuple of
nonzero residues with $a_0=1$ and

~~~math
      \ln U(\mathbf a)>C f,\qquad f\ln(2L)\le c\ln p,
~~~

all its entries have these lifts, and

~~~math
 \boxed{\displaystyle
        \ln U(\mathbf a)+\mathcal H_K((b_{a_i})_{0\le i\lt L})
                      \le S+O(EQ+f\ln(2L)).}                         \tag{4}
~~~

The lifts preserve all products whose two entries and output qualify.
Indeed the case $L=2$ bounds each individual degree-weighted height by
$S+O(EQ)$, so the product-formula proof of the [height test (6)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#a-consequence-for-all-strides-on-the-same-word)
applies to every such triple of the present lifts since $3S+O(EQ+d)<\ln p$.
Thus (2) holds for a modular list of subset products meeting the
hypotheses of (4), by successively multiplying one more factor.
Likewise (3) holds for the lifted slopes under the corresponding
common input hypotheses at the prime, since inverses lift.

## A projection with only one copy of the width cost

For either theorem let $R=\mathbb Z[Y]/(F)$ and take $\pi$ to be
evaluation at $\beta$ in the native case or at $y$ in the modular
case. Put

~~~math
      I=\ker\pi,\qquad
      J=\{(v_i)\in R^L:\pi v_i=a_i\pi v_0\text{ for all }i\}.
~~~

Use the [Lewis metrics and estimates (9)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#two-copies-of-the-same-metric)
on $R$ at widths $m\le w\le m+3f$, with orthogonal sums on products.
Write $D_w=-\ln\det_w R$. For a lattice $A$ in any of these spaces put

~~~math
  \mathcal F_{w,t}(A)=\max_{N\subseteq A}
                   \big(t\,\mathop{\mathrm{rank}}N-\ln\det_w N\big).
~~~

Use greatest rank at ties. We need

~~~math
 \begin{aligned}
   \mathcal F_{w,t}(R)&=D_w+ft\quad(t\ge0),&
     D_{m+3f}&\ll S,
   \\ D_w-\mathcal F_{w,0}(I)&\le S+O(EQ),&
      D_{m+3f}-D_m&\ll EQ.
 \end{aligned}                                                        \tag{5}
~~~

The width increment proof there works with $3f$ in place of $2f$ by
concavity of the log shift volume and $E_F(m+2f)\le3E_F(m)$.
The expression $\mathcal F_{w,t}$ is additive on orthogonal products
by splitting a lattice over its projection to the first factor.
The identity and multiplication by $Y$ contract from each width to
the next. A contraction between these spaces taking one lattice into
another maps the maximizing lattice into the target maximizer at equal
or higher threshold. Indeed, projecting off the latter's span would
otherwise contract a rank-$`h`$ quotient of determinant at most $e^{th}$
into a lattice of determinant strictly above that bound. This also
works for noninjective maps by first factoring out the kernel of the
projected map on the source maximizer.

Set

~~~math
     x=\sqrt L,\qquad t=\tfrac12\ln\big(C_1 L\ln(2L)\big)
~~~

with $C_1$ a sufficiently large absolute constant. At **every** width
in the range we claim

~~~math
       \ln U(\mathbf a)\le
          \mathcal F_{w,t}(J)-L\mathcal F_{w,t}(I)+O(f).               \tag{6}
~~~

Take one tuple of binary representatives per successful input at a
maximizing translation and subtract a fixed tuple. These differences
lie in $J$, are distinct modulo $I^{\oplus L}$ and have squared norm
at most $Lf$ by the Lewis metric.

Let $I_0$ maximize $\mathcal F_{w,t}(I)$. Project $J$ orthogonally
off $I_0^{\oplus L}$ to obtain a lattice $\Gamma$. We check that
the differences project to distinct points. The maximizer $I_0$
is primitive in $I$, but in the prime
case one must also check primitivity in $R$.
The saturation index of $I_0$ in $R$ is at most
$\exp(D_w+ft)$, since $\det_w I_0\le e^{ft}$ and any saturation
has determinant at least $e^{-D_w}$. In the prime case this is less
than $p$ by (5) and the size conditions after shrinking $c$ and the
rate cutoff. Since $R/I$ has order $p$, the saturation is in $I$.
In the native case $I$ is itself primitive. Thus in both cases
the kernel on $J$ is exactly $I_0^{\oplus L}$.

Lifting a basis of any sublattice of $\Gamma$ and adjoining
$I_0^{\oplus L}$ gives

~~~math
       \mathcal F_{w,t}(\Gamma)\le
                 \mathcal F_{w,t}(J)-L\mathcal F_{w,t}(I).
~~~

The [Gaussian estimate (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold)
at width $x$ bounds the log Gaussian sum on $\Gamma$ by
$\mathcal F_{w,t}(\Gamma)+O(Lf\exp(-c_1 e^{2t}/x^2))$ for an absolute
$c_1>0$. The error is $O(f)$ by the choice of $C_1$. Each projected
point contributes at least $e^{-f/2}$, proving (6).

### Stabilizing just the projected rank

Write $N_w$ for the maximizer in $J$ at this $t$. By the contractions,
$N_w+Y N_w\subseteq N_{w+1}$. For indeterminates $Z_1,\ldots,Z_{L-1}$
consider the image of the rational span under

~~~math
          A_Z(v)=v_0+\sum_{i=1}^{L-1}Z_i v_i
~~~

over $\mathbb Q(Z_1,\ldots,Z_{L-1})$. Its dimension is nondecreasing,
at most $f$, and strictly increases at the next width unless this
image is stable under multiplication by $Y$. Thus for some
$w\in[m,m+f]$ the **image** is a module. We only need this one width,
even when $L$ is arbitrarily large. Write $N=N_w$.

If $N\subseteq I^{\oplus L}$ the difference on the right of (6)
before its error is at most zero. Thus the assumed lower bound on
$\ln U$ gives an element of $N$ with $\pi v_0\ne0$.

## The common field in the modular case

We need slopes $b_i$ in one field such that

~~~math
           v_i(\beta)=b_i v_0(\beta)\quad(v\in N),\qquad
           v_0(\beta)\ne0\text{ for some }v\in N .                   \tag{7}
~~~

Natively this holds for $b_i=a_i$.

At the prime take $`t_*`$ the threshold above for the largest allowed
$L$. For each individually qualifying scalar $a$ use the pairs
$(u,v)$ satisfying $\pi u=a\pi v$. Choose an invariant maximizing
span for this lattice at threshold $`t_*`$ in the widths
$m+f$ through $m+3f$, using both contractions and the rank bound $2f$.
Call its lattice $N(a)$. The two-coordinate case of (6), followed by
inclusion at the higher threshold and later width, supplies a pair
with $\pi v\ne0$ in $N(a)$.

Use the [common-factor argument](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#one-factor-for-all-the-graphs)
for all these pair lattices. Its rank comparison works unchanged.
In the metric at $m+3f$, the determinant of a pair lattice and of the
sum of two of them with only the first copy identified is at most
$`\exp(3ft_*)`$. Indeed each inserted orthogonal quotient at its
chosen width has determinant at most $`e^{t_*}`$ to the power of its
rank, and the later metric contracts it. The saturation in three
copies has determinant at least $\exp(-3D_{m+3f})$. Hence the index is
less than $p$, by (5) and the bound on $L$. Ranks are unchanged modulo
$p$. The ideals cut out on the shared copy have nested sets of
irreducible factors vanishing at $y$ by comparing the three ranks as
in the cited argument. This gives one $\beta$ with the required
degree and measure, and $u(\beta)=b_a v(\beta)$ throughout $N(a)$.
For $a=1$ the pair $(1,1)$ belongs to $N(1)$ since its norm is at
most $`\sqrt2\lt e^{t_*}`$, so $b_1=1$. The same reasoning with $(Y,1)$
gives $b_y=\beta$ whenever $y$ qualifies.

The map $v\mapsto(v_i,v_0)$ takes $J$ into the pair lattice at $a_i$
and contracts between the chosen widths for $i>0$. Therefore it takes
$N$ into $N(a_i)$. This gives (7), since nonvanishing at $y$ implies
nonvanishing at $\beta$. This use of pairs avoids a saturation index
depending linearly in the exponent on $L$. For $L=2$ estimate (4)
will give the individual height bound with the same lifts.

## The determinant and the projective height

Write $`r=\mathop{\mathrm{rank}}N`$, $`j=\mathop{\mathrm{rank}} A_Z|_N`$ at the
generic point. Apply the shear

~~~math
         (v_0,v_1,\ldots,v_{L-1})\longmapsto
                     (A_Z(v),v_1,\ldots,v_{L-1})
~~~

to a basis wedge of $N$. Keep the component with $j$ first-copy
factors, a nonzero polynomial tensor $W(Z)$. Put
$I_\beta=\ker(R\to\mathbb Z[\beta])\subseteq I$. We have

~~~math
       W\in\left(\bigwedge^j R\otimes
                   \bigwedge^{r-j} I_\beta^{\oplus(L-1)}\right)[Z].
~~~

Indeed, for generic rational parameters, adapt a basis to the kernel
of $A_Z$. The vertical vectors there vanish at $\beta$ in every
coordinate by (7), since $1+\sum_{i>0}Z_i b_i\ne0$. The top component
is a simple tensor of two decomposable wedges. Primitivity of
$I_\beta$ gives the stated integral inclusion by polynomial identity.

Form the rational polynomial

~~~math
             P(Z)=\prod_{\sigma:K\hookrightarrow\mathbb C}
                       \left(1+\sum_{i>0} Z_i\sigma(b_i)\right),
~~~

and let $P_0$ be its positive-constant primitive integral associate.
We claim that $W=P_0 W_0$ in the displayed integral tensor lattice.

Over the complex rational function field in $Z$, the generic image of
$A_Z$ is a module, so its rank is the sum of its local ranks in the
primary factors of $F$. In the factor at $\sigma\beta$ of multiplicity
$\nu$, the image contains a unit by (7) and therefore fills the
$\nu$-dimensional local ring. At the generic point of the hyperplane
$1+\sum_{i>0}Z_i\sigma(b_i)=0$ the local image is contained in the
maximal ideal by (7), losing at least one dimension. No other local
rank can increase. Even if the specialized image does not split as a
module, its rank is at most the sum of the specialized local ranks.
Thus a hyperplane occurring $e$ times costs at least $e$ ranks.
Every $j$-rowed minor vanishes to order at least $e$ there by expanding
in a coordinate transverse to the hyperplane and using multilinearity.
Expanding the wedge coordinates along the first-copy rows proves
divisibility over the complex numbers. Rational division and Gauss's
lemma give the integral assertion.

The mean of $\ln|P_0|$ on the unit torus is at least
$\mathcal H_K(\mathbf b)$. At infinity each linear factor has mean
log modulus at least the log of its largest absolute coefficient by
one-variable Jensen in that coordinate, or repeated Jensen at zero
for the constant coefficient. The primitive normalization contributes
exactly $\ln[\mathcal O_K:\mathfrak b]$ for the tuple $\mathbf b$.
Indeed $P$ has constant coefficient one. At a rational prime $q$
use $|q|_q=q^{-1}$. The maximum coefficient norm of $P$ is the
product of the corresponding maxima on the linear factors over
$\overline{\mathbb Q}_q$, by multiplicativity of the Gauss norm.
For a prime $\mathfrak p$ above $q$ the local embeddings have
multiplicity equal to the local degree. Their total contribution
to the log norm is

~~~math
       \max_i\{-\mathop{\mathrm{ord}}_{\mathfrak p} b_i\}
                                     \ln N\mathfrak p .
~~~

This includes zero among the entries of the maximum since $b_0=1$.
Summing gives the log of the common denominator of the coefficients
of $P$, as claimed.

The leading coefficient tensor $v$ of $W_0$ in lexicographic order
is again a simple tensor of decomposable wedges. This follows by
successive leading terms at infinity, since the rank-one and Plücker
conditions are closed. As in the [one-variable argument](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#the-size-of-the-remaining-coefficient),
the two rational subspaces have primitive basis wedges whose tensor
divides $v$ integrally. By (5), additivity and $I_\beta\subseteq I$,

~~~math
       \ln\|v\|_w\ge
          r t-D_w-ft-(L-1)\mathcal F_{w,t}(I).
~~~

Project $W_0$ onto the unit vector in the direction of $v$ and apply
one-variable Jensen successively to its leading coefficients. The
mean log norm of $W$ on the torus is therefore at least
$`\mathcal H_K(\mathbf b)+\ln\|v\|_w`$.

On that torus the shear has norm at most $1+\sqrt{L-1}$, and at most
$f$ singular values can exceed one, since the shear is the identity
on a subspace of codimension at most $f$. Its action on **every**
exterior power has norm at most $(1+\sqrt{L-1})^f$. Comparing with
the preceding lower bound gives

~~~math
 \mathcal F_{w,t}(J)+\mathcal H_K(\mathbf b)
       \le D_w+ft+(L-1)\mathcal F_{w,t}(I)+O(f\ln(2L)).
~~~

Subtract $L\mathcal F_{w,t}(I)$ at this very same width. Since
$\mathcal F_{w,t}(I)\ge\mathcal F_{w,0}(I)$, (5) and (6) give
(1) and (4).

## A native bound independent of the length of the list

If $H=\ln M(\beta)\le10^{-10}$ then for every native tuple and every
width with $U(\mathbf a)\ge2$,

~~~math
      \ln U(\mathbf a)+\mathcal H_K(\mathbf a)
                        \le S+d\ln d+O(d).
~~~

This costs more than (1) in some dimensions, but the error is
independent of both $L$ and $m$, with an absolute implied constant.
Put $r_\sigma=|\ln|\sigma\beta||$ and $l_\sigma=\min(m,1/r_\sigma)$
with $1/0=\infty$. Differences of successful inputs lie in
$\mathfrak b$, with absolute values at most

~~~math
         2l_\sigma\max(1,|\sigma\beta|)^m/\max_i |\sigma a_i|
~~~

by the geometric sum at each embedding. The norm of a nonzero difference
is at least $[\mathcal O_K:\mathfrak b]$. Scale by the reciprocal radii
in these inequalities. In maximum coordinate modulus the points have
diameter at most one and separation at least

~~~math
       \delta=\tfrac12\exp\left(
          (\mathcal H_K(\mathbf a)-mH-\sum_\sigma\ln l_\sigma)/d\right).
~~~

Since $\delta\le1$, packing disjoint balls of radius $\delta/2$ gives
$U\le (3/\delta)^d$. Now
[the radial lower bound (3)](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#preserving-volume-and-earlier-counts-together)
gives $S\ge mH+\sum_\sigma\ln^+(l_\sigma/d)-O(d)$, proving the claim. Use the middle cardinality for $m\ge64$. For smaller widths the right side before the error is $O(d)$ directly.

## Uniformity over arbitrary lists at one fixed unit

Here a matching bound is possible with constants depending on the unit.
Here we drop the small-rate restriction. Write $H=\ln M(\beta)$.
Suppose $\beta$ has a conjugate on the unit circle and either
$H\le1/200$ or $\beta$ is a Salem number below $2^{1/4}$.
Let $s$ count its unit-circle conjugates. For every finite list of
slopes as in Theorem 1, even when the list and its length vary with $m$,

~~~math
 \boxed{\displaystyle
       U(\mathbf a)\asymp_\beta
              1+m^s e^{mH-\mathcal H_K(\mathbf a)}.}                 \tag{8}
~~~

This includes the same statement with $B$ restricted to words of
exactly $\lfloor m/2\rfloor$ ones, using that same restriction in every
copy. In particular $`\ln U=(S-\mathcal H_K(\mathbf a))_++O_\beta(1)`$
in either version.

To see this, use one complex coordinate for each nonreal pair of
embeddings. Set

~~~math
     R_\sigma=
      \begin{cases}
       |\sigma\beta|^m& |\sigma\beta|>1,
       \\ m& |\sigma\beta|=1,
       \\ 1& |\sigma\beta|<1,
      \end{cases}
     \qquad A_\sigma=\max_i|\sigma a_i|.
~~~

Differences of successful inputs belong to $\mathfrak b$ and have
coordinate sizes at most $C_\beta R_\sigma/A_\sigma$ by geometric
summation in every output. The product of these radii without the
constant, counting complex places twice, is
$V=m^s e^{mH}/\prod_\sigma A_\sigma$. A nonzero difference has
absolute norm at least $[\mathcal O_K:\mathfrak b]$. After scaling
the coordinates by $A_\sigma/R_\sigma$, packing therefore gives at
most $O_\beta(1+V/[\mathcal O_K:\mathfrak b])$ inputs.

For the lower bound put $O=\mathbb Z[\beta]$, $k=\lfloor m/2\rfloor$
and $h_m=\frac12\sum_{j<m}\beta^j$. Use the
[fixed-cardinality covering theorem](every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md).
For a fixed small $c_\beta>0$, every point of
$k+(\beta-1)O$ within coordinate radii $c_\beta R_\sigma$ of $h_m$
belongs to the restricted $B$ for all sufficiently large $m$.
Choose $`v_*`$ in that coset within coordinate radii
$c_\beta R_\sigma/2$ of $h_m$. Indeed after multiplying the desired
box by $\beta^{-k}$ all its radii tend to infinity. The coset is
preserved, since $\beta$ is a unit of $O$ congruent to one modulo
$(\beta-1)O$. Thus the box meets it by the fixed lattice's finite
covering radius.
Take an integer $D\ge1$ with $D\mathcal O_K\subseteq O$ and set

~~~math
       \Lambda=D(\beta-1)\mathfrak b.
~~~

For every $u\in\Lambda$ with
$|\sigma u|\le c_\beta R_\sigma/(2 A_\sigma)$, each $`v_*+a_i u`$
is in the restricted $B$, including $`v_*+u`$. Use the translations
$`(1-a_i)v_*`$. The box of these $u$ contains at least
$c'_\beta V/[\mathcal O_K:\mathfrak b]$ lattice points. Indeed
average the count in translates of its half-sized box modulo
$\Lambda$, then subtract one point of a translate attaining the
average or more. Its covolume is a fixed constant times the ideal
index. Zero is always available. This proves (8), with bounded
widths covered by adjusting constants.

### The number of distinct maps on a common set

For this fixed unit let $U_r$ be the maximum common input count over
$r$ distinct nonzero slopes including one. Then uniformly for $r\ge1$,

~~~math
                   U_r\asymp_\beta 1+|B|/r .                          \tag{9}
~~~

Indeed distinct slopes lie in the fractional ideal $\mathfrak b^{-1}$
and the box of radii $A_\sigma$. Nonzero differences have absolute
norm at least $1/[\mathcal O_K:\mathfrak b]$, so the same packing
argument gives $r\ll_\beta e^{\mathcal H_K(\mathbf a)}$.
Conversely take $r$ distinct nonzero elements of $\mathcal O_K$
including one in a box of common radius $C_\beta r^{1/d}$. Such a box
contains enough points by the half-box argument. Their height is at
most $\ln r+O_\beta(1)$. Use (8) in both directions.

The estimates for a fixed unit do not supply a uniform bound as its
degree increases. The uniform error in (1) still leaves the problem
of proving a positive absolute binary growth rate open.
