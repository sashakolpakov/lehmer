# Counting inexpensive quadratic strides at a unit of arbitrary signature

Fix a nontorsion algebraic unit $`\alpha`$ and write $`d=[\mathbb Q(\alpha):\mathbb Q]`$. Put $`J=\lfloor\log_3 n\rfloor`$ and $`N=2^J`$. Call a positive stride $`a`$ successful if there is an integer polynomial $`U`$ of degree below $`n`$ such that

```math
             U(\alpha)=(2-\alpha^{2a})^J,\qquad \|U\|_1\le N.          \tag{1}
```

Let $`b`$ be the smallest modulus of a conjugate, and $`H=-\ln b>0`$. We call conjugates of modulus less than, equal to and greater than one contracting, neutral and expanding, respectively. There is at least one contracting place and one expanding place by the unit norm and Kronecker's theorem. Keep one conjugate from each complex conjugate pair; real conjugates occupy real coordinates.

There are two different possible orders of magnitude for the number of successful strides over **all** positive integers $`a`$.

* If a neutral place exists or the contracting places have at least two distinct radii, the number is asymptotic to $`\mu_G(\Omega)(\ln J)/(2H)`$. The compact group and open sectors defining the strictly positive constant are specified below. For a reciprocal unit $`H`$ is the logarithm of its house, the largest conjugate modulus.
* If there are no neutral places and every contracting radius is $`b`$, the number is $`\asymp_\alpha J`$. A finite polytope and the connected components of the angular orbit specify its exact leading constant in (12), including angular orbits supported on facet boundaries. At a real quadratic unit with either sign of norm, the count is $`J\ln2/(2H)+O_\alpha(\ln J)`$.

When $`M(\alpha)<2`$, the same results hold at **every sufficiently large reducing prime** with $`n=\lfloor\log_2p\rfloor`$ when one counts the strides with $`2aJ<n`$. Thus the two native growth rates become $`\ln\ln\ln p`$ and $`\ln\ln p`$, respectively, at these primes. This extends the fixed-Salem count to other signatures and to dependent conjugate arguments. [The fixed-Salem count](forcing-a-quadratic-return-by-choosing-the-stride.md#exactly-how-many-strides-work-at-a-salem-number)

## Angular restrictions and the innermost conjugate

Let $`v_z=z/|z|`$, where $`z`$ runs over the selected contracting and neutral places. The closure of the powers of $`g=(v_z^2)_z`$ in the product of unit circles is a compact subgroup $`G`$. The vectors $`g^a`$ equidistribute for its normalized Haar measure $`\mu_G`$ by the character criterion. Set

```math
 \Omega=\{u\in G:\ \mathrm{Re}\,u_z>0\ \text{at contracting places},
       \quad \mathrm{Re}\,u_z>1/4\ \text{at neutral places}\}.          \tag{2}
```

The identity has a neighborhood in $`\Omega`$, hence $`\mu_G(\Omega)>0`$. Every neutral coordinate has infinite order, since a conjugate of a nontorsion algebraic number is nontorsion. Coordinate boundaries have zero Haar measure at all infinite-order projections, which are full circles. Finite projections are discrete, so restricting them to a specified set gives an open and closed condition. This handles possible torsion relations and nonconnected $`G`$ without an independence hypothesis.

For a witness (1) write $`k=N-U(0)`$. The sum of absolute values of the nonconstant coefficients is at most $`k`$. At an innermost conjugate of modulus $`b`$,

```math
 \mathrm{Re}\, U(z)\le N-(1-b)k,\qquad
 \left|1-(1-z^{2a}/2)^J\right|\le C Jb^{2a}
                        \quad\text{if }Jb^{2a}\le1.                   \tag{3}
```

The second inequality follows by the binomial theorem and $`(1+t)^J\le e^{Jt}`$ for $`t\ge0`$. Thus $`k/N\ll_\alpha Jb^{2a}`$ in this range. In fact $`k\ge1`$. Otherwise $`U=N`$ and $`\alpha^{2a}=2(1-\zeta)`$ for a root of unity $`\zeta`$. A unit cannot be divisible by two in the ring of integers containing these quantities. It follows in all signatures that

```math
                       2aH\le J\ln2+\ln J+O_\alpha(1).                \tag{4}
```

At every place with $`|z|\le1`$ we have $`|U(z)|\le N`$. Thus $`4\mathrm{Re}(v_z^{2a})\ge |z|^{2a}`$. In particular (2) is necessary at all contracting places. At a neutral place, equality in the bound $`\mathrm{Re}(z^{2a})\ge1/4`$ is impossible since it would make the algebraic integer $`z^{2a}+z^{-2a}`$ equal to $`1/2`$. Furthermore $`|U(z)/N-1|\le2k/N`$. If $`Jb^{2a}\le c_\alpha`$ for sufficiently small fixed $`c_\alpha`$, (3), followed by a logarithm of the modulus and division by $`J`$, gives

```math
       \left|4\mathrm{Re}(z^{2a})-|z|^{4a}\right|\ll_\alpha b^{2a}
                                  \qquad(|z|\le1).                    \tag{5}
```

Indeed the left side is $`\big||2-z^{2a}|^2-4\big|`$.

At a neutral place, (5) makes $`z^{2a}`$ exponentially close to at least one of the two distinct circle roots of $`2(T+T^{-1})-1`$. Those roots have trace $`1/2`$ and are not algebraic integers. For fixed algebraic numbers $`v,w`$ of modulus one, the nonzero distances $`|v^{2a}-w|`$ are bounded below by $`c(1+a)^{-C}`$, with constants depending on $`v,w`$. To apply the linear forms in logarithms theorem take the difference of $`2a\log v`$ and $`\log w`$ modulo the nearest multiple of $`2\pi i`$. The integer coefficients are $`O_{v,w}(1+a)`$. Finite-order $`v`$ can instead be handled on its finite orbit. Thus (5) is impossible for large $`a`$ if there is a neutral place. [Baker–Wüstholz bound, Theorem 5.2.3](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2)

If $`b<|z|=b'<1`$ at another contracting place, divide (5) by $`(b')^{2a}`$ to get

```math
 0<\mathrm{Re}(v_z^{2a})\ll_\alpha (b/b')^{2a}+(b')^{2a}.
```

The strict inequality follows from the necessary condition above. The algebraic number $`v_z=z/\sqrt{z\bar z}`$ has modulus one. The same polynomial distance bound applied to $`i,-i`$ precludes an exponentially small nonzero real part. Hence in either situation defining the first case, every successful stride satisfies

```math
                          2aH\le \ln J+O_\alpha(1).                    \tag{6}
```

## Counting the logarithmic range

Fix $`\delta\in(0,1/8)`$. Take $`2aH\le(1-\delta)\ln J`$ and require $`\mathrm{Re}(v_z^{2a})\ge\delta`$ at every contracting place, and at least $`1/4+\delta`$ at every neutral place. Then $`J|z|^{2a}\ge J^\delta`$ at every contracting place. For all sufficiently large $`a`$ depending only on the fixed data, $`|z|^{2a}\le\delta`$ at every such place, so

```math
 \frac{|2-z^{2a}|^J}{2^J}\le\exp(-c_\delta J|z|^{2a})
                                      \le\exp(-c_\delta J^\delta).
```

At each neutral place the normalized value also decays exponentially in $`J`$, by the fixed angular margin. At each expanding place the ratio $`|2-z^{2a}|/|z|^{2a}`$ tends to one and is eventually at most $`3/2`$.

These estimates yield a witness on $`m=2aJ+1`$ sites. For each conjugate use its degree-$`(d-1)`$ cardinal interpolation polynomial, multiplying by $`(T/z)^{m-d}`$ at an expanding place. Weight each cardinal polynomial by the desired value at that place. The real interpolant has degree below $`m`$ and one-norm at most

```math
  C_\alpha\max_z\left(\frac{|2-z^{2a}|}
                               {\max(1,|z|)^{2a}}\right)^J .
```

Round its real quotient difference from the original polynomial modulo the monic minimal polynomial. This gives an integer representative at extra cost $`O_\alpha(m)`$. The estimates above give total cost $`o(N)`$ and $`m=O_\alpha(J\ln J)<n`$. Omitting a fixed initial segment of strides leaves the asymptotic count unchanged. [Interpolation and quotient rounding](which-short-dual-characters-detect-the-coefficient-cost-of-a-chosen-residue.md#placing-real-coefficients-at-the-two-ends-of-the-window)

Use (6), the necessary angular conditions and equidistribution for the upper bound. Count the strict-margin angles up to $`(1-\delta)\ln J/(2H)`$ for the lower bound and then let $`\delta\downarrow0`$. This proves

```math
          \#\{a:\text{(1) holds}\}
             \sim \mu_G(\Omega)\frac{\ln J}{2H}.                       \tag{7}
```

More generally, fix a nonempty finite set $`Q`$ of positive integers and require (1) at every stride $`qa`$, $`q\in Q`$, using a possibly different polynomial for each. Apply the same necessary and sufficient bounds at these finitely many strides. The answer in (7) becomes

```math
 \mu_G\{u:u^q\in\Omega\text{ for every }q\in Q\}
                    \frac{\ln J}{2H\max Q}.                            \tag{8}
```

Here powers are taken coordinatewise. At infinite-order coordinates every fixed power still has a Haar-null sector boundary. The identity again gives positive measure.

## The linear range when all contracting radii coincide

Suppose there are no neutral places and every contracting radius equals $`b`$. Write $`z_1,\ldots,z_s`$ for the selected contracting conjugates and $`V`$ for their coordinate space, using $`\mathbb R`$ at real places and $`\mathbb C`$ at conjugate pairs. Write $`v_i=(z_1^i,\ldots,z_s^i)`$, so $`v_0=\mathbf1`$, and define the real polytope

```math
                 P=\mathrm{conv}\{\pm v_i:i\ge0\}\ \subset V.           \tag{9}
```

It is centrally symmetric, finite and contains zero in its interior. Indeed the first $`d`$ positive powers span $`V`$ over $`\mathbb R`$ by projection of the full archimedean embedding basis. Their symmetric hull contains a ball, and every vector of sufficiently large index is in that ball. The vector $`\mathbf1`$ is an exposed vertex since every coordinate of each $`v_i`$, $`i\ge1`$, has modulus at most $`b<1`$.

Let $`\mathcal L`$ be the nonempty finite list of supporting linear functionals defining the facets of $`P`$ containing $`\mathbf1`$, normalized by $`L(\mathbf1)=1`$ so $`P\subset\{v:L(v)\le1\}`$. Regard the angular group $`G`$ as a subset of $`V`$. For each connected component $`D`$ of $`G`$ define

```math
 k_{L,D}=\min\{k\ge1:u\mapsto L(u^k)\ \text{does not vanish identically on }D\},
 \qquad K_D=\max_{L\in\mathcal L} k_{L,D}.                              \tag{10}
```

Coordinatewise powers are used. A closed subgroup of a finite-dimensional torus has finitely many components, say $`h`$, with identity component itself a torus. The map $`u\mapsto u^h`$ takes each $`D`$ onto the identity component because the power map on a torus is surjective. Since $`L(\mathbf1)=1`$, every $`k_{L,D}`$ exists and is at most $`h`$. Let

```math
 E_D=\{u\in D:(-1)^{k_{L,D}+1}L(u^{k_{L,D}})>0
                           \text{ for every }L\in\mathcal L\}.           \tag{11}
```

Each of these finitely many real trigonometric polynomials is nonzero as a function on its component. Its zero set has Haar measure zero there. This holds also on a component consisting of a single point. With $`A_0=J\ln2/(2H)`$, the exact count is

```math
        \#\{a:\text{(1) holds}\}
             \sim A_0\sum_D\frac{\mu_G(E_D)}{K_D}.                       \tag{12}
```

The coefficient is positive because $`k_{L,D}=1`$ on the identity component for every $`L`$, and the identity has a neighborhood there satisfying every inequality in (11). When $`G`$ is connected, the coefficient is simply the measure of the directions $`u`$ with $`L(u)>0`$ for every facet at $`\mathbf1`$. These are the inward directions for removing $`u`$ from the vertex. Formula (12) includes components lying entirely in a supporting hyperplane of this cone.

### Which facet margins an integer word must leave

Consider $`a/A_0`$ in a fixed compact subinterval of $`(0,1)`$ and put $`u=g^a\in D`$, $`q=b^{2a}/2`$. Thus $`Jq\to0`$ exponentially. The target vector at the contracting places is $`W=N(\mathbf1-qu)^J`$, with products taken coordinatewise. For $`L\in\mathcal L`$ put $`k=k_{L,D}`$. Its facet margin satisfies

```math
  N-L(W)=N(Jq)^k
   \left(\frac{(-1)^{k+1}}{k!}L(u^k)+O_\alpha(J^{-1}+Jq)\right).      \tag{13}
```

Indeed all earlier terms in the binomial expansion vanish identically on $`D`$. The coefficient $`\binom Jk/J^k`$ is $`1/k!+O_\alpha(J^{-1})`$, and the remaining terms are $`O_\alpha((Jq)^{k+1})`$ before multiplying by $`N`$, since $`|L(u^\ell)|`$ is uniformly bounded. The constants are uniform over the finite list of facets and components.

Any witness in this range must have a nonzero integer coefficient at an index beyond an arbitrarily prescribed fixed cutoff, for all sufficiently large $`J`$. At an expanding conjugate $`z`$, $`|2-z^{2a}|^J\ge(|z|^{2a}-2)^J`$ grows as $`\exp(c_{\alpha,\delta}J^2)`$ when $`a/A_0\ge\delta>0`$. A polynomial on a fixed initial range of sites with cost $`N`$ has value $`O_\alpha(N)`$ there, with constant depending on that range. Choose the cutoff large enough that $`|L(v_i)|\le1/2`$ thereafter at every facet under consideration. Then for a witness with coefficients $`c_i`$,

```math
 N-L(W)=N-\sum_i|c_i|
            +\sum_{c_i\ne0}|c_i|\bigl(1-\mathrm{sgn}(c_i)L(v_i)\bigr)
           \ge 1/2.                                                     \tag{14}
```

All terms are nonnegative, and a late nonzero integer coefficient supplies the last inequality. Thus a negative leading sign in (13), uniformly separated from zero, excludes a witness. If $`a/A_0>1/k+\delta`$, the quantity $`N(Jq)^k=2^{J(1-ka/A_0)}(J/2)^k`$ tends to zero exponentially. This also excludes a witness regardless of its sign. This second exclusion accounts for the factor $`1/K_D`$ even when some facet has first derivative zero.

### Constructing a witness with the permitted angles and strides

Take a compact subset of $`E_D`$ and $`\delta\le a/A_0\le1/K_D-\delta`$. On this set (13) gives $`N-L(W)\ge\exp(c_{\alpha,\delta}J)`$ for every active facet for all sufficiently large $`J`$, after decreasing the exponent. Every other normalized facet functional of $`P`$ takes a value strictly less than one at $`\mathbf1`$. Since $`W/N\to\mathbf1`$ uniformly, its deficit is bounded below by a positive multiple of $`N`$. The gauge of $`P`$ is the maximum of its normalized facet functionals. Thus $`W`$ is representable at the contracting coordinates by a real signed word on the fixed finite sites of $`P`$ at a cost below $`N`$ by an exponentially growing margin.

Use expanding cardinal polynomials as above to interpolate the remaining expanding errors, with zero values at all contracting places. A width $`m=2aJ+\lceil C_\alpha J\rceil+d`$ makes their total cost $`O_\alpha(1)`$. Indeed the outside target divided by $`|z|^{2aJ}`$ is at most $`(1+2|z|^{-2a})^J`$, and the fixed-site initial polynomial has coefficients $`O(N)`$. Increasing $`C_\alpha`$ handles each of the finitely many expanding places. The quotient rounding cost is $`O_\alpha(J^2)`$, absorbed by the margin, and $`m<n`$.

Discarding $`a/A_0`$ within $`\delta`$ of zero, one or the finitely many $`1/K_D`$ costs $`O_\alpha(\delta A_0+\ln J)`$ possible successes, by (4). For the other strides, exclude neighborhoods of the zero sets of (11) of arbitrarily small Haar measure. On their complements the signs are bounded away from zero, so the necessary and sufficient statements above agree. Equidistribution applies on any fixed interval of rescaled strides by subtracting two prefix counts. Let the sizes of the neighborhoods and $`\delta`$ tend to zero. This proves (12).

For the simultaneous requirement at $`qa`$, $`q\in Q`$, the coefficient of $`A_0`$ in (12) becomes

```math
 \sum_D
  \frac{\mu_G\{u\in D:u^q\in E_{D^q}\text{ for every }q\in Q\}}
       {\max_{q\in Q}(qK_{D^q})}.                                     \tag{15}
```

Indeed the power map sends $`D`$ onto its component $`D^q`$, carrying normalized component Haar measure to normalized component Haar measure. Every componentwise sign test above therefore still holds off a Haar-null boundary. The length cutoff for each $`qa`$ is divided by $`q`$ when counting $`a`$. The identity component again yields a strictly positive coefficient.

Fixed additive offsets are allowed in both simultaneous formulas. For a finite list of tests at $`q_\ell a+h_\ell`$ with $`q_\ell\ge1`$ and $`h_\ell\in\mathbb Z`$, replace each angular argument $`u^{q_\ell}`$ by $`g^{h_\ell}u^{q_\ell}`$ and its component by $`g^{h_\ell}D^{q_\ell}`$. The upper length cutoffs still use $`q_\ell`$ since the shifts are fixed. In (13) the extra factor $`b^{2h_\ell}`$ in the small parameter is fixed and positive. Consequently the count equals the resulting coefficient times $`(\ln J)/(2H)`$ or $`A_0`$, respectively, plus little-oh of the same unweighted scale. The coefficient can vanish for incompatible offsets. Omit the finitely many $`a`$ for which one of the tested strides is nonpositive. [Two shifted tests at Salem sources](when-two-nearby-quadratic-strides-both-have-affordable-returns.md) · [The planar case at a cubic source](how-often-two-nearby-strides-have-cheap-quadratic-returns-at-a-cubic.md)

At a real quadratic unit there is a single real contracting conjugate, with $`z^{2a}=b^{2a}`$ at every stride. On the contracting coordinate use the constant coefficient $`N(1-b^{2a}/2)^J`$. The margin left in the budget is at least $`cN\min(1,Jb^{2a})`$. For $`2aH\le J\ln2-3\ln J`$ this dominates $`J^2`$. The same expanding correction on $`2aJ+\lceil C_\alpha J\rceil+d`$ sites costs $`O_\alpha(1)`$ uniformly over these strides, and rounding costs $`O_\alpha(J^2)`$. Thus every such stride succeeds. Combining with (4) proves the error $`O_\alpha(\ln J)`$ in the quadratic formula.

## Reduction to primes

At a fixed reducing root in $`\mathbb F_p`$, any modular witness in the range $`2aJ<n`$ gives an algebraic integer difference with absolute norm at most $`(3^J+2^J)^dM(\alpha)^{n-1}`$. Indeed the two representing polynomials have degree at most $`n-1`$ and the indicated sum of coefficient one-norms. For fixed $`M(\alpha)<2`$ this bound is below $`2^n\le p`$ at all sufficiently large $`p`$. Since the kernel of the order reduction has index $`p`$, the algebraic difference is zero. The converse holds by reducing a witness. All possible successful native strides already obey $`2aJ=O_\alpha(J^2)<n`$ by (4). For the simultaneous tests (8) and (15), use the modular range $`2aJ\max Q<n`$.
