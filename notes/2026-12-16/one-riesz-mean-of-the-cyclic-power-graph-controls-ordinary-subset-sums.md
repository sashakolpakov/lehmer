# One Riesz mean of the cyclic power graph controls ordinary subset sums

For a prime $p$, a multiplier $x\in\mathbb F_p^\times$ and an integer $b\ge1$, take the Cayley multigraph of the additive group $\mathbb F_p$ with one generator pair $\pm x^j$ per position $0\le j<b$. Count repetitions. Its unnormalized positive Laplacian acts by
~~~math
 (\mathcal L f)(y)=\sum_{j=0}^{b-1}\bigl(2f(y)-f(y+x^j)-f(y-x^j)\bigr).
~~~
Fix an energy $0<E<1$. Let $N(E)$ count the eigenvalues at most $E$ with multiplicity, including zero. The normalized first Riesz mean of this spectral band is
~~~math
 T_E=\frac{\operatorname{Tr}(1-\mathcal L/E)_+}{N(E)}
     =\frac1{N(E)}\int_0^1 N(tE)\,dt .
~~~
Thus $0<T_E\le1$. It measures the mean distance below $E$ of eigenvalues in the band, divided by $E$. The positive part of a real number is its maximum with zero.

**If $T_E\ge\eta>0$, then $x$ is a root modulo $p$ of an integer polynomial from a finite list depending only on $E,\eta$.** This holds for every sufficiently large input at widths $b\to\infty$ with $3b\ln b\le\ln p$. Put $n=\lceil\log_2p\rceil$. If $\operatorname{ord}_p x\ge n$, the original $n$ positions have at least $p^{c(E,\eta)}$ distinct ordinary binary subset sums for some $c(E,\eta)>0$.

There is also a bound when the measured mean itself tends to zero. Take $b=\lfloor\log_2n\rfloor$, assume $\operatorname{ord}_p x\ge n$, and let $Y_n(x)$ count the ordinary subset sums. Define $L(t)=(\ln t/\ln\ln t)^3$ for large $t$ and $\mathcal D=\liminf_{\deg\alpha\to\infty}L(\deg\alpha)\ln M(\alpha)$ over nontorsion algebraic units. Along every sequence with $T_E\to0$ and $T_E>2/(b+1)$,
~~~math
            \liminf L(1/T_E)\frac{\ln Y_n(x)}{n}\ \ge\ \mathcal D\ \ge\ 9/4.
~~~
The same is true with $\ln Y_n(x)$ replaced by the negative logarithm of the largest endpoint probability for the sum of independent fair bits on the $n$ positions. The cutoff $T_E>2/(b+1)$ permits $\lfloor 2/T_E\rfloor=b$. [Louboutin's degree-height constant, as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2) · [Arithmetic lift and binary fiber estimate for two Euclidean balls](two-fixed-fourier-balls-force-a-bounded-polynomial-at-the-original-multiplier.md#when-the-ratio-between-the-two-counts-grows)

Conversely, on reductions of any fixed finite list of primitive irreducible integer polynomials with nonzero constant term and positive degree, one can choose a single sufficiently small $E>0$ such that $2/T_E-2$ rounds to the degree of the reducing member at every sufficiently large input. The proof gives estimates on $T_E$ at fixed $E$ as well.

## The arithmetic dimension forced by the first Riesz mean

Additive characters diagonalize $\mathcal L$. The eigenvalue indexed by $\xi$ is $4\sum_{j<b}\sin^2(\pi\xi x^j/p)$. Use an integral lift $u$ of $(1,x,\ldots,x^{b-1})$ and $\Lambda=\mathbb Z^b+\mathbb Z u/p$. In the cube $[-1/2,1/2]^b$ the centered sublevel body is
~~~math
 C_E=\left\{v:\ 4\sum_{j<b}\sin^2(\pi v_j)\le E\right\}.
~~~
Each coordinate in $C_E$ has absolute value at most $\arcsin(\sqrt E/2)/\pi<1/6$. The body is centrally symmetric and convex, since $\sin^2(\pi v)$ is convex on $[-1/4,1/4]$. Each frequency in the band has a unique representative in this body, so $N(E)=|\Lambda\cap C_E|$. Write
~~~math
             \beta_E=\frac{\sqrt E}{2\pi},\qquad
             \gamma_E=\frac{\arcsin(\sqrt E/2)}{\pi}.
~~~
For $0<t\le1$, $C_{tE}$ contains the Euclidean ball of radius $\sqrt t\,\beta_E$ and is contained in the ball of radius $\sqrt t\,\gamma_E$. The first follows from $|\sin z|\le |z|$. For the second, use monotonicity of $\arcsin(y)/y$ and the bound $|\sin(\pi v_j)|\le\sqrt E/2$. There is also a containment in the same body at the larger energy,
~~~math
                             C_{tE}\subseteq\sqrt t\,C_E .
~~~
Indeed $v/\sqrt t$ is in the centered cube by the preceding outer radius bound. At each coordinate, monotonicity of $\sin z/z$ for $0<z<\pi/2$ gives $\sqrt t\,|\sin(\pi v_j/\sqrt t)|\le|\sin(\pi v_j)|$.

Set $r=\lfloor2/T_E\rfloor\ge2$ and suppose $r\le b$. We claim that the $r$th Euclidean successive minimum satisfies
~~~math
                     \lambda_r(\Lambda)>h,\qquad h=\beta_E/(5r^3).
~~~
If $r$ independent lattice vectors had length at most $h$, their integer span $\Gamma$ would have a centered fundamental cell of radius at most $rh/2=\delta\beta_E$, where $\delta=1/(10r^2)$. Split $\Lambda$ into affine cosets of $\Gamma$. Each cell centered at an inner point in $C_{tE}$ lies in $(\sqrt t+\delta)C_E$ by convexity and the inner radius. In each affine plane, the cells centered at outer points in $C_E$ cover its section of $(1-\delta)C_E$. Indeed a cell center differs from every point in its cell by a member of the ball of radius $\delta\beta_E$, contained in $\delta C_E$.

For any centered symmetric convex body $C$, any affine $r$-plane $y+V$ with $y\perp V$ and $0<a\le A$, the $r$-volume of its section of $aC$ is at most $(a/A)^r$ times the volume of its section of $AC$. To see this, let $C_z=(C-z)\cap V$. Along a ray the section volume decreases with distance from the origin. For $0\le c\le1$, $C_{cz}$ contains the sum of $C_z,C_{-z}$ scaled by $(1+c)/2,(1-c)/2$, respectively. Their volumes agree by central symmetry, so Brunn–Minkowski gives $|C_{cz}|\ge |C_z|$ whenever the first section at $z$ is nonempty. Apply this with offsets $y/a,y/A$ and restore the scale factors.

Each cell has the same $r$-volume. Applying the section bound to the two dilates and summing over all cosets, or using the trivial bound when $\sqrt t+\delta>1-\delta$, gives
~~~math
 \frac{N(tE)}{N(E)}\le
          \min\left(1,\left(\frac{\sqrt t+\delta}{1-\delta}\right)^r\right).
~~~
The interval $t\ge(1-2\delta)^2$ has length at most $4\delta$. On its complement substitute $w=(\sqrt t+\delta)/(1-\delta)$, so $dt\le2w\,dw$. Integration gives $T_E\le 2/(r+2)+4\delta<2/(r+1)$. The strict comparison uses $r\ge2$ and $4/(10r^2)<2/((r+1)(r+2))$. But $2/T_E<r+1$ by the definition of $r$. This proves the successive-minimum claim. The value $2/(r+2)$ is exactly the mean deficit of squared radius for uniform volume in an $r$-dimensional Euclidean ball.

## From the successive minimum to ordinary growth

For bounded $r$ the two-ball arithmetic argument now applies from its transference step onward. Specifically, there are $b-r+1$ independent integer relations at $x$, with polynomial coefficient two-norm at most $b/h$. A common marked primitive irreducible $F$ divides them all by the resultant bound $(b^{3/2}/h)^b(b/h)^b<p$. Thus $d=\deg F\le r-1$. Projection onto the span of the shifts of $F$ gives $r-d$ independent normal vectors of length at most $\sqrt{r-d}/M(F)$. Lift these and use the $d$ independent short tangential vectors constructed by simultaneous pigeonholing in $b+d-1$ coordinates. With $q=\lfloor(p-1)^{1/(b+d-1)}\rfloor$, the construction requires $2^d b/h<q$ and gives
~~~math
 h<\lambda_r(\Lambda)\le
    \max\left(\frac{\sqrt b}{q},\frac{\sqrt{r-d}}{M(F)}+\frac{d\sqrt b}{2q}\right).
~~~
At bounded $r$ and $3b\ln b\le\ln p$, $q\ge b^{3-o(1)}$, so the tangential errors tend to zero. Thus $M(F)\le2\sqrt r/h$ eventually. The degree and coefficient bounds yield the finite list when $T_E\ge\eta$. The unbounded-order hypothesis excludes the cyclotomic members. On each remaining member a positive fraction of the $n$ positions lifts by the resultant bound, and gives exponential binary growth. [Transference, normal lifts, tangential mesh and finite-list growth](two-fixed-fourier-balls-force-a-bounded-polynomial-at-the-original-multiplier.md#from-the-two-counts-to-short-polynomial-relations)

At $b=\lfloor\log_2n\rfloor$, $r\le b$, the same inequalities hold uniformly. The resultant log bound is $O_E(b\ln b)=o(\ln p)$ and $\ln q\gg 2^b/b$, so $2^d b/h<q$ and $d\sqrt b/q=o(h)$. This yields $d<r$ and $M(F)\ll_E r^{7/2}$. If $F=\Phi_j$, the order of $x$ would divide $j\le2d^2<n$, which excludes this case under the stated order hypothesis.

For clarity, let $g$ denote either claimed normalized rate. At the width
~~~math
 k=\min\bigl(n,\lfloor(\ln p-d\ln n-1)/H\rfloor\bigr),
                         \qquad H=\ln M(F),
~~~
every binary equality lifts exactly, and $k/n\gg_E1/\ln(2r)$. For a monic unit polynomial the native largest-atom estimate gives $g\ge(k/n)I(H)$ with $I$ positive and increasing and $I(H)/H\to1$ at zero. For every other primitive irreducible the native sums are distinct, since a signed difference with zero ends removed has leading and constant coefficients $\pm1$, giving $g\ge(k/n)\ln2$. Appending the remaining independent positions cannot increase the largest atom. If $T_E\to0$ and $L(1/T_E)g$ stays bounded on a subsequence, then $g\ln(2r)\to0$. Thus $F$ eventually defines a nontorsion unit and $H\to0$. Now $k=n$, $d\to\infty$ and $g\ge(1-o(1))H$. Since $d<r\le2/T_E$, $L(d)\le(1+o(1))L(1/T_E)$. This proves the lower limit with $\mathcal D$. [Exact native binary fiber bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Recovering a fixed source degree from the same mean

On a finite list choose $E$ small enough that $\gamma_E\max_F\|F\|_2<1$. Every point in $\Lambda\cap C_E$ then pairs to zero with every shift of a reducing $F$. Its pairings are integers of absolute value below one. The resulting recurrence space has dimension $d$ and its lattice of phase vectors has covering radius $o(1)$ by the simultaneous pigeonhole construction. For each fixed $0<t\le1$, counting lattice points by their cells between the Euclidean comparison balls gives
~~~math
 \left(\frac{\beta_E}{\gamma_E}\right)^d t^{d/2}
 \le \liminf\frac{N(tE)}{N(E)}
 \le \limsup\frac{N(tE)}{N(E)}
 \le \left(\frac{\gamma_E}{\beta_E}\right)^d t^{d/2}.
~~~
The limits are along reducing roots of the member in question as $b\to\infty$ with $3b\ln b\le\ln p$. The mesh estimate is uniform over the finite list. The ratios are bounded by one. Integrating the limiting inequalities gives the same lower and upper factors $(\beta_E/\gamma_E)^d$ and $(\gamma_E/\beta_E)^d$ multiplying $2/(d+2)$ for the lower and upper limits of $T_E$. Since $\gamma_E/\beta_E=1+O(E)$ as $E\downarrow0$, one can choose a single fixed $E$ so both bounds imply $|2/T_E-2-d|<1/2$ eventually for every member. This proves the rounding assertion. The estimates allow sequences where the mean drops below $2/(b+1)$ and do not establish exponential growth at every multiplier.
