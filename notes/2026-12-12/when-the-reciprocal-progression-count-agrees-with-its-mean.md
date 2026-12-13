# When the reciprocal progression count agrees with its mean

Let $n=\lceil\log_2 p\rceil$, $f=f(n)\to\infty$ with $f\le n^{1/3}$, $K=2^{\lceil n/f\rceil}$, and $r=1/(2K)$. For $y\ne0$ let $T(y)$ count ordered length-$`n`$ geometric progressions of distinct terms $z$ with both $|[z]_p|$ and $|[y/z]_p|$ at most $rp$. Write $\overline T=(p-1)^{-1}\sum_{y\ne0}T(y)$. For each fixed $\epsilon>0$, if either $\overline T$ or any $T(y)$ is at least $p^{1/2+\epsilon}$, then
```math
 \max_{y\ne0}\left|\frac{T(y)}{\overline T}-1\right|
                    \le \exp(-c_\epsilon n/f)                            \tag{1}
```
at every sufficiently large prime. Thus in the range relevant to a failure of Lehmer's conjecture, choosing the product after seeing the prime changes the count by at most this relative error. [Definition and Mahler exponent of the progression count](counting-long-geometric-progressions-on-one-modular-hyperbola.md)

There is a finite inverse inequality with an absolute constant $C$. If $T(y)\ge p^{1/2+\epsilon}$, the ratio of some progression in the count has a monic irreducible nontorsion unit recurrence $P$ of degree $d$ such that
```math
                 n\log M(P)+d(\log K-C)
                    \le \tfrac12\log(p/T(y))+O(1).                      \tag{2}
```
The constants in (2) are absolute once the prime is sufficiently large for the given $\epsilon$. Each degree costs only a constant in the error when inferring the measure at a finite prime. The uniform positive lower bound for $\log M(P)$ remains open.

## A lattice in the space of real initial values

For each ratio $x$ put $`B_x(s)=\{h:\|hx^j/p\|\le s,\ 0\le j<n\}`$, including zero, using distance to the nearest integer. An active ratio has order at least $n$ and a nonzero start in $B_x(r)$. The single-orbit theorem and its narrower-radius degree bound give a common monic irreducible unit recurrence $P$ of degree $d=O(f)$ and $M(P)<2$ at each active ratio. There are at most $\exp(O(f^2))$ such ratios. [Active-ratio bound and common recurrence](counting-long-geometric-progressions-on-one-modular-hyperbola.md#how-many-ratios-occur)

For an integer $m\ge d$, write $C_m(P)$ for the symmetric convex body in $\mathbb R^d$ consisting of first $d$ real readings whose continuation by $P$ has absolute value at most one through position $m-1$. Let $V_m(P)$ be its Lebesgue volume in these initial-value coordinates. Define the norm by the largest absolute reading through that position. The lattice
```math
       \Lambda_x=\mathbb Z^d+p^{-1}\mathbb Z(1,[x]_p,\ldots,[x^{d-1}]_p)
```
has covolume $1/p$. Whenever $`s\|P\|_1<1`$ and $s<1/2$, its points in $s C_m(P)$ correspond exactly to all frequencies whose $m$ readings are within $s$ of zero. Indeed every modular frequency gives its centered first $d$ readings. For a successful frequency each application of the recurrence is integral and has absolute value strictly below one, so it vanishes. Conversely a lattice point gives the correct modular initial values; its continuation respects multiplication by $x$ since $P(x)=0\bmod p$. Distinct points with readings in $[-s,s]$ cannot differ by a nonzero integer vector. These conditions apply at all the radii through $2r$ below because $`\|P\|_1\le 2^d M(P)`$.

Write $A$ for the shift of the initial values, taking $(v_0,\ldots,v_{d-1})$ to $(v_1,\ldots,v_d)$. It preserves $\Lambda_x$. For every $0\le j<d$ and every $m\ge d$ the operator norm of $A^j$ in the norm of $C_m(P)$ is at most $\exp(C_0d)$ with absolute $C_0$. Only the next $d$ readings need a bound. Restart from the last $d$ known readings normalized to magnitude at most one. Their generating series has denominator $\prod_\alpha(1-\alpha t)$ over the roots of $P$. The numerator has degree less than $d$ and each coefficient has magnitude at most $`\|P\|_1`$. The coefficient of degree $j<2d$ in the reciprocal denominator has magnitude at most $\binom{d+j-1}{j}2^j$, since each $|\alpha|<2$. This proves the claimed norm estimate, independent of $m$.

Let $\lambda_1$ denote the length of a shortest nonzero lattice vector in this norm and $\rho$ the covering radius. A shortest vector $v$ and $Av,\ldots,A^{d-1}v$ are linearly independent: they are rational vectors, and a rational dependence would contradict irreducibility of $P$ by Bézout. Rounding in their parallelepiped gives $\rho\le\exp(C_1d)\lambda_1$. If $b$ points lie in $r C_m(P)$, disjoint balls of radius $\lambda_1/2$ about them show $b\le(1+2r/\lambda_1)^d$. Alternatively Minkowski's first theorem gives $\lambda_1/r\le2(pr^d V_m(P))^{-1/d}$. In particular whenever either $b$ or $pr^d V_m(P)$ exceeds $p^\gamma$ for fixed $\gamma>0$,
```math
             \rho/r\le \exp(C_2d)\,p^{-\gamma/d}.                      \tag{3}
```
For $s>\rho$ the fundamental cells of the lattice bound the count in $s C_m(P)$ between $p(s-\rho)^d V_m(P)$ and $p(s+\rho)^d V_m(P)$. Nearest-point cells in this norm can be assigned measurably with ties resolved equivariantly. One may equivalently partition a fundamental domain according to a chosen nearest lattice point and translate the pieces. Thus on radially perturbing a large count there is a quantitative boundary estimate at the actual radius in the problem.

## Equidistribution on every hyperbola at a fixed ratio

Put $m=n$, $B=B_x(r)$, $b=|B|$. The contribution $R_x(y)$ at this ratio counts $h\ne0$ with both $h$ and $y x^{1-n}/h$ in $B$. Suppose $b\ge p^{3/4+\eta}$ for some fixed $\eta>0$. Set
```math
          u=(p^{3/2}/b^2)^{1/(d+1)},\qquad D=B_x(ur).
```
By (3), or its packing proof with $b$ itself, $\rho/(ur)\le\exp(-c\log p/d)$ with an absolute $c>0$ for large $p$: indeed $d=O(f)$, $d^2=o(\log p)$ and $b\le p$. We have $du=o(1)$. The cell estimate gives
```math
 \begin{split}
   |B_x((1\pm u)r)|&=b(1+O(du+d\rho/r)),
   \\ |D|&=u^d b(1+O(d\rho/(ur))).
 \end{split}
```
Make additive majorants and minorants by convolving $\mathbf1_{B_x((1\pm u)r)}$ with $\mathbf1_D/|D|$ in counting convolution. Their values are in $[0,1]$, and they bound $\mathbf1_B$ on the indicated sides by the triangle inequality. Their means are $b(1+O(du))/p$. By Parseval and Cauchy–Schwarz their squared additive Fourier norms (squared sums of the absolute normalized coefficients) are bounded by $|B_x((1\pm u)r)|/|D|\ll u^{-d}$. For any such function $W$, Weil's Kloosterman estimate bounds $\sum_{h\ne0} W(h)W(y x^{1-n}/h)$ within $`2\sqrt p\|W\|_A^2`$ of $(p-1)(\mathbb E W)^2$, uniformly in $y\ne0$. The choice of $u$ gives
```math
       R_x(y)=\frac{b^2}{p}
        \left[1+O\!\left(d\left(\frac{p^{3/2}}{b^2}\right)^{1/(d+1)}\right)\right]. \tag{4}
```
Replacing $b^2/p$ by $(b-1)^2/(p-1)$ gives the same estimate and centers it at its exact mean over $y$. [Kloosterman expansion and reversing the second orbit](counting-long-geometric-progressions-on-one-modular-hyperbola.md#reciprocal-pairs-at-each-active-ratio)

Sum (4) over ratios with $b\ge p^{3/4+\epsilon/8}$. Their relative errors are at most $\exp(-c_\epsilon n/f)$. The remaining active ratios together contribute at most $p^{1/2+\epsilon/4+o(1)}$ to either the count or its mean: the coarse majorant at radius $2r$ bounds each contribution by $\exp(O(f))(b^2/p+\sqrt p)$, and there are $\exp(O(f^2))$ ratios. The contribution of these remaining ratios is negligible at the precision in (1) whenever the count at one product or its mean is at least $p^{1/2+\epsilon}$. This proves (1).

## Bounding the volume by the first and last blocks

There is a useful uniform volume bound depending on the degree and $H=\log M(P)$:
```math
           (c/d)^d e^{-(m-1)H}\le V_m(P)
                    \le 4^d e^{-(m-d)H}\qquad (m\ge d).               \tag{5}
```
For the upper bound, any successful initial vector satisfies the $2d$ slab constraints from the rows of the stacked matrices $I,A^{m-d}$. The sum of the squares of their $d$-row minors is $\det(I+(A^{m-d})^\mathsf{T} A^{m-d})$. If $s$ is the number of expanding conjugates, the operator norm of the $`s`$th exterior power of $A^{m-d}$ is at least its spectral radius $M(P)^{m-d}$. The square root of the displayed determinant dominates this operator norm by singular values. Among the at most $4^d$ minors one therefore has magnitude at least $2^{-d}M(P)^{m-d}$. Its $d$ slab constraints alone enclose volume at most $4^d M(P)^{-(m-d)}$.

For the lower bound use coordinates $c_\alpha$ in the trace representation $v_j=\sum_\alpha c_\alpha\alpha^j$, with conjugate-paired coordinates. Require $|c_\alpha|\le 1/(d\max(1,|\alpha|^{m-1}))$ at each embedding. All readings then have absolute value at most one. In Lebesgue coordinates for real embeddings and real and imaginary parts of complex embeddings, this product of intervals and disks has volume at least $(c/d)^d M(P)^{-(m-1)}$. The change of variables to the first $d$ real readings has determinant of absolute value $`2^{r_2}\sqrt{|\mathop{\mathrm{disc}} P|}\ge1`$, by the Vandermonde formula, where $r_2$ counts the complex pairs. This proves (5).

For every active ratio with $b\ge p^{1/3}$, the cell estimate and (5) give $b\le 2p(4r)^d e^{-(n-d)H}$ for large $p$. For the coarse reciprocal-pair bound one may use $5^d$ in place of $5^{O(f)}$: all centered lifts through radius $2r$ obey $P$, giving the radius-doubling packing estimate in dimension $d$. Consequently for every active ratio and all $y$,
```math
          R_x(y)\le p\exp[-2nH-2d\log K+C_3d]
                                  +\sqrt p\exp(C_3d).
```
For $b<p^{1/3}$ the second term alone suffices. At degree $d$ there are at most $\exp(C_4d)$ possible sources and roots: use the bounded-measure polynomial count at the fixed cap $M(P)\le2$ and at most $d$ reduction roots per polynomial. [Dubickas and Konyagin, bound (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

To infer (2), sum only over ratios with a nonzero contribution. The square-root terms total $\sqrt p\exp(O(f))$. The remaining sum is bounded by $p$ times $\exp[-2\min_P(nH+d(\log K-C))]$ after increasing the absolute $C$ so that the degree weights sum to at most one. The minimum runs over recurrences of progressions actually counted at the chosen $y$. For $T(y)\ge p^{1/2+\epsilon}$ the square-root terms are at most $T(y)/2$ for sufficiently large primes, proving (2). In particular when $T(y)\ge p^{1-\delta}$ for fixed $0<\delta<1/2$, the degree of the inferred recurrence is at most $(\delta/2+o(1)) f$ and its log measure in base two is at most $\delta/2+O(1/n)$. Its degree consumes the displayed portion of the same budget.

## Recovering the exact degree and measure from one integer count

There is a slower choice of aperture at which the single aggregate count identifies a discrete arithmetic datum exactly. Take $F=\lfloor\sqrt{\log\log n}\rfloor$ for large $n$, and take $f=F$ in the definition of $K$. This remains one of the aperture choices equivalent to Lehmer. Suppose $T=T(y)\ge p^{1/2+\epsilon}$ at one product. Among the pairs
```math
 (d,M(P)),\qquad 1\le d\le F,\quad P\text{ monic irreducible nontorsion unit},
       \quad \deg P=d,\quad M(P)<2 ,
```
choose the pair whose $s(P)=\log M(P)+d\log2/F$ is nearest to $\log(p/T)/(2n)$. For all sufficiently large primes this specifies a **unique pair**. Its members are the degree and Mahler measure of recurrences of actual progressions at the prime. The fraction of ordered progressions whose recurrence has a different pair is $O_\epsilon(e^{-\sqrt n})$, uniformly in the chosen nonzero $y$. Several polynomials can have the same pair.

Here are the bounds proving that the rounding is unambiguous. Minimize $s(P)$ over the recurrences of ratios contributing at $y$, and denote the value by $s_0$. Inequality (2), the bound $d=O(F)$, and $\log K=n\log2/F+O(1)$ imply
```math
      n s_0\le\tfrac12\log(p/T)+O(F).
```
In particular a minimizer has degree at most $F$ and cost below $(1/4-\epsilon/3)\log2$ for large $p$ (when the hypothesis is possible). At any ratio in the count carrying such a minimizer, the volume lower bound (5) gives
```math
     p r^d V_n(P)\ge p\exp(-n s_0-O(F\log(2F)))\ge p^{3/4+\epsilon/4}.
```
By (3) this is the actual number of starts up to $1+o(1)$. Equation (4) then gives $T\ge p\exp(-2n s_0-O(F\log(2F)))$. Thus the error in the measured cost is $O(F\log(2F)/n)$ on both sides.

To separate the costs, $Z(P)=2^dM(P)^F$ is an algebraic integer. In fact $M(P)$ is up to sign a product of those roots outside the unit circle, by complex conjugation. It is a unit, its conjugates have moduli at most $M(P)<2$, and its degree is at most $2^d$ by counting subsets of roots. If $Z(P)=Z(Q)$, then $2^{\deg P-\deg Q}$ is an algebraic unit and the degrees must coincide, whence the measures coincide as positive real numbers. For distinct values with both degrees $O(F)$ the norm of the nonzero algebraic integer $Z(P)-Z(Q)$ is a nonzero rational integer. Its other conjugates are bounded by $2^{O(F)}$ in a compositum of degree at most $2^{O(F)}$. Taking logs and then applying the mean value theorem to $\log Z$ gives
```math
                |s(P)-s(Q)|\ge \exp[-\exp(CF)]\ge n^{-1/4}
```
for large $n$ with the prescribed $F$ and an absolute $C$ for the active degree range. The last exponent $1/4$ can be replaced by any fixed positive number. This separation dominates the measured cost error and applies to the finite search list whether or not a candidate has a root at $p$. The list itself can be enumerated using the integer coefficient bounds $|P_j|\le2\binom{d}{j}$.

Every contributing ratio of another degree-measure pair has cost at least $s_0+n^{-1/4}$. The bound before (2), summed on those ratios, gives at most $p\exp(-2n s_0-2n^{3/4}+O(F))+\sqrt p\exp(O(F))$ starts there. Comparison with the lower bound for $T$ proves the asserted exceptional fraction. Also $\overline T$ and all $T(y')$ are within the relative error in (1), so using any other product decodes the same pair. This identifies which arithmetic data carry the count at a prime while leaving the infimum over varying degrees undetermined.

## Measuring recurrence degree by widening the interval

Return to any of the initial apertures, including $f=n^{1/3}$. Let $T_s(y)$ denote the count at radius $s$, so $T_r(y)=T(y)$. For a fixed prime consider all ratios $x$ of order at least $n$ with a nonzero start at radius $\sqrt2 r$. Write $d_x$ for the degree of their recovered recurrence $P_x$ and set $a_x=p r^{d_x}V_n(P_x)$. There are $e^{O(f)}$ such ratios and $d_x\le D=O(f)$, by the same single-orbit argument with the interval enlarged by a fixed factor. Define the polynomial
```math
        S(z)=\sum_x \frac{a_x^2}{p}z^{d_x}.
```
For each fixed $\epsilon>0$ and every sufficiently large prime with $T_r(y)\ge p^{1/2+\epsilon}$,
```math
  \sup_{1\le z\le2}|T_{r\sqrt z}(y)-S(z)|
                 \le T_r(y)\exp(-c_\epsilon n/f).                       \tag{6}
```
The same absolute error works for the total of the absolute discrepancies taken separately at each degree.

Indeed separate the ratios at $a_x=p^{3/4+\epsilon/8}$. Above this threshold the volume comparison (3) and the reciprocal estimate (4) apply at every radius $r\sqrt z$. They approximate the individual count by $(a_x^2/p)z^{d_x}$ with relative error at most $\exp(-c_\epsilon n/f)$. At $z=1$ the sum of these main terms is at most $(1+o(1))T_r(y)$. Passing to $z\le2$ costs at most $2^D$, absorbed by decreasing $c_\epsilon$ since $f^2=o(n)$. For the smaller $a_x$ the volume proxy at any of the radii is at most $2^{D/2}p^{3/4+\epsilon/8}$. The actual number of starts is either below $p^{1/3}$ or within $1+o(1)$ of its proxy by (3). Thus the coarse reciprocal estimate bounds the sum of the remaining counts and proxies squared over $p$ by $p^{1/2+\epsilon/4+o(1)}$. The same lattice and packing arguments apply at the fixed multiple $2\sqrt 2r$. This proves (6) by summing absolute errors before grouping by degree.

For any integer upper bound $D\ge1$ on these degrees with $D=O(f)$, interpolate the $D+1$ integer counts at $z_j=1+j/D$, $0\le j\le D$. The resulting polynomial's coefficient of $z^k$ differs from the number of progressions at the original radius with recurrence degree $k$ by at most $T_r(y)\exp(-c'_\epsilon n/f)$. Indeed each Lagrange numerator has coefficient sum in absolute value at most $3^D$ and the denominator at node $j$ has magnitude $j!(D-j)!/D^D$. Thus interpolation multiplies the absolute error by at most $3^D D^D 2^D/D!\le(6e)^D$. This is absorbed because $f^2=o(n)$. The degree estimates use aggregate finite-field counts alone.

There is also a direct test with just two radii. On any sequence of primes and products for which $T_r(y)=p^{1-o(1)}$, one must have
```math
                         T_{\sqrt 2r}(y)/T_r(y)\longrightarrow\infty.   \tag{7}
```
Fix any integer $j$. There are only finitely many possible recurrences of degree at most $j$, since $M(P)<2$. Each is nontorsion, so each has $M(P)>1$. The individual upper bound preceding (2) makes their total contribution $O_j(p^{1-c_j})$ for some $c_j>0$. Hence the proportion in degrees at most $j$ tends to zero. By the absolute discrepancy estimate these degrees likewise account for $o(T_r(y))$ in $S(1)$. Each term of higher degree is multiplied by at least $2^{j+1}$ at $z=2$. Equation (6) therefore gives a lower limit for the ratio of at least $2^{j+1}$, for every fixed $j$. This proves (7).

In particular a uniform constant bound on this two-radius ratio whenever $T_r(1)\ge p^{1-\eta}$, for any fixed $0<\eta<1/2$, would imply Lehmer's conjecture. Indeed its failure would, by the progression-exponent identity, give a sequence as in (7). The needed constant bound remains open. Equation (7) specifies a finite-group expansion property that any sequence violating the conjecture must exhibit.

This required expansion can be quantified. Put $\delta=1-\log T_r(y)/\log p$. Along every sequence with $\delta\to0$, for an absolute $c>0$ and all sufficiently large primes,
```math
        \log\log\frac{T_{\sqrt 2 r}(y)}{T_r(y)}
                      \ge c\,\delta^{-1/3}\log(1/\delta).                \tag{8}
```
First (2) and $d\ge1$ imply $\delta\gg1/f$, in particular $\delta>0$ eventually. The original per-ratio upper bound, summed over the $e^{O(f)}$ active ratios with $H=\log M(P)\ge\delta\log2$, contributes at most $p\exp(-2n\delta\log2+O(f))+\sqrt p\exp(O(f))=o(T_r(y))$. Here $\delta n\gg n/f\gg f$. All the remaining ratios satisfy $H<\delta\log2$. Dobrowolski's lower bound gives $H\gg(\log\log d/\log d)^3$ in large degree, and finiteness excludes bounded degree as $\delta\to0$. Writing $u=\log d$, one obtains $u/\log u\gg\delta^{-1/3}$. In particular $u\gg \delta^{-1/3}\log(1/\delta)$. [Dobrowolski's lower bound for non-torsion algebraic integers](https://doi.org/10.4064/aa-34-4-391-401)

Almost all of $T_r(y)$ thus lies in degrees at least $J=\exp(c_1\delta^{-1/3}\log(1/\delta))$ for some absolute $c_1>0$. The uniform sum of absolute discrepancies in (6) gives the same conclusion for $S(1)$. At $z=2$ those terms gain a factor at least $2^J$. Applying (6) once more and taking two logarithms proves (8), decreasing the constant if necessary. In particular it would suffice to bound the ratio from above by $\exp(C\delta^{-A})$ for some fixed $A,C>0$ at every sufficiently large prime with $0<\delta<\delta_0$, for any fixed $\delta_0>0$ and $y=1$. Such an upper estimate would contradict (8) along any sequence violating Lehmer. Proving this purely finite-field upper estimate is the unresolved step in this criterion.

The available upper bound retains a factor of $f$. More precisely, (5) and the polynomial count at each degree show that the coefficient of $z^d$ in $S$ is at most $p\exp(-B d)$ with $B=2\log K-C_2$ for an absolute $C_2$. Set $m=\lfloor\log(p/T_r(y))/B\rfloor$. The contribution of degrees at most $m$ to $S(2)$ is at most $2^m S(1)$. For the rest, the geometric series starts at $p\exp(-B(m+1))2^{m+1}\le T_r(y)2^{m+1}$ and has ratio $2e^{-B}$. By (6),
```math
   \log\frac{T_{\sqrt2r}(y)}{T_r(y)}
          \le \frac{(\log2)\log(p/T_r(y))}{2\log K-C_2}+O(1).          \tag{9}
```
Along $\delta\to0$ this is at most $(1+o(1))(\log2)\delta f/2+O(1)$. Thus the dependence on the interval parameter is explicit in the current upper bound.

## Removing recurrences obtained by substituting a power

Say a recurrence is obtained by substitution if $P(X)=Q(X^k)$ for some $k\ge2$ and integer polynomial $Q$. Whenever $T_r(y)\ge p^{1/2+\epsilon}$, the proportion of counted progressions with such a recurrence is at most $\exp(-c_\epsilon n/f)$ at every sufficiently large prime. This also holds at the original $f=n^{1/3}$.

It suffices to treat ratios with $b_x=|B_x(r)|\ge p^{3/4+\epsilon/8}$, since the complementary total was bounded in proving (1). Write $d'=d/k$ and $v=x^k$. The polynomial $Q$ is monic, irreducible and a nontorsion unit polynomial. Its log measure equals $H=\log M(P)$ by the root formula under substitution. The upper volume estimate for $b_x$ gives $H\le(1/4-\epsilon/10)\log2$ for large $p$. The reduction $v$ is a root of $Q$. It has order at least $n$ because otherwise $p$ would divide a nonzero integer $|N(\beta^j-1)|\le 2^{d'}M(Q)^j<p$ for a root $\beta$ of $Q$ and some $1\le j<n$.

Use (5) to compare the two volume proxies at radius $r$. This gives
```math
                \frac{p r^{d'}V_n(Q)}{p r^d V_n(P)}
                      \ge K^{d-d'}\exp(-C d\log(2d)).
```
Here $d'\le d/2$ and $\log K\gg n/f\gg\log(2d)$, so the ratio is at least $\exp(c d n/f)$. The volume and count agree up to $1+o(1)$ at $x$ and then also at $v$ by (3), applied directly to the marked polynomial $Q$. Equation (4) now gives $R_x(y)\le\exp(-c d n/f)R_v(y)$; the second count is positive and belongs to $T_r(y)$ since $v$ has order at least $n$. Choose one admissible $k$ per ratio $x$. Every $v$ has at most $\sum_{2\le k\le O(f)} k=O(f^2)$ preimages, since $x^k=v$ has at most $k$ solutions. Summing the comparison therefore proves the assertion.

As a consequence, except for the same proportion, the ratio $x$ of an original progression cannot have even one nonzero narrow start at $x^q$ for **any** prime $q$ in $[\sqrt f,2\sqrt f]$. Indeed a powered start would give a second bounded-measure recurrence. The common-root resultant and relative-norm argument force $P(X)=Q(X^q)$ because $qf=o(n)$ and $q(\log\log f/\log f)^3\to\infty$. The exclusion holds simultaneously for every prime in this interval because every exception already belongs to the single substitution class bounded above. Thus long progressions may be numerous while their own ratios admit none of these powered progressions. [Resultant and relative norm argument](when-a-prime-power-test-excludes-every-narrow-geometric-progression.md#the-two-native-recurrences)
