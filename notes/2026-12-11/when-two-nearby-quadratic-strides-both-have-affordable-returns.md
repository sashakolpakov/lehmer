# When two nearby quadratic strides both have affordable returns

At $n=\lfloor\log_2 p\rfloor$ put $j=\lfloor\log_3 n\rfloor$. A stride $a$ is successful at $x\in\mathbb F_p^\times$ if $(2-x^{2a})^j$ can be written on $1,x,\ldots,x^{n-1}$ with integer coefficients whose absolute values sum to at most $2^j$. Define native success in the same way at an algebraic integer $y$. Write $S_n(x)$ for the ordinary binary subset sums.

* Two successful strides a bounded distance apart force a uniform positive original support exponent at Salem labels. More generally, if original exponents tend to zero along such pairs, at least $16.086\ldots$ percent of the conjugates of their reciprocal labels must lie strictly off the unit circle in the limit. At a Salem label of degree $d$ and measure below two the total number of successful strides is $O(1+\ln(2j)/d)$, uniformly in the label.
* At each fixed Salem number the density of possible pairs of a given spacing is explicit. At Lehmer’s number the first consecutive successes occur at strides **12,032 and 12,033** for all sufficiently large windows. This holds at every sufficiently large reducing prime at natural width.
* For a fixed unit having no neutral conjugates and independent contracting angles, every fixed spacing occurs with positive density when one first lets the window grow. A uniform original exponent for two consecutive successes would give a uniform Mahler gap for this class.

## The angular gap and its arithmetic cost

Let $y$ be a reciprocal nontorsion algebraic unit. Suppose both $a$ and $a+q$ have native witnesses, with $a,q\ge1$. The argument below permits different positive powers $j$ at the two strides if the respective cost caps are $2^j$. For every conjugate $z=r e^{i\theta}$ put $b=\min(r,r^{-1})$. Applying the witnesses at the conjugate of modulus $b$ (using the reciprocal if necessary) gives

```math
                  |\cos(q\theta)|\ge b^{2(a+q)}/4.                    \tag{1}
```

Indeed at each stride $s$ the inside test is $|2-b^{2s}e^{\pm2is\theta}|\le2$. Squaring gives $\cos(2s\theta)\ge b^{2s}/4$. The two phases thus lie in the same centered arc of half-angle $\gamma=\arccos(b^{2(a+q)}/4)<\pi/2$. Their circular distance is at most $2\gamma$, giving (1).

Put $H=\ln M(y)$ and $d=[\mathbb Q(y):\mathbb Q]$. In particular the neutral conjugates avoid $|\cos(q\theta)|<1/4$. The full set satisfies

```math
     \sum_z \ln^+\!\frac1{4|\cos(q\arg z)|}\ \le\ 4(a+q)H .           \tag{2}
```

This follows by taking logarithms of (1) and using $\sum_z|\ln|z||=2H$. It also describes how far the conjugates in the excluded angular region must move radially to allow the pair.

Suppose $H\to0$ along distinct labels with successful pairs and $q$ in a fixed finite set. The degrees tend to infinity by Northcott and the absolute logarithmic heights $H/d$ tend to zero. Bilu’s equidistribution theorem gives Haar angular distribution. Pass to a subsequence with fixed $q$. The open set $|\cos(q\theta)|<1/4$ has relative angular length

```math
               \rho_0=\frac{2\arcsin(1/4)}{\pi}=0.1608612465\ldots .
```

Thus the lower limit of the fraction strictly off the circle is at least $\rho_0$. Also (2), applied first to the bounded truncations of its summand, gives $`\liminf 4(a+q)H/d\ge\int_0^{2\pi}\ln^+(1/(4|\cos t|))\,dt/(2\pi)>0`$. Both statements are uniform for finitely many choices of $q$. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

For the original prime counts fix $B,Q>0$. On the density-one prime set for simultaneous lifting, if $x$ has order above $n^2$ and $h=n^{-1}\ln|S_n(x)|$ is sufficiently small, then $x$ has a reciprocal nontorsion label with $H\ll h$. All successful strides at most $n^B$ lift to that label. Thus if $a,a+q\le n^B$ succeed for $q\le Q$ and a common inverse label has off-circle fraction at most $\rho_0-\epsilon$, then $h\ge c(\epsilon,Q)>0$. For Salem labels the same conclusion holds for every degree: the off-circle fraction is $2/d$ and bounded degrees have a positive Mahler floor. The prime threshold may depend on $B$. [Simultaneous lifting and the inverse bound](forcing-a-quadratic-return-by-choosing-the-stride.md#every-lifted-witness-places-the-conjugates-in-one-half-plane)

There is a uniform spacing bound even for unbounded $q$. If the off-circle fraction is at most $\rho_0-\epsilon$, then

```math
                             qH/d\ge c_\epsilon>0.                    \tag{5}
```

Apply the equidistribution argument to $y^q$ itself. The map from the conjugates of $y$ onto those of $y^q$ has constant fiber size, and powering preserves whether a point lies on the circle. All neutral conjugates of $y^q$ avoid the fixed region $|\cos\theta|<1/4$ by (1). If its height $qH/d$ could approach zero, its angular distribution would put mass $\rho_0$ in that region, contradicting the upper bound on the off-circle fraction. If the degrees of these powers stayed bounded, Northcott would already contradict a sequence of positive heights tending to zero.

For all Salem numbers of measure at most two the minimum distance between successive successful strides is therefore at least $c d/H$ with an absolute $c>0$. For $d\ge26$ we can take $\epsilon=\rho_0/2$ in (5), and the remaining labels form a finite set by Northcott. The last possible successful stride obeys $aH\ll\ln(2j)+\ln^+(1/H)$ absolutely: use the trace-norm endpoint for $d\ge6$ and the fixed-field endpoint on the finite quartic list. Also $1\le |P_y(1)|\le(\beta-1)^2 2^{d-2}\le 2^d H^2$ for a Salem number $\beta\le2$. Thus $\ln^+(1/H)\ll d$. Dividing the endpoint by the spacing proves the uniform count

```math
           \#\{a\ge1:a\text{ succeeds}\}\ll 1+\frac{\ln(2j)}d .        \tag{6}
```

In particular, at high-order prime marks with a common Salem inverse label, at least $\eta\ln(2j)$ successes below $n^B$ force $d=O_\eta(1)$ for all sufficiently large $p$. The finite-degree Mahler floor and $H\ll h$ give $|S_n(x)|\ge p^{c_\eta}$ on the simultaneous lifting set. This conclusion does not prescribe the gaps or the locations of the successful strides. [Uniform Salem endpoint](forcing-a-quadratic-return-by-choosing-the-stride.md#a-degree-bound-independent-of-the-stride-at-salem-sources)

## Counting pairs at a fixed Salem number

Fix a Salem number $\beta$, let $z_i=e^{i\theta_i}$ represent its $r$ neutral conjugate pairs, and let $q$ be fixed. Put $w=\arccos(1/4)/\pi$ and write $`\|t\|`$ for distance to the nearest integer. If any $|\cos(q\theta_i)|<1/4$, there are no native pairs of spacing $q$. Otherwise, with $H=\ln\beta$, the number of successful pairs satisfies

```math
    \#\{a\ge1:a,\ a+q\text{ both succeed at }\beta\}
      \sim \frac{\ln j}{2H}
                    \prod_{i=1}^r\left(w-\|q\theta_i/\pi\|\right).    \tag{3}
```

Equality $|\cos(q\theta_i)|=1/4$ would give the nonintegral rational $z_i^q+z_i^{-q}=\pm1/2$ as an algebraic integer, so the dichotomy is exhaustive. In turns, the two admissible neutral arcs for each $i$ have length $w<1/2$ and centers separated by $`\|q\theta_i/\pi\|`$. Their common length is the corresponding product factor. The powers of all the neutral angles equidistribute on their full product torus. Any successful $a$ satisfies $2aH\le\ln j+O_\beta(1)$. Conversely, if $2(a+q)H\le(1-\delta)\ln j$ and both neutral arc tests are strict by a fixed margin $\delta$, both strides succeed for all sufficiently large $j$ by fixed-field interpolation. Count the arc intersections in these two ranges, then let $\delta$ decrease to zero, to get (3). The same proof as for one stride transfers this count at every sufficiently large reducing prime when $\beta<2$ and the tested pairs satisfy $2(a+q)j<n$. [Single-stride endpoint, equidistribution and prime transfer](forcing-a-quadratic-return-by-choosing-the-stride.md#exactly-how-many-strides-work-at-a-salem-number)

As $q$ ranges over the positive integers, the density of spacings that occur for some sufficiently large window is $(2w)^r$. Indeed (3) and the exclusion criterion say exactly that every $`\|q\theta_i/\pi\|`$ must be below $w$; equidistribution gives the measure of this product of arcs.

At Lehmer’s number $\tau$ the four neutral traces $z_i+z_i^{-1}$ lie in $(-2,-3/2)$, $(-3/2,-1)$, $(-1,-1/2)$ and $(1/2,1)$. This follows from the alternating signs of the degree-five trace polynomial at the interval endpoints and its remaining root above two. Hence $|\cos\theta_i|>1/4$ for all four, and the product for $q=1$ is approximately $0.00005614045$. The first consecutive admissible strides are $12{,}032$ and $12{,}033$. The minimum neutral cosines at these two strides lie in $(0.3296,0.3297)$ and $(0.2545,0.2546)$ respectively. No two successes can be separated by exactly two strides: the trace in $(-3/2,-1)$ lies more precisely in $(-3/2,-7/5)$ by a sign change, so $|\cos(2\theta_i)|=|(z_i+z_i^{-1})^2/2-1|<1/4$ there. The longest possible run therefore has length two. Both tested inequalities at the consecutive pair have strict margin, so both native and modular witnesses exist for all sufficiently large windows, even though the prime exponent of the original support is only $\log_2\tau=0.2342\ldots$. The check below uses rational isolating intervals and integer interval arithmetic for $C_m(z+z^{-1})=z^m+z^{-m}$ to decide every neutral sign up to the first pair. [Exact check of all preceding strides](verify_first_consecutive_affordable_strides_at_lehmer.py) · [Original support size](moving-radicals-preserve-the-exact-cost-of-a-quadratic-trace-power.md#excluding-modular-savings-throughout-the-longer-range)

## When no conjugate lies on the circle

Let $y$ be a fixed nontorsion unit with no neutral conjugates. Take the arguments $\theta_1,\ldots,\theta_s$ of one conjugate from each **nonreal contracting complex-conjugate pair**. Assume $1,\theta_1/\pi,\ldots,\theta_s/\pi$ are rationally independent. For fixed $q\ge1$, call an integer $a$ admissible if both $a$ and $a+q$ succeed natively for every sufficiently large $n$, with the window allowed to depend on $a$. The natural density of admissible $a$ is

```math
               \prod_{i=1}^s\left(\frac12-\|q\theta_i/\pi\|\right)>0. \tag{4}
```

For a given stride $u$, at every contracting $z_i$ the exact necessary comparison is $\cos(2u\theta_i)\ge |z_i|^{2u}/4$. The real contracting conjugates pass strictly at every stride. At every expanding conjugate $z$ the normalized comparison $|2-z^{2u}|/|z|^{2u}<2$ holds for all large $u$. If all the contracting comparisons are strict at both chosen strides, the interpolation and rounding bound gives costs at most $2^j$ eventually: the exponential factor at each stride is strictly below two and the rounding error is $O_y((a+q)j)$. A failed comparison at an inside place makes success impossible. As $a$ grows, the inside thresholds tend to zero. Squeeze between arcs on which all the cosines exceed a fixed positive margin and their closed semicircles, apply equidistribution, and send the margin to zero. The two semicircles at each coordinate have overlap $`1/2-\|q\theta_i/\pi\|`$, positive by independence. This proves (4). It is an iterated-limit count; no uniform threshold in $a$ is assumed. [Integer interpolation bound](which-short-dual-characters-detect-the-coefficient-cost-of-a-chosen-residue.md#placing-real-coefficients-at-the-two-ends-of-the-window)

In particular, suppose a uniform estimate $|S_n(x)|\ge p^c$ held on a density-one set at all high-order $x$ with two consecutive successes below any given cap tending to infinity. Every unit in the class of (4) would satisfy $M(y)\ge 2^c$ (take $0<c<1$). Otherwise choose one fixed admissible pair. At the positive-density set of splitting primes, its native witnesses reduce for all large $p$, the order exceeds $n^2$ outside a density-zero set, and the fixed-field box count gives $|S_n(x)|\le p^{\log_2 M(y)+o(1)}$. This proves the implication. Formula (4) supplies witnesses throughout this class; establishing a uniform exponent for all signatures remains open. [Splitting primes, order and the box count](forcing-a-quadratic-return-by-choosing-the-stride.md#a-witness-at-every-fixed-algebraic-unit)
