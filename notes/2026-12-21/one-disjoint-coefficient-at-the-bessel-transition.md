# One disjoint coefficient at the Bessel transition

Let $\theta$ be a nontorsion algebraic unit with $0<H=\ln M(\theta)\le 1/20$. Use natural logarithms. Put

~~~math
 z=\frac{e^H-1}{2},\qquad b=\frac{1-e^{-H}}{2},
 \qquad k=k_n=\lfloor nb/2\rfloor .
~~~

Write $A_{n,j}$ for the number of ordered pairs of **disjoint subsets** of $`\{0,\ldots,n-1\}`$ of size $j$ each, with equal sums of the powers $\theta^i$. Each site is used at most once in the pair. Define

~~~math
                  C=\lim_{n\to\infty}\frac1n\ln(A_{n,k}z^{2k}).
~~~

We prove existence at this exact integer, including eventual positivity. All width limits below are taken at a fixed unit. Error bounds as $H\to0$ are uniform in the unit.

## Two pressure errors

Let $y$ be a Haar character of the additive group $\mathbb Z[\theta]$, with values modulo one. Set $u_i=2\pi y(\theta^i)$. Use the [scalar pressure and its transform](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#two-scalar-transforms) and the [signed word normalization](../2026-12-19/the-critical-pressure-in-bounded-expanding-dimension.md#a-uniform-theorem-for-signed-words),

~~~math
 \begin{aligned}
 P_1(t)&=\lim_n n^{-1}\ln\mathbb E\exp\left(t\sum_{i\lt n}\cos u_i\right),

 \\ R(w)&=\lim_n n^{-1}\ln\mathbb E\prod_{i\lt n}(1+2w\cos u_i).
 \end{aligned}
~~~

Write $B_j(t)$ for the modified Bessel function of integer order $j\ge0$, the $j$-th Fourier coefficient of $e^{t\cos u}$. Set $p_0(t)=\ln B_0(t)$ and let $\tau$ solve $\tau-p_0(\tau)=H$. Define the maximal deviations

~~~math
 \begin{aligned}
 D&=\sup_{t\ge0}\left(P_1(t)-\max\{p_0(t),t-H\}\right),
 \\ D_{\pm}&=\sup_{0\le w\le1/2}
          \left(R(w)-(\ln(1+2w)-H)_+\right).
 \end{aligned}
~~~

Both deviations inside the suprema are nonnegative. We obtain

~~~math
 \boxed{\begin{aligned}
  0\le C&\le D_{\pm}=R(z)\le 2C,
  \\ D&=P_1(\tau)-p_0(\tau)\le D_{\pm}+O(H^3),
  \\ C&\le D+H^2/8+O(H^3),
  \\ C&\le P_1(H)-H^3/24+O(H^4).
 \end{aligned}}                                                     \tag{1}
~~~

In particular $C=O(H^2)$, $P_1(H)=O(H^2)$ and $D=O(H^2)$ are equivalent along any sequence with $H\to0$. The known [first-order law](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#bounds-as-the-measure-decreases) gives $C=o(H)$. Proving $C=o(H^2)$ would give the sharper uniform transition

~~~math
     P_1(t)=\max\{p_0(t),t-H\}+o(H^2)\qquad(t\ge0).
~~~

The converse at this finer scale does not follow from (1). Below we give a two-way test at the **same integer** using lists with repetitions. The [real expanding conjugate estimate](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates) already gives a sharp transition for Salem numbers. The comparisons here impose no condition on the number or arguments of expanding conjugates.

## The balanced signed coefficients

Set

~~~math
 Q(v)=\lim_n n^{-1}\ln\sum_j A_{n,j}(ze^v)^{2j}
                       \qquad(v\in\mathbb R).
~~~

Concatenation of pairs on disjoint consecutive blocks gives supermultiplicativity in $n$ of the sum. The empty pair and the bound $(1+2ze^v)^n$ give existence and finiteness. Thus $Q$ is convex. For $w=ze^v\le1/2$, insert a common angle $\phi$ in all factors of the integral defining $R(w)$. The integral is a nonnegative trigonometric polynomial of degree at most $n$ in $\phi$. Its Fourier coefficients are nonnegative by character orthogonality. Its constant coefficient is exactly the sum in $Q$, since angle averaging balances the numbers of the two signs. Each coefficient has modulus at most the constant coefficient by nonnegativity of the polynomial. Thus its value at zero lies between this constant coefficient and $2n+1$ times as much. This proves existence of $R(w)$ and $Q(v)=R(w)$ in this range.

The lower bound $R(w)\ge0$ follows from the empty word. For the other lower bound use the [small box about the zero character](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#from-a-scalar-tail-to-all-four-readings). For fixed $\epsilon>0$ the probability that all $\cos u_i\ge1-\epsilon$ is at least $c_{\theta,\epsilon}e^{-nH}$. Send $\epsilon$ to zero to get $R(w)\ge\ln(1+2w)-H$. The function $R$ increases weakly by positivity of the coefficients. For $0\le w\le w'\le1/2$, comparison of each factor after division by its value at angle zero gives

~~~math
 R(w')-\ln(1+2w')\le R(w)-\ln(1+2w).
~~~

This proves $D_{\pm}=Q(0)$.

Let $K$ be the closure of the points

~~~math
 \left(\frac jn,\frac1n\ln(A_{n,j}z^{2j})\right)
                        \qquad(A_{n,j}>0)
~~~

and let $c(a)$ be the upper boundary of $K$ at first coordinate $a$. The set is compact since the second coordinates lie between $\ln z$ and $H$. Repeating any two blocks in prescribed limiting proportions gives points with limiting first coordinate the corresponding convex combination and second coordinate at least the same combination of the two rates. This uses the injection obtained by concatenating, since the cut positions are fixed. By approximation and compactness the projection is an interval $`[0,a_*]`$ and $c$ is upper semicontinuous and concave. The sum defining $Q$ has only $O(n)$ terms, and any one term can be repeated, so

~~~math
 Q(v)=\max_{0\le a\le a_*}(c(a)+2av),\qquad
 c(a)=\inf_{v\in\mathbb R}(Q(v)-2av).                               \tag{2}
~~~

The second equality follows by supporting lines, extending $c$ by $-\infty$ off the interval. Endpoint supporting lines with unbounded slope are obtained by a limit.

We claim $c(b)\ge0$. For $v\le0$ we have $Q(v)\ge0$. For $0\le v\le2$, $2ze^v<1$ and the lower bound on $R$ gives

~~~math
 Q(v)\ge\ln(1+2ze^v)-H\ge 2bv
~~~

by the tangent at zero. Also $Q(0)\le H$ and $Q(2)\ge\ln(1+7H)-H\ge4H$, since $H\le1/20$. The secant slope is therefore at least $3H/2>2b$, so the same linear lower bound holds for $v>2$ by convexity. This proves the claim by (2). On the other hand $Q(v)\le\ln(1+2ze^v)$ gives $c(0)=0$. For small positive $v$ the factor comparison gives

~~~math
 Q(v)-Q(0)\le\ln(1+2ze^v)-H .
~~~

Every maximizer $a$ at zero in (2) consequently has $a\le b$. By concavity between a maximizer and the appropriate endpoint of $[0,b]$,

~~~math
               Q(0)/2\le c(b/2)\le Q(0).                            \tag{3}
~~~

## Hitting the exact integer

First there is a nonzero polynomial with coefficients in $`\{0,1,-1\}`$ vanishing at $\theta$. Indeed the $2^n$ binary words have at most $O_\theta(n^d e^{nH})$ readings, where $d$ is the degree. In the embedding space of the order each modulus is at most $n\max(1,|\sigma\theta|^n)$, giving this lattice count by adjoining a bounded fundamental cell. Use $H<\ln2$ and subtract two equal readings.

Remove initial zero coefficients. If the two end signs differ, multiply by $1-X^M$ with $M$ larger than the degree, giving a ternary polynomial with equal end signs. Call the resulting polynomial $F$, put $l=\deg F$ and let $r$ be its number of nonzero coefficients. For $L>l$ the polynomial $(1-X^L)F$ gives a balanced disjoint pair of size $r$ per side. For $L=l$ exactly the two meeting end coefficients cancel, giving size $r-1$ per side. Thus every sufficiently large size is attainable in some finite width by concatenation.

Fix $`0<a<a_*`$. We show convergence at $j=\lfloor na\rfloor$ to $c(a)$. Compactness gives the upper limit bound. For a small $\eta>0$ choose a fixed block $(N,J)$ of density within $\eta^2$ of $a$ and rate at least $c(a)-\eta$. Use $\lfloor(1-\eta)n/N\rfloor$ copies of it. The remaining width $m$ satisfies $m/n\to\eta$ and the remaining size $j'$ has $j'/m=a+O(\eta)+o_n(1)$. Fix another attainable block $(N',J')$ of density strictly greater than $a$, chosen before $\eta$. For sufficiently small $\eta$ the remaining density is bounded strictly between zero and $J'/N'$.

Choose $R_0$ such that all sizes at least $R_0$ are attainable. Use $\lfloor(j'-R_0)/J'\rfloor$ copies of the second block. Their total width is smaller than $m$ by a positive proportion of $m$. The remaining size lies in $[R_0,R_0+J')$ and can be supplied in bounded width. Pad with zeros. The added blocks contribute rate at least $\ln z$ per remaining site. The lower limit is therefore at least $(1-\eta)(c(a)-\eta)+\eta\ln z$. Let $\eta$ decrease to zero. In particular $C=c(b/2)$ since $`a_*\ge b>0`$. This proves the first line of (1).

## Comparing the two crossings

The [two lower bounds on the pressure](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#a-direct-improvement-on-the-straight-line) are $p_0(t)$ and $t-H$. The derivative $p_0'(t)$ is a tilted mean of $\cos u$ strictly below one, so the crossing is unique. Existence follows from $p_0(t)\le t^2/4$ by the series below, evaluated at $2H$. The expansion $p_0(t)=t^2/4+O(t^4)$ gives $\tau=H+H^2/4+O(H^3)$.

The function $P_1(t)-p_0(t)$ is nondecreasing. In fact its finite integral after normalization counts all returning integer words with weights $B_{|j|}(t)/B_0(t)$ per digit $j$. For $j\ge1$, the ratio $r_j=B_j/B_{j-1}$ satisfies

~~~math
 r_j'=1-\frac{2j-1}{t}r_j-r_j^2,\qquad
 B_j(t)=\sum_{h\ge0}\frac{(t/2)^{2h+j}}{h!(h+j)!}.
~~~

The differential identity follows by differentiating the series. The derivative is positive near zero and at any positive zero of the derivative we would have $r_j''=(2j-1)r_j/t^2>0$, ruling out a first zero. Multiply the ratios to obtain monotonicity for each digit weight. Since $P_1(t)-t$ is nonincreasing by pointwise comparison, the largest deviation is at $\tau$. In fact $D>0$. On a fixed block the zero word and the coefficients of the minimal polynomial give total normalized weight strictly larger than one, and such blocks can be concatenated.

For $f(u)=1+2z\cos u$ the key comparison is uniform in the angle,

~~~math
 \tau\cos u-p_0(\tau)
   =(1-H/4)\ln f(u)+(H/4)\ln f(2u)+O(H^3).                         \tag{4}
~~~

Indeed with $x=\cos u$ we have $\ln f(u)=Hx+H^2(x-x^2)/2+O(H^3)$. The double angle cancels the entire quadratic term in $x$. Sum (4) over the sites and apply Hölder with the displayed weights. Doubling a Haar character preserves Haar probability because the character group is a torus. The two integrals on the right therefore coincide, proving $D\le R(z)+O(H^3)$.

For the converse retain only the balanced disjoint returns of size $k$ in the normalized Bessel integral. This gives the exact inequality for every $t>0$,

~~~math
 C\le P_1(t)-p_0(t)+b\ln\frac{zB_0(t)}{B_1(t)}.                     \tag{5}
~~~

At $t=\tau$ the logarithm is $H/4+O(H^2)$. At $t=H$ use $B_1(t)/B_0(t)=t/2-t^3/16+O(t^5)$ to get

~~~math
 \ln\frac{zB_0(H)}{B_1(H)}=H/2+H^2/6+O(H^3),\qquad
 b=H/2-H^2/4+O(H^3).
~~~

Subtracting $p_0(H)$ gives the last line of (1). In particular $C<P_1(H)$ for sufficiently small $H$.

## A two-way estimate with repetitions at the same integer

Let $L_{n,k}$ count pairs of ordered lists of length $k$ with equal readings, allowing all repetitions and overlaps. Define

~~~math
 C_{\rm list}=\lim_n\frac1n\ln
       \frac{L_{n,k}(\tau/2)^{2k}}{(k!)^2 B_0(\tau)^n},
 \qquad s=\frac b\tau,\qquad m=p_0'(\tau).
~~~

For sufficiently small $H$ we have $m<s<1$ and

~~~math
 \boxed{\displaystyle
 \min\left\{\frac{s-m}{1-m},\frac{1-s}{1-m}\right\}D
                      \le C_{\rm list}\le D.}                        \tag{6}
~~~

The factor tends to $1/2$. Thus $D$ and this single normalized coefficient admit equivalent upper bounds at every error scale, including $o(H^2)$.

Indeed let $I_1$ be the [scalar tail cost](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#from-a-scalar-tail-to-all-four-readings), with endpoints defined by continuity. The coefficient counts the $2k$-th moment of $|\sum_{i<n}e^{\mathrm i u_i}|$ by orthogonality. The modulus tail costs $I_1(v)$ for $0<v<1$. Using $2k/n\to b$ and Stirling gives

~~~math
 C_{\rm list}=b(1+\ln(\tau/b))-p_0(\tau)
                   +\sup_{0\lt v\le1}\{b\ln v-I_1(v)\}.
~~~

For the lower bound restrict the normalized modulus to be at least $v$. For the upper bound split $[\epsilon,1]$ by a finite mesh, using the left endpoint for the probability and the right for the moment. The part below $\epsilon$ contributes at most $\epsilon^{2k}$ to the normalized moment. Refine the mesh and send $\epsilon$ to zero. This proves existence. The upper bound in (6) follows by retaining this coefficient in the positive series obtained by averaging $\exp(\tau\sum_i\cos(u_i+\phi))$ over $\phi$. Removing the common phase can only increase the integral by Fourier positivity.

Set $\delta(v)=\tau v-I_1(v)-p_0(\tau)$. Substituting $v=s$ gives $C_{\rm list}\ge\delta(s)$. This concave function has maximum $D$ by scalar duality. At $1$ it is nonnegative since $I_1(1)\le H$. At $m$ it is nonnegative since $P_1\ge p_0$ and $p_0$ has slope $m$ at $\tau$. A maximizer lies in $[m,1]$. Indeed the right derivative of $P_1$ at $\tau$ is at least $m$ by monotonicity of $P_1-p_0$, and equals the largest maximizing slope in $P_1(t)=\max_{0\le v\le1}(tv-I_1(v))$. The latter follows by taking a limit of maximizing slopes at $t\downarrow\tau$ and using compactness. Interpolation with the two endpoints gives (6).

## The cost of a single band with relative precision

Write $E=\delta(1/2)=\tau/2-p_0(\tau)-I_1(1/2)$. In particular

~~~math
 E=H/2-H^2/8-I_1(1/2)+O(H^3).
~~~

The following estimates distinguish the excess over the quadratic prediction from the full deficit below the straight line.

~~~math
 \boxed{\begin{aligned}
 C_{\rm list}&=E+O(HE+E^2/H),
 \\ E-O(H^3)&\le C\le E+H^2/8+O(H^3+E^2/H).
 \end{aligned}}                                                     \tag{7}
~~~

In particular the list coefficient gives $E$ with relative error tending to zero. Whenever $E/H^2\to\infty$, both coefficients are asymptotic to $E$.

Indeed $E\asymp D$ in the sense of two-sided inequalities by the same interpolation as in (6), now at $1/2$. Also $D=o(H)$ by (1) and the first-order law. Concavity, nonnegativity at $m$ and $1$, and the upper bound $D$ imply that every supporting slope of $\delta$ near $1/2$ has magnitude $O(E)$. The formula for the list coefficient reads

~~~math
 C_{\rm list}=\sup_{0\lt v\le1}
     \{\delta(v)-\tau(v-s-s\ln(v/s))\}.
~~~

The expression in parentheses is at least $s(v-s)^2/2$ by its second derivative. Bound $\delta$ by a supporting line at $s$ and optimize the resulting quadratic. This gives $C_{\rm list}=\delta(s)+O(E^2/H)$, proving the first line since $s=1/2+O(H)$.

For the disjoint lower bound let $v$ minimize $Q(v)-bv$ in (2) at $a=b/2$. Such a minimizer exists since $Q(v)-bv\ge b|v|$, which also gives $|v|\le C/b=o(1)$. Write $h=\ln(1+2ze^v)$ and let $t$ solve $t-p_0(t)=h$. Thus $h\sim H$, $t\sim H$. Comparison (4) works with $H,z,\tau$ replaced by $h,ze^v,t$ on the same torus, since it is a pointwise Taylor estimate followed by Hölder. Hence

~~~math
 \begin{aligned}
 C&\ge P_1(t)-p_0(t)-bv-O(H^3)
  \\ &\ge E+\tfrac12(h-H-2bv)-\tfrac12(p_0(t)-p_0(\tau))-O(H^3).
 \end{aligned}
~~~

As a function of $v$ near zero, $h$ has derivative $2b$ at zero and second derivative bounded below by a positive constant times $H$. Also $|t-\tau|=O(H|v|)$ and $|p_0(t)-p_0(\tau)|=O(H^2|v|)$. Completing the square proves the lower bound.

For the upper bound choose a supporting slope $t$ of $I_1$ at $1/2$. Then $t=\tau+O(E)$ by the slope bound on $\delta$, and $P_1(t)=t/2-I_1(1/2)$. In (5) this gives

~~~math
 C\le G(t)-I_1(1/2),\qquad
 G(u)=u/2-p_0(u)+b\ln\frac{zB_0(u)}{B_1(u)} .
~~~

The series above give $G'(\tau)=1/2-b/\tau+O(H)=O(H)$ and $G''(u)=O(1/H)$ for $u\sim H$. At $\tau$ the right side of the bound on $C$ equals $E+H^2/8+O(H^3)$. Taylor expansion costs $O(HE+E^2/H)$ and $2HE\le H^3+E^2/H$, proving (7).

### Other fixed thresholds

For fixed $0<r<1$ replace $k$ by $\lfloor nbr\rfloor$ in both coefficients, denoting the resulting rates by $C(r)$ and $C_{\rm list}(r)$. The same proof gives, with $E_r=\delta(r)$,

~~~math
 \begin{aligned}
 C_{\rm list}(r)&=E_r+O_r(HE_r+E_r^2/H),
 \\ E_r-O_r(H^3)&\le C(r)\le E_r+rH^2/4+O_r(H^3+E_r^2/H).
 \end{aligned}                                                       \tag{8}
~~~

Indeed $br$ is interior to $`[0,a_*]`$. The list calculation now uses $s=2br/\tau=r+O_r(H)$ and $E_r\asymp_r D$ by interpolation. For the disjoint lower bound minimize $Q(v)-2brv$, which is at least $2b\min(r,1-r)|v|$. The two correction terms are now $r(h-H-2bv)-(1-r)(p_0(t)-p_0(\tau))$, so the same square completion applies. For the upper bound replace $u/2$ by $ru$ and $b$ by $2br$ in $G$, and use a supporting slope at $r$. Its logarithmic contribution at $\tau$ is $rH^2/4+O_r(H^3)$.

In particular the [energy exponent of a whole band](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#the-finite-sets-and-their-limiting-rates) with lower threshold $r$ satisfies

~~~math
  c_r H^2\le J(r)\le 3(rH-I_1(r))
            \le 3C(r)+\tfrac34(1-r)H^2+O_r(H^3).
~~~

Here $rH-I_1(r)=E_r+(1-r)p_0(\tau)$. Thus an upper bound of order $H^2$ on a single disjoint coefficient would also pin down the order of the energy exponent at each fixed threshold, by (1) and $E_r\le D$.

## Reading both coefficients in a prime cycle

For any reduction $x$ of $\theta$ at an $n$-bit prime $p$, both counts at $k=k_n$ agree exactly with the counts using $x^i$ in $\mathbb F_p$ once $n$ is sufficiently large at the fixed unit. Indeed a nonzero difference of readings has absolute norm at most $(2k)^d e^{nH}<p$ eventually, whereas a modular equality makes the norm divisible by $p$. This argument applies to every reducing root. No growth assumption on its order is needed.
