# The Abel defect of four dilates at one scale

Use the two limiting finite-group statistics from
[Abel averages of four dilates](abel-averages-of-four-dilates-in-prime-cycles.md#the-finite-group-problem).
For integers $j\ge24$ put

~~~math
       g_j=g(j),\qquad G_j=G(1/j),\qquad R_j=G_j-g_j .
~~~

For a nontorsion algebraic unit with conjugates $`\alpha_i`$ and degree $d$,
write $`u_i=\ln|\alpha_i|`$, $`H=\sum_i (u_i)_+`$,
$`B=\sum_i\ln(1+e^{u_i})`$, $\ell(y)=\ln(1+e^{-y})$ and
$`E(v)=\sum_i\ell(v|u_i|)`$. Let $`K_j`$ be geometric on the positive
integers with mean $j$. The [exact formulas (1)–(2)](abel-averages-of-four-dilates-in-prime-cycles.md#exact-formulas-and-a-tauberian-comparison)
give

~~~math
 \begin{aligned}
  g_j&=\min_\alpha\left(H+\frac{B+E(j)}j\right),&
  G_j&=\min_\alpha\left(H+\frac{B+\mathbb E E(K_j)}j\right),
  \\ g_j&\le G_j\le2g_j,&
  \lim_j g_j&=\lim_jG_j=h=\inf_\alpha H .
 \end{aligned}                                                       \tag{1}
~~~

The two minima are taken separately. An **Abel minimizer** here means
any unit attaining the second minimum. All the degree and conjugate
statements below refer to these minimizers.

## A test without knowing the limiting rate

We have

~~~math
 \boxed{\displaystyle h=0\quad\Longrightarrow\quad
       \liminf_{j\to\infty} j^2 g_j R_j\ \ge\ \frac{\pi^2}{6}.}       \tag{2}
~~~

In particular a bounded subsequence of $`j^2R_j`$ suffices for positive
uniform growth. If $h$ is attained, $`j^2R_j`$ actually tends to a
finite positive number. No attainment hypothesis is needed for (2).

To check the assertion when $h$ is attained, compare against a fixed
attaining unit. Since $B\ge d\ln2$, both minimizing degrees are bounded.
The minimal polynomials then range over a finite list by the coefficient
bound in the proof of (1). Eventually only units with $H=h$ and with
least $B+\nu\ln2$ among such units can minimize, where $\nu$ is the number
of conjugates of modulus one. Indeed $E(v)-\nu\ln2$ decays exponentially
for each fixed unit, so both scores have expansion
$h+(B+\nu\ln2)/j+o(1/j)$ when $H=h$. For these remaining units the
sharp score has exponentially small remainder. In the Abel score
use $0\le1-(1-1/j)^{k-1}\le(k-1)/j$ to obtain

~~~math
        j^2 R_j =
        \min_{\alpha}\sum_{k\ge1}\big(E(k)-\nu\ln2\big)+O(1/j),      \tag{3}
~~~

where the minimum runs over that last finite list. Each summand is
positive since a nontorsion unit has a conjugate off the unit circle.

## The cost of one radial logarithm

For an Abel minimizer put $`y_i=j|u_i|`$. Testing the sharp score on
this same unit gives

~~~math
 jR_j\ \ge\ \sum_i\phi_j(y_i),\qquad
 \phi_j(y)=\mathbb E\ell(yK_j/j)-\ell(y)\ge0 .                        \tag{4}
~~~

The last sign follows from convexity. We need three estimates as $j\to\infty$.

* For fixed $A>0$, $`\phi_j(y)\gg_A y^2`$ on $[0,A]$. Subtract the
  tangent line at $y$ and keep the event $`K_j\le j/2`$, of probability
  bounded below. On this segment $\ell''$ has a positive minimum.
* Uniformly for $0\le y\le1$ we have
  $`\phi_j(y)=(1-1/j)y^2/8+O(y^3)`$.
  This uses $\ell''(0)=1/4$, bounded third derivative on the positive
  axis, $`\mathop{\mathrm{Var}}(K_j/j)=1-1/j`$ and
  $`\mathbb E(K_j/j)^3\le6`$.
* If $y\to\infty$ and $y/j\to0$, then
  $`y\phi_j(y)\to\pi^2/12`$. Indeed $y\ell(y)\to0$, and the other term is

~~~math
       \frac yj\sum_{k\ge1}(1-1/j)^{k-1}\ell(ky/j)
       \ \longrightarrow\ \int_0^\infty\ell(v)\,dv=\frac{\pi^2}{12}.
~~~

On each bounded interval of $ky/j$ the weights tend to one uniformly.
The tail is bounded by the corresponding exponential sum. The integral
follows by integrating the logarithm series and summing the alternating
reciprocal squares.

Suppose henceforth that $h=0$. Then $`0\lt H\le G_j\to0`$ and $d\lt j$.
The [degree bound (3)](the-second-term-in-the-fourth-root-bound.md)
implies

~~~math
 H\gg(\ln j)^{-3},\qquad d\to\infty,\qquad
 H^{-A}\ln d=o(d)\quad\text{for each fixed }A>0 .                    \tag{5}
~~~

Indeed the degrees tend to infinity by finiteness in bounded degree and
the cited estimate gives $H\gg(\ln d)^{-3}$. In particular
$`g_j\ge H/2\gg(\ln j)^{-3}`$.

To prove (2), work along any sequence with $`j^2g_jR_j=O(1)`$. Thus
$`G_j/g_j\to1`$. For **each** sign of $`u_i`$ we have $`\sum y_i=jH`$ over
that sign by the unit norm. If its largest $`y_i`$ stayed bounded on a
subsequence then (4) and Cauchy's inequality would give
$`jR_j\gg(jH)^2/d`$, contradicting $`jR_j=O(1/(jg_j))`$ and (5).
The largest $`y_i`$ on each side tends to infinity. Each is at most
$jH=o(j)$ and hence costs at least $(\pi^2/12-o(1))/(jH)$ in (4).
We conclude

~~~math
             j^2 H R_j\ge\frac{\pi^2}{6}-o(1).
~~~

Now $`H\le G_j=(1+o(1))g_j`$ proves (2).

## How many conjugates carry the measure?

We now allow the weaker hypothesis $`j^2g_j^3R_j=O(1)`$ along a sequence.
Again $`G_j/g_j\to1`$. Call a conjugate an outlier if $`y_i\ge1`$, and
let $b$ be their number. The three estimates after (4) give

~~~math
 b\ll j^2H R_j\ll g_j^{-2},\qquad
 \sum_{y_i<1}y_i^2\ll jR_j\ll\frac1{jg_j^3}=o(1).                   \tag{6}
~~~

Indeed $`\phi_j(y)\gg 1/y`$ uniformly on $1\le y\le jH$ by the bounded
and unbounded cases. Thus $b=o(d/\ln d)$ by (5). The largest $`y_i`$
below one tends to zero if there are any such indices. Consequently
$E(j)=(\ln2-o(1))d$ and, using Jensen and $B\ge d\ln2$,

~~~math
           d\le\frac{j(G_j-H)}{2\ln2-o(1)}
              \le\frac{jg_j}{2\ln2-o(1)} .                          \tag{7}
~~~

The sum of $`y_i`$ below one is $`O(\sqrt{djR_j})=o(jH)`$ by (5).
Thus the outliers carry $1-o(1)$ of the log measure on each side.

We recall why the minimizers are reciprocal for large $j$. For the
monic minimal polynomial $P$, set
$R(z)=P(0)z^dP(1/z)/P(z)$, so $R(0)=1$ and the Taylor coefficients
at zero are integral. Take the finite Blaschke product $F$ with zeros
the roots of $P$ inside the unit disk, normalized so $F(0)=e^{-H}$
by the unit norm. Both $F$ and $FR$ are analytic on the closed disk
after cancellation, have modulus one on the boundary and constant
term $e^{-H}$. Each nonconstant coefficient has modulus at most
$\sqrt{1-e^{-2H}}$ by Parseval. If $R\ne1$, the first differing
coefficient of $F$ and $FR$ differs by at least $e^{-H}$, impossible
as $H\to0$. Hence conjugates off the circle come in pairs with
the same argument and opposite radial logarithms.

Write $a=b/2$ for the number of outlier pairs.
Every outlier has $`y_i\to\infty`$ uniformly,
since (4) tends to zero and $`\phi_j`$ is bounded below on each compact
subinterval of $(0,\infty)$. Applying Cauchy's inequality to the
reciprocal $`y_i`$ on each side gives

~~~math
 jH\sum_{y_i\ge1}\phi_j(y_i)
     \ge\left(\frac{\pi^2}{6}-o(1)\right)a^2 .                       \tag{8}
~~~

In particular $`a=O(1/g_j)`$ by (4), and $a=O(1)$ under the stronger
hypothesis $`j^2g_jR_j=O(1)`$. If $`j^2g_jR_j\to\pi^2/6`$ along a
sequence, eventually there is exactly one outlier pair. Both conjugates
are real, since otherwise conjugation gives a second pair. Also
$`H/g_j\to1`$ and $`d=o(jg_j)`$ by (1).

## The discriminant cost of the other pairs

Continue under $h=0$ and $`j^2g_j^3R_j=O(1)`$. Write
$r=(d-\nu-b)/2$ for the number of pairs with $`0\lt y_i\lt1`$, and set
$`L=|\mathop{\mathrm{disc}}P|^{1/d}`$. For $r>0$ we obtain

~~~math
 \boxed{\displaystyle
 j^2R_j\ \ge\ \left(\frac{\pi^2}{6}-o(1)\right)\frac{a^2}{H}+
 \left(\frac34-o(1)\right)\frac{j^3r}{d^2}
       \left(\frac{Le^{-2H}}d\right)^{d/r}.}                         \tag{9}
~~~

In the Vandermonde determinant with exponents $0,\ldots,d-1$ multiply
each row with $`u_i>0`$ by $`e^{-(d-1)u_i}`$. Every row now has norm at
most $\sqrt d$. For each of the $r$ pairs subtract the inner row from
the normalized outer row. Writing $u>0$ for the outer logarithm,
the squared norm of this difference is at most

~~~math
    \sum_{k=0}^{d-1}(e^{-(d-1-k)u}-e^{-ku})^2
      \le u^2\sum_{k=0}^{d-1}(d-1-2k)^2
      =\frac{d(d^2-1)}3 u^2 .
~~~

Hadamard's inequality and the arithmetic-geometric mean give

~~~math
 L^d\le e^{2dH}d^d
       \left(\frac{d^2}{3r}\sum_{0\lt ju_i<1}u_i^2\right)^r .
~~~

Each of these $r$ positive logarithms occurs with its negative.
By (6) the Taylor estimate in (4) therefore gives
$`\sum_{y_i\lt1}\phi_j(y_i)\ge(1/4-o(1))j^2\sum_{0\lt ju_i\lt1}u_i^2`$.
Add the contribution (8) from the outliers to obtain (9).

For completeness we have the absolute lower bound
$`L\ge L_0-o(1)`$ with $`L_0=\pi e^2/4`$. Indeed with $s$ real embeddings
and $c$ complex pairs, the image of $\mathbb Z[\alpha]$ in
$\mathbb R^s\times\mathbb C^c$ has covolume $2^{-c} L^{d/2}$ by
the same Vandermonde determinant, taking real and imaginary parts.
The region $`\sum |x_i|+2\sum |z_i|\lt d`$ has volume
$2^s(\pi/2)^c d^d/d!$ by integration in polar coordinates over the
simplex. It contains no nonzero lattice point by the arithmetic-geometric
mean and the integral norm. Translates of half the region by the
lattice are disjoint. Comparing volumes gives
$L^{d/2}\ge(\pi/4)^c d^d/d!$, as required by Stirling's formula and
$c\le d/2$.

### Hyperbolic minimizers

Suppose $h=0$. Along any sequence admitting Abel minimizers with
$\nu=0$ we have

~~~math
 \boxed{\displaystyle
   \liminf j^2g_j^3R_j\ \ge\ 3(\ln2)^3 L_0^2 .}                     \tag{10}
~~~

Indeed we can work where the scaled defect is bounded. Then
$r=d/2-o(d/\ln d)$ by (6). In (9) this gives

~~~math
 j^2g_j^3 R_j\ge
 \left(\frac{\pi^2}{6}-o(1)\right)\frac{g_j^3 a^2}{H}
 +\left(3(\ln2)^3-o(1)\right)\frac{L^2}{(1-H/G_j)^3} ,
~~~

since $d/r=2+o(1/\ln d)$, $L\ge1$ and the second term of (9)
is at least $(3/8-o(1))(j/d)^3 L^2$ before multiplication by $`g_j^3`$.
Here we used (7) and $`g_j/G_j\to1`$. This proves (10). In particular
bounded $`j^2g_j^3R_j`$ on this sequence forces both $`d\asymp jg_j`$
and bounded root discriminant of the minimal polynomial. It also
forces the original [two-term statistic](abel-averages-of-four-dilates-in-prime-cycles.md#a-bound-on-two-of-the-four-terms-that-would-suffice)
$`D_{2j}\gg jg_j`$. In fact testing $`G_{2j}`$ on the minimizer at $j$
and using stochastic monotonicity of $`K_j`$ gives

~~~math
 \frac{d\ln2}{2j}\le G_j-G_{2j}
       \le g_j-g_{2j}+R_j\le\frac{D_{2j}}j+R_j ,                    \tag{11}
~~~

where the last step uses (8) of the linked note and $`R_j=o(g_j)`$
under the boundedness hypothesis.

### How many neutral conjugates are needed?

Under $h=0$, along any sequence with $`j^2g_jR_j=O(1)`$ we necessarily
have

~~~math
             \boxed{\displaystyle
                 \frac{\nu}{d}\ln d\ \ge\ \ln(1/g_j)-O(1).}         \tag{12}
~~~

To see this, put $z=\nu/d$. We may suppose
$`z\ln d\le\ln(1/g_j)`$, or there is nothing to prove. Then
$z=O(\ln\ln d/\ln d)$ by (5) and $`g_j\ge H/2`$. In particular
$r\sim d/2$. By (6), $b=O(1)$, so
$(d/r-2)\ln d=2z\ln d+o(1)$. Taking logarithms in (9) and using
$L\ge1$ gives

~~~math
   (d/r-2)\ln d\ge 3\ln(j/d)+\ln g_j-O(1)
                   \ge 2\ln(1/g_j)-O(1)
~~~

by (7). This proves (12). In particular a bounded number of outlier
pairs in (8) cannot be accompanied exclusively by pairs just off the
unit circle at the scale $`j^2g_jR_j=O(1)`$.

### A restriction across dyadic scales

Still assume $h=0$. For any fixed $C>0$, there are only
$`O_C(\ln M)`$ indices $5\le m\le M$ for which $j=2^m$ satisfies
**both**

~~~math
 j^2g_j^3 R_j\le C,\qquad
 \text{some Abel minimizer has }\ (\nu/d)\ln d\le C .               \tag{13}
~~~

Indeed for such a minimizer $`d/r=2+O_C(1/\ln d)`$ by (6). Thus (9)
forces $`d\gg_C jg_j`$. By (11) and $`G_j\le2g_j`$, every sufficiently
large such index gives $`G_{2j}\le(1-c_C)G_j`$ with $`c_C>0`$.
The other indices cannot increase the score. Since (5) gives
$`G_{2^{M+1}}\gg(M+1)^{-3}`$, the count follows.

These implications restrict the possible decay of the difference of
the two scores under failure. They give no unconditional upper bound
on that difference sufficient to establish positive growth.
