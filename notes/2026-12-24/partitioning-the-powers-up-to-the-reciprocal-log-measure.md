# Partitioning the powers up to the reciprocal log measure

## One partition for all digit choices

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H>0$. For $I=[0,n)\cap\mathbb Z$ and $J\subseteq I$, let $`A_J`$ consist of all sums of subsets of the powers $\alpha^i$ with $i\in J$, and put $`A=A_I`$. All logarithms are natural. Write $`hA_J`$ for a sum of $h$ copies, with $`0A_J=\{0\}`$.

**Theorem.** There are absolute $c,C>0$ such that for sufficiently small $H$, all sufficiently large $n$ depending on $\alpha$, and each integer $2\le r\le c/H$, there is a partition $`I=I_1\sqcup\cdots\sqcup I_r`$ with

~~~math
 \boxed{\displaystyle
   \left|\ln\left|\sum_{j=1}^r h_j A_{I_j}\right|
             -\ln|A|-d\ln\left(\frac{\sum_j h_j}{r}\right)\right|
                       \le C d(rH)^{1/6}.}                            \tag{1}
~~~

This holds simultaneously for **every** nonzero vector of nonnegative integers $`(h_1,\ldots,h_r)`$. In particular it applies to every nonempty union of parts, and there is no upper bound on the digits.

For the optimal cost $`P_r=\ln|A|-\max\min_j\ln|A_{I_j}|`$ over disjoint masks, this gives

~~~math
                  P_r=d\ln r+O(d(rH)^{1/6}).                         \tag{2}
~~~

Indeed use (1) on each single part, and use the [disjoint bases inequality (3)](the-cost-of-splitting-a-binary-sumset-at-every-prime.md#spending-one-basis-per-addition) for the reverse estimate $`P_r\ge d(\ln r-O(rH))`$. The latter uses $\lfloor n/d\rfloor$ bases and $`\ln|A|\le nH+O_\alpha(\ln(2n))`$. For a fixed unit the range of $r$ is finite, so all lower thresholds on $n$ can be chosen simultaneously.

This extends the [partition theorem at small powers of the reciprocal measure](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#the-partition-theorem). Two ingredients allow the larger range. For low volume we estimate the combined effect of influential sites using the traces of their matrices. For high volume we balance the first derivatives of the volume over the colors.

## Two volume estimates

Use the power-basis columns $`v_i`$ of $\alpha^i$, their matrix $`V_J`$ on $J$, the Gram $`G_J=V_JV_J^*`$ and the zonotope $`Z_J=V_J[-1/2,1/2]^J`$. For nonnegative coefficients $`z_i`$ let $Z(z)$ use the columns $`z_i v_i`$, with volume $V(z)$. Use $\mathbf1$ for the full list of unit coefficients. Work in the [Lewis coordinates](keeping-the-volume-in-many-colors-with-prescribed-sites.md#a-partition-estimate)

~~~math
         v_i=\omega_i u_i,\qquad \|u_i\|=1,\qquad
         C(z)=\sum_i z_i\omega_i u_i u_i^*,\qquad
         C(\mathbf1)=\mathrm{Id},\qquad C_J=C(\mathbf1_J).
~~~

Ratios of volumes do not depend on the change of coordinates. Keep the original coordinates for lattice arguments. By the [full interval Gram estimate](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#gram-matrices-at-either-end) and (5) of the Lewis coordinate argument,

~~~math
                      \max_i\omega_i\le\eta=4H.
~~~

If $`C(z)\succeq a\,\mathrm{Id}`$ with $a>0$ and $`T=\mathop{\mathrm{tr}} C(y)`$, then

~~~math
             \ln\frac{V(z+y)}{V(z)}
                        \ll d\sqrt{T/(ad)} .                          \tag{3}
~~~

To prove this, Cauchy–Schwarz on the support function puts $Z(y)$ inside the ellipsoid $`\tfrac12\sqrt{T}\, C(y)^{1/2}B_d`$, with $`B_d`$ the Euclidean unit ball. Every orthogonal projection onto $j$ dimensions therefore has volume at most $(C T/j)^j$ for $j\ge1$. Indeed the compressed matrix has trace at most $T$, so its determinant is at most $(T/j)^j$, and the unit ball volume is at most $(C/\sqrt j)^j$. Here and below $C$ in numerical estimates denotes an absolute constant.

Add the segments of $Z(z)$ to $Z(y)$ one at a time. The [segment expansion and projected minor bound](keeping-the-volume-in-many-colors-with-prescribed-sites.md#adding-a-euclidean-ball) show that the terms using $d-j$ segments from $Z(z)$ are bounded by the maximum projected $j$-volume of $Z(y)$ times $\binom dj a^{-j}V(z)$. Indeed for each independent list of $d-j$ columns their parallelotope volume is multiplied by the volume of the projection onto their orthogonal complement. In that complement the projected absolute $j$-minors of $Z(z)$ sum to at least $a^j$ by Cauchy–Binet, and each full minor is counted $\binom dj$ times. Hence

~~~math
       V(z+y)/V(z)\le 1+\sum_{j=1}^d (CdT/(aj^2))^j
                                      \le \exp(2\sqrt{CdT/a}).
~~~

We also use the [ball estimate (6)](keeping-the-volume-in-many-colors-with-prescribed-sites.md#adding-a-euclidean-ball). Adding a ball of radius $R\sqrt d$ to $Z(z)$ costs $O(d(R/a)^{2/3})$ in log volume.

The function $(V(z)/V(\mathbf1))^{1/d}$ is concave by Brunn–Minkowski. Its tangent at $\mathbf1$ gives

~~~math
      \left(\frac{V(z)}{V(\mathbf1)}\right)^{1/d}\le\sum_i \pi_i z_i,
      \qquad \pi_i=\frac{\partial_i V(\mathbf1)}{dV(\mathbf1)},
      \qquad \sum_i\pi_i=1,\qquad 0\le\pi_i\le 1/d.                  \tag{4}
~~~

The last two facts follow from homogeneity and the absolute minor formula, since each minor uses a column at most once. Write $`\pi(J)=\sum_{i\in J}\pi_i`$.

## Prescribed sites

Put

~~~math
       x=r\eta,\qquad \delta=x^{1/6},\qquad
       R=\lfloor (1+\delta)r\rfloor,\qquad q=1/R .
~~~

Take $c$ small enough that $x$ is below all needed absolute thresholds. Let $p$ be a reciprocal power of two between $x^{1/4}/(2R)$ and $x^{1/4}/R$. Thus

~~~math
             Rp\le x^{1/4},\qquad \eta/p\ll x^{3/4}.
~~~

Use the [periodic partition (5)](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#a-periodic-partition-generating-the-full-lattice) with $R$ colors. Its construction requires only that $RH$ be sufficiently small. In detail, the split into the next power of two uses $O(RH)$ as the product of color count and inclusive leverage. The end windows have lower bounds of order $1/R$ in normalized coordinates. The change of one site per window to enforce integral generation costs at most $2H$, and the retained neighbor leverage is at most $`3RH/c_0`$ for the constant $`c_0`$ of (5) there. This is small enough for the [periodic covering theorem](covering-the-relations-on-a-periodic-set-of-sites.md#two-one-sided-predictions).

The same generation, Gram lower bound and covering conclusion hold for the union of **any nonempty collection** of the periodic colors on sufficiently long intervals. Generation and the Gram bound follow by including one color. For each retained neighbor, extend the full interval up to but excluding that neighbor, which adds no retained site, then apply the full neighbor bound and the Gram bound. This verifies the periodic covering hypotheses for each union. Take $m$ so large that all conclusions hold for all these finitely many unions on every full interval of length $m$. In particular the integral relation lattice covers its real span with sup norm radius $1.47$ there.

In the middle half of $I$ choose a block $F$ of length $m$ with

~~~math
                       \mathop{\mathrm{tr}}C_F\le p^2,
                             \qquad \pi(F)\le p.
~~~

This is possible by averaging over disjoint blocks, since the total trace is $d$ and the total $\pi$-mass is one. Give $F$ its periodic colors $`F_1,\ldots,F_R`$.

Apply the [simultaneous outward splitting (6)](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#extending-the-colors-and-keeping-volume) to all sites outside $F$ with $1/p$ groups. The product of the number of groups and the leverage bound is $\eta/p\ll x^{3/4}$. For each group $J$ this gives

~~~math
   (p/2)\mathrm{Id}\preceq p C_F+C_J\preceq 2p\,\mathrm{Id},
   \qquad pG_F+G_{J\cap U}\succeq (p/2)G_{F\cup U}                     \tag{5}
~~~

on every initial segment $U$ going outward on either side. At least half the groups have $\pi(J)\le2p$. Choose $R$ such groups $`J_1,\ldots,J_R`$ and prescribe group $`J_j`$ to color $j$. For each $j$,

~~~math
            C_{J_j}\succeq (p/4)\mathrm{Id},
                \qquad G_{F_j}\succeq(c_0/R)G_F\succeq pG_F .
~~~

Consequently, however we color the free exterior sites, each exterior site of a color has squared leverage at most $\xi=6H/p\ll x^{3/4}$ against the preceding Gram of that color, starting with $`F_j`$ and proceeding outward on either side. This follows by (5) exactly as for (8) of the cited construction.

## The log volume of a random color

Assign the remaining exterior sites independently and uniformly to the $R$ colors. Write $`E_j`$ for the exterior sites of color $j$, including $`J_j`$. We prove that for each $j$,

~~~math
 \begin{aligned}
       \mathbb E\ln\mathop{\mathrm{vol}} Z_{E_j}
           &\ge \ln\mathop{\mathrm{vol}} Z_I-d\ln R-O(d\delta),
       \\ \mathop{\mathrm{Var}}(\ln\mathop{\mathrm{vol}} Z_{E_j})
           &\ll d\ln^2(2d).
 \end{aligned}                                                        \tag{6}
~~~

Fix the color and let $U$ now denote all free exterior sites. In the complete list $`T=J_j\cup U`$ available to this color we have $`C_T\succeq\tfrac12\mathrm{Id}`$. Indeed deleting $F$ and the other prescribed groups costs at most $p^2+2Rp$ in operator norm. By the [radius bound (7)](keeping-the-volume-in-many-colors-with-prescribed-sites.md#adding-a-euclidean-ball), $`Z_F`$ and each prescribed group lie inside a ball of radius $p\sqrt d$ in Lewis coordinates. Thus the ball estimate gives

~~~math
       \ln\mathop{\mathrm{vol}}Z_T\ge
             \ln\mathop{\mathrm{vol}}Z_I-O(d(Rp)^{2/3})
              \ge\ln\mathop{\mathrm{vol}}Z_I-O(d\delta).
~~~

Fix coefficients one on $`J_j`$, zero outside $T$ and vary only $i\in U$. For independent Bernoulli variables $`B_i`$ of mean $q$ let

~~~math
         z_i(t)=q+t(B_i-q),\qquad f(t)=\mathbb E\ln V(z(t)).
~~~

At zero the zonotope contains $`qZ_T`$. We show $f(0)-f(1)\ll d\delta$. As in the [volume interpolation (10)](keeping-the-volume-in-many-colors-with-prescribed-sites.md#the-logarithmic-cost-of-random-choices), put

~~~math
   \alpha_i=\frac{\partial_i V(z)}{V(z\text{ with }z_i=0)},\qquad
   w_i=\frac{z_i\alpha_i}{1+z_i\alpha_i},\qquad
   z_-=q(1-t),\quad z_+=q+(1-q)t.
~~~

We have $`\sum_{i\in U}w_i\le d`$. Conditional on all other choices, $`\alpha_i`$ is fixed. The contribution from $i$ to $-f'(t)$ divided by the conditional expectation of $`w_i`$ is

~~~math
       \frac{t(1-q)\alpha_i}{1+(1-t)z_+\alpha_i}
                \le\min\{\alpha_i,1/(1-t)\}\qquad (0\le t<1).        \tag{7}
~~~

Indeed the numerator before division is $`tq(1-q)\alpha_i^2/((1+z_-\alpha_i)(1+z_+\alpha_i))`$, while the conditional expectation has numerator $`\alpha_i(q+z_-z_+\alpha_i)`$ over the same denominator. For zero $`\alpha_i`$ both contributions vanish.

For each realization let $`S=\{i\in U:\alpha_i>\delta\}`$. Since $`w_i\ge z_i\delta/(1+\delta)`$ there, the total trace on $S$ with coefficients $`z_i`$ is at most $2d\eta/\delta$. Deleting $S$ leaves $`J_j`$. Concavity of log volume in a common multiplier of the coefficients on $S$ and (3) therefore give

~~~math
           \sum_{i\in S}w_i\le
                \ln V(z)-\ln V(z\text{ with }z_i=0\text{ on }S)
                  \ll d\sqrt{\eta/(p\delta)}\ll d x^{7/24}.
~~~

Membership of $i$ in $S$ is fixed under the conditioning in (7). Thus $-f'(t)\ll d\delta+d x^{7/24}/(1-t)$. Integrating to $1-x$ costs $O(d\delta)$. For the endpoint, $`Z(z(1-x))\subseteq Z(z(1))+xq Z_U`$. The added trace is at most $xq d$, so (3) costs $O(d\sqrt{xq/p})=O(d x^{3/8})$. This proves the first part of (6).

At $t=1$, changing $`B_i`$ from zero to one changes the log volume by $`\ln(1+\alpha_i)`$. The zonotope without $i$ contains a Euclidean ball of radius $p/8$ in Lewis coordinates, since its support in each unit direction $u$ is at least $`u^* C_{J_j}u/2`$. Its enlargement by $`[-s v_i/2,s v_i/2]`$ is contained in its dilate by $1+4s\eta/p$. Differentiate volumes at $s=0$ to get $`\alpha_i\le4d\eta/p\ll d`$. By the variance inequality for independent inputs, conditioning each time on all the other sites,

~~~math
   \mathop{\mathrm{Var}}(\ln V(z(1)))
       \le\sum_{i\in U} q(1-q)\mathbb E\ln^2(1+\alpha_i)
       \ll \ln^2(2d)\,\mathbb E\sum_{i\in U}w_i .
~~~

The first inequality follows by expanding the variance along successive revelations of the independent bits and applying conditional Jensen to each increment. The second uses $\ln^2(1+a)\ll \ln^2(2d)a/(1+a)$ for $0\le a\ll d$. This proves (6).

## Retaining enough colors

We use only the elementary degree bound $dH\gg1$. Here is a proof. By Bertrand's postulate take a prime $`4d<l<8d`$. The conjugates $`\alpha_i^l`$ are distinct. Indeed for $K=\mathbb Q(\alpha)$ and $K'=\mathbb Q(\alpha^l)$, the relative degree $e$ is at most $`d<l`$. Taking the norm shows $(\alpha^l)^e$ is an $`l`$th power in $K'$. By Bézout the same holds for $\alpha^l$. A chosen $`l`$th root there differs from $\alpha$ by an $`l`$th root of unity in $K$, necessarily trivial as $l-1>d$. Thus $K=K'$. No $`\alpha_i^l`$ equals any $`\alpha_j`$, since iterating an automorphism carrying $`\alpha_i`$ to $`\alpha_i^l`$ would imply torsion.

The two monic polynomials of these conjugate lists coincide modulo $l$ by Frobenius on elementary symmetric functions. Their nonzero resultant is divisible by $l^d$, by evaluating the difference of the polynomials at each root of the first. The two within-list Vandermonde determinants have absolute values at least one by integrality of the discriminants. Hence by Hadamard on the rows of the combined Vandermonde,

~~~math
             l^d\le (2d)^d\exp((2d-1)(1+l)H),
~~~

as required.

The mass $`\pi(F_j\cup E_j)`$ has mean at most $q+3p$ and variance at most $q/d$ by (4). By (6) and Chebyshev, except with probability at most

~~~math
      O\left(\frac{\ln^2(2d)}{d\delta^2}
                  +\frac{R}{d\delta^2}\right)=o(\delta)
~~~

both of the following hold for any given color $j$,

~~~math
       (\mathop{\mathrm{vol}} Z_{E_j})^{1/d}
              \ge R^{-1}e^{-C\delta}(\mathop{\mathrm{vol}} Z_I)^{1/d},
       \qquad \pi(F_j\cup E_j)\le (1+C\delta)/R.                       \tag{8}
~~~

Indeed $pR\le x^{1/4}$, $R/d\ll RH\ll x$ and $\ln^2(2d)/d\ll H^{3/4}\ll x^{3/4}$, uniformly as $x\to0$. Thus there exists an assignment with fewer than $\delta r$ exceptional colors. Since $R-r=\lfloor\delta r\rfloor$, retain any $r$ good colors and relabel them. Keep $`F_j,E_j`$ for these original sets. Distribute every leftover site, one at a time, to a remaining color of currently least $\pi$-mass. Before an addition that mass is at most $1/r$, and a single site costs at most $1/d\ll x/r$. The resulting partition satisfies

~~~math
              F_j\cup E_j\subseteq I_j,
                    \qquad \pi(I_j)\le (1+C\delta)/r.                 \tag{9}
~~~

The lower bound will only need the sites before redistribution.

## Simultaneous rounding

Fix any nonzero vector of nonnegative integer digits $h$. Put $`B=\sum_j h_j A_{I_j}`$ and $`b=\sum_j h_j/r`$. The upper estimate follows from (4) and (9). Indeed $B$ lies in a translate of $`Z=\sum_j h_j Z_{I_j}`$. Choose one $j$ with $`h_j>0`$. A measurable fundamental cell for $\mathbb Z^d$ lies in $`C\sqrt{x}\, Z_{F_j}`$ by the [small cell estimate used for (10)](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#rounding-and-counting), since the maximum leverage on $`F_j`$ is $O(RH)$. This cell lies in $`C\sqrt{x}\,Z`$. Attaching a cell to each lattice point and using (4) gives

~~~math
      |B|^{1/d}\le (1+C\sqrt x)(\mathop{\mathrm{vol}} Z)^{1/d}
                \le b(1+C\delta)(\mathop{\mathrm{vol}} Z_I)^{1/d}.       \tag{10}
~~~

For the lower bound use only the retained original colors. Let $`F_*`$ be the union of $`F_j`$ with $`h_j>0`$ and let $\mu$ be half the sum of the columns on $`F_j\cup E_j`$ weighted by $`h_j`$ and summed over $j$. Take $\tau=0.01$ and $\beta=1-4.5\xi^{1/3}$. Then

~~~math
       \mathbb Z^d\cap
          \left(\mu+\beta\sum_j h_j Z_{E_j}+2\tau Z_{F_*}\right)
                              \subseteq B .                           \tag{11}
~~~

Apply the [rounding proof of (9)](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#rounding-and-counting) with initial body $`V_{F_*}(-\tau,\tau)^{F_*}`$. Process the positive colors in any order, using the outward order inside each color and $`h_j`$ steps with $`v_i/2`$ at each of its exterior sites. The available Gram lower bound includes at least the same preceding sites of that color as in (5), so the one-step inequality with parameter $\xi$ applies throughout. Reading the inclusions backwards leaves an integral target on $`F_*`$ with real coordinates within $2\tau$ of $`h_j/2`$ at each site in $`F_j`$. Use generation and the simultaneous covering ensured above for this union. The corrected integral coordinates differ from $`h_j/2`$ by at most $`1.47+2\tau<1+h_j/2`$, hence belong to $`[0,h_j]`$. Any such digits can be realized using $`h_j`$ copies of the binary list for that color. This proves (11).

A cell on any positive color lies in $`2\tau Z_{F_*}`$ for small $x$. Subtracting this cell from points of $`\mu+\beta\sum_j h_j Z_{E_j}`$ and using (11), Brunn–Minkowski and (8) gives

~~~math
      |B|^{1/d}\ge \beta \sum_j h_j(\mathop{\mathrm{vol}} Z_{E_j})^{1/d}
            \ge b e^{-C\delta}(\mathop{\mathrm{vol}}Z_I)^{1/d}.          \tag{12}
~~~

Here $R/r\le1+\delta$ and $\xi^{1/3}\ll x^{1/4}$. Taking all digits one compares $`(\mathop{\mathrm{vol}} Z_I)^{1/d}`$ with $`|A|^{1/d}`$ in (10) and (12). This proves (1). It gives uniform relative accuracy in the $`d`$th root whenever $rH\to0$, while leaving open whether such units of arbitrarily small positive $H$ exist.
