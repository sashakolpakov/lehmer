# Degree descent by averaging primitive directions

## A noncyclotomic specialization of controlled degree

Let $F(X,Y)$ be an irreducible integral Laurent polynomial with noncollinear support. Translate the support so its minimum in each coordinate is zero. First assume the differences of support points generate $\mathbb Z^2$, and let the two degrees be $A\ge B\ge1$, exchanging variables as needed. Write $m$ for logarithmic Mahler measure in all displayed polynomial variables. Suppose $m(F)\le1$. Uniformly for sufficiently large real $L\ge\ln(2AB)$, there are coprime nonzero integers $a,b$ such that $G(Z)=F(Z^a,Z^b)$ satisfies

~~~math
 \boxed{\begin{aligned}
    &G\text{ has a nonzero root which is not a root of unity},
    \\ &\mathop{\mathrm{span}}(G)\ll A+(AB)^{2/3}L^6,\qquad
                      m(G)\le m(F)+O(L^{-8}).
 \end{aligned}}                                                       \tag{1}
~~~

Here span means the difference of extreme exponents. All implied constants are absolute. In particular when the upper bound for $m(G)$ is less than $\ln 2$, there is a nontorsion algebraic unit of at most this degree and log measure. Indeed both extreme coefficients must have absolute value one by Jensen, and each integral irreducible factor has nonnegative log measure.

We will use (1) after taking a basis of the lattice of differences, so a large index of that lattice is allowed in the application. At retained widths attaining the finite lower limit of the normalized cubic rate, we obtain the following consequence for the original prime cycle. Put $n=2^j$, let $`S_v`$ be the log ordinary binary count at length $v$ at a minimizing pair of width $n$, and use the unit of degree $d$ and log measure $H$ from the [thin-set theorem](one-factor-from-many-thin-sets-of-positions.md#a-restriction-on-every-frequency). Put $`X=S_n-nH`$. If a mask $`A_0\subseteq[0,n)`$ has fair binary sum entropy at most $`S_{|A_0|}`$, then uniformly at nonzero frequencies modulo $n$,

~~~math
   \boxed{\displaystyle
     \frac1n\left|\sum_{i\in A_0}\exp(2\pi\mathrm i ki/n)\right|
         \ll \frac{X}{nH}+\frac1{\|k\|_n},}                           \tag{2}
~~~

where $`\|k\|_n`$ is the distance to $n\mathbb Z$. The [precise rate hypothesis](#the-lower-limit-at-the-cubic-scale) is conditional. The first term tends to zero. In particular this addresses frequencies whose size tends to infinity with no restriction on the order of the character.

The [finite lattice test (10)](#a-finite-lattice-test-at-every-decay-rate) gives a related bound at an infinite sequence of record indices for **every** vanishing rate, using a different mask condition.

## Smoothing the circle averages

Let $`f=\ln|F|`$ on the two-dimensional torus in turns, with Haar probability measure. Put $\delta=e^{-10L}$ and $r=1-\delta$. Smooth by Poisson kernels of radius $r$ in both variables, writing $`f_r`$ for the result. Then

~~~math
      f\le f_r+(A+B)\ln(2/(1+r)),\qquad
      \sum_{j>0,\ l\in\mathbb Z}j r^j|\widehat f(j,l)|^2\ll A L .      \tag{3}
~~~

For the first bound, after factoring in one variable and extracting the constant log measure, each root contributes a term $`\ln|1-z|`$ with $`|z|\le1`$ and the argument rotating with the variable. Its smoothing is $`\ln|1-rz|`$. The bound follows from $`|1-z|/|1-rz|\le2/(1+r)`$ on the disk, applied in the two variables in succession. Equivalently start at generic fibers and extend the resulting inequality by continuity wherever $F\ne0$. These logarithms are integrable, by one-variable factorization and Jensen in the remaining variable.

To prove the second bound, fix generic $Y$ on its circle and denote the roots in $X$ by $`\alpha_1,\ldots,\alpha_A`$. Define

~~~math
      z_i=\begin{cases}
           \overline{\alpha_i}&|\alpha_i|\le1,
           \\ 1/\alpha_i&|\alpha_i|>1 .
          \end{cases}
~~~

For positive $j$ the first-variable Fourier coefficient with the negative sign in the transform is $`-(2j)^{-1}\sum_i z_i^j`$ by the Fourier series of the logarithm. The boundary case follows by taking radial limits. These coefficients are bounded as functions of $Y$, so Parseval in $Y$ gives four times the sum in (3) as the integral of

~~~math
        \sum_{j\ge1}\frac{r^j}{j}\left|\sum_i z_i^j\right|^2
                    =-\sum_{i,l}\ln|1-r z_i\overline{z_l}|.
~~~

The diagonal is bounded above by $A\ln(1/\delta)$. For distinct indices use the same disk inequality as above and

~~~math
        |1-z_i\overline{z_l}|\ge
         \frac{|\alpha_i-\alpha_l|}
              {\max(1,|\alpha_i|)\max(1,|\alpha_l|)} .
~~~

This follows by squaring when both roots are in the disk, using reciprocals when both are outside, and is equality in the mixed case. Hence the off-diagonal sum is at most

~~~math
       O(A^2\delta)+2(A-1)m_X(F)-\ln|\mathop{\mathrm{disc}}_X F(Y)|.
~~~

Here $`m_X`$ integrates only $X$. The leading coefficient in the discriminant exactly accounts for the leading coefficient term of $`m_X`$. The discriminant is nonzero by irreducibility in characteristic zero and has integral coefficients, so the integral of its log modulus is nonnegative. Using $m(F)\le1$ proves (3).

## Choosing the directions

Set

~~~math
       P=(AB)^{2/3} L^6,\quad U=\lceil P/A\rceil,\quad V=\lceil P/B\rceil,
       \qquad D=\max(AU,BV).
~~~

Use the coprime pairs $U/16\le a\le U$, $`V/16\le |b|\le V`$ with $`a,|b|`$ positive. For each pair of magnitudes use just one sign of $b$, chosen to give width at least $D/16$ in the value $a i+b j$ on the support points $(i,j)$ of $F$. Indeed take a pair attaining the extreme difference in the coordinate giving $D$ and choose the sign avoiding cancellation. The number of directions is $\gg UV$, since discarding pairs divisible by any common integer larger than one costs at most $`UV\sum_{l\ge2}l^{-2}<3UV/4`$, and the lower cutoffs cost at most $UV/8$.

Discard directions with a tie at either extreme. Each such direction is perpendicular to an edge of the convex hull of the support, with edge vector a nonzero integer multiple of $(b,-a)$. Its first-coordinate displacement is at least $V/16$ in magnitude. The sum of first-coordinate displacements in absolute value over all edges of the polygon is $2A$ by convexity. Thus at most $O(A/V)=o(UV)$ directions are lost, since $A/(UV^2)\le (AB)^2/P^3=L^{-18}$. The actual span on every remaining direction is at least $D/16$.

The polynomial $F(Z^a,Z^b)$ cannot vanish identically. Otherwise the binomial $X^bY^{-a}-1$ would divide $F$ by completion to a lattice basis. Thus its log measure is the integral of $f$ on the corresponding circle. For $`f_r`$ the absolute difference of this integral from $m(F)$ is bounded by

~~~math
        2\sum_{l\ge1} r^{l(|b|+a)}
                  |\widehat f(l|b|,-l a\,\mathop{\mathrm{sgn}}(b))| .
~~~

The series is absolutely convergent. Cauchy–Schwarz bounds its square up to an absolute factor by

~~~math
      \frac{L}{V}\sum_{l\ge1}
               l|b| r^{l|b|}
               |\widehat f(l|b|,-l a\,\mathop{\mathrm{sgn}}(b))|^2 ,
~~~

since $`\sum_{l\ge1} r^{l|b|}/l\le\ln(1/\delta)`$. These rays are disjoint by primitivity. Averaging and using (3), the mean absolute difference is at most

~~~math
          O\left(L\sqrt{\frac{A}{UV^2}}\right)
                   =O\left(\frac{L AB}{P^{3/2}}\right)=O(L^{-8}),
~~~

where the middle expression is an upper bound using $U\ge P/A$, $V\ge P/B$. The smoothing cost in (3) is smaller still. Thus a positive fraction, for example at least half, meet the upper measure bound in (1) with an absolute constant. All spans are at most $AU+BV\ll A+P$.

## Multiplicities at torsion points

Let $\mathcal T$ consist of the points of $F=0$ in the complex torus with both coordinates roots of unity. Write $`m_p`$ for the multiplicity of the curve at a point $p$. We claim

~~~math
                  \sum_{p\in\mathcal T} m_p^2\ll AB .                \tag{4}
~~~

We use the elementary Bézout bound that two coprime polynomials of respective degrees $O(A),O(B)$ in the two variables have total intersection multiplicity $O(AB)$ in the torus. Indeed substitute $`X=X_1^B`$, $`Y=Y_1^A`$. The degrees become $O(AB)$ in total, with $AB$ preimages of each torus point and unchanged local multiplicity at each. Remove monomials. No common curve is introduced since the substitution is finite. Ordinary plane Bézout proves the bound.

At $p$ of order $t$ the following points are Galois conjugates of $p$.

* For odd $t$ take $p^2$.
* For $4\mid t$ take $p^{1+t/2}=\epsilon p$ for a pair of signs $\epsilon$ different from $(1,1)$.
* For $t$ twice an odd number take $p^{2+t/2}=\epsilon p^2$ for a pair of signs.

The indicated power is coprime to $t$ in each case. Thus $p$ lies on one of the three nonidentity sign transforms of $F$ or one of the four sign transforms after squaring. Each has multiplicity $`m_p`$ at $p$, by conjugacy and local invertibility of coordinate powering.

These transforms are coprime to $F$ over the complex Laurent ring. Indeed a shared geometric component forces divisibility by $F$ over the rationals by conjugacy of the absolute factors. For a sign transform this would give proportional polynomials by their identical supports, impossible since the support differences generate $\mathbb Z^2$. For $\epsilon$ times squaring it would make the curve invariant under that finite map, since its image is rationally irreducible and of the same dimension. Conjugate the map by the sign change $\epsilon$ to obtain ordinary squaring. The [power image argument (3)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#when-two-power-images-agree) rules out this invariance for noncollinear support. Finally the local intersection multiplicity at $p$ is at least $`m_p(m_p+1)/2`$, since both equations belong to the $`m_p`$-th power of the maximal ideal. Summing the Bézout bounds proves (4).

There is a separate bound for total extra contact. For a chosen direction through $p$, meaning $p=(z^a,z^b)$ for some $z\ne0$, let $`h_p(a,b)`$ be the multiplicity of this root of $G$. It is at least $`m_p`$. We claim

~~~math
       \sum_{p\in\mathcal T}\sum_{(a,b)\text{ through }p}
                      (h_p(a,b)-m_p)\ll AB.                         \tag{5}
~~~

To prove it let $`D_1=X\partial_X`$, $`D_2=Y\partial_Y`$, put $`F_i=D_iF`$, $`F_{ij}=D_iD_jF`$ and form

~~~math
                 K=F_2^2 F_{11}-2F_1 F_2 F_{12}+F_1^2 F_{22}.
~~~

It has degrees at most $3A,3B$ and no common component with $F$. Indeed, in local logarithmic coordinates its vanishing on a smooth arc where $`F_2\ne0`$ means the graph of the second coordinate as a function of the first has zero second derivative. On a vertical component one can exchange coordinates. In either case a common component gives a straight arc in logarithmic coordinates. The direction of that arc must annihilate a nonzero exponent difference since exponentials of distinct linear frequencies are independent, by the Vandermonde determinant. Thus the arc lies on a translate of a one-dimensional algebraic subtorus. Its irreducible Laurent equation is a binomial up to a monomial, by completion of a primitive direction to a basis. Its conjugates have the same exponent difference. Their product would force collinear support for $F$, impossible.

Here are the local details including singular points. Take logarithmic coordinates at $p$ so every direction in question gives a line through the origin. Along such a line choose linear coordinates $(x,y)$ putting it at $y=0$. The expression for $K$ in these coordinates changes only by a nonzero constant factor, as the quadratic form of the Hessian evaluated on the gradient rotated through a right angle. If $F(x,0)$ has order $h$, the restriction of $K$ to the line has order at least $h-2$ by differentiation.

At most $`m_p`$ of the lines have contact strictly greater than $`m_p`$, since they must be zeros of the leading homogeneous part of $F$. Let their number be $s$, with contacts $`h_1,\ldots,h_s`$. Restrict the completed local ring modulo $(F,K)$ to the direct sum of line jets modulo $`x^{h_j-2}`$, interpreting length zero as the zero space. The restrictions are well defined by the preceding orders. The image contains the ideal of powers from $x^{s-1}$ on each line separately. Indeed multiply the other $s-1$ linear equations, then multiply by a series with any desired restriction to the chosen line. Consequently the local intersection multiplicity is at least $`\sum_j(h_j-s-1)_+`$. As $`s\le m_p`$,

~~~math
            \sum_j(h_j-m_p)\le \dim_{\mathbb C}
                      \big(\widehat{\mathcal O}_p/(F,K)\big)+s .
~~~

This proves (5) by Bézout and (4).

## Counting torsion roots over the directions

For a torsion point of order $t$, the directions through it satisfy $`p_1^b p_2^{-a}=1`$. This condition on $(a,b)$ gives a lattice of index $t$, since the two coordinates generate the group of $t$-th roots of unity. Thus there are $O(1+UV/t)$ selected directions through it. In fact order the primitive vectors by angle in the right half plane. Each consecutive pair has determinant at least $t$ in absolute value. The corresponding triangles with the origin have disjoint interiors and lie in a rectangle of area $O(UV)$.

Because $(a,b)$ is primitive the parametrization is injective on the torus, and a nonzero specialization parameter is torsion exactly when its image is. By (4)–(5), the total number of torsion roots with multiplicity over the chosen directions is at most

~~~math
     O\left(AB+UV\sum_{p\in\mathcal T}\frac{m_p}{\mathop{\mathrm{ord}}(p)}\right)
                   \ll AB+UV(AB)^{2/3}.                              \tag{6}
~~~

Indeed the sum of inverse squared orders is $O((AB)^{1/3})$. Up to order $(AB)^{1/3}$ use at most $t^2$ points of order $t$, and above that use $`|\mathcal T|\ll AB`$. Apply Cauchy–Schwarz with (4).

Every retained direction has at least $D/16$ nonzero roots with multiplicity. Since $D\ge P$ and $UVD\ge P^3/(AB)$, (6) is $o(UVD)$ uniformly as $L$ grows. Only a vanishing fraction of directions can have exclusively torsion roots. Some direction therefore has both the required measure and a nontorsion root, proving (1).

## Descent for a factor in a thin set

Apply (1) to a noncollinear factor from the [thin-set theorem (1)–(2)](one-factor-from-many-thin-sets-of-positions.md#a-restriction-on-every-frequency), keeping its notation $R=nH\varepsilon/a$ with $a$ now the normalized Fourier bias and $\varepsilon=o(a)$. We claim there is a nontorsion algebraic unit $\gamma$ with

~~~math
 \boxed{\displaystyle
        \deg\gamma\ll \frac R{\ell(k)}+
                      (R^2/n)^{2/3}(\ln n)^6,\qquad
                  \ln M(\gamma)\le (1+o(1))H .}                     \tag{7}
~~~

Let $`\mathcal L_0`$ be the lattice generated by the actual support differences in the $(i,v)$ coordinates of that theorem. Its determinant $N$ is an integer multiple of $n$. Its shortest nonzero length $\lambda$ is at least a constant times $\ell(k)$, by the shear from $k$ to the nearby odd $k'$. Here we can use Euclidean length. Take a shortest vector and complete it to a basis of $`\mathcal L_0`$, reducing the other vector along it to have parallel component at most $\lambda/2$ in magnitude. The perpendicular component has magnitude $N/\lambda$. By shortest length, $\lambda^2\ll N$ and the second vector has length $O(N/\lambda)$.

Translate one support point to zero and express the differences in this basis. The resulting polynomial has the same log measure by the surjective integral monomial map of real tori, which takes Haar probability to Haar probability. It is irreducible since a factorization would give one in the original Laurent ring. The support differences now generate the full lattice. By determinants and the two width bounds $O(R)$, the degrees before sorting are

~~~math
                         O(R/\lambda),\qquad O(R\lambda/N).
~~~

Consequently $A\ll R/\ell(k)$ and $AB\ll R^2/n$. Use (1) with $L=3\ln n$. Its error is $o(H)$ by the [rate lower bound](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), since $H\gg(\ln\ln n/\ln n)^3$. This proves (7), including when the support differences originally generated a proper sublattice.

## The lower limit at the cubic scale

Write $`\sigma_j`$ for the minimum log binary count per position at width $2^j$ over nontorsion algebraic units. Suppose

~~~math
              C_*=\liminf_{j\to\infty}
                              \sigma_j (j/\ln j)^3<\infty .
~~~

This lower limit is positive by the [degree lower bound](../2026-12-19/long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess). There are [retained indices](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) approaching the same lower limit. Indeed the excluded indices have finite reciprocal sum, so one can move forward by $o(j)$ to a retained index, and $`\sigma_j`$ is nonincreasing by concatenation. Take any sequence of retained indices approaching $`C_*`$ and any minimizing pairs as in (2). The exact minimum and estimates there give

~~~math
     S_n/n=\sigma_j,\qquad
     H\sim C_*(\ln j/j)^3,\qquad
     d\ll X H^{1/3}/\ln(1/H),\qquad X\ll d\ln n .
~~~

In particular $X\asymp dj$ and $\varepsilon\sim X/(nH)$, since $`e^{-c_0/H}=o(1/n)`$.

If (2) fails, pass to a sequence with bias $a$ satisfying

~~~math
             \varepsilon=o(a),\qquad a\|k\|_n\longrightarrow\infty .
~~~

The proof of the thin-set theorem supplies an irreducible factor. If its support is noncollinear then $R=o(nH)$ and

~~~math
         R\,\ell(k)\gg n\exp(cH^{-1/3}\ln(1/H))\gg n^{1+\delta}
~~~

for some fixed $\delta>0$. Thus (7) gives $\deg\gamma\le n^{1-\delta'}$ for a fixed $\delta'>0$, decreased if needed. At width $w=2^{\lfloor(1-\delta'/2)j\rfloor}$ the [embedding box estimate](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives

~~~math
              \sigma_{\log_2 w}\le \ln M(\gamma)
                   +O\big((\deg\gamma)\ln(6w)/w\big)\le(1+o(1))H.
~~~

But the definition of the lower limit gives a lower bound of $(1-\delta'/2)^{-3}(1-o(1))H$, impossible.

## The collinear case

It remains to use common divisibility from the [same lattice on one arc](one-factor-from-many-thin-sets-of-positions.md#lifting-a-single-lattice-of-relations). Write $\kappa$ for the signed least residue of $k'$ and $`K=|\kappa|`$. We have $aK\to\infty$. For a collinear factor its primitive direction in $(i,v)$ is $(1,\kappa)$ up to sign. Indeed the [direction calculation](one-factor-from-many-thin-sets-of-positions.md#what-a-frequency-must-satisfy) gives first coordinate one up to sign and second coordinate congruent to $k'$, of magnitude at most $O(R/d)=o(n)$. In particular $K=o(n)$.

The long arc $U$ in that proof consists of the positions on the lines

~~~math
             v=\kappa i+bn,\qquad 0\le i\lt n,\quad 0\le v\lt m=n/4096 ,
                         \qquad b\in\mathbb Z .
~~~

It has entropy at most $mH+O(X/a)=(1+o(1))mH$ by (3) of that proof. Its nonempty lines give $K$ intervals of length $m/K+O(1)$ and possibly an extra singleton at zero for negative $\kappa$. This follows by solving the displayed inequalities for $i$. The gaps between successive regular intervals have length $(n-m)/K+O(1)$. In particular $m/K\to\infty$.

At price $\tau=\sqrt H$ the minimum log covolume plus $\tau$ times codimension on $U$ is at most $(1+o(1))mH$ by the [absolute Fourier comparison](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists). It is exactly the sum of the separate interval minima at that price. To see this, every optimizing relation lies in the common lattice at price $1/8$ by nesting. Its lift is a multiple of the collinear factor. Grouping the cofactor by parallel lines shows that each line of the product is itself a multiple of that factor, since its support is on just one line. Specialization shows each such line is separately a relation. Hence the optimizer lies in the orthogonal direct sum of the separate kernels. The minimum there is the sum of minima by taking direct sums in one direction, and projecting any lattice to one component and taking the kernel in the other. Projection cannot increase the volume of the orthogonal quotient.

Write $`B_\tau(l)`$ for the interval minimum at price $\tau$ and length $l$ at the unit. Some regular interval length $l=m/K+O(1)$ therefore has

~~~math
                    B_{\sqrt H}(l)\le(1+o(1))lH .                    \tag{8}
~~~

We record the implications of the [native lattice estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). For **any** of our interval lengths with $`S_l/l=O(H)`$, let $`H_l`$ be the log measure of the full native gcd at price $u=\ln\sqrt2$, and $`Y_l=S_l-lH_l`$. Then

~~~math
       H_l\ge H,\qquad B_u(l)-lH_l\asymp Y_l,\qquad Y_l\gg X .        \tag{9}
~~~

For the last estimate, the gcd contains the minimal polynomial of $\alpha$. The [factor degree proof (6)](../2026-12-19/long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) applied to this gcd gives $`d\ll Y_l H^{1/3}/\ln(1/H)`$. In detail its degree and its excess log shift volume at $l$ are $`O(Y_l)`$. At length $`\lceil Y_l/(S_l/l)\rceil\le l`$ the log shift volume is still $`O(Y_l)`$ by monotonicity of that excess. The fourth root determinant estimate there gives the degree bound since $`H\le S_l/l\ll H`$. Thus $`Y_l\gg dj\gg X`$.

At the length in (8) one has $`B_u(l)\le(1+o(1))lH`$ as well. Indeed set $\tau=\sqrt H$. We use [nesting and monotonicity](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#choosing-the-two-widths). At length $\lfloor l/2\rfloor$ the price-$`\tau`$ minimum is at most $`B_\tau(l)`$, strictly less than $\tau\lfloor l/2\rfloor$. Thus its largest optimizer is nonzero and its shifts, using both endpoints, make every site active at length $l$. By the projected determinant estimate (8) there, the codimension is $`O(B_\tau(l)/\ln(1/H))`$. Raising the price to $u$ with this same lattice proves the assertion. Now $`S_l\le2 B_u(l)=O(lH)`$ by the [binary comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). Using (9) yields $X=o(lH)$.

Hence $KX=o(nH)$. For every regular interval length $v$ we now have $`S_v\le vH+O(X)=O(vH)`$ by the [shorter width comparison (5)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md). Apply (9) and the [peak theorem (1)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md) at each such length. The interval entropy is at least $vH+cX$, with an absolute $c>0$ since the correction $O(nH\exp(-c'/H))$ is $o(1)$ here.

Each intervening gap $g$ has $gH/X\to\infty$. The [finite fiber bound (7)](ordinary-binary-words-on-many-separated-blocks.md#a-finite-estimate-for-the-largest-fiber) therefore gives log largest fiber $O(Kd)$ from the tuple of regular interval outputs to their sum. Indeed $`3nH+d\ln(4n)<\ln p`$ and the log volume there satisfies $`C_n=S_n+o(X)`$ by the [affine volume estimate (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). Subtract this log fiber bound from the sum of the independent interval entropies and use $d=o(X)$. Discarding the possible extra singleton cannot increase entropy. We obtain

~~~math
                    mH+O(X/a)\ \ge\ h(U)\ \ge\ mH+c'KX
~~~

for some $c'>0$, contradicting $aK\to\infty$. This proves (2). It leaves open whether the normalized cubic rate has a finite lower limit, and whether the unnormalized rate is bounded below by a positive constant.

## A finite lattice test at every decay rate

Here assume only failure of uniform exponential growth. Let $b$ be the fixed band offset in the [retained-band construction](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) and take the successive record lows of

~~~math
                    z_j=1-\sigma_{j+b}/\sigma_j
~~~

starting at a sufficiently large fixed index. The records are infinite and eventually all retained, as verified below. At each record take any minimizing pair at width $n=2^j$. Define the following set function entirely at the prime. For a mask $`A_0\subseteq[0,n)`$ put $u=\ln\sqrt2$ and

~~~math
 \begin{aligned}
     \Lambda_x(A_0)&=\left\{z\in\mathbb Z^{A_0}:
                       \sum_{i\in A_0}z_i x^i=0\bmod p\right\},
     \\ B(A_0)&=\min_{M\subseteq\Lambda_x(A_0)}
                     \left\{\ln\det M+u(|A_0|-\mathop{\rm rank}M)\right\}.
 \end{aligned}
~~~

The minimum runs over sublattices. Use Euclidean covolume and $\det0=1$. Put $`T_0=\sigma_j^{-1/3}\ln(1/\sigma_j)`$. For every mask with $`B(A_0)\le B([0,|A_0|))`$ and every nonzero frequency modulo $n$,

~~~math
      \boxed{\displaystyle
        a=\frac1n\left|\sum_{i\in A_0}\exp(2\pi\mathrm i ki/n)\right|
                 \ll z_j+\frac1{T_0}+\frac1{\|k\|_n}.}                \tag{10}
~~~

This version uses the lattice cost in the mask condition. No bound on the lower limit at the cubic scale is required. In particular the first two terms together are $`O(\sigma_j^{1/3})`$. The mask comparison is finite since the squared covolumes to be tested are bounded positive integers. The zero lattice shows it suffices to test $\det(M)^2\le2^{\mathop{\rm rank}M}$. At each positive rank one may enumerate the integral exterior vectors up to the bound, test decomposability and check that the saturated lattice in the represented span meets the modular kernel with index dividing the content of the exterior vector. The rates $`\sigma_j`$ and $`\sigma_{j+b}`$ can be computed for large $j$ by the [two prime experiments](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments).

### Which indices are used

For all large indices $`\sigma_j>\sigma_{j+1}`$ by the [strict two-block saving (1)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md), applied at a minimizing unit. Also $`T_0\ll j`$ by the lower bound for the rate. Fix the starting index $`j_0`$. The smallest $`z_i`$ from $`j_0`$ through $j$ is at most

~~~math
 \frac1{j-j_0+1}\sum_{i=j_0}^j\ln(\sigma_i/\sigma_{i+b})
                   \ll \frac{\ln j}{j},
~~~

by telescoping and the same rate lower bound. Thus the positive record lows tend to zero. At a record, stop the sum instead at $j-b$, obtaining

~~~math
               jz_j\ll\ln(1/\sigma_j),\qquad
                         z_j\ll\sigma_j^{1/3}.
~~~

These imply both [retention conditions (3)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). For every integer $l$ with $`2b\le l\le j-j_0`$, summing the disjoint $b$-step drops backwards from $j$ gives

~~~math
           \sigma_{j-l}-\sigma_j\ge
                   \lfloor l/b\rfloor\sigma_j z_j .                   \tag{11}
~~~

Indeed the relative drop at every earlier starting index is at least $`z_j`$, and its starting rate is at least $`\sigma_j`$.

### The exact excess for the lattice cost

Use the minimizing unit $\alpha$ in the [prime-to-unit lift](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) through threshold $u$. The threshold called $U$ there tends to infinity. Thus the minima defining $B$ agree on every mask with the minima at $\alpha$. In this proof extend $B$ to longer intervals using the unit. The [retained estimates](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) and the [native comparison (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give

~~~math
  H\sim\sigma_j,\qquad X=n(\sigma_j-H)\ll n\sigma_j z_j,\qquad
  X\ll dj,\qquad B([0,n))-nH\asymp X .                               \tag{12}
~~~

Here the full gcd has log measure $H$. The upper bound $X\ll dj$ also follows by the embedding box bound.

The excess $`E(A)=B(A)-H|A|`$ is nonnegative on every finite set of positions. In fact any integral relation lattice of rank $r$ has log covolume at least $rH$ by Jensen on successive orthogonal residuals, ordered by increasing leading degree. The remaining coordinates pay $u>H$. This function is translation invariant and submodular by the [intersection and sum inequality for lattice costs](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier). Thus its interval increments decrease and cannot become negative, since the excess stays nonnegative at every length. In particular the excess of every prefix and of the tested mask is $O(X)$, and $2B([0,n))-B([0,2n))\ll X$.

Suppose (10) fails, passing to a sequence with

~~~math
           z_j=o(a),\qquad a T_0\to\infty,\qquad a\|k\|_n\to\infty .
~~~

Set $R=X/a=o(nH)$. The [transfer to every arc (1)](fourier-bias-and-entropy-on-arcs-of-positions.md#from-one-coefficient-to-every-arc) uses only nonnegative submodularity of the excess, translation invariance, and the two-block boundary estimate just given. It therefore applies to $B$. Use the same prefix adjustment for even $k$ as in the [thin-set argument](one-factor-from-many-thin-sets-of-positions.md#passing-to-an-odd-frequency). For every arc at the resulting odd frequency $k'$ intersected with any ordinary interval, the lattice cost on the intersection $J$ satisfies

~~~math
                           B(J)\le H|J|+O(R).                         \tag{13}
~~~

We give the changes needed for the common factor from that argument. On its arc $U$ of length $m=n/4096$, use the full price $u$ throughout, taking largest-rank minimizers. Equation (13) gives $\ln\det M+u D\le2mH$ for the optimizer of codimension $D$. The [shift and specialization proof (5)–(6)](one-factor-from-many-thin-sets-of-positions.md#lifting-a-single-lattice-of-relations) uses this price only in the quotient estimate and the resulting height budget. That budget is now at most $`4mH+u<nH/2`$, so it gives a common irreducible factor $F$ for every optimizing row. The [two width bounds](one-factor-from-many-thin-sets-of-positions.md#narrow-support-in-two-independent-directions) follow using windows of length $\lceil R/H\rceil$ in (13). In each tiling the sum of the codimensions is $O(nH)$ directly since $u$ is fixed.

The [integrated leading coefficient bound](one-factor-from-many-thin-sets-of-positions.md#the-measure-paid-by-one-row) on this same lattice gives
$(m-D)m(F)\le\ln\det M$. Thus

~~~math
                 m(F)\le H+O(R/n),                                  \tag{14}
~~~

since $(m-D)(m(F)-H)\le O(R)-(u-H)D$ and $D=o(m)$. This estimate contains no exponentially small allowance per position.

### The descent with a variable smoothing parameter

If $F$ is noncollinear, (14) gives $m(F)\le(1+o(1))H$, so the [width versus shortest vector estimate (1)](one-factor-from-many-thin-sets-of-positions.md#what-a-frequency-must-satisfy) gives an absolute $c>0$ with

~~~math
              R\ell(k)\gg n e^{cT_0},\qquad R\gg\sqrt n\, e^{cT_0}.
~~~

In the proof of (7) take $`L=3\ln n\,(n/R)^{1/8}`$. This still exceeds $\ln(2AB)$ for the bidegrees used there, while the error in (1) is $O(R/n)$. We obtain a unit $\gamma$ with

~~~math
    \ln M(\gamma)\le H+O(R/n),\qquad
    \frac{\deg\gamma}{R}\ll
        \frac{R}{n}e^{-cT_0}+
          (\ln n)^6 n^{1/12} R^{-5/12}.
~~~

Take $`l=\lfloor c_1 T_0\rfloor`$ with a sufficiently small fixed $`c_1>0`$ that $`2^l\le\min(n^{1/16},e^{cT_0/2})`$, possible by $`T_0\ll j`$. The second term after multiplication by $2^l\ln n$ tends to zero by $R\gg\sqrt n$. For the first term use

~~~math
              \frac{jR}n\ll\frac{j\sigma_j z_j}a
                    \ll\sigma_j T_0\ln(1/\sigma_j)=o(1).
~~~

Thus $(\deg\gamma)\ln n=o(2^{-l}R)$, even if $`z_j`$ is extremely small. Testing $\gamma$ at width $2^{j-l}$ gives $`\sigma_{j-l}\le H+O(R/n)`$ by the embedding bound. By (11)–(12) this forces $`T_0\sigma_j z_j\ll R/n\ll\sigma_j z_j/a`$, contradicting $`aT_0\to\infty`$.

### A collinear factor at a record

If the support of $F$ lies on a line, use (14) and the same direction calculation as before. The primitive direction is $(1,\kappa)$ up to sign. Thus $`K=|\kappa|`$ satisfies $aK\to\infty$ and $Kd\ll R$, so

~~~math
                        K\ll j/a\ll j^2 .
~~~

As in the [collinear argument](#the-collinear-case), the price-$`u`$ cost on $U$ is the sum of the costs on the separate intervals. All their excesses are nonnegative. By (13) some regular interval has length $v=m/K+O(1)$ and

~~~math
                   B_u(v)-vH\ll R/K=o(X).
~~~

Here $`B_u(v)`$ denotes the interval cost. We have $`S_v/v\le2B_u(v)/v=O(H)`$ since $R=o(nH)$. Let $`P_v`$ be the full native gcd there, $`f=\deg P_v`$, $`H_v=\ln M(P_v)`$ and $`Y_v=S_v-vH_v`$. The [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give, with $`E_{P_v}(t)`$ the log volume of its first $t$ coefficient shifts less $`tH_v`$,

~~~math
   H_v\ge H,\qquad
   v(H_v-H)+Y_v+f+E_{P_v}(v)\ll R/K=o(X).
~~~

In particular $`H_v\le H+O(R/n)=(1+o(1))H`$. Every nontorsion irreducible factor of $`P_v`$ has degree at most $`O(Y_v/T_0)`$ by the [factor argument (6)](../2026-12-19/long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) at length $`\lceil Y_v/(S_v/v)\rceil`$, since $`S_v/v\asymp H`$. For each such degree $d'$ we have

~~~math
                \frac{d' j}{nH}
                      \ll\frac{j z_j}{a K T_0}=o(1).
~~~

Thus each of the factors has log measure greater than $H/2$ by testing it at the minimizing width $n$ with the embedding box bound. Since $`P_v`$ already contains the original minimal polynomial, $`H_v=H`$ exactly.

Finally $v/f\gg n/R\gg j$ by the bound for $jR/n$ above, which only used (12) and the assumed bias. Also $\ln(n/v)\ll\ln j$. Therefore the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
        E_{P_v}(n)
           \ll\left(1+\frac{1+\ln(n/v)}{\ln(v/f)}\right)
                         (E_{P_v}(v)+f)=o(X).
~~~

Use the first $n-f$ shifts of $`P_v`$ as a trial lattice at width $n$. Its cost is $`(n-f)H+E_{P_v}(n-f)+u f\le nH+o(X)`$, by monotonicity of the shift excess. This contradicts (12), proving (10).

In particular, a sufficient condition for uniform growth would be a fixed positive normalized bias on such a lattice mask at frequencies with $`\|k\|_n\to\infty`$, along an unbounded subsequence of records whenever there are infinitely many. Constructing these masks remains open.
