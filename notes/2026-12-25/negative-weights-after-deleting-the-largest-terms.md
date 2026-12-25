# Negative weights after deleting the largest terms

## A growth test on the original roots

Take a monic reciprocal irreducible polynomial $P\in\mathbb Z[X]$ of degree $d$ with nontorsion roots. Let $H=\ln M(P)$, $T=H^{-1/3}\ln(1/H)$ for $0<H<1$, and $l=d/2$. To test just the roots of $P$, write $P=\sum_i p_iX^i$ and set

~~~math
   Q=P,\qquad A=\sum_{i\lt l}p_iX^i+\tfrac12p_lX^l,\qquad
   w_z=-\frac{A(z)}{zQ'(z)}\quad(Q(z)=0).
~~~

At unit roots the weights are real. Charge every off-circle root and every unit root of negative weight. For a set $J$ of omitted roots write

~~~math
   C(J)=\sum_{\substack{z\text{ charged}\\ z\notin J}}\ln(1+8d|w_z|).
~~~

**Theorem.** There are absolute constants $c_1,c_2>0$ such that for sufficiently small $H$,

~~~math
  \boxed{\displaystyle
    |J|\le c_1\sqrt{\frac{dT}{\ln d}}
         \quad\Longrightarrow\quad C(J)\ge c_2 dT .}                 \tag{1}
~~~

In particular, the cost per degree grows without bound even after removing the largest terms. For Salem polynomials both real roots can be removed, so the bound concerns just the negative weights on the circle.

The same assertion holds simultaneously for the [odd shifts](the-negative-weights-of-an-integral-circle-quadrature.md#counting-the-negative-weights-without-measuring-them)
$Q=(1\pm X^j)P$, $1\le j<d$ odd, with $A$ the lower $t=(d+j+1)/2$ coefficients of $Q$. Use the weights defined by these $A,Q$ and charge the indicated roots of $Q$. For every fixed $0<\delta<1$, whenever $j\le(1-\delta)d$ one can also **discard all roots of the multiplier for free**, with constants allowed to depend on $\delta$.

**Consequence for binary sums.** At an odd prime $p$, let $n=\lceil\log_2 p\rceil$ and take $x$ of order at least $n$. Use the [factor selected by equal binary sums](the-negative-weights-of-an-integral-circle-quadrature.md#one-test-selected-by-binary-coincidences-in-the-prime-cycle). For any fixed $K>0$, it suffices that a reciprocal nontorsion winner admit one of the tests above with

~~~math
       |J|\le K\sqrt{d/\ln d},\qquad C(J)\le Kd .                    \tag{2}
~~~

Then for all sufficiently large $p$, the largest probability of any sum of the first $n$ powers with independent fair binary coefficients is at most $e^{-cn}$ and there are at least $e^{cn}$ distinct sums. Here $c>0$ depends only on $K$ and on $\delta$ if using the free omission. Indeed failure forces $H\to0$ on a sequence by the voting argument, contradicting (1). The empty list, cyclotomic and nonreciprocal cases are already covered there.

A bounded sum of $|w_z|$ on the remaining charged roots suffices in (2). More generally if those $|w_z|$ are at most $d^B$ for fixed $B\ge0$, (1) requires at least a constant times $dT/\ln d$ remaining charged roots as $H\to0$. The previous [fixed cost per degree](the-negative-weights-of-an-integral-circle-quadrature.md#a-fixed-positive-gap-from-the-circle-roots) required a small constant in the cost test.

There is a quantitative bound even when (2) fails. For one test on such a winner, sort the nonzero charges $a_i=\ln(1+8d|w_z|)$ in decreasing order, and put

~~~math
     B_* = 1+\frac1d\min_{0\le h\le\#\{i\}}
                   \left(h^2\ln d+\sum_{i>h}a_i\right).
~~~

With $g$ the negative log of the largest atom divided by $n$,

~~~math
      \boxed{\displaystyle
        \frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|
                  \ge g\gg\left(\frac{\ln(2B_*)}{B_*}\right)^3 .}     \tag{2a}
~~~

The constant is absolute for the original and ordinary shifted tests and can depend on $\delta$ with the free omission. One may minimize $`B_*`$ over tests with the same constants. To prove this, along any sequence with $g\to0$ the winning polynomial has a complex-root atom of size at least $e^{-4ng}$ by the voting argument. The [binary word fiber bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) therefore gives $4g\ge I(H)$ with $I(H)\sim H$ as $H\to0$. For each $h$ either the deletion penalty or the remaining cost in (1) is at least a constant times $dT$. Thus $`B_*\gg T`$ and $`\ln(2B_*)/B_*\ll H^{1/3}`$. This proves (2a) since any sequence defeating it would have $g\to0$. The bound leaves the uniform exponential rate open when the minimum grows without bound.

## The energy used in the proof

All estimates below are for $H$ tending to zero. Write $`\mathcal Z=\{1/z:P(z)=0\}`$, also the root set of $P$. Define

~~~math
  N=\lceil d H^{-9}\rceil,\qquad r=e^{-1/N},\qquad
  a_u=\bar u/\max(1,|u|)^2,\qquad
  \mathcal E(S)=\sum_{k\ge1}\frac{r^k}{k}\left|\sum_{u\in S}a_u^k\right|^2,
  \qquad F=\mathcal E(\mathcal Z)/d .
~~~

We will use

~~~math
          T\ll F\ll\ln d,\qquad \ln N\ll\ln d .                       \tag{3}
~~~

Write $E_P(N)$ for the log volume of the coefficient vectors of $P,XP,\ldots,X^{N-1}P$ minus $NH$. The [fine width estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $T\ll 1+E_P(N)/d$ and $T\ll\ln d$, since the discriminant is a nonzero integer. In particular $\ln(1/H)=o(T)$ and $\ln N\ll\ln d$. In the [finite angular comparison (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) take $n=k=K=N$ with any cycle length greater than $2N$ and complete the squares. This gives $E_P(N)\ll d+\sum_{k\le N}|\sum_{\mathcal Z}a_u^k|^2/k\ll d+\mathcal E(\mathcal Z)$. Both inputs allow torsion quotients between distinct roots.

For the upper bound put $b_u=\max(1,|u|)$ and define

~~~math
      L_v(u)=b_u b_v|1-r a_u\overline{a_v}|.
~~~

As in the [discriminant calculation](the-negative-weights-of-an-integral-circle-quadrature.md#bounding-the-first-singular-values-together), $`L_v(u)\ge\sqrt r\,|u-v|`$. Hence for $S\subseteq\mathcal Z$ of size $s$, with $\Delta(S)=\prod_{u\ne v\in S}|u-v|$ over ordered pairs,

~~~math
     \mathcal E(S)\le s\ln(2N)-\ln\Delta(S)+2sH+s^2/(2N).            \tag{4}
~~~

Indeed the energy equals $-\sum_{u,v\in S}\ln |1-r a_u\overline{a_v}|$. The diagonal uses $1-r\ge1/(2N)$. Taking the full set proves (3).

Set $M=\sqrt{dF\ln d}$. The proof will discard $O(h+1)$ original roots, where $h\le c\sqrt{dF/\ln d}$ for a sufficiently small fixed $c$. For every such remainder $S$,

~~~math
    \mathcal E(S)^{1/2}\ge\sqrt{dF}-(d-s)\sqrt{\ln(2N)} .
~~~

This is the triangle inequality in the defining sum. Thus, by (4) and $\ln(N/d)=o(F)$, upon decreasing $c$ if necessary,

~~~math
               s\ln d-\ln\Delta(S)\ge dF/2 .                         \tag{5}
~~~

The loss in this discriminant bound persists for an arbitrary choice of the discarded roots.

## Controlling the factors at deleted points

All points below lie in the annulus $e^{-H}\le |v|\le e^H$. For the same $S$ as in (5), uniformly in $v$,

~~~math
      \sum_{u\in S}\ln L_v(u)=s\ln b_v+O(M).                         \tag{6}
~~~

Indeed the log series and Cauchy–Schwarz give error at most $\sqrt{\mathcal E(S)\ln(2N)}+H$, and $\mathcal E(S)\ll dF$ by the triangle inequality. In particular
$\sum_S\ln|u-v|\le s\ln b_v+O(M)$.

We need a lower estimate when the point $v$ can be arbitrarily close to the retained set. Suppose $v,y\notin S$, and $|u-y|\le2|u-v|$ for every $u\in S$. Then

~~~math
     \sum_{u\in S}\big(\ln|u-v|-\ln|u-y|\big)
                           \ge -s\ln b_y-O(M).                       \tag{7}
~~~

To see this, put $g_v(u)=\ln(L_v(u)/|u-v|)\ge-1/(2N)$. On this annulus $L_v(u)$ is uniformly Lipschitz in each argument. At $r=1$ it equals $|u-v|$ whenever $|u|=1$. Consequently

~~~math
     L_v(u)\le |u-v|+O(N^{-1}+|\ln|u||).
~~~

On $|u-v|\ge d^{-1/2}$ the sum of the positive parts of $g_v$ is $O(\sqrt d)$, because $\sum_{\mathcal Z}|\ln|u||=2H$. At every closer point, $L_v(u)\le L_y(u)+O(|u-v|)$, hence $g_v(u)\le g_y(u)+O(1)$.

There are $O(\sqrt{dF})$ closer points. Their angles lie within $O(d^{-1/2})$ of the angle of $v$. The Fejér kernel of integral one and order $m=\lfloor c'\sqrt d\rfloor$ for a small absolute $c'>0$ is at least a constant times $m$ there. For $1\le k<m$ the sum of $e^{-ik\arg u}$ over $\mathcal Z$ differs from $\sum_{\mathcal Z}a_u^k$ by at most $2kH$. Summing the kernel and using Cauchy–Schwarz bounds the count by

~~~math
    O\left(\frac d m+mH+\frac1m
             \sqrt{dF\sum_{k\lt m}k r^{-k}}\right)=O(\sqrt{dF}).
~~~

Thus $\sum_S g_v\le\sum_S g_y+O(M)$. Using (6) proves (7).

We will also use $\ln^+|2A(z)|\ll M+d\ln^+|z|$ for roots of $P$. Indeed applying (6) to $\mathcal Z$ at $|v|=1$ bounds $`\ln\|P\|_\infty`$ on the circle by $O(M)$. The coefficients of $2A$ are bounded by four times this supremum norm.

## A positive matrix after projection

Write $\iota z=1/\bar z$. Enlarge $J$ by its images under $\iota$, at most doubling its size. In the version discarding the multiplier, only omitted roots of $P$ are included in $J$. Put $h=|J|$ after this enlargement. It suffices to prove the estimate for this enlarged set. We may assume $h\le c\sqrt{dF/\ln d}$ by (3).

In the unshifted case take $t=d/2$. In all cases $Q-A$ has delay at least $t$ and $\deg A<\deg Q$. The identity $A(z)/Q(z)+A(1/z)/Q(1/z)=1$ gives $w_{\iota z}=\bar w_z$ by the residues and reality of the coefficients. The partial fractions of $A/Q$ are $\sum_z w_z/(1-X/z)$. The constant term is one and the next $t-1$ coefficients vanish. Thus with $v_m(u)=(1,u,\ldots,u^{m-1})^{\mathsf T}$,

~~~math
        I_t=\sum_{Q(z)=0}w_z v_t(1/z)v_t(1/(\iota z))^* .             \tag{8}
~~~

Take $B=1$ unless discarding the multiplier, in which case $B=1\pm X^j$ with the same sign as in $Q$. Compress by coefficient multiplication by $B$ on polynomials of length $a=t-\deg B$. The resulting matrix is at most $4I_a$ in positive semidefinite order. Its expansion is (8) with $t$ replaced by $a$ and $w_z$ replaced by

~~~math
                         \omega_z=w_z B(1/z)B(z).
~~~

All grid terms disappear when $B\ne1$. The sign at each surviving unit root is unchanged. In all cases $a$ is at least a fixed positive fraction of $d$.

Project in $\mathbb C^a$ orthogonally off the span of $v_a(1/z)$ for $z\in J$ and call this projection $\Pi$. Put $x_z=\Pi v_a(1/z)$, and on the range of $\Pi$ put

~~~math
       R=\sum_{\substack{z\text{ charged}\\z\notin J}} |\omega_z| x_zx_z^* .
~~~

Use the prescribed charged set, omitting the grid in the free version. The following two estimates hold on the range of $\Pi$.

~~~math
    4I+2R\ \ge\ \sum_{P(z)=0}|\omega_z|x_zx_z^* ,
       \qquad \ln\det(4I+2R)\le C(J)+O(d).                          \tag{9}
~~~

Indeed a conjugate reciprocal pair in (8) is bounded below by minus its two terms in $R$, by the scalar square inequality. A negative circle term uses exactly its own correction. The positive circle terms outside $P$ can be dropped. For the determinant, add the rank-one terms successively, using $`\|x_z\|^2\le d\exp(2d|\ln|z||)`$ and $|\omega_z|\le4|w_z|\exp(d|\ln|z||)$. The sum of the radial log costs is $O(dH)$.

## Reserving roots before sampling

Let $`V=\{1/z:z\in J\}`$. Remove $V$ from $\mathcal Z$ where they intersect. For each $v\in V$ in turn, reserve the two nearest still available elements of $\mathcal Z$, removing them from availability. Write $S$ for the remaining set after also dropping fewer than $b$ extra elements to make $s=|S|$ divisible by $b$. Here $b$ is a fixed integer at least two chosen large enough that $s/b+h\le a$. For example take $b=4$ in the ordinary tests and $b=\lceil4/\delta\rceil$ when discarding the multiplier. We have $h=O(\sqrt d)$ by (3), so these choices work for sufficiently large $d$. The reserved elements are omitted only in the lower bound, at no cost in projection dimension.

The reason for reserving two points per deletion is the squared Vandermonde factor in the projected volume below. We claim

~~~math
   \sum_{u\in S}\ln |\omega_{1/u}|+
           2\sum_{u\in S,\ v\in V}\ln|u-v|
       \ge -\ln\Delta(S)-O\big(d+(h+1)M\big).                        \tag{10}
~~~

Here $\omega_{1/u}$ denotes the weight in (9). Indeed $\prod_{P(z)=0}|2A(z)|\ge1$ by the integral resultant, since $\deg A<d$. The bound after (7) shows that restricting to $1/u$ with $u\in S$ costs $O((h+1)M+dH)$ in the log. The extra denominator from $Q'(z)/P'(z)$ costs at most $d\ln2+jH$ in the shifted case. If present, the two factors from $B$ have a nonzero integral resultant product in absolute value over all the roots, and the discarded factors cost $O(d+dH)$ in the log. The factors $|z|$ in the definition of $w_z$ cost $O(H)$.

By reciprocity $|P'(1/u)|=|u|^{2-d}|P'(u)|$. Thus $-\ln\Delta(S)$ accounts for the derivative terms within $S$, up to a total radial error $O(dH)$. Of the remaining derivative factors, those for the two points $y$ reserved for each $v$ are each paired with one copy of $|u-v|$ in (10). The nearest-point choice gives $|u-y|\le2|u-v|$ for every retained $u$, so (7) applies. For the other discarded points use the upper bound after (6). All the $s\ln b_y$ costs sum to at most $dH$. This proves (10).

For any $U\subseteq S$ of size $s/b$ the projected squared volume satisfies

~~~math
  \det\big(\langle x_{1/u},x_{1/y}\rangle\big)_{u,y\in U}
   \ge \Delta(U)\prod_{u\in U,\ v\in V}|u-v|^2
                         \exp\big(-O(h^2\ln d+dH)\big).              \tag{11}
~~~

It is the squared volume for the combined nodes $U\cup V$ divided by that for $V$. In the numerator retain the minor on the first $|U|+h$ rows, giving $\Delta(U\cup V)$. In the denominator the squared volume is at most $\Delta(V)\exp(O(h^2\ln d+dH))$. To see this, order $V$ by increasing modulus and replace column $i$ by its divided difference on the first $i$ nodes. This divides the squared volume by $\Delta(V)$. The entry from $X^k$ is zero for $k<i-1$, and otherwise is the sum of all monomials of degree $k-i+1$ in the first $i$ nodes. This follows by the divided difference recursion or by expanding $Z^{i-1}/\prod_{j\le i}(1-v_j Z)$. Its magnitude is at most $\binom{k}{i-1} b_{v_i}^{a}$. Multiply the squared column norm bounds and use $\sum_V\ln b_v\le H$ to obtain (11), including the empty-set convention.

## Sampling one point per angular block

Group the $s$ points in angular order into consecutive blocks of size $b$. Choose one point independently and uniformly from each block to form $U$, and put $p_0=1/b$. Let $L_0$ be the sum of $\ln|u-v|$ on ordered distinct pairs within blocks. Then

~~~math
   \mathbb E\ln\Delta(U)=p_0^2(\ln\Delta(S)-L_0),\qquad
       L_0\le -(b-1)s\ln d+O_b(d).                                  \tag{12}
~~~

Indeed the sum of within-block distances is $O_b(1)$. The angular spans sum to at most $2\pi$ and the radial deviations sum to $O(H)$. Use the arithmetic-geometric mean inequality on the $(b-1)s$ distances. Sampling an unrestricted random subset would lose this contribution.

By (9), the determinant of $4I+2R$ is at least the squared volume in (11) times $\prod_{u\in U}|\omega_{1/u}|$. This follows by compressing to the span of the selected vectors, or by eigenvalue monotonicity since all other eigenvalues are at least four. Take logs and expectations. Equations (10)–(12) yield

~~~math
  C(J)\ge p_0(1-p_0)\big(s\ln d-\ln\Delta(S)\big)
          -O_b\big(d+(h+1)M+h^2\ln d\big).
~~~

By (5) the main term is at least $p_0(1-p_0)dF/2$. Since $F\to\infty$, the error is smaller than half that amount for sufficiently small $c$ in $h\le c\sqrt{dF/\ln d}$ and sufficiently small $H$. This proves (1) by (3).

## Matching opposite signs at the mean spacing

The cost has a local constraint. Even large totals of both signs are insufficient if they occur in different parts of the circle. We first give a version involving just $P'$ and distances between roots.

Fix $\epsilon>0$. As above write $l=d/2$, and on the circle let

~~~math
          R(\theta)=e^{-il\theta}P(e^{i\theta}).
~~~

This is real. At a circle root $z=e^{i\theta}$ use the sign of $R'(\theta)$, which alternates around the circle. Give **every** root capacity

~~~math
                    c_z=\ln(1+8d/|P'(z)|).
~~~

Delete any set $J$ of roots. On the surviving circle roots form the bipartite graph joining opposite signs at circular distance at most

~~~math
                         (1+\epsilon)\frac{2\pi}{d}.                 \tag{13}
~~~

A matching here assigns a nonnegative real amount to each edge, with total at each vertex at most its capacity. Let $\mathcal M$ be its maximum total, and put $C_{\rm off}=\sum_{z\notin J,\ |z|\ne1} c_z$.

**Local bound.** There are constants depending only on $\epsilon$ such that as $H\to0$,

~~~math
   \boxed{\displaystyle
       |J|\le c_\epsilon\sqrt{\frac{dT}{\ln d}}
           \quad\Longrightarrow\quad
       C_{\rm off}+\mathcal M\gg_\epsilon dT .}                       \tag{14}
~~~

For Salem polynomials one may delete the two real roots. Thus a total of order at least $dT$ must pass between opposite signs within (13), even after the permitted further deletions. If $1/|P'(z)|\le d^B$ on the remaining circle roots for a fixed $B\ge0$, there must be at least a constant times $dT/\ln d$ **vertex-disjoint** such pairs. Indeed the endpoints of any maximal matching in the ordinary sense meet all edges, and each endpoint has capacity $O_B(\ln d)$.

The same local bound holds with the original unshifted weights $w_z$ at the start of this note, using their signs and $c_z=\ln(1+8d|w_z|)$. Use the corresponding capacities also at off-circle roots.

### A simultaneous test for differences of binary words

Fix $0<\alpha<1/2$, take $m=\lfloor\alpha d\rfloor$, and choose **any distinct** $`u,v\in\{0,1\}^m`$. Put

~~~math
  f(\theta)=\sum_{j=1}^m(u_j-v_j)\sin(j\theta),\qquad
  A(X)=X^l\sum_{j=1}^m(u_j-v_j)(X^j-X^{-j}),\qquad
  w_z=-A(z)/(zP'(z)).
~~~

On the circle $w_z=2f(\theta)/R'(\theta)$. Give each root capacity $\ln(1+8d|w_z|)$ and use the signs of these weights. In (13) replace the distance by

~~~math
                         (1+\epsilon)\frac{\pi}{l-m}.              \tag{15}
~~~

Then (14) holds simultaneously for every pair of words, with constants depending only on $\epsilon,\alpha$. In fact it holds for any nonzero integer coefficient vector with entries of magnitude at most $d^B$ for fixed $B$, with constants also allowed to depend on $B$. No unit root gives a tie because $A$ is nonzero of degree less than $d$.

For the [prime-cycle test](#a-growth-test-on-the-original-roots), any one instance of (14) gives a quantitative bound. Given the graph and the prescribed deletions, put

~~~math
       B_{\rm loc}=1+\frac{|J|^2\ln d+C_{\rm off}+\mathcal M}{d}.
~~~

Then (2a) holds with $B_{\rm loc}$ in place of $`B_*`$, by the same proof. In particular, it suffices to find **one** binary pair with $B_{\rm loc}$ bounded, including the off-circle cost. This tests the local agreement of the two sine sums with the alternating derivative signs. The graph and the words may be chosen after the winning factor is known.

### Separating two sets of angles

We give the approximation argument to keep the distance constant explicit. On the circle, two finite sets $E_+,E_-$ at mutual distance at least $s$ can be given opposite signs by a real trigonometric polynomial of degree at most $k$ with a positive margin whenever $(k+1)s>\pi$. More precisely there is a polynomial $L$ with $`\|L\|_\infty\le2`$ and

~~~math
           \pm L\ge 1-\pi/((k+1)s)\quad\text{on } E_\pm .           \tag{16}
~~~

If one set is empty use a constant. Otherwise take the function $g$ equal to $`1-2\mathop{\mathrm{dist}}(\theta,E_+)/s`$ clipped to $[-1,1]$. Its Lipschitz constant is at most $2/s$.

For completeness, put $n=k+1$ and use the periodic sawtooth $D(\theta)=\pi-\theta$ for $0<\theta<2\pi$. Interpolate it at $j\pi/n$, $1\le j\le2n-1$, by a real trigonometric polynomial $q$ of degree at most $k$. Existence and uniqueness follow from the zero count. On $(0,2\pi)$ the derivative of $D-q$ has at most $2k$ zeros. Rolle's theorem forces all the interpolation zeros to be simple with no extra ones. The jump of $D$ then gives $`\mathop{\mathrm{sgn}}(D-q)=\mathop{\mathrm{sgn}}\sin(n\theta)`$ away from the zeros. This sign is orthogonal to all frequencies through $k$, so with normalized measure,

~~~math
    \int|D-q|=\int D(\theta)\mathop{\mathrm{sgn}}\sin(n\theta)
                            \,\frac{d\theta}{2\pi}=\frac{\pi}{2n}.
~~~

The last identity follows by pairing adjacent intervals of length $\pi/n$. By integration by parts $`g=\int g+D*g'`$, with normalized convolution. Replacing $D$ by $q$ costs at most $\pi/(ns)$ in supremum norm, proving (16).

### Proof of the local bound

Use the notation $w_z=-A(z)/(zP'(z))$ in all three versions. For (13) with derivative signs take

~~~math
                A=iX^l,\qquad w_z=-i z^{l-1}/P'(z).
~~~

Then $w_z=1/R'(\theta)$ on the circle. Outside the circle its magnitude differs from $1/|P'(z)|$ by $|z|^{l-1}$, costing at most $O(dH)$ in the sum of logs. In both this version and (15) the matrix in (8) is **zero**, with $t=l$ and $t=l-m$ respectively. Indeed $A/P$ vanishes to order at least $t$, and $A(X)=-X^d\overline{A(1/\bar X)}$, so $w_{\iota z}=\bar w_z$. In the unshifted half-polynomial version the matrix is still $I_l$. In each case the estimates needed for (10) hold. For $iX^l$ the full product of $|A|$ at the roots is one, and for the binary differences the integral resultant is nonzero and the coefficients are bounded.

Let $s=(1+\epsilon)\pi/t$. By the finite max-flow min-cut theorem the maximum matching amount equals the minimum total capacity of a vertex cover. To see the correspondence, connect a source to positive vertices and negative vertices to a sink with the prescribed capacities. Direct each graph edge from positive to negative with capacity larger than the sum of all capacities. The positive vertices on the sink side and negative vertices on the source side of a minimum cut form the cover. Conversely any cover gives such a cut.

Remove a minimum cover **only for the choice of signs**, keeping all its points in the determinant. The remaining positive and negative angle sets have mutual distance greater than $s$. Choose

~~~math
           k=\left\lfloor\frac{1+\epsilon/2}{1+\epsilon}\,t\right\rfloor .
~~~

By (16) we have a real trigonometric polynomial $L$ of degree at most $k$ agreeing with both signs with margin at least $\eta=\epsilon/(2+\epsilon)$. Interpret it as a Laurent polynomial, so $L(\iota z)=\overline{L(z)}$. For a real parameter $\tau\in[-\eta/2,\eta/2]$ put $U=(L+\tau)/3$. Then $|U|\le1$ on the circle. There is a single choice of $\tau$ for which

~~~math
                    \sum_{P(z)=0}\ln^-|U(z)|\ll_\epsilon d .          \tag{17}
~~~

Here $\ln^- a=\max(0,-\ln a)$. Indeed for uniform $\tau$, the probability that $|U(z)|<e^{-y}$ is at most $\min(1,6e^{-y}/\eta)$ for $y\ge0$, even for nonreal $L(z)$. Integrate and sum. This step allows the signs and $L$ to depend on all the roots. No arithmetic property of $U$ is needed.

Replace $w_z$ by $w_z U(z)$ and use length $a=t-k$, a fixed positive fraction of $d$. The new moment matrix has norm at most one. In the zero case each entry still vanishes, since its indices after expanding $U$ are of magnitude at most $t-1$. In the identity case the entries are Fourier coefficients of $U$, giving a compression of multiplication by a function of modulus at most one. The paired weights still have the required symmetry.

Now apply the projection and sampling proof (9)–(12), with $B=1$ and these new weights. The lower bound (10) loses at most $O_\epsilon(d)$ by (17), also on any retained subset. On the circle only cover vertices can contribute negative terms outside $J$, at total cost at most $\mathcal M$. Off the circle, $|U(z)|\le\exp(k|\ln|z||)$ by the maximum principle applied to $X^kU$ inside and the reversed polynomial outside. Thus the upper bound in (9) becomes $C_{\rm off}+\mathcal M+O(d)$, since the radial costs sum to $O(dH)$. Choose $b=\lceil2d/a\rceil$ in (10)–(12), bounded for fixed $\epsilon,\alpha$. In particular the determinant lower bound holds with $J$ enlarged under $\iota$ as before, which only reduces the needed cost. This proves (14).

It remains open whether one can find a test with $B_{\rm loc}$ uniformly bounded. A counterexample sequence would have to support these local matches for every pair of words, with large off-circle contributions allowed in the general signature.

## Disjoint pairs with two small derivatives

The separation threshold can approach the mean spacing. No upper bound on individual weights is required.

**Theorem.** There are absolute constants $c,c'>0$ with the following property. For sufficiently small $H$, put $\xi=\exp(-cT)$ and choose **any** $\xi\le\epsilon\le1$. Define

~~~math
                  K=c'\sqrt{\frac{\epsilon dT}{\ln d}} .
~~~

Then at least one of the following holds.

* At least $K$ roots $z$ in the open unit disk have $|P'(z)|\le d\xi$.
* There are at least $K$ vertex-disjoint pairs of unit roots of opposite signs of $R'$ satisfying

~~~math
        \mathop{\mathrm{dist}}(\theta_1,\theta_2)\le (1+\epsilon)\frac{2\pi}{d},
        \qquad |P'(z_1)|,\ |P'(z_2)|\le d\xi .                        \tag{18}
~~~

For Salem polynomials only the second alternative is possible as $H\to0$. The count tends to infinity even for $\epsilon=\xi$, since we can take $\xi\ge d^{-1/4}$ by (3). More generally, for any fixed $0<\gamma<1/2$, by reducing $c$ we can take $\epsilon=\xi\ge d^{-\gamma}$, so that eventually $K\ge d^{1/2-\gamma}$. The paired roots need not be consecutive.

### Keeping track of the shrinking margin

Use just the derivative weights, $t=l=d/2$. Call a root small if $|P'(z)|\le d\xi$. Suppose both alternatives fail. Delete every small interior root and its reciprocal conjugate. Delete the endpoints of a maximal set of disjoint pairs of small unit roots satisfying the sign and distance conditions. This gives an $\iota$-invariant set $J$ of size $h\le4K$.

Use (16) on just the surviving small unit roots of the two signs. They are separated by maximality. Apply the perturbation giving (17), now with explicit upper bound $d(\ln(1/\epsilon)+O(1))$, by integrating the displayed probability bound there. The new length $a=t-k$ satisfies $a\asymp\epsilon d$, and $\ln(1/\epsilon)\le cT$. We choose $c$ small enough that $\epsilon\ge d^{-1/4}$.

**Balance the two off-circle columns.** In the correction and in the positive sum on the right in (9), replace $|\omega_z|=|w_zU(z)|$ by

~~~math
                    r_z=|w_zU(z)|\,|z|^{a-1}.
~~~

The matrix of moments itself is unchanged. The pairwise lower bound still holds because $r_z r_{\iota z}=|\omega_z|^2$, exactly the product needed in the scalar square inequality. On the circle the correction has not changed. For a surviving interior root write $\rho=-\ln|z|$. Then

~~~math
       |w_z|=|w_{\iota z}|=\frac{|z|^{l-1}}{|P'(z)|}
                 \le\frac{e^{-(l-1)\rho}}{d\xi}.
~~~

Since $|U|$ at both roots is bounded by $e^{k\rho}$, both modified weights $|\omega|$ are at most $e^{-(a-1)\rho}/(d\xi)$. It follows that

~~~math
               r_z\|x_z\|^2,\quad r_{\iota z}\|x_{\iota z}\|^2
                                       \ \le\ \frac a{d\xi},
~~~

using $`\|x_z\|^2\le a\max(1,|z|^{-2(a-1)})`$. The same trace bound holds for every negative unit term since all surviving small unit roots have been given the correct sign. Thus the new correction $R$ has trace at most $a/\xi$. By concavity of the log, padding by zero eigenvalues to length $a$ if necessary,

~~~math
                      \ln\det(4I+2R)\le a\ln(4+2/\xi).               \tag{19}
~~~

**Lower estimate.** Take $b=\lceil 2d/a\rceil$ in (10)–(12), so $p_0=1/b\asymp a/d$ and $b=O(d^{1/4})$. The constants below are absolute. We have $h=o(a)$ and $s/b+h\le a$ for sufficiently large $d$.

* The discarded count is $O(h+b)$, and $(h+b)\sqrt{\ln(2N)}\le (O(c')+o(1))\sqrt{dF}$ by (3). Thus (5) still holds for sufficiently small $c'$.
* The error in (10) is at most $O(d+(h+b)M)+d\ln(1/\epsilon)+2aH$ after including the filter and the change to $r_z$. Here $(h+b)M\le(O(c')+o(1))dF$.
* In (11) the divided differences have length $a$, so the log loss is $O(h^2\ln d+aH)\le (O((c')^2)+o(1))aF$.
* In (12) the sum of within-block distances is $O(b^2)$ by the same angular spans and radial deviations. Thus $L_0\le(b-1)s\ln(Cb/d)$ for an absolute $C$, as $s\sim d$. The extra log loss after sampling is $O(p_0 d(1+\ln b))$.

Taking $c'$ sufficiently small and combining the estimates as before gives, with absolute $c_0,C_0>0$,

~~~math
      \ln\det(4I+2R)\ge
        c_0 a F-C_0 a(1+\ln(1/\epsilon))-o(aF).
~~~

Since $F\gg T$ and $\ln(1/\xi)=cT$, choosing $c$ sufficiently small makes this incompatible with (19). This proves the theorem.

In particular, fix $\eta>0$ and $0<\gamma<1/2$. An absolute binary growth rate follows on the class of Salem winners having fewer than $d^{1/2-\gamma}$ disjoint opposite-sign pairs with **both** derivatives at most $\eta d$ and distance at most $(1+\eta)2\pi/d$. This follows by the same sequence argument as (2), with the rate allowed to depend on $\eta,\gamma$. Establishing a bound that covers all winners remains open.

### Integer readings of binary words that survive erasures

For Salem polynomials the shrinking-margin conclusion holds simultaneously for all the binary differences in (15). Fix $0<\alpha<1/2$, take $m=\lfloor\alpha d\rfloor$ and $t=l-m$. There are $c,c'>0$ depending only on $\alpha$ such that, with the same $\xi,\epsilon,K$ as in (18), **every** pair of distinct words has at least $K$ disjoint pairs of circle roots satisfying

~~~math
  \mathop{\mathrm{dist}}(\theta_1,\theta_2)\le(1+\epsilon)\pi/t,\qquad
  |f(\theta_i)|\ge\frac{|P'(z_i)|}{2d\xi}\quad (i=1,2),\qquad
          \frac{f(\theta_1)f(\theta_2)}{R'(\theta_1)R'(\theta_2)}<0 .     \tag{20}
~~~

Indeed delete the two real roots at the start, and use the binary weights. Mark the unit roots where $|w_z|\ge1/(d\xi)$. If (20) fails, delete the endpoints of a maximal collection of such pairs. The surviving marked roots of opposite signs of $w_z$ are separated. Choose $U$ as in (16)–(17) to give these roots the correct sign. All negative terms that remain have magnitude at most $1/(d\xi)$, giving (19) with no off-circle terms. The lower estimate applies with $a\asymp_\alpha \epsilon d$. The product estimate for the binary numerator uses its nonzero integral resultant, and at the $O(h+b)$ discarded roots its log cost is at most $O((h+b)\ln d+dH)$ in total. Thus the contradiction is uniform in the words.

In particular assign to a word $u$ one integer at each unit root $z=e^{i\theta}$ by

~~~math
      I_z(u)=\left\lfloor
           \frac{2d\xi}{|P'(z)|}\sum_{j=1}^m u_j\sin(j\theta)
               \right\rfloor .
~~~

The two integer vectors for distinct words differ in at least $2K$ coordinates, since each endpoint in (20) gives a difference of at least one before taking floors. Consequently **all $2^m$ words remain distinct after erasing any fewer than $2K$ coordinates**. The coordinates here are indexed by individual unit roots, including both members of each conjugate pair. This statement concerns the separate integer readings. Transferring their separation to a single modular sum at the full binary length remains open.
