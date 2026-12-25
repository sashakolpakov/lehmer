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

The proof forces large cost at **each** admissible split. It leaves open whether a single polynomial can sustain this cost at every split as $H\to0$.
