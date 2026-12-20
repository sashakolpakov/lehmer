# The degree from one sphere at growing rank

Let $p$ be prime, $n=\lceil\log_2p\rceil\ge20000$ and $x\in\mathbb F_p^\times$ of order at least $n$. Use the additive Cayley graph on the signed steps $\pm x^i$ for $0\le i\lt n$. Write $D$ for its diameter, $V_j$ for the ball count at zero and $a_j=V_j-V_{j-1}$ for the sphere count. Suppose $D\ge n^{14}$ and put

~~~math
       k=\left\lfloor\frac D{64n}\right\rfloor,\qquad
       R=\frac{k a_k}{V_k},\qquad
       L=\frac{\ln p-R\ln(D/n^{11})}{n}.
~~~

**Theorem.** There is a monic irreducible $P\in\mathbb Z[T]$ with unit constant coefficient, no root of unity and $P(x)=0\bmod p$. Write $d=\deg P$ and $H=\ln M(P)$, where $M$ denotes Mahler measure. Then

~~~math
 \boxed{\begin{aligned}
     nH+d\ln(D/(8n))&\lt\ln p\le nH+d\ln(3D),
    \\ 1-16/n^3&\le R/d\le (1+16/n^3)
                          \frac{\ln(3D)}{\ln(D/(256n^9))},
     \\ H&\le L\le H+\frac{12d\ln n}n .
 \end{aligned}}                                                       \tag{1}
~~~

In particular $R/d\to1$ and $L-H\to0$ whenever $\ln D/\ln n\to\infty$, allowing $d$ to grow. If $\ln D\ge10n^{1/3}(\ln n)^{2/3}$, rounding $R$ to the nearest integer recovers $d$ exactly.

For the infimum $h$ of log Mahler measures of nontorsion algebraic units,

~~~math
     \boxed{\displaystyle
       h=\lim_{n\to\infty}
        \min_{\substack{2^{n-1}\lt p\lt 2^n,\ \mathop{\mathrm{ord}}_p x\ge n
                          \\ D\ge n^{14}}}
                     L .}                                             \tag{2}
~~~

The same value is the infimum over all these inputs with $n\ge20000$. A single $L$ below a proposed lower bound therefore disproves that bound. The estimates leave positivity of $h$ open.

The [sphere count from the convex hull](individual-spheres-and-the-index-of-a-powered-order.md#the-estimate-for-one-sphere) uses a radius condition involving the coefficient norm of the polynomial. Here the first two inequalities for $R/d$ use only the diameter, the radius and the bit length. They come from two different dimensions in the quotient by the relation lattice.

## Two pointwise bounds in an abelian quotient

Let $\Lambda\subseteq\mathbb Z^n$ be a lattice of any rank. Use the signed coordinate generators on $\mathbb Z^n/\Lambda$ with ball and sphere counts as above. Write $d=n-\mathop{\mathrm{rank}}\Lambda$. For $n\ge8$ and any integer $k\ge n^{10}$ put

~~~math
    t=\ln(k/n^8),\qquad
    B_t=\min_{M\subseteq\Lambda}
          \{\ln\det M+t(n-\mathop{\mathrm{rank}}M)\}.
~~~

Here $\det M$ is Euclidean covolume in the real span, with $\det 0=1$. Use a minimizer $M$ of greatest rank, and put $r=n-\mathop{\mathrm{rank}}M$. Minima exist by discreteness of integral exterior vectors. Then

~~~math
       \boxed{\displaystyle
           d(1-16/n^3)\le \frac{k a_k}{V_k}
                         \le r(1+16/n^3).}                             \tag{3}
~~~

In the finite quotient only the upper bound is useful. We will obtain the lower bound at a prime by first identifying the ball with one in a group of positive free rank.

### The volume bounds

Let $C$ be the unit one-norm ball in $\mathbb R^n$. Write $U_0(l)$ for the volume of the image of $l C$ in $\mathbb R^n/\Lambda$, using the quotient of Lebesgue measure by counting measure on the lattice. The cells centered at the integer classes, obtained from the half-open unit cube, tile the quotient with volume one each. Thus for integer $l\ge n$,

~~~math
                     U_0(l-n)\le V_l\le U_0(l+n).                     \tag{4}
~~~

In fact a real representative of norm at most $l-n$ rounds to an integer word of cost at most $l$, and a cell centered at such a word lies in the image of $(l+n)C$.

For $\lambda\ge1$ one has $U_0(\lambda l)\ge\lambda^d U_0(l)$. Project onto the $d$ free directions orthogonal to the span of $\Lambda$. The section of $\lambda l C$ over $\lambda y$ is the dilation by $\lambda$ of the section of $l C$ over $y$ in the remaining coordinates. Translate the latter convex section to contain zero if nonempty. Its dilations are then nested and translations preserve volume modulo $\Lambda$. Integration over $y$ gives the factor $\lambda^d$.

For the opposite bound put $W=(\mathop{\mathrm{span}}M)^\perp$ and let $\pi$ denote orthogonal projection to $W$. The lattice $M$ is primitive in $\Lambda$, since saturation there could only decrease its covolume. Thus $\pi\Lambda$ is a lattice, and the map of real quotients onto $W/\pi\Lambda$ has fibers with intrinsic flat metric isometric to $(\mathop{\mathrm{span}}M)/M$ of volume $\det M$. The volume disintegrates accordingly by orthogonal coordinates and an extension of a basis of $M$ to one of $\Lambda$.

Every orthogonal quotient of $M$ by a primitive sublattice, of quotient rank $b$, has determinant at most $e^{tb}$ by testing the sublattice in $B_t$. Equivalently the dual of $e^{-t}M$ in its span is weakly stable, since a primitive dual sublattice is dual to such a quotient. By [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4) the Euclidean covering radius of $M$ is at most

~~~math
         \sqrt{2\mathrm e/\pi}\sqrt n\,e^t\lt 2\sqrt n\,e^t .
~~~

Use the expected Euclidean norm of a standard Gaussian in the span, at most $\sqrt n$. Ranks zero and one also follow directly.

Write $U(l)$ for the volume in $W/\pi\Lambda$ of the image of $l\pi C$. If a projected point has a lift in $l C$, its whole fiber has lifts in $(l+2ne^t)C$ by the covering estimate and Cauchy–Schwarz. Projection gives the converse containment without enlarging the radius. Thus for $l\ge\delta=n+2ne^t$,

~~~math
           (\det M)U(l-\delta)\le V_l\le(\det M)U(l+n).               \tag{5}
~~~

Now $U(\lambda l)\le\lambda^r U(l)$ for $\lambda\ge1$. In $W$ take the norm with ball $\pi C$ and choose the least norm representative of each coset, breaking ties by lexicographic order in fixed coordinates. There are only finitely many minimizers per coset. The resulting measurable domain is star-shaped at zero. Indeed if $z$ is chosen and $0\lt b\lt1$, any improvement to $bz$ by a lattice translate would improve $z$ by the same translate, by the triangle inequality and translation invariance of the tie rule. The volume $U(l)$ is the volume of this domain inside $l\pi C$. Contract by $1/\lambda$ to get the claim, including when the quotient has free directions.

### From the volume comparisons to one coefficient

Set $\Delta=\lfloor k/n^4\rfloor$. The [deletion inequality for shortest monomials](individual-spheres-and-the-index-of-a-powered-order.md#recovering-individual-spheres-without-differentiating-the-error) gives

~~~math
       e^{-2n\Delta/k}\frac{V_{k+\Delta}-V_k}{\Delta}
         \le a_k\le
       e^{2n\Delta/(k-\Delta)}\frac{V_k-V_{k-\Delta}}{\Delta}.
~~~

It uses only that the number of signed labels is $2n$. The two volume comparisons and their scaling properties give

~~~math
  \frac{V_{k+\Delta}}{V_k}
      \ge\left(1+\frac{\Delta-2n}{k+n}\right)^d,\qquad
  \frac{V_{k-\Delta}}{V_k}
      \ge\left(1-\frac{\Delta+\delta+n}{k+n}\right)^r .
~~~

All radii are positive since $k\ge n^{10}$ and $e^t=k/n^8$. Bernoulli's inequality bounds the forward relative gain below by $d(\Delta-2n)/(k+n)$ and the backward relative loss above by $r(\Delta+\delta+n)/(k+n)$. We have $\Delta\ge k/(2n^4)$, $(\delta+n)/\Delta\le6/n^3$, $n/k\le n^{-9}$ and $e^{2n\Delta/(k-\Delta)}\le1+4/n^3$. Substitution proves (3).

## A marked polynomial from the diameter

Return to the prime setting. Here $\Lambda$ is the coefficient lattice of words vanishing at $x$ modulo $p$, with determinant $p$. Put $`t_*=\ln(D/(2n))`$. We claim $`B_{t_*}\lt\ln p`$. In case of equality the entire lattice minimizes, so the covering estimate above applied to $\Lambda$ gives a one-norm covering radius at most $`\sqrt{2\mathrm e/\pi}\, n e^{t_*}\lt D`$. Every integer class would then have an integer representative of cost less than $D$. This is impossible.

Since $`t_*\gt12\ln n`$, the [equal codimension argument (6)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#charging-the-degree-at-the-same-prime) applies. It gives a primitive irreducible factor $P$ vanishing at $x$, of degree

~~~math
      d\le j\le B_{t_*}/t_*\lt n(\ln2)/(12\ln n).
~~~

A cyclotomic factor would have degree $\varphi(m)$ with $m\ge n$. To see the contradiction directly, if $m$ has $b$ distinct prime divisors, the $`i`$th is at least $2i-1$ for $i\ge2$. Thus

~~~math
     m/\varphi(m)\le 2\exp\left(\frac12\sum_{i=1}^{b-1}\frac1i\right)
                     \le 2\sqrt{\mathrm e b}\le4\sqrt{\ln m}.
~~~

Use $b\le\ln m/\ln2$ and monotonicity of $m/\sqrt{\ln m}$ in this range. Hence $P$ is nontorsion. The cited inequality gives

~~~math
       nH+j(t_*-2H)\le B_{t_*}\lt\ln p,\qquad H\lt t_*/2 .
~~~

It follows that $H\lt\ln 2$, so the two extreme coefficients of $P$ are signs. Normalize to monic. Since $`t_*-2H\ge\ln(D/(8n))`$ and $j\ge d$, we obtain the strict inequality in (1). The [packing bound (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) at $V_D=p$ proves the other side.

## Applying both dimensions at the same radius

Let $\alpha$ be a root of $P$. If an integer word $Q$ of width $n$ has $Q(x)=0\bmod p$ and coefficient one-norm at most $D/(8n)$, then $Q(\alpha)=0$. Indeed otherwise its nonzero integer norm is divisible by $p$, since $P,Q$ have a common root modulo $p$. Yet the norm is bounded by

~~~math
              (D/(8n))^d e^{(n-1)H}\lt p
~~~

by (1). Conversely vanishing at $\alpha$ implies vanishing at $x$ by monic division. In particular the prime and algebraic readings have identical equality relations on words of cost at most $2k$, since $4k\le D/(8n)$. Their balls and spheres agree up to that radius. The algebraic group generated by the powers has free rank $d$ since $n\ge d$. As $k\ge n^{10}$, (3) gives $R\ge d(1-16/n^3)$.

In the modular quotient take the minimizer $M$ at $t=\ln(k/n^8)$ as in (3). It is spanned over the reals by its vectors of Euclidean length at most $`5\sqrt n\,e^t`$. Otherwise choose a vector of length $`3\sqrt n\,e^t`$ in the span of $M$ perpendicular to all such short lattice vectors. The covering estimate produces a lattice vector within $`2\sqrt n\,e^t`$, which is both short and outside their span. All these short vectors have one-norm at most $5ne^t\le D/(8n)$. Consequently every row of $M$ vanishes at $\alpha$, and $r\ge d$.

Take a lattice basis with distinct increasing top degrees, obtained by integral elimination. Gram–Schmidt preserves the leading coefficients and divisibility over the reals by $P$. Since $P$ is monic the quotients of the residuals have nonzero integral leading coefficients. Jensen's inequality and Parseval give residual length at least $e^H$. Therefore

~~~math
        nH+r(t-H)\le B_t\le\ln p,\qquad
        t-H\ge\ln(D/(256n^9))\gt0,                                   \tag{6}
~~~

using $k\ge D/(128n)$. Combining (6) with the packing bound and (3) proves the stated upper bound for $R/d$.

For $z=\ln(D/n^{11})>0$ we have $t-H-z\ge2\ln n-\ln256\gt1$, while $16z/n^3\lt1$ since $D\le p$. Hence $Rz\le r(t-H)$ by (3), giving $L\ge H$. Conversely

~~~math
          n(L-H)\le d\big(\ln(3D)-(1-16/n^3)z\big)
                    \le 12d\ln n .
~~~

This proves (1). In particular $d/n\le(\ln 2)/\ln(D/(8n))$, which gives the stated convergence when $\ln D/\ln n\to\infty$.

## When rounding recovers the degree

Whenever $`\|P\|_2\le e^t`$, all the fitting shifts of $P$ lie in the span of $M$. Indeed adjoining a vector outside the span would multiply the covolume by at most $e^t$, contradicting optimality or the greatest-rank rule. Then $r=d$ and (3) gives $|R-d|\le16/n^2$.

Here is a degree-only estimate in the range $H\lt\ln 2$. With $\alpha_i$ the roots of $P$, set $z_i=\alpha_i$ inside the closed unit disk and $z_i=1/\overline{\alpha_i}$ outside. Put $\rho=1-1/(2d)$ and $s_m=\sum_i z_i^m$. For distinct indices,

~~~math
 |1-\rho^2 z_i\overline{z_j}|
   \ge \rho |1-z_i\overline{z_j}|
   \ge \rho\,\frac{|\alpha_i-\alpha_j|}
            {\max(1,|\alpha_i|)\max(1,|\alpha_j|)} .
~~~

The first inequality follows by squaring and using $|z_i z_j|\le1$. The second is equality if the two roots are on opposite sides, and otherwise follows from $|1-z_i\overline{z_j}|\ge|z_i-z_j|$. Using the nonzero integer discriminant off the diagonal and $1-\rho^2\ge1/(2d)$ on the diagonal yields

~~~math
 \begin{aligned}
     \sum_{m\ge1}\frac{\rho^{2m}|s_m|^2}{m}
      &=-\sum_{i,j}\ln|1-\rho^2 z_i\overline{z_j}|
      \\ &\le d\ln(2d)+d(d-1)\ln(1/\rho)+2(d-1)H
       \le 4d\ln(2d).
 \end{aligned}
~~~

On the circle, $|P(w)|=e^H\prod_i|1-z_i/w|$. By the same contraction inequality, replacing $z_i$ by $\rho^2 z_i$ on the right costs a factor at most $\rho^{-d}$. Expand the logarithm and use Cauchy–Schwarz with $\sum_{m\ge1}\rho^{2m}/m\le\ln(2d)$. Since $d\ge2$, Parseval gives

~~~math
             \ln\|P\|_2\le H+d\ln(1/\rho)+2\sqrt d\ln(2d)
                               \le 4\sqrt d\ln(2d).
~~~

Write $v=\ln D$. If $v\ge10n^{1/3}(\ln n)^{2/3}$ then $v\ge20\ln n$ in our range, $d\le2n/v$ by (1), and $t\ge v-9\ln n-\ln128\ge v/2$. Also $2d\le n$ and $4\sqrt{2n/v}\ln n\lt v/2$ by cubing the assumed bound on $v$. This proves the rounding assertion.

## The limiting minimum

Fix the minimal polynomial $P_0$ of any nontorsion unit with $H_0=\ln M(P_0)\lt\ln 2$ and degree $d_0$. There are [eligible reductions in every sufficiently large bit interval](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold). Indeed Chebotarev for the fixed splitting field supplies a positive proportion of primes in each such interval, and discarding divisors of the norms of $\alpha_0^j-1$ for $1\le j\lt n$ costs only $O_{P_0}(n^2)$ in log product, where $\alpha_0$ is any root.

At every such reduction the packing bound with $P_0$ implies $\ln D\ge(\ln p-nH_0)/d_0-\ln3\gg_{P_0} n$. Thus the input qualifies eventually, and the marked degree in (1) is bounded in terms of $P_0$. Only finitely many marked polynomials are possible because $M(P)\lt2$ bounds each coefficient in degree $d$ by $2\binom d i$ at index $i$. Every distinct one has nonzero integer resultant with $P_0$, divisible by $p$ if both vanish at the same $x$. This is impossible for sufficiently large $p$ in a fixed finite list. Hence the marked polynomial is $P_0$ eventually and $L\to H_0$.

The golden ratio shows $h\lt\ln2$. Taking fixed units approaching the infimum proves the upper limit in (2), and $L\ge H\ge h$ proves the lower limit as well as the assertion about the infimum.
