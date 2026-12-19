# A short arc exclusion for the occupied coefficient positions

Consider the integer positions of the nonzero coefficients of one minimal polynomial. A small positive log measure forces these positions to escape a fixed short arc under **every** dilation in an exponentially long interval. There is also a version for arbitrary residue moduli and a stronger bound when the arc is shorter.

The argument constructs a numerator in the [negative moment inequality](negative-moments-with-an-arbitrary-integral-numerator.md#a-common-test-for-the-ratios). The numerator differentiates a polynomial in two variables along a direction determined by the coefficient positions. We bound its log ratio from above by restricting the shift lattice to positions lying in a narrow strip. The width of a resultant in that strip removes the dependence on the number of occupied rows.

## The statements

Let $Q=\sum_{i\in S}a_i X^i$ be the monic minimal polynomial of a nontorsion algebraic unit, with $S$ exactly its support. Put

~~~math
              d=\deg Q,\qquad H=\ln M(Q)>0,\qquad U=H^{-1/3}.
~~~

Write $`\|v\|`$ for the distance to the nearest integer. Assume $H$ sufficiently small. No restriction on ratios of conjugates is needed.

**Theorem.** For some absolute $c,\eta>0$ and $A>1$, for every $A\le T\le U^4$ and every real $\theta$ with $1/2\le d\theta\le T^{cU}$,

~~~math
                 \boxed{\displaystyle
                  \max_{i\in S}\|i\theta\|>\eta/T .}                    \tag{1}
~~~

In particular $T=A$ gives a fixed arc and $T=U$ gives an interval up to $\exp(c U\ln U)$ in the variable $d\theta$.

For every integer $2\le m\le T^{cU}$ and every integer $r$ one also has

~~~math
          \max_{i\in S}\|ri/m\|>\eta/T
                     \quad\text{or}\quad m\mid ri\ \text{for all }i\in S .
                                                                         \tag{2}
~~~

If $\gcd(S)=1$ only the first alternative occurs for $r\not\equiv0\bmod m$. For example, on each such cycle, at every nontrivial character at least one coefficient position has character value a fixed distance from one when $T=A$.

Here is the stronger form that gives both. Suppose $\theta>0$, $d\theta\ge1/2$, and for each $i\in S$ there is an integer $j_i$ such that

~~~math
                       |j_i-\theta i|\le \eta/T .
~~~

In particular $j_0=0$. Choose rational $u,v$ such that the multipliers $\ell_i=ui+v j_i$ satisfy $a_i\ell_i\in\mathbb Z$. Then either all the $\ell_i$ vanish or

~~~math
              \boxed{\displaystyle
                    L=\max_{i\in S}|\ell_i|\ge T^{c_1 U}}               \tag{3}
~~~

with an absolute $c_1>0$. For (1) use $\ell_i=j_i$, since $j_d\ge1$ and $L\le d\theta+1$. For (2) reduce $r$ modulo $m$, ignoring the trivial case $r=0$. If $\theta=r/m$ satisfies $d\theta\ge1/2$, use $\ell_i=ri-mj_i$, for which $L\le m$. If $d\theta\lt 1/2$, instead apply (3) at $\theta^\prime=1$ with $j_i=i$ and $\ell_i=ri$, giving $1\le L\lt m$. In both deductions choose $c\lt c_1$.

## The lower estimate for an integral change

Write $D_Q(n)$ for the log volume of $n$ consecutive coefficient shifts of $Q$ and $E_Q(n)=D_Q(n)-nH$. At $n=\lfloor Td\rfloor$ put $B=E_Q(n)/d$. The [intermediate width estimate](the-abel-sum-of-spacings-at-dyadic-ranks.md#what-a-small-log-measure-forces) gives

~~~math
                           B\gg U\ln T.                                 \tag{4}
~~~

The whole range lies below the fine width of order $dU^4\ln U$ there. For any nonzero integer polynomial $R$ of degree at most $d$ with $Q\nmid R$, the [optimizing density argument (3)–(4)](negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) gives a probability density $w\le2T$ with

~~~math
                        \int w\ln|R/Q|\ge c_2 B                        \tag{5}
~~~

for an absolute $c_2>0$. Indeed use the density $\nu/d$ there, whose energy before dividing by $d$ is $\gg E_Q(n)$. The normalized log resultant omitted from the lower bound is nonnegative. Choose $A$ sufficiently large for these estimates.

## A shift lattice supported in a strip

Assume the strip hypothesis of (3), initially with $\theta$ rational, and set

~~~math
              F(X,Y)=\sum_{i\in S}a_i X^i Y^{j_i},\qquad F(X,1)=Q(X).
~~~

All $j_i$ are nonnegative. Write $m$ for logarithmic Mahler measure in any number of variables. Fix a large absolute integer $C$ to be chosen later, put $M=\lceil CT\rceil$, and take $\eta$ sufficiently small in terms of $C$. We will show

~~~math
                  m(F)\ll \frac{D_Q(Md)}{Md},                          \tag{6}
~~~

with an implied constant independent of $C,T$.

Use the linear function $b(i,j)=j-\theta i$ on exponent pairs, and define the width of a polynomial as the range of $b$ on its support. Widths add under multiplication, since both extreme parts multiply without vanishing. In particular every factor of $F$ has width less than one, and its terms have distinct $X$-exponents. Thus $F$ is irreducible over $\mathbb Q$. Indeed a factor specializing to a constant at $Y=1$ must be a scalar times a power of $Y$, and $F$ has nonzero constant coefficient. Since $\deg_Y F>0$, it is also irreducible over $\mathbb Q(X)$ by Gauss's lemma.

Fix $\tau=1/32$. Keep the positions

~~~math
 \Omega=\{0\le i<(M+1)d:\ \|i\theta\|\le\tau\}
~~~

and place each retained position at its unique pair $(i,j)$ satisfying $|b(i,j)|\le\tau$. Thus a vector on $\Omega$ corresponds isometrically to a bivariate polynomial $W$ supported on these pairs. We claim that

~~~math
               Q\mid W(X,1)\quad\Longrightarrow\quad F\mid W .        \tag{7}
~~~

Divisibility here is over $\mathbb Q$. Suppose $W\ne0$ and $F\nmid W$. Then $P(X)=\mathrm{Res}_Y(F,W)$ is nonzero. The resultant identity and $F(X,1)=Q$ imply $Q\mid P$.

Write $q=\deg_Y F$, $k=\deg_Y W$ and $\delta=\eta/T$. Then

~~~math
             q\le\theta d+\delta,\qquad k\le\theta(M+1)d+\tau .
~~~

In each monomial term of the resultant expansion there are $k$ coefficients from $F$ and $q$ from $W$. Their $Y$-indices sum to $qk$ by scaling the variable $Y$ in the resultant. Consequently each exponent $l$ of $P$ satisfies

~~~math
                |qk-\theta l|\le k\delta+q\tau .
~~~

The difference of largest and smallest exponents of $P$ is at most

~~~math
          \frac{2(k\delta+q\tau)}{\theta}
            \le d\big(2(M+1)\delta+2\tau+8\tau\delta\big)\lt d .
~~~

Here $d\theta\ge1/2$, and $M\delta\le(C+1)\eta$. This contradicts $Q\mid P$ since $Q(0)\ne0$. It proves (7), including $k=0$.

In the ambient $(M+1)d$ positions let $\Lambda$ be the lattice of integral multiples of $Q$. Its log covolume is $D_Q(Md)$ since $Q$ is monic. The kernel $\Lambda_0$ of projection onto positions outside $\Omega$ has covolume at most that of $\Lambda$. In fact the image is integral and has covolume at least one in its span, and orthogonal projection off the span of $\Lambda_0$ retains at least the volume seen on the outside coordinates. This follows by completing a basis of the kernel by lifts of an image basis.

There are $\gg Md$ indices $0\le l\lt Md$ with $`\|\theta l\|\le\tau/2`$. To see this, divide the circle into $64$ equal intervals, count ordered pairs among the $Md$ points in the same interval by Cauchy–Schwarz and take the absolute index differences. Each difference occurs at most $2Md$ times. For each such $l$ the shift $X^lQ$ belongs to $\Lambda_0$, since $\delta\le\tau/2$. The shifts are independent.

By (7), every lifted vector of $\Lambda_0$ is $FV$ with integral $V$ by primitivity of $F$. Choose a lattice basis of the cofactors with distinct leading monomials in lexicographic order, using integer row operations. Order them by increasing leading monomial. Each Gram–Schmidt residual of the products is $F$ times a real cofactor with that same nonzero integral leading coefficient. Jensen first in the leading variable and then in the other shows the log measure of the cofactor is nonnegative. Therefore each residual has Euclidean length at least $\exp m(F)$ by Parseval and Jensen. This is the [rectangle argument for simultaneous coefficient shifts](../2026-12-09/the-full-mahler-measure-of-moving-intermediate-packets.md#the-exact-lattice-on-a-rectangle-of-original-exponents) applied to the strip. It gives (6).

The [comparison of widths (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) now yields

~~~math
      m(F)\ll H+\frac{(1+\ln C)B}{CT}.                                 \tag{8}
~~~

Indeed $E_Q(Md)+d\ll (1+\ln C)(E_Q(n)+d)$ and $B\gg1$.

## A derivative in a rational direction

Assume $L>0$. Form

~~~math
     G(X,Y)=\sum_{i\in S}\ell_i a_i X^i Y^{j_i},\qquad R(X)=G(X,1).
~~~

Thus $R$ is a nonzero integral polynomial of degree at most $d$. Its constant term is zero, so $Q\nmid R$. We claim

~~~math
                     \int_{\mathbb T^2}|G/F|^{1/2}\ll \sqrt L .        \tag{9}
~~~

Take a common positive denominator $h$ of $u,v$. At generic points $X,Y$ of the torus put $P(z)=F(Xz^{hu},Yz^{hv})$. This is a Laurent polynomial with exponents in $[-hL,hL]$. The quotient $zP'/P$ is $h G/F$ at the transformed point.

For completeness the circle integral of $|zP'/P|^{1/2}$ is $O(\sqrt{hL})$. Remove a monomial and sum $z/(z-a)$ over at most $2hL$ roots. Inside roots give $1/(1-a\bar z)$, outside roots give $1-1/(1-z/a)$. A sum $J$ of $r$ reciprocal kernels of either type has, after conjugating the variable if needed, positive real part on the open disk and $J(0)=r$. Hence the mean value formula on smaller circles and $\mathrm{Re}\sqrt J\ge |J|^{1/2}/\sqrt2$ give a boundary integral at most $\sqrt{2r}$ for $|J|^{1/2}$ by Fatou. This also treats roots on the circle. Apply subadditivity of the square root to the two groups, the monomial and the constants. Averaging over $X,Y$ and using translation invariance proves (9). This uses the [logarithmic derivative estimate for a circle polynomial](../2026-12-09/fixed-numbers-of-separated-coefficient-blocks-at-linear-width.md#a-derivative-estimate-on-the-circle).

For any $Z>0$ we have

~~~math
        \int_{\mathbb T^2}\ln\max(|F|,|G|/Z)
                \le m(F)+O(\sqrt{L/Z})
~~~

by (9) and $\ln^+ t\le2\sqrt t$. We need this upper bound after specialization. Write $\theta=p/s$ with positive integers $p,s$. Substitute $X=z^p,\ Y=z^{-s}y$ in $F+VG/Z$, where $V$ is the extra variable. The $z$-exponents lie in $[-s\delta,s\delta]$. Specializing $y=z^s$ increases log measure by at most $2\delta\ln2$. Indeed for fixed $y,V$, average first over the $s$ preimages $z^s=y$. Each factor $z-a$ contributes $s^{-1}\ln|y-a^s|\le\ln^+|a|+s^{-1}\ln2$, and a Laurent monomial has modulus one. The full Haar average under the substitution equals the original log measure by invariance of Haar measure. This is the [circle preimage inequality](../2026-12-09/the-full-mahler-measure-of-moving-intermediate-packets.md#averaging-over-the-roots-of-a-circle-point). Jensen in $V$ now gives

~~~math
         \int\ln^+|R/(ZQ)|
             \le m(F)-H+O(\sqrt{L/Z}+\delta).                          \tag{10}
~~~

Take $Z=T^2 L$. Combining (5), (8) and (10) with $w\le2T$ gives

~~~math
           c_2 B
              \le \ln^+(T^2L)
                  +O\left(TH+\frac{1+\ln C}{C}B+1\right).
~~~

Choose $C$ sufficiently large and then $\eta$ sufficiently small. Uniformly $TH/B\ll T/(U^4\ln T)=o(1)$ by (4), and $\ln T=o(B)$. This proves (3) for rational $\theta$. For real $\theta$ reduce $\eta$ by a factor two and approximate by a positive rational with the same labels and $d\theta\ge1/2$. Only finitely many inequalities have to be preserved.

## Arbitrarily placed coefficient intervals

A consequence uses no arithmetic progression prescribed in advance. There exists an absolute $C_0>1$ such that if $S$ is covered by $s$ real intervals of lengths at most $d C_0^{-s}$, then

~~~math
                             s\gg H^{-1/3}.                            \tag{11}
~~~

Thus every fixed number of sufficiently short intervals, each still a fixed fraction of the degree, gives a positive gap. No condition on the coefficients in the end intervals is required.

To prove this take $T=A$ in (1), put $\epsilon=\eta/A$ and select a point $x_i$ of each interval. Take an integer $J>2/\epsilon$. Partition the unit $s$-cube into $J^s$ equal boxes and use two of the $J^s+1$ multiples of $(x_1/d,\ldots,x_s/d)$ in the same box modulo one. Their difference gives an integer $1\le q\le J^s$ with $`\|q x_i/d\|\le1/J`$ for all $i$. For $C_0\ge 2J/\epsilon$ every occupied exponent $l$ then satisfies $`\|ql/d\|\le1/J+J^s C_0^{-s}\le\epsilon`$. By (1) at $\theta=q/d$ this forces $J^s>A^{cU}$, proving (11).

A densely supported polynomial may satisfy the arc exclusions at every indicated dilation. These arguments leave the positive gap for unrestricted supports open.
