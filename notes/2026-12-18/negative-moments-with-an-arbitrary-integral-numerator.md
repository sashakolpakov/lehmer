# Negative moments with an arbitrary integral numerator

The [negative moment estimate (7)](one-subset-size-throughout-the-angular-cutoffs.md#a-fractional-power-of-the-weights) survives multiplication by the same power of **any** integer polynomial of degree at most $d$ coprime to the denominator. A single probability density works against all these numerators. The separation survives averaging the logarithm over arcs wider than $1/d$ and moving to circles on either side of the unit circle.

One consequence concerns the coefficients themselves. For a reciprocal minimal polynomial $Q$ of small positive log measure, every nonzero integral antisymmetric change to its coefficient vector produces a polynomial of log measure at least a constant times $(\ln M(Q))^{-1/3}$. The size and support of the change are unrestricted within the vector.

## A common test for the ratios

Let $Q$ be the monic minimal polynomial of a nontorsion algebraic unit. Write
~~~math
          d=\deg Q,\qquad H=\ln M(Q)>0,\qquad U=H^{-1/3}.
~~~
Assume $H$ sufficiently small. Work on the circle of length one, writing $z=e^{2\pi i x}$. For a nonzero $R\in\mathbb Z[X]$ with $Q\nmid R$ put
~~~math
   r_Q(R)=\frac{\ln|\mathrm{Res}(Q,R)|}{d}\ge0,\qquad
   f_{R,s}(x)=\ln\left|\frac{R(e^s z)}{Q(e^s z)}\right|-r_Q(R).
~~~
All logarithms here are integrable, with the values at individual zeros immaterial.

**Theorem.** There are absolute constants $A,C,c>0$ with the following properties. Take any real $T$ and integer $D$ with
~~~math
               A\le T\le U^4,\qquad d\le D\le c d T\ln T.
~~~
There is a nonnegative trigonometric polynomial $w$ of integral one, satisfying
~~~math
             w\le 2T,\qquad
             \deg w\le 2\left\lceil\frac{CTD}{U\ln T}\right\rceil ,
~~~
such that simultaneously for every $R$ as above of degree at most $D$ and every real $|s|\le c U\ln T/(TD)$,
~~~math
             \boxed{\displaystyle
                \int_0^1 w(x)f_{R,s}(x)\,dx\ge c U\ln T .}             \tag{1}
~~~
In particular for every $t>0$,
~~~math
 \int_0^1 \left|\frac{R(e^s z)}{Q(e^s z)}\right|^t dx
      \ge \frac{1}{2T}\exp\big(t(r_Q(R)+cU\ln T)\big).                \tag{2}
~~~
This follows from Jensen's inequality under $`w(x)\,dx`$ and allows an infinite left side. For $0\lt t<1$ the integral is finite since $Q$ has simple roots.

For example set $T=\sqrt U$ and $D=d$. At $t=\lambda/U$ with any sufficiently large fixed $\lambda$, (2) grows at least as a positive power of $U$, uniformly even after removing the factor $\exp(t r_Q(R))$. This holds for $|s|\le c'\sqrt U\ln U/d$. The single test in (1) uses only frequencies through $O(d/(\sqrt U\ln U))$. Here $d/(\sqrt U\ln U)\to\infty$ by the [general degree bound](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) in all cases. At the other extreme $T=U^4$ allows degree up to a small absolute multiple of $dU^4\ln U$.

## The arithmetic estimate at the optimizing density

Put $n=\lfloor Td\rfloor$, $b=n+d$. Write $E(n)$ for the log volume of the first $n$ coefficient shifts of $Q$ minus $nH$. Let $\mu$ be the folded measure of $Q$, obtained by replacing each root $\alpha$ by the Poisson probability measure centered at its angle and of radius $\exp(-|\ln|\alpha||)$, using a point mass at radius one. With $V(x)=-\ln|2\sin\pi x|$,
~~~math
                     \ln|Q(z)|=H-V*\mu .
~~~
Use the [optimizing density (2)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound). No hypothesis on ratios of roots is used in that density estimate. It gives $0\le\nu\le b$ of mass $d$, with
~~~math
 \begin{aligned}
   V*(\mu-\nu)&=h-\bar h,\qquad h\ge0,\qquad \bar h=\int h,
   \\ B&=\int (V*\nu)\nu,\qquad
   E(n)\le n\bar h+B/2,\qquad n\bar h\ll B/\ln T .
 \end{aligned}
~~~
For these widths the [lower estimate at intermediate widths](the-abel-sum-of-spacings-at-dyadic-ranks.md#what-a-small-log-measure-forces) gives $E(n)\gg dU\ln T$. Indeed $n$ lies below the fine width of order $dU^4\ln U$ there. Consequently
~~~math
                B\gg dU\ln T,\qquad
                H+\bar h\ll \frac{B}{dT\ln T}.                       \tag{3}
~~~
The bound for $H$ uses $T\le U^4$. In particular
~~~math
                 \int \nu\ln|Q(z)|\le d(H+\bar h)-B.
~~~

Write $a=\deg R$, and use the folded measure $\mu_R$ of $R$, representing each root at zero by the uniform probability measure. We have
~~~math
        \int (V*\mu)\,d\mu_R
            \le aH+d\ln M(R)-\ln|\mathrm{Res}(Q,R)|.
~~~
Indeed the folded roots $x_\alpha,x_\beta$ of each pair of roots of $Q,R$ satisfy
~~~math
     |\alpha-\beta|\le
        \max(1,|\alpha|)\max(1,|\beta|)\,
                   |1-\overline{x_\alpha}x_\beta|.
~~~
This is the [folded distance calculation (5)](subtracting-arithmetic-root-distributions-from-the-cycle-determinant.md#the-cycle-form-and-a-resultant). For nonmonic $R$ the absolute leading coefficient to the power $d$ occurs in both $M(R)^d$ and the absolute resultant. The potential inequality $`V*\nu\le V*\mu+\bar h`$ holds everywhere by continuity away from upward logarithmic singularities. Thus
~~~math
 \int \nu\ln|R(z)|
       =d\ln M(R)-\int(V*\nu)\,d\mu_R
       \ge \ln|\mathrm{Res}(Q,R)|-a(H+\bar h).
~~~
Subtracting gives the uniform bound
~~~math
             \int \nu f_{R,0}
                   \ge B-(a+d)(H+\bar h)\ge B/2 .                    \tag{4}
~~~
For the last inequality take $D\le c dT\ln T$ with $c$ sufficiently small by (3), and use $d\le D$. Choose $A$ large enough to allow $D=d$ at $T=A$.

## Moving the circle and averaging the logarithm

For a polynomial $P$ of degree $a$, radial movement costs
~~~math
       \|\ln|P(e^s z)|-\ln|P(z)|\|_1\le a|s|.
~~~
In fact for one factor $e^s z-\beta$ the derivative of its log modulus is
~~~math
      \frac12+\frac{e^{2s}-|\beta|^2}{2|e^s z-\beta|^2}.
~~~
The absolute value of the second term has integral $1/2$ when the two radii differ, by the Poisson kernel. Integrate in $s$ at each angle except the argument of the root, then apply Tonelli's theorem.

For an integer $K\ge1$ let $J_K$ be the square of the Fejér kernel of degree $K$, normalized to integral one. Then
~~~math
                     \|J_K*V-V\|_1\ll 1/K.
~~~
To see this, the centered second difference of $V$ at displacement $y$ has $L^1$ norm $O(|y|)$ for $|y|\le1/2$. For small $|y|$, on distances at most $2|y|$ from zero rescale by $|y|$. The constant logarithms cancel and the remaining logarithmic singularities at $0,1,-1$ are integrable. Farther away use $|V''(x)|\ll\mathrm{dist}(x,\mathbb Z)^{-2}$. For displacements bounded away from zero use integrability of $V$. Now $J_K$ is even and $J_K(y)\ll K(1+K|y|)^{-4}$ on this interval by the sine formula and integration over $|y|\le 1/(4(K+1))$ for the normalizing lower bound. Its first absolute moment is $O(1/K)$.

The folded formula therefore gives $`\|J_K*f_{R,0}-f_{R,0}\|_1\ll (D+d)/K`$. Set
~~~math
        K=\left\lceil\frac{CTD}{U\ln T}\right\rceil,\qquad
        w=J_K*\nu/d .
~~~
Averaging (4) with this change of density and radius costs at most
~~~math
    \left|\int w f_{R,s}-d^{-1}\int\nu f_{R,0}\right|
             \ll T(D+d)(|s|+1/K).
~~~
This is at most $B/(4d)$ by (3) for $C$ large and $c$ small. This proves (1). The argument also shows that with density $\nu/d$ the same lower bound holds for the smoothed logarithm $`J_K*f_{R,s}`$.

## Removing cancellation between two integer polynomials

Use $T=A$ and $D=d$. The density in (1) is bounded by an absolute constant. For every integer polynomial $R$ of degree at most $d$ with $Q\nmid R$ we obtain
~~~math
       \int_0^1\ln^+\left|\frac{R(z)}{Q(z)}\right|\,dx
                 \gg U+r_Q(R),                                       \tag{5}
~~~
where $\ln^+ v=\max(0,\ln v)$. In particular the lower bound $\gg U$ holds for the infimum over the numerators.

Write $m$ for logarithmic Mahler measure, integrating over all variables. If $Q=A_1+A_2$ for integer polynomials of degrees at most $d$ with $Q\nmid A_1$, then
~~~math
     \boxed{\displaystyle
            m(A_1(X)+Y A_2(X))\gg U+r_Q(A_1).}                         \tag{6}
~~~
Indeed Jensen in $Y$ gives the integral of $\ln\max(|A_1|,|A_2|)$. This is at least the integral of $\ln\max(|Q|,|A_1|)$ minus $\ln2$. The latter integral before subtraction equals $H$ plus the left hand side of (5). Since $U\to\infty$, this proves (6). In particular (6) holds for **every** division of the nonzero coefficients into two nonempty sets. A proper part of the coefficient vector cannot be a scalar multiple of $Q$.

If $Q$ is reciprocal and $W\ne0$ is any integer polynomial of degree at most $d$ with $X^d W(1/X)=-W(X)$, then $Q\nmid W$ and
~~~math
             |Q(z)+W(z)|^2=|Q(z)|^2+|W(z)|^2 .
~~~
This uses that after multiplication by $e^{-\pi i d x}$ the two summands are real and purely imaginary respectively. Therefore
~~~math
              \boxed{\displaystyle m(Q+W)\gg U+r_Q(W).}               \tag{7}
~~~
For a concrete half of a reciprocal polynomial of degree $d=2l$ write $Q=\sum q_j X^j$. Put $P=2\sum_{j\lt l}q_j X^j+q_l X^l$. Then $P-Q$ is a nonzero antisymmetric change, so $m(P)\gg U$. The same conclusion holds for every integral choice of $P$ with $P+X^d P(1/X)=2Q$ and $P\ne Q$.

A uniform bounded upper estimate for even one of these nontrivial reciprocal completions per small reciprocal input would contradict (7). The construction of such a completion remains open. The inequalities here are necessary conditions on a putative small-measure sequence.
