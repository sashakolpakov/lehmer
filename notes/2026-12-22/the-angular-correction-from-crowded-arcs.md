# The angular correction from crowded arcs

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, of degree $d$ and log Mahler measure $H\to0$. Use

~~~math
 \begin{gathered}
 Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad X=dZL,
 \qquad R=dZ^3L^2,
 \\ n=\lceil dZ^4L^2\rceil,\qquad b=n+d,\qquad
 D=\ln d-\frac{\ln|\mathop{\mathrm{disc}}P|}{d}.
 \end{gathered}
~~~

On the circle of length one let $m$ be the sum of the Poisson probabilities for the roots $z$ folded to $`z/\max(1,|z|)^2`$, using point masses on the boundary. Write $`s_j=\widehat m(j)`$ and $`E(R)=d^{-1}\sum_{1\le j\le R}|s_j|^2/j`$. For the closed arc $`B_t(x)`$ of radius $t$ about $x$ in turns put

~~~math
          C_R=\int_{1/R}^{1/2}\int
               \big(m(B_t(x))-4bt\big)_+\,dm(x)\,\frac{dt}{t}.
~~~

## The formula

Let $`J=J_P(n)`$ be the log volume of the first $n$ coefficient shifts of $P$ minus $nH$. Without any upper bound on the angular sums or on $D$ we have

~~~math
 \boxed{\displaystyle
           2J=dE(R)-C_R+O\big((J+d)/L+dZ\big).}                \tag{1}
~~~

The correction is nonnegative and computed from the same folded measure as the angular sum. In particular $J=O(X)$ if and only if $`dE(R)-C_R=O(X)`$, by absorbing the term $O(J/L)$. In this regime the error in (1) is $O(dZ)$. A sufficient condition is $D=O(ZL)$, which also gives $E(R)\le D+O(Z)$.

Suppose $`dE(R)-C_R=O(X)`$ and $`H=O(h_d)`$, where $`h_d`$ is the least positive log measure of an algebraic unit of degree at most $d$. Read the first $n$ powers at a complex root of $P$ or at any root modulo a prime of bit length at least $n$. For the log number $`W_n`$ of distinct ordinary binary sums, or for minus the log collision probability of two independent fair sums, we obtain

~~~math
 \boxed{\displaystyle
             W_n=nH+\tfrac12\big(dE(R)-C_R\big)+o(X).}                \tag{2}
~~~

Indeed $J=O(X)$, so the [binary comparison (8)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#what-the-binary-collision-count-detects) applies. Dropping the correction in (2) is valid exactly when $`C_R=o(X)`$ in this regime.

## Two bounds from the discriminant

For $T\ge1$ the [damped diagonal and pair estimates in (4)](the-cost-of-close-pairs-in-the-degree-bound.md#a-separate-damping-at-every-root) on the original roots alone give

~~~math
   \frac1d\sum_{j\ge1} e^{-j/T}\frac{|s_j|^2}{j}
                 \le D+\ln(T/d)+2H+\frac d{2T}.
~~~

Indeed take all damping parameters equal to $d/T$ and keep the nonnegative series. Under $D=O(ZL)$ use $T=RL$ and multiply by $e^{1/L}$ to obtain $E(R)\le D+O(Z)$. Also in this case

~~~math
            2J_P(n)\le dD+d\ln(b/d)+2(d-1)H=O(X)
~~~

by the [evaluation row bound (6)](../2026-12-19/a-quadratic-angular-bound-at-distinct-prime-ratios.md#the-angular-pairing-of-the-two-lists). This follows by Hadamard on the rows of powers through exponent $b-1$, dividing the squared volume by $`|\mathop{\mathrm{disc}}P|`$ and removing $2nH$ from the logarithm.

## A density adapted to the mass of each arc

Write $\mathcal B$ for the pairing with kernel $`-\ln|2\sin\pi x|`$ and $`\mathcal E(u)=\sum_{j\ge1}|\widehat u(j)|^2/j`$. Subscripts $a$ on these forms will insert the weight $e^{-ja}$ at frequency $j$, with $a=1/R$. For densities of mass $d$ between zero and $b$, let

~~~math
       M=\max_u\big(\mathcal B(m,u)-\tfrac12\mathcal E(u)\big).
~~~

We have $`J_P(n)\le M\le J_P(n)+d/2`$ by the [density formula (6)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant).

From any cut, bisect dyadically and stop on the first arcs $I$ satisfying $`m_I=m(I)>b|I|/2`$. Use half-open arcs. The leaves are disjoint and $`m_I\le b|I|`$ by the parent test. Spread $`m_I`$ uniformly on each leaf and retain $m$ elsewhere, obtaining a density $g\le b$. The part off the leaves has density at most $b/2$ by the dyadic interval bounds. Put $`S=\sum_I m_I^2`$.

Apply the [leaf estimates (5)–(8)](../2026-12-18/a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#smearing-each-leaf), valid for arbitrary positive measures. They give

~~~math
   \mathcal E(g)\ll M,\qquad
   S\ln(b/d)\ll\mathcal E(g),\qquad
   |\mathcal B(m-g,u)|\ll S+\sqrt{S\mathcal E(u)}\quad(|u|\le b).
~~~

Hence $S=O((J+d)/L)$. To keep this error, expand the objective at $g$. For any admissible $u$ its value minus the value at $g$ is

~~~math
       \mathcal B(m-g,u-g)-\tfrac12\mathcal E(u-g)
           \le C S+C\sqrt{S\mathcal E(u-g)}-\tfrac12\mathcal E(u-g)
           \le C' S.
~~~

Indeed $`|u-g|\le b`$ and the middle expression is quadratic in $\sqrt{\mathcal E(u-g)}$ with negative leading coefficient. Since $g$ is admissible,

~~~math
             2J=\mathcal E(g)+2\mathcal B(m-g,g)+O(S+d).
~~~

Let $`g_a`$ be the Poisson average of $g$ at radius $e^{-a}$. By Parseval

~~~math
    \mathcal E(g-g_a)\le\mathcal E(g)-\mathcal E_a(g)
                    \le\|g\|_2^2/R\le bd/R=O(dZ).
~~~

Use $`|g-g_a|\le b`$ in the leaf pairing estimate to obtain
$`|\mathcal B(m-g,g-g_a)|\ll S+\sqrt{SdZ}\ll S+dZ`$.
Since $`\mathcal B(m-g,g_a)=\mathcal B_a(m-g,g)`$, expanding the square gives

~~~math
        2J=\mathcal E_a(m)-\mathcal E_a(m-g)
                 +O(S+dZ).                                           \tag{3}
~~~

## Passing to the sharp cutoff

For $U\ge R$ we have

~~~math
                \sum_{1\le j\le U}|s_j|^2\ll US+db .
~~~

Indeed put $k=\lceil U\rceil$ and partition into $k$ equal arcs. Each meets at most three leaves of length at least $1/k$. The total of the squared masses in these arcs contributed by the long leaves is $O(S)$ by Cauchy–Schwarz and summing the squared contributions of each leaf separately. All the remaining mass in each arc is at most $3b/k$, since after smearing it stays within the arc and its two neighbors. Thus the sum of the squared arc masses is $O(S+db/k)$. Integrate the Fejér kernel of order $2k$ against pairs from $m$. For arcs at circular index distance $l$ the kernel is $O(k/(1+l^2))$, so summing using $2xy\le x^2+y^2$ proves the estimate since the Fourier weights through $U$ are at least $1/2$.

The absolute weight error in replacing $e^{-j/R}/j$ by $`1_{j\le R}/j`$ is at most $1/R$ up to $R$. Above $R$ sum on dyadic bands using the exponential decay. This gives

~~~math
          \mathcal E_a(m)=dE(R)+O(S+db/R)=dE(R)+O(S+dZ).
~~~

## From Fourier energy to pairs

Let $\ell(x)$ be the length of the leaf containing $x$, or zero off the leaves. We claim

~~~math
  \mathcal E_a(m-g)
    =\iint\ln_+\frac{\max(\ell(x),\ell(y))}{\max(a,\|x-y\|)}
                 \,dm(x)\,dm(y)+O(S),                                \tag{4}
~~~

where $`\ln_+ u=\max(0,\ln u)`$ for $u>0$, $`\ln_+(0)=0`$, and $`\|\cdot\|`$ is circular distance to zero.

The kernel $`V_a(u)=-\ln|1-e^{-a+2\pi i u}|`$ is $`-\ln(a+\|u\|)+O(1)`$ and has second derivative $`O(\|u\|^{-2})`$ away from zero. Expand the pairing over the signed restrictions $`(m-g)|_I`$, each of mass zero. Consider pairs $I,J$ with $`l=|I|\ge |J|`$, accounting for both orders.

* At center distance $v>4l$ the two cancellations and the second derivative bound give $`O(m_I m_J l^2/v^2)`$. On a dyadic annulus of radius $v$ the smaller leaves have total mass $O(bv)$ by disjointness. The sum over these annuli is $`O(m_I b l)=O(m_I^2)`$. Such pairs give zero to the integral in (4).
* At center distance at most $4l$ subtract the constant $-\ln(a+l)$ before expanding the signed product. On these arcs the new kernel is $`\ln_+(l/\max(a,\|u\|))+O(1)`$. All smaller leaves in this range have total mass $O(bl)$, so the bounded error costs $`O(m_I^2)`$. The term using $m$ twice gives the desired integral. Terms with at least one smeared input cost $`O(m_I^2)`$ in total since the smeared density is bounded by $b$ and the positive logarithm has integral $O(l)$.

The integral in (4) involving one point off the leaves costs $`O(m_I b l)`$ for the other point in $I$ by the same density argument. Both points off the leaves give zero. Summing the errors gives $O(S)$, proving (4).

## Removing the cut

Express the logarithm in (4) by integrating $dt/t$ over scales $t\ge a$ with $`\|x-y\|\le t`$ and $\max(\ell(x),\ell(y))\ge t$. No leaf has length above $`2d/b<1/2`$ eventually. At each scale call points with $\ell(x)\ge t$ large and the others small, and let $`M_t`$ be the mass of large points.

Small points have mass at most $4bt$ in any $`B_t(x)`$. Indeed, after smearing them all this mass remains in $`B_{2t}(x)`$ and the resulting density is bounded by $b$. Thus the pairs at this scale have mass

~~~math
       \int_{x\text{ large}}m(B_t(x))\,dm(x)+O(bt M_t).
~~~

The error counts pairs based at small points with a large second point, by exchanging the endpoints. Replacing the displayed integrand by $`(m(B_t(x))-4bt)_+`$ costs at most $`4bt M_t`$. Extending this clipped integral to small points costs at most the same amount since there the excess is bounded by the mass of the large neighbors. Finally

~~~math
           \int_a^{1/2}bt M_t\,\frac{dt}{t}
                     \le b\sum_I |I|m_I\le2S .
~~~

Thus $`\mathcal E_a(m-g)=C_R+O(S)`$. Substitution in (3), with $S=O((J+d)/L)$ and the sharp cutoff estimate, proves (1). The argument does not show that the correction is always negligible.

More generally the determinant estimate permits any $n$ with $b/d=(n+d)/d$ sufficiently large and any $R\ge2$. Keep $S\ll(J+d)/\ln(b/d)$ in the leaf estimate and $bd/R$ in the Poisson and sharp cutoff errors. This gives

~~~math
      2J_P(n)=dE(R)-C_R+
         O\left(d+\frac{bd}{R}+\frac{J_P(n)+d}{\ln(b/d)}\right).
~~~

Here $`C_R`$ still uses $b=n+d$. The binary comparison in (2) uses the original choice of width.
