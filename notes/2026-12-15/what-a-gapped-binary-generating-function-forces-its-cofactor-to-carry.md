# What a gapped binary generating function forces its cofactor to carry

Let $q\ge2$ and consider any finite or infinite binary digit series
~~~math
 F(z)=1-z-z^q-\sum_{j\ge3}z^{n_j},\qquad n_2=q,\qquad n_{j+1}-n_j\ge q-1\quad(j\ge2).
~~~
An empty tail is allowed. The following two bounds hold uniformly in all its later digits.

* For $q\ge300$, nonreal zeros in $e^{-4/q}<|z|<e^{-1/q}$ contribute more than $0.030$ to the sum of $-\log|z|$.
* For $q\ge20000$, at least $0.155q/\pi-2$ distinct nonreal zeros in $e^{-7/q}<|z|<e^{-1/q}$ contribute more than $0.100$. The zeros counted in both assertions lie in explicitly disjoint boxes in the two sectors $0<|\arg z|<1/5$.

When the digit sequence is eventually periodic, let $p$ be any eventual period and set $N(z)=(1-z^p)F(z)$. For a finite series one may simply take $N=F$. Its reversed polynomial $`N^*(X)=X^{\deg N}N(1/X)`$ is monic integral. Let $P$ be any monic irreducible factor and $`C=N^*/P`$ its complementary factor.

**If $M(C)\le71/70$, then $M(P)>71/70$.** The ordinary subset sums at every algebraic unit root of such a $P$ have more than $(101/100)^n$ values at every width $n\ge1$. The bounds allow unbounded degree, number of digits in the prefix and period, and degree of the cofactor. For a marked positive real base $\beta$ with its own eventually periodic greedy expansion, even $M(C)\le11/10$ implies $M(P)>3001/3000$.

In particular, take the greedy binary expansion of one in a Salem base $1<\beta\le3001/3000$. If it is eventually periodic, its cofactor has **$`M(C)>e^{0.100}`$** and has at least $0.155q/\pi-2$ nonreal roots outside the unit circle, where $q$ is the position of its second one. With at most $K$ nonreal exterior cofactor roots, set $D_K=\max(20000,\lceil\pi(K+2)/0.155\rceil)$. Already the angular count gives $q\le D_K$ for any eventually periodic Salem base in $(1,2)$. Therefore $\beta$ is at least the unique real root $t>1$ of $(t-1)t^{D_K-1}=1$, a positive gap independent of the degree and measure of the cofactor. Its ordinary binary support is at least $t^n$ at every width. Indeed the ordered real endpoints for $1<\beta<2$ have consecutive gaps at most one and span $(\beta^n-1)/(\beta-1)$ by successively adjoining one translate. Roots of the Salem polynomial itself contribute zero to this nonreal count. The proof also treats infinite nonperiodic digit series at the analytic level. A bound on the cofactor for arbitrary small candidate units remains open. The root comparison below is a direct version of the lenticular-root method for almost Newman polynomials. The distinction between zeros of the digit function and conjugates of the marked factor enters in the last step. [Dutykh and Verger-Gaugry, lenticular roots of lacunary almost Newman polynomials](https://arxiv.org/abs/1902.09814) · [Hichri on Parry companion polynomials for Salem bases](https://doi.org/10.1112/S1461157014000035)

## Locating a zero for each angular index

Let $0<\theta<\pi/3$. There is a unique $r=r(\theta)\in(0,1)$ with $r^q=|1-r e^{i\theta}|$. Indeed the logarithmic derivative of $|1-r e^{i\theta}|$ in the variable $\log r$ is
~~~math
 \frac{r(r-\cos\theta)}{1-2r\cos\theta+r^2}<\frac12 .
~~~
The ratio $r^q/|1-r e^{i\theta}|$ increases from zero to a value above one. Uniqueness and strict increase give continuity in $\theta$. Write $t_k=2\pi k/q$. Whenever $[t_k-\pi/(2q),t_k]\subset(0,\pi/3)$, continuity and $-\pi/2<\arg(1-r e^{i\theta})<0$ give an angle $\theta_k$ in this interval with $q\theta_k-\arg(1-r e^{i\theta_k})=2\pi k$. Thus $z_0=r(\theta_k)e^{i\theta_k}$ satisfies $z_0^q=1-z_0$. With $a=|1-z_0|$,
~~~math
 \sin\theta_k\le a\le t_k-\frac{\log\sin\theta_k}{q}.
~~~
The lower bound is distance to the full line at angle $\theta_k$. For the upper bound use $|1-re^{i\theta}|\le1-r+\theta$ and $1-r\le-\log a/q$.

Use the coordinate $z=z_0 e^{w/q}$ on $\log(1/2)\le\Re w\le\log(17/10)$, $|\Im w|\le1$. The images of these closed rectangles for consecutive selected indices are disjoint, since the center angles are separated by at least $3\pi/(2q)>2/q$. On their boundary compare $F(z)$ to $z_0^q(1-e^w)$. The absolute error divided by $a$ is at most
~~~math
 \frac{|z-z_0|}{a}+
 \frac{a u^2 v}{1-a u v},\qquad u=e^{\Re w},\quad v=|z|^{-1}.
~~~
This follows by summing the remaining tail from $2q-1$ in steps of $q-1$, using $|z|^q=au$. All the rectangles below are inside the unit disk, $a u<1$. Since $|w|<1.23$ and $q\ge300$, the first term is below $1.25/(qa)$.

For $q\ge300$ take those $k$ for which the entire angular interval is in $[0.05,0.15]$. Then $0.049<a<0.161$ and $v=(au)^{-1/q}<(2/0.049)^{1/300}<1.013$. For $q\ge20000$ one may instead take every $k$ with $0.005\le t_k\le0.16$. Then $0.0048<a<0.161$, $v<1.001$ and the first error term is less than $0.014$.

On the outer side and the horizontal sides $u\le1.7$. If $a\le0.13$, the second error term is less than $0.494$, and the first is less than $0.086$ in both ranges. If $a>0.13$, the second is less than $0.653$ and the first less than $0.033$. These sums are below $0.7$. The main factor $|1-e^w|$ is at least $0.7$ on the outer side and at least $\sin(1)>0.8$ on the horizontal sides. On the inner side $u=1/2$, the second error is below $0.045$ and $|1-e^w|\ge1/2$. Rouché's theorem gives exactly one zero of $F$ inside each box, counted with multiplicity, since $1-e^w$ has only its simple zero at zero in this rectangle. The reflected boxes yield conjugate zeros. The same comparisons apply to each finite truncation retaining $z^q$.

## Counting the zeros and their radial contribution

In the first range there are at least $0.10q/(2\pi)-5/4$ admissible positive indices. For the sharper outer radial estimate use $a\le0.15-\log(\sin(0.05))/q<0.160$ and $au<1.7(0.160)<e^{-1.30}$. Each root contributes more than $1.30/q$. The two sectors give more than $1.30(0.10/\pi-2.5/300)>0.030$. The lower radial bound follows from $au>0.049/2>e^{-4}$.

In the second range there are at least $0.155q/(2\pi)-1$ positive indices. The estimate on $a$ gives $au\le1.7(t_k+5.4/q)<1.8t_k$ because $t_k\ge0.005$. Also $au>0.0048/2>e^{-7}$. Thus the sum of radial contributions is at least the right-hand side below, using the decreasing function $f(t)=-\log(1.8t)$:
~~~math
 \frac{2}{q}\sum_{0.005\le t_k\le0.16}f(t_k)
 \ \ge\ \frac1\pi\int_{0.005}^{0.16}f(t)\,dt-\frac{2}{q}f(0.005)>0.100 .
~~~
Each selected sample pays for the integral from its abscissa to the next one, or to the right endpoint. The leftmost omitted interval has length at most $2\pi/q$. The antiderivative is $t(1-\log(1.8t))$. For elementary numerical bounds use $-\log(0.288)>1.24$, $-\log(0.009)<4.72$ and $\pi<22/7$.

If $F$ is rational as above, every zero in these boxes is a zero of $N$ with the same multiplicity. Each inverse is a root of $`N^*`$, so its radial contribution is charged to $\log M(P)+\log M(C)$. Since $2\log(71/70)<0.030$, the first bound proves the marked-factor conclusion for $q\ge300$. For $2\le q<300$, $F$ has a real zero $1/\beta\in(0,1)$ by strict decrease. The first two ones imply $(\beta-1)\beta^{q-1}\ge1$, whereas $(71/70)^{298}/70<1$. Thus $\beta>71/70$. If $M(C)\le71/70$, this root of $`N^*`$ must belong to $P$.

For an algebraic unit root $x$ of $P$, use the two-group inequality $Y_n(x)^2\ge(\Theta(1/2)/\Theta(M(P)^4/2))^n$, with $\Theta(t)=\sum_{k\in\mathbb Z}e^{-tk^2}$. At $M=71/70$ the displayed ratio exceeds $(101/100)^2$. At a prime $p$ and any root $x_p$ of $P$ in $\mathbb F_p$, the same bound holds at every width satisfying $p>n^{\deg P}M(P)^{n-1}$. In fact an integer signed word $W$ of degree below $n$ that is nonzero at $x$ has $`0<|\mathop{\mathrm{Res}}(P,W)|\le n^{\deg P}M(P)^{n-1}`$. It therefore remains nonzero at $x_p$. More generally the same bound holds whenever the full binary collision partition agrees with that of this marked factor. [Two-group estimate](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md#the-temperature-and-the-original-fair-word) · [Every-prime transfer at the short width](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For the greedy expansion of one in a real base $1<\beta<2$, the first one leaves remainder $\beta-1$. The second occurs at the first $q\ge2$ with $\beta^{q-1}(\beta-1)\ge1$. A later one leaves a nonnegative remainder smaller than $\beta-1$, so subsequent gaps are at least $q-1$. At $\beta\le3001/3000$ we have $\beta^{19999}(\beta-1)<e^7/3000<1$, giving $q>20000$. If $M(C)\le11/10$ for such a periodic expansion, the second annular bound gives $M(P)>e^{0.100}/(11/10)>3001/3000$. In the complementary range $\beta>3001/3000$, the marked real root itself suffices. A Salem polynomial has no nonreal root strictly inside or strictly outside the unit disk. Hence every indicated nonreal root is charged to its complementary factor when the digit series is rational. If the series is nonperiodic, they remain zeros of the analytic function $`F/P^*`$, holomorphic in $|z|<1$ since the sole interior root $1/\beta$ has been canceled. [Greedy expansion and the spacing of its digits](../2026-12-13/ordinary-subset-sums-with-an-exact-number-of-ones-in-every-block.md)

The following rational comparisons certify the numerical bounds. Here the exponential enclosure sums the Taylor series and bounds its remaining terms by a geometric series.

~~~python
from fractions import Fraction as Q
from math import factorial
import sys
sys.path.insert(0, "notes/2026-12-15")
from verify_eventual_reciprocal_minimizers import THETA_LOWER, theta_upper
def exp_bounds(x):
    x = Q(x)
    s = sum(x**j / factorial(j) for j in range(41))
    return s, s + x**41 / factorial(41) / (1-x/42)
def tail(a, u, v):
    return a*u*u*v/(1-a*u*v)
D = Q(71,70)
assert D**298 < 70 and D**2 < exp_bounds(Q(3,100))[0]
assert THETA_LOWER > Q(101,100)**2 * theta_upper(D**4/2)
v = Q(1013,1000)
assert v**300 * Q(49,1000) > 2 and Q(1001,1000)**20000 * Q(48,10000) > 2
assert tail(Q(13,100), Q(17,10), v) < Q(494,1000)
assert tail(Q(161,1000), Q(17,10), v) < Q(653,1000)
assert tail(Q(161,1000), Q(1,2), v) < Q(45,1000)
assert exp_bounds(Q(13,10))[1] * Q(17,10)*Q(16,100) < 1
assert Q(13,10)*(Q(1,10)*7/22-Q(5,600)) > Q(3,100)
assert exp_bounds(Q(124,100))[1] * Q(288,1000) < 1
assert exp_bounds(Q(472,100))[0] * Q(9,1000) > 1
assert (Q(16,100)*Q(224,100)-Q(5,1000)*Q(572,100))*7/22-Q(472,100)/10000 > Q(1,10)
~~~
