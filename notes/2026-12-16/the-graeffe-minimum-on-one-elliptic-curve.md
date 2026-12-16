# The Graeffe minimum on one elliptic curve

Let $P$ range over monic minimal polynomials of nontorsion algebraic units. Denote its roots by $\alpha_1,\ldots,\alpha_d$ and put $M(P)=\prod_i\max(1,|\alpha_i|)$. The integer score at width $m$ is
~~~math
 C_m(P)=2^d\left\|\prod_i(1-\alpha_i^m w)\right\|_1,
 \qquad G_m=\min_P C_m(P).
~~~
Reversing the coefficients gives the usual definition using $P^{[m]}$. The degree-ten benchmark has measure $\tau=1.17628\ldots$. A smaller measure exists exactly when its score loses at some dyadic width starting at 64. [Integer scores and the first-drop theorem](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

Put $q_0=e^{-2\pi}$. On the square elliptic curve $\mathbb C^*/q_0^{\mathbb Z}$ use the multiplicative theta function
~~~math
 \Theta(v;q)=(1-v)\prod_{n\ge1}(1-vq^n)(1-v^{-1}q^n),
 \qquad T_P(w,q)=\prod_{i=1}^d\Theta(w\alpha_i;q).
~~~
For a Laurent series in $w$, let $\|\cdot\|_A$ be the sum of the absolute values of its Fourier coefficients on $|w|=1$. Define
~~~math
 S_m(P)=2^d\left\|\prod_{\zeta^m=1}T_P(\zeta w,q_0)\right\|_A,
 \qquad J_m=\inf_P S_m(P).
~~~
Then for every $m\ge1$ the nearest integer to $J_m$ is **exactly $G_m$**. In fact
~~~math
 |J_m-G_m|\le 16 G_m^2 e^{-2\pi m}\quad(m\ge2).                         \tag{1}
~~~
The estimate is uniform over degrees. At each width, every polynomial attaining $J_m$ also attains $G_m$. Thus the theta construction retains the minimum even when the polynomial attaining it changes with the width.

## The theta identity and the approximation

The product converges normally on compact subsets of $w\ne0$ for $|q|<1$. The quasi-period law $\Theta(qv;q)=-v^{-1}\Theta(v;q)$ makes $T_P$ a theta section of degree $d$ in the elliptic variable. The elementary factorization $\prod_{\zeta^m=1}(1-\zeta v)=1-v^m$ gives the exact isogeny identity
~~~math
 \prod_{\zeta^m=1}T_P(\zeta w,q)=T_{P^{[m]}}(w^m,q^m).
                                                               \tag{2}
~~~
In particular the substitution $w\mapsto w^m$ leaves the Fourier norm unchanged. At $q=0$ the case $m=2$ of (2) is precisely Graeffe root-squaring. [Jacobi product formulas](https://dlmf.nist.gov/20.5)

The norm on the right of (2) also has an exact expression using $d$ torsion points. Write $f(w)=T_{P^{[m]}}(w,Q)=\sum_j a_j w^j$ for $Q=q_0^m$ and let $s=(-1)^d(\prod_i\alpha_i^m)^{-1}\in\{1,-1\}$. The law $f(Qw)=s w^{-d}f(w)$ gives
~~~math
 a_{j+bd}=s^{-b}Q^{bj+d b(b-1)/2}a_j \qquad(b\in\mathbb Z).
~~~
Take $v$ on the unit circle with $v^d=s$ and $\xi=e^{2\pi i/d}$. Summing a geometric character over this grid and using that every $Q$-power here is positive gives
~~~math
 \|f\|_A=\sum_{j=0}^{d-1}
       \left|\frac1d\sum_{k=0}^{d-1}\xi^{-jk} f(v\xi^k)\right|.
~~~
Indeed in one residue class the factors $v^{bd}$ cancel $s^{-b}$, so taking the absolute value sums the absolute values of all coefficients in that class. By (2) these samples pull back to torsion arguments on the same square curve. The zeros determining the translated section can be nontorsion.

Write $Q=q_0^m$, $D(w)=\prod_i(1-w\alpha_i^m)$ and factor $T_{P^{[m]}}(w,Q)=D(w)U(w)$. Jensen's formula on the unit circle gives
~~~math
             S_m(P)\ge2^d M(P)^m,\qquad C_m(P)\ge2^d M(P)^m.
~~~
Indeed each additional linear factor in $U$, including those in $w^{-1}$, adds a nonnegative mean to the logarithm of the absolute value. Only finitely many can have a nonzero mean. The Fourier norm bounds the supremum, which bounds the geometric mean.

For a unit every $|\alpha_i|$ and $|\alpha_i|^{-1}$ is at most $M(P)$. When $M(P)^m Q<1$, multiplying the Fourier norm bounds for the linear factors of $U$ and the geometric expansions for their inverses gives
~~~math
 \max(\log\|U\|_A,\log\|U^{-1}\|_A)
 \le B=\frac{2d M(P)^m Q}{(1-Q)(1-M(P)^m Q)}.
~~~
This follows from $-\log(1-v)\le v/(1-v)$ for $0\le v<1$. Submultiplicativity applied both ways puts $S_m(P)/C_m(P)$ between $e^{-B}$ and $e^B$.

The quadratic $X^2-X-1$ gives $G_m\le W_m=16\cdot2^m$, by $\|D\|_1\le2^d M(P)^m$. Take $m\ge2$. For any candidate with $\min(S_m(P),C_m(P))\le2G_m$, Jensen gives $d M(P)^m\le2G_m d/2^d\le G_m$. As $q_0<1/512$, the displayed bound gives $B\le4G_m Q<1$. Hence
~~~math
 |S_m(P)-C_m(P)|\le2G_m(e^B-1)\le16 G_m^2 Q
            \le4096(4q_0)^m<1/4 .
~~~
Apply this first to a winner of $G_m$, giving $J_m<2G_m$. Candidates with $S_m(P)\le2G_m$ have bounded degree and measure at this width, hence bounded integer coefficients and form a finite set. A minimizer exists and the same estimate in the other direction proves (1). Its integer score can exceed $G_m$ by at most twice the error, so is equal to $G_m$.

At $m=1$, every candidate has $d\ge2$ and coefficient length at least three, with $C_1=12$ for $X^2-X-1$. If $\min(S_1,C_1)\le13$, then $M(P)\le13/4$ and $2d M(P)\le13$. This gives $B\le 13q_0/((1-q_0)(1-13q_0/4))<0.026$, hence $|S_1-C_1|<0.35$. The quadratic puts $J_1<13$. The same finiteness and integer comparison prove both assertions at width one.

For the benchmark $P_0$, $C_m(P_0)\le 2^{20}\tau^m\le 2W_m$ for $m\ge64$ using $\tau<6/5$. Optimality of $P_0$ is equivalent to the following inequality **on the fixed square curve**.
~~~math
 S_m(P_0)-J_m<\tfrac12
 \quad\text{at infinitely many dyadic }m.
                                                               \tag{3}
~~~
For the benchmark candidate the same norm estimate with $W_m$ in place of $G_m$ gives error at most $4096(4q_0)^m$. When the integer scores agree, both errors together are less than $1/2$. After a strict drop the integer scores differ by at least one at every sufficiently large dyadic width. Even the weaker estimate $\log(S_m(P_0)/J_m)=o(m)$ along an unbounded sequence of widths would suffice, since $m^{-1}\log G_m\to\inf_P\log M(P)$. The norm identity and uniform approximation do not establish either comparison with the benchmark.

## How close the two generating functions are

Put $M_*=\inf_P M(P)$. The inequalities $2^dM(P)^m\le C_m(P)\le4^dM(P)^m$ imply $G_m^{1/m}\to M_*$ by taking one fixed competitor at a time. Consequently the ordinary generating functions $\sum G_m z^m$ and $\sum J_m z^m$ differ by a function holomorphic for
~~~math
                        |z|<e^{2\pi}/M_*^2 .
~~~
This disk contains $|z|\le380$ since $M_*\le\tau<1.18$. The original series has radius $1/M_*$. The two series therefore have identical singularities on their common circle of convergence.

For the log-score Lambert series the small coefficient differences have a different interpretation. Put $e_m=\log G_m-\log J_m$. Inequality (1) gives $\limsup |e_m|^{1/m}\le q_0 M_*$. At a primitive $v$th root of unity $\xi$, let the radially approached argument be $u=\xi e^{-t}$. For every fixed $q_0 M_*<\rho<1$,
~~~math
 \lim_{t\downarrow0}t\sum_{31\nmid m}e_m\frac{u^m}{1-u^m}
    =\sum_{v\mid m,\ 31\nmid m}\frac{e_m}{m}
    =O_\rho(\rho^v/v).
~~~
Indeed $t|u^m/(1-u^m)|\le1/m$, and $t u^m/(1-u^m)$ tends to $\mathbf 1_{v\mid m}/m$. Thus the elliptic replacement preserves the leading weight-two cusp term at each rational point, with the indicated bound on the simple-pole discrepancy. [Eisenstein term of the log-score series](the-angular-mass-of-the-raw-score-series-at-rational-cusps.md)

## An Abel sum over the zeros

The same product has an exact radial count without taking the minimum. Fix $P,m$ and view $T_{P^{[m]}}(1,q)$ as a function of $q$ in the disk. Its constant term is nonzero. For each off-circle root put $a_i=m|\log|\alpha_i||$. At every $j\ge1$ that root gives $j$ zeros at height $h=-\log|q|=a_i/j$, counted with multiplicity. This accounts for all interior zeros by the product formula. For $\epsilon>0$ the sum over this divisor satisfies
~~~math
 E(\epsilon)=\sum_{q:\,T_{P^{[m]}}(1,q)=0}h\,e^{-\epsilon/h},
 \qquad
 E(\epsilon)-2E(2\epsilon)
   =\sum_i\frac{a_i}{e^{\epsilon/a_i}+1}.
~~~
Indeed the first sum is $\sum_i a_i/(e^{\epsilon/a_i}-1)$, by geometric summation, so both terms of the difference converge. As $\epsilon$ decreases to zero the difference increases to $m\log M(P)$ because $P$ is a unit. With $s$ off-circle roots the error is at most $s\epsilon/4$, by the derivative bound for $1/(1+e^x)$. Thus at $m=d^2$ and $\epsilon=1$ the normalized count gives $\log M(P)$ to within $1/(4d)$ in every signature. The count gives no uniform positive lower bound on the heights when the input varies.

## A torsion specialization at every binary precision

There is also modularity in the variable $\tau'$ with $q=e^{2\pi i\tau'}$. Reduce $P$ modulo two and replace each residual root $a$, with multiplicity, by its unique odd-order root-of-unity lift $[a]$ in the unramified 2-adic extension. Denote this torsion polynomial by $P_\omega$ and identify its roots with complex roots of unity through a fixed embedding of the cyclotomic field. If $m=2^r k$ with $k$ odd, then
~~~math
 T_{P^{[m]}}(w,q)\equiv T_{P_\omega^{[k]}}(w,q)
            \pmod {2^{r+1}}\quad\text{in }\mathbb Z_2[w,w^{-1}][[q]].
                                                               \tag{4}
~~~
Thus even at a width with many competitors, each individual section has a torsion model at a precision independent of its degree, simultaneously in every coefficient of both variables.

To prove (4), let $A$ be the integral companion matrix of $P$. For every integral matrix $B$, the trace of $B^{2^{s+1}}$ equals the trace of $B^{2^s}$ modulo $2^{s+1}$, by the Gauss congruence. One quick proof writes $\det(1-tB)^{-1}=\prod_{j\ge1}(1-t^j)^{-b_j}$, with $b_j\in\mathbb Z$ by recursive removal of coefficients. The logarithmic derivative gives $\operatorname{tr}(B^n)=\sum_{j\mid n}j b_j$. Apply this to every exterior power of $A^k$. It shows that the coefficients of $P^{[2^s k]}$ stabilize modulo $2^{r+1}$ for $s\ge r$. Along $s$ divisible by the residue degree of a splitting field, the powered roots tend 2-adically to $[a]^k$. Indeed raising their principal-unit factors to $2^s$ tends to one and their odd-order parts are fixed along that subsequence. This identifies the limiting polynomial, including repeated roots. The reciprocal multiset obeys the same congruence using the integral matrix $A^{-1}$. Each coefficient in the theta product involves finitely many polynomial factors at that $q$-degree, proving (4). [Gauss congruences for traces](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/blms.12531)

On the complex side, writing $w=e^{2\pi iz}$, a torsion factor is a Jacobi theta function translated by a rational number in $z$. Explicitly $\Theta(e^{2\pi i z};q)$ is a nonzero constant times $e^{\pi i z}q^{-1/12}\vartheta_1(z\mid\tau')/\eta(\tau')$. Removing these elementary prefactors gives a product of theta functions with rational characteristics divided by eta factors. Such a product has the Jacobi transformation law on a finite congruence subgroup, with its multiplier. In the original complex section the shifts come from the logarithms of the actual algebraic roots. They still satisfy (2), while their shifts vary under a modular substitution in $\tau'$. Formula (4) is a coefficient congruence before the ordinary real minimum is taken. [Theta transformations](https://dlmf.nist.gov/20.7) · [Torsion products and modular units](https://www.numdam.org/article/CM_1978__37_3_321_0.pdf)

There is a real exclusion when all the residual roots, including multiplicities, are covered by one short period. If $P\bmod2$ divides $X^k-1$, then
~~~math
                   M(P)\ge5^{d/(4k)}.                              \tag{5}
~~~
Indeed $\alpha^k=1+2b$ with $b\in\mathbb Z[\alpha]$. For $H(X)=2^{-18}(X^2-1)^8(X^2+1)^2$, the value $H(\alpha^k)$ is a nonzero algebraic integer. On the unit circle $|H|\le 5^{-5}$ by maximizing $2^{-8}\sin^8 u\cos^2 u$. The maximum modulus principle inside and outside gives $|H(z)|\le5^{-5}\max(1,|z|)^{20}$. Taking norms proves (5). This is the established auxiliary-polynomial bound. In particular $k\le2d$ gives $M(P)\ge5^{1/8}>\tau$, excluding a smaller measure in every such degree. For general residual orders (4) still holds, but a real estimate implying (3) remains open. [Earlier proof for a dyadic return](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#a-numerical-gap-when-a-power-returns-modulo-two-everywhere) · [Borwein, Dobrowolski and Mossinghoff](https://annals.math.princeton.edu/2007/166-2/p02)
