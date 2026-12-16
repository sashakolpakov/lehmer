# The Graeffe score and two annular means of one Jacobi product

Let $P$ be a monic irreducible integer polynomial of degree $d$ whose roots $\alpha_j$ are nontorsion units. Write $H=\sum_j\log^+|\alpha_j|$, $P^{[m]}(T)=\prod_j(T-\alpha_j^m)$ and $S_m(P)=2^d\|P^{[m]}\|_1$, where the norm sums the absolute values of the coefficients. A product of classical Jacobi theta functions gives the exact score in its first Fourier coefficient. At one other choice of elliptic argument, its angular means on the circles of radii $1/2$ and $1/4$ distinguish a strict dyadic winner from every polynomial of benchmark measure or larger, with a margin of at least $8\ln 2$ between the two bounds.

## The coefficient and the specialization

Choose logarithms $e^{2\pi i z_j}=\alpha_j$, put $q=e^{2\pi i\tau}$ with $\Im\tau>0$, and write $y=e^{2\pi i z}$. For $m\ge1$ set

~~~math
 \Theta_{P,m}(z,\tau)=\prod_{j=1}^d\theta_2\bigl(\pi(z+mz_j)\mid\tau\bigr),
 \qquad
 \theta_2(\pi u\mid\tau)=\sum_{r\in\mathbb Z+1/2}q^{r^2/2}e^{2\pi iru}.
~~~

The first power of $q$ is $q^{d/8}$. Each coordinate contributing to it is $1/2$ or $-1/2$, so its coefficient is

~~~math
 C_m(z)=\prod_j 2\cos\bigl(\pi(z+mz_j)\bigr)
       =e^{-\pi i m\sum_jz_j}e^{-\pi idz}\prod_j(1+y\alpha_j^m).
~~~

The first exponential has modulus one because $\prod_j|\alpha_j|=1$. The second shifts Laurent exponents by $-d/2$. The remaining polynomial has the same absolute coefficients, in reverse order, as $P^{[m]}$. Thus $2^d\|C_m\|_1=S_m(P)$, including at odd degrees with half-integral Laurent exponents. The theta transformation laws apply in the independent elliptic variables $u_j=z+mz_j$. Modular inversion also transforms these variables. Holding algebraic root parameters fixed requires a separate argument for any claim of scalar modularity in $\tau$. [Jacobi Fourier expansion](https://dlmf.nist.gov/20.2.E2) · [Transformation of the theta functions](https://dlmf.nist.gov/20.7.viii)

At $z=1/2$, $C_m(1/2)\ne0$ since no $\alpha_j^m=1$. The triple product gives

~~~math
 R_{P,m}(q)=
 \frac{\Theta_{P,m}(1/2,\tau)}
      {q^{d/12}\eta(\tau)^d C_m(1/2)}
 =\prod_{n\ge1}\prod_{j=1}^d(1-\alpha_j^m q^n)(1-\alpha_j^{-m}q^n).
 \tag{1}
~~~

Indeed the prefactor before division is $q^{d/8}\prod_{n\ge1}(1-q^n)^d=q^{d/12}\eta(\tau)^d$. The normalized product is holomorphic in $|q|<1$, converges uniformly on compact subsets, and has constant term one. For reciprocal $P$ of even degree and constant term one it equals $\prod_{n\ge1}P^{[m]}(q^n)^2$. [Jacobi triple product for the second theta function](https://dlmf.nist.gov/20.5.E2)

## The annular mean and the regularized zero count

Put $\lambda_j=m|\ln|\alpha_j||$. Of the two factors at $(j,n)$ in (1), the expanding parameter, when $\lambda_j>0$, contributes $n$ zeros at logarithmic depth $-\ln|q|=\lambda_j/n$. Each root of that factor is simple. Zeros from coincident factors or distinct indices add with multiplicity. Every zero in the open unit disk arises this way, by local uniform convergence of the product with summable tails.

Define the normalized angular mean at radius $e^{-t}$ by

~~~math
 J(t)=\frac12\int_0^{2\pi}\log|R_{P,m}(e^{-t+i\theta})|
                         \,\frac{d\theta}{2\pi}
     =\frac12\sum_{j=1}^d\sum_{n\ge1}(\lambda_j-nt)_+ .
 \tag{2}
~~~

The equality follows from the circle mean $\int\ln|1-ae^{in\theta}|\,d\theta/(2\pi)=\ln^+|a|$. Only finitely many terms on the right are nonzero. This also handles a zero on a circle by an integrable logarithmic singularity. At radii $1/2$ and $1/4$ there are no zeros. Otherwise $(\alpha_j\overline{\alpha_j})^{\pm m}$, an algebraic unit, would equal a positive integer power of two.

The following positive expression uses both radii with no analytic continuation. For every $t>0$,

~~~math
 B(t)=2[J(t/2)-2J(t)]
     =mH-\frac12\sum_{j=1}^d {\rm dist}(\lambda_j,t\mathbb Z),
 \qquad 0\le mH-B(t)\le \frac{dt}{4}.
 \tag{3}
~~~

To see this, group the odd and even indices of (2). Each pair contributes

~~~math
 (\lambda_j-(n-\tfrac12)t)_+-(\lambda_j-nt)_+\ \ge 0.
~~~

For $x\ge0$ the sum of these differences over $n\ge1$ equals $(x-{\rm dist}(x,t\mathbb Z))/2$, as one sees on the two halves of each interval $[nt,(n+1)t]$. Finally $\sum_j\lambda_j=2mH$ since $P$ is a unit polynomial. The expression increases to $mH$ along successive dyadic halvings of $t$.

There is an equivalent zeta regularization. Summing over all the zeros $w$ of (1) in the disk with multiplicity gives

~~~math
 Z(s)=\sum_w(-\ln|w|)^s
     =\zeta(s-1)\sum_{j:\lambda_j>0}\lambda_j^s
                  \quad(\Re s>2),\qquad Z(1)=-mH .
~~~

The value at one is by meromorphic continuation, using $\zeta(0)=-1/2$. The factor $n$ in the multiplicity is responsible for the shift $s-1$. Formula (3) recovers the same quantity through finite positive sums at every fixed $t$. [Value of the Riemann zeta function at zero](https://dlmf.nist.gov/25.6.E1)

## Two fixed radii at a possible first drop

Let $P_0=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, let $H_0=\ln M(P_0)$, and take $m$ dyadic, $m\ge64$. A strict drop occurs when $\min_P S_m(P)<S_m(P_0)$. At a strict drop every minimizing polynomial has $d\ge56$. The following two bounds concern the same number $B(\ln4)=2[J(\ln2)-2J(\ln4)]$. [Dyadic comparison and the degree bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

* If $H\ge H_0$, then $B(\ln4)\ge mH_0-(d/2)\ln 2$ by (3).
* If $S_m(P)<S_m(P_0)$, then $B(\ln4)<mH_0-(d-20)\ln 2$. Indeed $2^d e^{mH}\le S_m(P)$ by Jensen, while $S_m(P_0)\le 2^{20}e^{mH_0}$ by multiplying the coefficient norms of its ten linear factors. Now apply $B(\ln4)\le mH$.

The first lower bound exceeds the second threshold by $(d/2-20)\ln 2\ge8\ln 2$ for a potential winning degree. Thus an arithmetic proof of

~~~math
             B(\ln4)\ \ge\ mH_0-(d-20)\ln 2
 \tag{4}
~~~

for all eligible $P$ of degree $d\ge56$ at all dyadic $m\ge64$ would exclude a first drop. Conversely, benchmark optimality implies (4) with the stronger first bound. The degree range in (4) can be restricted to $d<20+mH_0/\ln2$, since the right side is nonpositive beyond it.

Only $K=\lceil mH_0/\ln4\rceil$ pairs per root are needed even on the stronger side of the comparison. Truncating the positive sum in (3) at $K$ replaces $\lambda_j$ by $\min(\lambda_j,K\ln4)$. For $H\ge H_0$, the $\lambda_j$ from expanding roots and those from contracting roots separately sum to $mH\ge mH_0$. Capping each term at $K\ln4\ge mH_0$ preserves a sum of at least $mH_0$ in each class. The total rounding error is still at most $(d/2)\ln 2$. Truncation can only lower the quantity in the strict-drop bound. The resulting criterion is finite at each width. Proving (4) uniformly in the width still requires an arithmetic lower bound for these angular means.
