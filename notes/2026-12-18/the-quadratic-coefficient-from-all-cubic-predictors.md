# The quadratic coefficient from all cubic predictors

The [one-cutoff inequality](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md) has a proved quadratic coefficient $7$ and a sufficient coefficient $2$. Here we keep the same statistic on the left and calculate the quadratic term, up to a cubic error, from correlations of the first bit with the other positions. The calculation works with any number of contracting conjugates. The lower estimate uses a cubic polynomial in all available linear predictions.

## One comparison using only binary counts

Write $n=\lceil\log_2p\rceil$ and $r=\lceil\log_2 n\rceil$. Test the multipliers $x$ of order at least $n$ modulo $p$ admitting a collision between distinct binary words on the first $r$ powers. For independent fair bits use
~~~math
       X_i=2B_i-1,\quad Y_j=\sum_{i\lt j} B_i x^i,\quad
       V_j=\mathbb E(X_0\mid Y_j),\quad R_j=\mathbb E V_j^2,\quad
       J_k=R_k-R_{k+1} .
~~~
Indices start at zero. For the first $n$ bits calculate
~~~math
    b_i=\mathbb E[V_n X_i]\quad (0\le i\lt n),\qquad
    \chi=\min\left(\tfrac12,\frac{\sum_{i\lt n} b_i^4}{R_n^3}\right),
        \qquad c_x=\tfrac{20}3-8\chi .
~~~
Set $\chi=0$ if $R_n=0$. All the quantities are rational. In a fiber of size $l$ at length $n$, let $s_i$ be the sum of sign $i$ over the fiber. Its contribution to $b_i$ is $s_0 s_i/(2^n l)$. In particular $8/3\le c_x\le20/3$.

For an integer $L\ge4096$ use
~~~math
  b_L^{\rm log}=\sum_{j=1}^L\frac{1}{j2^j},\qquad
  a_L=b_L^{\rm log}/L,\qquad
  M_L=\frac1n\sum_{1\le k\lt Ln} kJ_k.
~~~

**Theorem.** For each fixed $L\ge4096$, on a density-one set of primes, all tested multipliers at all sufficiently large primes in that set satisfy
~~~math
    M_L\le b_L^{\rm log}\left(2-2a_L+c_x a_L^2+512a_L^3\right).          \tag{1}
~~~
If for just one such $L$ under the same quantifiers we can prove
~~~math
    M_L\le b_L^{\rm log}\left(2-2a_L+c_x a_L^2-512a_L^3\right),          \tag{2}
~~~
then every nontorsion algebraic unit has log Mahler measure at least $(\ln2/L)^3$. Conversely uniform exponential growth implies (2) for all sufficiently large $L$, by the [constant saving under uniform growth](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#from-an-excluded-interval-to-a-gap). Inequality (2) is open.

Thus the error to be removed in this version is of order $L^{-3}$. Under failure of uniform growth there are, at every such $L$, a positive proportion of primes with some tested $x$ attaining the right side of (1) up to $O(L^{-3})$. The coefficient in this statement depends on the correlations of the actual word. It need not be specified by choosing a field or a signature.

## Linear predictions in an infinite sequence

Work first at a nontorsion algebraic unit $\alpha$ of log measure $H$. Write $Y_j^\alpha$ for the native sum, $U_j=\mathbb E(X_0\mid Y_j^\alpha)$, $U=\lim U_j$ in $L^2$, $q=\mathbb E U^2$, and $h=\lim_j\mathsf H(Y_j^\alpha)/j$ in nats. Use the [nested row spaces](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#a-nonlinear-lower-bound-from-the-linear-projection). Their intersection $\mathcal V$ consists of square summable sequences whose first $j$ entries are a real linear reading of the first $j$ power columns for every $j$. Its dimension is at most the degree since the first power basis determines the entire sequence. The left shift $S$ preserves $\mathcal V$.

Let $P$ be its orthogonal projection in $\ell^2$, $u_i=P e_i$, $P_{ij}=\langle u_i,u_j\rangle$, $w=u_0$, $w_i=P_{i0}$, and put
~~~math
   \rho=1-e^{-2H},\qquad C_4=\sum_i w_i^4,\qquad
   \xi=C_4/\rho^3,\qquad W=\sum_i w_i X_i .
~~~
The linked Gram argument gives
~~~math
     w_0=\|w\|^2=\rho,\qquad C_4\le\frac{\rho^3}{2-\rho},\qquad
     \mathbb E U W=\rho,\qquad \mathbb E(U-W)^2=q-\rho .
~~~
We prove, whenever $0<\rho\le1/32$,
~~~math
 -2\rho^4
   \le q-\rho-\tfrac23\rho^3+C_4\le 9\rho^4,\qquad
                         0\le H-h\le6\rho^4 .                          \tag{3}
~~~

### A shift identity

Restrict $S$ to $\mathcal V$, taking its adjoint there. Then $`u_{i+1}=S^*u_i`$, $`\|u_i\|^2\le\rho`$ and $`S^*S=I-ww^{\mathsf T}`$ by subtracting the initial coordinate from the inner product. This last matrix is positive definite since $\rho<1$. In finite dimension $S$ is invertible, and conjugation by $S$ gives
~~~math
 SS^*=I-\frac{(Sw)(Sw)^{\mathsf T}}{1-\rho},
 \qquad
 P_{ij}-P_{i+1,j+1}=\frac{w_{i+1}w_{j+1}}{1-\rho}=:\delta_{ij}.          \tag{4}
~~~
Indeed $`S^*Sw=(1-\rho)w`$. In particular $|P_{ij}|\le\rho$ and $\sum_{ij}\delta_{ij}^2=\rho^2$.

Define $B=\sum_{i,j\ge0}w_iw_jP_{ij}^3$. The sums converge absolutely by the finite rank of $P$ and Cauchy–Schwarz. Taylor's inequality for the fourth power gives
~~~math
   0\le 2C_4-\rho^4-
             4\sum_{ij}\delta_{ij}P_{i+1,j+1}^3
         \le 6\rho^2\sum_{ij}\delta_{ij}^2=6\rho^4 .
~~~
Here $\sum_{ij}(P_{ij}^4-P_{i+1,j+1}^4)=2C_4-\rho^4$ by boundary cancellation. Adding the two axes back,
~~~math
     B\ge 2\rho C_4-\rho^5+
                  \frac{1-\rho}{4}(2C_4-7\rho^4)
             \ge C_4/2-2\rho^4.                                       \tag{5}
~~~

### A tensor of cubic polynomials

For a symmetric tensor $A\in\mathcal V^{\otimes3}$, form the cubic
~~~math
   F_A=\sum_{i,j,k} A_{ijk}
       (X_iX_jX_k-\mathbf1_{i=j}X_k-\mathbf1_{i=k}X_j-\mathbf1_{j=k}X_i).
~~~
First restrict all indices to be below $m$. The resulting polynomial is measurable from $Y_m^\alpha$ since each linear factor comes from a restricted vector of $\mathcal V$. The expression in parentheses vanishes at exactly two equal indices and equals $-2X_i$ when all three coincide. Orthogonality of products on distinct subsets of the independent signs gives $L^2$ convergence and
~~~math
    \mathbb E F_A^2
        =36\sum_{i\lt j\lt k} A_{ijk}^2+4\sum_i A_{iii}^2
        \le 6\|A\|^2,\qquad
    \mathbb E X_i F_A=-2 A_{iii}.
~~~
By taking the limit of the finite conditional expectation identities, $\mathbb E U F_A=\mathbb E X_0 F_A$. It follows that
~~~math
  \mathbb E[(U-W)F_A]=-2\langle A,D\rangle,\qquad
        D=u_0^{\otimes3}-\sum_i w_i u_i^{\otimes3}.
~~~
The tensor series converges, since $`\sum_i\|u_i\|^2`$ is finite. Setting $A=D$, Cauchy–Schwarz gives, also if $D=0$,
~~~math
      q-\rho\ge\tfrac23\|D\|^2
        =\tfrac23(\rho^3-2C_4+B)
        \ge\tfrac23\rho^3-C_4-\tfrac43\rho^4 .                         \tag{6}
~~~
The term $B$ includes all mixed cubic predictions. The scalar cubic test pairs this tensor with just $w^{\otimes3}$.

### The matching upper bound

Keep the fourth power sum in the [tangent inequalities for the posterior](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#an-unconditional-bound-with-the-same-first-two-terms). They give
~~~math
        \mathbb E U^4\ge 3\rho^2-8\rho^3+6C_4,\qquad
        \mathbb E U^6\ge15\rho^3-120\rho^4 .
~~~
The first comes from $4\mathbb E X_0 W^3-3\mathbb E W^4$. The positive series for the fair-sign information then gives
~~~math
    q\le 2h-\tfrac12\rho^2+\tfrac13\rho^3-C_4+8\rho^4
      \le \rho+\tfrac23\rho^3-C_4+9\rho^4-2(H-h).
~~~
In the second step expand $2H=-\ln(1-\rho)$ with remainder bounded by $\rho^4$ after degree three. Since $h\le H$ by embedding counts, comparison with (6) proves (3).

The proof also bounds the error of a specific predictor.
~~~math
      \mathbb E\big(U-W+F_D/3\big)^2\le 11\rho^4 .                       \tag{6a}
~~~
To see this, expand the square and use $`\mathbb E[(U-W)F_D]=-2\|D\|^2`$ and $`\mathbb E F_D^2\le6\|D\|^2`$. The result is at most $`q-\rho-\tfrac23\|D\|^2`$, bounded as stated by (6) and the matching upper estimate. In particular, the cubic approximation has squared error at most $O(\rho)$ times that of linear prediction, since (6) and $C_4\le\rho^3/(2-\rho)$ give $q-\rho\gg\rho^3$.

## Reading the coefficient from the first word

Put $a=(\ln2)/L$. By the [localization estimate (12)](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#which-sources-could-violate-the-proposed-coefficient), in proving (1) it suffices to work on a density-one prime set with units of degree $d\le r$ reducing to $x$ and
~~~math
                      a-o_L(1)\le H\le a+3a^2.                          \tag{7}
~~~
Indeed outside this band the upper bound with coefficient $2$ already holds. All errors $o_L(1)$ hereafter tend to zero with the prime at each fixed $L$, uniformly over the indicated units and multipliers. We also use the calculation in the band for the converse.

In (7), $a/2\le H\le1/1024$ eventually. The binary partition through $n$ agrees with the native one as $d\ln n+(n-1)H<\ln p$ excludes accidental coincidences by the norm. Extend $b=(b_i)$ by zeros beyond $n-1$. It is the coefficient vector of the least squares approximation of $U_n$ by the independent signs. In particular $`\|b\|^2\le R_n`$. Also $\langle b,w\rangle=\rho$, since the restriction of $w$ to the first $n$ sites is a linear reading there. By the [uniform finite-width bound preceding (11)](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#an-unconditional-bound-with-the-same-first-two-terms) and (3),
~~~math
    \rho\le q\le R_n\le q+O(d\ln(2n)/n),\qquad
    \|b-w\|^2\le R_n-\rho\le \rho^3+o_L(1).
~~~
Here $2/3+9\rho<1$. Every vector $v$ on the segment from $w$ to $b$ has $`\|v\|_\infty\le\rho+\rho^{3/2}+o_L(1)`$ and $`\|v\|_2\le\sqrt{R_n}`$. Thus integrating the derivative of the fourth power sum along this segment gives
~~~math
     \left|\sum b_i^4-C_4\right|
       \le 4\|b-w\|_2 \sup_v \|v\|_\infty^2\|v\|_2
       \le 6\rho^4+o_L(1).
~~~
Since $\rho$ is bounded below for fixed $L$, replacing $\rho^3$ by $R_n^3$ in $C_4/\rho^3$ costs at most $3\xi\rho^2+o_L(1)$. Clipping at $1/2$ costs in the comparison at most $\max(0,\xi-1/2)\le\rho/(4-2\rho)$. Together these prove
~~~math
             |\chi-\xi|\le7\rho+o_L(1).                                 \tag{8}
~~~

It follows that at the actual reducing source
~~~math
     \left|\frac qh-(2-2H+c_x H^2)\right|
                         \le 470 H^3+o_L(1).                            \tag{9}
~~~
Here are the constants. Replacing $q/h$ by $q/H$ costs at most $2(H-h)/H\le192H^3$, since $q\le2h$. By (3) we may then use $\rho/H+(2/3-\xi)\rho^3/H$ at cost at most $144H^3$. The error in replacing $\rho/H$ by $2-2H+4H^2/3$ is at most $2H^3/3$. Replacing $\rho^3/H$ by $8H^2$ costs at most $16H^3$ after multiplication by $2/3-\xi$, since $2H(1-H)\le\rho\le2H$. Finally (8) costs at most $112H^3+o_L(1)$ in the coefficient term.

## The two cutoff statements

By the [simultaneous estimate (11)](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#an-unconditional-bound-with-the-same-first-two-terms), on the indicated density-one prime set,
~~~math
                   M_L\le(\ln2)\,q/h+o_L(1).
~~~
The polynomial $2-2H+c_x H^2$ decreases throughout (7) for each possible coefficient. Thus by (9), using $470(1+3a)^3<475$,
~~~math
               M_L\le(\ln2)(2-2a+c_x a^2+475a^3)+o_L(1).
~~~
Replacing $\ln2$ by $b_L^{\rm log}$ throughout the expression costs at most $3\cdot2^{-L}$ by differentiation, which is less than $(\ln2)a^3$ here. There is ample strict margin for (1).

Conversely, suppose some nontorsion unit has log measure below $a^3$. The [relative norm construction and integer powers](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#choosing-the-log-measure-under-failure-of-uniform-growth) give a fixed unit with
~~~math
                           a+a^3\le H\lt a+2a^3 .
~~~
For this source $h\ge H-96H^4>a$ by (3). It has a binary collision of bounded length by the embedding count. At a positive proportion of primes, it has an eligible reduction, and at all sufficiently large such primes outside a density-zero exception the [fixed-source limit (8)](a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#what-one-reducing-source-contributes) applies because $h>a$. It gives $M_L=(\ln2)q/h+o_L(1)$. By (9) this implies
~~~math
               M_L\ge(\ln2)(2-2a+c_x a^2-480a^3)-o_L(1),
~~~
using $H-a<2a^3$ and $470(1+2a^2)^3<475$. This is strictly above the right side of (2) even after rational rounding. The contradiction proves the claimed gap under (2). The same estimate at arbitrarily small starting measures proves the assertion about (1) under failure.

The two cubic error bounds concern a fixed cutoff and an unbounded set of primes. The calculation does not give the improvement in (2). In particular the fourth power sum also enters the lower bound (6), so dropping it from one side alone loses the matching coefficient.
