# Which recurrences can cut off the determinant degree tail?

At every even degree $d\ge8$, take the monic irreducible reciprocal noncyclotomic integer polynomials of degree $d$ with coefficients of magnitude at most $2^{d+1}$ and no root-of-unity quotient between distinct roots. For such a polynomial $P$, let $\Delta_k(P)$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$. Put

~~~math
 R(P)=\frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)},\qquad
 c_d=\sum_{\deg P=d} R(P)^{-d^2}.
~~~

Use $c_d=0$ at odd degrees, below degree eight, and on empty lists. Every $c_d$ is a computable nonnegative rational number. The proved estimate $c_d\le2\exp(-2d^2/(\log(3d))^3)$ for $\log d\ge32$ gives $c_d=o((d!)^{-B})$ for each fixed $B>0$. The plastic-seed family gives actual terms at unbounded degrees with $R(P)\to\rho^2$, where $\rho>1$ solves $\rho^3=\rho+1$. In particular, infinitely many $c_d$ are positive. [Unconditional coefficient bound, (4)](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md) · [Plastic-seed determinant ratios, (1)](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md)

An ordinary polynomial-coefficient recurrence for $c_d$ is impossible. A recurrence of span $r\ge1$ with coefficients polynomial in $d$ and $2^d$, on the other hand, would give a computable degree cutoff and a tail margin $R(P)>2^{1/(8r)}$. No such recurrence has been established for the full list. [Reduction from determinant ratios to the uniform gap](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## The ordinary recurrence obstruction

Suppose $\sum_{j=0}^r p_j(d)c_{d+j}=0$ eventually with polynomial coefficients. Remove initial zero coefficient polynomials and shift the index so that $p_0\ne0$. A span-zero recurrence would force eventual vanishing. For positive span there are constants $C\ge1$ and $a\ge0$ such that, for all sufficiently large $d$,

~~~math
 |c_d|\le C(d+1)^a\max_{1\le j\le r}|c_{d+j}|.
~~~

Let $M_d=\max_{0\le j<r}|c_{d+j}|$. The other entries in this maximum also belong to the block for $M_{d+1}$, so $M_{d+1}\ge M_d/[C(d+1)^a]$. Start at an arbitrarily large degree with $M_d>0$. Iteration gives $M_m\ge\exp(-O(m\log m))$ thereafter, contradicting the proved faster decay. The same argument applies to the compressed sequence $c_{2m}$ in the index $m$, since it also decays faster than every inverse factorial power and has infinitely many nonzero terms. Consequently neither ordinary generating series is D-finite. Indeed, coefficient extraction from a nonzero polynomial-coefficient linear differential equation would give an eventual polynomial-coefficient recurrence.

## A fixed-base recurrence would give a Gaussian tail

Fix an integer $q\ge2$. Suppose one proves that for every integer $d\ge n_0$,

~~~math
                 \sum_{j=0}^r A_j(d,q^d)c_{d+j}=0,
                 \qquad A_j(D,V)\in\mathbb Q[D,V].                     \tag{1}
~~~

Discard identically zero terms, with at least two terms remaining, and take $r$ to be the largest index. Put $k_j=\deg_V A_j$ for the remaining indices and let $i$ be the **first** index maximizing $k_j$. There are computable integers $N_0,C\ge1$ and $a\ge0$ such that $A_i(d,q^d)\ne0$ for $d\ge N_0$ and

~~~math
   \left|\frac{A_j(d,q^d)}{A_i(d,q^d)}\right|
                   \le C(d+1)^a q^{(k_j-k_i)d}.                        \tag{2}
~~~

Indeed, in the denominator the coefficient polynomial of $V^{k_i}$ is eventually at least half the absolute value of its leading monomial in $d$ in magnitude. After division by $q^{k_i d}$, all lower powers of $V$ contribute at most a computable polynomial bound in $d+1$ times $q^{-d}$. The same termwise upper bounds on the numerator give (2). An onset follows by increasing $d$ until these polynomial-times-exponential bounds are decreasing and below the required thresholds.

Use the two positive sequences

~~~math
                  W_m=q^{-m^2/(4r)},\qquad V_m=(m!)^{-B},\qquad B=a+2.
~~~

For both $S=W$ and $S=V$ we can compute $N\ge\max(n_0,N_0,1)$ such that, for every $d\ge N$,

~~~math
              |A_i(d,q^d)|S_{d+i}>
                          \sum_{j\ne i}|A_j(d,q^d)|S_{d+j}.             \tag{3}
~~~

For $W$, the exponential factor after division by the left side of (3) has exponent in base $q$ equal to $[k_j-k_i-(j-i)/(2r)]d+(i^2-j^2)/(4r)$. The coefficient of $d$ is at most $-1/(2r)$ on the right of $i$. On the left it is at most $-1/2$ because $k_j\le k_i-1$. Hence the sum of the divided terms is at most $rCq^r(d+1)^a q^{-d/(2r)}$. For $V$, each term on the right of $i$ gains a factor at most $(d+1)^{-B}$, and each on the left gains at most $(d+r)^{Br}$ while losing $q^{-d}$. The divided sum is bounded by

~~~math
             rC(d+1)^{-2}+rC(d+1)^a(d+r)^{Br}q^{-d}.
~~~

Both displayed bounds tend effectively to zero. One can first take $N$ above $2ra/\log q$ and $(a+Br)/\log q$ so that their terms decrease, then increase $N$ until both bounds are strictly below one.

Fix a rational $K\ge1$ large enough that $c_m\le KW_m$ on the finite interval $N\le m<N+i$. For example take the maximum of one and all $(1+c_m)q^{m^2}$ on that interval. For every $\epsilon>0$ the sequence $U_m=KW_m+\epsilon V_m$ satisfies (3) and $c_m/U_m\to0$. If $c_m/U_m$ exceeded one for some $m\ge N$, its maximum there would be attained at $m=d+i$ with $d\ge N$. All the other indices in (1) are at least $N$. Taking absolute values in (1) and bounding each term by that maximum times $|A_j(d,q^d)|U_{d+j}$ contradicts (3). Sending $\epsilon$ to zero gives

~~~math
                         c_d\le Kq^{-d^2/(4r)}\quad(d\ge N).            \tag{4}
~~~

For a literal cutoff, choose an integer $D\ge N$ with $q^{D^2}>K^{8r}$, an exact rational comparison. For every admissible $P$ of degree $d\ge D$, use $R(P)^{-d^2}\le c_d$ in (4) to get $R(P)>q^{1/(8r)}$. The finitely many degrees below $D$ can be checked directly. Taking the minimum of their individual ratios and $q^{1/(8r)}$ gives a uniform margin above one, since each individual ratio exceeds one. The recurrence and its onset $n_0$ are necessary inputs to this procedure.

## The possible limiting exponents

The recurrence would also restrict the numerical value of $g=\liminf_{d\to\infty}(-\log c_d)/d^2$, with $-\log0=+\infty$. By (4), $g>0$, and the plastic-seed subsequence gives $g\le2\log\rho$. At this value of $g$, the maximum of the finite list $k_j\log q-2gj$ must be attained by at least two indices. Thus $g$ must be one of the positive numbers

~~~math
                    \frac{(k_j-k_l)\log q}{2(j-l)}\qquad (j\ne l).
~~~

In fact, if the maximum were unique, the same index would be its unique maximizer throughout a closed interval $[\eta_-,\eta_+]$ with $0<\eta_-<g<\eta_+$. For each endpoint $\eta$ of this interval, $S_m=\exp(-\eta m^2)$ satisfies (3) eventually at that index. After division by the left side, (2) gives a polynomial times a decaying exponential for each other term by the strict maximizing inequality. Since $c_m=o(\exp(-\eta_-m^2))$, use $U_m=K\exp(-\eta_+m^2)+\epsilon\exp(-\eta_-m^2)$ in the same maximum argument, choosing $K$ to cover its finite left boundary. This yields $g\ge\eta_+$, a contradiction. In particular (1) cannot hold for the same coefficients at both $q=2$ and $q=3$, since no positive rational multiple of $\log2$ is a rational multiple of $\log3$.
