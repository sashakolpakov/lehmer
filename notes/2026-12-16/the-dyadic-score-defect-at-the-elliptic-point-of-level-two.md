# The dyadic score defect at the elliptic point of level two

Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. The polynomial $P^{[m]}$ raises all roots to their $m$th powers with multiplicity. Let $h=\inf_P\ln M(P)$ for the Mahler measure $M$, and write

~~~math
 m_j=64\cdot2^j,\qquad g_j=\ln G_{m_j},\qquad
 a_j=g_j/m_j,\qquad b_j=2g_j-g_{j+1}.
~~~

Let $q=e^{2\pi iz}$, $\sigma_1(u)=\sum_{d\mid u}d$, and take the completion of the actual dyadic scores

~~~math
 E(z)=\sum_{u\ge1,\ u\ {\rm odd}}\sigma_1(u)q^u,\qquad
 F(z)=\sum_{j\ge0}g_j E(2^jz).
~~~

Its coefficient at $q^{2^j}$ is $g_j$. The operator $U_2$ keeps the even coefficients and halves their indices. Each truncation of $F$ is holomorphic modular of weight two at a dyadic level. The following test uses its values at one interior point $z_*=(1+i)/2$. [Dyadic completion and its quasimodular limit](a-quasimodular-limit-for-the-actual-dyadic-scores.md) · [The series with the original integer coefficients](why-the-integer-score-series-has-no-meromorphic-modular-model.md)

For $j\ge0$ form the real number

~~~math
                 X_j=\frac{-8\pi(U_2^j F)(z_*)-g_j}{\pi/3-1}.
                                                                         \tag{1}
~~~

* If the degree-ten benchmark wins at all dyadic widths $m_j$, then $X_j\le30\ln2$ for all $j$.
* If the benchmark first loses at $m_J$, then $X_j\ge56\ln2$ for every $j\ge J$.
* The infimum $h$ is attained if and only if $\liminf_{j\to\infty}X_j<\infty$. In that case the entire sequence is bounded. If the infimum is unattained, $X_j\to\infty$.

Thus an independent bound $\liminf X_j<56\ln2$ would exclude a first drop. A finite upper bound on the lower limit already implies a positive uniform gap, since an attaining nontorsion algebraic unit has positive log Mahler measure. Whether the unrestricted readings have either upper bound remains open.

## Two Eisenstein values

Write $E_2(z)=1-24\sum_{n\ge1}\sigma_1(n)q^n$. Summing by the odd part of each index gives

~~~math
  \sum_{k\ge0}2^k E(2^kz)=\frac{E_2(2z)-E_2(z)}{24},\qquad
  \sum_{k\ge0}E(2^kz)=\frac{2E_2(2z)-E_2(z)-1}{24}.
~~~

In the first identity the coefficient at $2^k u$ for odd $u$ is $2^k\sigma_1(u)$, and in the second it is $\sigma_1(u)$. The matrix with rows $(1,-1)$ and $(2,-1)$ fixes $z_*$, with $2z_*-1=i$. The weight-two transformation law of $E_2$ gives $E_2(z_*)=6/\pi$. At $i$, inversion gives $E_2(i)=3/\pi$, hence $E_2(2z_*)=3/\pi$ by periodicity. In particular the genuine modular form $2E_2(2z)-E_2(z)$ vanishes at the fixed point. The two displayed sums there are respectively $-1/(8\pi)$ and $-1/24$. [Zagier, transformation law for the weight-two Eisenstein series](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf)

Since $E$ has only odd coefficients, $(U_2^jF)(z)=\sum_{k\ge0}g_{j+k}E(2^kz)$. For every $k\ge1$, the nome at $2^kz_*$ is the positive real number $e^{-\pi2^k}$, so $E(2^kz_*)>0$. Put $c_k=8\pi\,2^k E(2^kz_*)$. The first Eisenstein value now gives

~~~math
 -\frac{8\pi}{m_j}(U_2^j F)(z_*)
       =a_j+\sum_{k\ge1}c_k(a_j-a_{j+k}).                              \tag{2}
~~~

The score bounds give $a_j\downarrow h$. Therefore (2) is at least $a_j$, has limit $h$, and has infimum $h$. In particular each $(U_2^jF)(z_*)$ is strictly negative, whereas every holomorphic weight-two form on $\Gamma_0(2)$ with trivial character vanishes there.

## The positive weights of the individual score defects

Multiplying $a_j-a_{j+k}$ by $m_j$ gives $\sum_{l=0}^{k-1}2^{-l-1}b_{j+l}$. Define

~~~math
 w_l=2^{-l-1}\sum_{k>l}c_k,\qquad
 W=\sum_{l\ge0}w_l
   =8\pi\sum_{k\ge1}(2^k-1)E(2^kz_*)=\pi/3-1 .
~~~

The last equality subtracts the two Eisenstein values. Thus (1) has the exact expression

~~~math
                          X_j=\sum_{l\ge0}\frac{w_l}{W}\,b_{j+l}.        \tag{3}
~~~

Every weight is positive. They decay doubly exponentially, while $g_j=O(2^j)$ by comparison with a fixed polynomial. All series and interchanges above therefore converge absolutely. Over $99\%$ of the weight is at $l=0$. Indeed for $v=e^{-2\pi}<1/400$ use $r\le E(z)\le r(1+r)/(1-r)^3$ when the nome at $z$ is $r\in(0,1)$, by $\sigma_1(n)\le n^2$. This gives $c_k/c_1\le 2\cdot2^{k-1}v^{2^{k-1}-1}$ for $k\ge2$. The sum is less than $1/99$: its first term is $4v$ and successive ratios are at most $2v^2$. Since $2W-2w_0=\sum_{k\ge2}(1-2^{1-k})c_k$ and $2w_0\ge c_1$, the claim follows.

At each width let $d_j$ be the smallest winning degree. Doubling the roots gives $b_j\ge d_j\ln2$. The benchmark $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ has measure $\lambda$ and its scores lie between $2^{10}\lambda^m$ and $2^{20}\lambda^m$. Hence $b_j\le30\ln2$ if this polynomial wins throughout. After a first drop, persistence and the degree census give $d_j\ge56$ throughout the remaining tail. Substitution into (3) proves the two numerical alternatives. [Doubling inequality, persistence and degree census](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

If a degree-$d$ unit attains $h$, then $m_jh+\ln2\le g_j\le m_jh+2d\ln2$, so $b_j\le4d\ln2$ and (3) is bounded. If $h$ is unattained, $d_j\to\infty$. Indeed recurring bounded degrees would give bounded measures by $\ln M(P)\le a_j$ at a winning polynomial. Such polynomials belong to a finite set, and a recurring winner has log measure $h$ by $a_j\to h$. Finally (3) gives $X_j\ge (w_0/W)d_j\ln2$, proving divergence in the unattained case.
