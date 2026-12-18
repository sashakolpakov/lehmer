# The spectral remainder for two ordinary binary blocks

Here the choice of the polynomial and width minimizes an actual binary collision cost. We bound the cost of joining the blocks by the relative positions of two spaces of shifts. The comparison removes the discriminant from the upper bound and applies with the same spectral cutoffs as in the [Gram minimization theorem](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md). The two minimization rules can choose different polynomials.

For a monic irreducible polynomial $Q$ of a nontorsion algebraic unit $\alpha$, write $d=\deg Q$ and $s_m(Q)=-\ln q_m(Q)$, where $q_m$ is the probability of equal sums for two independent fair binary words on the first $m$ powers of $\alpha$. With $A_k$ the Gram matrix of $k$ consecutive shifts of $Q$, put
~~~math
         D(k)=\tfrac12\ln\det A_k,\qquad g(k)=2D(k)-D(2k).
~~~
Use $D(0)=g(0)=0$. We first prove the uniform inequality
~~~math
         \boxed{\displaystyle
          2s_u(Q)-s_{2u-d}(Q)\le g(u-d)+C d\qquad(u\ge d).}            \tag{1}
~~~
All constants below are absolute. This bounds **one** change in length by a finite Gram ratio. It requires neither the limiting entropy of that unit nor an estimate on how close the conjugates are to the circle.

## A Gaussian estimate with the common power basis

Place two length-$`u`$ lists at offsets zero and $u-d$. Use independent bits even on the common $d$ sites. For each list take an independent difference of two words. Let $X,Y\in\mathbb Z^d$ be their respective signed values in the integral power basis of $\mathbb Z[\alpha]$. Denote the sums of the outer products of the columns on the two lists by $M,N$, respectively, and the analogous matrix on the shared sites by $J$. Consecutive $d$ powers are an integral basis, so $J=VV^{\mathsf T}$ with $V$ unimodular. By the [shift determinant identity](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices),
~~~math
 \begin{aligned}
    \det M=\det N&=\exp(2D(u-d)),\qquad J\preceq M,N,
           \\ \det(M+N)&\ge\det(M+N-J)=\exp(2D(2u-2d)).
 \end{aligned}                                                         \tag{2}
~~~
In particular $K=(M^{-1}+N^{-1})^{-1}\succeq J/2$ and $\det K=\det M\det N/\det(M+N)\le e^{2g(u-d)}$.

The [translated endpoint bound (3)](the-gaussian-bound-for-fair-binary-carries-between-consecutive-blocks.md#a-translated-endpoint-bound), with the linear functional optimized for the displacement, gives
~~~math
  \Pr(X=v)\le q_u e^{-v^{\mathsf T} M^{-1}v/2},\qquad
  \Pr(Y=-v)\le q_u e^{-v^{\mathsf T} N^{-1}v/2}.
~~~
Multiply and sum. By Poisson summation the resulting factor above $q_u^2$ is at most
~~~math
 \begin{aligned}
 \sum_{v\in\mathbb Z^d}e^{-v^{\mathsf T} K^{-1}v/2}
    &=(2\pi)^{d/2}\sqrt{\det K}\sum_{w\in\mathbb Z^d} e^{-2\pi^2 w^{\mathsf T} K w}
    \\ &\le (2\pi)^{d/2} e^{g(u-d)}
          \left(\sum_{h\in\mathbb Z}e^{-\pi^2h^2}\right)^d .
 \end{aligned}
~~~
Indeed $V^{\mathsf T}$ permutes the integer vectors. The probability of $X+Y=0$ is at least $2^{-d}q_{2u-d}$ by making the extra copy of every shared difference zero. This proves (1).

## Applying the inequality to binary minimizers

Use the [ordinary dyadic minima](splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#a-dyadic-comparison-using-only-ordinary-binary-collisions)
~~~math
       a_j=\min_{Q,\,1\le m\le 2^j}s_m(Q)/m .
~~~
Choose any minimizing pair $(Q_j,m_j)$ with $n/2<m_j\le n$ for $n=2^j$, and put $d_j=\deg Q_j$. These minima can be taken over ordinary binary sums in finite prime cycles as explained in the linked proof. The $a_j$ decrease to $`b_*`$, with $a_j\gg (\ln j/j)^3$ and $a_j<0.17$ eventually. Since $q_m(Q)\le2^{-\min(d,m)}$ by independence, $d_j<m_j/4$ eventually.

Set $u_j=\lceil m_j/2\rceil$, $h_j=u_j-d_j$. Form the two adjacent blocks of $h_j$ shifts each of $Q_j$. Denote by $\lambda_{j,i}$, in decreasing order, their squared principal cosines as defined in [equation (1) of the spectral estimate](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#matrices-and-rates). Thus
~~~math
           t_{j,i}=\tfrac12\ln(1/(1-\lambda_{j,i})),\qquad
           \sum_i t_{j,i}=g_{Q_j}(h_j).
~~~
By (1), $s_{m_j}\ge s_{2u_j-d_j}$ and $s_{u_j}(Q_j)\ge u_j a_{j-1}$,
~~~math
                m_j(a_{j-1}-a_j)\le \sum_i t_{j,i}+C d_j .             \tag{3}
~~~
Define
~~~math
           k_j=\left\lfloor\sqrt n/j^{5/2}\right\rfloor,\qquad
           R_j=a_j^{-1/3}/\ln(1/a_j),\qquad
           Z_j=\frac{\sum_{i>k_j}(t_{j,i}-R_j)_+}{m_j a_j}.
~~~
**Theorem.** The following series converges unconditionally,
~~~math
          \sum_j\left(\ln\frac{a_{j-1}}{a_j}-Z_j\right)_+<\infty.       \tag{4}
~~~
Hence a bounded Abel sum of $Z_j$ at one would suffice for the positive gap. In particular it suffices that at most $k_j$ eigenvalues exceed $1-e^{-2R_j}$ at each sufficiently large binary minimizer chosen above. For this ordinary collision rule we only assert sufficiency. The [two-sided criterion](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#the-two-convergent-sums) uses the volume rule.

### Proof of the summable error

Write $L_j=\ln(1/a_j)$, $f(a)=a^{-1/3}\ln(1/a)$ and $\delta_j=(a_j-a_{j+1})/a_j$. The [lower overlap bound (7)](splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#a-dyadic-comparison-using-only-ordinary-binary-collisions) gives
~~~math
                 \frac{d_j f(a_j)}{n a_j}\ll\delta_j .
~~~
The rank bound therefore controls the degree error in (3) and the part of the logarithms up to height $R_j$. Indeed $R_j$ is bounded below by a positive constant and
~~~math
 \sum_j \frac{d_j R_j}{n a_j}\ll
         \sum_j\frac{\delta_j}{L_j^2}<\infty .
~~~
For convergence, $\delta_j=1-\exp(L_j-L_{j+1})\le\min(1,L_{j+1}-L_j)$. Hence $\delta_j/L_j^2\le2(1/L_j-1/L_{j+1})$ for $L_j\ge1$.

For the largest terms the [proof of the individual angle bound (8)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#an-upper-bound-on-the-largest-contribution) gives
~~~math
                        t_{j,1}\ll j\sqrt{d_j}.                        \tag{5}
~~~
To check its hypotheses here, $h_j\asymp n$, $d_j\le h_j$, and $H_{Q_j}<0.23$ by the [Gaussian lower bound (4)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#estimates-at-one-divisor). The Gram bounds used there give $D(h_j)\le h_j H_{Q_j}+O(d_j\ln n)$ and $D(2h_j)\ge2h_j H_{Q_j}$. Thus $G=g_{Q_j}(h_j)\ll d_j j$, $r_{h_j+1}\le D(h_j)/h_j=O(j)$ and $\sqrt{G/\ln(3h_j)}=O(\sqrt{d_j})<h_j$ eventually. These are sufficient for the split in (10) there, with $O(j)$ allowed on its right. Bound (11) there is unchanged, proving (5).

Finally $\sum_{j\le J}\delta_j\ll\ln J$ by telescoping the log ratios and using the lower bound on $a_J$. Also
~~~math
                  a_j f(a_j)\gg(\ln j)^3/j^2
~~~
by the same lower bound and monotonicity of $a^{2/3}\ln(1/a)$ below $0.17$. Therefore
~~~math
 \sum_j\frac{k_j t_{j,1}}{n a_j}
    \ll\sum_j\sqrt{\delta_j}\sqrt{\frac{k_j^2 j^2}{n a_j f(a_j)}}
    \ll\sum_j\sqrt{\delta_j}\frac1{\sqrt j(\ln j)^{3/2}}<\infty .
~~~
For the last step use Cauchy–Schwarz and $\sum\delta_j/(\ln j)^{3/2}<\infty$ by partial summation. This proves (4) using $\ln(a_{j-1}/a_j)\le(a_{j-1}-a_j)/a_j$ in (3).
