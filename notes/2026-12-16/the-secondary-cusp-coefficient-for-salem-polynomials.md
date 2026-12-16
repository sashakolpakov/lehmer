# A degree asymptotic for the secondary cusp of a Salem polynomial

For a Salem polynomial $P$ of degree $2s+2$, let $B_P$ be the coefficient of $\log(1/y)/(2\pi y)$ in the [polynomial score series after subtraction of its leading Eisenstein term](the-secondary-cusp-of-the-polynomial-score-series.md). Then $B_P$ depends only on $s$. Its degree asymptotic is
~~~math
                     B_P=\frac{30}{31}\sqrt{2\pi s}+o(\sqrt s).        \tag{1}
~~~
In particular this coefficient is the same for all Salem numbers of the same degree, irrespective of their measures. The limiting Brownian process here arises from conjugate pairs of roots. Related work treats independently sampled individual roots. [Tucci and Whiting, random polynomials on the unit circle](https://www.math.uni.wroc.pl/~pms/files/34.2/Article/34.2.1.pdf)

Choose a representative $w_i$ from each inverse pair of neutral roots. If $\prod_i w_i^{a_i}$ is torsion, apply a Galois automorphism sending $w_i$ to the unique root greater than one. Its inverse is also the image of $w_i^{-1}$, and therefore every other representative becomes a neutral root. Taking absolute values forces $a_i=0$. Thus $w_1,\ldots,w_s$ are multiplicatively independent modulo torsion. Their powers in every fixed arithmetic progression are Haar distributed on $(S^1)^s$. The exact coefficient formula now gives
~~~math
 \frac{31}{30}B_P=
   {\mathbb E}\log L\left(\prod_{j=1}^s(X^2-2X\cos\Theta_j+1)\right),
~~~
where the $\Theta_j$ are independent uniform angles modulo $2\pi$ and $L$ is coefficient length.

Set $g(t)=\log|1-e^{it}|$ and $f(t,\theta)=g(t-\theta)+g(t+\theta)$. For the displayed polynomial the log modulus on the circle is $S_s(t)=\sum_{j=1}^s f(t,\Theta_j)$. Its maximum can be taken on $[0,\pi]$ by symmetry. Parseval and Cauchy–Schwarz show that the log length lies between $\max S_s$ and $\max S_s+\frac12\log(2s+1)$.

## Approximation of the expected maximum on a fixed grid

The means of $f(t,\Theta)$ are zero and the second moments are bounded uniformly in $t$. Fix a dyadic grid of $2^h+1$ points on $[0,\pi]$. By the finite-dimensional central limit theorem, $s^{-1/2}S_s$ on this grid tends in distribution to a centered Gaussian vector with covariance $\mathbb E f(t,\Theta)f(v,\Theta)$. Bounded second moments at the finitely many grid points give convergence of the expected maximum as well.

For the uniform upper bound, set $\rho=1-s^{-2}$ for $s\ge2$, $g_\rho(t)=\log|1-\rho e^{it}|$, and define $f_\rho,S_{s,\rho}$ by the same formulas. Since $|1-\rho e^{it}|^2=\rho|1-e^{it}|^2+(1-\rho)^2$, we have $S_s(t)\le S_{s,\rho}(t)-s\log\rho$. The regularized summands are centered, bounded by $O(\log(2s))$ in absolute value, and have derivatives in $t$ bounded by $O(s^2)$. Their Fourier expansion gives, with absolute constants,
~~~math
 {\mathbb E}|f_\rho(t,\Theta)-f_\rho(v,\Theta)|^2
    =2\sum_{n\ge1}\frac{\rho^{2n}}{n^2}(\cos nt-\cos nv)^2
    \ll |t-v| .
~~~
The last bound splits the sum at $1/|t-v|$. At each fixed point $f_\rho\to f$ in mean square by the same Fourier expansion, so the normalized centered sums differ in mean square by $o(1)$ at each point of a fixed grid.

Connect every point at grid level $h$ to a nearest point at level $h-1$. For an edge the sum of the independent centered increments has variance $O(s2^{-h})$, and each summand has size $O(\log(2s))$. Bernstein's inequality, the union bound over $O(2^h)$ edges, and integration of the tail imply
~~~math
 {\mathbb E}\max_{\rm edges}|\Delta S_{s,\rho}|
       \ll \sqrt{s(h+1)2^{-h}}+(h+1)\log(2s).
~~~
Indeed at threshold $C(\sqrt{s2^{-h}(h+v+1)}+(h+v+1)\log(2s))$ the union tail is at most $e^{-v}$ for $v\ge0$ and a sufficiently large absolute $C$. Stop at $H=\lceil5\log_2(2s)\rceil$. The derivative bound $O(s^3)$ makes the loss from this grid to the full interval $O(s^3 2^{-H})$. Summing along the edges and dividing by $\sqrt s$ bounds the difference between the expected full regularized maximum and the expected regularized level-$h_0$ maximum, on this normalized scale, by
~~~math
 C\sum_{h>h_0}\sqrt{(h+1)2^{-h}}
      +O\left(\frac{\log^3(2s)}{\sqrt{s}}\right).
~~~
On the original fixed grid the regularization error tends to zero in normalized expected absolute maximum, by the mean-square comparison. The original full maximum dominates its own grid maximum and is bounded above by the regularized full maximum minus $s\log\rho$. Sending first $s$ and then $h_0$ to infinity proves convergence of $s^{-1/2}\mathbb E\max S_s$ to the expected supremum of the continuous Gaussian process identified below.

## The limiting process

In mean square $f(t,\theta)=-2\sum_{n\ge1}\cos(nt)\cos(n\theta)/n$. For $0\le v\le t\le\pi$ its covariance is
~~~math
 2\sum_{n\ge1}\frac{\cos(nt)\cos(nv)}{n^2}
          =\frac{\pi^2}{3}-\pi t+\frac{t^2+v^2}{2}.
~~~
This follows from the cosine series of the periodic quadratic on $[0,2\pi]$. If $W$ is standard Brownian motion on $[0,\pi]$, this covariance is exactly that of
~~~math
       Z(t)=\sqrt\pi\left(W_t-\frac1\pi\int_0^\pi W_v\,dv\right),
~~~
by integrating $\mathbb E W_vW_t=\min(v,t)$. Its fixed dyadic grid maxima tend in mean to $\sup Z$ by continuity and integrability of $\sup |W|$. The reflection principle gives $\mathbb E\max_{0\le t\le\pi}W_t=\mathbb E|W_\pi|=\sqrt2$. Since the subtracted random constant has mean zero, $\mathbb E\sup Z=\sqrt{2\pi}$. The coefficient-length comparison above proves (1).

The limit here is in the degree after taking the cusp coefficient for each fixed polynomial. The proof gives no uniform height in the upper half-plane at which all sources of a given degree have approached that cusp coefficient, nor a lower bound on the leading Eisenstein coefficient $\log M(P)$.
