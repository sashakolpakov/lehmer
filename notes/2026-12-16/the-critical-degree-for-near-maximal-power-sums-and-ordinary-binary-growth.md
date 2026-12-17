# The critical degree for near-maximal power sums and ordinary binary growth

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times\setminus\{1\}$ be a root of a monic irreducible integer polynomial $P$ with unit constant term. Write $d=\deg P$, $H=\log M(P)$, and suppose the sum of the absolute coefficients of $P$ is at most a fixed $L$. For $0<b=o(n)$ define
~~~math
 Z=\#\left\{\xi\in\mathbb F_p:
       \left|\sum_{i=0}^{n-1}e^{2\pi i\xi x^i/p}\right|\ge n-b\right\}.
~~~
The zero frequency is included. Uniformly for $d=o(n)$,
~~~math
 \log Z=\left[\log p-nH-\frac d2\log(d/b)\right]_+
      +O_L\!\left(d\log(2+n/d)+b\log(2+n/b)+1\right).                \tag{1}
~~~
Here $[v]_+=\max(0,v)$. The error is $o(n)$ whenever both $b$ and $d$ are $o(n)$, including when the positive part approaches zero. The estimate allows cyclotomic $P$ and requires no lower bound on the order of $x$. For fixed $P$, earlier bounds had an error of order $d\log(2ndL)$ and used a small total radius to eliminate carries. [Fixed-source frequency estimate](../2026-12-15/the-last-nonzero-frequency-in-a-near-maximal-power-sum.md#a-finite-counting-bound-on-both-sides-of-the-transition)

## The determinant at a bounded coefficient length

For $m\ge d$ let $V_m$ be the $d\times m$ matrix of the power-basis coordinates of $1,T,\ldots,T^{m-1}$ modulo $P$, and let $D_m=\sqrt{\det(V_mV_m^{\mathsf T})}$. Its first $d$ columns form the identity. The $m-d$ coefficient shifts of $P$ span its integral kernel and the shift matrix has a unit maximal minor by monicity. Complementary primitive minors of these two orthogonal spaces agree in absolute value. Cauchy–Binet identifies $D_m$ with the volume of the $m-d$ shifts. In particular
~~~math
              (m-d)H\le\log D_m\le mH+O_L(d\log(2+m/d)).               \tag{2}
~~~
For the lower bound orthogonalize the shifts in increasing degree. Each residual vector is the coefficient vector of $P$ times a monic polynomial, so its Euclidean norm is at least $M(P)$ by Parseval and Jensen.

For the upper bound put $k=m-d$, and embed the $k$ shifts as the first $k$ columns of multiplication by $P$ on the complex coefficient space modulo $T^m-e^{i\phi}$. These columns do not wrap. The twisted cyclic shift is unitary and its eigenvalues are the $m$ equally spaced roots $\zeta$ of $e^{i\phi}$. The column volume is at most the product of the $k$ largest singular values, which are the $k$ largest values of $|P(\zeta)|$. Thus for every $0<\delta\le1$,
~~~math
          \log D_m\le\sum_{\zeta^m=e^{i\phi}}
                      \log\max(\delta,|P(\zeta)|)-d\log\delta .
~~~
Average over $\phi$. On the unit circle $P$ has at most $L$ nonzero Fourier terms and supremum at least one. The Turán–Nazarov inequality on an interval of length $2\pi$ therefore bounds the normalized measure where $|P|<t$ by $C_L t^{1/(L-1)}$ for $0<t<1$, taking $L\ge2$. Integrating this estimate with $dt/t$ from zero to $\delta$ bounds the mean truncation error by $O_L(\delta^{1/(L-1)})$. The untruncated mean is $H$. Taking $\delta=(d/m)^{L-1}$ proves (2). [Turán–Nazarov inequality, Theorem 2.1](https://arxiv.org/pdf/1206.1657#page=3)

## Covolumes of all sublattices at one prime

Let $\Gamma_m$ be the rank-$d$ lattice of real length-$m$ sequences satisfying the recurrence $P$ whose residues modulo $\mathbb Z$ have the form $(\xi x^i/p)_{i<m}$ for one $\xi\in\mathbb F_p$. Equivalently
~~~math
     \Gamma_m=V_m^{\mathsf T}
        \left(\mathbb Z^d+\tfrac1p(1,x,\ldots,x^{d-1})^{\mathsf T}\mathbb Z\right),
                 \qquad \det\Gamma_m=D_m/p .
~~~
Take $m\ge2d-1$ and $t=m-d+1$. Every nonzero sublattice $U\subseteq\Gamma_m$ satisfies
~~~math
           (\det U)^{1/\operatorname{rank}U}\ge (D_t/p)^{1/d}.          \tag{3}
~~~
Indeed choose a sublattice $S$ minimizing normalized covolume and call its minimum $\mu$. A minimum exists since each possible nonzero integral exterior product belongs to a discrete lattice, at each of the finitely many ranks. For any primitive kernel of rank $a$ in $S$, its covolume is at least $\mu^a$, with covolume one for the zero kernel. Hence the Euclidean quotient of rank $j$ by such a kernel has covolume at most $\mu^j$.

Take all $d$ consecutive length-$t$ windows of $S$ in $\Gamma_t$. Their spans together fill the recurrence space. Indeed take one nonzero rational sequence in $S$. On the first $d$ entries the one-step shift is the transpose of a companion action of $P$ up to basis convention. Its rational minimal polynomial on every nonzero vector is the irreducible polynomial $P$, so the $d$ consecutive shifts are linearly independent. The windows preserve their common rational recurrences, and every window is a contraction for the Euclidean norm.

Add the window lattices in order. At each step project the new window orthogonally off the span already generated. The map from $S$ to this projection is a contraction with a primitive kernel. Its rank-$j$ image therefore has covolume at most $\mu^j$, by the quotient bound. The sum lattice may saturate its previous part, which only decreases the resulting covolume. Multiplying the incremental bounds gives a full sublattice of $\Gamma_t$ of covolume at most $\mu^d$. This proves (3).

For a rank-$d$ lattice $\Lambda$ whose every rank-$j$ sublattice has covolume at least $s^j$, we use
~~~math
   \log\#(\Lambda\cap B_R)
       \le d\log^+\!\left(\frac{R}{s\sqrt d}\right)+O(d).             \tag{4}
~~~
After scaling by $1/s$ the weakly stable lattice Gaussian bound gives $\rho_1(\Lambda/s)\le C^d$, where $\rho_u(\Lambda)=\sum_{v\in\Lambda}e^{-\pi\|v\|^2/u^2}$. For $u\ge s$, Poisson summation gives $\rho_u(\Lambda)\le(u/s)^d\rho_s(\Lambda)$ since the normalized dual Gaussian sum decreases. Take $u=\max(s,R/\sqrt d)$ to bound the point count by $e^{\pi d}\rho_u(\Lambda)$. [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238v2#page=20)

## Carries and the two counts

For a qualifying frequency rotate its phase vectors $z_i=e^{2\pi i\xi x^i/p}$ toward a common unit vector $z$ to obtain $\sum|z_i-z|^2\le2b$. The triangle inequality squared gives $\sum_{i<n-1}|z_{i+1}-z_i|^2\le8b$. The centered representatives $y_i\in[-1/2,1/2)$ of $(x-1)\xi x^i/p$ for $m=n-1$ therefore satisfy $\sum y_i^2\le b/2$, because $|e^{2\pi i y}-1|\ge4|y|$ in this interval. The map $\xi\mapsto(x-1)\xi$ is injective.

The carry vector with entries $c_i=\sum_jP_jy_{i+j}$ is integral and satisfies $\|c\|_2\le L\sqrt{b/2}$ by convolution. In dimension at most $n$, the number of integer vectors with squared norm $\le C_L b$ has logarithm $O_L(b\log(2+n/b)+1)$. Indeed their one-norm is at most $\lfloor C_L b\rfloor$. Counting nonnegative magnitude vectors by stars and bars and allowing at most this many independent signs gives the bound, including when the floor is zero. For a fixed carry, subtracting one represented vector from the others gives distinct points in $\Gamma_m\cap B_{\sqrt{2b}}$. Equations (3) and (4) now bound the logarithm of the count per carry by
~~~math
      \left[\log p-\log D_{m-d+1}+\tfrac d2\log(b/d)\right]_++O(d).
~~~
The lower side of (2) and $H\le\log L$ give the upper side of (1).

For the lower bound take $m=n$ and $R=\sqrt{b/(2\pi^2)}$. All points of $\Gamma_n\cap B_R$ yield qualifying residues since $1-\cos(2\pi t)\le2\pi^2t^2$. The mean number of lattice points in a translate of the radius-$R/2$ ball within the recurrence space is its volume divided by $D_n/p$. Subtract a point of one translate with at least this mean from all its points. This finds at least $p\kappa_d(R/2)^d/D_n$ points in $\Gamma_n\cap B_R$, where $\kappa_d$ is the unit-ball volume. Points with the same residue differ by an integer vector of squared norm at most $4R^2$, so their multiplicity has logarithm $O(b\log(2+n/b)+1)$ by the same count. Finally $\log\kappa_d=-(d/2)\log d+O(d)$. The upper side of (2) gives the desired lower estimate, and the zero frequency ensures $Z\ge1$ when the volume bound is small. This proves (1).
