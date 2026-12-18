# The two boundary conditions for a binary shift minimum

There is a uniform way to test the remaining large correlations by **two twisted cyclic shifts**. It works in every direction at once, without averaging the eigenvalue count over the twist. Conversely a finite choice of the twist detects the entire obstruction up to absolute factors and a summable error. The cyclic matrices can also be read using the two halves of one finite Fourier grid.

## Comparing the two spectra

Let $Q$ have degree $d<n$ and let $A$ be the Gram matrix of its first $n$ shifts, using the coefficient norm. Whiten the two diagonal blocks of the Gram matrix of $2n$ shifts. Thus
~~~math
  A_{2n}=\begin{pmatrix}A&C\\ C^*&A\end{pmatrix},\qquad
  B=A^{-1/2}CA^{-1/2}.
~~~
Let $s_i$ be the decreasing singular values of $B$ and $\lambda_i=s_i^2$. They are strictly below one and at most $d$ are nonzero. For $|z|=1$ let $U_z$ be multiplication by $T$ on the coefficient vectors modulo $T^n-z$, and set
~~~math
    M_z=Q(U_z)^* Q(U_z),\qquad
    H_z=A^{-1/2} M_z A^{-1/2}-I .
~~~
All coefficient vectors are in increasing order of powers. In this convention
~~~math
     M_z=A+\bar z C+z C^*,\qquad H_z=\bar z B+z B^*,
         \qquad -I\preceq H_z\preceq I .                               \tag{1}
~~~
Indeed split the ordinary multiplication matrix of $Q$ into the first $n$ rows $L$ and the remaining rows $R$, padding the latter with zeros to size $n$. Then $`A=L^*L+R^*R`$, $`C=R^*L`$, and $Q(U_z)=L+zR$. The two signs of $z$ give the last assertion.

Denote eigenvalues in **increasing** order by $\nu_i$. For every $z$ and $1\le i\le n$ we have
~~~math
       \boxed{\displaystyle
              \nu_i(I\pm H_z)\le 8(1-\lambda_i).}                     \tag{2}
~~~
In particular any $i$ large principal correlations at the middle cut require at least $i$ eigenvalues close to each end of the interval $[-1,1]$, for every boundary condition. The close-to-singular directions themselves may depend on $z$.

### Proof of (2)

Put $\varepsilon=1-\lambda_i$. We may suppose $\varepsilon<1/4$ by (1). Take isometries $V,W$ with columns the first $i$ right and left singular vectors respectively, paired so $BV=W\Sigma$, $`B^*W=V\Sigma`$ for the positive diagonal $\Sigma$ of the corresponding singular values. Averaging $H_z^2\preceq I$ gives
~~~math
  B^*B+BB^*\preceq I,\qquad
  (1-\varepsilon)(VV^*+WW^*)\preceq I .
~~~
In particular $`\|W^*V\|\le\sqrt{\varepsilon/(1-\varepsilon)}`$ by testing on the range of $V$.

For a unit vector $a\in\mathbb C^i$ put $x_z=Va-\bar z Wa$. Then
~~~math
       \|x_z\|^2\ge2-2/\sqrt3,\qquad
       p(z)= x_z^*(I+H_z)x_z\ge0 .
~~~
This Laurent polynomial has frequencies from $-2$ to $2$, with constant coefficient $`2-2a^*\Sigma a\le2\varepsilon`$. Summing it at $z,\omega z,\omega^2 z$ for a primitive cube root $\omega$ gives three times this constant coefficient. Thus $p(z)\le6\varepsilon$ pointwise. The vectors $x_z$ span an $i$-dimensional space with Rayleigh quotients below $8\varepsilon$. The min-max principle and the substitution $z\mapsto-z$ prove (2).

### A comparison at every moment

There is also a constant-one comparison averaged in phase. With normalized angular measure,
~~~math
             2\mathop{\mathrm{tr}}((B^*B)^l)
                  \le \int\mathop{\mathrm{tr}} H_z^{2l}\,dz
                              \qquad(l=1,2,\ldots),                   \tag{3}
~~~
where the left trace is of the matrix power. In a basis diagonalizing the mean of $H_z^2$, apply scalar Jensen first to the spectral weights of each basis vector, then to the phase. This bounds the integral below by the trace of $`(B^*B+BB^*)^l`$. For positive $X,Y$ this trace inequality uses $`\mathop{\mathrm{tr}}((X+Y)^l)\ge\mathop{\mathrm{tr}}(X^l)+\mathop{\mathrm{tr}}(Y^l)`$. Indeed for $l\ge2$ diagonalize $X$ and apply scalar Jensen to $(X+Y)^{l-1}$ on each such vector to obtain $`\mathop{\mathrm{tr}}(X(X+Y)^{l-1})\ge\mathop{\mathrm{tr}}(X^l)`$. Add the version for $Y$. At $l=1$ there is equality. In (3) any equally spaced grid of more than $2l$ phases gives the exact integral.

## Selecting a finite grid

For the rest of the note $Q$ is monic with unit constant term. Write
~~~math
 D(m)=\tfrac12\ln\det A_m,\quad H=\ln M(Q),\quad
 E(m)=D(m)-mH,\quad G=2D(n)-D(2n).
~~~
The notation $H$ without a subscript denotes log measure. For the two boundary conditions $z,-z$ put
~~~math
  K(z)=-\tfrac14\ln\det(I-H_z^2)
      =D(n)-\tfrac12\ln\left|\prod_{Q(\alpha)=0}(\alpha^{2n}-z^2)\right|, \tag{4}
~~~
using multiplicities. We allow $+\infty$ at a zero of the product. Indeed diagonalization of $U_z$ gives $\det M_z=\prod_{w^n=z}|Q(w)|^2$, and similarly for $-z$. Multiplying and reversing the resultant proves (4).

Take $z=e^{\pi i b/(d+1)}$, $0\le b\le d$, and choose $z_0$ minimizing $K(z)$ on this list. Then
~~~math
           E(n)-\tfrac d2\ln2\le K(z_0)\le E(n).                       \tag{5}
~~~
The lower bound holds for every phase by the triangle inequality. To see the upper bound, the product in (4) is a degree-$`d`$ polynomial in $z^2$ of measure $e^{2nH}$. Its mean squared modulus on the $d+1$ sample points is the sum of squares of its coefficient moduli by discrete orthogonality. The square root is at least its measure by Jensen and Parseval. Thus the maximum modulus on the sample is at least $e^{2nH}$. In particular no singular matrix is selected.

For $n\ge C_0 d$ with $C_0$ absolute and sufficiently large we have
~~~math
                   G\le E(n)\ll G+d.                                  \tag{6}
~~~
The lower bound follows from monotonicity of $E$. Here are details of the reverse estimate. With $r_l=D(l)-D(l-1)$ and $k=\lfloor\delta n\rfloor$, decreasing increments give
~~~math
         G\ge D(k)-k r_{n+1}=E(k)-k(r_{n+1}-H).
~~~
By the [increment theorem (1)](the-gram-increments-of-every-factor-from-one-short-block.md), $r_{n+1}-H\le C(E(k)+d)/(n+1)$ provided $k\ge4d$ and $n+1\ge4k$. Fix $0<\delta<1/4$ with $\delta C<1/2$, and then choose $C_0$ so both conditions hold. Hence $E(k)\ll G+d$. Concavity and $E(0)=0$ give $E(n)\le(n/k)E(k)$, proving (6).

## A transfer between interlaced samples

Suppose $M_z,M_{-z}$ are invertible. Take the singular values of
~~~math
             T_z=Q(U_{-z})Q(U_z)^{-1}.
~~~
Write $\ell_i$ for their logarithms, now sorted by decreasing **absolute** value. If $c$ is an eigenvalue of $H_z$, the associated squared singular value is $(1-c)/(1+c)$ by the generalized eigenvalue problem for $M_{-z},M_z$. Thus
~~~math
                 K(z)=\tfrac12\sum_i\ln\cosh\ell_i .                   \tag{7}
~~~
At most $2d$ logarithms are nonzero. For $t_i=-\tfrac12\ln(1-\lambda_i)$, (2) gives
~~~math
          |\ell_{2i}|\ge (t_i-\ln4)_+
                            \qquad (1\le 2i\le n).                    \tag{8}
~~~
Indeed if $8(1-\lambda_i)<1$, each end of the spectrum supplies $i$ eigenvalues with $1-c^2\le16(1-\lambda_i)$, so $\ln\cosh\ell\ge t_i-\ln4$. Otherwise the right side vanishes.

Let $\mathcal X,\mathcal Y$ denote the grids $x^n=z$ and $y^n=-z$, respectively. In their orthonormal Fourier bases the entries of the transfer are
~~~math
           \mathcal T(y,x)=\frac{Q(y)}{Q(x)}
                    \frac{2}{n(1-y/x)} .                              \tag{9}
~~~
Indeed a coefficient vector is transformed by evaluation divided by $\sqrt n$. The change of Fourier basis is the geometric sum from zero to $n-1$. The inverse has the same formula with the grids exchanged. Thus (8) can be tested by scalar values on one grid of $2n$ points.

In particular at the [dyadic volume minima](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#matrices-and-rates) take $z_0$ as in (5). Retain the notation $n=2^j$, $a_j$, $d_j$, $k_j$, $R_j$ from that note. The desired positive gap is equivalent to
~~~math
        \sum_j\frac{1}{n a_j}
             \sum_{i>2k_j}(|\ell_i|-R_j-\ln4)_+<\infty .             \tag{10}
~~~
In fact (8) and the two convergent sums there prove sufficiency, since $d_j<n/2$ eventually. Conversely in the positive-gap case $\sum_j (G_j+d_j)/(n a_j)<\infty$. If $n\ge C_0d_j$ use (5)–(7) and $|\ell|\le\ln\cosh\ell+\ln2$. Smaller $n/d_j$ occur only finitely often by summability of $d_j/(n a_j)$. This proves necessity. For **sufficiency alone** we may choose any nonsingular phase at each width. The same sufficient condition works for the [ordinary binary collision minima](the-spectral-remainder-for-two-ordinary-binary-blocks.md#applying-the-inequality-to-binary-minimizers) with the transfer at their actual block size $h_j$ and the cutoffs and normalization from that theorem.

## A local upper bound using only scalar samples

Here is an estimate on the large logarithms in (10). It needs no lower bound on the spacing of the conjugates of $Q$. In fact it works with arbitrary nonzero values prescribed on the grids. Let $f(w)=\ln|Q(w)|$ on their union.

Label the $2n$ interlaced points consecutively from zero in circular order. If $2n$ is a power of two take its ordinary dyadic intervals. Otherwise pad the ordered list at the end to the next power of two, take dyadic intervals there and discard empty positions. The length $s$ below is the dyadic length before removing padding. Form a partition $\mathcal P$ of pairs $(y,x)\in\mathcal Y\times\mathcal X$ as follows. Begin with the full square. At each square with sides $I,J$ of the same dyadic length $s$, stop if $s=1$ or the least circular index distance between the intervals is at least $8s$. Otherwise bisect both intervals and process the four squares. Retain only rectangles with at least one pair. In a retained rectangle $P$ write $I'=I\cap\mathcal Y$, $J'=J\cap\mathcal X$ and define
~~~math
 \begin{aligned}
    h_P&=\max_{w\in I'\cup J'} f(w)-\min_{w\in I'\cup J'} f(w),
    \\ b_P&=\frac1s\sqrt{\sum_{y\in I'} e^{2f(y)}
                              \sum_{x\in J'} e^{-2f(x)}} .
 \end{aligned}
~~~
In particular $b_P\le e^{h_P}$. The sides are at distance $O(s)$ because the parent did not pass the separation test. At any one scale there are only $O(1)$ partners of each interval, with an absolute constant.

Let $\sigma_i$ denote the singular values of $\mathcal T$ in (9). For every $R\ge4$,
~~~math
 \boxed{\displaystyle
  \sum_i(\ln\sigma_i-R)_+
      \ll \sum_{P:\,h_P>R/4}
               \left(e^{-R/2}+\Psi(e^{-R} b_P)\right)
      \ll \sum_{P:\,h_P>R/4} h_P^2,}                                  \tag{11}
~~~
where $\Psi(x)=x$ for $0\le x\le1$ and $\Psi(x)=1+\ln^2 x$ for $x>1$. Apply the same inequality with the grids exchanged to bound the sum for $|\ell_i|$ instead of the one-sided $\ln\sigma_i$. Neither estimate has a multiplier for the number of scales.

### Summing the separated pieces

For a matrix $V$ use
~~~math
                    \Phi(V)=\sum_i\ln(1+\sigma_i(V)).
~~~
It satisfies $\Phi(\sum V_i)\le\sum\Phi(V_i)$, padding matrices by zeros to the common square size. To see this choose a unitary $U$ for which $U\sum V_i$ is positive semidefinite by polar decomposition. Expand each $UV_i$ by singular values into terms $`s_a u_a v_a^*`$ with unit vectors. By the rectangular determinant identity and expansion in principal minors,
~~~math
   \exp\Phi(\textstyle\sum V_i)
       =\det\left(I+\sum_a s_a u_a v_a^*\right)
       \le\sum_S\prod_{a\in S}s_a
       =\prod_a(1+s_a).
~~~
Each omitted minor $`\det[v_a^*u_b]_{a,b\in S}`$ has magnitude at most one by the volume bound on wedges of unit vectors. This proves the inequality. We will also use $\Phi(V)\le\sum\sigma_i(V)$, the nuclear norm bound.

On a stopped rectangle $P$ let $V_P$ be the restriction of $\mathcal T$, zero elsewhere. Uniformly for $k\ge0$,
~~~math
                      \sigma_{k+1}(V_P)\ll 2^{-k} b_P .                \tag{12}
~~~
For $s=1$ this follows from the trivial entry bound on the unitary Fourier change. Otherwise fix one point $x_0$ on the column interval. Then $|x-x_0|\le\pi s/n$ and $|x_0-y|\ge16s/n$ by the separation and the elementary chord bound. Expand
~~~math
      \frac{1}{1-y/x}=\frac{x}{x_0-y}
                 \sum_{l\ge0}\left(\frac{x_0-x}{x_0-y}\right)^l .
~~~
The first $k$ terms have rank at most $k$ after multiplying by $2Q(y)/(nQ(x))$. The remainder has entries bounded by $C2^{-k}|Q(y)/Q(x)|/s$. Its Hilbert–Schmidt norm proves (12). This proof is unchanged on arbitrary subsets of the two sides, with the corresponding sums in $b_P$ restricted to those subsets. Summing $\ln(1+C2^{-k}b_P e^{-R})$ and splitting at $k\approx\log_2(b_P e^{-R})$ if positive gives
~~~math
                     \Phi(e^{-R}V_P)\ll\Psi(e^{-R} b_P).              \tag{13}
~~~

### Using cancellation before subdividing

Give each grid point the integer label $\lfloor 4 f(w)/R\rfloor$. Retain the entries with row and column labels differing by at most one in a matrix $V$, and put $W=\mathcal T-V$. For each of the three fixed label differences the retained submatrices for distinct column labels act between orthogonal input and output spaces. Each has operator norm at most $e^{R/2}$ since it is a submatrix of a unitary multiplied on the two sides by the diagonal factors in (9), whose largest product is bounded by $e^{R/2}$ on the submatrix. Therefore $`\|V\|\le3e^{R/2}\le e^R`$. The singular value inequality $`\sigma_i(\mathcal T)\le\|V\|+\sigma_i(W)`$ gives
~~~math
                   \sum_i(\ln\sigma_i(\mathcal T)-R)_+
                                      \le\Phi(e^{-R} W).
~~~
Only the stopped rectangles with $h_P>R/4$ can contain any entry of $W$. On each, its restriction is $V_P$ minus the restriction of $V$.

The restriction of $V$ to $P$ has nuclear norm at most $C e^{R/2}$. Indeed for row label $a$ and column label $b$ with $|a-b|\le1$, let $u_a,v_b$ be their respective counts in the rectangle. The restricted version of (12) bounds the nuclear norm for this pair by
~~~math
                         C e^{R/2}\sqrt{u_a v_b}/s .
~~~
For each of the three differences, summing the square roots costs at most $s$ by Cauchy–Schwarz. Subadditivity and (13) now prove (11). Estimating the near-label part on the original unitary before subdivision is what avoids paying for every angular scale.

### A scalar sufficient estimate

Use the partition in both directions. At the volume minima take $R=R_j+\ln4$ and suppose the infimum of log measures is zero, so $R\to\infty$. Equations (10)–(11) show that
~~~math
         \sum_j \frac{1}{2^j a_j}
              \sum_{P:\,h_P>(R_j+\ln4)/4} h_P^2
                        =\infty                                       \tag{14}
~~~
for **every** choice of nonsingular phases, with both directions included. The same implication holds at the ordinary collision minima, with $2^j$ replaced by $m_j$ in the denominator and the two grids formed at $h_j$. In particular convergence for just one choice would prove the gap. The sharper first bound of (11) permits using local averages of the squared values and reciprocal squared values in place of the squared oscillation on those intervals. Bounding the indicated total over the high-oscillation intervals remains open.
