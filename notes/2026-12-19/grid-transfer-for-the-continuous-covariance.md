# Grid transfer for the continuous covariance

Suppose one collection of contracting roots has been put on a grid. If the spectral measure of its one-step contraction concentrates near a second grid, a corresponding fraction of the log mass of the roots can be put on that second grid. The two denominators can be unrelated. The spectral measure is independent of the starting residue.

## Statement

Use radians, writing $d(y)=\min_{j\in\mathbb Z}|y-2\pi j|$. Let $Z$ be a finite nonempty conjugation-invariant set of distinct points $z=e^{-h_z+\mathrm i\theta_z}$ with $h_z>0$ and $h=\sum_z h_z$. Suppose its [grid parameter](the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test) at denominator $m$ satisfies

~~~math
      \beta=m\left(\max_z|\theta_z-\rho_{b(z)}|
                       +3\max_b h_b\right)\le 1,\qquad
      \rho_b=2\pi b/m,\qquad h_b=\sum_{b(z)=b} h_z .
~~~

Here $b(z)$ is the nearest grid index modulo $m$. Take $0\le b<m$ and lift each angle to the real line near its assigned center. With the [continuous Gram coordinates](the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing), set

~~~math
     S=\bigoplus_b e^{\mathrm i\rho_b} e^{-A_b/m},\qquad
     v(s)=(mh)^{-1/2}\big(e^{\mathrm i s\rho_b}v_b\big)_b .
~~~

The sums use occupied cells only. We have $`\|S\|\le1`$ and $`\|v(s)\|^2=2`$. Use the positive spectral measure $\nu$ on $\mathbb R/(2\pi\mathbb Z)$ determined by

~~~math
      \int e^{\mathrm i k y}\,d\nu(y)=v(s)^*S^k v(s)
                                \quad(k=0,1,\ldots).
~~~

We construct it below. Its mass is two and it is the same for every residue $s$.

**Theorem.** For every positive integer $q$ and every $0<\delta<1/16$, write $`I(q,\delta)=\{y:d(qy)\le\delta\}`$. There is a conjugation-invariant subset $Z'\subseteq Z$ with total log mass $h'$ satisfying, with an absolute constant,

~~~math
     \boxed{\displaystyle
            \frac{h'}h\ge \frac{\nu(I(q,\delta))}{2}-C\delta^{1/4},
             \qquad \beta_q(Z')\le4\sqrt\delta .}                   \tag{1}
~~~

Use parameter zero for an empty selection. The second bound refers to the same grid parameter with the new denominator and the selected roots only. Thus positive spectral mass on shrinking arcs around a second grid gives a positive fraction of the original log mass there, with vanishing scaled angular error and vanishing scaled maximum cell mass.

## The spectral density on the line

In each cell put $C_b=A_b/m-\mathrm i\rho_b I$ and $w_b=v_b/\sqrt m$. The Gram identities give

~~~math
     C_b+C_b^*=w_b w_b^*,\qquad
     \mathop{\mathrm{spec}} C_b=\{h_z-\mathrm i\theta_z:b(z)=b\}.
~~~

For real $y$ the matrix determinant lemma yields

~~~math
  \begin{aligned}
    D_b(y)&=1-w_b^*(C_b+\mathrm i y I)^{-1}w_b
         =\frac{\det(\mathrm i y I-C_b^*)}{\det(\mathrm i y I+C_b)}
       \\ &=\prod_{b(z)=b}
            \frac{\mathrm i(y-\theta_z)-h_z}{\mathrm i(y-\theta_z)+h_z}.
  \end{aligned}
~~~

In particular $|D_b|=1$. Set $L_b=1-D_b$. We have $|L_b|^2=2\Re L_b$, and for every real $t\ge0$,

~~~math
     \int_{\mathbb R} e^{\mathrm i t y}|L_b(y)|^2\,\frac{dy}{2\pi}
                       = w_b^* e^{-t C_b} w_b .                     \tag{2}
~~~

Indeed extend the right side to negative $t$ by conjugate reflection. It is continuous and integrable since all the eigenvalues have positive real part. With kernel $e^{-\mathrm i t y}$ its Fourier transform is $L_b(y)+\overline{L_b(y)}$. This equals $|L_b(y)|^2$ and is integrable by the resolvent decay at infinity. Fourier inversion proves (2), including at zero. In particular the integral at zero is $2h_b$.

Periodizing now gives

~~~math
       F(y)=\sum_b\sum_{j\in\mathbb Z}|1-D_b(y+2\pi j)|^2,\qquad
       d\nu(y)=\frac{F(y)}h\,\frac{dy}{2\pi}.                         \tag{3}
~~~

In fact at integer $k\ge0$ the Fourier integral equals $`h^{-1}\sum_b w_b^*e^{-kC_b}w_b`$. This is $`v(s)^*S^k v(s)`$ since the residue phases cancel separately on each block. The moments and their complex conjugates determine the measure by trigonometric approximation.

We will use the uniform density estimate

~~~math
                             F(y)\le4+O(\beta^2).                    \tag{4}
~~~

The lifted centers $\rho_b-2\pi j$ are a subset of the lattice of spacing $2\pi/m$. Choose the closest point of the full lattice to $y$, paying at most four if it contributes. At a center $k\ge1$ lattice steps from that point, each lifted zero has distance at least $((2k-1)\pi-\beta)/m$ from $y$. Telescoping the product of unimodular factors bounds $|1-D_b(y+2\pi j)|$ by the sum of $2h_z/|y+2\pi j-\theta_z|$ in that cell. This is $O(mh_b/k)=O(\beta/k)$. Sum the squares over at most two centers per $k$.

## Transfer to the second grid

We adapt the [boundary estimate for a single Blaschke product](a-grid-piece-from-a-large-fourth-moment.md#returning-from-the-boundary-to-the-zeros) to the periodized sum. Write $a=\sqrt\delta$ and $I_l$ for the short arcs of radius $\delta/q$ centered at $2\pi l/q$ for $l$ modulo $q$. Draw the larger arcs $K_l$ of radius $a/q$ at the same centers. They are disjoint. Discard every index $l$ with more than $a/q$ log mass of roots in $K_l$. At most $qh/a$ indices are discarded. Thus by (4) the discarded short arcs contribute $O(h\delta/a)$ to the integral of $F$ with normalized circle measure.

Let $I$ be the union of the retained short arcs and $Z'$ the roots in the retained $K_l$. The selection respects conjugation and $\beta_q(Z')\le a+3a$. For each old cell factor $D_b=D_{b,1}D_{b,2}$ into products over $Z'$ and its complement, respectively. Empty products are one. Let $F_1,F_2$ use these products in (3) in place of $D_b$. By (2) applied separately to each sublist, using its own Gram coordinates,

~~~math
              \int F_1=2h',\qquad \int F_2=2(h-h').
~~~

All circle integrals below use $dy/(2\pi)$. For each retained $l$ let $J_l$ be the arc of radius $a/(2q)$ about its center, and put $J=\bigcup J_l$ over the retained indices. Every angle in $J$ has circular distance at least $a/(2q)$ from every root angle used in $D_{b,2}$. The absolute derivative of a factor on the line is

~~~math
                         \frac{2h_z}{h_z^2+(y-\theta_z)^2}.
~~~

Since the other factors have modulus one, the absolute derivative of the squared deviation from one is bounded by four times the sum of these derivatives. Summing over periods and integrating on $J$ gives

~~~math
           \int_J |F_2'|
             \ll \sum_{z\notin Z'}\int_{|u|\ge a/(2q)}
                            \frac{h_z}{h_z^2+u^2}\,du
             \ll qh/a .                                             \tag{5}
~~~

Here $z\notin Z'$ ranges over $Z\setminus Z'$. The derivative series converges uniformly on one period by the inverse square tails at each fixed input.

On $I_l\subset J_l$, bound $F_2$ by its average over $J_l$ plus its total variation there. By disjointness and (5),

~~~math
            \int_I F_2\le\frac{2\delta}{a}\int_J F_2
                         +\frac{2\delta}{q}\int_J |F_2'|
                      \ll h\delta/a=ha .
~~~

Use $1-D_b=(1-D_{b,1})+D_{b,1}(1-D_{b,2})$ and the triangle inequality in the joint square norm over $I$, the cells and the periods. We obtain

~~~math
       h\nu(I(q,\delta))
          \le O(ha)+\left(\sqrt{2h'}+O(\sqrt{ha})\right)^2
          \le 2h'+O(h\sqrt a).
~~~

This proves (1).

## Averages of powers of the contraction

For any polynomial $P$ one has

~~~math
           \|P(S)v(s)\|^2\le \int |P(e^{\mathrm i y})|^2\,d\nu(y).
~~~

Indeed write $v=v(s)$ and $`D=(I-S^*S)^{1/2}`$. For $j\ge i\ge0$ telescope to get

~~~math
       v^*S^{j-i}v-(S^iv)^*S^jv
             =\sum_{a=1}^i(DS^{i-a}v)^*DS^{j-a}v .
~~~

Thus the difference of the two Gram matrices is positive semidefinite by summing over $a$, taking vectors with index below $a$ to be zero.

In particular, for $L\ge1$ and $q\ge1$ integers, the subset from (1) satisfies

~~~math
        \left\|\frac1L\sum_{j=0}^{L-1} S^{qj}v(s)\right\|^2
               \le \frac{2h'}h+O\left(\delta^{1/4}
                                      +\frac1{L^2\delta^2}\right).
~~~

Use the geometric sum bound $\pi/(L\delta)$ off $I(q,\delta)$ and one on it. Taking $\delta=L^{-8/9}$ for large $L$ gives error $O(L^{-2/9})$ and grid parameter at most $4L^{-4/9}$, uniformly in both denominators and the residue.
