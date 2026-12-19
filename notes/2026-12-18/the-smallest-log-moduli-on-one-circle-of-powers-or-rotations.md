# The smallest log moduli on one circle of powers or rotations

At each point of the circle take the smallest modulus among a list of powered polynomials. The integral of its negative logarithm gains a factor of order the logarithm of the list size, up to a cutoff. This holds for **every sublist** of a large family. There is also a version on every grid of equally spaced rotations of one polynomial.

The logarithm is signed. A very large positive log modulus common to the list still counts against the lower bound. The proof imposes a simultaneous bound on the test densities by redistributing their sum while retaining a separate potential inequality for each one.

## Two lists and one estimate

Let $Q$ be the minimal polynomial of a nontorsion unit, of degree $d$, with no torsion ratios between distinct conjugates. Write

~~~math
 H=\ln M(Q)>0,\qquad U=H^{-1/3},\qquad
 P_m(X)=\prod_{Q(\alpha)=0}(X-\alpha^m).
~~~

Assume $H$ sufficiently small. Use normalized arclength, writing $z=e^{2\pi i x}$. For $s$ real functions $y_i$ put

~~~math
 \mathcal T_k(y)=\frac1k\max_{|J|=k}\sum_{i\in J}y_i
                       \qquad(1\le k\le s).
~~~

This maximum is evaluated pointwise, so the indices may depend on $x$.

Choose either list below, of size $s\ge2$.

* For powers, fix $0<a<b$ and $0<\beta<1/3$, and any interval $I\subset[a,b]$ of length at least $H^\beta$. Use the [positive proportion of good powers](a-positive-proportion-of-powers-in-every-short-log-measure-interval.md#statement) in $mH\in I$. Take **any** $s$ distinct members of this good family for the $Q_i=P_m$. Put $B=U$.
* For rotations, use all $Q_i(X)=\zeta^{-id}Q(\zeta^i X)$, $0\le i<s$, with $\zeta=e^{2\pi i/s}$. Every integer $s\ge2$ is allowed, and $B=U^4$.

**Theorem.** For any integer $1\le k\le s/2$, put $t=\min(B,s/k)$. Then

~~~math
 \boxed{\displaystyle
   \int \mathcal T_k\big(-\ln|Q_i(z)|\big)\,dx
                                  \gg U\ln(2+t).}                     \tag{1}
~~~

The constants in the powers case may depend on $a,b,\beta$. For the rotations they are absolute. Taking $k=1$ and $s\asymp U$ gives a lower bound of order $U\ln U$ on the integrated maximum. Taking $k$ comparable to $s$ retains order $U$.

There is a variant with numerators. For powers, choose nonzero integral $R_i$ of degrees at most $dt$ with $Q_i\nmid R_i$. For rotations use $R_i(X)=R(\zeta^i X)$ for one nonzero integral $R$ of degree at most $dt$ with $Q\nmid R$. Set $r_i=d^{-1}\ln|\mathrm{Res}(Q_i,R_i)|$. Then

~~~math
 \boxed{\displaystyle
  \int \mathcal T_k\left(\left(\ln|R_i(z)/Q_i(z)|-r_i\right)_+\right)\,dx
                                      \gg U\ln(2+t).}                 \tag{2}
~~~

For example, the grid bound gives a sufficient test for the gap involving only the original polynomial. With $q=\lfloor U\rfloor$, it would suffice to show

~~~math
      \int_0^1 \ln\frac{1}{\min_{0\le j\lt q}|Q(e^{2\pi i (x+j)/q})|}
                                    \,dx=o(U\ln U)
~~~

uniformly in the indicated class. The grid minimum is periodic in the offset with period $1/q$ before rescaling. The reduction to the class uses [products within torsion classes](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices). This upper estimate remains open.

## Redistributing several densities

On the circle put $V(x)=-\ln|2\sin\pi x|$ and

~~~math
   \mathcal E(f)=\int f(V*f)=\sum_{l\ge1}\frac{|\widehat f_l|^2}{l}
~~~

for real bounded densities. Suppose $f_i\ge0$ are bounded, $f=\sum_i f_i$, $N=\int f>0$ and $M\ge4N$. We claim that there are $g_i\ge0$ of the same respective masses and functions $u_i\ge0$ such that

~~~math
 \boxed{\begin{aligned}
     &\sum_i g_i\le M,\qquad
             V*(f_i-g_i)=u_i-\bar u_i,\qquad \bar u_i=\int u_i,
     \\ &\sum_i\bar u_i\le\frac{\mathcal E(f)}{M-N}.
 \end{aligned}}                                                       \tag{3}
~~~

Use the Poisson operators $P_\tau$ with multipliers $e^{-\tau |l|}$. Starting from $f$, in each round with current total $a$ remove $`e=(a-M)_+`$ and add back $P_\tau e$. Split the removal proportionally among the current densities, adding back the Poisson average of each removed part separately. This preserves nonnegativity and each mass.

For fixed $\tau>0$ the removed masses decay geometrically. In fact the next excess is at most $P_\tau e$, and on $a\le M/2$ at least $\min(M/2,P_\tau e)$ of this upper bound is saved. This set has measure at least $1/2$, and the Poisson kernel has a positive minimum $c_\tau\le1$, so the saving is at least $c_\tau\int e/2$. Thus the series of removed densities $E_i$ converge in $L^1$ and the iterates converge in $L^1$ to $g_i=f_i-(1-P_\tau)E_i$. The total $g=\sum_i g_i$ is at most $M$ and is equal to $M$ almost everywhere on $E=\sum_i E_i>0$. Indeed once an excess was removed at a point its total stays at least $M$ thereafter.

The Fourier identity

~~~math
    V*(f_i-g_i)=u_i-\bar u_i,\qquad
    u_i=\tfrac12\int_0^\tau P_v E_i\,dv
~~~

gives the nonnegative functions, with $\bar u=\sum_i\bar u_i=(\tau/2)\int E$. For the quantitative bound, $E$ is bounded since $E=f-g+P_\tau E$ and $P_\tau E$ is bounded for fixed $\tau$. By Parseval,

~~~math
    \left\|V*(f-g)-\tfrac{\tau}{2} E+\bar u\right\|_2
                   \le\tfrac{\tau}{2}\|f-g\|_2 .
~~~

Indeed on every nonzero mode the difference of the two multipliers on $f-g$ has absolute value at most $\tau/2$, by $0\le(1-e^{-x})^{-1}-1/x\le1$ for $x>0$. As $gE=ME$,

~~~math
 \mathcal E(f)\ge2\int g\, (V*(f-g))
       \ge 2(M-N)\bar u-\tau\|g\|_2\|f-g\|_2 .
~~~

The first inequality expands the nonnegative energies of $g$ and $f-g$. The two norms are bounded independently of $\tau$ by $0\le g\le M$. If $\mathcal E(f)>0$, take $\tau$ small enough to prove (3). Otherwise $f$ is constant almost everywhere and one may take $g_i=f_i$. All potential inequalities obtained from (3) by dropping $u_i$ hold everywhere since convolution of $V$ with a bounded density is continuous.

## The arithmetic input at a common width

Write $h_i=\ln M(Q_i)$ and $\ell_i(x)=\ln|Q_i(z)|$. Put $T=\max(A,t)$ for a sufficiently large constant $A$, so $T\le B$ for small $H$. Use the folded measure $\mu_i$ of each polynomial, with one Poisson probability measure at the angle of each root $\alpha$ of radius $e^{-|\ln|\alpha||}$, an atom for radius one. Then $`\ell_i=h_i-V*\mu_i`$.

At width $\lfloor Td\rfloor$ the [optimizing densities and their estimates](negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) give $0\le f_i\le 2Td$ of mass $d$ and $e_i\ge0$ such that, writing $A_i=\mathcal E(f_i)$,

~~~math
       V*\mu_i\ge V*f_i-e_i,\qquad
       A_i\gg d U\ln T,\qquad
       d(h_i+e_i)\ll\frac{A_i}{T\ln T}.                               \tag{4}
~~~

For rotations use translates of one density. For powers use the [width bound (1)](a-positive-proportion-of-powers-in-every-short-log-measure-interval.md#statement) and the same optimizing inequalities. The log measure term is allowed since $h_i\le b$ and $T\le U$ for powers, while $h_i=H$ and $T\le U^4$ for rotations.

Put $A_\Sigma =\sum_i A_i$. Then

~~~math
       \mathcal E\left(\sum_i f_i\right)
           \le A_\Sigma+2sd\sum_i(h_i+e_i)
           \ll \left(1+\frac{s}{T\ln T}\right)A_\Sigma .                  \tag{5}
~~~

Indeed for $i\ne j$ the [folded resultant bound](negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) and the two potential inequalities imply

~~~math
       \int f_i(V*f_j)
          \le d(h_i+h_j+e_i+e_j)-\ln|\mathrm{Res}(Q_i,Q_j)|.
~~~

The sum of the off-diagonal log resultants is nonnegative. For powers each resultant is a nonzero integer since the polynomials are irreducible of different measures. For rotations the product is a nonzero algebraic integer fixed by Galois, which permutes the list. The hypothesis on torsion ratios ensures disjoint root sets.

## The tests with bounded total density

Partition the $s$ indices into $k$ blocks of sizes $m=\lfloor s/k\rfloor$ and $m+1$. For a uniform random partition with specified block sizes, each pair is in the same block with probability $p_0\le m/(s-1)$. Consequently the expectation of the sum of block energies is

~~~math
     (1-p_0)A_\Sigma+p_0\mathcal E\left(\sum_i f_i\right)
       \ll \left(1+\frac{m}{T\ln T}\right)A_\Sigma
~~~

by (5). Choose a partition attaining at most this bound. On each block of size $r$ apply (3) with $M=Crd$ for a sufficiently large fixed $C$. Combining the results gives

~~~math
 \begin{aligned}
   &\int g_i=d,\qquad \sum_i g_i\le Csd,\qquad
      0\le g_i\le 2Csd/k,
   \\ &V*(f_i-g_i)\ge-\bar u_i,\qquad
     \sum_i\bar u_i\ll\frac{A_\Sigma}{Cd}
                          \left(\frac1m+\frac1{T\ln T}\right).
 \end{aligned}                                                        \tag{6}
~~~

Since $T/m$ is bounded in terms of $A$, by first fixing $A$ sufficiently large in (4), then $C$ sufficiently large in (6), we can make

~~~math
      Td\sum_i (h_i+e_i+\bar u_i)\le A_\Sigma/100.                         \tag{7}
~~~

The same densities work for all the numerators. Indeed by (4) and (3),

~~~math
  -\int g_i\ell_i\ge A_i-d(h_i+e_i)-2Td\bar u_i .                     \tag{8}
~~~

Here replacing $g_i$ by $f_i$ in its pairing with $`V*f_i`$ costs at most $\int f_i u_i\le 2Td\bar u_i$. For any nonzero polynomial $R$ of degree $a$ coprime to $Q_i$, the folded resultant bound and $`V*g_i\le V*\mu_i+e_i+\bar u_i`$ give

~~~math
    \int g_i\ln|R(z)|\ge
          \ln|\mathrm{Res}(Q_i,R)|-a(h_i+e_i+\bar u_i).               \tag{9}
~~~

In particular taking $R=Q_j$ for the off-diagonal terms, with $\bar\ell=s^{-1}\sum_j\ell_j$, gives

~~~math
               \sum_i\int g_i(\bar\ell-\ell_i)
                              \ge(1-1/s)A_\Sigma-A_\Sigma/10\gg A_\Sigma             \tag{10}
~~~

by (7) and the same product of resultants as in (5). For the numerators in (2), $a\le dT$, so (7)–(9) also give

~~~math
         \sum_i\int g_i\left(\ln|R_i/Q_i|-r_i\right)\gg A_\Sigma .         \tag{11}
~~~

## Passing to the smallest moduli

For arbitrary real $y_i$ the caps in (6) imply

~~~math
                  \sum_i g_i y_i\le 2Csd\,\mathcal T_k((y_i)_+)
~~~

by filling at most $k$ slots of capacity $2Csd/k$ in decreasing order. When $\sum_i y_i=0$ and $k\le s/2$, the right side is at most $`4Csd\,\mathcal T_k(y)`$. Indeed if fewer than $k$ values are positive, adding the necessary largest nonpositive values removes at most the fraction $k/s$ of the positive sum.

Use (11) for (2), and (10) with $y_i=\bar\ell-\ell_i$ for (1). In the latter case $\int\bar\ell=s^{-1}\sum_i h_i$ is bounded, and $A_\Sigma/(sd)\gg U\ln T$ absorbs it. This proves both estimates.

In particular the logarithmic gain in (1) survives averaging over the smallest $k$ moduli for $k/s\le U^{-\gamma}$ with any fixed $\gamma>0$. The upper estimate needed to exclude this behavior remains open.
