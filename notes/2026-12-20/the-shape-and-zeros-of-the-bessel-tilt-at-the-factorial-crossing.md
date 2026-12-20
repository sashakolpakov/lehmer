# The shape and zeros of the Bessel tilt at the factorial crossing

A small disjoint-return correction forces a rapid change in the mean of a real exponential sum. The same change forces zeros with a prescribed density near a positive real argument. We prove both statements at finite width. They give lower bounds on the correction from any one of a family of one-sided cumulant estimates, or from a deficit in the number of complex zeros.

## Two real arguments

Use the [factorial crossing and Bessel factor](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-return-ratio-and-its-correction). For a prime $p$ of bit length $n$ and $x$ of order at least $n$ modulo $p$, put $m=\lfloor n/2\rfloor$. Let $A_j$ count pairs of ordered lists of $j$ indices from $[0,m)$ with equal sums of the corresponding powers of $x$ modulo $p$, allowing repetitions. Set

~~~math
 \begin{aligned}
    M_j&=A_j/m^{2j},\qquad M_0=1,\qquad
    q=\min\{j\ge1:(2j)^{2j}M_j\ge(2j)!\},\qquad r=q/m,
    \\ F(z)&=\sum_{j\ge0}\frac{A_j z^j}{(j!)^2},\qquad
    W(z)=\sum_{j\ge0}\frac{z^j}{(j!)^2},\qquad R(z)=F(z)/W(z)^m .
 \end{aligned}
~~~

Here $M_j$ is the $`j`$th moment of $|m^{-1}\sum_{l<m}e^{2\pi\mathrm i a x^l/p}|^2$ for uniform $a$ modulo $p$, by character orthogonality. In particular $M_j\ge1/p$, so $q$ exists. The terms with identical multiplicities on the two lists give $W^m$ coefficientwise inside $F$.

Independently of $a$ choose $\theta$ uniform on $[0,2\pi]$. Define

~~~math
       S=\sum_{l=0}^{m-1}\cos(\theta+2\pi a x^l/p),
       \qquad G(t)=\mathbb E e^{tS}=F(t^2/4).                        \tag{1}
~~~

Indeed, expand the exponentials of the two conjugate sums separately. Integration over $\theta$ forces equal list lengths, and averaging in $a$ forces the equality of sums. We have $|S|\le m$ and $G$ is entire. For real $t$, let $\kappa_k(t)$ be the $`k`$th cumulant of $S$ under the probability tilt $e^{tS}/G(t)$, so $\kappa_k(t)=(\ln G)^{(k)}(t)$. In particular $\kappa_1$ and $\kappa_2$ are the tilted mean and variance.

For $0\le\sigma\le2$ write

~~~math
    z_\sigma=r^2e^\sigma,\qquad t_\sigma=2\sqrt{z_\sigma},\qquad
    b(\sigma)=\frac{\ln W(z_\sigma)}r,\qquad
    E_\sigma=\frac{\ln R(z_\sigma)}q+(b(\sigma)-\sigma)_+ .           \tag{2}
~~~

Assume throughout that $r$ is sufficiently small. Two choices matter here.

- At the Bessel argument $\sigma=\sigma_B$ solving $\sigma_B=b(\sigma_B)$, we have exactly $qE_{\sigma_B}=\ln R(z_{\sigma_B})$. Existence and uniqueness follow from $0\le b,b'\le e^2r$ on $[0,2]$, since $W'\le W$.
- At the adjacent ratio $\sigma=\lambda=\ln(M_{q-1}/M_q)$ we have $0\le\lambda\le2$ by log convexity and $M_q\ge e^{-2q}$. On retained inputs, defined by $M_{m4^{\lfloor\sqrt m\rfloor}}\ge2^{-m/2}$, the [Tauberian estimate (2)](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-return-ratio-and-its-correction) gives $E_\lambda=\ln R(z_\lambda)/q+O_B(r^B)$ for every fixed positive integer $B$ and sufficiently large $n$.

The estimates below need no large-time test. Write $`t_*=t_\sigma`$, $E=E_\sigma$, and take a relative width $0<\delta\le1/8$ with

~~~math
                        Q=r+(\lambda-\sigma)_+ +E/\delta                          \tag{3}
~~~

sufficiently small. At $\sigma=\lambda$ we simply have $Q=r+E/\delta$. In general $|\lambda-\sigma|\ll\sqrt E$, as proved below. We obtain

~~~math
 \begin{aligned}
    \kappa_1(t_*(1-\delta))/m&=O(Q),\qquad
    \kappa_1(t_*(1+\delta))/m=1-O(Q),
    \\ \#\{\rho:G(\rho)=0,\ |\rho/t_*-1|\le\delta\}
          &=\left(\frac2\pi+O(Q^{1/3})\right)q\delta .
 \end{aligned}                                                       \tag{4}
~~~

Zeros are counted with multiplicity. We also bound the higher cumulants and give the limiting distribution of these zeros. The density $2/\pi$ applies even for a fixed relative width as $r,E\to0$. The estimates with a fixed small error already apply at $\delta=C E$ for a sufficiently large absolute $C$ and sufficiently small $r,E$.

## An exact lower bound from pairs of coefficients

Write $D=(2q)^{2q}M_q/(2q)!\ge1$. Log convexity gives $\sqrt{M_{q-k}M_{q+k}}\ge M_q$ for $0\le k\le q$. Pairing coefficients equidistant from $q$ by arithmetic and geometric means, with the middle term used once, gives for every $z\ge0$

~~~math
      F(z)\ \ge\ \sum_{j=0}^{2q}\frac{A_j z^j}{(j!)^2}
        \ \ge\ m^{2q}M_q z^q \sum_{j=0}^{2q}\frac1{j!(2q-j)!}
        \ =\ D(z/r^2)^q .                                             \tag{5}
~~~

At $z=z_\sigma$ this implies $\ln R(z_\sigma)/q\ge\sigma-b(\sigma)$. Hence $|\sigma-b(\sigma)|\le E$ and $\sigma\le e^2r+E$. In particular $|\sigma-\sigma_B|\le2E$ by contraction. Since $|d\ln G(t_\sigma)/d\sigma|\le q e$ by (1), we also have $E_{\sigma_B}\ll E_\sigma$ at every such argument.

The two lower bounds $F\ge W^m$ and (5) can almost be added. Restrict the pairing to $|j-q|\le q/2$. The fraction of the binomial sum lost is $O(e^{-cq})$ for an absolute $c>0$. Indeed for $Y$ binomial with parameters $2q,1/2$, we have $\mathbb E e^{\pm(Y-q)}=\cosh(1/2)^{2q}\le e^{q/4}$. Outside this middle range use the terms of $W^m$ instead. The cost of discarding its middle range at $z=z_\sigma$ is at most

~~~math
       \sum_{j\ge q/2}\frac{(m z_\sigma)^j}{j!}
                \le \exp(e m z_\sigma-q/2)\le e^{-q/4},
~~~

since $W(z)$ is coefficientwise bounded by $e^z$ and $m z_\sigma\le e^2rq$. As $D e^{q\sigma}\ge1$, we get

~~~math
       R(z_\sigma)\ge 1+(1-O(e^{-cq}))D e^{q(\sigma-b(\sigma))},
       \qquad qE_\sigma\ge\ln(1+D)-O(e^{-cq}).                        \tag{6}
~~~

In particular $R(z_{\sigma_B})\ge 2-O(e^{-cq})$. This supplies an absolute size at the Bessel argument. The desired lower bound on $\ln R$ is proportional to $q$. We may assume $q$ sufficiently large throughout, since $M_q\le M_1=1/m$ and $M_q\ge e^{-2q}$ force $q\to\infty$ as $r\to0$. In particular (6) gives $qE\gg1$.

## The real change and its higher derivatives

Let $`h(u)=\ln G(t_*(1+u))-\ln G(t_*)`$ for $u>-1$. This function is convex, $h(0)=0$, and $`0\le h'(u)\le mt_*=2q e^{\sigma/2}`$ by symmetry of $S$ and its absolute bound. We need a lower bound on $h(u)$ with linear dependence on $u$ even for fixed positive $u$. By log convexity $M_j\ge M_q e^{-\lambda(j-q)}$ for every $j\ge0$. Put $\gamma=(\sigma-\lambda)/2$. For $0\le u\le1/2$ this gives

~~~math
     G(t_*(1+u))\ge M_q e^{q\lambda} W(q^2 e^{2\gamma}(1+u)^2).
~~~

By Stirling and the crossing, $`M_q\gg\sqrt q\,e^{-2q}`$. We also have $W(y^2)\gg e^{2y}/\sqrt y$ for $y\ge1$ by restricting the average of $e^{2y\cos\theta}$ to $|\theta|\le1/\sqrt y$ in $[-\pi,\pi]$. Taking $y=q e^\gamma(1+u)$ yields

~~~math
       \ln G(t_*(1+u))\ge q\big(\sigma+2(e^\gamma-1-\gamma)+2e^\gamma u\big)-O(1).
~~~

Since $`\ln G(t_*)/q=E+\min(\sigma,b(\sigma))`$ and $e^\gamma-1-\gamma\gg \gamma^2$ on $[-1,1]$, setting $u=0$ gives $|\sigma-\lambda|\ll\sqrt E$ by $qE\gg1$. For $0\le u\le1/2$ we obtain

~~~math
       h(u)\ge 2qe^\gamma u-O(qE),\qquad
       h(-u)\ge -qE-2e^2qru .                                       \tag{7}
~~~

The second inequality uses $W^m$ with $(\ln W)'\le1$. By secants,

~~~math
  h'(\delta)\ge h(\delta)/\delta\ge q(2-O(Q)),\qquad
  h'(-\delta)\le-h(-\delta)/\delta\ll qQ .
~~~

As $`mt_*=q(2+O(Q))`$, these prove the mean estimates in (4). The positive measure $`h''(u)\,du`$ has mass $q(2+O(Q))$ in $[-\delta,\delta]$ and mass $O(qQ)$ in the rest of $[-2\delta,2\delta]$ by the derivative bounds.

For each fixed integer $k\ge2$ and sign $s=+1$ or $-1$, taking only $+1$ for $k=2$, we obtain

~~~math
    \boxed{\displaystyle
     \sup_{|t/t_*-1|\le2\delta,\ t\in\mathbb R}
       \frac{s\,t_*^{k-1}\kappa_k(t)}m\gg_k\delta^{1-k}.}              \tag{8}
~~~

Here $Q$ must be sufficiently small depending on $k$. For the variance this follows by averaging $h''$. For $l=k-2\ge1$ take a smooth nonnegative cutoff $\chi$ supported in $(-2,2)$ equal to one on $[-1,1]$. Put $\psi(v)=\chi(v)(2^l+s(-1)^l v^l)\ge0$. By integration by parts,

~~~math
 \begin{aligned}
   s\int_{-2\delta}^{2\delta}h^{(k)}(u)\psi(u/\delta)\,du
       &=s(-1)^l\delta^{-l}
          \int_{-2\delta}^{2\delta}h''(u)\psi^{(l)}(u/\delta)\,du
    \\ &= q\delta^{-l}(2l!+O_k(Q)).
 \end{aligned}
~~~

The weight integrates to $O_k(\delta)$, and $`h^{(k)}(u)=t_*^k\kappa_k(t_*(1+u))`$, proving (8) separately for each sign.

## The complex zeros

Use coordinates $w=u+\mathrm i v$. Define the rescaled measure and log modulus

~~~math
 \begin{aligned}
     \nu_\delta&=\frac1{q\delta}
            \sum_{\rho:G(\rho)=0}\delta_{(\rho/t_*-1)/\delta},
   \\ U(w)&=\frac1{q\delta}
       \ln\left|\frac{G(t_*(1+\delta w))}{G(t_*)}\right|.
 \end{aligned}
~~~

Here $\delta_y$ denotes unit mass at $y$. For every fixed $L\ge1$, with $2L\delta\le1/2$ and $Q$ sufficiently small depending on $L$, we claim

~~~math
   \boxed{\displaystyle
       \int_{|w|\le L}\left|U(w)-2u_+\right|\,du\,dv\ll_L Q.}          \tag{9}
~~~

Write $P(w)=2 e^{\sigma/2}u_+$ and $V=P-U$. On $|w|\le 2L$ we have $V\ge0$, by $|G(t)|\le G(\Re t)$ and the real derivative bounds. The restrictions of $V$ to the two open half-disks are superharmonic since $P$ is harmonic on each side and $U$ is subharmonic. On the real segment $|u|\le 2L$ the inequalities (7) give

~~~math
                 0\le V(u)\ll_L \sigma+r+(\lambda-\sigma)_+ +E/\delta\ll_L Q.     \tag{10}
~~~

We first get a weighted area estimate from the values in (10). For each $0<a\le 2L$, comparison in the right half of the disk of radius $a$ gives

~~~math
     \int_{-\pi/2}^{\pi/2}\cos\theta\, V(a e^{\mathrm i\theta})\,d\theta
                              \ll V(a/2).                             \tag{11}
~~~

Indeed, prescribe the values of $\min(V,N)$ on the right semicircle and zero on the diameter. One may first multiply the circular data by continuous cutoffs vanishing near both endpoints and increasing to one on the open arc. The harmonic extension, obtained by odd reflection of the data in the imaginary axis and the disk Poisson formula, is bounded above by $V$ by the minimum principle. At $a/2$ its kernel on the right arc with respect to $d\theta/(2\pi)$ is

~~~math
      \frac{3/4}{5/4-\cos\theta}
        -\frac{3/4}{5/4+\cos\theta}\gg\cos\theta .
~~~

Let the cutoffs increase to one and $N$ increase to infinity. This proves (11), including circles meeting zeros. Reflect for the other half. Integrating in $a$ with weight $a^2$ now gives

~~~math
                \int_{|w|\le 2L}|u|V(w)\,du\,dv\ll_L Q.             \tag{12}
~~~

To remove $|u|$, use the distributional identity

~~~math
          \Delta V=2e^{\sigma/2}\,dv|_{u=0}-2\pi\nu_\delta .          \tag{13}
~~~

This follows locally by factoring out each zero, since $\Delta\ln|w|=2\pi\delta_0$. Choose a smooth radial $\eta\ge0$ supported inside $|w|<2L$, equal to one for $|w|\le L$. The test function $u^2\eta$ vanishes on the axis. Also $\partial_u\eta=O_L(|u|)$, so

~~~math
  0\ge -2\pi\int u^2\eta\,d\nu_\delta
      =\int V\Delta(u^2\eta)\,du\,dv
      =2\int V\eta\,du\,dv+O_L(Q)
~~~

by (12). This proves $\int_{|w|\le L}V\ll_L Q$, and also

~~~math
                    \int_{|w|\le L} u^2\,d\nu_\delta\ll_L Q .         \tag{14}
~~~

Replacing $P$ by $2u_+$ costs $O_L(\sigma)=O_L(Q)$ in area, proving (9).

For any twice continuously differentiable $\varphi$ compactly supported inside $|w|<L$, taking distributional Laplacians in (9) gives

~~~math
   \left|\int\varphi\,d\nu_\delta
          -\frac1\pi\int_{\mathbb R}\varphi(\mathrm i v)\,dv\right|
                    \ll_L Q\|\Delta\varphi\|_\infty .                \tag{15}
~~~

Sandwich the indicator of the closed unit disk between smooth radial cutoffs with transition widths $\tau$ just inside and just outside the circle. Their Laplacians are $O(\tau^{-2})$ and their integrals on the axis differ by $O(\tau)$. Taking $L=2$ and $\tau=Q^{1/3}$ proves the count in (4). Thus as $Q,\delta\to0$ the normalized zero measures converge locally to arclength divided by $\pi$ on the imaginary axis in these coordinates. The count, or the same cutoff bound on any fixed disk, supplies the uniform local mass bound to pass to continuous compactly supported tests.

## Lower bounds on the disjoint-return correction

Let $\mathcal Z$ be the zero set of $G$ and set

~~~math
   K_{k,s}=\sup_{|t/t_*-1|\le1/2,\ t\in\mathbb R}
       \left(\frac{s\,t_*^{k-1}\kappa_k(t)}m\right)_+ .
~~~

For either sign allowed in (8), and $r$ sufficiently small depending on $k$, we have

~~~math
  \boxed{\displaystyle
       E_\sigma\gg_k(1+K_{k,s})^{-1/(k-1)},\qquad
       E_\sigma\gg \min\left(1,\frac{\mathop{\mathrm{dist}}(t_*,\mathcal Z)}{t_*}\right).
  }                                                                   \tag{16}
~~~

Indeed $E>0$ since $R(z)>1$ at $z>0$ for $m\ge2$ by the two different constant lists of length $p$ using indices zero and one. For small $E$, take $\delta=C_k E$ in (8) and $\delta=C E$ in (4), with the constants sufficiently large. The count in (4) is strictly positive there. Larger $E$ is immediate in (16) after decreasing the implicit constants. More generally, for $r$ sufficiently small and $0<\delta<c$ for a sufficiently small absolute $c$, fewer than $q\delta/\pi$ zeros in the disk in (4) imply $E_\sigma\gg\delta$.

At $\sigma_B$ these are lower bounds on $\ln R(z_{\sigma_B})/q$ itself. At $\lambda$ on retained inputs they apply to $\ln R(z_\lambda)/q$ up to an additive $O_B(r^B)$. Thus any uniform upper bound for even one $K_{k,s}$ at either center on the retained inputs with small $r$ would suffice for the [positive correction criterion](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#why-the-size-of-the-correction-matters), using $E_{\sigma_B}\ll E_\lambda$. A fixed relative disk with the stated deficit in the number of zeros would also suffice. Whether any of these bounds holds uniformly is open.
