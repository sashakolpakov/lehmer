# The generating function of extra ordinary words at one multiplier

For a prime $p$, $x\ne0$ in $\mathbb F_p$ and $n=\lceil\log_2p\rceil$, let $W$ be the sum of a fair subset of $1,x,\ldots,x^{n-1}$. Use independent copies to define
~~~math
 q_{n,R}(x)=\Pr(W_1+\cdots+W_R=W'_1+\cdots+W'_R),\qquad
 D_{n,R}(x)=\frac1n\ln\frac{q_{n,R}(x)}{q_{n,R+1}(x)} .
~~~
Here $R=0,1,\ldots$ and $q_{n,0}=1$. Every gain is measured at the **same** multiplier. Writing $Y_n(x)$ for the number of distinct subset sums, we have
~~~math
      \frac{\ln Y_n(x)}n\ge D_{n,0}(x)\ge D_{n,1}(x)\ge\cdots\ge0.         \tag{1}
~~~
Indeed $q_{n,R}$ is the $`R`$th moment of $|\widehat{\mathcal L(W)}|^2$ over uniform frequencies. Use Cauchy–Schwarz for the first inequality and log convexity for the rest.

Fix a monic irreducible integer polynomial $P$ of a nontorsion algebraic unit, with $0<H=\ln M(P)<\ln2$. Consider all primes with a reducing root $P(x)=0$. For each fixed $R$, the limit $D_R=\lim_{p\to\infty}D_{n,R}(x)$ exists along these primes, independently of which root is used. Form
~~~math
                         F_P(z)=\sum_{R\ge0} D_R z^R .
~~~
The following assertions also hold at arbitrary $H>0$ if we use words evaluated at a complex root of $P$ instead of reductions.

* $F_P(1)=H$. The radius is finite and greater than one if no root of $P$ is on the unit circle. If even one root is on the unit circle, $F_P$ is entire.
* Suppose exactly **one conjugate pair** is on the unit circle. We impose no bound on the number of other roots. Then $F_P$ is transcendental entire. With $\beta=\ln 3/\ln(3/2)$, for constants depending on $P$ we have
~~~math
           D_R\ge \exp(-C_P R^\beta)\quad(R\ge1),\qquad
           \ln F_P(e^t)\ge c_P t^{\ln3/\ln2}\quad(t\gg_P 1).            \tag{2}
~~~
* The first estimate in (2) holds also for $D_{n,R}(x)$ whenever $n\ge\exp(C'_P R^\beta)$, increasing constants as needed. In particular, adding **one** word reduces the collision probability by a factor exponential in $n$ for every fixed $R$, and (1) gives a lower bound for ordinary subset sums. The same conclusions hold under the simultaneous approximation condition below, with the indicated change of exponents.

These are results about the rates at an individual polynomial. A common positive lower bound for $D_0$ as $P$ varies is still needed. In particular the single-pair result does not cover Salem numbers of degree six or higher. The proof of strict growth adapts the reciprocal reflection and Fourier entropy argument of [Cheng, Fang, Ma and Zhang, Sections 4–6](https://arxiv.org/pdf/2610.12072#page=14). We use the full space of expanding conjugates, record return times, and an entropy estimate uniform in the number of words.

## Identifying the coefficients

Let $\alpha$ be a root and use the same definitions over $\mathbb Z[\alpha]$. Put
~~~math
        E_{n,R}=-\ln q_{n,R}(\alpha),\qquad
        \lambda_R=\lim_{n\to\infty} E_{n,R}/n=\inf_n E_{n,R}/n .
~~~
The limit follows by concatenation. If $P(x)=0$ and $(nR)^d e^{(n-1)H}<p$, with $d=\deg P$ and $R\ge1$, every equality lifts. Otherwise the nonzero integer norm of the native difference would be divisible by $p$, while evaluation on the conjugates bounds it by the left side. Thus $D_R=\lambda_{R+1}-\lambda_R$. The primes exist by the prime ideal theorem, and all their roots have order at least $n$ eventually by the same argument applied to $\alpha^i-1$, $1\le i<n$.

The number of outputs for $R$ words is at most $(1+2nR)^d e^{nH}$. Scale each embedding at $z$ by $\max(1,|z|)^{-(n-1)}$. The scaled outputs have coordinate moduli at most $nR$ and distinct ones have maximum distance at least $e^{-(n-1)H/d}$ by the norm. Pack disjoint balls in the maximum norm. In the other direction the [Gaussian estimate with one strip](the-ordinary-support-rate-on-large-families-of-subsets.md#collision-of-sums-of-several-independent-ordinary-words) gives
~~~math
 \frac{E_{n,R}}n\ge H-\ln
     \frac{\sum_{a\in\mathbb Z}e^{-\pi^2 R e^{-2H}a^2}}
          {\sum_{a\in\mathbb Z}e^{-\pi^2 R a^2}}
       \ge H-\frac{2}{\exp(\pi^2 R e^{-2H})-1}.                         \tag{3}
~~~
Together these show $\lambda_R\uparrow H$ with exponentially small error. Telescoping proves $F_P(1)=H$. Write $\delta_R=H-\lambda_R=\sum_{r\ge R}D_r$.

For a polynomial with no unit-circle root the [separated translates construction (3)](../2026-12-12/how-the-deficit-in-ordinary-collision-growth-forces-bulk-fourier-energy.md#strict-deficit-at-a-fixed-unit-with-no-neutral-conjugate) gives
~~~math
                    \delta_R\ge K^{-1}\ln(1+e^{-B R})
~~~
with $K,B>0$ depending on $P$. Indeed raising the Fourier product there to power $R$ multiplies its negative logarithm by $R$, leaving the separated sets and volumes unchanged. An entire $F_P$ would have $\delta_R\le z^{-R} F_P(z)$ at every real $z>1$, which contradicts this estimate for $z>e^B$.

## Why a unit-circle root gives an entire series

Here is the argument directly for the ordinary collision integrand. It uses the [carry estimate at small action](../../research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#the-first-order-term-at-the-endpoint). Write $P(T)=\sum_{l=0}^d p_lT^l$. Choose a uniform character of the additive group $\mathbb Z[\alpha]$. Denote its centered phases on $\alpha^i$ by $t_i\in[-1/2,1/2)$, so $b_i=\sum_l p_l t_{i+l}$ are integers in a fixed finite alphabet. Let $V(t)=-\ln|\cos\pi t|$, with value $+\infty$ at half-integers. Then
~~~math
               q_{n,R}(\alpha)=\int e^{-2R\sum_{i=0}^{n-1}V(t_i)}\,dm
~~~
by Fourier inversion with Haar probability $m$.

For any $A>0$ there is $L\ge d$ such that $b_i\ne0$ forces $\sum_{j=i-L}^{i+L}2V(t_j)>A$. Otherwise a diagonal limit about a fixed nonzero carry gives a bilateral sequence with finite action, hence in $\ell^2$ because $V(t)\gg t^2$ on the centered interval. Its carries are integral and square summable, hence finitely supported. In the Fourier representation with forward shift acting as $T$, the transform of the phases is $B(T)/P(T)$ for an integral Laurent polynomial $B$. Square integrability forces $B$ to vanish at a unit-circle root of $P$. By irreducibility and monicity $B/P$ is an integral Laurent polynomial. Its centered integer coefficients are zero, contradicting the nonzero carry.

Each fixed carry string $b_0,\ldots,b_{n-d-1}$ has mass at most $C_P e^{-nH}$. Indeed differences of two phase lists in that string are real solutions of the homogeneous recurrence, of the form $\sum_z c_z z^i$ over the roots. Applying the fixed Vandermonde inverse at the first and last $d$ sites gives $|c_z|\ll_P\min(1,|z|^{-(n-d)})$. The first $d$ phases are uniform on the centered cube, and the change to coefficients has fixed Jacobian in real coordinates. This proves the volume estimate.

Select a maximal set of nonzero carries at distances greater than $2L$ from one another, using only centers whose $L$-windows lie in the word. With $k$ centers, the integrand is at most $e^{-RAk}$. All nonzero carries are within $2L$ of the centers or in the boundary strips. Thus the number of possible strings is at most $\binom nk C_{P,A}^{k+1}$. Summing and taking the rate gives
~~~math
                0\le D_R\le\delta_R\le\ln(1+C_{P,A}e^{-RA}) .
~~~
Since $A$ is arbitrary, this proves entireness. It leaves open whether the series terminates. By (1), termination is equivalent to $\lambda_R=H$ for some finite $R$.

## A sufficient condition for strict gain at every repetition

Let $U$ be the set of unit-circle roots, $s=|U|>0$, and $Z$ the set of expanding roots. Suppose that for every sufficiently large integer $N$,
~~~math
       \min_{1\le q\le N}\max_{z\in U}|1-z^q|\le C N^{-\nu},
                       \qquad 1/2<\nu\le1 .                              \tag{4}
~~~
We will prove (2) and its finite version with
~~~math
          b=1+2\nu,\qquad \gamma=\frac{\ln2}{\ln b}<1,\qquad
          \beta=\frac1{1-\gamma}
~~~
and $1/\gamma$ in place of $\ln3/\ln2$. Constants may depend on the data in (4). For a single pair $(\zeta,\bar\zeta)$, partitioning the circle into $N$ equal arcs and using $1,\zeta,\ldots,\zeta^N$ gives (4) with $\nu=1$. The same is true if some common positive power of every $z\in U$ belongs to the cyclic group generated by a single rotation. With two unrelated angles the ordinary simultaneous pigeonhole estimate gives just $1/2$.

### Short intervals of small total Fourier cost

The polynomial is reciprocal since a unit-circle root and its inverse are conjugate. For distinct positive integers $L$ in a finite list define
~~~math
 K(T)=\prod_L(1-T^{-L}),\qquad S=\sum_L L,\qquad
 u_i=\sum_{z\in Z}K(z)z^i,\qquad \Delta=s\max_{z\in U}|K(z)|.
~~~
Write $\sigma$ for $(-1)$ to the number of factors. Since $K(T^{-1})=\sigma T^S K(T)$, taking the trace gives
~~~math
                 u_i+\sigma u_{S-i}+\sum_{z\in U}K(z)z^i\in\mathbb Z.   \tag{5}
~~~
The $u_i$ are real algebraic integers, so none is a nonintegral half-integer. Uniformly over all lists and all $z\in Z$,
~~~math
                0\lt c_P\le |K(z)|\le C_P .
~~~
This follows by bounding the products by the two convergent products of $1\pm |z|^{-l}$ over all $l\ge1$. Consequently $|u_i|\le C e^{\kappa i}$ for $i\le0$, with $\kappa=\min_{z\in Z}\ln|z|>0$. Write $`\|t\|`$ for distance to the nearest integer. For $i\ge S$, (5) gives $`\|u_i\|\le \Delta+C e^{-\kappa(i-S)}`$.

We will choose a list for each $n\ge2$ so that **every** interval $I$ of $n$ consecutive integers satisfies
~~~math
                    \sum_{i\in I}V(u_i)\le C_P(\ln(2n))^\gamma .         \tag{6}
~~~
To see how to extend a list, take a fixed positive integer $B$ with $C e^{-\kappa B}<1/100$ and let the central interval be $[-B,S+B]$, of length $\ell=S+2B+1$. Suppose $\Delta<1/100$ and the minimum distance to $1/2+\mathbb Z$ on this interval is at least $\theta$, where $0<\theta\le1/10$. Append $L>2\ell$, using a plus superscript for new quantities. Thus $u_i^+=u_i-u_{i-L}$. Put $\rho=C e^{-\kappa(L-\ell)}$.

On the old interval the perturbation is at most $\rho$. On its translate by $L$, reflection about $(S+L)/2$ and (5) for the new list compare $u_i^+$, up to sign and an integer, with the reflected old value to within $\rho+\Delta^+$. Between the intervals,
~~~math
           \|u_i^+\|\le \Delta+C e^{-\kappa(i-S)}+C e^{-\kappa(L-i)}
                     <3/100 .
~~~
There $`V(u_i^+)\ll\|u_i^+\|^2`$ and the total cost is $O_P(1+L\Delta^2)$. In particular the new distance is at least $\theta-\rho-\Delta^+$. If all working distances are bounded below by a fixed $`\theta_*>0`$ and each perturbation is less than $`\theta_*/2`$, then the derivative bound for $V$ away from its singularities gives, for the central costs $E$,
~~~math
          E^+\le 2E+C_{P,\theta_*}
              \big(1+L\Delta^2+\ell(\rho+\Delta^+)\big).                \tag{7}
~~~

### Choosing the shifts at successive records

Write $a(q)=\max_{z\in U}|1-z^q|$ and let $q(N)$ be the first minimizer through $N$. These minimizers tend to infinity by (4) since no root is torsion. Start with one factor chosen by (4) so that the initial amplitude is below $1/100$. Its finite central interval has a positive distance $\theta$ as above. Append $L_0=q(N_0)$ for a sufficiently large $N_0$. The perturbation bound tends to zero because $\Delta_0\le\Delta a(L_0)$. Thus the new central distance is at least $\theta/2$, while both $L_0$ and $x_0=\ln(1/\Delta_0)$ can be made arbitrarily large. The initial cost $E_0$ need only be finite. We can ensure $\ell_0<2L_0$.

For $k\ge1$ put
~~~math
 m_k=4^k,\qquad N_k=\lfloor\Delta_{k-1}^{-2}/m_k\rfloor,\qquad
 q_k=q(N_k),\qquad L_k=m_k q_k ,
~~~
and take $q_0=L_0$, $m_0=1$. Since $a(mq)\le ma(q)$, (4) gives
~~~math
          \Delta_k\le C' m_k^{1+\nu}\Delta_{k-1}^{1+2\nu},
          \qquad x_k\ge b x_{k-1}-\ln C'-(1+\nu)k\ln4 .               \tag{8}
~~~
Here $x_k=\ln(1/\Delta_k)$. Taking $x_0$ large enough gives $x_k\ge b^k x_0/2$ by summing the errors after division by $b^k$. This inductively ensures $N_k$ is in the range of (4) and at least half its unrounded value. Since $b>2$, we can also ensure $x_k\ge2x_{k-1}$ at each step.

The choice by records matters for the spacing. The preceding step gave $\Delta_{k-1}\le m_{k-1}a(q_{k-1})$ since its input amplitude was below one, including the step with $L_0$. But
~~~math
          a(q_k)\le C'm_k^\nu\Delta_{k-1}^{2\nu}
                          <\Delta_{k-1}/m_{k-1}
~~~
by the growth just proved and $2\nu>1$. Therefore $q_k>q_{k-1}$, so $L_k>4L_{k-1}>2\ell_{k-1}$ and $\ell_k<2L_k$ by induction. In particular the shifts are distinct.

The total of $\rho_k+\Delta_k$ for $k\ge1$ is less than $\theta/8$ upon choosing $L_0,x_0$ sufficiently large, by $\rho_k\le C e^{-\kappa L_k/2}$ and (8). All distances remain at least $\theta/4$. Also $L_k\Delta_{k-1}^2\le1$, $\ell_{k-1}\Delta_k\le L_k\Delta_{k-1}^2$ and $\ell_{k-1}\rho_k=O_P(1)$. Hence (7) gives $E_k=O_P(2^k)$. Including the tails using (5), the cost on any $n$ sites is $O_P(2^k+n\Delta_k^2)$. Choose the first $k\ge0$ for which $x_k\ge(\ln n)/2$. If $k>0$ then $b^{k-1}x_0/2\le x_{k-1}<(\ln n)/2$, so $2^k\ll_P(\ln(2n))^\gamma$. This proves (6).

## From many Fourier coefficients to entropy

Let $Y$ be the native sum of $R$ independent ordinary words of length $n$. Write $S_{n,R}$ for its Shannon entropy in nats. Use all embeddings. For each root $z$ put
~~~math
                 a_z=\max(1,|z|^n),\qquad v_z=Y(z)/a_z.
~~~
Here $Y(z)$ denotes the conjugate evaluation. Use real coordinates, keeping real and imaginary parts for one representative of each nonreal pair. In these $d$ coordinates $v$ is contained in a box of radius $nR$. For $0\le j<n$ use the real linear forms
~~~math
                   \xi_j(v)=\sum_{z\in Z} K(z)a_z z^{-j}v_z
~~~
with both members of every conjugate pair in the sum. At our random $v$ the phase contributed by the bit at $i$ is $u_{i-j}$. Independence and (6) give
~~~math
       |\mathbb E e^{2\pi i\xi_j(v)}|
               \ge a=\exp\big(-C_P R(\ln(2n))^\gamma\big) .              \tag{9}
~~~
The norms of these forms are comparable to $\rho^{n-j}$ for $\rho=\max_{z\in Z}|z|>1$, uniformly by the bounds on $K(z)$. In particular no cancellation between embeddings can make the norm small.

Add independent uniform box noise $U_0$ of half widths $\epsilon_P/a_z$ on the corresponding real coordinates. The constant can be chosen so that $2\sqrt2\epsilon_P<1$ and $|\xi_j(U_0)|\le1/8$ for every $j$, since only expanding roots occur in the forms. Thus $V_0=v+U_0$ retains the lower bound $a/2$ in (9). The translated boxes for distinct outputs are disjoint. Otherwise the unscaled difference would have modulus at most $2\sqrt2\epsilon_P<1$ at every embedding, contradicting its nonzero integral norm. Their common volume is $(2\epsilon_P)^d e^{-nH}$. Hence the differential entropy satisfies
~~~math
                  h(V_0)=S_{n,R}-nH+d\ln(2\epsilon_P).
~~~

To estimate $h(V_0)$, take a product probability density $g$ of factors
~~~math
                 w\left(\frac{\sin(\pi w t)}{\pi w t}\right)^2
~~~
on the real coordinates, with $w=c_P/(nR)$ small enough that $g\gg_P (nR)^{-d}$ on the support of $V_0$. Its Fourier support is $[-w,w]^d$ by convolution of intervals. Take $j=0,l,2l,\ldots<n$ for a fixed sufficiently large $l=l(P)$. Successive norms decrease by a factor of at least four. The largest term of any nonempty signed sum of these forms exceeds the sum of all the other norms by at least two thirds of its own norm. Decrease $c_P$ if necessary so every such sum lies outside the Fourier support.

Choose phases $\theta_j$ so that $\mathbb E\cos(2\pi\xi_j(V_0)+\theta_j)\ge a/2$. The function
~~~math
              g(t)\prod_j\big(1+(a/4)\cos(2\pi\xi_j(t)+\theta_j)\big)
~~~
is a probability density, since every nonconstant term integrates to zero. Nonnegativity of relative entropy against this density and $\ln(1+y)\ge y-y^2$ for $|y|\le1/2$ give
~~~math
                  h(V_0)\le O_P(\ln(2nR))-\frac{n a^2}{16l}.
~~~
Indeed each selected logarithm has expectation at least $a^2/16$. Collision entropy is bounded by Shannon entropy by Jensen. Consequently
~~~math
 E_{n,R}\le S_{n,R}\le nH+C_P\ln(2nR)
                      -c_P n\exp(-C_P R(\ln(2n))^\gamma).                \tag{10}
~~~

## Quantitative gain at the original multiplier

Put $N=\lceil\exp(K_P R^\beta)\rceil$ with $K_P$ large. Uniformly at $N\le m\le 2N$ the last term of (10) in magnitude exceeds twice the logarithmic error. Indeed $R(\ln(2m))^\gamma\le (2K_P)^\gamma R^\beta$ for large $K_P$ and $\gamma<1$. Thus $S_{m,R}/m\le H-\eta_R$ for $\eta_R=\exp(-C'_P R^\beta)$. Every $n\ge N$ is a sum of such block lengths. Subadditivity of Shannon entropy under block concatenation gives
~~~math
                 E_{n,R}/n\le S_{n,R}/n\le H-\eta_R \qquad(n\ge N).       \tag{11}
~~~
This gives a strict deficit even for the Shannon rate.

Take $J=\lceil C''_P R^\beta\rceil>R$ sufficiently large that (3) gives $E_{n,J}/n\ge H-\eta_R/2$. The finite native increments are nonincreasing by the moment proof of (1). Therefore
~~~math
          \frac{E_{n,R+1}-E_{n,R}}{n}
            \ge \frac{E_{n,J}-E_{n,R}}{n(J-R)}
            \ge \frac{\eta_R}{2(J-R)}\ge e^{-C'''_P R^\beta}.
~~~
For $H<\ln2$ increasing $K_P$ ensures $(nJ)^d e^{(n-1)H}<p$ throughout this range, so the conclusion transfers to every reducing root. Passing to the limit proves the coefficient bound. Taking one term $D_R e^{tR}$ with $R=\lfloor(t/(2C'''_P))^{1/(\beta-1)}\rfloor$ for large $t$ gives $\ln F_P(e^t)\gg_P t^{\beta/(\beta-1)}=t^{1/\gamma}$.

The uniformity issue is visible in (3) and (11). At small $H$ the [optimized strip bound](the-ordinary-support-rate-on-large-families-of-subsets.md#the-constant-and-the-small-measure-error) gives
~~~math
           \sum_{R\ge1}D_R=H-D_0\ll H\exp(-\pi^2/(2\mathrm e H)).
~~~
Thus even the **sum** of the extra gains could be extremely small as $P$ varies. The proof of (11) uses an initial half-integer distance, an expanding spectral radius and a first return time that all depend on $P$. It gives no absolute positive minimum for $D_0$.
