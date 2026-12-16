# The exact ordinary binary support as a cusp value

Let $p$ be an odd prime and $a=(1,x,\ldots,x^{m-1})$ in $\mathbb F_p^m$, with $m\ge1$. Let $Y_m$ count its distinct ordinary binary subset sums. There is an explicit weight-zero modular function $B$ on $X_0(16p^2)$ with rational Fourier expansion such that

~~~math
                         B(\infty)=Y_m,\qquad B(0)=p.                       \tag{1}
~~~

The value at infinity includes each occupied endpoint exactly once, regardless of its multiplicity. One interior imaginary quadratic value of $B$ also recovers the integer $Y_m$ by rounding. At the natural width $m=\lceil\log_2 p\rceil$ the sufficient height is $(\ln p)/\pi+O(1)$, and this height is necessary up to an additive constant for uniform exact rounding by this particular function on the branch $\operatorname{Im}z\ge1$.

## The modular function

Write $q=e^{2\pi iz}$, $j=q^{-1}+744+\cdots$ for the classical modular invariant, and put

~~~math
 T_s(z)=
 \frac{\sum_{v\in(2\mathbb Z+1)^m,\ a\cdot v=s\bmod p} q^{\|v\|^2}}
      {\big(\sum_{v\in2\mathbb Z+1}q^{v^2}\big)^m},\qquad
 B(z)=\sum_{s\in\mathbb F_p}\frac{j(z)T_s(z)}{1+j(z)T_s(z)}.
~~~

The associated product $A(z)=\prod_s(1+j(z)T_s(z))$ is holomorphic in the upper half-plane. The denominator of each $T_s$ has no upper half-plane zeros by the Jacobi product for the second theta function. The rational function defining $B$ has no poles on the positive imaginary axis. [Jacobi product](https://dlmf.nist.gov/20.5.E2)

For the level assertion, if $m$ is odd multiply numerator and denominator of $T_s$ by one unrestricted odd-coordinate series. The resulting even rank is $k$. All numerator and denominator theta series are sums of coset theta components for $L=2p\mathbb Z^k$, quadratic form $Q(v)=\|v\|^2$ and even Gram matrix $8p^2 I_k$. The lattice level is $16p^2$. Each component used has an integer-vector representative, hence integral $Q$-value. On $\Gamma_0(16p^2)$ the Weil action on these components has a common scalar and multiplies their labels by a unit modulo $2p$. Indeed the label-dependent phase in the transformation formula is one for integral $Q$. The unit preserves odd coordinates and permutes syndromes by scalar multiplication. Thus both symmetric expressions $A,B$ descend as weight-zero functions to the stated curve. Their expansions at infinity have rational coefficients. [Weil action, Scheithauer, Proposition 4.5](https://www2.mathematik.tu-darmstadt.de/~scheithauer/papers/weil.pdf#page=14)

Let $c_s$ count sign words with endpoint $s$. The correspondence $v=2u-1$ is an affine bijection on endpoint labels, so precisely $Y_m$ of the $c_s$ are positive. Changing one coordinate of minimum absolute value from $1$ to $3$ costs eight units of squared length. Thus

~~~math
                         T_s(z)=2^{-m}c_s+O_{p,m}(q^8).
~~~

If $c_s>0$, the $s$-factor in $A$ has a simple pole and its summand in $B$ tends to one. If $c_s=0$, the factor tends to one and the summand vanishes. This proves $B(\infty)=Y_m$ and $-\operatorname{ord}_\infty A=Y_m$. In fact, with $u=1/j(z)$ the first six further Taylor coefficients record inverse multiplicities,

~~~math
 B(z)=Y_m+\sum_{k=1}^6(-u)^k
                  \sum_{s:c_s>0}(2^m/c_s)^k+O_{p,m}(u^7).              \tag{2}
~~~

At the other cusp, as $z=iy\to0$, the Gaussian weights on each residue class modulo $2p$ are asymptotically equal by Poisson summation in one dimension. The odd residues map bijectively onto $\mathbb F_p$. Since the first entry of $a$ is one, the linear map onto the syndrome is surjective. Thus $T_s(iy)\to1/p$ for all $s$. As $j(iy)=j(i/y)\to\infty$, this proves $B(0)=p$ and $A(iy)/j(iy)^p\to p^{-p}$.

## Exact rounding at one quadratic argument

Set

~~~math
 h=\max\left(2,\left\lceil
       \frac{\ln(16p)+m\ln2}{2\pi}\right\rceil\right).
~~~

Then $|B(ih)-Y_m|<1/4$. In particular $Y_m$ is the nearest integer to a single real algebraic number. Rational modular functions on $X_0(16p^2)$ are defined over $\mathbb Q$ when their Fourier expansions at infinity are rational. At a quadratic argument the elliptic curve and its level structure are defined over $\overline{\mathbb Q}$, and the value is finite here. [CM algebraicity and modular functions](https://www.jmilne.org/math/CourseNotes/MF.pdf)

Indeed $q=e^{-2\pi h}\le1/(16p2^m)$ and $q<10^{-4}$. Write $J=j(ih)$. On this range $q^{-1}\le J\le2q^{-1}$. For the upper bound use $j=E_4^3/\Delta$, $E_4\le1+240q/(1-16q)$ by $\sigma_3(k)\le k^4\le16^{k-1}$, and $\Delta/q\ge\exp(-24q/(1-q)^2)$ from the product. The lower bound follows from $E_4\ge1$ and $\Delta\le q$.

Under the normalized product measure on odd vectors, let $e$ be the probability of missing the minimum shell. The one-coordinate weight outside that shell, divided by the minimum-shell weight, is $\sum_{l\ge1}q^{4l(l+1)}\le q^8/(1-q^8)$, so $e\le2m q^8<1/2$. Each occupied residue has $T_s(ih)\ge(1-e)2^{-m}$, and the sum of the $T_s(ih)$ over all empty residues is at most $e$. The total deficit from replacing the occupied summands by one is at most $p2^m q/(1-e)<1/8$. The total contribution from the empty residues is at most $Je\le4m q^7<1/8$. This proves the rounding bound.

For sharpness take $x=2$, $m=\lceil\log_2p\rceil$. The ordinary binary words span every residue. Concavity of $t\mapsto Jt/(1+Jt)$ and $\sum_sT_s(iy)=1$ give

~~~math
                      p-B(iy)\ge\frac{p^2}{p+j(iy)}.
~~~

Consequently any successful nearest-integer reading on this input requires $j(iy)\ge2p^2-p$. On the branch $y\ge1$ this forces $y\ge(\ln p)/\pi+O(1)$ as $p\to\infty$. The order of $2$ modulo $p$ is at least $m$, since $p$ divides $2^{\operatorname{ord}_p 2}-1$.

## The elliptic point and the ordinary collision exponent

At the fixed elliptic point $\rho=(-1+i\sqrt3)/2$ the same $B$ has a second local measurement. The modular function $V=(j-B)/j^2$ is regular there and

~~~math
                        V(\rho)=\sum_s T_s(\rho)^2.                      \tag{3}
~~~

Indeed $\sum_sT_s=1$ gives $V=\sum_s T_s^2/(1+jT_s)$, and $j(\rho)=0$. The value in (3) is real and positive. Every odd vector has squared length congruent to $m$ modulo eight, so the phase $(-1)^{\|v\|^2}$ in the nome at $\rho$ cancels in each ratio. The resulting $T_s(\rho)$ are the endpoint probabilities for odd Gaussian digits at the positive parameter $t=\pi\sqrt3$. Consequently $j-B$ vanishes to exactly order six in the upper-half-plane variable at $\rho$.

Let $C_m$ be the collision probability of two ordinary fair binary words. The one-digit Jacobi product bound gives

~~~math
 C_m^{1+\lambda}\le V(\rho)\le C_m,\qquad
 \lambda=2\sum_{r\ge1}\operatorname{sech}^2(4\pi\sqrt3\,r)
           \le\frac{8}{e^{8\pi\sqrt3}-1}.                              \tag{4}
~~~

Here (3) is exactly the normalized collision series of the two independent endpoint laws. In particular $Y_m\ge V(\rho)^{-1/(1+\lambda)}$. A power saving for this algebraic value along every eligible mark would suffice. The cusp value in (1) and the Taylor coefficient in (3) belong to the same modular function. [Binary and Gaussian collision comparison, equation (2)](../2026-12-15/comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md#jacobis-product-at-a-positive-nome)

## Consequence for the growth threshold

For $0<\delta<1$, the first width reaching $p^\delta$ is exactly the first $m$ with $B_{p,x,m}(\infty)\ge\lceil p^\delta\rceil$. The interior test gives the same result by nearest-integer rounding. Previous theta constructions used one first-shell coefficient for pairs of colliding words and compared it with the Eisenstein contribution. Formula (1) returns the ordinary support itself at weight zero. The level grows with $p$, and its value $p$ at the opposite cusp holds for every input. A uniform lower bound on the cusp value at infinity along every eligible progression still requires an arithmetic estimate. These identities alone give neither the positive uniform exponent nor the status of the first drop of the dyadic Graeffe minimum. [Earlier collision coefficient](../2026-12-15/the-first-coefficient-of-a-modular-form-for-cyclic-subset-collisions.md) · [Dyadic minimum and persistence](../2026-12-15/a-theta-lift-of-the-first-dyadic-drop-and-its-modular-weight.md)

At **every** odd prime one can locate this actual cusp threshold to two consecutive widths for almost all multipliers. Write $K=p^\delta$ and $b=\lceil\log_2 K\rceil$. Except at most $2bK$ choices of $x\in\mathbb F_p^\times$, the first width with $B_{p,x,m}(\infty)\ge K$ is $b$ or $b+1$. For $0<\delta<\ln2/\ln3$ it is exactly $b$ outside $O_\delta((\ln p)p^{\delta\log_2 3})$ choices, even when $K$ is arbitrarily close to $2^b$.

Indeed all marks have $Y_m\le2^m$. Write $C_m(x)$ for the fair collision probability. Two independent words have identical coefficient vectors with probability $2^{-m}$. Otherwise their difference is a nonzero polynomial modulo $p$ of degree at most $m-1$. Summing its scalar roots gives
~~~math
 \sum_{x\ne0}(C_m(x)-2^{-m})\le(m-1)(1-2^{-m}).
~~~
Each $x$ with $Y_m(x)<K$ contributes more than $1/K-2^{-m}$ by Cauchy–Schwarz. Taking $m=b+1$ gives the first bound. At $m=b$ a single collision requires one of fewer than $3^b$ nonzero signed difference polynomials to vanish. Their combined root count is at most $(b-1)3^b$, giving the second bound. These estimates control the cusp values at the shortest possible binary widths. They allow exceptional multipliers at each prime.
