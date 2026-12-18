# Three binary Fourier counts and the measure of a Salem unit

Let $\lambda\in(1,2)$ be a Salem number of degree $d$, put $w=\tanh(\ln\lambda)$, and take any root $x$ of its minimal polynomial modulo $p$. At $n=\lceil\log_2p\rceil$ write $N(t)$ for the number of frequencies $h\in\mathbb F_p$ for which the Fourier amplitude of the ordinary binary sum of $1,x,\ldots,x^{n-1}$ is at least $e^{-t}$. The frequency zero is included. Define, using only these finite counts,
~~~math
 D_p(L)=2+2\log_2\frac{N(L/2)}{N(L/4)},\qquad
 Q_p(L)=\frac{4D_p(L)}{L}\ln\frac{N(L/2)^2}{N(L)N(L/4)}.
~~~

There are absolute positive constants $c,C$ such that, throughout $0<wL\le c$ with $L$ fixed for each source,
~~~math
            \left|\lim_{p\to\infty}Q_p(L)-w\right|
                 \le C\,\frac{w^2 L}{d+2}.                          \tag{1}
~~~
The limit is over reducing primes and is uniform in the choice of root for that fixed $\lambda$. The cutoff and constants in the inequality are independent of the degree. Neither the degree nor the leading exponential count at the prime is required as an input. In particular any fixed sufficiently small positive $L$ works simultaneously for the statement about the limits at all Salem numbers below two.

Previously, a shrinking shell determined the degree, while the absolute count at a fixed cutoff determined the exponential scale. Here a relative count at three fixed cutoffs retains the measure after the leading exponential and polynomial factors both cancel. A positive lower bound for the limiting statistic over Salem numbers would give a Salem gap. Existence of that uniform lower bound remains open. [Previous shrinking-shell estimate](../2026-12-12/counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md#a-shrinking-annulus-with-an-asymptotic-constant)

## The limiting volume at a fixed loss

Let $\phi(t)=-\ln\cos(\pi t)$ on $|t|<1/2$, and put $\phi(t)=+\infty$ otherwise. Define
~~~math
 E_\lambda(a)=\sum_{j\ge0}\phi(a\lambda^{-j}).
~~~
For $`0<L<L_*(\lambda)=\pi^2/(8(\lambda^2-1))`$, define $V(L)$ to be ordinary real volume in $\mathbb R^2\times\mathbb C^{(d-2)/2}$ of the set
~~~math
         E_\lambda(a)+E_\lambda(b)+\pi^2\sum_i |z_i|^2\le L .        \tag{2}
~~~
Then
~~~math
   N(L)\sim C_P\,p\,\lambda^{-(n-1)} n^{-(d-2)/2} V(L),
                                                                    \tag{3}
~~~
where $C_P>0$ is independent of $L$. This also identifies the largest possible first-site loss at one fixed cutoff. Its limit is $\phi(a_L)$ for the unique positive $a_L$ with $E_\lambda(a_L)=L$. At fixed $L$ in the common range this is strictly increasing in $\lambda$, since each term at $j>0$ decreases strictly with $\lambda$ for a fixed positive $a<1/2$. A lower bound on the first-site loss supplies a finite-prime exponential subset-sum bound by the first-bit inequality. [Degree-independent unwrapping and the finite-prime bound](a-degree-independent-loss-before-binary-fourier-phases-can-wrap.md#a-single-finite-field-frequency-and-ordinary-growth)

Indeed, below $`L_*(\lambda)`$ all centered readings of an admissible frequency obey the real recurrence once the word is sufficiently long. These readings take the form
~~~math
 a\lambda^{-j}+b\lambda^{-(n-1-j)}
   +n^{-1/2}\sum_i(z_i\zeta_i^j+\overline{z_i\zeta_i^j}),
~~~
where one $\zeta_i$ is chosen from each neutral conjugate pair. For the integral order $O=\mathbb Z[\lambda]$ and the ideal $I=\ker(O\to\mathbb F_p)$, the unscaled coefficients are the embeddings of an element of the trace dual $I^\vee$. In fact the first $d$ rational readings specify a unique trace functional, and the congruences on the power basis give membership in the dual. The forward implication uses the centered real recurrence. Conversely a lattice point whose real readings have principal loss at most $L$ yields such a frequency. Distinct points with all readings in the centered interval give distinct frequencies by the first $d$ readings. The scaling of the expanding coefficient by $\lambda^{n-1}$ and of the neutral coefficients by $\sqrt n$ gives covolume $C_P^{-1}\lambda^{n-1}n^{(d-2)/2}/p$. The norm bound and Minkowski's second theorem give a covering radius tending to zero as in the linked proof. Every admissible point lies in a fixed compact box. Invert the Vandermonde on consecutive blocks of $d$ readings and sum their squared bounds, using $\sum_j v_j^2\le2L/\pi^2$. For each mode this bounds its squared coefficient times the sum of its squared powers through $n-d$, comparable to the sum through $n-1$ for fixed $P$.

On every fixed compact box replace each one-site potential by $\min(\phi,L+1)$, a bounded Lipschitz function on the whole real line. Its sums have the same sublevel set at $L$. On a fixed number $J$ of sites at each end the sums converge uniformly to the corresponding two truncated end sums in (2). In the middle, removing the two real modes costs $O_{P,L}(\lambda^{-J})$ uniformly on the box by the geometric tail bound. For the neutral modes alone the Taylor error after the quadratic term is $O(1/n)$ on the whole word. Their mean-square calculation gives the term $\pi^2\sum |z_i|^2$, by averaging powers of distinct circle conjugates and counting the conjugate pairs. Let $J$ grow. This proves uniform convergence for the truncated sums on the box. The limiting sublevel set lies in a compact box as well, and its boundary at $L$ has measure zero by integrating first in the $d-2$ neutral variables. Lattice cell volumes now give (3). The maximum first-site loss follows from the same argument, approximating $a_L$ from inside the budget and setting the other coordinates to zero.

## The first correction after the degree cancels

Put $r=\lambda^{-2}$ and use the real variable $x=\pi a/\sqrt{2(1-r)}$ for the first end, with the same normalization for the other end. Throughout $wL\le c$ with $c$ sufficiently small and $E_\lambda(a)\le L$, $x^2\le L$. Also $`wL_*(\lambda)=\pi^2/(8(\lambda^2+1))>\pi^2/40`$, so (3) applies. Since $1-r=(1+r)w$, every individual angle in the defining sum is small. The Taylor series of $-\ln\cos v$ gives in the rescaled variable
~~~math
 E_\lambda(a)=x^2+\frac{w}{3}x^4+O(w^2 x^6).
~~~
The derivative of the remainder with respect to $x$ is $O(w^2|x|^5)$. Indeed the sums of the fourth and sixth powers of the angles are $4w x^4$ and $8(1-r)^3x^6/(1-r^3)$ respectively. The differentiated Taylor bounds follow by the same geometric series on a fixed compact subinterval of $(-\pi/2,\pi/2)$. For $0<v\le L$ the length density in $x$ at loss $v$ is therefore
~~~math
 v^{-1/2}\big(1-wv/2+O(w^2 v^2)\big).
~~~
To see the coefficient, the positive inverse is $\sqrt v(1-wv/6+O(w^2v^2))$, and the density equals two divided by the derivative of the potential at this inverse.

Use this density for the two real variables and integrate over the remaining neutral ball. Without the correction factors the measure in the two losses $s,t$ is proportional to $s^{-1/2}t^{-1/2}(L-s-t)^{(d-2)/2}$ on $s,t\ge0,\ s+t\le L$. Its normalized expectation of $s+t$ is $2L/(d+2)$, and that of $(s+t)^2$ is $8L^2/((d+2)(d+4))$, by beta integration. Multiplying the two correction factors and taking this expectation gives, for a constant $C_{d,\lambda}>0$ independent of $L$,
~~~math
 V(L)=C_{d,\lambda}L^{d/2}
       \left(1-\frac{wL}{d+2}
                +O\left(\frac{w^2L^2}{(d+2)^2}\right)\right).
~~~
All remainder constants here are absolute. Using (3), the limiting logarithm of $N(L/2)^2/(N(L)N(L/4))$ is $wL/(4(d+2))+O(w^2L^2/(d+2)^2)$. The limiting value of $D_p(L)$ is $d+2+O(wL/(d+2))$. This proves (1).
