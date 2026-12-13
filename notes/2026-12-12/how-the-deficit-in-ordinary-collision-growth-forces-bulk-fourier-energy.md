# How the deficit in ordinary collision growth forces bulk Fourier energy

Fix a nontorsion algebraic unit $y$ with minimal polynomial $P$ and $0<H=\ln M(y)\le\ln2$. On the character torus of $\mathbb Z[y]$ write $t_i$ for the argument of a character at $y^i$, divided by $2\pi$ and taken modulo one. Set
```math
 Q_n=\prod_{i\lt n}\cos^2(\pi t_i),\qquad
 \rho_n=\int Q_n\,dm,\qquad
 v_\infty=\lim_n -n^{-1}\ln\rho_n,\qquad \Delta=H-v_\infty,
```
where $m$ is Haar probability. Concatenating two native collision pairs proves existence of the limit by subadditivity. Counting ordinary sums in the fixed embedding lattice gives $v_\infty\le H$. Let $\nu_n=Q_n m/\rho_n$ and let $L_n=n^{-1}\sum_{i<n}\sin^2(\pi t_i)$. Then $`L_*=\liminf_n\int L_n\,d\nu_n`$ satisfies, for every $s\ge0$,
```math
  \Delta\le sL_*+
       C H\exp\!\left(-\frac{A(H)(1+s)}{2H}\right),
  \qquad A(H)=\max_{r\ge1,\,r\in\mathbb Z}8rH e^{-2rH}.                \tag{1}
```
In particular $`L_*=0`$ forces the exact equality $v_\infty=H$. When $\Delta>0$, (1) gives the dimension-independent lower bound
```math
             L_*\gg \frac{\Delta}{1+H\ln(2+H/\Delta)}.                 \tag{2}
```
For every fixed $P$ with no root on the unit circle we also have $\Delta>0$, hence strictly positive bulk Fourier energy. The proof below gives a lower bound depending on the polynomial. A lower bound polynomial in $H$ uniformly over all small-measure units remains open. [Upper energy estimate and its role in the finite-field question](how-many-bits-an-ordinary-subset-sum-collision-can-reveal.md#what-the-ordinary-endpoint-law-contributes-to-the-graph-spectrum)

## Adding a Poisson law on the original sites

The exponential $\exp(-s\sin^2(\pi t_i))$ is the characteristic function of the difference of two Poisson variables with equal mean $s/4$, since its exponent is $(s/2)(\cos(2\pi t_i)-1)$. Multiplying the original integrand by all these factors compares two noise levels on precisely the same sites. Jensen and $1-u\le e^{-u}$ give
```math
 \rho_n e^{-ns\int L_n\,d\nu_n}
 \le \int Q_n e^{-ns L_n}\,dm
 \le \int e^{-n(1+s)L_n}\,dm .
```
The limiting rate bound for the last Haar integral is $-H+C H\exp[-A(H)(1+s)/(2H)]$ on the scale $n^{-1}\ln$. The factor two comes from $1-\cos(2\pi t)=2\sin^2(\pi t)$. This is the established Gaussian progression estimate for the exponential moment of the original power characters. Take a subsequence realizing $`L_*`$ to obtain (1). Since $A(H)\ge2\ln2$, choosing $s$ of order $1+H\ln(2+H/\Delta)$ with a sufficiently large absolute constant makes the last term in (1) at most $\Delta/2$, proving (2). [Haar exponential moment estimate, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

For $M(y)<2$ the same lower bounds apply to the actual energies at every sufficiently large reducing prime at $n=\lfloor\log_2 p\rfloor$. Indeed Parseval expresses $`\int\cos(2\pi t_i)\,d\nu_n`$ as the probability that a fair difference equals $y^i$, divided by its zero probability. Every nonzero native difference in these tests, including the one extra power, has absolute norm at most $(2n+1)^{\deg P}M(y)^n<p$. No spurious equality can occur at any of the reducing primes. In particular the normalizers and all $n$ contributions to the energies agree exactly with their native counterparts.

The bound also holds for the finite cyclic word quotient $T_n=\mathbb Z[y]/(y^n-1)$. The periodic and native fair collision exponents have the same limit. A periodic match represents $w(y^n-1)$ with only polynomially many possibilities for $w$ at fixed $y$: the expanding and contracting coordinates are bounded by a polynomial in $n$ after division, and at the neutral places the same is true by Baker's lower bound for $|z^n-1|$. Each native atom of the fair difference has mass at most its zero mass by Fourier inversion of a nonnegative transform. For the pure Poisson integral at fixed parameter $1+s$, the sum of the positive and negative Poisson digit counts over all sites is itself Poisson of mean $(1+s)n/2$. By the exponential Markov bound it exceeds $C_s n$ with probability at most $e^{-2n}$ for sufficiently large fixed $C_s$. On the remaining event the same polynomial count of $w$ applies, and each native Poisson-difference atom is again bounded by its zero mass. Thus its periodic zero probability is at most a polynomial factor times the native value, plus $e^{-2n}$. Since $H\le\ln2$, this preserves the needed exponential upper bound. The preceding Jensen comparison proves (1) and (2) on $T_n$. Cyclic rotation preserves both the Fourier weights and the set of characters, so the mean energy here equals the energy at **each** single indexed site. [Periodic winding count and the neutral-place estimate](how-many-bits-an-ordinary-subset-sum-collision-can-reveal.md#removing-all-exceptions-in-the-cyclic-word-quotient)

### Equality and repeated independent word sums

There is a converse concentration statement after any fixed increase in the Fourier exponent. Put $`W_n(r)=\int Q_n^r\,dm`$ for real $r\ge1$. If $\Delta=0$, then
```math
  \lim_n n^{-1}\ln W_n(r)=-H \quad(r\ge1),\qquad
  \lim_n \frac{\int L_n Q_n^r\,dm}{W_n(r)}=0 \quad(r>1).
```
For an integer $k\ge r$, $W_n(k)$ is the collision probability of the sum of $k$ independent ordinary words. At fixed $k$ its support lies in the same embedding box with the side lengths multiplied by $k$, so it has at most $O_{k,y}(n^d e^{nH})$ points. Cauchy–Schwarz, $W_n(k)\le W_n(r)\le W_n(1)$ and $v_\infty=H$ prove the first limit. For $1\le r_0<r$, convexity of $f_n(r)=n^{-1}\ln W_n(r)$ gives
```math
  0\le\frac{\int L_n Q_n^r\,dm}{W_n(r)}
   \le -f_n'(r)\le\frac{f_n(r_0)-f_n(r)}{r-r_0},
```
using $nL_n\le-\ln Q_n$. The same proof works on the cyclic word quotient, where it suffices to bound the support by the group order. At $r=1$ the secant estimate from the left requires a separate bound.

## Strict deficit at a fixed unit with no neutral conjugate

There is a bilateral Laurent expansion $1/P(T)=\sum_j a_j T^j$ on an annulus about the unit circle. Its real coefficients decay exponentially as $j\to\pm\infty$. The partial fractions at the simple roots $z$ of $P$ have coefficients $1/P'(z)$. Expanding $1/(T-z)$ separately inside and outside the circle expresses each $a_j$ as a signed sum of powers of roots times these coefficients. As all roots are algebraic units, a single positive integer $D$ clearing the denominators of $1/P'(z)$ makes every $D a_j$ an algebraic integer. In particular none is a nonintegral half-integer. Reverse the indices to obtain $w_i=D a_{-i}$, so the phases $w_i\bmod1$ obey $P(\mathrm{shift})w=0\bmod1$ and form a character orbit. Some $w_{i_0}$ is nonintegral, since otherwise exponential decay would make $D/P$ a Laurent polynomial. The whole sequence stays at a fixed positive distance from the half-integers $1/2+\mathbb Z$. This last condition controls the zeros of the fair Fourier integrand. [Laurent construction of homoclinic orbits](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#the-first-order-term-at-the-endpoint)

Choose a spacing $K$ large enough that for any collection of translates $w_{i-jK}$, the sum of their absolute tails outside the nearest grid center is less than one quarter of the half-integer margin. This is possible since all indices in those tails are at distance at least $K/2$ and $w\in\ell^1$. Also require $`\sum_{j\ne0}|w_{i_0-jK}|<\|w_{i_0}\|_{\mathbb R/\mathbb Z}/2`$. For $J$ a subset of the grid centers inside a width-$`n`$ window, take the phase orbit $u_i=\sum_{j\in J}w_{i-jK}\bmod1$. Choose centers with $i_0+jK$ in the window; there are $n/K+O_P(1)$ available. Two different subsets differ by a fixed positive amount at an observation $i_0+jK$ where their grid bits differ. Every such orbit stays uniformly away from $1/2+\mathbb Z$. On this region $`-\ln\cos^2(\pi u_i)\le C_P\|u_i\|^2_{\mathbb R/\mathbb Z}`$. Young's convolution inequality then gives
```math
             -\sum_{i\lt n}\ln\cos^2(\pi u_i)
               \le C_P\|w\|_1^2 |J| = B_P |J|.
```

Around each such orbit take a toral Bowen ball for the first $n$ iterates of radius $n^{-2}$ in fixed coordinates. The balls are disjoint for large $n$ by the observation separation. Each has Haar mass at least $\exp(-nH-O_P(\ln n))$. In eigencoordinates one can take a box of radii $c_P n^{-2}/\max(1,|z|^{n-1})$ at the roots $z$, accounting for a complex place in its two real coordinates. The product of these radii gives the bound. The log-cosine cost on the ball differs from its value at the center by $O_P(1/n)$, since the observed phases stay uniformly separated from the singular set. Integrate over the disjoint balls and sum over $J$. This yields
```math
         \rho_n\ge\exp(-nH-O_P(\ln n))
                  (1+e^{-B_P})^{n/K+O_P(1)},\qquad
         \Delta\ge K^{-1}\ln(1+e^{-B_P})>0 .                            \tag{3}
```
[Haar volume of toral Bowen balls](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#the-large-deviation-rate-on-the-torus)

Two limits of this construction can be made explicit. A single nonzero homoclinic orbit has total $1-\cos(2\pi t_i)$ action at least $A(H)/H$, so its fair log-cosine cost is at least $A(H)/(2H)$. A lower bound obtained by admitting or omitting just that orbit at each widely spaced site therefore pays at least this much per occupied site. At an irreducible unit with a neutral conjugate every nonzero bilateral orbit has infinite action. Indeed finite action would make the centered phase sequence square summable, giving a finitely supported integer carry polynomial. Dividing its Laurent transform by $P$ could be square integrable on the unit circle only if the numerator vanishes at the neutral root. Irreducibility then makes the quotient an integral Laurent polynomial, whose centered coefficients must all vanish. This includes the Salem case. [Action bounds, equations (4) and (5)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#the-first-order-term-at-the-endpoint) · [Lind and Schmidt, Example 3.4](https://sites.math.washington.edu/~lind/Papers/HomoclinicPoints.pdf#page=6)

## Positive bulk energy for the two quartic Salem units below two

A finite Shannon-entropy deficit also applies to a unit with neutral conjugates. For an entirely explicit estimate in (1), use a single progression in the Gaussian proof. With $t$ the centered phase in $[-1/2,1/2]$ and $s\ge0$,

```math
     \cos^2(\pi t)e^{-s\sin^2(\pi t)}
        \le e^{-(1+s)\sin^2(\pi t)}\le e^{-4(1+s)t^2}.
```
The centered discrete Gaussian characteristic function with parameter $\sigma^2=2(1+s)/\pi^2$ majorizes the last function by pairing opposite terms in its Poisson expansion. The triangular bound on the relation lattice gives a per-site integral cost at least $\ln(D_\sigma/D_{\sigma/M(y)})$, where $D_z=\sum_{j\in\mathbb Z}e^{-j^2/(2z^2)}$. In this ratio the Poisson remainder in the denominator has exponent $4(1+s)M(y)^{-2}\ge1+s$. Dropping the nonnegative remainder in the numerator gives
```math
             \Delta\le s L_*+\frac{2e^{-(1+s)}}{1-e^{-(1+s)}} .
```
[Triangular Gaussian calculation](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#a-triangular-gaussian-sum)

Let $\beta_1<\beta_2$ be the two quartic Salem numbers in $(1,2)$, the largest real roots of $T^4-T^3-T^2-T+1$ and $T^4-2T^3+T^2-2T+1$, respectively. Cheng, Fang, Ma and Zhang give finite upper bounds for the ordinary Shannon entropies: at $N_1=2\cdot10^{25}+3$ their deficit below $N_1\ln\beta_1$ exceeds $156$, and at $N_2=10^{26}+3$ their deficit below $N_2\ln\beta_2$ exceeds $50499$. Their signed-digit inverse-power block and our binary positive-power block differ only by a permutation of positions, scaling and translation. Negative log collision probability is at most Shannon entropy, and $v_\infty$ is the infimum of the normalized finite-block collision costs. Hence $\Delta_1>156/N_1$ and $\Delta_2>50499/N_2$. Taking $s=60$ above, the remainder is less than $10^{-26}$. We obtain
```math
                    L_*(\beta_1)>1.2\cdot10^{-25},\qquad
                    L_*(\beta_2)>8\cdot10^{-24}.
```
The same lower bounds on the lower limit hold for the spectral weights of the actual fair word counts at all sufficiently large reducing primes. The argument uses the finite Shannon bounds explicitly. [Cheng, Fang, Ma and Zhang, Appendix B, proof of Theorem 1.2](https://arxiv.org/html/2610.12072v2#A2)
