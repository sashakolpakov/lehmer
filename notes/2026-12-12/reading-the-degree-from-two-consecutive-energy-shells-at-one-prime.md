# Reading the degree from two consecutive energy shells at one prime

At a prime $p$, take $n=\lfloor\log_2p\rfloor$ and a multiplier $x$ of order greater than $p^{1/3}$. The total energy of a character is $Y(h)=\sum_{i<n}\sin^2(\pi h x^i/p)$. Let $\lambda=\min_{h\ne0}Y(h)/n$, $U=\ln(1/\lambda)$, $T=n^7\sqrt\lambda$, and
```math
                   N(t)=\#\{h:Y(h)\le\pi^2 t^2\}.
```
For $U\ge C\ln n$ the short-recurrence inverse supplies a nontorsion algebraic unit $\alpha$ marked at $x$ of degree $d\ll n/U$ and $H=\ln M(\alpha)\le\ln2$. On every such sufficiently large marked prime the degree obeys
```math
      d\le\log_2\frac{N(2T)}{N(T)}+O(n^{-2}).                            \tag{1}
```
Thus a small observed doubling ratio puts an upper bound on the degree, including when the lowest frequencies can have additional recurrence factors. All the counts are at **one** width and use only the unordered Laplacian eigenvalues. [Short-recurrence inverse and lattice covering bound](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#the-lattice-of-trajectories-satisfying-the-marked-recurrence)

In the stronger, observable range
```math
 U\ge C\left[\ln n+\sqrt{1+\ln R}\,\ln(2+\ln R)\right],
                    \qquad R=N(2T)/N(T),                                  \tag{2}
```
set $B_1=N(2T)-N(T)$ and $B_2=N(4T)-N(2T)$. Then
```math
     R=2^d(1+O(n^{-2})),\qquad B_2/B_1=2^d(1+O(n^{-2})).
                                                                            \tag{3}
```
Either ratio gives $d$ by rounding its base-two logarithm. With $\omega_d$ the Euclidean unit ball volume, define
```math
         H_{\rm obs}=\frac1n\ln\frac{p\omega_d(2^d-1)T^d}{B_1}.
```
There is a uniform estimate
```math
                  H-O(d/n)\le H_{\rm obs}
                              \le H+O(d\ln(2n)/n).                         \tag{4}
```
Consequently, with an empty minimum interpreted as $+\infty$,
```math
    \inf_{\alpha\ \mathrm{nontorsion\ unit}}\ln M(\alpha)
       =\liminf_{p\to\infty}
           \ \min_{\mathop{\rm ord}_p(x)>p^{1/3},\ U\ge\sqrt n} H_{\rm obs}.
                                                                            \tag{5}
```
The estimate and the infimum use the dimension actually read from two adjacent shells. A single finite graph with bounded observed doubling only bounds the degree of its own marked source. A uniform positive right-hand side of (5) remains open.

## The finite geometric inequality behind the test

More generally let $g$ be any list of $n$ residues in $C_p$ with at least one nonzero entry. Representatives of its scalar phases lie in $\Lambda=\mathbb Z^n+\mathbb Zg/p$. At radii below $1/2$, points of a Euclidean ball in $\Lambda$ correspond bijectively to its indicated centered scalar frequencies. If $r$ independent lattice vectors have length at most $t_0$ and span a subspace $E$, the covering radius of $\Lambda\cap E$ is at most $S=r t_0/2$ by their centered fundamental parallelepiped. One can use any smaller verified covering bound. For $0<R_0<1/(2\pi)$ let $c_0=\arcsin(\pi R_0)/(\pi R_0)$. Whenever $a=(2R_0-S)/(c_0R_0+S)\ge1$ one has the explicit finite implication
```math
          \frac{N(2R_0)}{N(R_0)}\ge a^r .                                  \tag{6}
```
Here $N$ uses the energies of this generator list. Centered vectors $v$ with $Y\le\pi^2R_0^2$ have $`\|v\|_2\le c_0 R_0`$ by the monotonicity of $\arcsin u/u$. Conversely a point of norm at most $2R_0$ satisfies the outer energy cutoff. Both Euclidean radii are below $1/2$.

To compare the Euclidean counts, partition the lattice by cosets of $\Lambda\cap E$. A coset plane at distance $\delta$ cuts the radius-$`u`$ ball in an intrinsic ball of radius $r(u)=\sqrt{u^2-\delta^2}$ if $u\ge\delta$. Its lattice point count lies between the volumes of the intrinsic balls of radii $(r(u)-S)_+$ and $r(u)+S$, each divided by the same covolume. For a coset meeting the inner ball one has $r(au)\ge a r(u)$ and $r(v+w)\ge r(v)+w$. Since $2R_0=a c_0 R_0+(a+1)S$, the outer lower volume is at least $a^r$ times the inner upper volume. Summing proves (6). This finite comparison does not require estimating a minimum polynomial.

For the marked unit, let $A_n$ have columns the integral power-basis coordinates of $1,\alpha,\ldots,\alpha^{n-1}$ and $W_n=(\det A_n A_n^{\mathsf T})^{1/2}$. Its real recurrence space $E$ has dimension $d$. The lattice of modular trajectories in $E$ is
```math
 \Lambda\cap E=A_n^{\mathsf T}\left(\mathbb Z^d+
                   p^{-1}\mathbb Z(1,x,\ldots,x^{d-1})^{\mathsf T}\right)
```
and has covolume $W_n/p$. Its covering radius is $S\ll n^4\sqrt\lambda$. This bound comes from taking all $d$ consecutive translates of a short vector at a slightly longer width; their independence follows because the source is irreducible. In (6) at $R_0=T$ we have $S/T\ll n^{-3}$ and $c_0=1+O(T^2)=1+O(n^{-3})$ after increasing the absolute constant in $U\ge C\ln n$. Since $d\le n$, (6) gives (1), without any assumption that every counted point belongs to the homogeneous recurrence space.

## Eliminating the other cosets and estimating the measure

By (1), $d\ll1+\ln R$. For a bounded-measure irreducible polynomial $P$ of degree $d$ the coefficient estimate $`\ln\|P\|_1\ll\sqrt d\ln(2d)`$ applies. Under (2) all centered trajectories at radii up to $4T$ have $\ell^\infty$ norm so small that $`\|P\|_1\|v\|_\infty<1`$. At each allowed shift the evaluation of the recurrence is an integer since $P(x)=0\bmod p$, hence equals zero. Thus only the homogeneous lattice contributes in every ball used for (3). [Coefficient bound and exact recurrences of low trajectories](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#the-short-common-recurrence)

Uniformly at $t=T,2T,4T$, the norm and energy comparison and the homogeneous lattice covering estimate give
```math
 N(t)=\frac{p\omega_d t^d}{W_n}\left(1+O\big(d(S/t+t^2)\big)\right)
     =\frac{p\omega_d t^d}{W_n}(1+O(n^{-2})).
```
This proves (3) by subtraction since $2^d-1\ge 2^{d-1}$. It also gives $H_{\rm obs}=n^{-1}\ln W_n+O(n^{-3})$. Now $W_d=1$ and every successive $W_{j+1}/W_j\ge M(\alpha)$. The upper estimate $W_n\le(Cn)^d e^{nH}$ follows by bounding the volume of the power-basis zonotope by its conjugate box, since the sum of absolute maximal minors dominates $W_n$. These bounds prove (4). [Successive Gram determinant inequality and the embedding upper bound](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#consecutive-gram-determinants-and-the-limiting-constant)

In (5), $d\ll n/U\ll\sqrt n$, and $U\ge\sqrt n$ suffices for exact lifts directly by the coefficient estimate. The same homogeneous count proves (3) and (4) there, even without first checking (2); it then verifies (2) for sufficiently large $n$. Formula (4) bounds the liminf from below. For the reverse inequality fix any unit of measure below two. At its high-order split reductions $U=2(\ln p-nH)/d+O_\alpha(\ln n)$, and the inverse recovers this unit's minimal polynomial for all sufficiently large such primes by the resultant bound. These primes have positive relative density. Let $H$ decrease to the infimum. This also proves (5) after deleting any zero-density set of primes. [Fixed-source least energy and identification of the marked polynomial](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#consecutive-gram-determinants-and-the-limiting-constant)

## The ratio alone estimates the measure throughout the low-frequency range

Even before the degree is exactly recoverable, the same two shells and the least eigenvalue give the following estimate, uniform for $U\ge C\ln n$:
```math
 H=\frac1n\left(\ln p-\frac U2\log_2(B_2/B_1)\right)
                                 +O\!\left(\frac{\ln n}{U}\right).          \tag{8}
```
Thus for any predetermined $f(n)\to\infty$ with $f(n)\ln n=o(n)$ one has
```math
  1-\frac{H_*}{\ln2}
      =\limsup_{p\to\infty}
          \ \max_{\mathop{\rm ord}_p(x)>p^{1/3},\ U\ge f(n)\ln n}
                      \frac{U}{2\ln p}\,\log_2(B_2/B_1).                  \tag{9}
```
Here $`H_*`$ is the infimum in (5); use $-\infty$ for an empty maximum. A sequence with this statistic tending to one would exhibit a failing gap. The statistic uses a ratio of two annular populations, without their absolute normalization or a known algebraic degree.

For the proof, throughout this range the homogeneous $d$-dimensional lattice has shortest length at least $\sqrt{n\lambda}/\pi$. Any shorter nonzero vector lies in the centered cube, supplies a nonzero scalar frequency and would satisfy $Y<n\lambda$; a zero scalar there has only the zero vector. Packing balls of half this lower bound, and in the other direction using the covering bound $S\ll n^4\sqrt\lambda$, gives
```math
 \omega_d(\sqrt{n\lambda}/(2\pi))^d
             \le W_n/p\le\omega_d(C n^4\sqrt\lambda)^d .
```
Since $|\ln\omega_d|\ll d\ln(2d)$, the power-zonotope bounds used for (4) imply $H=(\ln p-dU/2)/n+O(d\ln n/n)$ regardless of exact recurrence for every trajectory.

To compare $d$ to the measured slope one needs an upper bound as well as (1). Use the common short multiple $F$ of $P$ in the recurrence construction at fixed energy exponent $A=16$. It has nonzero end coefficients and degree $d+k$, with $0\le k\ll1+d\ln n/U$. Its small coefficients ensure that it annihilates every centered trajectory at energy at most $\pi^2(4T)^2$ for all sufficiently large $n$. Indeed their normalized energy is $O(n^{13}\lambda)$. The construction uses one $F$ for all these frequencies. Let $V_F$ be its rational trajectory space of dimension $d+k$, containing $E$, and $L_F=\Lambda\cap V_F$. Its orthogonal projection perpendicular to $E$ is a lattice $\Gamma$ of rank $k$ because $E$ and $V_F$ are rational. [The common polynomial and degree bound](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#the-short-common-recurrence)

Write $W=W_n/p$ and form the slice volume sum
```math
  K(r)=\frac{\omega_d}{W}\sum_{z\in\Gamma}(r^2-\|z\|^2)_+^{d/2}.
```
The Euclidean point count of $L_F$ in a ball of radius $r>S$ lies between $K(r-S)$ and $K(r+S)$. In each plane this follows from its mesh bound $S$, since increasing the ambient radius by $S$ grows the intrinsic radius by at least $S$ in every already nonempty slice.

When $1\le\gamma\le5/2$, the number of $\Gamma$ points of norm at most $\gamma t$ is at most $5^k$ times the number of norm at most $t$. Partition the larger ball modulo $5\Gamma$; subtract one chosen point in each occupied class and divide by five, which places its entire class injectively in the smaller ball. Integrating this inequality against the decreasing radial kernel $(1-u^2)_+^{d/2}$ by its superlevel balls gives $K(\gamma r)\le 5^k\gamma^d K(r)$. For $r=T$ or $2T$, the ratio $`(2r\,c(2r)+S)/(r-S)`$ is $2(1+O(n^{-3}))$ with $c(t)=\arcsin(\pi t)/(\pi t)$. Only $L_F$ points are counted within these energy thresholds. The preceding upper bound and (6) give, uniformly at both radii,
```math
    2^d(1-O(n^{-2}))\le\frac{N(2r)}{N(r)}
                             \le 2^d 5^k(1+O(n^{-2})).
```
In particular $\log_2(B_2/B_1)=d+O(k+1)$. Express the ratio as $(N(4T)/N(2T)-1)/(1-N(T)/N(2T))$ to see this directly. Substituting into the estimate involving $d$ yields an error $O(U/n+\ln n/U)$, using $d\ll n/U$. For $U\le\sqrt{n\ln n}$ the first term is absorbed by the second. For $U>\sqrt{n\ln n}$ the bound $U\gg\ln n+\sqrt d\ln(2d)$ guarantees exact homogeneous counts, so (3) gives error $O(n^{-2})$ in the measured slope. Here $U=O(n)$ by the nonzero phase at the first site. This proves (8). Its vanishing uniform error and the fixed-source reductions used for (5) prove (9), including after deleting any zero-density set of primes.

## Exact finite replay on a 1,037-bit prime cycle

Let $p=4953\cdot2^{1024}+1$ and take the indicated root $x=(1+\sqrt5)/2\pmod p$ of $T^2-T-1$ in the replay. The congruence $x^{(p-1)/2}=-1\bmod p$ simultaneously certifies primality and order at least $2^{1024}$. Indeed every prime divisor $q$ of $p$ then has $2^{1024}\mid(q-1)$ since $4953$ is odd, and hence $q>\sqrt p$. Thus $n=1036$.

Use a smaller radius than the asymptotic $T$ so the full shell counts can be enumerated exactly. In the power basis $1,\alpha$, let $q_1$ be the least nonzero value of the integral quadratic form $z^{\mathsf T} A_n A_n^{\mathsf T} z$ on $`\{(u,v)\in\mathbb Z^2:v=xu\bmod p\}`$. Set $t^2=10001q_1/(4p^2)$. The actual graph counts are
```math
  (N(t),N(2t),N(4t))=(7121,28479,113993),\qquad
     \log_2\frac{113993-28479}{28479-7121}=2.00138407453\ldots .
```
Rounding gives degree two. At this radius the observed log measure from the inner shell is $0.48043575717\ldots$, compared with $\ln((1+\sqrt5)/2)=0.48121182505\ldots$. To count, Gauss-reduce the two-dimensional integral quadratic form, then enumerate all lattice points out to $4t$. Low energies force the integer readings of $T^2-T-1$ to vanish, since each turn is below $1/3$ in absolute value. The certificate checks an empty gap immediately outside each squared Euclidean threshold, wide enough that applying the sine energy gives exactly the same count. Thus the reported integers are the multiplicities in the original graph. [Exact prime, reduction, shell and rounding replay](verify_two_consecutive_energy_shells.py)

## How fast the shell ratios must grow if there is no gap

Put $s=\tau/2$ and measure heights in base two in this paragraph. Define
```math
 L(s)=\min_\alpha\left(\frac{\ln M(\alpha)}{\ln2}+s\deg\alpha\right),
 \qquad D_+(s)=\min\{\deg\alpha:\alpha\text{ attains }L(s)\}.
```
For fixed $s>0$ both minima are attained by finiteness at bounded degree and height. The concave lower envelope has right derivative $D_+(s)$, since on each compact subinterval of positive $s$ only finitely many candidates can win. For small $s$ the mark maximizing the factor-two shell $[p^{-2s},2p^{-2s}]$ on a completely split prime of the finite candidate list has a minimizing source, once small-order reductions are removed. More generally every mark whose shell exponent tends to the global optimum has an optimizing source eventually, by the finite-list gap. At each such mark the ratio of shell counts $[4p^{-2s},8p^{-2s}]$ to $[p^{-2s},2p^{-2s}]$ tends to $2^d$ for the source degree $d$, in the sense that the error tends to zero uniformly over the finite list. Indeed the fixed-source ball asymptotic has factor $c^{d/2}$ at upper cutoff $c p^{-2s}$, and the optimal shell exponent is positive for small $s$. Every optimizing source realizes its exponent on its own positive-density set of high-order reductions, even if tied with another source. Thus the smallest of these observable degrees is $D_+(s)$. [Thin fixed-source shells and the finite candidate list](which-primes-have-many-eigenvalues-in-a-polynomially-small-energy-annulus.md)

If the Lehmer gap fails, then with $s_j=2^{-j}$ one must have
```math
  \limsup_{j\to\infty}
     \frac{s_j(\ln(1/s_j))^4}{(\ln\ln(1/s_j))^3}D_+(s_j)\ \ge\ \frac34 .
                                                                            \tag{7}
```
In continuous $s\downarrow0$ the constant on the right improves to $3/(4\ln2)$. The finite-group measurements in this statement are taken at fixed $j$ before $j$ increases. In particular every extremizing degree, as read from two consecutive radial dilations, must reach the size in (7) along infinitely many scales. This imposes a quantitative condition beyond unboundedness of the degrees.

To prove it, under failure $L(s)\downarrow0$ and its minimizing degrees tend to infinity. A fixed competing unit bounds these degrees by $O(1/s)$. Voutier's inequality $\ln M(\alpha)>\tfrac14(\ln\ln d/\ln d)^3$ now gives, for $t=\ln(1/s)\to\infty$,
```math
                L(s)\ge(1/(4\ln2)+o(1))(\ln t/t)^3.
```
The function $\ln\ln d/\ln d$ decreases for large $d$, so using the upper degree bound has the indicated direction. [Voutier's explicit measure inequality](https://arxiv.org/abs/1211.3110)

Concavity gives $L(2s)-L(s)\le sD_+(s)$ even at a corner. Telescoping to zero yields $L(s_j)\le\sum_{k>j}s_kD_+(s_k)$. If the limsup in (7) were less than $A<3/4$, the tail on the right would be at most $(A+o(1))(\ln j)^3/[3(\ln2)^4j^3]$ by integral comparison. The Voutier lower bound is $(1+o(1))(\ln j)^3/[4(\ln2)^4j^3]$, a contradiction. In continuous scales $`L(e^{-t})=\int_t^\infty e^{-u}D_+(e^{-u})\,du`$ under failure, and $\int_t^\infty(\ln u)^3u^{-4}du\sim(\ln t)^3/(3t^3)$. This gives the second constant. An eventual upper bound strictly below the threshold in (7) would therefore prove a positive gap. The argument supplies the necessary lower excursions and leaves that upper bound open.
