# How narrow a prescribed Fourier annulus can be at a fixed unit

Let $\beta$ be a fixed nontorsion algebraic unit of degree $d$ and Mahler measure $1<M<2$. At an odd prime $p$ let $x$ be any root of its minimal polynomial modulo $p$. Write $n=\lceil\log_2 p\rceil$, use natural logarithms in the losses, and set

```math
 L_x(h)=-\sum_{j=0}^{n-1}\log|\cos(\pi h x^j/p)|,\qquad
 N_\varepsilon(p,x;a)=\#\{h:a\log p\le L_x(h)\le a\log p+\varepsilon\}.
```

Fix $0<a<1$. Put $s_n=n$ if $\beta$ has a conjugate of modulus one and $s_n=1$ otherwise. There are constants $C,c>0$ depending only on $\beta,a$ such that, for all sufficiently large reducing primes and all their roots,

```math
 C s_n (M^{n-1}/p)^{1/d}\le\varepsilon\le1
 \quad\Longrightarrow\quad
 N_\varepsilon(p,x;a)\ge c\,p M^{-(n-1)}\varepsilon/s_n.                 \tag{1}
```

Thus the estimate reaches $\varepsilon=p^{-e}$ for every fixed $e<(1-\log_2 M)/d$, $e>0$. For example Lehmer's degree-ten Salem number has $M<1.177$. At every sufficiently large prime reducing it, the band at $a=1/2$ of width $p^{-1/20}$ contains more than $p^{0.71}$ frequencies. For a general fixed source and every prescribed $0<\varepsilon(p)\le1$ with $\log(1/\varepsilon)=o(\log p)$, the lower count is $p^{1-\log_2 M-o(1)}$ or larger. [Degree-ten Salem example](how-far-a-slow-binary-multiplier-can-hide-its-large-fourier-amplitudes.md)

## The lattice for one reducing root

Write $K=\mathbb Q(\beta)$, $O=\mathbb Z[\beta]$, and $I=\ker(O\to\mathbb F_p,\ \beta\mapsto x)$. The trace dual of a full lattice $J$ is $`J^\vee=\{c\in K:\mathop{\mathrm{Tr}}(cJ)\subseteq\mathbb Z\}`$. In the real Minkowski space use one coordinate for each real embedding and real and imaginary parts at each complex pair. A vector $y$ represents the character on $O$ whose phase at $\beta^j$ is

```math
 S_j(y)=\sum_\sigma y_\sigma(\sigma\beta)^j \pmod 1 ,
```

where $y_{\bar\sigma}=\overline{y_\sigma}$. The periods are $O^\vee$, and $I^\vee/O^\vee$ consists of the $p$ characters of $O/I$, giving exactly the phase lists $hx^j/p$.

Use scaled coordinates $z_\sigma=D_\sigma y_\sigma$ with $D_\sigma=\max(1,|\sigma\beta|^{n-1})$. Their real Jacobian is $M^{n-1}$. The scaled lattice $\Lambda=D I^\vee$ has covolume $`\mathop{\mathrm{covol}}(O^\vee)M^{n-1}/p`$ and Euclidean covering radius at most

```math
                    \rho=C_\beta (M^{n-1}/p)^{1/d}.                        \tag{2}
```

Indeed $cI\subset O^\vee$ for $c\in I^\vee$, by the ideal property. For $c\ne0$, comparison of covolumes gives $`|N(c)|\ge\mathop{\mathrm{covol}}(O^\vee)/(p\mathop{\mathrm{covol}}(O))`$. Thus every nonzero $Dc$ has length $\gg_\beta(M^{n-1}/p)^{1/d}$ by the product formula for its coordinates. Minkowski's second theorem and the displayed covolume bound the last successive minimum by a constant times the same length. The parallelepiped for $d$ independent vectors of those lengths bounds the covering radius. This proof uses the order $O$ itself and applies also at its index primes and at ramified primes. [Trace dual and covering argument](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md#a-shrinking-annulus-with-an-asymptotic-constant)

Let $g(v)=-\log|\cos\pi v|$. A perturbation of scaled size $\eta$ changes each phase by $O_\beta(\eta)$. If there are no unit-circle conjugates, the **sum** of the absolute phase changes is $O_\beta(\eta)$, since the contracting terms decay from the first site and the expanding terms from the last. With unit-circle conjugates the sum is $O_\beta(n\eta)$. Whenever the phases stay a fixed distance from the half-integers, $g'$ is bounded. Consequently rounding the scaled vector to $\Lambda$ changes $\sum_j g(S_j)$ by at most $C_{\beta,a}s_n\rho$ on the regions below.

We construct a region of scaled volume $\gg_{\beta,a}\varepsilon/s_n$ with losses in $[a\log p+\varepsilon/3,a\log p+2\varepsilon/3]$ and all phases a fixed distance from the half-integers. A Voronoi cell meeting it has its center in the required band by (2) when the constant in (1) is large enough. Dividing the volume by the cell covolume counts lattice representatives. Each construction varies the scaled coordinates in a box of bounded diameter, possibly translated. Its enlargement by $\rho$ has bounded diameter also in unscaled coordinates. Therefore the number of representatives of a single character in this enlargement is bounded in terms of $O^\vee$. This proves (1) once the regions are constructed.

## A neutral conjugate

Choose a conjugate $e^{i\theta}$ on the unit circle. The angle $\theta/(2\pi)$ is irrational since $\beta$ has infinite order. One real coordinate direction in this conjugate pair gives the trajectory $v_j=t\cos(j\theta)$. For $0\le t<1/2$ its average loss tends to the circle mean of $g(t\cos u)$ by equidistribution. There is a fixed $`t_*<1/2`$ where this mean exceeds $\log2$. In fact $-\log\cos w\ge w^2/2+w^4/12$ for $|w|<\pi/2$, by integrating $\tan w\ge w+w^3/3$ on the positive half. The mean of the polynomial lower bound at $t=1/2$ is $\pi^2/16+\pi^4/512>\log2$, and the strict inequality persists just below $1/2$.

Perturb all transverse scaled coordinates in a sufficiently small fixed ball. Throughout $`0\le t\le t_*`$ every phase remains a fixed distance from a half-integer. At $t=0$ the loss stays below the target $a\log p$ by a positive multiple of $n$. At $`t=t_*`$ it exceeds the target by a positive multiple of $n$. These strict margins follow from the unperturbed means and the uniform $O_\beta(n\eta)$ change for a ball of radius $\eta$. The loss on each such line is Lipschitz in $t$ with constant $O_{\beta,a}(n)$. Between its last visit to $a\log p+\varepsilon/3$ before its first visit to $a\log p+2\varepsilon/3$, the entire interval lies between these levels. Its length is $\gg_{\beta,a}\varepsilon/n$. Integration over the transverse ball gives the required volume.

## A unit with no neutral conjugate

Here the contracting and expanding conjugates span the full Minkowski space. We first construct one bilateral trajectory with bounded losses that joins zero in backward time to a periodic orbit of mean loss greater than $a\log2$ in forward time.

Choose an odd $Q$ coprime to $[O^\vee:O]$ and large enough that $(1-1/Q)\log2>a\log2$. The $Q$-torsion characters of $O$ are represented by $(1/Q)O^\vee/O^\vee$. Each has a representative $c\in(1/Q)O$, since $O+QO^\vee=O^\vee$. At the site $1$ these characters map uniformly onto the $Q$ equally spaced phases, since $1$ begins the power basis. Their mean loss is $(1-1/Q)\log2$, by $\prod_{r=0}^{Q-1}|1+e^{2\pi ir/Q}|=2$ for odd $Q$. Multiplication by $\beta$ permutes the torsion characters. Some orbit therefore has mean loss $b>a\log2$. Choose its initial representative $c$ as above.

Keep just the expanding coordinates of $c$ and form the real bilateral sequence

```math
             v_j=\sum_{|\sigma\beta|>1}\sigma(c)(\sigma\beta)^j ,
                        \qquad j\in\mathbb Z .
```

It converges exponentially to zero as $j\to-\infty$. As $j\to+\infty$ its difference from $`\mathop{\mathrm{Tr}}(c\beta^j)`$ decays exponentially; the latter sequence modulo one is the chosen odd-denominator periodic orbit. No $v_j$ is a half-integer: $Qv_j$ is a sum of algebraic integers for every integer $j$, and $Q$ is odd. Together with the two limits this gives a uniform positive distance from all half-integers. Write $B=\sup_j g(v_j)<\infty$.

The window on $-n,\ldots,-1$ has bounded total loss, since the negative-time tail decays geometrically. The window on $0,\ldots,n-1$ has loss $nb+O_{\beta,a}(1)$ by the exponential convergence and periodicity. Moving the window one step changes the loss by at most $B$. For all large $p$, some starting time $-k$, $0\le k\le n$, therefore gives a baseline loss in $[a\log p-2-B,a\log p-2]$. This window is an actual trace trajectory, obtained by multiplying its expanding coefficients by $(\sigma\beta)^{-k}$.

Choose one expanding conjugate $\lambda$. Add to the window the terminal perturbation

```math
                t\,\mathop{\mathrm{Re}}(\lambda^{j-(n-1)}),
                          \qquad 0\le j\lt n,\quad 0\le t\le1 .             \tag{3}
```

In scaled coordinates this direction has length bounded above and below by positive constants independent of $n$, also for a complex pair. First give its orthogonal complement any perturbation in a sufficiently small fixed ball. At $t=0$ all phases still avoid the half-integers uniformly and the new baseline is in $[a\log p-3-B,a\log p-1]$, by the summable phase changes in the hyperbolic case.

For every transverse choice the terminal phase moves by a full unit in (3), so a cosine vanishes by $t=1$. Let $t_1$ be the first visit to loss $a\log p+1$, before the first such zero. All trajectories up to $t_1$ avoid the singularities by a **uniform** margin. Indeed choose $J=J(\beta,a)$ large enough that at distances at least $J$ from the last site the perturbations in (3) are smaller than half the baseline margin. On these earlier sites the absolute changes of the losses have bounded sum by geometric decay. Up to $t_1$ the total increase from baseline is at most $B+4$. Hence the nonnegative losses at the last $J$ sites have bounded sum as well, using their bounded baseline losses. Each stays bounded, which proves the margin assertion.

The loss now has a Lipschitz constant $O_{\beta,a}(1)$ in $t$ up to $t_1$, since the phase derivatives in (3) have bounded absolute sum. The same first and last visit argument as for the neutral direction gives a length $\gg_{\beta,a}\varepsilon$ inside the middle third of the target band on each transverse line. These lines give scaled volume $\gg_{\beta,a}\varepsilon$. This completes the proof of (1).

## Subpower widths and Lehmer's conjecture

Fix one $a\in(0,1)$ and one $0<\varepsilon(p)\le1$ with $\log(1/\varepsilon(p))=o(\log p)$. Lehmer's conjecture is equivalent to the existence of $c>0$ such that, on a relative-density-one set of primes, every $x$ of order greater than $(\log_2p)^2$ satisfies $N_\varepsilon(p,x;a)\le p^{1-c}$. The ordinary growth criterion and its dissociation upper tail give the forward implication by counting all amplitudes above the lower edge of the band. [Finite-field counting theorem](https://arxiv.org/pdf/1810.13363#page=3) · [Dissociation tail estimate (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md)

If Lehmer fails, choose a fixed nontorsion unit with $0<\log_2 M<c/2$. Completely split primes in its fixed normal closure have positive relative density. In each large dyad, removing all prime divisors of the nonzero norms $N(\beta^j-1)$ for $1\le j\le\lceil(\log_2(2X))^2\rceil$ costs only a power of $\log X$ primes, by $|N(\beta^j-1)|\le 2^d M^j$. Every remaining root has the required order, and (1) exceeds $p^{1-c}$. One can additionally require three-position box discrepancy at most $p^{-1/12}$ through span $p^{1/10}$ by choosing $M$ below the plastic number and using the fixed-unit trinomial sieve. The fixed-unit construction has many frequencies above amplitude $1/2$. The radical construction treats multipliers satisfying the additional scarcity conditions on these large amplitudes at sublinear powers, at its stated widths. [Three-position test at fixed units](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md#a-fixed-finite-group-test) · [Annuli with additional tests at powers of the multiplier](a-single-shrinking-annulus-for-the-binary-sum-problem-in-a-prime-field.md)

## A dimension bound at polynomial width

Fix $e>0$ and a compact interval $A\subset(0,1)$. For $a\in A$ call a prime bad at saving $c>0$ if **some** $x\in\mathbb F_p^\times$ has $N_{p^{-e}}(p,x;a)>p^{1-c}$. There is a constant $C_A$ such that for all sufficiently small fixed $c>0$ the set of $a$ with positive upper relative density of bad primes has Hausdorff dimension at most $(c+C_A c^2)/e$. In particular the set of preset exponents in $(0,1)$ for which no positive saving holds on a density-one set of primes has Hausdorff dimension zero, unconditionally.

To see this, let $r$ be the largest number of sites whose binary sums are all distinct modulo $p$. The amplitude upper-tail bound gives

```math
       N_{p^{-e}}(p,x;a)/p \le \exp(-c_A r)
```

for all large $p$, uniformly over $a\in A$ and all $x$. Indeed in this band the centered log amplitude per site exceeds a fixed positive constant depending on $1-\sup A$. A candidate multiplier must therefore have $r\le c\log p/c_A$. The all-prime rank count at order at least $(\log_2p)^2$ bounds the number of such multipliers by $\exp(O_A(1+r_0^2/n))$ with $r_0=\lfloor c\log p/c_A\rfloor$, for all sufficiently small fixed $c>0$. Lower orders contribute at most $\sum_{j\le n^2}j=O(n^4)$ elements. Thus the candidate count, before $a$ is chosen, is at most $p^{C_A c^2+o(1)}$. [Upper-tail bound at every multiplier](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md) · [All-prime rank count (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

Let $\mu$ be a probability measure on $A$ satisfying $\mu(J)\le C_\mu |J|^s$ for every interval $J$, with $0<s\le1$. For each fixed $p,x,h$ the allowed exponents occupy an interval of length at most $p^{-e}/\log p$. Integrating the count, dividing by $p^{1-c}$ and summing over the candidates gives

```math
 \mu\{a:p\text{ is bad at saving }c\}
          \ll_\mu p^{-es+(c+C_A c^2)+o(1)} .
```

Whenever $es>(c+C_A c^2)$ the expected fraction of bad primes among those in $[2^j,2^{j+1})$ is $O_\mu(2^{-\eta j})$ for some $\eta>0$. These expectations are summable, so for $\mu$-almost every $a$ the dyadic fractions tend to zero. By the prime number theorem this also gives relative density zero using all real cutoffs.

The exceptional set is Borel, by writing the condition as a limsup of prime counts with rational thresholds. If it had dimension greater than $(c+C_A c^2)/e$, Frostman's lemma would give a probability measure on it with an interval bound of some strictly larger exponent $s$, contradicting the preceding conclusion. Let $c\downarrow0$ and exhaust $(0,1)$ by compact intervals. This metric bound leaves the power saving at a particular rational target such as $a=1/2$ open at polynomial width. [Mattila, Frostman's lemma, Theorem 2.7](https://api.pageplace.de/preview/DT0400.9781316355527_A25607659/preview-9781316355527_A25607659.pdf#page=34)
