# How many binary words suffice for the full-width collision ratio

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and choose

```math
         m=\lfloor\sqrt{\ln\ln n}\rfloor,\qquad
         R=\lceil e^{4m}\ln n\rceil=(\ln n)^{1+o(1)} .
```

For $x\in\mathbb F_p^\times$ of order at least $n$, let $c_j$ be the probability that the sum of $R$ independent fair ordinary binary subset sums of $1,\ldots,x^{j-1}$ equals the sum of $R$ further independent copies. Use $c_0=1$, $q_j=c_j/c_{j-1}$, and let $Y_n$ count the distinct outputs of a single ordinary word.

**Theorem.** Fix $0<\eta<1/2$. At every sufficiently large prime, if $q_m>1/2+\eta$ then there is a marked nontorsion unit $\alpha$ of degree $d<m$. Write $H=\ln M(\alpha)$. The bounded-alphabet partitions for digits $0,\ldots,R$ at $\alpha$ and $x$ agree through width $n$. Moreover,

```math
  |H+\ln q_n|\ll_\eta E,\qquad
  \frac{1-q_n^2}{2}-O_\eta(E)\le\frac{\ln Y_n}{n}
                               \le-\ln q_n+O_\eta(E),\qquad
  E=\frac{d}{R}+\frac{d\ln(2n)}{n}.                                     \tag{1}
```

One may replace $d$ by $m$ in the error to use only the prime and the two counts. In particular $q_m>3/5$ and $q_n\le9/10$ force $Y_n\ge\exp((19/200-o(1))n)$. The strict short-width test at the degree-ten benchmark and the limiting maximum of $q_m$ both persist at this number of copies. The proof uses that, in frequency space, all but a small Gaussian mass lies on a subspace of dimension $d$ even at the full width $n$. [Two-width theorem and complementary bounds for the ordinary support](ordinary-binary-collision-counts-at-two-widths-without-a-prefix-filter.md)

## The short ratio gives bounded measure

At $j=m-1,m$ the relative binomial-to-Gaussian error for an arbitrary lattice of relation vectors in $\mathbb Z^j$ is $O(m/R)$ by the binomial estimate, whose proof only requires $m/R=o(1)$. A ratio above $1/2+\eta$ forces a nonzero relation of coefficient norm $`\|\cdot\|_\infty\le R`$ and degree below $m$. Indeed if all relations in the collision sum have last coefficient zero, the ratio is just $4^{-R}\binom{2R}{R}$. The primitive irreducible factor $P$ of positive leading coefficient marked at $x$ is common to all the nonzero short relations. Each factor has measure at most $`\sqrt m\,R`$ because the primitive part of the polynomial has at most this coefficient two-norm and Mahler measure is multiplicative. Integer contents have magnitude below $p$. Two distinct marked factors would have a nonzero resultant divisible by $p$, yet its magnitude is at most $`2^{m^2}(\sqrt m\,R)^{2m}<p`$. Thus the binomial sums at the two short widths agree exactly with those on the lattice of integer multiples of $P$.

For $j\ge d=\deg P$ denote the covolume of that lattice at width $j$ by $D_j$ (with $D_d=1$), and write $\delta_j=D_j/D_{j-1}$ for $j>d$. Its shift columns are an integral basis by primitivity and Gauss's lemma. Slice the Gaussian at width $m$ by the integer multiplying the last shift column. Slice $k$ is a translate of the previous-width lattice with orthogonal displacement of length $|k|\delta_m$ in the ambient width-$`m`$ space. Its mass is at most the previous lattice's mass times $\exp(-k^2\delta_m^2/R)$ by Gaussian maximality at zero in its span. Therefore

```math
  q_m\le(1+O(m/R))(\pi R)^{-1/2}\sum_{k\in\mathbb Z}e^{-k^2\delta_m^2/R}
      \le (1+O(m/R))\big(\delta_m^{-1}+(\pi R)^{-1/2}\big).
```

Since $\delta_m$ minimizes $`\|PQ\|_2`$ over real monic $Q$ of degree $m-d-1$, Jensen gives $\delta_m\ge M(P)$. The assumed short ratio implies $M(P)\le2-c_\eta$ with $c_\eta>0$. The leading and constant coefficients of $P$ now have magnitude one, since both are nonzero integers bounded in magnitude by its measure. A cyclotomic polynomial of this degree has order at most $2d^2<n$ and cannot be marked at $x$. For a difference $F$ of digit words at width $j\le n$ the norm of $F(\alpha)$, if nonzero, has absolute value at most $(nR)^d e^{(n-1)H}<p$, using $d\ln(nR)=o(n)$ and $H\le\ln(2-c_\eta)$. Since a relation modulo $p$ gives divisibility of that norm by $p$, the asserted equality of partitions follows. [Binomial comparison on arbitrary lattices](ordinary-binary-collision-counts-at-two-widths-without-a-prefix-filter.md#a-binomial-estimate-uniform-in-the-relation-lattice)

## A frequency-space estimate that costs the rank

For $d\le j\le n$ choose integer representatives giving $a=(1,x,\ldots,x^{j-1})\bmod p$, and set

```math
  \mathcal L=\mathbb Z^j+\mathbb Z a/p,\qquad
  \Theta_j=\frac1p\sum_{u\in\mathcal L}e^{-\pi^2 R\|u\|^2}.
```

Orthogonality gives $c_j=p^{-1}\sum_{\xi\bmod p}\prod_{i<j}\cos^{2R}(\pi \xi x^i/p)$. For the centered lifts of the phases, $\cos^{2R}(\pi z)\le e^{-\pi^2 R z^2}$, so $c_j\le\Theta_j$.

Sample $u$ from the discrete Gaussian on $\mathcal L$ in this definition. For any vector $b$ the moment generating function of $\langle b,u\rangle$ is at most $`\exp(t^2\|b\|^2/(4\pi^2 R))`$ at argument $t$, by completing the square and Gaussian maximality at the origin. For each shifted coefficient vector $b$ of $P$ in this window, $\langle b,u\rangle$ is an integer, since $P(x)=0$. Its probability of being nonzero is at most $`2\exp(-\pi^2 R/\|P\|_2^2)`$. Outside mass at most $`2j\exp(-\pi^2 R/\|P\|_2^2)`$, all these products vanish. Their common kernel $V$ has dimension $d$. The conditional law is exactly the centered Gaussian on $\mathcal L\cap V$. Let $\Pi$ be the orthogonal projection onto $V$. Completing the square in this span gives

```math
        \sum_{i\lt j}\mathbb E(u_i^4\mid u\in V)
             \ll R^{-2}\sum_{i\lt j}\|\Pi e_i\|^4\le d/R^2 .
```

Indeed the variance proxy in the generating-function bound for $u_i$ is $`\|\Pi e_i\|^2/(2\pi^2R)`$. Integration of the corresponding tail gives the fourth moment, and $`\sum\|\Pi e_i\|^2=d`$. On this conditional law the event $\max_i|u_i|>1/4$ costs $O(d/R^2)$ by Markov. The remaining lifts are unique modulo $\mathbb Z^j$. On these lifts the Taylor bound for $\ln\cos(\pi z)$ gives

```math
   \prod_{i\lt j}\cos^{2R}(\pi u_i)\ge
      e^{-\pi^2R\|u\|^2}\left(1-CR\sum_{i\lt j}u_i^4\right).
```

Summing only over these representatives gives the relative estimate

```math
   1-O\!\left(\frac dR+j e^{-\pi^2R/\|P\|_2^2}\right)
            \le c_j/\Theta_j\le 1 .                                      \tag{2}
```

Here $`\|P\|_2\le\|P\|_1\le2^dM(P)\le2^{m+1}`$, so the second error is $O_A(n^{-A})$ for any fixed $A>0$, uniformly over $j\le n$.

## Lifting the dual sum through full width

Poisson summation on $\mathcal L$ of covolume $1/p$ gives

```math
 \Theta_j=(\pi R)^{-j/2}\rho_R(\Lambda_x),\qquad
 \rho_R(\Lambda)=\sum_{z\in\Lambda}e^{-\|z\|^2/R},
```

where $`\Lambda_x=\{z\in\mathbb Z^j:\sum z_i x^i=0\bmod p\}`$. By the norm bound, inside the box $`\|z\|_\infty\le R`$ this agrees with the lattice $\Lambda_P$ of native multiples. Under either centered lattice Gaussian the moment generating function in a coordinate is bounded by $e^{Rt^2/4}$, including when the lattice is contained in a proper subspace. The probability of leaving the box is at most $2j e^{-R}$. Thus the two raw masses have ratio $1+O(j e^{-R})$ by comparing each to the shared mass inside. This bound uses relative Gaussian tails in each lattice.

On $\Lambda_P$, Poisson summation in dimension $j-d$ gives the main term $(\pi R)^{(j-d)/2}/D_j$. To bound the sum of nonzero dual terms, use the shift basis matrix $B$. The map $y\mapsto B^{\mathsf T} y$ takes the intrinsic dual lattice bijectively onto $\mathbb Z^{j-d}$, and $`\|B^{\mathsf T}y\|\le\|P\|_1\|y\|`$ by convolution. Hence the relative dual error is at most

```math
 \left(\sum_{k\in\mathbb Z} e^{-\pi^2 Rk^2/\|P\|_1^2}\right)^{j-d}-1
                   \ll_A n^{-A}
```

for every fixed $A$. Combining this with (2) gives uniformly for $d\le j\le n$,

```math
       c_j=\frac{1+O_\eta(d/R)}{(\pi R)^{d/2}D_j},\qquad
       q_j=\delta_j^{-1}\big(1+O_\eta(d/R)\big)\quad(j>d).              \tag{3}
```

The same estimates hold without the short ratio hypothesis at the reductions of any fixed nontorsion unit of measure less than two for all sufficiently large primes, with the strict margin from two depending on that unit.

At $j=n$, the Gram–Schmidt upper bound gives

```math
 H\le\ln\delta_n\le H+
              \frac{(d-1)H+(d/2)\ln n}{n-d}.
```

Together with (3) this proves the approximation in (1). The native binary fiber bound gives $n^{-1}\ln Y_n\ge I(H)\ge(1-e^{-2H})/2$. For an upper bound rescale each coordinate in the full archimedean embedding so its power bound $\max(1,|\sigma\alpha|)^{n-1}$ becomes $e^{(n-1)H/d}$, using factors of product one with complex pairs counted twice. Every two distinct rescaled algebraic integers have Euclidean distance at least $\sqrt d$ by the integral norm. All binary endpoints have norm at most $`\sqrt d\,n e^{(n-1)H/d}`$. Disjoint-ball packing in real dimension $d$ bounds their number by $(1+2n e^{(n-1)H/d})^d$, giving the other side of (1). [Gram–Schmidt estimate](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#finite-width-and-the-exact-benchmark-comparison) · [Native binary fiber bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## The short comparison keeps its strict sign

Let $\tau=1.1762808\ldots$ be the degree-ten Salem benchmark. If $q_m$ is in a fixed small neighborhood of $\tau^{-1}$ or exceeds it, the preceding argument applies, for example with $\eta=1/10$. The positive integers $D_m^2,D_{m-1}^2$ are at most $m^dM(P)^{2(m-1)}$ by the complementary-minor bound. The square $\tau^2$ is algebraic irrational since it has a conjugate on the unit circle. Substituting $\delta_m^2$ into its integer minimal polynomial and clearing denominators gives

```math
              |\delta_m^{-1}-\tau^{-1}|\ge e^{-O_\tau(m\ln(2m))}.
```

The error $O(m/R)$ in (3) is smaller, since $\ln R\ge\ln\ln n\ge m^2$. Thus $q_m$ lies strictly on the same side of $\tau^{-1}$ as $\delta_m^{-1}$ in this range. [Rational separation at the benchmark](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#finite-width-and-the-exact-benchmark-comparison)

If every nontorsion unit has measure at least $\tau$, the inequality $q_m<\tau^{-1}$ holds for every tested multiplier at every sufficiently large prime, by $\delta_m\ge M(P)$ and separation. Any fixed unit of measure $\mu<\tau$ supplies reductions on a positive-density set of split primes. Its marked roots have order at least $n$ eventually since $|N(\alpha^i-1)|\le 2^d\mu^i<p$ for $1\le i<n$. Formula (3) and the Gram–Schmidt bound at width $m$ give $q_m\to1/\mu>\tau^{-1}$ there. Hence the same strict test on a density-one set of primes is sufficient to exclude a first drop. More generally the limiting upper maximum of $q_m$ over these multipliers, on any density-one prime set, is $1/\inf_\alpha M(\alpha)$ over nontorsion units. For its upper bound use (3) whenever $q_m>3/5$ and note that the reciprocal infimum is at least $1/\tau>3/5$. For its lower bound apply the fixed-source argument to units of measure below two approaching the infimum. The uniform positive gap remains open.
