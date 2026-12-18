# Sums of powered multipliers in a winning binary partition class

At a dyadic width $m\ge100000$, let $p$ be the prime in the finite cyclic construction and $E\subset\mathbb F_p^\times$ a minimizing class of multipliers with the same labeled ordinary binary partition. Put $d=|E|$. The construction identifies $E$ with all the distinct reductions of the conjugates of one nontorsion unit $\alpha$. Its minimal polynomial $P$ minimizes $`2^{\deg P}\|P^{[m]}\|_1`$, where $P^{[m]}$ raises the roots to power $m$. Every winner has $d\le m$, $H=\log M(P)<0.163$ and distinct conjugates with nontorsion quotient. The original choice satisfies $\log p>4w^2\log(4w)$ for $w=8m\lceil\log_2(4m)\rceil$. All logarithms below are natural. [Finite cyclic construction](../2026-12-15/reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#a-finite-cyclic-calculation-of-the-dyadic-coefficient) · [Power stability of winners](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

For $d\ge10$ take a uniformly random ten-element subset $U\subset E$. Take each probability to be zero when $d<10$. Two tests in this prime have different conclusions.

- If $\Pr(\sum_{x\in U}x^{16}=17)>4/\log p$, the degree-ten benchmark attains the score at width $m$. Such a test passes at unbounded dyadic widths if and only if the benchmark has least Mahler measure. At every strict loss the probability is at most $4/\log p$ for **every** winning class.
- If $`\Pr(\sum_{x\in U}x\in\{-1,1\})>5/\log p`$, the tested winner has $d<800$. Passage at unbounded dyadic widths implies attainment of the Mahler minimum in degree below 800, hence a positive gap.

The probabilities use sums in $\mathbb F_p$ and the class is chosen before sampling. Both tests have probability one on the degree-ten benchmark class. The underlying scores do not yet give either lower bound on an unbounded sequence. There is also an unconditional sumset bound for the union of the first $R$ powers of an entire winning class, given below.

## Averaging at the original prime

Let $K$ be the splitting field of $P$ and fix one prime of $K$ above $p$. The roots of $P$ reduce to distinct scalars in $\mathbb F_p$. The decomposition group fixes each residue and therefore each root, so $p$ splits completely in $K$. Write $`G=\mathop{\mathrm{Gal}}(K/\mathbb Q)`$ and let reduction use the fixed prime. For any nonzero algebraic integer $v\in K$, with absolute logarithmic Weil height $h(v)$,

~~~math
 \Pr_{\sigma\in G}(\overline{\sigma v}=0)\le h(v)/\log p.                 \tag{1}
~~~

Indeed the number of these embeddings is at most the $p$-adic valuation of $N_{K/\mathbb Q}(v)$, whose log absolute value is at most $|G|h(v)$. Consequently one can apply (1) to any family of labeled configurations invariant under $G$, then average over the family. A uniform random relabeling by $G$ preserves its distribution. No independence of conjugate residues is needed.

## The power sixteen and the target seventeen

For the benchmark root $\tau>1$ the minimal polynomial is

~~~math
 P_0(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1 .
~~~

Newton's identities give the power sums at indices one through sixteen as

~~~math
 -1,1,2,1,4,4,6,1,2,6,10,4,12,8,7,17.
~~~

Changing every sign preserves the sixteenth power, and inversion permutes the roots. Thus the only ten-element choice on any benchmark class gives the target $17$.

Suppose instead there is a strict loss at $m$. Every winner has $d\ge56$ and $M(P)<\tau<6/5$. If ten distinct complex roots $u_i$ had $\sum_i u_i^{16}=17$, averaging this equality over $G$ would give $`17=(10/d)\mathop{\mathrm{Tr}}(\alpha^{16})`$, where the trace sums over the $d$ conjugates of $\alpha$. For any positive integer $a$,

~~~math
 |\mathop{\mathrm{Tr}}(\alpha^a)|\le d-1+M(P)^a.
~~~

In fact $\sum_i(\max(1,|\alpha_i|^a)-1)\le\prod_i\max(1,|\alpha_i|^a)-1$ by expanding a product of $1$ plus nonnegative terms. As $(6/5)^{16}<19$, this bounds the absolute value of the averaged trace by $10+180/56<17$. Every native difference $v=\sum_i u_i^{16}-17$ is therefore nonzero. It is integral and

~~~math
 h(v)\le\log27+160H/d<4 .
~~~

For the height estimate bound the absolute value at each embedding by $27\prod_i\max(1,|u_i|^{16})$, using integrality at the finite places. Applying (1) to the uniform ten-subset proves the strict-loss bound. When the benchmark attains the score, its own class passes. A strict loss persists at every later dyadic width. Conversely, a smaller fixed measure eventually causes a strict loss. This proves the first test, including the possibility of a tie at the tested width. [Benchmark comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) · [Persistence and the degree bound after a loss](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## The unpowered trace and an explicit degree cutoff

A native ten-element sum equal to $1$ or $-1$ gives $`|\mathop{\mathrm{Tr}}\alpha|=d/10`$ by the same transitivity argument. Fold each root outside the closed disk to $1/\overline{\alpha_i}$ and leave the remaining roots unchanged, writing $b_i$ for the resulting points. The folded discriminant bound with $\lambda=e^{-1/d}$ gives

~~~math
 \lambda\left|\sum_i b_i\right|^2
 \le d\big(\log(d+1)+1/2+2H\big).
~~~

Indeed the left side is the first term of $\sum_{k\ge1}\lambda^k|\sum_i b_i^k|^2/k$. Expanding the logarithmic kernel bounds the full sum by $`2(d-1)H-\log|\mathop{\mathrm{disc}}P|+(d-1)/2+d\log(d+1)`$. The discriminant is a nonzero integer. Unfolding costs at most $2\sinh H$, since $\sum_{|\alpha_i|>1}\log|\alpha_i|=H$ and $\sinh$ is superadditive on the nonnegative reals. Thus

~~~math
 \frac{|\mathop{\mathrm{Tr}}\alpha|}{d}
 \le \sqrt{\frac{e^{1/d}(\log(d+1)+1/2+2H)}{d}}+\frac{2\sinh H}{d}.
~~~

For $H\le0.163$ the right side is below $1/10$ at $d=800$ and decreases with $d\ge800$. For example use $\log801<6.69$, $e^{1/800}<1.002$ and $2\sinh(0.163)<0.33$. Hence for $d\ge800$ both differences $\sum_i u_i\pm1$ are nonzero and each has height at most $\log11+10H/d$. By (1) the total hit probability is less than $5/\log p$. If a bounded-degree winner occurs at unbounded widths, finitely many polynomials occur by the coefficient bounds at bounded degree and measure. One occurs infinitely often, and its normalized log scores converge both to its own log measure and to the infimum. This proves attainment for the unpowered test. [Folded discriminant kernel](../2026-12-15/separated-conjugates-in-a-prescribed-angular-interval.md#the-discriminant-bounds-a-smoothed-angular-energy) · [Attainment from a bounded winning degree](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

## Sums across several powers of the entire class

Let $R\ge1$ and $`A_R=\{x^a:x\in E,\ 1\le a\le R\}`$. For each fixed positive integer $J$ there is $\eta_J>0$ such that whenever $RH/d\le\eta_J$, the $J$-fold sumset at the original prime satisfies

~~~math
 |J A_R|\ \ge
 \ \frac{N}{1+(N-1)\big(\log(2J)+2JRH/d\big)/\log p},
 \qquad N=\binom{dR+J-1}{J}.                                            \tag{2}
~~~

The sumset permits repetitions. In particular for all sufficiently large winning degrees, $|E+E|\ge(1-O((\log m)^{-3}))d(d+1)/2$. This uses $H<0.163$, $d\le m$ and the original lower bound for $\log p$. More generally almost all the possible $J$-multisets give distinct sums when $N=o(\log p)$ and $RH/d\le\eta_J$.

To prove (2), label the native entries by $(i,a)$, with value $z=\alpha_i^a$. Their heights are at most $u=RH/d$. The ratio between any two distinct labels is nontorsion. A torsion ratio would give equal absolute logarithmic heights, hence equal exponents, and then the quotient of the two original roots would be torsion.

For fixed $s$, any $s$ distinct such labels are linearly independent over $\mathbb Q$ once $u$ is sufficiently small in terms of $s$. To see this set $v_i(\sigma)=\sigma z_i/|\sigma z_i|$. For every nontorsion quotient of height at most $2u$, Bilu's theorem gives an absolute first angular moment tending uniformly to zero as $u\downarrow0$. Uniformity follows by applying the one-dimensional theorem to any contrary sequence. A nontorsion sequence on the one-dimensional torus is strict because every proper algebraic subgroup is finite torsion. Thus the off-diagonal means $\mathbb E_\sigma[v_i\overline{v_j}]$ tend uniformly to zero. The diagonal entries are one, so for any real coefficients with $\sum_i c_i^2=1$ the mean of $|\sum_i c_iv_i|^2$ is at least $1/2$ for small $u$. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

Suppose a rational dependence holds, and normalize its coefficients this way. It holds at every embedding. Each unit $z_i$ has $\mathbb E_\sigma|\log|\sigma z_i||=2h(z_i)$. Outside an exceptional fraction at most $2s u^{2/3}$, all radial logarithms have absolute value at most $u^{1/3}$. On this complement the absolute value of the phase sum is at most $\sqrt{s}(e^{u^{1/3}}-1)$ by subtracting the vanishing sum. Everywhere it is at most $\sqrt{s}$. This gives a mean square tending to zero, a contradiction.

Take $s\le2J$. Two different $J$-multisets of labels now have different native sums. Their integral difference has height at most $\log(2J)+2Ju$. Draw two independent uniform multisets. Their labels agree with probability $1/N$. On the other pairs, (1) bounds the probability of reduced agreement after simultaneous averaging over $G$. This relabeling preserves the joint sampling law. The reciprocal collision probability bounds the support below by Cauchy–Schwarz, giving (2). The bound controls additive coincidences inside a winning class. An upper bound on its size of order $m/(\log m)^4$ remains open.
