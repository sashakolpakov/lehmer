# From coarse phase tests to ordinary binary entropy on rows

## A test using the mean square on a mask

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)\to0$. Take a finite nonempty $A\subset\mathbb Z$. For a Haar character of the additive group $\mathbb Z[\alpha]$ write $`\chi(\alpha^i)=\mathrm e(x_i)`$ where $\mathrm e(x)=\exp(2\pi\mathrm i x)$. Use distance to the nearest integer. Suppose

~~~math
   \Pr\left(\sum_{i\in A}\|x_i\|^2\le \eta|A|\right)
                       \ge \exp(-(1+\omega)H|A|),
                    \qquad \eta,\omega\ge0 .                         \tag{1}
~~~

For any integer $m\ge1$ use the notation

~~~math
    y=\alpha^m,\qquad e=[\mathbb Q(\alpha):\mathbb Q(y)],
    \qquad p=m/e,\qquad b=\ln M(y)=pH,\qquad
    A_r=\{j:r+mj\in A\},\quad 0\le r\lt m .
~~~

The effective factor $p$ need not be prime. Let $`C_y(V)`$ be the minimum of $`\ln\det M+u(|V|-\mathrm{rank}\,M)`$ over all lattices of integral relations between $y^j$ for $j\in V$, with $u=\ln\sqrt2$ and covolume in the span. Put $`Y_r=\sum_{j\in A_r}X_j y^j`$ for independent fair bits and use Shannon entropy in nats.

**Theorem.** Suppose $b\to0$, $\epsilon=(H+\eta)/b\to0$ and $\omega\to0$. Put $\Delta=\omega+\epsilon\ln(1/\epsilon)$. Then

~~~math
 \boxed{\begin{aligned}
          0\le \sum_r C_y(A_r)-b|A|&\ll \Delta b|A|,
          \\ \sum_r \mathsf H(Y_r)&=(1+O(\Delta)+o_{b\to0}(1))\,b|A|.
 \end{aligned}}                                                       \tag{2}
~~~

The first bound also bounds, up to an absolute factor, the sum of the codimensions of the minimizing lattices. All bounds are uniform. In particular we can start with the [sets predicting a return](#at-the-minimizing-prime), for which the phase test is known without a prescribed speed of convergence. The input entropy there uses sparse draws with binomial digits. The output in (2) uses a fair bit at every position of each row.

### Proof of the row estimate

Write

~~~math
 f_t(A)=-\ln\int\exp\left(-t\sum_{i\in A}(1-\cos(2\pi x_i))\right)d\chi.
~~~

Take $t=C\ln(1/\epsilon)/p$ for a sufficiently large absolute $C$. Thus $t\to0$ since $1/p\le\epsilon$, while $pt\to\infty$. We have

~~~math
   (1-O(\epsilon))\frac1p\sum_r C_y(A_r)
     \ \le\ f_t(A)
     \ \le\ (1+\omega)H|A|+2\pi^2t\eta|A|.                            \tag{3}
~~~

For the lower bound take $e$ consecutive residues modulo $m$ with a uniformly random starting point. Their powers form a basis over $\mathbb Q(y)$ by translating a power basis and adjusting by factors of $y$. The restrictions of Haar measure to the corresponding additive subgroups $\alpha^r\mathbb Z[y]$ are independent Haar characters since the subgroups form a direct sum. Each row is chosen with probability $1/p$. Average the exponent with coefficient $pt$ on the chosen rows and use convexity of the log integral of the exponential. This gives the average of the separate negative log integrals as a lower bound. The [large parameter comparison (4)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters) at $pt$ gives a relative loss $O(\exp(-cpt))=O(\epsilon)$ on their lattice costs. The upper bound follows from (1) and $`1-\cos(2\pi x)\le2\pi^2\|x\|^2`$.

For a minimizing lattice of codimension $`k_r`$ on row $r$, its log determinant is at least $`b(|A_r|-k_r)`$ by the [leading coefficient bound](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#a-finite-inequality-for-integer-relations-at-any-stride). Hence its excess over $`b|A_r|`$ at price $u$ is at least $`(u-b)k_r`$. This proves the first assertion by (3), since $t\eta/H\ll\epsilon\ln(1/\epsilon)$.

For the entropy upper bound use the [projection argument](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) on all coordinates of the row. It gives
$`\mathsf H(Y_r)\le\ln\det M_r+O(k_r)`$.
Indeed the optimizer $`M_r`$ is saturated by torsion freeness and optimality. Projection off its span determines the sum and gives a lattice of covolume $`1/\det M_r`$ by basis completion. Adding uniform noise on a Voronoi cell gives differential entropy equal to the discrete entropy of the projection minus $`\ln\det M_r`$. Both the projected bits and the noise have total variance $`O(k_r)`$, for the noise by projecting a uniform centered unit cube and taking the nearest representative modulo the lattice. The Gaussian entropy bound proves the claim. In the other direction the [truncated Gaussian bound for ordinary powers](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) gives negative log peak at least $`(1-o_{b\to0}(1))b|A_r|`$, since deleting predecessors can only increase determinant increments. This proves (2).

## Ordinary support sizes on the rows

Under the hypotheses of (2) we also have

~~~math
 \boxed{\displaystyle
     \sum_r \ln|\mathrm{supp}\,Y_r|
        =(1+o(1))b|A|
        \qquad\text{if }\Delta\ln(1/b)=o(1).}                         \tag{2a}
~~~

This includes every $b\to0$ satisfying $b\ge\sqrt{H+\eta+\omega}$, since then $\epsilon\le b$, $\omega\le b^2$ and $\Delta\ll b\ln(1/b)$.

Fix a row with $N$ sites, lattice $`M_r`$ and codimension $`k=k_r`$. As before project off its span. Write $V$ for the $k$ by $N$ projection matrix in orthonormal coordinates in the image and let $Z=V[0,1]^N$. The number of sums is at most the number of projected lattice points in $Z$. A fundamental region for this lattice can be chosen inside $Z$. Indeed take the half-open parallelepiped of any $k$ independent columns. They generate a sublattice of finite index, so the parallelepiped contains representatives for all classes modulo the projected lattice. Keep the lexicographically first representative of each class there, a measurable selection since only finitely many lattice translates meet the bounded parallelepiped. Place a translate of this region at each lattice point in $Z$. They are disjoint in $2Z$, giving

~~~math
    |\mathrm{supp}\,Y_r|
        \le 2^k \det M_r\, \mathrm{vol}_k(Z)
        \le 2^k \det M_r\,\binom Nk^{1/2}.
~~~

In fact the volume is the sum of absolute $k$ by $k$ minors of $V$. This follows by adding one segment at a time. A nonzero segment increases volume by its length times the volume of the orthogonal projection of the previous sum of segments onto its perpendicular hyperplane, by slicing along the segment. Induction starting with volume one in dimension zero gives the formula, with zero segments discarded. Now apply Cauchy–Schwarz and Cauchy–Binet using $`VV^{\mathsf T}=I_k`$. The bound includes $k=0$.

Writing $`k_*=\sum_r k_r\ll\Delta b|A|`$, the product of the binomial coefficients is at most $`\binom{|A|}{k_*}`$ by counting subsets with prescribed row sizes. Its log is $`O(\Delta b|A|\ln(1/(\Delta b)))`$ by the usual binomial bound, also valid for $`k_*=0`$. Thus (2) bounds the sum of the log support sizes above by $`b|A|(1+O(\Delta\ln(1/(\Delta b))))`$. This relative error tends to zero by the extra hypothesis and $\Delta\ln(1/\Delta)\to0$. The Shannon estimate in (2) gives the lower bound.

## Which Fourier coefficients are tested

Now assume exponent gcd one at $\alpha$, and that no nontorsion unit of at most its degree has log measure at most $H/2$. For odd $m$ let $a$ be the exponent gcd of $y$, $\gamma=y^a$, and
$`A_{rs}=\{k:s+ak\in A_r\}`$ for $`0\le s<a`$. Put $\mathcal Q(b)=\exp(c b^{-1/3}\ln(1/b))$ for sufficiently small absolute $c>0$. Then

~~~math
 H\sum_{r,s}\max_{\substack{2\le q\le\mathcal Q(b)\\v\not\equiv0\bmod q}}
              \left|\sum_{k\in A_{rs}}\mathrm e(vk/q)\right|
                \ll\Delta H|A| .                                     \tag{4}
~~~

Indeed $p$ is odd by the [degree calculation for an odd stride](independent-tests-on-the-rows-of-an-odd-stride.md#a-rank-gain-for-every-power-of-the-new-unit). The lattice cost at $y$ splits additively over these subrows, and each maximum times $b$ is bounded by a constant times $`C_\gamma(A_{rs})-b|A_{rs}|`$ by the [periodic lattice estimate there](independent-tests-on-the-rows-of-an-odd-stride.md#applying-the-periodic-lattice-estimate). Sum and use (2).

In particular choose any $g\to0$ with $H+\eta=o(g)$. The [prime stride count](independent-tests-on-the-rows-of-an-odd-stride.md#many-primes-need-no-further-splitting) gives two distinct primes $m\in[g/H,4g/H]$ with $e=a=1$. For each tested nonzero frequency at least one has $mv\not\equiv0\bmod q$. Using (4) on that stride yields

~~~math
  \max_{\substack{2\le q\le \mathcal Q(4g)\\v\not\equiv0\bmod q}}
      \frac1{|A|}\left|\sum_{i\in A}\mathrm e(vi/q)\right|
   \ll \omega+\frac{H+\eta}{g}\ln\frac{g}{H+\eta}.                     \tag{5}
~~~

Thus any cutoff with $`\ln q_0=o((H+\eta)^{-1/3}\ln(1/(H+\eta)))`$ gives $o(1)$ uniformly by taking $g/(H+\eta)$ to infinity sufficiently slowly. For example $\eta=o((\ln(1/H))^{-3})$ suffices for every fixed polynomial cutoff in $1/H$.

## At the minimizing prime

Assume failure of uniform growth and use the [retained minimizing inputs](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) at width $n$, prime $P$ and multiplier $x$. For the lift $\alpha$ of degree $d$ we have $d\ln(4n)=o(nH)$, $H\sim s=S/n\to0$, where $S$ is the full log binary count. The [exponent and height hypotheses](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs) hold.

On $A\subseteq[0,n)$ one can also take (1) with phases $`x_i=z x^i/P`$ for uniform $z\bmod P$, using representatives of the residues. Indeed the exponential integral in (3) is the return probability for independent Poisson counts of mean $t$ at the sites with independent fair signs on the occurrences. At most $n$ occurrences give identical return tests at the unit and the prime. A nonzero value at the unit has absolute norm at most $`\exp(nH+d\ln(2n))<P`$. The remaining Poisson tail is at most $e^{-n}$ eventually since $t\to0$. Hence (3) holds with an extra $O(e^{-n/2})$ on the upper bound for $`f_t`$ by subtraction before taking logs. This is negligible compared to $`\epsilon H|A|`$ since $\epsilon\ge H$ eventually and $nH\to\infty$. Each ordinary row entropy and support size in (2) and (2a) is also unchanged at the prime, replacing $y$ by $x^m$, by the same norm bound after multiplying by $x^r$ for the original positions.

For a mask $A$ let $`h_K(A)`$ be the expected Shannon entropy given independent Poisson counts of mean $s$ on its sites, with each occurrence contributing an independent binomial digit $(K,1/2)$ times its power of $\alpha$. Suppose $K\to\infty$, $`|A|\asymp n`$ and

~~~math
                  h_K(A)\le s|A|+o(S).                               \tag{6}
~~~

This holds uniformly on the [predicting family](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#from-low-entropy-to-local-equidistribution), also on bounded unions and intersections of its cyclic translates and intervals of resulting size comparable to $n$. The [character estimate (14)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#one-character-for-many-tests-of-membership) gives (1) with $\eta,\omega=o(1)$, uniformly by subsequences. Indeed $`\sin^2(\pi x_i)\le1-|\cos(\pi x_i)|^{2K}`$ and $`\sin^2(\pi x_i)\ge4\|x_i\|^2`$. Thus (2) holds throughout the range $H+\eta=o(b)$, $b=o(1)$. In particular for every $g$ as in (5) this includes every prime stride in $[g/H,4g/H]$, since the [degree loss at a prime divides that prime](independent-tests-on-the-rows-of-an-odd-stride.md#a-rank-gain-for-every-power-of-the-new-unit) and full loss contradicts exponent gcd one.

The present prediction argument gives no specific rate for $\eta$. Thus (5) need not reach beyond the [earlier total variation range](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs) for those sets. The ordinary entropy and lattice assertions (2) need no extra rate.

## A local overlap test at growing log measure

There is a further restriction under (6) in the opposite range $b\to\infty$. Take any fixed $\delta\in(0,1/2)$ and all strides with $b\le(1/2-\delta)\ln K$. Use the [shift probability](shift-invariance-of-the-sets-predicting-a-return.md#one-family-of-shifts-for-every-predicted-set) $`\nu_m(j)=v_j^2(e^{2b}-1)`$ on positive integers from the contracting projection of $y$. Put

~~~math
           \theta_i=\sum_{j\ge1:\ i+mj\in A}\nu_m(j).
~~~

For every fixed $\tau>0$ we have, uniformly as $b\to\infty$,

~~~math
       \boxed{\displaystyle
          \#\{i\in A:\theta_i\le e^{-\tau b}\}=o(|A|).}              \tag{7}
~~~

Thus for each such stride almost every site has at least $\exp(-o(b))$ probability of staying in the mask under the forward shift. The [comparison through the original shift law](comparing-shift-laws-for-a-unit-and-its-powers.md#all-powers-of-bounded-log-measure) gives near invariance when $`b\sqrt{D_1(A)}\to0`$. Here (7) requires no rate for that error.

For the proof put $`w_i=|\cos(\pi x_i)|^{2K}`$ and use the [truncated Gaussian function](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) to define

~~~math
 r_i=\tfrac12\ln(1+(e^{2b}-1)/\theta_i),\qquad
 \phi_i=\Phi_{\pi^2 K}(r_i),
 \quad r_i=\infty\ \text{if }\theta_i=0.
~~~

On any subset of a row, ordered by decreasing position, the Gaussian increment at $i$ is at least $`r_i`$ by [testing the contracting functional](packing-near-minimal-masks-by-the-cost-of-gaps.md#two-costs-from-the-same-prediction). Hence the integral of the product of the $`w_i`$ on that subset is at most the product of $`e^{-\phi_i}`$ there. Using $`e^{\phi_i w_i}\le1+(e^{\phi_i}-1)w_i`$, expanding on a random consecutive basis of rows as in (3), and averaging by convexity gives

~~~math
      \ln\int\exp\left(p^{-1}\sum_{i\in A}\phi_i w_i\right)
                                  \le p^{-1}|A|\ln2 .
~~~

We claim

~~~math
   \frac{h_K(A)}{s|A|}
       \ge 1+\ln(H/s)+\frac1{|A|}\sum_{i\in A}\ln(\phi_i/b)
                            -\frac{H\ln2}{sb}.                     \tag{8}
~~~

Repeat $A$ in $N$ disjoint copies translated by multiples of $m$ with the gaps tending to infinity at fixed $N$. The entropy is at most $`Nh_K(A)`$ by subadditivity. In the integral bound use for each original $i$ the minimum $`\phi_i'`$ over its copies, computed on the combined set. This tends to $`\phi_i`$ as the gaps tend to infinity by summability of $`\nu_m`$. Write $`W_i`$ for the mean of $w$ on those copies. Conditioning on the Poisson total $`R_i`$ over the copies of each $i$, the mean collision probability of the digit sum given the detailed counts is $`\int\prod_i W_i^{R_i}`$ by independent uniform placement and orthogonality. Jensen gives its negative log as a lower bound for the mean conditional entropy. Use

~~~math
       R_i\ln W_i\le \lambda_i W_i+R_i(\ln(R_i/\lambda_i)-1),
                    \qquad \lambda_i=N\phi_i'/p .
~~~

The displayed integral bound and $`\mathbb E[R_i\ln(R_i/(Ns))]\le1`$ by $\ln u\le u-1$ give (8) after division by $`Ns|A|`$, first sending the gaps to infinity and then $N$ to infinity. This is the [row conditioning argument](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#conditioning-on-the-counts-in-each-row) with individual weights.

Finally $`\phi_i\ge\min(r_i,(\ln K)/2)-O(1)`$ by monotonicity and the [truncation formula](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) up to $(\ln K)/2$. Thus every $`\phi_i\ge b-O(1)`$, and on the set in (7) we have $`\phi_i\ge(1+c_{\delta,\tau})b`$ eventually for some $`c_{\delta,\tau}>0`$. Now (6) and (8) prove (7).

The bounds allow $s\to0$. In particular the factors $p=b/H$ in (2) diverge, so summing the ordinary row entropies does not by itself recover a bound of order $`H|A|`$ for the original mask.
