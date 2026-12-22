# The longest aligned run and its logarithmic deficit

We prove an upper bound on the length of an aligned run of multipliers in every eligible prime cycle. For a fixed sufficiently large period, fewer than one in every $n$ nonzero frequencies reach one quarter of the bit length **minus a logarithmic term**. Any violation at a specified logarithmic deficit forces a lift from an explicit bounded range of degrees. The remaining question is whether one fixed spacing works for arbitrarily large constants in the deficit.

## The finite experiment

Take an $n$-bit prime $p$ and $x$ of order at least $n$. Put $m=\lfloor n/2\rfloor$ and use

~~~math
 \mathcal B_t=\{y\in\mathbb F_p:\ \|yx^i/p\|\le n^{-10}\ (0\le i\lt t)\},
 \qquad
 E_q=\left\{(1-x)\sum_{j=0}^{\lfloor n/q\rfloor-1}
                        c_j x^{qj}:\ c_j\in\{0,\pm1\}\right\}
~~~

for an integer $q\ge2$. The norm signs denote distance to the nearest integer. Each member of $`E_q`$ is a difference of two sums on equally large disjoint subsets, using one pair of consecutive sites per period.

For a frequency $\xi\ne0$, a run through $L$ means there exists one $b\ne0$ such that

~~~math
                 x^j b\in E_q,\qquad \xi x^j b\in\mathcal B_m
                          \quad(0\le j\le L).                        \tag{1}
~~~

Each shift may use a completely different representation in $`E_q`$. Put $`P_q(L)`$ equal to the fraction of nonzero frequencies admitting a run. For $A>0$ put

~~~math
                  L_A=\left\lfloor\frac{n-m}2-A\ln n\right\rfloor .
~~~

All assertions at $`L_A`$ use sufficiently large $n$ for fixed $q,A$.

**Unconditional bound.** For each fixed $q\ge10^6$ and $`0<A\le q/5`$, at every sufficiently large input,

~~~math
                            P_q(L_A)<1/n .                            \tag{2}
~~~

In fact for all sufficiently large fixed $q$ this holds up to $A=\exp(c q^{1/3}\ln q)$ for an absolute $c>0$.

**Finite degree obstruction.** At any fixed $q\ge10^6$ and $A>0$, if $`P_q(L_A)\ge1/n`$ at arbitrarily large inputs, then eventually every such input is the reduction of a nontorsion unit with

~~~math
               \boxed{\displaystyle 0\lt H\le10/q,\qquad d\le 3A/q,}   \tag{3}
~~~

where $H$ is its log Mahler measure and $d$ its degree. Consequently the possible minimal polynomials are a finite list at fixed $q,A$. The degree cutoff is allowed to grow with $A$.

**Open assertion.** There exists one fixed integer $q\ge10^6$ for which, for **every** fixed $A>0$, at infinitely many bit lengths $n$, every eligible input satisfies $`P_q(L_A)<1`$. Equivalently, one may ask for (2) with those quantifiers. Each version is equivalent to uniform exponential growth of ordinary subset sums.

We will also show that if growth fails, at each fixed $q$ there are inputs at every sufficiently large bit length where the transition from every frequency to fewer than half takes place at a computable logarithmic deficit up to a bounded error in length. Even simultaneous polynomial multiples of $b$ are permitted.

## A short lift forced by many runs

Let $`L=L_A`$ and $t=m+L\sim3n/4$. For a run, $`\xi b\in\mathcal B_t`$ because the consecutive intervals cover the full length. If $`P_q(L)\ge1/n`$, summing over $\le3^{n/q}$ choices of $b$ gives

~~~math
               \ln(p/|\mathcal B_t|)\le (n/q)\ln3+O(\ln n).
~~~

Each such aligned frequency gives a sum of phases of modulus at least $t-1$ on the first $t$ positions. The [uniform comparison (1)](../2026-12-19/the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#the-finite-comparison) therefore bounds the lattice cost

~~~math
       B=\min_{U\subseteq\Lambda_t}
          \left\{\ln\det U+(t-\mathop{\mathrm{rank}}U)\tfrac12\ln t\right\}
                     \le 2n/q                                       \tag{4}
~~~

eventually. Here $`\Lambda_t`$ is the integer kernel of evaluation at $x$ on coefficient lists of length $t$. Determinants are Euclidean covolumes in the spans.

For clarity, we spell out the needed [common divisor argument](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase). Choose a greatest-rank minimizer $U$, with codimension $k\le2B/\ln t$. Use the same coefficient $\tfrac12\ln t$ in the cost at width $2t$. Two disjoint copies give cost at most $`2B<\ln p`$. The greatest-rank minimizer there contains every shift of $U$ fitting that width by the variational inclusion property at the link. It is saturated in the full integer lattice, since it is primitive in the kernel by minimality and any further saturation has index $p$.

The rows of $U$ use both endpoints, by maximality under shifts inside the same width. Their primitive gcd $G$ lies in the rational span of their shifts at width $2t$. Indeed after division by $G$ take a divided row of maximal degree $t-1-\deg G$. Modulo this row the other rows generate the unit ideal, so coefficients of degree less than that maximal degree suffice for them. The remaining multiple of the maximal row fits too. The constant-row case is immediate. Hence $G(x)=0$ by saturation. Take an irreducible factor $P$ vanishing at $x$. Its degree $d$ is at most $k$, since every row of $U$ is a multiple. Orthogonalizing a lattice basis in order of increasing distinct degrees after unimodular row elimination gives

~~~math
        \ln M(P)\le\frac{\ln\det U}{t-k}.
~~~

Each residual polynomial has leading coefficient a nonzero integer and remains divisible by $P$ over the reals, so Jensen and Parseval give the required lower bound on its coefficient norm.

It follows from (4) that $P$ gives a unit and

~~~math
                   d\ln n\le 6n/q,\qquad H=\ln M(P)\le10/q .         \tag{5}
~~~

Indeed a nonzero integer end coefficient of magnitude at least two would give measure at least two, and $P$ cannot be $T$. The factor cannot be cyclotomic. Its conductor would equal the order of $x$, since the conductor is prime to $p$ by $`d<p-1`$. Pad the rows to that order. Their log covolume per rank would be too small, since $`\ln\det U/(t-k)<(\ln 2)/68`$. This contradicts the [full cycle bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). Write $\beta$ for a root of $P$.

## Each shift counts twice

By (5), all relations of width at most $2n$ with coefficients bounded by $2n^{10}$ hold at $\beta$ if they hold at $x$. A nonzero native value would have absolute norm bounded by $`(4n^{11})^d e^{2nH}<p`$, whereas reduction to zero forces divisibility by $p$.

If $b$ is possible in (1), both $b$ and $x^L b$ have signed representatives of width $n$. Denote the first native value by $u$. The other native reading must equal $\beta^L u$. Consequently in each embedding $z$ of $\beta$ we have

~~~math
      |u(z)|\le n\max(1,|z|^{n-L}).
~~~

Use the first representative at contracting and neutral roots, and the second at expanding roots. By [norm packing](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) there are at most $(6n)^d e^{(n-L)H}$ possibilities for $b$.

For a bound in the opposite direction put $r=\lfloor n^9/100\rfloor$. Form the readings

~~~math
          r u+\sum_{i=0}^{d-1}v_i\beta^i,\qquad 0\le v_i\lt r,\quad
                  u\in\left\{\sum_{i\lt t}a_i\beta^i:a_i=0,1\right\},
~~~

where the sum in $u$ starts at zero. The $`v_i`$ are integers. They are recovered by reduction modulo $r\mathbb Z[\beta]$. Hence this set has size at least $r^d e^{tH}$ by the [binary lower bound (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums), valid since $H\le10/q$. The same holds in the prime field by the norm estimate above. For $`y\in\mathcal B_t`$ each of the corresponding phases in turns has distance at most $(t+d)r n^{-10}\le 1/50$ from zero. By orthogonality on this set of distinct readings,

~~~math
                      |\mathcal B_t|/p\le 2 r^{-d}e^{-tH}.
~~~

For each $b$ multiply by the fraction of frequencies in $`\mathcal B_t`$ and sum. This gives

~~~math
   \boxed{\displaystyle
       \ln P_q(L)\le (n-m-2L)H-8d\ln n+O(d).}                         \tag{6}
~~~

One $L$ occurs in the bound for the supporting digits, the other in the required length of alignment.

When $`P_q(L_A)\ge 1/n`$, (6) forces $(8d-1)\ln n\le 2AH\ln n+O(d)$. Since $8d-1\ge7d$, using (5) gives $d\le 3A/q$ eventually. This proves (3). The coefficients of $P$ have absolute values bounded by $2^d e^{10/q}$ by elementary symmetric functions. For $A\le q/5$ there is no possible positive degree. For large $q$, (5) and the [degree lower bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) imply $\ln d\gg q^{1/3}\ln q$. Indeed $d$ must first tend to infinity by finiteness at bounded degree. Then $(\ln d)/\ln\ln d\gg q^{1/3}$, which gives the assertion. This proves the larger unconditional range as well.

## The coefficient at fixed degree

For any fixed lift in (5), let $\nu$ be the number of neutral conjugates. If there is even one run with $L\ge1$, then $\mathbb Q(\beta^q)=\mathbb Q(\beta)$. Indeed the readings of $b$ and $xb$ both belong to $(1-\beta)\mathbb Z[\beta^q]$ natively, and their ratio is $\beta$.

For $0\le L\le n-m$ set

~~~math
                  R_L=\exp((n-m-2L)H)n^{\nu-10d}.
~~~

For a fixed lift as in (5) the mean number of nonzero witnesses $b$ per nonzero frequency satisfies

~~~math
                          \mathbb E_\xi \#\{b\}\ll_\beta R_L.         \tag{7}
~~~

This holds even enlarging $`E_q`$ to all signed sums on the full list. In fact the embedding bounds on $u$ use a constant in place of $n$ off the unit circle by geometric summation. Thus the first count is $`O_\beta(e^{(n-L)H}n^\nu)`$. By the [fixed-unit calculation (5)](the-first-width-where-scaled-copies-of-one-frequency-set-cover.md#counting-the-aligned-frequencies), with $t=m+L$ in place of $m$, the alignment probability is comparable to $n^{-10d}e^{-tH}$. The calculation applies uniformly since $m\le t\le n$.

Consequently (3) can be supplemented by
$10d-\nu-1\le2AH$ on the surviving list, and by $10d-\nu\le2AH$ if the fraction in question is bounded below by a fixed positive constant. Otherwise the fixed-unit bound contradicts the stipulated fraction for large $n$. There are only finitely many polynomials by (3), so each can be treated separately.

### Every bounded polynomial of shifts at once

Fix integers $K\ge1$ and $Q\ge2$. Suppose the unit has no quotient of distinct conjugates a root of unity and $KQH\le 1/80000$. Now require that for **every** integer polynomial $P$ of degree at most $L$ with $`\sum|P_i|\le K`$,

~~~math
      P(x)b\in \bigcap_{q=2}^{Q} E_q,\qquad
                             \xi P(x)b\in\mathcal B_m.               \tag{8}
~~~

Zero readings are allowed for the products. We still require $b\ne0$. Then **each** frequency has at least $`c_{\beta,K,Q} R_L-1`$ distinct witnesses. In particular at $K=1$, for each fixed $q\le Q$, the last $L$ for which every frequency has a run through $L$ is

~~~math
             \boxed{\displaystyle
                   \frac{n-m}2-\frac{10d-\nu}{2H}\ln n
                                          +O_{\beta,K,Q}(1).}       \tag{9}
~~~

The same formula holds for the stronger requirement (8). For any fixed fraction in $(0,1)$ the last length attaining that fraction also satisfies (9), by (7). At lengths exceeding the center of (9) by a quantity tending to infinity the fraction tends to zero.

To prove the lower bound take $a=n-L-Q$. For each $2\le q\le Q$ and $`0\le h<Kq`$, use the binary sumset $`Y_{q,h}`$ on the positions in $[0,a)$ congruent to $h$ modulo $Kq$. By [the volume bound (4)](the-first-width-where-scaled-copies-of-one-frequency-set-cover.md#counting-the-available-sums) at the power $\beta^{Kq}$ each has cardinality at least $`c_{\beta,K,Q} e^{aH}n^\nu`$, uniformly since $a\ge m-Q$. By the [common shift argument](the-first-width-where-scaled-copies-of-one-frequency-set-cover.md#a-common-multiplier-at-several-periods), a set $V$ of at least this order of magnitude of ordinary binary sums on $[0,a)$ satisfies

~~~math
                         V-V\subseteq\bigcap_{q,h}(Y_{q,h}-Y_{q,h}).
~~~

Indeed translate each constraint independently by a uniform signed reading of width $a$. Each binary sum satisfies each constraint with probability bounded below by a fixed positive constant. Take a realization with at least the mean number satisfying all of them.

Pack the centers $(1-x)\xi v$ for $v\in V$ against the alignment set of length $m+L$ with radius $n^{-10}/(2K)$. By the proof of (5) there, the density is comparable to $n^{-10d}e^{-(m+L)H}$ with constants depending on $\beta,K$. A point covered by at least the mean number of translates gives, by subtracting one label from all the others, at least $`c_{\beta,K,Q}R_L-1`$ distinct nonzero $`b=(1-x)(v-v_0)`$ with $\xi b$ aligned on $m+L$ sites at radius $n^{-10}/K$. This implies the alignment in (8) by the triangle inequality.

To check the representations, expand $P$ as a list of at most $K$ signed monomials, repeating exponents as necessary. For fixed $q$, assign these monomials distinct output classes among $0,q,\ldots,(K-1)q$ modulo $Kq$. For a monomial of degree $j$ assigned class $v'$, represent $`v-v_0`$ on the input class $v'-j$ modulo $Kq$. After shifting by $j$ all the used positions are multiples of $q$ and the classes are disjoint. They lie below $a+L=n-Q$, so their whole pairs fit in the complete periods in the definition of $`E_q`$. Thus no coefficient exceeds one in absolute value before taking the common factor $1-x$. This proves (8) and (9).

## Why a single period suffices

Under uniform exponential growth, for some absolute $c>0$ the binary count at width $n$ is at least $e^{cn}$. By the [orthogonality estimate on the first half](the-first-width-where-scaled-copies-of-one-frequency-set-cover.md#what-is-guaranteed-at-every-input), the fraction with a run even at $L=0$ is exponentially small for any fixed $q$ large enough that $`(\ln3)/q<c/2`$.

If growth fails, fix any $Q\ge10^6$ and any $K\ge1$. By the [selection of a fixed unit and its prime reductions](the-first-width-where-scaled-copies-of-one-frequency-set-cover.md#the-quantifiers-for-the-growth-problem) there is a unit as needed for (8), with a suitable reduction at every sufficiently large bit length. Choose $A>(10d-\nu)/(2H)$ once for this unit. Then (9) gives $`P_Q(L_A)=1`$ at those inputs, even with (8). This proves the asserted equivalences.

The bound (3) cuts off the degrees separately for each proposed allowance. It gives no bound independent of $A$, which would be needed to conclude by checking one finite list.
