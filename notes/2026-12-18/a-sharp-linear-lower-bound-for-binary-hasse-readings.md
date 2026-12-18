# A sharp linear lower bound for binary Hasse readings

For an odd prime $p$, write $n=\lceil\log_2p\rceil$ and choose $x\in\mathbb F_p^\times$ of order at least $n$. Let $U$ be a uniformly random binary polynomial of degree below $n$, including zero. For $t\ge1$ take its remainder $W_t$ modulo $(T-x)^t$ over $\mathbb F_p$. This records the first $t$ Hasse derivatives including the ordinary value. Put
~~~math
    Y_t=|\mathop{\mathrm{supp}}W_t|,\qquad
    a_1=-\frac1n\ln\max_y\Pr(W_t=y),\qquad
    a_2=-\frac1n\ln\Pr(W_t=W'_t)
~~~
with $W'_t$ an independent copy. The subscripts on $a_1,a_2$ refer to the two probabilities at the **same** depth $t$. We have $a_1\le a_2\le\min(2a_1,n^{-1}\ln Y_t)$.

Write $H_n$ for the minimum log Mahler measure of a nontorsion algebraic unit of degree at most $n$. All constants below are absolute. The bounds hold for all sufficiently large $n$.

**Theorem.** Outside at most $\exp(O(n/\ln n))$ primes of bit length $n$, simultaneously for every eligible multiplier and every depth, put $L=tH_n$. Then
~~~math
 \begin{aligned}
     \frac{\ln Y_t}{n}\ge a_2&\gg \min(1,L),
       \\ a_b&\ge L\left(1-C\exp\left(-\frac{c_b}L\right)\right)
              \quad (b=1,2,\quad 0\lt L\le c_0),
       \\ c_b&=\frac{b\pi^2}{4\mathrm e}.
 \end{aligned}                                                        \tag{1}
~~~
Here $c_0>0$ is sufficiently small. For small $tH_n$ this gives the leading term $tH_n$ in nats per site. The [last section](#two-cases-where-the-full-slope-survives-at-every-prime) also gives two cases where no primes need be discarded. The [upper bound at a reducing prime, (11)](when-the-abel-limit-commutes-with-growing-prime-size.md#a-first-derivative-with-two-sided-bounds) gives slope at most the log measure of the chosen unit, with an explicit error.

**At every prime**, for $b=1,2$ and $a=a_b$ sufficiently small, we have
~~~math
    \boxed{\displaystyle
       t\le \frac{a}{H_n}\left(1+C e^{-c_b/a}\right)
                      +C\,\frac{a\ln n}{\ln(1/a)}.}                    \tag{2}
~~~
The last term accounts for extra multiplicity after reduction. In particular (1) holds without exclusions if $H_n$ there is replaced by
~~~math
             H'_n=\frac1{H_n^{-1}+C'\ln n}
~~~
for a sufficiently large absolute $C'$. The log measure in the argument can in fact be taken at a degree below $Cna/\ln(1/a)$ when $a$ is small.

Set $\delta_n=(\ln\ln n/\ln n)^3$. The [asymptotic lower bound of Louboutin recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2) gives $H_n\ge(9/4-o(1))\delta_n$, by eventual monotonicity and bounded-degree finiteness. Since $\delta_n\ln n\to0$, the same holds for $H'_n$. Hence uniformly over **all** primes and multipliers in the theorem,
~~~math
 \begin{aligned}
        a_1&\gg\min(1,t\delta_n),
        \\ a_1&\ge(9/4-o(1))\,t\delta_n
                          \qquad\text{if }t\delta_n\longrightarrow0.
 \end{aligned}                                                        \tag{3}
~~~
This gives a linear lower bound through the range before saturation in the [Abel test](when-the-abel-limit-commutes-with-growing-prime-size.md). Its slope may tend to zero. We have no absolute positive lower bound for that slope.

## The native estimate with a repeated factor

Let $P$ be monic irreducible with a nontorsion unit root $\alpha$, and write $d=\deg P$. Work in $\mathbb Z[T]/(P^s)$ for an arbitrary integer $s\ge1$. Write $E_b(P^s)$ for minus the log of the corresponding peak or collision probability of $U$ **without** dividing by $n$. Put
~~~math
          l=s\ln M(P),\quad D_z=\sum_{j\in\mathbb Z}e^{-j^2/(2z^2)}.
~~~
For every integer $r\ge1$ and $\sigma^2=br/4$,
~~~math
 \frac{E_b(P^s)}n\ge
      \frac1r\ln\frac{D_\sigma}{D_{\sigma e^{-rl}}}
                   +\min\left(\frac{sd}n,\frac1r\right)
                                    \ln D_{\sigma e^{-rl}}.            \tag{4}
~~~
In particular for small $l$,
~~~math
 \frac{E_b(P^s)}n\ge
       l(1-C e^{-c_b/l})
          +\frac12\min\left(\frac{sd}n,l\right)\ln(c/l).                \tag{5}
~~~
If all differences within a largest modular class are divisible by $P^s$ as integer polynomials, (4)–(5) hold directly for $a_1$ in place of $E_1(P^s)/n$. Indeed the entire class lies in one native residue. The proof below will allow a small multiplicative loss in the number of native residues and will treat both probabilities.

We give the repeated-factor extension of the [Gaussian bound for one copy, (3)](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression). There exists $k=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Start at $k=r$ and replace $k$ by $r[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Each value divides its successor by nesting of the power fields and the tower law. The values are at most $rd$, so they stabilize. Put $\beta=\alpha^k$ and let $B$ be its monic minimal polynomial. We have $\deg B=d/e$ and $\ln M(B)=r\ln M(P)$ by counting conjugates with multiplicities.

The kernel of $A\mapsto A(T^k)\bmod P^s$ is exactly $(B^s)$ over $\mathbb Q$. Indeed the substitution has nonzero derivative at $\alpha$, so it preserves vanishing order. Further, the images of
~~~math
             T^j A_j(T^k),\qquad 0\le j\lt e,
~~~
form a direct sum of $e$ copies of $\mathbb Q[T]/(B^s)$ inside $\mathbb Q[T]/(P^s)$. To prove independence, reduce a vanishing sum first modulo $P$. The powers $1,\alpha,\ldots,\alpha^{e-1}$ are independent over $\mathbb Q(\beta)$, so all the $A_j$ are multiples of $B$. Divide the sum by $B(T^k)$, which contains $P$ to order exactly one. Induct on $s$. These facts give the corresponding integral kernels and direct sums for integer coefficients by monicity.

On the character torus of the free abelian group $\mathbb Z[T]/(P^s)$, Fourier inversion bounds the peak by the integral of the product of the absolute values of the binary characteristic functions. For collisions the integral of the product of their squares is exact. Partition the sites into $k$ progressions by residue modulo $k$. Group together the $e$ progressions with residues $ie+j$, $0\le j<e$, for each $0\le i<r$. Apply Hölder with exponent $r$ to these $r$ groups. Within any one group the $e$ restricted characters are independent Haar characters on the indicated progression lattices. This follows from the direct sum above, since multiplication by $T^{ie}$ is invertible and a Haar character restricts to a Haar character of a subgroup. The latter assertion follows also by integrating each nontrivial character of the restricted torus.

For a site with phase $y$ in turns,
~~~math
   |\cos(\pi y)|^{br}\le e^{-br\pi^2\|y\|_{\mathbb R/\mathbb Z}^2/2}
                 \le \frac{1}{D_\sigma}\sum_{j\in\mathbb Z}
                                 e^{-j^2/(2\sigma^2)}e^{2\pi i j y}.
~~~
The first estimate follows by integrating $\tan u\ge u$ for $0\le u<\pi/2$. For the second use Poisson summation and pair the translates at opposite indices about a nearest integer. Integrating the product over a progression of length $m$ now gives an upper bound equal to the return probability for independent discrete Gaussian digits modulo $B^s$.

If $m>sd/e$, its relation lattice has the $m-sd/e$ shifts of $B^s$ as a basis. Each squared orthogonalized length is at least $M(B)^{2s}=e^{2rl}$ by Jensen and Parseval applied to $B^s$ times a monic real polynomial. Sum the first integer basis coefficient using the first Gram–Schmidt direction, then the next and so on. Each such coefficient occurs only in that direction among the remaining coordinates. At each step a translated one-dimensional Gaussian sum is at most the centered sum by Poisson summation. Thus the probability is at most
~~~math
                   D_\sigma^{-m} D_{\sigma e^{-rl}}^{(m-sd/e)_+}.
~~~
For $m\le sd/e$ there are no nonzero relations and the same estimate holds. The progression lengths differ by at most one, so the sum of $\min(m,sd/e)$ over all progressions is $\min(n,rsd)$. Multiplying the bounds with exponent $1/r$ proves (4).

At $r=1$ the first term of (4) is positive for $l>0$, increases with $l$ and has positive derivative at zero. For (5) take $r$ nearest to $1/(2l)$. Poisson summation gives $D_z=\sqrt{2\pi}z(1+O(e^{-2\pi^2z^2}))$ for $z\ge1$. Since $rl=1/2+O(l)$ and $y e^{-2y}$ is stationary at $y=1/2$,
~~~math
                2\pi^2\sigma^2 e^{-2rl}=c_b/l+O(l).
~~~
The first term of (4) is at least $l-O(l e^{-c_b/l})$, and $\ln D_{\sigma e^{-rl}}\ge(\ln(c/l))/2$ for an absolute $c>0$. This proves (5).

## An integer polynomial from a large modular class

Fix $b=1$ or $2$, assume $a=a_b$ sufficiently small, and put $L_a=\ln(1/a)$. We show that there is one monic polynomial $F$ with constant coefficient $\pm1$ satisfying
~~~math
 \begin{aligned}
       D=\deg F&\le Cna/L_a\lt n,\qquad
               (T-x)^t\mid\overline F\text{ in }\mathbb F_p[T],
          \\ a&\ge E_b(P^s)/n-\epsilon(a),
                    \qquad \epsilon(a)\le C\exp(-c L_a/a)
 \end{aligned} \tag{6}
~~~
for **every** noncyclotomic irreducible power $P^s$ dividing $F$, with monic $P$. In addition $\ln M(F)\le 1/10$. We construct $F$ independently of the particular words in a largest class.

Let $z$ lift $x$ and $I=(p,(T-z)^t)$ in $\mathbb Z[T]$. At width $w$ take
~~~math
    C_w(v)=\min_{M\subseteq I\cap\mathbb Z[T]_{\lt w}}
          \big((w-\mathop{\mathrm{rank}}M)v+\ln\det M\big)
~~~
over sublattices using Euclidean covolume, including the zero lattice of determinant one. Choose a greatest-rank minimizer. The [integer lattice comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) applies to the additive quotient by $I$. With $u=\ln\sqrt 2$ it gives
~~~math
                      C_n(u)\le48n a_1\le48na .
~~~
At fixed positive threshold the cost is nondecreasing with width, by intersecting with the last-coordinate hyperplane. Any rank-one loss has quotient length at least one by integrality. The cost is also subadditive by placing minimizers in disjoint blocks. In particular $C_w(u)\le96na$ through width $2n$.

We use [the two paddings and the shift basis at equal codimensions](how-much-one-more-reading-can-reveal-at-every-prime.md#selecting-the-span). The ideal permits cancellation of $T$ since $x\ne0$. Once the minimizer is nonzero its codimension decreases weakly with width. At a width with the same codimension as at the next one, a nonzero minimizer spans all the consecutive shifts of a primitive integer polynomial of degree equal to this codimension and with nonzero constant term. These facts require primitivity inside the kernel only. In this setting, whenever the cost is below $\ln p$ the minimizer is saturated also in the ambient integer lattice. Its saturation index is a power of $p$ since the quotient by the kernel is a finite $p$-group. The index is at most its covolume.

### Controlling the codimension

At threshold $u$, the minimizers throughout widths $\lceil n/2\rceil$ to $n$ are nonzero and saturated. Their positive codimensions are at most $48na/u$ by comparison of costs. Codimension zero would cost at least $\ln p$ because $t\ge1$. For small $a$, consecutive codimensions agree somewhere in this range. Write $w$ for the smaller width and $k$ for the common codimension. At this plateau the [disjoint-block determinant bound (6)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives
~~~math
          48na\ge\ln\det M\ge(k/2)\ln\lfloor w/k\rfloor .
~~~
Indeed the orthogonal projection of the integer lattice off the saturated minimizer has determinant $1/\det M$. Each block of $k$ consecutive coordinate vectors has independent projections by the shift description and the nonzero constant term. Thus the absolute projected determinant of each block is at least $1/\det M$. The sums of outer products on $\lfloor w/k\rfloor$ disjoint blocks add to at most the identity, so log determinant concavity gives the bound.

Since $\ln\lfloor w/k\rfloor\ge L_a/2$ eventually, all codimensions from width $n$ through $2n$ at threshold $u$ are at most $192na/L_a$.

### Raising the threshold

Take $v=10^{-5}L_a/a$, which exceeds $u$ for sufficiently small $a$. Testing the previous minimizers gives
~~~math
             C_w(v)\le96na+192na v/L_a\lt n/100
                                      \qquad(n\le w\le2n).
~~~
At fixed width the chosen codimension cannot increase as the threshold increases, by comparing the two minimum inequalities. Again there is a plateau in this range. At its smaller width the minimizer $M$ is saturated, hence is the lattice on all the shifts of a primitive $F$ that fit there. The degree bound in (6) follows from the codimension bound. Since $F$ belongs to $I$, its reduction has order at least $t$ at $x$. The rank is at least $n/2$, and each orthogonalized shift has norm at least $M(F)$ by Jensen and Parseval. Consequently $\ln M(F)\le 1/10$, so both end coefficients have modulus one. Choose the leading sign positive.

In the orthogonal projection of the kernel off the span of $M$, every positive-rank sublattice of rank $j$ has determinant greater than $e^{vj}$ by lifting and comparing to the greatest-rank minimizer. Thus after scaling by $e^{-v}$ the projection is weakly stable. Pad words with zeros to the plateau width and subtract a fixed representative within each modular class. Their projections after scaling have norm at most $e^{-v}\sqrt n$. The [weakly stable Gaussian estimate (7)](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#counting-points-in-the-projection) with zero excess and squared inverse Gaussian scale $4\mathrm e v$ bounds the logarithm of the number of such projected points by
~~~math
        -2n\ln(1-e^{-2v})+4\pi\mathrm e\,nv e^{-2v}
                     \le Cn(1+v)e^{-2v}=n\epsilon(a).
~~~
Words having the same projection within a modular class agree modulo $F$ by the shift description. Thus every class has at most $e^{n\epsilon(a)}$ different residues modulo any divisor of $F$. This gives (6) for the peak. For collisions, split the mass of each class by these residues, apply Cauchy–Schwarz inside each class and sum. The resulting sum of squares over all parts is at most the collision probability for the native residues alone. This proves (6) for $b=2$ as well.

No cyclotomic factor of $F$ can vanish at $x$. Indeed such a factor would give a root of unity of order at least $n$ by reduction. The same projection estimate would give peak exponent per site at most $a+\epsilon(a)$ there. This contradicts the [uniform finite estimate for prefixes of high-order roots of unity](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md). To apply it, retain the first $\lfloor\eta n\rfloor$ sites for an absolute sufficiently small $\eta>0$. The order divided by this length is at least $1/\eta$, so the peak exponent on these sites is bounded below by a positive constant per retained site. Adding independent sites cannot increase the peak probability.

## How much depth can disappear under reduction?

Let $s$ be the largest multiplicity of an irreducible factor $P$ of $F$ vanishing at $x$ modulo $p$. There is at least one, and it is a nontorsion unit polynomial. More generally take **any** power $P^s$ of such a factor dividing $F$. Set $l=s\ln M(P)$. From (4) at $r=1$ and (6), $l=O(a)$ and (5) applies when $a$ is sufficiently small. It follows that
~~~math
          l\le a(1+C e^{-c_b/a}).                                      \tag{7}
~~~
Indeed the first pass gives $l\le a+O(a e^{-c'/a})$ for some $c'>0$ by $l=O(a)$. If $l>a$, this implies $1/l=1/a+o(1)$, so substitution in (5) gives (7), since $\epsilon(a)=o(a e^{-c_b/a})$.

Return to the largest such $s$. The [multiplicity estimate (1)](../../research/lehmer-mahler-measure/how-many-derivatives-distinguish-all-binary-power-words.md#accounting-for-multiplicity-at-every-prime) gives
~~~math
                  (t-s)_+\ln p\le D(\ln D+2\ln M(F)).
~~~
For clarity, take $F_i$ to be the product of the distinct irreducible factors occurring at least $i$ times in $F$. Write $m_i$ for the order of its reduction at $x$. Then $\sum_i m_i\ge t$ and exactly $s$ of the $m_i$ are positive. The discriminant of $F_i$ is divisible by $p^{(m_i-1)_+}$ since the matrix of multiplication by $F_i'$ modulo the monic $F_i$ has at least that much nullity modulo $p$. The Vandermonde determinant bound gives $`\ln|\mathop{\mathrm{disc}}F_i|\le (\deg F_i)(\ln D+2\ln M(F))`$. Sum over $i$, using $\sum_i\deg F_i=D$.

Combining with (6) gives $t\le s+C a\ln n/L_a$. Since $sH_n\le l$, (7) proves (2). The same proof permits the smaller degree cutoff in the statement, since $\deg P\le D$.

For (1), remove the primes dividing the discriminants of **all** monic squarefree polynomials of degree at most $n$ and Mahler measure at most two, ignoring constants. The [bounded-measure count (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives $\exp(O(n/\ln n))$ possibilities. Each removes at most polynomially many primes by the discriminant bound. On the remaining primes all $m_i\le1$ and hence $t\le s$.

Thus outside the exceptional set, $tH_n\le a(1+C e^{-c_b/a})$ for small $a$. At every prime the same inequality holds with $H'_n$ since $L_a\ge1$ in (2). In either case denote the respective left side by $L$. We get $a\gg\min(1,L)$, using the trivial lower bound if $a$ is bounded away from zero. For small $L$ it suffices to consider $a<L$, so $e^{-c_b/a}\le e^{-c_b/L}$. This proves (1).

## Two cases where the full slope survives at every prime

First, the estimate in (1) holds at all eligible pairs whenever
~~~math
                          tH_n\le c\,\frac{\ln\ln n}{\ln n}             \tag{8}
~~~
for a sufficiently small absolute $c>0$. Indeed if $a<tH_n$ then $L_a\ge(\ln\ln n)/2$ for large $n$, so $(t-s)_+\le C a\ln n/L_a<1$ by choosing $c$ small. This deficit is an integer. Thus $t\le s$ and (7) gives (1) with the original $H_n$.

Second, suppose $a$ is sufficiently small and exactly **one** irreducible factor $P$ of the polynomial $F$ in (6) vanishes at $x$ modulo $p$. It may occur to any exponent $s$ and may acquire further multiplicity under reduction. Then
~~~math
      H_n\ln n\le c\ln(1/a)
                   \quad\Longrightarrow\quad
                      tH_n\le a(1+C e^{-c_b/a}).                        \tag{9}
~~~
Here the hypothesis on $H_n$ has no factor of $t$.

To see this put $d=\deg P$, $y=sd/n$ and $l=s\ln M(P)$. Since $sd\le D$, (6) gives $y\ll a/L_a$. In fact
~~~math
                     a\ge l+c_1 y L_a-Ca e^{-c_b/a}                     \tag{10}
~~~
with $c_1>0$ absolute. If $y\le l$, use (5)–(7) directly, observing that $l\le a(1+C e^{-c_b/a})$ implies $l e^{-c_b/l}\ll a e^{-c_b/a}$. If $y>l$, instead take $r$ nearest to $1/(2y)$ in (4). Then $rl\le ry=1/2+O(y)$, so $\sigma^2 e^{-2rl}\gg 1/y$. By Poisson summation the first term is at least $l-O(y e^{-c'/y})$ and the rank term is at least $(y/2)\ln(c'/y)$ for some $c'>0$. These estimates and (6) give (10) in the second case as well.

Apply the discriminant bound to $P$ alone. By the single-factor assumption,
~~~math
          t\le s\,\mathop{\mathrm{ord}}_{T=x}\overline P
                       \le s+Csd\ln n/\ln p .
~~~
Consequently $tH_n\le l+C y H_n\ln n$, and (10) absorbs the second term under the hypothesis of (9). This proves (9).

The argument does not require simplicity of the root at the original prime for (2) or (3). Removing the reduction loss in (2) at every prime and proving boundedness of the [mean first derivative](when-the-abel-limit-commutes-with-growing-prime-size.md#a-first-derivative-with-two-sided-bounds) remain open.
