# A common divisor at nearly the full joint depth

Let $p$ be an odd prime, $`N=\lceil\log_2 p\rceil`$ and $`x\in\mathbb F_p^\times`$ of order at least $N$. Use natural logarithms and put

~~~math
   s=\frac1N\ln\left|\left\{\sum_{j=0}^{N-1}u_jx^j:
                                    u_j\in\{0,1\}\right\}\right|.
~~~

For an integer lift $z$ of $x$, set $\mathfrak m=(p,X-z)$ in $\mathbb Z[X]$. The joint depth of a nonzero integer polynomial $F$ is

~~~math
 \nu(F)=\max\{j:F\in\mathfrak m^j\}
       =\min_{i\ge0}\left(i+v_p([Y^i]F(z+Y))\right).
~~~

Take $\nu(0)=+\infty$. Depth at least $m$ asks for divisibility by $p^{m-i}$ at the $`i`$th Hasse coefficient for every $`0\le i<m`$. The ideal is independent of the lift. The depth adds under multiplication because the lowest homogeneous parts in $p,X-z$ multiply in a polynomial ring over $`\mathbb F_p`$.

## A test on signed subsets

At any integer $m\ge1$, take **all** signed polynomials $F$ on the first $N$ positions of joint depth at least $m$. The coefficients are in $`\{-1,0,1\}`$. If $s$ is sufficiently small, there is one monic common divisor $B$ in $\mathbb Z[X]$ with

~~~math
    \boxed{\displaystyle
       \nu(B)\ge m-C s\left(m+\frac{\ln N}{\ln(1/s)}\right).}          \tag{1}
~~~

Every irreducible factor of $B$ is reciprocal, has a nontorsion unit as root and vanishes at $x$ modulo $p$. Multiplicities count in (1). We allow $B=1$ when the right side is nonpositive. In particular the same bound holds for the depth of **every reversed word** $X^{N-1}F(1/X)$, since $B$ is reciprocal with unit constant.

Suppose one such relation has a reverse of depth at most $(1-\delta)m$ for fixed $`0<\delta\le1`$. Write $b=(\ln N)/m$. Then

~~~math
                    s\gg_\delta \frac{\ln(2+b)}{1+b}.                  \tag{2}
~~~

Indeed $\delta\le C s(1+b/\ln(1/s))$ by (1). Unless $s$ is bounded below in terms of $\delta$, invert the increasing function $s/\ln(1/s)$ at a constant multiple of $1/b$. This proves (2) and gives uniform exponential growth as soon as $m\ge c\ln N$ for any fixed $`c>0`$. The same conclusion holds if the entire family has no common nontorsion reciprocal factor. In a family of disjoint representations of one target, one can take the differences between each representation and the target. One failed reversal suffices.

The [simultaneous Hasse test](every-coset-and-many-targets-with-simultaneous-hasse-readings.md#one-test-with-a-common-domain) uses Hasse coefficients modulo $p$. For (1) the higher powers of $p$ in the joint reading matter. The [upper estimate (1) for joint counts](../2026-12-18/derivative-upper-bounds-from-ordinary-sums-and-their-square.md) permits imposing this stronger equality in matching arguments when its cost fits the entropy bound. The argument below does not guarantee a failed reversal.

## Degree, coefficient size and large boundary values

Fix any nonempty finite family of nonzero integral polynomials $`F_i`$ of degree at most $r$ and joint depth at least $m$. Write

~~~math
 A=1+\frac r{mN},\qquad U(\zeta)=\max_i|F_i(\zeta)|,\qquad
 R(a)=\int_{|\zeta|=1}\big(\ln^+ U(\zeta)-a\big)_+\,d\mu(\zeta),
~~~

where $\mu$ is normalized arc length and $\ln^+0=0$. The number of polynomials does not enter the estimate. For sufficiently small $s$, one common divisor $B$ with the factor properties above satisfies, for every $\tau\ge0$,

~~~math
 \boxed{\displaystyle
  \left(1-\frac{\nu(B)}m\right)_+
      \ll A s+\frac{s\tau}{\ln(1/s)}+A R(m\tau).}                       \tag{3}
~~~

All constants are absolute. In particular if every coefficient sum in absolute value is at most $\exp(m\tau)$ then the last term vanishes. This gives (1) with $\tau=(\ln N)/m$, omitting zero words. If the family has no nonzero member we can take the $`m`$th power of a marked factor from (4) below.

For fixed $A$, the theorem also gives uniform exponential growth whenever there is no common nontorsion reciprocal factor and the functions $\ln^+ U$ are uniformly integrable. Indeed choose a fixed $\tau$ making $A R(\tau)$ sufficiently small and use $R(m\tau)\le R(\tau)$. This works even at depth one for polynomials whose coefficient sums grow without bound.

## Extending a space of shifts

For a nonzero integral polynomial $P$, write $`D_P(v)`$ for the log volume of the $v$ coefficient columns $P,XP,\ldots,X^{v-1}P$ with Euclidean metric. This is nonnegative by integer minors, nondecreasing by the new leading coordinate, and subadditive in $v$ by splitting into blocks and projecting. Take the monic integral $Q$ of unit constant supplied by [the ordinary estimate (2)](../2026-12-18/derivative-upper-bounds-from-ordinary-sums-and-their-square.md#using-two-widths). With $d=\deg Q$ it satisfies

~~~math
    Q(x)=0\bmod p,\qquad d\ll sN/\ln(1/s),\qquad D_Q(N)\ll sN.         \tag{4}
~~~

Indeed in that estimate $R\le2sN$ and $\rho\ll1$. Every irreducible factor of $Q$ marked by vanishing at $x$ modulo $p$ is nontorsion by the order argument there. Its log measure is $O(s)$ by (4) and Jensen on each orthogonalized shift. It is reciprocal for small $s$ by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169).

Use $v=mN+r$. For any monic integral $P$ of degree $e$ let $`G=\gcd(P,F_1,F_2,\ldots)`$ be monic, and set $k=e-\deg G$ and $W=v+e$. Start with the $v$ columns for $P$ and extend by $k$ shifts of the $`F_i`$ to span all multiples of $G$ in width $W$ over $\mathbb Q$. Indeed, modulo $P$ the shifts with exponents below $e$ span the ideal generated by the $`F_i`$, and these shifts fit. Monic division shows that the saturation of the resulting lattice consists of the integral multiples of $G$ that fit. Write $I$ for its index in this saturation. Then for $a\ge0$,

~~~math
  \ln I +D_G(v)\ \le\ D_P(v)+k(a+1/2)+W R(a).                          \tag{5}
~~~

The exact saturation volume has logarithm $`D_G(v+k)\ge D_G(v)`$. The incremental volume is bounded by the volume of the $k$ added columns alone. To estimate it, apply the unitary coefficient transform evaluating at all $W$ roots of $\zeta^W=e^{i\theta}$ with normalization $1/\sqrt W$. Each row has norm at most $`\sqrt{k/W}\,U(\zeta)`$. By Hadamard and Cauchy–Binet the squared volume is at most

~~~math
  \binom Wk(k/W)^k
       \exp\left(2ka+2\sum_{\zeta^W=e^{i\theta}}
                              (\ln^+ U(\zeta)-a)_+\right).
~~~

The prefactor is at most $e^k$, with value one for $k=0$. Average the logarithmic bound over $\theta$ to obtain (5). This uses the [rotated Fourier grid](../2026-12-16/the-critical-degree-for-near-maximal-power-sums-and-ordinary-binary-growth.md#the-determinant-at-a-bounded-coefficient-length) with columns coming from different polynomials.

## The index paid at successive powers

Put $`G_j=\gcd(Q^j,F_1,F_2,\ldots)`$ and $`h=\nu(G_m)`$. Take $B$ to be the product of the marked factors of $`G_m`$ with their multiplicities, so that $\nu(B)=h$. Suppose $`h<m`$. Then

~~~math
                  \nu(G_j)=h\qquad(j\ge m).                            \tag{6}
~~~

Indeed if a marked factor of $Q$ occurred at least $m$ times in every $`F_i`$, this alone would give $h\ge m$. Thus each marked exponent in $`G_m`$ has reached its final value. Other factors have depth zero.

In (5) take $`P=G_j Q`$ for $`m\le j<2m`$. Its gcd with the family is $`G_{j+1}`$ by comparing factor exponents, so $k\le d$. Put $`J=P/G_{j+1}`$. By (6), $\nu(J)=\nu(Q)\ge1$. In this application,

~~~math
                         I\ge p^{m-h}.                                 \tag{7}
~~~

To see this, map the saturation to $\mathbb Z[X]/((P)+\mathfrak m^m)$. Every column used in the lattice maps to zero. A multiple $`G_{j+1}K`$ maps to zero exactly when

~~~math
                    K\in(J)+\mathfrak m^{m-h}.
~~~

This follows by subtracting a multiple of $P$ and using additivity of depth. All classes on the right have representatives of degree below $m-h$, so their products with $`G_{j+1}`$ fit the saturation. For $u=m-h$ the ring modulo $\mathfrak m^u$ has $p^{u(u+1)/2}$ elements by the Taylor description. The multiples of $J$ there number at most $p^{(u-1)u/2}$ since multiplication factors through reduction modulo $\mathfrak m^{u-1}$. This proves (7).

## Telescoping the volume cost

Set $a=m\tau$, $Z=As+s\tau/\ln(1/s)+A R(a)$ and $`L_j=D_{G_j}(v)`$. For $m\le j\le2m$, the [power comparison (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) and subadditivity give

~~~math
       D_{Q^j}(v)\le j^2\left(D_Q(\lceil v/j\rceil)+d/2\right)
                         \ll m^2 A s N .
~~~

In (5) with $P=Q^j$ we have $k\le2md$ and $W\ll mNA$. Dropping the index gives

~~~math
                          L_j\ll m^2 N Z .                               \tag{8}
~~~

We need the incremental cost for multiplication by just one $Q$. At fixed $v$, $`D_P(v)`$ is convex as a function of $`\ln|P|`$ on the circle. Indeed the square of the volume is the integral of the product of $`|P|^2`$ at $v$ points against squared Vandermonde density divided by $v!$, by expanding the determinant and applying Parseval. This formula defines the functional also for nonintegral powers, and Hölder gives convexity. With $`G=G_j`$ it gives

~~~math
 \begin{aligned}
    D_{GQ}(v)
    &\le\frac m{m+1}\left((1-1/m)D_G(v)+\frac1m D_{G^2}(v)\right)
                             +\frac1{m+1}D_{Q^{m+1}}(v)
    \\ &\le L_j+O(mNZ).
 \end{aligned}                                                         \tag{9}
~~~

For the second line apply the same power comparison at exponent two to obtain $`D_{G^2}(v)\le4(D_G(v)+\deg G/2)`$, then use (8) and $\deg G\le2md$.

Finally insert (7) and (9) in (5) with $`P=G_jQ`$. The extra columns now cost at most $d(a+1/2)+O(mNA R(a))\ll mNZ$. Thus

~~~math
            (m-h)\ln p\le L_j-L_{j+1}+O(mNZ).
~~~

Summing over $`m\le j<2m`$, applying (8) at $m$ and using $`L_{2m}\ge0`$ yield $m(m-h)\ln p\ll m^2 NZ$. As $\ln p\asymp N$ this proves (3). The successive powers are useful because a single index estimate modulo $\mathfrak m^m$ for $Q^m$ would only charge a triangular exponent in $m-h$.

## A family with many coefficients

Let $P$ be any nonzero reciprocal integral polynomial satisfying $X^D P(1/X)=P(X)$ for an integer $D\ge0$, and take $F=P-cX^b$ with $b\ge0$ integral, $c$ a nonzero integer and $2b\ne D$. If $\beta$ and $\beta^{-1}$ are both roots of $F$, then reciprocity gives $\beta^{D-2b}=1$. Consequently (3) applies with $\nu(B)=0$ whenever $F$ has the required joint depth. For example, signed palindromes of length $O(mN)$ changed at one off-center position force uniform exponential growth when $`m\ge c_0\ln N`$ for fixed $`c_0>0`$ and the change is bounded.

At depth one we may also take

~~~math
 P(X)=\prod_{j=1}^t
      (1+X^{q_j}+\cdots+X^{(l_j-1)q_j}),\qquad
 D=\sum_{j=1}^t(l_j-1)q_j
~~~

for arbitrary positive integers $`q_j,l_j`$. For fixed $t$, bounded $`|c|`$ and $\max(D,b)=O(N)$ a root $x$ of $F$ forces uniform exponential growth. Indeed $`\ln^+ |F|`$ is bounded above by a constant plus the sum of the functions $`\ln^+(1/|1-\zeta^{q_j}|)`$, each with the same finite second moment on the circle. This illustrates the boundary estimate even when the coefficient length grows as a power of $N$. Clearing the geometric denominators also gives a sparse relation in this example.

The open issue is to force a family violating the common-divisor conclusion at some depth, or a reversal losing a fixed fraction of a sufficiently large depth, on every remaining multiplier.

## Charging degree and coefficient size to the last bit

There is another bound useful when the last entropy increment is very small. For a fair binary word at $x$ write $`H_i`$ for the entropy of its first $i$ sites and put

~~~math
            \sigma=H_N/N,\qquad a=H_N-H_{N-1}.
~~~

Thus $`0<a\le\sigma\le s`$. With the family and tail function in (3), for sufficiently small $\sigma$ we can take a common divisor with the same factor properties satisfying

~~~math
   \boxed{\displaystyle
      \left(1-\frac{\nu(B)}m\right)_+
        \ll \sigma + a\left(\frac{r}{mN}+\tau\right)
                        +\left(1+\frac r{mN}\right) R(m\tau) .}       \tag{10}
~~~

Here $r$ is still the degree bound. For the signed words on the first $N$ sites this gives a loss at most $C(m\sigma+a\ln N)$ in the depth. If $m\sigma+a\ln N$ is sufficiently small, the integral loss is zero. In that case the partitions of all binary words by residues modulo $\mathfrak m^j$ agree exactly with those obtained after reversing all words, simultaneously at $1\le j\le m$. Indeed apply the same bound to each difference at depth $j$, then use that reversal is an involution.

To prove (10) put $v=mN+r$ as above and take $w=\max(2N,\lceil v/m\rceil)$. If $\sigma+a r/(mN)$ is larger than a fixed small absolute constant use $B=1$. Otherwise use the [two-half projection estimate (3)](the-rank-and-the-common-factor-from-one-entropy-increment.md#two-halves-pay-for-the-same-projection) at a fixed sufficiently large price $`v_0`$. The codimension is at most $5Na$ at width $2N$, and cannot increase thereafter by shift inclusion. For widths $l$ from $w$ to $w+\lfloor5Na\rfloor$,

~~~math
        C_{v_0}(l)\ll H_l\le H_N+(l-N)a\ll N\sigma+wa .
~~~

For the first inequality, test the optimizer at price $\ln\sqrt2$ with the new price, increasing cost by at most $`v_0/\ln\sqrt2`$, and apply the [largest atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). The last quantity is sufficiently small compared with $\ln p$ by the case assumption.

Consequently two consecutive widths in this range have equal positive codimension. As in the [common factor argument](the-rank-and-the-common-factor-from-one-entropy-increment.md#one-factor-and-one-rate), at the earlier width $l$ the optimizer consists of the fitting shifts of a primitive integer polynomial $Q$ of degree $d\le5Na$ with $Q(x)=0\bmod p$. The span uses both endpoints by maximality under translation, so there are $l-d$ shifts. The determinant estimate gives

~~~math
            D_Q(l-d)\ll N\sigma+wa,\qquad D_Q(w)\ll N\sigma+wa ,
~~~

the second by subadditivity since $l-d\ge w/2$. Thus $Q$ has log measure $O(\sigma)$, and hence unit endpoints. Each marked irreducible factor is nontorsion by the cycle argument on the initial $N$ sites of the same reference, and is reciprocal by the small measure bound.

Repeat (5)–(9) with this $Q$. For $m\le j\le2m$ the power comparison now gives $`D_{Q^j}(v)\ll m^2(N\sigma+wa)`$ since $\lceil v/j\rceil\le w$. The cost of the additional columns in (8) is $O(md(1+m\tau)+vR(m\tau))$ and in the final index step it is $O(d(1+m\tau)+vR(m\tau))$. Thus (8), (9) and the telescoping inequality hold with $Z$ replaced by the right side of (10). This proves the claim. When varying $\tau$, take the same gcd throughout since $Q$ depends only on the widths and the input.

For example take the minimizer at the [right endpoint of the entropy binomial test](a-pointwise-binomial-mean-for-one-prime-interval.md#a-lift-at-the-right-endpoint), with $N=2j$. Under failure of uniform exponential growth, $\sigma\to0$ and $`a\le R_j`$ there. If one signed word of degree $r$ loses a fixed fraction $\delta$ of its depth $m$ on reversal, then (10) with $\tau=\ln(r+1)/m$ gives

~~~math
                R_j\gg_\delta\frac{m}{r/N+\ln(r+1)} .
~~~

Here the reverse is taken with any ambient length at least the degree plus one, since $X$ is invertible at the marked point. In particular a relative loss with $m\gg\ln N$ on words of degree $O(mN)$ would contradict failure if it occurred at infinitely many of those minimizing inputs. Existence of such losses has not been shown.

## A smaller charge for the coefficients

Put $e=\sigma-a$. In (10) one may replace the multiplier $a$ of $\tau$ by

~~~math
     \min\{a,e/\ln(1/a)\}.                                             \tag{11}
~~~

There is a further gain when $`a\le(2-\delta)h_N`$ for fixed $`0<\delta<1`$, where $`h_N`$ is the least positive log Mahler measure of a unit of degree at most $N$. In this case one may use

~~~math
       \min\{a,e/\ln(1/a), e\,\sigma^{1/3}/\ln(1/\sigma)\}                \tag{12}
~~~

with constants allowed to depend on $\delta$. Moreover $B$ may be taken to be a power of a single irreducible $P$ independent of $m,r$ and the family. We verify the single-factor hypothesis before removing the cyclotomic factors.

Choose the fixed price $`v_0`$ in the proof of (10) sufficiently large. First take the equal-codimension step starting at $2N$, independently of $m,r$. Denote the polynomial there by $F$, its degree by $D\le5Na$ and the earlier of the two equal-codimension widths by $l$. Let $`H_j(F)`$ denote the entropy of a fair binary word in the first $j$ sites modulo $F$ over the integers. For any prescribed small constant $`\epsilon>0`$, by choosing $`v_0`$ in terms of $\epsilon$ we have

~~~math
       H_j(x)\le H_j(F)\le H_j(x)+\epsilon D
                        \qquad(1\le j\le2N).                           \tag{13}
~~~

Here $`H_j(x)=H_j`$ in (10). Indeed $F$ determines the modular reading, and the orthogonal projection off the optimizing lattice in width $l$ determines the remainder modulo $F$. The [conditional entropy estimate (4)](the-rank-and-the-common-factor-from-one-entropy-increment.md#two-halves-pay-for-the-same-projection) applies in its actual dimension $D$, with zeros padded at every unused position.

The entropy increments at $x$ are nonincreasing. For $j\le N$ this gives $`H_j(x)\le Ne+ja`$. At $j=D$ the left reading modulo $F$ has entropy $D\ln2$, so

~~~math
                 D(\ln2-a-\epsilon)\le Ne,\qquad D\le 2Ne              \tag{14}
~~~

for small $\epsilon$ and $\sigma$. This also makes $e$ positive. Moreover $`H_{2N}(F)-H_N(F)\le Na+\epsilon D\le(1+5\epsilon)Na`$. The increments at $F$ are nonincreasing as well, since multiplication by $X$ is invertible. Write $`H_F=\ln M(F)=O(\sigma)`$ as in (10). When $`H_F>0`$, the [weighted atom bound (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) with all sites retained gives entropy per site at least $`H_F(1-C\exp(-c/H_F))`$ at every length. By taking the limit of the averages, every individual increment has this lower bound. Thus for small enough $\sigma$,

~~~math
                   H_F\le (1+6\epsilon)a.                              \tag{15}
~~~

Now use $j=\lfloor D/(8a)\rfloor\le N$ in (13). The dimension term of the [same atom bound (2)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) gives $`H_j(F)\gg D\ln(1/a)`$, since $j/D$ and $`1/H_F`$ are both at least a constant times $1/a$. Here $`H_F>0`$ as at least one factor is marked and all marked factors are nontorsion. As $ja\le D/8$, this gives $D\ll Ne/\ln(1/a)$.

There is a stronger degree bound for **each** marked irreducible factor $P$ of $F$. Let $d=\deg P$ and $`A_j(P)`$ be minus the log of the largest atom of the fair word modulo $P$. We have $`A_N(P)\le H_N(F)\le2N\sigma`$ by (13). The [fourth-root prefix bound (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) at rate $2\sigma$ gives some $j\le N$ with

~~~math
    d\,\sigma^{-1/3}\ln(1/\sigma)
       \ll A_j(P)-4j\sigma\le H_j(F)-4j\sigma
       \le Ne+\epsilon D\ll Ne .                                       \tag{16}
~~~

To prove (11), repeat the choice of $Q$ in (10) with $w=\max(3N,\lceil v/m\rceil)$. Its width exceeds $l$. By nesting, the earlier optimizer containing $F$ pads into the later one, so $Q\mid F$. Thus $\deg Q\le D$. In (5) the number of added columns in the final step is at most $D$, and in (8) it is at most $2mD$. Keeping the bound $`D_Q(w)\ll N\sigma+wa`$ now gives (11).

For (12) choose $\epsilon$ small enough that $`(1+6\epsilon)(2-\delta)<2`$. By (15), $F$ has log measure below $`2h_N`$. Its degree is below $N$. It follows that $F$ has precisely one nontorsion irreducible factor $P$ counted with multiplicity, since the marked factor is nontorsion. The same is true of $Q$, which therefore equals $P$ times a product of cyclotomic polynomials. The [cyclotomic removal estimate (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) gives

~~~math
      D_P(w)-w\ln M(P)\ll D_Q(w)-w\ln M(Q),\qquad
      D_P(w)\ll N\sigma+wa.
~~~

We used $w\ge\deg Q$ and the small measure case of that estimate. Use $P$ itself in (5)–(9). The bound on the number of added columns now uses $d$ in place of $D$, giving (12) by (16). If $\sigma+ar/(mN)$ is too large to use the longer width, the trivial choice $B=1$ still works.

## Exact Hasse readings for entropy minimizers

There is a consequence using only (13), (14) and (16) from the preceding argument. In particular no proximity to $`h_N`$ is required. Let $`u_N`$ be the minimum of $\sigma$ over all $N$-bit primes and multipliers of order at least $N$. Let $`r_N`$ denote the minimum of the entropy per site of a fair binary word of length $N$ read at a nontorsion algebraic unit. This minimum exists since only finitely many partitions of the words occur. Assume uniform exponential growth fails. Then $`r_N\to0`$ by the [comparison with fixed algebraic units](a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#entropy-and-the-height-at-the-initial-minimum). Put

~~~math
       L_N=\ln(1/r_N),\qquad
       M_N=\left\lfloor\frac{r_N^{-4/3}}{L_N}\right\rfloor .
~~~

For every length $2^k\le N\lt2^{k+1}$ outside a set $\mathcal E$ of dyadic indices $k$ with

~~~math
           \sum_{k\in\mathcal E,\,k\ge J}\frac1k\ll\frac1{L_{2^J}}
                    \qquad(J\text{ sufficiently large}),             \tag{17}
~~~

the two entropy minima agree exactly, $`u_N=r_N`$. At every minimizing modular input there is exactly one minimizing monic irreducible polynomial $P$ marked at $x$. For some absolute $`c>0`$ we have simultaneously for every $`1\le t\le M_N`$ and every integral $Z$ with $`\deg Z\le cN/r_N`$ and coefficient sum in absolute value at most $`N^{M_N}`$,

~~~math
     \boxed{\displaystyle
       P^t\mid Z\ \text{over }\mathbb Z
        \quad\Longleftrightarrow\quad Z\in\mathfrak m^t
        \quad\Longleftrightarrow\quad
             (X-x)^t\mid Z\bmod p .}                                 \tag{18}
~~~

Conversely every minimizing algebraic unit admits a minimizing reduction at that bit length with (18). Here $P$ in the converse is its minimal polynomial. In particular the Hasse coefficients modulo $p$ alone suffice throughout this range. The cutoff $`M_N`$ exceeds every fixed multiple of $`1/r_N`$ eventually.

### Paying for the degree by the decrease at twice the width

Let $`\Delta_N=r_N-r_{2N}\ge0`$, by splitting a word into halves. For any algebraic minimizer of degree $d$ and log measure $H$, write $`a^*`$ for its last entropy increment at width $N$. The entropy at twice the width is at most $`Nr_N+Na^*`$ by concavity. Thus $`r_N-a^*\le2\Delta_N`$. Applying the fourth-root prefix bound as in (16), this time directly at the algebraic minimizer, gives

~~~math
                   d\ll N\Delta_N r_N^{1/3}/L_N .                      \tag{19}
~~~

Indeed the entropy at each $j\le N$ is at most $`N(r_N-a^*)+ja^*`$. Also $`H\ll r_N`$. For instance this follows from [the entropy and measure comparison (2)](a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#entropy-and-the-height-at-the-initial-minimum).

For a modular input with $`\sigma\le r_N`$ use any marked $P$ of $F$ above. Then $`H=\ln M(P)\ll r_N`$ by (15). The definition of the algebraic minimum and (13) give

~~~math
 \begin{aligned}
    2Nr_{2N}&\le H_{2N}(P)\le H_{2N}(F)
                   \le H_{2N}(x)+\epsilon D
             \\ &\le 2N\sigma-Ne+\epsilon D.
 \end{aligned}
~~~

By (14) this implies $`e\ll\sigma-r_{2N}\le\Delta_N`$. Thus (16) gives (19) for this $P$ as well, even before knowing whether the modular minimum lifts exactly.

### Which indices can fail the comparison

The rates $`r_N`$ are nonincreasing because at each fixed unit the entropy increments are nonincreasing. For all sufficiently large $k$ put

~~~math
     I_k=\int_{r_{2^{k+2}}}^{r_{2^k}}\frac{dy}{y\ln^2(1/y)} .
~~~

Put in $\mathcal E$ a finite initial interval and all later indices with $`k I_k>\gamma`$, for a small fixed absolute $`\gamma>0`$. Splitting into even and odd indices gives

~~~math
             \sum_{k\ge J} I_k
      \le2\int_0^{r_{2^J}}\frac{dy}{y\ln^2(1/y)}
       =\frac2{L_{2^J}},
~~~

giving (17). For small positive $y$ the integrand decreases as $y$ increases. Thus at every $2^k\le N\lt2^{k+1}$,

~~~math
          \frac{\Delta_N}{r_N L_N^2}
           \le\int_{r_{2N}}^{r_N}\frac{dy}{y\ln^2(1/y)}\le I_k.
~~~

Consequently (19) gives, simultaneously throughout each nonexceptional interval,

~~~math
                   d M_N\ln N\ll\gamma N .                            \tag{20}
~~~

Start with any algebraic minimizer. As $`M_N\to\infty`$, we have $d\ln(2d)=o(N)$. The [degree-one prime estimate](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) realizes this unit at an $N$-bit prime. Its reduction has order at least $N$ by the norm estimate $`2^d\exp(NH)<p`$ for the differences of positive powers below $N$ from one. Reduction can only decrease entropy, so $`u_N\le r_N`$. Now (19) and (20) also apply to the marked factor obtained at any modular minimizer.

To prove (18), the first condition implies the second, which implies the third. Conversely suppose $Z\ne0$ and let $j$ be the multiplicity of $P$ in $Z$ over the integers. If $`j<t`$ then the Hasse derivative $Z^{[j]}$ is nonzero at a root $\alpha$ of $P$, by separability. If the third condition holds, its norm is divisible by $p$ because $Z^{[j]}(x)=0\bmod p$. But for $b=\deg Z$,

~~~math
    \ln\left|\mathop{\mathrm{Norm}}_{\mathbb Q(\alpha)/\mathbb Q}
                             Z^{[j]}(\alpha)\right|
      \le d\big(M_N\ln N+j\ln(1+b)\big)+bH
      \ll \gamma N+cN<\ln p .
~~~

Indeed the Hasse coefficients involve binomial coefficients bounded by $(1+b)^j$, and $\ln(1+b)=O(\ln N)$ by $`r_N\ge(\ln2)/N`$. Choose $\gamma$ and $c$ sufficiently small in that order. This contradiction proves (18). Taking $t=1$ on all binary differences of width $N$ shows that the modular minimum preserves the entire partition of its lift. Hence $`u_N\ge r_N`$, proving equality and both assertions about minimizing inputs.

For uniqueness suppose two distinct minimizing monic irreducibles marked at the same input have degrees $`d_1,d_2`$ and log measures $`H_1,H_2`$. Their nonzero integral resultant is divisible by $p$. But Hadamard on the Vandermonde matrix of all their roots, using that the two individual absolute discriminants are at least one, bounds its log absolute value by

~~~math
       (d_1+d_2)\left(\tfrac12\ln(d_1+d_2)+H_1+H_2\right)
                       =o(N)
~~~

by (20), a contradiction.

### A test using only the original prime cycles

At each sufficiently large index $k$, check all lengths $2^k\le N\lt 2^{k+1}$. For an eligible prime and multiplier let $`c_y`$ be the number of binary words giving the residue $y$. Define

~~~math
       D_N=\max_{p,x}\prod_{y:c_y>0}c_y^{c_y},\qquad b_N=N2^N,\qquad
       z_N=\max\{z\in\mathbb Z_{\ge0}:
                        2^{(2^z-1)b_N}\le D_N^{2^z}\}.
~~~

The maximizing inputs are precisely the entropy minimizers, since $`u_N=\ln2-(\ln D_N)/b_N`$. The comparison defining $`z_N`$ is exactly $`2^z u_N\le\ln2`$, and $`u_N\ge(\ln2)/N`$ by conditioning on all but one bit. Thus $`2^{z_N}\le N`$.

Ask whether at one such length and one maximizing input there is a nonzero signed polynomial on the first $N$ sites with its first $t$ Hasse coefficients zero modulo $p$, but whose reversal fails the same test, for some positive integer $t$ satisfying

~~~math
                        (z_N+2)^3 t^3\le 2^{4z_N}.
~~~

If the indices $k$ where this occurs have divergent sum of reciprocals, uniform exponential growth follows. Indeed under failure, outside $\mathcal E$ we have $`u_N=r_N`$ and

~~~math
       L_N\lt(z_N+1)\ln2-\ln\ln2\lt z_N+2,\qquad
       \frac{2^{4z_N/3}}{z_N+2}\le \frac{r_N^{-4/3}}{L_N}.
~~~

Thus the allowed depths are at most $`M_N`$, and the largest is comparable to $`M_N`$ for large $N$. Equation (18) forces reversal symmetry at every tested depth by reciprocity of $P$. Each band uses only integer comparisons and finite field arithmetic. No divergence of the indicated sum has been established.
