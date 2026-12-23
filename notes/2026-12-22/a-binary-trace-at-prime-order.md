# A binary trace at prime order

A single second-order recurrence in a prime cyclic group suffices for the uniform growth question. Its **period** can be prescribed to be prime. The length of the binary test can be chosen using only that period.

## A finite test

Let $q\ge5$ be prime. Test the primes $p\equiv\pm1\bmod q$ up to $2^q$. At each $p$ take the $`y\in\mathbb F_p`$ for which the sequence

~~~math
      C_0(y)=2,\qquad C_1(y)=y,\qquad
      C_{i+1}(y)=y C_i(y)-C_{i-1}(y)
~~~

has exact period $q$. Equivalently $y=z+z^{-1}$ where $z$ has order $q$ in $`\mathbb F_{p^2}^\times`$, since $`C_i(y)=z^i+z^{-i}`$ and $`C_q(y)=2`$ forces $z^q=1$. Put

~~~math
      S_m(y;p)=\ln\left|\left\{\sum_{i=1}^m b_i C_i(y)
                          \bmod p:b_i\in\{0,1\}\right\}\right|.
~~~

Write $`E_m`$ for minus the log of the largest probability under independent fair bits. Use natural logs except in $`\log_2`$.

**Theorem.** Uniform exponential growth for ordinary powers is equivalent to the following assertion. For some $c>0$ and **infinitely many prime periods** $q$, every test above satisfies

~~~math
                   S_m(y;p)\ge cm,\qquad m=\lfloor\log_2 q\rfloor .   \tag{1}
~~~

One may use $`E_m`$ in place of $`S_m`$. One may even choose an arbitrary integer length $m=m(q,p,y)$ tending uniformly to infinity with $q$ and satisfying $`m\le\min(q,\lceil\log_2 p\rceil)`$. In the test one may replace $2^q$ by $e^{\lambda q}$ for any fixed $\lambda>0$.

Here uniform exponential growth means a positive lower bound on log support per bit for ordinary binary sums of the first $`n=\lceil\log_2 p\rceil`$ powers modulo every sufficiently large prime $p$ and every multiplier of order at least $n$.

We prove two quantitative assertions.

* Along any sequence with $m\to\infty$ in the stated range and $`E_m/m\to0`$, there is a nontorsion algebraic unit $\alpha$ of degree $o(m)$ reducing to a root of $X^2-yX+1$ such that, with $H=\ln M(\alpha)$,

~~~math
                         E_m\ge (1-o(1))mH .                         \tag{2}
~~~

* If uniform growth fails, there are arbitrarily small fixed numbers $H>0$ such that at every sufficiently large prime period $q$ some test has $\ln p\le (H/2+o(1))q$ and

~~~math
    \boxed{\displaystyle
        S_m(y;p)=\min(mH,\ln p)+O_H(\ln(2+\min(m,\ln p)))
                    \qquad(m\ge1).}                                  \tag{3}
~~~

The constants in (3) can depend on the fixed unit selected for $H$. All lengths use the same $p,y$. At $`m=\lfloor\log_2 q\rfloor`$, almost every reindexing $`y\mapsto C_a(y)`$ with $a$ nonzero modulo $q$ instead gives $`S_m\ge m\ln2-O(\ln m)`$, even for this very orbit.

The lower bound in (1) is open. In particular (3) describes what would have to be ruled out in prime cyclic groups. At lengths proportional to log group size we obtain [an interval of steps at each prime divisor](#an-interval-of-steps-at-every-prime-divisor) and [a typical-step estimate for the full modulus](#a-sparse-progression-in-the-full-trace-modulus).

## Recovering a unit at the original length

We give details for (2), including the case $p\equiv-1\bmod q$. For a list $A$ in an abelian group and $v>0$ write

~~~math
          B_v(A)=\min_L\{\ln\det L+v(|A|-\mathop{\mathrm{rank}}L)\}
~~~

over integer relation lattices on the list, with covolume in their real span and $\det 0=1$. Put $u=\ln\sqrt2$. We use the [binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) valid in any abelian group. For log support $S$ and minus log peak $E$ it gives

~~~math
                E\le S\le 2B_u(A)\le96 E.
~~~

Let $A$ be the list of $m$ traces in (1), with $`E_m=o(m)`$. Choose $z$ of order $q$ with $y=z+z^{-1}$. Since

~~~math
                (z-z^{-1})z^i=C_{i+1}(y)-z^{-1} C_i(y),
~~~

the binary support of $1,z,\ldots,z^{m-1}$ has log size at most $`2S_m+\ln2=o(m)`$. Here the second list of traces starts with $`C_0`$ and the scalar on the left is nonzero. Padding and blocking give log size $o(m)$ for each initial list of powers of width up to $4m+2$. Their lattice costs at $2u$ are $o(m)$ by comparison at $u$ and $`B_{2u}\le2 B_u`$.

Take largest-rank minimizers at $2u$ on the powers. We recall the [minimizing spans argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The index of the full kernel on a positive width is $p$ or $p^2$, since its image is a nonzero $`\mathbb F_p`$-space in $`\mathbb F_{p^2}`$. The minimizer is primitive in the kernel. Its saturation index in the ambient integer lattice is a power of $p$ smaller than $p$ since its log determinant is $`o(m)<\ln p`$. Thus it is saturated. This is the only index modification needed for the quadratic field.

At widths from $2m+1$ to $4m+2$ the codimensions are positive, $o(m)$ and weakly decreasing. Indeed the cost is smaller than $\ln p$, and each minimizing span and its shift embed in the next one. Some two consecutive codimensions agree. At the first of these two widths $l$ the cited argument gives the minimizing span as the multiples of a primitive integer polynomial $G$ of degree $k=o(m)$ in degrees below $l$, with nonzero constant term. In particular $G(z)=0$ by saturation.

Its log measure is $o(1)$. The integer lattice is generated by the $l-k$ successive shifts of $G$ by Gauss's lemma. Gram–Schmidt in shift order leaves real polynomial multiples of $G$ with monic quotients, of coefficient norm at least $M(G)$ by Jensen. Thus $`(l-k)\ln M(G)\le B_{2u}([1,z,\ldots,z^{l-1}])=o(m)`$. Both extreme coefficients of $G$ are units eventually. An irreducible factor through $z$ modulo $p$ therefore gives an algebraic unit $\alpha$ of degree at most $k$ with $H\le\ln M(G)$. It is nontorsion since any order of $\alpha$ would be divisible by $q$ and require degree at least $q-1$.

For any $`0<v\le u`$ the lattice cost $`B_v(A)`$ is identical at the lift $`A_\alpha=(\alpha^i+\alpha^{-i})_{1\le i\le m}`$. To see this, send a relation vector $c$ on $A$ to the coefficients of

~~~math
                       \sum_{i=1}^m c_i(X^{m-i}+X^{m+i}),
~~~

padded to width $l$. This is a similarity of ratio $\sqrt2$ into the power kernel. Every rank-$`j`$ orthogonal quotient of a minimizing lattice at $v$ has determinant at most $e^{vj}$ by comparison with its kernel. For the image the upper bound becomes $e^{(v+u)j}$. Projection off the minimizing span at width $l$ would, if of positive rank $j$, give a lattice of determinant at most $e^{2uj}$ by contraction on the orthogonal quotient. Adjoining this image to the minimizing lattice contradicts largest-rank minimality. Thus every such polynomial in the image is divisible by $G$, and every minimizing relation holds at $\alpha$. The opposite inclusion of relation kernels follows by reduction. This proves the claim.

## The reflected pivot estimate

Let $\alpha$ be any nontorsion algebraic unit, $H=\ln M(\alpha)\to0$, and $mH\to\infty$. In (2) the last condition follows from $\deg\alpha=o(m)$ and the [one-variable estimate (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md). Write $B$ for the finite Blaschke product with zeros at the conjugates inside the disk. As in the [single-pivot calculation](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks), write

~~~math
       g=1-\overline{B(0)}B=\sum_{j\ge0}g_j X^j,\qquad
       c=g_0=1-e^{-2H},\quad
       \sum_{j\ge1}|g_j|^2=c(1-c).
~~~

The coefficients are real by conjugate pairing. Set $`G_+=g-c`$. We have $`\|G_+\|_\infty\le2`$ and therefore

~~~math
                  \sum_{j\ge0}|[X^j]G_+^2|^2\le 4c .                \tag{4}
~~~

Let $`I\subseteq\{1,\ldots,m\}`$ and take an integer relation lattice on the trace list restricted to $I$. Echelon its basis by increasing highest index, then apply Gram–Schmidt. A residual $v$ of pivot $k$ has $`|v_k|\ge1`$ and $`\sum_{i\le k} v_i(X^{k-i}+X^{k+i})`$ vanishes at all contracting conjugates. This polynomial is orthogonal to $g$ in the circle inner product by division by $B$. It follows that

~~~math
    \|v\|_2^2\ge1+
       \frac{(c+g_{2k})^2}{\displaystyle
           \sum_{i\in I,\ i\lt k}(g_{k-i}+g_{k+i})^2}.                  \tag{5}
~~~

We use this only where the numerator is positive, in which case a zero denominator excludes the pivot. Enlarging $I$ to the full interval gives an upper bound on the denominator of

~~~math
                    c(1-c)+[X^{2k}]G_+^2 .
~~~

Indeed the square terms omit $`g_k^2`$ from the sum of all positive-index squares and the cross terms equal the indicated coefficient less $`g_k^2`$.

For $\gamma=(mc)^{-1/4}$, at most $O(1/(\gamma^2c))=o(m)$ indices $k$ have either $`|g_{2k}|>\gamma c`$ or $`|[X^{2k}]G_+^2|>\gamma c`$, by (4) and Parseval. All other pivots contribute at least $(1-o(1))H$ in log norm. For the threshold $`v_*=\sqrt H`$ a nonpivot costs at least $H$. Hence

~~~math
      B_{v_*}\big((\alpha^i+\alpha^{-i})_{i\in I}\big)
                     \ge H|I|-o(mH).                               \tag{6}
~~~

The error is uniform in the mask. Apply the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) and Fourier inversion as in [the proof of (3) for shuffled positions](the-sharp-abel-constant-after-shuffling-and-erasing.md#reducing-the-set-of-possible-witnesses). For a finite list in a prime cycle or a torsion-free abelian group, minus log peak is at least $`(1-o(1))B_v`$ as $v\to0$, uniformly in the list. In the scalar estimate take the integer parameter $\lfloor v^{-2}\rfloor$ and use $`|\cos(\theta/2)|\le\exp(-(1-\cos\theta)/4)`$. In particular the same lower bound (6) holds for minus log peak. For the full trace list in the finite group, use equality of the costs at $`v_*`$ proved above and apply this comparison there. This proves (2).

## One trace for each prescribed prime period

If uniform growth fails, the [ordinary common lift](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives nontorsion algebraic units of arbitrarily small positive log measure $H$. They are reciprocal for $H$ small by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169). Fix one such $\alpha$ with $`0<H<1/50`$. Let $P$ be its monic minimal polynomial of degree $2d$ and write

~~~math
             P(X)=X^d Q(X+X^{-1}),\qquad \tau=\alpha+\alpha^{-1}.
~~~

Then $Q$ is the monic minimal polynomial of $\tau$ of degree $d$. For odd prime $q$ let $`\Psi_q`$ be the minimal polynomial of $`\zeta_q+\zeta_q^{-1}`$ with $`\zeta_q`$ a primitive complex $`q`$th root of unity. Set

~~~math
                 b=b_q=\max_{a\in\mathbb Z}\gcd(Q(a),\Psi_q(a)).
~~~

The [single modular trace theorem](../../research/lehmer-mahler-measure/one-modular-trace-captures-the-reflected-coloring-rate.md) gives

~~~math
     \ln b=qH/2+o_\alpha(q),\qquad
                     p\mid b\ \Longrightarrow\ p\equiv\pm1\bmod q   \tag{7}
~~~

for all sufficiently large prime $q$, with $p$ prime. In that theorem the estimate on the loss uses the [greatest common divisor bound for units](https://arxiv.org/pdf/math/0309215#page=4) in the splitting field. The maximum is attained since every such gcd divides the nonzero resultant. Take a maximizing $y$. In the free quadratic algebra modulo $b$ with $Z^2-yZ+1=0$, we have $`\Phi_q(Z)=Z^{(q-1)/2}\Psi_q(y)=0`$, so $`C_i(y)=Z^i+Z^{-i}`$ is periodic modulo $b$. Modulo each prime $p\mid b$ the period is exactly $q$, since $p\ne q$ and each root of $`\Phi_q`$ has order $q$. In particular any one prime divisor works for the test, once $`H<\min(2\lambda,2\ln2)`$ for the chosen cap.

### Counting in the trace field

We claim for each $B>1$ dividing $b$, including $b$ itself, that

~~~math
        S_m(y;B)=\min(mH,\ln B)+O_\alpha(\ln(2+\min(m,\ln B)))        \tag{8}
~~~

for all $m\ge1$, where $`S_m(y;B)`$ uses the same subset sums reduced modulo $B$.

At an embedding $\sigma$ of $K=\mathbb Q(\tau)$, choose one of the two roots $`\lambda_\sigma`$ of $X^2-\sigma(\tau)X+1$ with $`|\lambda_\sigma|\ge1`$. Then $`\sum_\sigma \ln|\lambda_\sigma|=H`$ and all native trace sums through index $m$ at this embedding have modulus at most $`2m|\lambda_\sigma|^m`$. They lie in $\mathbb Z[\tau]$. For any nonzero difference between two such sums congruent modulo $B$, its absolute norm is at least $B$. Indeed evaluation at $y$ is a surjection from that order to $\mathbb Z/B$ and the principal ideal of the difference lies in the kernel. The absolute norm is the index of the principal ideal.

Scale each embedding by its indicated radius. The separation in maximum norm within a fiber is at least $(B/((2m)^d e^{mH}))^{1/d}$. Packing disjoint balls of half that radius in the enlarged unit ball gives the following upper bound on log multiplicity.

~~~math
                         (mH-\ln B)_++O_\alpha(\ln(2m)).
~~~

With $B=1$ the packing argument gives the native upper bound $`mH+O_\alpha(\ln(2m))`$.

For the native lower bound use just the embeddings with $`|\lambda_\sigma|>1`$, respecting complex conjugate pairs as real planes. On this real space the diagonal contraction with entries $`\lambda_\sigma^{-1}`$ has determinant of absolute value $e^{-H}$ and the all-ones vector is cyclic by distinctness. The [triangular rounding theorem (2)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) gives the associated infinite binary attractor positive volume since $e^{-H}>48/49$. In each embedding normalize a length-$`m`$ trace sum by $`\lambda_\sigma^{-m}`$. Its coordinates are

~~~math
         \sum_{i=1}^m b_i\lambda_\sigma^{i-m}
                +\lambda_\sigma^{-m}\sum_{i=1}^m b_i\lambda_\sigma^{-i}.
~~~

The first sum runs through all length-$`m`$ prefixes in the binary attractor. The second sum and the omitted tail of the attractor are each $`O_\alpha(|\lambda_\sigma|^{-m})`$ in modulus. Boxes of these radii, enlarged by a fixed factor and centered at all normalized readings, therefore cover the attractor. Their volumes are $`O_\alpha(e^{-mH})`$, proving that log support is at least $`mH-O_\alpha(1)`$.

Subtract the multiplicity bound and combine with the native and modular upper bounds. For $m>\lceil\ln B/H\rceil$, keep just the prefix of that latter length for the lower bound, giving the stated logarithmic error in (8). In particular (3) follows. This argument counts distinct sums and does not claim exact logarithmic error for minus log peak.

### Reindexing at the original prime

For any admissible $p,q,y$, if $a$ is uniform on the nonzero residues modulo $q$, the value $`C_a(y)`$ is uniform on $(q-1)/2$ distinct traces. Two equal traces give the same unordered pair of inverse roots. For two distinct words the difference of their readings as a polynomial in the trace is nonzero modulo $p$ and has degree at most $m$ by the monicity of $`C_i`$ for $i\ge1$. The mean collision probability of two independent fair words at $`C_a(y)`$ is consequently at most

~~~math
                     2^{-m}+\frac{2m}{q-1}.
~~~

Take $`m=\lfloor\log_2 q\rfloor`$. Markov's inequality and the reciprocal collision bound on support give $`S_m(C_a(y);p)\ge m\ln2-O(\ln m)`$ outside a fraction $O(1/m)$. In particular an estimate for a typical generator would miss the slow sequence in (3).

### A whole interval of inverse steps

Let $`m=\lfloor\log_2 q\rfloor`$. Under failure, for every fixed $c>0$ there is a $\delta>0$ such that at every sufficiently large prime $q$ one test in (1) satisfies

~~~math
       S_m(C_{k^{-1}\bmod q}(y);p)\le cm
                   \qquad (1\le k\le\delta m).                       \tag{8a}
~~~

In particular all these exceptions occur at a single $p$. To see this, choose the fixed unit with $`H<c/2`$ as well as the earlier size and cap constraints. For $p\mid b$ choose $z$ as above, so $P(z)=0$ modulo $p$. Set $a=k^{-1}\bmod q$ and write $i=kj+l$ with $`0\le l<k`$. The summands in class $l$ use

~~~math
             C_{ai}(y)=z^{al}z^j+z^{-al}z^{-j}.
~~~

The available $j$ form an interval of length at most $L=\lceil m/k\rceil$. Their ordinary binary sums at $\alpha$ have log support at most $`LH+O_\alpha(\ln(2L))`$ by the same embedding packing used for (8), now in $\mathbb Q(\alpha)$ and with the initial exponent removed. A value at $\alpha$ determines its value at $\alpha^{-1}$ by reciprocity. Reducing the two evaluations therefore determines the entire modular sum from this class. Summing the log bounds over classes gives

~~~math
            S_m(C_a(y);p)\le mH+O_\alpha(k\ln(2+m/k)).
~~~

Taking $\delta$ small proves (8a). The traces are distinct since equality would require two denominators equal up to sign modulo $q$, impossible for distinct positive denominators below $q/2$.

Thus in (1) it would suffice to prove that for some fixed $c>0$ and an unbounded sequence of prime periods the maximum number of traces with $`S_m(y;p)\le cm`$ at any one tested $p$ is $o(m)$. Under uniform growth that number is eventually zero for some $c$ by (2).

### Both directions of the test

Under failure of uniform growth choose the fixed unit in (7) with $`H<\min(c/2,2\lambda,1/50)`$. Equation (3) violates the required lower bound at every sufficiently large prime period, including the variant with any uniformly diverging choice of lengths. Conversely, if no positive lower bound holds at arbitrarily large periods, select a sequence of tests with $`E_m/m\to0`$. The lift in (2) gives arbitrarily small positive unit log measures. These imply failure of uniform growth by the [fixed-unit reduction to ordinary powers](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test). This proves the equivalence.

## An interval of steps at every prime divisor

A stronger comparison at the scale of the log group size holds for a whole interval of steps. This works for **every divisor** $B>1$ of $b$, including individual primes.

Under failure we can choose the units in (3) to attain the least positive log measure through their degree and to have least degree among ties. Indeed at each degree bound the coefficient bounds give only finitely many monic integer polynomials up to any fixed measure. These minima tend to zero by the ordinary common lift. No positive power of such a chosen unit loses degree. Otherwise the norm down to the field of that power would give a nontorsion unit of smaller degree with log measure at most $H$. This follows by multiplying the moduli in each fiber of embeddings, and the norm is nontorsion since its power is a nonzero power of $\alpha$. Consequently $\ln M(\alpha^k)=kH$ for every $k\ge1$.

Fix $`0<\epsilon<1/2`$. Choose a sufficiently small $`\eta_\epsilon>0`$ as below. For every such fixed unit with $`H<\eta_\epsilon`$, all sufficiently large prime $q$, all $B>1$ dividing $b$, all $`1\le k\le\eta_\epsilon/H`$ and all $m\ge1$, put

~~~math
       U=\min(mkH,\ln B),\qquad D_m=\ln(2+\min(m,\ln B)).
~~~

Then

~~~math
   \boxed{\begin{aligned}
       (1-\epsilon/2)U-O_{\alpha,\epsilon}(D_m)
          &\le E_m(C_k(y);B)
          \\ &\le S_m(C_k(y);B)\le U+O_{\alpha,\epsilon}(D_m).
   \end{aligned}}                                                    \tag{8b}
~~~

To prove this, apply the reflected pivot estimate at $\beta=\alpha^k$ with $h=kH$. For any fixed small $\gamma>0$, (4) gives at most $O(1/(\gamma^2 h))$ exceptional indices, now using $c=1-e^{-2h}$ and this fixed tolerance. All other pivots have log norm at least

~~~math
                  \frac12\ln\left(1+
                 \frac{(1-\gamma)^2 c}{1-c+\gamma}\right)
                    \ge (1-\epsilon/4)h
~~~

by choosing $\gamma$ small and then $`\eta_\epsilon`$ small. With lattice threshold $\sqrt h$ this also bounds the cost of a nonpivot from below. Decrease $`\eta_\epsilon`$ so the scalar comparison for (6) retains a factor of at least $1-\epsilon/4$. Native minus log peak is thus at least $`(1-\epsilon/2)mh-O_\epsilon(1)`$, including the exceptional-index cost. The choices are uniform in the degree.

The trace of $\beta$ is $`C_k(\tau)`$, so evaluation at $y$ on $\mathbb Z[\tau]$ restricts to a surjection $\mathbb Z[\beta+\beta^{-1}]\to\mathbb Z/B$ with trace image $`C_k(y)`$. Use the packing bound of (8) in that trace field, with $h$ replacing $H$. Up to length $\lceil\ln B/h\rceil$ the reduction loses at most $`h+O_{\alpha,\epsilon}(\ln(2m))`$ in minus log peak. Indeed any one residue combines at most the corresponding number of distinct lifted values given by the multiplicity bound. The constants are uniform over the finitely many $k$ for the chosen unit. The same packing estimate gives the support upper bound. For larger $m$ retain the lower bound at $\lceil\ln B/h\rceil$ since adding independent terms cannot increase the largest probability. The log support is at most $\ln B$. This proves (8b).

In particular take $`C_\epsilon\ge4/\eta_\epsilon`$ and $`t=\lceil C_\epsilon\ln B\rceil`$. Uniformly over these divisors, for every integer in the indicated interval we have

~~~math
   \boxed{\displaystyle
      \frac{1}{C_\epsilon H}\le k\le\frac{\eta_\epsilon}{H}
       \quad\Longrightarrow\quad
       E_t(C_k(y);B)\ge(1-\epsilon)\ln B,\qquad
       S_t(y;B)\le (C_\epsilon H+o(1))\ln B .}                        \tag{8c}
~~~

Indeed $tkH\ge\ln B$ and $\ln B\to\infty$ uniformly by (7). The second inequality follows from (8). The length of this interval of steps can be arbitrarily large under failure, while the coefficient $`C_\epsilon H`$ can be arbitrarily small. We chose the constants before the unit, and the unit before the prime period.

## A sparse progression in the full trace modulus

For the full modulus in (7), almost every step gives high entropy at length proportional to $\ln b$ in the following quantitative sense.

**Claim.** Fix $`0<\epsilon<1/2`$. There is an absolute choice $`K_\epsilon`$ depending only on $\epsilon$ such that for each fixed reciprocal unit above with $H$ sufficiently small in terms of $\epsilon$, at every sufficiently large prime $q$ the following holds. Set $`t=\lceil K_\epsilon\ln b\rceil`$ and take $a$ uniform among nonzero residues modulo $q$. With probability at least $1-\epsilon$,

~~~math
        E_t(C_a(y);b)\ge (1-\epsilon)\ln b,
        \qquad
        S_t(y;b)\le (K_\epsilon H+o(1))\ln b .                       \tag{9}
~~~

Here length sufficiency may depend on the unit. The second assertion is deterministic by (8). The first controls even the most frequent sum in the same cyclic group. The argument gives a lower bound after erasures as well.

Set $N=(q-1)/2$, $\theta=(2t+1)/q$ and take $H$ sufficiently small that $t\le N$. Modulo $b$ the reindexed list equals, up to order, the original trace list on

~~~math
          I=\{1\le i\le N:a^{-1}i\bmod q\in[-t,t]\}.
~~~

Indeed $`C_{ai}(y)=C_i(C_a(y))`$ and each nonzero residue has a unique representative up to sign in $[1,N]$. Thus $`|I|=t`$. Use the positive weights $`\nu(j)=g_j^2/(c(1-c))`$ from the reflected pivot estimate and let $\mu$ put the mass $\nu(j)$ at $a^{-1}j\bmod q$ for $1\le j\le q-2$. For any fixed small $\gamma>0$ the [interval estimate (6)](retention-at-a-constant-times-the-log-count.md#intervals-in-the-finite-word), with original width $q-1$, gives

~~~math
  \Pr_a\{\exists J\ni0,\ |J|=2t+1,\ \mu(J)\ge(1+\gamma)\theta\}
                 \ll_\gamma (H+1/q)/\theta .                         \tag{10}
~~~

Here $J$ ranges over cyclic intervals. For any pivot $k\in I$, every $k\pm i$ in the denominator of (5) satisfies $1\le k\pm i\le 2N-1$ and maps under $a^{-1}$ into $a^{-1}k+[-t,t]$, an interval containing zero. The indices $k\pm i$ are distinct. Consequently outside the event in (10) the sum of the individual squares in that denominator is at most $c(1-c)(1+\gamma)\theta$.

For this fixed unit the cross terms are negligible away from a bounded set of initial pivots. Indeed

~~~math
      2\sum_{i\in I,\ i\lt k}|g_{k-i}g_{k+i}|
              \le 2\sqrt{c(1-c)}\left(\sum_{j>k}|g_j|^2\right)^{1/2}.
~~~

Since $`\theta\to K_\epsilon H>0`$, beyond some fixed index depending on the unit and the constants, this is at most $\gamma c(1-c)\theta$ and $`|g_{2k}|\le\gamma c`$. The denominator bound also holds for every subset of $I$ by monotonicity of the sum of the squared pairs. Thus (5) gives log norm at least

~~~math
         \frac12\ln\left(1+
             \frac{(1-\gamma)^2(e^{2H}-1)}{(1+2\gamma)\theta}\right)
                     \ge (1-\epsilon/4) H/\theta
~~~

by taking $\gamma$ small and then $`K_\epsilon`$ large. Use lattice threshold $\sqrt{H/\theta}$ so that the same lower bound holds on nonpivots. Increasing $`K_\epsilon`$ ensures the scalar comparison used for (6) on the native list retains a factor of at least $1-\epsilon/4$ in the lower bound and the probability in (10) is at most $\epsilon$. Therefore simultaneously for every $A\subseteq I$ the native minus log peak is at least

~~~math
                  (1-\epsilon/2)|A| H/\theta-O_{\alpha,\epsilon}(1).
~~~

Transfer to the modulus $b$ by the packing bound through $N$ with $B=b$. The log multiplicity loss is at most $`(NH-\ln b)_++O_\alpha(\ln q)=o_\alpha(\ln b)`$ by (7). Each modular probability is at most the largest native probability times the maximum multiplicity. Since $tH/\theta\sim\ln b$, this proves (9) and gives the lower bound $`(1-\epsilon/2)(|A|/t)\ln b-o_{\alpha,\epsilon}(\ln b)`$ after erasures.

For this contrast the order of the choices matters. The constant $`K_\epsilon`$ is chosen before the unit. The unit can then be taken with $`K_\epsilon H`$ arbitrarily small under failure. The proof does not give a uniform threshold in $q$ across different units or a contradiction to the contrast in (9).
