# Local Fourier bounds and translation invariance in Gowers norms

## An Abel average of translations

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ such that every positive power has degree $d$. Write

~~~math
     H=\ln M(\alpha),\quad L=\ln(1/H),\quad E=H^{-1/3}L,\quad
     c_*=12^{-1/3},\qquad B=dE/H .
~~~

Use sequences with $H\to0$, $d\ln(6n)=o(nH)$ and, for some fixed $\eta>0$,

~~~math
                      \ln d\le (2c_*-\eta)E.                         \tag{1}
~~~

In particular $B=o(n)$, since $`\ln d\ge(c_*-o(1))E`$ by the [degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). Condition (1) holds whenever $\limsup H(\ln d/\ln\ln d)^3<18$. Indeed if the latter quantity is bounded, $\ln\ln d\sim L/3$ by the lower bound and taking logs. Then $(\ln d/E)^3=(1+o(1))H(\ln d/\ln\ln d)^3/27$. The known lower bound for the normalized measure is $9/4-o(1)$.

Take $F=[0,n)\cap\mathbb Z$. Write $C_U$ for the probability of equal sums of powers of $\alpha$ at two independent uniform subsets of $U\subseteq F$. One can use instead the reduction $x$ of $\alpha$ at any $n$-bit prime with such a reduction. Indeed a nonzero signed difference has absolute norm at most $n^d\exp(nH)<p$ eventually.

Work on the cycle $\mathbb Z/n\mathbb Z$ with normalized counting measure. Let $T^j f(x)=f(x+j)$, $`\Delta_j f=f\,\overline{T^j f}`$. Use the Gowers norms with

~~~math
 \|f\|_{U^1}=|\mathbb E f|,\qquad
 \|f\|_{U^{r+1}}^{2^{r+1}}=\mathbb E_j\|\Delta_j f\|_{U^r}^{2^r}.
~~~

For $0<z<1$ put $\mathcal A_z f=(1-z)\sum_{j\ge0}z^j T^j f$. For each fixed $r\ge2$, $C>0$, use either statistic

~~~math
     D_r(U)=\max_{|j|\le CB}\|\mathbf1_U-T^j\mathbf1_U\|_{U^r},
     \qquad
     A_r(U)=\|\mathbf1_U-\mathcal A_{\exp(-1/B)}\mathbf1_U\|_{U^r}.
~~~

**Theorem.** If $-\ln C_U=H|U|+o(nH)$, then $D_r(U),A_r(U)\to0$. The same holds for every intersection of a fixed number of translates, including intersections clipped to subintervals.

For positive integers $b$ with $bH\to\ln 2$, and $k/n\to\xi\in(0,1/2)$, every fixed $\epsilon>0$ gives a $\gamma>0$ such that eventually

~~~math
 \boxed{\displaystyle
      \sum_{|U|=k} C_U^b=e^{o(n)},\qquad
      \sum_{\substack{|U|=k\\ \max(D_r(U),A_r(U))\ge\epsilon}}
                    C_U^b\le e^{-\gamma n}.}                        \tag{2}
~~~

Thus a fixed discrepancy detected by any of these tests costs an exponential fraction of the coefficient of $(w-1)^k$ in the [collision generating function](the-zeros-of-a-generating-function-of-collision-counts.md). This does not imply that individual sets are close to their translates in the number of changed positions. A random subset of a long interval can differ on many positions and still pass all these tests.

The proof gives a Fourier bound without (1) near all rationals of bounded denominator in [an exponential range](#frequencies-near-rationals). The full argument uses (1) to cover the entire frequency circle.

## Frequencies near rationals

Use the [submodular excess](residue-distribution-inside-a-large-collision-coefficient.md#near-equality-forces-balanced-counts) $R(J)=K(J)-H|J|$ on the integer line at threshold $\sqrt H$. Call a set $V$ in an interval of length $N$ tight when $R(V)=o(NH)$. Here $d\ln(6N)=o(NH)$ and (1) is temporarily dropped. For turns $\theta$ write $e(\theta)=\exp(2\pi\mathrm i\theta)$, and use $`\|\theta\|`$ for distance to the nearest integer.

We claim that if $V$ is tight and $|\sum_{i\in V}e(i\theta)|/N$ stays bounded below by a positive constant, then on a subsequence one of the following holds.

* $`B\|\theta\|\to0`$.
* For **every** fixed $`c<c_*`$ we have, eventually and for all integers $v\ge1$,

~~~math
                N\|v\theta\|+v H/L\ge\exp(cE).                       \tag{3}
~~~

For the proof, approximate $\theta$ by a reduced fraction $h/q$ of denominator at least two, with error at most $N^{-3}$. This changes the normalized exponential sum by $o(1)$ after translating the interval to start at zero. Use the [two-variable polynomial construction (2)](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#an-exponential-range-of-denominators) at width $N$. Write $r'$ for the inverse of $h$ modulo $q$ between $1$ and $q-1$. The primitive irreducible polynomial $G(T,X)$ obtained there has $m(G)\sim H$ for logarithmic Mahler measure. Its exponent pairs $(a,b)$ satisfy

~~~math
       0\le b\le k=o(qH/L),\qquad
       \mathop{\mathrm{width}}(qa+r'b)\lt N.                              \tag{4}
~~~

Here width is maximum minus minimum over the pairs. The second assertion follows from the width of the specialization, since distinct rows have distinct residues modulo $q$.

Suppose first that the pairs are noncollinear. Every nonzero integral linear form in $(a,b)$ has width at least $`\exp((c_*-o(1))E)`$. Divide the coefficients by their gcd and complete the resulting primitive form to a unimodular pair. The monomial substitution using these two forms as new exponent coordinates preserves irreducibility in the Laurent ring and Haar measure on the torus. Clearing monomial factors gives an ordinary primitive irreducible polynomial, and the width is its degree in one variable. Apply the [partial degree estimate (7)](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#a-degree-bound-in-just-one-variable). Uniformity follows by applying this argument to a minimizing form.

For each $v\ge1$ choose the nearest integer $j$ to $vh/q$ and put $t=vh-jq$. Then $tr'\equiv v\pmod q$. The integral form

~~~math
             \frac tq(qa+r'b)-\frac vq b
~~~

is nonzero, including when $t=0$. Its width is at most $`N\|vh/q\|+vk/q`$ by (4). Replacing the first term by $`N\|v\theta\|+v/N^2`$ and using $1/N^2=o(H/L)$ proves (3).

### The one-dimensional case

If the support is collinear, the [specialization argument after (6)](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#the-polynomial-through-the-required-point) gives, up to a Laurent monomial, $G=P(T^u X^w)$ with $P$ a minimal polynomial of $\alpha$ or $\alpha^{-1}$, $|qu+r'w|=1$ and $w\equiv\pm h\bmod q$. Indeed the one-variable polynomial in a primitive direction is irreducible up to monomials and vanishes at $\alpha^{\pm1}$. We strengthen the frequency estimate using the finite width in the construction.

In its [row recurrence](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#a-recurrence-on-the-rows), the selected rectangle has $m=o(q)$ rows. At large time width its nonzero minimizing lattice has log covolume per rank at most $(1+o(1))H$, and every vector is a multiple of $G$. Split monomials into lines parallel to the primitive vector $(u,w)$. On each line the coefficients form a polynomial divisible by $P$, as multiplication by $P(T^u X^w)$ acts separately on each line. Each line has at most $M=\lceil m/|w|\rceil$ consecutive positions. Project the lattice to one line, then repeat on the kernel with the remaining lines. The log covolume is at least the sum of the projected log covolumes, and the ranks add. Consequently the first slope at width $M$ for $\alpha$ or $\alpha^{-1}$ is at most $(1+o(1))H$.

By the [first slope and binary comparison (2)–(3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) the ordinary log support at $M$ is $O(MH)$. Independence of the initial $d$ powers gives $M/d\gg1/H$ since there is a nonzero relation. Apply the [fourth root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md). Writing $x=M/d$ gives

~~~math
        xH\gg x^{1/4}(\ln x)^{3/4},\qquad M\gg dH^{-4/3} L=B .
~~~

Since $m=o(q)$ we get $`\|h/q\|\le |w|/q=o(1/B)`$. The approximation error is also $o(1/B)$ as $B=o(N)$. This proves the first alternative.

### Covering the frequency circle

Reinstate (1). At any width $N$ with $d\ln(6N)=o(NH)$ and $`\ln N\le(2c_*-\eta/2)E`$, (3) is impossible. In fact, among the first $\lceil\sqrt{NL/H}\rceil+1$ multiples of $\theta$, two have circular distance at most $1/\lceil\sqrt{NL/H}\rceil$. Subtracting gives a positive $v$ with

~~~math
                N\|v\theta\|+v H/L\ll \sqrt{NH/L}+H/L .
~~~

Choose $c$ strictly between $`c_*-\eta/4`$ and $`c_*`$. Hence for every fixed $\epsilon>0$, uniformly over tight sets on such intervals,

~~~math
       \sup_{\|\theta\|\ge\epsilon/B}
                \left|\sum_{i\in V}e(i\theta)\right|=o(N).           \tag{5}
~~~

We next use these intervals inside words of unrestricted length.

## Local sums and small intervals of frequencies

Suppose $V\subseteq F$ with $R(V)=o(nH)$. This holds for $U$ in the first assertion of the theorem by the [scalar estimate for the excess](residue-distribution-inside-a-large-collision-coefficient.md#near-equality-forces-balanced-counts). It continues to hold uniformly after any fixed number of translations, intersections and interval restrictions, or unions of the resulting sets. Indeed $R$ is nonnegative and submodular, every interval of length at most $n$ has excess $o(nH)$, and a cyclic shift can be cut into two ordinary translates intersected with intervals.

Consider any function $g$ that is a sum of a bounded number of indicators of such sets with coefficients of modulus at most one. Take $N=\lfloor B K\rfloor$ with $K\to\infty$ sufficiently slowly that $N=o(n)$ and $\ln K=o(E)$. Then $\ln N=\ln d+o(E)$ and $d\ln(6N)=o(NH)$, so (5) is available. We claim that for each fixed $\epsilon>0$,

~~~math
 \mathbb E_{x\bmod n}\ \sup_{\|\theta\|\ge\epsilon/B}
       \left|\frac1N\sum_{j=0}^{N-1}g(x+j)e(j\theta)\right|^2
                                                            =o(1).   \tag{6}
~~~

For a single set $V$ and any disjoint intervals $J_i$ of length $N$ in $F$,

~~~math
       \sum_i R(V\cap J_i)\le R(V)+\sum_i R(J_i).
~~~

Indeed adjoin the intervals successively to $V$ and telescope by submodularity. The intersection at each step is unchanged by the earlier intervals. Each $R(J_i)=o(NH)$ by the interval bound at width $N$. Group all nonwrapping windows by their starting positions modulo $N$. The sum of their intersection excesses is $o(nNH)$ by the last display. Thus all but $o(n)$ windows have intersection excess $o(NH)$, by taking a sufficiently slow error threshold. Apply (5) to those windows. The $O(N)$ wrapping windows have negligible proportion. The triangle inequality proves (6) for the stated functions.

Write $\widehat g(j)=\mathbb E_x g(x)e(-jx/n)$. For **every** $\delta\to0$ we deduce

~~~math
     \sup_{\|\theta\|\ge\epsilon/B}
       \ \sum_{\|j/n-\theta\|\le\delta/B} |\widehat g(j)|^2=o(1).
                                                                         \tag{7}
~~~

Choose $K$ above slowly enough that $\delta K\to0$. By Parseval the mean square in (6) at a fixed $-\theta$ is the sum of the squared coefficients weighted by $|N^{-1}\sum_{l<N}e(l(j/n-\theta))|^2$. These weights are $1-o(1)$ on the indicated interval. This proves (7) uniformly, including functions made using input-dependent shifts.

## Passing through all orders of the Gowers norms

Take $f=\mathbf1_V-T^a\mathbf1_V$ with $|a|\le CB$. Put $g_0=f$ and $g_j=\Delta_{h_j}\cdots\Delta_{h_1}f$ with independent uniform shifts $h_i$ in the cycle. For each fixed $j$ all these functions are covered by (6)–(7) by expanding products as intersections. We show by induction that for **every** $\delta\to0$,

~~~math
      \mathbb E_{h_1,\ldots,h_j}\ \sup_{\theta}
            \sum_{\|l/n-\theta\|\le\delta/B}|\widehat g_j(l)|^2=o(1).
                                                                         \tag{8}
~~~

At $j=0$ use (7) away from zero. For centers within $\epsilon/B$ of zero the multiplier $1-e(al/n)$ has modulus at most $2\pi C(\epsilon+\delta)$ on the interval, and the squared Fourier mass of $\mathbf1_V$ is at most one. Let $\epsilon$ decrease after the input limit.

For any function $g$, expanding the Fourier series and using orthogonality in $h$ gives

~~~math
          \mathbb E_h |\widehat{\Delta_h g}(l)|^2
                 =\sum_u |\widehat g(u)|^2|\widehat g(u-l)|^2 .
~~~

Sum over $`\|l/n\|\le\delta/B`$. For $g=g_j$, Parseval and $|g_j|\le1$ bound this by the supremum in (8). Thus the expected mass for $g_{j+1}$ around **zero** tends to zero for every shrinking $\delta$. To extend to every center, choose $\epsilon\to0$ sufficiently slowly that (7) still holds for $g_{j+1}$ with the given $\delta$, uniformly in its shifts. The omitted centers are covered by the just-proved zero estimate with radius $(\epsilon+\delta)/B$. This proves (8).

In particular $\mathbb E|\widehat g_{r-1}(0)|^2=o(1)$, which is exactly $`\|f\|_{U^r}^{2^r}=o(1)`$. The proof is uniform for $|a|\le CB$. This gives the sharp cutoff assertion $D_r(V)=o(1)$.

## Abel averaging and its converse

Let $z=e^{-1/B}$. The triangle inequality gives $A_r(V)\le D_r(V)+2z^{\lfloor CB\rfloor+1}$, using the norm bound by the supremum norm in the tail. Conversely, for every integer $j\ge1$ the identity

~~~math
         I-T^j=\left(I-T^j+\frac{1-z}{z}\sum_{l=0}^{j-1}T^l\right)
                         (I-\mathcal A_z)
~~~

follows by multiplying out $I-\mathcal A_z=z(I-T)(I-zT)^{-1}$. Translation is an isometry. Hence $D_r(V)\le(2+CB(1-z)/z)A_r(V)$, including negative shifts by translation. Thus convergence of the one Abel discrepancy to zero is equivalent to convergence of the sharp discrepancies for every fixed $C$. The triangle inequality used here is the usual one for Gowers norms of order at least two, obtained by expanding the cube and applying Cauchy–Schwarz in each direction.

## The collision coefficient

Use the [cover and weight bound (6)](residue-distribution-inside-a-large-collision-coefficient.md#transferring-the-estimate-to-a-weighted-random-set). At $bH\to\ln 2$ and $k/n\to\xi\in(0,1/2)$ it gives the first equality in (2). If the second estimate fails for every fixed saving, on a sequence a single covering set $V$ must receive restricted weight $\exp(o(n))$ and satisfy $R(V)=o(nH)$. In particular $D_r(V),A_r(V)=o(1)$.

Take a uniform $k$-subset $U$ of $V$, put $p_0=k/|V|$ and $g=\mathbf1_U-p_0\mathbf1_V$. For each fixed $r\ge2$ and $\tau>0$ we have

~~~math
                   \Pr(\|g\|_{U^r}\ge\tau)\le e^{-c_{r,\tau} n}       \tag{9}
~~~

for sufficiently large $n$. Indeed expand the norm to the power $2^r$ as the average of the products on the $2^r$ vertices $x+\sum_i\omega_i h_i$ of the cube. Repeated vertices occur with probability $O_r(1/n)$, since any collision of distinct vertices imposes a relation with some coefficient $\pm1$. On distinct vertices the expected centered product is $O_r(1/|V|)$. A vertex outside $V$ gives zero, and inside $V$ sampling without replacement differs from independent sampling by at most the probability of a repeated draw in $2^r$ draws of labels with replacement. The independent expectation vanishes. Since $|V|\ge k\gg n$, the expected norm power tends to zero. Exchanging two membership labels changes the average by $O_r(1/n)$, since each cube vertex is uniform. The martingale exposing $k$ successive draws thus has differences $O_r(1/n)$ by coupling completions with a transposition. Bounded differences gives (9).

Both discrepancies for $U$ are at most the corresponding ones for $V$ multiplied by $p_0$, plus $`2\|g\|_{U^r}`$. By (9) only an exponentially small fraction of the $k$-subsets of $V$ pass the discrepancy cutoff. Inserting this fraction into the weight bound contradicts the full restricted exponent. Choosing a sequence with loss tending to zero if necessary shows that the saving is uniform for fixed $\eta,\xi,r,C,\epsilon$.

For example, at $r=2$ a single Fourier coefficient of fixed normalized size at frequency at least $\epsilon/B$ from zero already forces a discrepancy for some shift of size $O_\epsilon(B)$. At higher orders one tests averages of products on additive cubes. The theorem leaves open both the large-degree regime outside (1) and the absolute positive growth rate for ordinary sums.
