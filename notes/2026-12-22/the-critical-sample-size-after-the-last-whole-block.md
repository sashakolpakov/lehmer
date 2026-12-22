# The critical sample size after the last whole block

Take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$.
Use the [last whole block test](a-finite-abel-test-at-the-last-whole-block.md),
writing $`Y_m`$ for the binary sums of $1,x,\ldots,x^{m-1}$ and

~~~math
 S=\ln|Y_n|,\quad s=S/n,\quad P=\ln p,\qquad
 J=\lfloor P/S\rfloor,\quad D=1-(\ln|Y_{Jn}|-S)/P .
~~~

Assume $D\to0$. Thus $s\to0$ and $JS\sim P$. We make no assumption
that the input minimizes any count. All entropies are in nats.

## Sampling a given number of positions

Fix $`0<c<1/4`$ and $cn\le m\le (1-c)Jn$. For each target
$i\in[0,m)$, sample a uniform set $A$ of $k$ other positions.
Let $`\mu_A`$ be the law of their sum with independent fair bits.
Let $`I_{i,k}`$ denote the information about a fresh fair bit $B$
given the mask and the sum with $Bx^i$ added. Write

~~~math
 d_i(A)=\tfrac12\sum_y|\mu_A(y)-\mu_A(y-x^i)|,\qquad M=ms .
~~~

The following results hold uniformly, also with the entire window
translated. For either endpoint and $1\le k\le m-1$,

~~~math
            \boxed{\displaystyle I_{i,k}\sim\min(\ln2,M/k).}          \tag{1}
~~~

In particular the first block has critical sample size $S/\ln2$.
The following assertions distinguish the interior from the endpoints.

* If $`\limsup k/M<1/\ln2`$, then $`I_{i,k}\to\ln2`$ and
  $`\mathbb E d_i(A)\to1`$ uniformly at **all** positions.
* If $\liminf k/M>1/\ln2$, then uniformly for
  $cm\le i\le(1-c)m$ we have
  $`I_{i,k}=o(M/k)`$ and $`\mathbb E d_i(A)=o(\sqrt{M/k})`$.

At either endpoint, whenever $k/M\to\infty$, put
$\lambda=\sqrt{2M/k}$. For every integer $a\ge1$ with $a\lambda=O(1)$,

~~~math
 \boxed{\displaystyle
 \mathbb E_A\left|
    1-\sum_y\min_{0\le j\le a}\mu_A(y-jx^i)
        -\left(2\Phi(a\lambda)-1\right)\right|=o(a\lambda) .}          \tag{2}
~~~

Here $\Phi$ is the standard normal distribution function. The same
holds with the minimum just over $0,a$. At $a=1$ this gives
$`\mathbb E d_i(A)\sim2\sqrt{M/(\pi k)}`$, over the entire range
$k/M\to\infty$. In the interior the corresponding common loss is
$o(a\lambda)$ by telescoping. Formula (2) extends the
[Gaussian translation estimate](the-sharp-unmatched-fraction-at-an-endpoint.md#matching-one-step-or-a-whole-interval)
to the two-count assumption.

## The largest atom on every initial sample

Here we allow $cn\le m\le Jn$. Choose a random permutation of the $m$
positions and let $`V_k`$ be its first $k$ sites. Fix integers
$`2\le b\le B_0+1`$. After seeing the permutation one may choose any
$b$ distinct digits from $`0,\ldots,B_0`$ at each sampled site.
Let $Z$ be the resulting sum modulo $p$ with independent uniform
digits, conditional on these choices. For each $\epsilon>0$, except
with probability $`e^{-\Omega_\epsilon(M)}`$, simultaneously at all
$k$ and all such choices,

~~~math
 \boxed{\displaystyle
 \left|-\ln\max_y\Pr(Z=y)-\min(k\ln b,M)\right|\le\epsilon M.}         \tag{3}
~~~

The assertion holds also for Shannon entropy and log support.
Constants may depend on $`c,b,B_0`$. A single permutation of $[0,Jn)$
restricted to each interval gives the assertion simultaneously on
all its eligible intervals. Indeed $S\gg\ln(Jn)$ by the
[degree and growth bounds after (1)](a-finite-abel-test-at-the-last-whole-block.md#the-finite-average),
so a union bound suffices. We give the transfer argument including
the case of a reducible polynomial.

## How many integral readings can meet one residue

Let $G$ be the full monic gcd in the
[proof of the last block test (3)–(4)](a-finite-abel-test-at-the-last-whole-block.md#a-slope-forced-by-the-last-block).
Write $d=\deg G$, $H=\ln M(G)$ for its log Mahler measure,
$X=S-nH$ and $L=\ln(1/s)$. Work in $\mathcal O=\mathbb Z[T]/(G)$
with $\alpha=T\bmod G$. The constant coefficient of $G$ is a unit, and
evaluation at $x$ is defined on $\mathcal O$. The cited proof gives

~~~math
     H\sim s,\qquad dL\ll X=o(S),\qquad
     E_G(n)\ll X,\qquad C_v(Jn)\sim P,\quad v=\sqrt{s} .             \tag{4}
~~~

Here $`F_G(m)`$ is the log covolume of the lattice $`T_G(m)`$ of fitting
multiples in $m$ positions, $`E_G(j)=F_G(j+d)-jH`$, and $`C_v(m)`$
is the minimum of log covolume plus $v$ times codimension over
sublattices of the modular relation lattice $`\Lambda_m`$. By
concavity of $`E_G`$ and of $`C_v`$ in the length, for $cn\le m\le Jn$,

~~~math
      F_G(m)\le mH+O((1+m/n)X)\le M+o(M),\qquad
      C_v(m)\ge(m/(Jn))C_v(Jn)\ge M-o(M).
~~~

Also $d\ln(em/d)=o(M)$. In fact
$d\ln(em/d)\le d\ln(eJ/s)+d\ln(S/d)=o(S)$ by (4). The
[projected cube bound (8)](the-support-cost-in-the-half-mask-bound.md#bounding-the-codimension-without-changing-the-threshold)
therefore bounds the log support of all the allowed readings
**in $\mathcal O$** by $M+o(M)$, before reduction.

Inside each modular fiber, among all digits bounded in absolute value
by $`B_0`$, there are at most

~~~math
                              \exp(o(M))                              \tag{5}
~~~

different readings in $\mathcal O$. To prove this, project orthogonally
off $`T_G(m)`$ and let $\Gamma$ be the image of $`\Lambda_m`$. This is a
rank-$`d`$ lattice since the kernel is rational, and equal projections
of integral vectors are exactly equal readings in $\mathcal O$ by
monic division. For any sublattice $A\subseteq\Gamma$ of rank $j$,
its full preimage in $`\Lambda_m`$ has log determinant
$`F_G(m)+\ln\det A`$ and codimension $d-j$. Hence

~~~math
                \ln\det A\ge C_v(m)-F_G(m)-vd\ge-o(M).
~~~

Set $u=\sqrt{m/d}$. All sublattices of $\Gamma/u$ have log determinant
at least $-o(M)$ as well, since $d\ln u=o(M)$. The
[minimum determinant argument for a Gaussian sum](../2026-12-21/one-random-set-of-powers-for-all-ideal-quotients.md#a-gaussian-bound-at-every-ideal)
gives $`\ln\sum_{a\in\Gamma/u}\exp(-\|a\|^2)\le o(M)+O(d)`$.
Indeed choose a sublattice of minimum determinant including rank zero.
Its dual and the orthogonal quotient are weakly stable, since lifting
a smaller determinant would contradict minimality. Use the centered
Gaussian bound on the quotient and Poisson summation on the chosen
lattice, as in that argument. Subtract one word in the fiber. Every
resulting projection divided by $u$ has norm at most $`2B_0\sqrt d`$,
so counting these points gives (5).

## The random alphabet estimate for the whole polynomial

We detail the use of the
[largest fiber estimate (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass)
in $\mathcal O$. Its unit version also holds for a monic integral $G$
with unit constant coefficient and $`0<H=\ln M(G)\to0`$, with the
scale $mH\to\infty$. The relevant extension allows both different
irreducible factors and repeated roots. Here are the checks on its
inputs.

1. The [critical pressure proof with multiplicities](../2026-12-21/a-uniform-collision-error-at-small-total-log-measure.md#the-critical-pressure-with-repeated-roots)
   applies to this list of roots. That argument is stated for a power
   of one irreducible polynomial. The contracting list here is again
   closed under conjugation and has total negative log radius $H$.
   The geometric selection, projection and grid estimates there depend
   only on that list with its multiplicities. At a node occurring $l$
   times, the observations are linear functions of the Taylor
   coefficients of orders $0,\ldots,l-1$, all determined by the
   reading modulo $G$. Multiplication by $\alpha$ is an automorphism
   of the additive group, which is free of rank $d$. These are exactly
   the properties used for the character translations, Fourier
   normalization and conditioning on the past. The box bound at
   $2H$ uses the companion matrix with its expanding, neutral and
   contracting generalized eigenspaces, of total expanding log
   determinant $H$. Thus the pressure at $H$ is $o(H)$ and at $2H$
   is at least $H$. The same polynomial selection and observations
   are consequently available in the
   [independent steps with known flags](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#independent-steps-with-known-flags).
   Revealing the flags changes the probabilities of the coins exactly
   as there, without changing any of those linear observations.
2. In the [entropy budget for charging the steps](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#charging-the-gains-to-the-list-of-available-positions)
   the required bound is $wH+o(w)$ as the auxiliary width $w$ tends
   to infinity at fixed $G$. For digits with total absolute value
   $V$ of mean $O(w)$, evaluate the derivatives at each root through
   one less than its multiplicity. This is an invertible real linear
   map on the remainder space, retaining one complex coordinate per
   conjugate pair for each derivative. In these coordinates the
   integer lattice has fixed positive minimum distance. Each coordinate
   at a root $z$ has modulus at most
   $`C_G(1+V)(1+w)^d\max(1,|z|)^w`$.
   Packing bounded cells and averaging in $V$ gives conditional
   entropy at most $`wH+O_G(\ln(2+w))`$ on average, counting each
   complex coordinate twice. The entropy of $V$ is $O(\ln(2+w))$
   by the geometric entropy bound. This proves the budget in the
   required order of limits. The rest of the
   [available positions theorem (1)](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound)
   uses only independent addition and invertible shifts.
3. Consequently the scalar conditional entropy input to the
   [independent probe argument (3)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes)
   holds on every set of positions. The direction changes use
   multiplication by fixed nonzero integers, injective on the
   additive group of $\mathcal O$. All remaining letter and fiber
   counts there use just additivity. In particular no product of
   two nonzero elements of $\mathcal O$ is assumed nonzero.

The largest fiber estimate now gives the lower bound on negative log
peak in (3) in $\mathcal O$ with $mH\sim M$. Use (5) to transfer to
the prime, taking half the requested error tolerance first. The upper
bounds follow from the total number of words and the whole support
bound following (4). Entropy lies between negative log peak and log
support, proving (3).

## Information at and away from the ends

Temporarily take independent masks of density $z\in(0,1]$. Let
$`f_m(z)`$ denote expected entropy with the mask known, in either
reading. By (3) with $b=2$, binomial concentration and the support
bound, uniformly on $cn\le m\le Jn$,

~~~math
                     f_m(z)=m\min(z\ln2,s)+o(ms).                    \tag{6}
~~~

For the binomial count of mean $mz=O(ms)$ its expected deviation is
$O(\sqrt{ms})$. For $z/s\to\infty$ the count exceeds $ms/\ln2$
with probability tending to one. These cases suffice by subsequences.
All fixed lower margins $c$ in the length may be decreased.

At either end the information with that site forced and others sampled
is $`(f_m-f_{m-1})/z`$. These differences in length are nonincreasing,
since a longer word adds independent noise at the far end. Compare
the increment with secants on both sides of $m$, at distances a fixed
small fraction of $m$. For $m\le(1-c)Jn$, (6) gives the information
as $(1+o(1))\min(\ln2,s/z)$ whenever $z/s$ is bounded below.
For smaller densities use monotonicity and the cap $\ln2$.

For each target let $`I_i(m,z)`$ denote the information with the
target forced. The sum over $i$ is $`\partial_z f_m(z)`$ by conditioning
on each site's inclusion. This derivative is nonincreasing since
each information decreases under independent addition.

* Below the transition by a fixed fraction, compare with the secant
  to a larger density still below it, differing by a fixed multiple
  of $s$. Thus $`\sum_i(\ln2-I_i(m,z))=o(m)`$.
  Enlarge the window by $\lfloor cm/2\rfloor$ sites. All placements
  containing the original window have at least the original
  information deficit at its target, since the extra sites add
  noise. The corresponding offsets in the longer word are distinct.
  Summing the deficits at these offsets bounds the original deficit
  by $o(1)$ uniformly at every position.
* Above the transition by a fixed fraction, compare with a smaller
  density still above it, differing by a fixed fraction of $z$.
  Hence $`\sum_i I_i(m,z)=o(ms/z)`$. Shorten the window by
  $\lfloor cm/2\rfloor$ sites. Every placement within the original
  window contains any given interior target, and gives at least its
  original information there. Summing over the different offsets
  gives $`I_i(m,z)=o(s/z)`$ uniformly in the indicated interior.

These window arguments use shift invertibility in both readings.
The [binary information bounds](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates)
give $`I_i/\ln2\le\mathbb E d_i(A)\le\sqrt{2I_i}`$.

## From information to translate distances

Take $z/s\to\infty$. In the first position use the
[contracting observation with multiplicities](a-finite-abel-test-at-the-last-whole-block.md#a-linear-observation-with-multiplicities)
at length $m$. At the other end reverse the interval, using
$\alpha^{-1}$ with its reversed unit polynomial of the same measure
and reduction at $x^{-1}$. The information in both readings is
$(1+o(1))s/z$. Thus with $`\lambda_z=\sqrt{2s/z}`$ the argument there
gives posterior means $`M_*,M_p`$ for the forced fair sign and a linear
observation $W$ satisfying

~~~math
       \mathbb E(M_*/\lambda_z-\lambda_z W)^2
          +\mathbb E(M_p/\lambda_z-\lambda_z W)^2=o(1).
~~~

The coefficient at the target equals one, all coefficients have
absolute value at most one, and their squared sum is at most
$1/(1-e^{-2H})$. These facts suffice for the
[one-step recurrence and its integration (6)–(9)](the-sharp-unmatched-fraction-at-an-endpoint.md#from-the-sign-to-the-interval-of-translates),
which give (2) with $`\lambda_z`$ in place of $\lambda$. Indeed that
proof uses the additive functional on the remainder group, its
increment one on translation by the target, the two posterior
estimates and conditional normal convergence. The latter follows as
there since $`\lambda_z\to0`$ and the conditional variance of the
normalized linear observation has variance $`O(\lambda_z^2)`$.
No agreement of the two sets of fibers is needed.

Finally let $`z_0=k/(m-1)`$ for fixed sizes. For $k$ at least a positive
multiple of $M$, couple the mask by the same random ordering with
binomial samples of densities $`(1\pm\epsilon)z_0`$, capping the larger
at one. Except with probability $`e^{-\Omega_\epsilon(k)}`$ these
sandwich the given sample. This error is $o(s)$ by the growth bounds
following (3). Information and both losses are nonincreasing under
addition of noise. Taking expectations gives (1) and the two interior
assertions, using monotonicity also for $k/M\to0$. For (2) apply the
sandwich to the random losses themselves. The two normal predictions
differ from $2\Phi(a\lambda)-1$ by $O(\epsilon a\lambda)+o(a\lambda)$
by boundedness of the normal density. Send $\epsilon$ to zero.
This completes the fixed-size assertions.

The endpoint information profile and the transition at interior
positions are necessary conditions for a vanishing last-block defect.
They do not yet exclude that behavior.
