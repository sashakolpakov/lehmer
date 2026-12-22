# The distribution of binary sums in every ideal at the determinant crossing

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$, and put $O=\mathbb Z[\alpha]$. Use volume in the power basis. Write

~~~math
 A_n=\sum_{0\le i\lt n}\{0,\alpha^i\},\qquad S_n=\ln |A_n|,
 \qquad Z_n=\mathop{\mathrm{vol}}_d\left(\sum_{0\le i\lt n}[0,1]\alpha^i\right).
~~~

For an ideal $I$ of $O$ write $\lambda=\ln[O:I]$, allowing infinity, and let $`\pi_I`$ denote reduction. The probability law below is uniform on **distinct sums**. Binary words representing the same sum count only once.

## A finite estimate

For every $n\ge d$ put

~~~math
             b_n=d+(\ln Z_{n+d}-S_{n+d})_+ .
~~~

Simultaneously for every ideal $I$ we have

~~~math
 \boxed{\begin{aligned}
 (S_n-\lambda)_+
 &\le \ln\max_c |A_n\cap(c+I)|
 \le \ln |(A_n-A_n)\cap I|
 \le (S_n-\lambda)_++O(b_n),
 \\ \min(S_n,\lambda)-O(b_n)
 &\le -\ln\max_c\Pr(\pi_I U=c)
 \le \ln|\pi_I A_n|\le\min(S_n,\lambda)
 \end{aligned}}                                                     \tag{1}
~~~

where $U$ is uniform on $`A_n`$. The second line also bounds the Shannon entropy between the same outer endpoints. Moreover,

~~~math
 \lambda\gt \ln Z_{n+d}+\tfrac d2\ln d
 \quad\Longrightarrow\quad \pi_I\text{ is injective on }A_n .        \tag{2}
~~~

The [earlier estimate for a slow word](../2026-12-19/all-ideals-at-a-single-slow-binary-word.md#statement) minimizes over divisors of an auxiliary polynomial. Here the volume error at $P$ itself allows us to work directly with an irreducible polynomial. There is no order condition on the image of $\alpha$, and the same error applies even to an intersection of arbitrarily many ideals.

## The two contractions

We give the details of the [Lewis metric](../2026-12-19/lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) used here. Let $`v_i`$ be the column of $\alpha^i$ and $T$ multiplication by $\alpha$ in the power basis. At each width $w\ge d$ use the positive weights and matrix defined by

~~~math
 G_w=\sum_{i\lt w}v_i v_i^{\mathsf T}/l_i,
 \qquad l_i^2=v_i^{\mathsf T}G_w^{-1}v_i,\qquad
 \|z\|_w^2=z^{\mathsf T}G_w^{-1}z,\qquad D_w=\tfrac12\ln\det G_w .
~~~

Indeed the map taking the weights to the positive square roots in the second equation contracts sup distance on their logarithms by a factor $1/2$. Multiplying the inputs by factors in $[e^{-a},e^a]$ bounds the change of both matrices $`G_w,G_w^{-1}`$ between the same factors in positive semidefinite order. The map is increasing in the weights. Adding columns with positive weights decreases the output on the old sites weakly. Iterating from all ones on both lists gives the same comparison at the fixed points. An invertible common linear change of columns leaves the weights unchanged. Both the old list and its image under $T$ occur in the next list, so

~~~math
           \|z\|_{w+1}\le\|z\|_w,\qquad \|Tz\|_{w+1}\le\|z\|_w.      \tag{3}
~~~

Taking a trace gives $`\sum l_i=d`$. By least squares,

~~~math
          \|z\|_w^2=\min_{\sum c_i v_i=z}\sum_{i\lt w}l_i c_i^2 .
~~~

Thus $`A_w-A_w`$ lies in the ball of radius $\sqrt d$. For $`u_i=G_w^{-1/2}v_i`$ we have $`\|u_i\|_2=l_i`$ and $`\sum u_i u_i^{\mathsf T}/l_i`$ is the identity. By the zonotope volume formula, Hadamard and Cauchy–Binet, summing over $d$-element column sets $K$,

~~~math
       e^{-D_w}Z_w=\sum_K |\det u_K|
           \ge\sum_K \frac{(\det u_K)^2}{\prod_{i\in K}l_i}=1.         \tag{4}
~~~

## A single scale for all sublattices of the ideal

The zero ideal is immediate. Otherwise $I$ is a full lattice, since it contains the multiples of any one of its nonzero elements. Put

~~~math
             a=\exp\big((D_{n+d}-\lambda)_+/d\big).
~~~

We claim that in the norm $`a\|\cdot\|_n`$ every sublattice of $I$ has covolume at least one. At each width from $n$ to $n+d$ minimize covolume in $`a\|\cdot\|_w`$ over sublattices of $I$, including the zero lattice with covolume one. Choose a minimizer $`K_w`$ of greatest rank. Existence follows from discreteness in each exterior power, and a minimizer is saturated in $I$.

By (3),

~~~math
                        K_w+TK_w\subseteq K_{w+1}.
~~~

Indeed, every orthogonal quotient of $`K_w`$ by a primitive sublattice has covolume at most one, by comparison with its kernel. Every nonzero sublattice of the projection of $I$ off the span of $`K_{w+1}`$ has covolume strictly greater than one, by adjoining lifts to the minimizer and using the rank rule. Composing either contraction with this projection gives an image of $`K_w`$ with covolume at most one in its span, by factoring through the orthogonal quotient by its kernel. The image therefore vanishes. Here both contractions take $I$ into itself, and the kernel lattice spans the real kernel on the span of $`K_w`$ since the image is a sublattice of the projected lattice.

If the minimum were below one at $n$, it would stay below one by the identity contraction. But for any nonzero $`z\in K_n`$, the $d$ elements $z,Tz,\ldots,T^{d-1}z$ are independent over $\mathbb Q$ since multiplication by $z$ is invertible over the field. Thus $`K_{n+d}=I`$ by saturation. Its scaled covolume is $`a^d\exp(\lambda-D_{n+d})\ge1`$, a contradiction.

Identify the metric at $n$ with standard Euclidean space by $`G_n^{-1/2}`$, and let $`\Lambda=aG_n^{-1/2}I`$. Write $`\rho_s(\Lambda)=\sum_{z\in\Lambda}\exp(-\pi\|z\|_2^2/s^2)`$. The [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at $t=1/\sqrt{2\pi}$ gives

~~~math
 \rho_1(\Lambda)\le(1-e^{-1/(2e)})^{-d}.
~~~

Poisson summation gives $`\rho_a(\Lambda)\le a^d\rho_1(\Lambda)`$ since $a\ge1$ and the dual parameter is $1/a$. Every signed difference in $I$ contributes at least $e^{-\pi d}$ to $`\rho_a(\Lambda)`$. By (4),

~~~math
 \ln|(A_n-A_n)\cap I|
       \le(D_{n+d}-\lambda)_++O(d)
       \le(S_n-\lambda)_++O(b_n),
~~~

using $`S_{n+d}\le S_n+d\ln2`$. Subtracting one point from a fiber and averaging over cosets prove (1). If a nonzero signed difference $z$ belongs to $I$, all $T^i z$ for $0\le i\lt d$ have norm at most $\sqrt d$ at $n+d$ by (3). Their independent columns give $`\exp(\lambda-D_{n+d})\le d^{d/2}`$ by Hadamard, proving (2).

## At and after the crossing

Write $H=\ln M(P)$, $J=\ln(1/H)$, $L=\ln d$ and $\ell=\ln L$. For a monic polynomial $P$ let $`E_P(w)`$ be the log covolume of the first $w$ coefficient shifts minus $wH$. Let $`h_b`$ be the least positive log measure of a unit of degree at most $b$. Use the constants of the [determinant crossing estimate (14)](the-binary-support-at-the-width-of-the-determinant-excess.md#the-first-width-defined-by-the-determinant), with $H$ sufficiently small and

~~~math
 D_0=\max\{d,\lceil C_1 d L H^{1/3}/J\rceil\},\quad H\le2h_{D_0},
 \qquad M=\min\{w\ge1:E_P(w)\le\theta wH\}.
~~~

Then for every $n\ge M$ the error parameter in (1) satisfies

~~~math
 b_n\ll d+M H^2+H\sqrt{d M J}\ll M H^{4/3}/J,
 \qquad S_M=(1+\theta+O(H^{1/3}))MH .                                \tag{5}
~~~

Indeed the comparison holds also at $n+d$. In particular the error is $`o(S_M)`$ and is $O(d)$ when $HLJ\le1$, since $MH\ll dL$. At a prime $p$ and any root $x$ of $P$ modulo $p$, the evaluation kernel has index $p$. Thus the log number of sums of the first $n$ powers of $x$ in the prime cycle is $`\min(S_n,\ln p)+O(b_n)`$, including primes where $P$ has repeated factors.

## Simultaneous readings at different powers

Let $f$ be a binary polynomial of degree below $n$, and for a finite set $\mathcal J$ of distinct integers $j\ge2$ observe the vector $`Y=(f(\alpha^j))_{j\in\mathcal J}`$. Write $`P_j`$ for the minimal polynomial of $\alpha^j$. The polynomials $`P,P_j`$ are pairwise distinct since the absolute logarithmic heights are $H/d,jH/d$. Every difference of words with equal observations is divisible in $\mathbb Z[T]$ by $`\prod_{j\in\mathcal J}P_j`$, by monic division and coprimality over the rationals. Consequently $Y$ determines $f(\alpha)$ modulo

~~~math
 I_{\mathcal J}=\left(\prod_{j\in\mathcal J}P_j(\alpha)\right)O,
 \qquad
 \lambda_{\mathcal J}=\sum_{j\in\mathcal J}\ln|\mathop{\mathrm{Res}}(P,P_j)|.
~~~

The index formula is the absolute determinant of multiplication. In particular each possible value of $Y$ leaves at most

~~~math
            \exp\big((S_n-\lambda_{\mathcal J})_++O(b_n)\big)         \tag{6}
~~~

choices of the original sum. For the compressed observation $`f(\alpha)\bmod I_{\mathcal J}`$ alone the logarithm of the maximum list size is within $`O(b_n)`$ of $`(S_n-\lambda_{\mathcal J})_+`$ in both directions. These are simultaneous estimates with no factor of $`|\mathcal J|`$ in the error.

For a prime $q$ with $`\deg P_q=d`$, one has $`P_q\equiv P\pmod q`$ by raising the roots to the $`q`$th power and applying Frobenius to elementary symmetric functions. Thus for sets of such primes we can replace the ideal by $`(\prod_{q\in\mathcal J}q)O`$ and the log index by $`d\sum_{q\in\mathcal J}\ln q`$. This uses the same congruence as in the [conditional recovery estimate](../2026-12-19/recovering-one-half-from-a-total-and-frobenius-readings.md#exact-recovery). Here no additional total is given.

In particular, choose $U$ uniformly on distinct sums and choose any representing word conditionally on $U$. Then the mutual information of $U$ and $Y$ is at least $`\min(S_n,\lambda_{\mathcal J})-O(b_n)`$, by the deterministic common residue. Two groups of readings each with log index at least $`S_n`$ have mutual information at least $`S_n-O(b_n)`$, since their two conditional entropies of $U$ are each $`O(b_n)`$ by (6).

## Many disjoint groups of powers at a small record

Suppose there is a sequence of nontorsion units with degrees tending to infinity and

~~~math
                              H=o(\ell/L^2).                           \tag{7}
~~~

Then there is such a sequence of strict degree records satisfying the hypotheses of (5). At their crossing widths $M$ there exist sets of primes $\mathcal P$ with the following properties.

* The sum of the log measures of all $\alpha^q$ for $q\in\mathcal P$ is $o(1)$. The vector of **all** their ordinary width-$`M`$ readings of one binary word has log support $o(M)$.
* Every subset $\mathcal J\subseteq\mathcal P$ of log weight $`\sum_{q\in\mathcal J}\ln q\ge S_M/d`$ leaves at most $\exp(O(d))$ distinct original sums for any vector of observations. At log weight at least $`S_M/d+L/2+C`$ it determines the original sum exactly, for an absolute $C$.
* There are unboundedly many pairwise disjoint subsets each sufficient for exact determination. Even the smaller list threshold gives mutual information at least $`S_M-O(d)`$ under the same uniform law on distinct sums for every pair of qualifying subsets.

To select records, first minimize the positive log measure through each given degree, choosing the least attaining degree. This preserves (7) since $L^2/\ell$ is eventually increasing and the new degrees must tend to infinity. If $`H\gt2h_{D_0}`$, repeat through $`D_0\le dL^2`$. The measure more than halves while the log degree increases at most from $L$ to $L+2\ln L$, so $HL^2/\ell$ decreases by a factor at most $3/4$ for large $d$. Such a chain must stop by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md), since along an infinite chain the log degree would grow at most quadratically in the step number while $H$ decays geometrically.

At a strict record there is no prime degree drop. Indeed if $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]\gt1$, then $e\le q$. For $e=q$ the smaller degree unit $\alpha^q$ has log measure $H$. Otherwise its field contains a $`q`$th root of $\alpha^q$ by Bézout applied to the relative norm of $\alpha$, whose $`q`$th power is $(\alpha^q)^e$. This root is a unit of the same absolute height as $\alpha$ and smaller degree, again impossible.

Choose

~~~math
 g=\min\{L^{1/4},(\ell/(HL^2))^{1/4}\},\qquad
 Y_0=Lg,\qquad \mathcal P=\{q\text{ prime}:Y_0\le q\le 2Y_0\}.
~~~

Then $g\to\infty$ and $`\ln Y_0\asymp\ell`$. By the prime number theorem,

~~~math
 \sum_{q\in\mathcal P}\ln q\asymp Lg,\qquad
 \sum_{q\in\mathcal P}\ln M(P_q)\ll HY_0^2/\ell=o(1).
~~~

For each prime the log support is at most $M qH+d\ln(3M)$. Indeed in the real and complex embeddings each coordinate has magnitude at most $`M\max(1,|\sigma\alpha|)^{qM}`$. Place products of open intervals and disks of radius $1/2$ around the readings, using one disk per complex conjugate pair. They are disjoint because a nonzero difference has integral absolute norm at least one. Comparing their volumes with the original coordinate bounds enlarged by $1/2$ gives the estimate, counting each complex factor twice in the log volume.

By the degree bound, $J=O(\ell)$, and by the bounds on $M$ in the proof of (14), $d\ll MH\ll dL$, so $\ln M=O(L)$. The extra cost summed over the whole prime set is at most

~~~math
           O\big(d L^2 g/\ell\big)=o(M)
~~~

since $HL^2g/\ell=o(1)$. The sum of the individual log supports bounds the joint one. Also $HLJ=o(1)$, so $`b_M=O(d)`$ by (5). The list and exact thresholds now follow from (1) and (2) using $`\ln Z_{M+d}\le S_M+O(d)`$. Both thresholds are $O(L)$ and each prime contributes only $O(\ell)$ to the log weight. Taking successive groups just reaching the larger threshold gives $\gg g$ disjoint groups.

All these simultaneous reading statements transfer to every prime $p$ with $\ln p\ge M/2$ admitting a root $x$ of $P$ modulo $p$. Indeed for each $`q\in\mathcal P\cup\{1\}`$, a nonzero difference at $\alpha^q$ has absolute norm at most $\exp(MqH+d\ln M)=\exp(o(M))$ uniformly. A vanishing reduction would force divisibility of this norm by $p$. Hence the equality partitions of the words at all the indicated powers are unchanged.

Excluding this simultaneous behavior would give $H\gg \ell/L^2$. The estimates do not exclude it, and the support bound for the whole vector is compatible with large mutual information because $`S_M=o(M)`$.
