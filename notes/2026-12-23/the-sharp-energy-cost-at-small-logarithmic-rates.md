# The sharp energy cost at small logarithmic rates

Let $\theta$ be a nontorsion algebraic unit of degree $d$ with $H=\ln M(\theta)$. Choose $a,b,c$ independently and uniformly among the distinct binary sums $`A_n`$ on $1,\theta,\ldots,\theta^{n-1}$. Write

~~~math
         w_\theta=-\ln\lim_{n\to\infty}\Pr(a+b-c\in A_n),
                       \qquad c_1=\ln(3\sqrt3/4).
~~~

The limit exists for $H\le10^{-5}$ by the [energy formula (4)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#the-limiting-probability-at-one-unit). It has the same value along reductions of this fixed unit to $n$-bit prime cycles, since the norm bound $`(2n)^d e^{nH}<p`$ preserves the whole partition of double sums for large $n$.

**Theorem.** Along every sequence with $d\to\infty$ and $H\ln d\to0$,

~~~math
                  \boxed{w_\theta=(c_1+o(1))d.}                      \tag{1}
~~~

This attains the exponential rate of the sharp convolution inequality for every signature. Both the number of conjugates on the circle and the number off it may be proportional to the degree. The width limit comes first. We give consequences for the maximizing multipliers and a stronger necessary lower bound on their degrees under failure of uniform growth.

## The contracting and expanding coordinates

In [the volume limit](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) the body of the readings is
$`\Omega=E_-\times K\times E_+`$, omitting $K$ when there are no neutral conjugates. For a measurable body $C$ put $`e(C)=\|1_C*1_C\|_2^2/|C|^3`$. Then $`e^{-w_\theta}=e(\Omega)`$, and $e$ multiplies on products.

For each of the two endpoints of dimension $m$, center and double the binary readings to use signs. Its convex hull is the sum of all segments $`[-v_i,v_i]`$ in the [endpoint normalization (2)](controlling-endpoint-directions-by-fourth-powers-of-the-folded-trace.md#a-normalization-of-the-endpoint). The endpoint contains a translate of $1-8(3H)^{1/3}$ times this hull by the [rounding estimate](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#rounding-close-to-the-full-endpoint-body). If $m$ is bounded below by a positive fraction of $d$, the [fourth moment bound](controlling-endpoint-directions-by-fourth-powers-of-the-folded-trace.md#a-normalization-of-the-endpoint) and the [zonoid energy theorem](the-energy-of-a-zonoid-with-small-fourth-moment.md#the-statement) show that the cost $-\ln e$ of this endpoint is $`c_1m+o(d)`$. For $m=o(d)$ it is $o(d)$ by the same containment and Cauchy–Schwarz, which gives $`e(C)\ge |C|/|C+C|`$. These cases suffice by passage to subsequences on which the dimension fractions converge.

## The neutral coordinates

Write $b$ for the neutral dimension, counting both roots in each pair. If $b=o(d)$, convexity gives $-\ln e(K)\le b\ln2=o(d)$. Suppose $b\gg d$. In the argument for this factor alone we need just $H\to0$.

Use the limiting probability law $\mu$ of the unit vectors

~~~math
       u_j=b^{-1/2}(\nu^j)_{\nu},\qquad j\ge0 ,
~~~

where $\nu$ runs through the neutral conjugates. These vectors lie in a real Euclidean space of dimension $b$ by conjugate symmetry. The limit is Haar measure on the orbit closure with the indicated scaling, by geometric summation on characters. Each vector coordinate has mean zero, and the second moment matrix in real orthonormal coordinates is $`I_b/b`$ since the neutral conjugates are distinct.

Use again the class size $f$ and reduced degree $D=d/f$ in the [trace argument](controlling-endpoint-directions-by-fourth-powers-of-the-folded-trace.md#arithmetic-control-of-the-trace). We have $D\to\infty$ already from $H\to0$. The bound $O(fd^2)$ there on exact pair-product coincidences only needs $D\to\infty$. Thus for independent $u,v$ of law $\mu$,

~~~math
       \mathbb E\langle u,v\rangle^4
          =b^{-4}\#\{(\nu_1,\nu_2,\nu_3,\nu_4):
                                      \nu_1\nu_2=\nu_3\nu_4\}
          \ll fd^2/b^4=o(1/b).                                        \tag{2}
~~~

Indeed use two independent orbit indices and expand the fourth power of the modulus of the Hermitian inner product, which is real here.

We explain why the visible body retains the energy estimate even when taking powers lowers the degree. Choose the last power of two $q$ with $\ln M(\theta^q)\le1/400$. For
$e=[\mathbb Q(\theta):\mathbb Q(\theta^q)]$ we have $Q=q/e$ with $`1/800<QH\le1/400`$. Indeed the log measure equals $QH$ and at each squaring stays the same or doubles. It is unbounded since $e\le d$. Thus $Q\to\infty$. Use the [orthogonal residue classes](../2026-12-20/filling-the-embedding-body-with-a-neutral-conjugate.md#when-a-power-identifies-conjugates) to reserve $e$ classes modulo $q$ which form a basis over the power field and leave the complementary law $\mu'$ with the same identity covariance after scaling. This probability law is dominated by $(1-1/Q)^{-1}\mu$, so (2) holds for $\mu'$ as well.

After a common scalar normalization let $Z,Z'$ be the bodies with support functions $`b\int|\langle y,u\rangle|`$ against $\mu,\mu'$ respectively. In these coordinates

~~~math
                          (1-1/Q)Z'\subseteq K\subseteq Z.             \tag{3}
~~~

Indeed $Z$ is the limiting convex hull on all sites, centering the digit interval at zero since the mean vector vanishes. The same argument on the unreserved sites gives the body on the left using the full width as denominator. Each point of this hull can be approximated by actual bits at every sufficiently large width for fixed $\theta,q$. Round independent bits with the prescribed means, with expected squared error $`O_\theta(1/n)`$ on normalized coordinates.

For visibility take widths divisible by $q$ and fix such unreserved bits. In each reserved class use words at $\theta^q$ with normalized neutral displacement near zero, at any prescribed small tolerance. Zero is visible there by convexity and symmetry of the visible body, the latter by complementing the bits and reflecting the contracting attractor. The [full-width visibility theorem](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) supplies a union of contracting cylinders of volume bounded below in each class. Their product maps by an invertible real linear map to contracting coordinates at $\theta$, by the relative basis property. Every extension in a fiber of conjugates has the same modulus, so this change of coordinates respects the contracting and neutral blocks separately. The image, translated by the fixed unreserved reading, is contained in the union of the full contracting cylinders, by setting the unreserved tails to zero. Its volume stays positive. The combined neutral error can be made arbitrarily small since the linear maps are fixed in this width limit. This proves (3).

The two bodies in (3) have volume ratio $e^{o(b)}$ by the first line of the [zonoid theorem (2)](the-energy-of-a-zonoid-with-small-fourth-moment.md#the-statement), and the smaller has cost $`c_1 b+o(b)`$. The convolution integral is monotone in its set. Applying this to (3) and using the sharp convolution upper bound gives

~~~math
                          -\ln e(K)=c_1 b+o(d).                       \tag{4}
~~~

Adding the three contributions proves (1).

## A restriction on all minimizers

Use the [finite energy maxima and their limit (6)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#ordinary-convergence-before-the-abel-average),

~~~math
               F_k=\min\big(\{\tau k\}\cup\{kH+w_\theta:
                               0\lt H\le\tau\}\big),\qquad \tau=10^{-5}.
~~~

For a unit attaining this minimum write $`d_k=\deg\theta`$ and $`H_k=H`$. When the clip $\tau k$ wins one can instead take $`d_k=0`$, $`H_k=\tau`$. For any sequence with

~~~math
                          F_k=o(k/\ln k)
~~~

all choices of minimizing units have the following properties for sufficiently large $k$ on that sequence.

* Distinct conjugates have nontorsion quotient. In particular taking any nonzero power preserves the field.
* Let $`D_k'`$ be the least degree of a nontorsion algebraic unit of log measure at most $`H_k`$. Then $`D_k'/d_k\to1`$.
* Replacing the actual energy penalty by $`c_1`$ times degree changes the minimum by a relative error tending to zero.

For the first two assertions, $`H_k\ln k\to0`$ and $`d_k\le F_k/c_1`$ by [the convolution bound](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#the-limiting-probability-at-one-unit). Both $`d_k`$ and $`D_k'`$ tend to infinity by finiteness at bounded degree. A least-degree competitor of degree $`D_k'`$ costs at most $`kH_k+(c_1+o(1))D_k'`$ by (1). The optimizer costs at least $`kH_k+c_1 d_k`$. This proves the ratio assertion. A nontrivial class of torsion quotients would supply a competitor of degree at most $`d_k/2`$ with exactly the same measure by taking the class product, which is impossible.

For the third assertion write $`G_k`$ for the minimum with the replaced penalty and same clip. Then $`G_k\le F_k`$. A minimizing degree $d'$ and log measure $H'$ for $`G_k`$ satisfy $H'\ln k\to0$ and $`d'\le G_k/c_1`$. Applying (1) to that competitor in $`F_k`$ shows $`0\le F_k-G_k=o(d')=o(G_k)`$. The minimum for $`G_k`$ uses only strict degree records since any unit with no larger measure and smaller degree has strictly lower cost.

## A necessary dyadic degree bound

Put $L(k)=(\ln\ln k/\ln k)^3$. If uniform exponential growth of the ordinary binary sums in prime cycles fails, then for **any** choice of the minimizing degrees,

~~~math
       \boxed{\displaystyle
         \limsup_{\substack{k\to\infty\\ k=2^j}}
             \frac{\ln k}{kL(k)}\,d_{2k}
                    \ \ge\ \frac{27\ln2}{2\ln(3\sqrt3/4)}.}          \tag{5}
~~~

No hypothesis on the speed of decrease is needed for this implication. Indeed if the left side is infinite it holds immediately. Otherwise on the dyadic sequence the [energy difference](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#a-dyadic-criterion-for-the-positive-gap) satisfies

~~~math
        0\le 2F_k-F_{2k}\le w_{\theta_{2k}}\le d_{2k}
                                   \ll kL(k)/\ln k
~~~

for all sufficiently large $k$, since failure eventually rules out the clip. The first upper bound uses the winner at $2k$ as a competitor at $k$. Under failure $`F_k/k\to0`$, so summing the differences after division by $2k$ over $k,2k,4k,\ldots$ gives $`F_k/k=O(L(k))`$ by integral comparison. In particular every such winner satisfies (1), since $`H_{2k}\le F_{2k}/(2k)`$ and $`d_{2k}\le2\tau k/c_1`$. Thus $`2F_k-F_{2k}\le(c_1+o(1))d_{2k}`$. Apply the lower limsup estimate (8) at the same link to obtain (5).

A strict upper bound below the right side would suffice for the gap. The sharp energy calculation does not give this bound on the optimizing degrees.

## The threshold at all indices

For $k$ sufficiently large put $\lambda(k)=L(k)/\ln k$. When uniform growth fails one also has

~~~math
   \boxed{\displaystyle
       A_*:=\limsup_{k\to\infty}\frac{d_k}{k\lambda(k)}
                            \ge\frac{27}{4c_1}.}                       \tag{6}
~~~

Here $k$ runs over the positive integers. This applies to every choice among ties. In comparing with (5), the index in the numerator there is twice the one in the denominator.

To prove (6), write $`w_k=w_{\theta_k}`$ for the cost of the chosen winner, with cost zero for the clip. Use the competitor at $k$ also at $k-1$ to get

~~~math
       0\le\frac{F_{k-1}}{k-1}-\frac{F_k}{k}
                              \le\frac{w_k}{k(k-1)}.                 \tag{7}
~~~

As before we may assume $`A_*<\infty`$. Since $`w_k\le d_k`$, summing from $k=N+1$ to infinity gives $`F_N/N=O(L(N))`$. Indeed by integral comparison, with $s=\ln k$,

~~~math
  \sum_{k>N}\frac{\lambda(k)}{k-1}\sim
             \int_{\ln N}^\infty\frac{(\ln s)^3}{s^4}\,ds
             \sim\frac13 L(N).
~~~

Thus (1) applies to all winners. Summing (7) once more, now with $`w_k\le(c_1 A_*+o(1))k\lambda(k)`$, gives $`F_N/N\le(c_1 A_*/3+o(1))L(N)`$. The [lower bound (3)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#one-finite-statistic) gives $`F_N/N\ge(9/4-o(1))L(N)`$, proving (6).

For a version in terms of ordinary addition in a single prime cycle, see the [rank test](the-number-of-popular-translates-of-distinct-binary-sums.md#a-test-at-one-rank). The [exposed degree records](exposed-degree-records-and-the-tauberian-threshold.md) give an arithmetic formula for $`A_*`$ under failure and a stronger obstruction when the records are sparse.
