# How many residues are covered in a fixed number of periods?

## A lower bound at every order

Let $p$ be an odd prime, $`n=\lceil\log_2p\rceil`$, $L=\ln p$ and $x$ a multiplier of order $r\ge2$ modulo $p$. Put

~~~math
 S_m(x)=\sum_{i=0}^{m-1}\{0,x^i\},\qquad
 f=\varphi(r),\qquad \sigma=e^{-\gamma}
~~~

with Euler's constant $\gamma$. Write $k$ for the number of full periods. Thus $`S_{kr}`$ uses digits from zero to $k$ at each of the $r$ positions of one period.

**Theorem.** There is an absolute positive integer $K$ such that for every integer $k\ge K$,

~~~math
  \boxed{\displaystyle
   \ln|S_{kr}(x)|\ \ge
       \ \min\left\{L,\ \frac{\sigma r}{2}
                  +f\ln\left(\frac{k}{K}\sqrt{\frac rf}\right)\right\}.}    \tag{1}
~~~

The first term inside the minimum gives full coverage when it is the smaller one. This recovers the [order threshold and number of periods](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#counting-periods-from-above). The estimate also counts residues below full coverage. On primorial periods the error in the second term is at most $O(f)$, uniformly in $k\ge K$. In particular **one fixed number of periods** suffices for

~~~math
           |S_{Kr}(x)|\ge p^{\min(1,\sigma/(2\ln2))}
                          \qquad(r\ge n).
~~~

The exponent $\sigma/(2\ln2)=0.405\ldots$ cannot be increased at any fixed number of periods. We apply this bound to the [interval problem](how-many-residues-leave-a-union-of-intervals-under-one-multiplication.md#the-finite-problem) below, allowing the grid length to tend to infinity arbitrarily slowly.

## The cost of the relation lattice on a full period

Use the lattice

~~~math
      \Lambda=\{z\in\mathbb Z^r:\ \sum_{i\lt r}z_i x^i=0\bmod p\}.
~~~

Its determinant is $p$. For $v>0$ let $N(v)$ be a greatest-rank minimizer of

~~~math
       \ln\det N+v(r-\mathop{\mathrm{rank}}N),\qquad N\subseteq\Lambda .
~~~

Covolumes are measured in the spans with $\det 0=1$. Write $`U(v)=\mathop{\mathrm{span}}N(v)`$ and $D(v)=r-\dim U(v)$. We recall the ingredients of the [divisor estimate and its application to the minimizer](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#from-the-cut-to-every-dual-sublattice).

* The minimizers are primitive in $\Lambda$, unique with the greatest-rank convention, nested with $v$ and invariant under the cyclic shift. Indeed saturation in $\Lambda$ can only decrease the determinant. For two minimizers use their intersection at the smaller threshold and their sum at the larger one. The product of the new covolumes is at most the old product by orthogonal projection, and the weighted codimension cost does not increase. The rank convention gives the inclusion, also at equal thresholds. The cyclic shift preserves the lattice and the cost.
* If $D=D(v)>0$, the cost is strictly below $L$ by comparison with $\Lambda$. The minimizer is then primitive even in $\mathbb Z^r$, since otherwise saturation there would have index $p$ over it. In this case

~~~math
                  D\ge f,\qquad
              \ln\det N(v)\ge \sigma r/2-C_0 D                      \tag{2}
~~~

for an absolute $`C_0`$. Indeed its rational span is an ideal in $\mathbb Q[X]/(X^r-1)$. Its integral lattice consists of the fitting multiples of the corresponding monic divisor of $X^r-1$. This divisor contains $`\Phi_r`$ since it vanishes at $x$ when the rank is positive, and the zero lattice corresponds to the whole polynomial $X^r-1$. Twice the log determinant is at least the weight of the cut separating its cyclotomic factors from the remaining factors. The [cut inequality (4)](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#the-determinant-inequality-at-the-endpoint) gives (2).
* Every rank-$`a`$ sublattice of the dual $N(v)^\vee$ in $U(v)$ has determinant at least $e^{-av}$. Indeed the dual sublattice may be saturated, then its determinant is the reciprocal of the covolume of the corresponding orthogonal quotient of $N(v)$. Compare the minimizing cost with the kernel of that quotient. For the projection $P$ off $U(v)$ every rank-$`a`$ sublattice of $P\Lambda$ has determinant at least $e^{av}$, by lifting a basis and adjoining it to $N(v)$.

We will use the [one-step covering estimate](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#the-cost-of-one-step). Given nested spans $`U_-\subseteq U(v)`$ from this construction, also allowing $`U_-=0`$, write $`D_-=r-\dim U_-`$. Every element of $U(v)$ can be reduced modulo $N(v)$ to within sup distance

~~~math
                         6e^v\sqrt{D_-/r}                            \tag{3}
~~~

of $`U_-`$. To recall why, project off $`U_-`$ by $`P_-`$. For a strict inclusion, the lengths of $`P_-e_i`$ are all $\sqrt{\rho}$ with $`\rho=D_-/r`$, by cyclic symmetry and the trace. The unit vectors $`w_i=P_-e_i/\sqrt\rho`$ therefore satisfy $`\sum_i \rho w_iw_i^{\mathsf T}=I`$ on the projected space and generate the zonotope $`\sum_i[-\rho w_i,\rho w_i]=\sqrt\rho\, P_-[-1,1]^r`$. The lattice $`P_-N(v)`$ in $`P_-U(v)`$ has dual equal to the intersection of $N(v)^\vee$ with that subspace. Its dual determinant bound gives (3) by the [central section covering estimate](../2026-12-20/bounding-every-finite-moment-of-the-series-of-finite-maxima.md#covering-every-central-section-at-a-constant-scale), based on [Letwin, Reis and Rothvoss, Lemma 4.3](https://hexagonmath.org/pdf/2612.01564v1#page=13). A lift of the error from the projected cube differs from the original residual by an element of $`U_-`$. Equal spans require no correction.

## Stopping while there are still directions to count

Put

~~~math
     t=k/100,\qquad J=\left\lfloor\tfrac12\ln(r/f)\right\rfloor,
       \qquad v_j=\ln t+j\quad(0\le j\le J).
~~~

We take $K$ sufficiently large, in particular $t\ge1$. Write $`N_j,U_j,D_j`$ for the objects at $`v_j`$. Stop at the first $j$ for which

~~~math
                 D_j=0\quad\text{or}\quad D_j\ge f e^{J-j}.          \tag{4}
~~~

This happens by $J$ by (2). At this stopping index **every** element of $`U_j`$ differs from a point of $`N_j`$ by a vector of sup norm at most $32t$. Indeed use (3) down the chain of earlier spans, ending with the zero span. All lattice points subtracted belong to $`N_j`$. The sum of the costs is at most

~~~math
 \begin{aligned}
 6t\left(1+\sum_{i=1}^j e^i\sqrt{D_{i-1}/r}\right)
   &\le 6t\left(1+\sqrt{f/r}\,e^J
                        \sum_{i=1}^j e^{1/2-(J-i)/2}\right)
   \\ &\le 6t\left(1+\frac{e^{1/2}}{1-e^{-1/2}}\right)<32t .
 \end{aligned}
~~~

If $`D_j=0`$, every residue has an integral representative of sup norm at most $32t$. Translating the digit box into $[0,k]^r$ translates its readings by a fixed residue, so this gives full coverage.

Now let $`D=D_j>0`$, $`N=N_j`$, $P$ the orthogonal projection off $`U_j`$, and

~~~math
              Z=P[-1,1]^r,\qquad
              \mathcal L=P\mathbb Z^r,\qquad \Gamma=P\Lambda .
~~~

The determinant of $\mathcal L$ is $1/\det N$ by primitivity in $\mathbb Z^r$ and completion of a basis. Every point of $\mathcal L\cap tZ$ has an integral lift of sup norm at most $33t$. Indeed the difference of an integral lift and a real lift of sup norm at most $t$ lies in $`U_j`$. Subtract a lattice point of $N$ from that difference as above. The integral lifts, after a common translation, all fit inside $[0,k]^r$.

Let $`\mathop{\mathrm{vol}}`$ be volume in the projected space. We have

~~~math
  |\mathcal L\cap tZ|
      \ \ge\ \det N\,(t-1/2)^D\mathop{\mathrm{vol}}Z
      \ \ge\ \det N\, (t\sqrt{r/D})^D .                              \tag{5}
~~~

For the first inequality, $\tfrac12 Z$ contains a fundamental region for $\mathcal L$ by rounding before projecting, choosing a measurable representative in each coset. Translates based at the counted points cover $(t-1/2)Z$. For the second, use orthonormal coordinates on the range of $P$. The sum of the squares of the maximal minors of the projection matrix is one. Each minor has magnitude at most $(D/r)^{D/2}$ by the common column length. Thus the sum of the absolute minors is at least $(r/D)^{D/2}$. Multiplying by $2^D$ gives the volume of $Z$ by the [zonotope volume formula](the-radial-contribution-and-the-largest-folded-minor.md#statements).

## How many projected points can give the same residue?

The points of $\mathcal L\cap tZ$ giving the same residue lie in one translate of $\Gamma$. We need a bound with only a constant to the power $D$ at the scale of its determinant test. Put $`B=e^{-v_j}\Gamma`$. By the last determinant comparison above every sublattice of $B$ has covolume at least one. The [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives

~~~math
       \Theta_B(1)\le C_1^D,\qquad
       \Theta_B(s)=\sum_{z\in B}\exp(-\|z\|^2/(2s^2)).
~~~

For $s\ge1$, Poisson summation gives $`\Theta_B(s)\le s^D\Theta_B(1)`$ since $`\Theta_B(s)/s^D`$ is nonincreasing. A translate has no larger Gaussian sum by the same formula. The scaled body $`e^{-v_j}tZ`$ lies in the ball of radius $e^{-j}\sqrt r$. Taking $s=\max(1,e^{-j}\sqrt{r/D})$ makes every point in that ball contribute at least $e^{-D/2}$. Thus at most

~~~math
              \left(C_2\max(1,e^{-j}\sqrt{r/D})\right)^D
~~~

points of (5) give any one residue. Dividing, and using (2), proves

~~~math
     \ln |S_{kr}(x)|\ge \frac{\sigma r}{2}
             +D\left(\ln t-C_3+\min\left(j,\tfrac12\ln(r/D)\right)\right)
                                                                         \tag{6}
~~~

for an absolute $`C_3`$. For $`\ln t-C_3\ge1`$ the term after $\sigma r/2$ is increasing in $D$ on $`0<D\le r`$, since each of the two branches is increasing. Substitute $D=f e^{J-j}$ using (4). Here $\tfrac12\ln(r/D)\ge(J+j)/2\ge j$. The extra term is therefore at least

~~~math
     f e^{J-j}(\ln t-C_3+j)\ge f(\ln t-C_3+J).
~~~

The last inequality follows from $e^a\ge1+a$ with $a=J-j$. Taking $`\ln K\ge\ln100+C_3+1`$ proves (1).

## Sharpness on primorials

For $`r=\prod_{\ell\le y}\ell`$ over primes, the [upper bound (11) on primorial periods](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#a-lower-bound-from-primorial-periods) gives

~~~math
       \ln|S_{kr}(x)|
       \le \frac f2\sum_{\ell\le y}\frac{\ln\ell}{\ell-1}
                 +f\ln(k+1)+\tfrac12\ln\binom rf
       \le \frac{\sigma r}{2}
                 +f\ln(k\sqrt{r/f})+O(f).
~~~

The second inequality uses $r/f=e^\gamma\ln y+O(1)$ and the prime sum $\ln y+O(1)$ as in the [two Mertens estimates (5)](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#the-small-primes-can-absorb-the-entire-deficit). The trivial bound is $L$, so the discrepancy from (1) is $O(f)$ uniformly. As in the cited primorial construction, for all sufficiently large such $r$ there are $r$-bit primes $p\equiv1\bmod r$ and hence multipliers of order $r$. At every fixed $k$ the extra terms are $o(r)$, and $L\sim r\ln2$. More generally, for each fixed real $a\ge1$ the largest fraction exponent guaranteed with some bounded number of periods when $r\ge a n$ is exactly

~~~math
                        \min\{1,a\sigma/(2\ln2)\}.
~~~

Use (1) for the lower bound and take $n=\lfloor r/a\rfloor$ in the same primorial construction for the upper bound when this exponent is less than one.

## Multiplication on unions of short intervals

Let $h$ be the infimum of the positive log Mahler measures of algebraic units. For every fixed

~~~math
                      0<\alpha<\sigma/(2\ln 2)
~~~

consider the following finite assertion. Take any prescribed integer grid length $q=q(n)\to\infty$ with $\ln q=o(n)$. Partition the residues from $0$ to $p-1$ into successive intervals of length $q$, merging a final short interval into the preceding one.

> There is a constant $c>0$ such that at arbitrarily large bit lengths $n$, for every $n$-bit prime $p$, every $x$ of order at least $n$, and every nonempty union $A$ of whole grid intervals with $`|A|\le p^\alpha`$, one has
>
> $`|xA\setminus A|\ge c|A|/\ln p`$.

For each such grid sequence this is equivalent to $h>0$, hence to [uniform exponential growth of ordinary subset sums](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). One can require the assertion at all sufficiently large bit lengths. In particular this applies to $\alpha=1/3$. It is also equivalent to require that the assertion hold for **some fixed integer grid length** $q\ge2$.

First assume $h>0$. There exists an integer $M$ depending only on $h$ and absolute constants such that

~~~math
           |S_{Mn}(x)|\ge p^{\sigma/(2\ln2)}
                          \qquad(\mathop{\mathrm{ord}}_p(x)\ge n).      \tag{7}
~~~

For $`n\le r<3n`$ take $M\ge3K$ in (1). For $r\ge3n$ the [binary coverage bound (2)](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#a-missing-residue-at-one-prime) gives full coverage at length $`O_h(n)`$, so increasing $M$ suffices.

Put $m=Mn$. Suppose $`|xA\setminus A|\le |A|/(4m)`$. Let $\pi$ be the permutation taking each element to its successor **cyclically in its own grid interval**. For every $`y\in S_m(x)`$ choose one binary word giving $y$ by the successive affine maps $`z\mapsto xz+\epsilon_i`$ in the corresponding order. Follow instead $m$ successive steps $`z\mapsto\pi^{\epsilon_i}(xz)`$. These are permutations. At least $`3|A|/4`$ starting points in $A$ stay there through every step, by charging the first exit to $xA\setminus A$ at that step and using injectivity of the preceding steps.

At each step at most $`|A|/q`$ of these surviving starts can wrap from the last to the first site of an interval. This follows from injectivity up to and including the multiplication and the number of selected intervals. There are at most $`m|A|/q`$ wrap events in total, so at least $`|A|/2`$ starts survive with at most $4m/q$ wraps. Their final positions are

~~~math
                       x^m z+y+e,\qquad e\in\mathcal E ,
~~~

where the correction set is independent of $y,z$. Each wrap adds minus the length of one of the at most two interval sizes, multiplied by the power of $x$ for the remaining steps. Thus for $q\ge16$,

~~~math
             |\mathcal E|\le\sum_{i\le4m/q}\binom mi2^i
                       \le\exp\big(O(m\ln q/q)\big).
~~~

For fixed initial and final points and fixed correction there is at most one $y$. Counting the pairs of a reading and a surviving start gives

~~~math
              |S_m(x)|\le 2|A|\,|\mathcal E|
                         \le 2p^\alpha\exp\big(O(m\ln q/q)\big).
~~~

This contradicts (7) for any $q\to\infty$, or for any sufficiently large fixed $q$ depending on $M,\alpha$. We get the stated conclusion, for instance with $c=(\ln2)/(8M)$ for large $n$.

Conversely suppose $h=0$. For any fixed positive $C$ take a fixed nontorsion unit $\beta$ of log measure $`H<\alpha(\ln2)/(2C)`$. At every sufficiently large bit length it has a reduction $x$ of order greater than $p^{1/3}$ at an $n$-bit prime by the [prime ideal count](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width). Use $m=\lceil Cn\rceil$ and independent uniform integer digits $`b_j`$ from zero to $q n^8-1$. As in the [interval construction](how-many-residues-leave-a-union-of-intervals-under-one-multiplication.md#constructing-the-intervals-at-the-same-prime), average the laws of $`\sum_{j=1}^m b_j x^{i-j}`$ over $1\le i\le m$. The resulting probability has total variation displacement at most $1/m$ under multiplication by $x$. Its average on grid intervals changes it by $O(n^{-8})$ in total variation, since every summand law has one free digit of coefficient one. In detail the displacement by any translation of magnitude at most $2q$ is at most $2n^{-8}$, and averaging over each interval costs at most $q^{-1}$ times the sum of these displacements.

The log support after averaging is at most

~~~math
                  mH+O_{\beta,C}(\ln(qn))<\alpha L .
~~~

Indeed the grid operation enlarges the free digit by at most $2q$ at each end. After multiplying each summand by $x^{m-i}$ we have one length-$`m`$ box of digits of size $O(q n^8)$. At the unit its distinct values have differences of absolute norm at least one, so packing their embeddings gives the stated estimate, including the factor $m$ for the union. Reduction cannot increase the count. Integrating the exit counts of the superlevel sets of the averaged probability gives its total variation displacement, and their sizes integrate to one. A nonempty union of whole intervals therefore has exit fraction at most $1/m+O(n^{-8})$. Since $C$ was arbitrary, this contradicts any proposed positive $c$ and proves the equivalence.
