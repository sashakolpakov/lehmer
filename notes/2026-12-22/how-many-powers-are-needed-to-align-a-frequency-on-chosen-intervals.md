# How many powers are needed to align a frequency on chosen intervals?

In the small growth regime a fraction $\theta$ of the positions can be made nearly integral by multiplying the frequency by a signed sum drawn from **any** slightly larger fraction of the positions. This works for **every** starting frequency. The number of positions actually used in the signed sum is little-oh of the log number of ordinary sums. Conversely, for most starting frequencies an interval of available powers of relative length less than $\theta$ cannot do it, even with polynomially large integer coefficients.

We prove the exponential count of multipliers and give a test for uniform growth using just **one uncovered frequency**. We also determine the sharp conditional Fourier exponent outside the prescribed intervals.

## A test in a prime cycle

Let $p$ be an $n$-bit prime and $x$ of order at least $n$. Fix $A=[0,\lfloor 3n/4\rfloor)$ and $J=[0,\lfloor n/2\rfloor)$, with integer positions. For $\delta>0$ allow the nonzero multipliers

~~~math
      b=\sum_{j\in U}x^j-\sum_{j\in V}x^j,\qquad
       U,V\subseteq A,\quad U\cap V=\varnothing,\quad
                        |U|=|V|\le\delta n .
~~~

Write $`\|y/p\|`$ for the distance to the nearest integer using any integer representative of $y\bmod p$.

**Open assertion.** For some absolute $\delta>0$ and infinitely many bit lengths $n$, at every eligible input there is a single $`\xi\in\mathbb F_p^\times`$ such that for every allowed $b$,

~~~math
               \boxed{\displaystyle
                \max_{i\in J}\|\xi b x^i/p\|>n^{-10}.}               \tag{1}
~~~

This is equivalent to uniform exponential growth, meaning $`Y_{[0,n)}\ge e^{cn}`$ with some absolute $c>0$ at every sufficiently large eligible input. Here $`Y_F`$ is the number of distinct subset sums on the positions $F$. One may choose $A$ separately at each input, requiring only $`|A|\ge\lfloor 3n/4\rfloor`$. One may also choose $J$ among unions of at most ten intervals of the prescribed total length. The same equivalence holds if $\delta n$ in (1) is replaced by $`\delta\ln Y_{[0,n)}`$.

### A range where an uncovered frequency is guaranteed

For any nonzero $b$, the fraction of $\xi$ failing (1) for this particular $b$ is at most

~~~math
           \frac{1}{Y_J(1-2\pi |J| n^{-10})^2}.                      \tag{2}
~~~

Indeed take the mean of $`e_p(\xi b y)=\exp(2\pi\mathrm i \xi b y/p)`$ over distinct readings $y$ on $J$. Under alignment it is within $`2\pi |J| n^{-10}`$ of one, and its squared modulus averages to $`1/Y_J`$ by orthogonality. Thus fewer than $`Y_J(1-2\pi |J| n^{-10})^2`$ candidate multipliers leave a frequency uncovered. The empty family is trivial.

For the fixed prefix $J$, $`Y_J\ge Y_{[0,n)}^{1/3}`$ by splitting the full interval. Under uniform growth choose $\delta>0$ with $`2S(\delta)<c/3`$, where $S(u)=-u\ln u-(1-u)\ln(1-u)$ and $`\delta<1/2`$. There are at most $\exp(2n S(\delta))$ candidates, proving (1). For the variants where the intervals or the available positions are chosen as part of the assertion, the original choices still work. The cutoff involving $`\ln Y_{[0,n)}`$ only reduces the number of candidates.

In particular let $`B=\ln Y_{[0,n)}`$ and $J=[0,\lfloor n/2\rfloor)$. At **every** eligible input with $n$ sufficiently large there is an uncovered frequency for all equal pairs of size at most

~~~math
                    s=\left\lfloor\frac{B}{32\ln(en/B)}\right\rfloor,
                                                                        \tag{2a}
~~~

even when all $n$ positions are available. In the regime $B=o(n)$, the constant $1/32$ can be replaced by any fixed constant less than $1/4$. Thus the open version at $\delta B$ asks to remove one logarithm.

Indeed $B\ge\ln(n+1)$ by the distinct powers and the empty sum, and $`Y_J^2\ge e^B/2`$ by splitting into two copies and at most one remaining position. If $s\ge1$ the number of candidates is at most $(en/s)^{2s}$ by summing the binomial coefficients through $s$ on each side. Put $T=\ln(en/B)\ge1$. For $s\le B/(32T)$,

~~~math
         2s\ln(en/s)\le \frac{B}{16T}\big(T+\ln(32T)\big)
                          \le\frac{1+\ln 32}{16}B.
~~~

This is less than $B/2$ by a fixed margin as a fraction of $B$, so (2) applies. When $T\to\infty$, the same calculation with $s\le cB/T$ gives at most $(2c+o(1))B$. This proves the improvement for $`c<1/4`$.

## The exact count of multipliers

Let $W$ be the width. Suppose a nontorsion unit $\beta$ of degree $d$ and log measure $H$ reduces to $x$ at the prime, preserving all equalities of binary sums through width $W$. Assume

~~~math
       H\to0,\qquad M=WH\to\infty,\qquad d\ln(6W)=o(M).
~~~

Then $`\ln Y_{[0,W)}=M+o(M)`$ by the [full count estimate](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) and the embedding upper bound. In particular $\ln p\ge M-o(M)$.

Take a fixed number $q\ge1$ of starting frequencies $`\xi_1,\ldots,\xi_q`$, and for each choose a union $`J_j`$ of intervals in $[0,W)$. Let $r$ be the total number of intervals. Require $r d\ln(6W)=o(M)$ and write

~~~math
    m=\sum_{j=1}^q |J_j|,\qquad
    \mathcal B=\{(y_1,\ldots,y_q):
      \|y_j x^i/p\|\le W^{-10}\text{ for all }j,\ i\in J_j\}.
~~~

Overlaps in different coordinates count with multiplicity. Call $b\ne0$ successful if $`(b\xi_1,\ldots,b\xi_q)\in\mathcal B`$.

For $A\subseteq[0,W)$, let $`N_A`$ count the **distinct successful field elements** from equal disjoint sets in $A$, as in (1), now of sizes at most $`s_W`$. There exists a common $`s_W=o(M)`$ such that for any fixed $\epsilon>0$ the following hold.

* If $a\ge m+\epsilon W$, then for **every** tuple of frequencies and **every** $a$-set $A$,

~~~math
                      N_A\ge\exp((a-m)H-o(M)).                        \tag{3}
~~~

* For independent uniform frequencies, with probability tending to one, simultaneously over the prescribed interval families and $a\ge m+\epsilon W$,

~~~math
            \boxed{\displaystyle
             \ln\min_{|A|=a} N_A=(a-m)H+o(M).}                       \tag{4}
~~~

The upper bound already holds for every interval $A$ of length $a$ even if all integer coefficient vectors of height at most $W^{10}$ there are allowed. For $a\le m-\epsilon W$, with probability tending to one **none** of those larger families on any such interval contains a successful multiplier.

For the simultaneous assertions one may fix any bound on $r$ satisfying the displayed little-oh condition. For $m/W\to\theta\in(0,1)$ this locates the least length of a successful interval at $(\theta+o(1))W$ for almost every tuple. The upper bound for this least length works for every tuple.

## Proof by packing and sparse sums

The [count of characters on prescribed intervals](../2026-12-19/characters-small-on-prescribed-intervals-and-uniform-on-the-rest.md#the-estimate) gives

~~~math
       |\mathcal B|/p^q=\exp(-mH+o(M)).                               \tag{5}
~~~

The same estimate holds for the box with half the radius. Indeed the powers of $W$ in the two radii can be bracketed by using exponents 9 and 11 there, since $`4\|t\|\le |e^{2\pi\mathrm i t}-1|\le 2\pi\|t\|`$. Apply the count in each copy of the prime and multiply. Its error is $`O((r+q)d\ln(6W)+q(M-\ln p)_+)=o(M)`$.

We need many distinct readings on a single sparse layer of $A$. Use independent Bernoulli digits of mean $\lambda H$ there, with any fixed $\lambda>0$. The [entropy bound on arbitrary sets of powers at the unit](../2026-12-19/sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#every-set-of-powers-at-a-unit) gives at least $aH-o(M)$ nats for the sum. The binary equality hypothesis transfers it to the prime. For clarity, the bound also follows by submodularity from the [entropy rate on whole intervals](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#statement). The entropy of the sum on a set is translation invariant, and each site contributes less information after adding independent noise. Cover a long interval with all translates of $A$ meeting it, clipping the translates at the ends. Each site occurs $a$ times. The sum of the entropies dominates $a$ times the whole entropy by comparing successive increments. Divide by the number of translates and send the length to infinity.

The chance of using over $2\lambda M$ sites tends to zero by a binomial tail estimate. The full log support is $O(M)$, so this event contributes only $o(M)$ to the entropy after recording its indicator. Recording the size uses at most $\ln(W+1)=o(M)$ further nats. Hence for some common size of at most $2\lambda M$ sites in $A$, the set $E$ of distinct readings has $`\ln|E|\ge aH-o(M)`$. The size itself may depend on $A$. Sending $\lambda$ to zero sufficiently slowly gives a common bound $`s_W=o(M)`$ on the sizes, uniformly in $A$.

Now place a translate of the half-radius box at $`(e\xi_1,\ldots,e\xi_q)`$ for each $e\in E$. Averaging the number of covering translates over $`\mathbb F_p^q`$, some point is covered by at least

~~~math
                         |E|\exp(-mH-o(M))
~~~

of them, counting the labels even for coincident centers. Subtract any one of the corresponding readings from the others. The differences are nonzero and distinct. They are successful by the triangle inequality. Cancel the common sites of their two representatives to obtain disjoint equally large sets. This proves (3), since $a-m\ge\epsilon W$ absorbs subtracting one.

On an interval of length $a$ the [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives at most $\exp(aH+O(d\ln(6W)))$ readings even with coefficients of magnitude at most $W^{10}$. For each nonzero reading the probability of success is exactly (5), by permutation of the frequencies. The expected number is therefore at most $\exp((a-m)H+o(M))$. The number of choices of intervals, masks and sizes in the upper bound is $\exp(O((r+q+1)\ln(6W)))=\exp(o(M))$. Markov's inequality with a vanishing logarithmic slack chosen slowly enough gives both upper assertions simultaneously. This proves (4).

### Why the covering is necessary if growth fails

Under failure take nontorsion units with positive log measures $H\to0$ as in the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement). For each fixed unit take $W=n$ at an arbitrarily large bit length from the hypothesized infinite set in (1). The [prime selection at each sufficiently large bit length](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) gives a reduction of order above $p^{1/3}$. Take $n$ large enough for $nH\to\infty$ and $d\ln(6n)=o(nH)$ along the sequence. A nonzero binary difference has absolute norm at most $`n^d e^{nH}<p`$ eventually, so binary equality is preserved.

Apply (3) at $q=1$. For every choice of $A,J$ permitted in (1) the difference $a-m$ is at least $n/5$ eventually. Thus **every** starting frequency admits at least $\exp(M/5-o(M))$ distinct successful multipliers with both set sizes $o(M)$. This violates even the version with $`\delta\ln Y_{[0,n)}`$, proving the equivalence.

## The cost of a Fourier bias outside the aligned positions

In the same regime take $q=1$. Write $`J=J_1`$, let $y$ be a uniform frequency and abbreviate the alignment event by $B(J)$. For an interval $I\subseteq[0,W)\setminus J$ with $`|I|/W\to\rho>0`$, put

~~~math
                   X_b(y)=\sum_{i\in I} e_p(y b x^i).
~~~

For $L=o(W)$, let $\mathcal P$ consist of all nonzero readings $b=P(x)$ of integer polynomials of degree at most $L$ and coefficient magnitudes at most $W^3$. For each fixed $`0<c<\rho`$,

~~~math
 \boxed{\begin{aligned}
  \ln\Pr\left(\max_{b\in\mathcal P}|X_b(y)|\ge cW\mid B(J)\right)
      &=-cM+o(M),
  \\ \ln\Pr\left(\min_{b\in\mathcal P}\Re X_b(y)\ge cW\mid B(J)\right)
      &=-cM+o(M).
 \end{aligned}}                                                       \tag{6}
~~~

In particular, on the exponential scale the same price buys the bias simultaneously at all these multipliers. We prove the upper bound with the full coefficient one in the exponent by using the critical moment. The conditional estimate in [the earlier interval count](../2026-12-19/characters-small-on-prescribed-intervals-and-uniform-on-the-rest.md#the-estimate) gave a positive coefficient depending on the tolerance.

### Upper bound

For uniform $y$ and any real phases $`\theta_i`$ on any subset $F\subseteq[0,W)$ we have

~~~math
       \mathbb E\exp\left(H\sum_{i\in F}
                          \cos(2\pi y x^i/p+\theta_i)\right)
                         \le \exp(o(M)).                             \tag{7}
~~~

Indeed replace the exponential by the product of $1+H\cos$ at a factor of at most $\exp(O(WH^2))=\exp(o(M))$. After averaging, the triangle inequality in the Fourier expansion removes all phases. Including the other sites only adds nonnegative terms. The resulting product mean on the full list is

~~~math
                    (1+H)^W\mathbb E_\tau C(A),
             \qquad \tau=2H/(1+H),
~~~

where sites of $A$ are retained independently at probability $\tau$ and $C(A)$ is the collision probability of two independent fair binary sums there. This follows by averaging the factor $(1+\cos)/2$ at retained sites. Equality transfer and the [fractional moment formula (2)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) at power one give $`\ln\mathbb E_\tau C(A)=-M+o(M)`$. This proves (7).

If $J$ has many components, one needs to account for the loss incurred by shifting $J$. We give an argument that imposes **no restriction on $rL$**. Trim the last $L$ sites of $I$ to obtain $I'$. For any $b=P(x)\in\mathcal P$ and any real $\phi$,

~~~math
    \mathbb E \exp\left(H\sum_{i\in J}\Re e_p(y x^i)
               +H\sum_{i\in I'}\Re\big(e^{\mathrm i\phi}e_p(y b x^i)\big)\right)
                     \le \exp(o(M)).                                \tag{8}
~~~

To see this, make the same product replacement and remove the rotations. A surviving term is a signed assignment on $J$ and $I'$ whose total is zero in the field after multiplying the $I'$ reading by $P(x)$. Split the full interval at the boundaries of $I$ and the components of $J$. The coefficients of the expanded product polynomial $`P(T)\sum_{i\in I'}\sigma_i T^i`$, with $`\sigma_i\in\{0,\pm1\}`$, are of size at most $W^4$ and supported in $I$. By the [count of native readings for a specified total](../2026-12-19/characters-small-on-prescribed-intervals-and-uniform-on-the-rest.md#counting-native-readings-compatible-with-a-given-total) there are at most $\exp(o(M))$ possible tuples of readings in $\mathbb Z[\beta]$ on these intervals. Indeed its error is $`O((r+1)d\ln(6W)+(M-\ln p)_+)=o(M)`$.

Fix a tuple. Since $P(\beta)\ne0$ by reduction, the ordinary native reading on $I'$ is now fixed as well. For a block $F$ the sum of weights $`(H/2)^{|\mathop{\mathrm{supp}}\sigma|}`$ of signed words attaining any one native reading is at most the sum at zero. This follows by Fourier inversion in the additive power basis $\mathbb Z^d$, as the transform is a product of nonnegative factors $1+H\cos$. The product of the separate zero weights is bounded by the single full zero weight modulo $p$, by placing all words in their separate positions and filling the rest with zero. We bounded this full weight by $\exp(o(M))$ in (7). Summing over the tuples proves (8).

On $B(J)$ the first sum in (8) before multiplying by $H$ is $m-o(W)$. With a net of $W$ directions for $\phi$, the second can be made at least $cW-o(W)$ whenever $`|X_b|\ge cW`$. Thus the joint probability is at most $\exp(-mH-cM+o(M))$. There are at most $\exp((L+1)H+O(d\ln W))=\exp(o(M))$ distinct $b$ by embedding. Divide by (5) to obtain the upper bound of (6).

### Lower bound

Choose $\epsilon>0$ with $`c+\epsilon<\rho`$. Impose alignment also on the first $\lceil(c+\epsilon)W\rceil$ sites of $I$, an interval $K$. By (5) the conditional probability is $\exp(-(c+\epsilon)M+o(M))$. On all but the last $L$ sites of $K$ the new alignment implies

~~~math
               \|yb x^i/p\|\le (L+1)W^3 W^{-10}=o(1)
                     \quad\text{for every } b\in\mathcal P .
~~~

Apply the upper estimate just proved with $J\cup K$ in place of $J$ and $I\setminus K$ in place of $I$. With conditional probability tending to one the remaining sums have magnitude at most $\epsilon W/2$ simultaneously, using the trivial bound if the remaining interval is shorter. Thus all the required real parts are at least $cW$. Let $\epsilon$ decrease to zero to prove (6).

## The maximum over sparse multipliers at one frequency

Take $q=1$ and let $a/W\to\theta\in(0,1)$. For a set $A$ of $a$ positions let $`\mathcal D_A`$ be all nonzero signed differences as in (3), with the same common bound $`s_W`$ on the two sizes. For uniform $\xi$, in probability,

~~~math
     \boxed{\displaystyle
       \min_{|A|=a}\ \max_{b\in\mathcal D_A}
            \frac1W\Re\sum_{i\lt W}e_p(\xi b x^i)\ \longrightarrow\ \theta .}
                                                                        \tag{9}
~~~

The lower bound holds for **every** $\xi$, simultaneously for every $A$. The limit is unchanged for the absolute value. For each interval $A$ the same limit holds without the minimum and even with the enlarged alphabet of (4).

To prove the deterministic part choose any $`0<\eta<\theta`$ and use the packing proof of (3) with $J$ a prefix of length $\lfloor(\theta-\eta)W\rfloor$. We obtain $N\ge\exp(\eta M-o(M))$ distinct readings $e$ whose pairwise differences all give alignment on $J$. At each other position the mean of $`e_p(\xi(e-e')x^i)`$ over distinct ordered pairs is at least $-1/(N-1)$, by expanding the squared modulus of the sum over $e$. Some pair therefore gives a real sum at least $`|J|-o(W)`$ on the full interval. Send $\eta$ to zero.

For the upper bound, each fixed nonzero multiplier permits permutation of $\xi$ in (7). The probability that the modulus exceeds $a+\epsilon W$ for any multiplier with coefficients bounded by $W^{10}$ on any interval of length $a$ is at most $\exp(-\epsilon M+o(M))$ by the same net of directions and the embedding bound on the number of multipliers. This proves (9).

There is a simultaneous conclusion for the multipliers found by packing. For a uniform $\xi$, with probability tending to one, **every** successful multiplier on any interval of length $a=m+o(W)$, with polynomially bounded coefficients as in (4), has

~~~math
         \max_{I\subseteq [0,W)\setminus J\ {\rm interval}}
                   \left|\sum_{i\in I} e_p(\xi b x^i)\right|=o(W).     \tag{10}
~~~

Indeed use (7) with coefficient one on $J$ and a common rotation on $I$, at frequency $b\xi$. Alignment and a deviation $\epsilon W$ would cost at least $mH+\epsilon M-o(M)$ in negative log probability. Searching all multipliers and intervals costs at most $aH+o(M)$, proving (10). The same argument works with any fixed polynomial height bound. At this length the alignment uses the entire available exponential count of multipliers.
