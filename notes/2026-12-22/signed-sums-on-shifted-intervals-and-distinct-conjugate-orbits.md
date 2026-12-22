# Signed sums on shifted intervals and distinct conjugate orbits

We compare the same pair experiment on two overlapping intervals, on opposite orientations of the power sequence and on different roots of one polynomial in a prime cycle. The gain at the last two choices can be a fixed fraction of the number of bits even when the gain on the original list tends to zero as a fraction of that number.

## The three counts

Let $\alpha$ vary through nontorsion algebraic units of degree $d$ and positive log Mahler measure $H\to0$. Take a length $n$ with $d\ln(6n)=o(nH)$, and put

~~~math
               M=nH,\qquad Q=M/\ln2.
~~~

Take $k$ independent samples. Each sample supplies one weight and carries **one** independent fair bit. Reveal the weight labels including positions and signs. Write $`h_k`$ for the entropy in bits of the sum given the labels. Thus $`h_k`$ averages over them. Positions in different draws can coincide. Assume $k/Q$ tends to a positive finite number.

**Displacing one endpoint.** Use $x=\alpha$ or its reduction into the prime field at any $n$-bit prime. For each sample take the weight

~~~math
                   x^I+\sigma x^{J+l},
~~~

where $I,J$ are independent uniform in $[0,n)$ and $\sigma$ is an independent fair sign. For every integer $0\le l\le n$, uniformly,

~~~math
             \boxed{h_k=\min\{k,(1+l/n)Q\}+o(Q).}                    \tag{1}
~~~

The proof also works for a fixed sign. At $l=0$ this agrees with the [sampling theorem on several positions](the-entropy-of-samples-with-several-independent-positions.md#the-sampling-law). Multiplication by $x^{n-1}$ and reversal of one uniform index show that for $x^I+\sigma x^{-J}$ the answer is $\min(k,2Q)+o(Q)$.

**Changing the multiplier.** Suppose additionally that the units are reciprocal strict degree records. This means every nontorsion unit of smaller degree has strictly larger log measure. We can take arbitrarily large $n$-bit primes splitting completely in the splitting field of each polynomial, with $n$ sufficiently large after fixing the polynomial. At a relative proportion tending to one of those split primes as $n\to\infty$ for each fixed polynomial, all its reduced roots have order greater than $p^{1/3}$ and the following conclusions apply along the sequence, taking $n$ sufficiently large at each unit.

For any fixed $s$ take $s$ reduced roots $`x_1,\ldots,x_s`$ from **distinct inverse pairs**. With independent uniform positions in $[0,n)$, use a single bit on

~~~math
                    \sum_{j=1}^s \sigma_j x_j^{I_j},
~~~

with independent fair or prescribed constant signs. Then

~~~math
                \boxed{h_k=\min(k,sQ)+o(Q).}                        \tag{2}
~~~

For two roots the conclusion applies to **any two distinct roots**, since inverse roots were covered by (1). For example at $k=\lfloor2Q\rfloor$, changing the second multiplier from the first to any different root increases the entropy by $Q+o(Q)$ bits.

**Using the full width.** On these same primes let

~~~math
                      s=\lceil(\ln2)/H\rceil-1 .
~~~

Choose any $s$ reduced roots from distinct inverse pairs. Assign exactly one of them to each position using a uniform balanced partition $c$ of $[0,n)$ into $s$ classes with sizes differing by at most one. With probability tending to one over the partition, the entropy in bits of the ordinary sum on the $n$ weights

~~~math
                           x_{c(i)}^i\qquad(0\le i\lt n)
~~~

is $n-o(n)$. In particular their binary count is at least $2^{n-o(n)}$. Individually all these multipliers have binary counts at most $2^{Q+o(Q)}$. The number $s$ is asymptotically minimal for attaining $n-o(n)$ bits by this procedure. The conclusion also holds for the signed weights

~~~math
                    \sum_{j=1}^s C_{c(i),j} x_j^i                   \tag{3}
~~~

with any invertible sign matrix $C$. The shared position in (3) differs from the independent positions in (2).

The small-unit sequences needed for the last two conclusions exist if uniform exponential growth fails. Indeed [the reduction to small measures](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md) gives nontorsion units of arbitrarily small log measure, and one can take successive strict records by finiteness at bounded degree and measure. These are eventually reciprocal by the [small-measure criterion](../2026-12-19/asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width). The statements about split primes do not require a density bound uniform in the degree.

## How much is lost by adding coordinates

For any algebraic unit of degree $d$ and log measure $H$, the number of values of polynomials of degree below $N$ with integer coefficients of total absolute value at most $L$ is bounded by

~~~math
                       \exp(NH+d\ln(6(1+L))).
                                                                    \tag{4}
~~~

Indeed in each embedding the size is at most $`L\max(1,|\alpha'|)^N`$ for the corresponding conjugate $\alpha'$. Partition the real axes, including both axes for one member of each complex pair, into intervals of length $1/3$. Distinct values in one box would give a nonzero algebraic integer of absolute norm below one by subtraction. The log count in (4) follows by multiplying the interval counts. This proves the support upper bound in (1) at $N=n+l$, and coordinatewise in (2) at $N=n$. The other upper bound is $k$ bits. For (1), a nonzero difference at the unit has log absolute norm at most $2nH+d\ln(2k)\lt\ln p$ eventually. Thus reduction preserves every equality of readings on each such list.

For strict records consider the actual roots $`\alpha_1,\ldots,\alpha_s`$ above the selected residues, at a common place of the splitting field. In the rest of this section allow

~~~math
                 1\le s\le s_{\max}=\lceil(\ln2)/H\rceil-1 .
~~~

For any selected index $j$, the field $`K_j=\mathbb Q(\alpha_j)`$ meets the compositum of the other selected fields in a **proper** subfield $`E_j`$ of $`K_j`$. Here and below for $s=1$ the empty compositum means $\mathbb Q$. Indeed by the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md), $`s_{\max}\ll\ln^3(2d)`$. The [alternating block theorem](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md) supplies blocks of inverse pairs of size $\gg d/\ln^{212}(3d)$, with independent alternating permutations on the blocks of pairs, as explained in the [two sign cases](the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices). Its reducedness hypothesis holds since torsion quotients would give a lower-degree unit of no greater measure by relative norm. For large $d$, two unselected pairs in the block of $`\alpha_j`$ allow a three-cycle moving its pair and fixing every other selected pair. Lift this permutation to a field automorphism and square it. The square still moves the chosen pair and fixes each other selected root individually.

The norm of $`\alpha_j`$ to $`E_j`$ must be torsion. Its log measure is at most $H$ by multiplying over extensions of each embedding and then taking positive log moduli. Its degree is smaller than $d$, so strictness applies. Consequently over each embedding of $`E_j`$ there is an extension to $`K_j`$ taking $`\alpha_j`$ to a root of modulus at most one.

Consider any sum of $s$ readings, one in each $`K_j`$, each on the first $n$ powers with total absolute coefficient size at most $n$. For two tuples with equal sum, the difference in the $`j`$th reading lies in $`E_j`$ and has absolute size at most $2n$ at **every** embedding there, by the extension just found. The same box argument bounds the number of such differences by $`(C_0 n)^d`$ for an absolute $`C_0`$. Fixing one tuple over any total, we obtain a fiber bound

~~~math
                   \#\{\text{tuples over the total}\}
                                \le (C_0 n)^{sd}.                   \tag{5}
~~~

Thus adding the readings costs at most $O(sd\ln(2n))$ in entropy, whatever their joint law.

## Choosing split primes

Fix the polynomial for this paragraph. For each $`s\le s_{\max}`$ and choice of roots, consider the differences of the scalar totals in (5). The difference in each coordinate is itself an integer polynomial reading of total absolute coefficient size at most $2n$. Counting these directly by (4) gives at most

~~~math
                 \exp(s_{\max}nH+O_\alpha(\ln(2n)))
~~~

distinct differences over all choices. Every nonzero difference has log absolute norm in the splitting field $`O_\alpha(n)`$, since every conjugate has size at most $2sn e^{nH}$. It therefore excludes at most $`O_\alpha(1)`$ primes of $n$ bits. As $`s_{\max}H\lt\ln2`$, the total number of excluded primes is $`o_\alpha(2^n/n)`$. This explains why we take the largest integer **strictly** below $(\ln2)/H$.

We may also exclude primes dividing the discriminant or giving any root order at most $2^{n/3}$. Indeed the product of absolute norms of $`\alpha_j^a-1`$ over all roots and $1\le a\le 2^{n/3}$ is nonzero and has logarithm $`O_\alpha(2^{2n/3})`$. The [completely split prime count](../2026-12-09/testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#a-direct-proof-with-a-finite-list-also-at-completely-split-primes) gives asymptotically $2^{n-1}/([F:\mathbb Q]n\ln2)$ such split primes before exclusions, where $F$ is the fixed splitting field. This leaves a relative proportion tending to one. At any remaining prime, reduction at a common place preserves all the scalar equalities and inequalities above simultaneously.

## Using one multiplier per site

Take $`s=s_{\max}`$ and the partition $c$ of (3). For each class $a$ form the native reading

~~~math
                       U_a=\sum_{i:c(i)=a} B_i\alpha^i
~~~

with independent fair bits $`B_i`$. At fixed partition these readings are independent. Each class is marginally uniform conditional on its size, and each of the two possible sizes is $(1+o(1))Q$. Thus the [sampling theorem (3)](the-rank-of-translated-polynomial-spaces-and-entropy-of-paired-bits.md#the-sampling-theorem) with alphabet $`\{0,1\}`$ gives mean entropy $Q+o(Q)$ bits for each $`U_a`$. The error is uniform over the classes since there are only two possible sizes. Consequently the mean entropy of the tuple is $n-o(n)$. Its nonnegative deficit from $n$ is $o(n)$ in probability by Markov's inequality.

Take any invertible matrix $C$ with entries in $`\{-1,0,1\}`$. This includes the identity, and for $s\gt2$ the sign matrix with $1$ on the diagonal and $-1$ elsewhere. The native tuple before adding in (3) has coordinates

~~~math
                    \sum_{i=0}^{n-1} B_i C_{c(i),j}\alpha_j^i.
~~~

Apply the isomorphism sending $`\alpha_j`$ to $\alpha$ in each coordinate separately. The result is $C^\top U$, determining $U$. By (5) and the prime choice, adding and reducing cost at most $O(sd\ln(2n))=o(n)$ in entropy. The same good partitions work for all choices of roots and matrices. Conversely using $s'$ multipliers with entries in $`\{-1,0,1\}`$ gives at most $s'(Q+o(Q))$ bits by (4), proving the minimality assertion.

## Two posterior samples

We prove the lower bounds of (1) and (2) in nats. In (1) work at the unit with the scalar value of the weight. In (2) work with the **tuple** of its $s$ native summands, before adding or reducing. At the end (5) costs $o(M)$ for fixed $s$, since $k=O(M)=o(n)$. Denote the expected entropy of the resulting sum by $h$ in nats. Write $s=2$ in (1), and set

~~~math
          C=1+l/n\ \text{in (1)},\qquad C=s\ \text{in (2)} .
~~~

Each label consists of $s$ indices $I$ and a sign pattern $\sigma$ of law $\pi$, of combined entropy $`B_0=s\ln n+\mathsf H(\pi)`$. Let $w(I,\sigma)$ be the scalar or tuple weight. Draw the labels and sum with their original law and take two independent posterior samples of the bit word given both. The resulting word $W$ of letters $z=(I,\sigma,D,D')$ is exchangeable and has zero total for letter values $`g_z=(D-D')w(I,\sigma)`$. As in the [exchangeable block argument](the-entropy-of-samples-with-several-independent-positions.md#two-words-with-the-same-reading), the chain rule gives

~~~math
                    \mathsf H(W)=k(B_0+2\ln2)-h.
~~~

For fixed small $\kappa\gt0$ choose a prefix $A$ of length $j$ and the following block of length $t$ so $j\le\kappa t$, $j+t\le k/2$, $`\theta=t/M\gg_\kappa1`$, and the next-letter conditional entropy drops by at most $\kappa$ between lengths $j$ and $j+t$. Indeed this entropy decreases by exchangeability and stays between $`B_0-O_s(1)`$ and $`B_0+O_s(1)`$ through the first half by the full entropy identity. Use enough consecutive blocks to exceed the bounded variation divided by $\kappa$, each at least the preceding total length divided by $\kappa$, starting with a sufficiently small fixed fraction of $k$.

Let $`P_A`$ be the next-letter law given the prefix, $Z$ the sum of the block. The block and the suffix each determine $Z$ given $A$. Bounding their conditional mutual information below by $\mathsf H(Z\mid A)$ and the individual letter entropies above by the next-letter entropy gives

~~~math
        \mathsf H(W)\le k\,\mathbb E\mathsf H(P_A)
                  -\mathsf H(Z\mid A)+O_s(j).                        \tag{6}
~~~

In particular $`\mathsf H(Z\mid A)=O_s(M)`$, with the limiting ratio of $k/Q$ also understood as fixed.

Mark letters of mass at least $\rho/n^s$ under $`P_A`$, for a small fixed $\rho\gt0$. Call a tuple of indices active if some marked letter there has $D\ne D'$. Write $`u_A`$ for the fraction of active tuples and $`u=\mathbb E u_A`$. We have

~~~math
    \mathbb E\mathsf H(P_A)
       \le B_0+(1+u)\ln2+O_s(\sqrt\kappa+\rho\ln(1/\rho)).          \tag{7}
~~~

Indeed the expected total variation of the conditional index law from uniform is $O(\sqrt\kappa)$. The unrevealed labels have product law before conditioning and are independent of the prefix labels. The prefix bits supply at most $2j\ln2$ information, so the mean one-slot divergence is at most $2j\ln2/(k-j)$ by subadditivity and conditional exchangeability. Apply Pinsker. The label and first bit cost at most $`B_0+\ln2`$ in mean. The second bit can cost another $\ln2$ on active tuples. Outside them disagreement requires an unmarked letter, of total probability $`O_s(\rho)`$, giving (7).

## Covering the active projections

Given $A$, on each coordinate keep the indices that occur in at least $\tau n^{s-1}$ active tuples, for a small fixed $\tau\gt0$. At least $`(u_A-s\tau)_+ n^s`$ active tuples have all indices kept. Count the distinct powers eligible for a probe. In (2) a power includes its coordinate tag, so each coordinate contributes at least $`(u_A-s\tau)_+n`$ powers. In (1) the two lists in the common scalar reading may overlap after the shift. If the two retained fractions are $a,b$, we know $`ab\ge (u_A-2\tau)_+`$. For $v=\sqrt{ab}$ the union has size at least

~~~math
        n\max(v,2v-1+l/n)\ \ge\ n(1+l/n)ab .
~~~

Indeed the intersection has size at most $n-l$. For $v\le1/C$ use $v\ge Cv^2$. Otherwise use $2v-1+l/n-Cv^2=(1-v)(Cv-1+l/n)\ge0$. Thus both experiments supply at least $`Cn(u_A-s\tau)_+`$ different powers.

For each coordinate independently draw $R$ slices of the tuple space by fixing all **other** indices uniformly, independently of $W$ given $A$. Write $J$ for these choices. A retained index in the given coordinate occurs in some active tuple on its sampled slices with probability at least $1-e^{-\tau R}$. For each distinct power covered in this way choose one marked letter witnessing such activity, designating the corresponding coordinate as the varying one. Use fixed tie rules. A letter serving two powers may occur twice. Let $\mathcal J$ be this list of representatives, with multiplicities. Then

~~~math
 \mathbb E|\mathcal J|
     \ge n\big(Cu-O_s(\tau+e^{-\tau R})\big),\qquad
 \mathbb E_J[\text{multiplicity of }z\mid A]\le sR n^{1-s}.          \tag{8}
~~~

The second inequality follows because for each possible designation all other indices must match the chosen slice. Counting powers only once also ensures that the designated terms use distinct exponents in each target coordinate.

## Entropy of the probes

Fix $\eta\gt0$. By the [sparse entropy theorem (1)](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound), on a further subsequence of every subsequence there is a fixed $L\gt0$ for which the following holds for all sufficiently small fixed $\delta\gt0$. Put $`p_0=\exp(-L/\delta)`$. Given $A,J$, independently of the rest of the word, at each occurrence in $\mathcal J$ take an independent Poisson number of offers of mean $`\delta H/p_0`$. Write $N$ for these counts. Accept each offer with independent probability $`p_0`$ and sum the complete letter values $`g_z`$ of the accepted offers to obtain $Y$.

If we keep only the designated term of each offer, the conditional entropy given $A,J,N$ is at least $`(1-\eta)H\,\mathbb E|\mathcal J|`$. Indeed each designated coefficient is a sign, and the sparse entropy theorem is uniform over all finite sets of distinct integer exponents and prescribed signs. For (2) apply it independently in each coordinate, identifying each conjugate with the original unit. All discarded terms involve at most $sR(s-1)$ fixed powers given $J$. Their combined entropy given the counts and choices is bounded by $`O_{s,R}(\mathbb E\ln(2+s\sum N_i))=O_{s,R,\delta,L}(\ln(2n))=o(M)`$ by bounding their integer coefficients. Restoring them and using (8) gives

~~~math
     \mathsf H(Y\mid A,J,N)\ge
            CuM-O_s\big((\eta+\tau+e^{-\tau R})M\big)-o(M).          \tag{9}
~~~

We recall the [insertion estimate](the-entropy-of-samples-with-several-independent-positions.md#averaging-the-insertion-cost), based on the [dummy-slot comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available). The needed hypotheses hold for our full letters. Given $A$ the block has mean divergence at most $\kappa t$ from $`P_A^{\otimes t}`$ by the chain rule. The mutual information of a single letter with the other block letters given $A$ is at most $\kappa$ by exchangeability and the entropy drop. The comparison applies to any additive letter values.

Let $X$ sum the first $`\mathop{\mathrm{Bin}}(t,1/2)`$ block letters, taking the count independently. At each $A$ let $`\Delta_z`$ be the entropy gain of adding an independent Bernoulli step of probability $`p_0`$ and value $`g_z`$ to the conditional law of $X$. The comparison gives, for $`p_0\le 1/2`$,

~~~math
 \begin{aligned}
 \mathsf H(X\mid A)&\le \mathsf H(Z\mid A)+\kappa t+\ln(t+1),
 \\ \mathbb E\sum_z P_A(z)\Delta_z
   &\le p_0\left[4+O_s(1/\theta)
         +\ln(1/p_0)\big(\sqrt\kappa+O(t^{-1/2})\big)\right].
 \end{aligned}                                                       \tag{10}
~~~

Here the term $`O_s(1/\theta)`$ uses $`\mathsf H(Z\mid A)=O_s(M)`$. In applying the second bound in (8), each selected letter also has $`P_A(z)\ge\rho/n^s`$. Consequently at each prefix

~~~math
                \mathbb E_J\sum_{z\in\mathcal J}\Delta_z
                      \le \frac{sRn}{\rho}\sum_z P_A(z)\Delta_z.
~~~

Given $A,J,N$, adding $X$ to $Y$ cannot decrease entropy by conditional independence. Each independent offer added to $X$ costs at most its $`\Delta_z`$, since prior independent offers can only reduce this gain by data processing. Multiplying by the mean offer count and applying (10) yields

~~~math
      \mathsf H(Y\mid A,J,N)
          \le \mathsf H(Z\mid A)+M\left[
              \kappa\theta+
              O_{s,R}\left(\frac{\delta/\theta+L\sqrt\kappa}{\rho}\right)
                 +o(1)\right].
~~~

For any desired tolerance, first take $\rho,\eta,\tau$ small and $R$ large. Extract the subsequence giving $L$, then choose $\kappa$ sufficiently small. This fixes a positive lower bound on $\theta$. Finally take $\delta$ sufficiently small. Combining (6), (7) and (9) with the last estimate gives, up to the desired tolerance times $M$,

~~~math
                 h\ge (1-u)k\ln2+uCM
                     \ge\min(k\ln2,CM).
~~~

A subsequence violating either lower bound by a fixed fraction would contradict this estimate. All bounds are independent of the displacement and the selected roots. This proves (1) and (2).

## What the gain measures

For $k/Q\to\lambda\gt1$, subtracting the case $l=0$ in (1) gives the gain

~~~math
                   Q\min(\lambda-1,l/n)+o(Q)
~~~

bits. Thus a shift comparable to the length is effective, and any sublinear shift has gain $o(Q)$ on these inputs. In (2) two different roots give the full gain of the opposite orientation even when neither is the inverse of the other. These comparisons do not force a positive rate for a single unshifted orbit.
