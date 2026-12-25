# How many binary sums survive a prescribed number of changes

## Binary words in one prime cycle

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and $x$ of multiplicative order at least $n$ modulo $p$. Fix the first bit of a word $b_0,\ldots,b_{n-1}$. A change means $b_i\ne b_{i-1}$, with $1\le i<n$. Take the uniform law on words with exactly $k$ changes and put

~~~math
 Y=\sum_{i=0}^{n-1}b_ix^i,\qquad r=\min(k,n-1-k).
~~~

**Unconditional bound.** For some absolute $a>0$ and all sufficiently large primes,

~~~math
 \boxed{\displaystyle
  \ln|\mathop{\mathrm{supp}} Y|\ \ge\ -\ln\max_y\Pr(Y=y)
       \ \ge\ a\min\left\{r,\ n\left(\frac{\ln\ln n}{\ln n}\right)^3\right\}.}       \tag{1}
~~~

The constraint can be imposed even on words that are nearly alternating. The proof uses the exact recurrence between successive weights. In particular we must account for signs that alternate **in order of occurrence** after sorting the change positions.

A [direct finite proof](#a-finite-group-bound-for-each-change-count) below gives an extra logarithmic factor when changes or nonchanges are particularly scarce. It also applies to orbits of automorphisms in finite abelian groups.

The asymptotic result uses the [local cutoff for the multiplier](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle)

~~~math
 \gamma=\min\left(\{1/100\}\cup
     \{\ln M(\alpha):\ \alpha\text{ a nontorsion algebraic unit},
       \ \deg\alpha\le n/20,\ P_\alpha(x)=0\bmod p\}\right).
~~~

Here $P_\alpha$ is the minimal polynomial and $M(\alpha)$ denotes Mahler measure. Take $0<\sigma\le\gamma$ with $\sigma\to0$ and $M=(n-1)\sigma\to\infty$. For Rényi entropy $H_\tau$ of any fixed order $1<\tau\le\infty$ set $c=\tau/(\tau-1)$, with $c=1$ at infinity. Write

~~~math
 \Psi(t)=\min_{0\lt u\le1}\{u+t\ln(1/u)\}
      =\begin{cases}t(1+\ln(1/t))&0\lt t\le1,\\1&t\ge1.\end{cases}
~~~

**Theorem.** For a prescribed number of changes, whenever $r/M\to\lambda\in(0,\infty]$,

~~~math
                      H_\tau(Y)\ge M\Psi(c\lambda)-o(M).               \tag{2}
~~~

Use $\Psi(\infty)=1$. For Shannon entropy the lower bound is $M-o(M)$ throughout this range. In particular at the largest atom the full lower bound $M-o(M)$ already holds when $r\sim M$.

There is a different law when the change decisions are independent coins of probability $q$. If $\min(q,1-q)/\sigma\to\lambda\in(0,\infty]$, then

~~~math
                  H_\tau(Y)\ge M\min(1,c\lambda)-o(M).                \tag{3}
~~~

Again Shannon entropy is at least $M-o(M)$. Both laws are [sharp on long reductions](#when-the-bounds-are-attained) if uniform exponential growth fails. The factor in (1) multiplying $n$ still tends to zero. A positive absolute rate for unrestricted binary sums remains open.

## A finite group bound for each change count

Here is a direct strengthening of (1). In this section take **any** finite abelian group, an automorphism $T$ and weights $y_i=T^i y_0$. Use $Y=\sum b_i y_i$ under the same prescribed-change law. Let $d$ be the largest size of a set of positions among the first $n$ with all binary sums distinct. For $n\ge8$ and $r>0$,

~~~math
 \boxed{\displaystyle
    -\ln\max_y\Pr(Y=y)\ \ge\ \frac{r}{1024}\ln(1+d/r).}               \tag{1a}
~~~

There is no arithmetic cutoff in this assertion. Under the prime hypotheses the [rank bound (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle) gives $d\gg n(\ln\ln n/\ln n)^3$. Since $r\ln(1+d/r)\ge(\ln2)\min(r,d)$, this proves (1), including the trivial case $r=0$.

### A bound on each Fourier coefficient

Write $m=n-1$ and $z_i=\chi(y_i)$ for a character $\chi$. Pair adjacent change decisions with starting indices $1,3,\ldots$, and reveal the number of changes in each pair and any unpaired decision. In each pair starting at $i$ with exactly one change, the middle bit $b_i$ is fair and the outgoing bit is determined by the incoming bit. These middle bits are conditionally independent.

Let $L$ be the number of pairs, $N$ the number containing exactly one change, and $w$ the average of $|1+z_i|/2$ over the $L$ starts. Given $N$ the active pairs form a uniform $N$-subset. The average product of their factors is at most $w^N$ by the inequality between elementary symmetric means and the arithmetic mean. This follows also by repeatedly replacing the largest and smallest factors by their average, which cannot decrease the elementary symmetric sum. Hence $|\mathbb E\chi(Y)|\le\mathbb E w^N$.

We can mark the $r$ rarer decisions instead, with the same $N$. For either this pairing or the pairing starting at $2,4,\ldots$,

~~~math
             \mathbb E N=L\frac{2r(m-r)}{m(m-1)}\ge 2r/5.
~~~

Here $L\ge(m-2)/2$, $m-r\ge m/2$ and $m\ge7$.

Expose the $r$ marked sites in random order. The possible conditional expectations of $N$ after each reveal differ by at most two, by coupling two completions with a transposition. The exponential moment bound for a centered variable in an interval of length two gives

~~~math
       \ln\mathbb E e^{-uN}\le-u\mathbb E N+ru^2/2 .
~~~

Indeed the second derivative of the log moment generating function is a variance under exponential weighting and is at most one. Apply this conditionally to each martingale increment. Take $u=(1-w)/3$ and use $w^N\le e^{-uN}$. Then $\mathbb E w^N\le\exp(-r(1-w)/16)$. Taking the geometric mean of the two pairing bounds and using $1-|1+z|/2\ge(1-\Re z)/4$ gives

~~~math
       |\mathbb E\chi(Y)|\le
             \exp\left(-\frac{r}{64m}\sum_{i=1}^{n-2}(1-\Re z_i)\right).
                                                                       \tag{1b}
~~~

Here each pairing has at most $m/2$ starts and together they cover every interior position.

### Large and small numbers of changes

For $d>0$, any subset $I$ of the original sites and $0\le t\le d/(4n)$, we have

~~~math
       \ln\mathbb E_\chi\exp\left(t\sum_{i\in I}\Re z_i\right)
                        \le 2n^2 t^2/d .                              \tag{1c}
~~~

For completeness, intersect the $h=2n-1$ translates of a maximizing set by shifts $1-n,\ldots,n-1$ with $I$. Each intersection $D$ still has distinct binary sums by the automorphism, and each position of $I$ occurs $d$ times. At $v=ht/d\le1/2$, bound $e^{vu}\le(1+vu)e^{v^2}$ for $|u|\le1$. The product of the linear factors on $D$ has character average one since no nonempty signed sum there vanishes. Hölder over the $h$ translates now gives (1c) using $\sum_D |D|=d|I|$. This is the [translated rank argument](../2026-12-24/the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray).

In (1b) decrease the coefficient in the exponential to $t=\min(r/(64m),d/(8n))$. Fourier inversion and (1c) give

~~~math
             -\ln\max_y\Pr(Y=y)\ge(n-2)t-2n^2t^2/d
                        \ge nt/2\ge\min(r,d)/128 .
~~~

This proves (1a) for $r\ge d/1024$ since $\ln(1025)<8$.

Suppose $0<r<d/1024$. If changes are rarer, applying $1-T$ to $Y$ leaves an endpoint term and a signed sum on the $r$ changes by telescoping. Both endpoint bits are fixed. If nonchanges are rarer, complement the bits at odd sites and use $-T$ instead. This adds a constant to the transformed sum and yields a signed sum of the original weights on the $r$ nonchanges. Thus each target forces some signing on the uniform $r$-subset to hit a fixed group element. This implication does not require $1\pm T$ to be injective.

Take $s=\sqrt{rd}/(4n)$. The generating polynomial for signed sums hitting that element, weighted by $s$ per occupied site, is a Fourier coefficient of $\prod_{i=1}^{m}(1+2s\Re z_i)$. This product is nonnegative, so the coefficient is bounded in absolute value by its mean. Using (1c) with $t=2s$ gives an upper bound $e^{r/2}$. All contributions to the generating polynomial are nonnegative. Keeping just size $r$ gives

~~~math
    \max_y\Pr(Y=y)\le \frac{e^{r/2}}{s^r\binom mr}
                 \le (8\sqrt{r/d})^r .
~~~

This proves (1a) in the remaining range. If $d=0$ the assertion is immediate.

### How much of the unrestricted count survives

There is a second finite consequence of (1b), valid even for an arbitrary list of weights in a finite abelian group. Write $S(J)$ for the log number of subset sums on $J$, and $J_q$ for independent retention with probability $q$ on the interior indices $1,\ldots,n-2$. Then

~~~math
          \boxed{\displaystyle
             -\ln\max_y\Pr(Y=y)\gg \mathbb E S(J_{r/m})
                     \gg \frac rm S(\{1,\ldots,n-2\}).}              \tag{1d}
~~~

In particular when both types of decisions have positive density the log number of sums with the prescribed changes is at least a constant fraction of the unrestricted log count, up to the cost of the two outside bits.

To prove this take $t=r/(64m)>0$. The character average of the right side of (1b) is the return probability of a sum with independent coefficients, each a difference of two independent Poisson variables of mean $t/2$. The law gives mass at least $e^{-t}$ to zero and at least $te^{-t}/2$ to one. It therefore contains a fair bit with mixture weight $t/2$. Condition on the selected fair bits' locations $J_{t/2}$ and on all the other coefficients. With $f(J)$ the Shannon entropy of the fair binary sum on $J$, the [binary support and peak comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives
$S(J)/96\le f(J)\le S(J)$ and bounds the conditional peak by $\exp(-f(J)/96)$.

For completeness put $F(q)=\mathbb E\exp(-f(J_q)/96)$ and $G(q)=\mathbb E f(J_q)$. Each marginal increment $\Delta_i f$ from inserting $i$ is between zero and $\ln 2$ and decreases with the set. Indeed the increment is the mutual information of the added bit with the sum and the other bits add independent noise. Differentiate $F$ by varying each site probability in turn. On the random set $D$ of sites other than $i$ the corresponding contribution to $-F'(q)$ is

~~~math
    \mathbb E\left[e^{-f(D)/96}(1-e^{-\Delta_i f(D)/96})\right]
           \ge \frac1{192}F(q)\mathbb E\Delta_i f(D).
~~~

The two factors are decreasing so their expectation of the product dominates the product of expectations, by conditioning on the independent coordinates one at a time. The first expectation is at least $F(q)$ by monotonicity. Thus $-F'/F\ge G'/192$. Integrating from zero and using concavity of $G$ by the decreasing increments gives

~~~math
     -\ln F(t/2)\ge G(t/2)/192\ge G(r/m)/(128\cdot192).
~~~

Now use $G(q)\ge\mathbb E S(J_q)/96$, $G(q)\le\mathbb E S(J_q)$ and $G(q)\ge qG(1)$. This proves (1d).

## A sample read in order

Use any list of $m$ positions $I\subseteq[0,n)$, set $M=m\sigma\to\infty$, and take a uniform $k$-subset $J$ of $I$ with $k/M\to\lambda\in(0,\infty)$. For its elements $i_1<\cdots<i_k$ put

~~~math
                        Z=\sum_{j=1}^k a_j x^{i_j}.
~~~

Each $a_j$ is a nonzero integer of magnitude at most a fixed $B$. It may depend on $j,i_j$ and the current state of a deterministic machine with a bounded number of states. The machine updates its state upon reading each selected site, using that site, the rank and the old state. The rules and initial state can vary with the input, and must be fixed before sampling $J$.

We prove

~~~math
                       H_\tau(Z)\ge M\Psi(c\lambda)-o(M).             \tag{4}
~~~

This also works for any fixed ordering of the available sites. The same proof works at a nontorsion algebraic unit with $\sigma$ its positive log measure tending to zero. The substantive issue in (4) is that deleting a point may change **all subsequent coefficients**.

### The two entropy estimates used below

Write $\mathsf H$ for Shannon entropy in nats. We recall two inputs and give the parameters of the comparison. Given $\epsilon>0$, on a further subsequence of every subsequence there is a fixed $L>0$ such that for every sufficiently small fixed $\delta>0$, put $v=e^{-L/\delta}$. On any set $D\subseteq I$ assign one allowed coefficient $a(i)$ per site. Independently at each site in $D$ offer a Poisson number of copies of $a(i)x^i$ with mean $\delta\sigma/v$. Reveal the counts $F$, accept each copy independently with probability $v$, and sum the accepted values to get $U$. The [independent probe bound (3)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) in dimension one gives

~~~math
                     \mathsf H(U\mid F)\ge\sigma |D|-\epsilon M-o(M).
                                                                         \tag{5}
~~~

It is uniform over $D$ and the assignments.

For the second input consider a block of $l=\theta M$ letters (position, coefficient), exchangeable given a prefix $A$. Assume $\theta$ stays bounded above and away from zero at fixed parameters. Suppose the next-letter conditional entropy drops by at most $\kappa$ from just before to just after the block in the exchangeable list. Let $V$ be the block sum and assume $\mathsf H(V\mid A)=O(M)$. Mark any letters with individual conditional probability at least $a/m$, choosing at most one at each position, using just $A$. Run the preceding experiment on them independently given $A$. Then the [comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) gives

~~~math
 \mathsf H(U\mid A,F)\le\mathsf H(V\mid A)+M\left[
       \kappa\theta+O\left(a^{-1}
          \left(\frac{\delta}{\theta}+L\sqrt\kappa\right)\right)+o(1)\right].
                                                                         \tag{6}
~~~

For clarity, the comparison randomly retains a binomial $(l,1/2)$ prefix of the block. Given $A$, its sum has entropy at most $\mathsf H(V\mid A)+\kappa l+\ln(l+1)$, since the conditional mutual information of the two parts for each cut is at most $\kappa l$. That bound follows from the chain rule against the product of the one-letter marginals. This supplies the $O(M)$ entropy estimate used in (7) of the comparison. The one-slot estimates there then bound the expected sum of the entropy gains of adding single $v$-coins over the marked letters by

~~~math
          O\left(\frac{mv}{a}
           \left(\frac1\theta+\ln(1/v)(\sqrt\kappa+O(l^{-1/2}))\right)\right).
~~~

Other independent coins can only decrease each gain by data processing. Multiplying by $\delta\sigma/v$ gives (6). These steps require no independence of the original labels, and apply to the prime group as well as the unit.

### The information lost by forgetting the ranks

For a law $\pi$ on the $k$-sets write $D_\pi$ for its relative entropy from the uniform law and $Z_\pi$ for the resulting output. By the [variational identity](../2026-12-24/shannon-entropy-on-critical-samples.md#variational-identities),

~~~math
                    H_\tau(Z)=\min_\pi \{\mathsf H(Z_\pi)+cD_\pi\}.
                                                                         \tag{7}
~~~

Indeed the least input divergence at a prescribed output law is its divergence from the original output law, by preserving the conditional laws on the fibers. Minimizing on the output gives the Rényi formula, or the negative log peak at $c=1$.

Only laws with both terms $O(M)$ matter since $\Psi\le1$. Compute the coefficients in the prescribed order, then uniformly permute the $k$ labeled sites. Write $W$ for the resulting exchangeable list, $W_0$ for its positions alone. The full position list determines the labels and

~~~math
 \mathsf H(W)=\mathsf H(W_0)
   =\ln\big(m(m-1)\cdots(m-k+1)\big)-D_\pi
   =k\ln m-D_\pi+o(M).
~~~

The last error is $O(k^2/m)$. The next-letter conditional entropies of $W$ decrease by exchangeability. Throughout the first half they are between $\ln m-O(1)$ and $\ln m+\ln(2B)$ by the last display and the alphabet size.

Fix $0<\zeta<1/2$. Choose a prefix $A$ of length $b$ and a following labeled block $D_0$ of length $l$ with $b+l\le\zeta k$, such that the next-letter entropy drops by at most $\kappa$ across this block and $l/M$ is bounded below at fixed $\zeta,\kappa$. Indeed partition the first $\lfloor\zeta k\rfloor$ steps into a fixed number of nearly equal intervals. Take more intervals than the bounded variation divided by $\kappa$. Let $C$ be the remaining list of **positions only**. Let $\nu$ be the conditional next-position law given $A$ and $V$ the sum of $D_0$.

Given $C$, the original sorted ranks of these suffix positions can be specified in at most $\binom{k}{b+l}$ ways. Once the ranks are known they form at most $b+l+1$ runs of consecutive ranks. Giving the state at the start of each run determines every coefficient in it. If there are $R$ states,

~~~math
 \mathsf H(V\mid A,C)\le
    \mathsf H(Z_\pi)+\ln\binom{k}{b+l}+(b+l+1)\ln R .
~~~

In fact we can subtract the contributions of the prefix and suffix from the total given this information. Hence the conditional mutual information between the labeled block and the unlabeled suffix is at least $\mathsf H(V\mid A)$ minus the right side.

The entropy of $(A,D_0,C)$ equals that of $W_0$. Bound the prefix entropy by $b\ln(2Bm)$, each block letter by $\mathbb E\mathsf H(\nu)+\ln(2B)$ given $A$, and each suffix position by $\mathbb E\mathsf H(\nu)$ given $A$. Since $\mathbb E\mathsf H(\nu)\ge\ln m-O(1)$, the chain rule, with and without the mutual information subtraction, gives

~~~math
 \begin{aligned}
  D_\pi &\ge k\big(\ln m-\mathbb E\mathsf H(\nu)\big)-E,
  \\ D_\pi+\mathsf H(Z_\pi)&\ge
       k\big(\ln m-\mathbb E\mathsf H(\nu)\big)+\mathsf H(V\mid A)-E,
  \\ E&=O(\zeta\ln(\mathrm e/\zeta)M)+o(M).
 \end{aligned}                                                         \tag{8}
~~~

In particular $\mathsf H(V\mid A)=O(M)$ as required in (6).

### Recovering the rate

Fix $0<\eta<1/2$. Mark the positions where $\nu(i)\ge\eta/m$. At each mark choose a most likely coefficient given that position and $A$. Its joint conditional mass with its position is at least $a/m$ for $a=\eta/(2B)$. Let $u$ be the marked fraction of all $m$ sites, so $u>0$. The conditional probability of the unmarked set is at most $\eta$. By grouping the entropy into these two sets,

~~~math
       \ln m-\mathsf H(\nu)\ge(1-\eta)\ln(1/u)-h_2(\eta),
~~~

where $h_2$ is binary entropy. By (5)–(6) one can achieve
$\mathsf H(V\mid A)\ge M\mathbb E u-3\epsilon M-o(M)$.
Choose $L$ first for $\epsilon$, then $\kappa$ small at fixed $a,L,\zeta$, then $\delta$ small compared with the resulting lower bound on $\theta$. The constants in the $O(M)$ bound for the block entropy are independent of these choices by (8).

Add $c-1$ times the first line of (8) to the second. On dividing by $M$ the main term is at least the minimum of $u+c(k/M)(1-\eta)\ln(1/u)$. The remaining losses are bounded by

~~~math
       3\epsilon+c(k/M)h_2(\eta)+O_c(\zeta\ln(\mathrm e/\zeta))+o(1).
~~~

Taking the input limit and then letting $\epsilon,\eta,\zeta$ tend to zero proves (4) by (7). The extraction is harmless since it applies on any proposed violating subsequence. Monotonicity of Rényi entropies gives the Shannon bound by taking $c$ large and fixed.

## Applying the estimate to changes

For a fixed first bit and prescribed number of changes, the last bit is fixed. The identity

~~~math
 (1-x)Y=b_0-b_{n-1}x^n+
                        \sum_{i=1}^{n-1}(b_i-b_{i-1})x^i              \tag{9}
~~~

has alternating nonzero coefficients at the change positions. Multiplication by $1-x$ is invertible. If nonchanges are rarer, complement the bits at odd indices. This switches changes and nonchanges. The original sum is a constant plus the transformed word evaluated at $-x$. In (9) applied to that word, absorb $(-1)^i$ into the coefficients and use $1+x\ne0$. The cutoff is still the one for $x$. This proves (2) at finite positive $\lambda$ by (4).

For independent changes we may use the same complementation to take $q\le1/2$. Write $m=n-1$. At finite positive $\lambda$, the number $K$ of changes is binomial with mean asymptotic to $\lambda M$. For $k/M\to w\ge0$ finite, use $\ln\binom mk=k\ln(m/k)+k+O(k^2/m+\ln(k+1))$ for $k\ge1$ and the empty set at $k=0$. This gives

~~~math
       -M^{-1}\ln\Pr(K=k)\longrightarrow
                 I_\lambda(w)=\lambda-w+w\ln(w/\lambda).
~~~

Use the continuous value at zero. For any fixed $c\ge1$, truncate at $K\le C M$ with $C$ large enough that the remaining mass is at most $e^{-2M}$ by the binomial tail bound. The $\ell^\tau$ norm of the output law is $\exp(-H_\tau(Y)/c)$. Apply the triangle inequality to the conditional laws, using the tail as one more term. The log number of terms is $o(M)$. Taking a convergent subsequence of the dominant $k/M$ and using the trivial conditional bound at $w=0$ gives

~~~math
 \begin{aligned}
   \liminf H_\tau(Y)/M
      &\ge \inf_{0\lt u\le1,\ w\ge0}
          \{u+cw\ln(1/u)+c I_\lambda(w)\}
      \\ &=\inf_{0\lt u\le1}\{u+c\lambda(1-u)\}=\min(1,c\lambda).
 \end{aligned}
~~~

Indeed the inner minimum is at $w=u\lambda$. This proves (3) in this range, including Shannon entropy by monotonicity.

### Many changes of both kinds

In the prescribed-count case (1b) applies with $y_i=x^i$. With independent changes each pair in either pairing is active independently with probability $s=2q(1-q)$. Thus the corresponding bound on $|\mathbb E\chi(Y)|$ is the product of $1-s+s|1+z_i|/2$ over the starts. Taking the geometric mean as in (1b) gives that bound with coefficient $s/8$ in place of $r/(64m)$. In either case with $\lambda=\infty$ the coefficient is at least $\sigma$ eventually.

The [critical moment estimate (1)](../2026-12-19/the-critical-fractional-moment-bound-inside-every-set-of-powers.md#the-estimate-in-a-prime-cycle) at order one for fair bits and retention $2\sigma$ gives

~~~math
       \mathbb E_\chi\prod_{i=1}^{n-2}
               (1-\sigma(1-\Re z_i))=\exp(-(n-2)\sigma+o(n\sigma)).
~~~

Indeed each retained bit contributes $(1+\Re z_i)/2$ to the Fourier formula for the collision probability. Replacing the product by the exponential of its linear term costs $O(n\sigma^2)$ in the logarithm. Fourier inversion now gives negative log peak at least $M-o(M)$ in both cases, proving (2) and (3) throughout the stated range.

## When the bounds are attained

Let $\beta$ be nontorsion algebraic units with $H=\ln M(\beta)\to0$ and degree $d$. Take $n$-bit primes with a reduction $x$ of $\beta$ and $d\ln(6n)=o(nH)$. Use $\sigma=H$ and $m=n-1$. The lower bound (4) works directly at the units. Equality of sums with bounded integer coefficients on $[0,n)$ is the same before and after reduction. A nonzero difference at the unit has nonzero integral norm of magnitude at most $(C n)^d e^{nH}<p$ for large inputs, by bounding each conjugate. This also excludes orders below $n$. For the many-change lower bound we may work on the character group of $\mathbb Z[\beta]$ with Haar probability, using the unit version of the same critical moment estimate.

Sums of bounded digits on the first $l$ positions have log support at most $lH+O_B(d\ln(6n))$. In each embedding $z$, the absolute value is bounded by $Bn\max(1,|z|)^l$. Cover the intervals or complex disks with boxes of diameter less than one, using one disk per conjugate pair. Two readings in the same boxes would have a difference of norm less than one. Thus $H_\tau(Y)\le M+o(M)$, also for Shannon entropy.

If $r/M\to\lambda\in(0,\infty)$, force all $r$ rarer decisions into the first $\lfloor um\rfloor$ positions, for $0<u\le1$ fixed. This costs probability $\exp(-(\lambda\ln(1/u)+o(1))M)$. The rest of the word is fixed since the number of decisions of each type is prescribed. Hence the conditional log support is at most $uM+o(M)$. For a law with mass $w$ on at most $D$ points, $H_\tau\le\ln D+c\ln(1/w)$ by Hölder. Optimizing in $u$ proves equality to $o(M)$ in (2). The same prefix argument attains (4) on a full interval of positions in natural order. For (3) the word with no rare decision already has probability $\exp(-(\lambda+o(1))M)$ at finite $\lambda$, giving the matching upper bound together with the full support estimate.

In particular these examples can use exactly the prime cutoff $\gamma=H$. To see this, take the reductions so long that also $d(\ln n)^2=o(n)$. Then $P=P_\beta$ is a candidate. Suppose a different minimal polynomial $Q$ of degree $D\le n/20$ and log measure $H_Q\le H$ were also a candidate. Their nonzero integral resultant would be divisible by $p$.

Here is a direct upper bound. For each root $z$ write $b_z=\max(1,|z|)$ and $a_z=z/b_z^2$. Put $s=e^{-1/n}$ and for a root list $A$ write

~~~math
          E(A)=\sum_{j\ge1}\frac{s^j}{j}
                    \left|\sum_{z\in A}a_z^j\right|^2 .
~~~

Since $`|1-s\bar a_z a_w|\ge\sqrt s\,|1-\bar a_z a_w|
\ge\sqrt s\,|z-w|/(b_z b_w)`$ by squaring, expansion of the logarithm gives

~~~math
 \begin{aligned}
 E(P)&\le d\ln(2n)+2dH+d^2/(2n),
 \\ \ln|\mathrm{Res}(P,Q)|
   &\le DH+dH_Q+dD/(2n)+\sqrt{E(P)E(Q)} .
 \end{aligned}
~~~

In the first line the diagonal terms cost at most $\ln(2n)$ each and the off-diagonal distances give the nonzero integral discriminant. The second line uses Cauchy–Schwarz on the cross terms. Using the first bound also for $Q$, the right side of the second line is $o(n)$, contradicting $p>2^{n-1}$. This proves the cutoff assertion.

Such reductions can be taken arbitrarily long at each fixed unit. Indeed evaluate its minimal polynomial at large multiples of all primes below any prescribed cutoff. The value has absolute value above one and is coprime to these primes by the unit constant term. The existence of units with $H\to0$ is conditional here, as in the [long prime reduction argument](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement).
