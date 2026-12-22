# The multiplicities on an entire box of middle powers

Let $p$ be an odd prime of bit length $n$ and let $x$ have order at least $n$ in $`\mathbb F_p^\times`$. Put $`v_i=x^i`$ for $`0\le i<n`$ and

~~~math
       s=\frac1n\ln\#\left\{\sum_{i\lt n} b_i v_i:b_i\in\{0,1\}\right\}.
~~~

Write $`h_n`$ for the least positive log Mahler measure of a nontorsion algebraic unit of degree at most $n$. Fix $`0<q\le1/2`$. Retain each site independently with probability $2q$, obtaining a set $U$. Count subsets of the retained sites by their sum,

~~~math
         C_U(y)=\#\left\{J\subseteq U:\sum_{i\in J}v_i=y\right\}.
~~~

Draw the sum $Y$ of a uniform subset of $U$, so the probability of $y$ given $U$ is $`2^{-|U|}C_U(y)`$. At $q=1/2$ these are the original unmasked counts.

## A simultaneous lower bound

Choose $k\ge1$ sites $D$ in the middle half $[n/4,3n/4)$ before sampling. For $L\ge1$ let

~~~math
 B(D,L)=\left\{\sum_{i\in D} a_i v_i:
                         a_i\in\mathbb Z,\ |a_i|\le L\right\},\qquad
 Z=1-\min_{b\in B(D,L)}\frac{C_U(Y+b)}{C_U(Y)}.
~~~

Fix any $`\lambda<\tfrac12\ln(1/(1-q))`$ with $\lambda>0$. For sufficiently small $s$, uniformly in $p,x,D,L$,

~~~math
    \boxed{\displaystyle
           \mathbb E Z^2\ll_{q,\lambda}
              k^2 L^2 \big(s-h_n+e^{-\lambda/s}\big).}                \tag{1}
~~~

The cost is quadratic in $kL$ even though we demand a lower bound on all $(2\lfloor L\rfloor+1)^k$ multiplicities at the same center. Distinctness of the translations is unnecessary. There is also a version for the Euclidean ball of coefficient vectors of radius $R$, with $kR^2$ in place of $k^2L^2$.

For example, for the full counts, if the probability of a drop by half anywhere on the box is at least $\eta$, then

~~~math
              s\ \ge\ h_n+\frac{c_\lambda\eta}{k^2L^2}
                                     -e^{-\lambda/s},
                  \qquad 0<\lambda<(\ln2)/2 .                       \tag{2}
~~~

This gives a positive rate when $k,L$ are bounded and $\eta$ stays positive. We have no uniform proof of such a drop. Below we also obtain a bound without $`h_n`$ for long reductions, and a statement about realizing patterns after deletions.

## A bound using only the given multiplier

Write $`S_m`$ for the natural log of the number of ordinary sums on $m$ positions at the same prime and multiplier, including lengths beyond the bit length of the prime. Then in (1) one may replace $`s-h_n`$ by
$`Q_n/n=(2S_n-S_{2n})/n`$. This form needs just two ordinary support counts. It works also for $n$ **at most** the bit length, with order at least $n$, for all sufficiently small $`s=S_n/n`$.

Consequently for a fixed pair the positive parts of

~~~math
 \frac{\mathbb E Z^2}{k^2 L^2}-C_{q,\lambda}e^{-\lambda/s}
~~~

sum to $`O_{q,\lambda}(s_{\rm start})`$ over consecutive doublings from any sufficiently small starting rate $`s_{\rm start}`$ through the bit length. The lists and radii may change arbitrarily at every doubling. Indeed $`Q_n/n=2(S_n/n-S_{2n}/(2n))`$, so the costs telescope.

## An intersection on each fiber

Here is the combinatorial step. Split the retained sites into two colors independently, each with probability $1/2$. Equivalently the two colors and the omitted class have probabilities $q,q,1-2q$ at each site. Given the coloring let $P,Q$ be the laws of the two partial sums of fair bits and $`\mu=P*Q`$. Thus $`\mu(y)=2^{-|U|}C_U(y)`$.

For each $y$ form a set with counting measure on the first coordinate and Lebesgue measure on the other two,

~~~math
 \Omega_y=\{(z,u,w): z\in\mathbb F_p,
                          0\le u\lt P(z),\ 0\le w\lt Q(y-z)\}.
~~~

Its measure is $\mu(y)$. Translate in the first coordinate only. For $\mu(y)>0$ put

~~~math
   d_y(b)=1-\frac{|\Omega_y\cap(\Omega_y+b)|}{\mu(y)} .
~~~

This is half the normalized measure of the symmetric difference. In particular $`d_y`$ is symmetric and subadditive. The intersection has measure

~~~math
      \sum_z\min(P(z),P(z+b))\min(Q(y-z),Q(y-z-b)).
~~~

Taking the two cross products bounds this by both $\mu(y+b)$ and $\mu(y-b)$. Hence for **every** integer vector $a$,

~~~math
   1-\frac{\mu(y+\sum_i a_i v_i)}{\mu(y)}
                 \le \sum_i |a_i|d_y(v_i).                           \tag{3}
~~~

This avoids adding up the failure probabilities of the requested translations.

Define the squared distance $`\mathcal D_b(P)=\sum_z(\sqrt{P(z)}-\sqrt{P(z+b)})^2`$. We have

~~~math
       \sum_y\mu(y)d_y(b)^2
                   \le8(\mathcal D_b(P)+\mathcal D_b(Q)).            \tag{4}
~~~

Indeed use the conditional weights $P(z)Q(y-z)/\mu(y)$ on the pairs with positive mass. By the intersection formula $`d_y(b)`$ is at most the mean of

~~~math
          (1-P(z+b)/P(z))_+ +(1-Q(y-z-b)/Q(y-z))_+ .
~~~

Apply Jensen, $`(1-t)_+\le2|1-\sqrt t|`$ for $t\ge0$, then sum first over the other coordinate. This gives (4), using symmetry in $b$.

## The entropy estimate for one direction

We first work at a nontorsion algebraic unit $\beta$ of degree $d$ with small $H=\ln M(\beta)$. The powers are elements of $\mathbb Z[\beta]$. Take $m=\lfloor n/4\rfloor$ and let $`F_m(t)`$ be the expected entropy in nats of the binary sum on a random mask of density $t$ on $m$ consecutive positions, with mask known.

For every fixed $`0<t\le1/2`$,

~~~math
   \frac{F_m(t)}m\ge H-O_t\left(\sqrt H
                             \exp\left(-\frac{\ln(1/(1-t))}{2H}\right)\right).
                                                                         \tag{5}
~~~

We give the details to retain the exponential scale. In turns $`|z|\le1/2`$,

~~~math
  1-t\sin^2(\pi z)\le e^{-c_t z^2},\qquad c_t=4\ln(1/(1-t)).
~~~

For $`0<u<\pi/2`$ consider the ratio $-\ln(1-t\sin^2 u)/u^2$. The ratio of the derivatives of numerator and denominator is $t\sin u\cos u/(u(1-t\sin^2 u))$. It decreases since $\sin u/u$ decreases and $\cos u/(1-t\sin^2u)$ has derivative with sign $2t-1-t\sin^2u\le0$. The original ratio, a weighted average of that derivative ratio from zero, therefore has its minimum at $\pi/2$.

The expected collision probability is the integral over characters of the product of the left sides, with $z$ the phase in turns at each power. The [truncated Gaussian estimate (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) bounds the integral above by $`\exp(-m\Phi_{c_t}(H))`$. Indeed the first $d$ columns in order raise rank and the later half-log determinant increments are at least $H$ by orthogonalizing the coefficient shifts of the minimal polynomial and using Jensen on each monic residual. With $`J(a)=\int_{-1/2}^{1/2}e^{-az^2}dz`$ and $`a=c_t/(e^{2H}-1)`$ the charge is $`\Phi_{c_t}(H)=\ln(J(a)/J(a+c_t))`$. Replacing the integrals by full Gaussian integrals gives $H$, and the relative tail at $a$ is $O(e^{-a/4}/\sqrt a)$. This proves (5) by the collision lower bound on entropy and Jensen.

Write $`H_n^*`$ for the entropy of the unmasked length-$`n`$ sum at $\beta$. For $i$ in the indicated middle half let $`P^*`$ be the law of the fair sum on the sites of one color among all $n$. Then

~~~math
   \mathbb E_{\rm colors}\mathcal D_{\beta^i}(P^*)
        \ll_{q,\lambda}
           H_n^*/n-H+O_{q,\lambda}(e^{-\lambda/H}).                   \tag{6}
~~~

To prove this, let $`J_{l,j}(q)`$ be the expected information about a fair bit added at site $j$ of a length-$`l`$ word in the sum with independent fair bits on a density-$`q`$ mask of all other sites, given the mask. Differentiation in the inclusion probabilities gives $`F_m'(q)=\sum_{j<m}J_{m,j}(q)`$. This is nonincreasing since adding noise reduces information. Every offset $`0\le j<m`$ can be placed at $i$ by fitting a shorter interval in the original one. Adding back the outside masked summands gives $`J_{n,i}(q)\le J_{m,j}(q)`$ by rescaling. This is the [central position argument](the-threshold-for-a-prescribed-central-bit-and-its-square.md#from-masked-entropy-to-a-derivative).

For a fair bit with two output laws $`P_0,P_1`$, their squared distance between square roots is at most four times its mutual information with the output. Indeed under the mixture its posterior sign mean $z$ contributes $2(1-\sqrt{1-z^2})\le2z^2$ to that distance and at least $z^2/2$ to information. Adding independent noise decreases the distance by Cauchy–Schwarz. We may thus omit site $i$ from the mask in $`P^*`$ for an upper bound. Choose fixed $`0<t<q`$ so close to $q$ that $\ln(1/(1-t))/2>\lambda$. Then

~~~math
   \mathbb E_{\rm colors}\mathcal D_{\beta^i}(P^*)
        \le4 J_{n,i}(q)\le \frac{4F_m'(q)}m
                  \le4\frac{F_m(1)-F_m(t)}{m(q-t)} .
~~~

The increments of $`F_l(1)`$ in length are nonincreasing, as they measure the information about the first bit. Their limit is at least the right side of (5) at $t$, by adding omitted bits independently and taking the average over length. Consequently
$`F_m(1)-F_m(t)\le H_n^*-nH+O_{q,\lambda}(n e^{-\lambda/H})`$, proving (6).

## Returning to the original prime

Apply the [weighted lift (1)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with its parameter $\lceil(\ln2)/s\rceil-1$. It supplies $\beta$ of degree at most $n$ reducing to $x$ with

~~~math
    h_n\le H\le s,\qquad H_n^*/n\le s+O(\exp(-c\ln(1/s)/s)).
~~~

Indeed $H$ is bounded above by the log measure of the full gcd there and the log support error bounds the entropy cost. Squared distance between square roots decreases under reduction, again by Cauchy–Schwarz. Thus for both colors the expected distance in (4) is $`O_{q,\lambda}(s-h_n+e^{-\lambda/s})`$. Applying Cauchy–Schwarz to (3) gives

~~~math
                    Z^2\le kL^2\sum_{i\in D} d_Y(v_i)^2.
~~~

Averaging proves (1), and gives the variant for the Euclidean ball by replacing $kL^2$ with $R^2$. This argument never needs to lift the large requested digit vectors.

### Keeping the whole polynomial

To prove the bound in terms of $`Q_n`$, let $G$ be the monic gcd of the greatest-rank minimizing relations at threshold $\ln\sqrt2$, as in the [comparison at the original prime](the-adjacent-drops-of-ordinary-subset-sums-at-one-prime.md#the-triple-sum-at-the-original-prime). Put $f=\deg G$, $`H_G=\ln M(G)`$ and $`X=S_n-nH_G`$. We have

~~~math
              0\lt H_G\le s,\qquad f+E_G(n)\ll X\ll Q_n .
~~~

Here $`E_G(n)`$ is the log volume of the first $n$ coefficient shifts of $G$ minus $`nH_G`$. Indeed the comparison at that link gives $`X\ll Q_n`$ and the same gcd at the lifted unit, with native excess asymptotic to $X$. Apply [estimate (3) for this gcd](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) there. Also $G(x)=0$ modulo $p$ since it has a root reducing to $x$.

Now read the powers **as remainders modulo $G$** in the additive group of the free order $\mathbb Z[T]/(G)$. In (5) and (6) use $`H_G`$ in place of $H$. The arguments apply verbatim because multiplication by $T$ is unimodular, and orthogonalization again gives real monic multiples of $G$, even when it has repeated factors. For the full word the entropy of the remainder is at most

~~~math
                      nH_G+O(f+E_G(n)).
~~~

This follows from [the remainder count (8)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space), monotonicity of $`E_G`$ and $\ln(1+y)\le y$. Evaluation at $x$ factors through these remainders. Applying (6) and then (3) and (4) proves the claimed replacement. Since $G$ has a nontorsion root of degree at most $n$, this proof also gives (1) for the shorter lengths with $`h_n`$ as defined above.

## Long words and prescribed deletions in a random set

At any nontorsion unit $\beta$ of degree $d$ and small $H$, or at **any reduction** of that unit, we obtain

~~~math
 \boxed{\displaystyle
       \mathbb E Z^2\ll_{q,\lambda} k^2L^2
           \left(\frac{d\ln(5n)}n+e^{-\lambda/H}\right).}             \tag{7}
~~~

Simply use $`H_n^*\le nH+d\ln(5n)`$ in (6). For this [norm packing estimate](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#one-length-and-one-rank-per-degree), at a conjugate $z$ partition each real coordinate into intervals of length $1/2$ out to modulus $`n\max(1,|z|)^n`$. There are at most $`5n\max(1,|z|)^n`$ choices per real coordinate. The two real coordinates of a complex embedding give diameter below one, so two different values in one cell would have difference of absolute norm below one. At $q=1/2$, if $d\ln(5n)/n\le e^{-(\ln2)/(2H)}$, **every shift in the box** has at least $`(1-o(1))C_U(Y)`$ representations with probability tending to one for

~~~math
                 kL\le\exp(a/H),\qquad a<(\ln2)/4 ,
~~~

as $H\to0$. This growth is compatible with many coincidences of shifts. On $k\le d$ consecutive powers all the shifts are distinct at the unit, by the definition of degree. They remain distinct at reductions if $`d\ln(2kL)+nH<\ln p`$, by taking the nonzero norm of each difference.

For $`q<1/2`$ the omitted positions allow the following stronger conclusion. Fix $D$ as before, set $S=D\setminus U$ and take a fair word on all sites. Reveal the full sum and every bit outside $U\cup S$, along with the mask. Write $`p_\epsilon`$ for the posterior probability of pattern $\epsilon$ on $S$. Then

~~~math
            \mathbb E\left(1-2^{|S|}\min_\epsilon p_\epsilon\right)
                        \le \mathbb E Z \le\sqrt{\mathbb E Z^2}        \tag{8}
~~~

using $L=1$. Conditional on the revealed data, the pattern probabilities are proportional to $`C_U`$ at the required completions. For the actual pattern $\epsilon$, every alternative completion differs in sum from the original by a vector in $B(D,1)$. Hence $`1-\min p/p_\epsilon\le Z`$. Averaging over the actual pattern gives the first inequality, with value one on the left if any pattern is absent.

In particular if $d\ln(5n)/n\le e^{-\lambda/H}$ then $k\le e^{a/H}$ is allowed in (8) for any positive $`a<\lambda/2`$. For growing $k$ we have $`|S|=(1-2q+o(1))k`$ in probability. All patterns on these sites admit completions with probability tending to one, with all positions outside $U\cup S$ held fixed. The set $D$ was arbitrary in advance, but the subset $S$ is random. Compare the [arbitrary prescribed deletion result](deletions-and-disjoint-windows.md#two-estimates-for-an-arbitrary-set-of-sites), which allows both endpoints.

## Summing the loss at the original prime width

There is a stronger conclusion for the original minima, without taking a longer word at a fixed unit. At each $j$ use $n=2^j$ and take **any** minimizing pair among $n$-bit primes and multipliers of order at least $n$. Write $`s_j`$ for its rate $s$ and $`T_j=\ln(1/s_j)`$. Suppose uniform exponential growth fails. Then $`s_j\to0`$ by the [original width comparison](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices). Fix $q,\lambda$ as in (1) and take

~~~math
             R_j=\sup\frac{\mathbb E Z^2}{k^2L^2},
~~~

over all these minimizers and every admissible choice of $D,L$. There is a set $\mathcal E$ with $`\sum_{j\in\mathcal E}1/j<\infty`$ such that, with $C$ depending only on $q,\lambda$,

~~~math
  \boxed{\displaystyle
    \sum_{\substack{j\ge J\\j\notin\mathcal E}}
          (R_j-C e^{-\lambda/s_j})_+\ll_{q,\lambda}
                                \sup_{i\ge J}s_i .}                  \tag{9}
~~~

To prove this let $`\sigma_j`$ be the minimum rate at the same length over nontorsion units. It is nonincreasing by concatenation. Outside an exceptional set with finite sum of reciprocals, $`s_j=\sigma_j`$ with **all the same labeled partitions**, by [Theorem 1 on the original prime width](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments).

Take these exceptions and a finite initial segment for $\mathcal E$. At a remaining index pick a unit $\beta$ giving the same labeled partition. Its own full minimizing gcd $G$ is divisible by the minimal polynomial of $\beta$. Apply the [two-block theorem (1) and (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) to this native reading. With $`H_G=\ln M(G)`$ and $f=\deg G$, the estimate gives

~~~math
 f+E_G(n)\ll n(s_j-H_G)\ll 2n s_j-\ln|\{\text{binary sums at }\beta
                             \text{ of length }2n\}|
                  \le 2n(\sigma_j-\sigma_{j+1}).
~~~

Use (6) on the remainders modulo $G$ as above and then evaluate at $\beta$. Even if equality of partitions is all we know, the upper bound before (6) using a mask **omitting** $i$ transfers exactly. The observation for $`J_{n,i}`$ uses only ordinary binary sums on subsets of the original positions. We can add the site back at the prime afterwards. Now (3) and (4) give

~~~math
             R_j\ll_{q,\lambda}
                     \sigma_j-\sigma_{j+1}+e^{-\lambda/s_j}.          \tag{10}
~~~

This proves (9) by telescoping, since $`\sigma_J\le\sup_{i\ge J}s_i`$ when $J$ is regular. For exceptional $J$ start instead at the first regular index at least $J$.

### A growing range outside a set of density zero

In particular, under the same failure assumption, uniformly over the original minimizing pairs and choices of middle sites,

~~~math
       kL\le s_j^{-2/3}
               \quad\Longrightarrow\quad \mathbb E Z^2=o(1)           \tag{11}
~~~

outside a set of $j$ of natural density zero. One may even replace the right side of the size restriction by $`\omega(T_j)s_j^{-2/3}\sqrt{T_j}`$ for any positive $\omega(t)\to0$.

Indeed the exponential term in (10) permits either range. Group the regular indices by $`a\le T_j<a+1`$, with $a$ an integer. On each group the sum of $`\sigma_j-\sigma_{j+1}`$ is at most $e^{-a}$. Thus the sum over the group of the upper bounds for $\mathbb E Z^2$ from the first term of (10), using the enlarged range, is $o(a e^{a/3})$ as $a\to\infty$. The [degree lower bound (3)](the-second-term-in-the-fourth-root-bound.md) gives $`s_j\ge h_n\gg(\ln j/j)^3`$ for all large $j$. Hence groups reached through $J$ satisfy $a e^{a/3}\ll J$. Summing the geometric bounds up to the last such group gives $o(J)$. The excluded indices have density zero as well. This proves convergence of the worst expectations to zero in Cesàro mean. To obtain (11), on each index block $[2^l,2^{l+1})$ discard the terms above the square root of the block mean. Their relative number tends to zero.

For instance, use the full word, take $`k=\lfloor s_j^{-2/3}\rfloor`$ and $L=1$. On these indices the count at a random sum cannot drop by a fixed fraction anywhere on the chosen signed box, except with probability tending to zero. If $`q<1/2`$, (8) instead gives nearly uniform lower probabilities on every pattern for the randomly omitted part of any such prescribed list. The error in (11) is uniform for lists chosen before sampling. It does not assert that a single observed sum works for all possible lists.
