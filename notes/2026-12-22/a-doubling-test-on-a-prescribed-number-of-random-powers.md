# A doubling test on a prescribed number of random powers

Fix **any** even sample size $k=k(n)$ tending to infinity with $k=o(n)$. For example take $`k=2\lfloor\log_2 n\rfloor`$. Fix an integer $D\ge2$ and put $W=Dk$. At an odd $n$-bit prime $p$, take $x$ of order greater than $p^{1/3}$. Choose $T$ uniformly among the $k$-subsets of $`\{0,\ldots,W-1\}`$. For each $A\subseteq T$ form

~~~math
           Y_A=\#\left\{\sum_{i\in J}x^i\bmod p:J\subseteq A\right\}.
~~~

Compute just the following averages and differences on the sample,

~~~math
       y_j(T)=\binom kj^{-1}\sum_{A\subseteq T,\ |A|=j}Y_A,
       \qquad
       U_s(T)=\sum_{j=0}^s(-1)^{s-j}\binom sj y_j(T).
~~~

Let $E$ be the event that at least $k/20$ integers $s$ with $`4k/5\le s<s+1\le9k/10`$ satisfy

~~~math
                   \boxed{\displaystyle
                          |U_{s+1}(T)|\le2|U_s(T)|.}                 \tag{1}
~~~

Both sides can be zero. There is no need to know the number of sums of the whole list or to choose a sample size from that number.

## A finite cyclic problem

Put

~~~math
              A_D(n)=\min_{p,x}\Pr_T(E)^{1/k}
~~~

over the stated inputs. **Uniform exponential growth of ordinary binary sums is equivalent to**

~~~math
               \boxed{\displaystyle
           \limsup_{D\to\infty}\limsup_{n\to\infty} A_D(n)=1.}        \tag{2}
~~~

Here uniform growth means at least $\exp(cn)$ distinct sums on the first $n$ powers for some absolute $c>0$, for every sufficiently large $n$, every $n$-bit prime and every multiplier of order at least $n$. In (2) one may also use this larger set of multipliers.

In words, for each $\epsilon>0$ one needs arbitrarily large **fixed** $D$ for which at infinitely many bit lengths every permitted multiplier passes the comparison on at least an $e^{-\epsilon k}$ fraction of its samples. The test uses only one prescribed sample size at each bit length. If growth holds, even the two lower limits equal one. If it fails, (2) is strictly below one. The missing estimate is the lower bound in (2).

The sign comparison $`U_s(T)U_{s+1}(T)\ge0`$ can replace (1), with the same proof.

## From uniform growth to many passing samples

We first show that growth gives a dissociated set of at least $\rho W$ positions in $[0,W)$, for some fixed $\rho>0$ and all sufficiently large $n$ at fixed $D$. Here a set is dissociated if all its binary sums are different. Splitting the first $n$ powers into consecutive blocks of length at most $W$ gives

~~~math
            e^{cn}\le Y_{[0,W)}^{\lceil n/W\rceil}
~~~

because translating exponents preserves the equality partition of binary sums. Thus $`\ln Y_{[0,W)}\ge cW/2`$ once $W\le n$. The [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support) gives the desired dissociated set $I$, since $`Y_{[0,W)}\le\sum_{j=0}^{|I|}\binom Wj`$ for a largest one.

### Counting long signed relations

Fix $`0<\delta<1/2`$ and take a uniform $r$-set $V$ in the same interval, where $r=k+\lceil\delta k\rceil$. We claim that for all sufficiently large $D$ depending on $\rho,\delta$ the probability that $V$ supports a signed relation of size at least $\delta k$ tends to zero. A signed relation of size $t$ has coefficients in $`\{0,1,-1\}`$, exactly $t$ nonzero entries, and weighted sum zero.

Reverse the signs if necessary so at least $t/2$ entries are positive. Among the $2W-1$ translates $(I+u)\cap[0,W)$ for $`|u|<W`$, some translate contains at least $\rho t/4$ positive entries, by counting each positive entry $`|I|`$ times. Each translate is dissociated since $x$ is invertible. Delete from the description all positive entries in this translate. Given the translate and the remaining signed entries, the missing subset must sum to the negative of their sum. Dissociation determines it uniquely.

Consequently the number of signed relations of size $t$ is at most

~~~math
           4W\sum_{j\le (1-\rho/4)t}\binom Wj 2^j
                 \le 4W(t+1) C^t (W/t)^{(1-\rho/4)t}               \tag{3}
~~~

with an absolute $C$, by $\binom Wj\le(\mathrm e W/j)^j$ and $(t/j)^j\le e^{t/\mathrm e}$ for $1\le j\le t$. The probability of containing any particular support is at most $(r/W)^t$. For $\delta k\le t\le r$ the exponential factor after multiplication is bounded by

~~~math
          \left[C(r/t)(t/W)^{\rho/4}\right]^t
                     \le\left[(2C/\delta)(2/D)^{\rho/4}\right]^t .
~~~

The bracket is less than $1/2$ for sufficiently large fixed $D$. Summing over $t$ proves the claim.

### Removing all relations at once

In $V$ take a maximal collection of signed relations with pairwise disjoint supports. Their sum is one signed relation on the union if the collection is nonempty. Outside the exceptional event that union has size less than $\delta k$. Deleting it leaves a dissociated set by maximality. Thus with probability tending to one $V$ contains a dissociated $k$-set.

A uniform $k$-subset of $V$ is uniform in $[0,W)$, so

~~~math
              \Pr_T(T\text{ dissociated})\ge
                            (1-o(1))\binom rk^{-1}.
~~~

On such a sample $`y_j(T)=2^j`$ and $`U_s(T)=1`$ at every size. Both tests pass for all sufficiently large $k$. Since $\limsup k^{-1}\ln\binom rk\le\delta\ln(\mathrm e(1+\delta)/\delta)$, sending $\delta$ to zero proves the assertion about both lower limits.

## Choosing the rate before choosing the bit length

Suppose growth fails and (2) holds. Choose integers $`D_i\to\infty`$ so that at each fixed $`D_i`$ there are arbitrarily large $n$ with $`A_{D_i}(n)\ge e^{-1/i}`$. Discarding finitely many indices is harmless.

By the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) there are nontorsion units of arbitrarily small positive log Mahler measure. Take one $`\alpha_i`$ with log measure $`h_i<D_i^{-2}`$ and no quotient of distinct conjugates a root of unity. This last condition can be ensured [by multiplying conjugates in each torsion class](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums) without changing the log measure.

Let $`a_i`$ be a nearest integer to $`\ln2/(2D_i h_i)`$ and put $`\beta_i=\alpha_i^{a_i}`$. The conjugates remain distinct under powering. Hence with $`d_i=\deg\beta_i`$ and $`H_i=\ln M(\beta_i)`$,

~~~math
                     H_i=a_i h_i,\qquad
                     D_i H_i\longrightarrow(\ln2)/2.               \tag{4}
~~~

At fixed $i$ choose a qualifying $`n_i`$ sufficiently large that the following hold, with $`k=k(n_i)`$ and $`W=D_i k`$.

* We have $`W\le n_i`$, $k\ge i$ and $`d_i\ln(6W)\le k/i`$.
* There is an $`n_i`$-bit prime with a reduction $x$ of $`\beta_i`$ of order above $p^{1/3}$. This uses [the prime selection at every sufficiently large bit length](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence).

These choices are possible even if $k(n)$ tends to infinity very slowly. Every nonzero difference of two binary sums at $`\beta_i`$ on the first $W$ positions has absolute norm at most $`W^{d_i}e^{WH_i}<p`$ eventually, since $`k=o(n_i)`$ and (4) holds. All binary equalities are therefore preserved. With $m=k/2$ the [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives a deterministic $`b_i\ge0`$ with $`b_i=o(m)`$ and

~~~math
        \log_2 Y_{[0,W)}\le \frac{WH_i+d_i\ln(6W)}{\ln2}
                                                  \le m+b_i .       \tag{5}
~~~

This use of powers of a unit lets us prescribe $`D_i`$ and impose (4) **before** taking $`n_i`$ from the good bit lengths.

## Why passing would be exponentially rare

For a uniform $m$-set $A$ in $[0,W)$ put $`Z=\log_2 Y_A`$. We have $\mathbb E Z=m-o(m)$ by the [random subset law (1)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement), since $`WH_i\sim m\ln2`$, $`d_i\ln W=o(m)`$ and $`H_i\to0`$. For every fixed $\eta>0$ this implies

~~~math
                   \Pr\{Z\le(1-\eta)m\}\le e^{-c_\eta m}             \tag{6}
~~~

eventually. Exchanging one element changes $Z$ by at most one since both counts are between the count on the common part and twice that count. In sampling without replacement, couple the possible completions after different next choices by transposing those two positions. The conditional expectations differ by at most one. The exposure martingale has $m$ differences bounded by one, giving (6) by the bounded differences inequality.

Now draw $T$ of size $k=2m$ and choose $A$ uniformly among its $m$-subsets. For the transform on this fixed sample use

~~~math
           w_j=2^{-m-b_i}y_j(T),\qquad
           L_T=(m+b_i)\ln2-\ln y_m(T).
~~~

By (5), $`w_j\le\min(2^{j-m},1)`$ and $`w_m=e^{-L_T}`$. Apply the [general binomial transform estimate](alternating-differences-at-almost-every-sample-size.md#a-binomial-transform-with-a-change-of-slope) with $a=2$, $b=1$, $h=0$, $R=2$ and $I=[8/5,9/5]$. The sample has exactly $Rm$ positions, as allowed there. The constant multiplier in $`w_j`$ cancels from the [adjacent ratio bound (7)](alternating-differences-at-almost-every-sample-size.md#the-ratio-on-adjacent-sizes). With $\varepsilon=1/10$ that bound gives

~~~math
               -U_{s+1}(T)/U_s(T)\ge (9/4)e^{-1/10}>2
~~~

except on at most $`C(1+L_T)`$ pairs. Here $C$ is absolute and a zero denominator counts as an exception.

Consequently passing either test implies $`L_T\ge c m`$ eventually for some fixed $c>0$. Since $`b_i=o(m)`$, this forces $`y_m(T)\le2^{(1-2\eta)m}`$ for some fixed $\eta>0$. Conditional on such $T$, Markov's inequality gives $Z\le(1-\eta)m$ with probability at least $1-2^{-\eta m}$. Unconditionally $A$ is a uniform $m$-set in $[0,W)$. Thus by (6),

~~~math
           \Pr_T(E)\le \frac{e^{-c_\eta m}}{1-2^{-\eta m}},
~~~

contradicting $`\Pr_T(E)\ge e^{-k/i}`$ for large $i$. The proof for the sign version is identical. This proves the equivalence.
