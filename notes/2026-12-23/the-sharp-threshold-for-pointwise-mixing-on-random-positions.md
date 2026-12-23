# The sharp threshold for pointwise mixing on random positions

## Every residue at the counting threshold

Write $`N=\lceil\log_2 p\rceil`$, $P=\ln p$, and $`[n]=\{0,\ldots,n-1\}`$. At a prime $p$ and a multiplier $x$ of order at least $N$, let $`\mu_J`$ be the law of $`\sum_{i\in J} B_i x^i`$ with independent fair bits. Put

~~~math
           s=\frac1N\ln |\mathrm{supp}\,\mu_{[N]}| .
~~~

**Theorem.** If uniform exponential growth fails, there are arbitrarily large bit lengths $N$ with $2^{(1-o(1))N}$ primes admitting such multipliers with $s\to0$. Fix $`0<a,b<1/2`$. Choose a uniform random $k$-subset $J$ of $[n]$, where

~~~math
                  n=\lceil(1+a)P/s\rceil,\qquad
                  k=\lceil(1+b)N\rceil .
~~~

There are $c,\rho>0$ depending only on $a,b$ such that with probability at least $1-p^{-c}$, simultaneously at every $y$ and for every $D\subseteq J$ of size at most $\rho N$,

~~~math
          \boxed{\displaystyle p\mu_{J\setminus D}(y)\ge 1-p^{-c}.}       \tag{1}
~~~

On the same event we also have

~~~math
          \boxed{\displaystyle p\mu_{J\setminus D}(y)\le 1+p^{-c}.}       \tag{2}
~~~

Thus for every fixed width factor $1+a$ in this range, both covering the entire cycle and pointwise mixing have sharp leading constant one in the number of bits. Fewer than $`\log_2 p`$ bits cannot cover. In particular $a=b$ gives the same sampling parameters as the earlier mean-square result.

The [mean-square argument](the-sharp-number-of-random-positions-for-mixing-in-the-prime-cycle.md#two-ways-of-choosing-the-same-number-of-bits) obtained two-sided pointwise mixing with just over $2N$ positions by pairing independent sums. Here we start with a single sum close to uniform in mean square. A few more blocks of bits suffice to make an exceptional set small **at every translate**. The randomness of the positions in each block plays a separate role from the random bits at those positions.

## A common width and a packing bound

Use the [units and reductions of the mean-square argument](the-sharp-number-of-random-positions-for-mixing-in-the-prime-cycle.md#a-calculation-before-reduction). Write $Q=N\ln 2$. The unit $\alpha$ has degree $d$, $H=\ln M(\alpha)\to0$, $d\ln(N/H)=o(Q)$, and $s\sim H$ at every reducing root of the indicated primes. First take a common width and scale

~~~math
            w=\lceil(1+t)Q/H\rceil,\qquad M=wH,\qquad 0\lt t<1/2.
~~~

Here and below statements with fixed positive parameters hold for sufficiently large $N$.

We use a packing observation for all readings $f(\alpha)$ on $[w]$ with integer coefficients of total absolute value $O(N)$. The number of distinct readings is at most $\exp(M+o(P))$. In **each** given residue after reduction it is at most

~~~math
                             \exp(M-P+o(P)).                       \tag{3}
~~~

Indeed the embedding box has radii $`C N\max(1,|\sigma\alpha|)^w`$ at embeddings $\sigma$. Normalize by these radii, using real and imaginary coordinates at each complex pair. Two distinct readings in one residue have difference with absolute norm at least $p$, since multiplication by that difference on $\mathbb Z[\alpha]$ lands in the reduction kernel of index $p$. The normalized points have maximum coordinate distance at least $\exp((P-M)/d)/(2 C N)$ by taking products. Counting small cubes in the normalized box proves (3) with log error $O(d\ln(2N))$. Use the norm bound one for the unrestricted count.

## Preserving the entropy of offered bits after reduction

Put $\sigma=Q/w$. At every site independently offer a Poisson number of copies of its power, of mean $\sigma/h(q)$, where $`0<q<1`$ is fixed and $h$ denotes binary entropy in nats. Reveal the counts $F$. On every offered copy independently toss a coin of mean $q$ and include the power if it is one. Let $`Y_\alpha`$ and $`Y_x`$ be the resulting sums before and after reduction. We will select the primes to have

~~~math
                         \mathsf H(Y_x\mid F)=Q-o(Q) .                 \tag{4}
~~~

Here $\mathsf H$ is Shannon entropy in nats. This conclusion will hold at each reducing root and for every fixed $q$ along one sequence.

The total number $K$ of offers is Poisson of mean $Q/h(q)$, and conditional on $K$ the positions are independent uniform draws on $[w]$. Revealing them in order gives the same conditional entropy as revealing their counts, since the coins are independent and identically distributed. By the [fixed alphabet sampling theorem (1)](../2026-12-22/entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem) at $\alpha$ with rate $H$ and digits $0,1$ of probabilities $1-q,q$,

~~~math
                       \mathsf H(Y_\alpha\mid F)=Q-o(Q).
~~~

Indeed the theorem gives a lower bound $\min(Kh(q),M)-o(Q)$ in expectation for every sequence with $K\sim Q/h(q)$, hence uniformly on $`|K-Q/h(q)|\le Q^{2/3}`$. The entropy of the full coin word $C$ given $F$ is exactly $Q$. It follows that $`\mathsf H(C\mid F,Y_\alpha)=o(Q)`$. For the realized coin word, the negative logarithm of its probability given $F$ is $Q+o(Q)$ in probability, by concentration of the two coin counts. The negative logarithm of its probability given both $F$ and $`Y_\alpha`$ is $o(Q)$ in probability by Markov. Their difference is the negative log probability of the realized sum given $F$.

Fix a small $\delta>0$. For each $F$ discard all outcomes if $K>2Q/h(q)$, and discard atoms of the conditional sum law with probability greater than $e^{-(1-\delta)Q}$. The remaining subprobability law $`\lambda_F`$ has expected mass $1-o(1)$, independently of the prime. Let $`C_\alpha(F)`$ be the sum of its squared masses and $`C_x(F)`$ the corresponding sum after reduction. We have

~~~math
          C_\alpha(F)\le e^{-(1-\delta)Q},\qquad
              \sum_p\max_{x}\big(C_x(F)-C_\alpha(F)\big)\le1 .
~~~

Here the primes are the candidate $N$-bit primes and the maximum runs over reducing roots. Two distinct retained readings have difference of log absolute norm at most $`M+d\ln(4Q/h(q))<2(Q-\ln2)`$. Thus they can coincide at some root for at most one candidate prime. This proves the inequality by the same pair count as [the prime averaging bound (6)](the-sharp-number-of-random-positions-for-mixing-in-the-prime-cycle.md#from-the-collision-count-to-mixing).

Averaging in $F$ rules out at most $e^{(1-\delta)Q}$ primes to obtain $`\mathbb E C_x(F)\le2e^{-(1-\delta)Q}`$ at every root. In particular with probability $1-o(1)$ over $F$ the remaining mass is $1-o(1)$ and $`C_x(F)\le e^{-(1-2\delta)Q}`$. On these counts the normalized retained law has entropy at least $(1-2\delta)Q-o(Q)$ by the collision bound. Entropy of the original conditional law is at least this entropy times the remaining mass, by concavity. Letting $\delta$ decrease proves (4) by imposing these prime exclusions for a slowly growing list of rational tolerances and rational biases. It suffices to take rational biases arbitrarily close to any fixed $q$, since on compact subintervals of $(0,1)$ changing $q$ to $q'$ changes conditional entropy by at most

~~~math
                      O\big(Q(h(|q-q'|)+|q-q'|)\big).
~~~

To see this, couple by using the common Poisson intensity first, adding independent excess offers on the side of larger intensity. Conditioning on the two lists and their common part costs nothing for each sum given its own counts. Couple corresponding coins by the same uniform random number. On common offers the coin difference has one prescribed possible nonzero value, occurring with probability $`|q-q'|`$. The expected excess count is $`O(Q|q-q'|)`$. The entropy of the difference of the two sums given the lists bounds the change in either direction.

## A bound on the largest atom at the prime

For any $A\subseteq[w]$, the sum on the complementary sites has entropy given $F$ at most the expected entropy of all its coins, exactly $`\sigma(w-|A|)`$. By subadditivity, (4) therefore gives

~~~math
        \mathsf H\left(\sum_{i\in A}x^i\sum_{j=1}^{F_i}C_{ij}
                                    \ \middle|\ F\right)
                      \ge \sigma |A|-o(Q) .
~~~

This is uniform over **every** deterministic subset at the selected prime, with no union bound. It persists at every larger offer intensity by splitting the counts independently and conditioning on the split. In particular, for fixed $\delta>0$ and $q=e^{-1/\delta}$ we can take intensity $\delta\sigma/q$ because $h(q)\ge q/\delta$.

We detail why this suffices to use the [largest fiber estimate (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) on this longer interval. The length here exceeds the bit length, and reduction need not preserve binary equalities. The argument there applies with its $m=w$, its scale $m\sigma=Q$, and the powers taken directly in the prime cycle, by the following replacements.

* The estimate just proved supplies the scalar Poisson input in the [change of directions](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) with scalar constant $`L_0=1`$. The change of basis for a fixed finite set of integer directions uses only invertibility of a fixed nonzero integer at all sufficiently large primes. The Poisson splitting comparison then gives (3) there for any prescribed direction sets at the sites.
* In [the entropy calculation on one fiber](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber), the letters take values in a fixed power of the prime cycle. The argument uses the vector bound just described, $Q\to\infty$, $Q=o(w)$ and the additive group identities. In the independent probe comparison the entropy of a block sum or a partial sum in $j$ coordinates is at most $`jP=O_j(Q)`$ by cardinality alone. The count of binary tuples at a given rational rank is unchanged.
* Thus for a uniform $`k_0`$-subset $I$ with $`k_0=\lceil(1+u)N\rceil`$, $u>0$ fixed, the [moment estimate (1)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) gives, for fixed $`s_0>0`$,
  ~~~math
    \ln\mathbb E\big(2^{k_0}\|\mu_I\|_\infty\big)^{s_0}
       \le \max_{0\le z\le1}
            \{k_0\ln(1+(2^{s_0}-1)z)-s_0 Qz\}+o(Q).
  ~~~
  For small enough fixed $`s_0`$ the derivative in $z$ at one is positive since $`k_0\ln2\sim(1+u)Q`$. Concavity gives the maximum at one.
It follows by Markov that for any fixed $\eta>0$, with exceptional probability at most $`p^{-\Omega_\eta(1)}`$,

~~~math
                          p\|\mu_I\|_\infty\le p^\eta .               \tag{5}
~~~

In particular $`R(I)=p\sum_y(\mu_I(y)-1/p)^2\le p^\eta`$ on the same event. Extend $I$ in a uniform random ordering to $I'$ of size $\lceil(1+v)N\rceil$, $`u<v<1/2`$. By the [single-site estimate (4)](the-sharp-number-of-random-positions-for-mixing-in-the-prime-cycle.md#a-gap-for-the-average-over-individual-positions), excluding at most $`\exp((1-c_t)Q)`$ further primes for some $`c_t>0`$, the average of $\sin^2(\pi\xi x^i/p)$ over the remaining positions is at least $t/32$ for every $\xi\ne0$, since only $O(N)=o(w)$ positions have been used. Parseval gives a factor at most $1-t/32$ in conditional expectation for $R$ at each further draw. Taking an initial fixed $\eta$ sufficiently small depending on $t,u,v$, iterating and applying Markov gives $R(I')\le p^{-r}$ except with probability $p^{-r}$ for some fixed $r>0$. The bound (5) passes by convolution to $I'$ and can separately be applied at a still smaller tolerance chosen after $r$.

## A short random shift with small atoms after discarding a rare event

Fix $\lambda>0$, let $m=\lceil\lambda N\rceil$, and take independent uniform positions $`J_1,\ldots,J_m`$ on $[w]$ **with replacement**. At each draw take two independent fair bits $`B_j^0,B_j^1`$, independently across draws and of the positions. For every fixed $\tau>0$, the law of

~~~math
                 G=\sum_{j=1}^m(B_j^1-B_j^0)x^{J_j}
~~~

is a sum of two nonnegative measures $\nu$ and $\nu'$ such that

~~~math
                   \|\nu\|_\infty\le p^{-1+\tau},\qquad
                   \|\nu'\|_1\le p^{-\gamma}                         \tag{6}
~~~

for some fixed $\gamma>0$. The statement averages over the positions. A fixed list of $m$ positions need not support nearly this many sums.

Except with probability $\exp(-\Omega(m))$, at least $l=\lfloor m/8\rfloor$ coefficients are $+1$. Condition on the coefficients and keep the first $l$ such positions for the proof. The other terms are independent additions, so it suffices to prove (6) for these $l$ positive terms.

Choose an integer $T$ fixed and large enough that $l\ln T>M$ with a fixed proportional margin. Represent each of the $l$ positions as $`A_j+U_j`$ modulo $w$, with independent uniforms $`A_j`$ on $[w]$ and $`U_j`$ on $[T]$. Given $A$, the entropy before reduction of the sum with **unwrapped** indices is at least $M-\delta P$ except with probability $`\exp(-\Omega_\delta(P))`$, for any fixed $\delta>0$, by the [fixed alphabet sampling theorem (1)](../2026-12-22/entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem). Indeed the alphabet is $1,\alpha,\ldots,\alpha^{T-1}$, all distinct, the sampling width is $w$ and the rate is $H$. With the same type of exceptional probability fewer than $\delta P/\ln T$ of the bases $`A_j`$ lie in the last $T$ positions, by a binomial tail bound. Removing these terms costs at most $\delta P$ in entropy. Adding the wrapped terms independently cannot decrease entropy. Thus for the actual sum $Y$ at $\alpha$ and every remaining fixed $A$,

~~~math
                          \mathsf H(Y)\ge M-2\delta P .
~~~

We record the step from entropy to exponentially small tails. Let $E$ be the set of offset words in $[T]^l$ mapping to atoms of probability greater than $\exp(-M+6\delta P)$. Their images number at most $\exp(M-6\delta P)$. Changing at most $h=\lfloor\theta P\rfloor$ offsets increases the number of possible images by a factor at most

~~~math
                          \sum_{j\le h}\binom lj T^{2j}\le e^{\delta P}
~~~

for sufficiently small fixed $\theta>0$. Each change contributes a difference specified by its site and two offsets. If this Hamming neighborhood had probability at least $1/2$, splitting the entropy according to membership and using the full support bound $\exp(M+o(P))$ would give entropy at most $M-5\delta P/2+o(P)$, impossible. Distance to $E$ changes by at most one per offset. If $E$ is nonempty its mean distance under the uniform law is at least $h/2$. The bounded differences inequality now gives $\Pr(E)\le e^{-h^2/(2l)}$. Discard $E$ and the previous exceptional events. Formula (3) bounds the remaining atoms after reduction by $\exp(-P+6\delta P+o(P))$. Choosing $`6\delta<\tau`$ proves (6) after averaging all conditioning data.

## Small exceptional probability at every translate

Fix $`v<z<1/2`$. Take $I'$ with $R(I')\le p^{-r}$ and define the set

~~~math
          B=\{y:|p\mu_{I'}(y)-1|>p^{-r/4}\},\qquad
          |B|/p\le p^{-r/2}.
~~~

Write $`\beta_0=r/2`$, $`\beta_j=(3/2)^j\beta_0`$ and choose a fixed $L$ such that $`\beta_L>1`$. Take $L$ further independent blocks of $m=\lceil\lambda N\rceil$ positions each as in (6), with $\lambda=(z-v)/(2L)$. In each block sample two independent bit words on its positions, giving readings $`S_j^0,S_j^1`$ and difference $`G_j=S_j^1-S_j^0`$.

Start with $`B_0=B`$ and form $`B_j=B_{j-1}\cap(B_{j-1}+G_j)`$. For a fixed set $F$ of density $`d_F`$, a shift sampled with the first measure in (6) satisfies the unnormalized estimate

~~~math
       \sum_g\nu(g)\frac{|F\cap(F+g)|}{p}\le p^\tau d_F^2,
~~~

since the sum of intersection sizes over all shifts is $`|F|^2`$. Take $`\tau=\beta_0/4`$. Whenever $`|B_{j-1}|/p\le p^{-\beta_{j-1}}`$, the conditional probability that $`|B_j|/p>p^{-\beta_j}`$ is at most

~~~math
             p^{-\gamma}+p^{\tau-2\beta_{j-1}+\beta_j}
                          \le p^{-\gamma}+p^{-\beta_0/4}
~~~

by (6), independence and Markov's inequality. Consequently $`B_L`$ is empty except with probability $p^{-\Omega(1)}$. This is precisely the exclusion of any $y$ with

~~~math
                y-\sum_{j=1}^L S_j^{e_j}\in B
                  \qquad\text{for every }e\in\{0,1\}^L,             \tag{7}
~~~

since one can subtract $`\sum_j S_j^0`$ from $y$. Condition now on all the new positions being distinct and outside $I'$. This event has probability at least $\exp(-O(N^2/w))=p^{-o(1)}$ by multiplying the conditional probabilities of successive draws. Hence the chance that (7) occurs for some $y$ is still at most $`p^{-h_0}`$ for a fixed $`h_0>0`$. The new positions now have exactly the required sampling law.

For fixed positions of the new blocks, let $`q_y`$ denote the probability over one independent bit word per block that $y$ minus their combined reading lies in $B$. The conditional probability of (7) at this $y$ is at least $`q_y^{2^L}`$. Indeed for a subset of a product space, duplicate one coordinate by drawing it twice independently and requiring both resulting points to lie in the set. The new event has probability at least the square of the old probability by conditioning on all the other coordinates and applying Jensen. Repeat for every coordinate, here an entire block of bits.

Choosing a maximizing $y$ after fixing the positions gives

~~~math
                 \mathbb E_{\mathrm{positions}}\left[
                            (\max_y q_y)^{2^L}\right]\le p^{-h_0}.
~~~

In particular $`\max_y q_y\le p^{-h_1}`$ with $`h_1=h_0/2^{L+1}`$, except with probability at most $`p^{-h_0/2}`$. This step avoids summing exceptional probabilities over the $p$ possible translates.

By convolution with the fair bits of the new blocks, every normalized mass is at least $`(1-p^{-h_1})(1-p^{-r/4})`$. Use (5) with $`\eta=h_1/2`$. Every normalized mass is then at most

~~~math
                      1+p^{-r/4}+p^{-h_1}p^{h_1/2}.
~~~

All these conclusions persist under adding further positions. Since the positions used number $`\lceil(1+v)N\rceil+L\lceil\lambda N\rceil<\lceil(1+z)N\rceil`$, this proves (1) and (2) without deletions at common width $w$ and sample factor $1+z$.

## The observed width and deletions

Choose rational $`t<a`$ sufficiently close to $a$, and rational $`0<z<b`$ with

~~~math
                       (1+b)\frac{1+t}{1+a}>1+z .
~~~

Choose rationals $`0<u<v<z`$. A uniform sample of $k$ positions from $[n]$ has expected intersection with $[w]$ exceeding $(1+z)N$ by a fixed positive multiple of $N$, as $w/n\sim(1+t)/(1+a)$. This holds after omitting any fixed list of up to $`\rho_0 N`$ draw numbers for some $`\rho_0>0`$. The probability of fewer than $\lceil(1+z)N\rceil$ hits is $p^{-\Omega(1)}$ by bounded differences for sampling without replacement. Conditional on enough hits, the first $\lceil(1+z)N\rceil$ of them are uniform in $[w]$. Thus the estimates just proved apply with exceptional probability at most $p^{-h}$ for some $h>0$, uniformly over the fixed lists. Choose $`0<\rho<\rho_0`$ small enough that

~~~math
                       \sum_{j\le\rho N}\binom{k}{j}\lt p^{h/2}.
~~~

The union bound allows adaptive deletions. Prescribing any values on those positions only translates the remaining law.

The same prime sequence serves every fixed $a,b$ by imposing the single-site estimates and the exceptions for (4) for a slowly growing initial list of rational width parameters $t$, biases and tolerances. At each finite stage only exponentially few primes are removed relative to the $\exp(Q-o(Q))$ candidates. This proves the theorem.

All conclusions concern necessary behavior under failure. The sums on any consecutive $O(N)$ positions still occupy only $p^{o(1)}$ residues by splitting into intervals of length at most $N$. Excluding this coexistence would give uniform exponential growth.
