# When the probability of a forced bit goes to zero

## A dichotomy for exits from the missing set

Let $\alpha$ be a nontorsion algebraic unit. Sign the powers $\alpha^j$ independently and fairly for $-l\le j\le r$ with $j\ne0$. Let $`E_{l,r}`$ be the event that **no subset of the signed powers sums to one**. This is the [forced bit event](when-a-subset-sum-still-forces-a-bit-after-random-flips.md#the-forcing-event) after dividing by the omitted power. Put

~~~math
       \mu_{l,r}=\Pr(E_{l,r}),\qquad
       \mu=\lim_{\min(l,r)\to\infty}\mu_{l,r}.
~~~

The events decrease under extension on either side, so $\mu$ is the probability of the same event $E$ on the two-sided tape using only finite subsets. The finite probabilities are positive. Indeed the ordinary subset sums off zero form a finite set that cannot be invariant under translation by one. Write $`d_{l,r}`$ for the mean number of individual sign flips leaving $`E_{l,r}`$ when starting uniformly in it. Write $`R_{l,r}(q)`$ for the probability of remaining in the event after independently flipping each sign with probability $q$ from the same start.

**Theorem.** Suppose no conjugate of $\alpha$ has modulus one. There is a finite decision procedure with the following two outcomes.

* If $\mu=0$, the probabilities $`\mu_{l,r}`$ decrease at least exponentially in $m=\min(l,r)$. We have $`d_{l,r}\gg_\alpha m`$ for sufficiently large $m$, and $`R_{l,r}(q)`$ tends to zero exponentially in $m$ at each fixed $`0<q\le1/2`$.
* If $\mu>0$, a fixed finite pattern of signs prevents every representation of one for **all** completions of the tape. For $m\to\infty$ the means $`d_{l,r}`$ converge to a finite, effectively computable number. At every $0\le q\le1/2$ the retentions converge to a limit at least $\mu$ as both ends recede.

In fact $\mu$ and the limiting mean number of exits in the second case are rational. The limiting retention in that case is rational for rational $q$. Neither the size of the decision procedure nor the positive lower bound on $\mu$ is uniform in the unit.

The first outcome occurs at the golden ratio, as shown by an exact formula below. Thus a real growth rate strictly between zero and $\ln2$ does not by itself guarantee positive limiting retention.

## Two finite transition matrices

Let $O=\mathbb Z[\alpha]$ and, for every embedding $\gamma$, put $`B_\gamma=1/\big||\gamma(\alpha)|-1\big|`$. Use the finite set of possible partial sums

~~~math
           C=\{z\in O:|\gamma(z)|\le B_\gamma
                                    \text{ for all }\gamma\}.
~~~

This is effectively finite by the invertible real embedding matrix of the power basis, taking real and imaginary parts in each complex plane. In a successful representation let $`e_0=-1`$ and let each $`e_j`$ off zero be zero or the prescribed sign. For a cut at $a$ the carry

~~~math
     c_a=\sum_{j\lt a}e_j\alpha^{j-a}
        =-\sum_{j\ge a}e_j\alpha^{j-a}
~~~

belongs to $O$ because $\alpha$ is a unit. At expanding embeddings use the first sum and at contracting embeddings the second, giving $`c_a\in C`$. We have $`c_{a+1}=(c_a+e_a)/\alpha`$. A path from zero to zero under this rule gives a successful representation by telescoping.

For a sign $s$ let $`T_s`$ be the Boolean matrix on $C$ with entry one when $c'=(c+e)/\alpha$ for $e=0$ or $s$. Let $D$ instead use only $e=-1$. Products below are Boolean. For a centered window of radius $a$ use

~~~math
       L=T_{\sigma_{-a}}\cdots T_{\sigma_{-1}},\qquad
       R=T_{\sigma_1}\cdots T_{\sigma_a}.
~~~

Store just the matrix $W=LDR$, starting at $W=D$. Reading a new pair of signs $s,t$ updates the state to $`T_s W T_t`$. Success is exactly $`W_{0,0}=1`$. Once successful the representation can be padded by zeros on both sides. Mark a state as permanent failure if no successful state is reachable from it in the finite directed graph. Every continuation of that prefix fails, even one with unequal endpoint margins, since a successful extension would also succeed in a centered window.

Let $`M=2^{|C|^2}`$ bound the number of states. Each step uses four equally likely pairs. From every undecided state a path of length at most $M$ reaches success. Hence the chance of still being undecided at radius $a$ is at most

~~~math
                    b(a)=(1-4^{-M})^{\lfloor a/M\rfloor}.            \tag{1}
~~~

In particular $\mu$ is the probability of reaching permanent failure, found by solving the finite absorption equations with rational coefficients. It is positive exactly when a permanent failure state is reachable, in which case a prefix of radius at most $M$ already gives $\mu\ge4^{-M}$. Also $`0\le\mu_{l,r}-\mu\le b(m)`$.

If $\mu=0$, the [cube estimates for density and exits](when-a-subset-sum-still-forces-a-bit-after-random-flips.md#two-consequences-of-small-density) give

~~~math
           d_{l,r}\ge\log_2(1/\mu_{l,r}),\qquad
           R_{l,r}(q)\le\mu_{l,r}^{q/(1-q)} .
~~~

This proves the first case.

**A single sequence that guarantees a representation.** The condition $\mu=0$ is equivalent to the existence of a string of at most $M^2$ consecutive sign pairs which guarantees success as soon as it occurs, regardless of the signs at smaller distances from the origin. In fact, when $\mu=0$, every reachable state has a path to success of length at most $M$. Start with all reachable states and append one such path from any state still unsuccessful. Replace the list by its images under the string just appended. At least one unsuccessful state becomes successful and no successful state can regress. After at most $M$ repetitions the concatenated string works for every starting prefix. Conversely any such finite string occurs almost surely on the pair tape by using independent disjoint intervals. The guarantee allows the representation to use sites before the string.

## Calculating the limits when a pattern forces the bit

Let $T$ be the first radius at which the state is decided. On $E$ the number $`D_\infty`$ of individual flips that change failure to success is at most $2T$ almost surely. Set it to zero off $E$. For $T\le m$ the finite event agrees with the limiting event, and if it fails permanently only the first $T$ pairs can contain an exit. For each site among the first $m$ pairs, the finite exit indicator can differ from the infinite one only if the original tape or the tape with that site flipped was undecided at radius $m$. Both tapes have the uniform law, so the expected absolute error summed over these sites is at most $4m b(m)$. Expected infinite exits beyond the first $m$ pairs contribute at most $`2\mathbb E[(T-m)_+]`$.

Finite exits in the remaining unpaired sites are also negligible even if one margin is very long. If $T\le m$ no such exit is possible. Otherwise condition on the first $m$ pairs and continue just on the longer side, with updates $`W\mapsto T_sW`$ or $`W\mapsto WT_s`$. Stop on success or when no success is reachable **by that side alone**. Extending that side always preserves success by padding with zeros. As for (1), the probability of still being undecided after $a$ further signs is at most $(1-2^{-M})^{\lfloor a/M\rfloor}$, uniformly in the initial matrix. A flip at the next sign cannot cause an exit if the chain is already decided. Hence the remaining expected finite exits are at most $M2^M b(m)$ after averaging over the first $m$ pairs. Every error tends to zero exponentially in $m$. This proves

~~~math
                \lim d_{l,r}
                    =\frac{\mathbb E D_\infty}{\mu}
                    \le \frac{2M4^M}{\mu}.                           \tag{2}
~~~

For a finite calculation, stop each chain once decided. Let $Q$ be the transition matrix on undecided states only, omitting transitions out of that set. For an undecided state $s$, run two chains from $s$, first flipping just the left sign of the **next** sign pair in the second chain and using identical signs thereafter. Find the probability that the first chain ends in permanent failure and the second ends in success. Add the corresponding probability for flipping just the right sign to obtain $v(s)$. Both probabilities are computable by finite absorption equations on pairs of states, since each marginal has the tail bound (1). With starting state $`s_0`$,

~~~math
        \mathbb E D_\infty
          =\sum_{a\ge0}(Q^a v)(s_0)
          =\big((I-Q)^{-1}v\big)(s_0).
~~~

Indeed the term at $a$ counts exits at pair $a+1$, impossible if already decided before that pair. If initially decided the answer is zero.

For the retention, take two tapes coupled by the prescribed flips. The joint probability of failure converges to the probability of permanent failure of both chains by (1). Divide by $\mu$ for the limit. For rational $q$ the joint transition matrix is rational. For the lower bound observe that the finite joint probability is at least $`\mu_{l,r}^2`$ by the nonnegative terms in the Walsh expansion at $1-2q\ge0$, retaining just the constant. This proves the remaining claims.

## An exact vanishing example

Take $\alpha=(1+\sqrt5)/2$ and $u=1/\alpha$, so $\alpha'= -u$ is its conjugate. Write the left signs in order of increasing distance from zero, multiplying the sign at distance $j$ by $(-1)^j$. Leave the right signs unchanged. In either of these two lists let $`A_s`$ denote the event that all $s$ signs are negative and $`H_s`$ the event that there is no positive sign or the first positive sign occurs at an odd distance. Subscripts $l,r$ specify the list even when the lengths coincide. Then

~~~math
                E_{l,r}=(A_l\cap H_r)\cup(H_l\cap A_r).             \tag{3}
~~~

To prove this, consider just the right list. If its first positive sign is at distance $j$, selecting that term and the earlier terms at distances $j-1,j-3,\ldots$ gives one for even $j$ and $\alpha$ for odd $j$, by $\alpha^a-\alpha^{a-1}=\alpha^{a-2}$. In the odd case no subset on the right gives one. Indeed at the other embedding the total is at most

~~~math
          \sum_{\substack{1\le a\lt j\\a\ \mathrm{odd}}}u^a
                        +\sum_{a=j+1}^r u^a
                    \lt (1-u^{j-1})+u^{j-1}=1.
~~~

With no positive sign, attaining one is impossible at the real embedding $\alpha$. Thus $`H_r`$ describes exactly the failure on the right. Conjugation turns the left powers into the sign-adjusted right powers, so the same proof applies there. An odd first positive on the adjusted left gives $-u$ in the original embedding. When both lists have odd first positives the two contributions combine to $\alpha-u=1$.

If all right signs are negative, no successful representation can use any of them. One such term contributes at most $-\alpha$, while all positive contributions on the left sum to less than $`\sum_{j\ge1} u^j=\alpha`$. Conjugation gives the corresponding assertion when $`A_l`$ holds. This proves (3).

Put $`a_s=2^{-s}`$ and $`h_s=2/3+4^{-\lfloor s/2\rfloor}/3`$. These are the probabilities of $`A_s`$ and $`H_s`$ by summing geometric series. Thus

~~~math
 \boxed{\begin{aligned}
       \mu_{l,r}&=a_l h_r+h_l a_r-a_l a_r,
       \\ d_{l,r}&=m+O(1),
       \\ R_{l,r}(q)&\asymp (1-q)^m\qquad (0\le q\le1/2)
 \end{aligned}}                                                       \tag{4}
~~~

with absolute constants. Indeed $`\mu_{l,r}\asymp 2^{-m}`$, giving the lower exit bound. For the upper bound count all outgoing edges of the two parts of (3) separately. The expected number of exits from $`H_s`$, counting zero off $`H_s`$, is at most two because only flips through the first positive sign can matter and the expected truncated waiting time is at most two. Consequently

~~~math
        \mu_{l,r}d_{l,r}
            \le a_l(lh_r+2)+a_r(rh_l+2)
            \le m\mu_{l,r}+O(2^{-m}).
~~~

The last inequality uses boundedness of $t2^{-t}$ for nonnegative integers $t$. For retention, joint failure requires an all-negative list in each tape. The chance of this is bounded by $`a_l(1-q)^l+a_r(1-q)^r+2a_l a_r`$. In the other direction require all negative signs on the shorter list and a positive first sign on the longer list, preserving these $m+1$ signs under the flips. This gives joint probability at least $2^{-m-1}(1-q)^{m+1}$ when the longer list is nonempty. Divide by $`\mu_{l,r}`$ to finish (4).

These finite experiments give identical results at every prime reduction preserving the binary partition, by the [norm criterion](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime). The golden ratio falls outside the proposed small-rate range. Its example demonstrates that forcing one bit with positive probability needs additional input even for a hyperbolic unit with binary collisions. The decision procedure does not give a uniform bound on exits for small log measure, and it does not cover units with conjugates on the unit circle.
