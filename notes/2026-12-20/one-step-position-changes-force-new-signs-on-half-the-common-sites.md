# One-step position changes force new signs on half the common sites

The [repair estimate](correcting-a-random-signed-set-with-all-gaps-protected.md#a-distance-test) allows the positions of a small number of terms to change by arbitrary amounts. We prove a rigidity bound for perturbations in which each moved site changes by one. For any fixed positive fraction of sites moved independently in this way, **every** pair of valid signings typically disagrees on half the sites that did not move. The exponent of the exceptional probability can depend on the fraction moved.

## An experiment with two protected sets

Take the prime sequence under failure of uniform growth from the [theorem at an exact size](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-single-coefficient-in-the-prime-cycle). Let $n$ be the prime bit length, $k$ the least even integer at least the base-two logarithm of the binary sum count, and $g=\lfloor(1-\delta)n/k\rfloor$ for fixed $0<\delta<1$. Use line gaps or circular gaps. Write $\mathcal C$ for **all** successful $k$-sets with the chosen gaps greater than $g$. Success means that signs on every site give both zero sum of the signed powers and zero sum of signs.

Choose a uniform $K$ among all $k$-sets with these gaps, independently of success. Given $K$, move its sites independently by $d_i$ with law

~~~math
           p_{-1}=p_1=t/2,\qquad p_0=1-t,\qquad 0\lt t\le1/2 .
~~~

Here $t$ is fixed. Use ordinary integer coordinates also for circular gaps. Reject moves out of $[0,n)$ and call the moved set $K'$. Let $\mathcal E$ be the event that both sets are in $\mathcal C$ and nothing is rejected. For large inputs $g>2$, so the moves preserve order and the common positions are exactly those with $d_i=0$. We prove

~~~math
                     \boxed{\Pr(\mathcal E)=e^{-o(k)}.}              \tag{1}
~~~

Given $\mathcal E$, except with probability at most $e^{-c_\epsilon k}$, the following holds simultaneously for **every** choice of a successful signing $e_i$ on $K$ and $e'_{i+d_i}$ on $K'$. For every $`d\in\{-1,0,1\}`$ and $`s,s'\in\{-1,1\}`$,

~~~math
         \boxed{\displaystyle
          \left|\frac1k\#\{i\in K:d_i=d,\ e_i=s,\ e'_{i+d_i}=s'\}
                       -\frac{p_d}4\right|<\epsilon.}                  \tag{2}
~~~

Here $\epsilon>0$ is arbitrary and fixed. In particular the Hamming distance in the ambient positions, counting each move as two changes, divided by $k$ is within any fixed tolerance of

~~~math
                              \frac12+\frac32 t .
~~~

This remains so for arbitrarily small **fixed** $t>0$. The limit as $t$ decreases is discontinuous from the option of taking the same signing twice at $t=0$.

### Why the joint event has enough mass

Identify sets with their increasing integer tuples and let $L$ be the number of allowed sets. Choose $a\in(0,1/2]$ with $a(1-a)=t/2$. The step law on $\mathbb Z^k$ is the law of the difference of independent vectors of law $\mu=\mathop{\rm Bern}(a)^{\otimes k}$. Hence

~~~math
        L\Pr(\mathcal E)
              =\sum_{z\in\mathbb Z^k}(\mathbf1_{\mathcal C}*\mu)(z)^2
              \ge \frac{|\mathcal C|^2}{L'} ,
~~~

where $L'$ counts the $(g-1)$-spaced sets, with gaps strictly greater than $g-1$, on the **line** of length $n+1$. Indeed the sum of a tuple and a vector in the support of $\mu$ is such a tuple. The [spacing counts](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions) give $\ln L'=\ln L+o(k)$ since $k/n\to0$ and $gk/n\to1-\delta$. Also $|\mathcal C|=L e^{-o(k)}$ by the exact size theorem. This proves (1), including for any subfamily of $\mathcal C$ of size $Le^{-o(k)}$ in its place.

## A bound without conditioning

It suffices to bound the probability of the exceptional event together with $\mathcal E$ by $e^{-\Omega(k)}$. The proof takes place at a nontorsion algebraic unit $\beta$ with $H=\ln M(\beta)\to0$ and

~~~math
             M=nH,\qquad M/k\to\ln2,\qquad k\to\infty .
~~~

These hypotheses apply because the prime sequence uses reductions preserving all binary equalities. For this upper bound the step probabilities can be any three fixed positive numbers. It also works with steps $0,1$ alone of arbitrary fixed positive probabilities. The proof needs the two steps $0,1$ and does not need the lower bound (1). We may drop the gap condition on the second set for the upper bound.

Suppose a violating choice of signs exists on an event of probability $e^{-o(k)}$ along some subsequence. Condition the experiment on this event, choose a violating pair of signings deterministically given the two sets, and order the original sites uniformly in an independent permutation. Let $\mathcal I$ record this ordered list and $D$ the corresponding step word. The full word $W$ retains the signs at both endpoints of each step as well. Its letter at $i$ has value

~~~math
                      (e_i,\ e'_{i+d_i}\beta^{d_i})\beta^i .
~~~

The total is zero in both coordinates. Because of the conditioning cost, the entropy of $\mathcal I$ is $\ln(k!L)-o(k)$ and the mean divergence of $D$ given $\mathcal I$ from the step product law is $o(k)$, by the chain rule for relative entropy. In particular

~~~math
    \mathsf H(W)=\mathsf H(\mathcal I,D)
         =\ln(k!L)+ k\mathsf H(p)-o(k)
         \ge k\ln n-O_\delta(k).                                    \tag{3}
~~~

Indeed the sum of the marginal divergences is bounded by the joint divergence. Thus the cross entropy against the reference step law is $k\mathsf H(p)+o(k)$ by Pinsker and boundedness of $\ln p_d$ on the chosen alphabet.

As in the [block estimate (7)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#tilting-and-the-block), reveal a short prefix $P$ of full letters, a following block and a suffix of length $j$. Mark each full letter with conditional next-letter probability at least $\alpha/n$ given $P$. A site is good if each step in the alphabet has some marked letter there. A good site is free if at least one step there admits both values of the relative sign $e_i e'_{i+d_i}$ among marked letters. Let $F$ count free sites and $B$ count the remaining good sites. These are numbers of sites in $[0,n)$, determined by $P$.

## A second coordinate from the allowed moves

Let $Y$ be the two-dimensional block sum. We claim

~~~math
         \mathsf H(Y\mid P)
           \ge H\,\mathbb E(F+B+F+B/2)-\xi k                         \tag{4}
~~~

with arbitrarily small error coefficient $\xi>0$. Here $\alpha>0$ may be fixed arbitrarily small in advance and $k-j$ taken an arbitrarily small fraction of $k$ on a further subsequence.

For each marked letter at site $i$, strip off the factor $\beta^i$. Changing the overall sign if necessary, its vector is $(1,s\beta^d)$ where $s$ is the relative sign. We construct new vectors as sums and differences of bounded numbers of marked vectors at the same site.

* At each good site keep one step-zero vector with first coordinate one.
* At a free site the two opposite relative signs at a single step add to $(2,0)$. Subtract this from twice a vector at either step $0$ or step $1$ to obtain $(0,\pm2)$ and $(0,\pm2\beta)$ respectively. Both $(0,2(1+\beta))$ and $(0,2(1-\beta))$ are therefore available by bounded integer combinations.
* At any remaining good site the difference between step-zero and step-one vectors, doubled and reoriented, gives at least one of these same two second-coordinate vectors.

Choose a common nonzero $c=2(1+\beta)$ or $2(1-\beta)$ giving $(0,c)$ on the free sites and at least half the remaining good sites. Thus we have a triangular family of vectors. The first coordinates of the first probes are all $\beta^i$ after restoring the power, and the second probes have just $c\beta^i$ in the second coordinate. Their conditional entropy given their availability flags is at least $(1-\eta)H(F+B+F+B/2)$ up to $o(k)$ for any fixed $\eta>0$. Indeed apply the [scalar estimate (1)](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) to the first coordinate, then condition on all the first coins and apply it to the second family, for which multiplication by $c$ is injective.

For clarity the [comparison with the original probe vectors in (4)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) uses only a uniform bound on the number of summands and on their repeated use. The integer combinations above have such a bound independent of $\beta$. Thus that comparison applies unchanged, even though the original directions can depend on the unit. In detail, first include both signs of each original vector. At mean count $u$ their conditional sum entropy $f(u)$ has derivative given by the sum of one-coin increments. The total of the increments for the new triangular family at that background is at most $C^2 f(u)/u$ by splitting the background into $C$ lists as in that comparison. Hence adding new probes at mean count $u'$ gives an entropy upper bound $(1+C^2u'/u)f(u)$. Their own entropy is a lower bound on this enlarged entropy. Removing the auxiliary sign choices uses the same three independent copies inequality there, $2g(2u)\ge f(u)+g(u)$, with $g$ the entropy for the original prescribed vectors. Taking the ratio of mean counts sufficiently small gives the triangular lower bound up to any fixed error on scale $k$.

Finally the [independent probe comparison for a block](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) bounds this original probe entropy by $\mathsf H(Y\mid P)$ up to arbitrarily small errors on scale $k$. Its hypotheses are (3), the fixed symbol alphabet, the specified marked probabilities and the zero total. In particular the conditional block sum entropy is $O(k)$ by the entropy deficit and the common information of block and suffix given $P$. Choose the probe constant at the scalar tolerance first, then the entropy drop small and the probe intensity small relative to the block length fraction as in that proof. This proves (4).

## When the second charge is unavoidable

For a small error parameter $\eta>0$ the choices can be made so that

~~~math
       \mathbb E(F+B)/n\ge1-\eta,\qquad
       \mathsf H(W_{\rm signs,suffix}\mid P,\mathcal I_{\rm suffix},
                       D_{\rm suffix})
               \le j\ln2+(k/n)\mathbb E F\,\ln2+\eta k.              \tag{5}
~~~

We give the estimates that justify both statements. For any site weights $f_i\in[-1,1]$ determined by $P$,

~~~math
   \left|\mathbb E\sum_{s\ {\rm in\ suffix}} f_{I_s}
              -\frac kn\mathbb E\sum_i f_i\right|
      \le O_\delta(\theta k+(k-j+1+\ln k)/\theta)+o(k)/\theta         \tag{6}
~~~

for any fixed $0<\theta<1$. Here $I_s$ denotes the position at slot $s$. This is the [conditional position estimate (7)](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-bound-with-random-colours-and-several-multipliers) with one colour, applied with both signs of the weights. The position entropy of the suffix given $P$ is within $O_\delta(k-j+1)+o(k)$ of $\ln(j!L_j)$, where $L_j$ counts spaced $j$-sets with the same gap bound, by charging all earlier positions and prefix symbols and using the ratio of spacing counts.

Let $a$ be the prefix length. The sum of the marginal step divergences in the suffix, conditional on $P,\mathcal I$ and averaged, is at most $O(a)+o(k)$ since revealing the prefix symbols given $\mathcal I$ costs $O(a)$ in entropy. Thus for each step $d$ and the set $U$ of sites missing a marked letter at that step,

~~~math
      p_d\mathbb E\sum_{s\ {\rm in\ suffix}}\mathbf1_{I_s\in U}
                             \le 4\alpha j+O(\sqrt{ka})+o(k).
~~~

Indeed by Pinsker we may use the actual step at the indicated sites in place of the factor $p_d$ at the stated error. Its probability there given $P$ is at most $4\alpha$ per slot by the marking threshold and exchangeability. Applying (6) and summing over steps gives the first bound in (5). Take $\theta$ small first, then $\alpha$ small depending also on the smallest $p_d$, and $k-j$ sufficiently small relative to $\theta k$.

For the second bound flag suffix slots with an unmarked letter. They have probability $O(\alpha)$ per slot, so their flags cost $O(k\alpha\ln(1/\alpha))$. At good sites outside the free set the first sign and the step determine the second sign on marked letters. Charge one bit everywhere and a further bit on free sites, sites that are not good and flagged slots. Use (6) and the first bound with a sufficiently small error. This proves (5).

Now $\mathsf H(Y\mid P)$ is a lower bound on the mutual information of block and suffix given $P$, since each determines the block sum. Charge the prefix and block together at most $(k-j)(\ln n+O(1))$. Charge the suffix positions at most $\ln(j!L_j)$ and its steps at most $k\mathsf H(p)+o(k)$ by the cross entropy bound in (3). Subtract (4). The total position cost is at most $\ln(k!L)+O_\delta(k-j+1)$. Comparing (3) with this upper bound and (5) gives

~~~math
        (\ln2)\,\frac{\mathbb E(2F+3B/2)}n
            \le(\ln2)\left(1+\frac{\mathbb E F}n\right)
                 +O_\delta(\eta+\xi+(k-j)/k)+o(1).
~~~

As $M/k\to\ln2$, the coefficient $3/2$ in the charge therefore forces $\mathbb E B/n$ arbitrarily small and $\mathbb E F/n$ arbitrarily close to one. In particular (4) is at least $2k\ln2$ up to an arbitrarily small loss on scale $k$.

It follows by the same entropy comparison, now retaining steps and signs together in the suffix, that for arbitrarily small $\tau>0$ we can arrange

~~~math
     \mathsf H(D_{\rm suffix},W_{\rm signs,suffix}\mid P,\mathcal I_{\rm suffix})
                         \ge k(\mathsf H(p)+2\ln2)-\tau k .
~~~

Against the product reference with step law $p$ and two independent fair signs per slot, its cross entropy is at most $k(\mathsf H(p)+2\ln2)+o(k)$ by (3). The mean conditional divergence is thus at most $\tau k+o(k)$. But the violation of (2) persists with tolerance $\epsilon/2$ on the suffix since only $k-j$ letters were removed. Under the product reference the probability of any such deviation is at most $e^{-c k}$ for some fixed $c>0$ by the independent bounded differences inequality. A law supported on this deviation has divergence at least $ck$, a contradiction for sufficiently small $\tau$. This proves (2).

## The limit of the comparison with repair

For the symmetric move law, the inequalities also hold after conditioning the first set to be successful and then requiring the second to be successful. In particular among the successful starting sets, a random independent perturbation almost never allows a repair retaining a biased proportion of the original signs at the common sites, even if both signings are chosen after the perturbation.

This gives an exponential upper bound for nearby signings under this displacement law. It does not contradict [repair of a random signed set](correcting-a-random-signed-set-with-all-gaps-protected.md#a-distance-test). There the new positions may be chosen adaptively anywhere among the $n$ sites. The estimate here needs a fixed positive rate of moves. It gives no exponent uniform as the rate tends to zero.
