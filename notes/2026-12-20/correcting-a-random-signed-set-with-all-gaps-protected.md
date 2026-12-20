# Correcting a random signed set with all gaps protected

Consider the [exact size and gap test](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-single-coefficient-in-the-prime-cycle). Use the same sequence of prime inputs forced by failure of uniform growth. Recall that $n$ is the bit length, $b$ is the least number of bits needed to label the binary sums, $l$ is $b$ rounded up to an even integer, and $g=\lfloor(1-\delta)n/l\rfloor$ for fixed $0<\delta<1$.

Sample a uniform $l$-set of positions in $[0,n)$ with every circular gap greater than $g$. Independently choose a fair sign at each position. This gives a word $X$ in $`\{0,1,-1\}^n`$, with zero off the sampled positions. Let $L$ count the allowed sets. For every successful set choose **one** signing making both the sum of signed powers and the sum of signs zero. Call the family of chosen signed words $\mathcal C$. This rule can be arbitrary, for example always taking the lexicographically first signing.

## A distance test

Write $d$ for Hamming distance in all $n$ coordinates. At every fixed $\epsilon>0$, along the indicated sequence,

~~~math
        \boxed{\displaystyle
          \Pr\left\{\min_{Y\in\mathcal C}d(X,Y)>\epsilon l\right\}
                                  \le e^{-c_\epsilon l}.}             \tag{1}
~~~

The bound holds uniformly over the choice of signing rule. It even holds for any sequence of subfamilies with log size $\ln L-o(l)$. In particular almost every random signed set can be made into an exact balanced relation by changing a vanishing fraction of the number of occupied positions. Both size and spacing are preserved in the final word. Moving a site costs two changes, reversing a sign costs one.

One sufficient bound for uniform growth would be that at every sufficiently large eligible prime input with $l/n$ sufficiently small, at least half of the random signed sets have distance exceeding $l/100$ from the lexicographically chosen family, taking $\delta=1/100$. Use infinite distance for an empty family. The bound remains open. Choosing just one signing per support is permitted even though the fraction of all signed samples in that family is at most $2^{-l}$.

## Conditional sign entropy

We use natural logarithms. Let $W$ be uniform on any of the families in the statement, taking one word per support. Its position set has entropy $\ln L-o(l)$. We first prove that for every small fixed $\tau>0$ there is a random subset $J$ of its occupied sites with

~~~math
                |J|\ge(1-\tau)l,\qquad
            \mathsf H(W|_J\mid J)\ge |J|\ln2-\tau l .                \tag{2}
~~~

The size is deterministic at each input. As usual it suffices to obtain the estimates on a further subsequence of any subsequence. In particular (2) gives no assertion of high entropy given the **original** support, which determines the signing.

This is the full occupancy version of the [suffix entropy argument](a-singular-law-for-neutral-traces-of-spaced-salem-relations.md#recovering-entropy-after-deleting-a-few-letters). Work at the lifting unit, since all the indicated equalities agree there. Write $H$ for its log measure. Then $nH/l\to\ln2$ and $l/n\to0$. Order the signed sites uniformly, giving a word of entropy $\ln(l!L)-o(l)=l\ln n-O_\delta(l)$. Take a short prefix $P$ of signed letters, then a short block, then a suffix of length $j$ as in the [exchangeable block estimate (7)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#tilting-and-the-block). The total value of the letters is zero and the alphabet over each site has size two.

Let $U$ be the sites where one of the two signed letters has next-letter mass at least $\alpha/n$ given $P$. In each suffix slot the probability of lying off $U$ is at most $2\alpha$ by exchangeability. By the [conditional position average (7)](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-bound-with-random-colours-and-several-multipliers) with one colour and the weights $-\mathbf1_{i\notin U}$, this implies $\mathbb E|U^c|/n\le 2\alpha+\xi$ with arbitrarily small $\xi>0$. That argument uses the same weighted spacing bound for circular gaps. Therefore the conditional mutual information of block and suffix given $P$ is at least

~~~math
                     H\,\mathbb E |U|-\xi l
                      \ge nH(1-2\alpha-\xi)-\xi l .
~~~

Let $J$ be the set in the suffix and $L_j$ the circular spacing count at size $j$. Charge the prefix and block at most $(l-j)\ln(2n)$ and the suffix positions at most $\ln(j!L_j)$. The suffix signs cost at most $`\mathsf H(W|_J\mid J)`$ by dropping conditioning and putting the positions in increasing order. Subtract the displayed mutual information because the block and suffix have been charged separately given $P$. The sum of the first two costs is at most $\ln(l!L)+O_\delta(l-j+1)$ by the [ratio of spacing counts](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#charging-the-suffix). Comparing with the full word entropy proves (2) by taking $\alpha,\xi$ small and $l-j$ a sufficiently small fraction of $l$.

## Concentration for uniform positions

If $A$ is the uniform unsigned position set and $F$ is one-Lipschitz in the number of bits changed in its indicator, then for each fixed $a>0$,

~~~math
                     \Pr(|F(A)-\mathbb E F(A)|>al)
                                    \le e^{-c_{a,\delta}l}.          \tag{3}
~~~

It is enough to consider a function on the full cube of indicators, since a function on the allowed family extends by taking the minimum over allowed sets of its value there plus the distance.

Use the stationary process from the [weighted spacing proof](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions), choosing a site with probability $p_0=l/(n-gl)$ when free and skipping $g$ sites afterwards. On the line of $n$ sites every allowed circular set has probability at least $\exp(-O_\delta(\ln l))/L$ in this process. We explain why the same martingale estimate applies to $F$.

Reveal the initial state and then blocks of $\lceil n/l\rceil$ driving uniforms. Given the past, compare two independent choices for the current block and couple all later blocks by using the same uniforms. The expected number of differing future sites after this block is bounded in terms of $\delta$ alone. Indeed each later full block resets both histories when all its uniforms exceed $p_0$, with probability bounded below. Before resetting, the number of discrepancies per block is bounded by twice the number of uniforms at most $p_0$, of bounded mean. Sum the expected costs with the geometric probabilities that earlier blocks have not reset. This also bounds the effect of the initial state.

By the Lipschitz property the absolute martingale increment is bounded by a constant plus the number of uniforms at most $p_0$ in the current block, after averaging over the independent alternative block and the common future. This count has bounded exponential moments at every fixed argument. Thus each centered increment has conditional log moment generating function at most $C_\delta t^2$ for $|t|\le1$ by Taylor's theorem. Iterating over $O(l)$ increments and using exponential Markov gives (3) around the process mean, first under the process and then under the uniform law by the probability comparison. The uniform mean differs from that centre by $o(l)$, since on the uniform law the distance from the empty set is $l$ and the process has expected size $l$. This proves (3).

## From the entropy to a repair

For a set $A$ let $X_A$ have independent fair signs on $A$ and zero elsewhere, and put

~~~math
             F(A)=\mathbb E\, d(X_A,\mathcal C).
~~~

Use the same signs on shared positions to see that $F$ is one-Lipschitz. On $J$ in (2) we have $d(W|_J,\mathcal C)\le l-j$, extending the restriction by zeros. By (2) the mean divergence of its conditional law given $J$ from the independent signs there is at most $\tau l$.

Under independent signs on any $j$ positions, distance to $\mathcal C$ has log moment generating function after centering bounded by $jt^2/8$. Indeed changing one sign changes the distance by at most one. Reveal the signs in order and use $\cosh u\le e^{u^2/2}$ on each conditional increment. By the entropy inequality applied to the negative distance at parameter $t>0$,

~~~math
             \mathbb E F(J)\le l-j+\tau l/t+jt/8 .
~~~

Take $t=\sqrt{\tau}$. Adding back the missing positions changes $F$ by at most $l-j$, so $`\mathbb E F(\mathop{\mathrm{supp}}W)=O(\sqrt{\tau}\,l)`$. The support is uniform on a family of relative size $e^{-o(l)}$. By (3) its mean differs from the unrestricted uniform mean by $o(l)$, using $0\le F\le2l$ on $l$-sets. Send $\tau$ to zero to obtain $\mathbb E F(A)=o(l)$ for uniform $A$. Now (3) and the independent sign concentration give (1). All choices of the family were arbitrary, so a sequence of violating choices is excluded by this same argument.

## A necessary number of changes

One cannot replace the error scale in (1) by an arbitrarily small number of changes. For any fixed $0<a<\ln2$, put $m=\lfloor a l/\ln(n/l)\rfloor$. We have

~~~math
        \Pr\{d(X,\mathcal C)\le 2m\}
                            \le \exp(-(\ln2-a-o(1))l).               \tag{4}
~~~

Indeed for each fixed target there are at most

~~~math
             \sum_{u=0}^m\binom lu\binom{n-l}{u}2^u
                              \sum_{v=0}^{2m}\binom lv
~~~

possible signed inputs within distance $2m$. There are $u$ moved sites and at most $2m$ additional reversals. The log of this bound is at most $m\ln(n/l)+o(l)$ since $m/l\to0$ and $m\ln(l/m)=o(l)$ when $m>0$. Use the term one when $m=0$. Multiply by at most $L$ targets and divide by $L2^l$. This proves (4). The lower scale in (4) and the upper scale in (1) are compatible.
