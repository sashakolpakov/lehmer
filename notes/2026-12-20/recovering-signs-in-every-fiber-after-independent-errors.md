# Recovering signs in every fiber after independent errors

## A bound on the whole sample

Let $p$ be an odd $n$-bit prime and $x$ a multiplier of order at least $n$. Choose any $m$ distinct positions $I$ among the first $n$, with $y_i=x^i$. Use the [local bound](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle)

~~~math
 \gamma=\min\big(\{1/100\}\cup
   \{\ln M(\beta):\beta\text{ a nontorsion algebraic unit},
      \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod p\}\big),
~~~

where $P_\beta$ is the minimal polynomial. Take $0<s\le\gamma$ with $s\to0$, $M=ms\to\infty$. Alternatively work at a nontorsion unit $\beta$ with $s=\ln M(\beta)\to0$, using $y_i=\beta^i$ or a prime reduction preserving binary equalities on $I$ as in the [varying rank estimate (3)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes). Here $M$ without an argument always means $ms$.

For $k/M\to\lambda\in(0,\infty)$ take a list $w$ of $k$ positions sampled uniformly with or without replacement. For each target $u$ form the fiber

~~~math
      \mathcal C_w(u)=\left\{z\in\{-1,1\}^k:
                              \sum_{j=1}^k z_j y_{w_j}=u\right\}.
~~~

Put $h(t)=-t\ln t-(1-t)\ln(1-t)$. The observation $Y_t$ of $z$ reverses the sign in every slot independently with probability $t$.

**Theorem.** Fix $0<t<1/2$ with $\lambda h(t)<1$. For every $\epsilon>0$ there is $c>0$ such that, except on a fraction at most $e^{-ck}$ of the lists, the following holds **simultaneously for every target**. There is a rule $f_{w,u}$ with

~~~math
     \boxed{\displaystyle
       \sup_{z\in\mathcal C_w(u)}
       \Pr\big(d_{\rm Ham}(f_{w,u}(Y_t),z)>\epsilon k\mid z\big)
                            \le e^{-ck}.}                              \tag{1}
~~~

Only nonempty fibers need be considered. Distance is the number of unequal slots. The rule can be deterministic and its output can be required to belong to the fiber. It need not be efficient. A further balance condition or any other restriction on the possible inputs is allowed. The [application to two signings on the same list](the-hidden-sign-at-one-fifth-noise-and-twice-the-crossing.md) gives a matching threshold for the recovery of a single hidden sign on the sequence forced by failure of growth.

The proof has two parts. A rank estimate controls the residual entropy for arbitrary input probabilities. To pass to the maximum in (1) we allow the error law itself to change at sublinear relative entropy cost.

## Conditional entropy for arbitrary input probabilities

Use $\mathsf H$ for Shannon entropy in nats and $D$ for relative entropy. We now allow **any** joint law of lists $W$, input signs $X$ and observed signs $Y$ with

~~~math
 \begin{aligned}
   k\ln m-\mathsf H(W)&=o(k),
   \\ \mathbb E D\big(\mathcal L(Y\mid W,X)\ \Vert
                    \ \mathcal L(Y_t\mid X)\big)&=o(k).
 \end{aligned} \tag{2}
~~~

In the second line the reference law is the independent flip law. Let $U=\sum_j X_j y_{W_j}$ be given to the observer. We claim

~~~math
       \boxed{\displaystyle
          \mathsf H(X\mid W,U,Y)\le (kh(t)-M)_+ +o(k).}                \tag{3}
~~~

In particular the input can be selected arbitrarily after seeing the list.

Fix a positive integer $r\ge2$. Given $W,U,Y$ draw $r$ independent realizations of the conditional input law. Randomly permute all slots together and let $V$ be the resulting word of letters $(i,y,z_1,\ldots,z_r)$ giving position, observation and input signs. It is exchangeable. Conditioning also on the permutation and $U$ for the signs gives

~~~math
       \mathsf H(V)\ge k\ln m-o(k)+r\mathsf H(X\mid W,U,Y).
                                                                        \tag{4}
~~~

Indeed even the permuted positions have entropy at least $\mathsf H(W)$. Give each letter value $(z_2-z_1,\ldots,z_r-z_1)y_i$. The total value is zero for each word regardless of the target.

Use a short prefix $A$ of length $b$ and let $\pi$ be the law of the next letter given $A$. Mark letters with probability at least $a/m$ in $\pi$, at small fixed $a>0$. At position $i$ let $d_i$ be the rational rank of the vectors $(z_2-z_1,\ldots,z_r-z_1)$ of the marked letters. Write $\bar d=m^{-1}\sum_i d_i$. The [block and rank bounds (6)–(7)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) give

~~~math
     \mathsf H(V)\le k\mathbb E\mathsf H(\pi)
                      -M\mathbb E\bar d+\eta M+O_r(b)+o(M) .          \tag{5}
~~~

We specify why those bounds apply here. The one-letter conditional entropies are nonincreasing and lie between $\ln m-O_r(1)$ and $\ln m+(r+1)\ln2$ through half the word by (4). As in the cited proof, take a block of length $l$ after the prefix with $b+l\le k/2$, $b/l\le\kappa$, $l/M$ bounded below at fixed parameters and conditional entropy drop at most $\kappa$ across it. The block sum is determined by either the block or the suffix given the prefix. Its conditional entropy is therefore $O_r(M)$ by (4) and subadditivity. The independent probe comparison uses this bound, exchangeability and the entropy drop. Repeated positions cause no change. The possible integer vectors form a fixed finite set, and the marked ones have representatives of the required mass, so their ranks give precisely the charge in (5). For fixed $r,a,\eta$ we may take $\kappa$ arbitrarily small and pass to a further subsequence of any subsequence, as in the probe bound.

## The number of signs one needs to specify

Let $\mu(i)$ be the position marginal of $\pi$ and $p_{ij}$ the conditional probability in $\pi$ of $z_j\ne y$ given position $i$. Values at zero-mass sites are immaterial. For each $j$,

~~~math
  \mathbb E\left[D(\mu\Vert{\rm Unif}(I))
        +\sum_i\mu(i)D({\rm Bern}(p_{ij})\Vert{\rm Bern}(t))\right]
                           \le O_r(b/k)+o(1).                        \tag{6}
~~~

Indeed the word of positions and the error bits of replica $j$ has divergence $o(k)$ from the product of uniform positions and independent Bernoulli errors. This follows from (2), since each replica has the original joint law with the observation, and the common random permutation can only decrease divergence to the permutation-invariant reference. Conditional on its own prefix, the expected remaining divergence is at most $o(k)$ by the chain rule. Giving the other parts of the prefix costs at most $(r+1)b\ln2$ extra in mutual information. Relative entropy to a product dominates the sum of marginal divergences. All remaining letters have the same conditional law given $A$, proving (6).

Consequently $\mu$ approaches uniform in expected total variation as $\kappa$ decreases, and each $h(p_{ij})$ approaches $h(t)$ in expected $\mu$-mean absolute difference, by Pinsker's inequality and continuity. No independence of the different replicas at a site is needed.

At position $i$ the marked sign vectors lie in a linear space of dimension at most $d_i+1$, by taking the inverse image of the span of their differences. Choose at most $d_i+1$ coordinates whose projection is injective on that space. After giving $y$, specify the error bits in those coordinates. This determines all the signs for a marked letter. For an unmarked letter send also the full vector. The unmarked mass is at most $2^{r+1}a$, so specifying the exception indicator and the extra signs costs $O_r(a\ln(1/a))$ in entropy. The projected error bits can be charged at their marginal entropies given the position, without conditioning on the indicator. Hence

~~~math
       \mathbb E\mathsf H(\pi)
             \le \ln m+\ln2+(1+\mathbb E\bar d)h(t)+o(1)             \tag{7}
~~~

in the successive limits at fixed $r$. Here we used (6) for all $r$ coordinates to allow the choice of projection to vary with the prefix and position.

Combine (4), (5) and (7), letting the prefix fraction, $\eta$ and $a$ go to zero in the permitted order. Since $0\le\bar d\le r-1$, we obtain

~~~math
  r\mathsf H(X\mid W,U,Y)
            \le k(\ln2+h(t))+(r-1)(kh(t)-M)_+ +o_r(k).
~~~

First let $k$ grow and then let $r$ grow. This proves (3).

## Recovering one sign without its own observation

Under (2) with $\lambda h(t)<1$ let the observer of slot $j$ see $W,U$ and **all other** observed signs. We claim the mean of the optimal error probabilities over the $k$ slots tends to zero.

Choose a fixed $0<\delta<1$ so small that $t'=(1-\delta)t+\delta/2$ still satisfies $\lambda h(t')<1$. Independently erase each observation with probability $\delta$. Replacing erased signs by independent fair signs and hiding the erasure pattern gives a channel satisfying (2) at $t'$ by data processing. Thus by (3) the expected residual entropy given the retained observations and their locations is $o(k)$.

For a uniform random ordering of slots let $F_l$ be the first $l$ slots and $j_l$ the next one. Put $C_l=(W,U,F_l,j_l,Y_{F_l})$ and $f_l=\mathsf H(X\mid W,U,F_l,Y_{F_l})$. The $f_l$ decrease. Their binomial average at retention probability $1-\delta$ is $o(k)$, so $f_{l_0}=o(k)$ at $l_0=\lceil(1-\delta/2)k\rceil$ by concentration. Now

~~~math
  \begin{aligned}
      \sum_{l=l_0}^{k-1} I(X;Y_{j_l}\mid C_l)&=f_{l_0}-f_k=o(k),
     \\ \sum_{l=0}^{k-1}\mathbb E D\big(
        \mathcal L(Y_{j_l}\mid X,C_l)\ \Vert
                  \ {\rm BSC}_t(X_{j_l})\big)&=o(k).
  \end{aligned}                                                       \tag{8}
~~~

The second line is the chain rule in random order in (2), writing $\mathrm{BSC}_t(z)$ for the one-sign flip law at $z$. In the first line $j_l$ gives no extra information before observing its sign, and after observing it the order within the retained set is irrelevant.

For uniform $l$ in the last $k-l_0$ steps the two lines of (8) and Pinsker's inequality imply

~~~math
    \mathbb E\left|\Pr(Y_{j_l}=1\mid C_l)
               -t-(1-2t){\bf1}_{X_{j_l}=1}\right|=o(1).
~~~

Thresholding the conditional probability at $1/2$ recovers the input sign with error $o(1)$ since $t<1/2$. The tested position is uniform and the rule ignores its observation. Revealing every other observation can only improve the optimal error. This proves the claim even for the dependent errors in (2).

## A single rule for all inputs

We prove (1) first with unrestricted output, requiring each predicted sign to ignore its own observation. Suppose it fails. On a subsequence there are numbers $c_k\downarrow0$ such that at least an $e^{-c_k k}$ fraction of lists have some target for which **every** deterministic rule of this kind has a worst input with probability of more than $\epsilon k$ errors at least $e^{-c_k k}$. Fix one such target for each of these lists.

At a fixed bad list and target consider any random mixture of the rules. The coordinatewise majority rule of the mixture, breaking ties deterministically, is another permitted deterministic rule. Choose a worst input for this majority rule and condition its independent noise on the event of more than $\epsilon k$ majority errors. This changes the noise law by at most $c_k k$ in relative entropy. For each observation in this event the mixture makes at least $\epsilon k/2$ errors in expectation since every majority error has error probability at least one half in the mixture.

The finite minimax argument now gives a law of $X,Y$ on this list and target for which **every** rule has expected distance at least $\epsilon k/2$ and the expected conditional divergence of the noise is at most $c_k k$. In detail, the adversary has finitely many choices of an input and an event of probability at least $e^{-c_k k}$ on which to condition. The vectors of normalized expected distances against all rules have convex hull intersecting the orthant where every coordinate is at least $\epsilon/2$. Otherwise a strictly separating functional must have nonnegative coefficients, and normalizing them gives a mixture contradicting the preceding paragraph. Use the mixture of adversarial choices in this intersection. Conditional on a given input, convexity of divergence preserves the bound.

Choose $W$ uniformly among the bad lists and apply this construction conditionally on $W$. The position entropy is at least $k\ln m-c_k k-O(k^2/m)$, also for sampling without replacement since $k=o(m)$. Both hypotheses (2) hold. The result of the previous section gives predictions ignoring each slot's own observation with expected distance $o(k)$, a contradiction.

Finally use that result with tolerance $\epsilon/2$ and project the predicted vector to a nearest member of the given fiber. Distance to the true input increases by a factor at most two. This gives (1). The version in which each prediction ignores its own observation holds before this last projection.
