# Adding an arbitrary power to a random subset sum on the same sample

We prove a necessary condition for failure of exponential growth. Just above the bit count of the whole set of binary sums, a random sample of positions permits almost all individual powers to be added by changing bits **only on the sample**. Almost every starting word allows this, and one can require that the number of ones increase by exactly one.

There is a dual conclusion. Sample any fixed positive multiple of the bit count. Even after seeing these positions and choosing a different character at each target, bounded phase cost on the sample forces small phases at almost every one of the original positions. This includes sites never sampled.

## The binary statement

Let $n=\lceil\log_2 p\rceil$ at an odd prime and let $x$ have multiplicative order at least $n$. Let $b$ be the least integer for which there are at most $2^b$ distinct sums of subsets of the first $n$ powers. Sample a uniform $k$-set $K$ in $[0,n)$ with successive gaps greater than $g$, either on the line or including the wraparound gap. Take an integer $g\ge0$ with $gk/n\le1-\delta$ for fixed $\delta>0$. The choice $g=0$ imposes no restriction.

For $A\subseteq K$ call $i\in[0,n)$ available if some $A'\subseteq K$ satisfies

~~~math
          |A'|=|A|+1,\qquad
          \sum_{t\in A'}x^t=\sum_{t\in A}x^t+x^i\pmod p .           \tag{1}
~~~

The sets may intersect. In particular, with signs fixed by $A$, the sums of subsets of the signed powers on $K$ with total sign one must include $x^i$. The sign at $t$ is negative on $A$ and positive elsewhere.

**Theorem.** If uniform exponential growth fails, on one sequence with $b\to\infty$ and $b=o(n)$ the following holds. For $k/b\to\lambda>1$ finite and each fixed $\epsilon>0$, except for a fraction at most $e^{-ck}$ of the samples,

~~~math
 \boxed{\displaystyle
  \Pr_{A\subseteq K}\{\text{at least }(1-\epsilon)n
                 \text{ positions are available}\}\ge1-\epsilon .}  \tag{2}
~~~

Here $A$ is uniform, so its membership bits are independent and fair. Moreover for some fixed $\alpha>0$ the conclusion holds simultaneously for every $T\subseteq K$ of size at least $(1-\alpha)k$, using $T$ in place of $K$ for both $A$ and $A'$. The deleted set can depend on $K$. Choose it before drawing the bits.

The same holds with independent bits of fixed bias $q$ if
$\lambda[-q\ln q-(1-q)\ln(1-q)]>\ln2$.

In fact for all but $\epsilon n$ targets the two distributions of sum and size, before and after adding $(x^i,1)$, have total variation distance at most $\epsilon$. Thus one can match the starting and finishing words injectively on a fraction $1-\epsilon$ of the starting words in the fair case, for each such target separately.

For instance one can use $k=\lceil1.01 b\rceil$ and $g=\lfloor0.99 n/k\rfloor$. It would suffice to prove that at every sufficiently sparse eligible input with $b$ large, at least half the samples fail (2) with $\epsilon=1/100$. This combinatorial estimate remains open. On any one sample meeting (2), at least one fixed orientation of the $k$ powers works for the displayed fraction of targets.

## A simultaneous conclusion for characters

Keep the same sequence and now take **any** $k/b\to\lambda\in(0,\infty)$. For $\xi\in\mathbb F_p$ and $\psi\in\mathbb R/\mathbb Z$, put

~~~math
           z_i=\xi x^i/p+\psi\pmod1,\qquad
           E_K(z)=\sum_{t\in K}\|z_t\|^2 ,
~~~

where the norm denotes distance to an integer and residues are represented by integers before division by $p$. For fixed $C,\epsilon>0$, except with probability at most $e^{-ck}$,

~~~math
 \boxed{\displaystyle
      \#\{i\in[0,n):\ \exists\,\xi,\psi\text{ with }
                   E_K(z)\le C,\ \|z_i\|\ge\epsilon\}\le\epsilon n .} \tag{3}
~~~

The same count over $i\in K$ is at most $\epsilon k$. All frequencies and offsets can be selected **after** observing $K$. In particular the [squared row test](the-squared-mass-of-cyclic-phases-on-a-sparse-sample.md#a-test-using-differences-of-exponents) allows completely adaptive row frequencies and applies at every fixed positive sampling multiple. For that test take $\psi=0$ and $\xi=a_s x^{-s}$ at row $s$. No union bound over the choices of the $a_s$ is required.

Equivalently, up to changing constants one can use the cost $|K|-|\sum_{t\in K}\exp(2\pi\mathrm i\xi x^t/p)|$ and measure each phase relative to the argument of the sum. Rotate to make the sum real positive and use $`1-\cos(2\pi u)\ge8\|u\|^2`$. Conversely for bounded $E_K$ the modulus deficit is bounded by $2\pi^2 E_K$, and the angle of the rotated sum in turns is $o(1)$ by Cauchy–Schwarz.

For the proof we use entropy of independent digits and marginal entropy gains. The proof of (3) will also allow a small fixed fraction of arbitrary deletions from $K$.

## Entropy after keeping a random fraction

We work on the [long reductions at small units](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes), with $\beta$ a lifting unit of degree $d$, $H=\ln M(\beta)$ its log measure and

~~~math
        H\to0,\qquad M=nH,\qquad d\ln(6n)=o(M),\qquad
                       M/k\to\rho=\ln2/\lambda .
~~~

Each fixed bounded integer digit alphabet has the same equalities on the powers at the unit and at the prime eventually. Indeed for differences with coefficients bounded by $B$ the absolute norm, if nonzero, is at most $(Bn)^d e^M<p$. Include a size coordinate, so the site vector at the unit is $v_i=(\beta^i,1)$ and at the prime it is $(x^i,1)$. For any fixed alphabet, even allowing two digits to be added at one site, the number of possible readings on the entire interval is at most $e^{M+o(k)}$ by the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget), including a factor $O(n)$ for the size.

Fix a law $\pi$ on finitely many integers, with entropy $h$ in nats, and always use independent digits $X_i$ of this law. For a set $T$ write

~~~math
                 f(T)=\mathsf H\left(\sum_{i\in T} X_i v_i\right).
~~~

Choose $T$ as a uniform $m$-subset of $K$ with $m/k\to\tau\in(0,1)$. The following estimate uses the spacing of the **original** sample. If $\tau h>\rho$, for every fixed $\zeta>0$,

~~~math
             \Pr_{K,T}\{f(T)< M-\zeta k\}\le e^{-c_\zeta k}.          \tag{4}
~~~

Here is a proof, including the role of Shannon entropy for biased bits. Otherwise condition on an exceptional family of pairs with relative size $e^{-o(k)}$ on a subsequence. Record the active flag $F_i=\mathbf1_{i\in T}$. At active sites draw the digits, and then draw $X'$ independently conditional on the same reading, using the same law. Inactive sites carry no digits. The differences have zero total reading. Order $K$ uniformly and call the resulting word of positions, flags and both digits $W$. Write $L_j$ for the number of allowed $j$-sets with the same spacing threshold. By the chain rule,

~~~math
 \mathsf H(W)=\ln(k!L_k)+\ln\binom km+2mh-\mathbb E f(T)-o(k).
                                                                        \tag{5}
~~~

Indeed the common reading is determined by either digit list, and after revealing it the two lists are independent. Each of the two marginal lists has the original product law given the positions and flags.

Use the [exchangeable block estimate for spaced positions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-bound-with-random-colours-and-several-multipliers). Given the full short prefix $P$, mark letters with conditional next-letter probability at least $\alpha/n$. Let $I=I(P)$ consist of positions with any marked active letter having distinct digits. For the next short block and the suffix of length $j$ one obtains a conditional mutual information of at least

~~~math
                    H\mathbb E|I|-o(k).                             \tag{6}
~~~

In detail (5) gives entropy at least $k\ln n-O(k)$ and there is a fixed number of letters per position. Both parts determine the scalar block sum $\sum (X_i-X'_i)\beta^i$ given the prefix, using zero differences at inactive letters. We may drop the size coordinate here. Its conditional entropy is $O(k)$ by the full entropy deficit. Each marked nonzero difference has a nonzero multiplier in a fixed finite list of **integers**. Thus each site in $I$ supplies rank one in the [independent probe estimate (3)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes), exactly as in the [bounded digit comparison](continuing-the-return-probability-through-a-complex-neighborhood.md#a-return-estimate-for-bounded-digits). These results give (6) with arbitrarily small relative losses on further subsequences. In this argument $o(k)$ for the block comparisons uses diagonal selection, taking $\alpha$ small first and then the block parameters, with $k-j=o(k)$ and $\alpha\to0$ sufficiently slowly.

Write $u=\mathbb E|I|/n$. The expected number of active suffix slots with positions in $I$ is $mu+o(k)$. Indeed conditional on the full ordered positions, the flags have average divergence $o(k)$ from independent Bernoulli variables of mean $m/k$, since conditioning on their total costs $O(\ln k)$ and the family restriction costs $o(k)$. Giving the prefix symbols costs $O(k-j)$ more. Pinsker and Cauchy–Schwarz, followed by the [conditional position estimate (7)](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-bound-with-random-colours-and-several-multipliers) with both signs of the indicator of $I$, give the assertion. Likewise, on these slots the expected sum of $-\ln\pi(X'_i)$ is $muh+o(k)$. Given all positions and flags the second digits have product law. Revealing the prefix again costs $O(k-j)$, so the sum of the individual marginal divergences is $o(k)$ in expectation. Apply Pinsker to the bounded log weights on the support.

Charge the prefix and block together at most $(k-j)(\ln n+O(1))$, the suffix positions at most $\ln(j!L_j)$ and its flags at most $k h_2(m/k)$, where $h_2$ is binary entropy in nats. By the spacing count ratio and Stirling these sum to at most $\ln(k!L_k)+o(k)+\ln\binom km$. The first digits cost at most $mh$ by their cross entropy. Outside $I$ the second digits equal the first on marked letters. Unmarked letters have probability $O(\alpha)$ per suffix slot, so flags and exceptional symbols there cost $o(k)$. On $I$ use the second-digit log weights just estimated. Subtract (6) and compare with (5) to obtain

~~~math
                 \mathbb E f(T)\ge (1-u)mh+u M-o(k).
~~~

This contradicts the exceptional family and proves (4). Without the threshold assumption the proof gives the same lower tail bound with $\min(mh,M)$ replacing $M$.

## Which sites can appear next

Expose the members of $K$ in a uniform random order, and denote the prefix set of length $j$ by $K_j$. Call a site free at this step if it can be added to $K_j$ respecting spacing and distinctness. Fix $0<\tau<\tau'<1$. Except on an event of probability $e^{-\Omega(k)}$, at all steps $\tau k\le j\le\tau'k$, the current prefix satisfies

~~~math
         \Pr\{K_{j+1}\setminus K_j=\{y\}\mid K_j\}
                       \ge c_{\delta,\tau'}/n
                    \qquad\text{for every free }y.                 \tag{7}
~~~

The conditional probability is the original one before imposing any exceptional event.

First, with probability $1-e^{-\Omega_\delta(k)}$ the completed set leaves at least $a n$ sites free for some $a>0$ depending only on $\delta$. To see this on the circle, designate one of the $k$ sites uniformly. The gaps starting there are $g+1$ plus a uniform weak composition of $n-k(g+1)$ into $k$ parts, by translation invariance and counting. On the line subtract $g+1$ from the $k-1$ internal gaps, using the free lengths at the two ends as two more parts. This is a uniform weak composition of $n-1-(k-1)(g+1)$ into $k+1$ parts. In either case the total $L$ is at least $\delta n/2$ eventually. The parts have the law of independent geometric variables on the nonnegative integers, each of mean $L/d_0$ for $d_0$ parts, conditioned on total $L$. This conditioning has probability $e^{-o(k)}$ by the composition count and Stirling, since $\ln n=o(k)$ on the chosen sequence. Each part exceeds $3n/k$ with probability bounded below in terms of $\delta$. By the independent lower tail bound, except with exponentially small probability a positive fraction of internal gaps have at least this excess. Each then leaves at least $n/k$ free sites.

By conditioning and Markov, except with exponentially small probability at every step in the stated range at least half of the completions leave $an$ sites free. A union bound over the steps suffices. For such a prefix take a free $y$ and count these good completions, which each use $m_0=k-j$ additional sites. We compare them with all completions containing $y$. For a good completion missing $y$ there are at most two conflicting sites within distance $g$, and none are in the prefix.

* With no conflict, replace any one of the $m_0$ added sites by $y$. There are at most $n$ inverse choices.
* With one conflict, replace it by $y$. There are at most $2g+1$ inverse choices.
* With two conflicts, remove both, add $y$ and add any previously free site farther than $g$ from $y$. There are at least $an/2$ choices eventually. There are at most $m_0(2g+1)^2$ inverse choices.

In every case the ratio of source count to the number of completions containing $y$ is $O_{\delta,\tau'}(n/k)$. This includes the trivial case of completions already containing $y$. Thus the chance of containing $y$ is at least a constant times $k/n$. Divide by $m_0$ to prove (7).

There is also a useful reverse count. Given the entire set $K$ and any $B=B(K)$ of size at least $\eta n$, with probability bounded below in terms of $\eta,\tau'$ a positive fraction of $n$ members of $B$ are still free at time $\lfloor\tau'k\rfloor$. Indeed each site has at most two blockers in $K$, counting the site itself if present. Both are absent from a uniform prefix of that length with probability at least $(1-\tau')^2/2$ eventually. Use the expectation of the count and the bound $n$ on it. All those sites were also free at each earlier step.

## Marginal entropy and the unsampled positions

Suppose $h>\rho$ and $\pi(0),\pi(1)>0$. For any $T$ let $P_T$ denote the law of the reading and set

~~~math
         D_i(T)=d_{\rm TV}(P_T,P_T+v_i).
~~~

Adding independent digits can only decrease this distance, by convolution. If $i\notin T$, then

~~~math
 f(T\cup\{i\})-f(T)\ge
 \frac{2\pi(0)\pi(1)}{\pi(0)+\pi(1)}\,D_i(T)^2.                      \tag{8}
~~~

Indeed the left side is the information the new reading gives on the fresh digit. Write it as the mean relative entropy of the translated laws with respect to their mixture, keep the terms for digits zero and one, and apply Pinsker. The two distances from the mixture sum to at least $D_i(T)$, giving (8) by Cauchy–Schwarz.

We prove that for each fixed $0<\eta<1$ some $\alpha,c>0$ give, with probability at least $1-e^{-ck}$ over $K$, **simultaneously** for every $T\subseteq K$ missing at most $\alpha k$ sites,

~~~math
 \begin{aligned}
     \#\{i\lt n:D_i(T)>\eta\}&\le\eta n,
  \\ \#\{i\in K:D_i(T\setminus\{i\})>\eta\}&\le\eta k .
 \end{aligned}                                                        \tag{9}
~~~

All site indices here are nonnegative. In particular the second estimate permits us to exclude the target itself from the available summands.

Choose $\rho/h<\tau<\tau'<1$ and put $j_0=\lceil\tau k\rceil$, $j_1=\lfloor\tau'k\rfloor$. Call an addition at step $j$ a hit if the next site $i$ has $D_i(K_j)>\eta$. For any fixed $\gamma>0$ the chance of $\gamma k$ or more hits from step $j_0$ through $j_1-1$ is exponentially small. Indeed each costs a fixed positive amount by (8), while (4) at $j_0$ and the upper bound on $f(K)$ leave less than that total except with exponentially small probability.

For each fixed $\theta>0$ there is also exponentially small probability that at **every** such step at least $\theta n$ free sites have $D_i(K_j)>\eta$. When this condition and (7) both hold, the conditional hit probability is at least $u=c_{\delta,\tau'}\theta>0$. Count an automatic hit at steps where either test fails. Both tests concern only the present prefix. The expectation of the exponential of minus this modified count is at most $(1-u(1-e^{-1}))^{j_1-j_0}$ by conditioning successively. Thus except with exponentially small probability there are at least $u(j_1-j_0)/2$ modified hits. Now use (7) and the preceding bound on actual hits.

If the first inequality in (9) fails, fix a witnessing $T$ and its set of bad targets as functions only of $K$. The chance given $K$ that $K_{j_1}\subseteq T$ is at least

~~~math
              ((1-\tau')/2)^{\alpha k}
~~~

for $\alpha<(1-\tau')/2$, by putting each missing site after $j_1$. Given this event the prefix is a uniform $j_1$-subset of $T$. Each bad target still has at most two blockers in $T$. The reverse count therefore leaves at least $\theta n$ bad targets free with probability bounded below, for some fixed $\theta>0$ depending only on $\eta,\tau'$ and independent of small $\alpha$. For example, each target remains free with probability at least $(1-\tau')^2/8$ for large $k$. By monotonicity of $D_i$ the same targets qualify at every earlier step. The exponential bound just proved absorbs the cost of avoiding the missing sites if $\alpha$ is chosen sufficiently small.

For the second inequality in (9), take also $\alpha<\eta/2$. Given the same avoidance event, at least $\eta k/2$ bad sites belong to $T$ and a uniform ordered sample of $j_1$ sites is drawn from $T$. The expected number of bad sites in the last $j_1-j_0$ slots is at least $\eta(j_1-j_0)/2$. With probability bounded below at least half this number occur. Every one produces a hit since just before it is drawn the prefix is a subset of $`T\setminus\{i\}`$. The hit bound again absorbs the cost of avoidance. This proves (9).

For a binary law, the chance that the translated reading lies outside the original support is bounded by $D_i(T)$. Average the first inequality of (9) over targets, getting failure probability at most $2\eta$, and apply Markov with $2\eta<\epsilon^2$ to obtain (2), even with $T$ replacing $K$ in the choice of both words. For fair bits one can pair up the two lists of words at each common reading up to the smaller multiplicity, giving the asserted injective matching.

## Testing every character at once

For any $\rho$ choose $\pi(0)=3/4$ and $\pi(a)=1/(4L)$ for $1\le a\le L$, taking the fixed integer $L$ large enough to have $h>\rho$. With $e(u)=\exp(2\pi\mathrm i u)$ its characteristic function $\varphi(u)=\sum_a\pi(a)e(au)$ satisfies

~~~math
             |\varphi(u)|\ge \exp(-C_L\|u\|^2).
~~~

Indeed its modulus is at least $1/2$ and $`1-\Re\varphi(u)\le 2\pi^2 L^2\|u\|^2`$. Test the two laws against the character of frequency $(\xi,\psi)$ to obtain

~~~math
          2D_i(T)\ge |1-e(z_i)|\prod_{t\in T}|\varphi(z_t)|
                    \ge 4\|z_i\|\exp(-C_L E_T(z)).                  \tag{10}
~~~

Choose $\eta<\min(\epsilon,2\epsilon e^{-C_L C})$ in (9). This proves (3) and the version on $K$ even with $E_T$ in place of $E_K$ for each allowed deletion set. The exceptional targets can depend on $T$. In the second inequality of (9) one can even omit the term at the target from the energy. The same proof works with any additive character at the lifting unit, since all the relevant equality tests coincide.

The use of the entropy of the digit law in (4) allows a fixed alphabet wide enough for each sampling multiple. In (10) a single exceptional set from total variation controls every character, regardless of the size of that alphabet or the number of characters tested.
