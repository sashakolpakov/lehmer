# Three ordinary subset sums at one random prime

Choose independent fair binary words $U_0,U_1,U_2$ of length $m$ and evaluate $U_i(x)=\sum_{j=0}^{m-1}u_{ij}x^j$ in the additive cyclic group $C_p$. Choose $p$ independently and uniformly among the primes in $[P,2P)$, where $\log P/m\to a>0$. Count this trial as a success if **there exists** $x\in\mathbb F_p^\times$ of multiplicative order greater than $m^{4/3}$ at which all three sums agree. If $q_m$ denotes its success probability, then

```math
 \lim_{m\to\infty}-\frac{\log q_m}{m}=\min(a,\lambda_*).
```

Here $`\lambda_*`$ is the infimum over nontorsion algebraic units of their limiting triple-coincidence exponent for fair binary words. Its positivity is equivalent to Lehmer's conjecture. Taking $P=2^m$ gives the exponent $`\lambda_*`$ itself. The prime is averaged in this statement; for the elementary lower estimate below it can be prescribed arbitrarily. [Native rate and its relation to Mahler measure](three-ordinary-words-at-every-superlinear-degree-window.md#the-rate-at-one-unit) · [The corresponding test across all cubic-size primes](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md#counting-distinct-prime-fields-with-a-common-return)

There is a version involving **one uniformly sampled multiplier**. Given the prime, choose $x$ uniformly among its eligible multipliers. Write $b_m$ for the probability that the three sums agree at this one $x$. Write $b_m^{\mathrm{dist}}$ for the probability that they agree there and the three original binary strings are pairwise distinct. Then

```math
 \lim_{m\to\infty}\frac{-\log b_m}{m}=\min(2a,a+\lambda_*,\log4),
 \qquad
 \lim_{m\to\infty}\frac{-\log b_m^{\mathrm{dist}}}{m}=a+\min(a,\lambda_*).
```

In particular at $P=2^m$ a uniform positive Mahler gap is equivalent to $b_m\le 2^{-m}e^{-cm}$ for some absolute $c>0$ and all sufficiently large $m$. Each trial uses one prime with $m+1$ bits, one multiplier and three ordinary binary subset sums. Eligibility can be checked by successive modular multiplication through $\lfloor m^{4/3}\rfloor$; this does not require factoring $p-1$.

## Three estimates for the probability

For a fixed nontorsion unit $\alpha$, let $\rho_{3,m}(\alpha)$ be the probability of three equal values in $\mathbb Z[\alpha]$ and $\lambda_3(\alpha)=\lim_m-m^{-1}\log\rho_{3,m}(\alpha)$. Concatenating two triple coincidences gives supermultiplicativity of $\rho_{3,m}$, hence the limit is the infimum of the finite-width exponents. The native estimates can be summarized as $2I(H)\le\lambda_3(\alpha)\le2H$ with $H=\log M(\alpha)$ and $I(H)>0$ increasing for $H>0$. For the upper bound on the exponent, the number of distinct endpoints is at most $e^{mH+O_\alpha(\log m)}$, and a probability on $N$ values has triple coincidence at least $N^{-2}$. For the lower bound expose the first endpoint and apply the one-word maximum-atom bound $e^{-mI(H)}$ to each additional word. Thus the infimum of the triple exponents is positive precisely when the infimum of $H$ is positive. [Endpoint-count and maximum-atom estimates](three-ordinary-words-at-every-superlinear-degree-window.md#the-rate-at-one-unit)

First expose the three words. A zero difference $U_i-U_0$ for $i=1,2$ costs at most $2^{1-m}$ in total. For nonzero differences the probability of any common nontorsion factor over the rationals is at most $`e^{-m\lambda_*+o(m)}`$. Briefly, the possible monic irreducibles of bounded Mahler measure and degree at most $m$ number $e^{o(m)}$, and each has triple-coincidence probability at most $`e^{-m\lambda_*}`$. Above a sufficiently large fixed measure cutoff the first difference has at most $m$ candidate factors, and the third word has to hit a prescribed endpoint at one of them. Its maximum-atom estimate gives an exponent larger than $`\lambda_*`$. A fixed degree-ten Salem unit gives $`\lambda_*\le2\log(1.18)<\log 2`$. [Catalogue, maximum-atom bound and constants](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md#the-exponential-rate)

For every remaining pair of differences remove powers of $T$ and normalize the leading signs. Their common rational factors are cyclotomic. The Sylvester matrix bound gives a total weight of at most $(m-1)\log m$ for common scalar roots over all primes that do not come from their rational gcd, with weight $\log p$ per root. An eligible multiplier at the primes in this theorem has order $k>m^{4/3}$ with $\varphi(k)>m$ for large $m$, by $\varphi(k)\gg k^{9/10}$. A cyclotomic factor of degree below $m$ has index prime to $p$ here and all its roots modulo $p$ have the original order. Thus every eligible root of this remaining pair costs at least $\log P$ in the Sylvester bound. The prime number theorem gives a fraction $O(m\log m/P)$ of possible primes at which the test can pass. Averaging gives $`\liminf -m^{-1}\log q_m\ge\min(a,\lambda_*)`$. [Sylvester matrix bound](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md#a-deterministic-bound-on-accidental-common-roots-at-all-primes)

For the reverse bound fix one nontorsion unit $\alpha$ of degree $d$ and minimal polynomial $F$. The prime ideal theorem in $\mathbb Q(\alpha)$ gives total weight $(1+o_F(1))P$ of scalar roots of $F$ at primes in the interval. This follows by discarding the higher residue degrees and the finitely many primes of bad index from the prime ideal theorem. The total weight lost to orders at most $m^{4/3}$ is $O_F(m^{8/3})=o_F(P)$, since a lost prime divides some nonzero $N(\alpha^j-1)$ with $j\le m^{4/3}$, each prime supplies at most $d$ marks, and $\log|N(\alpha^j-1)|\le d\log2+j\log M(F)$. Consequently a fixed positive fraction of all primes in this interval have an eligible root of $F$ for all large $P$. When the three words agree at $\alpha$, they agree at every such root. This gives $\limsup -m^{-1}\log q_m\le\lambda_3(\alpha)$, and then we take the infimum over fixed sources.

Lastly fix **any** prime in the interval. The number $b(p)$ of eligible multipliers is $p-O(m^{8/3})$ since $\sum_{k\le m^{4/3}}\varphi(k)=O(m^{8/3})$. For each multiplier the coincidence probability of three independent samples in $C_p$ is at least $p^{-2}$ by convexity. The probability of three identical binary words is exactly $4^{-m}$. On every other outcome at least one nonzero difference polynomial survives modulo $p$, so at most $m-1$ multipliers can contribute. Thus

```math
 \Pr(\text{success}\mid p)\ge
 \frac{b(p)}{m-1}\bigl(p^{-2}-4^{-m}\bigr).
```

For $a<\log 2$ this gives $\limsup -m^{-1}\log q_m\le a$. Together with $`\lambda_*<\log2`$, it completes the proof for every $a>0$. This lower bound identifies the exponent of the finite-field contribution without any mixing assumption at an individual multiplier.

## A single sampled multiplier

Uniformly for all primes in this dyad there are $(1-o(1))p$ eligible multipliers. Whenever the three binary strings are not all identical, at most $m-1$ of them can give equality. Conditional on the strings and prime, passing the sampled-multiplier test therefore has probability between $1/(2P)$ and $O(m/P)$ times the indicator for passing the existence test. For pairwise distinct strings this compares the two probabilities within factors $e^{-am+o(m)}$.

The existence test restricted to pairwise distinct strings still has rate $`\min(a,\lambda_*)`$. Indeed removing tuples with a repeated string costs probability at most $3\cdot2^{-m}$, whereas the unrestricted rate is at most $`\lambda_*<\log2`$. This proves the asserted formula for $b_m^{\mathrm{dist}}$. The same comparison applies when just the completely identical triple is removed. Adding its probability $4^{-m}$ gives the three-term formula for $b_m$. Conditioning on pairwise distinct strings gives the same exponent as intersecting with that event, since their probability tends to one.

## Checking the event in one field

The existence test also takes polynomial time per trial without scanning the field. If the two word differences are not both zero, form their monic gcd $G$ over $\mathbb F_p$. Intersect it with $T^{p-1}-1$ by modular powering and a gcd. The resulting squarefree polynomial $J$ has as roots precisely the nonzero common scalar roots. For each $j\le\lfloor m^{4/3}\rfloor$ divide $J$ by $\gcd(J,T^j-1)$, stopping if $J$ becomes constant. The test succeeds if the final degree is positive. All gcds can use powers reduced modulo the current polynomial, whose degree is below $m$. The case of two identically zero differences succeeds whenever the field has an eligible multiplier, as it does eventually in these intervals. This algorithm detects the outcome of a trial; estimating its exponentially small probability is a separate matter.

For a positive finite check take the three width-12 words with differences $L,TL$ in the cubic-prime example, where $L$ is Lehmer's degree-ten polynomial. Across every prime in $[2048,2328)$ the final gcd degree agreed with the exhaustive count of eligible roots. There were 28 roots at 13 primes, including two at $p=2063$. [The three binary strings](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md#counting-distinct-prime-fields-with-a-common-return)

There is also a conditional formulation using ordinary distinct subsets. Choose $p$ uniformly from the primes in $[2^{m-1},2^m)$, choose one uniformly random eligible $x$, and choose three distinct binary strings uniformly without replacement. Condition the **whole experiment** on the first two evaluated sums agreeing. The probability that the third sum agrees as well is

```math
                 \exp[-m\lambda_*+o(m)].
```

To see this, let $D$ be the probability that the first two strings agree in value under this experiment. For any prescribed distinct pair their nonzero difference has at most $m-1$ roots, so averaging over $p,x$ gives $D\ll m2^{-m}$. For the lower bound, first sample the two strings with replacement. Their collision probability at each $p,x$ is at least $1/p$. Subtract $2^{-m}$ for an identical string pair. A positive fraction of the primes are at most $3\cdot2^m/4$ and at those primes the difference is at least $2^{-m}/3$. Conditioning on distinct strings yields $D\gg2^{-m}$. The probability of triple agreement under this sampling law is $b_m^{\mathrm{dist}}/(1+o(1))$. Dividing by $D$ gives the formula. In particular the question can be phrased entirely as the chance of one more match in a prime cycle where two distinct subsets have already met.

One may also obtain a first match without waiting for an exponentially rare event. Draw the prime and the first two distinct strings, and compute the set $R$ of eligible roots of their difference. Retry if it is empty. For this setup the expected number of trials is $O(m)$: in the original experiment $D$ equals the expectation of $|R|/b(p)$, where $b(p)\gg2^m$ and $|R|\le m-1$, and we just proved $D\gg2^{-m}$. Once $R$ is nonempty, draw a uniform $x\in R$ and a fresh third distinct string. Its chance of matching the first two is again $`\exp[-m\lambda_*+o(m)]`$. Indeed on a triple with a common eligible root the selected $x$ is successful with probability between $1/(m-1)$ and one. The retry conditioning divides by a probability between $c/m$ and one. Both changes preserve the exponential rate of the pairwise-distinct existence test. The finite-field gcd test above detects an empty root set, and a split polynomial of degree below $m$ suffices to list the candidates.

For an unconditional bound put $g_m=(\log\log m/\log m)^3$. Expose the first two distinct words. Every nontorsion irreducible factor of their difference is a unit of degree at most $m$ after removing a monomial, and its log measure is at least $c_0g_m$ for large $m$ by Dobrowolski's bound. For a third independent fair word the maximum probability of hitting any specified endpoint at such a factor is at most $\exp[-mI(c_0g_m)]$, where $I(s)=s+O(s^2)$ at zero. Conditioning this third string to avoid the first two changes the upper bound by at most $(1-2^{1-m})^{-1}$. Union over the at most $m-1$ candidate factors. The accidental-prime bound above treats triples without any common nontorsion factor. Together these give $q_m\le\exp[-c m g_m]$ at the exponential prime scale, with an absolute $c>0$ at $P=2^{m-1}$ or $2^m$. The same bound holds, after decreasing $c$, for the conditional probability just described; for the single sampled multiplier $b_m\le 2^{-m}\exp[-c m g_m]$. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401) · [Maximum-atom estimate for one binary word](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Counting alternative subsets after matching two

Draw an $m$-bit prime and two distinct subsets as in the conditional experiment, before imposing any match. For every eligible multiplier $x$ at which this pair agrees, count the other subsets with the same sum. Let $B_m$ be the largest such count, or zero if the pair has no eligible match. Then

```math
        \lim_{m\to\infty}\frac1m\log\mathbb E B_m=\log2-\lambda_*.
```

Indeed the set of possible third subsets that complete a triple in at least one field evaluation is the union of at most $m-1$ such lists. Its cardinality lies between $B_m$ and $(m-1)B_m$. Divide its expected size by $2^m-2$ to obtain exactly the distinct-string existence-test probability. This also proves the version with $`\min(a,\lambda_*)`$ in place of $`\lambda_*`$ at primes on the scale $e^{am}$.

In particular the expected number of alternatives already grows at least as $\exp[(\log2-2\log1.18-o(1))m]$. The open bound is whether this expectation is at most $2^m e^{-cm}$ for some fixed $c>0$. Equivalently, there must exist $t,c>0$ such that $\Pr(B_m\ge 2^m e^{-tm})\le e^{-cm}$ for all large $m$. Markov's inequality gives this tail from the mean with a smaller $t$; conversely split the mean at the threshold and bound $B_m\le2^m$ above it. This criterion concerns the largest fiber containing the two sampled subsets, and directly permits the multiplier to be selected after the pair is known.

## Several smaller prime fields

The same limit holds when the test samples $r=r_m$ distinct primes uniformly without replacement from the dyad and requires a common return at **every** sampled prime. A separate multiplier can be used at each prime, and the same three words are used throughout. Assume $r\ge1$, $r\log m=o(m)$ and $r\log P/m\to a>0$. Then $\log P/\log m\to\infty$. After removing the possible common rational factors as above, the fraction of prime subsets that pass is at most $(C m\log m/P)^r=e^{-am+o(m)}$. Sampling without replacement can only decrease this bound. For a fixed source with eligible-prime fraction at least $\delta_F$, the probability of sampling only eligible primes is at least $(\delta_F/2)^r=e^{-o(m)}$ eventually, since $r$ is negligible compared with the number of available primes.

For any prescribed prime list put $Q=\prod_i p_i$. At each tuple of eligible multipliers the joint endpoint has at most $Q$ values, so triple agreement costs at least $Q^{-2}$ in probability. The number of tuples is $\prod_i b(p_i)$. Off the event of three globally identical words, the count of successful tuples is at most $(m-1)^r$. For $a<\log 2$, this gives success probability at least

```math
 \frac{\prod_i b(p_i)}{(m-1)^r}\bigl(Q^{-2}-4^{-m}\bigr)
 = e^{-am+o(m)}.
```

A polynomial-size version samples $r=\lceil m/(4\log m)\rceil$ distinct primes in $[m^3,2m^3)$. The same order cutoff excludes every cyclotomic common root and only costs $O_F(m^{8/3})$ of the source root weight. The proportion of primes at which a pair with only cyclotomic common factors can pass is $O(\log m/m^2)$, so passing all sampled primes has probability at most $e^{-m/2+o(m)}$ for any such pair. Every fixed source again supplies a positive fraction of eligible primes, at sampling cost $e^{-o(m)}$. Since $`\lambda_*<1/2`$, the decay rate of this experiment is exactly $`\lambda_*`$. In particular a sublinear number of randomly chosen polynomial-size prime fields suffices. Any prescribed list of $o(m/\log m)$ polynomial-size primes with an eligible multiplier per field gives joint triple agreement probability at least $Q^{-2}=e^{-o(m)}$, so that sampling order is necessary for a positive rate.

The conjectural step is a direct bound $q_m\le e^{-cm}$ at one fixed positive $a$, with $c>0$ independent of $m$. The formula determines how such a bound would transfer to all other sampling rates. It does not establish positivity of $`\lambda_*`$.
