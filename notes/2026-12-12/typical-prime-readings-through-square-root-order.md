# Typical prime readings at square-root and near-linear sampling orders

At width $m$ select $k$ distinct primes in $[P,2P)$, where $P=m^3$. Conditional on the primes, independently select $x_i$ uniformly from the multipliers of order greater than $m^{4/3}$ at $p_i$. For an ordinary fair binary word let $\mu$ denote the law of its $k$ readings, in the additive group of size $Q=\prod_i p_i$. There exist absolute constants $c,C>0$ such that whenever $1\le k\le c\sqrt{m/\log m}$, with probability at least $1-Ckm/P$ over the multipliers,

```math
             \max_y|Q\mu(y)-1|\le e^{-c m/k}.                               \tag{1}
```

In particular the triple agreement probability in any of these environments is $Q^{-2}(1+O(e^{-cm/k}))$. The constants are uniform over the original choice of primes. The mechanism is a bound on how well a sparse polynomial's value at the final mark can be predicted from its other evaluations. The predictor can use an arbitrary function.

## Tests that distinguish any active coordinate

Put $D=\lfloor m/4\rfloor$ and $L=\lceil 12k\rceil$. Use the family $\mathcal C$ of signed polynomials on exactly $L$ positions in $0,\ldots,D-1$, each nonzero coefficient being $1$ or $-1$. For large $m$ its size $M=2^L\binom DL$ exceeds $(2m^3)^{k-1}m^3$ uniformly in the stated range. Indeed $L\le12\sqrt m$ and $D/L\ge m^{1/2-o(1)}$, and $\binom DL\ge(D/L)^L$. Two distinct members remain distinct over each prime in the dyad.

Fix $i$ and all the other labels. Use all the other readings to partition $\mathcal C$ into fibers $B$, with weights $\pi_B=|B|/M$. For a proposed target $x$ at $p_i$ let $p_{B,x}(z)$ denote the probability of value $z$ for uniform $C\in B$. Define the conditional collision probability $S(x)$ by

```math
                 S(x)=\sum_B \pi_B\sum_z p_{B,x}(z)^2 .
```

The total contribution from drawing the identical polynomial twice within its fiber is $\sum_B\pi_B/|B|\le Q/(p_i M)\le m^{-3}$. For two distinct polynomials the degree bound gives at most $D-1$ possible roots of their difference. The number $n_{p_i}$ of eligible choices is at least $p_i-1-O(m^{8/3})\ge p_i/2$ for large $m$, by summing all order counts through $m^{4/3}$. Thus $\mathbb E_x S(x)\le m^{-3}+2D/p_i$. The maximum success probability of predicting $C(x)$ from its other readings is at most $\sum_B\pi_B\max_z p_{B,x}(z)\le\sqrt{S(x)}$. With failure probability $O(m/P)$, this success probability is strictly less than $1/2$, by Markov's inequality. A union bound makes this true for every coordinate with failure probability $O(km/P)$.

It follows that for each such environment, each coordinate $i$ and every subset of $\mathcal C$ containing at least half its members, the subset contains $C,C'$ with equal other readings and different $`i`$th readings. Otherwise assign to each occupied fiber the unique target value realized within the subset, obtaining a predictor with success at least $1/2$. This statement holds simultaneously over all subsets, including subsets subsequently chosen using all the marks or a Fourier character.

## Energy of a nonzero Fourier character

Let the nonzero character have coefficients $a_i\in\mathbb F_{p_i}$. Let $v_j\in[-1/2,1/2)$ be the real lift of $\sum_i a_ix_i^j/p_i$ modulo one, for $0\le j<m$, and set $E=\sum_j v_j^2$. For uniform $C=\sum_l c_l T^l$ in $\mathcal C$, symmetry of its signs gives

```math
   \mathbb E_C\sum_{j=0}^{m-D-1}\left|\sum_l c_l v_{j+l}\right|^2
       =\frac{L}{D}\sum_{j=0}^{m-D-1}\sum_{l=0}^{D-1}v_{j+l}^2\le L E .
```

If $E=0$, every polynomial has zero energy here. Otherwise Markov gives a subset of at least three quarters of the polynomials whose energy is at most $4LE$. Choose an active coordinate $i$ and a separating pair $C,C'$ in this subset. For $R=C-C'$, the left-hand filtered phase reduces modulo one to $a_i R(x_i)x_i^j/p_i$. The square of its distance to the nearest integer is bounded above by the square of the real filtered sum. The squared triangle inequality gives

```math
   \sum_{j=0}^{m-D-1}\left\|a_i R(x_i)x_i^j/p_i\right\|^2\le16 L E .
```

Since $a_iR(x_i)\ne0$ in the prime field and the multiplier has high order, the one-base incomplete exponential sum estimate on this interval gives a uniform lower bound $c_1m$ for the left side. This follows by summing $`1-\cos(2\pi u)\le2\pi^2\|u\|^2`$ and using cancellation. The interval length and the projected order both exceed $p_i^{1/5}$ for large $m$. [Bourgain, *Mordell type exponential sum estimates*, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

Thus $E\ge c_2m/k$ for every nonzero character. Its binary Fourier coefficient has modulus $\prod_j|\cos(\pi v_j)|\le\exp(-2E)$. Multiplying the bound by $Q\le(2m^3)^k$ in Fourier inversion proves (1) for a sufficiently small absolute constant in the dimension restriction.

## Triple agreements at the target sampling order

Take $k\sim t m/\log m$ for fixed $t>0$, retaining any specified distinct primes and independent uniform eligible multipliers. For each fixed $\delta>0$, outside a set of multiplier choices of probability at most $2e^{-\delta m}$, the width-$`m`$ triple agreement probability obeys

```math
       \sum_y\mu(y)^3\le\exp[-(\gamma(t)-2\delta-o(1))m],\qquad
       \gamma(t)=\min(\log2,2t)+\min((\log2)/2,2t).                         \tag{2}
```

At the adaptive sampling parameter $t=1/4$, the rate given here is $(1+\log2)/2=0.84657\ldots$, while the logarithm of the number of multiplier tuples divided by $m$ tends to $3/4$. The margin before the arbitrarily small loss in (2) is $0.09657\ldots$. More generally $\gamma(t)>3t$ for $0<t<(\log2)/2$. Thus the sum of agreement probabilities over all choices satisfying (2) decays exponentially whenever $\delta$ is sufficiently small in this range. This leaves the contribution of the exceptional choices.

For the proof let $H_n$ be the two-word agreement probability for a fixed environment and input width $n\le m$. Any two distinct binary words produce a nonzero difference of degree less than $n$ over every prime in the dyad. As the multipliers are independent and $n_p\ge p/2$, root counting gives

```math
                 \mathbb E_x H_n\le 2^{-n}+(2n/P)^k.
```

Apply Markov at $e^{\delta m}$ times this bound for $n=m$ and $n=h=\lfloor m/2\rfloor$. In any fixed environment two independent width-$`h`$ blocks yield the length-$`2h`$ endpoint, with the second block multiplied in each coordinate by the corresponding $x_i^h$. These nonzero factors permute the additive group. Cauchy–Schwarz on the two endpoint laws therefore bounds each point probability by $H_h$. A possible final digit preserves this upper bound. Since $\sum_y\mu(y)^3\le (\max_y\mu(y))H_m$, equation (2) follows. No assumption about the splitting of a fixed polynomial was used.

## Exceptional environments in a linear number of bits

For comparison, let the distinct primes themselves be chosen uniformly without replacement in the same dyad, and take $k\sim t m/\log m$ with $t>0$ fixed. Let $R_m=Q^2\sum_y\mu(y)^3$ be the relative triple agreement probability. For every fixed nontorsion algebraic unit with minimal polynomial $F$ and native triple agreement exponent $\lambda_3(F)$,

```math
        \liminf_{m\to\infty}\frac1m\log\mathbb E R_m
             \ \ge\ \max\{0,3t-\lambda_3(F)\}.                              \tag{3}
```

The prime ideal theorem at the fixed field and the bound on primes supporting order at most $m^{4/3}$ give a positive fraction of primes in the dyad with an eligible scalar root of $F$. Sampling all $k$ primes from them costs at most $\exp(O_F(k))$ in inverse probability, since $k=o(P/\log P)$. Choosing such a root at each prime then has conditional probability at least $(2P)^{-k}$. In this event every native agreement forces equality at every mark, so $\sum_y\mu(y)^3\ge\exp[-m\lambda_3(F)+o_F(m)]$. As $Q\ge P^k$, this proves the second term. The ordinary three-word power-mean inequality gives $R_m\ge1$ for every environment. [Fixed-field prime count and high-order sieve](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md#counting-distinct-prime-fields-with-a-common-return)

Taking the supremum of (3) over fixed $F$ shows exponential failure of averaged relative independence whenever $3t>\inf_F\lambda_3(F)$. In particular this holds unconditionally at $t=1/4$, since the degree-ten Lehmer unit gives $\lambda_3(F)\le2\log(1.18)<3/4$. The example persists if the three input words are required to be pairwise distinct: all equalities of any two literal words together have probability at most $3\cdot2^{-m}$, negligible for any witness with $\lambda_3(F)<\log 2$. For the adaptive experiment that asks for the existence of a multiplier at each selected prime, the same source needs only the prime selection, at cost $\exp(-O_F(k))$. Thus exceptional marked environments can dominate the arithmetic mean at the proposed sampling order even though they have exponentially small probability. The corresponding exponential estimate for the adaptive test remains equivalent to the uniform Mahler gap. [Sampled-prime formulation](three-ordinary-subset-sums-at-one-random-prime.md)

Equation (1) concerns ordinary typical environments. For example in its dimension range the mean of $\log R_m$ conditional on any selection of distinct primes is $o(1)$: on the exceptional set use $\log R_m\le2k\log(2P)$ and its probability bound in (1). This also gives convergence of the geometric mean of $R_m$ to one. The relative arithmetic mean in (3) is sensitive to the exceptional set.

## What most agreements in a successful sample have in common

Fix $t=1/4$ and $k\sim t m/\log m$, with distinct primes sampled uniformly without replacement. Write $`\lambda_* =\inf_F\lambda_3(F)`$ for the infimum over nontorsion algebraic units. The marked experiment picks an independent uniform eligible multiplier at each sampled prime and requires those readings to agree. The adaptive experiment requires each prime to admit some eligible agreement. In the marked experiment, conditional on success, the following holds with probability $1-e^{-c_\epsilon m}$ for each fixed $\epsilon>0$. The three words are distinct, their two differences have a common nontorsion rational factor, and at least $(2/3-\epsilon)k$ of the sampled marks are roots of their rational gcd. In the adaptive experiment, also conditional on success, **every** eligible agreeing multiplier at at least $(1-\epsilon)k$ sampled primes is a root of that gcd. In particular all those prime fields admit roots of the same integral polynomial.

Here are the counting details. Strip leading powers of $T$ from nonzero differences, normalize their signs to make them monic, and let $G$ be their monic rational gcd. The Smith invariant bound compares the ranks of the integer Sylvester matrix over $\mathbb Q$ and $\mathbb F_p$. It gives at most $(m-1)/3$ eligible common marks in the entire dyad outside the roots of $G$. This uses $\log p\ge3\log m$ and total excess degree weight at most $(m-1)\log m$. The same bound holds when $G$ is nontrivial. Cyclotomic factors of $G$ cannot have eligible roots, by the totient bound for eligible orders. The unrestricted probability that the three words are distinct and have a common nontorsion factor is at most $`\exp[-\lambda_* m+o(m)]`$ by the bounded-measure catalogue and fixed-factor rate. [Sylvester estimate and common-factor bound](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md)

Let the number of primes in the dyad be $N\sim P/\log P$. A fixed triple with nonzero differences has per-draw probability at most $C m\log P/P^2$ to hit an accidental marked position, even after conditioning on preceding draws. Indeed at most $O(m)$ eligible pairs are accidental and each pair's conditional probability is at most $2/((N-k)P)$. A genuine mark has probability at most $2m/P$ because $\deg G<m$. For any specified allocation to accidental and genuine marks, these bounds multiply by successive conditioning. The number of assignments costs at most $2^k=e^{o(m)}$.

The marked success probability is at least $`\exp[-(3t+\lambda_*)m+o(m)]`$ in the sense of the lower exponential rate, by the fixed-source construction in (3) and $\log Q=3tm+o(m)$ uniformly. For triples with only cyclotomic common factors, success costs at most $\exp[-5tm+o(m)]$. A repeated word contributes at most $3\cdot2^{-m}(2^{-m}+(2m/P)^k)$ by the two-word root bound. At $t=1/4$, every one of $5t$, $2\log2$ and $\log2+2t$ is strictly larger than $`3t+\lambda_*`$, using $`\lambda_*\le2\log(1.18)`$. Thus failure to have distinct words and a common nontorsion factor has exponentially small conditional probability.

On the event of a common nontorsion factor the probability of success with at least $\theta k$ accidental marks is at most

```math
                \exp[-(\lambda_*+(2+3\theta)t)m+o(m)].
```

This is the common-factor probability times the conditional sampling bound already proved. Dividing by the marked success probability gives exponential conditional decay for $\theta>1/3$.

In the adaptive experiment the known unconditional success probability has rate $`\lambda_*`$. A fixed triple with only cyclotomic common factors costs at most $(Cm\log P/P)^k=\exp[-2tm+o(m)]$, and repeated words cost $3\cdot 2^{-m}$. Both are exponentially negligible after conditioning. For each distinct triple with a common nontorsion factor, at most $O(m)$ primes can have even one eligible agreement outside $G$. Sampling at least $\epsilon k$ such primes costs at most $2^k(Cm\log P/P)^{\epsilon k}=\exp[-2\epsilon t m+o(m)]$. Multiply by the common-factor probability and divide by the adaptive success probability to obtain the assertion about every agreeing multiplier. [Exact adaptive sampling rate](three-ordinary-subset-sums-at-one-random-prime.md)

## Mahler measure of the common polynomial in the adaptive experiment

Let $I(s)=v\mathop{\rm arctanh}(v)-s$ where $v=\sqrt{1-e^{-2s}}$. Conditional on success in the adaptive experiment, the whole gcd satisfies $\log M(G)\le s$ with conditional probability $1-e^{-c_s m}$ for every fixed $s>0$ satisfying $`2I(s)>\lambda_*`$. To see this first bound the unconditioned rate of having two nonzero differences and $\log M(G)>s$. Fix a larger cutoff $S$. The number of possible monic integral unit polynomials of degree at most $m$ and measure at most $e^S$, including reducible polynomials and repeated factors, is $\exp(o_S(m))$. For each one of log measure above $s$ the binary maximum atom is at most $e^{-mI(s)}$, so its triple coincidence has probability at most $e^{-2mI(s)}$. If $\log M(G)>S$, expose the first two distinct words. Their difference has $\exp(o(m))$ monic divisors uniformly, and for each of measure above $e^S$ the third independent word matches with probability at most $e^{-m I(S)}$. Letting $S\to\infty$ gives a lower exponent of at least $\min(2I(s),\log2)$ for the unwanted unconditioned event. This is strictly above $`\lambda_*`$ under the stated hypothesis. [Catalogue and divisor count for reducible polynomials](the-largest-three-word-return-at-a-fixed-factor-degree.md) · [Maximum atom for an arbitrary integral unit polynomial](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Here in particular one nontorsion irreducible factor of $G$ explains at least $c m(\log\log m)^3/(\log m)^4$ of the sampled primes with exponentially high conditional probability, with an absolute $c>0$. Take $s=\log3$. Its $2I(s)$ exceeds the degree-ten bound for $`\lambda_*`$. Each nontorsion irreducible of degree at most $m$ has logarithmic Mahler measure at least $c_0(\log\log m/\log m)^3$ by Dobrowolski. By multiplicativity, the number of such factors of $G$ counted with multiplicity is at most $s$ divided by this bound. A choice of one genuine root per field on at least $k/2$ of the sampled primes then proves the claim by pigeonholing. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

There are two sharper conditional descriptions. If the uniform gap fails, $`\lambda_*=0`$, so $\log M(G)$ converges to zero in the adaptive posterior. If the uniform gap holds, set $`h_*=\inf_F\log M(F)>0`$. One has $`h_*<\log1.18`$ and $`\lambda_*\le2h_*`$ from the native endpoint count. Also $`I(2h_*)>h_*`$, since $I(u)>u/2$ on $0<u\le\log3$. Choose $`s<2h_*`$ still satisfying $`2I(s)>\lambda_*`$. On the high-probability event just proved, $G$ has exactly one nontorsion irreducible factor with multiplicity one. Indeed it has at least one, while two counted with multiplicity contribute at least $`2h_*`$. In that case all agreeing eligible multipliers at $(1-\epsilon)k$ or more sampled primes are explained by this single irreducible. [The inequality for the maximum-atom rate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## When all the sampled agreements are genuine

In both experiments the probability of even one sampled accidental reading, conditional on success, is at most $m^{-1+o(1)}$. In the adaptive experiment this means even one of the sampled prime fields containing any accidental agreeing multiplier. To prove it let $B$ count all successful prime fields in the whole dyad for the adaptive experiment, or all successful marked pairs for the marked experiment, with the triple of words fixed. For every fixed $0<\eta<1$, the probability of $B<Nm^{-\eta}$ conditional on success is exponentially small. Indeed given distinct words with a common nontorsion factor and this bound on $B$, success costs at most $(C m^{-\eta})^k$ or $(C m^{-\eta}/P)^k$ respectively. Multiply by the unconditioned common-factor bound and divide by the respective success probability lower bounds. The previously excluded repeated-word and cyclotomic-only cases also cost exponentially little in the two posteriors.

For fixed words with $B\ge Nm^{-\eta}$, condition on success and on the records at the other $k-1$ sample slots. In the adaptive case the remaining prime is uniform among the remaining successful primes. In the marked case each remaining successful mark has weight $1/n_p$, between $1/(2P)$ and $2/P$. At most $km$ marked choices have been removed by the other primes, since a nonzero difference has fewer than $m$ roots at a prime. There are at most $O(m)$ accidental marks or contaminated primes in the dyad. A union bound therefore gives probability at most $C k m/(B-km)=O(m^{-1+\eta})$ for an accidental observation. Let $\eta$ run through arbitrary positive constants to obtain the asserted upper exponent.

In the adaptive experiment take $s=\log(5/4)$ in the whole-gcd bound. The positive series for $I$ gives $`I(s)\ge(1-e^{-2s})/2=9/50>\log(1.18)\ge\lambda_*/2`$. Thus $M(G)\le5/4$ with exponentially high conditional probability. Smyth's lower bound for a nonreciprocal irreducible exceeds $5/4$, so every nontorsion factor of $G$ is reciprocal. Each of them has even degree because an odd-degree irreducible self-reciprocal polynomial of degree greater than one would have a root at $1$ or $-1$. At every sampled prime outside the accident event all eligible agreements are therefore closed under $x\mapsto x^{-1}$. There are no fixed points of inversion at eligible orders. **Every one of the sampled primes has a positive even number of agreeing multipliers**, simultaneously with probability $1-m^{-1+o(1)}$ conditional on adaptive success. [Smyth's nonreciprocal lower bound and its sharp constant](https://arxiv.org/abs/math/0701397)

## A single varying irreducible suffices for the arithmetic mean

Let $a_m$ be the unconditional probability of marked success at $t=1/4$. For an integral monic irreducible unit polynomial $F$ let $B_F$ count all eligible root marks of $F$ in the cubic dyad. Write $h_m(F)$ for the negative log probability per digit that the three words agree in $\mathbb Z[T]/(F)$. At each sufficiently large $m$ the following variational formula holds, uniformly up to an additive error tending to zero:

```math
  -\frac1m\log a_m
   =\min_F\left(h_m(F)+\frac{k}{m}\log\frac{PN}{B_F}\right)+o(1).           \tag{4}
```

The minimum can be taken over single nontorsion irreducibles with degree less than $m$, $M(F)\le3$ and $B_F\ge N m^{-1/2}$. In particular one deterministic irreducible chosen for each width attains the arithmetic mean's exponential rate by requiring all three words to agree at that factor and all sampled marks to be roots of the same factor. This formula includes a possible increase of root counts for factors varying with $m$.

First, in the marked experiment the conditional probability of $M(G)>3$ is exponentially small. The unconditioned bound for such distinct triples has lower exponent at least $\log2$ by the cutoff argument above. For each fixed such triple, any one nonzero signed difference limits the total root count per prime to $m$, giving an additional sampling cost at most $(2m/P)^k$. The sum of exponents $\log2+2t$ exceeds $`\lambda_*+3t`$ at $t=1/4$. We may also require pairwise distinct input words, that every selected mark is a genuine root of $G$, and that $B\ge Nm^{-1/4}$. The joint conditional probability of these restrictions tends to one. As the number of accidental marks in the whole dyad is $O(m)$, the number $B_G$ of eligible roots of $G$ is at least $Nm^{-1/4}-O(m)$ here.

For any fixed polynomial $A$ of degree less than $m$ with $B_A\ge Nm^{-1/2}$ eligible roots, let $q(A)$ be the probability that all $k$ sampled marks are its roots. Uniformly on this class,

```math
              q(A)=\left(\frac{B_A}{PN}\right)^k\exp(o(m)).                  \tag{5}
```

One may first sample primes with replacement. The one-draw probability belongs to $[B_A/(2PN),2B_A/(PN)]$. Conditional on independent successes, the prime choices are independent with maximum one-prime probability at most $4m/B_A$. The probability of distinct primes is at least $(1-4km/B_A)^k=\exp[-o(m)]$, since $k^2m/B_A=O(m^{1/2}/\log m)$. The same normalization for unconditional sampling costs $\exp(o(m))$, because $k^2/N=o(1)$. The factors of two per coordinate likewise cost $\exp(o(m))$. This proves (5).

The restricted common polynomial $G$ above belongs to a catalogue of size $\exp(o(m))$. Its eligible roots all come from at most $O((\log m)^3)$ nontorsion irreducibles by the log-measure bound and Dobrowolski. One of these, $F$, has $B_F\ge B_G/O((\log m)^3)\ge Nm^{-1/2}$. Native agreement modulo $G$ implies native agreement modulo $F$. By (5), $q(G)\le e^{o(m)}q(F)$ uniformly because $k\log\log m=o(m)$. Summing the original native agreement probability times $q(G)$ over the whole catalogue bounds $a_m$ above by $e^{o(m)}$ times the largest native agreement probability times $q(F)$ among the indicated irreducibles. For each such $F$ the latter event itself implies all observed agreements, giving the reverse bound. Substitution of (5) proves (4).

For a fixed $F$ its mean number of eligible scalar roots per dyad prime $B_F/N$ tends to one, and $h_m(F)$ tends to its native rate. A varying irreducible with polynomially increasing $B_F/N$ would change the sampling term at leading order. Bounding this increase for the low-entropy factors in (4) is a specific arithmetic question left open by the reduction.

## Conditional root count at cubic primes

Assume the generalized Riemann hypothesis for the Dedekind zeta functions of the fields in (4). Then $B_F/N\to1$ uniformly for all nontorsion irreducibles of degree at most $m$ and $M(F)\le3$. Consequently

```math
              \lim_{m\to\infty}-m^{-1}\log a_m=3/4+\lambda_* .               \tag{6}
```

The positivity of $`\lambda_*`$ remains a separate question even under this calculation.

Indeed if $d=\deg F$ and $K=\mathbb Q[T]/(F)$, Mahler's discriminant inequality gives $|\Delta_K|\le|\mathop{\rm disc}(F)|\le d^d M(F)^{2d-2}$. The GRH prime ideal theorem has absolute error $O(\sqrt X(\log X\log |\Delta_K|+d\log^2 X))$ for the weighted prime-power count up to $X\ge100$. At $X=P,2P$ this is $O(m\sqrt P\log^2 P)=o(P)$. Prime ideal powers or prime ideals of residual degree greater than one in this range cost $O(d\sqrt P\log^2 P)$ in total. This follows by summing over rational prime powers of exponent at least two, since the coefficient above each such power is at most $d\log p$. Primes dividing the polynomial discriminant affect at most $O(d\log|\mathop{\rm disc}(F)|)=O(m^2\log m)$ total weight, even allowing $d$ hits each. At all remaining primes the linear factors correspond to degree-one prime ideals. [Mahler's discriminant inequality](https://ems.press/books/dms/252/4993) · [Grenié and Molteni, equation (1.5)](https://sites.unimi.it/molteni/research/papers-pdf/33-molteni-Explicit_versions_of_the_prime_ideal_theorem_for_Dedekind_zeta_functions_under_GRH.pdf#page=3)

Lastly, for each $j\le m^{4/3}$, each distinct root of $F$ modulo $p$ with order $j$ contributes a factor of $p$ to the nonzero absolute resultant $|\mathop{\rm Res}(F,T^j-1)|$. This follows from the nullity of the reduced multiplication map by $T^j-1$ on the free integral algebra modulo $F$. The log resultant is at most $d\log2+j\log M(F)$. Summing gives total discarded weight $O(d m^{4/3}+m^{8/3})=o(P)$, uniformly. Thus the weighted eligible-root count is $(1+o(1))P$. All prime weights differ from $\log P$ by $O(1)$, so $B_F=(1+o(1))N$. The native finite-width rate $h_m(F)$ is at least its limiting rate by the block inequality for triple coincidence, hence at least $`\lambda_*`$. Fixed factors with limiting rates arbitrarily close to the infimum yield the reverse bound in (6).

## Unconditional recovery by varying the number of marked readings

There is an unconditional gap test using cubic primes and one independent uniformly chosen eligible multiplier at each prime. With $a_m(t)$ the marked success probability for $k\sim t m/\log m$, set
```math
              \Gamma(t)=\liminf_{m\to\infty}\frac{-\log a_m(t)}{k\log P}.
```
If Lehmer's conjecture holds, every sufficiently small fixed $t>0$ satisfies $5/3\le\Gamma(t)\le2$. If Lehmer's conjecture fails, $\Gamma(t)\le1$ for every fixed $t>0$. Thus even the numerical threshold $4/3$ in $\liminf_{t\downarrow0}\Gamma(t)$ separates the two possibilities. The order of limits is first width and then the sampling parameter.

Here is a quantitative form with any fixed integer $d\ge3$ in $P=m^d$. Keep the eligible order cutoff $m^{4/3}$ and the same $k$. Write $L_d(t)=\liminf_m -m^{-1}\log a_m(t)-dt$ for the exponent in excess of the cost $P^{-k}$. Then
```math
   \min\{(d-1)t,\lambda_*-t,\log4-dt\}
        \le L_d(t)\le\min\{dt,\lambda_*,\log4-dt\}.                         \tag{7}
```
Indeed the bound $O(m)$ on accidental marks persists, since $\log P\ge3\log m$, and the number of primes is $N\sim P/\log P$. Given a distinct triple with no common nontorsion factor, all $k$ hits thus cost at most $(Cm\log P/P^2)^k$. For distinct triples with a common nontorsion factor the unconditioned word cost is at most $`\exp[-\lambda_* m+o(m)]`$, and the nonzero difference gives a cost of at most $(2m/P)^k$ for the marks. A repeated pair with a distinct third word costs at most $3\cdot2^{-m}(2m/P)^k$, and an entirely identical triple has probability $4^{-m}$. Since $`\log 2>\lambda_*`$, these upper bounds on the probability give the left side. Conversely the triple probability on any group of size $Q$ is at least $Q^{-2}$, an all-identical triple agrees everywhere, and each fixed nontorsion source supplies a positive proportion of eligible prime fields with a scalar root. Selecting only such primes and then a root in every field costs at most $P^k e^{O_F(k)}$ in inverse probability, while agreement at that source costs $\exp[m\lambda_3(F)+o_F(m)]$. The prime count used here applies in every fixed polynomial dyad with $d\ge3$, since the removed root weight is $O_F(m^{8/3})=o(P)$. This proves the right side.

For every fixed $d\ge3$ it follows that
```math
            (1-1/d)\lambda_*\le\sup_{t>0}L_d(t)\le\lambda_*,
       \qquad \sup_{d\ge3,\ t>0}L_d(t)=\lambda_*.                            \tag{8}
```
If $`\lambda_*>0`$ take $`t=\lambda_*/d`$ in (7), using $`\log4-\lambda_*>\lambda_*`$ from the degree-ten bound; if $`\lambda_*=0`$ let $t\downarrow0$. The same supremum may be taken over positive rational $t$ by approximating that choice in the continuous lower bound. At $d=3$ and $t$ sufficiently small in the positive-gap case, (7) gives $2t\le L_3(t)\le3t$, proving the stated bounds on $\Gamma(t)=1+L_3(t)/(3t)$. In the zero-gap case the right side gives $L_3(t)\le0$ throughout. Equations (7) and (8) use unconditional estimates and apply to multipliers chosen before any word is observed.
