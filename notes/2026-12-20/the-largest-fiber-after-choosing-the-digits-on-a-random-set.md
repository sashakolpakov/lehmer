# The largest fiber after choosing the digits on a random set

The [collision entropy law for adaptive alphabets](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#the-threshold) controls the mean mass at the observed sum. We prove the same sharp law for the **largest** mass at any sum, including every positive moment. At the scale of the energy test this lets us read a split of a set using two sums at the square of the original multiplier.

## The largest mass

Take an odd prime $P$, $n=\lceil\log_2 P\rceil$ and $x$ of order at least $n$. Fix a deterministic set $I$ of $m$ positions among the first $n$ and put $y_i=x^i$. Use

~~~math
 \begin{aligned}
 \gamma&=\min\big(\{1/100\}\cup
   \{\ln M(\beta):\beta\text{ a nontorsion algebraic unit},
      \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod P\}\big),
   \\ 0&<\sigma\le\gamma,\qquad \sigma\to0,\qquad M=m\sigma\to\infty ,
 \end{aligned}
~~~

where $P_\beta$ is the minimal polynomial and $M(\beta)$ denotes Mahler measure. Alternatively take $y_i=\beta^i$ at a nontorsion unit with $H=\ln M(\beta)\to0$ and $\sigma=H$, or reduce to a prime tending to infinity preserving all ordinary binary equalities on $I$.

Fix integers $2\le a\le B+1$. Given $V\subseteq I$, choose an alphabet $A_i$ of $a$ distinct digits in $[0,B]\cap\mathbb Z$ at each $i\in V$. Let

~~~math
     N(V)=\max_{(A_i),u}
       \#\left\{(b_i)\in\prod_{i\in V} A_i:
                         \sum_{i\in V} b_i y_i=u\right\},
              \qquad p_*(V)=a^{-|V|}N(V).
~~~

The maximum allows **all** simultaneous choices of alphabets and target after seeing the set. Translations of the alphabets simply change the target.

**Theorem.** For uniform $k$-sets $V$ in $I$ with $k/M\to\lambda\in(0,\infty)$ and every fixed $s>0$,

~~~math
    \boxed{\displaystyle
       \ln\mathbb E_k N(V)^s\le
        \max_{0\le z\le1}\{k\ln(1+(a^s-1)z)-sMz\}+o(M).}             \tag{1}
~~~

For the initial sets $V_k$ of a uniform random ordering of $I$, for each fixed $\epsilon>0$,

~~~math
     \boxed{\displaystyle
       \Pr\{\exists k:\ -\ln p_*(V_k)
               <\min(k\ln a,M)-\epsilon M\}
                                   \le e^{-\Omega_\epsilon(M)} .}   \tag{2}
~~~

In particular (2) holds for sums of independent fair bits with the multiplier of $y_i$ chosen to be either one or two at each retained site, by taking $a=B=2$.

For an interval $I$ at a unit of degree $d$ with $d\ln(6m)=o(M)$ and $\sigma=H$, equality holds to within $o(M)$ in (1). The same applies at the indicated reductions with this width condition. In these settings the typical value in (2) is sharp for **every** allowed choice simultaneously. This includes the [long prime reductions under failure of growth](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half). A [proportional form](#every-subset-of-the-observed-set) also allows arbitrary deletions after the set is revealed.

## Changing directions of independent probes

We first prove a statement about independent random sums with known availability flags. In a fixed dimension $h$ let $\mathcal A$ be a fixed finite set of integer vectors. At position $i$ choose any subset $\mathcal A_i\subseteq\mathcal A$, with rational rank $d_i$. For each $v\in\mathcal A_i$ put an independent Poisson number of copies of $v y_i$, of mean $t=\delta\sigma/p$. Reveal the list $F$ of counts. Independently include each copy with probability $p$ and call the sum $X$.

For each $\epsilon>0$, on a further subsequence of every subsequence there is a constant $L>0$ such that for every sufficiently small fixed $\delta>0$, with $p=e^{-L/\delta}$, uniformly in the sets of directions,

~~~math
      \boxed{\displaystyle
             \mathsf H(X\mid F)\ge
                   \sigma\sum_i d_i-\epsilon M-o(M).}                \tag{3}
~~~

For the scalar direction $1$ on any subset of $I$, the [scalar estimate (3)](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#entropy-of-the-available-signs) with size parameter asymptotic to $M$ gives the lower bound $(1-\eta)\sigma$ times the size of that subset, up to $o(M)$, at any fixed tolerance $\eta>0$. Take the size parameter to be the nearest even integer above $M$, adjusting the offer probability to $\delta\sigma/p$ at entropy cost $O_{\delta,p}(1)$. Replacing Bernoulli availability by Poisson counts costs $O_{\delta,p}(m\sigma^2)=o(M)$ by coupling the counts, conditioning on both lists and charging each unmatched coin at most $\ln2$. In the unit setting the scalar result follows directly from the [Poisson estimate (1)](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound). At a reduction preserving binary equalities use the Bernoulli availability version before coupling. Only binary equalities are needed for this step.

For each possible $\mathcal A_i$ choose a row echelon basis $w_{i,j}$ of its rational span indexed by its pivot coordinates $j$. Clearing denominators gives the following properties for fixed positive integers $C,D$.

* the entries before $j$ in $w_{i,j}$ vanish and entry $j$ is $D$,
* $w_{i,j}$ is a sum of vectors from $\pm\mathcal A_i$, allowing repetitions,
* the total number of summands over the different $j$ at one site is at most $C$.

There are finitely many direction sets and $D$ acts injectively for all sufficiently large primes. Take independent probes on these basis vectors with mean count $t'=\delta'\sigma/p$, and call their sum $Z$ and their counts $G$. If $L_0$ is the scalar constant at tolerance $\eta>0$ and $p=e^{-L_0/\delta'}$, then

~~~math
             \mathsf H(Z\mid G)\ge
                    (1-\eta)\sigma\sum_i d_i-o(M).
~~~

Indeed read the coordinates in increasing order. When estimating the conditional entropy of coordinate $j$, condition further on all coins whose pivot is earlier. This determines the earlier coordinates and leaves just the scalar sum on the sites with pivot $j$, multiplied by $D$. Use the scalar lower bound on each of these sets.

To compare the two experiments, first take counts of mean $u$ for each original direction and **also** for its negative independently. Call the sum $X_u^\pm$ and its entropy given the counts $f(u)$. For an independent Bernoulli coin $B_p$ write $J_p(U,w)=\mathsf H(U+B_pw)-\mathsf H(U)$, and use a bar for the mean of this increment at the conditional laws. By the [Poisson derivative and splitting inequalities (7)–(8)](sparse-entropy-after-revealing-the-available-positions.md#comparing-a-finite-choice-with-one-available-coin),

~~~math
 \begin{aligned}
       \sum_i\sum_{v\in\mathcal A_i}\sum_{\pm}
          \overline J_p(X^\pm_u,\pm v y_i)
                         &= f'(u)\le f(u)/u,
       \\ \sum_{i,j}\overline J_p(X^\pm_u,w_{i,j}y_i)
                         &\le C f'(u/C)\le C^2 f(u)/u .
 \end{aligned}                                                       \tag{4}
~~~

For the second inequality split the counts into $C$ independent lists at intensity $u/C$. Revealing the split leaves the conditional law unchanged. For one basis vector give the same new coin to all the summands in its expression, putting each summand in a different list. Observing the separate outputs gives at least as much information about the coin as observing their sum, and at most the sum of the individual mutual informations by conditional independence given the coin. Each signed direction is used at most $C$ times.

Add $Z$ to $X^\pm_u$ independently, conditioning on all counts. The entropy of the sum is at least $\mathsf H(Z\mid G)$ by further conditioning on the old coins. Each new coin costs at most its initial increment by independent addition. Thus

~~~math
               \mathsf H(Z\mid G)\le(1+C^2 t'/u) f(u).
~~~

Write $g(u)$ for the original entropy with just the prescribed directions at intensity $u$. Three independent copies $R,S,T$ of this sum give

~~~math
                   2g(2u)\ge f(u)+g(u).
~~~

Indeed $(R+T,S+T)$ determines $R-S$, and conditioned also on $R,S$ it retains the entropy of $T$. Work given all three lists, whose pooling is sufficient for the law of a sum.

First take $\eta$ small and a fixed integer $l$ large. Then choose $c>0$ so small that $C^2 2^l c\le\eta$. Set $\delta'=c\delta$ and $L=L_0/c$. For $u=t/2,\ldots,t/2^l$, the comparison gives $f(u)\ge\mathsf H(Z\mid G)/(1+\eta)$. Iterating gives $g(t)\ge(1-2^{-l})\mathsf H(Z\mid G)/(1+\eta)$. Since $\sigma\sum d_i\le hM$, this proves (3).

## Many words in one fiber

Fix $s>0$ and an integer $q>\max(s,1)$. Write $\tau=s/q$ and $U=\sum_{|V|=k}N(V)^s$. Draw $V$ with probability $N(V)^s/U$, choosing one maximizing collection of alphabets and target deterministically for each $V$. Draw $q$ independent uniform words from that fiber given $V$. Order the sites uniformly. Write $W$ for the ordered word of letters $(i,b_1,\ldots,b_q)$ and $W_0$ for its positions alone. The full letter at site $i$ has value $v y_i$, where

~~~math
                     v=(b_2-b_1,\ldots,b_q-b_1).
~~~

These values sum to zero, even though the common target is allowed to depend on $V$. We have the entropy identity

~~~math
          \ln(k!U)=(1-\tau)\mathsf H(W_0)+\tau\mathsf H(W).           \tag{5}
~~~

Indeed $\mathsf H(W)=\mathsf H(W_0)+q\mathbb E\ln N(V)$ and $\mathsf H(W_0)=\ln(k!U)-s\mathbb E\ln N(V)$. In particular $\mathsf H(W_0)\ge k\ln m-O_{s,a}(k)$ since $1\le N(V)\le a^k$ and $k=o(m)$.

Use a prefix $A$ of length $b$ and a following block $D_0$ of length $r$, with $b+r\le k/2$, $b\le\kappa r$ and $\theta=r/M$ bounded below at fixed small $\kappa>0$. Arrange a drop of at most $\kappa$ in next-letter conditional entropy from the end of the prefix to the end of the block. This is the [exchangeable block construction](the-energy-of-any-sparse-layer-and-the-entropy-of-one-more-power.md#a-uniform-bound-for-prescribed-targets). Indeed the conditional entropies are nonincreasing and lie between $\ln m-O_{q,B,s}(1)$ and $\ln m+q\ln(B+1)$ through half the word. Use more than this bounded variation divided by $\kappa$ consecutive intervals whose endpoints grow by a fixed factor greater than $1+1/\kappa$.

Let $\pi_A$ be the conditional law of the next letter and $\rho_A$ its position marginal. Write $S(D_0)$ for the sum of the values in the block. By the chain rule and exchangeability,

~~~math
 \begin{aligned}
   \mathsf H(W)
      &\le k\,\mathbb E\mathsf H(\pi_A)
                     -\mathsf H(S(D_0)\mid A)+O_{q,B,s}(b),
   \\ \mathsf H(W_0)
      &\le k\,\mathbb E\mathsf H(\rho_A)+O_{q,B,s}(b).
 \end{aligned}                                                       \tag{6}
~~~

For the first inequality the mutual information of block and suffix given $A$ pays at least the displayed sum entropy. Both determine that sum given $A$. Each remaining letter costs at most its entropy given $A$, and the prefix costs at most $b\ln(m(B+1)^q)$. For the second inequality one may first give the full prefix including its digits. Both expected one-letter entropies are at least $\ln m-O_{q,B,s}(1)$ by the conditional entropy bound. The sum entropy is $O_{q,B,s}(M)$ by the first inequality.

For a small fixed $\alpha>0$ mark every letter of mass at least $\alpha/m$ in $\pi_A$. Let $\mathcal A_i$ be the differences $v$ of the marked letters at $i$, of rank $d_i$. Use one representative for each different direction there. We claim that, for each $\epsilon>0$, the choices can be made so that

~~~math
             \mathsf H(S(D_0)\mid A)
                  \ge \sigma\mathbb E\sum_i d_i-\epsilon M-o(M).
                                                                         \tag{7}
~~~

In fact use (3) at tolerance $\epsilon/2$ on the resulting direction lists, which are fixed given $A$. They come from a fixed finite alphabet. By the [independent probe comparison (4)–(9)](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available), the conditional entropy of the probes given $A$ and their counts is at most

~~~math
       \mathsf H(S(D_0)\mid A)
       +M\left[\kappa\theta+
          O_{q,B,s,\lambda}\left(\frac{1}{\alpha}
                      \left(\frac\delta\theta+L\sqrt\kappa\right)\right)
           +o(1)\right].
~~~

Here the letters can have arbitrary group values. The comparison uses the drop of at most $\kappa$, the $O(M)$ bound for the block sum entropy and the mass cutoff on the chosen letters. To see the scales, the sum of the expected entropy gains of one $p$-coin over these letters is at most $O((mp/\alpha)(1/\theta+\ln(1/p)(\sqrt\kappa+O(r^{-1/2}))))$. Multiply by the mean count $\delta\sigma/p$, with $\delta\ln(1/p)=L$. The argument uses the dummy slots in the cited proof before introducing the independent probes. In particular the change of basis in (4) is applied to those independent probes only. Choose $L$ from (3) first, then $\kappa$ small for fixed $\alpha,L$, then $\delta$ small compared with the resulting lower bound on $\theta$. This proves (7).

## Counting letters of a given rank

At a site $i$ all marked digit tuples lie in a rational subspace of dimension at most $d_i+1$, the inverse image of the span of the differences. For **one** choice of $a$ digits this gives at most $a^{d_i+1}$ possibilities, by projecting injectively onto a set of at most $d_i+1$ coordinates. The number of choices at a site is at most $C_0=\binom{B+1}a$, independent of $q$. Consequently for each prefix,

~~~math
   (1-\tau)\mathsf H(\rho_A)+\tau\mathsf H(\pi_A)
       \le \ln\left(\sum_i(C_0 a^{d_i+1})^\tau\right)
                    +O_{q,B}(\alpha\ln(1/\alpha)).
~~~

Indeed the omitted letters have total mass at most $(B+1)^q\alpha$. Given the site, compare the digit entropy to the log count of the marked letters, allowing an additional binary entropy for whether the letter is omitted and at most $q\ln(B+1)$ for each omitted letter. Average over sites, use concavity of the binary entropy and optimize the position entropy plus the average log weight by the Gibbs inequality.

Put $z=(mq)^{-1}\sum_i d_i\in[0,1]$. Convexity in $d_i/q$ gives

~~~math
     \sum_i(C_0 a^{d_i+1})^\tau
       \le m(C_0 a)^{s/q}\big(1+(a^s-1)z\big),
                  \qquad\tau\sigma\sum_i d_i=sMz.
~~~

Insert these bounds in (5)–(7), maximize over $z$ and subtract $\ln(k!\binom mk)=k\ln m+o(M)$. The result is

~~~math
  \ln\mathbb E_k N(V)^s\le
       \max_{0\le z\le1}\{k\ln(1+(a^s-1)z)-sMz\}
          +\frac{ks}{q}\ln(C_0a)+o(M)
~~~

after sending $\epsilon,\kappa,\alpha$ to zero for each fixed $q$. This holds on the original sequence because one can start on any violating subsequence. Let $q$ grow to prove (1). This final limit absorbs the freedom to choose the alphabets after observing $V$.

## The threshold and matching lower bounds

Take $k_0$ nearest to $M/\ln a$. Uniformly over $0\le z\le1$ the objective in (1) at $k_0$ is $O_a(s^2 M+s)$ as $s\downarrow0$. At sufficiently small fixed $s$ the moment bound and Markov give $\ln N(V_{k_0})\le\epsilon M/2$ except with probability $e^{-\Omega_\epsilon(M)}$. As one position is added, the largest fiber grows by a factor between one and $a$. The lower bound follows by extending with a fixed digit, the upper by splitting on that digit. Hence $\ln N(V_k)$ and $`-\ln p_*(V_k)`$ are both nondecreasing. Use the first below $k_0$ and the second above it to prove (2).

On an interval of length $m$ with the degree condition, sums using digits from $[0,B]$ in a prefix of length $\lfloor zm\rfloor$ have log support at most $zM+o(M)$, by the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) after shifting the interval to start at zero. This upper bound persists on reduction. If $t$ selected sites lie in the prefix, fix all other digits. Pigeonholing shows $N(V)\ge a^t e^{-zM-o(M)}$, even with any allowed alphabets fixed. For $0<z<1$ fixed,

~~~math
       \ln \mathbb E_k a^{st}
             = k\ln(1+(a^s-1)z)+o(M).
~~~

Indeed sampling without replacement changes the probability of each binary pattern of prefix memberships by a factor $e^{O_z(k^2/m)}$ relative to independent sampling with prefix probability $\lfloor zm\rfloor/m$. The endpoints are immediate. Taking a maximizer of the limiting objective proves sharpness of (1). At $z=1$ the support bound and the trivial fiber lower bound one give the other direction in (2) simultaneously for every alphabet choice.

## Every subset of the observed set

For a uniform $k$-set $V$ and any fixed $\epsilon>0$,

~~~math
   \boxed{\displaystyle
       -\ln p_*(A)\ge \frac{|A|}{k}\min(k\ln a,M)-\epsilon M
                                 \qquad\text{for every }A\subseteq V} \tag{8}
~~~

except with probability $e^{-\Omega_\epsilon(M)}$. This holds for every $1\le k\le m$. For $k\le k_0$ use $N(A)\le N(V)$ and (2). Otherwise, if (8) fails choose one offending $A$ deterministically given $V$. Take a uniform $k_0$-subset $U$ of $V$. Freezing digits off $U$ in a largest fiber on $A$ gives

~~~math
        N(U)\ge N(A\cap U)\ge N(A) a^{-|A\setminus U|}.
~~~

Conditionally on $V$, the overlap $|A\cap U|$ has mean $k_0 |A|/k$ and variance at most $k_0$. Thus with conditional probability at least one half for large $M$,

~~~math
        \ln N(U)\ge |A\cap U|\ln a +\ln p_*(A)
                              \ge \epsilon M/2 .
~~~

Unconditionally $U$ is a uniform $k_0$-set, so (2) bounds the probability of failure of (8). On the intervals with the degree condition the proportional bound is sharp for each fixed positive fraction of the sites when $k/M$ tends to a positive constant. Take the required number of earliest sites of $V$. With high probability they lie in a prefix of the corresponding relative length plus $o(1)$, so the embedding count gives the matching upper bound.

## Reading splits at the square of the multiplier

Suppose uniform binary growth fails. On long prime reductions we may arrange that $\deg(\beta^2)=\deg\beta$. Indeed, as long as the degree drops, replace $\beta$ by $\beta^2$. The degree then halves and the log measure stays unchanged, by pairing the two conjugates above each square. This stops by strict degree decrease. Choose the widths and reductions after these replacements. The log measure of $\beta^2$ is now $2H$. All ordinary equalities at $x^2$ lift to $\beta^2$, since the absolute norm of a nonzero difference is at most $n^d e^{2nH}<P$ for large inputs.

Take the width $m=n$ and $k=2l$ with $l$ even and $l\sim nH/\ln2$. Let $D(V)$ count the $l$-subsets $A\subset V$ such that $A$ and $V\setminus A$ each admit a balanced zero signing at $x$. There are families of $k$-sets of relative size $e^{-o(k)}$ with $D(V)=2^k e^{-o(k)}$. Indeed the [matching construction](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#a-matching-construction-for-every-limiting-size) on the whole interval gives $\binom nl^2 e^{-o(k)}$ disjoint successful pairs. Divide by $\binom nk$ and use $D(V)\le2^k$.

For every such split choose any valid signing on each part. Let $\sigma$ be their union and let $\tau$ agree on $A$ and be opposite on $V\setminus A$. Both are balanced zero signings on $V$ at $x$. Record just

~~~math
                \left(\sum_{i\in V}\sigma_i x^{2i},
                            \sum_{i\in V}\tau_i x^{2i}\right).
~~~

On families of the same relative size $e^{-o(k)}$, every pair of records has at most $e^{o(k)}$ possible splits, uniformly over witness rules. Indeed apply (2) at $\beta^2$ and its reduction with $M=2nH\sim k\ln2$, using the two digits $-1,1$ after translation. For each fixed tolerance the exceptional fraction is exponentially small, so a slowly decreasing sequence of tolerances suffices. Each reading then leaves at most $e^{o(k)}$ choices of its sign vector, and their agreement set recovers the split. In particular the number of distinct pairs of records is $2^k e^{-o(k)}$ on those sets. The argument does not bound the number of such pairs from above by a smaller exponential rate.
