# A sharp upper bound for layer energy on every set of powers

We measure the energy against **all** sets of a prescribed size, so the inequality applies even when there are very few successful sets. It holds on a prescribed sublist of arbitrary shape. The transition in its upper bound occurs at the size for which the number of possible sign choices first matches the ambient entropy scale.

## An estimate at every prime

Let $P$ be an odd prime, $n=\lceil\log_2P\rceil$ and $x$ of order at least $n$ in the multiplicative group. Choose any $m$ of the first $n$ powers and an even $l$ with $K=2l\le m$. Use the [local cutoff](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle)

~~~math
 \gamma=\min\big(\{1/100\}\cup
       \{\ln M(\beta):\beta\text{ a nontorsion algebraic unit},
          \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod P\}\big),
~~~

where $P_\beta$ is the minimal polynomial. Take $0<\sigma\le\gamma$ with $\sigma\to0$ and $K/(m\sigma)\to\lambda\in(0,\infty)$, $K\to\infty$.

Let $E$ count ordered quadruples of successful $l$-sets from the chosen positions with equal sums of their indicator vectors in pairs. Success means a zero signing in the field using all sites with equally many signs of each kind. Then

~~~math
       \boxed{\displaystyle
            \limsup\left(\frac{E}{\binom ml^2}\right)^{1/K}
                              \le\min(2,\lambda\ln2).}               \tag{1}
~~~

In particular, uniformly as $l\to\infty$ and $l/m\to0$,

~~~math
       \left(\frac{E}{\binom ml^2}\right)^{1/(2l)}
          \le\min\left(2,\frac{2l\ln2}{m\gamma}\right)+o(1).         \tag{2}
~~~

Indeed on subsequences with $2l/(m\gamma)$ tending to a finite positive limit use $\sigma=\gamma$. If that ratio tends to zero, take $\sigma=2l/(m\lambda)$ for any fixed $\lambda>0$, then send $\lambda$ to zero. For larger ratios use the elementary estimate $E\le\binom ml^2\binom Kl$.

We will also prove (1) with $\sigma=H$ in the following second setting. Take powers at a nontorsion unit of log measure $H\to0$, or reduce them to a prime preserving all binary equalities. The choice of any $m$ positions is still allowed. On an interval of $m$ positions with $d\ln^2(6m)=o(mH)$ for degree $d$, **equality holds in the limit**. In the prime application this second statement uses the actual lifting unit, without assuming its measure is the smallest in the definition of $\gamma$.

## Entropy of the available signs

We verify the [entropy hypothesis (3)](the-energy-of-any-sparse-layer-and-the-entropy-of-one-more-power.md#how-to-charge-an-arbitrary-set-of-positions) with one trial per position. Fix an accuracy $\eta>0$. On a further subsequence of every subsequence there is a fixed $L>0$ such that at every sufficiently small fixed $\delta>0$, with

~~~math
                   p=e^{-L/\delta},\qquad q=\delta K/(pm),
~~~

the following estimate holds uniformly. On any subset $I$ of the $m$ positions choose one sign per site arbitrarily. At each site independently offer the signed power with probability $q$. Given the offers $N$ add each offered power independently with probability $p$, obtaining $Y_I$. Then

~~~math
           \mathsf H(Y_I\mid N)
               \ge (1-\eta)\sigma |I|-o(K).                          \tag{3}
~~~

First consider a unit with $H\to0$ and $\sigma\le H$. For now allow a Poisson number of offers of mean $q$ per site. Use the [sparse conditional entropy bound (1)](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) with error $\eta$, obtaining a constant $L_0$ on the extracted sequence. Choose $L=4L_0/\lambda$ and take $b=\lfloor H/\sigma\rfloor$. Pool $b$ independent copies of the offers and jumps. The conditional law of the sum given their separate lists only needs the pooled counts. Since $b\sigma\ge H/2$ and $K/m\ge\lambda\sigma/2$ eventually, the mean offers per site in the pool satisfy

~~~math
             bq\ge (\delta\lambda/4)H/p,\qquad
                        p=e^{-L_0/(\delta\lambda/4)} .
~~~

Conditional entropy increases with the offer rate by independent Poisson addition. Thus the pooled entropy is at least $(1-\eta)H|I|$ by that theorem, and at most $b$ times the one-copy entropy by subadditivity. This proves the desired bound since $H/b\ge\sigma$. Replacing Poisson counts by Bernoulli offers costs at most $O(mq^2)=o(K)$ in entropy. Couple the counts at mean discrepancy $O(q^2)$ per site and charge each unmatched coin at most $\ln2$ given both lists.

At exact reductions every equality between binary sums is unchanged, including those with fixed signs by complementing bits at the negative positions. Thus (3) transfers immediately in the second setting.

## Transferring at the given prime

For general prime inputs let $\rho$ be the minimum, over nonempty subsets of all $n$ positions, of the log number of distinct binary sums divided by the size of the subset. Pass to a subsequence with $\rho$ convergent.

If $\rho\to0$, the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) gives a unit reducing to $x$ with $\sigma\le\gamma\le H\to0$. For any set $J$ of offered sites, each prime reading of the binary word on $J$ has at most $\exp(o(|J|))$ different readings at the unit, uniformly. This is the fiber count in the projection proof of that result. Again the signs just complement a fixed set of bits. Averaging the entropy loss over $J$ costs $o(mq)=o(K)$ at fixed $\delta,L$.

If $\rho$ stays bounded away from zero, take $L=4/\lambda$. On every sublist of length $s$ the [partition into dissociated subsets](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#when-all-masks-already-have-large-support) gives

~~~math
             \mathbb E_\xi \exp\left(t\sum_i\cos(2\pi\xi x^i/P)\right)
                                \le e^{O_\rho(st^2)}
~~~

for uniform frequency $\xi$. The expected number of signed zero words with coefficients in $`\{0,\pm1\}`$ on the offers in $I$, including zero, is the integral of the product of $1+2q\cos(2\pi\xi x^i/P)$ on $I$. Bound each positive factor by its exponential to get $\exp(O_\rho(mq^2))$. For fixed offers the same word count bounds the size of every binary fiber by subtracting one word in that fiber. The conditional loss from the entropy of the input coins is thus at most $O_\rho(mq^2)$ by Jensen. Before that loss the conditional entropy is at least

~~~math
              |I|q p\ln(1/p)=L K|I|/m .
~~~

This proves (3) also in this case.

Apply [the general energy inequality (4)](the-energy-of-any-sparse-layer-and-the-entropy-of-one-more-power.md#how-to-charge-an-arbitrary-set-of-positions) with $b=1$ and charge parameter $(1-\eta)m\sigma/K$. For the unit version work in its number field as a vector space over the rationals. The proof there uses only that the four directions in the three-row calculation are independent in triples and that the listed random variables have finite ranges. First choose $\eta$ and the desired error of that inequality, then obtain $L$ and choose $\delta$ small enough. This gives (1) by sending the errors to zero, since the argument can begin on any violating subsequence.

## A matching construction for every limiting size

Use an interval of powers at the unit with $\sigma=H$ and $K/(mH)\to\lambda$. Write

~~~math
            c=\min(1,\lambda(\ln2)/2),\qquad w=\lfloor cm\rfloor,
                        \qquad v=\lambda/(2c)\ge1/\ln2.
~~~

Use only the first $w$ sites. By the first signing moment the total number $Z_1$ of signed returns of size $l$ there is

~~~math
             Z_1=\binom wl\,2^l e^{-wH+o(K)}.
~~~

The [two-row formula at zero overlap](a-rank-formula-for-prescribed-overlaps-of-signed-returns.md#the-setting-and-the-formula-for-subsets) gives $Z_1^2 e^{o(K)}$ ordered disjoint pairs of these signed returns, since $l/(wH)\to v>1$ and ordinary disjointness costs $O(l^2/w)=o(K)$ in negative log.

For fixed $\eta>0$ the fraction of signed returns on supports with signing multiplicity greater than

~~~math
                   \exp(l\ln2-wH+\eta K)
~~~

is exponentially small in $K$. Indeed in [the real moment formula (1)–(4)](the-real-moments-between-one-and-three-signings.md#the-rates), the limiting right derivative of the log moment sum at one, on scale $wH$, is $v\ln2-1$. This follows from the last branch of (3) there for $v>1/\ln2$ and from (4) at equality. Apply Markov at small fixed order $s>0$ under the law weighted by the signing count. The moment used is $Z_{1+s}/Z_1$.

Discard pairs with either half exceptional, and then let $\eta$ decrease to zero sufficiently slowly. On forgetting the signs we have at least $\binom wl^2 e^{-o(K)}$ disjoint ordered pairs of successful sets. Their unions have at most $\binom wK$ possible values. Cauchy–Schwarz yields

~~~math
         E\ge \frac{\binom wl^4}{\binom wK}e^{-o(K)},\qquad
            \left(\frac{E}{\binom ml^2}\right)^{1/K}
                   \ge 2c-o(1)
~~~

by Stirling. This attains (1).

## Sharpness of the one-step inequality

On the [long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) forced by failure of growth take $m=n$ and $K=2l\sim nH$ at the rarest even size. We just proved $A\to\ln2$ in [the finite experiment](the-energy-of-any-sparse-layer-and-the-entropy-of-one-more-power.md#a-finite-experiment). For each tolerance $\eta>0$ pass to a subsequence and choose $L$ and $\delta$ so (3) holds for the first $2n$ sites at the unit, with the same flag and coin probabilities throughout. In detail $q=\delta K/(pn)$ is at least $(\delta/2)H/p$ eventually, so use the flagged theorem at $\delta/2$ with $L=2L_0$. Adding the negative trials cannot decrease entropy. The resulting two-sign sum also has unchanged entropy after reduction since any difference on $2n$ sites has coefficients of magnitude at most two, and every nonzero difference has absolute norm at most $(4n)^d e^{2nH}<P$.

Thus $F_{2n}\ge(1-\eta)2nH-o(K)$ while $F_n\le nH+o(K)$ by the embedding count with bounded digits. Decreasing increments give

~~~math
       D=\frac nK(F_n-F_{n-1})
            \ge\frac{F_{2n}-F_n}{K}\ge1-2\eta-o(1).
~~~

Also $D\le F_n/K\le1+o(1)$. Hence the product $AD$ can approach $\ln2$ arbitrarily closely if growth fails. In particular a proof of the required gap by increasing the entropy increment must use a property that rules out this simultaneous behavior.
