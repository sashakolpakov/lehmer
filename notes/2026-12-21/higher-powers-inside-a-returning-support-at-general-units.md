# Higher powers inside a returning support at general units

## A relation on every site and separation at the square

Let $\theta$ run through nontorsion algebraic units of degree $d$ and log Mahler measure $H\to0$. Use the positions $0,\ldots,n-1$, with $M=nH\to\infty$ and $d\ln(6n)=o(M)$. Choose an even $k$ with $k/M\to\lambda\in(0,1]$. A $k$-set $S$ is returning if

~~~math
 T(S)=\#\left\{\sigma\in\{-1,1\}^S:
       \sum_{i\in S}\sigma_i=\sum_{i\in S}\sigma_i\theta^i=0\right\}>0 .
~~~

Choose $S$ uniformly among returning sets. Alternatively choose a uniform successful signing, so the set is sampled proportionally to $T(S)$.

Suppose $\deg(\theta^2)=d$. With either law one can delete $o(M)$ positions from $S$ so that on the remainder **all sums at the square with digits $0,1,2,3$ are distinct**, with probability tending to one. For binary sums there is an explicit exponential estimate. If $\ell(S)$ is the largest support size of a ternary relation at $\theta^2$ inside $S$, including the empty relation, then

~~~math
              \boxed{\displaystyle
       \ln\mathbb E (3/2)^{\ell(S)/2}=o(M).}                         \tag{1}
~~~

The estimates allow $k/M$ to approach one from either side. They include both support sizes in the [binary exchange bound](binary-subsets-inside-a-returning-support.md#the-support-and-its-binary-sums). There is no restriction on the number or arguments of expanding conjugates. The [estimate for one real expanding conjugate](binary-subsets-inside-a-returning-support.md#all-higher-powers-on-one-retained-set) gives a more precise deletion rate in its setting.

Here and below a deletion bound $o(M)$ in probability means that for each fixed $\epsilon>0$ the chance of needing more than $\epsilon M$ deletions tends to zero. We obtain $e^{-\Omega_\epsilon(M)}$ for this probability.

## A weighted count at a second unit

More generally allow $0<\lambda\le1/\ln2$. Take a second algebraic unit $\beta$, possibly varying, with

~~~math
          \ln M(\beta)\ge JH,\qquad J>1,\qquad R=\max(1,\lambda),
~~~

where $J$ is fixed and $M(\beta)$ denotes Mahler measure. Fix an integer $B\ge1$. For $\gamma\ge0$ put

~~~math
 Y(S)=\sum_{\substack{v\in\{-B,\ldots,B\}^S
                    \\ \sum_{i\in S}v_i\beta^i=0}}
                   e^{\gamma|\mathrm{supp}\,v|}.
~~~

For fixed $0<\tau<1$ satisfying

~~~math
       e^{\tau\gamma}\le 1+\frac{\tau(J-1)}R,\qquad
       (1+2B e^\gamma)^\tau\le 1+\frac{\tau J}R ,
                                                                         \tag{2}
~~~

we claim, for both laws,

~~~math
                         \boxed{\ln\mathbb E Y(S)^\tau=o(M).}        \tag{3}
~~~

Some $\gamma,\tau>0$ work whenever $R\ln(2B+1)\lt J$. Indeed first take $\gamma$ sufficiently small, then compare derivatives at $\tau=0$. At $\beta=\theta^2$ with no degree drop we have $J=2$. For $R=B=1$ take $\tau=1/2$, $\gamma=\ln(3/2)$, giving (1). For $R=1$ and $B=3$ use $\ln7<2$.

A relation with largest support among those with digits in $[-B,B]$ has support size at most $\ln Y(S)/\gamma$ for positive $\gamma$. Removing its support leaves no nonzero relation in that alphabet, since a disjoint one could be added to it. This is exactly distinctness for digits $0,\ldots,B$. Markov's inequality proves the deletion claim in the strict range. We treat the endpoint $R\ln(2B+1)=J$ below.

## Entropy with the extra digits

Write $\mathsf H$ for entropy in nats. Put $Z=\sum_{|S|=k}T(S)$ and let $\mathcal F$ be the returning $k$-sets. We use

~~~math
 \begin{aligned}
      \ln(k!Z)&=k\ln(2n)+M f(\lambda)+o(M),
       & f(\lambda)&=\lambda\ln\min(\lambda,1)-\min(\lambda,1),
       \\ \ln |\mathcal F|&=\ln Z+o(M).
 \end{aligned}                                                       \tag{4}
~~~

The first line follows from the [first moment of balanced signings](../2026-12-20/fractional-moments-of-balanced-signings-on-a-random-set.md#the-signing-law), since $\ln(k!\binom nk)=k\ln n+o(M)$. For $\lambda\le1$ the same theorem gives $\ln\sum T(S)^2=\ln Z+o(M)$, so Cauchy–Schwarz gives the second line. This includes $\lambda=1$ regardless of the direction of approach. For $1<\lambda\le1/\ln2$ use the [probability of a successful set](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#statement).

Let $U=\sum_{|S|=k} T(S)Y(S)^\tau$. It suffices by (4) to show $\ln U\le\ln Z+o(M)$. Draw a set with probabilities proportional to these summands, give it a uniform successful signing and, independently conditional on $S$, draw $v$ with probabilities proportional to its weights in $Y(S)$. Order the sites uniformly. Let $W$ be the ordered word of triples $(i,\sigma_i,v_i)$ and $W_0$ the projection omitting $v_i$. Then

~~~math
 \ln(k!U)=(1-\tau)\mathsf H(W_0)+\tau\mathsf H(W)
                              +\tau\gamma\mathbb E|\mathrm{supp}\,v|.  \tag{5}
~~~

Indeed $\mathsf H(W_0)=\ln(k!U)-\tau\mathbb E\ln Y(S)$ and the added conditional entropy is $`\mathbb E\ln Y(S)-\gamma\mathbb E|\mathrm{supp}\,v|`$. Both word entropies are at least $k\ln n-O(M)$ by $U\ge Z$, (4) and $Y(S)\le(1+2B e^\gamma)^k$.

Use the [short exchangeable block argument](../2026-12-20/the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings). Given small fixed $\kappa>0$, take a prefix $A$ of length $b$ and the following block $D$ of length $q$, with $b+q\le k/2$, $b/q\le\kappa$ and $u=q/M$ bounded below at fixed parameters, such that

~~~math
      h_b-h_{b+q}\le\kappa,\qquad
      h_i=\mathsf H(W_{i+1}\mid W_1,\ldots,W_i).
~~~

Indeed the $h_i$ are nonincreasing by exchangeability and stay within a constant of $\ln n$ through $k/2$ by the total entropy bound. Use more successive intervals than this variation divided by $\kappa$, with endpoints in a geometric progression of ratio larger than $1+1/\kappa$.

Write $P$ for the next-letter law given $A$ and $P_0$ for its projection. Define $X_0$ and $X$ to be the block sums with respective letter values

~~~math
                \sigma\theta^i,\qquad (\sigma\theta^i,v_i\beta^i).
~~~

For the two words we have

~~~math
 \begin{aligned}
 \mathsf H(W_0)&\le k\mathbb E\mathsf H(P_0)-\mathsf H(X_0\mid A)+O(b),
 \\ \mathsf H(W)&\le k\mathbb E\mathsf H(P)-\mathsf H(X\mid A)+O(b).
 \end{aligned}                                                       \tag{6}
~~~

In both lines record the **full prefix** at cost at most $b\ln(2n(2B+1))$. Conditional on it, the block and suffix each determine the appropriate block sum, since the full sum vanishes. Their mutual information therefore pays at least the indicated sum entropy. Bound the remaining letter entropies by subadditivity and exchangeability. Replacing the prefix cost by $b$ copies of the one-letter entropy costs $O(b)$ since $\mathbb E\mathsf H(P_0)\ge h_b-\ln(2B+1)$. In particular both conditional sum entropies are $O(M)$.

## Entropy contributed by the marked letters

Fix small $\alpha>0$. Mark every triple of conditional probability at least $\alpha/n$ under $P$. At each position use the following two numbers, depending on the prefix.

| Marked pairs $(\sigma,v)$ at the position | $a_i$ | $d_i$ |
| --- | ---: | ---: |
| None | 0 | 0 |
| Only $v=0$ | 1 | 1 |
| One rational direction with $v\ne0$ | 1 | $J$ |
| Two independent directions | 1 | $1+J$ |

The direction is that of $(\sigma,v)$ in $\mathbb Q^2$. In the third row $v/\sigma$ is a single nonzero value, so knowing $\sigma$ determines $v$. We claim that for any $\eta>0$, on a further subsequence of any subsequence and with $\kappa$ sufficiently small,

~~~math
 \begin{aligned}
 \mathsf H(X_0\mid A)&\ge H\mathbb E\sum_i a_i-\eta M-o(M),
 \\ \mathsf H(X\mid A)&\ge H\mathbb E\sum_i d_i-\eta M-o(M).
 \end{aligned}                                                       \tag{7}
~~~

We detail the entropy comparison for the two different bases.

### Independent coins at the marked sites

Given the marked letters and either choice of values, take independent Poisson counts of mean $t=\delta H/p$ on each marked letter. Reveal the counts and for each copy include the value independently with probability $p=e^{-L/\delta}$. Here $L$ is fixed first, then $\delta>0$ sufficiently small and fixed. All entropies of these independent sums are conditional on the counts.

For scalar powers of $\theta$ or $\beta$ on any set of sites the [sparse coin estimate](overlap-at-every-prescribed-translation-below-the-mask-threshold.md#sparse-probes-on-the-doubled-interval) supplies at least $(1-\xi)H$ or $(1-\xi)JH$ per site respectively, up to $o(M)$ in total, for any prescribed small $\xi>0$. Apply it with scales $H$ and $JH$, respectively, on an interval containing the $n$ positions. Poisson counts are allowed because changing from Bernoulli offers at fixed $\delta,p$ costs $O_{\delta,p}(nH^2)=o(M)$ by coupling and charging each unmatched offer at most $\ln2$. This estimate is uniform in the sites and signs, including when the measure of $\beta$ stays away from zero. One may use a single $L$ for both bases and any fixed finite list of positive constant multiples of the intensity $t$. Indeed for a required scale $cH$ and intensity $c't$, if the scalar theorem gives $L_0$, apply it at $\delta'=L_0\delta/L$. The coin probability is unchanged and the required intensity is at most $c't$ for $L\ge cL_0/c'$. Increasing the intensity increases the conditional entropy by independent Poisson addition. Take successive subsequences for the two bases.

For $X_0$ keep one marked letter at every active site. For $X$, the following auxiliary values are integer combinations of boundedly many marked values and their negatives, at the same site. Take $D_{\rm aux}=\mathrm{lcm}(1,\ldots,2B)$.

* Wherever some marked $v\ne0$, take one value $(c_i\theta^i,D_{\rm aux}\beta^i)$, multiplying that marked pair by $D_{\rm aux}/v$.
* Wherever only $v=0$ is marked, or there are two independent directions, take $(D_{\rm aux}\theta^i,0)$. In the independent case use the two-by-two adjugate, since the absolute determinant is between one and $2B$.

For independent probes on these auxiliary values, first read the second coordinate. It receives the scalar bound at $\beta$ since multiplication by $D_{\rm aux}$ is injective. For the entropy of the first coordinate conditional on the second, condition further on all coins used in the first bullet. The remaining pure first-coordinate probes give the scalar bound at $\theta$. Thus at any required fixed positive multiple of $t$ the auxiliary entropy is at least

~~~math
                 (1-\xi)H\sum_i d_i-o(M).
~~~

### Passing from the auxiliary values to the marked ones

Here is the [integer combination argument](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) specialized to these values. Let $g(u')$ be the conditional entropy at intensity $u'$ per marked value. Write $f(u')$ for the entropy when independent copies of their negatives at the same intensity are also included. Let $C_0$ bound the total number of signed summands in the auxiliary values per site, including repetitions.

For an independent Bernoulli coin, the entropy increase on adding a value with that coin is its mutual information with the resulting sum. The sum of these expected increments over the marked values and their negatives is $f'(u')$ by differentiating the Poisson probabilities. Increments decrease under independent addition by data processing, so $f'(u')\le f(u')/u'$. For an auxiliary increment split the old probes into $C_0$ independent lists at intensity $u'/C_0$. Place each summand of the auxiliary value in a separate list, using the same new coin for all. Observing the list sums gives at least as much information about this coin as observing their sum, and at most the sum of the individual mutual informations by conditional independence given the coin. The split counts do not change the conditional law of the original sum given the pooled counts. Hence the total of the auxiliary increments is at most

~~~math
                C_0 f'(u'/C_0)\le C_0^2 f(u')/u'.
~~~

Adding the independent auxiliary probes at intensity $t'$ now gives their entropy at most $(1+C_0^2 t'/u') f(u')$. Indeed the sum has entropy at least that of the auxiliary probes by conditioning further on the older coins, and each new increment costs at most its initial value.

For three independent lists of the original probes with sums $R_1,R_2,R_3$ at intensity $u'$, the pair $(R_1+R_3,R_2+R_3)$ determines $R_1-R_2$ and still has entropy at least that of $R_3$ given $R_1,R_2$. Thus $2g(2u')\ge f(u')+g(u')$. Choose a large fixed integer $l$ and put $t'=ct$ with $c>0$ so small that $C_0^2 2^l c\le\xi$. Apply the comparisons at $u'=t/2,\ldots,t/2^l$. Iteration gives

~~~math
              g(t)\ge \frac{(1-2^{-l})(1-\xi)}{1+\xi}
                             H\sum_i d_i-o(M).
~~~

Choose $\xi$ small and $l$ large in terms of $J,\eta$, then $c$ and finally $L$ as above.

### Passing to the dependent block

Use the [comparison with the entropy of the block sum](../2026-12-20/the-real-moments-between-one-and-three-signings.md#what-each-active-direction-contributes), based on the [dummy-slot comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available). Use the full letters for either choice of value. The expected entropy of the independent probes given $A$ and their counts is at most the corresponding conditional block-sum entropy plus

~~~math
             M\left[\kappa u+
               O\left(\frac{\delta/u+L\sqrt\kappa}{\alpha}\right)+o(1)
               \right].                                             \tag{8}
~~~

The comparison uses just the entropy drop $h_b-h_{b+q}\le\kappa$, the marked probability cutoff and an $O(M)$ upper bound on the conditional sum entropy with dummy slots. Here (6) supplies the latter bound by the [cut inequality (5)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available), without a degree restriction on $\beta$. Choose $\kappa$ small after fixing $\alpha,L$, then $\delta$ small compared with the positive lower bound on $u$. This proves (7) with the desired error.

## Counting the possible letters

Given the prefix, put $w_i=(1-\tau)a_i+\tau d_i$ and define

~~~math
 D_i=\sum_{\sigma=\pm1}
       \left(\sum_{v:(\sigma,v)\text{ marked at }i}
                              e^{\gamma\mathbf1_{v\ne0}}\right)^\tau .
~~~

By (2) and the four rows of the table, $D_i/2$ is respectively at most $0,1,1+\tau(J-1)/R,1+\tau J/R$. Thus

~~~math
                 D_i/2\le \mathbf1_{a_i>0}+(w_i-a_i)/R.
~~~

Put $K=1+2B e^\gamma$. The conditional one-letter entropies with their bonus satisfy

~~~math
 \begin{aligned}
 &(1-\tau)\mathsf H(P_0)+\tau\mathsf H(P)
                  +\tau\gamma\Pr_P(v\ne0)
 \\ &\hspace{10mm}\le \ln\left(\sum_i D_i+2nK\alpha\right)
                        +2(2B+1)\alpha\ln(1/\alpha).
 \end{aligned}                                                       \tag{9}
~~~

Indeed give each marked letter weight $e^{\gamma\mathbf1_{v\ne0}}$, and each other letter that weight times $\alpha^{1/\tau}$. Replacing the bonus by $\tau$ times the log weight costs at most the last term since the unmarked probability is at most $2(2B+1)\alpha$. First apply the Gibbs inequality to the conditional entropy of $v$ given $i,\sigma$ plus its expected log weight. Then apply it to the law of $i,\sigma$. This gives the logarithm of the sum over $i,\sigma$ of the total weights there raised to $\tau$. By subadditivity of this power, unmarked letters add at most $K^\tau\alpha\le K\alpha$ for each $i,\sigma$.

Insert (7) and (9) in (5)–(6). By exchangeability the expected bonus per letter is the expected fraction of nonzero witness digits. Put $z=K\alpha+\sum_i D_i/(2n)$. We have $\sum_i w_i/n\ge Rz-(R-1)-RK\alpha$ since $\sum_i a_i\le n$. Consequently, with arbitrarily small limiting error on scale $M$,

~~~math
 \ln(k!U)\le k\ln(2n)+
      \mathbb E\left[k\ln z-M(Rz-(R-1))\right]+o(M).
~~~

Here we let the error tolerance in (7), the mark cutoff $\alpha$ and the prefix fraction go to zero. The estimate can be applied on a further subsequence of any violating subsequence. The expression in brackets is at most $M f(\lambda)+o(M)$, by optimizing at $z=k/(MR)$. This is the function in (4), including at $\lambda=1$. This proves (3).

## The endpoint and simultaneous powers

If $R\ln(2B+1)=J$, take $\gamma=0$. For small $\tau$ the last row in the bound on $D_i/2$ now uses $(2B+1)^\tau\le1+\tau J/R+O_B(\tau^2)$. Thus $\sum_i w_i/n\ge Rz-(R-1)-RK\alpha-O_{B,R}(\tau^2)$ and

~~~math
              \ln\mathbb E Y(S)^\tau\le O_{B,R}(\tau^2 M)+o(M).
~~~

For any fixed $\epsilon>0$, take $\tau$ sufficiently small and apply Markov to get $\ln Y(S)\le\epsilon M$ except with exponentially small probability. As in the [deletion argument for a random set](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#enlarge-before-counting-relations), remove a small fixed proportion of the sites at random. Each relation of support size at least $\epsilon' M$ survives with probability at most $e^{-c\epsilon' M}$ for fixed deletion proportion, with $c>0$. Choose $\epsilon\lt c\epsilon'$. A union bound supplies a thinning with no such long relation. Remove a longest remaining relation. The two deletion proportions can be arbitrarily small.

If $\deg(\theta^j)=d$, then $\ln M(\theta^j)=jH$ by the conjugate formula. Thus a **single** deletion of $o(M)$ positions gives simultaneous injectivity with digits $0,\ldots,B_j$ at any fixed finite list of powers $j\ge2$ of full degree with $R\ln(2B_j+1)\le j$, by taking the union of the deletions. On reducing to an $n$-bit prime, all the equalities used here are preserved for such a fixed list. A nonzero difference has log absolute norm at most $d\ln(Cn)+njH<\ln p$ eventually, for fixed digit bound $C$.

There is also uniformity over the higher powers separately. Suppose all powers of $\theta$ have full degree. For $\lambda\le1$ and $B=3$, with probability tending to one the longest relation at **each** $\theta^j$, $j\ge2$, has size $o(M)$, uniformly in $j$. Indeed (3) with $J=2$ is uniform in the choice of $\beta$ along the sequence. There is an expanding conjugate of log modulus at least $H/d$. When $jH/d\ge\ln(B+1)$ its leading term dominates all earlier ones for every nonzero word with digits in $[-B,B]$. The number of remaining powers is $O_B(d/H)$ and $\ln(d/H)=O(\ln n)=o(M)$, so the exponential bounds allow a union bound. These separate deletions need not give one common retained set for the entire unbounded list.

The degree hypothesis can be met if arbitrarily small positive log measures exist. Minimize positive log measure through a growing degree cutoff and break ties by least degree. The [class product argument](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#how-a-vanishing-infimum-produces-alternation) shows that each such unit retains its degree under every positive power. The estimates give necessary properties of any sequence obtained this way. They do not exclude its existence.
