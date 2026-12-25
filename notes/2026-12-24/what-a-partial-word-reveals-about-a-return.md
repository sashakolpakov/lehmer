# What a partial word reveals about a return

## Reading a list of actual powers

Suppose uniform exponential growth fails. At any minimizing prime and multiplier $(p,x)$ on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), let $n$ be the bit length and write

~~~math
      S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
                    \qquad s=S/n\to0 .
~~~

Take $2l$ independent uniform positions in $[0,n)$, with $2l/S\to t\in(0,\infty)$. Add their powers of $x$ with $l$ plus and $l$ minus signs. Denote a zero sum by $\mathcal R$. Put

~~~math
        u=\min(1,t),\qquad \phi(t)=u+t\ln(1/u).
~~~

**Theorem.** We have $`\Pr(\mathcal R)=\exp(-\phi(t)S+o(S))`$. Take any prescribed set $A$ of slots, with $`|A|/S\to a\in(0,t)`$, of either sign in any proportions. Let $X$ be their signed sum. Write $`q_X`$ for its original mass function, $`q_X^*`$ for its mass function given $\mathcal R$, and use the [likelihood ratio](two-positions-in-a-random-additive-relation.md#likelihoods-on-subsets-of-a-relation)

~~~math
       r_A=\frac{\Pr(\mathcal R\mid\text{draws on }A)}{\Pr(\mathcal R)}
                         =\frac{q_X^*(X)}{q_X(X)}.
~~~

Under the conditional law,

~~~math
   \boxed{\displaystyle
       \frac{\ln r_A}{S}\longrightarrow a\ln(1/u),\qquad
       \frac{-\ln q_X^*(X)}{S}\longrightarrow u .}                      \tag{1}
~~~

Here and below the probability of a deviation by any fixed $\epsilon>0$ is at most $`\exp(-\Omega_\epsilon(S))`$, with constants allowed to depend on the fixed parameters. In particular at $t\ge1$ the return costs $S+o(S)$ nats while revealing any fixed proper fraction of the draws costs $o(S)$ nats of relative entropy. The concentration holds simultaneously for any prescribed $\exp(o(S))$ splits with both fractions bounded below, using $`|A|/S`$ in (1). This follows by compactness and the union bound. It includes all successive prefixes in this range.

More generally partition the slots into $h$ groups of positive limiting fractions, with $h$ fixed. Let $Z$ be the vector of their signed sums. For any fixed integer matrix $L$ with $h$ columns let $r$ be its row rank over $\mathbb Q$ modulo the line of all ones. Under the same conditioning,

~~~math
   \boxed{\displaystyle
       \frac{-\ln q^*_{LZ}(LZ)}S\longrightarrow r u,\qquad
          \mathsf H(LZ\mid\mathcal R)=r u S+o(S).}                    \tag{2}
~~~

Thus even below $t=1$ each independent reading carries the same fraction $u$ of the full log count. For example the difference of two group sums carries $uS+o(S)$ nats when at least one other group is present. We [prove (2)](#integer-combinations-of-partial-sums) using auxiliary groups.

## Words at successive widths

Here is a version for lists and biased digits together. All results also work directly at a nontorsion unit $\alpha$ with $H=\ln M(\alpha)\to0$, degree $d$, $s=H$, $S=ns$ and $d\ln(6n)=o(S)$, using $\alpha$ in place of $x$. At the minimizing primes [the lift (4)–(5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) has $H\sim s$ and the same degree bound.

Partition $[0,n)$ into consecutive intervals. On each interval of length $N$ write $M=Ns$. We allow even a growing number of intervals provided

~~~math
                      d\ln(6n)=o(\min M).
~~~

Form two independent sums $X,Y$ by adding independent contributions on these intervals. On one interval use the following inputs in $X$.

* Take a list of independent uniform positions with replacement. Multiply each corresponding power by a prescribed nonzero bounded integer. The coefficients may differ.
* One may also use a bounded number of independent uniform subsets of specified sizes, each with one fixed nonzero bounded integer coefficient on all its powers. Write $aM$ for the actual list length plus the sum of the subset sizes.
* At every site add independent digits times its power, with a bounded number of trials per site. A digit is zero or a bounded nonzero integer. The total of the nonzero probabilities at each site is $\lambda s$. The individual probabilities and the nonzero symbols may vary.

All inputs are independent except for sampling within a subset. Use parameters $b,\mu$ instead of $a,\lambda$ in $Y$. All four parameters are nonnegative and bounded uniformly. A list can equivalently be split by its coefficients. Call inputs **paired** if the list entries, subsets and digit trials can each be paired with independent copies of opposite sign, on the same interval and, for digit trials, at the same site. Joint pairing allows the two members to belong to different words.

For $0\le w\le1$ define

~~~math
 \begin{aligned}
        C_X(w)&=a\ln(1/w)+\lambda(1-w),
        \\ C_Y(w)&=b\ln(1/w)+\mu(1-w),
        \\ F&=\min_{0\le w\le1}\{w+C_X(w)+C_Y(w)\}.
 \end{aligned}                                                       \tag{3}
~~~

Use the limit at zero. Under joint pairing the return $`\mathcal R=\{X+Y=0\}`$ satisfies

~~~math
            -\ln\Pr(\mathcal R)=\sum_{\rm intervals} M F+o(S).        \tag{4}
~~~

Suppose also that both $a+\lambda$ and $b+\mu$ are bounded below by a positive constant on each interval. Assume the parameter vectors range over a fixed compact set avoiding $a+b=0,\ \lambda+\mu=1$ simultaneously. Then (3) has a unique minimizer $u$ on each interval. It equals $1$ if $a+b+\lambda+\mu\ge1$ and $(a+b)/(1-\lambda-\mu)$ otherwise. Given $\mathcal R$, the following deviations are $o(S)$ in probability with the same exponential tail convention as (1),

~~~math
 \begin{aligned}
       \ln\frac{q_X^*(X)}{q_X(X)}
                     &=\sum_{\rm intervals} M C_X(u)+o(S),
                \\ -\ln q_X^*(X)&=\sum_{\rm intervals} M u+o(S).
 \end{aligned}                                                       \tag{5}
~~~

For purely biased words this distinguishes intervals of total activity above one, which contribute $M$, from those below one, which contribute zero to the conditional entropy at this scale. No separate return is imposed at a boundary.

## Mixed powers of the two mass functions

Let $\rho,\sigma>0$ with $k=\rho+\sigma-1>0$. Define

~~~math
 \begin{aligned}
    I_{\rho,\sigma}(z)
        &=\sum_y q_X(y)^\rho q_Y(z-y)^\sigma,
    \\ G_{\rho,\sigma}
        &=\min_{0\le v,w\le1}\left\{
         \rho C_X(v)+\sigma C_Y(w)
         +\max_{\max(0,\rho-1)\le\theta\le\min(\rho,k)}
                  [\theta v+(k-\theta)w]\right\}.
 \end{aligned}                                                       \tag{6}
~~~

The first line is for the full sums, the second for each separate interval. Uniformly in $z$, without any pairing,

~~~math
                \ln I_{\rho,\sigma}(z)
                       \le -\sum_{\rm intervals}M G_{\rho,\sigma}+o(S).
                                                                         \tag{7}
~~~

At $z=0$ equality to $o(S)$ holds in each of the following cases.

* $\rho=\sigma=1$ and the two words are jointly paired.
* $\rho,\sigma\ge1$ and each word is separately paired.
* $\rho=1$, $`0<\sigma<1`$, and the inputs of $Y$ consist of an opposite copy of $X$ and separately paired additional inputs on each interval. The interchanged case holds as well.

For example, under separate pairing the conditional Rényi entropy at every fixed $`1<\tau<\infty`$ is

~~~math
       H_\tau(q_X^*)=
          \sum_{\rm intervals}M\frac{G_{\tau,\tau}-\tau F}{\tau-1}
                      +o(S),                                         \tag{8}
~~~

since $`q_X^*(y)=q_X(y)q_Y(-y)/\Pr(\mathcal R)`$. For $\rho,\sigma\ge1$ the maximum in (6) equals $\rho v+\sigma w-\min(v,w)$. For $\rho=\sigma=1$ the whole minimum equals $F$, by increasing the smaller of $v,w$ to the larger.

At infinity (8) becomes

~~~math
    -\ln\max_y q_X^*(y)
      =\sum_{\rm intervals} M\left[
         \min_v(v+C_X(v))+\min_w(w+C_Y(w))-F\right]+o(S).
~~~

Indeed the two minima bound the original largest atoms by (10) and are attained to the stated precision at zero by applying (4) with the other word empty.

## Costs on a single interval

We give the estimates at the unit. At the prime every input used below has coefficients polynomially bounded in $n$. A nonzero difference of two such readings at the unit has absolute norm at most $\exp(nH+O(d\ln(6n)))\lt p$, so equality of readings transfers exactly. For a target in (7) with a representation, lift it by any one representation. This also explains why the comparisons remain valid for a sum of several intervals.

On an interval of length $N'$ inside $[0,n)$, the number of possible readings with polynomially bounded coefficients is at most

~~~math
                    \exp(N'H+O(d\ln(6n))).                            \tag{9}
~~~

Shift to start at zero. In the embedding corresponding to a conjugate $z$ use radius $`n^{O(1)}\max(1,|z|)^{N'}`$. Distinct readings are separated by at least one in maximum complex distance by the integral norm. Count disjoint cubes of side $1/2$ in real coordinates, using two coordinates for each conjugate pair.

For a fixed $c\ge1$ write $\tau=c/(c-1)$, with $\tau=\infty$ at one. On one interval we claim

~~~math
          H_\tau(q_X)\ge M\min_{0\le v\le1}
                   \{v+c C_X(v)\}-o(M).                              \tag{10}
~~~

Here $`H_\tau`$ denotes log power sum divided by $1-\tau$, or negative log largest atom at infinity. We detail the passage to prescribed counts in (10).

Group the independent list entries by coefficient. Treat each group and each subset separately. For a count $`m=a_i M`$ introduce a trial at each of $D$ cells at every site of the interval, with success probability $`r_i s/D`$. Each success contributes the corresponding coefficient times the power at that site. Take $D=1$ for a subset and $D=n^3$ for a list group. Use $`r_i=r a_i/a`$ for a bounded $r>0$ when $a>0$, omitting empty groups. For $a=0$ simply use $r=0$.

Conditioning these groups to have their specified counts costs, in negative log probability,

~~~math
                    M\big(r-a+a\ln(a/r)\big)+o(M).                   \tag{11}
~~~

Indeed expand the binomial probabilities using $\ln m!=m\ln m-m+O(\ln(2+m))$. The errors per group are $O(\ln(2+n)+M s)$ for bounded $a,r$. The convention at $a=r=0$ is zero. Given the count we sample cells without replacement. For list groups order the cells uniformly. Every prescribed site sequence has probability at least $\exp(-O(m^2/D))$ times its probability under sampling sites with replacement, since each factor in the numerator has at least $D-m+1$ choices of cell. Thus the unconditioned output masses dominate those of $X$ multiplied by the exponential of minus (11), including the error.

For the unconditioned system the [rare trial bound (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) gives entropy at least $M\min(1,c(r+\lambda))-o(M)$. It allows arbitrarily many trials per site with bounded total activity in units of $H$. For constant scalar coefficients every kept site gives one formal dimension, and $H\sim s$. By the mass comparison subtract $c$ times (11) from this bound. If $c(a+\lambda)\ge1$ use $r=a$. Otherwise when $a>0$ use $r=1/c-\lambda$. Substitution gives (10), including the direct no-list case. All these bounds are uniform for bounded input parameters and fixed $c$, since a violating sequence would contradict the rare trial bound on the selected intervals.

Choose $\theta$ strictly inside the range in (6). Apply Hölder to the two factors of $`I_{\rho,\sigma}`$ using reciprocal exponents $\rho-\theta$ and $\sigma-(k-\theta)$. These are positive and sum to one. The two Rényi orders are $\rho/(\rho-\theta)$ and $\sigma/(\sigma-k+\theta)$, both above one. By (10) we get the negative log lower bound in units of $M$

~~~math
       \min_v\{\theta v+\rho C_X(v)\}
        +\min_w\{(k-\theta)w+\sigma C_Y(w)\}-o(1).
~~~

Maximizing the main term gives exactly (6) by convex minimax. Explicitly, restrict $v,w$ to $[\delta,1]$, where the function is continuous, convex in the pair and affine in $\theta$. Truncating up from zero costs at most $k\delta$ since both $C$ functions decrease weakly. The objective after minimization is Lipschitz in $\theta$ with constant one, so a fixed finite mesh of interior values suffices at any fixed tolerance. This proves (7) on one interval.

## Matching contributions

Restrict a word to a fraction $v>0$ of the interval, taking the initial $\lfloor vN\rfloor$ sites. Require all list and subset positions to be inside and all digit trials outside to vanish. This costs $`M C_X(v)+o(M)`$ for $X$. Indeed a list costs $`a_{\rm list}M\ln(1/v)+o(M)`$, a subset has the same cost per entry by the ratio of binomial coefficients since its density tends to zero, and the digit cost follows by expanding the logs. Conditioning leaves the same types of input inside. A restriction in $X$ is charged with coefficient $\rho$ in (6) and one in $Y$ with coefficient $\sigma$.

For two jointly paired words restricted to the same fraction $v$ the conditional probability of return is at least $\exp(-v M-o(M))$. Their combined sum is a difference of independent copies, so this follows by Cauchy–Schwarz and (9). This proves the matching bound at $(1,1)$ by (3).

For $\rho,\sigma\ge1$ suppose the words are separately paired. Use fractions $v,w$ for $X,Y$ respectively, say $v\ge w>0$. In $X$ split each list group and subset between the inner fraction $w$ and the remaining portion of $v$ in the natural proportions $w/v$ and $1-w/v$, rounding the counts identically on paired groups. This costs $o(M)$ by the binomial or hypergeometric probabilities and Stirling's estimate, with no split when $v=w$. For list groups one can first divide entries by coefficient, with opposite coefficients in paired groups. Subset choices on disjoint portions are independent after fixing their counts. The list **sums** have the same independence because labels within each group have identical coefficients. Digit trials already split independently.

The outer part of $X$ returns by itself with probability at least $\exp(-(v-w)M-o(M))$. Its cost is multiplied by $\rho$. On the inner part the two conditional mass functions $P,Q$ satisfy

~~~math
                  \sum_y P(y)Q(-y)\ge \exp(-w M-o(M)).
~~~

Discard terms with either mass less than $\exp(-(w+\epsilon)M)$. This loses at most twice that threshold. On the remaining terms use each threshold to bound the respective extra powers $\rho-1,\sigma-1$ from below. Letting $\epsilon$ tend to zero, the inner cost is at most $kw M+o(M)$. The combined cost beyond the restrictions is therefore at most $(\rho v+\sigma w-w)M+o(M)$, as required. Interchanging the two words covers $v\lt w$.

For $\rho=1$, $`0<\sigma<1`$, the maximum in (6) is $\sigma\max(v,w)$ so take $v=w$. Under the stated copying hypothesis the restricted law of $-Y$ is that of $X'+T'-T''$ with $X'$ a copy of the restricted $X$ and $T',T''$ independent copies, all independent. Writing $P$ for the restricted mass function of $X$ and $Q$ for that of $X'+T'$, the inner contribution is

~~~math
        \sum_y P(y)(\mathbb E Q(y+T''))^\sigma
          \ge \mathbb E Q(X+T'')^\sigma
          = \sum_z Q(z)^{1+\sigma}
          \ge \exp(-\sigma v M-o(M)),
~~~

by concavity and (9). This gives the last matching claim. In these arguments one can restrict the positive fractions to a fixed finite mesh at any fixed accuracy, rounding upwards with cost at most $k$ times the mesh size in (6). This handles zero endpoints by limits and makes the errors uniform.

## Combining the intervals

At each cut at position $j$, for a prescribed total sum of $X+Y$, the right reading divided by $\alpha^j$ has at most $\exp(O(d\ln(6n)))$ possibilities. Fix one representation and take differences. The normalized right difference is integral. At conjugates of modulus at most one use the right polynomial, and at those of modulus above one use the negative left difference divided by the same power. Both give polynomial bounds on all embedding coordinates, so the packing argument in (9) applies. Thus all possible tuples of interval totals for the given target number $\exp(o(S))$, by the bound on the shortest interval.

In $`I_{\rho,\sigma}(z)`$ expand the masses at $y,z-y$ into sums over tuples of interval readings. Each has at most $\exp(o(S))$ terms by the same cut argument for a single word. For $D$ nonnegative summands use

~~~math
               \left(\sum_i c_i\right)^\rho
                   \le D^{(\rho-1)_+}\sum_i c_i^\rho,
~~~

and similarly for $\sigma$. Grouping by tuples of interval totals leaves at most $\exp(o(S))$ products of the separate mixed sums, proving (7). Conversely at zero retain the tuples in which every interval returns. The reverse power inequality with factor $D^{\min(0,\rho-1)}$ and its analogue for $\sigma$ give the product lower bound up to $\exp(o(S))$. This proves all matching assertions.

## From mixed moments to likelihoods

Under the hypotheses of (5) we have, uniformly as $\rho,\sigma\to1$,

~~~math
     G_{\rho,\sigma}
         =F+(\rho-1)(u+C_X(u))+(\sigma-1)(u+C_Y(u))
                                  +o(|\rho-1|+|\sigma-1|).            \tag{12}
~~~

Indeed at $(1,1)$ the unique minimizing pair is $(u,u)$ since both costs are strictly decreasing. As the parameters approach $(1,1)$ every minimizing pair tends to $(u,u)$ and the two costs there tend to $`C_X(u),C_Y(u)`$. To see uniformity take a subsequence with converging input parameters. The costs are jointly lower semicontinuous, including at zero. Testing fixed positive fractions and taking limits gives the reverse bound on the minimum. Uniqueness then gives convergence of the pair and of each cost, since all terms are nonnegative and their sum converges. This argument also works for the unperturbed minima along the subsequence. For the maximum in (6), write the linear expression as $kw+\theta(v-w)$. The interval endpoints for $\theta$ vary by $`O(|\rho-1|+|\sigma-1|)`$. At a minimizing pair the change due to the endpoints is therefore $`o(|\rho-1|+|\sigma-1|)`$. Comparing the two objectives at each other's minimizers proves (12).

Given the return, $`\mathbb E[q_X(X)^\delta\mid\mathcal R]=I_{1+\delta,1}(0)/\Pr(\mathcal R)`$ for either sign of small $\delta$. Use (7), (4) and (12), choosing $\delta$ small and fixed at the desired tolerance. The exponential Markov inequality gives

~~~math
            -\ln q_X(X)=\sum_{\rm intervals}M(u+C_X(u))+o(S)
~~~

with the stated tails. Apply the same reasoning to $Y$. Now $`q_X^*(X)=q_X(X)q_Y(-X)/\Pr(\mathcal R)`$ on a return, proving (5). The one-interval case with only list entries gives (1). The entropy assertions follow by averaging. Indeed all output supports here have size $\exp(O(S))$ by (9), so an exceptional set of probability $\delta$ contributes at most $O(\delta S)+\delta\ln(1/\delta)$ to entropy. For the likelihood ratio itself the positive part of its log is at most $-\ln\Pr(\mathcal R)$, and $`\Pr(\ln r_A<-z\mid\mathcal R)\le e^{-z}`$ for $z\ge0$ by the density formula.

## Integer combinations of partial sums

Return to the list in (1). For every fixed partition into positive limiting fractions, every proper subcollection $J$ of its groups satisfies

~~~math
                     -\ln q^*_{Z_J}(Z_J)=|J|u S+o(S)                \tag{13}
~~~

with the same tails. For nonempty $J$, its conditional mass is the product of the original masses of the individual readings times the original mass of the complementary sum at the required value, divided by $\Pr(\mathcal R)$. Apply the two-sided estimate just proved to each of these masses. Their list lengths add up to $2l$, so the logarithmic terms in $\ln(1/u)$ cancel. The empty case is immediate. In particular the sum of the marginal entropies of a proper subcollection exceeds its joint entropy by $o(S)$.

Subtract a multiple of the all-ones vector from each row of $L$ to set the last column to zero. On the return this preserves each reading. Write $`V=(Z_1,\ldots,Z_{h-1})`$. The resulting matrix on $V$ has rank $r$, and the conclusion is immediate if $r=0$.

First bound the probability of overly heavy atoms. Choose $h-1-r$ coordinate readings of $V$ which together with $LZ$ determine $V$ by linear algebra. At the prime this works eventually since a fixed nonzero minor remains nonzero. Given any $\epsilon>0$, outside an event of exponentially small conditional probability the chosen coordinates have at most $\exp(((h-1-r)u+\epsilon)S)$ possible tuples and each full tuple has mass at most $\exp(-((h-1)u-\epsilon)S)$, by (13). Thus for any specified value of $LZ$ the mass on this good event is at most $\exp(-(ru-2\epsilon)S)$. There are at most $\exp((ru-3\epsilon)S)$ atoms heavier than $\exp(-(ru-3\epsilon)S)$, giving the desired bound.

For the opposite tail take one nonzero row $c$ acting on $V$. Write

~~~math
               cV=\sum_{j=1}^m(-1)^{j-1}D_j
~~~

where each $`D_j`$ is one coordinate of $V$ or zero. Insert zeros as needed to select signs. Split the omitted last group into $m$ parts of positive limiting fractions. Use the sums $`T_1,\ldots,T_{m-1}`$ of the first $m-1$ parts and put $`T_0=T_m=0`$. Then

~~~math
             W_j=D_j+T_{j-1}+T_j,\qquad
                    \sum_j(-1)^{j-1}W_j=cV.
~~~

Each $`W_j`$ is a proper subset sum of the refined groups or zero. Hence outside an exponentially small event their vector lies in a fixed set of at most $\exp(m(u+\epsilon)S)$ tuples by (1). Also by (13) for $`(V,T_1,\ldots,T_{m-1})`$ and for $V$, the observed conditional mass of the auxiliary tuple given $V$ is at most $\exp(-((m-1)u-2\epsilon)S)$ outside an exponentially small event. Here all probabilities are already conditioned on the return.

Except on a set of $V$ of exponentially small probability, both properties hold with probability at least $1/2$ given $V$, by Markov's inequality. Fix one such $V$ for each resulting value of $cV$. For that $V$ the auxiliary tuple is recovered recursively from the $`W_j`$. Hence at least $\frac12\exp(((m-1)u-2\epsilon)S)$ different good tuples of $W$ give this value. Distinct values require disjoint tuples. The number of values needed is therefore at most

~~~math
                      2\exp((u+(m+2)\epsilon)S).
~~~

Use this bound on $r$ independent rows, which determine the rest. Outside an exponentially small event the resulting support bound is $`\exp((ru+O_L(\epsilon))S)`$ up to a fixed factor. Summing the masses of atoms smaller than $`\exp(-(ru+C_L\epsilon)S)`$ on this set, for sufficiently large $`C_L`$, proves the other tail. Equation (9) and the same exceptional-set estimate as above justify averaging, proving (2).

The estimates describe consequences of a vanishing rate. They do not establish a positive absolute lower bound for $s$.
