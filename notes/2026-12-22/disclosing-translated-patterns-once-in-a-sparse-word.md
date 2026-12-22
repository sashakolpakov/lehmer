# Disclosing translated patterns once in a sparse word

A sparse word can contain a configuration that interferes with many different tests of its digits. We pay for revealing that configuration once, wherever it occurs. This replaces a count of sets of exponents by a count **up to translation**. For pairs it replaces the number of pairs by the number of distinct gaps.

Below are two sufficient criteria for extending the [unconditional low-rank detector](detecting-one-sparse-digit-by-a-low-rank-projection.md) towards density $H$. Both criteria concern the same normalized projection column or, more generally, a finite list of real linear functionals. A [third test](#a-positive-fraction-at-density-h-divided-by-its-logarithm) gives a positive fraction of the entropy at density $H/\ln(1/H)$. None is known to hold for every small unit.

## Tests at a power and at a logarithmic density

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)\to0$ and $L=\ln(1/H)$. For $j$ independent uniform draws among $1,\alpha,\ldots,\alpha^{n-1}$ use the count vector $`N_j`$, sum $`Z_j`$ and first index $`I_1`$. Put

~~~math
       E_j=\mathsf H(N_j\mid Z_j),\qquad
       D_j=\mathsf I(I_1;N_j\mid Z_j)
~~~

in nats. First take the column $`v_i=\langle u_0,u_i\rangle`$ from the [projection identities (3)](detecting-one-sparse-digit-by-a-low-rank-projection.md#a-projection-separating-large-coefficients). Thus $`v_0=1`$, the map from $\alpha^i$ to $`v_i`$ is additive on integer sums, and $`\sum_{i\ge0}v_i^2\le1/H`$.

For $0\lt \sigma\lt\eta\le1/4$ set

~~~math
     J=\{i\ge1: |v_i|>\sigma\},\qquad B=\{i\in J:|1-v_i|\le\eta\}.
~~~

Define the finite integer counts

~~~math
     Q_r=\#\left\{S-\min S:
        S\subseteq J\setminus B,\quad |S|=r,\quad
                     \left|1-\sum_{i\in S}v_i\right|\le\eta\right\}.
~~~

**Power density.** Fix $0\lt\epsilon\lt1$, take $\eta=1/4$ and $\sigma=\epsilon\eta/32$. Suppose for some fixed $\rho>0$

~~~math
    |B|\le H^{-\epsilon+\rho},\qquad
    Q_r\le H^{-(1+\epsilon)(r-1)+\rho}
                   \quad(2\le r\le\lfloor1+1/\epsilon\rfloor).
                                                                    \tag{1}
~~~

Then for some $\nu>0$, uniformly at every width,

~~~math
        \boxed{\displaystyle
            E_j/j+D_j\ll H^\nu
                  \qquad(1\le j\le nH^{1+\epsilon}/4).}              \tag{2}
~~~

When $1/2\lt\epsilon\lt1$, the only count $`Q_r`$ in (1) is the number of gaps between two entries whose sum is near one. It suffices instead at every $\epsilon$ to have $`|B|, |J-J|`$ bounded by the respective right sides of (1) for $`|B|`$ and $`Q_2`$.

**Logarithmic density.** Take $\eta=L^{-a}$ for fixed $a>0$ and $\sigma=\eta/L$. Suppose for fixed $b,c\ge0$

~~~math
                    |J-J|\le L^b/H,\qquad |B|\le L^c .              \tag{3}
~~~

For every fixed $`d>1+\max\{b,c+1,2a+2\}`$,

~~~math
           \boxed{\displaystyle
               E_j/j+D_j=o(1)
                       \qquad(1\le j\le nH/(4L^d)).}                \tag{4}
~~~

In both tests the column can be replaced by **any** real sequence with the same additive property, initial value and square sum bound. The latter bound can be $C/H$ with any fixed $C$. The proof below also permits several simultaneous tests. For instance, in (1) the entries can be vectors of any fixed dimension, testing all discrepancies in the maximum norm, with initial vector of maximum norm one and the square sum bound in each coordinate.

## A bound for an arbitrary list of patterns

Let $`v_i\in\mathbb R^m`$ be given by $m\ge1$ additive maps on $\mathbb Z[\alpha]$ evaluated at $\alpha^i$, where $`\|v_0\|_\infty=1`$ and $`\sum_{i\ge0}v_{i,s}^2\le C/H`$ for every coordinate $s$. Use $J,B$ as above, with absolute values replaced by the maximum norm and the target $1$ replaced by $`v_0`$.

A pattern $F$ is a finite set of nonnegative integers of minimum zero and size at least two. Take a finite list $\mathcal F$ such that every $S\subseteq J\setminus B$ with

~~~math
                 \left\|v_0-\sum_{i\in S} v_i\right\|_\infty\le\eta
~~~

contains a translate of some $F\in\mathcal F$. Such $S$ automatically have size at least two. Take $0\lt T\le H\sigma^2$, $0\lt\sigma\le\eta/8$, and write

~~~math
 \begin{aligned}
     A(T)&=\sum_{F\in\mathcal F}|F|T^{|F|-1},\qquad L_T=\ln(e/T),

     \\ \Delta&=A(T)+\frac{mT}{H\sigma^2}
          +|B|\frac{T L_T}{H}
          +\frac{m}{T}\left(\frac{T}{H\sigma^2}\right)^{\eta/(4\sigma)} .
 \end{aligned}                                                       \tag{5}
~~~

For independent Poisson digits $`X_i`$ of common mean $0\lt t\le T$ we claim

~~~math
     \boxed{\displaystyle
         \mathsf H\left((X_i)_{i\lt n}\,\middle|\,
                    \sum_{i\lt n}\alpha^i X_i\right)
                        \ll nt\Delta L_T .}                          \tag{6}
~~~

Implied constants may depend on $C$. In particular, when $`\Delta L_T=o(1)`$,

~~~math
         E_j/j\ll\Delta L_T,\qquad D_j\ll\sqrt{\Delta L_T}
                           \qquad(1\le j\le nT/4).                   \tag{7}
~~~

## Removing occurrences throughout the word

Mark every site of multiplicity at least two. Also mark all sites in each translate of a listed pattern whose sites are all occupied. Disclose the vector $M$ that agrees with $X$ on marked sites and is zero elsewhere. This is done just once before any tests.

Each fixed position belongs to at most $`|F|`$ translates of $F$. By independence, weighting one position by its count and requiring at least one copy at all others gives

~~~math
                \mathbb E M_i\le t^2+
                       \sum_{F\in\mathcal F}|F|t^{|F|}
                          \le t(t+A(t)).
~~~

For the first term use $`X_i\mathbf1_{\{X_i\ge2\}}\le X_i(X_i-1)`$. With $\lambda=t/T$ we have $t+A(t)\ll\lambda\Delta$. By the maximum entropy bound for a nonnegative integer of given mean, using the geometric law, this gives

~~~math
                      \mathsf H(M)\ll nt\Delta L_T .
~~~

Indeed $\Delta\ge T$, so if the upper bound on the mean is below one, its entropy cost per position is $`O(t\lambda\Delta(L_T+\ln(1/\lambda)))`$. If it exceeds one the same estimate follows by the elementary bound on geometric entropy by one plus the mean. The factor $\lambda$ absorbs the extra logarithm.

The residual vector $X-M$ is binary and contains no translate of any listed pattern. We will keep the original sums for testing single shifts. Only the coordinates in $J$ are corrected by $M$ in the vector tests.

## Testing one digit

Condition successively on earlier digits. Subtract their contributions and divide by the power at the present position, so the observed sum becomes $`X_0+Y`$ with $`Y=\sum_{i=1}^l X_i\alpha^i`$ for some $0\le l\lt n$, using local indices. In estimates of the **unconditional** error, the original digits still have their independent Poisson laws. In particular we do not require independence after conditioning on $M$.

The vector of additive readings, after subtracting the disclosed digits at future offsets in $J$ and the mean at offsets outside $J$, is

~~~math
          W=X_0v_0+
            \sum_{1\le i\le l,\ i\in J}(X_i-M_i)v_i+
            R,\qquad
          R=\sum_{1\le i\le l,\ i\notin J}(X_i-t)v_i .
~~~

Here $`M_i`$ denotes the entry of the original disclosed vector at the corresponding site. Use the test $`\|W-v_0\|_\infty\le\eta/2`$. When $`X_0=1`$, failure has conditional probability at most

~~~math
            t|J|+4Cmt/(H\eta^2)\ll mt/(H\sigma^2)
~~~

by excluding any future occupation at offsets in $J$, then applying Chebyshev to $R$ coordinatewise. If $`X_0=0`$ and no offset in $B$ is occupied, the unmarked occupied offsets in $J$ form a set $S$ with no listed pattern. Thus passing the test requires $`\|R\|_\infty>\eta/2`$.

For either sign of any coordinate and $s>0$, the log exponential moment of the corresponding signed component of $R$ is at most

~~~math
                 \frac{Ct}{H\sigma^2}(e^{s\sigma}-1-s\sigma).
~~~

This follows by the Poisson formula, since $`(e^u-1-u)/u^2=\int_0^1(1-r)e^{ru}\,dr`$ is increasing. Taking $s=\ln(H\sigma^2/t)/(2\sigma)$ gives a bound of $C$ on this log moment, hence

~~~math
         \Pr(\|R\|_\infty>\eta/2)
             \ll m\left(\frac{t}{H\sigma^2}\right)^{\eta/(4\sigma)}
             \le t\lambda\Delta .
~~~

The last comparison uses $\eta/(4\sigma)\ge2$. When $t=H\sigma^2$ the probability bound follows trivially.

For future offsets in $B$, let $`\mu_i`$ be the law of $Y+\alpha^i$, including $`\mu_0`$ for $Y+1$. Require also that the original observed sum $`z=X_0+Y`$ satisfies

~~~math
                    \mu_0(z)\ge\sum_{i\in B,\ i\le l}\mu_i(z).
~~~

Decide that the digit is positive if both tests pass. On $`X_0=0`$ the subprobability law of $Y$ on which at least one such offset is occupied is bounded by $`t\sum_i\mu_i`$, using the Poisson identity $`k\Pr(X_i=k)=t\Pr(X_i=k-1)`$. Combining the error for this event and that of the extra test when $`X_0=1`$ costs at most

~~~math
        t\sum_{i\in B,\ i\le l}\sum_z\min(\mu_0(z),\mu_i(z))
                          \ll t |B|\,t\ln(e/t)/H .
~~~

The last step uses the [one-shift bound (5)](detecting-one-sparse-digit-by-a-low-rank-projection.md#overlap-with-a-prescribed-shift) at $\alpha^i-1\ne0$. No mark information is needed for this comparison.

Charge probability $O(t^2)$ for digits above one. The total decision error is $O(t\sqrt\lambda\Delta)$, since $`\lambda\ln(e/t)\ll\sqrt\lambda L_T`$. Its binary entropy is $`O(t\Delta L_T)`$ as in the bound for $M$. Given positivity, the excess above one contributes $O(t^2\ln(e/t))$ to the unconditional entropy, also within this bound. The chain rule and the cost of the disclosed vector prove (6).

To get (7), condition further on the Poisson total with $t=4j/n$. The probability of at least $2j$ draws is bounded below by an absolute constant. Monotonicity of $`E_j`$ gives $`E_{2j}\ll j\Delta L_T`$. Use [the finite coefficient inequality (8)](what-one-sum-determines-at-the-matching-length.md#from-an-average-to-one-coefficient) with $`h=\lfloor j\sqrt{\Delta L_T}\rfloor`$.

## Choosing the patterns

For (1), take $T=H^{1+\epsilon}$ and $`r_0=\lfloor1+1/\epsilon\rfloor+1`$. Include all patterns counted by the $`Q_r`$ for $`2\le r\lt r_0`$. Also include the normalized translates of **all** $`r_0`$-subsets of $J$. This covers every required set, including the larger ones. Since $`|J|\ll_{\epsilon,m}1/H`$, the last group of patterns contributes at most

~~~math
                O_{\epsilon,m}(H^{-r_0}T^{r_0-1})
                     =O_{\epsilon,m}(H^{(r_0-1)\epsilon-1})
~~~

to $A(T)$, a positive power of $H$. Each earlier size costs $`O_\epsilon(H^\rho)`$ by (1). The other terms of (5) are $`O_{\epsilon,m}(H^\epsilon+H^\rho L+H^{8-1-\epsilon})`$. This proves (2).

Alternatively include just the pairs $`\{0,h\}`$ for positive $h\in J-J$. This costs at most $`2T|J-J|`$, proving the variant of (1). For (3) use these same pairs with $T=H/L^d$. In (5) the last term decays faster than any fixed power of $1/L$, since the exponent is $L/4$ and $T/(H\sigma^2)=L^{2a+2-d}$. The other terms contribute $O(L^{b-d}+L^{2a+2-d}+L^{c+1-d})$, which is $o(1/L)$. This proves (4).

All fixed-count conclusions pass unchanged to [long reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs). A nonzero difference of equal-length readings has norm at most $e^{nH}(2n)^{\deg\alpha}\lt p$ there, since $j\lt n$. The disclosed patterns and the Poisson experiment are only used at the unit. The bounds in (1) and (3) remain hypotheses.

## A positive fraction at density H divided by its logarithm

There is also a consequence at the [logarithmic sampling threshold](the-walk-at-one-over-the-logarithm-of-the-sparse-rate.md#the-sample-size). Use a scalar additive test with $`v_0=1`$, $`\sum_i v_i^2\le C/H`$ and fix $0\lt\eta\le1/4$. This time use **only positive** large entries,

~~~math
       J_+=\{i\ge1:v_i>1/L\},\qquad B_+=\{i\ge1:v_i>1-\eta\}.
~~~

Suppose for some fixed $`C_1>0`$ and $0\lt c\lt1$ that

~~~math
           |J_+-J_+|\le C_1 L/H,\qquad |B_+|\le H^{-1+c}.            \tag{8}
~~~

Then at every fixed $\lambda>0$ and $j\sim\lambda nH/L$ tending to infinity,

~~~math
                      \boxed{\mathsf H(Z_j)\gg_\lambda nH.}          \tag{9}
~~~

The implied constant may also depend on $`C,C_1,c,\eta`$. This allows order $1/H$ moderately large entries when their gaps are sufficiently few. The first entry-count test in the linked note assumes a power saving on the number of entries above $L^{-2}$. The two criteria impose different conditions.

To prove (9), fix a sufficiently small $u>0$ and take independent Poisson digits at $t=uH/L$. Disclose the vector $M$ for the pairs with positive gaps in $`J_+-J_+`$, again including repeated sites. Its mean per site is at most $`t^2(1+2C_1L/H)\le (1+2C_1)ut`$. Hence by comparison with the geometric law,

~~~math
                      \mathsf H(M)\le(1+2C_1+o(1))utnL.
~~~

Use the corrected scalar $W$ of the one-digit test with $`J_+`$ in place of $J$. On $`X_0\ge1`$ the event $W\ge 1-\eta/2$ has probability $1-o(1)$ uniformly in the suffix length. Indeed the undisclosed positive summands are nonnegative, and the remaining centered tail $R$ has variance at most $Cu/L$. When $`X_0=0`$, there is at most one unmarked occurrence in $`J_+`$. Consequently the event requires either an occupied offset from $`B_+`$, costing at most $t H^{-1+c}$ in probability, or $R\ge\eta/2$. To bound the latter take $s=KL$ with $K=6/\eta$. The one-sided moment bound applies even to arbitrarily negative entries because the exponential remainder quotient is increasing. It gives

~~~math
            \Pr(R\ge\eta/2)
               \le \exp\big((Cu(e^K-1-K)-3)L\big)\le e^{-2L}
~~~

for small fixed $u$. Thus the event has unconditional probability at most $t+tH^{-1+c}+e^{-2L}$.

By data processing, the information about $`X_0`$ from the reading, $M$ and earlier digits is at least the information between the indicator of positivity and this event. In the expression for mutual information as mean relative entropy retain just the positive case. An event of conditional probability $a$ and unconditional probability $b$ contributes divergence at least $a\ln(1/b)-\ln2$. This gives at least $(c-o(1))tL$ per site. Earlier digits are independent of the current digit before observation, so the chain rule gives at least $(c-o(1))ntL$ for the joint entropy of the sum and $M$. Choose $u$ with $`(1+2C_1)u\lt c/2`$. Subtracting $\mathsf H(M)$ proves a lower bound of order $nH$ for the entropy of the sum.

Finally choose $u\lt\lambda/2$ as well. Conditioning on the Poisson count costs $O(\ln(2+nt))=o(nH)$. The sum entropy at count $l$ is at most $\lceil l/j\rceil$ times that at $j$ by subdivision and monotonicity under independent addition. The expectation of this ceiling is bounded since $nt/j$ is bounded. This proves (9), also at the same long reductions as (7).

The earlier fourth moment and grid alternatives now have an additional restriction. If $`\mathsf H(Z_j)=o(nH)`$ at this scale, then for **every** permitted scalar test and fixed $\eta,c$, along any subsequence with $`|B_+|\le H^{-1+c}`$ one must have $`H|J_+-J_+|/L\to\infty`$. This leaves open both the case of many entries very close to one and that of many distinct gaps.
