# A common set of positions for matching every power

Let $`F=\{0,\ldots,n-1\}`$ and $`v_i=x^i`$ in $`\mathbb F_p`$, where $x\ne0$. For $A\subseteq F$ let $`Y_A`$ be the set of binary subset sums on $A$, and $`\mu_A`$ the law with all subsets of $A$ equally likely. Write

```math
    r=\max\{|D|:D\subseteq F,\ |Y_D|=2^{|D|}\}.
```

Thus $r$ is the additive dimension of the list. The main estimate uses no order hypothesis and also holds for powers of a nonzero complex number.

## The finite matching experiment

Select one set $M\subseteq F$. For each $i\in F$ remove $i$ from $M$ if present, and retain each remaining site independently with probability $1/q$, where $q\ge1$ is an integer. On the resulting $A$ match subsets on a left copy to subsets on a right copy with right sum equal to left sum plus $`v_i`$ in the group. Each subset can be used once per copy. The maximum fraction matched is

```math
             O_i(A)=\sum_y\min\{\mu_A(y),\mu_A(y+v_i)\}.
```

Call $M$ successful if $`\mathbb E O_i(A)\ge3/4`$ for **every** $i$. The expectation is over the retention step. Only the choice of $M$ is common. Let $`L_q`$ be the minimum cardinality of a successful set, or infinity if there is none.

**Theorem.** At every input,

```math
 \boxed{\displaystyle
    L_q\ge\tfrac34 qr,\qquad
       qr\le n/8192\ \Longrightarrow\ L_q\le 16896\,qr .}             \tag{1}
```

In particular when $q=1$ the test is deterministic. The chosen set has to pay for its own positions as well as all the omitted ones. No factor involving $\ln(n/r)$ is required.

For the ordinary problem impose $`n=\lceil\log_2 p\rceil`$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Uniform exponential growth is equivalent to the following assertion.

> For some $\delta>0$, at all sufficiently large bit lengths, every set $M$ of at most $\delta n$ positions fails to match three quarters of the subsets for at least one power after deleting its own position.

Indeed $`r\ln2\le \ln|Y_F|\le r\ln(e n/r)`$ by the counting bound proved below. In particular a successful $M$ of size $m$ at $q=1$ forces $r\le4m/3$ and the same upper bound for the log count with $r$ replaced by $\min(n,4m/3)$. In the other direction, if every such set fails then

```math
           \ln|Y_F|\ge (\ln2)\delta n/16896\qquad(0<\delta\le1).
```

The remaining issue is a uniform lower bound on the fraction of positions needed. There is a second formulation in which no set size appears. It suffices that for **one fixed integer $q$**, even $M=F$ fails at every sufficiently large input. Indeed success is preserved by adding positions, as the total variation distance decreases under convolution. Conversely, under uniform exponential growth some fixed $q$ has this property by the lower bound in (1).

## The two entropy estimates

For independent fair bits $`B_j`$ put $`Z_A=\sum_{j\in A} B_jv_j`$. For $i\notin A$ define

```math
         J_i(A)=\mathsf H(Z_A+B_i v_i)-\mathsf H(Z_A)
                =\mathsf I(B_i;Z_A+B_i v_i).
```

Use natural logs. This quantity decreases weakly when sites are added to $A$ by data processing. It depends on the noise law and the step, so we can use an independent extra copy of a step already present when needed. With $`d_i=1-O_i`$ the total variation distance between the noise law and its translate,

```math
               d_i(A)^2/2\le J_i(A)\le(\ln2)d_i(A).                  \tag{2}
```

In fact, under the equally weighted mixture of the two laws the absolute conditional mean $u$ of the hidden sign has expectation $`d_i`$. The information is the expectation of $((1+u)\ln(1+u)+(1-u)\ln(1-u))/2$, which lies between $u^2/2$ and $u\ln2$ by its second derivative and the endpoint chord.

For a set of $m$ sites choose the lexicographically first binary word for each sum. If a set of sites realizes every binary pattern among these words, its sums must all be distinct. Otherwise the lexicographically larger of two colliding patterns can be replaced by the smaller one without changing any other site. Thus the number of words is at most $`\sum_{j=0}^r\binom mj`$ by [binary shattering](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail). For $m\ge r$ this is at most $(em/r)^r$ by the generating function at $r/m$. The bound $2^m$ suffices for $`m<r`$. For any random set $A$ independent of the bits, concavity now gives

```math
                  \mathsf H(Z_A\mid A)
                       \le r\big(1+\ln(1+\mathbb E|A|/r)\big).        \tag{3}
```

### The necessary number of positions

Take $A$ by retaining sites of a successful $M$ with probability $1/q$, without first removing any site. Add a fresh independent reading on a dissociated set $D$ of $r$ sites. The new entropy at fixed $A$ is at least $r\ln2$ by conditioning on the old reading. Its average increase is at most

```math
 \sum_{i\in D}\mathbb E J_i(A\setminus\{i\})\le r(\ln2)/4
```

by (2), since previously added steps and an old copy of $i$ only add independent noise. The old entropy averages at most $`(|M|/q)\ln2`$. This proves the first inequality of (1).

## First choose sites to handle the complement

Set $\epsilon=(\ln2)/32$. For $i\in F$ and $V\subseteq F$ let $`j_i(V)`$ denote the mean of $`J_i(A)`$ when sampling $A$ from $`V\setminus\{i\}`$ with density $1/q$. We will make $`j_i(M)\le\epsilon`$ for every $i$. By (2) this gives $`\mathbb E d_i\le\sqrt{2\epsilon}<1/4`$.

Start with $V$ empty. Whenever $i\notin V$ has $`j_i(V)>\epsilon`$, add it. The average entropy of the density $1/q$ sample of $V$ increases by $`j_i(V)/q`$. Thus at termination, with $`z=|V|/(qr)`$, (3) gives

```math
                       z\epsilon\le 1+\ln(1+z).
```

In particular $`|V|\le512qr`$. Every $i\notin V$ already passes, even if we add arbitrary sites to $V$ and still delete $i$ in its own test. This part applies to any list in an abelian group.

## Covering all the selected sites at once

Write $B=8192$ and assume $Bqr\le n$. Sample $U\subseteq F$ independently with density $Bqr/n$. Then for every $i$,

```math
           \mathbb E j_i(U)\le \frac{2}{B}(1+\ln(1+B))
                                <\epsilon/8 .                       \tag{4}
```

To see this, sampling twice gives density $\alpha=Br/n$ off $i$. For the first $l$ powers let $`h_l`$ be the average entropy of the known mask of density $\alpha$. Its increments are nonincreasing. The increment is $\alpha$ times the mean information of an endpoint when the other $l-1$ sites are masked. The same formula applies at either endpoint since shifting an interval multiplies the sum by an invertible scalar. Extending away from that endpoint adds independent noise. Use the longer interval having $i$ at one end and contained in $F$, of length $l\ge n/2$. The sites outside that interval can only help. Thus $`\alpha\mathbb E j_i(U)\le h_l-h_{l-1}\le h_n/l`$, proving (4) by (3).

For each $i\in V$ the event $`j_i(U)\le\epsilon`$ is increasing in $U$ and has probability at least $7/8$. Their intersection has probability at least $(7/8)^{512qr}$ by positive association of independent bits. For completeness two increasing event indicators have nonnegative covariance by induction after conditioning on the last bit, since the two conditional means are increasing in that bit. Iterate with intersections.

On the other hand $`\Pr(|U|>2Bqr)\le e^{-Bqr/3}`$ by the binomial tail bound. This is smaller than the preceding probability. There is therefore a choice $M=V\cup U$ of size at most $16896qr$ with $`j_i(M)\le\epsilon`$ at every site. This proves (1). Applying the intersection argument to the selected sites alone is what keeps its cost proportional to $qr$.

## Signed changes after arbitrary deletions

The same $M$ satisfies the following deterministic containment for **every** $E\subseteq F$.

```math
 \boxed{\displaystyle
 \left\{\sum_{i\in F}c_i v_i: c_i\in\mathbb Z,
                   \ \sum_i|c_i|+|E|\le q/2\right\}
                  \subseteq Y_{M\setminus E}-Y_{M\setminus E}.}       \tag{5}
```

More precisely, for any prescribed list $I\subseteq F$ of targets, a uniform binary word on $M$ has the following property with probability at least $`1-|I|2^{-q}`$. After discarding any $E$ as above, its remaining sum $z$ satisfies

```math
         z+\sum_{i\in I}c_i v_i\in Y_{M\setminus E}
                     \qquad\left(\sum_{i\in I}|c_i|+|E|\le q/2\right). \tag{6}
```

One word works for all allowed deletions and coefficients on that list. For (5) take $I$ to be the support of the request, so $`|I|\le q/2`$. In particular the request can include positions that have been deleted. For $`|I|\le q/4`$ we can require that $I$ be discarded and the extra changes never use $I$. The probability statement does not assert that one word works for every target list at small $q$.

To verify this, use the [disjoint-color argument](../2026-12-21/deletions-and-disjoint-windows.md#a-shared-collection-of-disjoint-changes) on $M$. Give each position an independent uniform color in $[1,q]$. For a given $i$, test each color on its set $A$ excluding $i$. It fails if $`Z_A+v_i`$ or $`Z_A-v_i`$ is missing from $`Y_A`$. Its failure probability conditional on $A$ is at most $`2J_i(A)/\ln2`$. Indeed each missing neighbor allows certain prediction of the extra bit for one of its two values. Averaging over that color's mask gives failure probability at most $1/16$.

These failures on any specified $a$ colors have joint probability at most $16^{-a}$. Given the coloring their probabilities multiply by independence of the bits. The individual probabilities are decreasing functions of their masks, since a successful change may be kept after adding a site. Averaging at one site, if inclusion in color $j$ reduces its factor by a fraction $`t_j`$, the factor for the product is $`1-\sum_j t_j/q\le\prod_j(1-t_j/q)`$. Zero factors are immediate. Iterate over sites. Thus the probability that fewer than $q/2$ colors are good for a given $i$ is at most $2^q16^{-\lceil q/2\rceil}\le2^{-q}$. Take a union bound over $I$, discard colors touching $E$, and assign each requested unit a different good color. This works greedily in any order and proves (6).

## The same set controls all characters

At a prime let $`\chi_k(v)=\exp(2\pi i kv/p)`$ and $`a_j(k)=\sin^2(\pi k v_j/p)`$ using integer representatives. The same $M$ gives, simultaneously for every $k$, every $i$ and every $`|E|\le q/2`$,

```math
 \boxed{\displaystyle
         \sum_{j\in M\setminus(E\cup\{i\})} a_j(k)
                       \ge \tfrac q4\,a_i(k).}                       \tag{7}
```

Consequently the quadratic form of the cycle Laplacian with step $`v_i`$ is bounded by $4/q$ times the sum of those with steps from $M$ remaining after the indicated deletions. Explicitly every complex-valued $f$ on the prime cycle satisfies

```math
       \sum_y|f(y+v_i)-f(y)|^2
       \le\frac4q\sum_{j\in M\setminus(E\cup\{i\})}
                         \sum_y|f(y+v_j)-f(y)|^2 .
```

This follows by diagonalizing translations in the character basis.

For (7), sample $A$ from $`M\setminus(E\cup\{i\})`$ with density $1/q$. Avoiding $E$ in the original sample has probability at least $`1-|E|/q\ge1/2`$, so $`\mathbb E J_i(A)\le2\epsilon`$. Suppress $k$ and suppose $`a_i>0`$. At fixed $A$ put $`b=\sum_{j\in A}a_j`$ and $`w=\prod_{j\in A}(1-a_j)`$. The character of $`Z_A+B_i v_i`$ has variance $`1-(1-a_i)w`$ and squared absolute correlation with the hidden sign before variance normalization equal to $`a_i w`$. By conditional expectation, Cauchy and the lower bound on information used in (2),

```math
                 2J_i(A)\ge \frac{a_i w}{1-(1-a_i)w}.
```

If $`b<a_i/2`$ then $w\ge1-b>1/2$ and the denominator is at most $`b+a_i`$, so $`J_i(A)>1/6`$. This occurs with probability at most $`12\epsilon<1/2`$. Thus $`\mathbb E b\ge a_i/4`$, which is (7). The implication from matching to (7) here uses the information bound of the constructed set. The proof of the necessary size in (1) uses actual matching fractions.
