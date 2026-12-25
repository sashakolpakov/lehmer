# High-girth contractions for all returning signings

## The exact rate up to the first moment

Use the [returning signings and fourth moments](the-fourth-moment-of-arbitrary-weights-on-the-returning-signings.md#a-test-allowing-any-subfamily-on-each-list). For an odd prime of bit length $n$ and a multiplier $x$ of order at least $n$, put $`S=\ln|\sum_{i=0}^{n-1}\{0,x^i\}|`$. For even $m$, let $I$ run over ordered lists of $m$ positions in $[0,n)$ with repetition. Let $`A_I`$ be the signings of the slots with both sign sum zero and signed sum of powers zero modulo the prime. Write $`N_I=|A_I|`$ and $`M=\sum_I N_I`$.

For a nonempty signing set $A$, let $E(A)$ count ordered quadruples with componentwise product one. Choose any statistic $T$ between the following endpoints, independently on each list,

~~~math
 \frac{E(A)}{|A|^2}\le T(A)\le
 \Lambda(A)=\max_{\sum_{b\in A}u_b^2=1}
        \sum_{b_1 b_2 b_3 b_4=\mathbf1}u_{b_1}u_{b_2}u_{b_3}u_{b_4}.
~~~

The weights are real, and the quadruples are in $A^4$. This includes the maximum of $`E(F)/|F|^2`$ over nonempty subfamilies. By [the norm bounds (3)](the-fourth-moment-of-arbitrary-weights-on-the-returning-signings.md#from-weights-to-counts), $`1\le T(A)\le|A|`$. Define

~~~math
        R_{m,\theta}(T)=\frac1M\sum_{I:N_I>0}N_I
                           \left(\frac{T(A_I)}{N_I}\right)^\theta .
~~~

Suppose uniform exponential growth fails. Take minimizing inputs on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) with $S/m\to a\in(0,\infty)$. For every fixed $0\lt\theta\le1$ and $0\lt a\lt\ln2$,

~~~math
  \boxed{\displaystyle
    \lim\frac{\ln R_{m,\theta}(T)}m
       =\max_{\substack{x_j\ge0\\x_2+x_3+x_4=1}}
       \left\{\ln\sum_{j=2}^4 x_j(j/4)^\theta
                         -a\theta\sum_{j=2}^4 x_j(j-3)\right\}.}      \tag{1}
~~~

For $a\ge\ln2$ the limit is zero for every fixed $\theta>0$. In particular

~~~math
  \lim R_{m,1}(T)^{1/m}=
    \begin{cases}
      e^{-a} & 0\lt a\le1/4,
      \\ e^{3a-1}/(4a) & 1/4\le a\le1/2,
      \\ e^a/2 & 1/2\le a\le\ln2,
      \\ 1 & a\ge\ln2 .
    \end{cases}                                                       \tag{2}
~~~

Indeed at $\theta=1$ optimize over $`\sum_j j x_j\in[2,4]`$, taking $1/a$ clipped to this interval. The minimum is exactly $3/4$ at $a=1/3$. In particular a uniform lower bound strictly above this rate for the maximum over subfamilies or real weights at sparse lengths would prove uniform growth. The theorem gives the rate for the optimum over weights. Arbitrarily prescribed weights need not attain it.

## Constructing finite graphs of arbitrarily large girth

Fix an integer $R\ge3$ and a tolerance $\delta>0$. We construct a finite simple graph with $g$ vertices, each of degree four counting dangling half-edges. Its girth is at least $R$ and the number $b$ of dangling half-edges is at most $\delta g$. Call each edge or dangling half-edge a wire. Assign each wire one element of $A$ and require product one on the four wires at every vertex. The number $`Z_G(A)`$ of assignments satisfies

~~~math
                          Z_G(A)\ge\Lambda(A)^g                       \tag{3}
~~~

for every nonempty $A$. The graph is independent of the set and its word length.

Take a nonnegative unit maximizer $u$ for $\Lambda$, available by replacing real weights by their absolute values. Give each assignment weight equal to the product of $u$ on its dangling wires. At a single vertex with four dangling wires the sum is $\Lambda$. Choose a maximal subset of dangling wires whose vertices are pairwise at graph distance at least $R$. Make two copies and join corresponding chosen wires across the copies. If $v$ counts assignments for prescribed labels on the chosen wires with weights only on the other dangling wires, the old sum was $\langle v,u^{\otimes l}\rangle$ for $l$ chosen wires. The new sum is $`\|v\|_2^2`$, at least the square of the old one. Since all weights are at most one, this proves (3) inductively.

Every new cycle crosses the copies at least twice. Between successive crossings it joins distinct chosen vertices in one old copy, so girth is preserved. Balls of radius $R$ contain boundedly many vertices in terms of $R$ alone. By maximality the selected wires therefore form at least a fixed positive fraction of the remaining dangling wires, whenever any remain. The ratio $b/g$ decreases geometrically, giving the claimed finite construction.

## Encoding signs by pairing wires

On such a graph let $X$ be any random legal assignment of scalar signs. Write $r$ for the dimension over $\mathbb Q$ of the span of its support, viewing each configuration as a vector indexed by the wires. Let $\ell$ interpolate linearly between

~~~math
            (0,0),\qquad (1,\ln(3/2)),\qquad (2,\ln2)
~~~

and be constant after two. Then

~~~math
    \boxed{\displaystyle
       \mathsf H(X)\le g\ell(r/g)+(2g/R+b/2)\ln2 .}                 \tag{4}
~~~

Process the vertices in a fixed order, conditioning on the records made so far. At a vertex the possible sign tuples lie on $j$ of the four orthogonal lines represented by $(1,u,v,uv)$ for $u,v=\pm1$. Thus $j$ is the rank of the local projection of the current span. Each pairing of the four wires partitions these lines into two doubletons by the sign product on a pair, which equals the product on the other pair. The three pairings give the three different partitions into doubletons.

* For $j=4$ use a fixed pairing and record its pair product. This costs at most $\ln2$ in conditional mutual information with $X$.
* For $j=3$ each pairing has a unique doubleton containing only present lines. Choose uniformly one of the two pairings whose such doubleton contains the actual line. Record the pairing, which specifies the doubleton and hence the products. Its entropy given the preceding records is at most $\ln3$ and given also $X$ it is $\ln2$. Thus its cost is at most $\ln(3/2)$.
* For $j\le2$ use a deterministically chosen pairing and product containing all the present lines. Its cost is zero.

Each record leaves at most two lines at this vertex. The rank of the full conditional span therefore drops by at least $`(j-2)_+`$, by projection and rank-nullity. Along each history these drops sum to at most $r$. The sum of the conditional information bounds is at most $g\ell(r/g)$ by concavity and the chain rule, since each cost bound is $`\ell((j-2)_+)`$.

Given all the records, signs propagate along the paired wires from one sign per path or closed trail. There are $b/2$ paths. Each closed trail contains a cycle and uses at least $R$ internal edges. There are at most $2g$ internal edges altogether. This bounds the remaining conditional entropy and proves (4).

## Charging the rank under a common list law

Write $s=S/n$. By the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) and the central binomial coefficient,

~~~math
  \ln M=m\ln(2n)-m c(a)+o(m),\qquad
  c(a)=\begin{cases}a&a\le1,\\1+\ln a&a\ge1.\end{cases}            \tag{5}
~~~

For now let $a\lt\ln2$. Fix the graph before taking limits. By (3), the numerator of $`R_{m,\theta}(T)`$ is bounded above by the sum of

~~~math
            w_I=N_I^{1-\theta}Z_G(A_I)^{\theta/g}
~~~

on nonempty lists. Draw $I$ proportionally to $`w_I`$. Given $I$ draw independently a uniform signing in $`A_I`$ and a uniform assignment counted by $`Z_G(A_I)`$. Write $U,V$ for the two words, each including the positions, and $W$ for their joint word. These are exchangeable under simultaneous permutation of the slots, even if the original statistic was not permutation invariant. The chain rule gives

~~~math
  \ln\sum_I w_I
      =\theta(1-1/g)\mathsf H(I)+(1-\theta)\mathsf H(U)
                              +(\theta/g)\mathsf H(V).              \tag{6}
~~~

All three coefficients are nonnegative. We have $`\mathsf H(I)\ge m\ln n-O_G(m)`$, since each $`w_I`$ is at most $`2^{O_G(m)}`$ and their sum is at least $M2^{-m}$, using $`w_I\ge1`$ on the nonempty lists.

Use the [short block estimate (3)](the-threshold-for-intersections-of-zero-subrelation-sums.md#what-a-short-block-costs) on $W$ with the two value functions given by its signing and its vector of graph signs. Every corresponding total vanishes. Given its chosen prefix of $o(S)$ letters, let $`\nu_i`$ be the conditional probability of position $i$ next. Take as active those joint sign patterns whose joint probability with site $i$ is at least $\eta/n$, with $\eta\to0$ sufficiently slowly. At active sites let $`r_i`$ be the rational rank of the projected graph patterns. Put $`d_i=r_i/g`$ and let $J$ denote the active sites. With $\epsilon=(2/R+\delta/2)\ln2$, the bounds are

~~~math
 \begin{aligned}
  \mathsf H(I)&\le m\,\mathbb E\mathsf H(\nu)+o(m),
  \\ \mathsf H(U)&\le m\,\mathbb E\mathsf H(\nu)+m\ln2
                                   -s\,\mathbb E|J|+o(m),
  \\ \mathsf H(V)&\le m\,\mathbb E\mathsf H(\nu)
       +mg\,\mathbb E\sum_{i\in J}\nu_i(\ell(d_i)+\epsilon)
                        -sg\,\mathbb E\sum_{i\in J}d_i+o(m).
 \end{aligned}                                                       \tag{7}
~~~

For clarity, the short block proof needs only the lower entropy bound just checked, since through a small initial fraction the next-letter conditional entropies lie between $`\ln n-O_G(1)`$ and $`\ln n+O_G(1)`$ by subadditivity and exchangeability. Choose the same block of small entropy drop for both projections. Given the full prefix and a projected suffix, the projected block sum is fixed by its zero total. The comparison to independent Poisson counts uses the divergence of the **full** block and the indicated value function. Thus it charges precisely the rank of the projection of the active patterns, one at each active site for $U$. For $V$ use (4) on the active conditional sign patterns at each site. The alphabet is fixed, so the total inactive probability is $o(1)$ and its sign entropy cost is $o(1)$ per letter. Giving the whole prefix when bounding any projected word costs only $o(m)$ extra sign bits, and the position-only bound uses subadditivity. This is the [common-prefix version](the-cube-root-of-the-number-of-four-signing-relations.md#the-upper-bound) of the estimate.

## Optimizing the active sites

Insert (7) in (6), subtract (5), and divide by $m$. At $i\in J$ use the weight

~~~math
       b_i=2^{-\theta}\exp(\theta\ell(d_i)),\qquad
       q_i=1-\theta+\theta d_i.
~~~

At inactive sites use $`q_i=0`$ and any fixed $`b_i=b_*>0`$ so small that $`2^{-\theta}-b_*>a(1-\theta)`$. This is possible since $2^{-\theta}\ge1-\theta$ and $a\lt1$. The inactive letters have mass $o(1)$, so this substitution costs $o(1)$. Relative entropy gives $`\mathsf H(\nu)+\sum_i\nu_i\ln b_i\le\ln\sum_i b_i`$. Consequently the upper bound on the normalized log moment is

~~~math
    \theta\epsilon+
      \mathbb E\left[\ln\left(\frac1n\sum_i b_i\right)
                         +a\left(1-\frac1n\sum_i q_i\right)\right]
      +o(1).                                                         \tag{8}
~~~

Here $`d_i\le2+b/(2g)`$ by counting wires, so the replacement of $S/m$ by $a$ is uniform.

Truncate $`d_i`$ above two, only decreasing the cost. On each linear piece of $\ell$ the exponential is convex, so each site can be replaced by a mixture of the endpoints with unchanged cost and no smaller weight. For $`d_i=j-2`$ with $j=2,3,4$ the weight becomes $(j/4)^\theta$ and the cost becomes $1+\theta(j-3)$. Replacing any inactive fraction by $j=2$ strictly increases the bracket, since the mean weight is at most one and $`2^{-\theta}-b_*>a(1-\theta)`$. This proves the upper bound of (1) on sending $R$ to infinity and $\delta$ to zero after the input limit.

## Matching the upper bound with intervals

Put $`b_j=(j/4)^\theta`$ and $`D=\sum_j x_j b_j`$ at a maximizer in (1). The active indices maximize $`b_j/D-a\theta(j-3)`$. For $\theta\lt1$ strict concavity in $j$ allows at most two adjacent indices. At $\theta=1$ preserve the mean of $j$ by using at most two endpoints. Define the slot fractions and interval prices

~~~math
                 y_j=x_j b_j/D,\qquad z_j=aD/b_j
~~~

on those indices. Then $`\sum y_j z_j=a`$ and $`0\lt z_j\lt\ln2`$. Indeed for $j>2$ comparison with its predecessor gives $`z_j\le(1-b_{j-1}/b_j)/\theta\lt\ln(j/(j-1))`$. If indices $2$ and $j>2$ occur, equality of their scores gives $`z_2=((j/2)^\theta-1)/(\theta(j-2))\le1/2`$ by concavity. If $`x_2=1`$, then $`z_2=a`$.

Use the [two-interval family (2)](what-two-intervals-contribute-to-the-four-signing-probability.md#allocating-the-slots) on consecutive position fractions $`x_j=y_j z_j/a`$ with slot fractions $`y_j`$. Under the original law $`N_I/M`$ it has probability $\exp(-m D(y\Vert x)+o(m))$ and

~~~math
    \frac1m\ln\frac{E(A_I)}{N_I^3}
       \ge -\sum_j y_j\min\{z_j,\ln(4/3),\ln2-z_j\}-o(1)
       \ge \sum_j y_j\big(\ln(j/4)-z_j(j-3)\big)-o(1).
~~~

Multiply the last bound by $\theta$ and subtract $`D(y\Vert x)=\sum_j y_j\ln(y_j/x_j)`$. Since $`y_j/x_j=b_j/D`$, the result is $`\ln D-a\theta\sum_jx_j(j-3)`$, giving the lower bound.

## When the price reaches the log of two

For any fixed $a\ge\ln2$ sample $I$ with the original law and take two independent returning signings given $I$. Write $U$ for the first signed word including positions and $W$ for both. Then $\mathsf H(U)=\ln M$ and $`\mathsf H(W)=\mathsf H(U)+\mathbb E\ln N_I`$. Use the same short block estimate with a common prefix for these words. Its entropy hypothesis follows from (5) since $\mathsf H(I)\ge\ln M-m\ln2$. Write $J$ for the active sites of the pair and $`x=|J|/n`$. Let $K\subseteq J$ consist of the sites where the active sign pairs have rank two. At the other active sites the first sign determines the second.

The one-word estimate gives
$\ln M\le m\mathbb E[\mathsf H(\nu)+\ln2-(S/m)x]+o(m)$.
Set $\tau=\min(1,1/a)$. The maximum of $\ln z-a z$ on $0\lt z\le1$ is $-c(a)$ at $z=\tau$. To keep the inactive mass, fix $0\lt\xi\lt1$ and put $z=x+\xi(1-x)$. Let $\pi$ give weights proportional to one on $J$ and $\xi$ elsewhere. Then

~~~math
 \mathsf H(\nu)=\ln(nz)-D(\nu\Vert\pi)-\nu(J^c)\ln\xi.
~~~

Since $\nu(J^c)=o(1)$ uniformly, comparison with (5) gives
$\limsup\mathbb E D(\nu\Vert\pi)\le a\xi$ and
$\limsup\mathbb E[-c(a)-\ln z+az]\le a\xi$.
Letting $\xi\downarrow0$ and using uniqueness gives $x\to\tau$ in probability and $`\nu(K)-|K|/(n\tau)\to0`$ in mean absolute value by Pinsker.

The two-word estimate uses the same upper bound plus $`m(\ln2)\mathbb E\nu(K)-s\mathbb E|K|`$ for the extra sign and rank. The original upper bound exceeds $\ln M$ by at most $o(m)$, by the same comparison letting $\xi\downarrow0$. Thus

~~~math
       0\le\frac{\mathbb E\ln N_I}{m}
         \le (\ln2/\tau-a)\mathbb E(|K|/n)+o(1)\le o(1).
~~~

Since $`1/N_I\le T(A_I)/N_I\le1`$, Jensen proves the claimed zero rate. This concludes the calculation of the moments. It leaves the uniform lower bound above $3/4$ open.
