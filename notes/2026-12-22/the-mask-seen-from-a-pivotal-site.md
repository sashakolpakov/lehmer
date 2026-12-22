# The mask seen from a pivotal site

In the [block deletion test](how-often-can-a-block-decide-the-first-bit.md) the set of offsets to delete can be fixed before sampling. Here it may depend on the sampled sites, including the **whole suffix after the deletion starts**. We also identify the law of an ordinary random mask seen from a single successful deletion. This yields a restriction on primitive signed relations in one typical sample.

Use $`y_i=T^iy_0`$ in a finite abelian group, $T$ invertible and $`y_0\ne0`$, with negative indices allowed. The main example is $`y_i=x^i`$ modulo an odd prime. Use entropy in bits. For a finite set $S$ of sites other than zero put

~~~math
 H(S)=\mathsf H(B_0\mid B_0 y_0+\sum_{i\in S}B_i y_i),
~~~

using independent fair bits. Sample $A\subseteq[1,n)$ independently at rate $`0<q<1`$, and independently take a uniform level $v\in(0,1)$. Write $e=\mathbb E H(A)$ and $`d_j`$ for the mean total variation between the fair sum on $A$ and its translate by $`y_j`$, with the mask fixed before taking the distance. Fix $`1\le j<n`$, $a=n-j$ and $`S_l=A\cap[1,a+l)`$.

The limiting statements below assume

~~~math
                           q+e+d_j\to0 .                              \tag{1}
~~~

If uniform exponential growth fails, the [reciprocal-rate construction](how-often-can-a-block-decide-the-first-bit.md#why-one-reciprocal-rate-per-integer-suffices) gives (1) at $j=\lfloor n/2\rfloor$ in prime cycles, with all binary equalities on the word lifting exactly to a nontorsion unit.

## Deleting sites chosen after seeing the suffix

Fix $1\le t\le a$. At step $l$ the rule sees the whole pattern $`P_l=(S_l-l)\cap[0,a)`$. It chooses **any** $`D(P_l)\subseteq P_l\cap[0,t)`$, possibly empty. The rule is the same for each $l$ and does not use the earlier sites or the level. Count the steps $1\le l\le j$ at which

~~~math
               H(S_l)\ge v>H(S_l\setminus(l+D(P_l))).
~~~

Call this count $C$. For an independent rate-$`q`$ pattern $P$ on $[0,a)$,

~~~math
 0\le \mathbb E|D(P)|-q\mathbb E C
       \le qt\left(e+(1-q)^{1-2t}d_j\right).                         \tag{2}
~~~

Thus under (1), whenever $qt=O(1)$ and the mean number chosen is at least a fixed positive fraction of $qt$, every such rule gives $`q\mathbb E C=(1-o(1))\mathbb E|D(P)|`$.

In fact fix $P$ deterministically. For $D\subseteq P$ write $`U_l(P,D)`$ for the conditional entropy of the bits on $D$ given the sum on $[-l,a)$ and the mask. The sites in $[0,a)$ are exactly $P$, the sites in $[-l,0)$ are independently sampled at rate $q$. Then

~~~math
 q\sum_{l=1}^j \Pr(l\text{ counted}\mid P_l=P)
               =U_j(P,D(P))-U_0(P,D(P)).                            \tag{3}
~~~

Indeed adding the site $-l$ increases the entropy of those bits by $q$ times their conditional mutual information with its bit given the new sum and remaining mask, computed with that site included. Revealing the added bit amounts to subtracting its contribution. In the reverse order of mutual information, revealing the bits on $D$ subtracts their contribution instead. Translate by $l$ to get exactly the difference of the two $H$ values, averaged over the other flags. This proves (3) by telescoping. Each $`P_l`$ has the same law as $P$.

For $B=P\cap[0,t)$ the shortfall $`|D|-U_j(P,D)+U_0(P,D)`$ is nonnegative and increasing under enlargement of $D\subseteq B$, by the chain rule. Its maximum is therefore the shortfall for $B$. In mean over $P$ this maximum is at most the right side of (2) by [the interval estimate (5)](how-often-can-a-block-decide-the-first-bit.md#simultaneous-bounds-from-one-translation), since deleting the full interval deletes exactly $B$ in relative coordinates. This proves (2). When $qt=O(1)$ the maximum absolute shortfall in (3) tends to zero in probability, **simultaneously** for all the choices on that pattern.

## The law at a successful deletion

Use single-site deletions. Count $l$ if $`H(S_l)\ge v>H(S_l\setminus\{l\})`$, and denote the number counted by $`C_1`$. Choose a mask, level and counted index with the probability law

~~~math
 \Pr_*(E)=\frac{1}{\mathbb E C_1}
     \mathbb E_{A,v}\sum_{l\text{ counted}}1_E(A,v,l).
~~~

This is defined under (1) eventually since $`\mathbb E C_1\to1`$ by (2). Translate $l$ to zero, force the old origin $-l$ to be present and fill the unseen earlier sites independently. More precisely in $[-j,a)$ form

~~~math
        M=\{-l\}\cup(S_l-l)\cup M_{\rm fresh},
           \qquad M_{\rm fresh}\subseteq[-j,-l)
~~~

with fresh independent flags of rate $q$. The target zero belongs to $M$ since a counted site must be present. Let $\nu$ be the law with zero forced and **all** other sites of $[-j,a)$ independent at rate $q$. For $M$ under $\nu$ let $`h_l`$ be the uncertainty of the bit at zero on the fixed list $M\cap[-l,a)$, including zero. Then exactly

~~~math
 \Pr_*(M\in E,\ l=i)
     =\frac{\mathbb E_\nu[1_E(M)(h_i-h_{i-1})]}{\mathbb E C_1},
 \qquad
 \frac{d\Pr_*^M}{d\nu}=\frac{h_j-h_0}{\mathbb E C_1}.               \tag{4}
~~~

To see this, the old counted event requires site $i$ active, of probability $q$. In the new law $`h_i-h_{i-1}`$ vanishes unless $-i$ is active, also of probability $q$. Conditional on these respective inclusions, the common remaining mask in $`[-i+1,a)\setminus\{0\}`$ has identical law. Integrating over $v$ gives the same conditional mutual information in the two directions as in (3). The fresh flags complete the identity. In particular the variation distance from $\nu$ is at most $`1-\mathbb E C_1`$, since the density is at most $`1/\mathbb E C_1`$. Thus even the completed mask is asymptotically an ordinary independent sample with the target forced.

## Many deletions at one common left endpoint

Allow any deterministic finite set $L$ of nonzero integer offsets. Call a counted site $i$ good when no other site of $`\{0\}\cup S_i`$ lies at an offset in $L$ from $i$. Let $K\ge1$ be an integer. Under $\nu$, except with probability at most

~~~math
           1-\mathbb E C_1+q|L|+Ke,                                  \tag{5}
~~~

there exist an active site $`-l<0`$, a list $U=M\cap[-l,b)$ with $1\le b\le a$ and a level $v$ such that **at least $K$ distinct sites** $z\in U\cap(-l,0]$, including zero, have both properties below.

* Deleting $z$ drops the uncertainty about the bit at $-l$ from at least $v$ to strictly below $v$ on the same list $U$.
* No other site of $U$ lies at an offset in $L$ from $z$.

Indeed, the unnormalized measure in (4) has mass $`\mathbb E C_1`$ and is bounded by $\nu$ on the completed mask. The mass of bad chosen sites is at most $`q|L|`$ by testing the completed mask at zero. At most $K-1$ good sites have rank less than $K$ among the good counted sites in increasing order, and any counted site requires $v\le H(A)$. This costs at most $Ke$. For a surviving choice take the first good counted index $`i_1`$ and use the original prefix $`\{0\}\cup S_{i_1}`$. For every good counted $i\le l$ this prefix lies inside $`\{0\}\cup S_i`$. Its uncertainty is at least $v$ and after deleting $i$ is below $v$ by monotonicity. In particular it must contain every such $i$, including $l$. Translation gives $`b=a+i_1-l\ge1`$ and all the asserted properties.

One can take $K\to\infty$ with $Ke\to0$. For instance take $L$ to contain every nonzero offset of magnitude at most $w$ for any $qw\to0$, with $`q|L|\to0`$. All these deletions then occur at sites isolated from the other active positions at that distance. For fixed small $c>0$, taking just those offsets with $w=\lfloor c/q\rfloor$ and $K=\lfloor c/e\rfloor$ in (5) gives success probability at least $1-3c-o(1)$. This last estimate allows a fixed failure probability.

## Primitive signed relations at the same endpoint

Assume doubling is injective, as in every odd prime cycle. A primitive signed support is a nonempty set of sites with a signing summing to zero and no nonempty proper zero subsum in those signs. Each such support has exactly two opposite zero signings, since switching any signs preserves zero only when the switched subsum vanishes.

Each of the $K$ sites in (5) occurs in a primitive signed support in $U$ through the **same** site $-l$. Indeed its strict entropy drop is the conditional mutual information of its bit and the bit at $-l$ given the sum. Positive information implies nonzero covariance in some fiber for these binary variables. For two independent words in that fiber the expected product of the two bit differences is twice the covariance. By the [independent primitive orientations](../2026-12-13/primitive-switches-preserve-the-binary-fiber-marginals.md#a-uniform-signing-is-a-mixture-of-independent-flips), this expectation vanishes unless some primitive support contains both sites. We do not claim that the $K$ supports must be distinct.

On the prime reductions witnessing failure of uniform growth, all these supports can be required to have size tending to infinity. For each fixed $m$ the [unit-equation bound on exponent differences](../2026-12-13/why-small-net-sign-counts-require-many-changes-in-the-representing-rows.md#short-primitive-relations-and-a-localized-linear-functional) gives at most $D(m)$ nonzero offsets in any primitive relation of size at most $m$ at the lifted unit, uniformly in that unit. Exact transfer of binary equalities in both directions preserves primitivity, including on the shifted word by translating the whole list. Add those offsets to $L$, choosing $m\to\infty$ slowly enough that $qD(m)\to0$. Thus no primitive support of size at most $m$ in $U$ can even touch any of the specified sites.

## An exponential count with the left endpoint restricted

For each $M$ let $\mathcal I(M)$ be all $l$ admitting the conclusion of (5), with the specified $K,L$. Count primitive signed supports $W\subseteq M$ containing zero whose **least** element is $-l$ with $l\in\mathcal I(M)$. Thus each left endpoint in the count also witnesses the common deletion property, though $W$ need not stop at its shorter right boundary $b$. Put

~~~math
                  Z(M)=\sum_W 2^{1-|W|}.
~~~

There is a quantitative estimate

~~~math
 \boxed{\displaystyle
   \mathbb E_\nu (1-Z(M))_+
       \le \frac{d_j}{1-q}+2e+2\ln(2)(q|L|+Ke).}                     \tag{6}
~~~

Here $\ln$ is the natural logarithm. To avoid a logarithmic loss in the weights, use the normalized posterior variance $`V_l`$ of the bit at zero on $M\cap[-l,a)$, meaning four times its conditional variance averaged over the sum at this fixed mask. Put $`\Delta_l=V_l-V_{l-1}`$. Revealing the bit at $-l$ allows subtraction of its contribution, so

~~~math
                    0\le\Delta_l\le2\ln(2)(h_l-h_{l-1}).
~~~

Indeed $`\Delta_l`$ is four times the mean square change of the posterior probability on revelation, and the entropy change is the mean divergence between the two posteriors in bits. Apply Pinsker. Both changes vanish when $-l$ is absent. By the proof of (5) and (4),

~~~math
   \mathbb E_\nu\sum_{l\notin\mathcal I(M)}\Delta_l
                       \le 2\ln(2)(q|L|+Ke).
~~~

Also $`\mathbb E_\nu V_0\le 2e`$ by the binary entropy chord and monotonicity. The quantity $`1-V_j`$ is the mean squared posterior bias, bounded by the mean absolute bias, which is the variation of the two observation laws for the bit. This experiment is obtained from the one for $`d_j`$ by conditioning on omission of $j$, adding independent noise at zero at rate $q$, then shifting by $-j$. Thus $`\mathbb E_\nu(1-V_j)\le d_j/(1-q)`$.

Finally, fix a list with $-l$ present and write $X,Y$ for the bits at zero and $-l$ respectively. Within a fiber let $c$ be their covariance and $u$ the variance of $Y$. The conditional mean of $X$ given $Y$ is affine with slope $c/u$ when $u>0$, of magnitude at most one. Hence

~~~math
              \Delta_l=4\mathbb E(c^2/u)\le4\mathbb E|c|
                   \le\sum_{W:\,0\in W,\ \min W=-l}2^{1-|W|},        \tag{7}
~~~

where zero variance contributes zero and the sum is over primitive supports in $M$. For the last step, the two-copy calculation above gives $`2|c|`$ at most the probability in the fiber that the primitive partition puts both sites in the same block. For a particular block $W$ the difference on $W$ must be one of its two zero signings. Thus the two binary patterns there must be the complementary patterns associated with that signing, in some order. Either pattern has the same probability $s$ within the fiber by flipping the whole block, and $2s\le1$. Thus the probability is at most $2s^2\le s$, with mean $`2^{-|W|}`$ over fibers. This proves (7). Summing (7) on $\mathcal I(M)$ proves (6), since $`0\le V_0\le V_j\le1`$.

For the lifted prime sequence take $K\to\infty$, $Ke\to0$ and $L$ containing the forbidden short offsets above, with $`q|L|\to0`$. With probability tending to one no other site of $M$ is at one of these offsets from zero. Every counted support then has size greater than $m$, even on the larger list. By (6) the number of distinct such supports is at least $(1-o(1))2^m$ with probability tending to one. The conclusion allows the weight to spread over many possible left endpoints. A fixed shortfall in (6)'s count, with probability bounded below at these scales, would preclude the simultaneous saturation in (1). We do not have that shortfall.
