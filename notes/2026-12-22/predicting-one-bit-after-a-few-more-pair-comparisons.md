# Predicting one bit after a few more pair comparisons

The following experiment uses a single ordinary subset sum of powers in a prime cycle. The only change between two observations is the disclosure of which bits agree on a further set of disjoint pairs. Neither observation queries the bit to be predicted.

## The finite question

Take an $n$-bit prime $p$ and an element $x$ of order above $p^{1/3}$ modulo $p$. Take integers $m\ge16$ and $m\le k\le2m$. Put $h=\lfloor\sqrt m\rfloor$.

1. Draw $2m+k+1$ independent uniform positions $`I_j`$ in $0,\ldots,n-1$, starting at label $j=0$. Draw independent fair bits $`B_j`$. All the positions are known, and so is the total

~~~math
                     Z=\sum_{j=0}^{2m+k} B_j x^{I_j}\pmod p .
~~~

2. For $j=1,\ldots,m$ reveal whether $`B_{2j-1}=B_{2j}`$. Let $`e_0`$ be the minimum probability of an incorrect guess of $`B_0`$ with this information.
3. Answer the same question for $j=m+1,\ldots,m+h$. Let $`e_1`$ be the new minimum error probability for $`B_0`$.

The probabilities average over the positions, bits and observations. They are rational. For fixed positions, group all words by the disclosed data, add the smaller of the two counts for $`B_0`$ in each group, and divide by the total number of words. Repeated positions are allowed and their labels remain separate.

**Open inequality.** Is there an absolute $\delta>0$ such that for all sufficiently large $n$, all such prime inputs and all such $m,k$,

~~~math
                       \boxed{e_0-e_1\le 1/2-\delta\ ?}             \tag{1}
~~~

A positive answer is equivalent to uniform exponential growth of the original binary subset sums at order at least $n$. In particular the question asks only for a fixed loss from the largest possible improvement in prediction.

## Exact translation of the observations

Use $F(u,v)$ for [the overlap with a fresh ordinary weight](following-the-half-bit-transition-while-replacing-ordinary-weights.md#the-moving-test) after $u$ ordinary bits and $v$ bits on signed pairs. Then

~~~math
                 2e_0=F(k,m),\qquad 2e_1=F(k-2h,m+h).                \tag{2}
~~~

Indeed on a disclosed pair with weights $a,b$, equality leaves one uniform bit on $a+b$. Inequality leaves one uniform bit on $a-b$ after subtracting the known translation $b$. Before seeing the total these signs are independent and fair, and so are the remaining hidden bits given the signs. For fixed positions and signs, if $\mu$ is the law of the other contributions, the two alternatives for $`B_0`$ give output laws $\mu$ and its translate by $`x^{I_0}`$. With equal prior probabilities their minimum error is half the sum of the smaller masses. Averaging gives (2).

If uniform growth holds, the [rotation bound](one-decision-for-almost-all-powers-on-a-single-word.md#the-remaining-finite-inequality) and [shattering estimate](a-common-erasure-experiment-at-the-critical-sample-size.md#what-uniform-exponential-growth-would-imply) give $F(k,m)\ll m/n$. This suffices for small $m/n$. For larger $m/n$, at least $k-2h\ge m/2$ ordinary weights remain after the second observation. The chance one matches $`I_0`$ is at least $1-\exp(-m/(2n))$. On this event even its single bit gives at least half overlap, preserved under convolution. Thus $`e_1\ge(1-\exp(-m/(2n)))/4`$. This proves (1) in the other range.

If uniform growth fails, use the [transition at two prescribed counts (2)](following-the-half-bit-transition-while-replacing-ordinary-weights.md#the-moving-test), with its scale $Q=o(n)$ and center $N(b)=Q+o(Q)$. Take a good parameter $2Q/5\le b\le9Q/20$ and let $m$ be the nearest integer. Set

~~~math
                   k=\lfloor N(b)-m+h/2\rfloor .
~~~

Then $m\le k\le2m$ for large inputs. Both $(k,m)$ and $(k-2h,m+h)$ are in the prescribed box of radius $O(\sqrt{N(b)})$ around $(N(b)-b,b)$. Their total counts differ from $N(b)$ by $h/2+O(1)$ and $-h/2+O(1)$ respectively. Consequently (2) gives $`e_0\to1/2`$ and $`e_1\to0`$. This proves the converse.

The proof works for any fixed positive multiple of $\sqrt m$ in the number of new comparisons, with $m$ sufficiently large for the chosen multiple. By taking successive subsequences one can therefore force the same change with $o(\sqrt m)$ added comparisons under failure. There is no claim here of a bounded number of added comparisons.

## Two whole blocks instead of one bit

There is a second version at the same scale. Keep $k$ ordinary bits and $m$ disclosed pairs as **background** and add two independent blocks $U,V$ each of $h$ ordinary bits, all at fresh independent uniform positions. Observe the positions, the $m$ comparisons and the total including both blocks. Denote all this data by $Y$. If $G(k,m)$ is the mean entropy in bits of the reading at fixed weight lists with $k$ ordinary and $m$ signed-pair weights, then exactly

~~~math
         \mathsf I(U;V\mid Y)
             =2G(k+h,m)-G(k,m)-G(k+2h,m).                           \tag{3}
~~~

Indeed the two blocks are independent before observing the total, even with the positions and comparisons given. Conditioning on one block removes it by translation. Expanding conditional mutual information gives the identity.

Uniform growth is also equivalent to the existence of an absolute $\delta>0$ with

~~~math
                     \mathsf I(U;V\mid Y)\le(1-\delta)h             \tag{4}
~~~

under the parameters in the finite question. To see sufficiency, under failure take $b,m$ as above but now $k=\lfloor N(b)-m\rfloor-h$. Write $J(u,m)=G(u+1,m)-G(u,m)$. Expand (3) as the sum over $`0\le i<h`$ of $J(k+i,m)-J(k+h+i,m)$. All summands are nonnegative. For every fixed $`0<\epsilon<1/2`$, uniformly for $\epsilon h\le i\le(1-\epsilon)h$ the summands tend to one by the [fixed-count information limit (2)](the-transition-with-both-sample-counts-fixed.md#statement) and [the moving half-bit argument](following-the-half-bit-transition-while-replacing-ordinary-weights.md#bounding-the-maximum-under-failure). Taking $\epsilon$ arbitrarily small proves that (3) is $h-o(h)$.

Conversely under uniform growth the information from an ordinary bit has $1-J(u,m)=o(1)$ uniformly whenever $u+m=o(n)$. In fact the overlap is $O((u+m)/n)$ by rotation, so the mean posterior entropy is at most binary entropy at half this overlap by Jensen. At larger $m/n$ a repeated position gives $J(k,m)\le 1-(1-\exp(-k/n))/2$ as before. Since (3) is at most both $h(1-J(k+2h,m))$ and $hJ(k,m)$, these two bounds prove (4).

Near equality in (3) has a concrete consequence for the same data. Each of $U,V$ has conditional entropy $h-o(h)$ given $Y$, yet each has conditional entropy $o(h)$ given $Y$ and the other block. This follows immediately by subtracting the mutual information. These are entropic statements about entire blocks. They do not assert exact recovery of a whole block with high probability.
