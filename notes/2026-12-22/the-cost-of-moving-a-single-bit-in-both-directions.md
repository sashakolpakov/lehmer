# The cost of moving a single bit in both directions

Take $`y_i=T^i y_0`$ in an abelian group, $T$ invertible, $`y_0\ne0`$, on $[0,n)$. Select positions independently at rate $`0<q<1`$ and use fair binary digits, revealing the selected positions and the sum. Write $e$ for the conditional entropy in bits of the first digit when it is forced to be present. The last digit has the same mean entropy.

Fix a target position $j$. Leave it out and sample every other position at rate $q$, obtaining a mask $M$. Make two copies of all binary words on $M$. A word $b$ in the first copy and $c$ in the second may be paired if

~~~math
                      \sum_{i\in M}(c_i-b_i)y_i=y_j .
~~~

A matching uses each word at most once in each copy. It may be chosen after seeing $M$. Put $L(b,c)$ and $R(b,c)$ equal to the numbers of changed positions strictly to the left and right of $j$ respectively. Give each edge mass $`2^{-|M|}`$.

## A bound on every matching

For every $`0<\lambda\le1`$, with $0^0=1$, any choice of matchings $`\mathcal P_M`$ satisfies

~~~math
     \boxed{\displaystyle
         \mathbb E_M\,2^{-|M|}
           \sum_{(b,c)\in\mathcal P_M}(1-\lambda)^{L(b,c)}
                        \le \frac e\lambda .}                       \tag{1}
~~~

The same holds with $R$. For an integer $k\ge0$ the maximum matched fraction $`B_k(M)`$ using only edges with $\min(L,R)\le k$ satisfies

~~~math
                \boxed{\displaystyle
            \mathbb E B_k(M)\le 2\exp(1)(k+1)e.}                      \tag{2}
~~~

This bounds the cost on the two sides separately, even when a matching can choose which side is short for each pair.

To prove (1) erase each sampled site to the left independently with probability $\lambda$. Keep pairs agreeing on the erased sites and group them by the common erased word. Each group gives a matching on the reduced mask, since the erased contributions cancel and projection within a group stays injective on either side. Its fraction is at most the overlap of the law of a fair sum on the reduced mask with its translate by $`y_j`$. Averaging uniformly over erased words gives the surviving mass with the original normalization. Averaging over erasures multiplies each edge mass by $(1-\lambda)^L$.

The reduced mask has rates $q(1-\lambda)$ and $q$ on the two sides. The overlap is at most the conditional entropy of the forced bit at the target, by the binary entropy chord. The [moving boundary identity (3)](the-exact-count-on-one-side-of-a-forced-bit.md#sliding-the-point-where-the-rate-changes) bounds its mean by $e/\lambda$. Reverse the list for $R$. Apply both inequalities to a maximizing short matching with $\lambda=1/(k+1)$ to get (2).

For each mask one may therefore discard a total of $`2^{|M|}B_k(M)`$ vertices from the two copies so **every remaining pair** must change more than $k$ sites on each side. This is the finite bipartite matching and vertex cover theorem applied to the short edges. The discarded sets work for all matchings at once.

## Primitive supports on a typical mask

Suppose doubling is injective, as in an odd prime cycle. A primitive signed support $`W\subseteq M\cup\{j\}`$ has a signed sum of zero with no nonempty proper zero subsum in those signs. There are then exactly two such signings, opposite to each other, since changing signs preserves the sum only if the flipped terms sum to zero.

Let $`\mathcal W_k(M)`$ consist of the primitive supports containing $j$ with more than $k$ other positions on **each** side. Put

~~~math
      Z_k(M)=\sum_{W\in\mathcal W_k(M)} 2^{1-|W|},\qquad
      d=\mathbb E_M\|\mu_M-\tau_{y_j}\mu_M\|_{\rm TV},
~~~

where $`\mu_M`$ is the fair sum law. We get the bound

~~~math
       \boxed{\displaystyle
        \mathbb E(1-Z_k(M))_+\le d+2\exp(1)(k+1)e.}                    \tag{3}
~~~

Indeed the [primitive transport between two fibers](../2026-12-13/primitive-switches-preserve-the-binary-fiber-marginals.md#transport-between-two-endpoint-fibers) gives a maximum matching using only edges for which the changed sites together with $j$ are primitive. For each pair of sum values differing by $`y_j`$, it couples the two uniform fibers with primitive changes, and Hall's condition then matches the smaller fiber. These matchings on two copies fit together, with total mass one minus the variation for that mask. A fixed primitive support determines the direction of every change after the sign at $j$ is fixed. The fraction of possible starting words is $`2^{1-|W|}`$. Thus the total matched fraction is at most $`B_k(M)+Z_k(M)`$. Take expectations and use (2).

The same bound holds if $`Z_k`$ counts distinct **signed changes on the left only**, each weighted by $2^{-l}$ if it changes $l$ left sites, taken over the same $`\mathcal W_k(M)`$ with the sign at $j$ fixed to $-1$. Indeed each such left change already fixes $l$ starting bits. Likewise for right changes.

If $d+e\to0$ and $ke\to0$, with high probability a single mask therefore has at least

~~~math
       (1-o(1))\, 2^{2k+2}
~~~

different primitive supports through $j$ meeting the two size restrictions, and $(1-o(1))2^{k+1}$ distinct signed changes on each side. This uses no bounded-weight unit equation estimate. If $d+e\to0$ and $k=\lfloor c/e\rfloor$ with $c>0$ fixed, the probability of fewer than $2^{2k+1}$ supports is at most $4\exp(1)c+o(1)$, which allows a fixed exceptional probability.

## How many bits are needed to name the support?

Let $\alpha>0$ be the mean mass of a chosen primitive matching. Draw $M$ in its original law and a uniform first word, conditioning on being matched. Let $W$ be its primitive support, including $j$. Entropy and expectation in the next display refer to this conditioned law. If $e/\alpha\to0$,

~~~math
    \mathsf H_2(W\mid M)\ \ge
                   \ \mathbb E(|W|-1)+\log_2\alpha
          \ \ge\ \left(\frac{2}{\exp(1)}-o(1)\right)
                                \frac{\alpha}{e}+\log_2\alpha.         \tag{4}
~~~

Given the mask and success, the first word is uniform among the matched first words. Given also $W$, at least $`|W|-1`$ of its bits are prescribed. Subtract the two entropies and use $`\mathbb E\log_2\alpha_M\ge\log_2\alpha`$, where $`\alpha_M`$ is the matched fraction at $M$. The latter inequality follows from convexity of $`z\log_2 z`$ since the conditional mask law has density $`\alpha_M/\alpha`$. This proves the first inequality. By (1) and Jensen,

~~~math
       \mathbb E L\ge
               \frac{\ln(\lambda\alpha/e)}{-\ln(1-\lambda)} .
~~~

Take $\lambda=\exp(1)e/\alpha$ and repeat for $R$. When $e=0$ no positive $\alpha$ is possible by (1) with $`0<\lambda<1`$.

In the [prime sequences forced by failure of growth](how-often-can-a-block-decide-the-first-bit.md#why-one-reciprocal-rate-per-integer-suffices), $q+e\to0$ and $d\to0$. The latter follows by conditioning on omission of $j$ and adding independent noise at the origin, giving $`d\le d_j/(1-q)`$ in the linked notation. Thus a maximum primitive matching has $\alpha\to1$. In particular the scale of (4) is inverse endpoint entropy. A uniform upper bound on this support entropy, or a fixed shortfall in (3) with $ke\to0$ and probability bounded below, would preclude these sequences. These estimates do not supply such an upper bound.
