# A matching of opposite boundary edges at short distances

Fix an $n$-bit prime $p$ and a residue $x$ of order at least $n$. Let $A$ be the binary sums of $x_i=x^i$ for $0\le i<n$, and take

~~~math
         m=\lfloor n/\ln n\rfloor,\qquad
         D=\ln p/\ln m,\qquad Y=mA.
~~~

An edge $(i,y)$ goes from $y$ to $y+x_i$. Write $E^+$ for the edges leaving $Y$ and $E^-$ for the edges entering it. The two sets have the same size, denoted by $P$. For integer $k\ge0$, form the bipartite graph on these two sets with

~~~math
       (i,y)\sim(i',y')\quad\Longleftrightarrow\quad
             i=i',\qquad y'-y\in k(A-A).
~~~

Thus a matched pair has the same direction, opposite signs and a difference of starting points given by digits between $-k$ and $k$. Let $M_k$ denote the maximum number of disjoint pairs.

## A sufficient theorem using only finite sets

For example choose $k=\lfloor\sqrt m/\ln m\rfloor$. It suffices to prove that some absolute $c>0$ works at infinitely many bit lengths in the following statement.

> At every eligible input either $P\le (1-c)D|Y|/m$ or $M_k\ge cP$.

More generally **any** prescribed $k=o(\sqrt m)$ suffices. To see this, we will prove that at a sequence of inputs with maximal normalized Abel average $\ln 2$,

~~~math
       \boxed{\displaystyle
             P\sim D|Y|/m,\qquad M_k=o(P)
                                  \quad(k=o(\sqrt m)).}                \tag{1}
~~~

Failure of [uniform exponential growth](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) supplies such inputs at every sufficiently large bit length by the [sharp Abel maximum](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime). The proposed sufficient theorem remains open.

The difference from testing [one fixed displacement](an-entropy-price-for-reducing-the-edge-boundary.md#at-a-maximal-abel-average) is that the displacement can be chosen **separately for every pair**. Taking a union bound over shifts would lose a factor up to $|k(A-A)|$.

## A finite relation between sign recovery and matchings

Suppose an observer is given $(i,y+z)$ for an edge $(i,y)$ sampled uniformly from $E^+\cup E^-$. The unknown $z$ is in $kA$ and can be chosen after seeing the sampled edge, including its sign. The smallest worst-case probability of error of a deterministic sign rule is exactly

~~~math
                             \frac{M_k}{2P}                           \tag{2}
~~~

when $P>0$. Indeed the two observation sets of opposite edges intersect precisely for adjacent vertices of the bipartite graph. The edges for which a wrong answer is possible must form a vertex cover. Conversely, after removing a vertex cover, give all possible observations of each remaining edge its true sign. These requirements are consistent. The minimum size of a vertex cover equals the maximum matching size by König's theorem.

## One rule even when the generating list changes

We prove a stronger version at general $m\to\infty$ with $\ln m=o(n)$. Assume the count ratios (1) in the [single flow theorem](a-single-flow-for-every-choice-of-omitted-powers.md#a-pointwise-conclusion). Use the weights there and choose $r$ with $`r\omega_*=o(D)`$, including any $r=O(D)$. Take $k\sqrt D=o(m)$. Choose $\eta\to0$ so slowly that

~~~math
              r\omega_*\le\eta^2d,\qquad k\sqrt d\le\eta m.
~~~

Let $J$ be any set of at most $r$ positions and put $A_{J^c}$ equal to the binary sums on the remaining positions. For any integer vector $a$ with $`\|a\|_\omega\le\eta m\sqrt d`$ consider the set

~~~math
                     W=mA_{J^c}+\sum_i a_i x_i.
~~~

In particular the translate can assign arbitrary digits $0,\ldots,m$ at the omitted positions. For each choice of $J,a$ use only directions outside $J$ and form its boundary $E^\pm(W,J)$. Denote its outgoing size by $P(W,J)$.

There is **one** sign rule on observations $(i,y+z)$, independent of $J,a$, such that for every choice of $J,a$ all but $o(P(W,J))$ boundary edges are answered correctly for **every** $z\in kA$ simultaneously. The exceptional set may depend on $J,a$. In fact any $z$ with a signed digit vector of weighted norm at most $\eta m$ is allowed.

Use the flow $f$ from the single flow theorem. The pointwise divergence lower bound (2) there applies throughout $W$. Meanwhile the [whole-set upper bound (1)](directional-boundaries-and-the-lengths-of-gaps-in-ordinary-sumsets.md#finite-comparison-at-one-cap) applied to the retained list, with interior threshold $\lfloor m/\ln m\rfloor$, gives $P(W,J)\le(1+o(1))D|W|/m$. Summing the divergence cancels internal terms. Hence uniformly in $W,J$,

~~~math
     \begin{aligned}
       P(W,J)&\sim D|W|/m,
       \\ \sum_{(i,y)\in E^+(W,J)}(1-f_i(y))+
       \sum_{(i,y)\in E^-(W,J)} f_i(y)&=o(P(W,J)).
     \end{aligned} \tag{3}
~~~

Discard the edges contributing at least $1/4$ each to the second line. At every remaining edge the value of $f_i$ is above $3/4$ for exits and below $1/4$ for entrances. The [stability bound (3)](a-single-flow-for-every-choice-of-omitted-powers.md#a-pointwise-conclusion) controls all allowed shifts by $o(1)$. Thus the rule using threshold $1/2$ works uniformly. Taking the undeleted list, $a=0$, and $m=\lfloor n/\ln n\rfloor$ gives (1) by (2), since $D/m\to\ln2$.

This also compares two **different** choices of positions and translations. Among exits of the first set and entrances of the second, every matching using common retained directions and differences in $k(A-A)$ has size $o(P(W_1,J_1)+P(W_2,J_2))$. Each matched pair must meet the discarded edges of at least one set, since the same observation can be obtained from either member.

## A quantitative estimate at constant multiples of the distance scale

For the original list, at any fixed sufficiently small $t>0$ one has

~~~math
           \limsup \frac{M_{\lfloor t m/\sqrt D\rfloor}}P
                                                   \ll t^{2/3}.       \tag{4}
~~~

Here the limit is under the same maximal growth hypothesis as (1), with $m=\lfloor n/\ln n\rfloor$. Indeed in the [construction of the flow (5)–(8)](a-single-flow-for-every-choice-of-omitted-powers.md#cutting-off-and-averaging) keep $\epsilon=64t$ fixed. The total loss in (3) is then at most $(O(\epsilon^{2/3})+o_\epsilon(1))P$, since the unsmoothed bound is $(d/m)\exp(-C\epsilon^{2/3})/(1+2\epsilon)$ up to $o_\epsilon(d/m)$. For any $z\in kA$ with $k=\lfloor t m/\sqrt D\rfloor$, the change of $f_i$ is at most $8k\sqrt d/(\epsilon m)<1/4$ eventually. Discarding edges with loss at least $1/4$ proves (4).

In particular it would also suffice to give an absolute lower bound on the matching fraction along a sequence of fixed positive $t$ tending to zero, on inputs with $P$ close to $D|Y|/m$. The fixed-$`t`$ upper limit in (4) is taken before $t$ decreases.
