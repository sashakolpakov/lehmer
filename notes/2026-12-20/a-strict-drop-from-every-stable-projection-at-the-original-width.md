# A strict drop from every stable projection at the original width

## A finite rank test

Let $g_1,\ldots,g_n$ lie in an abelian group. Write $D_h$ for the fraction of ordered pairs of disjoint $h$-sets whose sums agree. Assume

~~~math
          1\le h=o(n),\qquad h\to\infty,\qquad D_h\ge4^{-h},
                 \qquad k=2h,\qquad s=k/n.
~~~

The case of interest is the first $n$ powers in an $n$-bit prime cycle at a multiplier of order at least $n$. In this case $h\to\infty$ is automatic by revealing all but one site.

Let $\Lambda\subseteq\mathbb Z^n$ be the lattice of relations among the $g_i$. Choose **any** sublattice $M\subseteq\Lambda$ saturated in $\mathbb Z^n$. Let $r$ be its codimension and $v_i$ the images of the coordinate vectors in $\mathbb Z^n/M\simeq\mathbb Z^r$. Write $\pi$ for orthogonal projection off the real span of $M$. Assume

~~~math
        \det L\ge\sigma^{\mathop{\mathrm{rank}}L}
                       \quad\text{for every sublattice } L\subseteq\pi\Lambda .
~~~

Covolumes are measured in the real span. The projection is rational, hence $\pi\Lambda$ is a lattice. The number $\sigma$ may tend to zero.

Fix $0<\delta<1$. Consider the minimum binary rank after arbitrary deletion of up to $\delta n$ positions,

~~~math
      R=\min_{|I|\ge(1-\delta)n}\mathop{\mathrm{rank}}_{\mathbb F_2}
                        (v_i\bmod 2:i\in I),\qquad \eta=s/\sigma^2 .
~~~

**Theorem.** Suppose $R\to\infty$, $\eta=o(1)$ and

~~~math
                    r\eta\ln(1/\eta)=o(\min(R,k)).                     \tag{1}
~~~

Then

~~~math
   \boxed{\displaystyle
       1-\frac{D_{h+1}}{D_h}\gg_\delta \min(R/k,1).}                   \tag{2}
~~~

If $R=o(k)$ then the lower bound is $(\ln2-o(1))R/k$. No consecutive basis, polynomial lift or primality assumption is needed.

Thus a single saturated family of relations with $\sigma=1$, $r=O(k)$ and $R\gg k$ suffices for a fixed drop. More generally $r=o(n/\ln(n/k))$ works for $\sigma=1$ and $R\gg k$. In the other direction, on any sequence where the ratio tends to one, for every such family of codimension $o(n/\ln(n/k))$ satisfying the covolume condition with $\sigma=1$, deleting $o(n)$ positions suffices to leave rank $o(k)$. Indeed for each fixed $\delta$ this follows by contradiction from (2), and then by a diagonal choice of $\delta\downarrow0$. This includes families chosen after seeing the counts.

## Transferring a probability by conditional entropy

Let $q_j=2^{-j}\binom j{j/2}D_{j/2}$ at even $j$. This is the probability that a uniformly supported $j$-site word with independent signs sums to zero in both the given group and the integers, the latter constraint imposing balance. Denote the corresponding probability in the quotient list $v_i$ by $q_j^M$. We have $q_j^M\le q_j$ since $M\subseteq\Lambda$.

Use the character calculation of the [strict drop proof](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#two-character-integrals). A uniform augmented character $Y=(y,\phi)$ has the extra circle $\phi$ for balance. Use the normalized elementary symmetric polynomial $F_j$ of the cosines $c_i(Y)$ of the resulting angles, and put

~~~math
            w(Y)=1-\left|n^{-1}\sum_i c_i(Y)\right| .
~~~

In the quotient these cosines are $\cos(2\pi(y(v_i)+\phi))$. The mean of $F_j$ equals $q_j^M$. The [elementary symmetric bounds (6)–(8)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#an-elementary-symmetric-polynomial-at-adjacent-degrees) give $F_j\ge0$ except on a region where $|F_j|\le e^{-9j}$ for $j=k,2k$. The probability of a specified quotient reading with balance is therefore at most $q_j^M+2e^{-9j}$ by Fourier inversion.

Suppose $q_j\ge e^{-2j}$. On conditioning on the balanced return, the [entropy estimate (7)](the-covariance-of-an-exact-size-signed-return.md#the-entropy-of-projected-returns) gives a projected reading with conditional probability at least $\exp(-O(r\eta\ln(1/\eta)))$. Apply that estimate to the augmented group, whose relation lattice is a sublattice of $\Lambda$. The projection can still be taken off the span of the original $M$ because (7) only needs the support inclusion in $\pi\Lambda$. Equality of projections of integer words means equality of quotient readings by saturation. Hence

~~~math
        q_j\le \exp(o(\min(R,k)))(q_j^M+2e^{-9j}).                    \tag{3}
~~~

At $k$ the crossing gives $q_k\ge\exp(-k\ln2-o(k))$ and hence $q_k^M\ge e^{-k}$ eventually. At $2k$ we may use (3) or, if its hypothesis fails, use $q_{2k}/q_k\le e^{-3k}$ directly.

## Counting the possible halves

On the augmented quotient torus the map $(Y,Z)\mapsto(Y+Z,Y-Z)$ has kernel $`\{(V,V):2V=0\}`$ of order $2^{r+1}$. For $0<\epsilon<\delta/2$, the fraction of any fiber with $w(Y),w(Z)\le\epsilon$ is at most

~~~math
                 2\exp\left(-R(\ln2-\mathcal H(\epsilon/\delta))\right),
                                                                        \tag{4}
~~~

where $\mathcal H$ is binary entropy in nats.

Indeed fix one preimage satisfying these constraints, if one exists. The first cosine list at another such preimage differs by the signs of $V$. Orient the two lists to have positive mean. Their two oriented deficits from one sum to two at each position where the oriented signs disagree. Hence the sign pattern of $V$ differs from a constant at at most $\epsilon n$ positions.

Fix the additional balance bit of $V$ and the desired constant sign. Choose the remaining $r$ bits uniformly among the permitted choices. On at least $(1-\delta)n$ sites the probability of disagreement is at most $\epsilon/\delta$ by averaging. At least $R$ of the corresponding linear tests on the bits are independent as linear forms. The joint entropy of their answers is at most $R\mathcal H(\epsilon/\delta)$ by subadditivity. Their joint values leave at most $2^{r-R}$ choices. Thus the log size of the permitted set is at most $(r-R)\ln2+R\mathcal H(\epsilon/\delta)$. Summing over the two choices each of balance bit and constant sign proves (4).

## The deficit

The [two-character comparison (11)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#saving-dimension-by-adding-and-subtracting-two-characters) now gives for $0<\epsilon<\min(1/16,\delta/2)$

~~~math
   \frac{q_{2k}^M}{q_k^M}
      \le\exp\left(-\tfrac12 R(\ln2-\mathcal H(\epsilon/\delta))
                   +O(1+k\epsilon(\epsilon+s))\right)
                      + e^{-k\epsilon/2}+O(e^{-7k}).                  \tag{5}
~~~

In detail, the sum of the two output deficits is at most twice the sum of the input deficits by the cosine addition formula. For $w\le1/4$ we have $\ln F_j=-jw+O(jw(w+s))$ at $j=k,2k$. Thus on the indicated part of the fiber the product of the two $F_{2k}$ is bounded by the product of the two output $F_k$ times $\exp(O(k\epsilon(\epsilon+s)))$. Integrate with (4) and take a square root. Elsewhere the single integral over $w>\epsilon$ is bounded by $e^{-k\epsilon/2}\int|F_k|+e^{-18k}$ by the deletion estimate. This is exactly (5), using $q_k^M\ge e^{-k}$.

If $R=o(k)$ choose $`\epsilon=(R/k)\min\{(k/R)^{1/3},s^{-1/2}\}`$. If $R/k$ is bounded below choose a sufficiently small fixed $\epsilon$. Use (3) and $q_k^M\le q_k$ to obtain

~~~math
           -\ln(q_{2k}/q_k)\ge
               \begin{cases}
                      (\tfrac12\ln2-o(1))R & R=o(k),
                      \\ c k & \liminf R/k>0 .
               \end{cases}
~~~

Here $c>0$ can depend on $\delta$ and the lower bound in the second case.

The [one-step argument (13)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#passing-the-saving-to-one-step) applies to the original character integral. For clarity, if the single-step deficit tends to zero then the probability averaging with $F_k$ restricted to $1-w\ge e^{-12}$ has mean $a=\mathbb E w\to0$. On $w\le\sqrt a+k^{-1/2}$, a set of probability $1-o(1)$, the deletion bound gives $F_{2k}/F_k\ge \exp(-(1+o(1))kw)$. Jensen on this set forces $R=o(k)$ and mean contribution at least $(\tfrac12\ln2-o(1))R/k$. The two individual factors from $k$ to $k+2$ give deficit $(2-o(1))w$ there and nonnegative deficit on the remaining positive region. The small-mean error is exponentially small. The normalization from $q$ to $D$ costs $O(1/k)$, negligible since $R\to\infty$. Subsequence extraction as in that argument proves (2), including the stated leading lower bound when $R=o(k)$.

## Using the lattice at a smaller threshold

At a prime $p$ of bit length $n$ and a multiplier $x$ of order at least $n$, take $g_i=x^{i-1}$. For the [lattice profile](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting) $B_n(t)$ use any minimizing lattice $M$ at any $t\ge0$ with $B_n(t)<\ln p$. Then $M$ is saturated in $\mathbb Z^n$. Indeed it is primitive in the modular kernel by minimality and the index in its integer saturation thus divides $p$. Its determinant is less than $p$, excluding index $p$. Adjoining lifts of any sublattice of $\pi\Lambda$ shows that we may use $\sigma=e^t$. These facts hold for the original width, with no assumption on the next width.

For example put $u=\ln\sqrt2$ and $b=B_n(u)/n\ll s\ln(1/s)$ by the crossing bound. The choice $t=8b=o(1)$ gives codimension $r=O(k)$. Indeed for $\lceil n/2\rceil\le w\le n$ we have $B_w(t)\le nb<wt$ eventually by monotonicity in width, so the largest-rank minimizing spans are nonzero and their codimensions are at most $n/8$. The codimensions are nonincreasing in this interval. At a consecutive tie, with width $w$ and codimension $a$, the [block determinant estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives

~~~math
             nb\ge(a/2)\ln\lfloor w/a\rfloor .
~~~

Thus $a\ll nb/\ln(1/b)\ll k$, as claimed for the largest-rank minimizer at $n$. This bounds the remaining rank at a threshold tending to zero.

If the saturated minimizer is all fitting multiples of a monic polynomial of degree $r$ with unit constant term, each consecutive block of $r$ sites gives an integral basis. Splitting into such blocks gives $R\ge(1-2\delta)r$ when $r=o(n)$. One may take $\delta$ arbitrarily small after taking limits. For a general saturated minimizer the test uses its actual minimum rank after deletion.

## A parity test directly on the prime cycle

There is a version using no optimization over lattices. Take any list of $m\le C k$ residues $a_j\bmod p$ and use the centered integers

~~~math
                B_{ji}=[a_j x^{i-1}]_p,\qquad
                E=\sum_{j=1}^m\sum_{i=1}^n (B_{ji}/p)^2.
~~~

Suppose for some fixed $c,\delta>0$,

~~~math
 \boxed{\displaystyle
       E=o(n),\qquad
       \min_{|I|\ge(1-\delta)n}
                 \mathop{\mathrm{rank}}_{\mathbb F_2}(B_{ji}:i\in I)
                     \ge c k.}                                       \tag{6}
~~~

Here all rows are retained and the parities are taken after centering. Then $1-D_{h+1}/D_h$ is bounded below by a fixed positive constant depending only on $c,\delta$ (for any fixed $C$).

To prove it, in place of the quotient use columns $(g_i,B_{\cdot i})$ in $C_p\times\mathbb Z^m$. For $j=k,2k$ with $q_j\ge e^{-2j}$, condition on the original balanced return. The vector $BW/p$ is then integral. Its expected squared norm is $O(s E)=o(k)$ by the [covariance bound (1)](the-covariance-of-an-exact-size-signed-return.md#a-bound-in-every-direction). Since $m=O(k)$, comparison with the discrete Gaussian on $\mathbb Z^m$ gives entropy $o(k)$. Explicitly, for any fixed $t>0$ the entropy divided by $k$ is bounded above by $`t\,o(1)+C\ln\sum_{z\in\mathbb Z}e^{-t z^2}`$, and then let $t\to\infty$. Hence (3) applies with error $\exp(o(k))$, using Fourier coefficients at the specified added reading. The doubled character map still has precisely $2^{m+1}$ choices in its kernel, since multiplication by two permutes the odd prime cycle. The tests in (4) are now the actual columns of $B$ reduced modulo two. Equations (4) and (5) and the one-step argument prove the assertion.

Thus on the [sequence forced by failure of exponential growth](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#locating-the-first-crossing), at $h$ the first crossing, **every** $O(k)$-row family of total energy $o(n)$ loses all but $o(k)$ binary rank after deletion of $o(n)$ sites. This says that small total energy and persistent rank are incompatible on that sequence. Producing a family as in (6) at every sparse first crossing would prove the desired uniform growth. The existence of such families remains open.
