# A single weight at the critical value or more primitive returns

Take an odd prime $p$, put $n=\lceil\log_2p\rceil$, and let $x$ have order at least $n$ in $\mathbb F_p^\times$. Write $Y_A$ for the number of subset sums of $x^i$ on sites $i\in A$. All intervals of sites are integral. Set

~~~math
        a=n^{-1}\ln Y_{[0,n)},\qquad L=\ln(1/a).
~~~

A return is an assignment of signs to distinct sites with signed sum zero. Its weight is the number of sites used. A subsum inherits the signs. A primitive return is nonempty with no nonempty proper vanishing subsum. An anchored pattern is translated to have first site zero and oriented to have first sign plus.

Fix $0<\delta<1/10$ and put

~~~math
     \beta=\delta^2/32,\qquad \gamma=\delta\beta/100,\qquad
     z_0=a/2,\qquad z_+=(1+\beta)z_0,\qquad z_-=(1-\gamma)z_0 .
~~~

Write $Z_A(z)=\sum_v z^{|v|}$ for the sum over returns supported in $A$, including zero and both orientations, and abbreviate $Z_{[0,j)}=Z_j$. Define

~~~math
 \begin{aligned}
 N&=\min\{j\le n:\ j\ge1,\ \ln Z_j(z_+)\ge(\beta-\gamma)aj\},
 \\ W&=\min\{j\ge1:\ \ln Z_j(z_+)>\gamma aj\}-1,\qquad M=aN,
 \\ D&=\lfloor\gamma W/4\rfloor,\qquad
 T=\exp\big(c_\delta(aL)^{-1/3}\big).
 \end{aligned}
~~~

Here $c_\delta>0$ is sufficiently small. The critical test uses only $Z_N(z_0)$ once the width has been chosen.

**Theorem.** Suppose $a\le5H_n/4$, where $H_n$ is the least positive log Mahler measure among nontorsion units of degree at most $n$. For all sufficiently small $a$ in terms of $\delta$, the indices exist, $W<N$, $D\ge1/a$ and $M\to\infty$ as $a\to0$. The following two implications hold.

**Large critical value.** If $\ln Z_N(z_0)\ge8\gamma M$, then at one weight $T<k\le(1+\delta)M$ there are at least

~~~math
                \boxed{\displaystyle ((2+\gamma)/a)^{k-1}}             \tag{1}
~~~

distinct anchored **primitive** patterns in $[0,N)$, each with a gap of at least $D$ between consecutive sites.

**Small critical value.** If $\ln Z_N(z_0)<8\gamma M$, then at one weight $|k/M-1|\le\delta$ there are at least

~~~math
          \boxed{\displaystyle e^{-\delta^2 k}(2/a)^k}                 \tag{2}
~~~

distinct **supports** $E\subseteq[0,N)$ of size $k$ with the following properties.

* Some signing returns, and every nonempty vanishing subsum in this signing has weight $>T$ and a gap of at least $D$.
* The total number of returning signings on precisely $E$ is at most $e^{\delta^2 k}$. For the chosen signing this is also the number of vanishing subsums including the empty one.
* The collision probability of two independent fair binary words on $E$ is at most $2^{-k}e^{\delta^2 k}$. In particular $Y_E\ge 2^k e^{-\delta^2 k}$.

Thus an upper bound of base $2/a$ for primitive patterns in the first range would force a single nearly prescribed weight in the second range. The second conclusion permits more than one primitive part. Keeping the supports distinct and forbidding all small vanishing subsums prevents the empty word or repetitions of a short return from supplying (2).

## The two widths

At width $n$ the biased binary collision bound gives $\ln Z_n(z_+)\ge n\ln(1+2z_+)-na=(\beta-O(a))na$, so $N$ exists and $W<N$. We record the input from the [short-interval argument](primitive-returns-beyond-an-exponential-weight-cutoff.md#locating-the-first-crossing). It gives a unit of degree $d<n$ reducing to $x$, with log measure $4a/5\le H\le(1+o(1))a$, and

~~~math
                  W\gg_\delta d\,a^{-4/3}L^{-1/3}.
~~~

Indeed in that argument take the dissociated size parameter to be $8/\gamma$. On all intervals of length $`j\le c'_\delta d\,a^{-4/3}L^{-1/3}`$ there is a dissociated set of size at least $8aj/\gamma$. The translated set bound gives $\ln Z_j(z_+)\le4j^2 z_+^2/(8aj/\gamma)<\gamma aj$. In particular $aW/d\to\infty$, $D\ge1/a$ eventually and $c_\delta$ can be chosen so that $d\ln T\le Da/2$.

The [integer norm across a gap](primitive-returns-beyond-an-exponential-weight-cutoff.md#keeping-almost-all-sites-and-requiring-a-large-gap) then excludes any primitive return of weight at most $T$ with gap at least $D$. A modular return of that weight lifts because $d\ln T+nH=o(n)$. Splitting the lifted primitive polynomial at the gap gives a nonzero algebraic integer with absolute norm at most $T^d e^{-DH}<1$, an impossibility.

## Removing internal subsums

Split $[0,N)$ into $\lceil N/W\rceil$ consecutive intervals as equal as possible and remove the last $D$ sites of each. Let $I$ be the union of the remaining blocks $J$. We lose at most $\gamma N/2$ sites. Define $Q(z)$ to count with weight $z^{|v|}$ the returns on $I$ having **no nonempty vanishing subsum within a single block**, including zero among the returns counted.

Repeatedly remove any such internal subsum until none remains. The removed terms in each block together form a return. After fixing a deterministic removal rule, the remainder and the removed words recover the input. Dropping disjointness gives

~~~math
        Z_I(z)\le Q(z)\prod_J Z_J(z).
~~~

Every nonempty vanishing subsum of a remainder crosses a gap, and so does every primitive part of that subsum. The preceding norm argument proves the required lower weight and gap bounds.

For $0\le z\le z_+$ a deletion of one site costs at most $\ln(1+2z)$ in $\ln Z$ because the Fourier factors $1+2z\cos\theta$ are nonnegative, so the partition at any target is at most the one at zero. Using $\sum_J\ln Z_J(z)\le\gamma M$ gives

~~~math
             \ln Q(z)\ge\ln Z_N(z)-2\gamma M,\qquad
             \ln Q(z_+)\ge(\beta-3\gamma)M.                            \tag{3}
~~~

By first crossing and the same one-site bound,

~~~math
                   \ln Z_N(z_+)\le(\beta-\gamma)M+O(a).                \tag{4}
~~~

Under the return law at $z$ on the full prefix, any $r$ prescribed sites are simultaneously occupied with probability at most $(2z)^r$, by the target bound on the remaining sites. For the random weight $K$ this gives

~~~math
           \mathbb E_z e^{sK}\le \exp(2zN(e^s-1)),\qquad s\ge0.
~~~

Taking $s=\delta/4$ and using $e^s-1\le s+s^2$ yields

~~~math
                \Pr_z(K>(1+\delta)M)\le e^{-\delta^2 M/8}.            \tag{5}
~~~

By (4) the absolute contribution of this tail to $Q(z)$ tends to zero, uniformly in $0<z\le z_+$.

## Large critical value gives a strict gain in the base

Assume $\ln Z_N(z_0)\ge8\gamma M$. By (3) the terms of $Q(z_0)$ of weight at most $(1+\delta)M$ have sum at least $e^{6\gamma M}-o(1)$. Reweighting to $z_-$ multiplies each by at least $(1-\gamma)^{(1+\delta)M}\ge e^{-2\gamma M}$. The resulting truncated sum has logarithm at least $3\gamma M$.

Decompose each word in this sum into disjoint primitive parts using any fixed rule. Every part has a gap of size at least $D$ and weight in $(T,(1+\delta)M]$. Let $B_k$ count anchored primitive patterns of weight $k$ in $[0,N)$ with such a gap. Each has at most $2N$ oriented translates. Allowing all subsets of the possible oriented translates and using $\ln(1+y)\le y$ gives

~~~math
             3\gamma M\le 2N\sum_{T\lt k\le(1+\delta)M} B_k z_-^k .
~~~

If (1) failed throughout, the right hand side would be at most

~~~math
           2Nz_-\sum_{k>T}
                      ((1+\gamma/2)(1-\gamma))^{k-1}=o(M),
~~~

a contradiction.

## Small critical value selects the weight and controls multiplicities

Now $\ln Z_N(z_0)<8\gamma M$. The contribution to $Q(z_+)$ below weight $(1-\delta)M$ is at most

~~~math
     (1+\beta)^{(1-\delta)M}Z_N(z_0)
                      \le\exp((\beta-92\gamma)M).
~~~

This is exponentially smaller than (3). We also have (5) for the upper tail. Two further restrictions retain the exponential lower bound.

Write $r(E)$ for the number of returning signings with support exactly $E$. In odd characteristic,

~~~math
         \sum_{E\subseteq[0,N)} z_0^{|E|} r(E)^2\le Z_N(z_0)^2.
~~~

Indeed two signings on the same support give two disjoint returns by taking their half-sum and half-difference, a reversible operation. Also for a fixed returning signing on $E$, changing the signs on a subset gives another return precisely when that subset has zero signed sum. On the retained weight interval the contribution at $z_+$ from supports with $r(E)>e^{130\gamma M}$ is therefore at most

~~~math
  (1+\beta)^{(1+\delta)M}e^{-130\gamma M} Z_N(z_0)^2
                          \le e^{(\beta-14\gamma)M}.
~~~

For the fair collision bound let $E$ be the random support of the full return at $z_+$. By the occupancy bound preceding (5),

~~~math
      \mathbb E_{z_+}Z_E(1/2)
           \le \sum_{v\text{ returning}} 2^{-|v|}(2z_+)^{|v|}
           = Z_N(z_+).
~~~

Thus supports with $Z_E(1/2)>e^{3\beta M}$ contribute at most $Z_N(z_+)^2 e^{-3\beta M}=o(1)$ in absolute weight by (4). The fair collision probability on $E$ is $2^{-|E|}Z_E(1/2)$ by taking the difference of the two binary words.

After these exclusions (3) leaves total weight at least $\tfrac12 e^{(\beta-3\gamma)M}$. There are $O(M)$ candidate integer weights. At one of them the sum is at least $e^{(\beta-4\gamma)M}$ for all sufficiently small $a$. Each support at that weight contributes at most $e^{130\gamma M} z_+^k$. The number of distinct supports is therefore at least

~~~math
         (2/a)^k e^{(\beta-134\gamma)M}(1+\beta)^{-k}
                              \ge (2/a)^k e^{-234\gamma M}.
~~~

Since $234\gamma M$ and $3\beta M$ are both at most $\delta^2 k$, this proves (2) with all three restrictions.

## How this applies without a degree comparison

If uniform ordinary exponential growth fails, take the [fixed-unit examples at every sufficiently large bit length](primitive-returns-beyond-an-exponential-weight-cutoff.md#one-coefficient-on-an-arbitrarily-slowly-growing-interval). They have $a\to0$, $\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2$, and $H/a\to1$ for the units used to construct them. All signed returns on the full width lift exactly. The degree comparison in the theorem was used only to obtain the unit, mask comparison and lower bound $H\ge4a/5$, so the proof applies to these examples. We may impose $N\le f(n)$ for any fixed integer function $f(n)\to\infty$ with $f(n)\le n$. Indeed for a fixed unit the embedding count gives

~~~math
             \ln Z_j(z_+)\ge j(\ln(1+2z_+)-H)-d\ln(6j).
~~~

Take the length threshold large enough to have $H\le(1+\gamma/4)a$, then take $j$ sufficiently large in terms of that unit and $\delta$, using $a\ge H/2$ and small $H$. This gives $N\le j$, so increasing the bit-length threshold further suffices.

If these units satisfy the [fourth-moment hypothesis](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md), then $\ln Z_N(z_0)=o(M)$ by the uniform upper bound there at $\lambda=a/H$. The same conclusion holds under its [arithmetic sufficient condition](the-fourth-moment-from-products-of-conjugates.md). Hence only the small critical value test applies eventually for each fixed $\delta$. By decreasing $\delta$ sufficiently slowly in this case, we obtain $k\sim aN$, at least $(2/a)^k e^{-o(k)}$ supports, at most $e^{o(k)}$ returning signings per support and fair collision probability $2^{-k}e^{o(k)}$, with all the indicated subsums still having weight tending to infinity.

The missing estimate is an upper bound excluding these supports in the small critical value case, together with one excluding (1) when the critical value is large. The number of vanishing subsums in (2) can still exceed two, so that conclusion alone does not give primitivity.
