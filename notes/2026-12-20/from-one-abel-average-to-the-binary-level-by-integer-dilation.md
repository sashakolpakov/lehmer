# From one Abel average to the binary level by integer dilation

Let $A$ be the set of subset sums of a list of $n$ elements modulo an $n$-bit prime $p$. Let $A_I$ use just the positions in $I$, with $A_{[n]}=A$. Throughout $bA$ denotes repeated addition with $`0A=\{0\}`$, whereas $`k\cdot Y=\{ky:y\in Y\}`$ denotes scalar multiplication. Write

~~~math
       F_I(b,j)=\min_{\varnothing\ne Y\subseteq bA}
                          \ln\frac{|Y+jA_I|}{|Y|}
                           \qquad(b\ge0,\ j\ge1).
~~~

The initial domain always uses **all** positions.

## A finite comparison between different radii

For every integer $k\ge1$ prime to $p$,

~~~math
       \boxed{\displaystyle
             F_I(b,j)\ge F_I(k(b+1)-1,kj).}                           \tag{1}
~~~

Thus a lower bound tested at a large cap can control even the first binary step. This comparison also holds on any abelian group on which multiplication by $k$ is an automorphism.

To prove it take $Y$ attaining $F_I(b,j)$ and put $Z=k\cdot Y$, $B=k\cdot(jA_I)$ and $\kappa=\exp F_I(b,j)$. We have $|Z+B|=\kappa |Z|$ and $|Z'+B|\ge\kappa |Z'|$ for all $Z'\subseteq Z$ by invertibility. Thus for any finite set $S$,

~~~math
                        |Z+S+B|\le\kappa |Z+S|.
~~~

Indeed add the translates $Z+s$ one at a time. If the already covered part of a new translate is $Z'+s$, its expansion by $B$ is already covered after expansion. The increase in the expanded union is at most $\kappa(|Z|-|Z'|)$. This is the minimal-growth-set argument of Petridis.

Take $S=(k-1)A_I$. The digits $ku+v$ with $0\le u\le j$, $0\le v\le k-1$ run through $0,\ldots,k(j+1)-1$. Hence $S+B=S+kjA_I$. Meanwhile $Z+S\subseteq(k(b+1)-1)A$. Testing on $Z+S$ proves (1). No independence of the representations is required.

## All starting sets and all earlier caps

Now take the list $x_i=x^i$, $0\le i<n$, with the order of $x$ at least $n$. Suppose that $m\to\infty$, $L=\ln m=o(n)$, $D=\ln p/L$ and

~~~math
    \frac1D\sum_{l\ge1}\frac lm e^{-l/m}
                      \ln\frac{|(l+1)A|}{|lA|}\to 1 .                \tag{2}
~~~

Then for every fixed $C>0$, uniformly for $0\le b<b+j\le Cm$ and **all** choices of $I$ omitting at most $CD$ positions,

~~~math
         \boxed{\displaystyle
               F_I(b,j)\ge(1-o(1))D\ln\frac{b+j+1}{b+1}.}            \tag{3}
~~~

For example at $b=j=1$, every nonempty $Y\subseteq A$ satisfies

~~~math
                |Y+A_I|\ge (3/2)^{(1-o(1))D}|Y| .
~~~

Taking $Y=A_{I^c}$ gives $|A|\ge (3/2)^{(1-o(1))D}|A_{I^c}|$. Taking $b=0$ gives $|jA_I|\ge(j+1)^{(1-o(1))D}$.

The same proof works for any $o(D/\sigma)$ omitted positions with $\sigma$ as in the [full-width profile](shift-invariance-of-the-directional-profile-at-full-width.md#the-projection-and-the-parameter), as detailed below.

## Proof of the transfer

Write $\rho_I(X)$ for the minimum over nonempty $W\subseteq X$ of the outgoing edge count in directions $I$ divided by $|W|$. At caps $l$ comparable to $m$ the [single flow bound (9)](a-single-flow-for-every-choice-of-omitted-powers.md#consequence-for-cuts) gives

~~~math
              \rho_I(lA)\ge(1-o(1))D/l                               \tag{4}
~~~

uniformly in the allowed omissions and on each compact interval of $l/m$ in $(0,\infty)$.

Here are details to keep the same $\sigma$ when varying the cap. Use the lattice and Lewis coordinates at $m$ throughout. Their largest weight is $O(\sigma)$ by the [projection estimate (5)](shift-invariance-of-the-directional-profile-at-full-width.md#the-projection-and-the-parameter), so the total omitted weight is $o(D)$. The [thickened projection proof (8)–(9)](long-gaps-from-lifts-in-lewis-coordinates.md#multiplicity-in-a-thickened-projection) works with $l$ in place of $m$ in that same metric. Indeed in (8) bound the numerator using the largest $l/m$ in the compact interval and the denominator using the smallest. The resulting fixed multiples of $m$ give the same $o(D)$ log loss. The cell comparison in (9) then uses $l$ for the starting side length, with the unit cell still contributing one. Equations (5)–(8) of the single flow proof now use Gaussian scale $\epsilon l/8$ and error $O(\sqrt d/(\epsilon l))$, uniformly for those $l$. The required original count ratios at $m$ follow from the [interval converse](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime) under (2). This proves (4).

The [edge comparison (1)](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#a-finite-comparison-with-a-shift-of-one) applied with the retained list and domain $lA$ gives

~~~math
      F_I(l,1)\ge \rho_I(lA+A_I)\ge\rho_I((l+1)A).
~~~

Suppose first that $j\le b+1$. Set $k=\lceil m/(b+1)\rceil$. It is prime to $p$ eventually, since $1\le k\le m<p$. Every cap after dilation, with one added, lies between $m$ and $2(m+b+1)$. Apply (1) and successively expand by one copy of $A_I$, using (4). This gives

~~~math
 \begin{aligned}
  F_I(b,j)
       &\ge \sum_{s=0}^{kj-1} F_I(k(b+1)-1+s,1)
       \\ &\ge (1-o(1))D\sum_{s=0}^{kj-1}\frac1{k(b+1)+s}
       \\ &\ge (1-o(1))D\ln\frac{b+j+1}{b+1}.
 \end{aligned}
~~~

The last bound uses the left sum for the integral of a decreasing function. In particular there is no fixed additive error per step when $j$ is small.

For $j>b+1$ start with $b'=b$ and repeatedly take as many of the remaining steps as possible subject to taking at most $b'+1$, updating $b'$ by the number taken. Each intermediate set is contained in $b'A$ at its starting cap. Apply the previous bound on every piece. The logarithms telescope and the relative error is uniform, proving (3).

## An interval of sharp estimates reaching below every fixed power

There is an input-dependent number $b_0=m^{o(1)}$ such that uniformly for $b_0\le b<b+j\le Cm$ and the same omissions,

~~~math
  \boxed{\displaystyle
      F_I(b,j)\ \sim\ \ln\frac{|bA+jA_I|}{|bA|}
             \ \sim\ \ln\frac{|(b+j)A|}{|bA|}
             \ \sim\ D\ln\frac{b+j+1}{b+1}.}                         \tag{5}
~~~

In particular this includes the individual step $j=1$ and every fixed positive power $b=\lfloor m^\alpha\rfloor$ with $\alpha\le1$ when the interval is taken large enough.

To see this take the greatest-rank minimizing lattice $M$ at $t=L-10\ln L$ for the cost $`\ln\det M+t(n-\mathop{\mathrm{rank}}M)`$ in the kernel of the list. Write $`d=n-\mathop{\mathrm{rank}}M`$. We have $d\sim D$ by the [Abel upper bound at this threshold](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio), so $0\le\ln\det M\le\ln p-td=o(n)$. Put

~~~math
       R=1+\frac{\ln\det M+\tfrac12\ln\binom nd}{d}=o(L),
       \qquad b_0=\left\lceil\exp\sqrt{RL}\right\rceil .
~~~

Indeed $\ln\binom nd=O(d\ln L)$. For every $a\ge1$ the [unit-cell projection bound (5)–(6)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling) gives

~~~math
               \ln|aA|\le d\ln(a+1)+d(R-1).
~~~

The cell union has projected volume at most $(a+1)^d\binom nd^{1/2}$ and fiber volume at most $\det M$. This bound uses the same $M$ throughout. Insert $a=\lfloor b/2\rfloor$ in the [individual deletion estimate (1)](an-individual-upper-bound-by-deleting-one-bit-vector.md#a-bound-from-any-earlier-count). For all sufficiently large $b$ it gives

~~~math
       \ln\frac{|(b+1)A|}{|bA|}
          \le\frac{d}{b+1}\left(1+O\left(\frac R{\ln b}\right)\right).
~~~

Here the coefficient in the denominator of that estimate is $b\ln b+O(b)$ by Stirling's formula. Thus the upper bound is $(1+o(1))D/(b+1)$ whenever $R=o(\ln b)$, in particular throughout $b\ge b_0$. Summing over the steps gives the upper bound in (5), with uniform relative error by comparison with the integral. The other two expressions lie between this bound and (3).

## Size of the remaining loss

At the binary level the lower bound on $\ln|A|$ from (3) is $(\ln2-o(1))D$, with $D=\ln p/\ln m$. Since $m$ grows, this alone gives no fixed positive lower bound after division by $n$. The sharp interval (5) can begin at a cap tending to infinity. Its proof does not allow replacing $b_0$ by a constant.
