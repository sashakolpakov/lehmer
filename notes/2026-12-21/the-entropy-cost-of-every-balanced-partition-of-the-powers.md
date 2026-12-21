# The entropy cost of every balanced partition of the powers

## What a total sum leaves unknown

For a prime $p$, put $n=\lceil\log_2 p\rceil$ and $I=[0,n)\cap\mathbb Z$. Use independent fair binary digits $B_i$ and write

~~~math
       X_A=\sum_{i\in A} B_i x^i,\qquad
       F_I(A)=\mathsf H(X_A\mid X_I)
          =\mathsf H(X_A)+\mathsf H(X_{I\setminus A})-\mathsf H(X_I).
~~~

All entropies are in nats. The identity follows from independence and the fact that knowing either partial sum and the total determines the other part. The mask $A$ can be chosen after seeing $p,x$.

Take a nontorsion algebraic unit $\alpha$ of degree $d$ and sufficiently small positive log Mahler measure $H$. Assume **every positive power of $\alpha$ generates its field**. This includes every minimizer of positive log measure through a degree cutoff when ties are broken by least degree, by the [class product argument](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#how-a-vanishing-infimum-produces-alternation). Take $x$ to be any reduction of $\alpha$ in $\mathbb F_p$. For $n\ge d^2$ all the following results hold also for sums at $\alpha$ itself. The smallness threshold on $H$ is absolute.

**Theorem.** The least conditional entropy over all nonempty proper masks satisfies

~~~math
      \boxed{\displaystyle
          \min_{\varnothing\ne A\subsetneq I} F_I(A)
                           =\ln2-(1+o(1))H}                           \tag{1}
~~~

as $H\to0$, uniformly in $n\ge d^2$. The endpoint singleton attains this to first order.

For two large parts the cost increases. Write $h_j$ for the entropy of the first $j$ digits summed at $\alpha$, $h_0=0$, $b=\lim_j h_j/j$ and $Q(j)=h_j-jb$. For any integer $l\ge d^2$ put

~~~math
     G=\left\lceil d^5(\ln l)^2\right\rceil,\qquad
     M=\lceil4\ln\ln l\rceil,\qquad N(l)=lG^M.
~~~

Then simultaneously for every $n$ and every mask with $\min(|A|,n-|A|)\ge N(l)$,

~~~math
        \boxed{\displaystyle
             F_I(A)\ge Q(l)-O(d/\ln l)
                        \gg d H^{-1/3}\ln(1/H).}                     \tag{2}
~~~

In particular $N(d^2)=d^{O(\ln\ln d)}$. There is no upper bound on the required bit length and no assumption on the number of runs of either color. For fixed $\alpha$ the limiting minimum as the smaller part tends to infinity is **exactly** $\sup_l Q(l)$, possibly infinite. Two consecutive intervals attain that limit.

The estimate gives a restriction on the [inverse-square benchmark](a-single-scale-and-the-first-loss-in-the-abel-comparison.md#the-threshold-for-an-inverse-square-in-the-log-degree). If $H(\ln d)^2\to0$ along degree records, **every** split as in (2) must satisfy

~~~math
         \frac{F_I(A)}{d(\ln d)^{2/3}\ln\ln d}\longrightarrow\infty .
~~~

Producing even one split at the denominator scale for each sufficiently large record would imply $H\gg(\ln d)^{-2}$. The proof below gives the lower bound and leaves that existence question open.

## Entropy facts and reduction

We work with the native sum at $\alpha$. The [degree bound of Dobrowolski](https://arxiv.org/pdf/1211.3110#page=2) and finiteness in bounded degree give $d\to\infty$ and $H\ge d^{-1/4}$ eventually as $H\to0$. For $n\ge d^2$, the log absolute norm of any nonzero signed difference at $\alpha$ on the first $n$ sites is at most $d\ln n+nH<\ln p$. Thus no two distinct values merge, including on any subset by zero padding. In particular a reduction has order at least $n$ by applying the same norm argument to $\alpha^i-1$ for $0<i<n$. The prime ideal theorem in the fixed field gives such reductions at arbitrarily large bit lengths, as in the [fixed-field argument](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset).

For independent summands, entropy of the sum is increasing and submodular as a function of the set of sites. The increment from adding a new digit is its mutual information with the resulting sum. Adding other independent noise can only decrease this increment. Since consecutive intervals are translates in the exponents, $h_j-h_{j-1}$ decreases to $b$. In particular $Q$ is nonnegative and nondecreasing. Whenever a set of sites $S$ contains an interval of length $j$ we have

~~~math
                \mathsf H(X_S)\ge |S|b+Q(j).                         \tag{3}
~~~

Start with that interval and add all remaining sites outward, each at a new extreme. Inserting any omitted intervening sites before the new digit can only lower its increment, which for the resulting interval is at least $b$.

We use three bounds on $h_j$.

* Counting boxes of diameter below one in the embeddings gives $h_j\le jH+d\ln(5j)$, as in the [native packing bound](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime). Hence $b\le H$.
* The [truncated Gaussian bound (4)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) gives a nondecreasing function $\Phi(t)$ with $\Phi(t)/t\to1$ as $t\downarrow0$ such that $h_j\ge j\Phi(H)$. It bounds minus the log of the largest atom, which is at most Shannon entropy. The same statement holds for any positive power of the unit, with its own log measure. In particular $b=(1+o(1))H$.
* Uniformly in $j\ge1$, we have $Q(j)\ll d\ln(2j)$. Here is a direct carry argument. Given a total of length $m+j$, any two possible last $j$-digit sums after dividing by $\alpha^m$ differ by an algebraic integer. At a conjugate $z$ of modulus at most one the difference has modulus at most $j$. At $|z|>1$ use the earlier block to bound it by $1/(|z|-1)$ if $|z|-1\ge1/j$. Otherwise the last block gives at most $\mathrm e j$. By the integral norm any two distinct values differ by at least one at some embedding, so at most $(Cj)^d$ values occur given the total. It follows that $h_m+h_j-h_{m+j}\le d\ln(Cj)$. Let $m\to\infty$ with $j$ fixed.

For a partition $\mathcal P$ of a site set $S$, its cost is the entropy of all class sums given their total, equivalently the sum of class entropies minus the total entropy. Merging classes can only lower the cost. Restricting to fewer sites can only lower it as well, by conditioning on all omitted bits in the original experiment. The cost is unchanged by translating all exponents. When refining a partition by one binary split of one cell, its increase in cost is exactly the cost of that split on the cell alone.

## A sharp bound for a single change of color

Color the sites in $A$ red and the others blue. Suppose both colors occur. Put $F=F_I(A)$ and $\delta=H^{1/4}$. We prove

~~~math
                 F\ge \ln2-(1+4\delta)H .                            \tag{4}
~~~

Assume the contrary. Take $k=\lfloor(1-\delta)n\rfloor$. Give each of the first $k$ positions $i$ the string of colors at $i,i+1,\ldots,i+n-k$. Let $R$ be the number of different strings. We can refine the sites into the $R$ classes by $R-1$ binary splits. At each stage choose a class with two different strings and split it by a coordinate on which they differ. The cost of this one split is at most $F$, by translating the current class and restricting the original coloring. Thus the sum of the class entropies is at most $h_k+(R-1)F$.

Each class has entropy at least $\ln2$. A class with two or more sites has entropy at least $2\ln2$ because any two powers are linearly independent over $\mathbb Q$ under the power-field hypothesis and $d>1$. Let $R_2$ be the number of such classes. We get

~~~math
       R(\ln2-F)+R_2\ln2\le h_k-F
             \le kH+d\ln(5k)=(1+o(\delta))kH .                       \tag{5}
~~~

The error estimate follows from $n\ge d^2$ and $H\ge d^{-1/4}$. Hence $R\le(1-2\delta)k$ and $R_2=O(kH)$. The nonsingleton classes contain at least $2\delta k$ sites between them. One such class therefore contains two positions at distance

~~~math
                         t=O(nH/\delta)=o(\delta n).
~~~

Indeed the consecutive gaps within each class sum to at most $k$, and their total number is $k-R$.

The equal strings exhibit an interval of length at least $\delta n$ with period $t$. Let $q\le t$ be its smallest positive period. Set $m=\lfloor\delta n/3\rfloor$, so $q=o(m)$. On the initial $m$ sites of this interval the strings of length $q$ distinguish precisely the residue classes modulo $q$. They are cyclic shifts of a period word with no shorter period under cyclic rotation. All strings fit within the interval.

If $q\ge2$, refine again to these $q$ classes, now at cost at most $(q-1)F$. The sites of each class are consecutive powers of $\alpha^q$ up to scaling. Their step has log measure $qH$ since this power preserves degree. Summing the entropy lower bounds gives

~~~math
                 m\Phi(qH)\le h_m+(q-1)F
                                  \le(1+o(1))mH+q\ln2 .              \tag{6}
~~~

Here $d\ln(5m)=o(\delta mH)$ by the same degree bound. As $q/m\to0$, (6) first forces $qH\to0$ by monotonicity and positivity of $\Phi$. Dividing by $mqH$ then gives $1-o(1)\le(1+o(1))/q+O(1/(mH))$, impossible for $q\ge2$.

Thus we have a monochromatic run of length at least $m$. Extend it maximally and take an adjacent different color together with the nearest $m$ sites of the run. Restriction and decreasing increments give

~~~math
       F\ge \ln2+h_m-h_{m+1}\ge \ln2-h_m/m
                               \ge\ln2-(1+o(\delta))H,
~~~

contradicting the assumed failure of (4). The cost of the first site alone is $\ln2-(h_n-h_{n-1})\le\ln2-b$. This proves (1).

## Separated color changes contribute additively

Put $W=d^2$ and let $r$ be the number of adjacent changes of color. Then

~~~math
                          r\ll W F_I(A).                             \tag{7}
~~~

Choose a length $W$ window containing both sites of each change. Greedily keep windows whose starts differ by at least $4W$, deleting all conflicting windows after each choice. Each choice accounts for at most $9W$ different changes, so we keep at least $r/(9W)$ windows.

We claim the vector of red sums in the retained windows can be recovered from their combined red sum. Indeed suppose two different vectors agree after summation. Divide their difference by the power at the start of the first window with unequal contributions. The difference in that window is a nonzero algebraic integer $P(\alpha)$ given by a signed word of length $W$. The remaining terms have exponents at least $4W$. At any contracting conjugate $z$ with $|z|=e^{-t}$, $t>0$, we therefore have

~~~math
     |P(z)|\le\min\left(W,\frac{e^{-4Wt}}{1-e^{-t}}\right)
                         \le \mathrm e^2 W e^{-2Wt}.
~~~

Use the first bound for $Wt\le1$ and $1/(1-e^{-t})\le1+1/t$ otherwise. At every other conjugate the bound is $W|z|^W$. The sum of the contracting log distances is $H$ by the unit norm. Hence the absolute norm is at most $(\mathrm e^2 W)^d e^{-WH}<1$ for sufficiently large $d$, a contradiction.

In $F_I(A)$ condition additionally on the bits outside the retained windows and on the total inside each window. The full total is then known. The conditional entropy of the red sum becomes that of the vector of window red sums by the claim. The individual costs add, by independence between windows. Each is bounded below by (4) at width $W$, proving (7).

## Two long runs at a choice of scales

Take both cardinalities at least $N(l)$. If $F=F_I(A)\ge Q(l)$ there is nothing to prove in the first inequality of (2). Otherwise (7) and $Q(l)\ll d\ln(2l)$ bound the number of runs by $O(d^3\ln(2l))<G-2$. In particular each color has a run of length at least $lG^{M-1}$.

Let $m_i=lG^i$ for $0\le i\le M$. For each $i<M$, ignore the runs shorter than $m_i$ and choose consecutive runs of opposite colors in the remaining list. Take the last $m_i$ sites of the first, the first $m_i$ sites of the second, and everything between. The entire interval has length $j\le Gm_i=m_{i+1}$. Both colors contain a run of length $m_i$ inside it. Apply (3) twice, subtract $h_j$, and use restriction to obtain

~~~math
                F\ge 2Q(m_i)-Q(j)\ge 2Q(m_i)-Q(m_{i+1}).
~~~

Iterating yields

~~~math
         Q(m_M)\ge 2^M(Q(l)-F)+F .
~~~

Since $\ln m_M\ll(\ln l)\ln\ln l$ and $2^M\ge(\ln l)^{4\ln2}$, the error $2^{-M}Q(m_M)$ is $O(d/\ln l)$. This gives the first inequality in (2).

For the second use the [degree-uniform fourth root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) at

~~~math
             j=\lfloor c d H^{-4/3}\ln(1/H)\rfloor ,
~~~

where $c>0$ is a sufficiently small absolute constant. Here $j\le d^2$ eventually. That bound gives $h_j\gg d(j/d)^{1/4}(\ln(j/d))^{3/4}$, since entropy dominates minus the log of the largest atom. For the chosen $c$ this is at least $2jH$. Consequently $Q(l)\ge Q(j)\ge jH\gg dH^{-1/3}\ln(1/H)$ as claimed.

Finally keep $\alpha$ fixed and let the smaller part tend to infinity. For each fixed $l$, (2) eventually applies. Letting $l\to\infty$ gives the lower limit $\sup_l Q(l)$ as a lower bound. Two contiguous parts of lengths $j,k$ have cost $Q(j)+Q(k)-Q(j+k)$, at most $\min(Q(j),Q(k))$. This proves the claimed limiting minimum, including when the limit is infinite.

## Which positions can be separated on taking radicals

Let $\gamma$ satisfy the hypotheses on $\alpha$ above, of degree $d$ and log measure $H$. Take $m\ge1$ and $\xi^m=\gamma$ with $X^m-\gamma$ irreducible over $\mathbb Q(\gamma)$. Use $x$ reducing $\xi$ at a prime of bit length $n\ge md^2$. For $0\le r<m$ let $I_r$ consist of the indices $j\ge0$ with $r+mj<n$, and let $A_r$ consist of those with $r+mj\in A$. Then

~~~math
                F_I(A)=\sum_{r=0}^{m-1} F_{I_r}^{(\gamma)}(A_r) .
~~~

Here the superscript denotes the native sum in the powers of $\gamma$. For the reduction to preserve every sum it suffices that $md\ln n+nH<\ln p$, since the degree of $\xi$ is $md$ and its log measure is $H$. Assume this inequality when using the finite field. For the algebraic identity, $1,\xi,\ldots,\xi^{m-1}$ are linearly independent over $\mathbb Q(\gamma)$. Thus the total is in bijection with the list of totals on the residue classes, and likewise for the partial sum. The classes use disjoint bits.

Consequently if $k$ residue classes are split by $A$ and $j$ of them have both parts of size at least $N(l)$, then

~~~math
 F_I(A)\ \ge\ (k-j)(\ln2-(1+o(1))H)
                        +j\big(Q(l)-O(d/\ln l)\big).
~~~

In particular the total determines a partial sum exactly if and only if the mask is a union of residue classes. A cost bounded by $C$ allows at most $(1+o(1))C/\ln2$ split classes as $H\to0$. This identifies all the zero-cost masks and bounds the number of exceptions for the [radical construction](a-single-scale-and-the-first-loss-in-the-abel-comparison.md#building-the-two-intervals-with-one-multiplier) when the base is a degree record or a power of one of sufficiently small log measure.
