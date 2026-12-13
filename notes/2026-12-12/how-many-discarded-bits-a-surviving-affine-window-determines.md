# How far two binary windows can disagree along a surviving affine path

Let $`A_j=S_j(x)`$ consist of the ordinary binary subset sums of $`1,x,\ldots,x^{j-1}`$, with $`A_0=\{0\}`$ and $`Y_j=|A_j|`$. At width $`n`$, view a word from its highest site down. Prescribe $`n`$ outgoing bits $`d_1,\ldots,d_n`$. On the actual vertex set $`A_n`$, step $`t`$ has the two possible arrows
```math
                   v\longmapsto xv+b-d_t x^n,\qquad b\in\{0,1\},
```
keeping just arrows whose ends stay in $`A_n`$. These are the ordinary shift-and-append maps with a prescribed bit removed from the top. A start is in $`E_k(d)`$ if some choice of the first $`k`$ incoming bits keeps the path inside. It is in $`U_k(d)`$ if every choice does. Write $`c_j=\sum_{t=1}^j d_t x^{n-t}`$, including $`c_0=0`$. In any field, shifting an actual word shows
```math
                 c_k+A_{n-k}\ \subseteq U_k(d)\ \subseteq E_k(d).
```

## Recovering the discarded prefix at one fixed source

Fix an algebraic unit $`\beta`$ with $`0<H=\log M(\beta)<\log2`$ and a conjugate $`\gamma=re^{i\theta}`$ with $`r>1`$. At every sufficiently large degree-one prime reduction $`x`$, take $`n=\lfloor\log_2p\rfloor`$. There is one outgoing schedule and integers $`0\le T_k\le k`$ at all widths such that
```math
 \frac1{n+1}\sum_{k=0}^n r^{T_k/2}\le 1+\frac{2r^{3/2}}{(r-1)^2}.
 \tag{1}
```
For every $`a\in E_k(d)`$, **every** ordinary binary representation of $`a`$ agrees with the first $`k-T_k`$ discarded bits. In particular
```math
 E_k(d)\subseteq c_{k-T_k}+A_{n-k+T_k},\qquad
 Y_{n-k}\le |U_k(d)|\le|E_k(d)|\le Y_{n-k+T_k}.
 \tag{2}
```
This places the ambiguity in the last $`O_r(\log n)`$ discarded sites simultaneously throughout the schedule. At most a fraction $`(1+2r^{3/2}/(r-1)^2)r^{-s/2}`$ of the widths have $`T_k>s`$. The inclusions hold in the native field at every width. The finite choice of schedule can be made among $`O(n^3)`$ words independent of the field, as detailed below.

For the prime transfer, $`A_n`$ reduces injectively by the integral norm bound. If $`a,a'\in A_n`$ are native endpoints, every nonzero value $`a'-\beta a-b+d_t\beta^n`$ has absolute norm at most $`(2n+2)^{[{\mathbb Q}(\beta):{\mathbb Q}]}e^{nH}`$. This is below $`p`$ eventually, so every internal edge lifts exactly. The lifting uses a single step at a time and keeps all labelled paths and all representations.

To choose the schedule, take a phase $`\phi`$ and put $`g_j=r^j\cos(j\theta-\phi)`$, $`d_t=1`$ if $`g_{n-t}>0`$ and $`d_t=0`$ otherwise. Ignore the finitely many phases giving equality. Suppose some path survives $`k`$ steps from $`a`$. Its last vertex is $`\beta^k(a-c_k)+u`$ with $`u\in A_k`$. Hence at the chosen embedding
```math
 |\sigma(a-c_k)|\le r^{-k}(R_n+R_k),\qquad R_j=(r^j-1)/(r-1).
```
If $`a=\sum_{j<n}\epsilon_j\beta^j`$ is any representation, extremality for the linear functional $`z\mapsto\Re(e^{-i\phi}z)`$ bounds its projection loss on the top $`k`$ sites:
```math
 \sum_{\substack{n-k\le j\lt n\\ \epsilon_j\ne d_{n-j}}}|g_j|
  = \Re(e^{-i\phi}\sigma(c_k-a))+\sum_{j\lt n-k}\epsilon_j g_j
  \le r^{-k}(R_n+R_k)+R_{n-k}
  \le C r^{n-k},\qquad C=\frac2{r-1}.
```
Consequently a mismatch at $`j=n-k+i`$ requires $`|\cos(j\theta-\phi)|\le C r^{-i}`$. Let $`T_k`$ be one plus the largest potentially mismatching offset $`0\le i<k`$, or zero if there is none. This proves (2).

For $`\phi`$ uniform modulo $`2\pi`$, the probability of $`|\cos(j\theta-\phi)|\le t`$ is at most $`t`$ for $`t\ge0`$, by convexity of arcsine on $`[0,1]`$. A union bound gives, for all integers $`s\ge1`$,
```math
 \Pr(T_k\ge s)\le \frac{C}{1-1/r}r^{1-s}.
```
Summing the tails with weights $`(\sqrt r-1)r^{(s-1)/2}`$ gives $`\mathbb E_\phi r^{T_k/2}\le1+2r^{3/2}/(r-1)^2`$. Average over $`k`$ and choose a generic phase achieving (1).

If $`\gamma=r>1`$ is real, one can take $`d_t=0`$ throughout by projecting along the negative real axis. The same estimate gives $`T_k\le\max(0,1+\lfloor\log_r C\rfloor)`$ at every width. Directly, any surviving nonzero start obeys $`r^k\sigma(a)\le R_n`$, and a one at site $`j`$ gives $`\sigma(a)\ge r^j`$. Thus the estimate for the zero schedule improves to the same bound with $`C=1/(r-1)`$. Every nonzero start eventually exits even when the incoming choices are made adaptively. At a small fixed Salem number, dividing (2) by $`Y_n`$ and using the ordinary Salem subset-sum counts gives, uniformly in $`0\le k\le n`$, for the fractions of starts surviving all choices and those surviving some choice,
```math
 \frac{|U_k|}{Y_n}\asymp_\beta\frac{|E_k|}{Y_n}
 \asymp_\beta r^{-k}\left(\frac{1+n-k}{1+n}\right)^{[{\mathbb Q}(\beta):{\mathbb Q}]-2}.
```
Here the known Salem count is used for $`1<r<\sqrt2`$. [Ordinary Salem subset-sum theorem](../../solved-conjectures/research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md)

## A finite list of schedules and a counting consequence

The signs of $`\cos(j\theta-\phi)`$ are constant on cells of the two angular parameters cut by $`\phi=j\theta+\pi/2\bmod\pi`$, $`0\le j<n`$. As $`\theta/\pi`$ varies in $`(0,1)`$, crossings can occur only at rationals of denominator at most $`n-1`$. Every adjacent pair of such fractions (including 0 and 1) has a mediant with denominator at most $`2n`$. The ordering of the critical phases modulo $`2\pi`$ stays the same within a gap, up to cyclic translation. Signs are constant on each cell. A word occurring at a crossing slope with generic phase also occurs on a neighboring open cell. Reflection or adding $`\pi`$ to the slope covers the rest of the angular circle (equivalently use gaps throughout $`[0,2]`$). It suffices to try rational slopes of denominator at most $`2n`$ in units of $`\pi`$ and one phase per open cell on the phase circle, at most $`2n`$ per slope. These $`O(n^3)`$ candidates include the required schedule; its error bound uses the original embedding and chosen phase.

A direct bound at any finite mark uses several schedules at once. For a chosen $`k,s`$, suppose $`D`$ outgoing words have pairwise distinct prefixes of length $`k-s`$, and for each such word, every ordinary representation of a start surviving $`k`$ steps has that prefix. Then
```math
                         Y_n\ge D Y_{n-k}.
```
Indeed each schedule supplies a translate $`c_k+A_{n-k}`$ of starts surviving every continuation, and the translates are pairwise disjoint by the representation condition. This is a finite way to certify growth using the overlap of consecutive windows. How large a uniform exponential growth rate can be extracted for high-order prime marks is open.

## An obstruction to prescribing zero in every signature

Let $`\beta`$ be the reciprocal of the plastic number, so $`\beta^3+\beta^2=1`$. The real conjugate lies in $`(0,1)`$ and the two nonreal conjugates expand. With the all-zero discard schedule, the three incoming bits $`100`$ give the cycle
```math
                 1\ \longmapsto\ \beta+1\ \longmapsto
                 \ \beta^2+\beta\ \longmapsto\ 1
```
inside $`A_n`$ for every $`n\ge3`$. Replacing a highest bit $`\beta^j`$ in a representation of 1 by $`\beta^{j+2}+\beta^{j+3}`$ never repeats an occupied site. Iteration produces representations whose highest site is $`3t`$ for every $`t\ge0`$. Thus at $`n=3t+1\ge4`$, vertex 1 survives $`k=n`$ steps and has a representation whose first bit disagrees with the schedule. The required ambiguity is then $`n`$. The relation, cycle and representations persist under prime reduction. [Exact finite checks](verify_sliding_prefix_recovery.py)

## How often all prefixes collide with the opposite leading bit

There is a growth inequality with no algebraic or order hypothesis. Fix an integer $`1\le k\le N`$ and $`0<\eta\le1`$. Let $`z>1`$ solve $`z^{k-1}(z-1)=\eta`$. Call $`k\le n\le N`$ a growth index if $`Y_n\ge Y_{n-1}+\eta Y_{n-k}`$. Their number $`G`$ satisfies
```math
                     G\ \le\ k-1+\frac{\log Y_N}{\log z}.
```
Indeed list them as $`n_1<\cdots<n_G`$ and put $`n_0=0`$. For $`j\ge k`$ one has $`n_j-k\ge n_{j-k}`$. Monotonicity gives $`Y_{n_j}\ge Y_{n_{j-1}}+\eta Y_{n_{j-k}}`$. For $`0\le j<k`$ the trivial lower bound is at least $`z^{j-k+1}`$. Induction gives this bound for every $`j`$ and proves the estimate.

At every other index $`k\le n\le N`$, **every** prescribed length-$`k`$ leading prefix has more than $`(1-\eta)Y_{n-k}`$ distinct endpoints which also admit a word with the opposite leading bit. Indeed the prefix occupies a translate of $`A_{n-k}`$. The opposite leading bit occupies a translate of $`A_{n-1}`$, whose complement in $`A_n`$ has size $`Y_n-Y_{n-1}`$. This counts distinct endpoints and applies simultaneously to all $`2^k`$ choices.

For example, let $`h=\log Y_N/N\to0`$, fix $`0<a<1`$, $`0<t<1-a`$, take $`\eta=h^a`$ and $`k\sim t\log(1/h)/h`$ with $`k=o(N)`$. Then $`\log z\sim(1-a)h/t`$, by inserting $`(1\pm\epsilon)(1-a)h/t`$ for $`\log z`$ in its increasing defining equation. A fraction at least $`1-t/(1-a)-o(1)`$ of the original widths has the simultaneous conclusion with a fraction greater than $`1-h^a`$ of each prefix's own endpoints. The extra logarithmic factor in the prefix length comes from iterating the growth inequality.

## The exact highest-site discrepancy for a real Pisot or Salem source

For any two distinct nonzero equal binary representations at a positive real $`1<r<2`$, write $`J\ge j`$ for their highest occupied indices. Positivity gives $`r^J\le(r^{j+1}-1)/(r-1)`$, so
```math
 J-j\le L,\qquad L=\left\lceil \log_r\frac1{r-1}\right\rceil.
```
If $`r`$ is Pisot or Salem, this maximum $`L`$ is attained. To see this, its ordinary support has exponential rate $`\log r`$. The real subset sums have consecutive gaps at most one by induction, since the next power $`r^m`$ is at most one plus the sum of the preceding powers. Their diameter gives the lower rate. The embedding box and integral norm packing give at most $`r^n(1+n)^{O_r(1)}`$ native sums since $`r`$ is the only conjugate outside the unit circle.

If no two words reached discrepancy $`L`$, then $`A_{n-L}`$ and $`r^{n-1}+A_{n-1}`$ would be disjoint for every $`n\ge L`$: a meeting gives highest-site difference at least $`L`$, since a sum with leading one is positive. Thus $`Y_n\ge Y_{n-1}+Y_{n-L}`$ at all such widths. The growth inequality would force rate at least $`\log z`$ with $`z^{L-1}(z-1)=1`$. But $`r^{L-1}(r-1)<1`$, so $`z>r`$. This contradiction gives a matching pair. Multiplying it by successive powers of $`r`$ yields a meeting of those two sets at every sufficiently large width. At the supplied prime width, exact edge and word lifting transfer the equality to every sufficiently large degree-one reduction.

This also makes the best constant delay in the real all-zero sliding-window problem **exactly** $`L`$, already at depth $`k=L`$. Indeed the shorter member of such a matching pair is a start in $`U_L`$, and the longer has nonzero first bit. Conversely the strict inequality $`r^{k+j}\le R_n<r^n/(r-1)`$ for the occupied sites of a surviving start pins every top bit before the last $`L`$ discarded positions, even for $`E_k`$.

For Lehmer's degree-ten Salem number $`\lambda`$ the exact discrepancy is **11**, since $`\lambda^{10}(\lambda-1)<1<\lambda^{11}(\lambda-1)`$. At the plastic number $`r`$ it is four by $`r^4(r-1)=1`$; at the golden ratio it is one. For Pisot or Salem sources the same argument works for digits $`0,\ldots,b-1`$ and $`1<r<b`$, with maximum $`\max(0,\lceil\log_r((b-1)/(r-1))\rceil)`$. The positivity proof inserts $`b-1`$ in the numerator. If the resulting bound $`L`$ is missed, the $`b-1`$ translates $`i r^{n-1}+A_{n-L}`$, $`0\le i\le b-2`$, and the one translate $`(b-1)r^{n-1}+A_{n-1}`$ are disjoint. A meeting would equate a short word with a nonzero leading digit after subtracting the lesser top digit. This yields the contradicting recurrence with $`\eta=b-1`$; its induction proof works for all $`\eta>0`$. [Lehmer root bounds](the-paley-operator-on-differences-inside-an-ordinary-collision.md#a-quantitative-bound-at-a-fixed-algebraic-unit)

At Lehmer's number the first width attaining discrepancy eleven is 33. Up to cancellation of digits common to both words there is exactly one such relation at that width:
```math
 \lambda^{32}+\lambda^2+\lambda+1
    =\sum_{j=5}^9\lambda^j+\sum_{j=11}^{21}\lambda^j .
```
For the finite minimality check, let $`D\le32`$ be the highest site and put $`l=117628/100000`$, $`u=117629/100000`$. The defining polynomial has opposite signs at these rational endpoints, so $`l<\lambda<u`$. For $`11\le D\le32`$, direct rational calculation gives $`\sum_{j=0}^{D-11}u^j<l^D+l^{D-10}`$. This forces the ten sites directly below $`D`$ to vanish. The signed coefficients at $`0\le j\le D-11`$ are $`e_j-1`$, with $`e_j\in\{0,1,2\}`$. A necessary condition for the signed polynomial to vanish is
```math
 \sum_{j=0}^{D-11}e_j l^j\le \sum_{j=0}^{D-11}u^j-l^D.
```
The verifier enumerates these candidates with rational arithmetic, then divides each integral polynomial by the degree-ten minimal polynomial. The displayed relation is the unique zero remainder in this range. Its shifts at all larger prime widths give an explicit certificate for the optimal delay. [Finite verifier](verify_sliding_prefix_recovery.py)

The extremal relation also fixes all $`L-1`$ intervening bits. Put $`B=1/(r-1)`$. Since $`r^{L-1}<B\le r^L`$, one has $`B-r^{L-1}\le B(1-r^{-1})=1/r`$. The shorter word in the meeting above is less than $`Br^{n-L}`$. A second one in the longer word on any site at or above $`n-L`$ would already make its value at least $`(r^{L-1}+1)r^{n-L}`$, which exceeds that capacity. Therefore the longer word consists of its leading one and a word in $`A_{n-L}`$. Equivalently, for all large $`n`$,
```math
   r^{n-1}\in A_{n-L}-A_{n-L},\qquad
   r^{n-1}\notin A_{n-L-1}-A_{n-L-1}.
```
Thus the largest achievable consecutive run of zeros immediately below the leading coefficient of a monic signed multiple of the minimal polynomial is exactly $`L-1`$. In the binary words one can prescribe the $`L-1`$ intervening bits arbitrarily and keep all of them while flipping the first bit. Adding an arbitrary common suffix after shifting a fixed witness also gives at least $`Y_{n-n_0}`$ such distinct shared endpoints at every width $`n\ge n_0`$, where $`n_0`$ is any witness width. The relative proportion in each prescribed prefix is at least $`1/Y_{n_0-L}`$ by submultiplicativity. These statements transfer exactly to sufficiently large natural-width reductions.


## A literal coefficient gap from simultaneous prefix collisions

At any width with $`Y_n<Y_{n-1}+Y_{n-k}`$, there are integers $`1\le D\le Y_{k-1}`$ and $`|c_j|\le D`$ such that
```math
                D x^{n-1}+\sum_{j=0}^{n-k-1}c_j x^j=0.
```
In particular all $`k-1`$ coefficients directly below the highest are zero. At the natural prime width $`D<p`$, since $`Y_{k-1}\le 2^{k-1}<p`$. The relation is a field identity and the assertion works over characteristic zero as well.

To prove it, make a directed graph on the distinct binary sums $`s`$ on the $`k-1`$ sites from $`n-k`$ through $`n-2`$. For each $`s`$, some endpoint with leading one and these middle bits also has leading zero. Thus $`x^{n-1}+s+a=t+b`$ for another middle sum $`t`$ and $`a,b\in A_{n-k}`$. Use one such edge $`s\to t`$ at each vertex. Summing the identities on any directed cycle cancels all middle sums. A simple cycle has length between one and $`Y_{k-1}`$ and the difference of the lower words along it has height at most that length.

The leading coefficient can matter at a primitive prime-field mark. At $`p=137`$, $`x=47`$ has order 136. Its natural width is seven, with $`Y_7=91<62+32=Y_6+Y_5`$. Taking $`k=2`$ gives a two-state graph. The point $`x^6`$ is absent from $`A_5-A_5`$, while $`2x^6=2+2x+2x^2+2x^3+x^4`$ modulo $`137`$. So the smallest leading coefficient for this height-normalized, one-site gap is two. [Exact verifier](verify_sliding_prefix_recovery.py)
