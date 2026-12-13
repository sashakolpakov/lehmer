# One high binary digit and the number of ambiguous ordinary products

Write $A_k(x)$ for the distinct ordinary sums of subsets of $1,x,\ldots,x^{k-1}$. Fix a nontorsion algebraic unit $\beta$, set $H=\log M(\beta)$ and use natural logarithms. For $1\le m\le b\le N$, $1\le s\le N$, consider the product
```math
                       (\beta^{b+s}+f)d,
       \qquad f\in A_b(\beta),\quad d\in A_m(\beta)\setminus\{0\}.
```
Each factor is an ordinary binary endpoint. The high bit is fixed and the preceding $s$ sites in that factor are zero. For all $s$ larger than a source-dependent constant, the total number of ordered coincidences between **different** addresses $(f,d)$ is at most
```math
                  N^{O_\beta(1)}\exp\big((b+m-s)H\big).
```
The same estimate holds when the payload $d$ ranges instead over nonzero signed differences of two ordinary endpoints of width $m$.

In particular if $h(\beta)=\inf_k \log|A_k(\beta)|/k=H$, for **every** sequence $s/\log N\to\infty$ a fraction at least $1-\exp(-sH+O_\beta(\log N))$ of the addresses have a unique product. The mean number of other addresses at their product obeys the same exponential upper bound on the loss. For a general unit the corresponding bound on the mean number of other addresses is
```math
            \exp\big(-sH+(b+m)(H-h(\beta))+O_\beta(\log N)\big).
```
All conclusions transfer to every degree-one reducing prime with $(b+m+s)H+O_\beta(\log N)<\log p$; one fixed sufficiently large constant in this error suffices. The argument treats the whole multiplication table at once.

## Counting the off-diagonal equalities

Use $K=\mathbb Q(\beta)$ and write $u$ for its number of neutral embeddings, counting complex conjugates separately. Choose the usual centered word box for width $k$ with radii $C_\beta\max(1,|\beta_v|^k)$ at expanding and contracting places, and $C_\beta(1+k)$ at neutral places. Take the constants large enough for signed differences. Write $V_k$ for its product of radii counted with real dimensions, so $V_k\asymp_\beta e^{kH}(1+k)^u$. An ideal of norm $t$ has at most $O_K(1+V/t)$ points of any one coset in a translated box of product of radii $V$, by norm separation after scaling the radii. [Norm packing](sieving-divisors-of-ordinary-binary-words-in-two-independent-blocks.md#the-distribution-on-binary-words)

Put $T=\beta^{b+s}$. Consider $(T+f)d=(T+g)e$ with $d,e\ne0$. For $s$ larger than a fixed constant, at every expanding place $|T+f|\gg_\beta |\beta_v|^{b+s}$, so both tags are nonzero. A nontrivial equality has $e\ne d$. At each expanding place its difference $h=d-e$ satisfies
```math
           |h_v|=\frac{|e_v|\,|g_v-f_v|}{|T_v+f_v|}
                    \ll_\beta |\beta_v|^{m-s}.
```
At contracting places $h$ is bounded, and at neutral places its size is $O_\beta(1+m)$. All such $h$ belong to a centered box of volume parameter $W\ll_\beta e^{(m-s)H}(1+m)^u$. If this parameter is below one there are no nonzero integral points. Here and below the parameter is the product of radii with complex dimensions counted twice.

For fixed $h,e$, let $G$ be the ideal gcd of $(h),(e)$ in the maximal order, which is also the gcd of $(d),(e)$. The ideal $(e)/G$ divides $T+f$. Its norm is at most $|Ne|\le V_m\le V_b$. The number of choices for $f$ in that ideal coset is consequently
```math
                         \ll_\beta V_b\, NG/|Ne|,
```
and then $g$ is determined by the equality. This count uses the untranslated word-box radii for $f$, regardless of the size of $T$.

For any nonzero integral ideal $J$ one has
```math
           \sum_{0\ne e\in J\,\cap\,\text{word box of width }m}
                               NJ/|Ne|\ll_\beta N^{O_\beta(1)} .
```
For a nonzero integral $e$ in the box the log moduli of every embedding lie in $[-C_\beta N,C_\beta N]$ by its nonzero integral norm and the upper bounds at all the other embeddings. Divide these intervals into unit bins. In any occupied tuple of bins the product $V$ of the upper radii is comparable to $|Ne|$ and at least $NJ$. Thus packing gives $O_K(V/NJ)$ points, for a bounded contribution per tuple. There are polynomially many tuples. For fixed $h$ replace the exact gcd by a sum over its possible values $J\mid(h)$, with $e\in J$. The number of coincidences for this $h$ is therefore at most $V_b N^{O_\beta(1)}\tau((h))$.

The sum of $\tau((h))$ over all nonzero $h$ in its centered box is $O_\beta(W N^{O_\beta(1)})$. Indeed any ideal $J$ dividing such an $h$ has $NJ\le W$. The number of nonzero points in $J$ in the box is $O_K(W/NJ)$ in that range. Finally $\sum_{NJ\le W}(NJ)^{-1}\ll_K(1+\log(2W))^{[K:\mathbb Q]}$ for $W\ge1$: bound it by $e\zeta_K(1+1/\log(2W))$, and compare the Euler factors with the $[K:\mathbb Q]$-th power of the rational zeta function. Summing over $h$ proves the result.

The input count is at least $\frac12\exp((m+b)h(\beta))$, since $|A_m|\ge2$. Bounding the fraction of non-singleton addresses by the number of ordered coincidences divided by the address count gives the stated conclusions. A nonzero difference of two native products has absolute norm at most $\exp((b+m+s)H+O_\beta(\log N))$ by the polynomial word bounds. Under the stated prime-size condition it survives reduction, as do endpoints and nonzero products.

## A single ordinary-product energy test in the prime cycle

Fix **any** $0<\epsilon<1$, and at $n=\lfloor\log_2 p\rfloor$ put $s=\lceil\epsilon n\rceil$. Let $Z_n(x)$ denote the number of ordered coincidences between different addresses in the preceding ordinary map with $b=m=n$, divided by the number of addresses. Lehmer's conjecture is equivalent to the existence of $a>0$ such that at every sufficiently large prime and every mark of order above $p^{1/3}$,
```math
                    |A_n(x)|\ge e^{an}\quad\text{or}\quad Z_n(x)\ge1/n .
```
A fixed positive threshold in place of $1/n$ is also equivalent, as is any positive subexponential threshold. In fact one may count the fraction of addresses having at least one distinct address at the same product in place of the normalized number of ordered coincidences. Unlike an extremal fiber this statistic tests the ambiguity of a uniformly chosen pair of ordinary factors.

Under Lehmer the first alternative holds. Otherwise choose a fixed unit of sufficiently small $H$ with $H<a$ and $(2+\epsilon)H<\log2$. The characteristic-zero ordinary support estimate gives $h(\beta)/H\to1$ uniformly along such a near-one sequence; for example its lower bound is $`v\mathop{\mathrm{arctanh}}(v)-H`$ with $v=\sqrt{1-e^{-2H}}$. Take $2(H-h(\beta))<\epsilon H/2$. At arbitrarily large high-order reducing primes, the ordinary size obeys $\log |A_n|\le nH+O_\beta(\log n)$ and $Z_n\le e^{-\epsilon Hn/2+O_\beta(\log n)}$. This violates both alternatives. Thus it suffices to force a subexponential average frequency of product ambiguity among the remaining slow marks. For the statement with an address fraction the subexponential lower threshold should be at most one. [Ordinary all-prime criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap) · [Near-one support comparison](../2026-12-09/a-two-dilate-expansion-test-on-the-original-prime-cycle.md#what-a-sequence-of-small-units-forces-at-actual-primes) · [High-order reductions](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion)

One can omit the first alternative by allowing $n=\lfloor C\log p\rfloor$ for a single absolute $C>0$. The resulting test asks for $Z_n\ge1/n$ at every high-order mark. Under Lehmer take $C$ large enough that $|A_n|>p^{2/3}$; the pigeonhole principle then implies an average product multiplicity at least $|A_n|(|A_n|-1)/p$. At any fixed $C$ a sufficiently small fixed unit has $(2+\epsilon)CH<1$, so the same contrary estimate transfers. [Long-width ordinary support](../../solved-conjectures/research/lehmer-mahler-measure/one-binary-collision-tests-the-mahler-gap.md#why-a-positive-gap-forces-both-collisions)

## The matching lower exponent at small Salem sources

At every fixed Salem number $1<\lambda<\sqrt2$, suppose $s\to\infty$, $m-s\to\infty$ and $m\le b\le N$. Write $Z$ for the mean number of *other* addresses at the same product and $P$ for the fraction of addresses with at least one such other address, using ordinary factors. Then
```math
           \log P=-s\log\lambda+O_\lambda(\log N),
          \qquad \log Z=-s\log\lambda+O_\lambda(\log N).
```
In particular the logarithmic decay rate per added zero site tends to $\log\lambda$ if $s/\log N\to\infty$. The same holds at every large reducing prime in the transfer range above.

Use the ordinary binary window of the Salem order $O=\mathbb Z[\lambda]$. An order point belongs to $A_t$ for all large $t$ if its expanding coordinate normalized by $\lambda^{t-1}$ and its contracting coordinate both lie in a fixed closed subinterval of $(0,(1-\lambda^{-1})^{-1})$, and its neutral coordinates are bounded by any fixed constant. The window also gives $h(\lambda)=\log\lambda$ by volume and the ordinary upper box bound. A translated product of intervals and complex disks of given radii contains at least a fixed constant times its volume in points of $O$ when the volume tends to infinity, uniformly in the relative radii. Indeed norm-one logarithmic lattice balancing by units makes all radii comparable to the same growing power of the volume. One may count in the fixed sublattice $D O_K\subset O$ for $D=[O_K:O]$, which is preserved by all maximal-order units. A bounded fundamental region then gives the volume lower bound at every center. [Ordinary binary window and lattice construction](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#constructing-many-factorizations-with-both-factors-in-the-binary-set)

There are $\gg_\lambda \lambda^s/(1+s)$ different elements $r\in O$ whose expanding coordinate $r_+$ lies in $[B\lambda^s,C B\lambda^s]$, whose contracting coordinate $r_-$ lies in a fixed compact interval of positive reals, and whose neutral coordinates are bounded. Here $B$ can be taken to be an arbitrarily large fixed constant, with all other constants fixed afterwards. Each $r$ can be made divisible by a distinct prime ideal of norm in $[\lambda^s,2\lambda^s]$. Take degree-one prime ideals in the trivial narrow class in this norm range. Choose totally positive generators, and balance them by totally positive units so that their log vectors differ by $O_\lambda(1)$ from $(\log N\mathfrak p,0,\ldots,0)$. These target vectors have the correct weighted sum, and totally positive units give a full-rank lattice on the difference hyperplane. Multiply by $D$ to enter $O$ and by a sufficiently large fixed power of $\lambda$ to obtain the desired lower prefactor $B$. [Prime ideal theorem in strict classes, Theorem 2.1](https://www.pollack-math.net/irreddiv-bams.pdf#page=4) · [Dirichlet's unit theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

Write $T=\lambda^{b+s}$. For each $r$ choose $h,k\in O$ and put
```math
             d=rh,\qquad e=(r+1)h,\qquad
             f=(r+1)k-T,\qquad g=rk-T.
```
Then $(T+f)d=(T+g)e$. Choose fixed small $c_1,c_2>0$, $c_1<c_2$, with a positive margin at both ends of the ordinary window. Take $h_+$ in $[c_1\lambda^{m-1}/r_+,c_2\lambda^{m-1}/r_+]$ and $k_+$ in
```math
     [(T_++c_1\lambda^{b-1})/r_+, (T_++c_2\lambda^{b-1})/r_+].
```
Thus $d_+/\lambda^{m-1}$ and $g_+/\lambda^{b-1}$ lie in $[c_1,c_2]$. For $e$ the additional normalized amount is $O(1/r_+)$. For $f$ it is $k_+/\lambda^{b-1}\le \lambda/B+o(1)$, which lies within the upper margin for sufficiently large fixed $B$. Each of $h_-,k_-$ can range over a fixed small positive interval bounded away from zero: $r_-,r_-+1$ are bounded above and away from zero, and $T_-\to0$. Choose these intervals to keep all four contracting coordinates in the interior. Bounded unit disks for the neutral coordinates of $h,k$ keep all four neutral vectors uniformly bounded, since $|T_v|=1$ there. The binary window puts $d,e,f,g$ in their required ordinary sets. In particular $h\ne0$, so $d\ne e$.

The two free expanding interval lengths are comparable to $\lambda^{m-s}$ and $\lambda^{b-s}$, respectively. Lattice counting as above gives $\gg_\lambda\lambda^{m-s}$ choices for $h$ and $\gg_\lambda\lambda^{b-s}$ for $k$, uniformly in $r$. The ordered coincidence determines $r$ by $e/d=(r+1)/r$ and then determines $h,k$. Even the single address $(f,d)$ allows at most $O_\lambda(N)$ such coincidences: the distinct prime assigned to $r$ divides $(d)$, whose log norm is $O_\lambda(N)$. For a fixed $r,f,d$ the parameters $h,k$ are unique. Hence there are at least $\lambda^{b+m-s}/N^{O_\lambda(1)}$ ambiguous addresses. Divide by $|A_b|(|A_m|-1)\le \lambda^{b+m} N^{O_\lambda(1)}$ and combine with the coincidence upper estimate.

## An unconditional construction at every mark

For $b=m=n$ and $s<n-1$ write $Y_k=|A_k(x)|$. Over any field at any nonzero mark, the ordinary ambiguous fraction is at least
```math
          P\ge\frac{(Y_{n-s-1}-1)(Y_{n-s-1}-2)}{Y_n(Y_n-1)}
```
when $Y_{n-s-1}\ge2$. Put $k=n-1$. Choose distinct $u,v\in A_{n-s-1}$ excluding the possible value $-x^k$. Take $d=x^k+u$, $e=x^k+v$, $f=x^{s+1}v$ and $g=x^{s+1}u$. All are ordinary words of the required widths, and $d,e$ are nonzero and different. The two shifted tags are exactly $x^{s+1}e$ and $x^{s+1}d$. Their products with $d,e$ agree, and the address $(f,d)$ determines the original $(u,v)$. The claim follows by counting. If $Y_{n-s-1}\to\infty$, the bound is at least $(1-o(1))(Y_{n-s-1}/Y_n)^2\ge(1-o(1))/Y_{s+1}^2$, by splitting the ordinary positions. In the high-order prime range it suffices that $n-s\to\infty$ for this divergence, since the individual powers are distinct.

## The last high bit permitting even one ordinary coincidence

Fix the same small Salem source, put $H=\log\lambda$ and $u=[\mathbb Q(\lambda):\mathbb Q]-2$. Uniformly for $b\ge m\to\infty$, the greatest integer $s\ge0$ for which two different ordinary addresses at $b,m,s$ have equal products is
```math
                         m+\frac{u}{H}\log m+O_\lambda(1).
```
More precisely there exist constants $c,C>0$ such that no equality occurs if $\lambda^{m-s}m^u<c$ and at least one occurs whenever $s$ is sufficiently large and $\lambda^{m-s}m^u>C$. For the first claim, the difference $d-e$ in a putative collision would be a nonzero algebraic integer of absolute norm at most $C_1\lambda^{m-s}m^u$, by its embedding bounds in the coincidence proof.

For the converse use the Salem window with a neutral ball of radius proportional to the width. There are fixed nondegenerate positive real-coordinate intervals and $c_0>0$ for which every point of the order with expanding coordinate in $\lambda^t I_+$, contracting coordinate in $I_-$, and joint neutral norm at most $c_0t$, belongs to $A_t$ for all sufficiently large odd $t$. At even $t$ use the largest smaller odd width, reducing the normalized expanding interval by one fixed factor and decreasing $c_0$ slightly. All nondegenerate widths and interior margins may be chosen uniformly over the two parities. [Ordinary Salem window with a linear neutral radius](ordinary-product-fibers-on-radicals-of-small-salem-numbers.md#a-binary-window-in-the-extension-field)

Use the preceding construction with $r,h,k$. Multiplying every candidate $r$ by one further fixed positive integer allows $r_-$ to be uniformly as large a fixed constant as needed, while $r_-$ and the neutral coordinates remain bounded. This ensures that $r_-h_-$ and $(r_-+1)h_-$ lie in the same interval $I_-$ when $h_-$ is restricted to a suitable interval of length bounded below uniformly in $r$. The same holds for $k_-$ after subtracting $T_-\to0$. For instance start with a fixed smaller interval strictly inside $I_-$ divided by $r_-$; multiplication by $1+1/r_-$ and the vanishing translation preserve containment in $I_-$. At the expanding coordinates use the corresponding normalized window interiors for $m,b$. The lower bound on $r_+/\lambda^s$ makes $k_+/\lambda^b$ smaller than their fixed margin as in the previous proof. This provides expanding intervals of lengths $\gg_\lambda \lambda^{m-s}$ and $\gg_\lambda\lambda^{b-s}$.

At each neutral coordinate permit $|h_v|\le c_2m$, $|k_v|\le c_2b$ for sufficiently small fixed $c_2>0$. Since $r_v,r_v+1$ are bounded and $|T_v|=1$, all four required neutral vectors are inside their respective allowed balls. The volumes for $h,k$ are therefore bounded below by a positive constant times $\lambda^{m-s}m^u$ and $\lambda^{b-s}b^u$, respectively. The uniform translated-box lattice estimate produces an integral point in each once the first volume exceeds a sufficiently large fixed constant, because the second is no smaller up to constants. The resulting addresses are different and give equal products. In particular for every fixed $K<u/H$, a guard $s=m+\lfloor K\log m\rfloor$ still admits a nontrivial ordinary product coincidence for all sufficiently large $m$.
