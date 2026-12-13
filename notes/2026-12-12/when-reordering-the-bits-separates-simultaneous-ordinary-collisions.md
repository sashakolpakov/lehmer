# When reordering the bits separates simultaneous ordinary collisions

Let $f$ be any function of $n$ fair bits and let $\rho=\Pr(f(A)=f(B))$ for independent fair words. Set $h=-n^{-1}\ln\rho$. There exist $r$ permutations of the positions, including the identity, such that the vector of $r$ values $f(\pi_j A)$ takes at least
```math
           \frac{1}{2(n+1)^{4r+2}}
                \left(\frac{2}{1+e^{-rh}}\right)^n                       \tag{1}
```
distinct values already on the layer of weight $n/2$, for even $n$. Its collision probability for two independent words on that layer can be taken at most the reciprocal of (1). In particular at an ordinary binary sum in any finite group with $nh\gg\ln n$, order $1/h$ reordered readings suffice for a positive absolute exponential saving in simultaneous collisions, even when the ordinary rate tends to zero. A stronger structured version for algebraic powers below uses only cyclic rotations repeated in equal blocks.

## Reordering a prescribed pair on the middle layer

Two fixed middle-layer words at distance $\delta n$ have joint bit counts $(n(1-\delta)/2,n\delta/2,n\delta/2,n(1-\delta)/2)$ in the order $(00,01,10,11)$. Under a common uniform random permutation they form the uniform distribution of that joint type. It is also the law of two fair cube words with coordinate correlation $t=1-2\delta$, conditioned on attaining exactly their mean joint counts. Under this independent-coordinate law the conditioning costs at most $(n+1)^4$ in probability ratios, by the multinomial type bound. This holds also when some type counts vanish.

For an endpoint $v$ let $p_v=\Pr(f(A)=v)$. Cube-noise hypercontractivity on each fiber gives the correlated collision upper bound
```math
       \sum_v p_v^{2/(1+|t|)}
             \le \rho^{(1-|t|)/(1+|t|)} .
```
For a negative correlation the Walsh expansion bounds the collision by its value at $|t|$. For nonnegative correlation, factor the noise operator into two steps at $\sqrt{|t|}$ and use the norm bound from $L^{1+|t|}$ to $L^2$. The displayed inequality then follows by Jensen under the masses $p_v$. Thus the probability that a prescribed pair at distance $\delta n$ still agrees after one common random reordering is at most $(n+1)^4 e^{-nh\min(\delta,1-\delta)}$. [Cube-noise collision estimate](../2026-12-11/how-much-an-ordinary-collision-mask-reveals-about-its-signs.md)

Take $r$ independent permutations and two independent middle-layer words. Relative to independent fair cube words, conditioning both to lie on the layer costs at most $(n+1)^2$. Before conditioning their distance has the $`\mathop{\mathrm{Bin}}(n,1/2)`$ law. Averaging the $`r`$th power of the preceding bound over this distance gives at most
```math
 (n+1)^{4r+2}\,2^{-n}\sum_{k=0}^n\binom nk
                  e^{-rh\min(k,n-k)}
       \le 2(n+1)^{4r+2}\left(\frac{1+e^{-rh}}2\right)^n .
```
Some choices of permutations achieve this bound. Reindex the whole cube by the inverse first permutation to include the identity; the layer law is unchanged. Cauchy–Schwarz gives (1). For an odd number of sites one may restrict the last bit to zero: the resulting fair collision probability is at most $4\rho$, because that restriction occurs in both words with probability $1/4$.

The number of readings matters. A function revealing exactly $\ell$ positions has $h=\ell\ln2/n$ and at most $e^{nrh}$ distinct joint outputs for any $r$ permutations. Thus order $1/h$ is genuinely necessary to guarantee a positive absolute joint exponent throughout this class. The next construction gives the same obstruction for ordinary geometric sums at potential small-measure sources.

For geometric sums there is a stronger fact: up to order $1/H$ readings can each preserve all but $O_\epsilon(H)$ of the positions and still contribute almost $nH$ to the joint collision exponent. The final section proves that the number of positions changed has the right order for this conclusion.

## Cyclic rotations inside blocks of a geometric word

In any field take a nonzero $x$, positive integers $r,e,m$ and width $N=k m$ with $k=r e$ and $x^k\ne1$. Partition each successive block of $k$ bits into $r$ groups of $e$ consecutive sites. For each $\ell=0,\ldots,r-1$, cyclically rotate the groups in **every** block by $\ell$ and let $U_\ell$ be the ordinary sum of the resulting word. Define
```math
 Z_b=\sum_{j=0}^{m-1}\sum_{t=0}^{e-1}x^{kj+t} A_{kj+be+t}
                        \quad(0\le b\lt r).
```
The $r$ sums $Z_b$ are independent under the fair word. With indices read modulo $r$,
```math
 U_\ell=\sum_{b=0}^{r-1}(x^e)^{(b+\ell)\bmod r} Z_b,\qquad
 U_{\ell+1}-x^e U_\ell=(1-x^k)Z_{r-1-\ell}.                              \tag{2}
```
Thus the ordered readings exactly recover all the group sums. At every prime in particular the joint support is the $`r`$th power of the ordinary support restricted to the sites $kj+t$, and joint collision probability is the $`r`$th power of the restricted collision probability. This identity concerns the same bits in all readings, including the original order.

Fix a native nontorsion unit $y$ with $H=\ln M(y)>0$. Given $r$, choose $k=re$ with $e=[\mathbb Q(y):\mathbb Q(y^k)]$. Such a $k$ is obtained by starting at $r$ and iterating $k\mapsto r[\mathbb Q(y):\mathbb Q(y^k)]$; each term divides the next and all are at most $r[\mathbb Q(y):\mathbb Q]$. The log measure of $y^k$ is $rH$. The first $e$ powers of $y$ are independent over $\mathbb Q(y^k)$, so each $Z_b$ further separates its $e$ individual sums over the $m$ powers of $y^k$. Writing $S_m$ for ordinary support and $\rho_m$ for fair collision, the native joint readings have **exact** support and collision values
```math
             |S_m(y^k)|^k,\qquad \rho_m(y^k)^k .                          \tag{3}
```
For $H<\ln2$, (3) holds at every sufficiently large reducing prime with $n=\lfloor\log_2p\rfloor$ and $N=k\lfloor n/k\rfloor$. Indeed a nonzero native signed difference for any reordered reading has norm at most $n^{[\mathbb Q(y):\mathbb Q]} e^{nH}<p$. Thus every individual fiber equality transfers exactly. To use permutations on all $n$ positions, leave the last $n-N$ bits untouched. The joint support can grow by at most a factor $2^k$. Adding the independent tail cannot increase joint collision probability, and matching on the identical tail costs at most $2^k$ in its reciprocal. [Power-field index and independent powers](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

The largest ordinary atom at $y^k$ is at most $\exp[-m I(rH)]$, where $`I(s)=v\mathop{\mathrm{arctanh}}v-s`$ and $v=\sqrt{1-e^{-2s}}$. Hence these particular $r$ cyclic readings have joint collision at most $e^{-N I(rH)}$. At each sufficiently small $H$, taking $r=\lceil 1/H\rceil$ gives an absolute positive escape exponent; taking $rH\to\infty$ gives a joint rate approaching $\ln2$ since $I(s)=\ln2-O((1+s)e^{-2s})$. Conditional on collision of the original fair words, the probability of passing all other readings is at most $\exp[-N I(rH)+nH+O_y(\ln n)]$: the original collision probability is at least $1/|S_n(y)|$, and the fixed embedding box gives $|S_n(y)|\le e^{nH+O_y(\ln n)}$. In contrast, each single reordered reading with all $n$ positions has precisely this same ordinary support and fair law. The joint support of any $r$ reordered readings is therefore at most $e^{rnH+O_{r,y}(\ln n)}$. These bounds give genuine exponential escape from simultaneous signed relations for arbitrarily small hypothetical $H$, while leaving the need for a one-reading estimate explicit. [Finite ordinary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Almost independent readings that move few bits

For every fixed $0<\epsilon<1/2$ there is $\alpha_\epsilon>0$ such that, at every fixed sufficiently small $H>0$ as above, one can take $r=\lfloor\alpha_\epsilon/H\rfloor$. There exist $r$ explicit readings, starting with the original, each moving at most $2n/r$ bit positions. For any $t$ of these readings including the original, $2\le t\le r$, their joint fair collision probability $P_t$ at the reducing primes satisfies
```math
                (1-\epsilon)tH
                  \ \le\ \liminf_{p\to\infty}-n^{-1}\ln P_t
                  \ \le\ \limsup_{p\to\infty}-n^{-1}\ln P_t\ \le tH .    \tag{4}
```
The same statement holds natively as the width tends to infinity. At each fixed source the estimates hold simultaneously for all choices in the family.

Use the preceding $k=re$ and complete blocks. In reading $b$, for $1\le b<r$, exchange group zero with group $b$ in each block and leave all other positions fixed. Its output minus the original output is $(y^{be}-1)(Z_0-Z_b)$. For two independent fair words let $D_b$ denote the difference of their group-$`b`$ sums. Passing the original test and the $t-1$ prescribed swaps forces the $t$ corresponding group differences to have the same value. These differences are independent. Their common distribution $\mu$ has largest atom at zero by Cauchy–Schwarz, of size $\mu(0)=\rho_m(y^k)^e\le e^{-N I(rH)/r}$. The probability that all $t$ agree is $\sum_v\mu(v)^t\le\mu(0)^{t-1}$.

Fixing those differences leaves an independent ordinary signed difference on a mask of $(1-t/r)N$ sites. To pass the original test it must hit one prescribed target, of probability at most its own zero atom by Cauchy–Schwarz. The native fair difference on any mask of $M$ sites has zero probability at most $e^{-M(H-A)}$, where $A=CH e^{-c/H}$: the fair characteristic multiplier is bounded by the arbitrary-mask Gaussian majorant. Hence on the complete blocks
```math
      -N^{-1}\ln P_t
           \ge(t-1)\frac{I(rH)}r+(1-t/r)(H-A).                           \tag{5}
```
For incomplete blocks the common untouched tail adds an independent target displacement, so the same bound with $N$ holds. Alternatively this follows by convolution contraction in the joint output group. Norm transfer applies at every sufficiently large reduction for each fixed source. [Arbitrary-mask return bound and characteristic-majorant proof](how-the-spectrum-of-the-ordinary-count-changes-under-dilation-and-inversion.md#return-bounds-for-an-arbitrary-selection-of-sites)

Since $I(s)=s+O(s^2)$ at zero, choose $\alpha_\epsilon$ with $I(s)\ge(1-\epsilon/3)s$ on $[0,\alpha_\epsilon]$. For sufficiently small $H$ both $1/r$ and $A/H$ are at most $\epsilon/3$. Dividing (5) by $tH$ proves the lower bound in (4), while the one-word support bound and Cauchy–Schwarz on its $t$-fold product give the upper bound. In particular, conditional on an original collision, a specified swap in this family has survival probability at most $e^{-n(1-2\epsilon)H+o_y(n)}$.

Conversely, if any permutation moves only $j$ sites, the difference of its reading from the original on a **single** word is determined by those $j$ bits. Their joint support therefore has at most $2^j |S_n(y)|$ values. If the pair achieves the lower collision exponent in (4) at $t=2$, this forces $\liminf j/n\ge(1-2\epsilon)H/\ln2$. Thus a fraction proportional to $H$ really is necessary and sufficient, at fixed relative precision, to produce near-additive exponents from two ordinary readings. If the Mahler gap fails, all these simultaneous-escape conclusions still hold on positive-density families of high-order reductions at arbitrarily small single-word rates. For order greater than $p^{1/3}$ discard the zero-density set of primes dividing norms of $y^j-1$ for $j\le p^{1/3}$ before choosing the reducing marks.
