# The capacity of codes that convert every collision into a signed tail

Fix $k\ge1$ and let $q_k\in(0,1)$ satisfy $q_k^k/(1-q_k)=1$. For each $n$, take a collection $\mathcal C_n$ of ordinary binary words on sites $0,\ldots,n-1$. For two distinct words remove their common prefix, subtract, shift their first differing site to zero and choose the sign giving constant coefficient one. Denote the resulting signed polynomial by $D$. Suppose every such $D$ divides some integer polynomial of the form
```math
                        F(T)=1+\sum_{j\ge k}e_jT^j,\qquad
                        e_j\in\{-1,0,1\}.
```
The sum is finite. The length of $F$ and the coefficients of $F/D$ can depend arbitrarily on the pair. Such a divisibility identity turns any collision between those words at any nonzero field element into a signed tail of value $-1$.

There are constants depending only on $k$ such that
```math
                 |\mathcal C_n|\le C_k(n+1)^{A_k}q_k^{-n}.
                 \tag{1}
```
The upper bound holds even when the constant one in the witness is replaced by any nonzero rational integer, possibly chosen separately for each pair. The argument applies under the weaker hypothesis that every normalized pair difference is zero-free on $|z|<q_k$. Conversely the code of all words with ones separated by at least $k$ has at least $q_k^{-n}$ elements, and every pair difference has the required signed multiple, of width at most $n+k$. Hence the exponential capacity of this method is exactly $-\ln q_k$. A strict gain at any fixed $k$ in the prime test would require information beyond converting each possible pairwise collision by such an identity. [Construction and cyclic consequence](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md) · [Consequence of a strict gain for Salem numbers](how-much-a-strict-gain-over-the-separated-word-count-would-prove.md)

Indeed the tail estimate $|F(z)-1|\le\sum_{j\ge k}|z|^j<1$ for $|z|<q_k$ excludes all roots there. The same holds for any divisor $D$. For fixed real $0<u<r<q_k$, the bound $|D(z)|\le1/(1-r)$ on $|z|\le r$ and $D(0)=1$ give $|D(u)|\ge c_{k,u}>0$ uniformly in the pair and $n$. This follows by applying Harnack's inequality on that disk to the nonnegative harmonic function $\ln(1/(1-r))-\ln|D(z)|$. Consequently distinct readings of the binary words at $u$ have real separation at least $c_{k,u}u^{n-1}$ and lie in $[0,1/(1-u)]$. Letting $u$ increase to $q_k$ already proves the capacity assertion.

For the polynomial loss in (1) choose fixed radii $q_k<r<R<1$. Jensen's formula at $R$ and $|D(z)|\le1/(1-R)$ bound the number $J$ of roots in $|z|<r$, counted with multiplicity, by
```math
                   J\le J_k=\frac{\ln(1/(1-R))}{\ln(R/r)} .
```
Jensen at a boundary root follows by a limit. Form $B$ as the product of the disk Blaschke factors $r(z-a)/(r^2-\bar a z)$ for those roots, with multiplicities. Then $G=D/B$ is holomorphic and zero-free on $|z|<r$, has $|G(0)|\ge1$, and $|G|\le1/(1-r)$ there by the boundary modulus of $B$. Harnack on $\ln(1/(1-r))-\ln|G|$ gives $|G(u)|\ge c_k>0$ uniformly for real $0\le u\le q_k$. Boundary zeros of $D$ on $|z|=r$ do not affect this interior application. Since every removed root has $|a|\ge q_k$, for $u=q_k(1-1/n)$ each factor satisfies
```math
      \left|\frac{r(u-a)}{r^2-\bar a u}\right|
          \ge \frac{q_k-u}{r+u}\ge\frac{c'_k}{n}.
```
Thus $|D(u)|\gg_k n^{-J_k}$ uniformly. For $n\ge2$, $u^{n-1}\gg q_k^{n-1}$. Applying the same real spacing bound proves (1).

This also counts differences for which an abstract polynomial conversion fails. In any larger code, partition the bounded real interval of readings at the same $u$ into $P=O_k(n^{J_k}q_k^{-n})$ bins shorter than the certified separation. Every distinct pair in one bin has a normalized difference with a complex root in $|z|<q_k$. If the code has $N>P$ words, there are at least $(N^2/P-N)/2$ such unordered pairs. Their roots preclude a signed-tail multiple at **any** degree. The finite-field multiplier can still distinguish which factors of such differences actually caused a modular collision.

## Allowing each pair to choose either end

The very same polynomial-factor upper bound holds if **each pair separately** is allowed to use its difference in forward or reverse order. More precisely let $D$ be the normalized difference and $`D^*(T)=T^{\deg D}D(T^{-1})`$ its reversal, normalized in sign at zero. Require just one of them to have no zeros in $|z|<q_k$. This includes codes which exploit reciprocity by deciding which end of a collision to normalize after seeing the two words.

For a binary word $A$ of fixed current length $s$, track its two real readings, $A(u)$ and $A^{\rm rev}(u)$, where the reversal uses all $s$ sites including zeros. For two words whose first disagreement is $i$ sites from the left and last disagreement is $j$ sites from the right, we know that at least one reading difference has size at least $c_n u^i$ or $c_n u^j$, respectively. Here choose $u=q_k(1-1/n)$ once for the entire original length $n$ and $c_n=c_k n^{-J_k}$ as in the proof above. This bound survives deletion of common initial or terminal blocks, because the normalized differences and their reversals stay the same up to sign.

Choose a block length $L=\lceil 3\ln(n+1)/(-\ln q_k)\rceil$ and partition both initial coordinate intervals into bins of length at most $\delta=c_n u^{L-1}/2$. Their product uses only polynomially many cells since $L=O_k(\ln n)$ and $n\ge2$. If $s\ge2L$, every two words in one cell agree on **all of the first $L$ bits or all of the last $L$ bits**. Otherwise $i,j<L$ would contradict the bound on one of the two readings. A family with this pairwise property has a block common to the whole family at one end. Indeed if two prefixes differ their suffixes agree, and every further word must have that same suffix or else agree with both different prefixes.

Delete the common block at that end. If it was an initial block, the left readings of the remaining words now lie in an interval of length at most $\delta u^{-L}$, by subtracting the fixed prefix and dividing by $u^L$. The reverse readings change only by subtracting a fixed terminal contribution and remain in an interval of length at most $\delta$. Thus one subdivides only the first interval into at most $B=\lceil u^{-L}\rceil$ new bins; the argument when the suffix was common exchanges the roles. Adaptive bins may start at the lower endpoint of the current interval. Iterate until fewer than $2L$ sites remain, when a cell contains at most $2^{2L}$ words. The branching factor through the iterations is bounded by
```math
          B^{\lfloor n/L\rfloor}
             \le u^{-n}\exp(nu^L/L)\ll_k q_k^{-n}.
```
The initial partition and final $2^{2L}$ factor cost only a power of $n$. Enlarging the constants for the bounded initial lengths gives (1) even with pair-dependent orientation.

This bound still allows a different approach that would use *both* equations to isolate the common factors of $D$ and $`D^*`$. A small root of $D$ and a small root of $`D^*`$ can belong to different irreducible factors. The preceding capacity theorem assumes that one of the two entire differences is zero-free in the disk.

## What a larger binary code must do at the critical real point

The same counting proof yields a numerical inverse without any hypothesis on the roots. Fix $0<u<1$. For a binary code of size $N\ge2$ at length $n$, some pair has normalized difference $D$ satisfying
```math
          \max\big(|D(u)|,|D^*(u)|\big)
              \le C_u(n+1)^{B_u}\,(Nu^n)^{-1/2}.
```
Indeed take $\eta$ to be the minimum of the left side over the pairs. If $\eta>0$, use exactly the two-ended partition with $\delta=\eta u^{L-1}/2$ and $L=\lceil3\ln(n+1)/(-\ln u)\rceil$. There are $O_u((1+\delta^{-1})^2)$ initial cells. The bound $\eta\le1/(1-u)$, the polynomial final factor and the same estimate on $B^{\lfloor n/L\rfloor}$ give $N\ll_u(n+1)^{2B_u}\eta^{-2}u^{-n}$. At $u=q_k$ any exponential gain over the separated-word size would therefore require some pair to be exponentially close to zero in **both normalized readings**.

Such near equality can occur without any common root off the unit circle. Put $P(T)=1-T-T^k$ for $k\ge2$ and choose $m>k$. The signed polynomial of degree $2m+k$
```math
             D_m(T)=P(T)+T^{2m+k}P(1/T)+T^m
```
has constant and leading coefficients one. With its natural reversal, $`D_m-D_m^*=T^m(1-T^k)`$. Every common root is therefore a $`k`$th root of unity. Nevertheless $P(q_k)=0$ gives $`\max(|D_m(q_k)|,|D_m^*(q_k)|)\ll_k q_k^m`$. All these $D_m$ are differences of two ordinary binary words. Thus exponentially small simultaneous readings alone do not ensure an exact common algebraic factor off the unit circle.
