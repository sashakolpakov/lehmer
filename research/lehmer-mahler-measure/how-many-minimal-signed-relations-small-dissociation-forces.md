# How many minimal signed relations small dissociation forces


Let $`x\ne0`$ belong to a field and let $`b`$ be the largest number of sites in $`[0,n)`$ whose powers $`x^j`$ have distinct binary subset sums. A **circuit** is an inclusion-minimal set supporting a nonzero relation with coefficients in $`\{-1,0,1\}`$. Minimality concerns the support even when the signs change. A circuit of size $`s`$ satisfies $`2\le s\le b+1`$, because deleting any of its sites leaves a dissociated set.

If $`b/n\to0`$, then after restricting to any positive-density set of sites, almost every surviving site has many distinct representations by earlier sites. This remains true if the adversary deletes a different set of earlier sites for each representation target. For every fixed $`0<\epsilon<1`$ the number of deletions can grow as $`(n/b)^{1-\epsilon}`$. The proof gives the following finite bound.

## Earlier sites and private erasures

Order an arbitrary $`U\subseteq[0,n)`$ in any way. For $`v\in W\subseteq U`$, let $`d_s(v;W)`$ count the size-$`s`$ circuits in $`W`$ whose last site in this order is $`v`$. Each gives a signed representation of $`x^v`$ by the other $`s-1`$ sites. Fix real $`t\ge1`$ and an integer $`k\ge0`$. At most
```math
                         10b(k+t+1)                                    \tag{1}
```
sites $`v\in U`$ admit a set $`F_v\subseteq U\setminus\{v\}`$ of at most $`k`$ sites for which $`d_s(v;U\setminus F_v)\le t^{s-1}`$ at every size $`s`$.

Indeed, choose one such $`F_v`$ for each of the $`m`$ sites with this property. Sample those $`m`$ sites independently at density $`z=1/[4(k+t+1)]`$. Make a list of all selected pairs $`\{v,w\}`$ with $`w\in F_v`$. Also list every selected circuit with last site $`v`$ that avoids $`F_v`$. Removing one site from every listed set leaves a dissociated set. A circuit that met its owner's forbidden set already contained a listed pair. The expected number of deletions is at most
```math
             m k z^2 + m\sum_{s\ge2}t^{s-1}z^s
                \le mz(1/4+1/3).
```
The expected remainder is at least $`5mz/12`$ and is at most $`b`$. This proves (1).

Take $`t=(n/b)^{1-\epsilon}`$ and $`k=\lfloor t\rfloor`$. Apart from $`O(n(b/n)^\epsilon)`$ sites, **every** choice of $`k`$ or fewer deletions leaves more than $`t^{s-1}`$ distinct earlier-site representations at some size $`s`$. The site and the deletions may affect $`s`$. Applying (1) to the reverse order gives the same conclusion on both sides outside twice as many exceptional sites.

## How long the relations must be

For complex nontorsion $`x`$, uniformly in the width, the number of size-$`s`$ circuits containing a given site is at most $`\exp(O(s^5\log(2s)))`$. Translate the least occupied position to zero, fix its sign and all other signs, and divide its term out of the relation. Ordered exponents give nondegenerate solutions of a linear unit equation in $`s-1`$ variables in a group of rank at most $`s-1`$. Distinct exponents give distinct powers. The factor $`2^s s`$ for signs and the placement of the anchor is absorbed in the displayed bound. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27).

The same bound with a constant depending only on $`C`$ holds at $`x\in\mathbb F_p^\times`$ of order at least $`n`$ and $`n\le C\log p`$. In the finite-field cell proof, divide the positions into intervals of length at most $`c_s\log p`$ with $`c_s=1/(4s\log(s!s^s))`$. If this length is below two, then $`n=O_C(s^2\log(2s))`$ and one simply counts all supports. Otherwise each translated tuple has at most $`(O_C(s^2\log(2s)))^{s-1}`$ choices for its cell labels. For each fixed list and signs the integer-minor argument lifts all its solutions to one characteristic-zero unit equation. Apply Theorem 6.2 there in place of the original bound. These factors and ordering the indices all fit into $`\exp(O_C(s^5\log(2s)))`$. [Finite-field cell lifting proof](gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases).

Thus in either setting, as $`n/b\to\infty`$, a size witnessing (1)'s high-degree conclusion has
```math
 s\gg_{C,\epsilon}
       \left(\frac{\log(n/b)}{\log\log(n/b)}\right)^{1/4}.             \tag{2}
```
Indeed $`(s-1)\log t\ll_C s^5\log(2s)`$. The implicit constant in characteristic zero is independent of $`C`$. The estimates constrain how small dissociation can occur. A uniform upper bound for the residual degrees at a positive fraction of sites, with fixed $`k,t`$, would prove a positive dissociated fraction by (1). At each fixed size alone the unit equation estimate gives such a bound; the outstanding condition concerns all sizes together. [Outer factor bound for the weighted total of signed returns](an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md).

## Disjoint representations and their lengths

There is a second assertion that needs no bound on circuit counts. Prescribe an order for each of $`a`$ successive passes through $`U`$. On a pass, scan the remaining sites in the prescribed order, accepting a site precisely when it keeps the accepted set dissociated. Every rejected site $`v`$ has a signed representation by earlier accepted sites, by the first failure of dissociation on adding $`v`$. Remove the accepted set at the end of the pass. After $`a`$ passes at most $`ab`$ sites have been removed. Every remaining site has a signed representation using only sites from the first removed set, another from the second, and so forth. The pools are disjoint and work for all remaining sites simultaneously. In particular any list of at most $`a`$ signed requests on the remaining sites, with repetitions, can be represented by a single signed word on the removed sites by assigning separate passes to the requests.

Take chronological passes in characteristic zero. At each remaining site the disjoint representations have the form $`R_i(x^{-1})=0`$, with
$`R_i(T)=1-\sum_{j\in S_i}\epsilon_{ij}T^j`$, positive offsets $`j`$, disjoint $`S_i`$ and signs $`\epsilon_{ij}\in\{-1,1\}`$. If $`x`$ is an algebraic unit of log Mahler measure $`H>0`$, their lengths satisfy
```math
                       \sum_i\frac1{|S_i|}\le\frac1{e^{2H}-1}.         \tag{3}
```
Form the real convex combination $`R=\sum_i u_i R_i`$ with weights proportional to $`1/|S_i|`$. It has constant term one and vanishes at every conjugate of $`x^{-1}`$. Jensen's formula at zero bounds its logarithmic Mahler measure below by $`H`$ from the roots inside the disk. By disjoint supports, Parseval bounds its squared Mahler measure above by $`1+\sum_i u_i^2|S_i|=1+1/\sum_i |S_i|^{-1}`$. This proves (3).

For a fixed Salem number $`\lambda=e^H`$, let $`A`$ be the maximum number of such disjoint finite signed expansions of one in positive powers of $`\lambda^{-1}`$. Then
```math
                 \left\lceil\frac{\log 2}{H}\right\rceil-1
                        \le A < \frac1{\lambda-1}.                     \tag{4}
```
For the upper bound, the sum of the absolute values of all the terms across all expansions is strictly below the infinite geometric series. For the lower bound, the native embedding box gives $`b_n\log2\le nH+O_\lambda(\log(n+1))`$. For each integer $`a<(\log2)/H`$, take $`n`$ so large that $`ab_n<n`$ and use the ordered passes. In particular $`A`$ has order $`1/H`$ along any Salem sequence tending to one. This counts disjoint expansions; hitting every expansion with one set of erasures is a related question. [Earlier erasure bound](how-many-erased-digits-disconnect-the-binary-relation-graph.md#exact-eventual-minimum-for-a-fixed-unit).

## Why high minimum arity alone does not control longer windows

Fix $`L=L(p)\to\infty`$ as slowly as desired with $`L\le\log p`$, and take $`n=\lceil L\log p\rceil`$. For each fixed $`0<c<1`$, almost all $`x\in\mathbb F_p^\times`$ have order greater than $`n^2`$ and support no signed relation on at most $`s=\lfloor c\log p/\log L\rfloor`$ of these sites. A union bound suffices. The number of candidate signed polynomials is at most $`(s+1)(2en/s)^s=p^{c+o(1)}`$, and each has at most $`n`$ roots. The number of elements of order at most $`n^2`$ is $`O(n^4)`$. Yet all these multipliers have $`b/n\le(\log p)/(n\log2)\to0`$ by the additive group size. This example applies just beyond fixed logarithmic width and shows why the relation arity and the window scale must be tracked together.

For comparison, for any fixed $`c'>1`$ put $`w=\lceil c'\log p/\log L\rceil`$. At all sufficiently large primes one has $`\binom n w\ge(n/w)^w>p`$. Two different weight-$`w`$ words must agree, and their difference uses at most $`2w`$ sites. Thus the arity range in this example is sharp up to a factor of two.
