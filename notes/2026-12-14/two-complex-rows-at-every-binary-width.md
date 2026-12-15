# Two complex rows at every binary width

Let $q,c\in\mathbb C$, $r=|q|>1$, and $r^{-1}<a=|c|<1$. Write $S_k(q)$ for the binary subset sums on $1,q,\ldots,q^{k-1}$, and $Y_k=|S_k(q)+cS_k(q)|$. Assume that at least one of $q,c$ is nonreal. This is equivalent to $`\Delta=\max(|\mathop{\mathrm{Im}}c|,|\mathop{\mathrm{Im}}(c/q)|)>0`$.

* If $1<r\le\sqrt2$, then $Y_k\ge r^{2k}$ at **every** $k$.
* If $r>\sqrt2$, there exists $\eta>0$ such that $Y_k\ge(2+\eta)^k$ at **every** $k$. The gain is uniform on each compact set of parameters satisfying the displayed strict hypotheses, including where the first two pieces of the one-row attractor meet or separate. The proof gives a numerical recipe.
* For $r\ge r_0>2$ the gain holds for **all** complex phases, including real $q,c$. It is uniform when $a=r^{-\lambda}$ and $\delta\le\lambda\le1-\delta$ for a fixed $\delta>0$, even without an upper bound on $r$. In this range the largest fiber among the $4^k$ binary words also has size at most $[2/(1+\eta/2)]^k$, for a choice of the same $\eta$.

These bounds concern two chosen residues of an original list of powers. They can apply when the algebraic source has no real embedding. [Real-power estimates and examples](how-many-sums-survive-at-fixed-offsets-of-a-real-power.md)

## Separated pieces bound every fiber

Use the compact set $`K=\{\sum_{i\ge0}\epsilon_i q^{-i}:\epsilon_i\in\{0,1\}\}`$ and its two first pieces $q^{-1}K$ and $1+q^{-1}K$. Let $g$ be the Euclidean distance between the two pieces, and $D_K$ the diameter of $K$. We have $1\le D_K\le1/(1-r^{-1})$. For every $e>0$, any two points of $K$ can be joined in $K$ by a finite chain whose jumps have lengths at most $g+e$. Indeed, choose a depth $n$ at which the diameters of the cylinder sets are less than $e$. Each of those sets is chain connected at this tolerance. Their parent sets are chain connected too, since the two children have points separated by exactly $r^{-n+1}g$. Induct up to the original two pieces at distance $g$.

Suppose $g>0$. Distinct finite binary words in one row are distinct as values. Define
```math
 \varepsilon=\tfrac14\min\bigl((a-r^{-1})D_K,(1-a)g\bigr),
 \qquad L\ge1\text{ with }aD_Kr^{-L}<\varepsilon.                  \tag{1}
```
For every prescribed joint value, at most $2^k(1-2^{-L})^{\lfloor k/L\rfloor}$ pairs of binary words give that value. Use inverse power order by multiplying by $q^{1-k}$, which preserves all fibers. The smaller row then lies in $cK$, and its points have to belong to a translate of $-K$. Since $-K$ is a translate of $K$, we can work with such a translated target. Fix a prefix of $n$ digits in the smaller row and normalize by subtracting its translation and multiplying by $q^n$. Its possible infinite descendants now form $cK$. The target is a union of translates of $K$: the depth-$`n`$ target cylinders after normalization. Any two of these translates are at distance at least $rg$ by their first differing digit. At $n=0$ there is a single translate.

Some point of $cK$ is farther than $\varepsilon$ from the target. Otherwise $cK$ lies in the union of the closed $\varepsilon$-neighborhoods of these translates. Each pair of neighborhoods has distance at least $rg-2\varepsilon>ag$, so the chain bound for $cK$ places it in just one neighborhood. Inside this neighborhood apply the same argument to the two first subpieces: $g-2\varepsilon>ag$ again puts $cK$ in a single enlarged subpiece. Its diameter is at most $D_K/r+2\varepsilon<aD_K$, a contradiction. The entire depth-$`L`$ child containing the uncovered point misses the target by (1). At most $2^L-1$ next prefixes therefore survive each block of $L$ positions. Each surviving smaller-row word has at most one larger-row partner. This proves the asserted count.

In fact the largest atom $p_k$ under independent fair bits and the support satisfy
```math
          p_k^{-1}\ge[2(1-2^{-L})^{-1/L}]^k,\qquad Y_k\ge p_k^{-1}.
```
Indeed $p_{k+l}\ge p_kp_l$ by combining largest atoms. Apply the fiber bound at a multiple of both $L$ and $k$, then take the appropriate root. If $r>2$, the geometric tail gives $g\ge(r-2)/(r-1)$ and therefore $g/D_K\ge1-2/r$. Under the third bullet's hypotheses, $4\varepsilon/(aD_K)\ge(1-2/r_0)(1-r_0^{-\delta})$. This gives the uniform choice in (1).

## A planar area bound that persists across the transition

The previous proof weakens when $g$ tends to zero. Put $D=(1+a)/(1-r^{-1})$ and $K'=K+cK$, so $D$ bounds its diameter as well as every member's modulus. Its closed $(1+a)g$-neighborhood has area at least $\Delta$. To see this, take chains in $K$ from zero to $1$ and in $cK$ from zero to $v$, choosing $v=c$ or $c/q$ to obtain $`|\mathop{\mathrm{Im}}v|=\Delta`$. Join successive points by straight segments. The sum of the two polygonal paths lies within $(1+a)(g+e)$ of $K'$. It maps onto the torus $\mathbb C/(\mathbb Z+\mathbb Z v)$: the paths have endpoint displacements $1$ and $v$, so their sum, parametrized on a square with opposite sides identified, is homotopic on the torus to the linear map of degree one. The area of any compact planar set projecting onto this torus is at least its fundamental area $\Delta$, by partitioning into fundamental parallelograms. Let $e$ decrease to zero, using continuity from above of area for bounded decreasing neighborhoods.

In particular when $g=0$ the attractor $K'$ has positive area. Its depth-$`k`$ cover comprises $Y_k$ translates of $q^{-k}K'$, so $Y_k\ge r^{2k}$. The chain proof at $g=0$ also shows $K$ is connected. It is path connected by the finite connected cylinder covers of arbitrarily small diameter; the preceding area argument suffices without this extra fact. For $r<\sqrt2$, separation $g>0$ is impossible: one point from each of $2^n$ depth-$`n`$ pieces gives that many points in a bounded disk at mutual distance at least $g r^{1-n}$, contrary to area packing as $n\to\infty$. Continuity in $q$ of $K$ in Hausdorff distance, from uniform geometric tails locally on $|q|>1$, gives $g=0$ also when $r=\sqrt2$.

For **any** $g$, and each integer $n\ge1$, one has the finite bound
```math
   Y_k^{1/k}\ \ge\left[\frac{\Delta}
     {\pi(3Dr^{-n}+(1+a)g)^2}\right]^{1/n}.                       \tag{2}
```
Take a maximal subset of the inverse-power depth-$`n`$ words whose values have pairwise distances greater than $2Dr^{-n}$. Denote its size by $J$. Its disks of radius $2Dr^{-n}$ cover all depth-$`n`$ word values. Each infinite tail has magnitude at most $Dr^{-n}$. Thus the neighborhood in the area argument is covered by $J$ disks of radius $3Dr^{-n}+(1+a)g$, giving the lower bound on $J$. Concatenations of these selected length-$`n`$ blocks all give distinct values: the first differing block separates them by more than the entire possible tail difference, whose diameter is at most $Dr^{-n}$ in its coordinates. Hence $Y_{nt}\ge J^t$ for each $t$. Submultiplicativity $Y_{k+l}\le Y_kY_l$ implies $Y_k^{1/k}\ge J^{1/n}$ for every $k$, proving (2).

For an explicit uniform choice suppose $\sqrt2<r_0\le r\le r_1$, $\Delta\ge\tau>0$, $a-1/r\ge u>0$ and $1-a\ge v>0$. Put $D_0=2/(1-r_0^{-1})$ and $B=(2+r_0^2)/2>2$. Choose $n$ such that
```math
     \tau (r_0^2/B)^n>16\pi D_0^2,\qquad g_0=\tfrac12 r_1^{-n}.
```
If $g\le g_0$, then $(1+a)g\le D r^{-n}$, and (2) gives $Y_k>B^k$. If $g>g_0$, choose $L$ with $D_0 r_0^{-L}<\min(u,vg_0)/4$ and use (1). The smaller of $B$ and $2(1-2^{-L})^{-1/L}$ exceeds two, independently of the degree of any algebraic source. The area branch bounds the number of different values. The separated branch also controls the largest atom.

## Two rows of the original powers

Let $z$ be an expanding conjugate of an algebraic unit $\alpha$, choose $b\ge2$, and retain the rows $i,j$ with $0\le i<j<b$. Substitute $q=z^b$ and $c=z^{i-j}$ above. Dividing the resulting binary sum by $z^j$ gives exactly the two rows in the theorem, so all inequalities transfer to the algebraic sums. The two directions span a plane precisely when $z^b,z^{j-i}$ are not both real. If $|\sin\arg(q)|\ge\sigma>0$, one has $\Delta\ge a\sigma/(1+r)$ at every such offset, by $|\sin t|\le|\sin s|+|\sin(s-t)|$. Thus a single nonreal direction for the row stride, quantitatively away from the real line, can give the compact-set estimate for all offsets separated by a fixed fraction of $b$ from both ends.

If the expanding conjugates consist of just $z,\bar z$, their total log modulus is $2\ln|z|$. Minkowski lattice counting puts the two-row support below $C_\alpha(1+bk)^{\deg\alpha}r^{2k}$. Consequently $g=0$ and $\Delta>0$ give the exact limiting log support per column $2\ln r$ for **these two rows**, including all $1<r\le\sqrt2$. [Lattice counting and path bounds on selected expanding places](../2026-12-13/the-measure-window-for-a-first-extra-equality-after-five-degree-squares.md#a-finite-relation-forces-a-path-and-absence-of-a-relation-gives-distinct-sums)

A genuinely nonreal example in the transition range is $P=X^4-X+1$ with stride $b=3$ and offsets $0,1$. The polynomial is irreducible modulo two and has no real roots. Its house squared is the largest real root of the products polynomial $\prod_{i,j}(X-\alpha_i\alpha_j)$: the pair of maximal modulus includes its complex conjugate. It lies in $(7/5,141/100)$, as the exact checks below verify. Thus $\sqrt2<|z|^3<2$ for a largest conjugate $z$ and $c=1/z$ is nonreal. The two retained rows have support at least $(2+\eta)^k$ for some fixed $\eta>0$ at every width, exceeding the maximal single-row exponential rate. No real embedding is available.

```gp
{
P=x^4-x+1; U=polresultant(subst(P,x,y),y^4*subst(P,x,x/y),y);
if(!polisirreducible(Mod(1,2)*P)||polsturm(P)!=0,error("quartic"));
if(polsturm(U,[7/5,141/100])!=1||polsturm(U,[141/100,+oo])!=0,error("house"));
if((7/5)^3<=2||(141/100)^3>=4,error("transition"));
}
```

The planar hypothesis matters in the transition range. At the positive degree-ten Salem number $\alpha$ between $1.17$ and $1.18$, take the same $b=3$ and two offsets. Here $\sqrt2<\alpha^3<2$ and the total support is at most $C_\alpha(1+3k)^{10}(\alpha^3)^k$ by the one expanding real place. A lower base greater than two fails there. [Degree-ten source and elementary enclosure](lifting-two-row-sums-and-attaining-four-exceptional-offsets.md#seven-exceptions-at-arbitrarily-large-composite-strides)

At a prime $p$ with a scalar root $x$ of the minimal polynomial of $\alpha$, all the word and fiber counts transfer to $x$ whenever $p>(2k)^{\deg\alpha}M(\alpha)^{bk}$. Any nonzero signed comparison in the two rows then has nonzero integral norm of smaller magnitude than $p$. At fixed source and stride this includes every original width $bk\le\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ for all sufficiently large reducing primes. Completely split primes with eligible order have positive density in each sufficiently large dyad for that source. [Simultaneous finite-prime transfer and order sieve](lifting-two-row-sums-and-attaining-four-exceptional-offsets.md#sharpness-at-reciprocal-sources)
