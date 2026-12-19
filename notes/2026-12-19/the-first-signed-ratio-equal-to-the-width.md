# The first signed ratio equal to the width

At the selected width $n$ test just one multiplier, the integer $n$ itself. Ask for a nonzero equality between a signed sum and $n$ times another signed sum. The first prefix where this is possible measures the degree contribution to the selection score within absolute factors, without a hypothesis on the limiting rate.

One such equality on a specified shorter prefix at **one index per interval** $[2^k,2^{k+1})$ of width exponents would prove uniform exponential growth. Even the weaker condition (4) below would suffice.

## The finite test

Use the [first doubling selection](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). At index $j$ put $n=2^j$. Use primes $2^{n^2-1}<p<2^{n^2}$ and multipliers $x$ of order at least $n^2$ modulo $p$. Denote by $A_b(x)$ the set of sums of subsets of $1,x,\ldots,x^{b-1}$ and set $D_b(x)=A_b(x)-A_b(x)$.

Let $d(x)$ be the least positive degree $k<n$ of an integer polynomial vanishing at $x$ modulo $p$ whose coefficients have sum of absolute values at most $2^{k+1}$. Use $n$ if the list is empty. Minimize the integer

~~~math
                     |A_n(x)|(2n)^{2d(x)}
~~~

and choose any minimizing pair. Write

~~~math
    S=\ln |A_n(x)|,\qquad d=d_j=d(x),\qquad t=2\ln(2n),\qquad
    f_j=\frac{S+td}{n},\qquad u_j=\frac{td}{S+td}.
~~~

Let $r_j$ be the first $1\le b\le n$ for which

~~~math
                 D_b(x)\cap n D_b(x)\ne\{0\},                         \tag{1}
~~~

with $r_j=n$ if there is no such prefix. The factor $n$ denotes scalar multiplication in the prime field. Equivalently, test when the map $(v,w)\mapsto v+nw$ on $A_b(x)^2$ first fails to be injective.

**Theorem 1.** For every sufficiently large $j$,

~~~math
                \boxed{\displaystyle c u_j\le r_j/2^j\le C u_j}        \tag{2}
~~~

with absolute positive constants uniform in all choices. More generally fix $1/2<\gamma\le B$ and replace $n$ in (1) by **any** reduced rational $a/e$ with

~~~math
                    n^\gamma\le\max(|a|,|e|)\le n^B .
~~~

The bounds hold simultaneously, with constants depending only on $\gamma,B$. Thus one can use the first such rational to appear or the first width by which all have appeared, capping both widths at $n$ whenever the list is nonempty.

Keep a sufficiently large fixed index $j_0$, then after keeping $i$ keep the first $j>i$ with $d_j\ge2d_i$, stopping if necessary. Call the resulting set $K$. The following are equivalent.

1. There is a constant $c_0>0$ such that for all sufficiently large primes $p$ and every $x$ of order at least $m=\lceil\log_2 p\rceil$, we have $|A_m(x)|\ge\exp(c_0m)$.
2. The series $\sum_{j\in K}(r_j/2^j)z^j$ stays bounded as $z$ increases to one.
3. We have $\sum_{j\in K}r_j/2^j<\infty$.

One may also sum over all sufficiently large indices. Indeed the [first doubling theorem and its estimate (4)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling) give both versions for $u_j$. Apply (2) and monotone convergence.

## An unconditional range of short prefixes

There is already a simultaneous existence result outside a quantified set of indices. For each fixed $1/2<\gamma\le B$, let $r_j^{\rm all}$ be the maximum of the capped first lengths over that rational range, with zero for an empty list. For all large $J$ and $1\le L\le J/2$,

~~~math
      \#\{J\le j<2J:r_j^{\rm all}> 2^j L/J\}
             \ll_B\frac{J}{L}\ln(f_J/f_{2J})
             \ll_B\frac{J\ln J}{L}.
~~~

Indeed [concatenating the chosen word](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling) gives $f_{j+1}\le f_j(1-u_j/4)$. Thus $\sum_{J\le j<2J}u_j\le4\ln(f_J/f_{2J})$. Apply the upper bound in (2), which depends only on $B$, and the bounds in (5).

In particular at all but $O_B(J/\ln J)$ indices in this interval, **every** rational in the range already occurs using the first $\lfloor n(\ln J)^2/J\rfloor$ powers. This statement includes the integer $n$ when $\gamma\le1\le B$. The exceptional set can still contain all the indices selected next.

## One test per interval of exponents

For $k$ sufficiently large let $J=2^k$. In $K\cap[J,2J)$ select a single $j$ maximizing $u_j$, skipping empty intervals. This choice can be made before testing (1), since comparing $S/(td)$ requires just a comparison of integer powers. At the selected $j$ with $n=2^j$ put

~~~math
                  b_k=\left\lfloor
                         \frac{n}{J\, k\,(\ln k)^2}
                                      \right\rfloor .                  \tag{3}
~~~

**Sufficient condition.** It would suffice to prove (1) at $b=b_k$ in every sufficiently late nonempty interval. It would even suffice to find one nonzero agreement

~~~math
 \begin{gathered}
       U(x)=a V(x)\ne0\pmod p,\qquad
           n^{3/4}\le |a|\le 2^n,\quad a\in\mathbb Z,
       \\ U,V\in\mathbb Z[T],\qquad
       \deg U\lt b_k,\quad \sum_i U_i^2\le b_k,\qquad
       \deg V\lt n,\quad \sum_i |V_i|\le 2^n .
 \end{gathered}                                                       \tag{4}
~~~

The coefficients are denoted by subscripts. Only the numerator has to be short. Both sufficient estimates remain open.

Indeed the lower bound argument below proves $u_j\ll b_k/n$ from (4), and (1) gives a special case. At most $J$ kept indices belong to the interval. The sum of $u_i$ over them is therefore $O(1/(k(\ln k)^2))$. Summing proves sufficiency. One can even replace $J$ in the denominator of (3) by the number of kept indices in the interval. Any fixed multiple of the resulting width works by the same argument. If growth fails then the least eligible length in (4), divided by $b_k$, is unbounded along these selections, using the same cap and replacing $b_k$ in both numerator conditions by the length being tested.

## Lifting and a norm bound for a short reading

By the [exact transfer of the selection score](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact), at every sufficiently large index there is a nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $d$ and log Mahler measure $h<0.4$. Its width-$`n`$ binary partition agrees with the finite one. We have

~~~math
             d=O(n/j),\qquad f_j\gg j^{-3},\qquad
             h\ll S/n,\qquad f_j\le h+\tfrac32 td/n .                 \tag{5}
~~~

Here the rate lower bound follows from the [unpriced minimum](ordinary-decreases-persist-at-every-later-width.md#the-ordinary-experiment). The last bound follows from $S\le nh+d\ln(2n)$, and we justify the bound for $h$ below.

In fact, for the native log count $L_b$ at every length,

~~~math
                        L_b\ge 0.54 b h.                              \tag{6}
~~~

Use the [collision lower estimate (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) and subadditivity of negative log collision probability. Thus $L_b/b\ge I(h)$ with $I(h)=\ln Z(1)-\ln Z(e^{2h})$ and $Z(y)=\sum_{m\in\mathbb Z}e^{-ym^2}$. By Hölder, $\ln Z$ is convex. Using $I(0.4)>0.34$ from the same estimate,

~~~math
         I(h)\ge\frac{e^{2h}-1}{e^{0.8}-1}I(0.4)
                    >\frac{0.68}{1.25}h .
~~~

A relation in (1), its rational variant with denominators cleared, or (4) holds also at $\alpha$. A nonzero value of the difference would have absolute norm divisible by $p$, but its log absolute norm is at most $O_B(dn+nh)=o(n^2)$ by the coefficient bounds and (5). A nonzero residue ensures the corresponding native value is nonzero.

Here is the estimate that permits heights below $n$. Let $U$ be an integer polynomial of degree below $b\le n$ with $\sum_i U_i^2\le b$. If $U(\alpha)\ne0$ then

~~~math
 \boxed{\displaystyle
    \ln|N(U(\alpha))|\le\frac d2\ln\frac{2nb}{d}
                        +4bh+\frac{2b}{n}d\ln(2n) .}                 \tag{7}
~~~

Write $V_m$ for the matrix of the first $m$ powers in the integral power basis of the order, $G_m=V_m V_m^{\mathsf T}$ and $`D_m^*=\frac12\ln\det G_m`$ for $m\ge d$. These numbers are nonnegative and nondecreasing, and

~~~math
                       D_{2n}^*\le 2nh+d\ln(2n).
~~~

Indeed multiply by the square matrix of the embeddings of the basis, whose absolute determinant is at least one by the nonzero integral discriminant. Hadamard's inequality on the resulting row Gram matrix even gives the bound with $\frac d2\ln(2n)$.

For $q=\lfloor n/b\rfloor$, one of the $q$ consecutive intervals of length $b$ starting at $n$ has left endpoint $m$ with $`D_{m+b}^*-D_m^*\le D_{2n}^*/q`$. Multiplication by $U(\alpha)$ in the power basis gives a matrix $M$ satisfying

~~~math
                 M V_m=V_{m+b}C,\qquad
                 \|C\|_{\rm F}^2\le mb ,
~~~

where the columns of $C$ are translates of the coefficient vector of $U$. The rows of $G_{m+b}^{-1/2}V_{m+b}$ are orthonormal. Consequently

~~~math
      \|G_{m+b}^{-1/2} M G_m^{1/2}\|_{\rm F}^2
          =\|G_{m+b}^{-1/2} M V_m\|_{\rm F}^2\le mb .
~~~

Apply the arithmetic-geometric mean inequality to the squared singular values and take the determinant. This gives

~~~math
           \ln|N(U(\alpha))|\le \frac d2\ln(mb/d)+D_{m+b}^*-D_m^*.
~~~

Use $m\le2n$ and $q\ge n/(2b)$ to prove (7). The argument averages the extra volume from the last $b$ columns before taking the determinant. It does not assume the powers are close to orthogonal.

## Proof of the two bounds for the first occurrence

Suppose $eU(\alpha)=aV(\alpha)\ne0$ is the lifted relation for (1) at length $b$, with coprime integers $a,e$ and $|a|\ge |e|$ after possibly exchanging the sides. The corresponding numerator $U$ has signed digits. By Bézout's identity $U(\alpha)$ is divisible by $a$ in the order. Thus

~~~math
            \gamma d\ln n\le d\ln|a|\le\ln|N(U(\alpha))|.
~~~

This argument works unchanged for (4) with $e=1$ and $\gamma=3/4$, since the numerator there already satisfies the sum of squares bound.

If $b\ge d j^4$, then $u_j\ll b/n$ follows directly from (5). Otherwise $\frac12\ln(2nb/d)\le\frac12\ln n+O(\ln j)$. The last two terms of (7) together are $O(b f_j)$ by (5). Consequently

~~~math
                  (\gamma-1/2)d\ln n\le O(d\ln j)+O(b f_j).
~~~

Absorb the first error to get $u_j\ll_\gamma b/n$. This proves the lower bound of (2), including the trivial case of the cap, and justifies the claim about (4).

For the reverse bound we may assume $u_j<1/3$, since the cap suffices otherwise. Thus $h\ge f_j/2$ by (5). If the ratio is absent at length $b$, all $|A_b(x)|^2$ ordered pairs give distinct values under $(v,w)\mapsto ev+aw$. This remains true at the lift. In the native order these values have representatives with coefficients in an interval of length at most $2n^B$ at each site. Hence

~~~math
              2 L_b\le bh+O_B(d\ln n).
~~~

For $b\ge d$ use the [power basis volume argument](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis). Add disjoint unit cells to the readings. The union lies in a translate of the coefficient zonotope scaled by $2n^B+1$ since the first $d$ columns give the power basis. The unscaled volume is at most $\binom bd^{1/2} b^{d/2}\exp(bh)$ by that argument. For $b<d$ the trivial $L_b\le b\ln2$ suffices.

By (6), $0.08 b h\ll_B d\ln n$. Apply this to $b=r_j-1$ if positive. Since $h\ge f_j/2$ and $1/n\ll u_j$ by the boundedness of $f_j$ and $d\ge1$, this proves the upper bound of (2).
