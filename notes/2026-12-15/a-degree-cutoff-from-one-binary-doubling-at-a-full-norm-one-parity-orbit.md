# A degree cutoff from one binary doubling at a full norm-one parity orbit

Let $P$ be monic reciprocal of degree $d=2m$, with irreducible reduction modulo two. Suppose that the class of $T$ modulo $(2,P)$ has order $T_0=2^m+1$. For a complex root $\alpha$ of $P$, let $A_n$ be the set of sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$ and let $K_n=|A_n+A_n|/|A_n|$. At every width $n\ge T_0$,

~~~math
                            K_n>\frac{3}{16}\,2^d.                       \tag{1}
~~~

Thus **one measurement** $K_n\le W$ at one full parity period or later gives $d<\log_2(16W/3)$. There is a sharper bound at smaller binary growth rates. For example, if $n=T_0$, $K_n\le2^{54}$ and $(\log |A_n|)/n\le (\log 2)/3$, then $d\le54$. Here and below unmarked logarithms are natural. Existing estimates give a sharp asymptotic threshold for bounded doubling across all polynomials. Equation (1) gives the width, error and constants explicitly for this parity family. [Sharp asymptotic doubling threshold](../2026-12-14/the-sharp-degree-cutoff-for-bounded-two-row-growth.md)

## The parity classes of the doubled set

Put $q=2^m$ and identify $V=\mathbb Z[\alpha]/2\mathbb Z[\alpha]$ with $\mathbb F_{q^2}$. The powers in the first period enumerate $`U=\{u:u^{q+1}=1\}`$. For $v\in V$ let $w(v)$ be the smallest number of distinct elements of $U$ that sum to $v$. Define

~~~math
       J_m(t)=\sum_{v\in V}t^{w(v)},\qquad
       t_n=\max\left(\frac12,\exp\left[-\frac{\log |A_n|}
                               {T_0\lfloor n/T_0\rfloor}\right]\right).
~~~

Then $K_n\ge J_m(t_n)$. To see the elementary $t=1/2$ bound first, fix a representation of $v$ using a set $S$ of sites in the first period and let $A_{-S}$ use the remaining sites among all $n$. Every $a\in A_{-S}$ produces the distinct element $2a+\sum_{i\in S}\alpha^i$ of $A_n+A_n$, which reduces to $v$. Deleting the sites loses a factor of at most $2^{|S|}$ in support. Taking a shortest representation and summing over the disjoint parity classes proves the bound.

For the exponential term choose a uniform endpoint in $A_n$ and its lexicographically first representing binary word $B$. Set $h_i=H(B_i\mid B_0,\ldots,B_{i-1})$, using entropy in nats. These site costs are nonnegative and sum to $s=\log |A_n|$. The restriction of a chosen word to the complement of $S$ is lexicographically first for its partial endpoint. The entropy chain rule on that complement gives $\log |A_{-S}|\ge s-\sum_{i\in S}h_i$. [Lexicographic restrictions and the entropy chain rule](../2026-12-12/what-one-ordinary-doubling-reveals-about-the-rank-of-local-binary-returns.md#reserving-a-cube-while-keeping-the-other-endpoints)

In each nonempty layer $w(v)=j$, choose a uniform $v$ and one shortest representation. Rotate its sites uniformly around the period and choose a uniform full period among the first $\lfloor n/T_0\rfloor$ periods. The resulting target remains uniform on the layer, since multiplication by elements of $U$ permutes the layer. Each site in those full periods is selected with probability $j/(T_0\lfloor n/T_0\rfloor)$. Jensen's inequality applied to the exponential of the negative deletion cost now bounds the mean size of the corresponding parity classes of $A_n+A_n$ below by $|A_n|\exp[-js/(T_0\lfloor n/T_0\rfloor)]$. Sum over layers and combine with the $1/2$ bound.

## The generating function across the degrees

Write $J_m(t)=N_0+N_1t+N_2t^2+N_3t^3$. Every syndrome has a representation of weight at most three by the covering-radius theorem for binary Zetterberg codes, whose parity-check columns are precisely $U$. The coefficients are

~~~math
 N_0=1,\quad N_1=q+1,\quad
 N_2=\frac{q(q+1)}2-\mathbf1_{m\ \mathrm{odd}}(q+1),\quad
 N_3=q^2-N_0-N_1-N_2.
~~~

Indeed a sum $v=a+b$ of two distinct elements of $U$ is nonzero and determines $ab=v/v^q$. It determines the unordered pair as the roots of a quadratic. Such a pair sums to a member of $U$ precisely when its ratio is a primitive cube root of unity. This follows by expanding $(a+b)(a^{-1}+b^{-1})=1$. The overlap with $U$ is therefore all of $U$ for odd $m$ and empty for even $m$. This also handles $m=1,2$, where some top layers are empty. [Yan and Xiong, covering radius of generalized Zetterberg codes](https://arxiv.org/abs/2510.25295)

Let $L_b(z)=bz/(1-bz)$ and $O_b(z)=bz/(1-b^2z^2)$. The exact ordinary generating function is

~~~math
 \sum_{m\ge1}J_m(t)z^m
 =t^3L_4+(1-t^3)L_1+(t-t^3)(L_2+L_1)
       +(t^2-t^3)\left(\frac{L_4+L_2}{2}-O_2-O_1\right),
~~~

where all functions on the right are evaluated at $z$. For $0<t<1$ the term from the pole at $1/4$ contributes $(t^2+t^3)4^m/2$. The remainder is strictly positive at each coefficient. In fact it is

~~~math
 1-t^3+(q+1)\big(t-t^3-\mathbf1_{m\ \mathrm{odd}}(t^2-t^3)\big)
       +\frac q2(t^2-t^3).
~~~

Taking $t=1/2$ proves (1). At $n=T_0$ with the stated rate bound we can use $t=2^{-1/3}$, for which $(t^2+t^3)/2>1/2$. Thus $2^{54}\ge K_n>2^{d-1}$ implies $d\le54$.

## Subgroups and incomplete periods

The pair count survives when the class of $T$ generates only a subgroup of the norm-one torus. Retain irreducibility modulo two and let $r$ be its order. Reciprocity gives $r\mid q+1$. Indeed inversion on the Frobenius orbit is its unique involution, the $q$-power map. Put $b=\min(n,r)$. The $\binom b2$ unordered pairs from the first $b$ sites have different nonzero syndromes by the same quadratic argument. Deleting each pair therefore gives

~~~math
       K_n\ge \binom b2
        \max\left(\frac14,\exp\left[-\frac{2\log |A_n|}
                                       {b\lfloor n/b\rfloor}\right]\right).
~~~

For the exponential bound take a uniform unordered pair of positions in one of the first $\lfloor n/b\rfloor$ blocks, chosen uniformly. If there is more than one block, each is a full period, so the target is uniform on the same set of pair syndromes. Each used site has selection probability $2/(b\lfloor n/b\rfloor)$. The deletion argument applies as above. For $b<2$ the bound is zero.

In particular fix an integer $I\ge1$. If the order has index at most $I$ in the norm-one torus and $n\ge r$, then $q+1\le Ir$ and $r(r-1)\le 8K_n$. Thus at a width with $K_n\le W$ the explicit degree cutoff for this entire family is

~~~math
       d\le 2\log_2\left(\frac I2(1+\sqrt{1+32W})-1\right).
~~~

For the unrestricted determinant problem, applying this cutoff would require a uniform upper bound on $K_n$ at a qualifying width for every candidate in this parity family, as well as an argument covering the remaining reductions modulo two. The rational function counts minimum subset sizes in the parity field. The inequality above transfers that count to the ordinary integral sumset in one direction.
