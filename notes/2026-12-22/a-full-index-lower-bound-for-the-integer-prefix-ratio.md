# A full index lower bound for the integer prefix ratio

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, $H=\ln M(\alpha)$, $q\ge2$ an integer and $\beta=\alpha^q$. Write $`A_k(u)`$ for the distinct subset sums of $1,u,\ldots,u^{k-1}$ and $`Y_k(u)=|A_k(u)|`$. Set

~~~math
       O=\mathbb Z[\alpha],\quad L=\mathbb Z[\beta],\quad I=[O:L],
       \qquad F_q=\prod_{\sigma:\mathbb Q(\alpha)\hookrightarrow\mathbb C}
                          \left(\sum_{r=0}^{q-1}|\sigma\alpha|^r\right).
~~~

Use $I=+\infty$ if the fields differ. For each integer $`0\le l<q`$,

~~~math
     \boxed{\displaystyle
       \liminf_{m\to\infty}
        \frac{Y_{qm+l}(\alpha)}{Y_m(\beta)}
                  \ \ge\ I e^{lH} F_q .}                              \tag{1}
~~~

In particular $`F_q>q^d`$ by arithmetic and geometric means, the unit condition and at least one conjugate off the circle. If the [integer prefix ratio](a-bounded-cardinality-ratio-or-exponential-growth-at-one-fixed-stride.md#why-the-prefix-condition-gives-stabilization) is at most $C$ infinitely often at a fixed $q\ge136$, each fixed unit extracted there satisfies

~~~math
             C\ge I e^{(q-1)H}F_q>I q^d .
~~~

Indeed all its prefixes satisfy the bound, including the last prefix before the denominator increases. The degree is therefore strictly below $\ln C/\ln q$. The bound also applies with the smaller index $[O:\mathbb Z[\alpha^b]]$ in place of $I$ for any $b\mid q$, since the intermediate order contains $L$.

The [finite-width index estimate](../2026-12-21/the-index-of-a-powered-order-in-ordinary-binary-sums.md) is uniform as the unit varies and uses truncated invariant factors. Here the unit stays fixed. The [balanced cover argument](bounded-covers-by-balanced-signs-force-a-finite-list-of-units.md#the-lattice-obstruction-and-the-volume-comparison) obtains a volume bound on the limiting sets in every residue. For ordinary cardinalities a set can have a large limit while occupying few lattice points. We compare the **densities at each level** in every output residue. Only the other rows are used to adjust the residue, preserving the whole counting measure of a chosen row.

## One row with positive mass

It suffices to work on a subsequence along which the ratio in (1) is bounded and converges to its lower limit. Write $`B_m=A_m(\beta)`$. The complete word contains $`B_m+\alpha B_m`$. If $\alpha\notin\mathbb Q(\beta)$ the latter has size $`|B_m|^2`$, impossible since $`|B_m|\to\infty`$. Thus $I$ is finite and $\ln M(\beta)=qH$.

Let $S$ be multiplication by $\alpha$ on the real embedding space, using a plane for each complex conjugate pair. Write $T=S^q$ and split the space into contracting, neutral and expanding blocks denoted by $-,0,+$. Let $\nu$ be the real dimension of the neutral block. Use the normalization

~~~math
    D_m(x_-,x_0,x_+)=(x_-,x_0/m,T_+^{1-m}x_+),\qquad
    v_m=\mathop{\mathrm{covol}}(D_m L)
                      =\mathop{\mathrm{covol}}(L)m^{-\nu}e^{-(m-1)qH}.
~~~

The [single-row comparison (1)](../2026-12-09/when-one-binary-lane-fills-a-positive-fraction-of-its-embedding-box.md) with $g=\beta$ and $a=\alpha$ gives $`v_m|B_m|\gg_{\alpha,q,C'}1`$ when $`|B_m+\alpha B_m|\le C'|B_m|`$. This is the only positive mass input and works also when there are neutral conjugates.

Use the lattice $L'=\alpha^{q-1}L$ of the last row to separate the output residues. Multiplication by $\alpha^{q-1}$ preserves $O$ and has absolute determinant one, so $[O:L']=I$ and $`\mathop{\mathrm{covol}}(D_m L')=v_m`$.

All the sets under consideration stay bounded after applying $`D_m`$, by geometric summation and the neutral normalization. Both scaled lattices $`D_m L`$ and $`D_m L'`$ have fundamental cells of diameter tending to zero. Indeed multiply each fixed basis by $T^{\lfloor m/2\rfloor}$, preserving the respective lattice, and then apply $`D_m`$. Extract a subsequence on which $`D_m B_m`$ converges in Hausdorff distance to a compact set $V$, and the following measures converge weakly,

~~~math
    v_m\sum_{u\in B_m}\delta_{D_m u}\longrightarrow f\,dx,
    \qquad
    v_m\sum_{u\in A_{qm+l}(\alpha)\cap(c+L')}
               \delta_{D_m u}\longrightarrow g_c\,dx
                         \qquad(c\in O/L').
~~~

Here $`0\le f,g_c\le1`$ almost everywhere. For each sum replace every mass by volume on the corresponding fundamental cell in its lattice translate. The cells have disjoint interiors within each sum and lie in a fixed bounded set. The replacement changes integrals of continuous test functions by $o(1)$. In particular $\int f>0$ and $f$ vanishes almost everywhere off $V$.

## Residue adjustment with the last row untouched

Write $R$ for the identity on the contracting and neutral blocks and $`T_+`$ on the expanding block. Then $`D_m A_{m+1}(\beta)`$ has Hausdorff limit $RV$. Indeed in passing from $m$ to $m+1$ keep the first $m-k$ bits and shift the last $k=\lfloor\sqrt m\rfloor$ bits up one position, leaving a free bit in the gap. The contracting change tends uniformly to zero, the neutral change is $O((k+1)/m)$, and on the expanding side the last $k$ contributions are exactly multiplied by $`T_+`$. The earlier normalized contributions tend uniformly to zero by geometric decay. Deleting the gap bit proves the reverse approximation.

Put $`M_r=S^r R^{\mathbf 1_{r<l}}`$ for $`0\le r<q`$. Row $r$ is $`\alpha^r A_{m+\mathbf 1_{r<l}}(\beta)`$, with normalized limit $`M_r V`$. In particular the last row is always $`\alpha^{q-1} B_m`$ and lies in $L'$.

For each $c\in O/L'$ and each

~~~math
                         y\in\sum_{0\le r\lt q-1} M_r V
~~~

there are sums from these other rows in $c+L'$ with normalized values tending to $y$. First approximate $y$ without the congruence. The nonnegative powers of $\alpha$ generate $O$ additively and the positions in the last row contribute zero modulo $L'$. On each other row the classes are periodic because multiplication by $\beta$ is invertible on $O/L'$. Thus a fixed number of full periods in the middle of these rows supplies, by binary sums, every residue. Indeed each generator can be repeated up to its additive order. Reset those bits to reach $c$ after fixing all other contributions. The change tends to zero after normalization.

Adding the untouched last row to any such sequence of sums gives a subset of the output in $c+L'$. Passing to the weak limits gives, for every such $y$,

~~~math
              g_c(x)\ge f(S^{1-q}(x-y))
                                    \quad\text{for almost every }x.   \tag{2}
~~~

The absolute determinant of $S$ is one.

## Comparing all density levels

For $t>0$ let $`E_t`$ be the density-one points of $`\{f>t\}`$ and $`G_{c,t}`$ those of $`\{g_c>t\}`$. Thus $`E_t\subseteq V`$, since $V$ is closed. Even though the exceptional set in (2) can depend on $y$, each fixed translation gives an inclusion of density-one points with no exceptions. Invertible linear maps preserve density-one points by comparison of balls and ellipsoids. Consequently

~~~math
              G_{c,t}\supseteq S^{q-1}E_t+\sum_{0\le r\lt q-1}M_r V
                         \supseteq\sum_{r=0}^{q-1}M_r E_t .
~~~

For a compact $`E\subseteq E_t`$ use the [blockwise symmetrization proof of (8)](bounded-covers-by-balanced-signs-force-a-finite-list-of-units.md#the-lattice-obstruction-and-the-volume-comparison). It applies to any list of blockwise similarities. Replacing each fibre over the other blocks by a centered ball of equal volume preserves volume in each summand and cannot increase the sum volume by Brunn–Minkowski on the fibres. After all blocks, the summands are images of one common symmetrized set by the positive block scales of the $`M_r`$. Using the same point in every summand gives

~~~math
       \left|\sum_r M_r E\right|
       \ge |E|\prod_{\sigma}\sum_{r=0}^{q-1}
               |\sigma\alpha|^{r+q\mathbf 1_{r\lt l}\mathbf 1_{|\sigma\alpha|>1}}
       = |E| e^{lH}F_q ,
~~~

where bars on sets denote volume. At an expanding conjugate the exponents are exactly $l,\ldots,q+l-1$ in some order.

Take compact subsets approaching the volume of $`E_t`$. By the Lebesgue density theorem, $`|\{g_c>t\}|\ge e^{lH}F_q |\{f>t\}|`$. Integrate over $t>0$ and sum over all $I$ output residues. Dividing by $\int f$ proves (1).
