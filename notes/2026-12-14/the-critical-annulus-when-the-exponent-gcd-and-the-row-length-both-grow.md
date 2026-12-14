# The critical annulus when the exponent gcd and the row length both grow

Fix the monic irreducible polynomial $Q$ of a nontorsion algebraic unit. Put $d=\deg Q$, $H=\ln M(Q)$, and let $u$ count its unit-circle roots, counting a conjugate pair twice. Let $P(T)=Q(T^h)$ be irreducible. At a prime $p$ with $P(x)=0\bmod p$, take the original width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Write $F$ for the fraction of all $p$ additive characters satisfying

```math
                \left|\sum_{j=0}^{a-1} e^{2\pi i\xi x^j/p}\right|\ge a-1 .
```

As $h\to\infty$ and $a/h\to\infty$, uniformly over the reducing roots of these polynomials,

```math
     -\ln F=aH+\frac{dh}{2}\ln h+\frac{uh}{2}\ln(a/h)
                    +O_Q(h+\ln a).                                      \tag{1}
```

In particular $-a^{-1}\ln F=H+(dh/(2a))\ln h+o_Q(1)$, including when the logarithmic term grows. If $a/h\sim c\ln h$ with $c>0$, the rate tends to $H+d/(2c)$. For $a/h=o(\ln h)$ it diverges. The ordinary subset-sum rate on the same progression is that of the fixed base $Q$ throughout this range, as shown below. When $Q$ has exponent gcd one, $h$ is exactly the exponent gcd of $P$. The formula uses the stated irreducible substitution even without this normalization. [Fixed-degree inverse-width count](counting-the-original-power-directions-with-bounded-total-angular-defect.md)

## One lattice for the residue classes of exponents

Put $D=dh$ and group the positions as $r+hk$, $0\le r<h$. Row $r$ has length $`n_r\in\{\lfloor a/h\rfloor,\lceil a/h\rceil\}`$, with $\sum n_r=a$. Each row follows the recurrence $Q$. Denote its companion matrix in consecutive-value coordinates by $A$, and its first-coordinate row by $\ell$. The first $D$ original powers, ordered in row blocks of size $d$, define the lattice

```math
  \Lambda=\mathbb Z^D+p^{-1}\mathbb Z\,(x^{r+hk})_{0\le r\lt h,\ 0\le k\lt d}.
```

It has covolume $1/p$. Multiplication by the original mark shifts the row blocks, taking a single $A$-step at the wrap. The corresponding integral operator $T$ has characteristic polynomial $Q(T^h)$, using the polynomial variable in this identity. Indeed this is the ordinary companion shift of a length-$`D`$ recurrence after permuting the coordinate order. It preserves $\Lambda$ and has $T^h$ equal to $A$ on each block. For $0\le j<D$, $T^j$ is a block permutation followed by powers $A^k$ with $k\le d$. In particular its Euclidean operator norm is bounded independently of $h$.

The Euclidean covering radius of $\Lambda$ is $O_Q(D^{3/2}p^{-1/D})$. Partition the unit cube into fewer than $p$ equal cubes with side at most $2p^{-1/D}$, which is possible throughout this regime. Two of the $p$ distinct lattice classes in it have a nonzero difference $v$ of length at most $`2\sqrt D\,p^{-1/D}`$. The rational vectors $v,Tv,\ldots,T^{D-1}v$ are linearly independent by irreducibility. Their lengths are $`O_Q(\sqrt D\,p^{-1/D})`$, so their parallelepiped bounds the covering radius as claimed. This is the fixed-polynomial companion-lattice argument with an explicit bound uniform in the radical degree. [Fixed polynomial and covering radius](the-outer-annulus-count-on-the-original-short-power-list.md)

For $n\ge d$ set $B_n=\sum_{k<n}(\ell A^k)^{\mathsf T}\ell A^k$. This matrix is positive definite, since the first $d$ rows read the initial coordinates. Uniformly in $n\ge d$,

```math
               \sqrt{\det B_n}\asymp_Q e^{nH} n^{u/2}.                 \tag{2}
```

In the root Vandermonde basis $B_n$ is the Gram matrix of the columns $(z^k)_{k<n}$, up to this fixed change of basis. Normalize the stable columns by one, the neutral ones by $n^{-1/2}$ and the expanding ones by $z^{-n}$. Their Gram matrix converges to a positive definite limit. The stable and expanding blocks are the Gram matrices of independent geometric sequences read forward and backward respectively. Their cross terms vanish by exponential decay from opposite ends; the cross terms with a neutral column are $O_Q(n^{-1/2})$. The neutral block tends to the identity by distinctness of the roots. Undoing the normalization proves (2). [Explicit geometric Gram determinants](the-outer-annulus-count-on-the-original-short-power-list.md#the-leading-constant-and-angular-sectors-at-a-fixed-unit)

## Matching volume bounds

For the lower count, use an unrestricted real start $v_r$ in each row and the joint ellipsoid

```math
                 \sum_{r\lt h}v_r^{\mathsf T} B_{n_r}v_r\le1/(2\pi^2).
```

Each start coordinate has magnitude at most $1/(\sqrt2\pi)<1/2$. Thus lattice points in this ellipsoid represent distinct characters. Their actual phases are the row readings modulo one. Since $1-\cos(2\pi t)\le2\pi^2 t^2$, their total real-part deficit is at most one. Its volume is $\kappa_D(\sqrt2\pi)^{-D}\prod_r(\det B_{n_r})^{-1/2}$, where $\kappa_D$ is the Euclidean unit ball volume.

For the upper count, write $z_j=e^{2\pi i\xi x^j/p}$ and $w=a^{-1}\sum_{j<a}z_j$. At a survivor $\sum_{j<a}|z_j-w|^2=a(1-|w|^2)\le2$. The directed edges joining adjacent sites in each row have maximum undirected degree two. Their total $\sum |z_{j+h}-z_j|^2$ is therefore at most eight. For $0\le k<n_r-1$ let $t_{r,k}$ be the centered lift in turns of $\xi(x^h-1)x^{r+hk}/p$. Since $|e^{2\pi i t}-1|\ge4|t|$ for $|t|\le1/2$, these real differences satisfy

```math
                              \sum_{r,k} t_{r,k}^2\le1/2.
```

For all sufficiently large $p$ the scalar $x^h-1$ is nonzero, since otherwise $p\mid Q(1)\ne0$. The first $d$ difference values of every row together give a lattice start for a permuted original frequency. On every fitting shift the carry $(Q(S)t_r)_k$ is integral. By convolution on each finite row extended by zero, the squared sum of all fitting carries in all rows is at most $`\|Q\|_1^2/2`$. Thus there are at most $a^{O_Q(1)}$ possible joint carry strings: only $O_Q(1)$ entries can be nonzero, and each has $O_Q(1)$ choices. This bound holds across the whole list, including when the number of rows grows.

For each attained string fix one representative. Subtract its real differences from those of all the other frequencies having that string. The resulting row sequences satisfy the exact homogeneous recurrence everywhere on their shorter rows. The squared sum of these differences is at most two. Their starts are distinct points of $\Lambda$ and belong to the ellipsoid

```math
                     \sum_{r\lt h} v_r^{\mathsf T}B_{n_r-1} v_r\le2.
```

This bounds the number of survivors by $a^{O_Q(1)}$ times the lattice count in that ellipsoid. In particular the interior positions in rows containing a carry are included in the dimension count.

Both ellipsoids have inradius at least $\exp(-O_Q(\lceil a/h\rceil))$ by the fixed companion norm and the sum defining $B_n$. At the double-logarithmic width, $\ln p\gg2^a$ and eventually $D\le a$. Hence $D$ times the covering radius of $\Lambda$ divided by either inradius tends to zero. Voronoi cells, or homothetic expansion and contraction by this ratio without the factor $D$, give a lattice count $p$ times each volume with relative error $o(1)$ even in these dimensions. Dividing the two count bounds by $p$ and using (2) gives

```math
   -\ln F=H\sum_r n_r+\frac u2\sum_r\ln n_r-\ln\kappa_D+O_Q(h+\ln a).
```

Passing from $n_r$ to $n_r-1$ in the upper estimate costs $O_Q(h)$ in the logarithm. Stirling's formula gives $-\ln\kappa_D=(dh/2)\ln h+O_Q(h)$, and $\sum_r\ln n_r=h\ln(a/h)+O(h)$, proving (1).

## Ordinary binary sums on the same positions

Write $Y_n(\beta)$ for the set of ordinary subset sums of the first $n$ powers of a root $\beta$ of $Q$. If $\alpha$ is a root of $P$ with $\alpha^h=\beta$, then $[\mathbb Q(\alpha):\mathbb Q(\beta)]=h$. The $h$ row subtotals are therefore independent coordinates in the basis $1,\alpha,\ldots,\alpha^{h-1}$ over $\mathbb Q(\beta)$. The count transfers exactly to the chosen prime for all sufficiently large widths here:

```math
                    |Y_a(x)|=\prod_{r\lt h}|Y_{n_r}(\beta)| .             \tag{3}
```

Indeed a nonzero resultant of $P$ and any signed word of degree below $a$ has magnitude at most $a^{dh}M(P)^{a-1}$. Here $M(P)=M(Q)$ and $dh\le a$ eventually, so this bound is less than $p$ on the given schedule. Any prime collision thus comes from native divisibility by $P$, and conversely. By subadditivity of $\ln|Y_n(\beta)|$, equation (3) gives $a^{-1}\ln|Y_a(x)|\to\inf_n n^{-1}\ln|Y_n(\beta)|$ whenever $a/h\to\infty$.

For instance take $Q=T^2-T-1$ with positive root $\varphi$ and $h$ a power of two. Both signs of $\varphi$ are nonsquares in its quadratic field because both have norm $-1$. Adjoin successive square roots. At every quadratic step the relative norm of either sign of the new root is minus the preceding root, so neither sign is a square at the next step. This proves irreducibility for every such $h$. The number $|Y_n(\varphi)|$ is bounded above and below by fixed positive multiples of $\varphi^n$. For the upper estimate the second embedding of every sum is bounded and the first lies in an interval of length $O(\varphi^n)$, so lattice packing suffices. For the lower estimate each successive binary list adjoins a translate of the preceding list by $\varphi^j$. Its largest gap remains at most one by induction, since $\varphi^j-\sum_{i<j}\varphi^i\le1$. The span is comparable to $\varphi^n$.

Consequently $\ln|Y_a(x)|=a\ln\varphi+O(h)$ for these examples, whereas (1) has the extra term $h\ln h$. They occur on the actual prime schedule at any prescribed growing widths $a$ with $a/h\to\infty$. Indeed the native binary partition at width $a$ is realized at eligible multipliers in every sufficiently large dyad with that prefix width. Since $P=T^{2h}-T^h-1$ is a signed word of degree below $a$, the realizing multiplier is a root of the required $P$. Thus even when all inputs use the same fixed base polynomial, the two exponential rates can differ by a prescribed positive constant or by an unbounded amount. [Realization at the prescribed prime width](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#one-prescribed-partition-at-the-actual-width)
