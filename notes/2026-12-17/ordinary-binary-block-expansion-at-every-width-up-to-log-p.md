# Ordinary binary block expansion at every width up to a multiple of log p

Fix $C_0>0$. At a prime $p$, write $S_m$ for the distinct subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$, $Y_m=|S_m|$, and $g_m=\log(Y_m)/m$. Assume $x\ne0$ and $`1\le m\le\min(\mathop{\mathrm{ord}}_p(x),C_0\log p)`$. For a constant $a>0$ depending only on $C_0$, put

```math
                  D(u)=\exp\!\big(a u^{-1/3}\log(1/u)\big).
```

At every sufficiently large prime, whenever $g_m$ is sufficiently small in terms of $C_0$, the following hold.

**Full blocks.** For every nonzero $q\in\mathbb F_p$ one has

```math
          \log\frac{|S_m+qS_m|}{Y_m}\ge D(g_m).                     \tag{1}
```

In particular, if $t\ge1$ and $`2^{t-1}m\le\min(\mathop{\mathrm{ord}}_p(x),C_0\log p)`$ then

```math
           \log Y_{2^t m}\ge\log Y_m+tD(g_m).                      \tag{2}
```

**Independently selected blocks.** Fix $0<\delta\le1$. Take $E_i\subseteq S_m$ with $|E_i|\ge\delta Y_m$ and arbitrary nonzero scalars $q_i$. With $b>0$ depending only on $C_0$, we have

```math
    |q_1E_1+\cdots+q_kE_k|
       \ge \delta Y_m (b\delta^2/g_m)^{\lfloor\log_2 k\rfloor}
       \quad\left(2\le k,\quad
       \log k\le\frac{\log(mg_m)}{100\log(2/g_m)}\right).            \tag{3}
```

Choosing $q_i=x^{(i-1)m}$ counts restricted ordinary sums of $k$ consecutive blocks. There is no order requirement at width $km$ in (3).

**Repeated selections.** Let $E\subseteq S_m$ with $|E|\ge\delta Y_m$, put $r_0=\lfloor b\delta^2/g_m\rfloor$, and let $N=\binom{r_0+k-1}{k-1}$. For $k\ge2$ such that $\max(\log N,\log k)\le\log(mg_m)/100$,

```math
                         |kE|\ge \tfrac12 |E|N .                    \tag{4}
```

Here $kE$ is a sum of $k$ copies of $E$. At fixed $k$ the factor is of order at least $g_m^{-(k-1)}$.

The small-rate and prime thresholds in (3) and (4) can also depend on $\delta$. They are uniform in the width, order, number of summands within the stated ranges, sets, and scalars. Throughout the proof, sums $jA$ allow $j$ independent choices, whereas $j\cdot A$ denotes scalar multiplication.

The earlier all-prime ordinary doubling result treats $A+A$ at $m=\lceil\log_2p\rceil$ and obtains a sharper degree estimate there. For the full blocks, the assertions here extend the small-doubling argument uniformly to shorter widths, transfer it to every scalar, and accumulate it on a single prime cycle. For the restricted blocks, the essential issue is that intermediate restricted sums can have very small density in the corresponding full support. [Ordinary doubling at the natural width](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md) · [Two dense selections and the rank–volume inequality](rank-and-volume-of-progressions-containing-dense-sets-of-binary-sums.md)

## A uniform degree estimate from one full-block sumset

Set $A=S_m$, $g=g_m$, $Q=\log p$ and $K=|A+A|/|A|$. We can work along sequences with $g\to0$ and $p\to\infty$, along which $m\to\infty$. The all-prime bound $g\gg_{C_0}(\log\log m/\log m)^3$ gives $g^{-1/3}\log(1/g)=O_{C_0}(\log m)$. Also $|A|\to\infty$ and $|A|=p^{o(1)}$. Thus $K\ge2-1/|A|$ by Cauchy–Davenport. If $\log K\ge m^{1/4}$, taking $a$ small enough already gives $\log K\ge2D(g)$. [All-width lower bound used here](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

Suppose $\log K<m^{1/4}$. We prove that some nontorsion algebraic unit of degree $O(\log K)$ gives the exact partition of all width-$`m`$ binary words. Let $w=c_1 Q/\log K$ for a sufficiently small absolute constant $c_1>0$ and set $B=\lfloor Q/w\rfloor$. Then $B=O(m^{1/4})$, $w\gg_{C_0} m^{3/4}$, and $m+B+1<2m$ eventually.

At width $v$, use the integer lattice $L_v$ of coefficient vectors whose polynomials vanish at $x$. It has determinant $p$. Among its primitive sublattices minimize $`\log\det M-w\,\mathop{\mathrm{rank}}M`$, resolving ties by highest rank, and write $V_v$ for the rational span of the minimizer. The elementary filtration lemma gives codimension at most $B$, and every nonzero vector in the orthogonal projection of $L_v$ off $V_v$ has length greater than $e^w$. The two padding maps inserting a zero at either end carry $V_v$ into $V_{v+1}$. If the codimensions remain positive on $[m,m+B+1]$, then at a consecutive equal pair the earlier space consists of the fitting shifts of a primitive polynomial $P_0$ of degree at most $B$, with $P_0(x)=0\bmod p$. Indeed the codimensions cannot increase once $V_v\ne0$, and equality forces $\dim(V_v+TV_v)=1+\dim V_v$. [Filtration, polynomial form, and integral evaluation](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

To exclude codimension zero, suppose $V_v$ is full at some such $v$. Then $M=L_v$. For a primitive dual vector $`u\in L_v^*`$, projecting $L_v$ onto $\mathbb R u$ gives spacing $`1/\|u\|_2`$. Comparison of the minimum at $L_v$ with its primitive kernel $L_v\cap u^\perp$ gives $`1/\|u\|_2\le e^w`$. By Banaszczyk's Euclidean transference inequality the covering radius of $L_v$ is at most $v e^w/2$. Each residue modulo $L_v$ consequently has an integral representative of maximum norm at most $v e^w$. [Banaszczyk, Theorem 2.2](https://doi.org/10.1007/BF01445125)

Take $J=2^j$ to be the smallest power of two at least $16m^2 e^w$. Translate any one fiber of evaluation on the integer cube $[0,J-1]^v$ by representatives of the $p$ residues. The resulting sets are disjoint and have at most $(J+2v e^w)^v$ points in total. Thus under independent uniform digits, the largest probability of an output is at most $p^{-1}(1+2v e^w/J)^v\le e/p$. The support must have at least $p/e$ elements.

At width $m$ the support for these digits is $(J-1)A$, of size at most $|A|K^{4j}$. Here is a digit comparison proving this bound. For every $l\ge0$ the box of digits from zero to $2^{l+1}$ is the sum of twice the box through $2^l-1$ and the box through two. Use Ruzsa's triangle inequality with intervening set $2\cdot A$; central symmetry of $A$ gives

```math
                |2^{l+1}A|\le |2^l A|\, |4A|/|A|
                            \le K^4 |2^l A|.
```

In the first factor one has $(2^l-1)A-A$, a translate of $2^l A$; the second uses $2A+(2\cdot A)\subseteq4A$. The last inequality is Plünnecke's. Monotonicity and iteration give the asserted digit comparison. Splitting at $m$ bounds the width-$`v`$ support by $(|A|K^{4j})^2$. Since $j=(w+O(\log m))/\log2$, the logarithm of this last bound is at most

```math
        2mg+(8c_1/\log2)Q+O(\log m\log K)\lt Q/2
```

eventually for small enough $c_1$. This contradicts the lower bound $p/e$. The polynomial and the projection gap are therefore available at a consecutive equal pair.

A signed modular relation of width $m$ has norm at most $\sqrt m<e^w$ after padding, so it belongs to that polynomial space and is divisible by $P_0$. There is a nonzero such relation since $Y_m<2^m$. After stripping its lowest power of $T$, its extreme coefficients have magnitude one. A primitive irreducible factor $P$ of $P_0$ reducing to a polynomial vanishing at $x$ exists by integer factorization and primitivity, and differs from $T$ since $x\ne0$. Thus $P$ can be made monic with constant term $\pm1$. Its degree $d\le B$ satisfies $d^2=o(m)$, excluding a cyclotomic factor since a primitive root of order $h$ has $h\le2\varphi(h)^2$ and the modular order would divide $h$. Every signed relation at $x$ vanishes at a root $\alpha$ of $P$; conversely native relations reduce by Gauss's lemma. This proves the asserted exact partition.

Put $H=\log M(P)$. The uniform native binary growth estimate gives $g\gg\min(1,H)$, and hence $H\ll g$. Dobrowolski's bound $H\gg(\log\log d/\log d)^3$ at large degrees and finiteness at bounded degree give $\log d\gg g^{-1/3}\log(1/g)$. As $d=O(\log K)$, this yields $\log K\ge2D(g)$ with $a$ decreased if necessary. Ruzsa's triangle inequality and the central symmetry of $A$ give $|A+A|=|A-A|\le |A+qA|^2/|A|$, proving (1). [Native entropy bound and subadditivity](https://arxiv.org/abs/1510.04043) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For the iteration, $S_{2v}=S_v+x^v S_v$ and $Y_{2v}\le Y_v^2$, so $g_{2v}\le g_v$. On the small-rate range $D$ increases as its argument decreases. Applying (1) at $v=m,2m,\ldots,2^{t-1}m$ and adding the logarithmic increases proves (2), even when $t$ varies with the prime.

## One coordinate box for many restricted blocks

The rank–volume bound also applies for every $m\le C_0\log p$ with the stated order cutoff. To check uniformity below a fixed multiple of $\log p$, its proof uses the unconditional dissociation bound at precisely these widths, $Y_m\ge m$, and $m\le C_0\log p$ in its comparisons (5) and (6) and in the final resultant bound. None needs a lower bound on $m/\log p$. It follows that a translated rank-$`r`$ progression of box volume $V$ meeting $S_m$ in at least $\delta Y_m$ has $r\log(2V)\ge c\delta^2m$ on every sequence here, with $c$ depending only on $C_0$. [Rank–volume proof](rank-and-volume-of-progressions-containing-dense-sets-of-binary-sums.md#from-endpoint-concentration-to-a-relation-on-any-set-of-visits)

Write $Y=Y_m$, $L=\log Y=mg$ and $t=\lfloor\log_2 k\rfloor$. Keep just $2^t$ selections: their sumset has a translate in the original one. Denote these scaled sets by $A_i$ and the size of their sum by $Z$. If $Z>Yg^{-t}$ then (3) holds for $b\le1$. Otherwise put $U=\bigcup_i A_i$. For distinct indices, $|A_i+A_j|\le Z$. Also $|2A_i|\le Z^2/(\delta Y)$ by Plünnecke with base $A_j$. Thus

```math
             K_U=\frac{|U+U|}{|U|}
                 \le k^2\big(Z/(\delta Y)\big)^2 .
```

In the prescribed range $\log K_U\le2\log k+2t\log(1/g)+O_\delta(1)\le(\log L)/16$ eventually. The Cwalina–Schoen linear-rank theorem gives a coset progression containing $U$ up to translation, of rank $R=O(K_U)$ and size at most $|U|\exp(O(K_U^4\log^2(2K_U)))$. Taking a symmetric enlargement costs at most $3^R$. Tao–Vu's Corollary 1.18 supplies a containing $k$-proper coset progression of rank at most $R$, for an additional logarithmic size cost $O(R^2\log(2R)+R\log k)$. All these costs and $\log k$ are $o(L)$. Thus the subgroup is trivial since the size is at most $\exp(L+o(L))<p$. Its integer box has volume $V\le\exp(L+o(L))$. In this common box, the unique coordinate lifts of all the $A_i$ preserve every sumset cardinality using at most $k$ summands. This follows by injectivity on the $k$-fold box enlargement, removing the common translate before lifting. [Cwalina and Schoen, Theorem 4](https://www.sciencedirect.com/science/article/pii/S0022314X12003046) · [Tao and Vu, Corollary 1.18](https://arxiv.org/pdf/math/0701005#page=7)

Each lifted $A_i$ has rational affine dimension at least $c'\delta^2/g$. Indeed, if its dimension is $h$, select an invertible $h$-row coordinate minor of $h$ independent differences from one anchor. Its determinant has absolute value at most $h!V<p$, since $h\le R=O(L^{1/16})$. Within the affine span all coordinate functions can therefore be expressed modulo $p$ in those $h$ coordinates by Cramer's rule. Their original intervals give a translated rank-$`h`$ progression of volume at most $V$ containing $A_i$. Scale it by $q_i^{-1}$ and apply the rank–volume bound. [Coordinate projection in detail](rank-and-volume-of-progressions-containing-dense-sets-of-binary-sums.md#passing-from-progressions-to-arbitrary-selections)

Form a balanced binary tree of lifted sets by adding the two child sets at each vertex. The dimension $d$ of each such sum is at least $c'\delta^2/g$, since it contains a translate of any input below it. It is at most $R$. Ruzsa's asymmetric dimension lemma gives the size of the sum of child sets $A',B'$ as at least

```math
         \max(|A'|,|B'|)+d\min(|A'|,|B'|)-d(d+1)/2 .
```

Both child sizes are at least $\delta Y$, and $R^2=o(\delta Y)$ uniformly. Hence every level multiplies the minimum child size by at least $b\delta^2/g$ for a suitable $b>0$. Iterating through $t$ levels and reducing the final sumset proves (3). [Ruzsa, asymmetric dimension lemma](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2006.3/ICM2006.3.ocr.pdf#page=922)

For (4), suppose $|kE|\le |E|N$, since otherwise the result holds directly. Then $|2E|/|E|\le N\le L^{1/100}$. The same two progression theorems with $U=E$ yield a $k$-proper model of rank $O(L^{1/100})$ and logarithmic volume at most $L+o(L)$, using $\log k\le(\log L)/100$. Its lifted selection has dimension $d\ge c'\delta^2/g\ge r_0$, with $b$ small as above, and $d=o(|E|)$. Apply the higher sumset theorem of Matolcsi and Ruzsa to this one set in its affine span. For $k\ge2$ it gives

```math
       |kE|\ge\binom{d+k-1}{k-1}\big(|E|-(k-1)d/k\big)
                \ge\tfrac12 |E|\binom{r_0+k-1}{k-1}.
```

This proves (4). The replacement of the several inputs by copies of one set is needed for this application of the higher sumset theorem. [Matolcsi and Ruzsa, Theorem 1.5](https://arxiv.org/pdf/0810.1485#page=2)

Inequality (2) measures an increase per doubling of the width. Even a gain of $D(g_m)$ at every doubling permits growth linear in the width with a small positive slope: the model $\log Y_v=uv$ passes each such lower bound once $vu\ge D(u)$. A degree-independent lower bound on the slopes remains open.
