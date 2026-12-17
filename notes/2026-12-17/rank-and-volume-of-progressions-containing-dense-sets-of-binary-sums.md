# Rank and volume of progressions containing dense sets of binary sums

Fix $0<c_0\le C_0$ and $0<\delta\le1$. Let $p$ be prime, $c_0\log p\le m\le C_0\log p$, and $x\in\mathbb F_p^\times$ have order at least $m$. Write $S_m$ for the set of distinct subset sums of $1,x,\ldots,x^{m-1}$, $Y=|S_m|$ and $g=(\log Y)/m$. All logarithms are natural.

Suppose a translated progression $P=u_0+\sum_{j=1}^r [0,L_j-1]u_j$ meets $S_m$ in at least $\delta Y$ elements. Here the intervals contain integers and $V=\prod_j L_j$ is the volume of the presenting box. There exists $c>0$ depending only on $c_0,C_0$ such that

```math
                         r\log(2V)\ge c\delta^2m.                       \tag{1}
```

This holds whenever $g$ is sufficiently small and $p$ sufficiently large in terms of $c_0,C_0,\delta$, uniformly over all eligible multipliers and progressions. The box may have repeated images. For a proper progression $V=|P|$.

In the same range every $E\subseteq S_m$ with $|E|\ge\delta Y$ and every nonempty $F\subseteq\mathbb F_p$ satisfy, after possibly decreasing $c$,

```math
       \frac{|E+E|}{|E|}\ge \frac{c\delta^2}{g},\qquad
       |E+F|\ge\max\!\left\{
           \frac{\sqrt c\,\delta}{\sqrt g}\sqrt{|E||F|},\,
           \frac{c\delta^2}{g}\min(|E|,|F|)\right\}.                     \tag{2}
```

In particular choose two subsets $E_0,E_1\subseteq S_m$ independently with densities at least $\delta_0,\delta_1>0$. The sums formed from the selected endpoints of two consecutive blocks satisfy

```math
       |E_0+x^m E_1|\ge
       \frac{c\max(\delta_0,\delta_1)^2}{g}\min(|E_0|,|E_1|)
       \ge \frac{c\max(\delta_0,\delta_1)^2\min(\delta_0,\delta_1)}{g}\,Y .
                                                                         \tag{3}
```

The same inequality holds with any nonzero scalar in place of $x^m$. Its onset can depend on both densities. At two consecutive blocks the left side counts a subset of $S_{2m}$. Thus a bounded normalized mixed sumset for two fixed-density selections forces a positive exponential rate at the original width.

## From endpoint concentration to a relation on any set of visits

It suffices to exclude violations on sequences with $p\to\infty$ and $g\to0$. We use the all-prime dissociation bound at logarithmic width, which gives $g\gg_{C_0}(\log\log m/\log m)^3$ for large $m$. In particular every fixed power of $1/g$ is $o(m^\varepsilon)$ for every fixed $\varepsilon>0$. Also $Y\ge m$ because the $m$ individual powers are distinct. [Dissociation bound and width hypotheses](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

Let $S_{-i}$ be the support after deleting site $i$. Sample a uniform endpoint and its lexicographically first representative word. A restriction of such a word is the first representative of its own partial sum, by replacing that restriction if necessary. Shearer's inequality for the $m$ single deletions gives $\sum_i\log |S_{-i}|\ge(m-1)\log Y$. Both $S_{-i}$ and $S_{-i}+x^i$ lie in $S_m$. The total variation distance between the uniform law on $S_m$ and its translate by $x^i$ is therefore at most $1-|S_{-i}|/Y\le\log(Y/|S_{-i}|)$. Adding one uniformly selected power to a uniform endpoint changes its law by total variation at most $g$. This new distribution assigns $P$ probability at least $\delta-g$. Conditioning on the initial endpoint gives one translate of $P$ containing a fraction $\theta\ge\delta/2$ of the powers, eventually. [The power-step occupation inequality](../../research/lehmer-mahler-measure/how-often-powers-visit-a-fixed-rank-progression-at-every-prime.md#sets-with-many-additive-quadruples)

Assume $r\log(2V)<c\delta^2m$ for a constant $c$ to be chosen. Since $V\ge\delta Y$, we have $r=O_\delta(1/g)$. We may take $r\ge1$ since $Y\to\infty$. Put $k=2r+2$. For **any** $k+1$ visiting sites $j_0<\cdots<j_k$, choose coordinates in the translated box for each power. Integer combinations of their $k$ differences from the anchor, with coefficients in $[0,h]$, have at most $(2kh+1)^rV$ possible values. Indeed their coordinate ranges are contained in $[-kh(L_i-1),kh(L_i-1)]$. Take

```math
             h=\left\lceil[2(3k)^r V]^{1/(k-r)}\right\rceil .
```

Then $(h+1)^k>(2kh+1)^r V$. Subtracting two different coefficient tuples and dividing by $x^{j_0}$ gives a polynomial

```math
 G(T)=\sum_{i=1}^k a_i(T^{j_i-j_0}-1),\qquad
 G(x)=0,\qquad \log\|G\|_1\le b:=\log(2kh)
       \ll \log(2r)+\frac{\log(2V)}{r}.                                \tag{4}
```

Some $a_i\ne0$, and the positive exponents are all distinct, so $G$ is nonzero over the integers. Its actual monomials use only the selected sites after translation, including the anchor if its coefficient survives. In particular any lower bound on the spacing of selected sites holds for the surviving exponents. The $1/r$ in (4) comes from taking more than twice as many differences as there are box coordinates.

## Lifting on windows whose length depends on the height

An interval of length $D=\lceil4(k+1)/\theta\rceil$ contains $k+1$ visits. Otherwise partitioning the window into such intervals, including a final partial interval, would give at most $k\lceil m/D\rceil<\theta m$ visits for large $m$. Use (4) there and set $Q=\log p$. Uniformly for $d\le D$ we have

```math
 \frac{r d b}{m}
   \ll \frac{r^2\log(2r)+r\log(2V)}{\theta m}
   \ll c\delta+o_\delta(1).                                             \tag{5}
```

The error tends to zero along every such sequence. Since $m\le C_0 Q$, choosing $c$ small gives $Db<Q/4$, hence $`\|G\|_1<p`$. Its content and every individual nonzero coefficient have magnitude less than $p$. After removing the content, some primitive irreducible integer factor $P_0$ satisfies $P_0(x)=0$ modulo $p$. This reduction is nonzero as a polynomial by primitivity. Also $P_0\ne T$ since $x\ne0$. For a root $\alpha$, put $d=\deg P_0\le D$ and $H=\log M(P_0)$. Multiplicativity of Mahler measure, its lower bound one for nonzero integer polynomials, and $`M(G)\le\|G\|_1`$ give $H\le b$.

If $\alpha$ were a root of unity of order $t$, its minimal polynomial would divide $T^t-1$, giving $`m\le\mathop{\mathrm{ord}}_p x\le t\le 2\varphi(t)^2=2d^2`$. The last inequality follows by factoring $\varphi(t)^2/t$ over prime powers. This contradicts $d=O_\delta(1/g)$ for large $m$. Kronecker's theorem now gives $H>0$.

Put $T_0=\lfloor Q/(3H)\rfloor$, which is at least one and comparable to $Q/H$ by $Db<Q/4$. Every relation (4) formed inside a window of $T_0$ sites vanishes at $\alpha$. If it did not, the nonzero integer resultant of $P_0,G$ would be divisible by $p$ because their reductions share $x$. The complex product formula for the resultant bounds its absolute value by $`\|G\|_1^d M(P_0)^{\deg G}\le\exp(db+T_0H)<p`$. This includes the leading coefficient of $P_0$ when it is nonmonic.

For such a native relation, let $s$ be the gap between its two highest surviving exponents. There are at least two since $\alpha\ne0$. At each place of $\mathbb Q(\alpha)$ with $|\alpha|_v>1$, the leading coefficient $a$ satisfies $`|a|_v |\alpha|_v^s\le\|G\|_1`$ at an archimedean place and $|a|_v |\alpha|_v^s\le1$ at a finite place. Use the ordinary real or complex modulus, $|\ell|_v=1/\ell$ over a rational prime $\ell$, and local-degree weights divided by $d$. The weighted sum of $\log^+|\alpha|_v$ is $H/d$, including all expanding finite places. The contribution of $-\log|a|_v$ on any selection of places is at most $\log |a|$, by the product formula for this nonzero integer. Hence $sH/d\le b+\log|a|\le 2b$.

A window of $T_0$ sites therefore cannot contain $k+1$ visits mutually spaced by at least $L=\lfloor2db/H\rfloor+1$. Otherwise (4) on those sites would contradict the gap just proved. Choosing the leftmost uncovered visit each time covers all visits in the window by at most $k$ intervals of $L$ sites. Since $db/H\ge1$, summing over windows yields

```math
       \theta \le \frac{kL}{m}\left\lceil\frac m{T_0}\right\rceil
          \ll \frac{rdb}{mH}+\frac{rdb}{Q}.                             \tag{6}
```

By (5), the second term with its implied constant is at most $\delta/4$ for $c$ sufficiently small in terms of $c_0,C_0$ and for all sufficiently large terms of the sequence. As $\theta\ge\delta/2$, (5) and (6) give $H\ll c+o_\delta(1)$. Choose $c$ so that eventually $H<\min(\log 2/2,Q/(3m))$. The leading and constant coefficients of $P_0$ then have magnitude one, since both are bounded by $M(P_0)<2$. Thus $\alpha$ is a nontorsion algebraic unit.

Every signed word $W$ of width $m$ with $W(x)=0$ now vanishes at $\alpha$. Indeed the same resultant would have log absolute value at most $d\log m+mH<Q$, since $d=O_\delta(1/g)$. Conversely $W(\alpha)=0$ implies $W(x)=0$ by Gauss's lemma. All binary endpoint equalities consequently agree at the two multipliers. The native lower bound for distinct binary sums gives $g\gg\min(1,H)$, so $H\ll g$. But Dobrowolski's bound gives $H\gg(\log\log d/\log d)^3$ for large $d$, and at bounded degree the positive log measures are bounded away from zero. Since $d=O_\delta(1/g)$, these lower bounds exceed any fixed multiple of $g$ as $g\to0$. This proves (1). [Native binary growth bound](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#erasing-positions-from-prescribed-supports) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## Passing from progressions to arbitrary selections

Put $K=|E+E|/|E|\ge1$. We may assume $K\le1/g$, since larger $K$ already gives the first bound in (2). Cwalina and Schoen's linear-rank Freiman theorem gives a proper coset progression containing $E$, of rank at most $C K$ and size at most $|E|\exp(CK^4\log^2(2K))$, with absolute $C$. Here the logarithm of this size is at most $mg+o(mg)$ by the all-prime lower bound on $g$. The size is less than $p$ for large $m$, so its subgroup in the additive prime field is trivial. Properness makes the box volume equal its cardinality. Apply (1) to get $c\delta^2m\le CK(mg+o(mg))$, which yields the first inequality of (2) after adjusting $c$. [Cwalina and Schoen, Theorem 4](https://www.sciencedirect.com/science/article/pii/S0022314X12003046) · [Prime-field formulation with the size bound](https://arxiv.org/pdf/2005.02923#page=25)

For nonempty $F$, Plünnecke's inequality with base $F$ gives $|E+E|\le |F+E|^2/|F|$. In detail, there is a nonempty $F'\subseteq F$ with $|F'+2E|\le(|F+E|/|F|)^2|F'|$, and a translate of $2E$ lies in $F'+2E$. This gives the geometric-mean bound in (2). [Petridis, proof of Plünnecke's inequality](https://arxiv.org/abs/1101.3507)

For the bound involving the smaller set, write $s=\min(|E|,|F|)$ and $M=|E+F|/s$. We may assume $M\le1/g$. Since $\max(|E|,|F|)\le Ms$, we have $s\ge\delta Y/M$ and $|E\cup F|\le2MY$. The two applications of Plünnecke with bases $E,F$ give $|2E|,|2F|\le M^2s$. Thus $U=E\cup F$ has doubling at most $3M^2$. The same Freiman theorem places it in a translated progression of rank $R=O(M^2)$ and box volume at most $|U|\exp(O(M^8\log^2(2M)))$. Again this volume is less than $p$.

Enlarge the coordinate intervals to symmetric intervals about zero after translating the box. This increases its volume by at most $3^R$. Tao and Vu's Corollary 1.18 with $t=2$ contains the resulting progression in a 2-proper coset progression of rank at most $R$, at a further volume cost of at most $\exp(O(R^2\log(2R)))$. Its subgroup is trivial because its size is less than $p$. We obtain a translate of a box of volume $`V_*`$ with

```math
                        \log(2V_*)\le mg+o(mg).
```

All added logarithmic costs are bounded by fixed powers of $1/g$, which are $o(mg)$ in this regime. Two-properness means the coordinate map is injective even on the doubled box. Consequently the unique coordinate lifts of $E,F$ to integer sets $A,B$ satisfy $|A+B|=|E+F|$. [Tao and Vu, Corollary 1.18](https://arxiv.org/pdf/math/0701005#page=7)

Let $`d_*`$ be the affine dimension of $A+B$ over the rationals. Ruzsa's asymmetric dimension lemma gives $`Ms\ge\max(|A|,|B|)+d_*s-d_*(d_*+1)/2`$. Here $`d_*\le R=O(M^2)`$, and $s\ge\delta Y/M$ grows faster than every fixed power of $1/g$. Hence $`d_*\le M+o(1)`$. In particular $A$ has affine dimension $t\le M+o(1)$, since a translate of it lies in $A+B$. [Ruzsa, dimension bound for asymmetric sums](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2006.3/ICM2006.3.ocr.pdf#page=922)

Choose $t$ independent differences from one anchor in $A$ and $t$ coordinate rows on which their determinant $D$ is nonzero. If the box side lengths are $L'_j$, expansion of this minor gives $`|D|\le t!\prod_{j\text{ selected}}L'_j\le t!V_*<p`$. The last inequality follows from $t\le R$, $`\log(2V_*)\le mg+o(mg)`$ and $g\to0$. In the affine span of $A$, every original coordinate is an affine function of the selected coordinates with rational coefficients having denominators dividing $D$, by Cramer's rule. Reduce these functions modulo $p$ and compose them with the map from box coordinates back to the field. Letting the selected coordinates vary independently over their intervals gives a translated progression containing $E$ of rank $t$ and box volume at most $`V_*`$. Thus (1) gives $`c\delta^2m\le t\log(2V_*)\le(M+o(1))(mg+o(mg))`$. This proves the minimum-size bound in (2). For (3), use $E=E_0$, $F=x^m E_1$, then exchange the two sets after scaling by $x^{-m}$.

The mixed factor grows as $g$ decreases. It allows supports with $g\to0$ and independently selected adjacent blocks whose mixed sumsets grow faster than this lower bound. Excluding that case is still necessary for a uniform positive rate.
