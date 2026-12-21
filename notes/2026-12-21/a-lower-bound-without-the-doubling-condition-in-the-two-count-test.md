# A lower bound without the doubling condition in the two-count test

At an $m$-bit prime $p$ take $y$ of multiplicative order at least $m$. Use natural logarithms. Put

~~~math
 B_t=\sum_{i=0}^{t-1}\{0,y^i\},\quad S_t=\ln |B_t|,
 \quad S=S_m,\quad s=S/m.
~~~

Write $R$ for the dimension over $`\mathbb F_p`$ of the functions $`g:B_m\to\mathbb F_p`$ with $g(0)=0$ preserving all equalities of two-term sums in $`B_m`$. In the [two-count test (1)](isolating-the-salem-case-by-two-counts-and-the-additive-rank.md) put

~~~math
                         T=R-\frac{2S-S_{2m}}{\ln m}.
~~~

**Theorem.** Fix an integer $k\ge1$. Uniformly at every prime and every such multiplier,

~~~math
  \boxed{\displaystyle
     |T-2k|\le\tfrac12\quad\Longrightarrow\quad
          s\ge (2\ln 2-o(1))\frac{\ln\ln m}{\ln m}.}                 \tag{1}
~~~

The same holds if $R$ is replaced by the codimension over $`\mathbb F_p`$ of the span of the differences of **single** binary words with equal reading. In fact an upper bound $T\le C$ for any fixed constant $C$ suffices in either version. No upper bound on $`|B_m+B_m|`$ or on an Abel defect is required.

We first bound the cost of adjoining the actual two-term equations to a lattice of relations. Below the threshold in (1) its determinant is smaller than $p$, so the resulting rational span still represents relations modulo $p$. The logarithmic degree estimate in the two-count test then rules out this range.

## The codimension before adjoining the equations

Fix $`0<\epsilon<2\ln2`$ and suppose along a sequence with $m\to\infty$ that

~~~math
               s\le(2\ln2-\epsilon)\frac{\ln\ln m}{\ln m}.            \tag{2}
~~~

Put $L=\ln(1/s)$ and $v=\ln\sqrt 2+L/2$, holding this threshold fixed across widths. For each $t$ let $`M_t`$ be the greatest-rank minimizing sublattice for

~~~math
 C_t=\min_{M\subseteq\Lambda_t}
          \{\ln\det M+v(t-\mathop{\mathrm{rank}}M)\},
 \qquad \Lambda_t=\{c\in\mathbb Z^t:\sum_{i\lt t}c_i y^i=0\}.
~~~

The determinant is covolume in the span, with value one at rank zero. Write $`h_t`$ for the codimension of $`M_t`$. By the [ordinary support comparison (1)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support) with digit bound one,

~~~math
                          C_m=S+O(S\ln L/L).
~~~

The [coordinate projection bound (3)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-low-threshold-activates-every-coordinate) gives $`\|P e_i\|^2\le2000s`$ for every coordinate, with $P$ the orthogonal projection off the span of $`M_m`$. Choose $`h_m`$ independent projected coordinates. Their volume is at least the covolume of $P\mathbb Z^m$, which is the reciprocal of the determinant of $`\mathbb Z^m\cap\mathop{\mathrm{span}} M_m`$ by completing a basis. Thus

~~~math
 \frac1{\det M_m}\le(2000s)^{h_m/2},
 \qquad C_m\ge h_m\left(v+\tfrac12(L-\ln 2000)\right).
~~~

The threshold term and the determinant each contribute half the leading logarithm. In particular

~~~math
                h_m\le(1+O(\ln L/L))\frac{S}{L}.                    \tag{3}
~~~

We also have $`C_{2m}\le2C_m`$ by taking two copies, and $`h_{2m}\le h_m`$. Indeed $`M_m`$ is nonzero by (3), and all its shifts from $0$ to $m$ belong to $`M_{2m}`$ by [inclusion of minimizing lattices](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#lattice-facts-and-enlarging-the-width). Each positive shift adds at least one dimension by shifting a vector with latest possible nonzero coordinate.

## Adjoining the actual equations

Let $\mathcal C$ be all rows of length $m$ with entries in $`\{-2,-1,0,1,2\}`$ and zero reading at $y$. Their codimension over $`\mathbb F_p`$ is $R$ by the [description of the equations](the-freiman-dimension-and-the-degree-at-small-abel-defect.md#the-dimension-of-the-actual-equations). Use here the original two-term dimension. The dimension for single differences is at least this large, so an upper bound on $T$ in that version implies the same upper bound for the original one.

Starting with $`M_{2m}`$, adjoin rows from the shifts by $0,\ldots,m-1$ of $\mathcal C$ whenever they increase the rational span, until all these shifts belong to the span. Denote the resulting lattice by $J$. It consists of modular relations. Each added row has norm at most $2\sqrt m$ and increases the covolume by a factor at most that norm, by orthogonal projection. There are at most $`h_{2m}`$ additions. Hence

~~~math
 \begin{aligned}
   \ln\det J
      &\le 2C_m+h_m\ln(2\sqrt m)
       \le o(m)+(1+o(1))\frac{S\ln m}{2L}
      \\ &\le (\ln2-\epsilon/2+o(1))m<\ln p .
 \end{aligned}                                                       \tag{4}
~~~

Here $L\ge\ln\ln m-\ln\ln\ln m-O(1)$ by (2). If the saturation $`\mathbb Z^{2m}\cap\mathop{\mathrm{span}}J`$ contained a point with nonzero reading, its image would be all of the additive prime group. Its index over $J$ would then be at least $p$, impossible by (4) since the saturation has determinant at least one.

Consequently the monic rational gcd $G$ of the nonzero rows of $\mathcal C$, viewed as polynomials, vanishes at $y$. For clarity, $`S<m\ln2`$ gives a nonzero binary difference. Trimming its initial zeros and choosing the sign gives a monic member $W$ with unit constant term. Thus $G$ is integral with unit constant term. In a Bézout expression for $G$ reduce all multipliers other than that of $W$ modulo $W$. Their degrees are then below $\deg W$, and the remaining multiple of $W$ has degree below $m+\deg W$. This places $G$ in the rational span of the stated shifts and hence in the saturation. Moreover $\deg G\le R$ since all rows are multiples of $G$ and reduction cannot increase the rank of their matrix.

## Applying the degree estimate

Now assume $T\le C$ with $C$ fixed. Since $`S_{2m}\ge S`$,

~~~math
                 R\le C+S/\ln m=o(m/\ln m).
~~~

Choose an irreducible monic factor of $G$ vanishing at $y$ and a root $\beta$ of that factor. Its degree $d$ is at most $R$. It is a nontorsion unit since a root of unity of order $q$ reducing to $y$ would have $q\ge m$ and degree $`\varphi(q)\ge q/(1+\log_2 q)`$. The latter bound follows by bounding the $i$-th distinct prime factor below by $i+1$ in the product for $q/\varphi(q)$.

All binary and ternary equalities at width $m$ lift to $\beta$ by divisibility, and the reverse implication follows by reduction. The [contracting volume bound and its converse](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $H=\ln M(\beta)\le s$. Since $2mH+d\ln(4m)=o(m)$, the norm of any nonzero binary difference at $\beta$ of length $2m$ has absolute value below $p$. Hence the length-$`2m`$ binary partition also transfers exactly.

These are the hypotheses used [after lifting in the logarithmic degree estimate](isolating-the-salem-case-by-two-counts-and-the-additive-rank.md#why-the-degree-becomes-logarithmic). That argument gives

~~~math
              (R-d)\ln m+d\ln(2d)\ll T\ln m .
~~~

In particular $`d\ll_C\ln m`$ for positive $C$, which we may assume by increasing it. Since $H\to0$, the degrees tend to infinity by finiteness at bounded degree and measure. Applying the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) as in the two-count test forces

~~~math
               s\ge H\ge\left(\tfrac94-o(1)\right)
                       \left(\frac{\ln\ln\ln m}{\ln\ln m}\right)^3 .
~~~

This contradicts (2), proving (1). The lower bound still tends to zero. The argument does not show that the same saturation holds at a fixed small positive rate.
