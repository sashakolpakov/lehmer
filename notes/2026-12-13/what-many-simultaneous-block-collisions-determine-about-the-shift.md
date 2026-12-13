# What many simultaneous block collisions determine about the shift

Let $x,y\in\mathbb F_p^\times$. Suppose the $w$ powers $1,x,\ldots,x^{w-1}$ give distinct sums for digits from zero to $b$. Write $A$ for their ordinary binary sum set, so $|A|=2^w$. Across $k$ equally spaced rows read the endpoint $\sum_{j<k}a_jy^j$, with $a_j\in A$ chosen independently. Denote the log support by $S$. Taking $y=x^w$ reads the original $kw$ consecutive sites, with no repeated digit positions.

If $S<kw\ln2$, form the monic gcd $G\in\mathbb F_p[Z]$ of all nonzero differences $\sum_{j<k}(a_j-a'_j)Z^j$ of input words with the same endpoint. Then $G(y)=0$, $G(0)\ne0$, and reduction modulo $G$ gives exactly the observed equality partition. The nonzero roots of $G$ in the algebraic closure are exactly the alternative shifts at which every observed collision persists. For $d=\deg G$,
```math
 1\le d\le\frac{S}{w\ln2},\qquad
 S\ge dw\ln\!\left[b-(b-1)
           \left(\frac b{b+1}\right)^{\lfloor k/d\rfloor}\right].              \tag{1}
```
In particular, for $k\to\infty$, $b/k\to\infty$ and $S=o(kw)$,
```math
 d\le(1+o(1))\frac{S}{w\ln(kw/S)}.                                          \tag{2}
```
On the near-maximal proper-prefix branch $w\sim\ln p/\ln b$ and $kw\sim\log_2p$, one has $k\sim\ln b/\ln2$. If $S\le(2-\epsilon)w\ln k$ for fixed $\epsilon>0$, eventually $G=Z-y$. All the actual row collisions then determine the shift uniquely, even if none occurs on any fixed number of consecutive rows.

## The gcd for all observed endpoints

A nonzero colliding difference exists because $|A|^k>e^S$. Single-row injectivity prevents its coefficients from all vanishing. The factor $Z-y$ divides every difference, and removing leading zero rows from a nonzero difference leaves another difference in the same collection after padding at the end. This proves the claims about $G(0)$ and $G(y)$. Divisibility by $G$ holds for each observed difference by definition and implies equality of the original endpoints by evaluation at $y$. The alternative shifts are characterized by the common-root criterion for a gcd. Its multiplicity at any such shift gives the number of successive Hasse derivatives, starting with order zero, at which all colliding pairs agree.

In the $d$-dimensional algebra $\mathbb F_p[Z]/G$ any $d$ consecutive powers of $Z$ are a basis, since $Z$ is invertible. Thus every consecutive batch of $d$ rows gives a proper digit-$`b`$ cube of dimension $dw$ in the quotient's additive group. In particular one batch gives $e^S\ge2^{dw}$; here $d<k$ as $G$ divides a nonzero difference of degree below $k$. Applying the proper-block expansion bound to $\lfloor k/d\rfloor$ disjoint batches gives (1). For $S=o(kw)$ the first bound implies $k/d\to\infty$. Uniformly over these batches the bracket in (1) is $(1+\lfloor k/d\rfloor)(1-O(k/b))$ when $k=o(b)$. Since $k/d\ge (\ln2)kw/S$, this proves (2) and its degree-one consequence. [Expansion by an injective digit grid](binary-growth-from-translates-of-a-proper-digit-prefix.md#expansion-by-a-single-block)

The gcd can be certified by at most $D-d+1$ actual colliding pairs, where $D=\lfloor S/(w\ln2)\rfloor<k$. Among words on the first $D+1$ rows alone a pair collides by pigeonhole, giving an initial nonzero polynomial of degree at most $D$. Add another pair whenever the current gcd differs from $G$. At each step its degree drops by at least one.

## The constraints already visible at one endpoint

Fix any fiber with at least $2^{kw}e^{-S}$ inputs, for example a largest fiber. If its size exceeds one, write its difference gcd as $Z^a H$ with $H(0)\ne0$ and $l=\deg H$. Then $H(y)=0$ and $l\ge1$. Every word of the fiber agrees in its first $a$ rows, and the remaining tails land in a single coset modulo $H$. The first $l$ tail coefficients are determined by the other tail coefficients and the coset, since $1,\ldots,Z^{l-1}$ are independent in the quotient. It follows that $a+l\le S/(w\ln2)$. More sharply, whenever $q=\min(b,\lfloor(k-a)/(2l)\rfloor)\ge1$,
```math
 S\ge aw\ln2+lw\ln\left(\frac{4^q}{\binom{2q}{q}}\right).                  \tag{3}
```
Indeed the fair full tape hits the fiber with probability at least $e^{-S}$. Fixing its first $a$ rows costs $2^{-aw}$. In the remaining tail select $2q$ disjoint batches of $l$ rows. In the additive group of $\mathbb F_p[Z]/H$ each batch gives a digit-$`q`$ proper list of $lw$ sites. Fourier inversion and Hölder bound the largest fair-bit atom by $(4^{-q}\binom{2q}{q})^{lw}$. To see this, on each batch the $`2q`$th Fourier moment counts equality of two sums of $q$ independent copies. Properness makes this agreement equivalent to equality of the two binomial digits at every site. The remaining sites can only decrease the peak by convolution. This proves (3). [Proper blocks and fair-bit concentration](../2026-12-11/how-much-ordinary-binary-growth-can-proper-wide-digit-windows-force.md#a-positive-conversion-to-ordinary-fair-bit-concentration)

Under the hypotheses of (2), $k-a\sim k$ and $l\le S/(w\ln2)$. Thus the nonzero shifts consistent with this one fiber lie among the roots of a polynomial of degree $l\le(2+o(1))S/[w\ln(kw/S)]$, using the central binomial estimate. The differences may all be formed relative to one fixed input in that fiber. Their evaluated row vectors also span a subspace of $\mathbb F_p^k$ of dimension at least $k-S/(w\ln2)$: an affine subspace of dimension $r$ projects injectively to some $r$ coordinate positions and meets $A^k$ in at most $2^{rw}$ points. The nonzero polynomial GCD bounds describe the joint content of these simultaneous relations, while the rank bound holds for any nonzero row multipliers.

## A rational-function description from selected minors

Allow arbitrary row multipliers $y_1,\ldots,y_k\in\mathbb F_p^\times$ and keep ordinary binary row width $w$. Suppose a prefix of length $m\ge w$ is digit-$`b`$ proper. For every observed colliding pair retain the vector of its $k$ signed row polynomials in $\mathbb Z[T]$, each of degree below $w$. Form the matrix of all such rows and let $r$ be its evaluated rank at $T=x$ over $\mathbb F_p$. Since the column vector of actual multipliers is in the right kernel, $r\le k-1$. If
```math
       (r+1)(w-1)\lt m,\qquad (r+1)!\,w^r\le b,                               \tag{4}
```
the row span $V$ over $\mathbb Q(T)$ has exactly the same rank $r$. Indeed every minor of order $u$ has degree at most $u(w-1)$ and integer coefficient sup norm at most $u!w^{u-1}$ by expanding the determinant and bounding one convolution factor in sup norm. The $(r+1)$-minors all vanish at $x$, hence vanish as polynomials by properness. At least one $r$-minor is nonzero at $x$, with the order-zero minor taken as one.

Write $v_j$ for the images of the coordinate vectors in $\mathbb Q(T)^k/V$. The reading $\sum_j P_j(T)v_j$ for binary row polynomials $P_j$ has precisely the observed equality partition. Every actual relation is included in $V$. Conversely, expressing a signed row in $V$ in terms of the chosen independent rows requires only the pivot minor as a denominator. It remains invertible at $x$ in the prime field, so the row evaluates into the modular row span and its reading vanishes there. In particular each $v_j$ is nonzero.

For $d'=k-r$, choose a complete flag generated by the $v_j$ and let $k_i$ be the number of columns entering its $`i`$th layer. Each $k_i\ge1$ and their sum is $k$. The exact support satisfies
```math
           e^S\ge\left(\prod_{i=1}^{d'}(1+k_i)\right)^w
                 \ge\big(2^{d'-1}(k-d'+2)\big)^w.                            \tag{5}
```
Modulo all lower flag layers, each of the $k_i$ rows in a layer still supplies $w$ vectors independent over $\mathbb Q$, namely $T^j v$ for $0\le j<w$. Given $t<w$ independent selected vectors, each row has at least $w-t$ choices extending them, so there are at least $\binom wt k_i^t$ independent subfamilies of size $t$. Choices independent in their projected layers remain jointly independent. Summing in $t$ and multiplying over the layers gives the first product in (5): a finite rational vector list has at least as many subset sums as independent indexed subfamilies by deletion and contraction. Moving entries toward the largest layer minimizes the product when all other layers have size one. [Subset sums and independent subfamilies](when-collisions-between-two-binary-blocks-determine-the-shift.md#exact-lifting-of-every-collision-across-the-two-blocks)

For $k\ge2$ and $e^S<(2k)^w$, (5) forces $d'=1$. One may impose (4) with $r+1$ replaced by $k$ before seeing any collisions. Take the signed complementary $(k-1)$-minors $C_1,\ldots,C_k$ of $k-1$ rows independent at $x$. Every $C_j(x)$ is nonzero: this vector spans the right kernel after evaluation, which is generated by the actual multipliers. All ratios $y_j/y_1$ are represented by $C_j(x)/C_1(x)$.

For equally spaced rows take $y_j=y^{j-1}$. Put $L=(k-1)(w-1)$, $B_1=(k-1)!w^{k-1}$ and $B_0=(k-1)!w^{k-2}$. If in addition $2L<m$ and $2B_0B_1\le b$, then all identities $C_{j+1}C_1=C_j C_2$ hold as polynomials, by evaluating at $x$ and using the coefficient one-norm and sup-norm bounds $B_1,B_0$ on every minor. Consequently for coprime $U,V\in\mathbb Z[T]$ of joint content one and a common nonzero $D(T)\in\mathbb Z[T]$,
```math
 C_j=D U^{j-1}V^{k-j},\qquad y=U(x)/V(x),\qquad
 \max(\deg U,\deg V)\le w-1,\qquad
 \max(M(U),M(V))\le\sqrt{(k-1)w}.                                           \tag{6}
```
Indeed reduce $C_2/C_1$ over $\mathbb Q(T)$. The first and last minor show that the common rational-function multiplier $D$ is polynomial by coprimality. Its coefficients are integral because the contents of $U$ and $V$ are coprime, by Gauss's lemma applied to the two endpoint minors. The same minors give the degree bound. On the unit circle, Hadamard bounds the modulus of a minor by the product of its row Euclidean norms. Integrating their logarithms and applying Jensen's inequality to their squares costs at most $\tfrac12\ln((k-1)w)$ per row by Parseval. Hence every nonzero minor has Mahler measure at most $[(k-1)w]^{(k-1)/2}$, and (6) follows because $M(D)\ge1$. The common gcd in the prime field in (1)–(3) does not require the stronger determinant budget (4). Its coefficients are allowed to vary with the field.

## An algebraic relation extracted on a stable block rank

There is a way to avoid the pair-product budget in (6). For $k\ge3$, (4) imposed through order $k$ and the slightly stronger observed size $e^S<(2k-2)^w$ suffice. The $(k-1)$-row prefix has support at most $e^S$, so (5) gives rational quotient dimension one both there and on the $k$ rows. Both placements of the $(k-1)$-row relations, topped or tailed by a zero row, are relations on the full $k$ rows. Hence the first and last $k-1$ entries of the complementary-minor vector must span the same one-dimensional right kernel of the shorter matrix over $\mathbb Q(T)$. Each entry is nonzero, and proportionality gives the polynomial identities used for (6) directly.

More generally write $V_j\subset\mathbb Q(T)[Z]_{<j}$ for the spans of all observed differences up to $j$ rows. Some nonzero $V_j$ can first occur at a growing $j$. For $V_j\ne0$ we have $V_j+ZV_j\subset V_{j+1}$ by padding. Thus the codimension $c_j=j-\dim V_j$ is nonincreasing from the first collision. If $c_{j+1}=c_j$ and (4) holds through all minor orders up to $j+1$, a single polynomial $P(T,Z)$ of vertical degree exactly $c_j$ describes every observed binary equality on these $j$ rows by divisibility over $\mathbb Q(T)[Z]$. One can take coefficients of degree at most $(j-c_j)(w-1)$ in $T$ and coefficient sup norm at most $(j-c_j)!w^{j-c_j-1}$. The polynomial is valid at the actual mark, $P(x,y)=0$, and its leading $Z$-coefficient is nonzero at $x$. The entire relation is retained if it has several factors.

Indeed, for a nonzero $r$-dimensional polynomial subspace $V$, the dimension of $V+ZV$ is at least $r+1$. At equality the leading degrees of an echelon basis and those degrees shifted by one must have a union of size at most $r+1$. Thus they form a consecutive string. In $V_j$ the top degree is $j-1$, since any observed nonzero relation can be shifted to end at the final row. In $V+ZV$ the only extra dimension has degree one above the top. Multiplying every member of $V$ below the top degree by $Z$ therefore stays in $V$. Starting at its lowest-degree member $P$ proves $V_j=P\mathbb Q(T)[Z]_{<r}$ with $r=j-c_j$. Choose $r$ basis rows and eliminate the top $r-1$ columns by signed minors. The resulting nonzero degree-$`c_j`$ member has coefficients which are $r$ by $r$ minors. The leading minor is nonzero by the consecutive leading degrees. The properness budget keeps it nonzero at $x$ and supplies the bounds claimed above. The elimination is a polynomial combination of observed relations and hence $P(x,y)=0$. The exact row model proves the equivalence for every observed pair.
