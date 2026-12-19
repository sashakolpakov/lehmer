# One site in every block at all integer strides and fixed cardinalities

For every positive integer $r$, partition the exponents into blocks $[ir,(i+1)r)$, starting at zero. We construct a coloring with $r$ colors, **one site of each color in every block**. Even if powers drop the field degree, each color retains the full small-measure term on every interval of blocks, at each central cardinality. We also extend the [arithmetic cover](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md) to these colors.

For a list of powers of $x$ at sites $I$, let $Y_k(I)$ denote the number of different sums using exactly $k$ of them. Write $A(I)$ for minus the natural log of the largest atom of the sum with independent fair bits. Put

~~~math
       u=(\ln2)/3,\qquad \sigma=10^{-40},\qquad c=\sigma/576.
~~~

**Theorem 1.** At any odd prime $p$, put $n=\lceil\log_2p\rceil$ and take $x$ of order at least $n$ modulo $p$. Let $H_{\star}$ be the least positive log Mahler measure of an algebraic unit of degree below $n$, with infinity for an empty class. For each $r$ there is a periodic coloring as above such that for any color and any $L$ consecutive complete blocks in $[0,n)$, the $L$ sites $I$ of that color satisfy

~~~math
 \boxed{\displaystyle
       \ln Y_k(I)\ge L\min(c,rH_{\star})\qquad (|2k/L-1|\le 1/64).}        \tag{1}
~~~

Moreover for **every subset** $S$ of that color in $[0,n)$,

~~~math
              A(S)\ge |S|\min(u,rH_{\star})/48 .                            \tag{2}
~~~

The same statements hold for native powers of any nontorsion algebraic unit $\alpha$ with $H_{\star}=\ln M(\alpha)$, without limiting the number of blocks. If no quotient of distinct conjugates is a root of unity, the coloring in this version is just reduction modulo $r$.

For example, when $0<H_{\star}\le c$ one can take $r=\lfloor c/H_{\star}\rfloor$. Each color then has rate at least $c/2$ per site on all these layers and retains the entire term $rLH_{\star}$ of the underlying interval. The number of sites is within an absolute factor of the minimum possible to retain that term, by the elementary bound $2^{|I|}$ on the support. This leaves open an absolute positive rate **per original site**.

## A tower and a balanced partition

Write $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$ and $H=\ln M(\alpha)$. Use the [power-field iteration](../2026-12-18/a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor)

~~~math
 K_0=K,\qquad e_i=[K:K_i],\qquad
 K_{i+1}=\mathbb Q(\alpha^{r e_i}),\qquad g_i=e_{i+1}/e_i .
~~~

The fields descend by induction, since each degree $e_i$ is a multiple of the preceding one. Put $g_{-1}=r$, $y_0=\alpha$ and $y_{i+1}=\alpha^{r e_i}$. Then $y_i^{g_{i-1}}=y_{i+1}$ and $g_i=[K_i:K_{i+1}]\le g_{i-1}$. Stop at the first $h$ with $g_h=1$, which exists since $e_i\le d$. Set

~~~math
      g=e_h,\qquad q=rg,\qquad \beta=\alpha^q,\qquad
      [K:\mathbb Q(\beta)]=g,\qquad \ln M(\beta)=qH/g=rH .            \tag{3}
~~~

The measure equality counts each conjugate of $\beta$ with multiplicity $g$ before removing repetitions.

In a period of length $q$, write each position uniquely as

~~~math
      j_0 + r\sum_{i=1}^{h} e_{i-1} j_i,
                \qquad 0\le j_i\lt g_{i-1}\quad(0\le i\le h).
~~~

For color $b\in[0,r)$ put $t_{-1}=b$ and set $t_i=(j_i-t_{i-1})\bmod g_{i-1}$ using least nonnegative residues. Use the position for color $b$ when $t_i<g_i$ at every step. For fixed $j_1,\ldots,j_h$ start backwards at $t_h=0$ and recover $t_{i-1}=(j_i-t_i)\bmod g_{i-1}$ down to $t_0$. Then $j_0=(b+t_0)\bmod r$. This gives one site per color per block, all distinct. When $h=0$ it gives $j_0=b$.

For each color the $g$ offsets $a$ in the period have the property that the powers $\alpha^a$ form a basis of $K$ over $\mathbb Q(\beta)$. Indeed after each allowed partial choice, the next $j_i$ ranges over $g_i$ cyclically consecutive residues modulo $g_{i-1}$. The corresponding powers of $y_i$ form a basis of $K_i$ over $K_{i+1}$ by shifting the ordinary power basis and using $y_i^{g_{i-1}}=y_{i+1}$ to wrap. At each branch the subsequent products form a basis over the bottom field by backwards induction. This argument allows the next basis to depend on all the preceding digits.

On $L$ consecutive blocks of a color we therefore have $g$ progressions at stride $q$, with lengths differing by at most one. The initial powers of $\beta$ in each progression may differ. These are nonzero scalars in the bottom field. **Each native relation splits into separate relations at $\beta$ in the progressions.**

## Transferring the split to one prime

For the integer kernel $\Lambda$ of a reading on $m$ sites, take the greatest-rank minimizer of

~~~math
      B_t=\min_{M\subseteq\Lambda}
                 ((m-\mathop{\mathrm{rank}}M)t+\ln\det M)
~~~

using Euclidean covolumes and $\det0=1$. We use the [common algebraic model](one-order-of-address-bits-for-every-sparse-binary-slice.md#a-common-algebraic-model-for-the-minimizing-lattices). Its proof applies unchanged at nondyadic widths since $p>2^{n-1}$. At $t=u$ for the full $n$-site reading, either the minimizer is zero or there is a nontorsion unit $\alpha$ of degree below $n$ reducing to $x$, with $H_{\star}\le H<u$, annihilating all its rows. In the second case use this one unit in (3) for every $r$. In the zero case use ordinary residues modulo $r$.

For clarity, every rank-$`j`$ orthogonal quotient of a minimizer by a primitive sublattice has determinant at most $e^{jt}$, by comparison with that sublattice. Every positive-rank sublattice of the kernel projected off the minimizer has determinant strictly above $e^{jt}$ at rank $j$, by lifting and using maximal rank. Consequently an isometric embedding of a smaller minimizing lattice into a kernel at the same or larger threshold places it inside the latter minimizer. Otherwise projection would further contract some positive-rank quotient, a contradiction. Here minimizers are primitive in their kernels, since saturation in the kernel can only improve the objective.

This applies to zero padding from **any** mask, also when we add a count constraint to that mask. At all $t\le u$ the minimizing lattices on the mask vanish in the full zero case. Otherwise they agree with the native ones at $\alpha$, since all minimizing rows lift and every native relation reduces. This agreement includes the single integer count constraint if imposed. It does not assert that every modular collision lifts.

Write $H'=rH$ in the case of a unit. Any rank-$`j`$ lattice of native relations on a color has log determinant at least $jH'$. Order the coordinates first by progression and then by exponent. Use an integral echelon basis with increasing highest positions. Gram–Schmidt preserves the nonzero integral coefficient at each new highest position and preserves divisibility by the minimal polynomial of $\beta$ over the reals in each progression, inserting zeros at unused sites. Jensen and Parseval bound the norm in the progression of the pivot below by $e^{H'}$. Thus $B_u\ge |S|\min(u,H')$ on any subset $S$. In the full zero case $B_u=u|S|$. The [ordinary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $A(S)\ge B_u/48$, proving (2).

## One count shared by all progressions

We prove (1) with $H$ in place of $H_{\star}$ when there is a unit. In fact the argument works at **any** $q$ with $g=[K:\mathbb Q(\alpha^q)]$ independent offsets over $\mathbb Q(\alpha^q)$, using $H'=qH/g$ in place of $rH$ and any $g$ progression lengths differing by at most one. Independence here means independence of the corresponding powers. The modular statement in this generality uses the common unit just obtained.

Whenever $b\le L/3$, the joint support on any $b$ of the sites, with integer count included, has size at most $(b+1)Y_k(I)$. At each count extend by a fixed selection outside those sites to reach $k$. Also $Y_k(I)\ge L-k+1\ge b+1$ by fixing $k-1$ sites and varying the last one, since all powers are distinct. Thus if the minimizer with the count at threshold $\sigma$ on these $b$ sites is zero,

~~~math
                   \ln Y_k(I)\ge b\sigma/96                           \tag{4}
~~~

by the same atom comparison. The only relevant $L<3$ is $L=2$, immediate by distinctness. For $L\ge3$ in the full zero case take $b=\lfloor L/3\rfloor\ge L/6$.

With a unit put $l=\lfloor L/(3g)\rfloor$. If $l=0$ take $\lfloor L/3\rfloor$ sites from different nonempty progressions. There is no native relation, so (4) suffices. Otherwise use the first $l$ positions in each progression, $b=gl\ge L/6$. If their count-constrained minimizer vanishes we are done by (4).

Suppose it is nonzero. In native coordinates the kernel imposes vanishing at $\beta$ separately on every progression and **one total count zero**. Permuting progressions preserves the kernel and hence the minimizer, so each progression is used. Both endpoints of each are used too. Otherwise one can shift just that progression by one place, preserving its vanishing and the total count while moving the opposite extreme used position. The variational inclusion into the same minimizer forbids this. The determinant bound above gives $H'\le\sigma$.

At length $2l$ per progression all the shifted copies fit and belong to the corresponding native minimizer by inclusion. Every coordinate is now used. On any used coordinate the orthogonal projection of its unit vector onto the complement of the minimizing span has squared norm at most $2\sigma$. Indeed its projection onto the span is a nonzero dual vector of length at least $e^{-\sigma}$ by the rank-one quotient bound. Summing, the codimension is at most $4\sigma gl$. It is at least $g d'$ for $d'=\deg\beta$, since nonzero vanishing requires $l>d'$ and each progression has $d'$ independent constraints. Hence $d'\le4\sigma l$.

Let $a$ be the number of conjugates of $\beta$ in the open disk, so $1\le a\le d'$. Reserve $R=200000a$ sites, taking them off the ends to keep lengths balanced. On the remaining $m=L-R$ sites each length is at least $2l>2(10a+4)$. Again the shifts belong to the minimizer at $\sigma$ with total count and use every site. In orthonormal coordinates write $P$ for projection onto its orthogonal complement $W$, of dimension $D$. Then

~~~math
      gd'+1\le D\le2\sigma m,\quad
      \|P e_i\|\le\sqrt{2\sigma},\quad
      \eta=\mathbf1/\sqrt m\in W .
~~~

The extra constraint is independent since the minimal polynomial does not vanish at one. For the actual count-constrained kernel $\Lambda$ the projected lattice $J=P\Lambda$ lies in $(P\eta)^\perp$, and all its sublattices have determinant at least one. In the native case its rank can be smaller than $D-1$.

## The determinant and the slice

We give the changes to the [fixed-cardinality proof](the-exact-small-measure-bound-at-one-fixed-cardinality.md#two-estimates-for-partial-sums), since $P$ need not respect the progression decomposition. Order the sites by progression and let $C$ be the direct sum of the lower triangular convolution matrices, one per progression at its own length, of

~~~math
            f(z)=\prod_{\xi}\frac{1-z/\xi}{1-\bar\xi z}
~~~

over the $a$ contracting conjugates of $\beta$. Put $G=(PCC^{\top}P^{\top})^{1/2}$ and $U=G^{-1}PC$. Then

~~~math
       \det G=e^{-(m-D)H'},\qquad
       \|Ue_i\|\le5\sqrt\sigma,\qquad
       \|(C-I)e_i\|^2\le3\sigma .                                    \tag{5}
~~~

Indeed in [the finite triangular calculation (3)–(4)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-finite-triangular-matrix-and-its-projected-determinant) take $E$ to be the direct sum of the contracting evaluation spaces, contained in $W$ by separate vanishing. The operator $CC^{\top}$ acts by $e^{2H'}$ on $E^\perp$, so taking determinants on $W$ and $W^\perp$ proves the formula. The row space of $U$ splits orthogonally into $E$ reversed within each progression and $C^{\top}(W\cap E^\perp)$. The two projections of a coordinate vector have norms at most $\sqrt{2\sigma}$ and $\sqrt{2\sigma}+\sqrt{3\sigma}$ respectively by the coordinate bound and Parseval for $C-I$. Furthermore the [two partial sum estimates (2)](the-exact-small-measure-bound-at-one-fixed-cardinality.md#two-estimates-for-partial-sums) applied separately give

~~~math
              |\mathbf1^*Ce_i|\le12a,\qquad
              \|GP\eta\|=\|C^{\top}\eta\|\ge e^{-7a}.
~~~

The squared norm here averages the individual squared norms with weights equal to progression lengths divided by $m$.

Write $w=2k/L-1$. Apply [triangular rounding](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to

~~~math
     \begin{pmatrix}
       C&0&0\\ U/(40\sqrt\sigma)&I_D&0\\ \mathbf1^* C/(1000a)&0&1
     \end{pmatrix}
~~~

with inputs $v\in K_0'=w\mathbf1+([-1/64,1/64]^m\cap\mathbf1^\perp)$ and auxiliary zeros. Squared off-diagonal column norms are at most $3\sigma+1/64+(12/1000)^2<67/3200$. As the inverse errors are bounded by $50$ and the auxiliary signs have magnitude one, the first $m$ signs $s$ satisfy

~~~math
         P(s-v)\in G[-2040\sqrt\sigma,2040\sqrt\sigma]^D,
              \qquad |\mathbf1^*s-mw|\le51000a\lt R(1-|w|).
~~~

Thus the count extends to $k$ on the reserved sites.

For $\delta=D-1$ the [slice volume comparison](the-exact-small-measure-bound-at-one-fixed-cardinality.md#comparing-the-slice-volumes) gives volume at least $1600^{-\delta}$ for $PK_0'$ modulo $J$ in its affine plane. The argument uses only the cube section and the bound of $7^\delta$ points of a coset in a ball of radius $\sqrt\delta/16$, which still holds by the same stable Gaussian estimate for rank at most $\delta$. For any reading and count the projected signs are identical modulo $J$, so their contribution is bounded by a section of the error parallelepiped perpendicular to $P\eta$. Its volume is at most

~~~math
       (4080\sqrt\sigma)^\delta\sqrt D
                     \frac{\det G}{\|GP\eta\|}
        \le (4080\sqrt\sigma)^\delta\sqrt D\,e^{7a-(m-D)H'} .
~~~

There are at most $51000a+1$ counts and at each at most $Y_k(I)$ sign readings by extension and the invertible change from signs to bits. Consequently

~~~math
 \begin{aligned}
    \ln Y_k(I)&\ge(m-D)H'+
        \delta\ln\frac1{1600\cdot4080\sqrt\sigma}
            -7a-\ln(51000a+1)-\tfrac12\ln D
       \\ &\ge LH'+10\delta .
 \end{aligned}                                                        \tag{6}
~~~

Indeed the log multiplier exceeds $30$, $a\le\delta$, $\ln(51000a+1)\le11a$, $\tfrac12\ln D\le\delta$ and $(R+D)H'\le\delta$. This proves (1). In this branch the excess is at least $10d$, since $gd'=d$ even when the degree drops.

## A cover even when the field degree drops

**Theorem 2.** Let $q$ be any positive integer, $\beta=\alpha^q$, $g=[K:\mathbb Q(\beta)]$ and $d'=d/g$. Assume $H'=qH/g\le10^{-10}$. Choose $g$ offsets in $[0,q)$ whose powers of $\alpha$ are independent over $\mathbb Q(\beta)$. The first $g$ always work, as do all the colors constructed in (3) at their respective periods.

Let $A$ be the full set of binary sums on $[0,qm)$, $m\ge1$. Let $B$ use only the $g$ chosen progressions, with exactly $k_i$ sites on progression $i$ where $|2k_i/m-1|\le1/64$. Alternatively impose only a single count $k$ with $|2k/(gm)-1|\le1/128$, or allow all counts. Put

~~~math
      V=e^{qmH}\prod_{\xi}\min\left(m,\frac1{q|\ln|\xi||}\right),
        \qquad s=\min(g,\sqrt q),
~~~

over all conjugates of $\alpha$ with $1/0=\infty$. In the native order $O=\mathbb Z[\alpha]$ write $D=\infty$, and in any quotient by a nonzero ideal let $D$ be the size of the quotient. In all these readings,

~~~math
      \boxed{\displaystyle
          |B|\ge (Cd')^{-d}\min\{V,D/s^d\} .}                         \tag{7}
~~~

In particular at $D\le V$, at most $(Cd's)^d$ translates of $B-B$ cover the quotient. There is also a set $T\subseteq A$ chosen before reduction such that simultaneously in all the readings

~~~math
    \boxed{\displaystyle
       A\subseteq T+B-B,\qquad
       |T|\le\left(C\frac qg\right)^d
                  e^{d\rho}(1+\rho)^{d/2}
            \le\left(C'\frac qg\sqrt{d\ln(2d)}\right)^d ,}            \tag{8}
~~~

where $\rho=H+\tfrac12\ln d-\tfrac1{2d}\ln|\mathop{\mathrm{disc}}P_\alpha|$ and $P_\alpha$ is the minimal polynomial. In (3) the factor $q/g$ is exactly $r$, regardless of the length of the tower. Constants are absolute.

For the proof, the native sum map on the $g$ progressions is injective in the tuple of their individual readings at $\beta$. Thus [the radial lower bound (3)](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#preserving-volume-and-earlier-counts-together) in degree $d'$ gives

~~~math
        |B|_{\mathrm{native}}\ge
          (Cd')^{-d}
           \left(e^{mH'}\prod_{\zeta\sim\beta}
                      \min(m,1/|\ln|\zeta||)\right)^g
                         =(Cd')^{-d} V .
~~~

For the single count and $m\ge256$, allocate counts $\lfloor k/g\rfloor$ and $\lceil k/g\rceil$ adding to $k$. Their relative deviations are at most $1/128+2/m\le1/64$. The unrestricted case uses a nearest central count. For $m<256$, $V\le e^{256gH'}256^d$ and a single value suffices after enlarging $C$.

For $qm\ge d$ the [weighted minor estimate in the proof of (11)](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#a-smaller-number-of-translates-using-the-discriminant) bounds the native set $A+B$, whose digits are at most two, by

~~~math
       (C/d)^d q^d V e^{d\rho}(1+\rho)^{d/2}.
~~~

Here $H\le H'$ since $g\le q$. Comparing gives the bound in (8) for the ratio $|A+B|/|B|$ in the order, also immediate from $3^{qm}$ if $qm<d$. Take a maximal family of disjoint translates $t+B$ with $t\in A$. Their representatives give the asserted cover, preserved by reduction.

To prove (7) for finite $D$, divide the embedding at $\xi$ by

~~~math
        R_\xi=\max(1,|\xi|)^{qm}\min(m,1/(q|\ln|\xi||)).
~~~

These weights have product $V$. Equip the scaled embedding space with the norm given by the square root of the average squared modulus over the $d$ embeddings, counting both of each conjugate pair. We claim all scaled sums in $B$ have norm at most $2s$.

For each conjugate $\zeta$ of $\beta$ there are $g$ embeddings over it, at distinct points $\xi_0\omega$ with $\omega^q=1$. The weight $R_\xi$ is the same on this group. At each such point the scaled sum has the form

~~~math
              \sum_{a\ \text{chosen}} b_a\omega^a,\qquad
               b_a=\frac{\xi_0^a}{R_{\xi_0}}
                    \sum_{j=0}^{m-1}\epsilon_{a,j}\zeta^j .
~~~

Each $|b_a|\le2$ by geometric summation, using $q|\ln|\xi_0||\le H'$ by the unit norm and $a<q$. Hence the modulus is at most $2g$. Also the sum of squares over all $q$ roots of unity is $q\sum_a|b_a|^2\le4qg$. Restricting to the $g$ embeddings and averaging gives a mean square at most $4q$, proving the claim.

Two distinct native points of the same residue class differ by an element of absolute norm at least $D$, since its principal ideal is contained in the defining ideal. By the arithmetic-geometric mean their scaled separation is at least $(D/V)^{1/d}$. Packing balls in real dimension $d$ bounds each fiber by

~~~math
             \left(1+4s(V/D)^{1/d}\right)^d
                            \le5^d\max(1,s^d V/D).
~~~

Dividing the native lower bound by this quantity proves (7). A maximal disjoint family of translates in the quotient now gives the first covering assertion. The loss in the number of translates still depends on degree, while (1) has no degree subtraction.
