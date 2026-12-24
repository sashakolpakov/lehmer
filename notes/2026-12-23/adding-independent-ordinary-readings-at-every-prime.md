# Adding independent ordinary readings at every prime

## The mixed sum and its largest fiber

Let $p$ be an $n$-bit prime. Take a fixed number $q\ge2$ of multipliers $`x_i`$ of orders at least $n$ modulo $p$, and write

~~~math
  A_i=\sum_{0\le j\lt n}\{0,x_i^j\},\qquad
  S_i=\ln |A_i|,\quad S=\max_i S_i,\quad s=S/n,\quad \ell=\ln(1/s).
~~~

Assume that for each pair of different indices we have

~~~math
 x_i^a\ne x_j^b
       \qquad (1\le |a|,|b|\le(\ln n)^{10}).                         \tag{1}
~~~

Along any sequence with $s\to0$, uniformly over **all** $`\lambda_i\in\mathbb F_p^\times`$ and $`z\in\mathbb F_p`$,

~~~math
 \boxed{\begin{aligned}
  \#\{(u_i)\in\textstyle\prod_i A_i:\sum_i\lambda_i u_i=z\}
       &\le \exp(o_q(S)),
  \\ \ln\left|\textstyle\sum_i\lambda_i A_i\right|
       &\ge\textstyle\sum_i S_i-o_q(S).
 \end{aligned}}                                                       \tag{2}
~~~

We count distinct input values. The prime may be chosen adversarially, and the multipliers may be roots of a single polynomial. In particular, any choice of weights with at least $\exp(\delta S)$ matches, for fixed $\delta>0$, forces uniform exponential growth in at least one input under (1).

For **two inputs** both errors in (2) can be taken to be $O(S/\ell)$ with an absolute implied constant. Another version below treats [different inverse pairs of the same reciprocal record](#different-inverse-pairs-of-the-same-reciprocal-record) without a modular power condition.

The fiber estimate also applies to any subset of the Cartesian product. For instance, using the **same bits** in all rows, the tuple has at least $e^S$ possible values by projection. Every sum with the stated nonzero coefficients thus retains at least $`\exp(S-o_q(S))`$ distinct readings. This includes partial sums of a fixed number of conjugate evaluations. The earlier [simultaneous scalar tests](../2026-12-19/the-product-of-input-length-and-the-number-of-free-scalars-at-conjugate-multipliers.md) use a specially selected family of primes and also allow the number of rows to grow.

## Inputs for a single row

Write $`X=A_n(x)=\sum_{j<n}\{0,x^j\}`$, with $j$ starting at zero, and $`S_x=\ln|X|`$. We use $bX$ for addition of $b$ copies. The [ordinary alphabet bound (5)](multiplicative-energy-and-rich-lines-at-every-prime.md#the-maximum-on-each-direction) gives

~~~math
       \ln|bX|\le S_x+O(S_x\ln(2b)/\ell)\qquad(b\ge1).              \tag{3}
~~~

Here $`S_x\le S`$.

Use the [common field for relations between dilates](one-field-for-linear-relations-between-many-dilates-of-the-power-sums.md#the-finite-statement). We recall just the following consequence. There is one nontorsion unit $\alpha$ reducing to $x$ at a chosen place over $p$, with $K=\mathbb Q(\alpha)$, $`d=[K:\mathbb Q]\ll S_x`$ and $`H=dh(\alpha)\le S_x/n`$. Here $h$ is absolute logarithmic height. Whenever $r\le\ell$ or $r$ is fixed and $s$ sufficiently small, and $`c_1,\ldots,c_r`$ are nonzero field residues with

~~~math
          rS_x-\ln|\textstyle\sum_j c_j X|>C r S_x/\ell,             \tag{4}
~~~

there is a relation $`\sum_j b_j c_j=0`$ after reduction, with $`b_j\in K`$ integral at that place, one coefficient equal to one, and $`d h(b_j)\le 2r S_x`$. Increasing the absolute $C$ is harmless. We fix the reduction by working inside an algebraic closure of $`\mathbb Q_p`$.

We will use (4) on different lists with a common subset $B\subseteq X$. For any such list,

~~~math
 rS_x-\ln|\textstyle\sum_j c_j X|
      \ \ge\ r\ln|B|-\ln|\textstyle\sum_j c_j B|-O(r S_x/\ell).      \tag{5}
~~~

In fact a largest fiber on $B^r$ contains at least $`|B|^r/|\sum_j c_j B|`$ tuples. Add each tuple to one representative of each output on $X^r$. The resulting tuple in $(2X)^r$ determines the representative from its output, then the original fiber element. Use (3).

## From many small lifts to a short power relation

Suppose $y$ is another multiplier of order at least $n$. We first give a criterion for a power relation to $x$. Let $a$ be a nonzero bounded integer. Suppose every $y^{a2^j}$, $0\le j\le J$, has a nonzero algebraic lift $`\beta_j`$ at our chosen place, with

~~~math
  [K(\beta_j):K]\le R,\qquad d h(\beta_j)\le M S,\qquad
   R^2(M+1)s=o(1),\qquad R M S/2^J=o(1).                              \tag{6}
~~~

Here $R,M\ge1$ are allowed to vary. Then (1) fails for $x,y$.

Indeed $`\beta_j^2=\beta_{j+1}`$ holds identically. The difference reduces to zero. If nonzero, its height times the degree of the joint field is at least $\ln p$ by the product formula, whereas it is at most $R^2(3MS+d\ln2)=o(n)$. With $`\beta=\beta_0`$ and $D=[K(\beta):\mathbb Q]$ this yields $D h(\beta)\le R M S/2^J=o(1)$. Thus $\beta$ is a unit since a nonunit has log measure at least $\ln2$.

Every root of unity of order $t$ in $K(\beta)$ satisfies

~~~math
             \varphi(t)\ll R H(\ln(3d))^3,\qquad t\ll(\ln n)^6.       \tag{7}
~~~

To see this take $`E=K\cap\mathbb Q(\zeta_t)`$, an abelian field of degree $k\ge\varphi(t)/R$ by the compositum degree formula for a Galois extension. The log root discriminant of $E$ is at most that of $K$, hence at most $\ln d+2H$ by the ordinary Vandermonde bound. By the [relative discriminant estimate (5)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#retaining-the-original-discriminant-over-abelian-fields),

~~~math
                  (k/H)^{1/3}\ln(k/H)\ll\ln(3d).
~~~

Indeed if its root discriminant hypothesis fails, the upper bound follows at once. Otherwise the left side is bounded by a constant times the discriminant defect, at most $\ln d$. This proves (7) using $RH\le Rs=o(1)$, $d\ll n$, and $t\le2\varphi(t)^2$. In particular $\beta$ cannot be torsion by the order of $y$.

If $\alpha,\beta$ were multiplicatively independent, the [two-number height bound (3)](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) would give

~~~math
 (\ln(3D))^{-36}\ll D h(\alpha)h(\beta)
                      \le (H/d)\,o(1).
~~~

This is impossible since $R H\le1$, $D\le R d$ and $D\to\infty$ by bounded-degree finiteness. Indeed $H/d\le1/D$. Thus in the group modulo torsion we have $[\alpha]=u[\theta]$, $[\beta]=v[\theta]$ for coprime nonzero integers $u,v$ and a unit $\theta$ in the same field, by taking a generator of the rank-one subgroup. The [ordinary degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $D h(\theta)\gg(\ln(3D))^{-3}$. Here $D\le R d\ll R S=o(n)$. Since $D h(\alpha)\le RH$ we have $`|u|,|v|\ll(\ln n)^3`$. Taking $t$ the order of $\alpha^v/\beta^u$ in (7) and reducing gives $x^{tv}=y^{atu}$, contradicting (1) for large $n$.

## Two inputs

Let $B\subseteq X$ be contained in any affine image of $`Y=A_n(y)`$ by a nonzero slope. Set $r=\lfloor\ell\rfloor$. We show that $`\ln |B|\le C_1 S/\ell`$ when $B$ is nonempty and (1) holds. Suppose the contrary with $`C_1`$ sufficiently large. For every $1\le m\le n/r$,

~~~math
    \ln|\textstyle\sum_{j=0}^{r-1} y^{mj}B|
             \le \ln|r A_{2n}(y)|\le 2\ln|rY|\le 3S
~~~

by (3), since all shifted positions lie below $2n$. Thus (5) gives (4) for each list of powers. We obtain a polynomial in one variable of degree less than $r$, with coefficients $`b_j`$ as in (4), vanishing at $y^m$ after reduction.

It has a root lifting $y^m$ with $d h$ at most $2r^2 S+d\ln r$. Indeed the coefficient maximum at the chosen place is one. Factoring over the algebraic closure, the reduction of this polynomial is a nonzero scalar times the product of the factors for integral roots, reduced at the chosen place. This follows by dividing the linear factors for nonintegral roots by their constant terms and using multiplicativity of the maximum coefficient norm. The usual root height bound follows directly by bounding each root by the local maximum coefficient divided by the leading coefficient, with an extra factor $r$ at archimedean places. Sum using the product formula and $`d\sum_j h(b_j)\le 2r^2 S`$.

Take $m=2^j$ through the last power of two at most $n/r$. This proves (6) with $a=1$, $R=r$ and $M=O(r^2)$, giving the contradiction. For a fixed output of two independent rows, either coordinate determines the other and lies in such an affine intersection. This proves the two-input assertion of (2).

## Eliminating several monomials

Fix $r\ge2$ and $`K_0=1+r(r-1)/2`$. Suppose $`Z_1,\ldots,Z_r`$ are nonzero residues and for each $`1\le k\le K_0`$ there is a relation

~~~math
             \sum_{i=1}^r b_{ki} Z_i^k=0                             \tag{8}
~~~

after reduction, with the coefficient conditions of (4) for each row. Then some ratio $`Z_i/Z_j`$ with $i\ne j$ has a lift $\gamma$ with

~~~math
                [K(\gamma):K]\ll_r1,\qquad d h(\gamma)\ll_r S.        \tag{9}
~~~

The coefficients need not be related at different $k$.

First consider exact equations in a field extension of a characteristic-zero field $F$, with coefficients in $F$, each row nonzero. Some ratio is algebraic over $F$. Otherwise in the field generated by the entries $`Z_i`$ there is an $F$-derivation $\partial$ for which the $`\lambda_i=\partial Z_i/Z_i`$ are pairwise distinct. Indeed for each transcendental ratio, extend it to a transcendence basis, differentiate in that variable and extend over the finite separable extension by implicit differentiation. The vanishing of its derivative is thus a proper linear condition, and we can avoid all these conditions at once over the infinite field $F$.

In row $j=0,\ldots,r-1$ and column $i$ place $`\partial^j(Z_i^k)/Z_i^k`$. This is a polynomial in $k$ of degree at most $j$ and coefficient $`\lambda_i^j`$ at degree $j$, by applying $`\partial+k\lambda_i`$ at every step. The determinant has degree $r(r-1)/2$ by its leading Vandermonde coefficient. Yet for every $k$ in (8) it vanishes by differentiating the relation, an impossibility.

We detail the uniform passage to residue fields. In the affine space over $\mathbb Q$ of the coefficient arrays $b$, impose a specified entry one per row. There are finitely many such choices. Work on an irreducible closed subset of this space with function field $F$ and use the generic array there. In the Laurent polynomial ring $`F[Z_1^{\pm1},\ldots,Z_r^{\pm1}]`$ take the ideal generated by the left sides $`f_k`$ of (8). For each minimal prime over this ideal, the argument just given in the fraction field of its quotient supplies a nonzero univariate polynomial over $F$ killing some ratio. Multiply these polynomials on their respective ratios. The product lies in the radical since there are only finitely many minimal primes. Thus for some positive integer $e$ we have an identity

~~~math
      \left(\prod_\nu R_\nu(Z_{i_\nu}/Z_{j_\nu})\right)^e
                            =\sum_k U_k(Z) f_k(Z)                     \tag{10}
~~~

with $`U_k`$ Laurent polynomials over $F$. For the unit ideal use the empty product.

Clear all denominators, allowing a nonzero multiplier on the left. We get coefficients that are integer polynomials in the array entries. The identity holds on the closed subset, since after clearing the denominators it holds in its coordinate ring. On a nonempty open part the multiplier and a specified coefficient of each $`R_\nu`$ are nonzero. On the closed complement repeat on each irreducible component. Noetherian induction gives finitely many such identities and parts, independent of $K,p$ and the input array. This argument gives no small numerical bound on their degrees.

Use the identity for the actual coefficient array in characteristic zero. Each of the specialized coefficient polynomials and multipliers is integral at the chosen place and has $`d h=O_r(S)`$ by the height inequalities for sums and products, since $d\ll S$. A required nonzero value therefore stays nonzero on reduction by the product formula. Thus (8) and (10) give a nonzero reduced univariate polynomial vanishing at some ratio. The root argument of the two-input proof gives (9).

## Independently varying the strides

For fixed $m\ge1$ let $`Y_i=A_n(y_i)`$ for $1\le i\le m$, and take nonzero scalars $`c_i`$. Use $S$ as an upper bound on all the log sizes including $`S_x`$, still with $S=o(n)$. Suppose that for fixed $\delta>0$ we have

~~~math
 B\subseteq X\cap(z+\textstyle\sum_{i=1}^m c_i Y_i),
                    \qquad \ln |B|\ge\delta S.                      \tag{11}
~~~

We will violate (1) for $x$ and **one** $`y_i`$.

Choose a fixed integer $l>12m/\delta$, put $r=l^m$ and use $`K_0`$ from (8). For every tuple of integers $`1\le t_i\le N=\lfloor n/(lK_0)\rfloor`$ form the $r$ monomials

~~~math
       Z_{\mathbf j}=\prod_{i=1}^m y_i^{t_i j_i},
              \qquad 0\le j_i\lt l .
~~~

At every $`1\le k\le K_0`$,

~~~math
 \ln|\textstyle\sum_{\mathbf j} Z_{\mathbf j}^k B|
       \le l^{m-1}\sum_{i=1}^m\ln|l A_{2n}(y_i)|
       \le 3m l^{m-1} S .
~~~

Indeed enlarge $B$ to the affine sum in (11). In its $`i`$th summand fix every index other than $`j_i`$. The remaining $l$ copies are shifted in the exponents of $`y_i`$ by at most $n$ and have one common scalar. The translation is fixed. Use (3) as before. Since $`3m/l<\delta/4`$, (5) gives (4) for the $`k`$th powers of the monomials. The same $K$ and place work throughout.

By (9), for each stride tuple there is a nonzero integer vector $\mathbf a$ with $`|a_i|<l`$ for which $`\prod_i y_i^{a_i t_i}`$ has a lift of bounded relative degree with $d h=O(S)$. In this paragraph and the next two, constants may depend on $m,\delta$. Some vector works on a positive fraction of all tuples. Choose $i$ with $`a_i\ne0`$, and fix all other strides so the possible $`t_i`$ include a set $T\subseteq[1,N]$ of size $\gg N$. Taking ratios supplies such lifts for all $`y_i^{a_i t}`$, $t\in T-T$. Both the degree bound over $K$ and the height bound persist for any bounded number of products or quotients of the lifts by the field degree inequality and height subadditivity.

For clarity let $b=\max T-\min T\gg N$, $g=\gcd(T-T)$. Then $`1\le g\le b/(|T|-1)=O(1)`$. Every multiple of $g$ between zero and $b$ is a sum of boundedly many elements of $T-T$. Indeed reduce modulo $b$. The images generate the subgroup of multiples of $g$, and there are at least $`|T|-1`$ images. In the corresponding undirected Cayley graph on this subgroup, the translates of the generating set at every third vertex of a shortest path are disjoint. Thus every such path has bounded length. Returning to integers, adjust by boundedly many copies of $\pm b\in T-T$.

We have (6) with $`y=y_i`$, $`a=a_i g`$, $R,M=O(1)$ and $2^J$ the last power of two at most $b/g$. This proves the claim about (11). Finally, in any fiber of the full sum, the first input belongs to an intersection of the form in (11). There are at most $`\exp(o_q(S))`$ possibilities for it. Continue with the remaining inputs. The argument applies with the original upper bound $S$ throughout, and the final input is determined. This proves the fiber bound in (2). Divide the number of input tuples by the largest fiber to obtain the sumset bound.

## Different inverse pairs of the same reciprocal record

Here is a case in which we can omit (1) for all the conclusions. Let $P$ be the reciprocal minimal polynomial of a nontorsion unit, of degree $d$ and log measure $H\to0$. Suppose it attains the least positive log measure through degree $d$ among units, strictly below all smaller degrees. Suppose the Galois action on the $d/2$ inverse pairs contains the alternating group. Take $`x_1,\ldots,x_q`$ among the roots modulo $p$, still of orders at least $n$, no two equal or inverse. For $n\ge2d$ assume

~~~math
                      \ln Z_P(n)\le C_0 n H                         \tag{12}
~~~

with any fixed $`C_0`$, where $`Z_P(n)`$ is the sum of the absolute maximal minors of the matrix whose columns are the remainders of $1,T,\ldots,T^{n-1}$ in the power basis modulo $P$. For example this holds with an absolute constant whenever $d\ln n\le nH$. Indeed the matrix of evaluations at the conjugates has each maximal minor bounded by $e^{nH}d^{d/2}$ by Hadamard on its rows, and the change of basis divides these by a Vandermonde determinant of absolute value at least one. There are at most $n^d$ minors.

Under (12), the full assertion (2) and its two-input error hold, allowing dependence on $`C_0`$. We verify directly that the short relation produced by either proof cannot occur. The condition (12) controls the size of the **unpowered** matrix only.

First, $`d\ll_{C_0}nH`$ since the first two disjoint power bases give $`Z_P(n)\ge 2^{d/2}`$ by Cauchy–Binet and concavity of log determinant, using that each basis is unimodular. The [unit cell bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives $`S\le \ln Z_P(n)+d\ln 2\ll_{C_0} nH`$, so $s\to0$.

For any row $x$ we claim that the common field in (4) uses $P$ itself. Write $`V_B`$ for the row space of the width-$`n`$ remainder matrix for $B$, of log absolute maximal minor sum $`\ln Z_B(n)`$. The rows form an integral basis for the integer points by the first identity block. Use the [choice of common factor (3)](one-field-for-linear-relations-between-many-dilates-of-the-power-sums.md#the-recurrence-attached-to-a-tuple). The polynomial $G$ there satisfies $G(x)=0\bmod p$, $`\deg G\ll S_x`$, $`\ln Z_G(n)<\tfrac12\ln p`$, with scalar codimension $`k\ll S_x`$.

If $P\nmid G$, then $`V_P,V_G`$ are disjoint over the rationals since $d+\deg G\le n$ and the polynomials are coprime. Indeed the two remainder maps taken together are surjective by the Chinese remainder theorem. Modulo $p$ both row spaces contain the vector of powers at $x$. Thus the combined rows lose rank modulo $p$, forcing every maximal minor to be divisible by $p$. The sum of their absolute values is at most $`Z_P(n) Z_G(n)<p`$ by Laplace expansion. This contradiction shows $P\mid G$. As $`\ln Z_P(n)+k\ln3<\tfrac12\ln p`$, the common factor choice gives $P$, as claimed. In particular $`H\le S_x/n\le s`$, so $`H\asymp_{C_0}s`$.

In the notation after (6), let $w=[K(\beta):K]\le R$. Every abelian subfield of $K$ has degree at most two. In fact the commutator subgroup of the Galois group is transitive on inverse pairs since the alternating group on at least five letters is perfect. It therefore has at most two orbits on roots. It fixes any abelian subfield pointwise, so all embeddings coming from one orbit restrict to the same embedding there. Consequently the order $t$ of $\alpha^v/\beta^u$ satisfies $\varphi(t)\le2w$ and $t\le8w^2$.

Also $`N_{K(\beta)/K}\theta`$ is a nontorsion unit, since its $`u`$th power is $\alpha^w$ times a root of unity. By minimality through degree $d$ its log measure is at least $H$, and at most $D h(\theta)$ by the height bound for the norm. Hence $`|u|\le w`$ and $`|v|\le D h(\beta)/H`$. In the two-input proof $w\le\ell$ and $D h(\beta)\ll \ell^4 s$. In the fixed multi-input argument $`w=O_{q,\delta}(1)`$ and $`D h(\beta)\ll_{q,\delta}s`$. Thus the relation obtained in either case, using inversions of modular roots if necessary, takes the form

~~~math
             x^A=y^B,\qquad 1\le A,B\ll \ell^6                       \tag{13}
~~~

with constants allowed to depend on the fixed parameters. The two roots after inversion are still in different inverse pairs.

Every positive power is injective on the characteristic-zero roots of $P$, by [norm descent at a strict record](../2026-12-22/the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices). Different positive powers have disjoint lists by their distinct heights. For any stride $a$ in (13), project $`V_P`$ to coordinates $0,a,\ldots,(2d-1)a$, which fit since $d\ell^6=o(n)$. Over the complex numbers its image is spanned by the length-$`2d`$ geometric vectors on the $`a`$th powers, by evaluation at the roots. If $A\ne B$ the two projected bases together are independent by Vandermonde. Modulo $p$ the two images share the geometric vector at $x^A=y^B$. This would give a nonzero determinant divisible by $p$ of absolute value at most $`Z_P(n)^2<p`$. If $A=B$, the single projection is injective in characteristic zero, yet identifies the two distinct independent geometric vectors modulo $p$. This again costs at least $p$ in the sum of absolute maximal minors, which is at most $`Z_P(n)`$. Both cases are impossible.

This gives an additive expansion conclusion even for the large alternating actions. It leaves open a positive lower bound on $s$ for an individual row without any mixed overlap hypothesis.
