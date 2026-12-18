# Power bounds for the rank at the first change of slope

Let $p$ be prime, $x\in\mathbb F_p^\times$ have order $r$ and
$1\le j\le\min(\lceil\log_2 p\rceil,\varphi(r))$. Write
~~~math
 \Lambda_j=\left\{a\in\mathbb Z^j:\sum_{i=0}^{j-1}a_i x^i=0\bmod p\right\}.
~~~
Use covolume in the real span, with $\det 0=1$. For a nonzero sublattice $M\subseteq\Lambda_j$ write $h(M)$ for its rank and
~~~math
       t(M)=\frac{\ln\det M}{h(M)},\qquad
       \lambda=\min_{0\ne M\subseteq\Lambda_j}t(M).
~~~
The same definitions and conclusions apply at a nontorsion algebraic unit $x$, with ordinary equality in the kernel and arbitrary $j$. In this case omit the assertions involving a minimum if the kernel is zero.

**Theorem.** With absolute constants, for every nonzero $M$ of rank $h$,
~~~math
                 \ln\det M\gg h^{1/4}(\ln(2h))^{3/4}.                  \tag{1}
~~~
If $M$ attains $\lambda$ and $m$ is the number of positions used by its rows, then for all sufficiently small $\lambda$,
~~~math
           m-h\gg\lambda^{-2/3}\ \text{if }h\le\lambda^{-2},\qquad
           h\gg\lambda^{-5/3}\ln(1/\lambda).                            \tag{2}
~~~
In particular every such attaining lattice satisfies
~~~math
           \ln\det M\gg h^{2/5}(\ln(2h))^{3/5}.                         \tag{3}
~~~
For a basis matrix $A$, the sum of its squared maximal minors is $\det(AA^{\mathsf T})=(\det M)^2$. This strengthens the [logarithmic rank bound](a-rank-only-lower-bound-for-the-sum-of-squared-minors.md). The [uniform gap question](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization) asks for $\ln\det M\gg h$.

The proof uses a restriction of the relations to two Laurent variables. A common curve through the marked point would force two small projections of the occupied exponents. Without such a curve, elimination bounds the degree of a power. For (2), intersecting translates of the lattice constructs many exponents from few parameters.

## The unit and the used positions

All nonzero lattices here have determinant at least $\sqrt 2$. Indeed determinant one would give a single nonzero maximal minor of magnitude one, by Cauchy–Binet. All other columns would vanish and the lattice would contain a coordinate vector. Minima are attained by discreteness of squared determinants at each rank.

For (1) we can replace the original lattice by one of minimum slope among its nonzero sublattices. The lower bound $h\gg t^{-4/3}\ln(1/t)$ at small slope passes to the original lattice since its rank and slope are both at least as large. Thus for both arguments assume every nonzero sublattice of $M$ has slope at least $t=t(M)$. We may take $t$ sufficiently small. Write $E$ for its set of used positions, $m=|E|$, $k=m-h$ and $L=\ln(1/t)$.

There is a nontorsion unit $\alpha$ at which all rows of $M$ vanish. In the native setting take $\alpha=x$. For the modular setting use the greatest-rank minimizing lattices at parameter $w=\frac12\ln 2$ for the objective
~~~math
       (s-h(N))w+\ln\det N,\qquad N\subseteq\Lambda_s .
~~~
The lattice $M$ lies in the chosen lattice at $j$. Indeed every orthogonal quotient of $M$ by a primitive sublattice has determinant at most $e^{t a}$ in rank $a$, by the slope hypothesis. Every positive rank-$`a`$ sublattice of the projection of $\Lambda_j$ off the chosen span has determinant strictly above $e^{wa}$ by lifting and the rank tie rule. Projection of $M$ factors through a contraction on its orthogonal quotient, forcing containment in the chosen span, hence in the chosen lattice by primitivity. Now the [two paddings and equal codimensions, (6)–(7)](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#one-later-increment-comes-from-a-polynomial) give a polynomial of degree below $j$ dividing these rows and an irreducible factor marked at $x$ which cannot be cyclotomic. Its root $\alpha$ satisfies
~~~math
                            H(\alpha)\le t,                              \tag{4}
~~~
where $H$ denotes log Mahler measure. Indeed put an integer basis of $M$ in echelon form by highest occupied positions and orthogonalize from low to high. Each resulting polynomial is still divisible over the reals by the primitive minimal polynomial. Each retains a nonzero integer leading coefficient. By Gauss's lemma that integer is divisible by the leading coefficient of the primitive minimal polynomial, since this holds before orthogonalization. Therefore the quotient has leading coefficient of magnitude at least one. The coefficient norm is at least the Mahler measure by Jensen and Parseval, giving (4) on multiplication. For $t<\ln 2$ the minimal polynomial must have unit leading and constant coefficients. The same argument gives (4) in the native setting.

The coordinate projections used in the [first change of slope estimate](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) give
~~~math
     1\le k,\qquad
     k\ln(1/(1-e^{-2t}))\le 2ht,\qquad k\ll ht/L.                       \tag{5}
~~~
In fact the orthogonal quotient by the kernel of any used coordinate has length at most $e^t$, and that coordinate takes a nonzero integer value on a generator. Thus the projection of each coordinate vector onto the span has norm at least $e^{-t}$. The complementary projections in $\mathbb R^E$ generate a lattice of determinant at least $1/\det M$ by completing a basis of the saturation. Apply Hadamard to $k$ independent projected vectors. Positivity of $k$ follows from the nonzero evaluation vector at $\alpha$.

For each $J\subseteq E$ the rows supported on $J$ have rank at least $|J|-k$ and determinant at most $\det M$, since projection onto the removed coordinates has integral image. If $|J|>k$, we therefore have at least $|J|-k$ independent integral relations among the powers on $J$, with coefficients of magnitude at most $e^{ht}$. To see the coefficient bound, take a basis matrix of the restricted lattice, select independent columns and multiply on the left by the adjugate of that square submatrix. The new entries are signed maximal minors, each bounded by the covolume.

## Restricting the exponents to two variables

Suppose a set $J$ of $N>k$ distinct exponents has the above relations at $\alpha$. We can first translate all its exponents by a common integer. Suppose the translated exponents are represented by
~~~math
          E_i=\langle v_i,s\rangle,\qquad
          v_i\in\{-1,0,1\}^{\ell},\quad s\in\mathbb Z^\ell,
          \qquad 1\le i\le N .                                        \tag{6}
~~~
We show that at least one of the following holds.

* The original set $J$ is contained in $U+V$ for two sets of rational numbers with $|U|,|V|\le k$.
* Some positive power $\beta$ of $\alpha$ has degree $D$ satisfying
~~~math
           \ln(2D)\ll \ell\ln(2\ell+ht+\ln(2N)).                       \tag{7}
~~~

First split the equations into smaller systems whenever there is a nontrivial partition of the sites such that every given relation still vanishes when restricted to each part. Use all restricted equations. Their coefficients remain bounded by $e^{ht}$. The sum of the codimensions of the two row spans is at most the old codimension, since the direct sum contains the old span. Repeat until no split is possible. Each terminal codimension is at least one by evaluation at $\alpha$. A singleton has a representation in the first alternative by singleton summands. If every terminal set admits the first alternative with its own codimension, take the unions of its summand sets. Their sizes are at most $k$ and the sum contains $J$.

Thus work with a nonsingleton terminal set and replace $k$ locally by the codimension of its relations. Keep $N$ as an upper bound on its size. Translate its exponents once more, using differences $z_i=v_i-v_{i_0}$ from one fixed site in this part. Let $P$ be their real span, of dimension $l$, and $F$ the lattice they generate. Its covolume is at least one by integrality. The projection of $s$ onto $P$ is a nonzero vector of the dual lattice $`F^*`$ since the original exponents are distinct. Write it as $g a$ with $g$ a positive integer and $a$ primitive in $`F^*`$. Set
~~~math
    R=\|a\|_2,\qquad \beta=\alpha^g,\qquad D=[\mathbb Q(\beta):\mathbb Q].
~~~
Our powers, after translation, are $\beta^{\langle z_i,a\rangle}$. If $l=1$, then $R=1/\det F\le1$. Some relation is nontrivial since otherwise the system would split. Clearing the lowest exponent gives a polynomial of degree at most $4\sqrt\ell$, proving (7).

For $l\ge2$, project $`F^*`$ orthogonally off $a$. The projected lattice has determinant $1/(R\det F)$ by basis completion. Applying Minkowski's convex body theorem to a cube in orthonormal coordinates gives a nonzero projection of length at most $`2\sqrt l\, R^{-1/(l-1)}`$. The plane spanned by $a$ and a lift has its full lattice in $`F^*`$ of covolume at most the product of that length and $R$. This plane lattice has a basis $b,c$ with
~~~math
          \|b\|_2\|c\|_2\ll\sqrt l\, R^{1-1/(l-1)},\qquad
                     a=u b+v c,\quad \gcd(u,v)=1.                     \tag{8}
~~~
Indeed choose a shortest vector $b$ and reduce a completing vector $c$ along it, so the sine of their angle is at least $\sqrt 3/2$. Primitivity gives the gcd assertion.

Replace the powers in the relations by the Laurent monomials with integral exponent pairs
~~~math
               w_i=(\langle z_i,b\rangle,\langle z_i,c\rangle).
~~~
These pairs are distinct since their dot products with $(u,v)$ are $\langle z_i,a\rangle$. Their affine span is the whole plane, since $z_{i_0}=0$ and the $z_i$ span $P$ which contains the independent vectors $b,c$. The polynomials vanish at $(X_0,Y_0)=(\beta^u,\beta^v)$. They retain the same coefficient rank. The two coordinates together generate $\mathbb Q(\beta)$.

### A common curve

Suppose all polynomials have a common irreducible Laurent factor over $\mathbb C$ through this point. If its Newton polygon is a segment, all its monomials lie on one affine line with a primitive integral direction $d$. In any Laurent multiple, grouping terms by cosets of $\mathbb Z d$ gives groups separately divisible by the factor, by grouping the multiplier first. Thus every relation vanishes separately at the point on each group. There are at least two occupied groups by the affine span assertion. This contradicts the terminal condition.

Otherwise choose two nonparallel edges of the Newton polygon. For either edge of direction $d$ the monomials from any one representative per line parallel to $d$ are linearly independent modulo the factor. Indeed in a nonzero multiple, the face exposed by an outward normal to this edge is a translate of the edge enlarged by the corresponding face of the multiplier. This follows by multiplying the leading parts in that direction, which cannot give zero. The multiple therefore has two sites on a common line parallel to $d$. The dimension of the span of all our monomials modulo the factor is at most the local $k$ by the relations. Thus there are at most $k$ lines for either direction. Choose independent integral linear forms killing the two respective directions. The linear form $(u,v)$ is a rational linear combination of them, so the translated exponents $g\langle (u,v),w_i\rangle$ belong to the sum of two rational sets of size at most $k$ each. Absorb the common translation into one summand. This gives the first alternative.

### Elimination with multiplicity

Now suppose no common irreducible Laurent factor passes through the marked point. Clear Laurent powers separately in each nonzero polynomial $F_i$, removing any common monomial from its terms. Their maximum degrees $A$ in $X$ and $B$ in $Y$ satisfy
~~~math
        1\le A\le 4\sqrt\ell\,\|b\|_2,\qquad
        1\le B\le 4\sqrt\ell\,\|c\|_2.
~~~
Indeed if either maximum were zero, all the resulting univariate polynomials would have a common linear factor at the marked point. Each polynomial has coefficient one-norm at most $N e^{ht}$.

Let $G$ be the gcd of all these polynomials over $\mathbb Q[X,Y]$, and $q=\deg_Y G$. It does not vanish at the marked point, nor at any conjugate. Consider the linear map over $\mathbb Q(X)$
~~~math
      (U_i)_i\longmapsto\sum_i U_i F_i,\qquad
       \deg_Y U_i\lt B,\qquad\deg_Y\Big(\sum_i U_i F_i\Big)<2B .
~~~
Its rank is $r_0=2B-q$. Divisibility gives the upper bound. For the reverse choose one polynomial of degree $B$ in $Y$ and one linear combination of degree $B$ sharing only their common gcd with it over $\mathbb Q(X)$. Such a combination exists by avoiding the leading-coefficient hyperplane and the finitely many proper subspaces imposing extra divisibility by factors of the first polynomial. For these two generators, after removing the gcd the syzygies are multiples of the pair of coprime cofactors in reversed order with one sign changed. The degree restrictions leave kernel dimension $q$.

Put $e=[\mathbb Q(\beta):\mathbb Q(X_0)]$. At every conjugate $`X_*`$ of $X_0$, the corresponding $e$ distinct values of $Y$ are common zeros of the specialized cofactors $F_i/G$, since $G$ is nonzero at each pair. At least one specialized cofactor is a nonzero polynomial, as otherwise the minimal polynomial of $X_0$ would divide all cofactors. Thus $e\le B-q$. The image at this specialization is contained in $`G(X_*,Y)`$ times the space of polynomials of degree below $2B-q$ vanishing at those $e$ values. The rank drops by at least $e$, even if the leading coefficient of $G$ vanishes.

Take a nonzero $r_0$-minor $D_X$ of the original map in coefficient coordinates. It belongs to $\mathbb Z[X]$. Each conjugate of $X_0$ is a zero of multiplicity at least $e$, by constant row operations making at least $e$ rows vanish there. Consequently the monic minimal polynomial of $X_0$ to power $e$ divides $D_X$ integrally. Its degree is $D$ and its log Mahler measure is $|u|H(\beta)$, by multiplying over all embeddings of $\mathbb Q(\beta)$ and using that $\beta$ is a unit. The determinant expansion gives
~~~math
          D\le 2AB,\qquad
          |u|H(\beta)\le\ln\|D_X\|_1
                    \le 2B\big(ht+\ln N+\ln(2B)\big).                 \tag{9}
~~~
Interchanging the variables bounds $|v|H(\beta)$ with $A$ in place of $B$. Since $`R\le |u|\|b\|_2+|v|\|c\|_2`$, (8) and (9) imply, with $R_+=\max(1,R)$,
~~~math
 \begin{aligned}
   D &\ll \ell^{3/2}R_+,
   \\ R^{1/(l-1)}H(\beta)
       &\ll \ell\big(ht+\ln(2N)+\ln(2\ell R_+)\big).
 \end{aligned}                                                         \tag{10}
~~~
Here $A,B\le AB\ll\ell^{3/2}R_+$ by (8). By [Voutier's lower bound, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4), $H(\beta)\gg 1/\ln^3(3D)$. With $y=\ln R_+$ and $Z=2\ell+ht+\ln(2N)$, (10) gives
~~~math
                   y\le C\ell\ln(Z+y).
~~~
This implies $y\ll\ell\ln Z$, for example by putting $y=\ell z$ and using $\ln(Z+\ell z)\le\ln Z+\ln(1+z)$. This proves (7) with absolute constants throughout the splitting.

## How many parameters a small slope allows

For any positive power $\beta=\alpha^g$ of degree $D$, put $K=\mathbb Q(\beta)$ and $\gamma=N_{\mathbb Q(\alpha)/K}\alpha$. Then $\gamma^g=\beta^{[\mathbb Q(\alpha):K]}$, so $\gamma$ is a nontorsion unit of degree at most $D$. Taking products over the embeddings above each embedding of $K$ gives $H(\gamma)\le H(\alpha)\le t$ by subadditivity of $\ln^+$ under multiplication. By [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401) and finiteness in bounded degree at bounded measure, this forces
~~~math
                   \ln(2D)\gg t^{-1/3}L.                              \tag{11}
~~~
Indeed the degree of $\gamma$ tends to infinity and its logarithm is at least a constant times $t^{-1/3}$ times the double logarithm of that degree. First drop the double logarithm, then substitute that lower bound back.

In particular assume $h\le t^{-2}$. By (5), $m\le 2h$ for small $t$. Equations (7) and (11) give an absolute $c_0>0$ such that
~~~math
     J\subseteq E,\quad J\ \text{represented as in (6)},\quad
     \ell\le c_0t^{-1/3}
      \quad\Longrightarrow\quad
     J\subseteq U+V,\quad |U|,|V|\le k.                               \tag{12}
~~~
For $|J|\le k$ this holds trivially. In all other cases the logarithm on the right of (7) is $O(L)$, so the degree alternative is excluded by taking $c_0$ sufficiently small.

## Arbitrary masks

Assume $h\le t^{-2}$ as the other range already implies (1). Put $a_0=\lfloor c_0t^{-1/3}\rfloor$. We claim
~~~math
                             k\gg t^{-1/3} .                           \tag{13}
~~~
A set of integers is dissociated if all its ordinary subset sums are distinct. If $E$ has a dissociated subset $J$ of size $a_0$, take its members as the parameters in (6). By (12), $J\subseteq U+V$. Choose a representation for each of its elements and draw one edge between the two summands in a bipartite graph on disjoint copies of $U$ and $V$. A cycle would give two distinct subsets with equal sums by taking alternate edges. Thus the graph is a forest, so $a_0\le 2k-1$, giving (13).

Otherwise take a maximal dissociated subset of $E$. Every member of $E$ is a signed sum of these parameters with coefficients in $`\{-1,0,1\}`$, since adding a new site creates a collision. Apply (12) to all of $E$ to get $m\le k^2$. In this case (5) implies $k\gg L/t$, stronger than (13). Combining (13) with (5) proves $h\gg t^{-4/3}L$. For $t\le h^{-1/2}$ use $L\ge\tfrac12\ln h$ and rearrange, while for $t>h^{-1/2}$ estimate (1) holds directly. This argument also applies to sublattices of the original kernel without any global minimality assumption.

## Intersecting shifts at the first change of slope

Now let $M$ attain the global minimum $\lambda=t$ at width $j$. For any sublattice $A\subseteq\Lambda_j$ define its nonnegative excess
~~~math
                  e(A)=\ln\det A-\lambda h(A).
~~~
Write $S(A)$ for its used positions. We give some details on intersections, since rank estimates alone need not keep individual positions.

For any $i\in S(A)$ the projection of the coordinate vector onto the span of $A$ has norm at least $\exp(-e(A)-\lambda)$ by the coordinate-kernel argument of (5), now using the global lower bound on the slope of the kernel. If $e(A)+\lambda\le 1/100$, deleting one used position by requiring its coordinate to vanish leaves all other used positions. Indeed loss of a second coordinate would make the two functionals proportional on the span. Their projected coordinate vectors would be collinear, impossible since the sum of their squared lengths would exceed one by the projection bound and must be at most one by Bessel's inequality. This deletion lowers the rank by one, cannot increase the determinant and increases excess by at most $\lambda$.

For $A,B\subseteq\Lambda_j$ we have
~~~math
        e(A\cap B)+e(A+B)\le e(A)+e(B).                                \tag{14}
~~~
Moreover if $e(A)+\lambda,e(B)+\lambda\le 1/100$, then
~~~math
                      S(A\cap B)=S(A)\cap S(B).                        \tag{15}
~~~
To verify both assertions put $`V=\mathop{\mathrm{span}}_{\mathbb R} A`$, $`W=\mathop{\mathrm{span}}_{\mathbb R} B`$ and $U=V\cap W$. The span of $A\cap B$ is $U$ by rationality. Put $B_0=B\cap U$. Adding $B_0$ to $A$ divides its determinant by $[B_0:A\cap B]$. Projecting the remaining part of $B$ off $V$ gives
~~~math
 \det(A+B)\det(A\cap B)
       =\det A\det B\cdot J ,
~~~
where $J$ is the volume contraction of the projection $W\ominus U\to V^\perp$. Indeed the projection of $B$ off $U$ has determinant $\det B/\det B_0$ and the further projection multiplies that determinant by $J$. This proves (14) by rank addition.

If a common position $i$ is missing from the intersection, its coordinate vector lies in $U^\perp$. Its normalized projections to $V$ and $W$ therefore belong to $V\ominus U$ and $W\ominus U$. Each makes angle at most $\arccos(e^{-1/100})$ with that coordinate vector. Their inner product is at least $2e^{-2/100}-1>0.95$. Thus projection off $V$ shrinks a unit vector of $W\ominus U$ to length less than $1/2$. Completing to an orthonormal basis gives $J<1/2$ by Hadamard. This contradicts $J\ge\exp(-e(A)-e(B))$ from nonnegative excesses. This proves (15).

### Keeping all the translates of a progression

Start with a nonzero lattice $A$ of small excess and let $s$ be the smallest distance between two positions of $S=S(A)$. There are at least two positions because all the successive intersection lattices lie in $M$ and their rows vanish at $\alpha$.

Put $A_0=A$. To form $A_{i+1}$, delete the largest used position of $A_i$, shift the resulting lattice to the right by $s$, and intersect it with $A$. At every step the support of $A_i$ lies in $S$, so the shifted lattice fits in the same width. The shift preserves relations and covolume. As long as
~~~math
                    (i+2)(e(A)+\lambda)\le 1/100
~~~
and the next support is nonempty, the preceding estimates give inductively
~~~math
 \begin{aligned}
       S(A_i)&=\{z:z,z-s,\ldots,z-is\in S\},
       \\ e(A_i)+\lambda&\le(i+1)(e(A)+\lambda).
 \end{aligned} \tag{16}
~~~
For the support identity, the removed largest position can never be needed. If $z,z-s,\ldots,z-(i+1)s\in S$, then $z$ and $z-s$ are both in $S(A_i)$, so $z-s$ survives deletion. The shifted lattice has excess at most $e(A_i)+\lambda$ and therefore meets the hypotheses for (15). Inequality (14) gives the second line by adding $e(A)$ and the one deletion cost at each step.

### A set of distinct sums and many disjoint translates

Start at $A=M$ with $e(M)=0$, and put $P=1$. Take a progression as in (16) of maximum possible length $q\ge2$ in $S$ at the smallest gap $s$. Truncate its length to $\lfloor 1/(100\lambda P)\rfloor$ if necessary. Replace $A$ by $A_{q-1}$ and multiply $P$ by $q$. Continue while $P\le1/(200\lambda)$. At every stage $e(A)+\lambda\le P\lambda\le1/100$, so (16) applies. Each new lattice is nonzero, and the process stops with
~~~math
                        1/(200\lambda)\lt P\le1/(100\lambda).
~~~
Write the successive lengths and steps as $q_i,s_i$ for $1\le i\le b$. There are $b\le\log_2 P$ stages and $P=\prod_i q_i$.

At each nonfinal stage the chosen length was maximal. Two different progressions of that length and step in the old support cannot intersect, since this would give a longer one. They cannot interlace either, since successive members are separated by the smallest gap. Their endpoints therefore differ by at least $q_i s_i$. Thus $s_{i+1}\ge q_i s_i$. By induction the total span $\sum_{i<a}(q_i-1)s_i$ of the earlier steps is strictly less than $s_a$. Consequently the set
~~~math
            C=\left\{\sum_{i=1}^b j_i s_i:0\le j_i\lt q_i,\ j_i\in\mathbb Z\right\}
~~~
has $P$ distinct elements by comparing the last differing digit. Its diameter is below $q_b s_b\le P s_b$. By (16) every used position $z$ of the final lattice gives a translate $z-C\subseteq E$. Those positions have separation at least $s_b$.

The final lattice has rank $h'$ with $h'\lambda+1/100\ge\ln\sqrt 2$ by its nonzero determinant bound, so its slope is $O(\lambda)$. Apply (1) to this lattice to obtain $h'\gg\lambda^{-4/3}$. From its at least $h'$ positions we can select $\gg h'/P\gg\lambda^{-1/3}$ disjoint translates of $-C$. Indeed take the leftmost remaining endpoint and discard all others up to one diameter to its right. Each step removes at most $P+1$ endpoints including the selected one.

Finally assume $h\le\lambda^{-2}$, since otherwise the rank lower bound in (2) holds directly. Choose a small absolute $c_1>0$ so we can retain $\lfloor c_1\lambda^{-1/3}\rfloor$ of these disjoint translates. Their union $J$ is represented as in (6) by taking their endpoints as parameters and using $\lceil\log_2 q_i\rceil$ binary places for each digit $j_i$ with parameters $2^a s_i$ and negative signs. In total this uses at most
~~~math
                 c_1\lambda^{-1/3}+2\log_2 P\le c_0\lambda^{-1/3}
~~~
parameters for a sufficiently small $c_1$ and all sufficiently small $\lambda$. Apply (12). Since $|J|\gg\lambda^{-4/3}$, we have $k\gg\lambda^{-2/3}$. Equation (5) gives the rank bound in (2). Inverting it gives (3), for instance by separating $\lambda\ge h^{-1/2}$ from $\ln(1/\lambda)>\tfrac12\ln h$.

The construction controls the rank and positions of a first minimizer as its slope tends to zero. It does not exclude such a sequence.
