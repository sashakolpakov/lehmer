# Generating the full relation lattice by binary collisions

## Every short relation from one binary fiber

Let $Q$ be monic integral of degree $k$ with unit constant term. Let $V$ be the matrix of the first $m$ powers of $X$ modulo $Q$ in power coordinates, $L=\ker V\cap\mathbb Z^m$, and

~~~math
            B_y=\{b\in\{0,1\}^m:Vb=y\}.
~~~

Use the [dual determinant and increment conditions (2)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) at width $`k<j<m`$, with $0\le\lambda\le10^{-5}$. Assume $j/m$ is sufficiently small in absolute terms.

**Theorem.** For **every** integral $y$ in $V[0.474,0.526]^m$,

~~~math
      \boxed{\quad
        L\cap[-N/1000,N/1000]^m
                    \ \subseteq\ \frac N2(B_y-B_y)
        \qquad(N\ge10^{18}\ \text{even}).\quad}                       \tag{1}
~~~

The right side means a sum of $N/2$ copies. In particular the differences of words in this **single** binary fiber generate $L$ over the integers. The number of differences needed for a relation of coefficient height $B$ is at most $5\cdot10^{17}+500B$, independently of the width. The constants here are chosen for convenience.

Such centers exist by the [integer center estimate (7)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits). In the setting of the [prescription theorem](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#a-progression-inside-the-sumset-after-fixing-digits), (1) holds for every one of its lifted targets modulo $Q$ with the allowed bits fixed. In this assertion replace $L$ by its sublattice of relations zero on the prescribed sites, and use the binary fiber with those bits prescribed.

The main step is a covering estimate with arbitrarily many rows and exact column totals. Write

~~~math
    A=\{a\in\mathbb Z^N:\sum_i a_i=0\},\qquad
    D=\mathop{\mathrm{span}} A,\qquad E=\mathop{\mathrm{span}}L.
~~~

In the ambient sup norm we prove

~~~math
                     \mu_\infty(L\otimes A)\le1.47
                                  \qquad(N\ge10^{18}).                \tag{2}
~~~

Here the lattice consists of $N$ rows in $L$ whose sum is zero. This follows by taking the differences of the first $N-1$ coordinate vectors with the last as a basis of $A$.

### From the covering to the binary fiber

For $z$ on the left of (1), prescribe row images alternately $y$ and $V\mathbf1-y$ and prescribe the vector of column totals $(N/2)\mathbf1+z$. An integral solution exists. Take any integral row of image $y$ using the initial basis columns, alternate it with its complement, and add $z$ to the first row. A real solution within $0.027$ of the half vector in each row exists as well. Alternate a preimage in $[0.474,0.526]^m$ and its complement and add $z/N$ to every row. The difference of the two solutions belongs to $E\otimes D$. Subtract a lattice vector by (2) from the integral solution. Each entry of the result is an integer within $1.497$ of $1/2$, hence is zero or one. Complement the even rows and subtract their sum from the sum of the odd rows. This proves (1).

The same proof works after fixing bits. Use only the remaining coordinates, with $y$ reduced by the contribution of the prescribed bits. The [surjectivity in (5)](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#deleting-the-prescribed-sites) supplies the integral row. The [compensation on the remaining sites](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#keeping-one-center-for-every-prescription) gives a real row within $0.026$ of the half vector. Restore the prescribed bits to every word after complementing.

## Two determinant facts

For a lattice $M$ write $\tau(M)$ for the least determinant to the reciprocal rank among its nonzero sublattices, and take duals in their real spans. We have

~~~math
          \tau(M\otimes A^\vee)
                =\tau(M)\,N^{-1/(2(N-1))}                             \tag{3}
~~~

for $M$ of positive rank. Indeed there is a unique largest-rank sublattice attaining the minimum for the tensor lattice. Existence follows by discreteness of exterior powers. For uniqueness rescale the lattice to minimum one. The determinant of a sum times that of the intersection is at most the product of the two determinants, by extending bases from the intersection and projecting orthogonally. Hence the sum of two minimizers is again minimizing. Every minimizing sublattice is saturated in its span.

This distinguished sublattice is invariant under permutations of the $N$ coordinates. Its real span is $W\otimes D$ for some subspace $W$ of the span of $M$. Indeed subtracting the transposed tuple from a tuple in the span puts every difference of two entries against the corresponding coordinate difference in the span. Permutations give all such coordinate differences. Take $W$ to be the span of the entry differences so obtained. Conversely all entries belong to $W$ since the tuple sums to zero. In a lattice basis of $A^\vee$, saturation therefore gives exactly $(M\cap W)\otimes A^\vee$. Its determinant per dimension is the product of those of $M\cap W$ and $A^\vee$ by the tensor Gram formula. Since $\det A^\vee=1/\sqrt N$ by the displayed description of a basis of $A$, this proves the lower bound in (3). Tensoring a minimizing sublattice of $M$ with $A^\vee$ proves the other bound.

For our second fact write $`\pi_D`$ for projection onto $D$, so $`A^\vee=\pi_D\mathbb Z^N`$. Let $K$ be any rank-$`r`$ sublattice of $A^\vee$, $r>0$, and write a basis as the columns of an $N$ by $r$ matrix $C$. There exist $r$ directions in $D$ such that one of the following holds.

* All directions are projected coordinates $`\pi_D e_i`$ and the absolute determinant of their pairings with the columns of $C$ is at least $0.997^r$.
* All but one are projected coordinates, the remaining direction has norm one, and the absolute pairing determinant exceeds $50$.

Indeed let $`M_0`$ be the largest absolute $r$-row minor of $C$. Its rows $`a_i`$ sum to zero and their pairwise differences are integral. They affinely span $\mathbb R^r$. Some $r+1$ rows therefore form a simplex with nonzero integral determinant of the edge vectors. Expanding along the column of ones gives $`M_0\ge 1/(r+1)`$. If $`M_0\ge0.997^r`$ the first alternative applies.

Otherwise $`r<4096`$, since $\ln(r+1)/r$ decreases and at $4096$ is less than $0.003$. Choose rows $`b_1,\ldots,b_r`$ attaining $`M_0`$ and write $`a_i=\sum_j c_{ij}b_j`$. For each $i$ the rows $`b_j-a_i`$ are integral, so

~~~math
                  M_0\left(1-\sum_j c_{ij}\right)\in\mathbb Z
~~~

by the rank-one determinant formula. Thus $`|\sum_j c_{ij}|\ge\min(1,M_0^{-1}-1)`$. One coefficient column $`c_j`$ has Euclidean norm at least $`\sqrt N\min(1,M_0^{-1}-1)/r`$ by the triangle inequality. It belongs to $D$ since $`\sum_i a_i=0`$. Replace the direction for $`b_j`$ by $`c_j/\|c_j\|`$. The pairing determinant in absolute value becomes

~~~math
         M_0\|c_j\|\ge\frac{\sqrt N}r\min(M_0,1-M_0)>50,
~~~

using $`M_0\ge1/(r+1)`$, $`1-M_0>0.003`$ and $N\ge10^{18}$. This proves the second alternative.

## The covering with exact column totals

Use the product density $f$ of the [nearly constant one-dimensional density](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-density-almost-constant-on-the-interval) in the ambient coordinates of the tensor lattice. Write $`\mathcal V(u)=\int|\partial_u f|`$. For $a=0.06$ the bounds there are

~~~math
       \mathcal V(e_j)=2/(2-a),\qquad
       \mathcal V(u)\le S\|u\|,\qquad S=\pi/\sqrt{a(2-a)}<10 .
~~~

Suppose the covering in (2) fails at $T=1.47$. The [oblique comparison (4)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#the-comparison-on-a-cube-with-arbitrary-directions) supplies a rank-$`h`$ lattice $\Gamma\subseteq(L\otimes A)^\vee$, $h>0$. For a basis $`\gamma_1,\ldots,\gamma_h`$ of $\Gamma$ and **all** directions $`u_1,\ldots,u_h`$ in $E\otimes D$ we have

~~~math
       \left(\frac{2T}{\mathrm e}\right)^h
          \left|\det\big(\langle u_i,\gamma_j\rangle\big)\right|
                        \le\prod_{i=1}^h\mathcal V(u_i).              \tag{4}
~~~

For precision, use the parallelotope with generators $`u_i/\mathcal V(u_i)`$ in that comparison when the determinant is nonzero. Each variation is positive by compact support. The projected volume divided by the projected lattice determinant is exactly $2^h$ times the absolute pairing determinant divided by the product of variations. This follows by writing the projected generators in the basis dual to the $`\gamma_j`$. The projected lattice points still lift within the fixed thickness, since the projection on the parallelotope span is invertible onto the quotient space. The support function is the sum of absolute pairings with the generators, so the mean variation cost is one. The comparison proof uses no orthogonality in these steps. In passing from finite lists of fibers to the product density one can first fix $\Gamma$ along a subsequence by using orthonormal directions in its span, then use any fixed parallelotope as above.

### The initial projection costs little

The choice of an interval and the projections follow the [rank increase argument](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#selecting-directions-using-rank-increases). We include details for uniformity in $N$. Use a starting interval of length $j$ in the undeleted problem. In the prescribed problem instead use the length $b$ of the [shortened lattice construction](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#the-covering-estimate-after-deletion). Denote this starting length by $l$. In both problems put $`\lambda_0=10^{-5}`$.

For any starting interval, let $`L_0`$ be its relation lattice embedded by zeros. Grow the interval by adjoining neighbors, skipping deleted coordinates when applicable. Denote the successive lattices after each actual enlargement by $`L_i`$, their real spans by $`E_i`$, and their orthogonal unit increments by $`z_i`$. The two linked arguments give the following properties.

* The last lattice is $L$, using the shortened lattice in the prescribed problem, and $`\tau(L_i^\vee)\ge e^{-\lambda_0}`$ at every stage.
* Each extension by one generator has orthogonal quotient length $`d_i\le e^{\lambda_0}`$. At the new coordinate $t$, the increment satisfies $`|\langle z_i,e_t\rangle|\ge e^{-\lambda_0}`$.

Choose the initial interval so that the trace of the projection onto $\mathop{\mathrm{span}}\Gamma$ summed over all ambient coordinates at all sites of that interval is at most $2hl/m$. This follows by averaging over starts, counting deleted entries as zero. Project $\Gamma$ onto $`E_i\otimes D`$ and write $`\Gamma_i`$ for its image, a sublattice of $`L_i^\vee\otimes A^\vee`$ since this is the dual of $`L_i\otimes A`$. Put $`h_0=\mathop{\mathrm{rank}}\Gamma_0`$. Then

~~~math
                     h_0=o(h) \qquad(l/m\to0)                         \tag{5}
~~~

uniformly in $N$. Indeed $\det\Gamma\le(\mathrm e S/(2T))^h$ by (4) in an orthonormal basis of its span. By (3) both the initial projection and its kernel in $\Gamma$ have determinant at least $e^{-1}$ raised to the respective ranks. The product of their determinants is $\det\Gamma$ times the product of the $`h_0`$ nonzero singular values of the initial projection restricted to $\mathop{\mathrm{span}}\Gamma$, by extending a basis of its primitive kernel. The sum of squares of these singular values is at most $2hl/m$ by the trace choice. Thus for $`h_0>0`$,

~~~math
       e^{-h}\le(\mathrm e S/(2T))^h
                          \left(\frac{2hl}{mh_0}\right)^{h_0/2}.
~~~

Taking logarithms and dividing by $h$ proves (5).

### The remaining directions

Start with an orthonormal basis of the span of $`\Gamma_0`$. At step $i$ the projection $`\Gamma_i\to\Gamma_{i-1}`$ is onto. Its kernel is contained in

~~~math
                     z_i\otimes d_i^{-1} A^\vee
~~~

by pairing with the new generator of $`L_i`$ tensored with each member of $A$. If the kernel has rank $r>0$, apply the second determinant fact to the corresponding rank-$`r`$ sublattice of $A^\vee$. For each selected direction $v\in D$ adjoin the direction $`z_i\otimes v`$. For a projected coordinate $`v=\pi_D e_j`$ the variation cost satisfies

~~~math
 \mathcal V(z_i\otimes v)
        \le 2/(2-a)+ S\sqrt{2\lambda_0+1/N}<1.073 .
~~~

Indeed, up to sign the direction differs from $`e_t\otimes e_j`$ by a vector of squared norm at most $`2(1-e^{-\lambda_0})+1/N`$. Any other selected direction has variation at most $S$.

The absolute pairing determinant on the kernel is therefore at least the product of the new variation costs divided by $1.077^r$. In the first alternative use $`e^{\lambda_0}\,1.073/0.997<1.077`$. In the second use the absolute determinant lower bound $`50e^{-\lambda_0 r}`$ and the product cost at most $10\cdot1.073^{r-1}$. A step of unchanged rank needs no additional directions.

These pairing determinants multiply. Indeed at each step lift a basis of $`\Gamma_{i-1}`$ and adjoin a basis of the kernel to obtain a basis of $`\Gamma_i`$. All previously selected directions pair to zero with the kernel and pair with the lifts as before. The initial determinant is at least $`e^{-h_0}`$, with variation cost at most $`S^{h_0}`$. Consequently (4) gives

~~~math
             \frac{2T}{\mathrm e}\le
                     (\mathrm e S)^{h_0/h}1.077^{1-h_0/h}.
~~~

This contradicts $2T/\mathrm e>1.081$ for sufficiently small $l/m$, by (5). This proves (2) and the theorem.

## A support increase inside every central fiber

For any additive reading $\psi:\mathbb Z^m\to G$ in an abelian group and $`\mathcal C=\{0,1\}^m`$, the same $`N_0=10^{18}`$ works in

~~~math
             \boxed{\displaystyle
       N_0\ln|\psi(B_y)|
              \ \ge\ \ln|(V,\psi)(\mathcal C)|-\ln|V(\mathcal C)|.}   \tag{6}
~~~

Indeed in some fiber of $V$ there are at least $`|(V,\psi)(\mathcal C)|/|V(\mathcal C)|`$ distinct values of $\psi$. Subtract a fixed binary word of that fiber. These differences are ternary elements of $L$, so their readings belong by (1) to a sum of $`N_0/2`$ copies of $`\psi(B_y)-\psi(B_y)`$. This proves (6) for every central $y$, independent of the fiber used for comparison. With prescribed bits, apply (6) to the shortened system.

Take now the [prime input with two tests](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#a-common-algebraic-reading-from-the-two-tests) at $m=d^2$, with $H\le10^{-6}$ and $d$ sufficiently large. Write $P$ for the minimal polynomial of the lifted unit $\alpha$, $r=\deg P$, and $x$ for its reduction. For a word $b$ put $`b(t)=\sum_{i=0}^{m-1}b_it^i`$. There is one power of two $q\le r/(64H)$ such that **every** target $Y$ in the [grid with local prescriptions](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#a-progression-inside-the-sumset-after-fixing-digits) satisfies

~~~math
   \boxed{\displaystyle
    \ln|\{b(x^q): b\in\mathcal C,\ b(x)=Y,
                         \ b\text{ agrees with the prescription}\}|
                           \ge\frac{m}{256 N_0}.}                    \tag{7}
~~~

This holds for every allowed prescription. The same conclusion without prescriptions holds for the reduction of every integral $y\in V[0.474,0.526]^m$ at any multiple $Q$ of $P$ satisfying the hypotheses above with $k\ln m=o(m)$.

Indeed let $q$ be the first dyadic power with log Mahler measure $`H_q`$ of $\alpha^q$ at least $1/128$. We have

~~~math
               H_q=qH/[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]
~~~

by counting embeddings. Thus such a power exists, the measure at most doubles at each step, $`H_q<1/64`$, and $`qH<r/64`$. All the binary comparisons at $\alpha^q$ agree at $x^q$ by the [norm bound (3)](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#a-common-algebraic-reading-from-the-two-tests), since $`qmH+r\ln m<\ln p`$. By the [first sign estimate](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#counting-the-powers-and-their-entropies), the log count at $x^q$ on the full word is at least $`m(1-e^{-2H_q})/2>m/160`$.

On the other hand

~~~math
             \ln|V(\mathcal C)|\le\lambda m+k\ln(4\sqrt m).
~~~

Indeed project $\mathbb Z^m$ onto $E^\perp$. The projected lattice has determinant $1/\det L$ by extending an integral basis of the primitive kernel to a unimodular basis. Its covering radius is at most $\sqrt m/2$ by coordinate rounding. Each projected binary point lies within $\sqrt m$ of zero, so the corresponding Voronoi cells fit in a cube of side $4\sqrt m$ in orthonormal coordinates. The number of points equals $`|V(\mathcal C)|`$. Finally $\ln\det L\le\lambda m$ by the full dual bound at $j$ and the successive quotient bounds.

In the prescription setting use the multiple $Q$ constructed there with $kH\ll r\ln(2r)$, hence $k\ln m=o(m)$ by the degree bound. Removing prescribed sites cannot increase the log count for $V$ and costs at most $`|F|\ln2`$ in the log count at $x^q$, where $F$ is the prescribed set. Here $`|F|\le8\cdot10^{-6}m`$ for large $d$. Indeed in an interval of the stated length $b$ the sum of column leverages is $k\ge1$, each at most $4H$. Thus $b\ge1/(4H)$, and at most $2m/b$ such intervals suffice to cover all positions. Apply (6) with $\psi$ the reading at $x^q$. The shortened binary fiber restores to words in the required prime fiber since $P\mid Q$. This proves (7).

## Common polynomial divisors and the other powers

Along any sequence of the same prime inputs with $H\to0$, we can choose a multiple $Q=P A$ for which the following stronger structural assertion holds. Here no prescriptions are needed. Put $`L_r=\ln r`$, $`\sigma=\max(1,\sqrt{H L_r\ln L_r})`$. The [longer starting width (2)–(3)](a-longer-starting-width-for-doubling-at-small-measure.md#a-stable-recurrence-for-arbitrary-rates-tending-to-zero) with $`T=L_r/2`$ gives

~~~math
    A\ \text{a product of cyclotomic polynomials},\qquad
    a=\deg A\ll r\sigma/L_r=o(r),\qquad j\le3r^{3/2},\qquad\lambda=2H.
~~~

The hypotheses there hold since $r\to\infty$ by finiteness at bounded degree and measure, and $`\sigma+\ln L_r=o(L_r)`$. Thus $j/m=o(1)$ and our theorem applies. For every integral $y\in V[0.474,0.526]^m$ let $Y$ be its reduction to the prime cycle and put

~~~math
        \mathcal B_Y=\{b\in\mathcal C:b(x)=Y\}.
~~~

Let $`R_Y`$ denote the integer span of the differences of this fiber. Writing $`T_U(m)`$ for all integral multiples of $U$ in width $m$, we obtain

~~~math
        \boxed{\displaystyle
            T_Q(m)\subseteq R_Y\subseteq T_P(m).}                    \tag{8}
~~~

The first inclusion follows from (1) and $`B_y\subseteq\mathcal B_Y`$. The second follows from the binary norm comparison. In particular the monic gcd of differences within the single prime fiber is $P$ times a divisor of $A$. Every sequence of additive labels in any abelian group whose reading is constant on $`\mathcal B_Y`$ satisfies the recurrence $Q$ at all fitting shifts. In characteristic zero the only nontorsion complex multipliers giving a constant reading on this fiber are the conjugates of $\alpha$.

Even in the original prime cycle,

~~~math
       |\{b(x^t):b\in\mathcal B_Y\}|\ge2
                                \qquad(2\le t\le d^2).               \tag{9}
~~~

Indeed a constant reading would give $Q(x^t)=0$ by (8). For any cyclotomic factor of order $l$ in $A$ we have $l=o(r)$. To check this, let $u$ count the distinct prime divisors of $l$. Their product is at least $(u+1)!$, so $u\ll\ln(2l)/\ln\ln(3l)$. By bounding the $`i`$th prime below by $2i-1$ for $i\ge2$ we have

~~~math
             l/\varphi(l)\le2\prod_{i=2}^u(1+1/(2i-2))
                               \ll\sqrt{u+1}.
~~~

Use $\varphi(l)\le a$ and $l\le2\varphi(l)^2$ to get

~~~math
       l\ll a\sqrt{L_r/\ln L_r}
         \ll r\left(1/\sqrt{L_r\ln L_r}+\sqrt H\right)=o(r).
~~~

Yet $x^t$ has order at least $d^3/t\ge d$, ruling out $A(x^t)=0$. Finally $P(X)$ and $P(X^t)$ have no common root since taking the $`t`$th power multiplies the absolute logarithmic height by $t$ and conjugates have equal positive height. Their nonzero integer resultant has log absolute value at most

~~~math
                    r^2\ln2+(t+1)rH<\ln p,
~~~

by bounding each factor $`|\alpha_i^t-\alpha_j|`$ over conjugates. Thus $P(x^t)\ne0$, proving (9).

Estimate (7) gives an exponential count at a selected power. The rate at the original multiplier is still the open question.

### Many outputs at every one of the other powers

A different choice of $Q$ gives a quantitative version of (9). Along the same sequences take $T=(\ln r)^{4/5}$ in the stable multiple construction. For every central $y$ for this $Q$ and its reduction $Y$,

~~~math
     \min_{2\le t\le d^2}\ln|\{b(x^t):b\in\mathcal B_Y\}|
                   \gg d\exp(-2(\ln d)^{4/5})=d^{1-o(1)} .           \tag{10}
~~~

Indeed $j\le3r\exp(T)$ and $a\ll r\sigma/T$ with the same $\sigma$ defined using $r$. Again all the cyclotomic orders in the extra factor are $o(r)$. To check the slightly stronger estimate needed here, the count of integers up to $z$ coprime to $2\cdot3\cdot5\cdot7$ is $(48/210)z+O(1)$ by periodicity. Hence the $`i`$th prime is at least $4i$ for all sufficiently large $i$. The product bound on $l/\varphi(l)$ used above now gives $O((u+1)^{1/4})$ by summing $1/(4i-1)$ in the logarithm. Therefore
$l\ll a(\ln r)^{1/4}=o(r)$.
This and the same resultant argument give $Q(x^t)\ne0$ throughout the range.

Let $z=x^t$. Put $w=\lceil j\ln d\rceil$. Apply (1) at width $w$ to a central fiber there, available since $j/w\to0$. The coefficient vector of $Q$ belongs to the relation lattice at width $w$. Thus there is a ternary polynomial $f$ of degree below $w$, divisible by $Q$, with $f(z)\ne0$.

In any interval of $d$ consecutive powers of $z$, the log number of binary sums is $\gg d/(\ln d)^3$. To see this translate to the first $d$ positions. If there is a nontrivial collision, strip initial zeros and choose a monic irreducible factor of its ternary polynomial vanishing at $z$ modulo $p$. Its degree is below $d$ and its log measure is at most $\frac12\ln d$ by Parseval and Jensen. Every other ternary equality lifts at a root of the same factor by the norm bound $`O(d\ln d)<\ln p`$ on the log norm. For a nontorsion root use the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and the first sign estimate. For a cyclotomic root of order $l$ we have $l\ge d$ by the order of $z$. Since $l\le2d^2$, the preceding totient bound gives at least $\gg d/(\ln d)^{1/4}$ independent initial powers. If there is no collision all binary words are distinct.

Choose one shift $`s_i`$ in each successive interval $[i(w+d),i(w+d)+d)$ for $`0\le i<h`$, with $h=\lfloor d\exp(-2(\ln d)^{4/5})\rfloor$. The shifts can be chosen so all binary sums of the $`z^{s_i}`$ are distinct. Indeed if every candidate in a block created a collision, each would be a signed sum of the preceding choices. The block would have at most $(2d+1)^h$ subset sums, contradicting the preceding lower bound. The polynomials $`X^{s_i} f`$ have disjoint supports fitting within $m$ since $h(w+d)\le m$ eventually. Every subset sum of these polynomials is a ternary relation modulo $Q$ and the $2^h$ evaluations at $z$ are distinct. Apply (1) at the full width with $`N=N_0`$ to all those relations. The count on $`\mathcal B_Y`$ has logarithm at least $`h\ln2/N_0`$, proving (10). The same fiber works for every $t$, while the auxiliary polynomials and shifts may depend on $t$.
