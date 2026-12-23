# The limit of Frobenius weights on powers and rotations

The ordinary prime weights give $9/4$ in the leading degree bound. Here we allow nonnegative scalar weights on all positive powers, all preimages and all primitive rotations simultaneously. We keep the congruences obtained by deleting powers of a prime in **both** indices, including higher congruences on chains of powers. We determine the leading optimum of this calculation, also for [semidefinite combinations](#allowing-semidefinite-combinations).

The limit is still $9/4$. This limits a specific lower-bound argument. Actual resultants may have further divisors, and the squared norm discarded in the argument may have further lower bounds. The result gives no example approaching equality among algebraic units.

## The indexed family

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit with conjugates $`z_1,\ldots,z_d`$. Assume no quotient of distinct conjugates is a root of unity. Put $H=\ln M(P)$. Index the [rational powers and rotations](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#the-polynomials-are-disjoint) by two arbitrary positive integers $i=(x,y)$. Define

~~~math
 \begin{aligned}
    m&=\gcd(x,y),\qquad a=x/m,\qquad b=y/m,\qquad
                  \rho_i=\varphi(m)/m,
    \\ F_i(X)&=\prod_{\mathop{\mathrm{ord}}\zeta=m}\prod_{\ell=1}^d
                              (X^b-\zeta z_\ell^a),
    \\ D_i&=y\rho_i=b\varphi(m),\qquad
    A_i=x\rho_i=a\varphi(m).
 \end{aligned}
~~~

These are pairwise coprime squarefree monic integer polynomials with unit constant term. Indeed their roots have absolute logarithmic height $(x/y)H/d$, so equality of roots forces equality of the reduced fraction $a/b$. It then forces equality of conjugates and rotations. Galois invariance gives integral coefficients. We have

~~~math
    \deg F_i=dD_i,\qquad \ln M(F_i)=H A_i,\qquad
    |\mathop{\mathrm{disc}} F_i|\ge|\mathop{\mathrm{disc}}P|^{D_i}.        \tag{1}
~~~

For the last inequality write $`P_a`$ for the monic polynomial on the $`a`$th powers. It still has degree $d$ and its absolute discriminant is at least that of $P$ by inclusion of the two orders. Each rotation preserves the absolute discriminant, and substitution of $X^b$ raises it to the $`b`$th power with an extra factor $`b^{bd}`$. The squared resultants between distinct rotation factors together form a nonzero rational integer by Galois invariance.

## The congruences counted

Join distinct indices if, for a prime $p$, they have the forms

~~~math
      i=(p^r u,p^s v),\qquad j=(p^{r'}u,p^{s'}v),
                         \qquad p\nmid uv .
~~~

The prime is unique since the two indices differ in at least one coordinate. Count each edge once. Give the edge the coefficient

~~~math
  c_{ij}=\min(D_i,D_j)\ln p\cdot
   \begin{cases}
     1+\min(r,r') &s=s'=0,
     \\ \max(1,\min(r,r')) &s=s'>0,
     \\ 1 &s\ne s'.
   \end{cases}                                                       \tag{2}
~~~

Then

~~~math
               \ln|\mathop{\mathrm{Res}}(F_i,F_j)|\ge d c_{ij}.        \tag{3}
~~~

To see this write $`B=F_{(u,v)}`$ and $`B_l`$ for the monic polynomial on the $`l`$th powers of its roots, retaining multiplicities. There is the exact identity

~~~math
   F_{(p^r u,p^s v)}(X)=
   \frac{B_{p^r}(X^{p^s})}
        {\begin{cases}
             B_{p^{r-1}}(X^{p^{s-1}})& r,s\ge1,
             \\ 1&\text{otherwise}.
         \end{cases}}                                                \tag{4}
~~~

Indeed put $`m_0=\gcd(u,v)`$ and $h=\min(r,s)$. Taking $`p^r`$th powers commutes with taking the $`v/m_0`$ preimages and permutes the primitive $`m_0`$th rotations. Factoring the numerator using $`p^h`$th roots of those rotations gives every rotation of order $`m_0p^j`$ for $0\le j\le h$ once, with common exponents $`p^{s-h}v/m_0`$ on $X$ and $`p^{r-h}u/m_0`$ on the conjugates. The denominator removes exactly $`j<h`$.

Modulo $p$, $`B_{p^r}(X^{p^s})`$ reduces to $`B(X)^{p^s}`$ by Frobenius. Thus the two reductions in (3) are powers of the same polynomial, with gcd of degree $`d\min(D_i,D_j)`$. This gives the factor with multiplier one in (2). For example in the Sylvester matrix the nullity modulo $p$ is the degree of this gcd, so the determinant is divisible by $p$ to at least that power.

For $l\ge1$ we have coefficientwise

~~~math
                      B_{p^l}\equiv B_{p^{l-1}}\pmod{p^l}.
~~~

Each elementary symmetric function in the powered roots is the trace of the corresponding power of an exterior power of an integral companion matrix. For any integral matrix, expand the trace of its $`p^l`$th power in closed walks, grouping by cyclic shifts. Each orbit of least period $p^j$ contributes $`p^j t^{p^{l-j}}`$ for the product $t$ around the primitive walk. When $j=l$ this is divisible by $p^l$. When $`j<l`$, subtract the corresponding contribution at length $`p^{l-1}`$ and use $`t^{p^k}\equiv t^{p^{k-1}}\pmod{p^k}`$ for integers $t$, by induction from Fermat's congruence.

Consequently at $s=s'=0$ the polynomials are congruent modulo $`p^{1+\min(r,r')}`$. At $`s=s'>0`$ and $\min(r,r')\ge1$, both numerators and both denominators of (4) agree modulo $`p^{\min(r,r')}`$. Monic division gives the same congruence on the quotients. In these cases the two degrees agree, and evaluation at all roots of one polynomial gives the indicated higher power of $p$ in the resultant. This proves (3).

## The precise optimization

For a nonzero finitely supported family of real weights $`w_i\ge0`$ put

~~~math
     Q=\sum_i D_i w_i^2,\qquad U=\sum_i D_i w_i,\qquad
     V=\sum_i A_i w_i,\qquad
     \mathcal B_H(w)=
         \frac{2\sum_{\{i,j\}} c_{ij}w_iw_j-2HUV}{Q}.                \tag{5}
~~~

The sum is over all edges of (2). For the original polynomial write $`\mathfrak D=\ln d-d^{-1}\ln|\mathop{\mathrm{disc}}P|`$. The [positive kernel inequalities (5)–(6)](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#a-positive-kernel-for-the-log-distances) imply for every $`t>0`$

~~~math
       \mathfrak D\ge \mathcal B_H(w)
               -\ln\frac{1}{d(1-e^{-t})}-\frac{td U^2}{2Q}.          \tag{6}
~~~

Indeed expand the nonnegative squared norm of the sum of the root vectors of the $`F_i`$ with weights $`w_i`$. Use (1) for each diagonal and (3) on the edges, and discard the other nonnegative log resultants and all nonnegative corrections to the log resultants. The measure term after division by $d$ is $2HUV$. The two costs subtracted in (6) have positive sum, since $U^2\ge Q$ and $-\ln(dt)+td/2\ge1-\ln2$.

For any $`H>0`$ set

~~~math
              Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad W=ZL .
~~~

**Theorem.** As $H\to0$, the formal optimization satisfies

~~~math
                    \boxed{\displaystyle
                \sup_w\mathcal B_H(w)=(1+o(1))W.}                    \tag{7}
~~~

This holds even if the multiplier in (2) is increased to $1+\min(r,r')$ on **every** edge. This last enlargement is only for the upper bound. We make no divisibility claim for the enlargement.

There is also a necessary form of the weights for equality. Normalize $Q=1$ and write $`z_i=\sqrt{D_i}\,w_i`$ in the rest of the proof, where from here on $z$ denotes a normalized weight. Put $Y=4Z^2L/3$. If $`\mathcal B_H(w)/W\to1`$, there is a center $(x,y)$ with $`A_{(x,y)}=1`$, possibly varying with $H$, such that

~~~math
   \boxed{\begin{aligned}
     z_{(x,y)}&=\sqrt{2/3}+o(1),
     \\ \sum_{p\ \mathrm{prime}}\left(
           z_{(xp,y)}-\frac{\sqrt{3/2}}Z(1-p/Y)_+\right)^2&=o(1),
     \\ \sum_{i\notin\{(x,y)\}\cup\{(xp,y):\,p\ \mathrm{prime}\}}
                                                   z_i^2&=o(1).
   \end{aligned}}                                                    \tag{8}
~~~

The possible centers have $x=1$, or $x=2$ with $2\mid y$. Their polynomials are pure substitutions in $P$ or its sign twist.

For the lower bound in (7) take the center $(1,1)$ with weight one and the prime indices $(p,1)$ with weights $`3(1-p/Y)_+/(2Z)`$. The [prime sums (7)](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#the-cancellation-at-one-polynomial) give

~~~math
  Q\sim3/2,\quad U\sim Z/2,\quad V\sim 2Z^3L/9,\quad
                    \sum_{\{i,j\}}c_{ij}w_iw_j\sim W.
~~~

Thus $`\mathcal B_H(w)\sim W`$. Taking $t=Q/(dU^2)$ costs only $O(L)$ in (6). Since $\mathfrak D\le\ln d$, this is the usual leading coefficient $9/4$ in the degree bound. The upper bound in (7) concerns all choices in (5), including supports of unbounded size and location.

## Edges changing the second coordinate

We work with the enlarged coefficients. Assume $Q=1$ and the score is nonnegative. The normalized coefficient of an edge is

~~~math
    e_{ij}=\frac{c_{ij}}{\sqrt{D_i D_j}}
         =\sqrt{\frac{\min(D_i,D_j)}{\max(D_i,D_j)}}\,
                                        (1+\min(r,r'))\ln p .
~~~

First remove edges for which

~~~math
           M_{ij}=\max(A_i,A_j,D_i/D_j,D_j/D_i)>Z^5 .
~~~

In fact $`x\le 2A_i^2`$ at $i=(x,y)$, since $x=a m$ and $m\le2\varphi(m)^2$. The last inequality follows by taking prime factors, since $p^j/\varphi(p^j)^2\le1$ for odd $p$ and at most two for $p=2$. Also the ratio $`\rho_i/\rho_j`$ on an edge lies between $1/2$ and $2$, as only the factor at $p$ can change. Thus $`\ln p\ll\ln(2M_{ij})`$. Either $p$ divides one of the first coordinates, or the second coordinates differ by a factor at least $p$. We also have $\min(r,r')\ln p\le\ln x$. It follows that

~~~math
        \frac{c_{ij}}{D_i A_j+D_j A_i}
                       \ll\frac{\ln(2M_{ij})}{M_{ij}}.
~~~

Hence removing these edges for an upper bound costs at most $o(H)UV$. Replace $H$ in the remaining penalty by $H'=(1-o(1))H$ accordingly.

On the remaining edges $`p\le 2Z^{10}`$, both first coordinates are at most $`2Z^{10}`$, and $`|s-s'|\ll L`$. For each prime at a given vertex there are $O(L^2)$ possible neighbors from the choices of $r',s'$. Each normalized coefficient is $O(L)$. The maximum absolute row sum of the normalized adjacency matrix is at most $`Z^{12}`$ for large $Z$. Thus nonnegativity of the initial score gives $`UV\ll Z^{12}/H'\le Z^{16}`$ for large $Z$. By Cauchy–Schwarz,

~~~math
                   \left(\sum_i z_i\right)^2
                       \le U\sum_i w_i\le UV.
~~~

We can omit coordinates $`z_i\le Z^{-50}`$ at an edge cost $o(1)$. Their squared sum is at most $`Z^{-50}\sum z_i\le Z^{-42}`$ and the operator norm is at most the maximum row sum. Omission decreases the height penalty. There remain at most $`Z^{58}`$ vertices.

At any remaining vertex the sum of the squares of the coefficients on edges changing $y$ is $O(L^5)$. Indeed for such an edge $`\min(D_i,D_j)/\max(D_i,D_j)\le 2/p`$, so this follows from

~~~math
                      \sum_{p\le2Z^{10}} O(L^4/p)\ll L^5 .
~~~

We can orient these edges with maximum outdegree $O(L^3)$. To prove this, take any subset of $N$ vertices, and choose one of them uniformly at random. Write $`X_p`$ for its pair of valuations at $p$, considering the finite list of all primes appearing in the labels. If $`N_p`$ of the vertices have a neighbor in the subset differing only at $p$, then

~~~math
          (N_p/N)\ln 2\le
                        \mathcal H(X_p\mid (X_l)_{l\ne p})
~~~

where $\mathcal H$ is Shannon entropy. Indeed conditionally the choice is uniform on a fiber, and each indicated vertex belongs to a fiber of size at least two. The sum of the right sides over $p$ is at most the joint entropy $\ln N$, by the chain rule and conditioning on all other coordinates instead of just the earlier ones. Thus there are at most $O(L^2 N\ln(2N))=O(L^3 N)$ edges in the subset. Repeatedly remove a vertex of degree $O(L^3)$ and direct its remaining edges outwards.

Cauchy–Schwarz now gives

~~~math
     \sum_{i\to j} e_{ij}z_i z_j
        \le\left(\sum_{i\to j} z_i^2\right)^{1/2}
           \left(\sum_{i\to j}e_{ij}^2 z_j^2\right)^{1/2}
        \ll L^4=o(W).                                                \tag{9}
~~~

This bound allows a second coordinate divisible by arbitrarily many small primes.

## Within one second coordinate

Split the remaining vertices by $y$. The height penalty is at least the sum of the separate penalties. For the moment work inside one part, writing $`z_x=z_{(x,y)}`$ and $`\rho_x=\rho_{(x,y)}`$. Omit parts of nonpositive score, defined by their remaining internal edges less their own penalty. Normalize $`\sum_x z_x^2=1`$ within any positive part. All error bounds in this step are uniform in the part, so undoing the normalization multiplies the errors by the original squared sum.

We may drop isolated vertices, which only cost height and squared weight. The remaining first coordinates are at most $`2Z^{10}`$. Here $`\rho_x\gg1/L`$, since a product of $k$ distinct factors $1-1/p$ is at least $`\prod_{j=1}^k j/(j+1)=1/(k+1)`$ and $k\le\ln x/\ln 2$. Put

~~~math
        S=\sum_x z_x,\qquad T=\sum_x x z_x .
~~~

The penalty in this part is

~~~math
       2H'\Big(\sum_x\sqrt{\rho_x}\,z_x\Big)
           \Big(\sum_x x\sqrt{\rho_x}\,z_x\Big)
                                \gg (H'/L)S T .                      \tag{10}
~~~

All remaining edges go from a center $x$ to a multiple $k=xp^l$, $l\ge1$. At a given $k$ the sum of incoming coefficients is $O(L^2)$, since it is bounded by

~~~math
        \sum_{p^j\parallel k}\sum_{l=1}^j (j-l+1)\ln p
                         \ll (1+\ln k)\ln k .
~~~

Using $`z_x\le1`$ bounds the total edge contribution by $O(L^2 S)$. Positivity of this part gives $T\ll Z^3 L^3$. Splitting the sum $S$ at $`T^{2/3}`$ and applying Cauchy–Schwarz on the first interval gives $`S\ll T^{1/3}\ll ZL`$.

The following deletions cost $o(W)$ in the edge term. We may retain the entire penalty during the deletions.

* Centers with $`z_x\le L^{-4}`$ cost $`O(L^{-4}L^2 S)`$. Outputs $`k>K=Z^2 L^7`$ cost $O(L^2 T/K)$.
* The remaining centers have total weight at most $L^4$ since their squared sum is at most one. For those with $`x>M=L^{24}`$ there are at most $K/M$ possible outputs per center. Their cost is $`O(L^5\sqrt{K/M})`$ by Cauchy–Schwarz and the bound $O(L)$ per edge.
* For each center the number of outputs using $p\le M$ with $l=1$, or using $l\ge2$, is $O(M+\sqrt K\ln K)$. Thus these cost $`O(L^5\sqrt{M+\sqrt K\ln K})`$.

The only edges left are $x\to xp$ with $x\le M$ and primes $`p>M`$. Each output uniquely determines its center and its prime, as the largest prime factor is $p$. No output is a center. Hence these are disjoint stars. On their edges the coefficient is at most $\ln p\le (2+o(1))L$ and $`\rho_{xp}\ge(1-1/p)\rho_x`$.

## The bound on a star

For any such star let $`c=z_x`$ at the center and write $`b_p=z_{xp}`$ on its retained edges, extending $`b_p`$ by zero elsewhere. Put

~~~math
              s=\sum b_p,\quad t=\sum p b_p,\quad q=\sum b_p^2 .
~~~

Keep the penalty using just the leaves of this star against each other. By (10) it is at least $`(2-o(1))H A_{(x,y)}s t`$, with $`A_{(x,y)}=x\rho_x\ge1`$. The edge contribution is at most $(4+o(1))L c s$.

Stars with $`s\le Z L^{-2}\sqrt q`$ have aggregate edge contribution $o(W)$ by Cauchy–Schwarz over their disjoint centers and leaves. For the others we claim the uniform bound

~~~math
                    t\ge(8/9-o(1))L s^3/q.                          \tag{11}
~~~

Take $R=8Ls^2/(3q)$. We have $s^2/q\le K$ and $`s^2/q>Z^2/L^4`$, hence $\ln R\sim 2L$ uniformly. By the prime number theorem,

~~~math
        s-t/R\le\sum_p (1-p/R)_+ b_p
               \le\sqrt{q\sum_p(1-p/R)_+^2}
               =(1+o(1))\sqrt{qR/(6L)}
               =(2/3+o(1))s .
~~~

This gives (11).

Write $`A=A_{(x,y)}`$. Divide the score on this star by $W$ and use $H=9/(4Z^3)$. For some uniform $\delta\to0$ with $`0<\delta<1`$ we have the upper bound

~~~math
      4(1+\delta)c(s/Z)-4(1-\delta)A(s/Z)^4/q .
~~~

Put $`u=((1-\delta)A/(1+\delta))^{1/3}s/Z`$. The last expression equals

~~~math
 \frac{(1+\delta)^{4/3}}{(1-\delta)^{1/3}A^{1/3}}
      \left(4cu-4u^4/q\right)
   =\frac{1+o(1)}{A^{1/3}}
      \left(c^2+q-(c-2u)^2-\frac{(q-2u^2)^2}{q}\right).              \tag{12}
~~~

Summation of the bound $(1+o(1))(c^2+q)$ over the disjoint stars, undoing the normalization in every part and using (9), proves the upper bound in (7). The proof has kept only the penalties within the leaves of single stars in (12). All other terms of the penalty between the retained stars are available for an additional subtraction.

## Necessity of a single center

Assume equality in (7) to leading order. Use the global normalization $Q=1$ again, so all quantities on each star are in that normalization. The retained stars of (12) must carry squared weight $1-o(1)$, since the errors were $o(W)$ even after summation. Moreover $A$ is a positive integer, so those with $A\ge2$ carry only $o(1)$ by the factor $`A^{-1/3}`$ in (12). The remaining stars have $A=1$, which means $a=1$ and $m=1$ or $2$, giving the stated centers.

For an $A=1$ star write $h=c^2+q$ and let its gap be

~~~math
           G=(c-2u)^2+(q-2u^2)^2/q .
~~~

The sum of all these gaps is $o(1)$. Discarding a further $o(1)$ of squared weight we may suppose $G=o(h)$ uniformly, by applying Markov's inequality with a threshold tending to zero sufficiently slowly. The two squares then imply

~~~math
          c^2/h\to2/3,\qquad q/h\to1/3,\qquad
                     s/(Z\sqrt h)\to1/\sqrt 6                       \tag{13}
~~~

uniformly. Indeed $c-2u=o(\sqrt h)$ and $`q-2u^2=o(\sqrt{hq})=o(h)`$.

Let $`U_j,V_j`$ denote the contributions to $U,V$ of the leaves alone of such a star $j$, and $`h_j`$ its squared weight including the center. The retained penalty satisfies $`2H' U_j V_j\gg W h_j`$ by (11) and (13). Between two different stars the omitted penalty is therefore

~~~math
        2H'(U_j V_l+U_l V_j)\ge4H'\sqrt{U_jV_jU_lV_l}
                                     \gg W\sqrt{h_j h_l}.
~~~

These costs can be kept across different $y$ as well as within one $y$, since dropping parts of nonpositive score removed only their internal penalty and edges, and all the cross terms have the same sign. The total of the displayed costs must be $o(W)$ by equality. Thus $`\sum_{j<l}\sqrt{h_jh_l}=o(1)`$ while $`\sum h_j=1-o(1)`$. Since all $`h_j\le1`$, we have $`\sum_{j<l}h_jh_l=o(1)`$, and so $`\max h_j\to1`$.

For this dominant star equality is necessary also in (11) to relative error $o(1)$. Otherwise its penalty increases by a fixed proportion of $W$ along a subsequence by (13). Hence $R\sim Y$ and $s-t/R=(2/3+o(1))s$. Cauchy–Schwarz in (11) approaches equality, giving

~~~math
  \sum_p\left(b_p-
         \sqrt{\frac{q}{\sum_l(1-l/R)_+^2}}\,(1-p/R)_+\right)^2=o(1)
~~~

where both sums use primes. The square root is asymptotic to $`\sqrt{3/2}/Z`$ by (13) and the prime number theorem. Replacing $R$ by $Y$ changes the vector by $o(1)$ in Euclidean norm since $R/Y\to1$ and the two supports together contain $O(Z^2)$ primes. The original weights on omitted leaves have squared sum $o(1)$, proving (8).

## Allowing semidefinite combinations

There is a stronger limitation. For any finite index set write $C$ for the symmetric matrix with off-diagonal entries $`e_{ij}=c_{ij}/\sqrt{D_iD_j}`$ on the edges, and zero elsewhere including the diagonal. Put

~~~math
              l_i=\sqrt{D_i},\qquad r_i=A_i/\sqrt{D_i}.
~~~

**Theorem.** Allow any real positive semidefinite matrix $G$ of trace one with all entries nonnegative, on any finite set of indices. Then

~~~math
     \boxed{\displaystyle
       \sup_G\left(\mathop{\mathrm{tr}}(CG)-2H l^{\mathsf T}G r\right)
                                      =(1+o(1))W .}                 \tag{14}
~~~

The upper bound again permits the enlarged coefficients from (7). Only the scalar case needs the description (8) of near equality.

Equivalently, with $\lambda=(1+o(1))W$ chosen uniformly, on **every** finite index set there exists a positive semidefinite matrix $K$ with the entrywise bounds

~~~math
        K_{ij}\le \lambda\mathbf1_{i=j}
                        +H(l_i r_j+r_i l_j)-C_{ij}.                  \tag{15}
~~~

Indeed (14) with $\lambda$ the supremum says that the right side in (15) has nonnegative trace pairing with all positive semidefinite entrywise nonnegative matrices. Thus it belongs to the sum of the positive semidefinite cone and the symmetric entrywise nonnegative cone. To verify this by separation, the sum is closed because a bound on the diagonal of the sum bounds the diagonal and hence every entry of the positive semidefinite summand. Any separating matrix must itself be positive semidefinite by testing rank one matrices, and entrywise nonnegative by testing single symmetric entries. Taking the positive semidefinite summand gives (15). Conversely (15) bounds the trace pairing in (14).

These entry bounds use the normalization by $`\sqrt{dD_i}`$ on each root vector and omit the positive damping error. Thus the leading value is feasible even with all the listed pairwise upper bounds imposed at once. This is a statement about abstract Gram matrices. It does not construct polynomials realizing them.

### A matrix entropy inequality

We need a substitute for the restriction to polynomially many vertices used in (9). Suppose $G$ has the hypotheses of (14). Let $\Pi$ delete entries outside the diagonal, and let $`\Pi_{-p}`$ keep entries between indices agreeing in all valuations except possibly at $p$. In particular it keeps all diagonal entries. On any finite support it suffices to consider the primes occurring in the labels. Put $`f(B)=\mathop{\mathrm{tr}}(B\ln B)`$, with $0\ln0=0$. Then

~~~math
  \boxed{\displaystyle
   \sum_p\left(f(\Pi_{-p}G)-f(\Pi G)\right)
              \le f(G)-f(\Pi G)\le\ln\sum_{i,j}G_{ij}.}              \tag{16}
~~~

Here and below a deletion using a partition of the indices keeps the diagonal blocks of the partition. We include a proof of the matrix step. First assume $G$ positive definite, and for positive definite $B,D$ write
$`\mathcal D(B,D)=\mathop{\mathrm{tr}}(B(\ln B-\ln D))`$. This function is jointly convex. To check it, let $`L_B,R_D`$ act by left and right multiplication on real matrices with the Frobenius inner product. They are commuting positive definite operators, and

~~~math
 \mathcal D(B,D)=\int_0^\infty
      \left(\left\langle B,(R_D+tL_B)^{-1} B\right\rangle
                             -\frac{\mathop{\mathrm{tr}}B}{1+t}\right)dt.
~~~

Indeed use a left eigenbasis of $B$ and right eigenbasis of $D$. Each pair of eigenvalues $b,d'$ contributes the squared overlap of the corresponding unit eigenvectors times the integral of $b^2/(d'+tb)-b/(1+t)$, which is $b\ln(b/d')$. The first term of the integrand is the supremum over all matrices $X$ of

~~~math
       2\langle B,X\rangle-\langle X,(R_D+tL_B)X\rangle ,
~~~

affine in $B,D$. This proves the convexity.

A block deletion $\Delta$ averages conjugations by diagonal sign matrices, with one independent sign per block. Therefore $\mathcal D(\Delta B,\Delta D)\le\mathcal D(B,D)$ by convexity and invariance under simultaneous orthogonal conjugation. Also

~~~math
               \mathcal D(B,\Delta B)=f(B)-f(\Delta B)
~~~

since $\ln(\Delta B)$ is block diagonal. The difference is nonnegative by applying $\Delta$ to both arguments, which leaves two copies of $\Delta B$.

Now order the primes and impose agreement at each prime in turn. The sum of the successive differences in $f$ telescopes to $f(G)-f(\Pi G)$, since the full valuation list determines the vertex. For the step imposing agreement at $p$, apply to both arguments in $\mathcal D$ the deletion imposing agreement at all remaining primes. The step is then bounded below by $`f(\Pi_{-p}G)-f(\Pi G)`$. This proves the first inequality of (16).

For the upper bound let $B$ be diagonal with entries $`b_i=\sum_j G_{ij}`$. We have $B-G\succeq0$ by the weighted graph Laplacian identity, using nonnegative entries. Hence $\ln B\succeq\ln G$ by integrating the difference of the inverses of $G+tI,B+tI$ for $t\ge0$. Writing $`a_i=G_{ii}`$ gives

~~~math
         f(G)-f(\Pi G)\le\sum_i a_i\ln(b_i/a_i)
                                 \le\ln\sum_i b_i
~~~

by Jensen. This finishes (16) when $G$ is positive definite. Replacing $G$ by $`(G+\delta I)/\mathop{\mathrm{tr}}(G+\delta I)`$ and sending $\delta$ to zero proves (16) generally. The same approximation applies to the block differences used below.

### Estimating the edges changing $y$

Write $`y_i`$ for the second coordinate of $i$. Represent $`G_{ij}=z_i\cdot z_j`$ by real vectors $`z_i`$, so $`\sum_i\|z_i\|^2=1`$ and all inner products are nonnegative. It suffices to consider a nonnegative score in (14). Remove the edges with $`M_{ij}>Z^5`$ as before, paying the same $o(H)$ reduction to $H'$ in the penalty since $`G_{ij}\ge0`$. The row sum bound $`Z^{12}`$ on the remaining matrix gives

~~~math
        \sum_{i,j}G_{ij}\le l^{\mathsf T}G r\le Z^{16}.
~~~

The first inequality follows by symmetrizing $`l_i r_j`$ and using $`(l_i r_j+l_j r_i)/2\ge\sqrt{A_i A_j}\ge1`$. For the second, the remaining edge score is bounded by the operator norm since $G$ is positive semidefinite of trace one. In (16) the upper bound is therefore $O(L)$.

For a fixed prime $p$ the remaining edges at $p$ changing $y$ have degree $O(L^2)$ by the neighbor count preceding (9). Split them into $O(L^2)$ matchings by coloring the edges greedily. In each matching delete all entries of $`\Pi_{-p}G`$ except the diagonal and the matched pairs. By contraction of $\mathcal D$ applied also to $\Pi G$, the sum over matched pairs of the individual two by two differences is at most $`f(\Pi_{-p}G)-f(\Pi G)`$.

For a two by two positive semidefinite block of trace $`t>0`$, diagonal entries $a,b$ and off-diagonal $c$, the difference in $f$ upon deleting $c$ is at least $2c^2/t$. Indeed put $`u=|a-b|/t`$ and $`v=\sqrt{u^2+4c^2/t^2}`$. The difference is $t(F(v)-F(u))$ with

~~~math
     F(x)=\tfrac{1+x}2\ln\tfrac{1+x}2+\tfrac{1-x}2\ln\tfrac{1-x}2.
~~~

Use $F'(x)\ge x$ for $`0\le x<1`$ and continuity at one. The difference is zero for a zero block. Summing over matchings and then primes yields

~~~math
            \sum_{\{i,j\}:\ y_i\ne y_j}
                      \frac{G_{ij}^2}{G_{ii}+G_{jj}}\ll L^3
~~~

on the remaining edges, with zero terms at zero denominators. Since the sum of $`e_{ij}^2`$ in each row on these edges is $O(L^5)$, Cauchy–Schwarz gives

~~~math
       \sum_{\{i,j\}:\ y_i\ne y_j}e_{ij}G_{ij}
          \ll L^{3/2}
              \left(\sum_{\{i,j\}:\ y_i\ne y_j}
                   e_{ij}^2(G_{ii}+G_{jj})\right)^{1/2}
          \ll L^4=o(W).                                              \tag{17}
~~~

### Projecting onto the sum of the leaves

Again work with a single $y$, dropping cross penalties, isolated vertices and parts with nonpositive internal score. Normalize $`\sum_x\|z_x\|^2=1`$ in this part. Put $`S=\sum_x z_x`$ and $`T=\sum_x x z_x`$, now vectors. By the argument of (10) the penalty is at least a constant times $(H'/L) S\cdot T$, since all inner products are nonnegative.

For any set $I$ of outputs $k$, the edge contribution at these outputs is at most

~~~math
                  O(L^2)\left\|\sum_{k\in I}z_k\right\|.              \tag{18}
~~~

For each output having incoming edges, choose an incoming center $x(k)$ maximizing $`z_x\cdot z_k`$. The sum of coefficients there is $O(L^2)$. Group the chosen terms by center and use Cauchy–Schwarz to bound their sum by
$`\left(\sum_x\|\sum_{k:x(k)=x}z_k\|^2\right)^{1/2}`$. The inner sums are over subsets of $I$ which are pairwise disjoint, so this is at most the norm in (18).

Thus $`S\cdot T\ll Z^3L^3\|S\|`$ by the positivity of the score in this part. Project $`z_x`$ onto $`S/\|S\|`$. These projections are nonnegative, have squared sum at most one, sum $`\|S\|`$ and first moment $O(Z^3L^3)$. The same split used after (10) gives $`\|S\|\ll ZL`$. For $K=Z^2L^9$,

~~~math
           \left\|\sum_{k>K}z_k\right\|^2
                      \le (S\cdot T)/K\ll Z^2 L^{-5}.
~~~

So (18) permits deleting outputs above $K$ at cost $o(W)$. For $`M=L^{24}`$ delete all remaining edges with center above $M$ or multiplier other than a single prime larger than $M$. At most $O(L)$ deleted edges enter each output, at most $O(K/M+M+\sqrt K\ln K)$ leave each center, and each coefficient is $O(L)$. Applying Cauchy–Schwarz to the two endpoint norms over the deleted edges bounds their cost by

~~~math
                   O\!\left(L\sqrt{L(K/M+M+\sqrt K\ln K)}\right)
                              =o(W).
~~~

There remain disjoint stars. In one of them let $`R=\sum_p z_{xp}`$ be the sum of its leaf vectors. For $R\ne0$ set $`b_p=z_{xp}\cdot R/\|R\|`$ and $`c=\|z_x\|`$. All $`b_p`$ are nonnegative, $`s=\sum b_p=\|R\|`$, $`t=\sum p b_p`$ and $`q=\sum b_p^2\le\sum_p\|z_{xp}\|^2`$. If $R=0$ all leaves vanish. The edge term is at most $(4+o(1))L c s$. The leaf penalty is at least $`(2-o(1))H A_{(x,y)}s t`$ since $`R\cdot\sum p z_{xp}=s t`$. Now (11)–(12), including the estimate for small $s$, apply to these scalar projections without loss in the upper bound. Sum over stars and undo each normalization. This and (17) prove (14) since the scalar choice gives the lower bound.

In particular, a leading improvement using this family needs additional information beyond (1) and the divisors in (2). Examples of such information are excess valuations or other common reductions of different lists, and positive lower bounds for the kernel energy or the close-pair corrections discarded in (6). The [simultaneous rotation restrictions](rotations-and-prime-exponents-at-the-leading-rate.md#uniform-estimates) specify how small some of those additional quantities would have to be at the leading rate. Their incompatibility with that rate remains unproved.
