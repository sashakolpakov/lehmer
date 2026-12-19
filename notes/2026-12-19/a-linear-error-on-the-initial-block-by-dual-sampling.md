# A linear error on the initial block by dual sampling

Let $z_1,\ldots,z_N$ be the first $N$ images of a nonzero element under an automorphism of an abelian group, starting with the element itself. Write $r$ for the largest number of sites with all binary sums distinct. For $J\subseteq[N]$ let $\Lambda_J$ consist of integer relations on the indicated steps. Use covolumes in the real spans and put $\det 0=1$. Define

~~~math
  B_t(J)=\min_{A\subseteq\Lambda_J}
           \big((|J|-\mathrm{rank}\,A)t+\ln\det A\big),
       \qquad u=\ln\sqrt2,\qquad s=u/2 .
~~~

The minimum is over sublattices. Write $M_t(J)$ for the minimizer of largest rank.

**Theorem.** Put $M=\min(N,8192r)$. Simultaneously at all $0\lt m\le1$,

~~~math
   \boxed{\displaystyle
     B_u([N])\le B_{u+\frac12\ln(1/m)}([M])
                            +\frac{M+(N-M)m}{2}.}                      \tag{1}
~~~

Taking $m=2/q^2$ puts the threshold on the initial block at $\ln q$. In particular $q=\lceil\sqrt{2N/r}\rceil$ gives an additive error $O(r)$. This removes the logarithm in the error of the [successive cost bound](sampling-powers-by-successive-lattice-costs.md) while keeping the sites consecutive. For [sites chosen freely](one-set-of-sites-for-all-larger-alphabets.md) one can omit the automorphism hypothesis.

## A weight budget from sampling a dual family

Write $E_i$ for the orthogonal complement in $\mathbb R^i$ of the real span of $M_s([i])$. We claim there exist nonnegative $a_1,\ldots,a_N$ of sum at most $M$ such that

~~~math
            y_i^2\le\sum_{j\lt i}a_j y_j^2
                       \qquad(i>M,\ y\in E_i).                         \tag{2}
~~~

If $M=N$ this is vacuous. Suppose $M\lt N$. By finite dimensional separation it suffices to prove the following bound. For each $i>M$ take a positive semidefinite $i$-by-$`i`$ matrix $X_i$ with range contained in $E_i$. Then

~~~math
    \sum_{i>j}(X_i)_{jj}\le1\quad(1\le j\le N)
          \quad\Longrightarrow\quad
                   D:=\sum_i(X_i)_{ii}\le M ,                         \tag{3}
~~~

where $X_i=0$ for $i\le M$.

Indeed work in the product of the spaces of symmetric forms on the $E_i$ for $i>M$. The tuples with components $\sum_{j<i}a_j y_j^2$, for nonnegative weights of sum at most $M$, form a compact convex set. Subtracting the product of the positive semidefinite cones gives a closed convex set. If the tuple of forms $y_i^2$ is outside it, strict separation gives a linear functional represented by positive semidefinite matrices $X_i$ on these spaces, extended by zero on their perpendicular spaces. Positivity follows from boundedness above on the negative cones. The value on the target is $D$ and the supremum on the closed convex set is $M\max_j\sum_{i>j}(X_i)_{jj}$. Strict separation violates (3) after rescaling, including when that maximum is zero.

First consider any family satisfying the constraints on the left of (3), allowing matrices at all indices, even before $M$, still with range in $E_i$. Suppose also that $d_i=(X_i)_{ii}\le1$ for all $i$. Retain the sites independently with probabilities $d_i$, obtaining $J$. Set $J_i=J\cap[i]$ and $D'=\sum_i d_i$. We will show

~~~math
               \frac{s}{2}D'\le \mathbb E B_s(J)
                       \le48r\big(1+\ln(1+D'/r)\big).                 \tag{4}
~~~

The upper bound follows from $B_s\le B_u$ and the [binary atom and Sauer bounds](sampling-powers-by-successive-lattice-costs.md#a-weighted-bound) by Jensen.

For the lower bound suppose $d_i>0$ and condition on $i\in J$. The padded minimizer $M_s(J_i)$ lies in $M_s([i])$ by [inclusion under contractions](sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). Thus the principal submatrix of $X_i$ on $J_i$ has range perpendicular to $M_s(J_i)$. The squared length $\ell_i$ of the projection of $e_i$ onto this perpendicular space satisfies

~~~math
                   \ell_i\ge
                     \frac{d_i}{d_i+\sum_{j\in J_{i-1}}(X_i)_{jj}} .
~~~

Indeed the operator norm of the positive semidefinite submatrix is at most its trace. The deletion cost $B_s(J_i)-B_s(J_{i-1})$ is at least $s\ell_i$. When coordinate $i$ is unused the cost equals $s$. Otherwise intersection with the deletion hyperplane gives a cost at least $-\tfrac12\ln(1-\ell_i)\ge\ell_i/2$, since the orthogonal quotient by the coordinate kernel has length at least $1/\sqrt{1-\ell_i}$ by integrality.

Jensen over the preceding sites and multiplication by $d_i$ give, after summing,

~~~math
     \mathbb E B_s(J)
         \ge s\sum_{i:d_i>0}
             \frac{d_i^2}{d_i+\sum_{j\lt i}d_j(X_i)_{jj}}
         \ge \frac{s}{2}D'.
~~~

For the last inequality use Cauchy–Schwarz and $\sum_j d_j\sum_{i>j}(X_i)_{jj}\le D'$. This proves (4). In particular $D'\lt8192r$, since $s x/2>48(1+\ln(1+x))$ for $x\ge8192$.

To remove the assumption $d_i\le1$, return to the matrices in (3) supported at $i>M$. For $0\le t\lt M$ shift the entire family back by $t$ sites. The matrix at index $i-t$ is the restriction of $X_i$ to sites $t+1,\ldots,i$, reindexed from one, with missing matrices taken as zero. Its range lies in $E_{i-t}$. Indeed padding $M_s([i-t])$ with $t$ initial zero coordinates puts it into $M_s([i])$ by the automorphism and inclusion. Thus deleting the first $t$ coordinates of any vector in $E_i$ gives a vector in $E_{i-t}$. The column constraints in (3) are preserved by using the old constraint at $j+t$, and the total diagonal sum $D$ is unchanged. Average the $M$ shifted families. At any index the last diagonal entry of the average is at most $D/M$, since the contributing old indices are distinct. If $D\ge M$, multiply the average by $M/D$. Its last diagonal entries are at most one and sum to $M=8192r$, contradicting (4). This proves (3) and hence (2).

## Extending by one relation at a time

For $i>M$ put $A=M_s([i])$ and $K=A\cap\mathbb R^{i-1}$, using zero padding. Coordinate $i$ must be used, since otherwise $e_i\in E_i$ contradicts (2). Its image in $A$ is $\mathbb Z$ because the quotient of $A$ by $K$ has length between one and $e^s\lt2$ and projection off $K$ leaves this coordinate unchanged.

We have $K\subseteq M_u([i-1])$. Indeed for every primitive $K_0\subset K$ of corank $j\ge1$, the quotient of $K$ by $K_0$ has determinant at most $e^{(j+1)s}\le e^{ju}$ by taking the quotient of $A$ by $K_0$ and removing the coordinate quotient of length at least one. The [orthogonal quotient comparison](one-set-of-sites-for-all-larger-alphabets.md#a-relation-for-each-omitted-position) gives the inclusion.

Choose $e_i+b_i\in A$ with $b_i\in\mathbb Z^{i-1}$. For each $x$ perpendicular to $K$, the vector $(x,-\langle x,b_i\rangle)$ belongs to $E_i$. Therefore (2) gives

~~~math
        |\langle x,b_i\rangle|^2\le\sum_{j\lt i}a_j x_j^2
                         \qquad(x\perp K).                            \tag{5}
~~~

Fix $0\lt m\le1$ and let $p_j=1+a_j$ for $j\le M$ and $p_j=m+a_j$ for $j>M$. These are weights and can exceed one. Put

~~~math
    D_i=\mathrm{diag}\big(\sqrt{m/p_j}:1\le j\le i\big).
~~~

Let $L_i$ be the largest-rank minimizer at threshold $u$ on the scaled lattice $D_i\Lambda_{[i]}$. Since $D_{i-1}$ is a contraction, $D_{i-1}K$ lies in $L_{i-1}$. By (5) the squared distance from $D_{i-1}b_i$ to the real span of $D_{i-1}K$ is at most $m$. Indeed a unit vector $y$ perpendicular to that span gives $x=D_{i-1}y\perp K$ and $\sum_{j<i}a_j x_j^2\le m$. This bounds the squared scalar product with every such $y$ by $m$.

Define

~~~math
      F_i=(i-\mathrm{rank}\,L_i)u+\ln\det L_i
                                   +\frac12\sum_{j\le i}\ln(p_j/m).
~~~

Adjoin $D_i(e_i+b_i)$ to the padded $L_{i-1}$. The rank increases by one and the new orthogonal length is at most $\sqrt{m/p_i+m}$. This trial lattice gives

~~~math
             F_i-F_{i-1}\le\tfrac12\ln(1+p_i)\le p_i/2
                             \qquad(i>M).                              \tag{6}
~~~

Finally $F_N\ge B_u([N])$, since the volume factor of $D_N$ on any subspace is at least $\prod_j\sqrt{m/p_j}$ by the minors formula. For $t=u+\tfrac12\ln(1/m)$ use $D_M M_t([M])$ as a trial lattice at the initial block. Every diagonal entry of $D_M$ is at most $\sqrt m$, so

~~~math
            F_M\le B_t([M])+\tfrac12\sum_{j\le M}\ln(1+a_j)
                   \le B_t([M])+\tfrac12\sum_{j\le M}a_j.
~~~

Summing (6) and using $\sum_j a_j\le M$ proves (1).

## Comparing every longer initial block

Write $`k=N-\mathrm{rank}\,M_u([N])`$. For any $1\le L\le N$ and $t\ge u$,

~~~math
 \begin{aligned}
       B_t([L])-B_u([N])
          &\le\frac{k}{2}\ln\!\left(
                    1+\frac{e^{2(t-u)}-1}{\lfloor N/L\rfloor}\right)
          \\ &\le k(e^{2(t-u)}-1)L/N.
 \end{aligned} \tag{7}
~~~

Conversely for $M\le L\le N$ and $0\lt m\le1$,

~~~math
      B_u([N])-B_{u+\frac12\ln(1/m)}([L])
                     \le\frac{M}{2}\left(1+\frac{2Nm}{L}\right).       \tag{8}
~~~

In particular,

~~~math
   \boxed{\displaystyle
     -3M/2\le B_{u+\frac12\ln(N/L)}([L])-B_u([N])
                           \le\tfrac{k}{2}\ln 3
                    \qquad(M\le L\le N).}                             \tag{9}
~~~

Here $k\ll r$ by the [codimension estimate in (4)](the-entropy-of-a-short-block-of-larger-digits.md#a-lower-bound-on-the-negative-log-peak).

### The upper bound by averaging a translated block

Fix a consecutive interval $J$ of $L$ sites. Let $D$ be diagonal with entries $e^{u-t}$ in $J$ and one elsewhere. Minimize at threshold $u$ on $D\Lambda_{[N]}$ and add $L(t-u)$ to the minimum, calling the result $F$. Then $F\ge B_t([L])$. Indeed delete the sites outside $J$ one by one. Intersecting a minimizer with the deletion hyperplane either preserves the lattice or removes a rank-one quotient of length at least one, since the coordinate being deleted is integral. Thus deletion cannot increase the minimum. The remaining constant scaling with its correction gives exactly $B_t(J)=B_t([L])$.

For the opposite estimate take $A=M_u([N])$ and use $DA$ as a trial lattice. Let $U$ be a matrix with $k$ orthonormal columns spanning the perpendicular space of $A$, and $U_J$ its rows in $J$. The complementary minors identity gives

~~~math
     F-B_u([N])\le
        \ln\frac{\det(DA)}{\det A}+L(t-u)
         =\frac12\ln\det\!\left(1+(e^{2(t-u)}-1)U_J^{\mathsf T}U_J\right).
~~~

Here $1$ denotes the identity matrix. To see the equality, take an orthonormal frame for the span of $A$ completing $U$ to an orthogonal matrix. Expand the squared volume factor of $D$ on this frame by Cauchy–Binet. Its squared maximal minors are those of $U$ on the complementary rows. Dividing by $(\det D)^2$ leaves exactly the determinant of $U^{\mathsf T}D^{-2}U$.

Among $\lfloor N/L\rfloor$ disjoint intervals of length $L$, one satisfies $\mathrm{tr}(U_J^{\mathsf T}U_J)\le k/\lfloor N/L\rfloor$. The arithmetic mean bound on the eigenvalues gives the first inequality of (7), also immediate if $k=0$. For the second use $\ln(1+x)\le x$ and $\lfloor N/L\rfloor\ge N/(2L)$.

### The lower bound by averaging the starting point

For $L\le2M$ inequality (8) follows from (1) and monotonicity under adding sites. Assume $L>2M$. Extend the weights $a_j$ from (2) by zero outside $[N]$, and put

~~~math
           c_j=\frac1{L-M}\sum_{b=0}^{L-M-1} a_{j-b},
           \qquad \delta=\frac{M}{L-M}.
~~~

Then $\sum_{j=1}^N c_j\le M$ and $c_j\le\delta$ at every site. For $i>L$ and $y\in E_i$, deleting the first $b$ coordinates gives a vector in $E_{i-b}$, with $i-b>M$. Applying (2) there and averaging gives

~~~math
                  y_i^2\le \sum_{j\lt i}c_j y_j^2 .
~~~

Repeat the extension argument starting at $L$, with $p_j=1$ for $j\le L$ and $p_j=m+c_j/\delta$ otherwise. Thus $c_j\le\delta p_j$ everywhere. The analogue of (5) with weights $c_j$ bounds the squared distance in that argument by $m\delta$. Consequently

~~~math
  F_L=B_{u+\frac12\ln(1/m)}([L]),\qquad
  F_i-F_{i-1}\le\tfrac12\ln(1+\delta p_i)\le\delta p_i/2
                                          \qquad(i>L).
~~~

Summation costs at most $(M+\delta(N-L)m)/2$. This proves (8) since $\delta\le2M/L$. Taking $m=L/N$ in (8) and $t=u+\tfrac12\ln(N/L)$ in (7) gives (9).
