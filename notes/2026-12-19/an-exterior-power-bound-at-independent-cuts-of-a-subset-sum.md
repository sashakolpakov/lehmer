# An exterior power bound at independent cuts of a subset sum

Consider one sum of shifted inputs with an arbitrary number of terms. A relation among the inputs gives partial sums at the cuts between successive terms. Independent cuts have a cost in log covolume. The cost is proportional to the **sum of the corresponding gaps**, with only one possible correction at the end of a finite quotient. All estimates below hold for a nonmaximal order as well.

## The determinant

Let $\beta$ be a nontorsion algebraic unit, $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$, $O=\mathbb Z[\beta]$, and $H=\ln M(\beta)$. Use a nonzero ideal $\mathfrak a$ of $O$ with $P_0=\ln[O:\mathfrak a]$, or $\mathfrak a=0$ with $P_0=\infty$. For integers $0=t_1\le\cdots\le t_k$ put

~~~math
  g_j=t_{j+1}-t_j\quad(1\le j\lt k),\qquad
  \ell(z)=\sum_{i=1}^k\beta^{t_i} z_i,\qquad
  \Gamma=\{z\in O^k:\ell(z)\in\mathfrak a\}.
~~~

Any common translation of the exponents leaves $\Gamma$ unchanged. Give $O$ an arbitrary Euclidean metric on $K\otimes_{\mathbb Q}\mathbb R$, with $a=-\ln\det O$ for its log covolume with reversed sign. Give $O^k$ the orthogonal sum metric.

**Theorem 1.** Let $L\subseteq\Gamma$ be a lattice whose rational span is a $K$-subspace $V$ of dimension $m\ge1$. Thus its integer rank is $md$. Put $b=0$ if $\ell|_V=0$ and $b=1$ otherwise. There is a set $`J\subseteq\{1,\ldots,k-1\}`$ of $m-b$ cuts such that

~~~math
 \boxed{\displaystyle
    -\ln\det L
       \le ma-H\sum_{j\in J}g_j
                  -b(P_0-t_k H)+\frac{dm}2\ln\frac{k}{m}.}            \tag{1}
~~~

Omit the term with $b$ when $b=0$. For $b=1$ the quotient must be finite. The cuts can be **any** set for which the partial sums at those cuts together with the total when $b=1$ form a basis of $`V^*`$.

In particular, for the native equation $\ell(z)=0$ with equal gaps $g$, each dimension over the field costs at least $gH$ apart from the last error. The proof works for every metric on the single copy. There is no conditioning factor from choosing an eigenbasis.

## Selecting the cuts

On $V$ put $u_j(z)=\sum_{i\le j}\beta^{t_i}z_i$. The $u_j$ span $`V^*`$ since $u_j-u_{j-1}$ is the $j$-th coordinate restriction multiplied by a unit, with $u_0=0$. If $b=1$ start the basis with $u_k$, then complete with partial sums. For $b=0$ use just the partial sums. Denote the resulting map to $K^m$ by $U$, a $K$-linear isomorphism. Then

~~~math
                U(L)\subseteq O^m,\qquad
                \ln\det U(L)\ge-ma+bP_0 .                            \tag{2}
~~~

Indeed when the total is used one coordinate belongs to $\mathfrak a$. This is the only use of the quotient. The metric on $K^m$ is again the orthogonal sum of the given one.

### Comparing volumes without an eigenbasis loss

Let $B$ be a $k$ by $m$ matrix of a $K$-basis of $V$, acting from $K^m$ into $K^k$. For an embedding $\sigma:K\hookrightarrow\mathbb C$ write $B_\sigma$ for its entrywise image and $`v(B_\sigma)=\sqrt{\det(B_\sigma^* B_\sigma)}`$. Complex embeddings count individually. If $v_{\mathbb R}$ is the volume expansion of the real map on the whole $md$-dimensional domain, then

~~~math
       v_{\mathbb R}(B)\ge\prod_\sigma v(B_\sigma),\qquad
       v_{\mathbb R}(UB)=\prod_\sigma|\det(U_\sigma B_\sigma)|.        \tag{3}
~~~

For the first assertion complexify the metric and put multiplication by $\beta$ in upper triangular form by a unitary basis change. The change is the same on every copy. Every element of $K$ acts by a rational polynomial in this multiplication, so the full map, after grouping coordinates by diagonal index, is block upper triangular with rectangular diagonal blocks $B_\sigma$. In the sum of squared maximal minors keep those choosing $m$ rows from each block. Each of those determinants is the product of its diagonal minors, giving the inequality by Cauchy–Binet. Complexification does not change the Gram determinant of a real matrix. For the square map $UB$ there is equality by triangularity. Here $U_\sigma$ may be represented by the designated partial sum rows on all $k$ coordinates.

Consequently the volume expansion of $U$ restricted to the real span of $L$ is at most

~~~math
                \prod_\sigma
                     \frac{|\det(U_\sigma B_\sigma)|}{v(B_\sigma)} .
~~~

### Reading the same cuts from either end

Write $z=\sigma\beta$. At $|z|\ge1$, order the chosen partial sums by increasing end index, including the total last if present. Take successive differences. Their determinant on $B_\sigma$ is unchanged in absolute value and the resulting rows have disjoint supports. A row ending at $j$ on an interval of length $l$ has norm at most $`\sqrt l\,|z|^{t_j}`$. The product of the square root factors is at most $(k/m)^{m/2}$ by arithmetic-geometric mean. Thus by the operator norm on the top exterior power of this row map,

~~~math
          \frac{|\det(U_\sigma B_\sigma)|}{v(B_\sigma)}
              \le (k/m)^{m/2}|z|^{\sum_{j\in J}t_j+b t_k}.             \tag{4}
~~~

At $|z|<1$ replace each internal partial sum by the complementary tail. If the total is present this is an elementary row operation up to sign. Otherwise the total vanishes on $B_\sigma$, so each such replacement negates a row there. Read the tails starting from the right, appending the total last when present, and difference once again. Now the disjoint intervals begin at $j+1$ for $j\in J$ and additionally at $1$ when $b=1$. Since $t_1=0$,

~~~math
          \frac{|\det(U_\sigma B_\sigma)|}{v(B_\sigma)}
              \le (k/m)^{m/2}|z|^{\sum_{j\in J}t_{j+1}}.              \tag{5}
~~~

The products of the expanding and contracting moduli are $e^H$ and $e^{-H}$. Multiplying (4)–(5) and using (2)–(3) proves (1).

## Passing to every sublattice in just one degree

Use two metrics $M,N$ on a single copy of the order. Assume

~~~math
         \|\beta^j x\|_N\le\|x\|_M\qquad(0\le j\lt d).                     \tag{6}
~~~

In what follows $a=-\ln\det_N O$. This allows use of two widths of a word differing by only $d-1$ positions regardless of $k$. Define

~~~math
  F_s=\max_{L\subseteq\Gamma}\{s\,\mathrm{rank}_{\mathbb Z} L
                                  -\ln\det_M L\},
~~~

including the zero lattice. The following list of charges has $k$ entries for a finite quotient and $k-1$ for the native count,

~~~math
    q_j=g_jH\quad (j\lt k),\qquad q_k=P_0-t_k H
                                      \quad(P_0<\infty).
~~~

**Theorem 2.** For every real $s$,

~~~math
 \boxed{\displaystyle
   F_s\le\max_I\left\{\sum_{j\in I}(a+ds-q_j)
                  +\frac{d |I|}{2}\ln\frac{k}{|I|}\right\},}           \tag{7}
~~~

where $I$ runs over subsets of that list, with zero for the empty set.

Choose a maximizing lattice $L$ in $M$, which exists by discreteness of exterior powers. Every orthogonal quotient of $L$ by a primitive sublattice has covolume at most $e^{s r}$ in its rank $r$, by comparison with that sublattice. In the metric $N$ start with $L$ itself and adjoin

~~~math
                     \beta L,\ldots,\beta^{d-1}L
~~~

successively, acting simultaneously in the $k$ copies. The lattice stays in $\Gamma$. On projecting each added copy off the span already obtained, its image lattice is the contractive image of an orthogonal quotient of $L$ in $M$, by (6). The kernel is primitive and spans the real kernel because the two spaces are rational. The increase in log covolume is at most $s$ times the added rank. Indeed orthogonal volume disintegration gives this bound since any enlargement inside the old span can only decrease its covolume.

The initial objective in $N$ is at least $F_s$ by (6) at zero. Hence the final objective is at least $F_s$. The final rational span is a $K$-space since $1,\beta,\ldots,\beta^{d-1}$ span $K$. For positive final rank apply (1) with this final lattice and metric $N$. Rank zero is covered by the empty set. This proves (7). The same proof works with the maximum restricted to lattices in any fixed $K$-subspace of dimension $r$, with $|I|\le r$ in (7). Indeed every added copy stays in that subspace.

## A bound for the largest fiber

Take arbitrary finite sets $D_i\subset O$, each contained after translation in the ball of radius $R\sqrt d$ in $M$, where $R\ge1$ is fixed. Let $`N_*`$ be the largest number of input tuples with one output under $\ell$ modulo $\mathfrak a$.

**Theorem 3.** With the charges of (7), for all $\lambda\ge0$,

~~~math
 \boxed{\displaystyle
   \ln N_*\ll_R \sum_j (a+\lambda d-q_j)_+ +kd e^{-\lambda}.}           \tag{8}
~~~

There is also a bound with coefficient one in front of the gap deficits,

~~~math
          \ln N_*\le \sum_j(a-q_j)_++O_R(kd).                          \tag{9}
~~~

In particular, suppose all consecutive gaps and, for a finite quotient, the space remaining at the end satisfy

~~~math
          g_j H\ge a+\lambda d,\qquad
                        P_0-t_kH\ge a+\lambda d .
~~~

Then $`\ln N_*\ll_R kd e^{-\lambda}`$. If this upper bound is less than $\ln2$, the sum is injective on the entire product. These conclusions require no lower bound on the sizes of the digit sets.

Subtracting one member of a fiber puts all its differences in the $M$ ball of radius $2R\sqrt{kd}$ in $\Gamma$. The [ball bound (2)](linear-equations-on-several-binary-words.md#counting-in-balls) gives $`\ln N_*\le F_0+O_R(kd)`$, proving (9) by (7).

For (8) put $D=kd$ and $B_\lambda=\sum_j(a+\lambda d-q_j)_+$. By maximizing over real $m>0$ in the last step,

~~~math
   F_s\le B_\lambda+
       \sup_{m>0}\big(dm(s-\lambda)+(dm/2)\ln(k/m)\big)
       = B_\lambda+\frac{D}{2e} e^{2(s-\lambda)}.                     \tag{10}
~~~

We record the Gaussian argument so that the error for large $\lambda$ does not contain an extra factor growing with $\lambda$.

Starting with $\Gamma$ in $M$, successively take a nonzero sublattice of minimum log covolume per rank, then pass to the orthogonal quotient. Stop at zero. Write $s_i$ for the minimum at each stage and $r_i$ for the rank removed. The minima exist by exterior power discreteness and are attained on primitive sublattices. They are nondecreasing since a cheaper sublattice in the quotient would lower the preceding minimum by lifting and adjoining the preceding sublattice. By lifting all factors through a given level and using the definition of $F_s$,

~~~math
   \sum_{s_i\le s}r_i(s-s_i)\le F_s,\qquad
   \sum_{s_i\le s}r_i\le F_{s+1}.                                    \tag{11}
~~~

The removed factor at stage $i$, scaled by $e^{-s_i}$, has determinant at least one on every sublattice. Use the [stable Gaussian bound and slicing (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with $x=e^s$ to obtain

~~~math
   \ln\sum_{z\in\Gamma}\exp(-\|z\|_M^2/(2x^2))
   \le\sum_i r_i\big[-\ln(1-\exp(-c e^{2(s_i-s)}))\big].
~~~

For $s_i\le s$ the expression in brackets is $O(1+s-s_i)$, giving $O(F_s+F_{s+1})$ by (11). For $s+j<s_i\le s+j+1$ with integer $j\ge0$, the contribution is at most $C\exp(-c e^{2j})F_{s+j+2}$. Inserting (10) and summing gives a total bound

~~~math
                        O(B_\lambda+D e^{2(s-\lambda)}).
~~~

Removing the Gaussian weight inside the ball costs at most $2R^2D e^{-2s}$ in logarithms. Take $s=\lambda/2$ to prove (8).

The [application to the common returns](exponentially-small-loss-for-separated-common-returns.md) uses a metric that counts representations on both sides of a cut. Then the separate gap charges allow estimates right up to the last admissible shift.
