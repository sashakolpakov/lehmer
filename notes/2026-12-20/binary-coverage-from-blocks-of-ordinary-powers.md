# Binary coverage from blocks of ordinary powers

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$. Write

~~~math
        S_j(x)=\left\{\sum_{i=0}^{j-1}\epsilon_i x^i:
                                      \epsilon_i\in\{0,1\}\right\}.
~~~

Every site is available just once. A missed residue forces a small algebraic unit **at the same multiplier**. The number of sites needed can be bounded in terms of the least measure through degree $n-1$, uniformly over primes and multipliers.

## A missing residue at one prime

**Theorem.** Suppose that $m\ge3n$ is an integer and $`\mathop{\mathrm{ord}}_p(x)\ge3n`$. If $S_{1024m}(x)\ne\mathbb F_p$, there exists a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, of degree $d<n$, such that

~~~math
     \boxed{\displaystyle
             (m-2d)\ln M(P)+d\ln2<\ln p,
             \qquad 0<\ln M(P)<\frac{\ln p}{m}.}                     \tag{1}
~~~

Here $M(P)$ denotes Mahler measure. The order requirement is independent of $m$. Powers may recur in different positions.

Let $H_j$ be the minimum of the positive log measures of algebraic units of degree at most $j$, taking infinity for the empty minimum. Set

~~~math
        m_p=\max\left(3n,\left\lceil\frac{\ln p}{H_{n-1}}\right\rceil\right).
~~~

Then **unconditionally**, for every $x$ of order at least $3n$,

~~~math
               S_{1024m_p}(x)=\mathbb F_p .                          \tag{2}
~~~

The [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives the sufficient number of positions

~~~math
           (4096/9+o(1))(\ln p)
                \left(\frac{\ln n}{\ln\ln n}\right)^3.
~~~

Indeed $H_{n-1}\ge (9/4-o(1))(\ln\ln n/\ln n)^3$ by eventual monotonicity of the comparison function and positivity in each bounded degree. For sufficiently large $n$ the coefficient $4096/9$ can be reduced to $1024/9$ by the longer block version below. Eliminating the growing factor is equivalent to the positive gap.

## Binary sums on disjoint blocks

We first prove a statement for any finite abelian group $G$. Take $K$ blocks of elements of $G$, each block generating $G$. Let $\Lambda_i$ be the integer kernel of summation in block $i$, and $\Lambda$ the kernel of the whole list, of total length $N$. Assume that in each dual lattice $`\Lambda_i^*`$ every positive rank $r$ sublattice has Euclidean covolume at least $\eta^r$, with $\eta>0$.

**Block lemma.** For $a=30/29$ and $G_0=2\sqrt{600/29}$, put

~~~math
       T=\frac{\mathrm e a}2\,
                 \exp\left(\frac{G_0^2}{2\mathrm e K a^2\eta^2}\right).
                                                                         \tag{3}
~~~

Then $\Lambda+[-T,T]^N=\mathbb R^N$. If $T<3/2$ the ordinary subset sums cover $G$. In particular this holds when $K\eta^2\ge240$.

For the numerical assertion, $G_0^2/a^2=232/3$. At $K\eta^2=240$ the right side of (3) is less than $1.499$, as follows for instance from $2.718<\mathrm e<2.719$ and $\exp(u)\le1/(1-u)$ for $0\le u<1$. For the binary conclusion take any integer representative $z$ for an element of $G$. By covering, $z-\mathbf1/2$ is within sup distance $T$ of a point $v\in\Lambda$. Then $z-v$ is binary and gives the required sum.

### Why the block condition suffices

Consider a rank-$`d`$ map $Q:\mathbb R^N\to\mathbb R^d$ with $Q\Lambda=\mathbb Z^d$. Write $W$ for its row space and $P_W$ for orthogonal projection. There is a block $I$ with

~~~math
                  \sum_{i\in I}\|P_W e_i\|^2\le d/K,                  \tag{4}
~~~

since the sum over all sites is $d$. Write $r$ for the rank on block $I$. The restriction of every row of $Q$ belongs to the dual lattice for this block, since its kernel embeds in $\Lambda$. Because the restriction takes the integer row group into a lattice, its image has integer rank $r$. After a unimodular row operation the first $r$ rows restrict to a basis of that image and the last $d-r$ rows vanish on $I$.

Every row of $`\Lambda^*`$ vanishing on $I$ is integral. For each $j$ outside $I$, the element at $j$ can be written as an integer combination on $I$. Subtract that combination from $e_j$ to get an element of $\Lambda$ and pair with the row. Thus we can choose $d-r$ coordinate indices $J$ outside $I$ on which the bottom rows have a minor $M$ with $|\det M|\ge1$.

Subtract real combinations of the bottom rows from the top rows to make the latter zero on $J$. This preserves all image volumes and leaves the block restriction of the top rows unchanged. Denote the resulting top matrix by $U$. For $r>0$,

~~~math
       \mathop{\mathrm{vol}}_{\rm row}(U)
                   \ge \eta^r (Kr/d)^{r/2}.                          \tag{5}
~~~

Indeed let $V=(UU^{\mathsf T})^{-1/2}U$ have orthonormal rows. Their span lies in $W$, so the restriction $V_I$ has squared Frobenius norm at most $d/K$ by (4). Its row volume is at most $(d/(Kr))^{r/2}$ by the arithmetic and geometric means of the squared singular values. But the row volume of $U_I$ equals that of $U$ times that of $V_I$, and is at least $\eta^r$ by the block hypothesis.

Use the [mixed covering criterion](a-covering-bound-from-mixed-coordinate-and-euclidean-tests.md#the-covering-criterion) with the function constant on $[-19/20,19/20]$ and decreasing linearly to zero at both ends of $[-1,1]$. Its two constants are $a,G_0$ in (3). Take

~~~math
            B=a^{-1}\sum_{i\in J}[-e_i,e_i]
                       +G_0^{-1}\sqrt r\,P_U B_2^N,
~~~

where $P_U$ projects onto the row space of $U$ and $B_2^N$ is the unit Euclidean ball. Use a zero second term for $r=0$. The cost in the covering criterion is exactly $d$.

The two summands lie in orthogonal spaces. In these coordinates the image matrix after the row operations is block triangular. The image volume is therefore the product of the two volume factors $|\det M|$ and $`\mathop{\mathrm{vol}}_{\rm row}(U)`$ times the original product volume. The $r$-ball of radius $\sqrt r$ contains the unit sup ball. By (5), with $z=r/d$,

~~~math
    \mathop{\mathrm{vol}}_d(QB)^{1/d}
          \ge \frac2a\exp\left(\frac z2
                    \ln\frac{K a^2\eta^2 z}{G_0^2}\right)
          \ge \frac2a\exp\left(-\frac{G_0^2}{2\mathrm e K a^2\eta^2}\right)
          =\frac{\mathrm e}{T}.
~~~

Empty determinants are one and $z\ln z$ at zero is zero. The second inequality uses $v\ln v\ge-1/\mathrm e$. This proves the block lemma.

### Overlapping blocks

The same argument gives a single test for all overlaps. Give each generating sublist $I$ a positive lower bound $\eta_I$ for the normalized determinants of its dual sublattices as above. If any binary sum is missing, there is a probability vector $(p_i)$ on the sites such that simultaneously

~~~math
                     \sum_{i\in I}p_i>\eta_I^2/240
                        \quad\text{for every generating }I.
~~~

Indeed take $T$ in (3) with $K\eta^2$ replaced by $240$. The failure of coverage gives a quotient $Q$ for which the mixed criterion fails for every choice of test. Set $`p_i=\|P_W e_i\|^2/d`$ in that quotient. If the displayed inequality failed for one $I$, its trace bound would give (5) with $K=240/\eta_I^2$, contradicting the choice of quotient. No integrality of this parameter is used.

Consequently any nonnegative weights $c_I$ with

~~~math
            \sum_{I\ni i}c_I\le1\quad\text{at each site},\qquad
            \sum_I c_I\eta_I^2\ge240
~~~

suffice for full binary coverage, by multiplying the strict inequalities by $c_I$ and adding. For a list of nonzero elements of a prime cycle every nonempty sublist generates.

## Applying the lemma to powers

Take $K$ consecutive blocks of length $m$. The readings differ by nonzero scalar multipliers, so all blocks have the same kernel $\Lambda_m\subseteq\mathbb Z^m$. Write $b=\ln p$ and $`R=\mathop{\mathrm{ord}}_p(x)`$. Use a penalty $\lambda$ satisfying

~~~math
                \lambda\ge 2b/m,\qquad K e^{-2\lambda}\ge240.
~~~

If the binary sums on the $Km$ positions miss a residue, the block lemma forces a rank-$`j`$ sublattice of $`\Lambda_m^*`$ of determinant less than $e^{-j\lambda}$. Apply the [dual determinant argument through the last equal pair](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#a-determinant-criterion-at-all-ranks), stopping before the exclusion of cyclotomic factors. It does not need an order assumption up to this point. It gives $1\le D<b/\lambda$, a width $m-D\le w\le m$, and a primitive integer polynomial $F$ of degree $D$ with nonzero constant term and $F(x)=0\bmod p$. Let $V$ be the volume of its $w-D$ fitting shifts. Then

~~~math
    (m-2D)H+D\lambda\le \ln V+D\lambda\lt b,
                        \qquad H=\ln M(F)< b/m .                     \tag{6}
~~~

For clarity, the minimizing lattice at the equal pair is the kernel on the saturation spanned integrally by these shifts. If $F(x)\ne0$, that kernel would have index $p$, contradicting the cost less than $b$. The lower bound on $\ln V$ is Gram–Schmidt and Jensen, and $H<b/m$ follows from $\lambda\ge2b/m$. Thus $F$ is monic up to sign with unit constant term.

Suppose an irreducible factor vanishing at $x$ is cyclotomic. Its conductor is at least $R$, since the corresponding power of $x$ equals one. For $v=\min(w,R)>D$, the first $v-D$ shifts of $F$ annihilate $v$ distinct powers of a complex root of unity. By the [cycle determinant theorem (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) their log volume exceeds $(v-D)(\ln2)/3$. Appending further shifts cannot decrease volume, since each new shift has a fresh last coordinate of modulus one. Hence

~~~math
                 \ln V+D\lambda>
                       (v-D)(\ln2)/3+D\lambda.                      \tag{7}
~~~

Take $K=1024$ and $\lambda=\ln2$. Then $D<n$, $w\ge m-D$ and $R\ge 3n$, so $v\ge3n-D$. The right side of (7) exceeds $b$, contradicting (6). Therefore an irreducible factor $P$ vanishing at $x$ is nontorsion. Its log measure $h$ is at most $H$, and its degree $d$ is at most $D$. Since $\lambda-2h>0$, replacing $(H,D)$ by $(h,d)$ on the left of (6) proves (1). This also proves (2).

### A full period

For $R\ge3n$ we always have

~~~math
                             S_{384R}(x)=\mathbb F_p .               \tag{8}
~~~

Indeed the length-$`R`$ kernel lattice is invariant under cyclic shift. Use $K=384$ and $\lambda=(\ln2)/3$, so $K e^{-2\lambda}>240$. If the block condition fails, the greatest-rank minimizer of the determinant cost at width $R$ has positive codimension $D<3n$ and is invariant under the shift by uniqueness of its span. We give the details to account for all possible orders.

Here the cost of $N\subseteq\Lambda_R$ is $`\ln\det N+(R-\mathop{\mathrm{rank}}N)\lambda`$. A failing dual sublattice gives cost below $b$ by the first projection step of the dual argument, valid for any $\lambda$. This gives $0<D<b/\lambda<3n$. Two minimizers have minimizing sum by the covolume inequality for sum and intersection, so the greatest-rank minimizer is unique after saturation in $\Lambda_R$.

Its rational span is an ideal in $\mathbb Q[X]/(X^R-1)$ and therefore consists of the multiples of a monic integer divisor $F$ of $X^R-1$ of degree $D$. Monic division gives a basis of the integral saturation by the fitting shifts. As in (6) the index of $N$ in this saturation must be one, so $F(x)=0\bmod p$. All its factors are cyclotomic. Applying (7) at $w=v=R$ makes the cost greater than $R(\ln2)/3\ge b$, a contradiction. This proves (8).

### Longer blocks

If $m\ge68n$ and $R\ge3n$, a miss at length $256m$ implies

~~~math
       d<32n,\qquad (m-2d)\ln M(P)+d\,\frac{\ln2}{32}<\ln p,
                          \qquad \ln M(P)<\frac{\ln p}{m}            \tag{9}
~~~

for a nontorsion irreducible unit polynomial at $x$. Indeed $384R>256m$ by (8). Use $K=256$ and $\lambda=(\ln2)/32$ in (6). We have $\lambda\ge2b/m$ and $K e^{-2\lambda}>240$. Now $D<32n$, $w\ge m-D\ge36n$ and $R>2m/3$, so $v-D>4n$ in (7), again a contradiction.

Consequently we can also cover at length

~~~math
         256\max\left(68n,\left\lceil\frac{\ln p}{H_{32n}}\right\rceil\right).
~~~

Using the degree bound on the log measure as after (2) gives the stated leading constant $1024/9$.

## Recovering the gap from ordinary binary coverage

The following are equivalent.

1. The log measures of nontorsion units have a positive lower bound.
2. There is an integer $C$ such that $S_{Cn}(x)=\mathbb F_p$ at every odd prime and every multiplier of order at least $3n$.
3. For some integer $C$, $1/2\in S_{Cn}(x)$ at every such input.

The last assertion suffices even on a proportion tending to one of the primes at each bit length along just one unbounded sequence of lengths.

The first assertion implies the second by (2). The second implies the third. For the converse, if the gap vanishes, fix a nontorsion unit $\beta$ with $0<h=\ln M(\beta)<(\ln2)/\max(C,3)$. At a positive proportion of each sufficiently large dyadic prime interval the minimal polynomial has a root $x$. This uses the [fixed-field prime ideal argument](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#equality-with-the-list). For each such reduction the order is at least $3n$ for large $n$, since the nonzero norms of $\beta^i-1$ for $1\le i\le3n$ are at most $2^{\deg\beta}e^{3nh}<p$. If a binary word $W$ of length $Cn$ hits $1/2$, then $2W(\beta)-1$ is nonzero by integrality and its absolute norm is a multiple of $p$. But that norm is at most

~~~math
                     (2Cn+1)^{\deg\beta}e^{Cnh}\lt p
~~~

for all sufficiently large $n$. This proves the converse and the density version.

For orders at least $3n$, a bound $S_{Cn}(x)=\mathbb F_p$ gives $|S_n(x)|\ge p^{1/C}$ by concatenation. The equivalence with the original [all-order binary growth problem](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) for orders at least $n$ also follows from the gap implication and the support estimate there. The open part is a uniform $C$ in assertion 2 or 3. The explicit lengths in (2) and (9) still depend on the least measure through a growing degree.
