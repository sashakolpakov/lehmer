# One integer ratio at the full width of a prime cycle

Take a prime $p$, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order $r$. Start with $D_0=1$. At width $j$ let $A$ run through all integer matrices of size $h$ by $j$, of row rank $h$, such that
~~~math
            A(1,x,\ldots,x^{j-1})^{\mathsf T}=0\pmod p .
~~~
Allow $0\le h\le j$, using determinant one at rank zero. Form the positive integer
~~~math
              D_j(p,x)=\min_A 2^{j-h}\det(AA^{\mathsf T}).              \tag{1}
~~~
This definition uses integer arithmetic and one residue. Cauchy–Binet expresses the determinant as the sum of the squared maximal minors. The empty matrix gives $D_j\le2^j$. The search is finite after row reduction, as explained below.

**Exact threshold.** Fix $1<\theta<\sqrt2$. These statements are equivalent.

1. Every nontorsion algebraic unit has Mahler measure at least $\theta$.
2. At every prime and every multiplier with $\varphi(r)\ge n$,
~~~math
                          D_n>\theta^2 D_{n-1}.                         \tag{2}
~~~
3. Inequality (2) holds on a density-one set of sufficiently large primes, only for $\sqrt p<r\le(p-1)/2$.

There are no further conditions on the multiplier or on a minimizing matrix. More generally statement 1 implies $D_j>\theta^2D_{j-1}$ whenever $1\le j\le\min(n,\varphi(r))$. Thus one can also test **every** order $r\ge n$ by using this last width $j=\min(n,\varphi(r))$.

For example, asking for any fixed integer $K\ge3$ such that
~~~math
                       D_n^K>4D_{n-1}^K                               \tag{3}
~~~
under statement 2 is equivalent to asking for a uniform positive gap. By the [inverse estimate (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) and the [fixed-unit reductions](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#reductions-attaining-the-upper-bounds) this is also equivalent to a uniform exponential number of distinct ordinary binary subset sums at all sufficiently large primes and all orders at least $n$. No fixed $K$ is established here.

The exact threshold includes the [degree-ten example](one-reversible-pair-for-the-exact-binary-growth-threshold.md). A violation at a single prime, even equality in (2), would certify a unit **strictly below** that threshold.

## Concavity in the width

Put $w=\tfrac12\ln2$ and $B_j=\tfrac12\ln D_j$. If $\Lambda_j$ is the lattice of the permitted rows, we have
~~~math
       B_j=\min_{M\subseteq\Lambda_j}
             \big((j-\mathop{\mathrm{rank}}M)w+\ln\det M\big).
~~~
Here lattice determinant denotes covolume in the real span, since row bases have squared covolume $\det(AA^{\mathsf T})$. The [comparison for arbitrary weights](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives, for the number $Y_j$ of distinct ordinary subset sums,
~~~math
                          \ln Y_j\le 2B_j\le96\ln Y_j .                 \tag{4}
~~~

We have exact concavity
~~~math
              2B_j\ge B_{j-1}+B_{j+1},\qquad
                     D_j^2\ge D_{j-1}D_{j+1}.                         \tag{5}
~~~
Indeed pad a minimizing lattice at width $j$ on the left and on the right, forming $L,N$. Their sum is admissible at width $j+1$ and their intersection is admissible on the middle $j-1$ positions, since $x$ is invertible. Also
~~~math
               \det(L+N)\det(L\cap N)\le\det L\det N .
~~~
To see this, project $N$ off the span of $L$. The kernel $N_0$ of this projection on $N$ contains $L\cap N$ with finite index. Adding $N_0$ to $L$ divides its determinant by this index. The image of $N$ has determinant at most $\det N/\det N_0$ by contraction from the orthogonal quotient by $N_0$. Multiplying proves the inequality. The two ranks add to the original sum of ranks. This gives (5).

For the finiteness in (1) every maximal minor of a candidate scoring at most $2^j$ has absolute value at most $2^{h/2}$. Pick $h$ independent columns and use unimodular row operations to put that square matrix into Hermite normal form. Its nonzero determinant is bounded by $2^{h/2}$, giving finitely many such forms. The remaining columns are determined in this basis by ratios of the bounded minors by Cramer's rule. This proves finiteness without bounding the entries of the initial matrices.

## One later increment comes from a polynomial

Take $1\le j\le n$ with $\varphi(r)\ge j$. Use a greatest-rank minimizer $M_t$ at each width, of codimension $k_t$. These lattices are primitive in their relation lattices. Both zero paddings send $M_{t-1}$ into $M_t$. Indeed for either padded copy, the sum and intersection argument from (5) at a common ambient width gives an admissible sum at width $t$ and intersection on the old positions at width $t-1$. Both are minimizers by the two separate minimum bounds. The tie rule forces the sum to have the same rank as $M_t$, giving containment by primitivity. This also shows uniqueness at a fixed width by taking two greatest-rank minimizers there.

If $M_j=0$ then $B_j-B_{j-1}=w>\ln\theta$. In particular this settles $j=1$. Otherwise we claim there is some
~~~math
           j\le t\le2j-2,\qquad k_t=k_{t-1}=k,\qquad 1\le k\le j-1.   \tag{6}
~~~
Indeed at every width $s\le 2j-2$ we have
~~~math
             B_s\le sw\le(j-1)\ln2<\ln p .
~~~
A full rank relation lattice costs at least $\ln p$, so $k_s\ge1$. The minimizers are saturated even in $\mathbb Z^s$, because their index in their integer saturation divides $p$ and their determinant is smaller than $p$.

Once $M_s\ne0$, the two padded copies increase the rank by at least one together, so $k_{s+1}\le k_s$. If $k_j=j-1$, the preceding codimension must equal $j-1$ as well, proving (6) with $t=j$. If $k_j\le j-2$, strict decreases from $j$ through $j+k_j$ would force codimension zero. This proves (6).

Identify rows with coefficient vectors. At any width with nonzero minimizer there is a nonzero last coordinate, since otherwise stripping that coordinate gives an admissible lattice at the previous width. By padding this would force equal ranks at the two widths, which is impossible. The first coordinate works the same way. At (6) the two padded copies of the previous span therefore generate the new span when the previous rank is positive. By the [consecutive shift lemma](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts), the new span consists of the first $t-k$ shifts of a primitive polynomial $G$ of degree $k$ with nonzero constant term. If the previous rank is zero, the new span has dimension one and this conclusion holds directly. Saturation and Gauss's lemma make these shifts a lattice basis. The previous lattice is exactly the part with last coordinate zero by containment, equality of ranks there and saturation. In particular $G(x)=0\bmod p$.

Write $T_G(l)$ for the volume of the first $l$ shifts. The rank penalties cancel at (6), so concavity gives
~~~math
 B_j-B_{j-1}\ge B_t-B_{t-1}
        =\ln\frac{T_G(t-k)}{T_G(t-k-1)}>\ln M(G).                       \tag{7}
~~~
The volume ratio is the minimum coefficient two-norm of $GC$ over monic real $C$ of degree $t-k-1$. At the minimizer this exceeds $M(GC)\ge M(G)$ by strictness in the geometric mean inequality on the circle. Indeed constant modulus would require a monomial, impossible since $G$ has positive degree and nonzero constant coefficient.

Some irreducible factor of $G$ vanishes at $x$ modulo $p$. It cannot be cyclotomic. If its index were $l$, we would have $r\mid l$ and then $\varphi(l)\ge\varphi(r)\ge j>k$. Any such factor of measure below two has leading and constant coefficients of absolute value one. Since all nonzero integer polynomials have measure at least one, statement 1 gives $M(G)\ge\theta$. This proves statement 2, including strictness. Conversely the same construction extracts a unit of measure strictly below $\theta$ from any violation. Statement 2 implies statement 3 since $\varphi(r)\ge\sqrt{r/2}$.

## A smaller unit forces violations in every sufficiently large dyad

Suppose a nontorsion unit has monic minimal polynomial $P$ of degree $d$ with $H=\ln M(P)<\ln\theta$. At any prime where $P(x)=0\bmod p$ and $n>d$, its $n-d$ shifts are admissible. The [Gram estimate (2)](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) and (5) give
~~~math
        B_n-B_{n-1}\le B_n/n
             \le\frac{dw+\ln T_P(n-d)}n
             \le H+O_P((\ln n)/n)<\ln\theta
~~~
for all sufficiently large $n$. The [fixed-field prime count](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) gives such reductions with $\sqrt p<r\le(p-1)/2$ at a positive proportion of primes in each sufficiently late dyad, by adjoining a square root and using $2H<1$. A density-one set omits a vanishing fraction of each dyad by the prime number theorem. Thus statement 3 fails.

In particular the minimum of $\sqrt{D_n/D_{n-1}}$ over the tested orders and all primes in the bit-length $n$ dyad converges to the infimum of Mahler measures of nontorsion units. This follows by testing thresholds on both sides of the infimum, which lies below $\sqrt2$ by the degree-ten example. It holds with either order range in the theorem. Each width is finite. The sequence of widths is unbounded.

## A version without any minimization

Under the same quantifiers one can replace (2) by the assertion that **every** admissible matrix with $j=n$ and $h>0$ satisfies
~~~math
              \det(AA^{\mathsf T})
                  =\sum_{|I|=h}\det(A_I)^2>\theta^{2h},                 \tag{8}
~~~
where $A_I$ takes the columns indexed by $I$. For a fixed $K$ in (3) this is just $\det(AA^{\mathsf T})^K>4^h$. No lattice needs to be selected to state the inequality.

In fact the [first change of slope, equation (11)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) gives
~~~math
        \ln\theta\lt B_n-B_{n-1}\le
                        \frac{\ln\det(AA^{\mathsf T})}{2h}
~~~
whenever (2) holds. To see the second inequality directly, vary $w$ in the objective defining $B_j$, using the same parameter for both widths. Until the first positive-rank minimizer at width $n$, the difference equals the parameter by padding. Once such a minimizer exists, the difference is nonincreasing, since each right derivative is the codimension of the greatest-rank minimizer and the two paddings give $k_n\le k_{n-1}$. The first change at width $n$ occurs no later than $\ln\det(AA^{\mathsf T})/(2h)$ by comparison with the empty matrix.

Conversely a fixed smaller unit supplies the matrix of the first $n-d$ shifts of $P$ in the preceding proof, of rank $h=n-d$. Its squared volume has logarithm $2hH+O_P(\ln n)<2h\ln\theta$ at all sufficiently large reducing primes. Thus (8) has the same exact threshold.
