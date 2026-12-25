# Binary sums on all products of a list by symmetric powers

## A finite inequality in a prime field

For a nonempty list $`z=(z_1,\ldots,z_m)`$ of nonzero residues in a prime field, write

~~~math
        S(z)=\ln\left|\sum_{i=1}^m\{0,z_i\}\right|,\qquad
        \Lambda_z=\left\{v\in\mathbb Z^m:\sum_i v_i z_i=0
                                                 \pmod p\right\}.
~~~

Repetitions have separate bits. Write $z^{(k)}$ for the list of all products of $k\ge1$ entries with repetition in **unordered** index multisets. There are $`N_m=\binom{m+k-1}k`$ positions. Put $c=\ln\sqrt2$ and

~~~math
          C=\min_{M\subseteq\Lambda_z}
                  \left\{\ln\det M+c(m-\mathop{\mathrm{rank}} M)\right\}.
~~~

Use covolumes in the real span. Then $S(z)/2\le C\le48 S(z)$ by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group). The upper bound for $C$ holds even with $S(z)$ replaced by minus the log largest atom.

**Theorem.** If $`C<\ln p`$, let $r$ be the codimension of any minimizing lattice and $h=C-cr$. Then $r\ge1$ and

~~~math
 \boxed{\displaystyle
       S(z^{(k)})\le N_r\left(\ln 2+\frac{2kh}{r}
                 +\ln(k!)\right).}
                                                                     \tag{1}
~~~

The estimate applies to any sublist and to an arbitrary permutation of the positions. If we only keep products with no repeated index, $\ln(k!)$ may be replaced by $`\min\{\ln(k!),k(k-1)/(r+1)\}`$. In particular it controls the ordinary binary count at exponents in $kA$ using one count at $A$, by taking $`z=(x^a)_{a\in A}`$. One may keep multiplicities up to the number of unordered representations.

There is a useful version with just counts. For any $z$ and $k\ge2$, if $`C<\ln p`$, then

~~~math
          S(z^{(k)})\le (4k^2)\binom{\lfloor C/c\rfloor+k-1}{k}.
                                                                     \tag{2}
~~~

Indeed $`N_r/r`$ is nondecreasing and $h\le C$. For example if $`S(z^{(k)})\ge \delta N_m`$ for fixed $\delta>0$, $k\to\infty$ and $k=o(m)$, then $C\ge (1-o(1))cm$ or $C\ge\ln p$. The ratio of binomial coefficients with $\lfloor C/c\rfloor\le(1-\epsilon)m$ is at most $(1-\epsilon/2)^k$ eventually. Hence $S(z)\gg\min(m,\ln p)$ in this situation. Applying a test to the list of consecutive powers requires care. Their products have many repeated entries, so such a lower bound on the product list cannot be presumed.

## Exterior volumes of symmetric powers

Let $B$ be an $m$ by $r$ matrix of full column rank. For an increasing multiset of row indices with multiplicities $`a=(a_i)`$ of total $k$, form the row of coefficients of

~~~math
                 \prod_i\left(\sum_{j=1}^r B_{ij}Y_j\right)^{a_i}
~~~

in the ordinary monomials $Y^\delta$ of degree $k$. Denote the resulting $`N_m`$ by $`N_r`$ matrix by $D$. Write $\mathrm{vol}(B)$ for the Euclidean norm of the vector of maximal minors. For complex entries the Hermitian norm is meant. We claim

~~~math
 \ln\mathrm{vol}(D)\le
       \frac{k N_r}{r}\ln\mathrm{vol}(B)
          +\frac{N_r}2\ln(k!).
                                                                     \tag{3}
~~~

Set $`w_a=k!/\prod_i a_i!`$. In the orthonormal monomial coordinates, the symmetric tensor matrix is $`\mathop{\mathrm{diag}}(\sqrt{w_a})D\mathop{\mathrm{diag}}(1/\sqrt{w_\delta})`$, by collecting equal terms in the ordered tensor power. Its singular values are the unordered products of singular values of $B$, by singular value decomposition. Their product is $`\mathrm{vol}(B)^{kN_r/r}`$ by symmetry. Returning to $D$ multiplies each maximal minor by $`\prod_\delta\sqrt{w_\delta}/\prod_{a\ {\rm selected}}\sqrt{w_a}`$.

This multiplier is at most $`(k!)^{N_r/2}`$, proving (3).

A second matrix gives the sharper result for products with no repeated index. For every row $a$ set $`d_a=\prod_i a_i!`$, and define $`D'=\mathop{\mathrm{diag}}(1/d_a)D\mathop{\mathrm{diag}}(d_\delta)`$. Its entries are integral when $B$ is integral. Indeed for a nonnegative array $`(n_{ij})`$ with row and column sums $a,\delta$, the corresponding coefficient is $`\prod_j\delta_j!/\prod_{ij} n_{ij}!`$. In terms of the orthonormal matrix, each minor of $D'$ has multiplier $`\prod_\delta\sqrt{d_\delta}/\prod_{a\ {\rm selected}}\sqrt{d_a}`$. Thus in (3) for $D'$ we can replace $\ln(k!)$ by

~~~math
       \frac1{N_r}\sum_{|\delta|=k}\ln d_\delta
            \le\frac1{N_r}\sum_{|\delta|=k}\sum_j\binom{\delta_j}2
            =\frac{k(k-1)}{r+1}.                                      \tag{4}
~~~

The identity follows by taking the coefficient of $t^k$ in $rt^2/(1-t)^{r+2}$. On the rows with distinct indices $D$ and $D'$ have the same rational column space.

### No factorial loss at order two

For $k=2$, the final $\ln(k!)$ in (1) and (3) can be removed even with the squares included. By factoring $B=QR$ with $Q$ isometric and $R$ square invertible, it suffices to show $\mathrm{vol}(D(Q))\le1$. Indeed on square matrices the determinant modulus of the ordinary monomial substitution is the same as for the orthonormal one, and substitution respects composition.

Let $\Phi$ be the orthonormal symmetric square of $Q$, an isometry. Let $P$ select its rows indexed by repeated pairs. The row weights are one on repeated pairs and two elsewhere, with the same rule on the columns. Thus

~~~math
       \mathrm{vol}(D(Q))^2
          =2^{-r}\det(I+\Phi^*P^*P\Phi)
          =2^{-r}\det(I+P\Phi\Phi^*P^*).
~~~

The diagonal entries inside the last determinant are $`1+p_i^2`$, where $`p_i=\sum_j|Q_{ij}|^2`$ by the squared norm of the corresponding pure tensor. We have $`0\le p_i\le1`$ and $`\sum_i p_i=r`$. The function $\ln(1+t^2)$ is convex on $[0,1]$, so $`\ln(1+p_i^2)\le p_i\ln2`$. Hadamard's inequality gives the result.

## Applying the volume inequality at the prime

Any minimizing lattice $M$ is saturated in $`\Lambda_z`$. Its saturation in $\mathbb Z^m$ has index in the sense $`[M_{\rm sat}:M]`$ equal to one or $p$, by mapping into the prime cycle. The latter is impossible since $`\det M\le e^C<p`$. This also rules out $r=0$. Let $B$ be a column basis of the integral orthogonal complement of $M$. Its volume equals $\det M=e^h$ by complementary primitive minors. Reduction modulo $p$ of this basis spans the nullspace of $M$ because both lattices are primitive and the ranks are complementary. In particular $z=Bv\bmod p$ for some $v$.

Now $z^{(k)}$ is a linear combination modulo $p$ of the columns of $D$, using the monomials in $v$. All integral vectors orthogonal to those columns give relations. This lattice has codimension $`N_r`$ and determinant at most $\mathrm{vol}(D)$, by saturating the column lattice before taking its orthogonal complement. Applying the binary comparison proves (1).

For distinct-index products project the column spaces onto the indicated coordinates. The cost of a rational subspace measured by log covolume of its primitive lattice cannot increase under coordinate projection. Indeed take an integral basis matrix of the source and complete any independent row basis of its projection to a basis of rows of the source by fixed extra rows. The maximal minors of the projection in basis coordinates are proportional to the source minors using those fixed rows. The integral list of such minors divided by its gcd gives the primitive coordinates of the projected space, so its norm cannot increase. Apply this to $D'$ using (4). Every integral relation orthogonal to that projection is also orthogonal to the corresponding rows of $D$ over the integers. Thus it annihilates the desired product list modulo $p$ even when $p\le k$. This proves the refinement.

## From labels to an ordinary word

Take exponents $A\subseteq\mathbb Z$ of size $m$, and suppose $[0,n)$ is covered by $`B_0`$ translates of the sumset $kA$. Let $`S_A`$ be the log count of binary sums at the powers indexed by $A$ and $`S_n`$ the count in logs for $[0,n)$. Then

~~~math
      \boxed{\displaystyle
       S_A\ge\frac1{48}\min\left\{\ln p,
        \ c\left(\left(\frac{k!\,S_n}{4k^2 B_0}\right)^{1/k}-k+1\right)
                                   \right\}.}                          \tag{5}
~~~

Indeed split the interval among the translates, use one representation of each assigned exponent, and multiply their count bounds. This gives $`S_n\le B_0 S(z^{(k)})`$ since translation only rescales a sumset. Apply (2) and $\binom{r+k-1}k\le(r+k-1)^k/k!$ when $`C<\ln p`$. For $k=1$ the same coarse estimate follows directly. There is no assumption on the order of $x$ in (5).

## An application to the residue classes of powers

Let $\alpha$ be a nontorsion algebraic unit of log measure $H$, let $q\ge2$ and put $\beta=\alpha^q$. Take a set $A$ of $m\ge1$ residues modulo $q$ and a finite **set** of nonnegative positions in those rows. At price $u>0$ minimize log covolume plus $u$ times codimension over sublattices of the integer relations among these powers of $\alpha$. Group each vector of the minimizer by residue as a row of polynomials in $T$, a shift by $q$. Let $m-r$ be their rank over $\mathbb Q(T)$.

When $`(m-r)u<\ln M(\beta)`$ we have $r\ge1$ and

~~~math
 \boxed{\displaystyle
           H\left(|2A\bmod q|-\binom{r+1}2\right)
                            \le(r+1)(m-r)u .}                          \tag{6}
~~~

This is a direct bound in terms of the size of the sumset. It does not charge for a family of translates covering missing labels. It also allows an index drop at $\beta$.

Indeed the [formal module estimate (5)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#the-cost-of-a-common-system-of-polynomial-relations) gives a relation space whose primitive height is at most $(m-r)u$ and whose specialization at $\beta$ still consists of relations. As in the [polynomial completion proof](the-cost-of-completing-a-polynomial-kernel-by-shifted-relations.md#the-volume-of-a-saturated-polynomial-space), that estimate works at any positive price. There is no rank drop of the displayed module basis at $\beta$ since a common factor vanishing there costs at least $\ln M(\beta)$. Use the height convention of the [specialization estimate](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization), the circle mean of the log norm of primitive polynomial exterior coordinates.

The bilinear orthogonal complement $W$ has rank $r$ and the same height by complementary minors. Its specialization contains $`(\alpha^a)_{a\in A}`$ after scalar extension, so $r>0$. Take an integral polynomial column matrix spanning $W$, of full column rank at every complex input, by using a basis of the saturated polynomial module and clearing constant denominators. Its symmetric square has height at most $(r+1)h(W)$ by the quadratic inequality above. Indeed the content of its maximal minors is divisible by the $(r+1)$-st power of the original content by the [Gauss valuation argument](symmetric-powers-of-the-relations-between-residue-classes.md#completing-the-matrix-before-estimating-its-volume). At each prime take Smith form over the valuation ring. Products in unordered pairs of the invariant factors include each original factor $r+1$ times in total.

Keep one product coordinate per residue $b$ of $2A$. For the chosen representatives with sum $b+\nu q$ multiply that coordinate by $T^{-\nu}$. This preserves height, and coordinate projection cannot increase it, by the same fixed extra rows argument used above applied to primitive polynomial minors. Removing a common integral polynomial costs nonnegative log measure. The projection has rank at most $\binom{r+1}2$ and its specialization contains $`(\alpha^b)_b`$. Even if the projected generators lose rank there, they still specialize into the space defined by the primitive minors. To see this write them in basis coordinates at a primitive minor nonzero at $\beta$, in which the basis normalized to the identity on the chosen coordinates is regular there. Its orthogonal complement consequently specializes to relations, so its height is at least $H$ times its dimension by the [height lower bound (3)](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization). This proves (6).

## Distinct digit sums from sums of the exponents

Take either a nontorsion algebraic unit $x$ and a set $I$ of $m$ distinct integers, or an odd prime $p$, $n=\lceil\log_2 p\rceil$, a multiplier $x$ of order at least $n$, and $I\subseteq[0,n)$ of size $m$. Work modulo $p$ in the second setting. For $k\ge2$ count the **integer** sums of $k$ members of $I$, allowing repetitions. Put

~~~math
       L=|kI|,\quad N_j=\binom{j+k-1}{k},\qquad
       F(t)=(\ln(2t))^{2/3}(\ln\ln(4t))^{1/3}.
~~~

**Theorem.** Suppose $m\to\infty$, $k=o(m)$ and $k/((\ln m)^2\ln\ln m)\to\infty$. Let $D\ge1$ be an integer, possibly growing. If for fixed $\delta,\gamma\ge0$ we have

~~~math
          \ln(N_m/L)\le(\delta+o(1))k,\qquad
          \ln(2+\ln D)\le(\gamma+o(1))k,
~~~

then some $J\subseteq I$ satisfies

~~~math
   \boxed{\displaystyle |J|\ge (e^{-\delta-\gamma}-o(1))m,\qquad
    \left|\left\{\sum_{i\in J} a_i x^i: a_i\in\{0,\ldots,D\}\right\}\right|
        =(D+1)^{|J|}.}                                                \tag{7}
~~~

In particular ordinary subset sums on $I$ grow exponentially in $m$. The same $J$ works when all the digits in $I\setminus J$ are fixed arbitrarily. For fair binary digits the largest atom on $I$ is at most $2^{-|J|}$, by conditioning on those fixed digits.

### The finite estimate

Let $u=\ln(2+D\sqrt m)$. In the prime setting assume temporarily that $mu<\ln p$. Take the span over $\mathbb Q$ of **all** integer relations on the list $(x^i)_{i\in I}$ with coefficients in $[-D,D]$. Write $m-r$ for its dimension. Then $r\ge1$ and for an absolute constant $K$,

~~~math
 \boxed{\displaystyle
    \frac L{N_m}\le 4k^3u\, e^{K F(L)}
              \left(\frac{r+k-1}{m+k-1}\right)^{k-1}.}                \tag{8}
~~~

Choose $m-r$ pivot columns of a row basis of the span. On the $r$ remaining positions all the digit sums are distinct. Indeed a collision would give a nonzero vector of the span vanishing on every pivot.

To prove (8) take a basis drawn from the short relations and saturate their integer lattice in $\mathbb Z^m$. Its log covolume $h$ satisfies $h\le(m-r)u$ by Hadamard. In the prime setting the saturation index is at most the original covolume and hence less than $p$, so all rows of the saturation still give relations. In the unit setting this follows by linearity. Thus the span is proper in either case.

Let $B$ be a column basis of the integral orthogonal complement. Its log volume is $h$ and its columns span the power vector over the field of evaluation, as in the [proof at the prime](#applying-the-volume-inequality-at-the-prime). Use (3) and keep just one row of the symmetric power matrix for each distinct sum of exponents. At the prime, $kI\subset[0,kn)$, so we can further restrict to an interval $[jn,(j+1)n)$ with at least $L/k$ sums. Translate back by $jn$, which multiplies all the entries of the power vector by the same nonzero scalar. At a unit keep all $L$ sums.

Write $t$ for the final number of rows. The lattice of integral vectors annihilating these projected columns has rank $b\ge t-N_r$ and log covolume at most

~~~math
              N_r\left(\frac{kh}{r}+\frac12\ln(k!)\right)
~~~

by (3) and the coordinate projection argument above. Every such vector is a relation on the retained powers, since the projected matrix expresses the corresponding products in monomials. The [rank bound (1)](a-nearly-linear-bound-in-the-rank-for-integer-relations-between-powers.md#an-estimate-independent-of-the-ambient-width) bounds the same log covolume below by $b\exp(-K F(L))$, also valid for $b=0$. Therefore

~~~math
       L/k\le t\le N_r\left[1+e^{K F(L)}
                    \left(\frac{kmu}{r}+\frac12\ln(k!)\right)\right].
~~~

Finally

~~~math
        \frac{mN_r}{rN_m}=\prod_{i=1}^{k-1}\frac{r+i}{m+i}
               \le \left(\frac{r+k-1}{m+k-1}\right)^{k-1}.
~~~

Using $r\le m$, $u\ge1$ and $\ln(k!)\le k^2$ proves (8).

Under the hypotheses of (7), $\ln u\le(\gamma+o(1))k$. At a prime, $n\ge L/k$ and $N_m\ge(m/k)^k$, so $(\ln n)/k\to\infty$. Consequently $mu<\ln p$ eventually. Since $\ln(2L)=O(k\ln m)$, we have $F(L)/k=O(((\ln m)^2\ln\ln m/k)^{1/3})$ when $k\le(\ln m)^4$. For larger $k\le m$ use $F(L)/k=O(k^{-1/3}\ln m)$. Both bounds tend to zero in their respective ranges. Taking logarithms in (8) proves (7).

### When integer subset sums of the positions are distinct

Suppose the $2^m$ ordinary subset sums of the **exponents** in $I$ are distinct as integers. Even with digits $0,\ldots,2^m$ the powers on some $J\subseteq I$ have distinct digit sums with

~~~math
                 |I\setminus J|=O\left((m\ln m)^{3/4}\right).          \tag{9}
~~~

Indeed take $k=\lfloor(m\ln m)^{3/4}\rfloor$. Then $L\ge\binom mk$, so $\ln(N_m/L)\le\sum_{j=0}^{k-1}\ln((m+j)/(m-j))=O(k^2/m)$. Also $F(L)=O(k^{2/3}\ln m)=O(k^2/m)$, and $\ln(4k^3u)=O(\ln m)$. Apply (8) and $-\ln(1-y)\ge y$ with $y=(m-r)/(m+k-1)$.

There is a size limitation in (7). At a prime $m=n$ and $I=[0,n)$ give $L=k(n-1)+1$. In the stated range of $k$, $\ln(N_m/L)/k$ then tends to infinity. Even taking a subset $I$ of that interval satisfying (7) requires $\ln n/k\to\infty$. Thus (7) alone cannot give a constant positive rate for consecutive powers.

## Direct sums of whole consecutive blocks

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Set

~~~math
       B_t(D)=\left\{\sum_{h=0}^{t-1} d_h x^h:
                              0\le d_h\le D,\ d_h\in\mathbb Z\right\},
       \qquad \sigma=\frac{\ln|B_n(1)|}{n}.
~~~

Here $D,t\ge1$ are integers. Choose any integers $a\ge2$, $m\ge1$ with $N=ta^m\le n$. Take the initial block $[0,t)$ and the $m$ blocks of length $t$ starting at $ta^j$ for $0\le j<m$. These blocks are disjoint.

**Theorem.** One can delete $s$ of the latter $m$ blocks, keeping the initial block and a set $J$ of $m-s$ other blocks, so that

~~~math
 \begin{aligned}
  \left|B_t(D)+\sum_{j\in J} x^{ta^j}B_t(D)\right|
       &= |B_t(D)|^{1+m-s},
                  \\ a^s &\le \frac{C a^2 m^5\ln(2nD)}{\sigma}
 \end{aligned}                                                        \tag{10}
~~~

for an absolute $C$. In other words each sum determines the individual block values, allowing for any collisions internal to a block.

In particular let $D\le n^c$ for a fixed $c>0$. The [prime cycle lower bound (1)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#statements-for-a-prime-cycle) and Dobrowolski's inequality give $\sigma\gg(\ln n)^{-3}$. Thus for every such $p,x,t$ the following conclusions hold.

* With $a=2$ at most $O_c(\ln\ln n)$ blocks need be deleted.
* With $a=\lceil(\ln n)^{10}\rceil$ **at most two** blocks need be deleted for all sufficiently large $n$. Indeed $m\le\log_2 n$, so $a^{s-2}\ll_c(\ln n)^9<a$ eventually, including the implied constant.

### Counting by carrying in base a

Write $B=B_t(D)$, $`z_*=1`$, $z_j=x^{ta^j}$ for $0\le j<m$. Take the span over $\mathbb F_p$ of the vectors $v\in(B-B)^{m+1}$ satisfying

~~~math
                       v_*+\sum_{j=0}^{m-1}v_j z_j=0.
~~~

Let its rank be $s$. The column $`*`$ can be left out of the pivots since it is a linear combination of the others. Take a basis of actual difference vectors and delete its $s$ pivot columns. Every vector in the span vanishing on those columns is zero, which gives the first line of (10). Write $r=m-s$.

Lift each basis entry to a polynomial in $X$ of degree less than $t$ with integer coefficients in $[-D,D]$ evaluating to that entry at $x$. The pivot determinant $\Delta(X)$ has $\Delta(x)\ne0$. For $s=0$ use $\Delta=1$. Cramer's rule gives

~~~math
            \Delta(x)z_j=\sum_{l\in J\cup\{*\}} f_{jl}(x)z_l
                             \qquad (0\le j\lt m).
~~~

Here every $f_{jl}$ and $\Delta$ has degree at most $s(t-1)$ and coefficient one-norm at most $H=s!(Dt)^s$, since each is zero or a signed minor. For a retained variable just use $\Delta z_j$.

Every exponent below $N$ has the form $h+t\sum_{j<m}e_j a^j$ with $0\le h<t$ and $0\le e_j<a$. Its power is $x^h\prod_j z_j^{e_j}$. Put $E=m(a-1)$. Apply the linear substitution to each factor and pad with copies of $\Delta$ to make a common multiplier $\Delta(x)^E$.

Now perform $m$ further rounds. In each monomial having at least $a$ copies of a retained $z_j$ with $j<m-1$, choose one such $j$ and replace

~~~math
                 \Delta(x) z_j^a=\Delta(x)z_{j+1}
                           =\sum_{l\in J\cup\{*\}} f_{j+1,l}(x) z_l .
~~~

On a monomial with no such $j$ just multiply by $\Delta(x)$. This rule lowers the total degree in the $z$ variables by at least $a-1$ each time it carries, so every branch is finished in $m$ rounds. All powers have now been multiplied by the **same nonzero scalar** $\Delta(x)^{ma}$. Each retained exponent except possibly that of $z_{m-1}$ is below $a$. If the last variable is retained it has at most $E+1\le ma$ possible exponents. Hence at most $m a^r$ different monomials remain, including the constant.

For each original power the coefficients of those monomials are polynomials evaluated at $x$. They have degrees below $`W=t+ma\,s(t-1)`$ and total coefficient one-norm at most $((m+1)H)^{ma}$ by submultiplicativity at each substitution. Thus every scaled binary sum on $[0,N)$ can be specified by at most $m a^r W$ integers of magnitude at most $N((m+1)H)^{ma}$. We get

~~~math
   \begin{aligned}
     \ln|B_N(1)| &\le m a^r W\ln\left(1+2N((m+1)H)^{ma}\right)
                 \\ &\ll a^r a^2 m^5 t\ln(2nD).
   \end{aligned}
~~~

Conversely partitioning the full word into blocks of length at most $N$ gives $\ln|B_N(1)|\ge n\sigma/\lceil n/N\rceil\ge N\sigma/2$. Comparison proves (10).

### What this gives for the ordinary count

With $D=1$ the left side of (10) counts a subset of the original sums. Consequently

~~~math
       n\sigma\ge(1+m-s)\ln|B_t(1)|.
~~~

This multiplies the actual count on a consecutive block, even if many different words within that block give the same value. The retained blocks occupy at most $(1+m)/a^m$ of the first $N$ sites. As $m$ grows this fraction tends to zero. The estimate does not prove a uniform lower bound on $\sigma$.

## Adding a block to any prescribed collection

There is a stronger conclusion for most choices of starts. Use the same prime, multiplier and block set $B=B_t(D)$ as in (10). Fix $c>0$, take $1\le D\le n^c$, $1\le t\le n$ and $0\le m\le\ln n$ and allow **any** scalars $c_i\in\mathbb F_p$. Put

~~~math
    A=B+\sum_{i=1}^m c_i B,\qquad
    k=\lceil(\ln n)^9\rceil,\qquad W=(1+(m+3)k)t.
~~~

Call an integer $0\le q\le n-t$ exceptional if $`|A+x^q B|<|A|\,|B|`$. This is exactly the condition that $(A-A)\cap x^q(B-B)$ contain a nonzero element. Internal collisions in the calculation of $A$ or $B$ are allowed.

**Theorem.** For all sufficiently large $n$ depending only on $c$, there are $\ell\le m+2$ exceptional starts $v_1,\ldots,v_\ell$ such that **every** exceptional $q$ satisfies

~~~math
       \left|a q-\sum_{i=1}^{\ell} b_i v_i\right|\lt W,\qquad
       1\le a\le k,\qquad |b_i|\le k                                  \tag{11}
~~~

with integer coefficients. In particular the total number of exceptional starts is at most

~~~math
                  (2k+1)^{m+3}(2W-1).                               \tag{12}
~~~

For example, with $m=0$ there are at most $O(t(\ln n)^{36})$ exceptional separations for two blocks, at the original multiplier at every prime.

### Proof by multiplying the exceptional identities

If $W>n$, use $\ell=0$. Otherwise choose a maximal list of exceptional starts with the property that all the integer sums

~~~math
          \sum_{i=1}^{\ell} e_i v_i,\qquad e_i\ge0,\qquad
          \sum_i e_i\le k
~~~

are separated by at least $W$ for distinct integer vectors $e$. If $\ell\le m+2$ we are done. Indeed adding any further exceptional start destroys separation. Subtract two offending sums. The coefficient of the new start is nonzero since the old list was separated. This proves (11), also valid trivially for a start already chosen. Each choice of coefficients permits at most $2W-1$ integers $q$, proving (12).

Suppose instead that the first $s=m+3$ starts have the separation property. For each of them exceptionality gives

~~~math
           x^{v_j}G_j(x)=F_{0j}(x)+\sum_{i=1}^m c_i F_{ij}(x),
                            \qquad G_j(x)\ne0.
~~~

All polynomials have degree less than $t$ and integer coefficients in $[-D,D]$, by writing out the two differences. Put $N_d=\binom{k+d}{d}$, the number of monomials of degree at most $k$ in $d$ variables. Form the set $P$ of exponents

~~~math
             h+\sum_{j=1}^s e_j v_j,\qquad
                 0\le h\lt W,\quad e_j\ge0,\quad \sum_j e_j\le k.
~~~

It has $WN_s$ distinct elements in $[0,(k+1)n)$. Let $S$ be the log number of binary sums on those powers. Some interval $[in,(i+1)n)$ contains at least $WN_s/(k+1)$ of the exponents. Translate back by $in$ and use the [arbitrary mask bound (1)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#statements-for-a-prime-cycle) with the same Dobrowolski estimate as for (10). This gives

~~~math
                         S\gg \frac{WN_s}{(k+1)(\ln n)^3}.
~~~

In the other direction multiply all these powers by the same nonzero scalar $\prod_j G_j(x)^k$. For each $j$ the new expression uses $e_j$ copies of its numerator and $k-e_j$ copies of $G_j$. There are at most $N_m$ monomials in the $c_i$. The polynomials multiplying them, including the shift $X^h$, have degree below $2W$ and total coefficient one-norm at most $((m+1)tD)^{sk}$. Thus

~~~math
   \begin{aligned}
         S&\le 2WN_m\ln\left(1+2WN_s((m+1)tD)^{sk}\right)
           \\ &\ll_c WN_m sk\ln n,
   \end{aligned}
~~~

where $WN_s\le(k+1)n$. Comparison gives

~~~math
       (k/s)^3\le \frac{N_s}{N_m}
                   =\prod_{i=m+1}^{m+3}\frac{k+i}{i}
                   \ll_c s k^2(\ln n)^4.
~~~

This would imply $k\ll_c s^4(\ln n)^4=O_c((\ln n)^8)$, a contradiction.

### Nonuniform spacings and one possible deletion

The same argument applies to prescribed starts well inside the interval. Keep $k=\lceil(\ln n)^9\rceil$, put $U=(1+2k)t$ and assume

~~~math
        U\le q_1,\qquad q_{i+1}\ge(k+1)q_i,\qquad
        (k+1)q_m\le n,\qquad 1\le m\le\ln n .
~~~

Then the initial block and those at $q_1,\ldots,q_m$ have a direct sum after deleting **at most one** of the latter blocks. In particular all exceptional two-block separations in $[U,n/(k+1)]$, if any, lie in $[v,(k+1)v)$ for the least such separation $v$.

Indeed the nonnegative sums of the starts with total multiplicity at most $k$ are separated by $U$. At the last differing index $i\ge2$ the gap is at least $q_i-kq_{i-1}\ge U$, and at index one it is at least $q_1$. Adding shifts $0\le h<U$ gives $UN_m$ positions all below $n$. If two independent collision rows existed, choose two pivots outside the initial block as in (10). Their determinant and replacement minors have degree at most $2(t-1)$ and coefficient one-norm at most $2(Dt)^2$. Clearing the $k$-th power of the determinant expresses all the shifted powers in $N_{m-2}$ monomials of degree at most $k$ in the remaining nonconstant variables. Their polynomial coefficients have degrees below $2U$ and total one-norm at most $(2(m+1)(Dt)^2)^k$. The same counting comparison, now with no interval loss, gives

~~~math
        (k/m)^2\le N_m/N_{m-2}\ll_c k(\ln n)^4,
~~~

impossible for large $n$. Hence one deletion suffices by the pivot argument. Two exceptional two-block separations meeting the spacing condition would themselves give two independent rows, proving the interval assertion.

### Exact recovery for randomly placed blocks

Fix $0<\epsilon<1$, take $t\le n^{1-\epsilon}$ and let

~~~math
            M=\left\lfloor\frac{\epsilon\ln n}{100\ln\ln n}\right\rfloor.
~~~

Draw $q_1,\ldots,q_M$ independently and uniformly from the integers in $[0,n-t]$. With probability at least $1-n^{-0.9\epsilon}$ for all sufficiently large $n$,

~~~math
       \boxed{\displaystyle
             \left|B+\sum_{i=1}^M x^{q_i} B\right|=|B|^{M+1}.}         \tag{13}
~~~

Indeed after any history apply (12) with the previous shifts as scalars $c_i=x^{q_i}$. The probability of even one exceptional step is at most

~~~math
  \frac{2M(2k+1)^{M+3}(1+(M+3)k)t}{n-t+1}
                            \le n^{-0.91\epsilon+o(1)}.
~~~

If no such step occurs the cardinalities multiply at each step. This recovers the individual block values. In the binary case the blocks must then be disjoint, since a repeated position would give a collision. The result still uses only $(M+1)t=o(n)$ positions and leaves the positive rate on the full interval open.
