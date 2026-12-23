# The original prime size and the same minimizing partitions

## A finite comparison valid at every larger bit length

Take $n$ positions. At bit length $m\ge n$ use all primes $`2^{m-1}<p<2^m`$ and all multipliers $x$ of order at least $m$. Write $D(n,m)$ for the least number of different ordinary subset sums of $1,x,\ldots,x^{n-1}$. Set

~~~math
      D_n=D(n,n^3),\qquad s=r(n)=n^{-1}\ln D_n,\qquad
      \ell=\ln(1/s),\qquad \Delta(n)=r(n)-r(2n).
~~~

The [ordinary minimum theorem](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-finite-counts) concerns $`D_n`$. We compare with the original bit length $m=n$ and simultaneously with **every** $m\ge n$.

Fix any $B\ge1$. A partition here records equality of the readings of words in $`\{0,\ldots,\lfloor n^B\rfloor\}^n`$. First minimize the **binary** count, then take the collection of these partitions for all minimizing inputs. One can do the same over nontorsion algebraic units.

**Theorem.** There are absolute $\rho>0$, $`s_0>0`$ and a constant $`c_B>0`$ such that for all sufficiently large $n$ with $`s\le s_0`$, if

~~~math
         \frac{s^\rho\Delta(n)\ln n}{\ell}\le c_B,                    \tag{1}
~~~

then $`D(n,m)=D_n`$ for every $m\ge n$. The collections of partitions at every one of these bit lengths and over algebraic units are identical.

Write $`\mathcal E_B`$ for the set of sufficiently large $n$ with $`s\le s_0`$ where either conclusion fails. With $`n_i=2^i`$, $`s_i=r(n_i)`$ and $`\ell_i=\ln(1/s_i)`$, for $`0\le\eta<\rho`$,

~~~math
 \boxed{\displaystyle
      \sum_{\substack{i\ge J\\ n_i\in\mathcal E_B}}
           \frac{\ell_i}{i\,s_i^{1+\eta}}
                    \ll_{B,\eta} s_J^{\rho-\eta}.}                   \tag{2}
~~~

There is a version over all lengths,

~~~math
             \sum_{n\in\mathcal E_B}
                \frac{\ln(1/r(n))}{n\ln n\,r(n)^{1+\eta}}<\infty .    \tag{3}
~~~

In particular, under failure of uniform growth the large-width small-rate restriction is automatic. The exceptional dyadic **indices** have finite harmonic sum. This conclusion does not by itself rule out divergent relative decreases on those indices.

## One algebraic reading at a given multiplier

We first work at any prime $p>2^{n-1}$ and multiplier $x$ of order at least $n$. Let $`S_j(x)`$ be the log support for digits $0,\ldots,j$ in $n$ positions and let $`\sigma=S_1(x)/n`$ be sufficiently small. Write $`\Lambda_x`$ for the integer relation lattice and $M$ for the greatest-rank minimizer of

~~~math
    B_u(x)=\min_{R\subseteq\Lambda_x}
       \{\ln\det R+u(n-\mathrm{rank}\,R)\},\qquad u=\ln\sqrt2 .
~~~

Let $k$ be its codimension. The [binary bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`B_u(x)\le48n\sigma`$, so $1\le k\ll n\sigma$. Indeed full rank costs at least $\ln p$.

We claim that there is a monic irreducible polynomial $P$ of a nontorsion unit, with $P(x)=0\bmod p$, for which $M$ is also the greatest-rank minimizer at $P$. For an absolute $c>0$, simultaneously for $1\le j\le\exp(cn/k)$, **each residue** is attained by at most

~~~math
                 \exp\big(Cn\exp(-c n/k)\big)                        \tag{4}
~~~

different readings modulo $P$ on that alphabet. In particular, writing $`S=S_1(P)`$,

~~~math
        0\le S-S_1(x)\ll n\exp(-c n/k),\qquad
                        \sigma\le S/n\le96\sigma.                    \tag{5}
~~~

For the original $n$-bit primes there is also a comparison through saturation. Let $G$ be the primitive gcd of the rows of $M$, $`X=S-nH_G`$ where $`H_F=\ln M(F)`$ denotes log Mahler measure, and $v=S/n$. Then simultaneously for **all** integers $j\ge1$,

~~~math
         S_j(x)=\min(\ln p,S_j(P))+O(k+v^{1/48}X).                    \tag{6}
~~~

The same polynomial works in (4) and (6).

### Choosing the polynomial before counting fibers

Use the [submodular cost (2)–(5)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) $\mathcal H$ and set, at width $w$ with the same $x$,

~~~math
      C_a(w)=\min_{R\subseteq\Lambda_x(w)}
               \{\mathcal H_w(R)+a(w-\mathrm{rank}\,R)\},
                        \qquad a\ge u .
~~~

Here $`\Lambda_x(w)`$ is the relation lattice on $w$ positions. These minima and their greatest-rank optimizers exist by the same determinant argument, saturating inside the modular kernel. The [nesting proof](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) uses only inclusion and submodularity. Thus the optimizer at width $n$ contains $M$ and also the greatest-rank optimizer for the Euclidean cost $`B_a(x)`$ at the same price $a$. Indeed $\mathcal H-\ln\det$ decreases under inclusion. The function $`C_a(w)`$ is concave in $w$. Apply submodularity to the two translates of an optimizer at $w$ in $w+1$ places. Their intersection is supported in the overlap and their sum is a trial at $w+1$. The padding charges $a+1/2$ per site cancel, giving $`2C_a(w)\ge C_a(w-1)+C_a(w+1)`$. We use $`C_a(0)=0`$.

At width $n$ we have $`C_u(n)\le B_u(x)+\tfrac k2(1+\ln(n/k))`$ by using constant weights $k/n$ in (3) of the cost formula. This is $O(n\sigma\ln(1/\sigma))$. As $a$ increases, $`C_a(n)`$ is continuous with slopes in $[0,k]$ and eventually equals $\ln p$, the cost of the full kernel. Choose $`a_*`$ by

~~~math
            C_{a_*}(n)=\ln p-(1+(\ln p)/n)k .
~~~

For sufficiently small $\sigma$ and large $n$ the right side exceeds $`C_u(n)`$ by at least $`c_1 n`$ uniformly in $p$. Thus $`a_*\ge u+c_1 n/k`$. Let $R$ be the chosen optimizer there and $F$ its primitive gcd. Its endpoints are nonzero because $M$ has both endpoints active by uniqueness under translation. The Euclidean optimum $M$ is saturated in $\mathbb Z^n$, since an index in its saturation would be one or $p$ and $`\det M<p`$. By orthogonalizing in order of increasing degree and using Jensen on the residuals, its gcd $G$ satisfies $`(n-k)H_G\le\ln\det M`$. Here the primitive gcd has positive leading coefficient and Mahler measure includes that coefficient. Hence $G$ has unit endpoints for small $\sigma$, and so does its divisor $F$.

To see $F(x)=0\bmod p$, take the sum of the shifts $T^i R$ for $0\le i\le h$ in width $n+h$. As in the [shift sum proof of (8)](a-submodular-formula-for-all-alphabets.md#all-shifts-of-the-gcd-at-the-original-width), for some $h\le k$ this spans all fitting multiples of $F$ over $\mathbb Q$. Each new translate increases the cost by at most $`C_{a_*}(n)-C_{a_*}(n-1)\le(\ln p)/n`$ by concavity. Thus its cost is strictly below $\ln p$. If $F(x)\ne0$, evaluation on the saturated lattice of fitting multiples of $F$ is onto the prime field. Its modular kernel has index $p$, so the shift sum in that kernel would have determinant at least $p$. This contradicts $\mathcal H\ge\ln\det$.

Choose an irreducible factor $P$ of $F$ vanishing at $x$. If it were cyclotomic its order would be at least $n$. After padding, every row of $M$ would be a relation on that cycle, contradicting the [cycle determinant lower bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) since $\ln\det M/(n-k)=O(\sigma)$. Thus $P$ is eligible. Its kernel lies inside the modular kernel and contains $R$ and $M$. The $`B_u`$ minima and their greatest-rank choices agree, giving $`S\le2B_u(x)`$ as asserted. For all $`u\le a\le a_*`$ the $\mathcal H$ optimizers at $x$ lie inside $R$, so their costs agree with the minima at $P$. For larger prices both minima are at least $`C_{a_*}(n)`$ and the modular one is at most $\ln p$.

Now the [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) and [cost comparison (4)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) give $`S_j(x)=C_{u+\ln j}(n)+O(k+v^{1/48}X)`$ and the analogous statement at $P$. Both kernels contain $M$, so all trials needed have codimension at most $k$. If $`p<2^n`$, the margin $(1+(\ln p)/n)k$ is $O(k)$. This proves (6).

### Small fibers well before saturation

Let $U$ minimize the Euclidean cost $`B_{a_*}(x)`$ with greatest rank. It is contained in $R$ and contains $M$. It is saturated in $\mathbb Z^n$ since $`\ln\det U\le B_{a_*}(x)\le C_{a_*}(n)<\ln p`$. Project orthogonally off $U$ by $\pi$. The lattice

~~~math
                    L=e^{-a_*}\pi\Lambda_x
~~~

is weakly stable. Indeed each rank-$`h`$ sublattice in $`\pi\Lambda_x`$ has determinant at least $`e^{h a_*}`$ by adjoining lifts of its basis to $U$ in the minimizing problem.

Fix a word over a residue and subtract it from the other words in its class. Project and multiply by $`e^{-a_*}`$. Different readings at $P$ give different points of $L$ because the integer kernel of the projection is $U$ and $U$ consists of multiples of $P$. Their norms are at most $`j\sqrt n e^{-a_*}`$. For $`j\le e^{a_*/2}`$ the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with scale $`e^{-a_*/4}`$ bounds the log number of points by

~~~math
       \tfrac n2 e^{-a_*/2}+O(k\exp(-c_2 e^{a_*/2})).
~~~

This proves (4) after decreasing $c$, and summing over residues proves (5).

## When the minimizing partitions coincide

For clarity we give the reduction statement about primes used here. For an absolute $\lambda>0$ sufficiently small, a nontorsion unit with minimal polynomial $P$ of degree $d$, $`H_P\le s_0`$ and $d\ln(2d)\le\lambda m$ has a root at an $m$-bit prime for all sufficiently large $m$, uniformly in the unit. Indeed in the degree-$`d`$ field the log discriminant is at most $`d\ln d+2(d-1)H_P`$ by the power basis and Hadamard. In the [degree-one prime argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) apply [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension, directly in this field. The condition with fixed $\lambda$ suffices. In fact $`\ln(D_K d^d)=O(\lambda m)`$ for absolute discriminant $`D_K`$, and both relative errors at $2^m$ and $2^{m-1}$ are less than $1/20$ by taking $\lambda$ small. In the exceptional-zero case the main term at the smaller endpoint is at most $2^{-1/2}$ of that at the larger one by the integral formula in that argument. The larger main term is at least $2^m\exp(-O(\lambda m))/O(m)$ by (1.4), sufficient to discard $`O(d\,2^{m/2})`$ prime ideals of higher residue degree. The same bounds suffice without a zero.

For such a root the order is at least $m$ if $`d\ln2+mH_P<(m-1)\ln2`$, by taking the nonzero norms of $\alpha^l-1$ at a root $\alpha$ of $P$ for $`1\le l<m`$. Moreover at **any** reducing prime above $2^{m-1}$ the partition through digit $\lfloor n^B\rfloor$ is unchanged provided

~~~math
                    d(B+1)\ln n+nH_P<(m-1)\ln2 .                     \tag{7}
~~~

Indeed a nonzero difference at the unit has nonzero integral norm of modulus at most $`n^{(B+1)d}e^{nH_P}`$. If the difference vanishes at the modular root that norm is divisible by the prime, by the resultant formula.

By the [codimension estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial), at every minimizing algebraic reading

~~~math
            d\le k\ll n\,s^\rho\Delta(n)/\ell .                       \tag{8}
~~~

Also $`H_P\le s`$. Take $`s_0`$ small and then $`c_B`$ sufficiently small. Under (1), $d\ln n/n$ is small enough for the degree-one prime argument, the order comparison and (7) at every $m\ge n$. Hence every algebraic winner supplies a trial with the same partition, giving $`D(n,m)\le D_n`$.

Consider **any** input at these primes with $`S_1(x)\le ns`$, even without (1). Its lift (5) has $v=S/n\in[s,96s]$ by minimality over the units. By the [native bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), $k\ln(1/v)\ll X$ and $`H_P\le v`$. Thus

~~~math
       0\le S-ns\le S-S_1(x)\ll n\exp(-cn/k)\le vX
~~~

for sufficiently small $s$. Indeed $k/n\ll v$ and $n\exp(-cn/k)\ll k(k/n)^2$. The [stability estimate (9)](a-summable-doubling-bound-at-every-ordinary-minimum.md#slightly-larger-binary-counts) gives (8) again with the original $s$ up to an absolute constant, since $v\asymp s$ and $X\ll n\Delta(n)$. Under (1), (7) applies to this lift too. In particular $`S_1(x)=S`$, so $`S_1(x)=ns`$. This proves equality of the minima and both inclusions for the partitions.

Even where (1) fails, (5) and (8) show, uniformly for $m\ge n$ at sufficiently small $s$,

~~~math
 \boxed{\displaystyle
     \left(r(n)-\frac{\ln D(n,m)}n\right)_+
           \ll\exp\left(-\frac{c'\ell}{s^\rho\Delta(n)}\right).}        \tag{9}
~~~

Use zero on the right for $\Delta(n)=0$. A strict improvement over the algebraic minimum would give the lift just considered, for which $`0<X\ll n\Delta(n)`$.

## Summing over all lengths

Decrease $\rho$ if necessary so that $`\rho<1`$. On the exceptional set the failure of (1) gives, with $a=\rho-\eta\in(0,1)$,

~~~math
         \frac{\ell}{s^{1+\eta}\ln n}
              \ll_B s^{a-1}\Delta(n)
              \le\frac{r(n)^a-r(2n)^a}{a}.
~~~

For large $n$ these differences are always nonnegative by the algebraic characterization and concatenation. Telescoping along powers of two proves (2).

Put $f(n)=r(n)^a$. The minimizing binary log counts at consecutive lengths differ by between zero and $\ln2$, since this holds at each unit. Thus $`|r(2n+1)-r(2n)|=O(1/n)`$, and $`|f(2n+1)-f(2n)|=O(n^{-a})`$. Consequently

~~~math
  \frac{f(2n)}n=
     \frac{f(2n)}{2n}+\frac{f(2n+1)}{2n+1}+O(n^{-1-a}).
~~~

Subtract this from $f(n)/n$ and sum over $N\le n\le M$. The surviving positive part of the telescoping sum is bounded by $`\sum_{N\le n<2N} f(n)/n+O(N^{-a})`$ independently of $M$. This proves (3).

The same argument bounds the total contribution to (3) if one enlarges the exceptional set to **every** failure of (1) in the small-rate range. It does not give an upper bound on the sum of the relative decreases $`\Delta(n_i)/s_i`$. Large decreases make (1) harder to satisfy.
