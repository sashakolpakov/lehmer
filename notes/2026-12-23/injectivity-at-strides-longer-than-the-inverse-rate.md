# Injectivity at strides longer than the inverse rate

## A range determined by the fitted degree

At length $n$ let $P$ be the minimal polynomial of a nontorsion algebraic unit giving the smallest ordinary binary count among all such units. Write $S$ for the logarithm of that count, $s=S/n$ and $\ell=\ln(1/s)$. We take $n$ large and $s$ sufficiently small. One can start with a winning partition at an $n^3$-bit prime by the [transfer of the minimum](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial).

Let $G$ be the primitive gcd with positive leading coefficient of the greatest-rank minimizer of

~~~math
     \ln\det M+(\ln\sqrt2)(n-\mathrm{rank}\,M)
~~~

over sublattices of the integer multiples of $P$ fitting in $n$ positions. Determinants are covolumes in the real spans. For each monic polynomial $F$ with nonzero constant coefficient let $`d_F`$ be its degree, $`H_F=\ln M(F)`$ its log Mahler measure, and $`E_F(v)`$ the log volume of its first $v$ coefficient shifts minus $`vH_F`$. Write

~~~math
        D=d_G,\qquad h=H_G,\qquad X=S-nh .
~~~

By the [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and the [codimension estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial), $G$ is a monic integral multiple of $P$ with unit constant coefficient and for some absolute $`0<\rho<1`$,

~~~math
        0\lt X\lt S,\qquad E_G(n)\ll X,\qquad D\ell\ll s^\rho X .           \tag{1}
~~~

**Theorem.** There are absolute constants $c>0$ and $`q_0\ge2`$ such that if $X\le c S$, then for **every prime**

~~~math
                   q_0\le q\le c n/D                                      \tag{2}
~~~

the map $z\mapsto z^q$ is injective on the distinct nontorsion roots of $G$. There is no squarefreeness hypothesis. In particular (2) includes all primes between $`q_0`$ and $s^{-1-\rho}$ for sufficiently small $s$ by (1). The conclusion holds even if $qh$ is large.

We use the [comparison by the centers of fibers](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#a-center-in-each-fiber-with-a-strict-gap). The change is to charge an error in a pair of labels to the **sum** of the entries of one label and the **maximum** of the other. This saves a factor $q$. All implied constants below are absolute, independent of the final choice of $c$.

## Powered layers and the case of a full fiber

For any monic integral $F$ with unit constant coefficient, a nontorsion root and $`d_F\le n`$, minimality and the [recurrence volume bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) give

~~~math
                       S\le nH_F+O(E_F(n)+d_F).                       \tag{3}
~~~

Fix a prime $`q\le c_0 n/D`$, where $`c_0>0`$ is a sufficiently small absolute constant for the density estimates below. At each $y$ sort the multiplicities in $G$ of the $q$ roots of $z^q=y$ in decreasing order, counting a missing root with multiplicity zero. Give $y$ the $`i`$th entry in the monic polynomial $`G_i`$ for $1\le i\le q$. These polynomials are integral by Galois invariance and have unit constant coefficient. Put $Y=X+qDh$. We have

~~~math
     \sum_i d_{G_i}=D,\qquad \sum_i H_{G_i}=qh,\qquad
                      \sum_i E_{G_i}(n)\ll Y.                         \tag{4}
~~~

Indeed the first two identities follow by summing over roots. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2n$ and monotonicity of the excess the last sum is at most $`E_G(2qn)+D H_{G_1}`$. By [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
          E_G(2qn)\ll(E_G(n)+D)\frac{\ln(2qn/D)}{\ln(n/D)}
                        \ll X ,
~~~

since $q\le n/D$. Also $`H_{G_1}\le qh`$.

Suppose a collision occurs. Let $r\ge2$ be the largest number of distinct roots of $G$ over a single nontorsion value. If $r=q$, apply (3) to all $`G_i`$ and sum. By (4),

~~~math
                       qX\le C(X+qDh).
~~~

As $Dh\ll Xs^{1+\rho}/\ell$ by (1), this excludes all sufficiently large $q$. Indeed after division by $qX$ the right side is at most $C/q+O(s^{1+\rho}/\ell)$. Fix $`q_0`$ with $`C/q_0\le 1/4`$ and take $s$ small enough to make the second term at most $1/4$.

## Comparing a center with the original polynomial

It remains to treat $`2\le r<q`$. Put

~~~math
              U_i=G_i(T^q),\qquad U=U_1,\qquad b=n+D .
~~~

Thus $`d_U\le qD\le c_0 n`$ and $`H_U=H_{G_1}\le qh`$. For a primitive $`q`$th root $\zeta$ the label of a distinct root $z$ of $U$ is the vector $f(l)$ of multiplicities in $G$ at $\zeta^l z$, $l\in\mathbb Z/q$. Write $`s_i(f)`$ for its entries sorted in decreasing order, and set

~~~math
       m_f=s_1(f),\qquad w_f=\sum_i s_i(f),\qquad
                     \delta_f=s_r(f)-s_{r+1}(f).
~~~

If $`\delta_f>0`$, put $`c_f(l)=\delta_f`$ at the mean of the top $r$ indices in $\mathbb Z/q$ and zero elsewhere. The mean exists since $r$ is invertible. If $`\delta_f=0`$ take $`c_f=0`$. Give $z$ multiplicity $`c_f(0)`$ in a monic polynomial $B$. This selects one center per positive gap, since the mean translates with the indices. Galois invariance makes $B$ integral with unit constant coefficient. A nontorsion fiber attaining $r$ has a positive gap. Each selected point has the same modulus as the top $r$ roots, each of multiplicity at least the gap, so

~~~math
             B\text{ has a nontorsion root},\qquad
                  d_B\le D/r,\qquad H_B\le h/r .                     \tag{5}
~~~

Let $`V_f`$ be the monic polynomial on the distinct roots with label $f$. The factors are pairwise coprime with algebraic integer coefficients in $\mathbb Q(\zeta)$ and

~~~math
       U=\prod_f V_f^{m_f},\qquad
       U_i=\prod_f V_f^{s_i(f)},\qquad
       \sum_f w_f d_{V_f}=qD .                                       \tag{6}
~~~

The last identity holds because each original root appears once for each rotation.

### The density bounds needed here

Use the [splitting lemma and subproduct inequalities (3)–(7)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#splitting-the-density-of-a-product) at cap $b$ for $U$. Choose $`c_0`$ so that $`b-d_U\ge n/2`$ and $`(b-d_U)/d_U`$ exceeds the fixed threshold in that lemma. We recall the precise estimates in the notation of the [center comparison (7)–(10)](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#the-smaller-cap-and-the-average-of-the-means). For the kernel $`V(x)=-\ln|2\sin\pi x|`$ use $`\langle u,v\rangle=\int (V*u)v`$ and $`\|u\|_V^2=\langle u,u\rangle`$. Let $`\nu_f`$ and $`\bar h_f`$ be the split densities and nonnegative mean errors for the factors $`V_f^{m_f}`$ divided by $`m_f`$. Put

~~~math
 \bar h=\sum_f m_f\bar h_f,\qquad
 \nu_A=\sum_f a_f\nu_f,\qquad \bar h_A=\sum_f a_f\bar h_f
     \quad\left(A=\prod_f V_f^{a_f},\quad 0\le a_f\le m_f\right).
~~~

As in that comparison we work with a common radial contraction of the folded roots, in every embedding of $\mathbb Q(\zeta)$ with labels retained. The inequalities below are understood up to errors tending to zero as the auxiliary splitting error goes to zero and then the contraction radius tends to one at each fixed input. All finite excesses converge. In particular the following bounds hold with these conventions whenever $`b-d_A`$ is large compared with $`d_A`$.

~~~math
 \begin{aligned}
       n\bar h &\ll E_U(b-d_U)+d_U,
       \\ \tfrac12\|\nu_A\|_V^2
          &\le E_A(b-d_A)+d_A\bar h_A+d_A/2,
       \\ E_A(n)&\le \tfrac12\|\nu_A\|_V^2+n\bar h_A .
 \end{aligned}                                                       \tag{7}
~~~

Splitting the shifts of $`U_i`$ by residue modulo $q$ gives $`E_{U_i}(b-d_{U_i})\le q E_{G_i}(n)`$ since $\lceil b/q\rceil\le n$. Hence for $`\omega_i=\nu_{U_i}`$,

~~~math
             n\bar h\ll qY,\qquad D\bar h\ll Y,\qquad
                         \|\omega_i\|_V^2\ll qY .                     \tag{8}
~~~

Indeed $`d_U\le qD\ll qY`$ and $`qD/n\le c_0`$. For the last inequality use $`d_{U_i}\bar h_{U_i}\le qD\bar h\ll qY`$ in (7). We do not need $\bar h$ small.

### Charging the sum of the entries

For each rotation $l$, apply the lower bound for $`E_A(n)`$ from the second line of (7) to the rotation of $G$ with exponents $f(l)$, then subtract the upper bound for the rotation of $B$ with exponents $`c_f(l)`$. Rotation preserves excesses and embeddings permute rotations. Average over $l$. The degree and mean costs are at most

~~~math
              D/2+(D+n/q)\bar h\ll Y,
~~~

since $`\sum_l f(l)\le q m_f`$ and $`\sum_l c_f(l)\le m_f`$. Thus

~~~math
 E_G(n)-E_B(n)\ge
    \frac{1}{2q}\sum_{f,g}
       (f\cdot g-c_f\cdot c_g)\langle\nu_f,\nu_g\rangle-O(Y).
~~~

Replace the displayed coefficients by $`\sum_i s_i(f)s_i(g)-\delta_f\delta_g`$. The increases satisfy

~~~math
  e_{ff}=0,\qquad
  0\le e_{fg}\le\sum_i s_i(f)s_i(g)\le w_f m_g .                      \tag{9}
~~~

For nonnegativity expand each vector in indicators of its top sets with weights the successive gaps. Sorted intersections have the largest possible size. When both $`r`$th gaps are positive and the means differ, the top $r$ sets differ, giving a loss of at least one in that intersection. This pays for $`\delta_f\delta_g-c_f\cdot c_g`$. The upper bound uses $`c_f\cdot c_g\le\delta_f\delta_g`$.

For $f\ne g$ the [folded resultant estimate (6)–(7)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#estimates-for-subproducts) gives

~~~math
 \langle\nu_f,\nu_g\rangle\le
       d_{V_f}(H_{V_g}+\bar h_g)+d_{V_g}(H_{V_f}+\bar h_f)
                      -\ln|\mathrm{Res}(V_f,V_g)| .
~~~

Here the log measures are in the current embedding. Average over embeddings before discarding the resultant term, since $`e_{fg}`$ is fixed and each nonzero resultant has nonnegative average log modulus. By symmetry and (9) the cost of replacement in the lower bound is at most

~~~math
      \frac1q\Big(\sum_f w_f d_{V_f}\Big)
                  \Big(\sum_g m_g(H_{V_g}+\bar h_g)\Big)
               =D(H_U+\bar h)\ll Y,                                  \tag{10}
~~~

using (6) and (8) in each embedding. Bounding $`w_f`$ by $`q m_f`$ before summing would lose a factor of up to $q$.

The remaining quadratic expression is

~~~math
     \frac1{2q}\left(\sum_i\|\omega_i\|_V^2
                   -\|\omega_r-\omega_{r+1}\|_V^2\right)\ge -O(Y)
~~~

by (8). This proves $`E_B(n)\ll Y`$. Now (3) and (5) give, for an absolute $`C_1>0`$,

~~~math
                 S\le nh/2+C_1(X+qDh).
~~~

Take $`c\le\min(c_0,1/(8C_1))`$. Then $X\le c S$ and $q\le c n/D$ imply $X+qDh\le2c S$, a contradiction. This proves the theorem.

## The count on one sparse progression

For a set $`J\subseteq\{0,\ldots,n-1\}`$ write $`A_J(G)`$ for the set of ordinary binary sums of the powers $T^j$ with $j\in J$ modulo $G$, and $A(G)$ for the full set. Write $kA$ for the sum of $k$ copies. Under the theorem's assumptions take $q$ in (2) and $`J=\{0,q,2q,\ldots\}\cap[0,n)`$. For **every** integer $k$ with $k+1>2\pi\exp(qh)$,

~~~math
       \boxed{\displaystyle
          \ln |k A_J(G)|\ge q\lceil n/q\rceil h\ge S-X .}            \tag{11}
~~~

Indeed a polynomial $C(T^q)$ is divisible by $G$ precisely when $C(T)$ is divisible by $`G_1`$, since all roots are nonzero and the substitution has nonzero derivative there. Thus $`k A_J(G)`$ counts the remainders of words in $\lceil n/q\rceil$ positions modulo $`G_1`$, with digits zero through $k$. By injectivity the maximum multiplicity at each nontorsion image is the entire incoming multiplicity. Therefore $`H_{G_1}=qh`$.

Here is the extension of the [fixed-unit covering bound (1)](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md) used in this argument. For every nonconstant monic integral $F$ with unit constant coefficient, allowing all multiplicities, let $`Y_m`$ count the remainders modulo $F$ of digit words of length $m$ from zero through $k$. Then

~~~math
                  k+1>2\pi e^{H_F}
                  \quad\Longrightarrow\quad Y_m\ge e^{mH_F}
                                   \quad(m\ge1).                     \tag{12}
~~~

Fix $F,k$ and $`e^{H_F}<t<(k+1)/(2\pi)`$. Put $`d=d_F`$. In the [full lattice bound (2)](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer) replace the Vandermonde estimate by $`E_F(j-d)=O_F(\ln j)`$ from width comparison (8) above, starting at a fixed sufficiently large multiple of $d$. This gives the needed strict inequality

~~~math
          (j-d)t^2\ln(t/e^{H_F})
              >\left(\max_{|z|=1}|F(z)|\right)^2 E_F(j-d)
~~~

for all sufficiently large $j$. The rest of that bound applies verbatim. Jensen on increasing leading degrees bounds each rank-$`a`$ sublattice determinant from below by $`e^{aH_F}`$. The projection argument then puts one shift of $F$ in the minimizing lattice. At consecutive equal codimensions the generator is divisible by $F$ and divides this shift, hence is $F$ up to sign by its nonzero constant coefficient. This uses only monic division and the shift inclusions.

Thus the full lattice minimizes at price $\ln t$ for every sufficiently large width $v$. The [dual covering and quotient volume estimates (4)–(5)](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#the-dual-bound-and-the-central-section-of-a-cube) apply to the integral remainder matrix with its first $d$ columns the identity. They give

~~~math
                  Y_v\ge (k+1-2\pi t)^d Z_F(v),
~~~

where $`Z_F(v)`$ is the volume of the image of the unit cube. By the [maximal minors formula](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) this volume dominates the covolume of the fitting shifts, at least $`e^{(v-d)H_F}`$. For each fixed $m$ take $v=am$ with $a$ tending to infinity and use $`Y_{am}\le Y_m^a`$. This proves (12) with no dependence on the starting width. Apply it at $`G_1`$ to get (11).

For example fix $`0<\eta<\rho`$ and take any prime between $s^{-1-\eta}$ and $2s^{-1-\eta}$. Such a prime exists by Bertrand's postulate and the interval lies in (2) for small enough $s$. Take $k=\lceil 2\pi\exp(2s^{-\eta})\rceil$. Then $`|J|\le1+Ss^\eta`$ and $\ln k=O(s^{-\eta})$. Together with the [zonotope upper bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and (1) this gives

~~~math
             S-X\le\ln |k A_J(G)|\le\ln |2k A(G)|
                   \le nh+O(E_G(n)+D\ln(2k+1))\le S+O(X).           \tag{13}
~~~

The same upper bound holds if $k$ is increased while $\ln k\ll s^{-\rho}$. The lower bound (11) is for readings modulo $G$. A set inclusion proved there passes to $P$ and to its reducing primes by projection. The lower bound on the cardinality need not pass through such a projection.

## A union of progressions without a small excess assumption

A single prime stride in (11) uses injectivity. Allowing several progressions with different powers of two as strides gives an estimate at **every** fitted polynomial, with no condition on $X/S$. This extends the [dyadic progression construction for an irreducible polynomial](a-sparse-progression-at-an-ordinary-minimum.md#choosing-the-progression-and-counting-its-sums) to products, including repeated factors.

Let $F$ be any nonconstant monic integral polynomial of degree $d$ with unit constant term. Let $V>0$ with $`H_F\le 2V`$ and let $n\ge1$. There is a set $`J\subseteq\{0,\ldots,n-1\}`$ that is a disjoint union of at most $d$ arithmetic progressions, each the intersection of a residue class modulo a power of two with the full interval. For every integer $k$ with $k+1>2\pi\exp(2V)$ we have

~~~math
 \boxed{\begin{aligned}
                 |J|&\le (n-1)H_F/V+d,
      \\ \ln |k A_{J\cap[0,v)}(F)|&\ge v H_F\qquad(0\le v\le n).
 \end{aligned}}                                                     \tag{14}
~~~

Here $`A_I(F)`$ uses binary sums modulo $F$ and $v$ is integral.

Use the two powered layers $`F_1,F_2`$ of $F$ at stride two, with the larger multiplicity first at every image. Put $`h_i=H_{F_i}`$. Then $`h_1\ge h_2\ge0`$, $`h_1+h_2=2H_F`$ and $`d_{F_1}+d_{F_2}=d`$. For arbitrary sets $`I_1,I_2`$ of nonnegative positions,

~~~math
    |k A_{(2I_1)\cup(2I_2+1)}(F)|
                  \ge |k A_{I_1}(F_1)|\,|k A_{I_2}(F_2)|.
~~~

Indeed if $C(T^2)+TB(T^2)$ is divisible by $F$, then $`F_2\mid B`$. At a pair of roots $z,-z$ of $F$ with smaller multiplicity $l$, the word and its reflection both vanish to order at least $l$ at $z$. Subtract to see that $2TB(T^2)$ does too. Thus $B$ vanishes to order at least $l$ at $z^2$, since $z\ne0$. When $B=0$, divisibility is equivalent to $`F_1\mid C`$. Choose one word for each odd remainder modulo $`F_2`$ and one for each even remainder modulo $`F_1`$. Equality of two combined readings first forces equality of the chosen odd words, then of the even words, proving the inequality. This is the two-layer version of the [residue-class filtration](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials).

Begin at $(n,F)$. In a node $(m,R)$ discard the positions if $`H_R=0`$. If $`H_R>0`$ and either $m=1$ or $`H_R\ge V`$, keep all its positions. Otherwise split it into the even and odd lists with attached polynomials the two powered layers of $R$ and lengths $\lceil m/2\rceil,\lfloor m/2\rfloor$. Both lengths are positive and strictly smaller than $m$. Each child has log measure at most $`2H_R<2V`$, so (12) gives the required bound for every prefix at each kept leaf. At a discarded leaf this bound is zero. At a split, a prefix of length $v$ restricts to the two prefixes of lengths $\lceil v/2\rceil,\lfloor v/2\rfloor$. Using $`h_i`$ now for the two child log measures,

~~~math
        \lceil v/2\rceil h_1+\lfloor v/2\rfloor h_2
                         \ge v(h_1+h_2)/2=vH_R .
~~~

The count inequality therefore propagates to the root. Each split fixes one further binary digit of the original position starting at the low end. Each kept leaf gives one progression of the stated type. There are at most $d$ such leaves because the total degree is conserved at splits and each kept leaf has positive degree.

For the number of sites give a node $(m,R)$ the budget $`(m-1)H_R/V+d_R`$. It covers the whole length $m$ at a kept leaf. At a split the parent budget minus the sum of the children is

~~~math
   \frac{H_R-\mathbf 1_{\{m\ \mathrm{odd}\}}(h_1-h_2)/2}{V}\ge0 .
~~~

This proves the size estimate in (14).

In particular take $F=G$ from (1), $V=s^{-\eta}$ with $`0<\eta\le\rho`$ and $k=\lceil 2\pi\exp(2V)\rceil$. Then for every minimum in the small rate range,

~~~math
 \boxed{\displaystyle
      |J|\ll s^\eta S,\qquad
      0\le \ln\frac{|2k A(G)|}{|k A_J(G)|}\ll X .}                   \tag{15}
~~~

Indeed $D\ll s^\rho X/\ell$ and $`nh<S`$. Use (14) at the full length and the same zonotope upper bound as in (13). The argument controls the sites needed for the term $nh$. It does not show that the remaining cost $X$ is a vanishing fraction of $S$ at every minimum.
