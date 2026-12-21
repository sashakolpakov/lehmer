# A two-variable polynomial from a large Fourier coefficient

## An exponential range of denominators

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H\to0$. Write

~~~math
      L=\ln(1/H),\qquad E=H^{-1/3}L,\qquad
      c_* = 12^{-1/3},\qquad e(t)=\exp(2\pi\mathrm i t).
~~~

Take $F=[0,n)\cap\mathbb Z$ with $d\ln(6n)=o(nH)$. For a set $I$ of integer positions let $K(I)$ be the [lattice cost at the unit](residue-distribution-inside-a-large-collision-coefficient.md#near-equality-forces-balanced-counts) at threshold $\sqrt H$, and set $R(I)=K(I)-H|I|$. Consider any $U\subseteq F$ with $R(U)=o(nH)$. This includes sets for which the negative log binary collision probability is $H|U|+o(nH)$.

**Theorem.** For each fixed $`0<c<c_*`$,

~~~math
       \boxed{\displaystyle
         \max_{\substack{2\le q\le\exp(cE)\\ (h,q)=1,\ \deg(\alpha^q)=d}}
          \frac1n\left|\sum_{i\in U} e(hi/q)\right|=o(1).}           \tag{1}
~~~

The maximum is zero if no modulus meets the degree condition. We prove a restriction even when $q$ is arbitrarily large. Suppose $q\ge2$, $(h,q)=1$, $\deg(\alpha^q)=d$ and the normalized Fourier magnitude stays bounded below by a positive constant. Write $r$ for the inverse of $h$ modulo $q$, $1\le r<q$. There is a primitive irreducible polynomial $G(T,X)\in\mathbb Z[T,X]$ with

~~~math
 \boxed{\begin{aligned}
          G(\alpha^q,\alpha^r)&=0,\qquad
           m(G)=(1+o(1))H,
          \\ k=\deg_XG&=o(qH/L),\qquad
                     \ln k\ge(c_*-o(1)) E .
       \end{aligned}}                                                \tag{2}
~~~

Here $m$ denotes logarithmic Mahler measure in all variables. For every positive $r'$ coprime to $q$ we have $m(G(Z^q,Z^{r'}))\le(1+o(1))H$. At $r'=r$ the minimal polynomial of $\alpha$ divides the specialization and its cofactor has log measure $o(H)$. The width of $G(Z^q,Z^r)$, meaning its largest minus its smallest occupied exponent, is less than $n$.

If $\alpha$ retains degree under **every** positive power, the support of $G$ is genuinely two-dimensional unless $`\|h/q\|_{\mathbb R/\mathbb Z}=o(H/L)`$. Thus a large Fourier coefficient even at a real frequency a fixed multiple of $H/L$ or more from zero gives such a two-dimensional polynomial, by rational approximation to within $o(1/n)$. We do not exclude these polynomials at unbounded degrees in both variables.

## From one frequency to a short arc

We use nonnegativity, translation invariance and submodularity of $R$ on the integer line, and $R(J)=o(nH)$ uniformly for intervals $J$ of length at most $n$, as in the [residue distribution argument](residue-distribution-inside-a-large-collision-coefficient.md#near-equality-forces-balanced-counts). Put $U_s=(U+s)\cap F$ for $-n\le s\le n$. Thus $R(U_s)\le R(U)+R(F)$.

Let $\rho=|U|/n$ and $\sigma=n^{-1}|\sum_{i\in U}e(hi/q)|$. For any phase $\psi$ we can choose $\phi$ so that on $F$

~~~math
  f(i)=\frac1n\sum_{s=-n}^n
      (1+\cos(2\pi hs/q+\phi))\mathbf1_{U_s}(i)
                 =\rho+\sigma\cos(2\pi hi/q+\psi).
~~~

Indeed each $j\in U$ contributes exactly once, at $s=i-j$. Submodularity gives

~~~math
    \int_0^\infty R(\{i\in F:f(i)>u\})\,du
                       \le 6(R(U)+R(F)).                            \tag{3}
~~~

To see this, order the sites by decreasing $f$, and let $z_i$ be the increment of $R$ along the resulting prefixes at site $i$. For any set $A$, the sum of its $z_i$ is at most $R(A)$, by adding its sites in the same order and using diminishing increments. The integral equals $\sum_i z_i f(i)$ by telescoping. Apply the set inequality to each translate with its nonnegative weight.

Take $\delta>0$ tending to zero sufficiently slowly that $(R(U)+R(F))/(nH)=o(\delta^3)$. Choose the phase $\psi$ so that at least $\delta n$ sites have angles within $\pi\delta$ of zero modulo $2\pi$, by averaging over phases. Test levels from $\rho+\sigma\cos(2\pi\delta)$ to $\rho+\sigma\cos(\pi\delta)$. This interval has length $\gg\delta^2$ since $\sigma$ is bounded below. By (3) some interior level gives a set $I$ with

~~~math
           |I|\ge\delta n,\qquad R(I)=o(H|I|).
~~~

All its occupied residues belong to a single interval of at most $2\delta q+1$ consecutive residues in the order with step $r$.

## A recurrence on the rows

Choose $v=(1+o(1))H>H$ with $K(I)<v|I|$ and $v<\sqrt H$. The largest-rank minimizing lattice at threshold $v$ on $I$ is nonzero. Indeed the objective at this smaller threshold can only decrease. Restrict to its active positions, those used by some vector. It still minimizes with greatest rank there by padding with zeros.

After translating positions, the rows containing these sites have residues $ar\bmod q$, $0\le a<m_0$, with both endpoints used and $m_0\le2\delta q+1$. A single row is impossible, since all its relations are relations at $\alpha^q$, whose log measure is $qH>v$. The echelon bound would give log covolume at least $qH$ times rank, whereas the minimizer costs at most $v$ per rank. Thus $m_0\ge2$, $q\to\infty$ and $m_0=o(q)$.

For integers $2m_0\le m\le3m_0$ form the rectangles

~~~math
                ar+qj,\qquad 0\le a\lt m,\quad 0\le j\lt J.
~~~

Their positions are distinct. Use the largest-rank minimizing lattice $M_{m,J}$ at threshold $v$. At fixed input let $J\to\infty$ first. By [nesting under isometric inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), it contains all fitting translates of the original active lattice. All but $O(1)$ positions are active. Indeed translating the two endpoint rows by $ar$ for $0\le a\le m-m_0$ covers every row, and shifting by multiples of $q$ covers all but boundedly many times. Here the constants may depend on the fixed input.

Use $T$ for time and $X$ for the row index, representing a vector by its polynomial in $T^jX^a$. The spaces spanned over $\mathbb Q(T)$ for each $m$ stabilize as $J$ grows, by nesting. Call the limiting space $W_m\subseteq\mathbb Q(T)[X]_{<m}$, with codimension $k_m$. As in the [row rank estimate (3)](the-cost-of-missing-residue-classes-at-a-large-stride.md#a-lattice-using-nearly-all-residue-classes),

~~~math
     \mathop{\mathrm{rank}} M_{m,J}=(m-k_m)J-O(1),\qquad
                  k_m\ln(1/(2v))\le2mv.                             \tag{4}
~~~

For the rank, take the fitting time shifts of a fixed polynomial basis chosen from the lattices, and for the upper bound project to $m-k_m$ independent rows. The inequality follows by applying the [active coordinate bound (2)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) and $\ln\det M_{m,J}\le vmJ$, then dividing by $J$.

We have $W_m+XW_m\subseteq W_{m+1}$ by the two row shifts. As $W_m$ is nonzero, multiplication by $X$ increases the largest occurring degree, so $k_m$ is nonincreasing. By (4), $k_{2m_0}=o(m_0)$. Somewhere before $3m_0$ the codimensions agree, at $m,m+1$ say. Then $\dim(W_m+XW_m)=\dim W_m+1$.

For any nonzero polynomial space $W$ of dimension $b$ with this property, $W=G_0\mathbb Q(T)[X]_{<b}$ for some $G_0$. For $b>1$ the space $`Y=\{f\in W:Xf\in W\}`$ has dimension $b-1$ and $Y+XY=W$, so induction from dimension one proves the claim. In our case $b=m-k_m$. Clear denominators and remove the content in $T$ to choose $G_0\in\mathbb Z[T,X]$ primitive over $\mathbb Z[T]$. It has $X$-degree $k_m$ by activity at the last row.

## The polynomial through the required point

Every element of $M_{m,J}$ is an integral multiple of $G_0$ by Gauss's lemma. The cofactors form a lattice $N_J$ in the $bJ$ coordinates of row degrees below $b$ and time degrees below $J$. Its rank is $bJ-O(1)$. We claim

~~~math
                  \ln\det M_{m,J}\ge\ln\det N_J-O(1).                \tag{5}
~~~

On the full $bJ$ input coordinates use an output box large enough to hold all products, padding the restricted images by zeros. This preserves their volume. Multiplication by $G_0$ is integral and injective, so the product of its singular values is at least one by the minor formula. Each singular value is at most the sum of the absolute coefficients of $G_0$. Restricting to a subspace of codimension $O(1)$ thus costs at most a bounded factor in the lower volume bound, proving (5).

Suppose $G_0(\alpha^q,\alpha^r)\ne0$. Every cofactor must vanish at that point. Project $N_J$ onto all rows except row zero. The kernel has rank at least $J-O(1)$, and consists of scalar relations at $\alpha^q$. Its log covolume is at least $qH(J-O(1))$ by echelon reduction. The image is integral and projection contracts the orthogonal quotient, so the same lower bound holds for $\ln\det N_J$. This contradicts (5) since $mv<qH$ and $\ln\det M_{m,J}\le mvJ$. Hence $G_0$ vanishes at the required point.

Also $m(G_0)\le v$, where $m(\cdot)$ now denotes log measure. Indeed choose a lattice basis of the cofactors in echelon order for lexicographic leading monomials, smallest leader first. In orthogonalizing the products by $G_0$, each residual is $G_0$ times a real polynomial with unchanged nonzero integer leading coefficient. Its cofactor has nonnegative log measure by successive applications of Jensen. Parseval and Jensen bound each residual length below by $\exp m(G_0)$. Compare with $\ln\det M_{m,J}\le v\mathop{\mathrm{rank}}M_{m,J}$. This is the [two-variable shift volume argument](../2026-12-18/a-short-arc-exclusion-for-the-occupied-coefficient-positions.md#a-shift-lattice-supported-in-a-strip).

Take an irreducible integral factor $G$ vanishing at the point. Then $m(G)\le v$, since all integral factors have nonnegative log measure, and $1\le k\le k_m=o(qH/L)$ by primitivity in $X$ and (4). For any positive $r'$ coprime to $q$, the specialization $G(Z^q,Z^{r'})$ is nonzero, since distinct rows use distinct residue classes. We have

~~~math
               m(G(Z^q,Z^{r'}))\le m(G)+(k/q)\ln2 .                 \tag{6}
~~~

Indeed for fixed $T$ on the circle, as $Z$ runs over the preimages $Z^q=T$, the values $Z^{r'}$ run over the roots of $X^q=T^{r'}$. In the average log each linear factor $X-z$ contributes $q^{-1}\ln|z^q-T^{r'}|\le\ln^+|z|+q^{-1}\ln2$. Integrate in $T$ to obtain (6).

At $r'=r$ the specialization is divisible by the minimal polynomial of $\alpha$. Its log measure is therefore at least $H$, giving $m(G)\sim H$ and the asserted cofactor estimate. Also, a translate of a nonzero vector of the original active minimizer belongs to $M_{m,J}$ for large $J$. Its two-variable polynomial is divisible by $G$ and specializes to a nonzero vector of width below $n$. Widths add under multiplication, giving the claimed width bound.

If the support of $G$ is collinear, up to a monomial $G$ is an integral polynomial in $T^uX^w$ with $1\le |w|\le k$. The integer $j=qu+rw$ is nonzero since $|w|<q$. Its univariate polynomial vanishes at $\alpha^j$, so under preservation of every power degree its log measure is at least $|j|H$. This log measure equals $m(G)$ by Haar invariance. Hence $|j|=1$, giving $w\equiv\pm h\bmod q$, as claimed.

## A degree bound in just one variable

Here is the remaining ingredient of (2). For a primitive irreducible integer polynomial $G(T,X)$ of positive $X$-degree $k$, with $G(T,0)\ne0$, write $g=m(G)>0$. We show that, as $g\to0$,

~~~math
     k\to\infty,\qquad
       g\ge(9/4-o(1))\left(\frac{\ln\ln k}{\ln k}\right)^3 .         \tag{7}
~~~

There is no restriction on the degree in $T$. We use a version of the [weighted powered discriminant argument](a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). Both variables must be powered to obtain the congruence.

### Simultaneously powering the two variables

For a positive integer $j$ put

~~~math
     G(T,X)=a(T)\prod_{i=1}^k(X-z_i),\qquad
     R_j(T,X)=a(T)^j\prod_{i=1}^k(X-z_i^j),
~~~

using roots in an algebraic closure of $\mathbb Q(T)$. Up to sign, $R_j(T,X^j)$ equals the product of $G(T,\xi X)$ over $\xi^j=1$. Thus $R_j$ is integral and primitive over $\mathbb Z[T]$. For integrality use Galois invariance and integrality of the coefficients of the product. For content, reduction modulo a prime ideal over any rational prime leaves every rotated factor nonzero. A common nonconstant factor in $T$ would give a complex value of $T$ at which the polynomial in $X$ vanishes identically, which the product formula excludes. Also $m(R_j)=jg$ by circle averaging. At a prime $p$ the rotations reduce to the identity modulo a prime over $p$. The sign is positive for odd $p$ and immaterial at $2$, so Frobenius gives

~~~math
                     R_p(T,X)\equiv G(T^p,X)\pmod p.                 \tag{8}
~~~

Define $D_j$ by

~~~math
              D_j(T^j,X)=\prod_{\zeta^j=1}R_j(\zeta T,X).
~~~

The same rotation and content arguments give an integral polynomial primitive over $\mathbb Z[T]$, of $X$-degree $jk$ and log measure $j^2 g$. It is a power up to sign of one primitive irreducible polynomial. In fact, for each irreducible factor $D$ the pullback $D(T^j,X^j)$ shares a positive-$`X`$-degree factor over $\mathbb C(T)$ with a rotation $G(\zeta T,\xi X)$. Undo the rotation. The resultant in $X$ with $G$ then vanishes, so $G$ divides that pullback over $\mathbb Q(T)$. Two distinct irreducible factors would consequently have a common root after substitution, impossible by Bézout over $\mathbb Q(T)$.

The log measure divided by $X$-degree of this unique irreducible factor is $jg/k$. Thus the $D_j$ for distinct $j$ are coprime over $\mathbb Q(T)$, since $g>0$. If $N$ is any common multiple of a finite list of indices, the polynomials

~~~math
                 F_j(T,X)=R_j(T^{N/j},X)
~~~

are pairwise coprime over $\mathbb Q(T)$ as well. Indeed $F_j$ divides $D_j(T^N,X)$, and substitution in $T$ alone preserves a Bézout identity. We have $m(F_j)=jg$ and $F_p\equiv F_1\pmod p$ when $p\mid N$ is prime.

### Repeated roots and the exceptional primes

With $z=z_1$ put $K=\mathbb Q(T,z)$ and $b_p=[K:\mathbb Q(T,z^p)]$. The polynomial $R_p$ is the $`b_p`$th power up to sign of the primitive polynomial for $z^p$, by transitivity on the conjugates and primitivity. If $b_p=p$ this replaces $G$ by a primitive irreducible polynomial of degree $k/p$ in $X$ with the same positive log measure $g$. Repeat until no such prime remains. In the following calculation $k$ denotes the reduced degree. A lower bound on it is a lower bound on the original degree.

If $1<b_p<p$, the norm of $z$ down to $\mathbb Q(T,z^p)$ has the form $z^{b_p}\xi$ with $\xi^p=1$. Combining with $z^p$ by Bézout on the exponents yields $z\xi'$ in the smaller field with $(\xi')^p=1$. Necessarily $\xi'\ne1$, so $K$ contains a primitive $`p`$th root of unity. For any finite collection of these primes the product of $p-1$ divides $k$, by the degree of the cyclotomic field after adjoining the indeterminate $T$. There are $O(\ln(2k))$ such primes. Outside them $F_p$ has $k$ distinct roots.

### The determinant bound

Choose finitely many nonexceptional primes and $N$ their product. Use integer multiplicities $m_1,m_p>0$ at the roots of $F_1,F_p$ respectively, and write

~~~math
      W=\sum_j m_j,\qquad Y=\sum_j j m_j,\qquad S=\sum_j m_j^2 .
~~~

The nonzero polynomial

~~~math
   \Delta(T)=\prod_j\mathop{\mathrm{disc}}_X(F_j)^{m_j^2}
             \prod_{i\lt j}\mathop{\mathrm{Res}}_X(F_i,F_j)^{2m_i m_j}
~~~

has integer coefficients. For each selected prime, subtracting the corresponding rows of the two blocks of the Sylvester matrix gives $p^k\mid\mathop{\mathrm{Res}}_X(F_1,F_p)$ by (8). Hence $m(\Delta)\ge2k m_1\sum_p m_p\ln p$.

For the upper bound fix a generic $T$ of modulus one. In the confluent Vandermonde product remove $\max(|z|,|z'|)$ from each root difference. The remaining product has modulus bounded by its maximum for unit-modulus roots. Indeed order roots by radius, factor the larger root out of each difference and use the maximum principle on the successive ratios. On the unit circle the normalized Taylor row of order $b$ on monomials of degrees $0,\ldots,kW-1$ has norm at most $(kW)^{b+1/2}$. Hadamard gives $(kW)^{kS}$ for the squared determinant, since the orders at each root of $F_j$ run from $0$ to $m_j-1$. The determinant product formula follows by coalescing ordinary Vandermonde nodes after dividing by the differences within each cluster. A root of $F_j$ accounts for radial factors of exponent at most $2m_j(kW-m_j)$, which is also the exponent of its polynomial's leading coefficient in $\Delta$. Therefore

~~~math
     |\Delta(T)|\le(kW)^{kS}
           \prod_j M_X(F_j(T,X))^{2m_j(kW-m_j)} ,
~~~

where $M_X$ is ordinary multiplicative Mahler measure in $X$. Integrate the logs, use $m(F_j)=jg>0$ and divide by $k$ to obtain

~~~math
              2m_1\sum_p m_p\ln p
                          \le S\ln(kW)+2gWY.                         \tag{9}
~~~

For bounded $k$ choose a sufficiently large fixed prime $p>k+1$ and $m_1=m_p=1$. The prime is nonexceptional and (9) bounds $g$ below. Thus $k\to\infty$ as $g\to0$.

Put $s=\ln k/\ln\ln k$, $A=4/3$ and $y=A s^2\ln\ln k$. Use weight $2s/3$ at $1$ and weights $1-p/y$ at nonexceptional primes below $y$. To apply (9) multiply by $\lceil s^3\rceil$, round down to integers, omit zero weights and divide the inequality by the square of the common multiplier. The logarithm in (9) still uses the enlarged integer $W$, so it equals $(1+o(1))\ln k$. The rounding errors are negligible in the sums below. For the weights before scaling, partial summation and the prime number theorem give

~~~math
  \begin{aligned}
       W&\sim (A/4)s^2, & Y&\sim(A^2/12)s^4\ln\ln k,
       \\ S&\sim (4/9+A/6)s^2,&
       \sum_p m_p\ln p&\sim (A/2)s^2\ln\ln k .
  \end{aligned}
~~~

Here $\ln y\sim2\ln\ln k$. Deleting $O(\ln k)=o(s^2)$ primes does not affect any leading term, since the weights are at most one on the primes and their indices at most $y$. Substitution into (9) yields $g s^3\ge9/4-o(1)$. This proves (7), also for the original degree by eventual monotonicity.

With $g\sim H$, (7) first gives $\ln\ln k\ge(1/3-o(1))L$ and then $`\ln k\ge(c_*-o(1))E`$. This finishes (2) and (1).

## A saving in the collision coefficient

In the [weighted coefficient theorem (1)](residue-distribution-inside-a-large-collision-coefficient.md#a-strict-exponential-saving-for-biased-sets) keep the hypotheses on the width, unit, pattern size and weights. Replace the residue discrepancy test there by

~~~math
        \frac1n\left|\sum_{i\in T(U)}e(hi/q)\right|\ge\epsilon,
        \qquad (h,q)=1,\quad 2\le q\le\exp(cE),\quad
                  \deg(\alpha^q)=d ,
~~~

for any fixed $`0<c<c_*`$ independent of the exponent used in that coefficient. A fixed exponential saving still holds. This tests one character at a time over a larger range of moduli. It does not assert small total variation across all classes in that range.

Indeed any covering set $V$ carrying the full exponent has $R(V)=o(nH)$ as in that proof. The same holds for $T(V)$ by intersections and translations on the integer line. Thus (1) applies uniformly to $T(V)$. For a uniform fixed-size subset of $V$ the expected pattern sum equals the sum on $T(V)$ times the probability of retaining its distinct sites. Its real and imaginary parts have bounded differences on exchanging one sampled position, so a discrepancy of fixed positive size after normalization costs an exponential fraction. The number of tests is $\exp(o(n))$, since $E=o(n)$ by $nH/\ln n\to\infty$ and $L\le\ln n$. Summing this fraction in the [weight bound (6)](residue-distribution-inside-a-large-collision-coefficient.md#transferring-the-estimate-to-a-weighted-random-set) proves the saving.
