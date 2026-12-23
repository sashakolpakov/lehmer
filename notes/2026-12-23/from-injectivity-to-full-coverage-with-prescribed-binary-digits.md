# From injectivity to full coverage with prescribed binary digits

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$, degree $r$, log measure $`0<H\le10^{-6}`$ and $\nu$ conjugates on the unit circle, counting both members of a pair. Put

~~~math
 O=\mathbb Z[\alpha],\qquad
 Y_m=\sum_{i=0}^{m-1}\{0,\alpha^i\},\qquad
 L=r\ln(2r),\qquad V_m=e^{mH}m^\nu .
~~~

For a nonzero ideal $I$ of $O$ write $N=[O:I]$. Reduction means the map from **distinct values in the order** to $O/I$. Different words giving the same value in $O$ count once. All constants below are absolute.

## The transition for a single prime

There are absolute constants $`C_1,C_2`$. For each source one can take an integer $b\ll L/H$ with the following properties. One can prescribe arbitrary bits on any set of positions meeting each interval of length $b$ in at most $10^{-6}/H$ sites. In addition, one can require any integer total count $t$ of ones with $`|t-m/2|\le 0.001m`$. The positive conclusions at large widths hold simultaneously for every such choice.

* For **any** $I$, reduction on $`Y_m`$ is injective if $`\ln V_m\le\ln N-C_1 L`$.
* For a **prime ideal** $I$ with $`\ln N>C_1 L`$, reduction is onto when $`\ln V_m\ge\ln N+C_2 L`$. Even after the prescriptions and the count restriction, each class has at least $`V_m e^{-C_1 L}/N`$ distinct preimages in $O$, and at most $`V_m e^{C_1 L}/N`$ even without restrictions. One may take $`C_2>C_1`$.

Thus at a degree-one prime, with $x$ the image of $\alpha$ and $N=p$, every residue is an ordinary sum of powers chosen from distinct positions of $1,x,\ldots,x^{m-1}$ in the second range. The estimate includes $x$ obtained from the [two finite tests](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#a-common-algebraic-reading-from-the-two-tests) whenever the resulting $H$ is in the indicated range. For a $d^3$-bit prime and $r\le d$, the first loss of injectivity and the first full coverage both occur at widths

~~~math
                   \frac{\ln p}{H}+O\left(\frac{r\ln(2d)}{H}\right).
~~~

More generally both lie within $O(L/H)$ of the positive real solution of $uH+\nu\ln u=\ln N$ for the prime ideals above. Indeed the derivative is at least $H$. For full coverage the lower bound also uses $`|Y_m|\le V_m e^{O(L)}`$, and for the loss of injectivity the upper bound uses the multiplicity conclusion. Enlarge the constants to absorb integer rounding. For the special prime size, $\ln((\ln p)/H)\ll\ln(2d)$ by the [degree estimate](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution).

The [earlier uniform estimate](../2026-12-19/a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md) gives coverage by several translates in ideal quotients. The [fixed-source estimate](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) gives exact coverage with constants depending on the source when there is a neutral conjugate. Here we get a single binary word per target, degree-uniform errors and arbitrary local prescriptions, with no neutral-root hypothesis.

## Uniform bounds at the embeddings

Write $`R_\beta=\max(1,|\beta|)`$ for each conjugate. Every difference from $`Y_m-Y_m`$ has modulus at the corresponding embedding bounded by

~~~math
 B_\beta=R_\beta^m
    \begin{cases}
       m,&|\beta|=1,
       \\ (1-e^{-|\ln|\beta||})^{-1},&|\beta|\ne1 .
    \end{cases}
~~~

The [disjoint-pair discriminant estimate (3)–(4)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) gives $`\prod_\beta B_\beta\le V_m e^{O(L)}`$. In particular all near-neutral **nonneutral** conjugates together cost $O(L)$ in the logarithm, uniformly in $m$. A nonzero difference in $I$ has absolute norm at least $N$, by inclusion of principal ideals. This proves injectivity in the stated range.

In the real embedding space divide each coordinate by its $`B_\beta`$, using one complex coordinate per complex pair. The readings lie in the unit ball for the maximum of the real or complex moduli. Within one residue class any two distinct readings have distance at least $`(N/\prod_\beta B_\beta)^{1/r}`$. Packing disjoint balls of half this radius gives at most

~~~math
                 e^{O(L)}\max\{1,V_m/N\}                         \tag{1}
~~~

values. Taking $I=O$ gives the bound on $`|Y_m|`$.

## Integer filling at a prescribed count

We give the changes needed in the [proof with arbitrary local bit prescriptions](a-binary-grid-with-arbitrary-local-bit-prescriptions.md). There is a monic $Q=P A$ of degree $k$ with $X-1\mid A$, an integer polynomial $G$ and an integer $b$ satisfying

~~~math
 \begin{gathered}
     A\mid G,\quad P\nmid G,\quad \deg G\lt k,\quad
     kH+bH\ll L,\quad \ln\|G\|_1\ll\ln(2r),
     \\ g=G(\alpha)\ne0,\qquad [O:gO]\le e^{O(L)}.
 \end{gathered}                                                    \tag{2}
~~~

For $`m\ge C_0 L/H`$ with a sufficiently large absolute constant $`C_0`$, let $V$ be the matrix of the first $m$ powers modulo $Q$ in the power basis. Evaluation at $1$ gives an integer functional $\sigma$ in these coordinates with $`\sigma Vz=\sum_i z_i`$. There is an integer vector $`y_Q`$ with $`\sigma y_Q=t`$ such that every integral point of

~~~math
        y_Q+V[-0.01,0.01]^m\quad\text{with }\sigma\text{-value }t       \tag{3}
~~~

has a binary preimage with any allowed prescriptions. The center works before choosing the prescribed sites and values.

To see this, start the [minimization (2)–(3)](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#choosing-the-polynomial-for-rounding) with $`P_0=P(X)(X-1)`$, still of log measure $H$, and take $\lambda=2H$. The shift excess of $`P_0`$ at widths from $M$ to $2M+1$, $M=\lceil C r\ln(2r)/H\rceil$, is $O((1+\ln C)L)$ by the same Vandermonde bound since $`P_0`$ is squarefree. The [equal-codimension argument](../2026-12-21/the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) only uses the nonzero endpoints and divisibility. It gives $Q$ divisible by $`P_0`$ and the two stability inequalities there at $`M\le j<2M`$, with $b=2j+1$. For $v=j-k$ the comparison now reads

~~~math
        E_Q(v)+v\ln M(A)+H(k-r-1)\ll(1+\ln C)L ,
~~~

where $E$ denotes log shift volume above the linear measure term and $M(A)$ denotes Mahler measure. Thus $P\nmid A$ since $`\ln M(A)<H`$ on taking $C$ large. We also have $k\ll L$. Indeed the first $k$ shifts of $Q$ have two triangular blocks with determinant of magnitude one, so the Gram determinant is at least $2^k$ by the determinant inequality for sums of positive definite matrices. Thus $`E_Q(v)\ge E_Q(k)\ge k((\ln 2)/2-\ln M(Q))`$, and $`\ln M(Q)\le 2H`$. This absorbs the additive $k/2$ in the [potential bound (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials).

In the [short multiplier argument (7)](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) use $Q/P=A$, including the factor $X-1$, and the original $`E_P(v)\ll L`$. We have $v$ larger than any required fixed multiple of $k$. This gives $`E_A(r)\ll L`$ and Minkowski on the first $r$ shifts gives $G$ in (2). The last bound in (2) follows from $`|N_{\mathbb Q(\alpha)/\mathbb Q}(g)|\le e^{kH}\|G\|_1^r`$.

The [deletion and covering estimates (4)–(5)](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#deleting-the-prescribed-sites) use these stability inequalities, and require $b/m$ sufficiently small. This holds by increasing $`C_0`$. In particular on every block of length $b$ the columns retained after deleting prescribed sites generate $\mathbb Z^k$, and the shortened relation lattice on the full word has ambient sup norm covering radius at most $1.47$ in its span.

To choose a center of the desired count put $W=(\ker V)^\perp$, let $\Pi$ project orthogonally onto $W$ and write $\mathbf1$ for the all-ones vector. Since $\mathbf1\in W$, the projected lattice $\Lambda=\Pi(\mathbb Z^m\cap\mathbf1^\perp)$ spans $W\cap\mathbf1^\perp$. It is discrete since $\Pi$ is rational. Its dual there consists of vectors whose pairwise coordinate differences are integers. Each $`\|\Pi e_i\|\le2\sqrt H`$ by the column leverage bound in the linked proof. For a rank-$`s`$ sublattice $U$ of this dual, a basis paired against $s$ suitably chosen differences $`e_i-e_j`$ has nonzero integral determinant since all such differences span $\mathbf1^\perp$. Orthonormalizing the basis and applying Hadamard gives $`1\le\det U\,(4\sqrt H)^s`$. The [central section estimate](the-doubling-cost-at-all-later-widths-and-alphabets.md#filling-the-inner-digit-box-for-five-or-more-copies) now gives covering radius at most $`4\pi\sqrt H<0.013`$ in the ambient sup norm for $\Lambda$.

Starting with any integral vector of sum $t$, correct its projection by $\Lambda$ to within $0.013$ of $(t/m)\mathbf1$. Its corrected integral representative maps by $V$ to $`y_Q`$. Since $V\Pi=V$, every point of (3) has a real preimage within $0.013+0.001+0.01=0.024$ of $\mathbf1/2$ in sup norm. The [block correction for prescribed digits](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#keeping-one-center-for-every-prescription) adds at most $2\cdot10^{-5}$ on each free site and preserves the image. The remaining integral target has an integral preimage on the free sites by generation. The covering radius $1.47$ therefore gives integral digits at distance strictly less than $1.5$ from $1/2$, hence bits. Their total count is forced by $\sigma$. This proves (3).

## A short element of an ideal gives representatives of every class

Put

~~~math
      J=I+gO,\qquad B=[O:J],\qquad
      I'=\{a\in O:ga\in I\},\qquad D=[O:I']=N/B .
~~~

Indeed multiplication by $g$ maps $O$ onto $J/I$ modulo $I$, with kernel $I'$. We claim that when

~~~math
                    \ln V_m\ge \ln D+C_2 L ,                        \tag{4}
~~~

one translate of $J/I$ is attained, with at least $`V_m e^{-C_1 L}/D`$ distinct native preimages per class in this translate, even at the given count and with arbitrary allowed prescriptions.

Take $`C_2`$ sufficiently large that (4) implies $`m\ge C_0L/H`$ and $n=m-k-r\ge m/2$. This is possible since $\ln(L/H)\ll\ln(2r)$ by the degree bound. Let $`V_{P,n}`$ be the first $n$ powers modulo $P$ in the power basis of $O$ and put

~~~math
       Z=V_{P,n}[-1/2,1/2]^n,\qquad
       \delta=\frac{0.002}{r\|G\|_1}.
~~~

Measure volume with $O$ of covolume one. Adding a half-open unit cube to each member of $`Y_n`$ gives disjoint cubes inside $`V_{P,n}[0,2]^n`$ since the first $r$ columns are the coordinate vectors. By the [uniform count (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums),

~~~math
   \mathop{\mathrm{vol}}(\delta Z)
       \ge(\delta/2)^r |Y_n|
       \ge V_m e^{-O(L)} .
~~~

Here $(m-n)H\ll L$ and $\nu\ln(m/n)\le r\ln 2$. Averaging the number of $I'$-points in a translate of $\delta Z$ over a fundamental cell of $I'$ gives $\mathop{\mathrm{vol}}(\delta Z)/D$. Subtract one point from all points in a translate attaining at least this average. We obtain a set $U\subset I'\cap 2\delta Z$ containing zero, of size at least $`V_m e^{-C_1 L}/D>1`$, on choosing $`C_1`$ and then $`C_2`$ large enough.

Take any nonzero $u\in U$. The vectors $u,\alpha u,\ldots,\alpha^{r-1}u$ are independent in $O\otimes\mathbb R$ since multiplication by $u$ is invertible there. All lie in $I'$. By rounding in this basis, every class of $O/I'$ has a representative $a\in O$ that is a linear combination of these vectors with real coefficients of magnitude at most $1/2$. Every element of $U$ has a real polynomial representative of degree $`<n`$ with coefficients bounded by $\delta$. Thus each $a+u'$, $u'\in U$, has such a representative of degree $`<n+r`$ with coefficients bounded by $(r/2+1)\delta$.

Multiply this representative by $G$. The polynomial fits in $m$ sites and all coefficients have magnitude at most $`(r/2+1)\delta\|G\|_1<0.01`$. Its remainder modulo $Q$ is integral. Indeed the real representative differs from an integral representative by a real multiple of $P$, and $A\mid G$. The remainder has $\sigma$-value zero since $X-1\mid G$. Adding $`y_Q`$ therefore gives a point in (3). In $O$ these outputs are

~~~math
                        y_Q(\alpha)+g(a+u'),\qquad u'\in U ,
~~~

where $`y_Q`$ is read as a polynomial in the power basis. They are distinct for distinct $u'$ and stay in one class modulo $I$. Varying $a$ gives the whole translate $`y_Q(\alpha)+J/I`$. This proves the claim. For $I$ prime with $`\ln N>C_1 L`$, (2) implies $g\notin I$, so $J=O$. Together with (1) this proves the prime transition.

## What remains for composite ideals

For any $I$ the only quotient left by (4) is $O/J$ of size $B\le e^{O(L)}$, independent of the large part of $N$. If $I+gO=O$, the full conclusions for large primes hold unchanged. In general let $m$ satisfy (4). With

~~~math
       h=b(B-1)
~~~

every class in $O/I$ is attained at width $m+h$ with arbitrary allowed prescriptions and unrestricted count. Indeed each of the $B-1$ initial blocks of length $b$ has a translate of a generating set together with the translated zero in its readings modulo $J$. This follows from the generation assertion after deletion. Adding such a block to a nonempty proper subset strictly increases its size, since equality would force invariance under all generators. The prefix therefore covers $O/J$. The last $m$ sites cover a translate of $J/I$ by (4), unchanged as a subgroup under multiplication by the unit $\alpha^h$. The sum is all of $O/I$.

At fixed count $T$ the possible residues necessarily lie in

~~~math
       T+J_0/I,\qquad J_0=I+(\alpha-1)O ,
~~~

since $\alpha^i-1\in(\alpha-1)O$. Put $`h=b([J_0:J]-1)`$ instead, using $`J\subseteq J_0`$ by (2). At width $m+h$ every member of that coset occurs if $`|T-(m+h)/2|\le0.0005(m+h)`$, still with arbitrary allowed prescriptions. To prove this put $\theta=T/(m+h)$ and give each successive block of length $b$ the difference of the floors of $\theta$ times its two endpoints, using half-open intervals. The remaining count on the last $m$ sites differs from $\theta m$ by less than one, hence is allowed in (3). Each prefix block has at least one free zero and one free one available at its assigned count, since $10^{-6}/H$ is a small fraction of $b$. Differences of readings at that count include every pairwise difference of free columns by a swap. The free columns generate $\mathbb Z^k$ and have $\sigma$-value one, so their differences generate $\ker\sigma$ on this lattice. Its image in $O$ is $(\alpha-1)O$, by evaluation at $1$ and divisibility by $X-1$. Thus, after a translation, each block generates $`J_0/J`$ and contains zero. The same growth argument covers the entire compatible coset modulo $J$. The last $m$ sites complete it modulo $I$.

These extra widths are sufficient bounds. No degree-uniform $O(L/H)$ bound for the extra prefix over all composite ideals is proved here. Even for ordinary sums, reduction modulo $I+(\alpha-1)O$ records only the number of ones, so full coverage requires at least $[O:I+(\alpha-1)O]-1$ positions. The transition proved here still depends on $H$ and does not give a uniform positive lower bound for it.
