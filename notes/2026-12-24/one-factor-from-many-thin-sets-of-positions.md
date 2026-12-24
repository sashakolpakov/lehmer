# One factor from many thin sets of positions

## A restriction on every frequency

Suppose uniform exponential growth fails. Use the [retained dyadic widths and minimizing inputs](fourier-bias-and-entropy-on-arcs-of-positions.md#bounds-at-the-prime-minima). Thus $n=2^j$, $p$ is an $n$-bit prime, and the pair $(p,x)$ minimizes the log ordinary binary count $`S_n`$ under the condition that $x$ have multiplicative order at least $n$. Write $`S_v`$ for the log count on the first $v$ positions at $x$. For the fitted unit $\alpha$ let

~~~math
       H=\ln M(\alpha),\quad d=\deg\alpha,\quad X=S_n-nH,\quad
       \varepsilon=\frac{X}{nH}+\exp(-c_0/H)
~~~

with $`c_0>0`$ sufficiently small as in that estimate. We have $`H\sim S_n/n\to0`$, $\varepsilon\ll H^{33/100}$ and $X\gg d$. Binary partitions agree at $x$ and $\alpha$ through width $2n$.

For $A\subseteq [0,n)\cap\mathbb Z$ write $h(A)$ for the Shannon entropy in nats of the sum of the powers on a uniform random subset of $A$. Suppose that

~~~math
       h(A)\le S_{|A|},\qquad
       a=\frac1n\left|\sum_{i\in A}\exp(2\pi\mathrm i ki/n)\right|,
       \qquad k\not\equiv0\bmod n,\qquad \varepsilon=o(a).
~~~

Set $R=nH\varepsilon/a$ and write $`\|u\|_n`$ for the distance of $u$ to $n\mathbb Z$. On every such sequence, at least one of the following holds at each sufficiently large input, with absolute constants.

* The frequency satisfies $`\|k\|_n\ll R/d`$.
* Put $`\ell(k)=\min_{(r,s)\ne(0,0),\ s\equiv kr\bmod n}\max(|r|,|s|)`$, with integral $r,s$. Then for an absolute $c>0$,

~~~math
          \boxed{\displaystyle
            R\,\ell(k)\gg n\exp\big(cH^{-1/3}\ln(1/H)\big),\qquad
            R\gg\sqrt n\exp\big(cH^{-1/3}\ln(1/H)\big).}             \tag{1}
~~~

In particular, in the range $`X\ge nH\exp(-c_0/H)`$ and for bias bounded below, the first alternative gives $`\|k\|_n\ll\ln n`$ by the [estimate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) $X\ll d\ln n$. The second requires $X$ at least a square root of the width times the exponential factor in (1), up to a constant depending on the bias.

More generally, outside the first alternative every positive integer $l$ must satisfy

~~~math
             \max(l,\|lk\|_n)\gg
                     \frac{a}{H\varepsilon}\exp\big(cH^{-1/3}\ln(1/H)\big).
~~~

Indeed $(l,s)$ with $s$ a least absolute residue of $lk$ is one of the vectors tested in (1). This rules out short multiples close to zero without assuming that the frequency itself is small.

The proof supplies an irreducible integral Laurent polynomial $F(T,Z)$ whose log Mahler measure over both variables satisfies

~~~math
        \boxed{\displaystyle F(\alpha^n,\alpha^g)=0,\qquad
                        m(F)\le(1+o(1))H.}                          \tag{2}
~~~

Here $g$ is an inverse modulo $n$ of the odd integer $k'$ among $k,k+1$. Map the support of $F$ into the integer plane by

~~~math
             T^u Z^v\ \longmapsto\ (i,v)=(nu+gv,v).
~~~

The image lies in the lattice $v\equiv k'i\bmod n$. **Both coordinate widths are $O(R)$**. If the first alternative fails, this support is noncollinear. The same factor divides the lifted relations below for every subset of one long arc of positions at once.

## Passing to an odd frequency

Write $`\lambda=H(1-\exp(-c_0/H))`$, $`E(U)=h(U)-\lambda|U|`$ and $B=2h([0,n))-h([0,2n))$. By the [arc inequality (1) and excess bounds (6)](fourier-bias-and-entropy-on-arcs-of-positions.md#from-one-coefficient-to-every-arc), $E$ is submodular and nonnegative through width $n$, and

~~~math
       E(A)+B\ll nH\varepsilon,\qquad E([0,w))\ll nH\varepsilon
                                            \quad(0\le w\le n).
~~~

For even $k$ there is a prefix $A'=A\cap[0,w)$ with normalized Fourier amplitude at $k'=k+1$ at least $a/(1+2\pi)$. Indeed sum by parts against $\exp(-2\pi\mathrm i i/n)$, whose successive absolute differences sum to at most $2\pi$. Also $E(A')\le E(A)+E([0,w))$. For odd $k$ use $A'=A$. Thus for every interval $J$ of residues modulo $n$ and every ordinary interval $I\subseteq[0,n)$,

~~~math
        U_J=\{i\in[0,n):k'i\bmod n\in J\},\qquad
        h(U_J\cap I)\le H|U_J\cap I|+O(R).                          \tag{3}
~~~

Indeed apply the arc inequality at $k'$ to $A'$ and use nonnegative submodularity for the intersection, with translation invariance for the ordinary interval. Only integral positions are used.

## Lifting a single lattice of relations

Take $m=n/4096$, an integer eventually, $`J_0=[0,m)`$ and $`U=U_{J_0}`$. Since $k'$ is odd, each $`v\in J_0`$ corresponds to exactly one position $`i_v`$ in $U$. Take $`1\le g<n`$ inverse to $k'$ and put $`u_v=(i_v-gv)/n`$. A row $z$ on these sites has lift

~~~math
                     L_z(T,Z)=\sum_{v=0}^{m-1} z_v T^{u_v} Z^v .
~~~

The specialization in (2) sends it to $`\sum_v z_v\alpha^{i_v}`$.

On any subset of these sites use the integer kernel of evaluation at $\alpha$. At price $\tau>0$ minimize log covolume plus $\tau$ times codimension over its sublattices, using a minimizer of largest rank. Here codimension is in the ambient coordinate space of the subset. At $\tau=1/8$ use $M$ for this lattice on all of $U$. By the [binary comparison and nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), also valid in the additive group of the unit's ring, we have

~~~math
     \ln\det M+\tau D\le48h(U)\le96mH,\qquad
     D=m-\mathop{\rm rank} M .                                     \tag{4}
~~~

The last inequality follows from (3) and $R=o(mH)$. Every minimizing lattice at price at most $\tau$ on every subset is contained in $M$ by padding. Since the output group is torsion free, $M$ is primitive in $\mathbb Z^m$.

Let $V$ be the $\mathbb Q(T)$-span of the lifts of $M$, viewed as coefficient rows in $Z$. Use the subspace height $\mathfrak h$ given by the circle mean of the log Euclidean norm of the tuple of maximal minors, made primitive over $\mathbb Z[T^{\pm1}]$, with $\mathfrak h(0)=0$. Then

~~~math
     \mathfrak h(V)=\ln\det M,\qquad
     \mathfrak h(V)-\mathfrak h(V')\le
                 \tau(\dim V-\dim V')\quad(V'\subseteq V).           \tag{5}
~~~

The diagonal changes by monomials preserve heights, by the unit modulus and primitivity up to Laurent units. Undo this change. The first assertion follows from primitivity of $M$. For the second take the highest Laurent coefficient vector of the primitive exterior vector of $V'$ in these coordinates. It is a nonzero decomposable integral vector in the exterior power of the rational span of $M$. Indeed the Plücker equations and the equations of containment persist on taking the leading vector by homogeneity. Thus it is an integer multiple of the primitive exterior vector of a saturated sublattice $M'$ of $M$ of rank $\dim V'$. The log norm of this leading coefficient is at most $\mathfrak h(V')$, by projecting onto its unit direction and applying Jensen. Hence $\ln\det M'\le\mathfrak h(V')$, and comparison of $M$ with $M'$ gives (5). The zero subspace case follows directly. The same estimates hold after a common shift by $Z$ and zero padding.

Call a rational row space admissible if all its polynomial rows vanish at $(\alpha^n,\alpha^g)$, allowing Laurent coefficients in $T$. The space $V$ is admissible since after removing the diagonal monomials a constant rational basis gives coordinates with no poles at $\alpha^n$. All shifts $Z^j V$ are likewise admissible.

Put $b=\ln M(\alpha^n)\ge nH/2$ by the [index estimate (7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted) at a power of two. For admissible spaces $`V_1,V_2`$, we have

~~~math
 \mathfrak h(V_1+V_2)+\mathfrak h(V_1\cap V_2)
       + b\,1_{\{V_1+V_2\ {\rm not\ admissible}\}}
       \le\mathfrak h(V_1)+\mathfrak h(V_2).                          \tag{6}
~~~

This is the [exterior vector comparison (4)](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization) with the actual log measure $b$. In that proof a failure of admissibility means the specialized sum of the two spaces has rank below the generic rank, so the integral scalar in the wedge identity is divisible by the minimal polynomial of $\alpha^n$. The proof only uses that the two specialized spaces annihilate the same column, here the powers of $\alpha^g$.

Form $`V_j=V+ZV+\cdots+Z^j V`$ for $0\le j\le D+1$. Every space is admissible. Indeed at each addition (5) and (6) charge at most $\tau$ per dimension gained, with a cost of at least $b$ if admissibility fails for the first time. The total available height including the initial term is at most

~~~math
         \ln\det M+\tau(2D+1)\le192mH+\tau\lt b
~~~

by (4) since $nH\to\infty$ and the final ambient width is $m+D+1$. All heights are nonnegative.

Each step gains at least one dimension by the highest degree. Some step gains exactly one since the initial codimension is $D$. Thus $`V_j+ZV_j`$ has dimension $`\dim V_j+1`$ for some $j\le D$. Such a nonzero polynomial space has a basis of consecutive shifts of one polynomial $G$. Indeed for dimension $l>1$ the subspace $`V_j\cap Z^{-1}V_j`$ has dimension $l-1$. Together with its shift it spans $`V_j`$ by the highest degree argument. Induct on $l$.

Normalize $G$ to be primitive over $\mathbb Z[T^{\pm1}]$. It vanishes at $(\alpha^n,\alpha^g)$ by admissibility, and no nonunit factor in $T$ alone divides $G$. Choose an irreducible Laurent factor $F$ vanishing there. Each $`L_z`$ with $z\in M$ is divisible by $F$ over the integral Laurent ring by Gauss's lemma. This proves the common divisibility including all the submasks from (4).

## The measure paid by one row

Use next the optimizer $`M_*`$ on $U$ at price $\sqrt H\le\tau$. The [absolute Fourier estimate (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) and (3) give

~~~math
       \ln\det M_*+\sqrt H(m-\mathop{\rm rank} M_*)
            \le (1+o(1))h(U)\le(1+o(1))mH.
~~~

Indeed the negative log absolute Fourier average is bounded above by the negative log largest atom, hence by Shannon entropy. The rank is $(1-o(1))m$.

Take an integral basis of $`M_*`$ in increasing leading positions $v$. At each circle value of $T$ the diagonal lift is unitary. Orthogonalize the lifted rows in their coefficient space in $Z$. Each residual is still divisible by $F(T,Z)$ over the complex numbers, after allowing monomials, and has leading coefficient $c T^u$ with a nonzero integer $c$ inherited from the original row. Write $`A_F(T)`$ for the leading coefficient in $Z$ of $F$. By integral divisibility before orthogonalization, $`A_F`$ divides $c T^u$ and $`m(A_F)\le\ln|c|`$. Jensen in $Z$ and Parseval bound the log norm of the residual below by

~~~math
                   \ln|c|+\sum_{F(T,z)=0}\ln^+ |z|,
~~~

counting nonzero roots with multiplicity for almost every $T$. Its integral is at least $m(F)$. Summing the log norms gives $`\ln\det M_*\ge m(F)\mathop{\rm rank} M_*`$, proving (2).

There is also a simultaneous univariate bound. For integers $`a_0,b_0`$ with $`a_0+b_0 k'`$ odd put

~~~math
             F_{a_0,b_0}(Y)=F(Y^{na_0},Y^{ga_0+b_0}).
~~~

Each lifted row now uses distinct exponents $`a_0i_v+b_0v`$, since they are distinct modulo $n$. Thus $`F_{a_0,b_0}`$ is nonzero, and

~~~math
       m(F_{a_0,b_0})\le
                \frac{\ln\det M_*}{\mathop{\rm rank} M_*}
                \le(1+o(1))H .                                      \tag{7}
~~~

Indeed use the same integral basis argument, now in increasing order of these new exponents, with Jensen in $Y$. The inequality even holds for any integral linear functional on the lattice which is injective on the lifted sites, by substituting its values on the lattice basis as the two exponents of $Y$. In particular $`F_{1,0}`$ vanishes at $\alpha$ and has log measure between $H$ and $(1+o(1))H$.

## Narrow support in two independent directions

Use either the coordinate $i$ or the coordinate $v$ on the lattice of pairs $(i,v)$ from (2). Denote its width on the support of $F$ by $\Delta$. Partition the sites of $U$ by successive windows of length

~~~math
                             w=\lceil n\varepsilon/a\rceil
~~~

in this one coordinate, using an arbitrary integral offset. Each such tile is the intersection of the lattice with the rectangle $`0\le i<n`$, $`0\le v<m`$ and the window. Its sites correspond exactly to the positions in that intersection. By (3) the sum of the entropies of the tiles is at most

~~~math
                            mH+O((1+n/w)R)=O(nH).
~~~

At price $\tau$ the total codimension of their separate optimizers is therefore $O(nH)$ by the comparison in (4). Every relation in each optimizer lifts to a multiple of the **same** $F$.

Choose a monomial of $F$ of minimum coordinate in the direction being tested. In a nonzero multiple $FQ$ supported on a tile, translate each monomial of $Q$ by this chosen monomial. Each resulting site lies in the tile, and it is outside the last $\Delta$ positions of the window. In fact in each of the two coordinates the extrema of a product are the sums of the extrema of the factors. The terms attaining an extremum multiply to a nonzero Laurent polynomial. This proves containment in the rectangle, and in the tested direction even adding $\Delta$ to the translated coordinate still leaves it in the window.

Division by $F$ followed by this translation is an injective linear map on the rational span of the lifted relations. Thus the codimension of a tile optimizer is at least the number of its sites in the last $\min(w,\Delta)$ positions of its ambient window. Average over the $w$ offsets. Every site is counted with probability $\min(1,\Delta/w)$, giving

~~~math
                   m\min(1,\Delta/w)\ll nH .
~~~

As $m=n/4096$ and $H\to0$, we get $\Delta\ll wH\ll R$, using $n\varepsilon/a\to\infty$. The argument applies separately to both coordinates. In particular it bounds the degree span of $`F_{1,0}`$ in (7).

## What a frequency must satisfy

Write $`\mathcal L=\{(i,v):v\equiv k'i\bmod n\}`$. First suppose the support of $F$ is on a line in this lattice. It is not a singleton since $F$ vanishes at nonzero arguments. Up to a signed monomial, $F$ is then an irreducible univariate polynomial evaluated at the monomial corresponding to a primitive lattice direction $(r,s)$ on this line. This follows by completing the direction to a lattice basis. The univariate log measure equals $m(F)$ by invariance of Haar measure under the monomial map. We have $r\ne0$, since otherwise $n\mid s$ and the second width would be at least $n$, contradicting $R=o(n)$. The univariate polynomial vanishes at $\alpha^r$. For $`|r|\ge2`$ its log measure would be at least $2H$ by the [exponent gcd and index formula](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted). Indeed the degree loss divides $`|r|`$ and cannot equal $`|r|`$ by exponent gcd one. This contradicts (2).

So $r=\pm1$ and the degree is $d$. The second width is $`d|s|`$, with $s\equiv\pm k'\bmod n$. This proves $`\|k\|_n\le1+O(R/d)\ll R/d`$, since $X\gg d$.

Now suppose the support is not collinear. Choose a shortest nonzero vector $(r,s)$ of $\mathcal L$ in the maximum norm. It is primitive in $\mathcal L$. Use it as the first vector of a lattice basis and rewrite $F$ in the corresponding monomials. The degree span $e$ in the second variable satisfies

~~~math
                    1\le e\ll R\ell(k')/n .
~~~

Indeed the second coordinate of a lattice point in this basis is, up to sign, its determinant with $(r,s)$ divided by $n$. The integral monomial change preserves irreducibility and log measure. Shift the second variable to start at exponent zero. There is no common nonunit factor of the coefficients over the first Laurent ring by irreducibility and positive degree. The [degree bound for algebraic functions (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) applies, with the cyclotomic exception excluded by noncollinearity. Thus

~~~math
               H\gg m(F)\gg
                    \left(\frac{\ln\ln(3e)}{\ln(3e)}\right)^3 .
~~~

In particular $e\to\infty$ and $\ln(3e)\gg H^{-1/3}\ln(1/H)$, first using $\ln\ln(3e)\ge1$ and then reinserting the resulting lower bound for $\ln(3e)$. The shear $(r,s)\mapsto(r,s+(k'-k)r)$ shows $\ell(k')\le2\ell(k)$. Also $\ell(k)\ll\sqrt n$ by putting the residues $kj\bmod n$ for $0\le j\le\lceil\sqrt n\rceil$ in $\lceil\sqrt n\rceil$ equal intervals and taking a difference. This proves (1).

The second alternative still permits large $X$ and frequencies whose shortest vector has length comparable with $\sqrt n$. The existence or exclusion of the noncollinear factors in (2) in that range remains open.
