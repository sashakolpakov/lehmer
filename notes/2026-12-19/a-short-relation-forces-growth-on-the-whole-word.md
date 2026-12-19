# A short relation forces growth on the whole word

For a nontorsion algebraic unit $\alpha$ of degree $d$ put

~~~math
        R=N/d,\qquad L=\ln R,\qquad
        b=-\frac1N\ln\max_y\Pr\left(\sum_{i=0}^{N-1} B_i\alpha^i=y\right)
~~~

with independent fair bits. For a prefix of length $M\le N$ let $\lambda$ be the minimum of $`\ln\det A/\mathop{\mathrm{rank}} A`$ over all nonzero integer lattices of relations on that prefix, using Euclidean covolume in the span. Set $\lambda=\infty$ when there are no relations.

**Theorem.** For all sufficiently large $R$ and all finite $\lambda$, put $G=1+\ln^+(1/\lambda)$ and $a=\min(1,\lambda/G)$. With absolute constants,

~~~math
       \boxed{\displaystyle
             \lambda\ge c L\qquad\text{or}\qquad
             b\sqrt{\lambda a}\ \ge
                          \ c\,\frac{d L}{M\sqrt R}.}                    \tag{1}
~~~

Both inputs in (1) are at the same unit. There is no hypothesis on its discriminant, on the angular distribution of the roots, or on degree changes at any power. Compare the [angular estimate (1a)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) which uses the product of the log measure and an energy of the irreducible polynomial. Here the corresponding parameter is $R b^2$ from the actual binary word.

The proof uses the [successive resultants with sorted rotations](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md). The change is to take the polynomial repeated at the center from the **short** word, and all the powered tests from the **long** word. The two polynomials can have different degrees, heights and auxiliary factors. Inclusion of their optimizing lattices at a common threshold ensures the divisibility needed to combine them.

## Two consequences for subset sums

If two binary words agree in value on the first $M$ powers and differ at $s$ sites, then $\lambda\le\frac12\ln s$ by the single difference row. Thus for $2\le s\le R^{c_1}$ with sufficiently small absolute $c_1>0$,

~~~math
  \boxed{\displaystyle
       \ln\left|\left\{\sum_{i\lt N}e_i\alpha^i:e_i\in\{0,1\}\right\}\right|
                  \gg\frac{d^2\sqrt R\ln R}{M\sqrt{\ln s}} .}         \tag{2}
~~~

This follows by multiplying the second bound of (1) by $N$ and using $a\le1$. The [unconditional fourth-root bound](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) is of order $d R^{1/4}(\ln R)^{3/4}$. The gain in (2) can grow with $R$.

Conversely fix any $C>0$. For every

~~~math
                       M\le C\,\frac{d\sqrt{\ln R}}{b\sqrt R}           \tag{3}
~~~

we have $\lambda\gg_C\ln R$ by (1). On **every** mask of $s$ sites in such a prefix, deleting at most $O_C(s R^{-c_C})$ positions makes all the sums with digits $0,\ldots,\lfloor R^{c_C}\rfloor$ distinct. Here $c_C>0$ can be taken sufficiently small. In fact zero padding transfers the determinant bound to the mask. Apply the [disjoint support argument for larger digits](a-common-injectivity-scale-for-all-later-low-entropy-words.md#exact-injectivity-after-removing-a-small-fraction) with a lower bound $Q_0=R^\eta$ on determinant to the reciprocal rank. It loses $O(s\ln Q_0/Q_0)$ sites for alphabet size $\lfloor\sqrt{Q_0}\rfloor$. Translation gives the same conclusions on any consecutive interval.

For instance, if $b\ll(\ln R/R)^{3/4}$, every prefix of length at most a fixed multiple of $d(R/\ln R)^{1/4}$ has this property.

## The short and long polynomials

Initially assume the minimal polynomial has exponent gcd one. For an integer polynomial $U$ put $D_U(j)=\ln T_U(j)$, the log volume of its first $j$ coefficient shifts, and $H_U=\ln M(U)$, its log Mahler measure. For a word of length $i$ write $B_t(i)$ for the minimum of

~~~math
                (i-\mathop{\mathrm{rank}}A)t+\ln\det A
~~~

over the relation lattices, including the zero lattice of determinant one. Use the minimizer of greatest rank, denoted by $M_t(i)$.

Suppose (1) fails along a sequence with $R\to\infty$. Equivalently along this sequence both

~~~math
                \lambda=o(L),\qquad
               \frac{M b\sqrt{R\lambda a}}{dL}=o(1).                 \tag{4}
~~~

Take the primitive gcd $U$ of the rows in $M_\lambda(M)$ with positive leading coefficient. Since the zero lattice ties for the minimum, our choice is nonzero. The [gcd and shift estimates (6)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#a-small-lattice-slope-forces-large-energy-at-the-irreducible-factor) give

~~~math
         U(0)\ne0,\qquad D'=\deg U\ll Ma,\qquad
         H_U\le\lambda,\qquad D_U(M)\le 2M\lambda.                     \tag{5}
~~~

For large $\lambda$ the degree bound just uses $D'<M$. The estimate only needs primitivity. The gcd may have a leading coefficient larger than one. In particular $b\ll\lambda$. Indeed by subadditivity $D_U(N)\ll N\lambda$, and the [binary support bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) using the first $N-D'$ shifts gives $N b\le D'\ln2+2D_U(N-D')$.

Write $E=Nb$. The [fourth-root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives $b\gg(L/R)^{3/4}$. Thus $G\ll L$ and $\sqrt{\lambda a}\gg b/\sqrt L$ since $b\le\ln2$. From (4) and $M>d$ we get

~~~math
            M/N=o(1),\qquad b\le R^{-1/5}
~~~

eventually. In fact $M/N=o(L^{3/2}/(R^{3/2}b^2))$ and $b^2=o(L^{3/2}/\sqrt R)$.

We next find a monic multiple $F$ of the minimal polynomial, **dividing** $U$, with

~~~math
       D=\deg F\ll E/L,\qquad F(0)\ne0,\qquad
                           D_F(N)\ll E.                               \tag{6}
~~~

Put $u=\ln\sqrt2$. The [binary atom bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $B_u(N)\le48E$. Throughout $[N/2,N]$ monotonicity gives the same upper bound. Once nonzero, minimizing lattices have weakly decreasing codimensions by the two shift embeddings. Thus at threshold $u$ some successive pair of widths in $[N/2,2N/3]$ has equal codimensions, since they are at most $48E/u=o(N)$. At the first width $i$ of that pair the [consecutive shift description and disjoint block estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) give, for the common codimension $k$,

~~~math
                  \tfrac k2\ln\lfloor i/k\rfloor\le48E .
~~~

The native kernel is saturated, and $k$ is positive since at least one power is nonzero. Since $k\ll E$ and $\ln(1/b)\gg L$, this gives $k\ll E/L$.

At every width $j$ between $3N/4$ and $N$, raise the threshold to $t=\max(u,\lambda)$. The old optimizer as a trial gives $B_t(j)\le48E+O(Et/L)\ll E$, and the new codimension is at most the old one by [inclusion of minimizers](sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). Choose a successive pair with equal codimensions in this last interval. At its first width $j$ the optimizer consists of all $j-D$ shifts of a primitive $F$ of degree equal to its codimension $D\ll E/L$, having both ends active. Its log volume is $O(E)$, and subadditivity gives $D_F(N)\ll E$. Each shift adds at least $H_F$ by the monic residual bound from Jensen, so $H_F\ll b=o(1)$. Thus $F$ is monic up to sign. The padded $M_\lambda(M)$ is contained in $M_t(j)$ since $M\le j$ and $\lambda\le t$. This proves $F\mid U$ and (6).

## The price of repeating the short polynomial

For every integer $m\ge1$ and $Y\ge1$ we have

~~~math
                    D_{U^m}(Y)\ll m Y\lambda+m^2 M\lambda.             \tag{7}
~~~

For clarity, let $\mathcal L_A(w)$ be the capped potential maximum of [the power comparison (1)](../2026-12-18/separating-the-other-factors-of-a-binary-relation-by-their-short-powers.md). It satisfies

~~~math
 \begin{aligned}
    D_A(w)-w H_A&\le\mathcal L_A(w)
                     \le D_A(w)-w H_A+\tfrac12\deg A,
    \\ \mathcal L_{U^m}(mw)&=m^2\mathcal L_U(w)
 \end{aligned}
~~~

when the width is at least a fixed large multiple of the respective degree. Take $w=\lceil Y/m\rceil+C_0 M$ with sufficiently large fixed integer $C_0$. By (5) and subadditivity, $D_U(w)\ll w\lambda$, and $D'\ll M\lambda$. Thus $D_{U^m}(mw)\ll m^2 w\lambda$. Monotonicity in the number of shifts proves (7). In particular the term depending on the test width $Y$ is only linear in the multiplicity.

## Choosing the primes and the multiplicity

We use primes in $[Q,4Q]$. There are choices of $Q$ and a positive integer $m$ satisfying, with $W=\lfloor N/(8Q)\rfloor$ and $S=Q/L$,

~~~math
 \begin{aligned}
    &\ln Q\asymp L,\qquad Q^2=O(R L),\qquad
                   \lambda W=o(d Q),
    \\ &E=o(mdL),\qquad mD'=o(W),\qquad m M\lambda=o(d Q).
 \end{aligned} \tag{8}
~~~

Indeed start at $Q_0=\sqrt{R\lambda/a}$ and $m_0=E/(d L)\to\infty$. We have $R\le Q_0^2\ll R L$ since $\lambda/a=\max(\lambda,G)$. Both

~~~math
          \frac{m_0 M a Q_0}{N}
                =\frac{m_0 M\lambda}{d Q_0}
                =\frac{M b\sqrt{R\lambda a}}{dL}
~~~

tend to zero by (4). With a factor $f\to\infty$ sufficiently slow take $m=\lceil f m_0\rceil$, $Q=\min(f Q_0,\sqrt{R L})$. We still have $Q\gg Q_0$, and $R\lambda/Q^2=\max(a/f^2,\lambda/L)=o(1)$. These inequalities give (8). In particular $S d\ll W$, $qD\le N/2$ for all selected primes by $D\le D'$, and $D/m=o(d)$ by (6).

## Resultant accounting

We use [the sorted rotation tests (7) and (8)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#the-polynomials-for-a-single-prime) on $F$ at width $N$. For each prime $q\in[Q,4Q]$ they give a monic integer polynomial $V_q$ of degree $v_q$, containing a squarefree factor $U_q$ of degree $d h_q$ with $h_q\ge1$. The $U_q$ are pairwise coprime. In the notation here,

~~~math
           D_{V_q}(k)\ll h_q(1+(k+v_q)/W)E.                            \tag{9}
~~~

For any primitive integer polynomial $C$ divisible by $F^m$, let $J=\gcd(C,V_q)$, $`C'=\mathop{\mathrm{lcm}}(C,V_q)`$ and $g=\deg C'-\deg C$. Then

~~~math
           \ln|\mathop{\mathrm{Res}}(C/J,V_q/J)|
                     \ge\lfloor m/2\rfloor(g-4h_qD/m)\ln q .          \tag{10}
~~~

The reference states the lower bound for monic $C$. In fact apply it with the monic polynomial $`\mathop{\mathrm{lcm}}(F^m,J)`$ in place of $C$. This divides $C$ by Gauss's lemma, has the same gcd $J$ with $V_q$, and the remaining resultant factor is a nonzero integer.

For $Y\ge\deg C'$ let $t_Y(A)=D_A(Y-\deg A)$. We have

~~~math
       \ln|\mathop{\mathrm{Res}}(C/J,V_q/J)|
                  \le t_Y(C)+t_Y(V_q)-t_Y(C').                        \tag{11}
~~~

Indeed the two lattices of multiples meet in the lattice of multiples of $C'$, and their sum has full rank in the lattice of multiples of $J$. The sum maps to zero after division by $J$ and reduction into $\mathbb Z[X]/(C/J,V_q/J)$. This map from the lattice of multiples of $J$ is surjective by monic division by $V_q/J$, and the ring has cardinality the absolute resultant by the determinant of multiplication by $C/J$ modulo the monic polynomial. Thus (11) follows from the covolume inequality for sum and intersection. This also handles the unit quotient with trivial index.

## Combining the tests

First suppose some $v=v_q\ge W/2$. Put $j=\lceil m v/W\rceil$, take $C=U^j$ and use width $Y=v+jD'$. Here $jD'=o(v)$, and $h_qD/j\le vD/(dj)=o(v)$ by (8). Since $F^j\mid U^j$, (10) with $j$ in place of $m$ gives a lower bound $\gg jv L$. By (7), (9) and (11) the same log resultant is at most

~~~math
         O\left(jv\lambda+j^2M\lambda
                      +\frac vd(1+v/W)E\right)=o(jv L).
~~~

Indeed $\lambda=o(L)$, $m M\lambda=o(dQ)=o(W L)$ and $E=o(mdL)$. This is impossible.

Thus $v_q<W/2$ throughout. The [elementary prime count](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) supplies $\asymp S$ primes. Start at $C=U^m$ and adjoin the $V_q$ one at a time by replacing $C$ by $C'$. Stop when the new degree first reaches $W/2$ or all primes have been used. The starting degree is $o(W)$ and each step fits at width $W$. Write $H_0=\sum h_q$ over the steps used and $g_0$ for the sum of the degree gains. Then

~~~math
                         g_0\gg d S,\qquad d H_0\ll g_0 .              \tag{12}
~~~

Indeed the final polynomial contains the product of the pairwise coprime squarefree $U_q$, of total degree $dH_0$. The degree of its gcd with $U^m$ is at most **$`D'`$**, since raising $U$ to a power does not add distinct roots. Here $D'\ll M\lambda=o(d Q/m)=o(d S)$ by (8) and $m/L\to\infty$. Hence $g_0\ge dH_0-D'$. If every prime was used then $H_0\gg S$. Otherwise the gain is at least $W/2-o(W)\gg d S$. This proves (12).

Now sum (10). The losses sum to $4H_0D/m=o(g_0)$ by (8) and (12), so the total log resultant is $\gg m g_0 L$. On summing (11), the intermediate $t_W(C)$ cancel. The upper bound by (7) and (9) is

~~~math
         O\left(m W\lambda+m^2 M\lambda+H_0 E\right)
                                  =o(m g_0 L)
~~~

by (8) and (12). This contradiction proves (1) for exponent gcd one.

## Removing full substitutions

In general write the minimal polynomial as $P_0(X^h)$ with $h$ maximal and set $\gamma=\alpha^h$. Its degree is $d/h$. Split exponents into residue classes modulo $h$. The readings at $\gamma$ are independent and recovered from the total since $1,\ldots,\alpha^{h-1}$ are independent over $\mathbb Q(\gamma)$.

Put $N_0=\lfloor N/h\rfloor$, $M_0=\lceil M/h\rceil$. We may use the consequences of (4) through $M/N=o(1)$, which did not require exponent gcd one. Thus $M_0\le N_0$ eventually. The negative log peak per site at length $N_0$ for $\gamma$ is at most $Nb/(hN_0)$ by monotonicity of negative log peaks and additivity across classes. The minimum slope at $M_0$ is at most $\lambda$. In fact project the original short lattice onto one residue class, with kernel supported on the others. Its covolume is at least the product of the image and kernel covolumes by orthogonal contraction, and every class embeds into length $M_0$. Iterate to get the claim.

Finally $N_0/(d/h)=R+O(1)$ and $M_0/(d/h)\le M/d+1$. The function $\lambda a$ is nondecreasing in $\lambda$. Hence a sequence violating (1) would give such a sequence at $\gamma$, already excluded.

## At the original prime and multiplier

Let $p$ have bit length $N$ and $x$ have order at least $N$ in its multiplicative group. Define $b_x$ by the same largest-atom formula as $b$, now at $x$ modulo $p$. Write $\lambda_x$ for the slope on the first $M$ powers in this group. Suppose $N$ is sufficiently large and $b_x$ sufficiently small. Put

~~~math
       \beta=B_{\ln\sqrt2}(N)/N,\qquad
       T=\ln(1/\beta)/(256\beta)
~~~

using the modular lattice. Let $d$ be the degree of the common unit supplied by the [exact lattice profile (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). Again put $R=N/d$, $L=\ln R$ and use $a_x$ as in (1) with $\lambda_x$ in place of $\lambda$. Then

~~~math
       \boxed{\displaystyle
          \lambda_x\ge\min(T,cL)\qquad\text{or}\qquad
          b_x\sqrt{\lambda_x a_x}\gg\frac{dL}{M\sqrt R}.}             \tag{13}
~~~

Indeed $b_x/2\le\beta\le48b_x$ by the binary atom bound. The degree bound there gives $R\to\infty$ as $b_x\to0$. The largest-atom rate at the unit is at most $2\beta$ by the equality of the two profiles at $\ln\sqrt2$ and the binary support bound. At $\lambda_x<T$ the nonzero lattice tying the zero lattice also transfers, so the slope at the unit is exactly $\lambda_x$. Applying (1) gives (13).

Consequently if two binary words of length $M$ give the same residue and differ in $2\le s\le\min(e^T,R^{c_1})$ positions, **the ordinary subset sums at this same multiplier** satisfy (2) with $x$ in place of $\alpha$. The bound also holds for two words differing only on a translate of this prefix. This uses only $Nb_x$ as a lower bound for the log count.

## At an entropy drop

In the [dyadic experiment](a-common-injectivity-scale-for-all-later-low-entropy-words.md#statement-in-prime-cycles) take $N=2^{j+1}$, prime bit length $N^2$, and a minimizing multiplier with Shannon rate $b_j$. Write $\Delta_j=b_{j-1}-b_j>0$. For $j$ sufficiently large and $b_j$ sufficiently small, the modular slope $\lambda_x$ on any prefix of length $M\le N$ satisfies

~~~math
 \boxed{\displaystyle
          \lambda_x\ge c\ln(1/b_j)\quad\text{or}\quad
          \Delta_j\ll j
           \left(\frac{M b_j\sqrt{\lambda_x a_x}}
                         {N\ln(1/b_j)}\right)^{2/3}.}                 \tag{14}
~~~

To see this, the [binary partition lift](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives a unit with the same Shannon rate, hence $b\le b_j$. Its degree satisfies

~~~math
                N\Delta_j/j\ll d\le N b_j/\ln2 .
~~~

Indeed its first $d$ powers are independent. Its limiting Shannon rate is at most $b_j$, so the [finite entropy error (5)](a-common-injectivity-scale-for-all-later-low-entropy-words.md#comparing-a-unit-at-an-earlier-width-to-its-limiting-rate) at length $N/2$ bounds $b_{j-1}$ by $b_j+O(dj/N)$.

In the range $\lambda_x<c\ln(1/b_j)$ the lattice also lifts. Multiply a basis matrix on the left by the adjugate of a nonsingular maximal minor. All resulting entries are at most $e^{M\lambda_x}$ in magnitude by Cauchy–Binet. Any resulting row giving a nonzero algebraic value has absolute norm divisible by $p$ and log norm at most

~~~math
                  d(\ln M+M\lambda_x)+M H(\alpha)<\ln p .
~~~

Here $H(\alpha)\le\tfrac12\ln N$ from the binary collision, and $b_j\ln(1/b_j)$ is sufficiently small. This contradiction lifts the transformed rows and hence the original ones, giving the same minimum slope. Now $R\gg1/b_j$ and $R\ll j/\Delta_j$. In (1) use $d/\sqrt R=N/R^{3/2}$ to obtain (14).
