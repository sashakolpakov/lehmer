# A logarithmic factor between power loss and doubling

## The finite statement

Take a prime $p>2^{n-1}$ and $x$ of order at least $n$ modulo $p$. Put

~~~math
 \begin{aligned}
    A&=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln|A|,\quad s=S/n,
       \quad J=\ln n,\quad \ell=\ln J,\quad L=\ln(1/s),
    \\ T&=2S-\ln|A+x^nA|,\qquad
    D_t=S-\frac1t\ln\left|\sum_{i=0}^{n-1}\{0,x^{ti}\}\right|
                  \qquad (t\ge2).
 \end{aligned}
~~~

Use $hA$ for the sum of $h$ copies with repetitions. Assume $n$ is sufficiently large and $`s\le c_*(\ell/J)^2`$ for a sufficiently small absolute $`c_*`$.

**Theorem.** Uniformly over all these inputs and integers $h\ge1$ and $k\ge2$,

~~~math
       \boxed{\displaystyle
        \ln\frac{|khA|}{|hA|}\ll \frac{s^{1/3}}{L}\,T\ln k .}         \tag{1}
~~~

In particular if $`B=\ln(|A+A|/|A|)`$, at every integer stride $t\ge2$ we have

~~~math
      \boxed{\displaystyle
            D_t\gg \frac{L}{s^{1/3}}\,B.}                            \tag{2}
~~~

Indeed $`S_n(x^t)\le S_{tn}(x)`$, writing $`S_m(z)`$ for the log count at length $m$. Grouping $t$ consecutive blocks into pairs gives $`\lfloor t/2\rfloor T\le tD_t`$, so $`T\le 3D_t`$. At the largest allowed rate the factor $L/s^{1/3}$ in (2) is at least $J^{2/3}\ell^{1/3}$. Throughout $s\le C(\ell/J)^3$ for **any fixed** $C$, it is $`\gg_C\ln n`$. Neither a minimum nor equality in a leading coefficient is required.

For example, the first $n$ powers of the square satisfy $`S_n(x^2)\le 2S-c_C B\ln n`$ in the last range. The [full index estimate](the-full-index-in-ordinary-sums-at-every-power-of-small-measure.md#the-comparison) retains a separate arithmetic contribution. Here we estimate the whole doubling cost by working at a shorter length chosen from the two-block loss.

It suffices to prove the estimate along arbitrary sequences with $s=o((\ell/J)^2)$, with an absolute implied constant. Indeed if no fixed positive cutoff and constant worked one could take the cutoff $1/i$, the proposed constant $i$ and $n\ge i$ at a violation for each $i$. We work along such small-rate sequences below.

## A recurrence at a fraction of the available length

For a monic integer polynomial $U$ with unit constant term, write $`d_U=\deg U`$, $`H_U=\ln M(U)`$ and $`E_U(w)`$ for the log Euclidean covolume of its first $w$ coefficient shifts less $`wH_U`$. This excess is nonnegative, nondecreasing and concave, by Jensen on monic orthogonal residuals and shifting the previous trial. Let $`\mathcal T_U(v)`$ denote the integer lattice of multiples fitting in $v$ coefficient positions.

Take the unit $\alpha$ with minimal polynomial $P$ and put $X=Y$ from the [common lift (1), (7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). Thus $P(x)=0\bmod p$ and

~~~math
 \begin{aligned}
    0\lt X&\le S,\qquad X\ll T,\qquad H_P\lt s,
          \qquad d_P\ln(1/s)\ll Xs^{1/3},
    \\ S_v(\alpha)&\le vs+O(X)\quad(1\le v\le n).
 \end{aligned}                                                       \tag{3}
~~~

In particular $X\to\infty$. Set $M=\lceil c X/s\rceil$ for a sufficiently small fixed $c>0$ and $\lambda=\sqrt s$. For $M\le v\le2M$ minimize

~~~math
       (v-\mathop{\mathrm{rank}}U)\lambda+\ln\det U
                         \qquad (U\subseteq\mathcal T_P(v))
~~~

over sublattices, taking greatest rank at ties. The [binary lattice estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and (3) bound the cost by $`48 S_v(\alpha)=O(X)`$ since $\lambda\le\ln\sqrt2$. Codimension is $O(X/\sqrt s)=o(M)$.

By [nesting and consecutive widths](a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths) some pair $m,m+1$ has the same codimension $D$. The optimizer at $m$ is $`\mathcal T_G(m)`$ for a primitive multiple $G$ of $P$, with degree $D$ and nonzero constant term. Set $g=m-D$. Its shift cost bounds $`H_G`$ by $O(X/g)=O(s)$, so with positive leading coefficient both endpoints are units. By the [same optimality argument as for (2) there](a-stable-recurrence-with-few-extra-roots.md#bounding-the-extra-degree), every rank-$`r`$ sublattice of the dual of $`\mathcal T_G(m)`$ in its span has determinant at least $\exp(-r\lambda)$, and consecutive log determinants of $`\mathcal T_G(v)`$ increase by at most $\lambda$ from $v=m$ onward. Indeed compare with the orthogonal kernel of the dual sublattice and with the lattice omitting the last shift, then use concavity.

We have $D\ll X/\ell$. The complementary matrix of the $m$ powers modulo $G$ contains $\lfloor m/D\rfloor$ disjoint unimodular bases. By the Minkowski determinant inequality applied to the block Grams, its row volume is at least $\lfloor m/D\rfloor^{D/2}$. This volume equals $`\det\mathcal T_G(m)`$ by complementary minors, and $m/D\gg s^{-1/2}$.

## Separating the nontorsion factors

Write $G=FC$ where $C$ is the product of all cyclotomic factors with multiplicities. Put $`f=d_F`$, $`a=d_C`$. We count the nontorsion factors with repetitions. By the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) each has log measure $\gg(\ell/J)^3$, including bounded degrees by finiteness. Hence

~~~math
    F=\prod_{i=1}^r P_i,\qquad
    1\le r\ll s(J/\ell)^3,\qquad L\asymp\ell .                       \tag{4}
~~~

We will prove $D\ll Xs^{1/3}/L$. Set

~~~math
       Y=E_C(g),\qquad b=\lfloor gs^{1/3}/L\rfloor,\qquad v=g-b .
~~~

If $a>0$ then $\ln(g/a)\ge L-O(1)$ since $a\le D\ll X/\ell$. Thus $Y\gg a\ln(g/a)$ by disjoint power bases for $C$, and $\ln(b/a)\gg\ln(g/a)$. The [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) yields

~~~math
             E_C(b)\gg Y,\qquad E_C(2qv)\ll Y\quad(1\le q\le J^3).
                                                                        \tag{5}
~~~

The additive degree error in that comparison is absorbed by the power basis estimate at $b$. For $C=1$ all estimates involving $C$ use zero costs and zero measures.

## Averaging with repeated and distinct factors

Use the potential $`V_0(x)=-\ln|2\sin\pi x|`$, the folded root measures $`\mu_U`$, the pairing $`\mathcal B(\mu,\nu)=\int(V_0*\mu)\,d\nu`$ and $`\|\nu\|^2=\mathcal B(\nu,\nu)`$ as in the [circle formulas (4), (6) and (7)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities). In particular at width $w$ large compared with $`d_U`$ there is a maximizing density $`\nu_U`$ and $`\delta_U\ge0`$ with

~~~math
 \begin{aligned}
 \mathcal L_U(w)&=\max_{0\le z\le w+d_U,\ \int z=d_U}
                \left(\mathcal B(\mu_U,z)-\tfrac12\|z\|^2\right)
       =w\delta_U+\tfrac12\|\nu_U\|^2,
 \\ E_U(w)&\le\mathcal L_U(w)\le E_U(w)+d_U/2,\qquad
          V_0*(\mu_U-\nu_U)\ge-\delta_U .
 \end{aligned}                                                       \tag{6}
~~~

For coprime integral unit polynomials $U,V$, $`\mathcal B(\mu_U,\mu_V)\le d_U H_V+d_V H_U`$ by the resultant inequality. The norm on densities is a seminorm by Fourier expansion.

Let $`\nu=\nu_F`$ at width $v$ and put $`Z_0=\mathcal L_F(v)`$. We do not yet have a bound on $`Z_0`$ or $Y$ by $X$. We use two prime intervals. In both, we can forbid coincidences between distinct powers while discarding at most $2r$ primes. To see this, give $`P_i`$ the positive weight $`w_i=H_{P_i}/d_{P_i}`$. If a $`q`$th power and a $`q'`$th power of roots of $F$ coincide, then $`q w_i=q'w_j`$ for their factors, by the absolute logarithmic height. Allow either exponent to be one. Join two indices if the ratio of their weights is the ratio of two distinct primes or a prime and one, in either order. In a spanning forest, record all prime divisors of the reduced edge ratios. Every edge ratio is a product along a path of the forest. Thus these at most $2r$ primes contain all primes involved in such coincidences.

### The interval for controlling the cyclotomic part

Take primes $q\in[Q,2Q]$ where

~~~math
          Q=\max\{L s^{-2/3}, C_0 rJ\}
~~~

for a sufficiently large absolute $`C_0`$. We have $\ln Q\asymp L$, $2Q\le J^3$ and $Qs=o(L)$ since $rsJ/L\ll s^2(J/\ell)^4=o(1)$. Write $`F_q`$ for the polynomial on the $`q`$th powers of the roots of $F$ with multiplicities. Keep $\gg Q/L$ primes for which distinct roots stay distinct and the polynomials $F$ and all selected $`F_q`$ are pairwise coprime.

Indeed, in addition to the forest exclusions, for each factor discard primes dividing its degree or with a primitive $`q`$th root of unity in the field generated by a root. By [the two exclusions](binary-min-entropy-modulo-small-ideals-and-the-frobenius-congruences.md#excluding-the-primes-at-which-the-degree-drops) this preserves degrees. It also prevents distinct roots from different factors having the same $`q`$th power. Both roots would generate the field of that common power and their quotient would be a forbidden root of unity. The number discarded is $O(rJ/\ell)$, so the prime number theorem gives the stated count for large enough $`C_0`$.

By the [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with row length $2v$, the first polynomial in that bound is $`F_q`$, including repetitions, since no distinct roots coincide. Thus

~~~math
   E_{F_q}(v)\le E_F(2qv)+fqH_F
                    \ll Z_0+f+fQs\ll Z_0+X .                       \tag{7}
~~~

Here $2Q\le J^3$, $fQs=o(X)$, and the same width comparison applies since $\ln(v/f)\ge L-O(1)$. This avoids a penalty proportional to the number of distinct or repeated factors.

Push $\nu$ forward by multiplication by $q$ to obtain $`\rho_q`$ of unchanged cap and mass. As in the [sine product calculation (8)](joint-readings-and-fixed-powers-at-the-leading-rate.md#cancellation-at-the-optimal-density), $`V_0*(\mu_{F_q}-\rho_q)\ge-q\delta_F`$. Test (6) for $`F_q`$ with $`\rho_q`$. Since $`\delta_F\le Z_0/v`$ and $DQ/v\ll Qs/L=o(1)$,

~~~math
         \|\rho_q\|^2\le 2\mathcal L_{F_q}(v)+2fq\delta_F\ll Z_0+X.
~~~

For distinct selected primes, applying the potential bounds twice and then the coprime resultant inequality gives $`\mathcal B(\rho_q,\rho_{q'})\le f(q+q')(H_F+\delta_F)`$. Thus the average $\bar\rho$ over the selected primes satisfies

~~~math
             \|\bar\rho\|^2\ll s^{2/3}(Z_0+X)+fQ(s+Z_0/v).          \tag{8}
~~~

## Controlling the two energies together

We claim

~~~math
      \mathcal B(\nu,\mu_C)\ge
      -O\left(
       \sqrt{Y\left[s^{2/3}(Z_0+X)+fQ(s+Z_0/v)\right]}
            +aQ(s+Z_0/v)+fY/v\right).                              \tag{9}
~~~

For each selected prime, use [the cyclotomic calculation (11)](binary-min-entropy-modulo-small-ideals-and-the-frobenius-congruences.md#orders-divisible-by-the-averaging-prime). More explicitly, write $`C=\prod_l\Phi_l^{c_l}`$ and $`C'_q=\prod_l\Phi_l^{c_{ql}}`$. Then

~~~math
    C(T)\mid C(T^q)C'_q(T^q),\quad d_{C'_q}\le a/(q-1),\quad
      (q-2)E_{C'_q}(v)\le E_C(2qv)\ll Y
~~~

by (5). The quotient has degree $O(qa)$ and is coprime to $F$. By the potential and resultant bounds its pairing with $\nu$ is at most $`O(aQ(s+Z_0/v))`$. The sine product therefore gives

~~~math
          \mathcal B(\nu,\mu_C)
            \ge\mathcal B(\rho_q,\mu_C)+\mathcal B(\rho_q,\mu_{C'_q})
                            -O(aQ(s+Z_0/v)).
~~~

Replace both second arguments by their optimizing densities at width $v$ using (6), losing $O(fY/v)$. The second pairing then costs at most $`O(\sqrt{(Z_0+X)Y/q})`$. Average the first one using (8) and $`\|\nu_C\|^2\ll Y`$. This proves (9).

Now use $\nu$ plus the optimizer of $C$ at width $b$ as a trial for $G$ at width $g$. The masses and caps add correctly. The remaining mixed term is the pairing of $`\mu_F-\nu`$ with that optimizer, at least $`-a\delta_F`$. By (5) and (6),

~~~math
       E_G(g)+D/2\ge Z_0+c_1 Y+\mathcal B(\nu,\mu_C)-a\delta_F .
                                                                       \tag{10}
~~~

The right side of (9) costs $`o(X+Z_0+Y)`$ since $D=O(X/L)$, $DQ/v=o(1)$ and $Qs=o(L)$. Also $`a\delta_F=o(Z_0)`$ when $`Z_0>0`$. Since $`E_G(g)\ll X`$, (10) gives $`Z_0+Y\ll X`$, in particular $`\delta_F\ll s`$.

## The interval for the Frobenius gain

Now take primes $q$ between $`Q_1=Ls^{-2/3}`$ and $`2Q_1`$. There are $\asymp s^{-2/3}$ primes here. The forest eliminates $O(r)=o(s^{-2/3})$ since $r\ll J/\ell$ and $s^{-2/3}\gg (J/\ell)^{4/3}$. Use the first powered polynomial $`U_q`$ of the [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials). Each distinct powered root gets the maximum of the original multiplicities in its fiber. Thus $`U_q\mid F_q`$ even when degrees drop, $`H_{U_q}\le qH_F`$ and all these polynomials are pairwise coprime and coprime to $F$.

For each $`P_i`$ declare it bad at primes excluded by its two individual tests above. The sum over primes of the total degrees of bad factors, counted with multiplicity, is $O(fJ/\ell)$. At every prime the distinct good irreducibles retain their degrees and remain disjoint from one another after powering. A repeated good factor of multiplicity $h$ contributes multiplicity at least $h$ at each of its powered roots, by the maximum in that fiber. Thus $`U_q`$ contains at least the full total degree of the good factors counted with repetitions. Discarding $O(J/\ell)$ more primes ensures $`f_q:=d_{U_q}\ge f/2`$.

At width $v$ we have $`E_{U_q}(v)\ll X`$ by the proof of (7) with the first powered polynomial in place of $`F_q`$. Take the optimizing densities $`\tau_q`$ of $`U_q`$ there. Then $`\|\tau_q\|^2\ll X`$ and $`\delta_{U_q}\ll s`$. For distinct selected primes the potential and resultant bounds give $`\mathcal B(\tau_q,\tau_{q'})\le C f Q_1 s`$. Consequently their average satisfies

~~~math
              \|\bar\tau\|^2\ll Xs^{2/3}+fLs^{1/3}.
~~~

Since $`U_q\mid F_q`$ and $`F_q\equiv F\bmod q`$, multiplication by $F$ in the free ring $`\mathbb Z[T]/(U_q)`$ is zero modulo $q$. Its determinant is nonzero and divisible by $`q^{f_q}`$. Keeping this term in the [folded resultant estimate (7)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) yields

~~~math
        \mathcal B(\nu,\tau_q)
           \le O(f Q_1 s)-f_q\ln q\le -c_2 f L .
~~~

Average and use Cauchy–Schwarz and $`\|\nu\|^2\le2Z_0\ll X`$. This gives

~~~math
        f^2 L^2\ll X(Xs^{2/3}+f Ls^{1/3}),\qquad
                   f\ll U:= Xs^{1/3}/L.                              \tag{11}
~~~

### Returning to the first interval

Inserting (11) into (9) bounds the mixed cost by $O(\sqrt{Y(Xs^{2/3}+UQs)}+aQs+fY/v)$. Optimality against the fitting shifts of $F$ gives $`E_G(g)+(\lambda-H_F)a\le E_F(m-f)`$ since $P\mid F$. By concavity,

~~~math
       E_F(m-f)-Z_0\le E_F(m-f)-E_F(v)
                     \le (a+b)E_F(v)/v\ll U .
~~~

Indeed $a/g\ll s/L$ and $b/g\le s^{1/3}/L$. Now apply (10). We have $D=f+a$, $Y\gg aL$, $Qs=o(L)$ and $Xs^{2/3}=o(U)$. Absorb the terms $O(a+aQs+fY/v)$ and use the square inequality to obtain $Y\ll U(1+Qs)\ll UL$. Therefore $a\ll U$ and $D\ll U$ as claimed.

## Returning to ordinary sums

Let $V$ consist of the $n$ power columns modulo $G$ in the integral power basis and put $`\mathcal A=V\{0,1\}^n`$, $Z=V[-1/2,1/2]^n$. The lattice bounds after (3) give the [covering estimate (3)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) at length $n$, since $\lambda\to0$ and $m/n\le2c+o(1)$ with $c$ sufficiently small. The [projected cell bound (7)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) gives a measurable fundamental cell in $V[-0.015,0.015]^n$, since $n\ge2m+1$ and $\pi\sqrt{2\lambda}\lt0.015$ eventually.

Every integer point of $V[h/2-0.02h,h/2+0.02h]^n$ belongs to $h\mathcal A$. Indeed it has an integer preimage by the power basis. By the covering estimate adjust this preimage by a relation to within $1.47$ in each coordinate of the specified real preimage. The resulting coordinates are integers within $1.47+0.02h\lt1+h/2$ of $h/2$. Rounding by the fundamental cell for the lower bound and attaching it to each reading for the upper bound gives

~~~math
      (0.01h)^D\mathop{\mathrm{vol}}Z\le |h\mathcal A|
                           \le (h+0.03)^D\mathop{\mathrm{vol}}Z .
~~~

The map $\mathcal A\to A$ is induced by evaluation at $x$ since $P\mid G$. Add a largest fiber of $h\mathcal A\to hA$ to one lift per element of $khA$ in $kh\mathcal A$. All outputs are distinct, so

~~~math
      \frac{|khA|}{|hA|}\le\frac{|(k+1)h\mathcal A|}{|h\mathcal A|}
                              \le (103(k+1))^D.
~~~

Now (3) and the bound on $D$ prove (1). The bound (1) also holds on replacing $A$ on the left by any additive image of the length-$`n`$ algebraic reading at $\alpha$, retaining the original $s,T$ on the right. An absolute lower bound for $S/n$ still requires a further estimate. In particular (1) allows $B$ to be much smaller than $S/J$.
