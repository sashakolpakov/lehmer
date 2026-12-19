# The joint cost of power readings after keeping every shorter tail

Take $p$ an odd prime, $n=\lceil\log_2 p\rceil$ and $x\ne0$ in the prime field. For a nonempty list $I$ of distinct positive integers let

~~~math
     S_I=\ln\#\left\{(W(x^j))_{j\in I}:
           W(X)=\sum_{i=0}^{n-1}\epsilon_i X^i,\quad\epsilon_i\in\{0,1\}\right\}.
~~~

Write $S$ for the ordinary log support at $x$, $a=S/n$, and $S(m)$ for this ordinary log support at width $m$. Suppose $a$ is sufficiently small. The elementary upper bound is $S_I\le S\sum_{j\in I}j$ by splitting the dilated words into intervals of length $n$.

**Theorem 1.** There is one monic integral polynomial $F$, with unit constant term and $F(x)=0\bmod p$. Write $H=\ln M(F)$, $d=\deg F$ and $X_0=S-nH$. Then $X_0\gg d\ln(1/a)>0$. Every finite list, **without an upper bound on its exponents**, satisfies

~~~math
 \boxed{\displaystyle
    S_I\le nH\sum_{j\in I}j+
       C X_0\sum_{j\in I}\left(1+\frac{\ln j}{\ln(1/a)}\right).}         \tag{1}
~~~

Thus on the consecutive powers $`I=\{1,\ldots,M\}`$ with $M\le a^{-A}$ for fixed $A$, the excess above $nH$ costs $O_A(M X_0)$ in the joint upper bound. For any list of average exponent tending to infinity, $S_I\ge (1-\epsilon)S\sum_{j\in I}j$ forces $X_0/S\le2\epsilon$ eventually. The estimate does not rule out $H$ close to $a$.

We prove a sharper bound including overlaps of powered factors and resultants. It uses two estimates that also apply separately. Replacing a tail after triangular rounding pays for the entire Gram excess using **only the support excess** $X_0$. An upper bound for the volume of the projected cube in a recurrence space then eliminates a binomial error which can be much larger than $X_0$.

## Replacing a tail after rounding

For the ordinary modular relation kernel at width $m$ let $B_t(m)$ denote the minimum of

~~~math
           (m-\mathop{\mathrm{rank}}M)t+\ln\det M
~~~

over its sublattices, using Euclidean covolumes, $\det0=1$ and greatest rank at ties. Write $M_m(t)$ for this minimizer. Put $u=\ln\sqrt2$, $b=B_u(n)/n$ and $\sigma=4b$. We have $a/2\le b\le48a$ by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). All smallness assumptions below are absolute.

Let $D=n-\mathop{\mathrm{rank}} M_n(\sigma)$. Then $1\le D\le2\sigma n$. Indeed a full-rank lattice has determinant at least $p$. The minimizer at width $\lfloor n/2\rfloor$ and threshold $\sigma$ is nonzero, since its zero lattice costs more than $nb$ and restriction cannot increase cost. Its translates use every site of $M_n(\sigma)$ by [isometric inclusion and the endpoint property](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The [coordinate projection bound (2)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold) gives the upper bound on $D$ by summation.

For now let $F$ be **any** monic integral polynomial with unit constant term dividing every row of $M_n(\sigma)$. Then $H\le\sigma$ by the echelon estimate on these rows. We claim simultaneously for $0\le l\le n$,

~~~math
 \boxed{\displaystyle
  S\ \ge\ S(l)+(n-l)H+
        \frac D2\ln\frac1{\sigma+l/D}-C D.}                            \tag{2}
~~~

Here $S(0)=0$. In particular $X_0\gg D\ln(1/a)$ by taking $l=0$.

Write $P$ for projection off the minimizing span in orthonormal coordinates, $J$ for the projected modular relation lattice and $C_n$ for the lower triangular coefficient matrix of

~~~math
       f(z)=\prod_\xi\frac{1-z/\xi}{1-\bar\xi z}
~~~

over the roots of $F$ inside the open disk with multiplicity. Use $f=1$ for an empty product. Set $G=(P C_n C_n^\top P^\top)^{1/2}$ and $U=G^{-1}P C_n$. The [finite matrix construction (3)–(5)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-finite-triangular-matrix-and-its-projected-determinant), including its [multiplicity argument](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound), gives

~~~math
        \det G=e^{-(n-D)H},\qquad UU^\top=I_D .
~~~

In fact the contracting evaluation and derivative vectors belong to the row space of $P$ by divisibility. This is the only vanishing condition used in that construction. The conclusion holds also with no contracting roots, when $G=I_D$. Each input $v\in[-1/32,1/32]^n$ admits signs $s$ with

~~~math
                     P(s-v)\in G[-2040\sqrt\sigma,2040\sqrt\sigma]^D .
~~~

The [projected cube estimate](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#volume-left-after-taking-residues) gives volume at least $400^{-D}$ for these projected inputs modulo $J$. All sublattices of $J$ have determinant at least one by optimality.

After this rounding, **replace the last $l$ signs arbitrarily**. This produces $e^{S(l)}$ distinct modular sign readings at each input, since $2x\ne0$. Write $U_l$ for the last $l$ columns of $U$ and $C_l$ for the length-$`l`$ matrix of $f$. The last $l$ columns of $P$ equal $G U_l C_l^{-1}$ by lower triangularity. Thus all the new projection errors belong to

~~~math
      G\left([-2040\sqrt\sigma,2040\sqrt\sigma]^D+
                          U_l C_l^{-1}[-2,2]^l\right).
~~~

We bound the volume using a single ellipsoid. With $\mathbb B_j$ the Euclidean unit ball, the sum in parentheses is contained in

~~~math
        \sqrt{2}\left(2040^2\sigma D I_D+
                    4l U_l C_l^{-1}C_l^{-\top}U_l^\top
               \right)^{1/2}\mathbb B_D .
~~~

Indeed the two input cubes fit in balls of radii $2040\sqrt{\sigma D}$ and $2\sqrt l$, and a product of two unit balls fits in a ball of radius $\sqrt2$ in the direct sum.

All singular values of $C_l$ are at most $e^H$ by the boundary modulus of $f$ and Parseval, and their product is one. Consequently the product of the singular values of $C_l^{-1}$ above one is at most $e^{lH}$. Since $U_l$ is a contraction, the same holds for $U_l C_l^{-1}$ by the singular value inequalities. Using $`\mathop{\mathrm{vol}}\mathbb B_D\le(C/\sqrt D)^D`$, the volume of the full error set is at most

~~~math
       e^{-(n-D)H+lH} C^D(\sigma+l/D)^{D/2}.
~~~

In the determinant bound one just uses $a_1+a_2 t^2\le(a_1+a_2)\max(1,t)^2$ on each singular value $t$, padding by zeros. For $l=0$ omit the tail term.

For each fixed modular sign reading all its projected signs agree modulo $J$. Thus one such reading accounts for at most this much projected input volume. Every projected input lies in at least $e^{S(l)}$ of the corresponding translates modulo $J$. Integrating these incidences and using the lower volume bound proves (2), absorbing $DH$ into $CD$.

## The entire early cost above the measure

We show

~~~math
                         B_u(n)-nH\ll X_0 .                            \tag{3}
~~~

Fix $\lambda=10^{-14}$. Let $l_0$ be the first width with nonzero minimizer at $\lambda$. It is at most $\lfloor n/3\rfloor$ by restriction from width $n$, since $b$ is sufficiently small. At $l=l_0-1$ the binary comparison gives $S(l)\ge l\lambda/48$. We have $H\le\sigma\le\lambda/96$ after decreasing the cutoff on $a$. Hence (2) gives

~~~math
                   X_0\ge l\lambda/96-CD-\tfrac D2\ln(1+l/D).
~~~

Using $\ln(1+t)\le\lambda t/96+C_\lambda$ and $D\ll X_0$ yields $l_0\ll X_0$. By the [early relation estimate (3)](one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#how-early-a-polynomial-suffices),

~~~math
             S\ge B_v(n)-(2+4\lambda)\lambda l_0,\qquad
                          v=\tfrac12\ln(1/(2\lambda))>u .
~~~

The cited application assumes order at least $n$, but this particular step uses only $x\ne0$, $3l_0\le n$ and $e^{n\lambda}<p$. Indeed the shifts use every coordinate at width $2l_0$, and the nonincreasing codimension at most $4\lambda l_0$ gives a consecutive tie by width $2l_0+4\lambda l_0$. The index in the saturation divides $p$ and is at most the determinant, hence is one, and the consecutive shifts give the required polynomial with unit end coefficients by Jensen. The general estimate there now applies. Monotonicity in the threshold proves (3).

## Choosing the polynomial

At threshold $u$ put $k=n-\mathop{\mathrm{rank}}M_n(u)\le D$. As before there is a width $n\le m\le n+k$ with equal codimensions at $m,m+1$. The lattice at $m$ is saturated since

~~~math
                   B_u(m)\le B_u(n)+(m-n)u<\ln p .
~~~

By the [consecutive shifts description](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) this lattice is generated by all fitting shifts of a primitive polynomial $F$ with $F(0)\ne0$, $F(x)=0\bmod p$ and degree $1\le d\le k$. Take its leading coefficient positive. It divides every row at width $n$ and threshold $\sigma$ by inclusion. Its log measure is at most $\sigma$ by Jensen and the nonzero minimizing lattice there, so the leading and constant coefficients have absolute value one. Thus all preceding estimates apply.

For each monic polynomial $Q$ write $E_Q(t)$ for the log volume of its first $t$ coefficient shifts minus $t\ln M(Q)$. This excess is nonnegative, nondecreasing and subadditive by orthogonalization and Jensen. We have

~~~math
       E_F(m-d)=B_u(m)-du-(m-d)H\le B_u(n)-nH+O(D).
~~~

As $m-d\ge n/2$, subadditivity and (3) give

~~~math
       \boxed{\displaystyle E_F(n)+D\ln(1/a)\ll S-nH=X_0 .}           \tag{4}
~~~

For this choice of $F$ the three excesses are in fact comparable,

~~~math
              S-nH\asymp E_F(n)\asymp B_u(n)-nH .                       \tag{4a}
~~~

Indeed [the recurrence upper bound (8) below](#an-upper-bound-from-the-recurrence-space) gives $X_0\le C(E_F(n)+d)$ since the remainder modulo $F$ determines the modular reading. Above we showed $E_F(n)\le 2(B_u(n)-nH)+O(D)$. Both degree errors are absorbed by (4) as $a$ tends to zero. This proves (4a) by (3). The choice of $F$ uses no power list.

## The sharper joint bound

For every $j$ let $G_j$ be the monic polynomial on the $j$-th powers of the roots of $F$, with maximum multiplicity in each fiber. These polynomials are integral by Galois invariance. Write $h_j=\ln M(G_j)\le jH$. Order the list $I$ arbitrarily, starting with $V=1$. At each $j$ put $J_j=\gcd(V,G_j)$, charge

~~~math
           r_j=\ln|\mathop{\mathrm{Res}}(V/J_j,G_j/J_j)|\ge0,
~~~

then replace $V$ by $`\mathop{\mathrm{lcm}}(V,G_j)`$. Write $V_I$ for the final polynomial, $h_I=\ln M(V_I)$ and $R_I=\sum_{j\in I}r_j$. In the pairwise coprime case $R_I$ is the sum of all pairwise log resultants.

**Theorem 2.** Put $s=|I|$, $d_I=\deg V_I$ and

~~~math
              U_I=\sum_{j\in I}\left(1+\frac{\ln j}{\ln(1/a)}\right).
~~~

If $sd\le n/16$, then

~~~math
   \boxed{\displaystyle
               S_I+2R_I\le nh_I+C X_0 U_I .}                          \tag{5}
~~~

This size restriction includes every $s\le1/a$ at sufficiently small $a$ by (4). Since $F$ divides $G_j(X^j)$, $G_j$ vanishes at $x^j$ modulo $p$. The vector of readings is therefore determined by the remainder modulo $V_I$.

Since $G_j$ divides $V_I$ we have $h_j\le h_I$. For each $j$ the [interleaving inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at block width $2n$ gives

~~~math
               E_{G_j}(n)\le E_F(2jn)+d h_j .
~~~

Indeed $G_j$ here is the first multiplicity layer at stride $j$ there and all other layers have nonnegative excess. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
            E_F(2jn)\ll(E_F(n)+d)\frac{\ln(2jn/d)}{\ln(n/d)}
                          \ll X_0\left(1+\frac{\ln j}{\ln(1/a)}\right).
~~~

Here $d/n\ll a$ by (4). For $Q$ of degree $d_Q\le n$ put $t(Q)=(n-d_Q)\ln M(Q)+E_Q(n-d_Q)$. The [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) telescopes over the list to give

~~~math
              t(V_I)+\sum_j t(J_j)+R_I\le\sum_j t(G_j).
~~~

Now $h_I+\sum_j\ln M(J_j)=\sum_j h_j$ by multiplicity. Since $\deg(J_j)\ln M(J_j)\le\deg(G_j)h_j$, the degree corrections on the individual factors can be discarded. Dropping the nonnegative excesses of the gcds gives

~~~math
   E_{V_I}(n-d_I)+R_I
        \le d_I h_I+\sum_j E_{G_j}(n)
        \le C X_0 U_I+2sd h_I .                                       \tag{5a}
~~~

When $h_I\le1$, this is $O(X_0 U_I)$ by (4). By [the recurrence upper bound (8) proved below](#an-upper-bound-from-the-recurrence-space),

~~~math
          S_I\le nh_I+C(d_I+E_{V_I}(n-d_I)) ,
~~~

which proves (5) in this case. When $h_I>1$ we can use $S_I\le n\ln2$. Then $4sd h_I\le n h_I/4$, so (5a) again proves (5).

Since $h_I\le H\sum_{j\in I}j$, (1) follows from (5) for these lists. Applying it to singletons and summing proves (1) with no size restriction.

## What near equality would force

Put $J=\sum_{j\in I}j$. By concavity of the logarithm,

~~~math
            U_I/J\le\frac{1+\ln(J/s)/\ln(1/a)}{J/s} .
~~~

Thus whenever $J/s$ is sufficiently large and $S_I\ge(1-\epsilon)JS$, inequality (1) gives $X_0\le2\epsilon S$. If also $sd\le n/16$, the same absorption in (5) yields

~~~math
  \boxed{\displaystyle
       \tfrac12 J X_0+n(JH-h_I)+2R_I
                   \le\epsilon JS .}                                   \tag{6}
~~~

All three terms are nonnegative. In particular, if $\epsilon\to0$, the ordinary log support and $nH$ are asymptotic, and the powered polynomials must keep asymptotically all their measure after both the fiber identifications and the least common multiple. A reconstruction from separate stride bounds alone would miss the second identification and the resultant charge.

In the other direction, if $X_0/S$ is bounded below by a positive constant, there is a fixed proportional saving over the elementary joint upper bound for all sufficiently large average exponents. If $H=o(a)$ then (1) gives $S_I=o(JS)$ as $J/s\to\infty$. Neither comparison proves a uniform gap in the remaining near-equality regime.

## An upper bound from the recurrence space

Here we prove the geometric estimate used in the joint bound. Let $Q$ be monic integral of degree $k\ge1$ with unit constant coefficient, $h=\ln M(Q)$ and $N\ge k$. Write

~~~math
       E=E_Q(N-k),\qquad
       r_i=|\ln|z_i||,\qquad
       L_i=\min(N,1/r_i)
~~~

for the roots $z_i$, with multiplicities and $1/0=\infty$. Let $V$ be the $k$ by $N$ matrix of remainders of the monomials modulo $Q$ in the power basis. The first $k$ columns are the identity. In particular $V$ has rank $k$. Let $Z$ be the orthogonal projection of $[0,1]^N$ to the row space of $V$, with volume measured in that space.

**Theorem 3.** With absolute implied constants,

~~~math
 \begin{aligned}
       \ln\mathop{\mathrm{vol}} Z
         &\le\tfrac12\sum_i\ln^+(L_i/k)
              +O\big(k(1+h+\ln(1+E/k))\big),
        \\ \tfrac12\sum_i\ln^+(L_i/k)&\le E+O(k(1+h)).
 \end{aligned}                                                       \tag{7}
~~~

Consequently the number $Y$ of binary remainders satisfies

~~~math
           \boxed{\displaystyle
            \ln Y\le Nh+2E+O\big(k(1+h+\ln(1+E/k))\big).}              \tag{8}
~~~

For example the factor two on $E$ cannot be decreased uniformly, by $Q=X-1$ and $N\to\infty$. The usual binomial estimate on the projection can incur a loss growing as $k\ln(N/k)$ even if $E$ remains bounded.

To see the consequence, add the half-open unit cube in the power basis at each remainder. Their disjoint union fits in $V[0,2]^N$. Its containing volume is $`2^k\mathop{\mathrm{vol}}(Z)\sqrt{\det(VV^\top)}`$. By [complementary minors (4)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality),

~~~math
             \tfrac12\ln\det(VV^\top)=(N-k)h+E .                      \tag{9}
~~~

Indeed the fitting coefficient shifts of $Q$ are an integral basis of the kernel. Their covolume equals that of the row lattice since the initial identity block makes the latter primitive. This proves (8) given (7).

### The radial contribution

Let $T$ denote multiplication by $X$ in the power basis modulo $Q$ and $b=\lfloor N/k\rfloor$. The first $bk$ columns of $V$ are the concatenation of $T^{jk}$ for $0\le j<b$. Put $T$ in complex upper triangular form by a unitary change of coordinates, also changing coordinates in each column block. Orthogonalizing the rows from last to first leaves the diagonal entries of each row in each block untouched. Thus

~~~math
                  \det(VV^\top)\ \ge\ \prod_i
                                 \sum_{j=0}^{b-1}|z_i|^{2jk}.
~~~

Factoring out the largest term from each sum contributes $(b-1)k h$ to the half-log. The remaining geometric sum is at least $c\max(1,L_i/k)$ with $c>0$ absolute by using the first terms after reversal if necessary. Since $N-bk<k$, comparison with (9) proves the second part of (7).

### Angular counts at the degree scale

Use angles $\theta_i$ in turns, and write $P_t$ for the Poisson kernel on the unit circle with Fourier coefficients $e^{-t|j|}$, interpreting $P_0$ as point mass. Put

~~~math
         \mu=\sum_i P_{r_i}(\cdot-\theta_i),\qquad
         m_i=k^{-1}(P_{1/k}*\mu)(\theta_i),\qquad R=N/k .
~~~

The local counts $m_i$ control how many modes may remain large near the same angle. We prove

~~~math
        \sum_i \ln^+\min(m_i,R)
                \ll k\big(1+h+\ln(1+E/k)\big).                         \tag{10}
~~~

We may assume $N\ge5k$, as otherwise (10) is immediate. From the [density estimate (4)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals) at width $N-k$, with the [weak limit for circle roots](../2026-12-18/removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound), there are a nonnegative density $\nu$ of mass $k$ and a nonnegative integrable function $w$ such that

~~~math
 \begin{gathered}
      \widehat\mu_j-\widehat\nu_j=2|j|\widehat w_j\qquad(j\ne0),
         \\ \sum_{j\ge1}|\widehat\nu_j|^2/j\ll E+k,\qquad
                \int w\ll(E+k)/N .
 \end{gathered}
~~~

Thus with $t=1/k$,

~~~math
   \|P_t*(\mu-\nu)\|_1\ll k(E+k)/N,\qquad
                 \|P_t*\nu\|_2^2\ll k(E+k).                            \tag{11}
~~~

For the first bound the convolution equals $-2(\partial_t P_t)\ast w$ and $`\|\partial_t P_t\|_1\ll1/t`$. Indeed the derivative is bounded by $`C/(t^2+\|\theta\|^2)`$ from the geometric series, where $`\|\theta\|`$ is distance to the nearest integer. For the second use Parseval and $j e^{-2tj}\ll k$.

Divide the circle into $k$ equal intervals. Write $m_B$ and $v_B$ for the masses of $P_t\ast\mu$ and $P_t\ast\nu$ on one interval $B$. By (11),

~~~math
         \sum_B m_B\min(m_B,R)
                    \le\sum_B v_B^2+2R\sum_B|m_B-v_B|
                    \ll E+k .                                         \tag{12}
~~~

This uses the Lipschitz constant $2R$ of $z\mapsto z\min(z,R)$ on the positive axis and Cauchy–Schwarz on each interval. For $\theta_i\in B$ we have

~~~math
              m_i\asymp m_B,\qquad
                \sum_{\theta_i\in B}(1+kr_i)^{-1}\ll m_B .            \tag{13}
~~~

Indeed every kernel $P_{t+r}$ varies by at most a constant factor within one interval, and the mass contributed there by a root in the interval is at least $c/(1+kr)$. These follow from $`P_s(\theta)\asymp s/(s^2+\|\theta\|^2)`$ for $0<s\le1$ and $P_s\asymp1$ for $s\ge1$.

Combining (12) and (13) gives $\sum_i \min(m_i,R)/(1+kr_i)\ll E+k$. Use concavity of the log on one plus these terms and $\sum_i\ln(1+kr_i)\le k\sum_i r_i=2kh$ by the unit constant term. This gives (10).

### Effective lengths of recurrence subspaces

Define numbers

~~~math
       T_i=\min\left\{R,\quad
         \max(1,1/(kr_i))(1+kr_i)^2\max(1,m_i)\right\}.
~~~

In particular $T_i=R$ for a root on the circle. By (10),

~~~math
      \sum_i\ln T_i\le\sum_i\ln^+(L_i/k)
                  + O\big(k(1+h+\ln(1+E/k))\big).                     \tag{14}
~~~

For $T\ge1$ let $W_T$ be the real recurrence subspace associated to just the roots with $T_i\le T$. Over the complex numbers use the vectors $(j^a z_i^j)_{0\le j<N}$ for each distinct selected root and $0\le a$ less than its multiplicity. The selection preserves conjugation and multiplicities. These spaces have dimension equal to the number of selected roots with multiplicities, by polynomial interpolation with derivatives on the first $k$ columns. They are nested and $W_R$ is exactly the row space of $V$, since evaluation with derivatives annihilates all multiples of $Q$.

The key estimate is

~~~math
           \|v\|_1\ll\sqrt{kT}\,\|v\|_2
                          \qquad(v\in W_T).                             \tag{15}
~~~

It is automatic for $T\ge R$. For $1\le T<R$ all selected roots are strictly off the circle. The sum of the Poisson kernels at the original radii of the selected modes satisfies

~~~math
        \sup_\theta \sum_{i:T_i\le T}P_{r_i}(\theta-\theta_i)
                                  \ll kT .                             \tag{16}
~~~

Here is the estimate interval by interval. For $B$ as in (13), set $`s=k\mathop{\mathrm{dist}}(\theta,B)`$. The kernel bounds used in (13) give

~~~math
        P_{r_i}(\theta-\theta_i)
         \ll\frac{k\max(1,1/(kr_i))(1+kr_i)}{1+s^2}
         \le\frac{kT}{(1+s^2)(1+kr_i)\max(1,m_i)}
                       \qquad(\theta_i\in B,\ T_i\le T).
~~~

For $kr_i\le1$ use the height at the center and the inverse-square bound away from the interval. For $kr_i\ge1$ use the inverse-square bound with numerator $r_i$, or the constant bound when $r_i\ge1$. By (13) the sum on this interval is $O(kT/(1+s^2))$, proving (16). The same estimate holds on reflecting all angles.

We supply the sequence argument from (16). Consider first only modes $z_i$ inside the disk. Extend a linear combination to all indices $j\ge0$, with coefficients $c_j$ and generating function $f(z)=\sum_{j\ge0}c_jz^j$. Write $b$ for the number of these selected modes with multiplicity. Then

~~~math
       f(z)=A(z)/D(z),\qquad
       D(z)=\prod_i(1-z_i z),\qquad \deg A\lt b .
~~~

On $|z|=1$ set $B(z)=z^b\overline{D(z)}/D(z)$. This is a finite Blaschke product whose angular argument derivative is the sum of the Poisson kernels at the reflected angles. Put $g(z)=z^{-1} B(z)\overline{f(z)}$ there. Its numerator over $D$ is $z^{b-1}\overline{A(z)}$, so it too has only nonnegative frequencies. Write $\mathcal D=(2\pi i)^{-1}d/d\theta$ at $z=e^{2\pi i\theta}$. The product rule and Parseval give

~~~math
     \sum_{j\ge0}j|c_j|^2
          \le \int\bar f\,\mathcal D f+\int\bar g\,\mathcal D g
          = \int(\bar B\,\mathcal D B-1)|f|^2
          \ll kT\sum_{j\ge0}|c_j|^2 .
~~~

In the equality the derivative on $\overline f$ cancels the integrated derivative on $f$. Both summands on the left of the equality are nonnegative. The same moment bound applies after discarding any initial segment, since the modes are preserved under shifting.

It follows that after $b_0=\lceil C kT\rceil$ indices the remaining two-norm is at most one quarter of the original, for a sufficiently large absolute $C$. Iterating and summing absolute values in blocks of this length gives an infinite one-norm at most $C'\sqrt{kT}$ times the infinite two-norm. Modes outside the disk give exactly the same assertion from the other end by reversal, since reversal gives polynomial multiples of reciprocal powers.

For $N<2b_0$ ordinary Cauchy–Schwarz gives (15). Otherwise split a vector into its inside and outside components. If their respective infinite two-norms are $a_1,a_2$, the norm of the sum on the first $b_0$ indices is at least $`\sqrt{15/16}\,a_1-a_2/4`$, and on the last $b_0$ it is at least $`\sqrt{15/16}\,a_2-a_1/4`$. Thus $`a_1+a_2\ll\|v\|_2`$, proving (15).

### Volume by successive orthogonal projections

Group the $T_i$ by $j=\lceil\log_2 T_i\rceil\ge0$. Write $b_j$ for the group sizes and take the corresponding successive orthogonal differences of $W_{2^j}$, starting from the zero space. Their dimensions are $b_j$. By (15), the projection of the centered unit cube to each difference is contained in a ball of radius $C\sqrt{k2^j}$. Hence

~~~math
 \ln\mathop{\mathrm{vol}}Z\le
       C k+\tfrac12\sum_{j:b_j>0} b_j\ln(k/b_j)
              +\tfrac12\sum_i\ln T_i .
~~~

For any $0<\epsilon\le1$, comparing the probabilities $b_j/k$ with weights proportional to $e^{-\epsilon j}$ bounds the entropy term without the factor $1/2$ by

~~~math
         k\ln(2/\epsilon)+\epsilon\sum_j j b_j .
~~~

By (14) and the radial estimate, $\sum_j j b_j\ll E+k(1+h)$. Take $\epsilon=k/(k+E)$. This proves (7) and completes the recurrence estimate.
