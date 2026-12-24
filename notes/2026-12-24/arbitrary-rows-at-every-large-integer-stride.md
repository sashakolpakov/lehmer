# Arbitrary rows at every large integer stride

## All strides on a minimizing multiplier

Let $p$ be an odd prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ of order at least $n$. All positions are integers in $[0,n)$. Write

~~~math
 \begin{aligned}
  X_J&=\sum_{i\in J} B_i x^i,\qquad
  D_J=-\ln\left(\frac1p\sum_{\xi\bmod p}
                      \prod_{i\in J}|\cos(\pi\xi x^i/p)|\right),
  \\ S_J&=\ln|\mathop{\mathrm{supp}} X_J|\ge-\ln\max_y\Pr(X_J=y)\ge D_J ,
 \end{aligned}
~~~

using independent fair bits. Fix $v=1/8$ and use the cost

~~~math
    C(x)=\min_{M\subseteq\Lambda(x)}
          \left(\ln\det M+v(n-\mathop{\mathrm{rank}} M)\right),\qquad
    \Lambda(x)=\left\{z\in\mathbb Z^n:\sum_{i=0}^{n-1}z_i x^i=0\bmod p\right\}.
~~~

Here $\det$ is covolume in the span and $\det 0=1$. The [binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) at $\ln\sqrt 2$, and concavity in the price between zero and $\ln\sqrt2$, give

~~~math
             \frac{v}{2\ln\sqrt2}S_{[0,n)}
                     \le C(x)\le48 S_{[0,n)} .
~~~

Thus a uniform positive lower bound on the minimum of $C(x)/n$ at each prime would suffice for the ordinary problem.

**Theorem.** Fix $`0<\eta<1`$ and take any $x$ minimizing $C(x)$ at this prime among the eligible multipliers. Put $`Z_n=\ln n/\ln\ln n`$. At every sufficiently large $n$, take **any integer** $n^\eta\le q\le n$, any $m$ residue classes modulo $q$, $1\le m\le q$, and any nonempty set $J$ of positions in those classes. Then

~~~math
 \boxed{\displaystyle
          \frac{D_J}{|J|}\ge
               c_\eta\frac{\ln(2m)}m\min(\sqrt m,Z_n).}              \tag{1}
~~~

When $m\to\infty$ with $`\sqrt m\le \eta Z_n/100`$ one has

~~~math
         \frac{D_J}{|J|}\ge
                  \left(\frac1{2\sqrt2}-o(1)\right)
                         \frac{\ln m}{\sqrt m}.                       \tag{2}
~~~

The [larger gain (9)](#a-larger-gain-above-the-square-root-range) below improves (1) when $m$ grows faster than $`Z_n^2`$. All powers of two in the stride range qualify. The [earlier proof](a-square-root-bound-on-arbitrary-rows-at-a-large-stride.md#the-bound-at-every-prime) used prime strides and allowed exceptions.

**All multipliers.** For arbitrary eligible $x$ there is one integer $1\le a\le n$ such that (1) and (2) hold at every stated stride whenever, separately for each $`0\le r<a`$, the sites $i=r+aj$ in $J$ use at most $m$ classes of $j$ modulo $q$. In particular one can select any $m$ whole blocks of length $a$ per period $aq$, using a common pattern of allowed blocks and arbitrary further erasures. For ordinary individual positions at stride $q$ the same conclusions hold whenever $q/\gcd(q,a)\ge n^\eta$, since one class of $i$ gives at most one class of $j$ modulo $q/\gcd(q,a)$. If $m$ exceeds this smaller modulus, use every class there. The right sides of (1) and (9) with their common logarithmic factor decrease in this range, and (2) uses fewer classes than the smaller modulus.

## Lifting the labels without a primality assumption

Let $\alpha$ be a nontorsion algebraic unit, $q\ge2$, $\beta=\alpha^q$ and $`b_j=\ln M(\alpha^j)`$. Let $U$ be a nonzero admissible row space over $K=\mathbb Q(T)$ on $t$ distinct labels in $[0,q)$. Thus $`\sum_i v_i(\beta)\alpha^i=0`$ for every polynomial row $v\in U$. Write $W$ for its bilinear annihilator, $d=\dim W$ and $h=h(W)=h(U)$ for the height from primitive maximal minors. Set $Y=1+h+\ln(d+1)$.

Choose $d$ pivot labels $D$ of $W$ with primitive minor $`P_0(\beta)\ne0`$, an anchor $`i_0\in D`$ and an extra label $`i_*\notin D`$. As in the [prime-stride proof](lifting-a-small-system-of-row-relations-to-powers-of-one-function.md#compress-the-pivots-and-one-extra-label), the specialized space contains the column of the $\alpha^i$. Write $`P_{il}/P_0`$ for the coefficients expressing the $i$-th entry of a column from the pivots $l\in D$. The numerators are zero or signed primitive minors.

Suppose an integer $k$ satisfies the following conditions with $g=\gcd(k,q)$, $Q=q/g$ and some $4\le s\le Q$,

~~~math
 \begin{gathered}
     Q>1,\qquad b_Q>8QY/\sqrt s,
     \\ r_l\equiv (k/g)(l-i_0)\pmod Q,\qquad
       |r_l|\le Q/s \quad(l\in D\cup\{i_*\}).
 \end{gathered}                                                       \tag{3}
~~~

**Lift.** Then over the algebraic closure $W$ contains a column

~~~math
      (B^{j_i}w^{m_i})_i,\qquad B^f=T,\qquad f\mid q ,               \tag{4}
~~~

where $w$ has no positive power equal to an integral power of $B$, and within each group of equal $`m_i`$ the $`j_i`$ are distinct modulo $f$. Here $`j_i,m_i`$ are integers. By the [bound for repeated exponents](repeated-exponents-in-a-column-of-algebraic-powers.md#the-bound-with-a-fractional-power-of-the-parameter), for every fixed $\delta>0$,

~~~math
 \left.
 \begin{gathered}
       \binom{d+1}2\le(1-\delta)t,\qquad h\le tu,\qquad
       u\to0,\quad t\le u^{-C}\quad(C\text{ fixed})
 \end{gathered}\right\}
 \quad\Longrightarrow\quad\text{(3) is impossible eventually}.       \tag{5}
~~~

Indeed (4) would first give log measure at most $u/\delta$ for the minimal polynomial of $w$ over $\mathbb Q(B)$, and then $t\le\binom{d+1}2$.

To prove the lift introduce $S$ with $S^g=T$ and take $`1\le a_0<Q`$ inverse to $k/g$ modulo $Q$. Write $`l-i_0=a_0r_l+Qe_l`$ on the indicated labels. Form

~~~math
 \begin{aligned}
 R_i(S,Z)&=\sum_{l\in D} P_{il}(S^g) S^{e_l} Z^{r_l},
 \\ G(S,Z)&=R_{i_*}(S,Z)-P_0(S^g) S^{e_{i_*}} Z^{r_{i_*}} .
 \end{aligned}
~~~

The column $`R_i/P_0`$ is in the extended $W$ and at $`(S,Z)=(\alpha^Q,\alpha^{a_0})`$ its entries are $`\alpha^{i-i_0}`$. Thus $G$ vanishes there. Even if the $Z$ exponents repeat, $G$ is a nonzero polynomial up to monomials. Indeed equal $`r_l`$ give distinct $`e_l`$ modulo $g$, by the distinct original labels, so the extra term cannot cancel. Its log measure is at most $h+\ln(d+1)$ since the substitution $T=S^g$ preserves the circle mean.

Choose an irreducible integral Laurent factor $P$ vanishing at that point. Since $`m(P)\le Y<b_Q`$, it must have positive $Z$-degree $`e\le2Q/s<Q`$ after a monomial shift. Take a root $z$ with simultaneous specialization $S\to\alpha^Q$, $`z\to\alpha^{a_0}`$ as [limits of embeddings](one-step-for-all-small-algebraic-relations-at-a-prime-stride.md#simultaneous-choices-of-roots). All $`c_i=R_i(S,z)/P_0(S^g)`$ are nonzero.

For each $i$, take $1\le l\le L=\lfloor\sqrt s\rfloor$ with $`l(i-i_0)=a_0 p_i+Q\nu`$ and $`|p_i|\le Q/L`$, by one-dimensional approximation. Exactly as in [the separate resultant estimate](lifting-a-small-system-of-row-relations-to-powers-of-one-function.md#a-separate-approximation-for-each-remaining-coordinate),

~~~math
                  c_i^l=S^\nu z^{p_i}.
~~~

Indeed $`R_i^l-P_0(S^g)^l S^\nu Z^{p_i}`$ vanishes at the specializing pair, has exponent span at most $4Q/\sqrt s$ in $Z$ and log coefficient norm integral at most $LY$ if nonzero. A nonzero resultant with $P$ would have log measure between $`b_Q`$ and $6QY/\sqrt s$. These estimates do not require distinct $`r_l`$.

Let $\Gamma$ be the multiplicative group generated by $S,z$ and all $`c_i`$. Every word has a well-defined integer exponent under specialization to powers of $\alpha$. Thus $\Gamma$ has no torsion since a root of unity tending to one under embeddings is one. Its rank modulo $S$ is at most one by the power identities, and is exactly one. In fact $z^l=S^j$ for $l>0$ would give $`la_0=Qj`$, and taking norms to $\mathbb Q(S)$ and orders at zero gives $l\mid ej$, forcing $Q\mid e$.

The elements with some positive power in $\langle S\rangle$ form a saturated subgroup of rank one in $\Gamma$. Choose a generator $B$ with $S=B^a$, $a>0$. Its specialization gives $a\mid Q$, hence $B^f=T$ with $f=ga\mid q$. The quotient by $B$ is free of rank one. Lift a generator $w$ and write $`c_i=B^{j_i}w^{m_i}`$. If the two indices of any tie had equal $`j_i`$ modulo $f$, the ratio of the entries would be an integral power of $T$. This contradicts distinctness of the labels after specialization and proves (4).

## A lattice estimate with all divisors available

Take a nontorsion algebraic unit with

~~~math
              b_j/j\gg(\ln n)^{-3}\qquad(j\mid q),                 \tag{6}
~~~

with an absolute implied constant, $n^\eta\le q\le n$. On any finite set of integer positions $J$ in $m$ labels modulo $q$, every positive-rank lattice of integer relations among the $\alpha^i$ satisfies (1) and (2) with the left side replaced by log covolume per rank.

We give the differences from [the prime-stride lattice proof](a-square-root-bound-on-arbitrary-rows-at-a-large-stride.md#a-lattice-bound-at-a-unit). For a violation set $`u=c\ln(2m)\min(\sqrt m,Z_n)/m`$, either with $c\to0$ in (1) or fixed $`0<c<1/(2\sqrt2)`$ in the range of (2). Then $u\to0$ and $`mu=O((\ln n)^2)<b_q`$. Minimize log covolume plus $u$ times codimension and apply the [polynomial module estimate (5)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#the-cost-of-a-common-system-of-polynomial-relations). As there, descending to a space with every quotient of height cost at most $u$ per dimension and discarding unused labels gives a nonzero admissible space with

~~~math
          1\le d\lt t\le m,\qquad
                 d\ln(1/(2u))\le2h\le2u(t-d).                        \tag{7}
~~~

The estimate uses only $`mu<b_q`$, so applies to composite $q$ as well. Consequently $m,t\to\infty$, $t\le u^{-3}$ eventually and $`d\le(4+o(1))c\min(\sqrt m,Z_n)`$. In either argument $`d\le\eta Z_n/40`$ eventually.

Take $s=\lceil(\ln n)^{12}\rceil$. Simultaneous approximation in the $d$ differences from the anchor gives $1\le k\le s^d$ with absolute signed residues of $`k(l-i_0)`$ at most $q/s$ modulo $q$. Indeed partition $[0,q)^d$ into $s^d$ equal boxes and use the residue vectors for multipliers $0,\ldots,s^d$. Since $s^d\le q^{1/2}$ eventually, $Q=q/\gcd(k,q)\ge\sqrt q$. Division by $g$ gives precisely the residues in (3). Now $Y=O((\ln n)^2)$ and (6) implies (3).

By (5) we must have $d\ge(\sqrt2-o(1))\sqrt t$. Inserting this in (7) and using $\ln(1/(2u))\ge(1/2-o(1))\ln m$ gives $u\ge(1/(2\sqrt2)-o(1))\ln m/\sqrt m$, impossible in either argument. This proves the lattice bounds.

## Removing every exceptional stride

Take a largest-rank minimizer $M$ of $C(x)$. If $C(x)=nv$, every nonzero lattice on every subset has log covolume per rank at least $v$ by padding. Otherwise use [the common lattice at price one eighth](a-square-root-bound-on-arbitrary-rows-at-a-large-stride.md#one-lattice-for-all-subsets-at-the-prime) to obtain a unit $\alpha$ of degree $`d_0<n`$ with $H=\ln M(\alpha)\le v$ reducing to $x$. It is nontorsion. All minimizing lattices at prices at most $v$ on every subset at the prime are relations at $\alpha$. The converse inclusion of kernels from the unit to the prime is automatic, so the minima are equal.

Write the minimal polynomial of $\alpha$ as $F(X^a)$ with $a$ maximal and put $\gamma=\alpha^a$. Then $\gamma$ has log measure $H$, degree $`d_0/a`$ and exponent gcd one. For each $j\ge1$, the [cyclotomic containment](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment) gives

~~~math
              \mathbb Q(\gamma)\subseteq
                  \mathbb Q(\gamma^j)\mathbb Q^{\mathrm{ab}} .
~~~

Consequently the degree of $\gamma^j$ over $\mathbb Q$ is at least the degree of $\gamma$ over $\mathbb Q^{\mathrm{ab}}$. Since absolute logarithmic height scales by $j$, the [relative degree estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives

~~~math
   \frac{\ln M(\gamma^j)}j
      \ge [\mathbb Q^{\mathrm{ab}}(\gamma):\mathbb Q^{\mathrm{ab}}]\,
                 \frac{H}{\deg\gamma}
      \gg (\ln n)^{-3}.                                               \tag{8}
~~~

This is (6) simultaneously for every stride at $\gamma$. The powers $1,\alpha,\ldots,\alpha^{a-1}$ are independent over $\mathbb Q(\gamma)$, so the relation lattice at $\alpha$ is an orthogonal direct sum over $r$ of the relations at $\gamma$ on the lists of $j$ in $i=r+aj$. A lower bound on log covolume per rank passes to this direct sum by projecting to one component and taking the kernel. Projection can only decrease the volume of the orthogonal quotient. This gives the arbitrary multiplier assertion for relation lattices by equality of the minima at all prices up to $v$.

For clarity, the [strict prefix argument](../2026-12-22/whole-blocks-at-every-stride-on-one-prime-cycle.md#single-positions-at-every-minimizing-multiplier) works here without any smallness assumption beyond $`C(x)<nv`$. If $a\ge2$, then $y=x^a$ is eligible. Otherwise $\gamma^l-1$ for some $`1\le l<n`$ has nonzero integer norm divisible by $p$, but the log absolute norm is at most

~~~math
                 (d_0/a)\ln2+lH\le(n-1)(\tfrac12\ln2+v)<\ln p .
~~~

Write $`C_j(y)`$ for the same price-$`v`$ cost on the first $j$ powers of $y$. The direct sum and equality of minima yield $`C(x)=\sum_{r=0}^{a-1}C_{m_r}(y)`$ for the lengths $`m_r`$ of the $a$ lists. For the separate lists this follows by transferring on that mask and cancelling the common factor $x^r$. The increments of $`C_j(y)`$ are nonincreasing by [submodularity on translates](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier), with first increment $v$. Hence $`C_n(y)/n\le C(x)/n<v`$, and every shorter nonempty prefix has strictly greater average cost than $`C_n(y)/n`$. Equality would force all increments equal. Since $`1\le m_r<n`$, this gives $`C_n(y)<C(x)`$, contrary to minimality. Thus $a=1$ at every minimizer in this case.

Finally apply the [absolute Fourier estimate (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) at the prime. A lattice lower bound $u\to0$ gives $`D_J\ge(1-o(1))u|J|`$. For (1) choose the constant small enough that the comparison factor stays at least $1/2$ throughout. This completes the proof.

## A larger gain above the square root range

In (1) one can in fact replace $`\min(\sqrt m,Z_n)`$ by

~~~math
 \boxed{\displaystyle
     F_n(m)=\min\left(\sqrt m,\ Z_n\ln(2+m/Z_n^2),\ \ln n\right).}     \tag{9}
~~~

This applies both to all the individual strides at a minimizing multiplier and to the block formulation at any multiplier. In particular, fix $\epsilon>0$. For $(\ln n)^{2+\epsilon}\le m\le q$, each complete period contributes at least $`c_{\eta,\epsilon}\ln n\ln m`$ to the lower bound for the log count, uniformly over the chosen rows.

By the transfer above it suffices to prove the lattice estimate at a unit satisfying (6). Suppose we have strict violations at price

~~~math
                  u=c\,F_n(m)\ln(2m)/m,\qquad c\to0 .
~~~

Then $`mu=O((\ln n)^2)<b_q`$. As before we have (7), $t\to\infty$, $t\le m\le u^{-3}$ and $\ln(1/(2u))\ge(1/2-o(1))\ln m$. By Jensen on a relation lattice in order of increasing leading degrees, the log measure $H$ of the unit is at most its log covolume per rank, hence $`H<u`$. Using (6) at $j=1$, this also gives $m\ll(\ln n)^5$. In particular $\ln m\ll\ln\ln n$ and

~~~math
     h\le mu\ll (\ln n)\ln\ln n\le(\ln q)^{3/2}
          \quad\text{eventually},\qquad
     d\le (4+o(1))c\,\frac{t}{m}F_n(m)=o(F_n(t)).
~~~

Here we used that $`F_n(x)/x`$ is nonincreasing. The height bound follows for large $n$ because $(\ln n)\ln\ln n=o((\ln q)^{3/2})$.

The unit is reciprocal for small enough $H$. Indeed normalize the minimal polynomial and its reciprocal to constant term one. Divide each by their common outer factor with positive constant term, obtained by reflecting all inside roots to the exterior and matching boundary modulus. The two quotients have modulus one on the circle after cancellation, and common constant term $e^{-H}$. If the polynomials differ, the first differing Taylor coefficients of the quotients differ by at least $e^{-H}$ by integrality, but at most $2\sqrt{1-e^{-2H}}$ by Parseval. This is impossible as $H\to0$.

Put $Z=(\ln q)/\ln\ln q$, comparable with $`Z_n`$ up to constants depending only on $\eta$. If $t\ge2Z^2$, apply the [logarithmic rank bound](low-dimensional-sections-and-a-logarithmic-rank-bound.md#the-estimate-for-an-arbitrary-integer-stride) with $B=4$ since $`b_q/q\gg(\ln n)^{-3}`$. It gives $`d\gg Z\ln(2+t/Z^2)\gg_\eta F_n(t)`$, a contradiction. Otherwise $d=o(\sqrt t)$, which gives $`d=o(Z_n)`$ as well. The same simultaneous approximation with $s=\lceil(\ln n)^{12}\rceil$ now gives (3). Since $\binom{d+1}2=o(t)$, this contradicts (5). This proves (9).

At $m=q$ this still gives a vanishing rate. Uniform exponential growth on the full word remains open.
