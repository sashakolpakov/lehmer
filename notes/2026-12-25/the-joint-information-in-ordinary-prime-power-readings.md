# The joint information in ordinary readings at prime exponents

## How much information the congruences share

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with minimal polynomial $P$. Assume no two distinct conjugates have root-of-unity ratio. Write $P_q$ for the polynomial on their $q$-th powers, $H=\ln M(P)$, and

~~~math
        J=\ln d,\quad \ell=\ln J,\quad Z=J/\ell,\qquad
        Y=\tfrac43 Z^2\ln Z .
~~~

Use **one** random polynomial $B=\sum_{i=0}^{n-1}b_i T^i$ of independent fair bits. For distinct primes $q$ in a finite set $\mathcal P$ and a common integer depth $m\ge1$, form

~~~math
       X_m=B\bmod P^m,\qquad Y_q=B\bmod P_q,\qquad
           U=(Y_q\bmod q^m)_{q\in\mathcal P}.
~~~

The last reduction is coefficientwise on the remainder. In a finite field the ordinary readings will be the sums at the multipliers $x^q$. Since $P_q\equiv P\bmod q$, the tuple $U$ is a function of $X_m$ and also of the joint ordinary readings $(Y_q)_q$. The [single-prime information estimate](../2026-12-23/binary-min-entropy-modulo-small-ideals-and-the-frobenius-congruences.md#frobenius-and-the-shared-information) left open how much one loses by adding the separate contributions. We give a joint count, including a range where the loss is negligible and a shorter regime where its leading value can be positive.

Write $\mathcal D$ for the log support, Shannon entropy or minus the log of the largest atom, always in nats. Put

~~~math
                A=d\sum_{q\in\mathcal P}\ln q .
~~~

The ambient log size for $U$ is $m A$. Fix $0<a<b<1$ and take $\mathcal P$ to be all primes in $[aY,bY]$, so $A\sim (b-a)dY$. All asymptotics let $d\to\infty$.

**Theorem 1.** Suppose $H\sim9/(4Z^3)$ and $nH/A\to t$ with $0<t<\infty$. For $m=o(Z)$,

~~~math
           \boxed{\displaystyle
              \mathcal D(U)=m\min(nH,A)+o(mA).}                       \tag{1}
~~~

For $m/Z\to z>0$ set $c=4(b-a)/3$, $s=\min(1,t)$. Then

~~~math
 \boxed{\displaystyle
     \frac{\mathcal D(U)}{dZ^3\ell}\ \ge
             \ c s v-\tfrac12 v^2-o(1),\qquad v=\min(z,c s).}           \tag{2}
~~~

The lower bounds hold for longer words as well by conditioning on the extra bits for the largest atom. In particular take **all primes through $Y$**, depth $m=\lfloor Z\rfloor$ and $nH\ge d Y$. Then

~~~math
         \mathcal D(U)\ \ge\ (5/6-o(1))dZ^3\ell
                       =(5/8-o(1))\,m d\sum_{q\le Y}\ln q .           \tag{3}
~~~

Indeed one may restrict the output to any fixed interior interval and use the first $\lfloor A/H\rfloor$ bits there before sending $a$ to zero and $b$ to one. For $m=o(Z)$ the same argument gives the full fraction $1-o(1)$ under $nH\ge dY$.

**Theorem 2.** Fix $C>0$. For $H\le C/Z^3$, arbitrary prime sets with $\sum_{q\in\mathcal P}\ln q\le C Y$, and $1\le m\le C Z$, we have

~~~math
       \boxed{\displaystyle
          0\le m A-\mathcal D(U)\ll_C d m^2\ell/Z
          \quad\text{if}\quad
               n\ge C_1(dJ+m A) Z^3\ell .}                           \tag{4}
~~~

Here $C_1$ depends only on $C$. In particular at $n\ge 3dJ^6$ this handles all prime lists through $Y$ and the full depth $m\asymp Z$, with a relative error $O_C(Z^{-2})$ for that complete list. The same lower bound is valid with $m A$ replaced throughout (4) by the log size of **any finite quotient ring** of $\mathbb Z[T]/(P^m)$ of log size at most $C^2d ZY$, and $U$ replaced by the reading there.

These are statements about a small-measure regime. They do not assert the existence of a sequence of units in that regime.

## The readings in one prime cycle

Suppose $P(x)=0$ modulo a prime $p$, where $p>2^{n-1}$ and $x$ has order at least $n$. For all $q\in\mathcal P$ suppose

~~~math
              n q H+d\ln n<\ln p,\qquad nH+md\ln n<\ln p .            \tag{5}
~~~

These hold eventually in the regimes above when $q\le Y$. Then $U$ is a common function of two finite vectors,

~~~math
       \left(\sum_{i=j}^{n-1}\binom ij b_i x^{i-j}\right)_{0\le j\lt m},
          \qquad
       \left(\sum_{i=0}^{n-1} b_i x^{qi}\right)_{q\in\mathcal P},
                            \qquad \text{all modulo }p.               \tag{6}
~~~

In particular their mutual information is at least the lower bounds in (1)–(4). At $m=1$ the first vector is just the **ordinary sum at $x$**. If $nH/A\to t\le1$ in Theorem 1, the second vector determines that ordinary sum up to conditional Shannon entropy $o(nH)$. In fact each value of the second vector is consistent with at most $\exp(o(nH))$ different ordinary sums, by the fiber estimate below.

To see the transfer, a difference polynomial of two words with the same second vector vanishes at $x^q$ modulo $p$. If nonzero at $\alpha^q$, its absolute norm is at least $p$ by reduction, and at most $\exp(n qH+d\ln n)$. Thus it must vanish at $\alpha^q$, whose minimal polynomial is $P_q$ by the conjugate hypothesis. For the first vector the same argument uses the Hasse derivative of order $j$ at $\alpha$, whose absolute norm if nonzero is at most $\exp(nH+(j+1)d\ln n)$. This proves divisibility by $P^m$ over the integers. The converse reductions are immediate.

## A finite bound with all powers of one polynomial

Take any $P$ as above, even allowing torsion ratios, and any finite quotient $Q$ of $R_m=\mathbb Z[T]/(P^m)$. Let $U$ now denote $B$ in $Q$. For $0\le j\le m$ set

~~~math
       \mu_j=\ln|P^j Q|,\qquad f=md,\qquad
       D_j(w)=\ln\mathop{\mathrm{vol}}_{\rm span}
            (P^j,TP^j,\ldots,T^{w-jd-1}P^j).
~~~

The volume is the Euclidean volume of the parallelepiped of coefficient rows, with $D_0(w)=0$. Let $A_m$ be minus the log maximum probability of $X_m$. Assume $n\ge2f$ and put

~~~math
       T_*=\min_{0\le j\le m}(D_j(n)+\mu_j),\qquad
       R=f\ln(\mathrm e n/f)+(f/n)D_m(n).
~~~

We claim

~~~math
 \begin{aligned}
  \ln\max_y\#\{X_m\text{ values over }U=y\}
                        &\le D_m(n)-T_*+O(R),
      \\ T_*-(D_m(n)-A_m)-O(R)
                        &\le\mathcal D(U)\le T_*+O(R).
 \end{aligned} \tag{7}
~~~

Here the same $`T_*`$ works for the entire quotient, regardless of the number of its factors.

### A common metric for the layers

Use the integral power basis of $R_m$. For $n\le w\le n+f$ let $V_w$ have columns the first $w$ powers of $T$ in this basis and $B_w=V_w V_w^{\mathsf T}$. Use the metric $B_w^{-1}$. The [complementary minor identity](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives $\tfrac12\ln\det B_w=D_m(w)$, with the corresponding identity $D_j(w)$ after projection to $R_j$.

Let $I=\ker(R_m\to Q)$. At each width take a greatest-rank maximizer of $-\ln\det_w K$ over sublattices $K\subseteq I$, with the zero lattice allowed. Write $F_w$ for the maximum. Both the identity and multiplication by $T$ contract from one width to the next since each carries the defining columns into a subset of the next columns. Thus both send a maximizing lattice into the next one by the [two-contraction argument](../2026-12-19/all-ideals-at-a-single-slow-binary-word.md#the-contribution-of-an-invariant-subspace). Indeed any orthogonal quotient of the source lattice by a primitive sublattice has determinant at most one by optimality. A nonzero sublattice of the projection of $I$ off the next maximizing span has determinant strictly greater than one by adjoining lifts and using the rank rule. A contraction cannot take the former onto the latter. Maximality also gives saturation in $I$.

Hence at some $w$ from $n$ through $n+f$ the rational span is invariant under $T$, since otherwise the rank would increase beyond $f$. It must be the ideal $(P^j)$ over $\mathbb Q$ for some $j$, by irreducibility. Its integral intersection is $P^jR_m$ by monic division. Intersecting with $I$ adds log index $\mu_j$. The quotient metric on $R_j$ has inverse matrix given by projecting $B_w$ on both sides by the remainder map. Taking the covolume ratio gives

~~~math
      F_n\le F_w=D_m(w)-D_j(w)-\mu_j
                  \le D_m(n)-T_*+O((f/n)D_m(n)).
~~~

For the last comparison $D_j$ is nondecreasing by the unit leading coefficient, and the successive log lengths for $D_m$ are nonincreasing by shifting the preceding trial. There are at least $n/2$ shifts at width $n$.

Differences in a fiber lie in $I$ and have norm at most $\sqrt n$ in the initial metric, since $B_n^{-1/2} V_n$ has orthonormal rows. A ball of this radius in dimension $f$ is covered by $\exp(O(f\ln(\mathrm e n/f)))$ balls of radius $\sqrt f$ by volume comparison. Subtract one point in each occupied ball. The [Gaussian bound at threshold zero](../2026-12-19/guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) bounds the remaining log count per ball by $F_n+O(f)$, using a sufficiently small fixed Gaussian width on points of norm at most $2\sqrt f$. This proves the first line of (7), and multiplying the maximum atom of $X_m$ by that count proves the lower bound.

For the upper bound there are at most $\exp(D_j(n)+O(f\ln(\mathrm e n/f)))$ different remainders modulo $P^j$. Indeed their unit cells are disjoint and lie in the image of a ball of radius $2\sqrt n$ in the column metric, since the first $jd$ columns form the power basis. The volume bound for the Euclidean ball gives the estimate, also immediate at $j=0$. Each such remainder allows at most $|P^jQ|$ answers. Minimize in $j$ to finish (7).

### Recovering ordinary sums from a chosen list of powers

There is a useful variant for the actual scalar readings, with **no hypothesis on the extra factors of the resultants**. Allow any finite set $I$ of integers $t>1$, and put

~~~math
       F=\prod_{t\in I}P_t,\qquad
       L=\ln|\mathop{\mathrm{Res}}(P,F)|,\qquad
       W_m=B\bmod(P^m,F) .
~~~

Here $P_t$ is the minimal polynomial of $\alpha^t$ and $P$ again satisfies the conjugate hypothesis. The $P_t$ are distinct by their heights. The ordinary readings $B\bmod P_t$ determine $B\bmod F$ by divisibility and monic division, hence determine $W_m$. Among additive quotients of $\mathbb Z[T]$ factoring through both reductions modulo $P^m$ and modulo $F$, this one is maximal since its kernel is the sum of the two ideals. This assertion concerns maps on all integer polynomials.

For this quotient $\mu_j=(m-j)L$ **exactly**. Indeed multiplication by $F$ on $R_m$ has absolute determinant $\exp(mL)$, by its action on each successive quotient by the powers of $P$. Modding out further by $P^j$ leaves log size $jL$ by the same argument. Thus (7) holds with

~~~math
                  T_*=\min_{0\le j\le m}\big(D_j(n)+(m-j)L\big).
~~~

For example, at depth one each specified set of ordinary readings allows at most

~~~math
         \exp\!\left((D_1(n)-L)_+
              +O\big(d\ln(\mathrm e n/d)+(d/n)D_1(n)\big)\right)
~~~

values of the original ordinary sum. This applies in the prime field under (5) with $t\in I$ in place of $q\in\mathcal P$. In particular for **any** sets of primes with $d\sum_{q\in I}\ln q\ge nH$, $d\ln n=o(nH)$, $d=o(n)$ and (5), the worst-case list has size $\exp(o(nH))$ by (9) below and Frobenius. No leading constant for $H$ is needed.

Here are two sufficient conditions for exact decoding. With $I$ and $F$ as above,

~~~math
 \begin{aligned}
       L>nH+md\ln n &\quad\Longrightarrow\quad
           (B\bmod P_t)_{t\in I}\text{ determines }X_m,
       \\ H\sum_{t\in I} t>\tfrac12\ln n
          &\quad\Longrightarrow\quad
           (B\bmod P_t)_{t\in I}\text{ determines all the bits}.
 \end{aligned}
~~~

For the first one, two words giving the same readings have difference $D$ divisible by $F$. If $P^m$ does not divide $D$, let $j<m$ be its multiplicity at $\alpha$. Its Hasse derivative of order $j$ at $\alpha$ is a nonzero multiple of $F(\alpha)$ in $\mathbb Z[\alpha]$, by the product rule and $F(\alpha)\ne0$. The absolute norm is at least $e^L$, contradicting the bound used in (5). For the second, a nonzero difference would have log Mahler measure at least that of $F$, but at most $`\ln\|D\|_2\le\tfrac12\ln n`$ by Jensen and Parseval. Under (5) in the prime field the same implications hold for the vectors of sums. For example if $H\sim9/(4Z^3)$ and $\ln n\sim J$, all primes through $bY$ recover the whole word for fixed $b>1/\sqrt2$ whenever (5) holds, since $H\sum_{q\le bY}q\sim b^2J$ by partial summation.

## Applying the finite bound on the shorter word

For the tuple $U$ take

~~~math
 Q=\prod_{q\in\mathcal P}\mathbb Z[T]/(P_q,q^m),\qquad
       \mathcal R=\sum_{q\in\mathcal P}\ln|\mathop{\mathrm{Res}}(P,P_q)|.
~~~

This is a quotient of $R_m$ by the Chinese remainder theorem and Frobenius. It has log size $mA$. We have for every $0\le j\le m$

~~~math
               mA-j\mathcal R\le\mu_j\le(m-j)A .                      \tag{8}
~~~

Indeed multiplication by $P^j$ on the free order modulo $P_q$ has determinant of absolute value $`|\mathop{\mathrm{Res}}(P,P_q)|^j`$. Its cokernel can only shrink on reducing modulo $q^m$. This proves the left inequality. Its image is contained in the multiples of $q^j$ by Frobenius, giving the right inequality. The inequalities allow extra divisibility of the resultants.

In Theorem 1 we have $\mathcal R=A+o(dY)$. To see this, retain the nonnegative quantities

~~~math
       2\sum_{q\in\mathcal P} u_q
              \big(\ln|\mathop{\mathrm{Res}}(P,P_q)|-d\ln q\big),
       \qquad u_q=\frac3{2Z}(1-q/Y),
~~~

on the left of the [cancellation estimate (8)](../2026-12-23/mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#the-cancellation-at-one-polynomial). They had been dropped using just divisibility by $q^d$ and the correction for close pairs is nonnegative. The upper bound is $o(dJ)$, and every weight here is at least $3(1-b)/(2Z)$.

Jensen's inequality for each orthogonalized shift and the Taylor row upper bound give

~~~math
              (n-jd)jH\le D_j(n)\le n jH+\tfrac12 d j^2\ln n.         \tag{9}
~~~

For the upper estimate the complementary matrix consists of rows at the roots $z$ of $P$, of orders $i=0,\ldots,j-1$. Each has norm at most $n^{i+1/2}\max(1,|z|)^n$. Its first $jd$ columns have absolute determinant $`|\mathop{\mathrm{disc}}P|^{j^2/2}\ge1`$, so dividing by this determinant to obtain the remainder matrix can only improve the volume bound. For the native peak the [repeated-factor bound (5)](../2026-12-18/a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) gives $A_m\ge nmH(1-O(\exp(-c_0/(mH))))$ at $mH=o(1)$ for an absolute $c_0>0$.

For $m=O(Z)$ in Theorem 1 we have $n\asymp dZ^5\ell$, $\ln n\sim J$ and $R=o(mA)$. Using (8) and (9) to bound $`T_*`$ from below in (7) gives

~~~math
       \mathcal D(U)\ge
                  m\min(nH,A)-\tfrac12dm^2\ln n-o(mA).              \tag{10}
~~~

For $m=o(Z)$ the quadratic term is $o(mA)$ and $j=0,m$ in the upper bound give (1). At $m=1$, $t\le1$, the first line of (7) and (9) give the claimed list size. For (2) use (10) at depth $\min(m,\lfloor s c Z\rfloor)$, whose reading is a function of the original tuple. This proves (2) and thus (3).

### An exact transition with fewer primes

Here is a regime where the loss from adding separate entropies can be computed. Still assume $H\sim 9/(4Z^3)$. Let $m\to\infty$ with $m=o(Z^{3/4})$. Choose primes from $[aY,bY]$ so that

~~~math
  \frac{A}{mdJ}\to\lambda>0,\qquad
  \mathcal R-A=o(mdJ),\qquad
  \frac{nH}{mdJ}\to\tau>0 .
~~~

Such choices exist for every fixed $\lambda,\tau$ along any sequence of these units. Indeed the preceding cancellation estimate allows discarding $o(Z^2)$ primes until each remaining log resultant is $(1+o(1))d\ln q$, uniformly. Take $\lfloor\lambda m Z/2\rfloor$ of them, since $\ln q\sim2\ell$. Then

~~~math
 \boxed{\displaystyle
   \frac{\mathcal D(U)}{dm^2J}
     =\lambda-\tfrac12(\lambda-\tau)_+^2
                  +\tfrac12(\lambda-\tau-1)_+^2+o(1).}                \tag{11}
~~~

Here $r_+=\max(r,0)$. The sum of the separate Shannon entropies divided by $dm^2J$ tends to $\lambda$.

Indeed the [full excess theorem (1)](../2026-12-24/the-full-leading-excess-at-the-cubic-threshold.md#binary-readings-at-bounded-powers) at depths $j\le m$ gives native peak costs $njH+\tfrac12 dj^2 J+o(dm^2J)$ uniformly for positive $j$. Its width condition holds since $n\asymp dmJ Z^3$ and

~~~math
             m\left(\frac{m\ell}{\ln(m\ell)}\right)^3=o(Z^3)
~~~

by splitting at $m=\sqrt Z$. The errors are uniform by applying the theorem along any sequence of selected depths. The unit cell estimate in (7) puts $D_j(n)$ above these peak costs up to $O(md\ln(\mathrm e n/(md)))=o(dm^2J)$, and (9) gives the matching upper bound. Thus $D_m(n)-A_m=o(dm^2J)$, and (7)–(8) give the minimum of

~~~math
               \tau u+u^2/2+(1-u)\lambda,\qquad 0\le u\le1,
~~~

up to $o(1)$ after normalization. The grid $u=j/m$ has mesh tending to zero. Evaluating the minimum proves (11). For the separate entropies, partition the primes into a fixed number of groups of equal size up to rounding, with each limiting normalized weight less than $\tau$. Each group satisfies the same resultant condition by nonnegativity of the individual excesses. Applying (11) to each group gives its full weight, and subadditivity together with the trivial upper bound gives the assertion. For example $\lambda=2,\tau=1$ gives joint entropy $3/2$ on this scale and sum of the individual entropies $2$.

## Joint saturation at the longer width

We prove (4) directly for any finite quotient $Q$ of $R_m$. Put $D=\ln|Q|\le C^2 d ZY$ and choose

~~~math
        N=\lceil C_2(dJ+D) Z^3\rceil,\qquad
            K=\lceil C_3\ell\rceil ,
~~~

where $C_2,C_3$ are sufficiently large absolute constants and $C_1$ ensures $n\ge2NK$. All constants below may depend on $C$. We can suppose $D>0$. For $N\le w\le 2N$ let $\Lambda_w$ be the lattice of integer coefficient vectors evaluating to zero in $Q$. The map is onto since $w\ge md$, hence the determinant is $e^D$. Minimize $`\ln\det M+w-\mathop{\mathrm{rank}}M`$ over sublattices $M$ of $\Lambda_w$ and call the minimum $C_w$.

The [finite quotient Fourier bound (3)–(5)](../2026-12-23/binary-min-entropy-modulo-small-ideals-and-the-frobenius-congruences.md#a-short-block-and-its-lattice) at price one gives

~~~math
       -\ln\max_y\Pr(U=y)\ge C_w-O(w e^{-c_1 K})                   \tag{12}
~~~

for an absolute $c_1>0$. Indeed the quotient is generated by the power columns and multiplication by $T$ permutes its characters, since $P(0)=\pm1$. Hölder on $K$ consecutive blocks gives exactly the cited dual lattice sum. The error is $o(d/Z)$ by choosing $C_3$ large since $N/d$ is polynomial in $J$.

By [span selection (4)](../2026-12-18/how-much-one-more-reading-can-reveal-at-every-prime.md#selecting-the-span), at some such width the greatest-rank optimizer consists of the multiples of a primitive polynomial $G$ in $\Lambda_w$. The zero lattice cannot minimize since $w>D$. Write $g=\deg G$, and $E_G(k)$ for the log volume of the first $k$ coefficient shifts less $k\ln M(G)$. We have

~~~math
       g\le C_w\le D,\qquad
       (w-g)\ln M(G)+E_G(w-g)\le C_w .
~~~

The endpoints of $G$ have modulus one since $\ln M(G)\le2/(C_2 Z^3)$. In fact $G$ is cyclotomic up to sign, allowing products and repetitions. A nontorsion factor of degree at most $D$ would cost $\gg Z^{-3}$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), since $\ln(2+D)\le J+O_C(\ell)$, with bounded degrees covered by finiteness. Choose $C_2$ large enough to exclude this.

Set $V=g+E_G(w-g)$. For $g>0$ we will use

~~~math
                V\ge \tfrac g2\ln\lfloor w/g\rfloor\gg g\ell .
~~~

Indeed the remainder matrix for $G$ has $\lfloor w/g\rfloor$ disjoint consecutive blocks of $g$ columns, each of determinant $\pm1$ since multiplication by $T$ is unimodular. Concavity of log determinant on the average of their Gram matrices and the complementary minor identity give the bound.

As $w-g\ge md$, all fitting multiples of $G$ map onto $GQ$. Thus $C_w=V+\ln|GQ|$. The cokernel on $Q$ is a quotient of $R_m/GR_m$, which has size $`|\mathop{\mathrm{Res}}(P,G)|^m`$. Therefore

~~~math
                  D-C_w\le m\ln|\mathop{\mathrm{Res}}(P,G)|-V .         \tag{13}
~~~

This single determinant pays for every component. In particular the multiplier on the log resultant is the maximum depth, without a factor counting the primes.

### Uniform error in the resultant comparison

If $g=0$ we are done. We include the parameters for the [cyclotomic averaging argument (7)–(11)](../2026-12-23/binary-min-entropy-modulo-small-ideals-and-the-frobenius-congruences.md#the-resultant-against-a-cyclotomic-factor), since the factor $m$ in (13) changes the permitted range of averaging primes.

Use the same circle kernel $W(s)=-\ln|1-e^{2\pi i s}|$, its pairing $\mathcal B$ and squared norm $`\|z\|^2=\mathcal B(z,z)`$. For a monic unit polynomial $F$ write $\mu_F$ for its folded root measure, summing Poisson measures of radius $\exp(-|\ln|z||)$ at the root angles, with atoms for unit moduli. At shift width $v=\lfloor N/4\rfloor$ use the optimizing density $\nu_F$ and error $\delta_F$ from (8) there. These have mass $\deg F$ for the density and satisfy

~~~math
   W*(\mu_F-\nu_F)\ge-\delta_F,\qquad
   v\delta_F+\tfrac12\|\nu_F\|^2\le E_F(v)+\tfrac12\deg F .
~~~

In particular $\delta_P\ll dJ/v\ll Z^{-3}$ by (9), and $`v\delta_G+\|\nu_G\|^2\ll V`$. Write $\nu=\nu_P$ and take primes $r\in[R_0,2R_0]$ with $R_0=c_2 Z^2\ell$ for a sufficiently small positive constant $c_2$ depending on $C$. Let $\rho_r$ be the pushforward of $\nu$ under multiplication by $r$ on the circle. The polynomial $P_r$ is irreducible of degree $d$ by the conjugate hypothesis. Distinct primes give disjoint lists by their different log measures.

As in (8)–(10) of the cited argument, $`W*(\mu_{P_r}-\rho_r)\ge-r\delta_P`$, $`\|\rho_r\|^2\ll dJ`$, and for distinct $r,s$,

~~~math
                  \mathcal B(\rho_r,\rho_s)
                             \le d(r+s)(H+\delta_P).
~~~

The norm bound follows by testing the cap for $P_r$ with $\rho_r$, using (9) at $P_r$ and $r\delta_P=O_C(\ell/Z)$. The cross bound follows by the nonzero integral resultant. Hence the mean $\bar\rho$ over the primes satisfies

~~~math
    \|\bar\rho\|^2\ll dJ\,\frac{\ln R_0}{R_0}
                         +d R_0(H+\delta_P)\ll_C d\ell/Z .             \tag{14}
~~~

For $G=\prod_l\Phi_l^{a_l}$ put $`G'_r=\prod_l\Phi_l^{a_{rl}}`$. The order comparison (11) there gives $`G\mid G(T^r)G'_r(T^r)`$, $`\deg G'_r\le g/(r-1)`$, and $`v\delta_{G'_r}+\|\nu_{G'_r}\|^2\ll V/r`$. For the last estimate the middle $r-2$ powered layers give $`(r-2)E_{G'_r}(v)\le E_G(2rv)`$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_G(2rv)\ll V$, since $(w-g)/g\gg Z^3$ and $r\ll Z^2\ell$.

The cyclotomic quotient in the divisibility has degree at most $2rg$. Pairing it with $\nu$ costs at most $2rg(H+\delta_P)$ by the folded resultant inequality. Thus

~~~math
 \begin{aligned}
    \ln|\mathop{\mathrm{Res}}(P,G)|
      &\le g(H+\delta_P)-\mathcal B(\nu,\mu_G)
      \\ &\le (1+2r)g(H+\delta_P)
           -\mathcal B(\rho_r,\nu_G)-\mathcal B(\rho_r,\nu_{G'_r})
                    +O(dV/v).
 \end{aligned}
~~~

Indeed substitution by $T^r$ composes the log potential with multiplication by $r$, and the two density replacements cost at most $`d(\delta_G+\delta_{G'_r})`$. For $c_2$ sufficiently small, $m(1+2r)g(H+\delta_P)\le V/4$ uniformly since $m\le CZ$ and $V\gg g\ell$. Also $md/v=o(1)$. Averaging and applying (14) and Cauchy–Schwarz gives

~~~math
       m\ln|\mathop{\mathrm{Res}}(P,G)|
              \le V/2+O_C\left(m\sqrt{dV\ell/Z}\right) .
~~~

Here the term with $`G'_r`$ uses $dJ/R_0\ll_C d\ell/Z$. Completing the square in (13) gives $D-C_w\ll_C dm^2\ell/Z$. Together with (12) and the trivial upper bound $D$ this proves (4).

The estimates show when prime congruences provide independent information to leading order. For a single ordinary sum, the depth-one bound in (1) can still stop at $nH$. A positive absolute lower bound on the log count per site remains open.
