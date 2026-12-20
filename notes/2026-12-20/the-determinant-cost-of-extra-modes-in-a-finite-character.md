# The determinant cost of extra modes in a finite character

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit, $d=\deg P$, $H=\ln M(P)$, and $S$ the forward shift. Write

~~~math
     D=d+(d\ln d-\ln|\mathop{\mathrm{disc}}P|)_+,\qquad
     J_n=D+d\ln(1+nH/d),\qquad \lambda=1-e^{-2H}.
~~~

The discriminant term keeps track of the actual cost of the first block of polynomial shifts. In particular $d\le D\le d(1+\ln d)$. Use the centered real words $t$ of length $n$ on which $P(S)t$ is integral on all fitting rows. Put $E(t)=\sum_{i<n}t_i^2$.

## Statement

**Theorem.** For an absolute $C_0$ put $b=\lambda+C_0 J_n/n$. When $H+D/n$ is sufficiently small, every such word satisfies

~~~math
                     \max_i t_i^2\le b E(t).                           \tag{1}
~~~

There is a single monic integral polynomial $F=P Q$ with unit constant term such that

~~~math
   \boxed{\begin{aligned}
       \deg F&\ll D,\qquad \ln M(Q)\ll J_n/n,
       \\ E(t)<1/(4b)&\quad\Longrightarrow\quad F(S)t=0
                                      \quad\text{over the reals}.
   \end{aligned}}                                                      \tag{2}
~~~

In particular, as $H\to0$ the hypothesis $D=o(nH)$ already gives $b=(2+o(1))H$ and $\ln M(Q)=o(H)$. Indeed $d\ln(1+nH/d)=o(nH)$ there. In the [earlier two-range estimate](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#statement) the general error was of order $s/(\lambda+\sqrt s)$ with $s=d\ln(3n)/n$. The gain comes from comparing two integral lattices of relations at the **same** width and paying for the integer parts with a shorter determinant.

We also prove [agreement between separated intervals](#agreement-between-separated-intervals) when the total energy can be an arbitrarily large fixed multiple of $1/H$. That step uses the Bessel sum over disjoint lists.

## Comparing the two determinants

For a monic integer polynomial $A$ of degree $a$ with unit constant term let $T_A(j)$ be the volume of its first $j$ coefficient shifts and $H_A=\ln M(A)$. The log increments of $T_A$ decrease and are at least $H_A$ by the monic minimum and Jensen's inequality. For $v>d$ we have

~~~math
         \ln T_P(v-d)\le vH+\tfrac12(d\ln v-\ln|\mathop{\mathrm{disc}}P|).
                                                                         \tag{3}
~~~

Indeed by [complementary minors](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#choosing-one-multiple-whose-errors-cost-a-constant) this volume is the volume of the root evaluation rows divided by the absolute Vandermonde determinant, and Hadamard bounds the numerator.

Suppose a family of words of length $w$ satisfies the original recurrence modulo one, has energy at most $B$ per word and extends on the bilateral line to solutions of one common monic integral recurrence with unit end coefficients over the reals. Take $R$ to be the least common multiple of $P$ and the minimal rational annihilator of these extensions. This is monic integral by Gauss's lemma. Write $f=\deg R$, $e=f-d$. For $v=\lfloor w/2\rfloor>f$,

~~~math
             T_R(v-f)\le T_P(v-d)(1+B)^{e/2}.                         \tag{4}
~~~

To see this, pair the lattice of integer multiples of $P$ of degree below $v$ with the length-$`v`$ segments starting at the first $f$ offsets of every word. These pairings are integral. Their common rational kernel consists of the multiples of $R$. Indeed, a polynomial applied to each extension gives a solution of $R$ with $f$ consecutive zeros, hence zero everywhere. Select $e$ independent pairings on the lattice span. The image in $\mathbb Z^e$ has covolume at least one. The Jacobian on the orthogonal complement of the kernel is at most $(1+B)^{e/2}$ by Hadamard. The original volume is the product of the kernel volume and the projected lattice volume, proving (4). This works for an infinite family since the rank is finite.

Conversely, for any integer $l\ge1$ with $lf\le v$,

~~~math
             \ln T_R(v-f)\ge(v-lf)H_R+\tfrac f2\ln l .                \tag{5}
~~~

At width $lf$ take the matrix of the first $lf$ powers modulo $R$ in its power basis. Its row volume is $T_R(lf-f)$ by complementary minors, since its first $f$ columns and the last $lf-f$ columns of the relation basis both have determinant one. Each consecutive block of $f$ columns is unimodular by the unit constant term. Concavity of log determinant on the average of the $l$ block Gram matrices gives the volume lower bound $l^{f/2}$. The remaining shifts pay at least $H_R$ each. This proof permits repeated roots of $R$.

Here is the useful consequence. Let $\rho=H+D/n$. Suppose $f\le C_1D$, $w\le n$, $w\ge C_2D$ and $B\le C_3 w/(n\rho)$, with $C_2$ sufficiently large and $\rho$ sufficiently small in terms of $C_1$. Then

~~~math
                  0\le H_R-H\ll \frac{D+d\ln(1+wH/d)}w .            \tag{6}
~~~

The implicit constant can depend on the fixed $C_i$. Choose $l=\lfloor c\min(w/D,1/\rho)\rfloor$ with $c>0$ small in terms of $C_1$, so $lf\le v/2$, $lfH=O(D)$, and $1+B\ll l$. For the last bound use $n\rho\ge D$ and $w\le n$. Combining (3)–(5) now gives

~~~math
    (v-lf)(H_R-H)
      \le lfH+\tfrac12(d\ln(v/l)-\ln|\mathop{\mathrm{disc}}P|)
                  +\tfrac e2\ln((1+B)/l).
~~~

Here $v/l\ll D+wH$, and $d\ln(D/d)\le D$. This proves (6). The $e$ extra dimensions pay for their own integer parts. In the original $d$ dimensions only the ratio $v/l$ remains inside the logarithm.

## From a short interval to the full word

Use the lattice minimization in [the common recurrence construction (4)–(6)](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#choosing-one-multiple-whose-errors-cost-a-constant) at widths $j$ from $L=\lceil KD\rceil$ to $2L$ for a large absolute $K$. Minimize

~~~math
             4(j-\mathop{\mathrm{rank}} A)+\ln\det A
~~~

over sublattices of the lattice of multiples of $P$ of degree below $j$, taking maximal rank at a tie. By (3) the cost is at most $jH+O((1+\ln K)D)$, using $d\ln(D/d)\le D$. The codimensions are therefore below $L/4$ for $K$ large and $H$ small. Both zero paddings of a minimizer lie in the next one by the intersection and sum argument in the cited construction. Hence the codimensions decrease weakly, with equality at some $\ell,\ell+1$. At that width the minimizer has as basis the $\ell-a$ shifts of one primitive multiple $A_0$ of $P$ of degree $a$. Comparison with the full lattice gives

~~~math
       (4-H)a+(\ell-a)(H_{A_0}-H)
            +\ln T_{A_0}(\ell-a)-(\ell-a)H_{A_0}
                     \ll (1+\ln K)D.                                  \tag{7}
~~~

All three contributions are nonnegative. We can take $\ell\ge 6a$ and $H_{A_0}<\ln 2$ by increasing $K$. Both endpoints occur in the minimizing lattice as in the cited proof, so $A_0$ has unit end coefficients. Take it monic. Fix $K$ henceforth.

Two properties will be used.

* Every length-$`\ell`$ segment of energy below $e^{-8}$ satisfies $A_0$ exactly, by [the rank-one quotient bound (5)](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#choosing-one-multiple-whose-errors-cost-a-constant). Indeed if the integral pairing is nonzero, the projection of a generator modulo its kernel has length at most $e^4$ by minimality. Its nonzero integer pairing is impossible.
* For every monic integral factor $R\mid A_0$ and $w\ge 10\ell$, the [Gram increment estimate (1)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md) and (7) give

~~~math
       r_R(w)=\ln\frac{T_R(w+1-\deg R)}{T_R(w-\deg R)}
                        \le H_R+O(D/w).                              \tag{8}
~~~

Suppose $E=E(t)<1/(4b)$. Some site belongs only to intervals $I$ with

~~~math
                     E(t|_I)\le4 E |I|/n .                           \tag{9}
~~~

Indeed take disjoint violating intervals greedily by decreasing length. Their total length is below $n/4$ and their triple enlargements cover all violating intervals. If $E=0$ the assertion is immediate.

Choose an interval of length $w_0$ containing that site, within the word, with $w_0$ a sufficiently large fixed multiple of $\ell$ so (6) applies for $w\ge w_0$ and $f\le a$. Since $nb\ge C_0 D$, (9) makes the energy of this interval less than $e^{-8}$ by increasing $C_0$. Thus it satisfies $A_0$ and determines a bilateral real extension. Take $R$ to be the least common multiple of $P$ and its minimal rational annihilator. Then $R\mid A_0$.

On any matching interval of length $w\ge w_0$ containing the initial segment, (6) applies to this extension since $4 E w/n\le w/(nb)\le w/(n\rho)$ for $H$ small. By (8),

~~~math
                         r_R(w)\le H+C_4 J_n/w .
~~~

The [endpoint projection identity](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#extending-the-recurrence-in-two-steps) bounds the square of a predicted value $y$ just outside either end by

~~~math
     |y|^2\le (e^{2r_R(w)}-1)E(t|_I)
                      \ll (H+C_4 J_n/w)\frac{w}{nb}.                  \tag{10}
~~~

For the exponential here one may first use (8) and $H_R\le H_{A_0}<\ln 2$ to bound $r_R(w)$ absolutely. For every $w\le\delta n$ with $\delta>0$ sufficiently small, (10) is below $1/4$ after increasing $C_0$. These choices are independent of $n$ and the word. The actual entry agrees with the prediction modulo one by the unit ends of $R$ and $P\mid R$. Thus they agree over the reals. Repeating this gives an exact interval of length $`w_*=\lfloor\delta n\rfloor`$ for every word, since $`w_0<w_*`$ for small enough $H+D/n$.

Use these intervals for the entire family in (6), reindexing each to start at zero. Take $F$ to be the least common multiple there, so $F\mid A_0$. Now $B=1/(4b)$ suffices with $C_3$ depending only on $\delta$. Thus $F=P Q$ has $\ln M(Q)\ll J_n/n$. By (8), for $`w\ge w_*`$,

~~~math
                  1-e^{-2r_F(w)}\le\lambda+O_\delta(J_n/n)\le b
~~~

on fixing $C_0$ sufficiently large. The earlier choice of $\delta$ uses only (6) with $C_3=1$, so there is no dependence on this final increase. At a first mismatch on either side the predicted $y$ must have $|y|\ge1/2$. The energy of the matching segment and the next actual entry is at least

~~~math
        (b^{-1}-1)|y|^2+(1-|y|)_+^2\ \ge\ 1/(4b)
~~~

since $b\le1/2$, by the same endpoint projection bound. This is impossible. Thus (2) holds.

At any site one direction contains at least half the word counting the site itself. The endpoint estimate for $F$ there proves (1) when $E<1/(4b)$. Otherwise (1) follows from centering. This completes the proof.

## Agreement between separated intervals

Assume now $H\to0$ and $d\ln(3n)=o(nH)$. Fix $C>0$ and $0<\theta<1/4$. Let the full word satisfy $HE(t)\le C$, and apply (2) at width $m=\lfloor\theta n\rfloor$. Use the same $F=P Q$ for every length-$`m`$ interval on which

~~~math
                          H E(t|_I)\le1/10 .
~~~

This is possible since $b_m=(2+o(1))H$. As $H_Q=o(H)$ we have $P\nmid Q$. Each such interval therefore has a unique bilateral real extension satisfying $F$, and the extension decomposes uniquely as a sum of solutions to $P$ and $Q$ by Bézout's identity. Use the original indices for the extensions.

**Claim.** All these extensions have the same $P$ component, even across a gap of arbitrary energy within the total budget. In particular when $Q=1$ the real extensions themselves agree. The claim does not assert that the intervening entries follow that extension.

To prove it, consider two intervals and the word $u$ on their convex hull of length $s$. If they overlap in at least $\deg F$ sites, uniqueness already gives agreement. Otherwise set $f=\deg F$ and form the integer Laurent polynomial

~~~math
           U(X)=\sum_{i=0}^{s-f-1}(F(S)u)_i X^{-i},
~~~

with the hull temporarily reindexed from zero. Its rows are supported in $[m-f,s-m-1]$. We show $P\mid U$.

Use the polynomial $A_0$ of (7) for this width $m$, with $F\mid A_0$. By (7) the lattice of its first $\ell-a$ shifts has log covolume $O(D)$ and rank comparable to $D$. Minkowski's theorem on a cube of sufficiently large constant side in orthonormal coordinates of that span supplies

~~~math
       0\ne G=A F,\qquad A\in\mathbb Z[X],\qquad
       g=\deg G=O(D),\qquad \|G\|_2\ll\sqrt D,\qquad \|G\|_1\ll D.
~~~

The last bound is Cauchy–Schwarz. Put $w=\lfloor m/3\rfloor$ and $N=s-w+1$. The Laurent polynomial of the fitting rows $G(S)u$ is exactly $A(X)U(X)$, since all rows of the product lie in $[m-g,s-m-1]\subseteq[w-1,N-g-1]$. If $P\nmid U$ then

~~~math
              \mathop{\mathrm{ord}}_P(AU)=\mathop{\mathrm{ord}}_P A
                                             <\mathop{\mathrm{ord}}_P G .
~~~

This contradicts the [finite character estimate (1)–(3)](a-bessel-lower-bound-from-the-integer-carries-of-a-finite-character.md#a-finite-obstruction-in-every-signature) for centered lifts since $w\gg_\theta N$ and $`d\ln(N\|G\|_1)+g=o(NH)`$. Indeed such a failure of divisibility would give $\ln R_N(H^2/4)\ge wH/2$ for the balanced Bessel sum, whereas the same logarithm is $o(NH)$.

Write $U=PV$ with integral Laurent coefficients. Since the two end coefficients of $P$ are nonzero, $V$ has row support in $[m-f+d,s-m-1]$, taking $V=0$ if $U=0$. Its row vector $v$ padded to length $s-\deg Q$ therefore vanishes on all rows of $Q$ fitting inside either end interval. Throughout the hull

~~~math
                       P(S)(Q(S)u-v)=0
~~~

on the fitting rows. Hence $Q(S)u-v$ is one real $P$ solution. At each end it agrees on at least $d$ consecutive sites with $Q(S)$ applied to the local extension. Since $Q(S)$ is invertible on the real solution space of $P$, the two $P$ components coincide. This proves the claim.
