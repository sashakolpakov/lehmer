# Harmonic averaging on a fixed interval of positions

## A prime stride through the shorter profile

Use the [overlap construction](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length) under failure of uniform exponential growth. Choose the unit of **least degree** attaining the selected minimum $H$. Write $m$ for the block length and $E=mH$. Write $x$ for any of the resulting multipliers in their prime cycles. Here $p$ denotes a prime **stride**. For $r\ge1$ put

~~~math
           S_r(v)=\ln\left|\sum_{i=0}^{v-1}\{0,x^{ri}\}\right|.
~~~

Take any subsequence on which the following limits exist, writing $`g=g_1`$,

~~~math
              g_r(z)=\lim\frac{S_r(\lfloor zm/r\rfloor)}{E}
                                     \qquad(z>0,\ r\ge1).             \tag{1}
~~~

Such subsequences always exist. The normalization fixes the original interval of positions. At stride $r$ we use just a $1/r$ proportion of its positions.

**Theorem.** On every such joint limit, for every compact interval $I\subset(0,\infty)$,

~~~math
  \boxed{\displaystyle
      \lim_{X\to\infty}\ \sum_{\substack{X\le p\le X^2\\p\ {\rm prime}}}
             \frac1p\ \sup_{z\in I}\bigl(g(z)-g_p(z)\bigr)=0.}         \tag{2}
~~~

All differences are nonnegative. The sum of the reciprocal weights tends to $\ln2$. In particular there are primes $p\to\infty$ with the whole profile converging to $g$ uniformly on compact subintervals of $z>0$. By taking sufficiently late records after each such choice, we get the same approximation for actual finite counts in the prime cycles. The theorem applies on both sides of the block length. It transfers the [piecewise linear profile](the-piecewise-linear-profile-before-the-block-length.md#possible-limits-for-the-shorter-words), including any breaks it may have. It leaves open whether that profile must equal $1+z$ everywhere.

The [earlier harmonic bound (1)](harmonic-averaging-of-the-earlier-count-at-prime-powers.md#prime-strides-on-the-same-words) keeps at least a fixed positive proportion of $m$ selected positions. With only $\lfloor zm/p\rfloor$ selected positions, the possible extra factors now have a budget growing linearly with $p$. We will remove large substitutions at small cost and account for factors that occur at many different strides.

## Taking the record limit

Work at the algebraic unit $\alpha$ with minimal polynomial $P$, and denote the minimal polynomial of $`\alpha^r`$ by $`P_r`$. For each fixed list of strides and bounded $z$, the [transfer to the prime cycle](the-overlap-and-every-other-block-in-one-prime-cycle.md#transfer-to-the-prime-cycle) preserves all counts eventually. Use the notation and [estimates (3)–(5)](harmonic-averaging-of-the-earlier-count-at-prime-powers.md#the-lattice-cost-and-its-divisors) of the earlier harmonic bound. In particular,

* $`H_{P_r}=rH`$ and $`P_r=P^{[r]}`$, where $`H_F=\ln M(F)`$ and square brackets raise all roots to the indicated power, summing multiplicities.
* At degrees $O(m)$ the minimum positive log measure is at least $H'\sim H$.
* For each fixed $r$ and $v/m$ in a fixed compact interval in $(0,\infty)$, the nontorsion part $D$ of the polynomial gcd of the greatest-rank lattice optimizer at $`P_r,v`$, with penalty $\ln\sqrt2$, contains $`P_r`$. It has degree $o(E)$ and $`H_D=O(H)`$. Write $`E_F`$ for the log covolume of the first $m$ shifts of $F$ less $`mH_F`$. Then

~~~math
    S_r(v)=vH_D+E_D+o(E),\qquad
    S_r(v)\le vH_F+E_F+o(E)\quad(P_r\mid F).                           \tag{3}
~~~

The trial in (3) allows monic integral $F$ with unit constant term, degree $o(E)$ and $`H_F=O(H)`$. Taking the optimizer from the earlier width as a trial at the later width bounds increases of the normalized count by a constant times the difference in $z$, plus $o(1)$, on each such interval. Monotonicity, the bound $`S_r(v)\le S_1(rv)=O(E)`$ and diagonal extraction at rational $z$ give (1) along a subsequence, uniformly on compact intervals. In particular $g$ is continuous.

Fix $z>0$ until the last paragraph. Let $`D_p`$ be $D$ from (3) at $r=p$, $v=\lfloor zm/p\rfloor$. We explain the order of limits to allow the use of many different finite sets of primes. Pass to a further subsequence of records and use

~~~math
             h(F)=\lim H_F/H,\qquad e(F)=\lim E_F/E .
~~~

These limits can initially be taken in $[0,\infty]$. Polynomials here are sequences along the records. Start with $`P,D_p`$ for every fixed prime and use fixed finite operations of taking products, powers of roots, substitutions, powered layers as below, gcds, least common multiples and monic divisors. The polynomials used have degree $o(E)$, bounded $`H_F/H`$ and no torsion roots. These properties persist under the operations. Each fixed such sequence has boundedly many irreducible factors counted with multiplicity since each contributes at least $H'/H$ to its normalized measure. Label these factors, stabilizing their number and coincidences by extraction. Inducting over the number of operations gives a countable list, including every choice of subproduct. We stabilize by diagonal extraction the finitely valued factor data for each fixed expression, including divisibilities, full substitutions at any fixed prime and sizes of fibers on distinct roots under each fixed power. All subsequent statements about such data mean eventual statements. In particular $h(F)\ge1$ for every nonconstant polynomial on this list.

For clarity, the following rules give finite $e$ for the expressions where we need it. Use the [angular vectors (6)](harmonic-averaging-of-the-earlier-count-at-prime-powers.md#angular-vectors-and-loss-under-powering) divided by $\sqrt{2E}$. For sequences with finite $e$ we can take the limiting real inner products on the countable list by one further extraction. This gives vectors $`v_F`$ in a real inner product space, by quotienting out zero norm. We may include all fixed finite compositions of pushforwards $`\pi_j`$ and adjoints $`\pi_j^*`$ in this extraction since their norms are $\sqrt j$. We have

~~~math
 \begin{gathered}
   \|v_F\|^2=e(F),\quad v_{AB}=v_A+v_B,\quad
        \langle v_A,v_B\rangle\le0\quad\text{if }\gcd(A,B)=1,
   \\ v_{F^{[j]}}=\pi_j v_F,\qquad v_{F(T^j)}=\pi_j^*v_F,\qquad
   \pi_j\pi_j^*=jI,\qquad \Pi_j=j^{-1}\pi_j^*\pi_j .
 \end{gathered}                                                        \tag{4}
~~~

The last operator is orthogonal projection onto Fourier indices divisible by $j$ before the limit. The projections commute, with $`\Pi_a\Pi_b=\Pi_{\mathrm{lcm}(a,b)}`$. Finite identities and inequalities of these operators pass to the limit. Products and exact quotients of two polynomials with finite $e$ have finite $e$ by the signed combination estimate cited there. Substitutions cost at most the substitution exponent in excess. Also

~~~math
             e(\gcd(A,B))+e(\mathrm{lcm}(A,B))\le e(A)+e(B).           \tag{5}
~~~

Indeed the [two shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $m$ gives this after dropping a nonnegative log resultant. Each shift count $m-\deg F$ may be changed to $m$ at cost $o(E)$ by concavity from zero, since the log covolumes are $O(E)$ and the degrees are $o(E)$. The linear terms cancel by multiplicativity.

For the $`j`$th power, the layer $`J_i`$ has multiplicity at $y$ equal to the $`i`$th largest multiplicity in $F$ among the $j$ preimages of $y$. The [interleaving estimate (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2m$, and comparison to width $2jm$ for fixed $j$, give

~~~math
       \sum_{i=1}^j e(J_i)\le e(F),\qquad
       \|\Pi_j v_F\|^2=\frac{e(F^{[j]})}{j}\le \frac{s}{j}e(F),         \tag{6}
~~~

where $s$ is the largest number of **distinct** roots of $F$ with the same $`j`$th power. Indeed $`F^{[j]}`$ is the product of at most $s$ nonconstant layers, so apply Cauchy–Schwarz in (4). The degree times measure error in interleaving is $o(E)$. The width comparison used here is [the angular estimate (5)](the-width-of-every-threshold-for-binary-and-determinant-counts.md#from-a-determinant-minimizer-to-binary-counts).

In this notation (3) gives, for $K$ sufficiently large depending only on $z$,

~~~math
 \begin{gathered}
  e(D_p)+\frac zp h(D_p)=g_p(z)\le g(z)\le K,\qquad h(D_p)\le Kp,
   \\ g(z)\le z h(A)+e(A)\quad(P\mid A),
   \\ e(D_p)+\frac zp h(D_p)\le e(B)+\frac zp h(B)\quad(P_p\mid B).
 \end{gathered}                                                        \tag{7}
~~~

The last two inequalities apply to any trial on the list. In particular $e(P)=1$ by the [calculation before the rotation bound](harmonic-averaging-of-the-earlier-count-at-prime-powers.md#angular-vectors-and-loss-under-powering).

## The cost of removing substitutions

For a prime $q$ let $`U=U_0(T^q)`$ consist of the irreducible factors of $`D_p`$ that are full substitutions at $q$, with all their multiplicities. Write $`V=D_p/U`$ and let $`s_p(q)`$ be the largest number of distinct roots of $V$ in one $`q`$th-power fiber. We have $`P_p\mid V`$ since all positive powers of the original unit have the same degree. As in the [nonfull degree estimate](harmonic-averaging-of-the-earlier-count-at-prime-powers.md#removing-large-substitutions),

~~~math
                            s_p(q)\le Kp .
~~~

In fact the number in a fiber from one irreducible nonfull factor $R$ is bounded by $`H_R/H'`$. If this number is $`a<q`$, the relative norm and Bézout give a unit in the field of the powered root of log measure $`H_R/a`$. Sum over factors and take the record limit.

Whenever $`s=s_p(q)\le q/2`$ we claim

~~~math
            e(U)+\frac zp h(U)\ll_K \frac{s_p(q)}q .                   \tag{8}
~~~

In the layers of $`D_p`$ for this power, every layer after the first $s$ equals $`U_0`$. Indeed $U$ takes full fibers, disjoint from the images of $V$. The first $s$ layers have product $`U_0^s V^{[q]}`$. Thus $`e(U_0)\le K/(q-s)`$ by (6), so $`e(U)=qe(U_0)`$ and $e(V)$ are finite. Moreover

~~~math
       \|v_{V^{[q]}}\|\le\sqrt{s K}+s\sqrt{K/(q-s)}
                              \le 2\sqrt{sK}.
~~~

By (4), $`|\langle v_V,v_U\rangle|\le 2\sqrt{sK e(U)/q}`$. The trial at $V$ in (7) now gives

~~~math
     e(U)+\frac zp h(U)
            \le -2\langle v_V,v_U\rangle\le 4\sqrt{sK e(U)/q}.
~~~

This proves (8). In particular, for $`q>C_zp^2`$ with $`C_z`$ sufficiently large, $U=1$. Otherwise $h(U)\ge1$ and (8) contradicts $`s_p(q)\le Kp`$.

## Choosing a collection of prime intervals

Suppose the assertion (2) fails for this fixed $z$ in place of the supremum. Since the differences are between zero and $K$, there are $\epsilon,c>0$ and arbitrarily large $X$ such that primes in $`[X,X^2]`$ satisfying

~~~math
                            g_p(z)\le g(z)-\epsilon                   \tag{9}
~~~

have reciprocal sum at least $c$. Here and below the reciprocal sum means $\sum 1/p$ on the specified set. We use the classical estimate $`\sum_{X\le p\le X^2}1/p=\ln 2+o(1)`$. Choose a sequence of these intervals with successive lower endpoints greater than $`C_z X^5`$, increasing $`C_z`$ if necessary.

Within each interval choose a set satisfying (9), having reciprocal sum at least $c/2$, and satisfying $q\nmid r-1$ for every pair in the set. Indeed each $r$ in the interval has at most one smaller prime in it dividing $r-1$. In increasing order two colors suffice, and we keep the heavier color.

We need one further thinning. For each $p$ in this color, apply the [directional count (1), (4)](a-directional-count-for-simultaneous-power-maps.md#counting-overlaps-of-conjugates) to $`D_p`$ on the primes $q>p$ in the color. Its parameter $M$ is at most $Kp$ in the limit since we may take $h=H'$. Thus

~~~math
                      \sum_{q>p}\frac{s_p(q)}q\ll_K 1 .
~~~

Fix a small $\tau>0$, less than $1/2$. Keep each prime independently with probability $\delta>0$ sufficiently small depending on $K,\tau$. Conditional on keeping $p$, the expected sum over the larger kept primes is at most $\tau/2$. Discard any kept $p$ where this sum exceeds $\tau$. By Markov's inequality the expected reciprocal sum surviving is at least $\delta c/4$. We can therefore choose a subset $\mathcal P$ in each interval with

~~~math
            \sum_{p\in\mathcal P}\frac1p\ge c_0>0,\qquad
            \sum_{\substack{q\in\mathcal P\\q>p}}\frac{s_p(q)}q\le\tau
                                   \quad(p\in\mathcal P).             \tag{10}
~~~

Here $`c_0`$ is the same for all intervals.

For $p\in\mathcal P$ remove from $`D_p`$ every irreducible factor that is a full substitution at some larger $q\in\mathcal P$. Call the remaining product $`B_p`$. The removed product is the least common multiple of the individual products $U$ in (8). Each satisfies the hypothesis there by (10), so (5) gives $`e(D_p/B_p)\ll_K\tau`$. By (4), $`e(B_p)\le e(D_p)+O_K(\sqrt\tau)`$. Fix $\tau$ small enough that the error is at most $\epsilon/4$. We have proved

~~~math
          P_p\mid B_p,\qquad h(B_p)\le Kp,\qquad
          e(B_p)+\frac zp h(B_p)\le g(z)-3\epsilon/4 .                \tag{11}
~~~

Moreover $`B_p`$ contains no irreducible full substitution at **any** larger retained prime. This follows within the interval by construction, and for later intervals by (8) and their spacing.

## A norm bound on one interval

For any subcollection $\mathcal S\subseteq\mathcal P$, let $`Z_p\mid B_p`$ for $p\in\mathcal S$ satisfy $`e(Z_p)\le M_0`$ for some fixed $`M_0`$. Write $`W_p=Z_p(T^p)`$. Then

~~~math
     \boxed{\displaystyle
         \left\|\sum_{p\in\mathcal S}\frac{v_{W_p}}p\right\|^2
                       \ll_K M_0\sum_{p\in\mathcal S}\frac1p .}       \tag{12}
~~~

To prove this, decompose by the commuting projections $`\Pi_q`$ for $q\in\mathcal S$. On a simultaneous eigenspace let $J$ be the set of indices on which the projection acts as the identity. Since $`\Pi_p v_{W_p}=v_{W_p}`$, only $p\in J$ contribute there. For each one put $`b_p=1+\#\{q\in J:q>p\}`$. Cauchy–Schwarz with $`\sum_{p\in J}b_p^{-2}\le2`$ bounds the squared norm on this space by twice the sum of the squared individual norms weighted by $`b_p^2`$. Expand the square and sum over the eigenspaces. The resulting bound is at most an absolute constant times

~~~math
   \sum_{p\in\mathcal S}\frac1{p^2}
        \left(\|v_{W_p}\|^2+
              \sum_{q>p}\|\Pi_q v_{W_p}\|^2+
              \sum_{r>q>p}\|\Pi_{qr}v_{W_p}\|^2\right).
~~~

All indices in the sums are in $\mathcal S$. For $j$ coprime to $p$ the projection $`\Pi_j`$ commutes with $`\pi_p^*`$ by their Fourier formulas. Therefore each projected squared norm is $`p\|\Pi_j v_{Z_p}\|^2`$. Apply (6) for $j=q,qr$. No full substitution at any of these larger primes occurs in $`Z_p`$, so the fiber bounds to use are exactly the ones in the [directional count (4)](a-directional-count-for-simultaneous-power-maps.md#directions-and-pairs-of-directions), with parameter at most $Kp$. The expression in parentheses is $`O_K(pM_0)`$, proving (12).

## Powers of a fixed polynomial in the later intervals

Take a fixed product $A$ on our list with $`e(A)<\infty`$, containing no irreducible full substitution at any sufficiently late retained prime. In each sufficiently late interval we can delete at most $`O_A(1)`$ retained primes so that the product of the remaining primes gives an injective power map on the distinct roots of $A$. This is the joint assertion in the [directional lemma](a-directional-count-for-simultaneous-power-maps.md#counting-overlaps-of-conjugates), since $h(A)$ is fixed. It passes to the record limit by stabilization of the finitely many choices in each fixed interval.

For the remaining primes,

~~~math
         e(A^{[p]})\le e(A),\qquad
           \sum_p\big(e(A)-e(A^{[p]})\big)\le e(A).                    \tag{13}
~~~

Indeed let $N$ be their product. For $a\mid N$, $a>1$, write $`R_a`$ for the product of all rotations of $A$ by roots of unity of exact order $a$, taken monic. These polynomials are integral and coprime to $A$ by injectivity. They have finite $e$ by (4), (6) and successive exact quotients in the identities

~~~math
                 A^{[j]}(T^j)=A(T)\prod_{a\mid j,\ a>1}R_a(T)
                                      \qquad(j\mid N).
~~~

Pairing with $`v_A`$ gives $`e(A)-e(A^{[j]})`$ as the sum of the nonnegative terms $`-\langle v_A,v_{R_a}\rangle`$ over the displayed divisors. This proves (13). In particular we may also require $`e(A^{[p]})\ge e(A)-\epsilon/4`$, deleting at most $4e(A)/\epsilon$ further primes per interval. All these deletions cost vanishing reciprocal sum as the intervals go to infinity.

## Shared factors across intervals

We now consider a fixed polynomial $A$ satisfying the conditions of the preceding section, with $P\mid A$. Suppose that on infinitely many retained intervals, there are subsets of reciprocal sum at least $b>0$ on which

~~~math
                        A^{[p]}\mid B_p .                            \tag{14}
~~~

Initially take $A=P$ and $`b=c_0`$. After discarding finitely many intervals and the few primes specified after (13), we may use $b/2$ as the lower bound. Put

~~~math
            Z_p=B_p/A^{[p]},\qquad W_p=Z_p(T^p).
~~~

Then $`e(Z_p)\le 2e(B_p)+2e(A^{[p]})\le 2K+2e(A)`$ by (4) and (13). Moreover

~~~math
 \begin{aligned}
      2\langle v_A,v_{W_p}\rangle
       &= e(B_p)-e(A^{[p]})-e(Z_p)
       \\ &\le g(z)-3\epsilon/4-z h(A)-e(A)+\epsilon/4
       \\ &\le -\epsilon/2 .
 \end{aligned}                                                        \tag{15}
~~~

Here $`h(A^{[p]})=p h(A)`$ even with multiplicities. We used (11), (14) and the trial at $A$ in (7).

We show that one can replace $A$ by $AF$ for a fixed nonconstant $F$ with the same conditions on $AF$ and with some positive lower bound in (14), possibly smaller. Suppose first that for every finite selection of the remaining intervals, infinitely many later intervals have reciprocal sum at least $b/4$ on primes whose $`W_p`$ are coprime to **every** $`W_q`$ of the selection. Then we can successively choose arbitrarily many intervals and subcollections of reciprocal sum at least $b/4$ with this coprimality between intervals. For $J$ of them form the sum of $`v_{W_p}/p`$ over their subcollections. Its squared norm is $`O_{K,A}(J)`$ by (12), since cross terms between intervals are nonpositive. Its pairing with the fixed $`v_A`$ is at most $-Jb\epsilon/16$ by (15). Cauchy–Schwarz rules this out for large $J$.

Thus for some finite selection of intervals, if $U$ is the product of their $`W_q`$, infinitely many later intervals have reciprocal sum at least $b/4$ on primes with $`\gcd(U,W_p)\ne1`$. We have $`e(U)<\infty`$ by construction. Also $U$ contains no irreducible full substitution at any later retained prime $p$. To see this, if a root $\beta$ of $`Z_q(T^q)`$ has all $p$ rotations among its conjugates, then $`\beta^q`$ does too since $p\ne q$. Its minimal polynomial would be a full substitution at $p$ dividing $`B_q`$, contrary to the conclusion after (11).

The directional lemma for $U$ therefore allows discarding $`O_U(1)`$ primes in each later interval so that the $`p`$th power is injective on the distinct roots of $U$. The reciprocal sum remaining on primes meeting $U$ is at least $b/8$ sufficiently far out. There are finitely many divisors of $U$ in the stabilized list. By pigeonholing within each interval and then among infinitely many intervals, a fixed nonconstant divisor $F$ occurs as $`\gcd(U,W_p)`$ on subsets of reciprocal sum bounded below by a positive constant. In particular $e(F)$ is finite by (5), applied with any one witness $p$. Since $`F\mid Z_p(T^p)`$ and powering by $p$ is injective on its distinct roots,

~~~math
                          F^{[p]}\mid Z_p .
~~~

Indeed each powered root preserves its multiplicity and different roots require different powered roots. Consequently $`(AF)^{[p]}\mid B_p`$ on those subsets. The conditions on $AF$ follow from those on $A,U$, proving the claimed replacement.

Every replacement increases $h(A)$ by at least one, whereas (14) and (11) give $`p h(A)\le h(B_p)\le Kp`$. This contradiction rules out (9) on sets of reciprocal sum bounded away from zero for arbitrarily large intervals. Therefore (2) holds at each fixed $z$.

Finally, by uniform continuity of $g$, choose a finite mesh of $I$ on which the variation of $g$ between successive points is at most $\eta$. Since $`g_p`$ is nondecreasing, the supremum of the difference is bounded by $\eta$ plus the sum of its values at the mesh points. Apply the pointwise conclusion and let $\eta$ tend to zero. This proves (2).
