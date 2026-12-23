# A finite reciprocal sum for exceptional prime strides

## A summable loss on compact intervals

Use any joint limit in [harmonic averaging (1)](harmonic-averaging-on-a-fixed-interval-of-positions.md#a-prime-stride-through-the-shorter-profile). Thus, on the prime cycles from the overlap construction under failure of uniform growth, with the unit attaining the selected minimum $H$ chosen of least degree, $E=mH$, and

~~~math
   g_r(z)=\lim\frac1E\ln\left|
                    \sum_{0\le i\lt\lfloor zm/r\rfloor}\{0,x^{ri}\}
                                \right|\qquad(r\ge1,\ z>0).
~~~

The limit is taken along the same records for all fixed $r,z$. We first obtain these limiting functions and then sum over strides.

**Theorem.** For every fixed positive integer $r$ and compact interval $I\subset(0,\infty)$,

~~~math
   \boxed{\displaystyle
      \sum_{p\ {\rm prime}}\frac1p
            \sup_{z\in I}\big(g_r(z)-g_{rp}(z)\big)\lt\infty .}        \tag{1}
~~~

All differences are nonnegative by inclusion of the selected positions. In particular, for every $\epsilon>0$ the primes with supremum at least $\epsilon$ have finite reciprocal sum. We first prove this last statement and then control the sum of the small losses as well.

The result imposes a rate on the approximation along some primes. For any fixed finite family of pairs $(r,I)$ and any positive weights $`w_p`$ with $`\sum_p w_p/p=\infty`$, there are primes tending to infinity on which every displayed supremum is $`o(w_p)`$. Otherwise the sum of the finitely many suprema would eventually be bounded below by a positive multiple of $`w_p`$. For instance one may use $`w_p=1/\ln\ln p`$ for $p\ge3$ by the usual reciprocal prime estimate and partial summation.

There is also a conclusion on the excess and the log measure of the extra factors in the optimizing polynomial at a point of differentiability, given below. These statements permit the earlier profile to have breaks.

## Trial polynomials in the limit

We use the [record limit and angular formulas (3)–(7)](harmonic-averaging-on-a-fixed-interval-of-positions.md#taking-the-record-limit). Here are the conventions. Write $P$ for the minimal polynomial of the selected unit, $`P_j=P^{[j]}`$ for its polynomial after powering and $`F^{[j]}`$ for powering the roots of $F$ with summed multiplicities. For the fixed countable list of sequences of polynomials under consideration take

~~~math
         h(F)=\lim H_F/H,\qquad e(F)=\lim E_F/E,
~~~

where $`H_F=\ln M(F)`$ and $`E_F`$ is the log covolume of the first $m$ shifts less $`mH_F`$. These polynomials have degree $o(E)$, bounded $`H_F/H`$ for each fixed expression, and only nontorsion roots. As in the cited argument we use a further subsequence stabilizing the factor data, with all fixed operations on the list. Every nonconstant polynomial has $h(F)\ge1$. For finite $e$ the vectors $`v_F`$ of that argument satisfy

~~~math
 \begin{gathered}
   e(F)=\|v_F\|^2,\qquad v_{AB}=v_A+v_B,\qquad
   e(\gcd(A,B))+e({\rm lcm}(A,B))\le e(A)+e(B),
   \\ v_{F^{[j]}}=\pi_j v_F,\qquad
      v_{F(T^j)}=\pi_j^*v_F,\qquad
      \Pi_j=j^{-1}\pi_j^*\pi_j,\qquad
      \pi_j\pi_j^*=jI .
 \end{gathered}                                                        \tag{2}
~~~

The $`\Pi_j`$ are commuting orthogonal projections onto the corresponding Fourier multiples. Products and exact quotients of polynomials with finite $e$ have finite $e$. Vectors of coprime polynomials have nonpositive pairing.

Let $`D_j(u)`$ be the nontorsion part of the primitive polynomial gcd of the greatest-rank lattice optimizer for $`P_j`$ at penalty $\ln\sqrt2$ and width $\lfloor um/j\rfloor$. The trial inequalities are

~~~math
   g_j(u)=\frac uj h(D_j(u))+e(D_j(u))
       \le\frac uj h(A)+e(A)\qquad(P_j\mid A).                        \tag{3}
~~~

These hold for any fixed countable set of optimizer widths and trials. For the same $j$, earlier polynomials are multiples of later ones by nesting of the optimizer lattices. Thus $`g_j`$ is concave and piecewise affine on compact subintervals of $u>0$, with finitely many pieces on each. Indeed use (3) at a dense countable set, starting to the left of the given interval. All later $`D_j`$ divide that first polynomial, which has finitely many divisors in the stabilized list. The minimum of their eligible lines gives the profile by (3) and continuity.

In applications of the [directional lemma for arbitrary primes](directional-counts-without-restrictions-on-the-primes.md#two-estimates-for-an-arbitrary-prime-list), its parameter $M$ can be taken as $h(F)+o(1)$ before the record limit by the positive lower bound $H'\sim H$ at degrees $O(m)$. In estimates surviving the limit we may use $M\le h(F)+1$. The tests on any fixed finite list pass to that limit by stabilization, including existence of a coloring from a finite set of possibilities.

## A fixed positive loss

We show for each $z>0$ and $\epsilon>0$ that

~~~math
          \sum_{p:\ g_r(z)-g_{rp}(z)\ge\epsilon}\frac1p\lt\infty .    \tag{4}
~~~

We give the changes and the induction in the [proof for a prime interval](harmonic-averaging-on-a-fixed-interval-of-positions.md#choosing-a-collection-of-prime-intervals). For this proof put $a=z/r$, $`D_p^*=D_{rp}(z)`$. By (3),

~~~math
             e(D_p^*)+\frac ap h(D_p^*)=g_{rp}(z)\le g_r(z),
              \qquad h(D_p^*)\le Kp,\quad e(D_p^*)\le K
~~~

for a fixed $K$. If $U$ consists of all irreducible full substitutions at $q$ in $`D_p^*`$, keeping their full multiplicities, then

~~~math
   e(U)+\frac ap h(U)\ll_K \frac{s_p(q)}q
                \qquad\text{when }s_p(q)\le q/2.                      \tag{5}
~~~

Here $`s_p(q)`$ is the maximum number of distinct roots of $`D_p^*/U`$ with the same $`q`$th power. This is the [substitution estimate (8)](harmonic-averaging-on-a-fixed-interval-of-positions.md#the-cost-of-removing-substitutions), since $`P_{rp}`$ stays in the remaining divisor and the trial coefficient in (3) is $a/p$. The same argument gives $`s_p(q)\le Kp`$ and excludes any such full substitution when $`q>Cp^2`$ with $C$ fixed sufficiently large. In particular a fixed optimizer $`D_j(u)`$ has no irreducible full substitutions at sufficiently large primes, by the same estimate at its fixed parameters.

Suppose the sum in (4) diverges. Choose infinitely many successive finite sets of offending primes, each of reciprocal sum between one and two, with each new prime exceeding $C$ times the square of the preceding set's largest prime. Such sets can always be chosen from the tail. There is no restriction on their internal range.

In each set and for each $p$ in it, the [weighted directional bound (1)](directional-counts-without-restrictions-on-the-primes.md#two-estimates-for-an-arbitrary-prime-list) gives $`\sum_{q>p}s_p(q)/q\ll_K1`$ on the larger primes in that set. Keep each prime independently with a fixed small probability. Conditional on keeping $p$ the expected sum on the larger kept primes is then arbitrarily small. Discard primes where the sum exceeds a fixed small $\tau\lt 1/2$. By Markov's inequality we may retain reciprocal sum bounded below by some $c>0$ in every set. For each retained $p$, delete from $`D_p^*`$ the factors that are full substitutions at any larger retained prime, to obtain $`B_p`$. By spacing we need only consider its own finite set. The removed product is a least common multiple, of excess at most $`O_K(\tau)`$ by (2) and (5). Thus $`e(B_p)\le e(D_p^*)+O_K(\sqrt\tau)`$ by (2). Taking $\tau$ sufficiently small gives

~~~math
      P_{rp}\mid B_p,\qquad
      e(B_p)+\frac ap h(B_p)\le g_r(z)-3\epsilon/4 .                  \tag{6}
~~~

Two estimates from the prime interval argument apply on each of our retained sets.

For $`Z_p\mid B_p`$ with bounded $`e(Z_p)`$, the [norm bound (12)](harmonic-averaging-on-a-fixed-interval-of-positions.md#a-norm-bound-on-one-interval) gives

~~~math
           \left\|\sum_p v_{Z_p(T^p)}/p\right\|^2\ll 1 .               \tag{7}
~~~

This holds on every subset. Its proof uses only bounded reciprocal sum and the bound on the weighted single and double fibers over larger primes. Both hold by construction and the unrestricted directional lemma, since $`h(Z_p)\le Kp`$ and $`Z_p`$ has no full substitutions at those primes.

For fixed $A$ with finite $e(A)$ and no irreducible full substitutions at sufficiently late retained primes, we can discard $`O_A(1)`$ primes in each sufficiently late set and use $`O_A(1)`$ colors so the product power in each color is injective on the distinct roots of $A$. This is the [injectivity assertion](directional-counts-without-restrictions-on-the-primes.md#injectivity-for-a-bounded-height-budget). Within each color the [rotation identity (13)](harmonic-averaging-on-a-fixed-interval-of-positions.md#powers-of-a-fixed-polynomial-in-the-later-intervals) gives

~~~math
       e(A^{[p]})\le e(A),\qquad
       \sum_p\big(e(A)-e(A^{[p]})\big)\le e(A).                       \tag{8}
~~~

We may therefore require $`e(A^{[p]})\ge e(A)-\epsilon/4`$ on these sets by discarding only $`O_{A,\epsilon}(1)`$ further primes. The reciprocal sum lost tends to zero.

Now start at $`A=P_r`$, which has finite excess by (2) and the powered layer bound applied to $P$. Suppose $A$ satisfies the hypotheses of the second estimate, $`P_r\mid A`$ and $`A^{[p]}\mid B_p`$ on subsets of reciprocal sum bounded below in infinitely many of the retained sets. After the bounded deletions for (8), put $`Z_p=B_p/A^{[p]}`$, $`W_p=Z_p(T^p)`$. Then $`e(Z_p)`$ is bounded, and

~~~math
   2\langle v_A,v_{W_p}\rangle
       =e(B_p)-e(A^{[p]})-e(Z_p)\le-\epsilon/2
~~~

by (6), (8) and $`g_r(z)\le a h(A)+e(A)`$.

The [shared factor argument](harmonic-averaging-on-a-fixed-interval-of-positions.md#shared-factors-across-intervals) now gives a fixed nonconstant $F$ for which $AF$ satisfies the same induction hypotheses. Explicitly, if a positive reciprocal sum could always avoid every finite union of earlier factors, take successively many subsets of uniformly positive reciprocal sum with the $`W_p`$ coprime across subsets. The squared norm of the sum in (7) over $J$ such subsets is $O(J)$ by nonpositive cross terms, contradicting a pairing with $`v_A`$ negative of order $J$. Thus some finite product $U$ of earlier $`W_p`$ meets a uniformly positive reciprocal sum in infinitely many later sets. This product contains no full substitution at later retained primes, since a full orbit of rotations survives raising to an earlier, coprime power. Discard the bounded exceptions for injectivity of each individual later power on $U$. One fixed nonconstant divisor $`F=\gcd(U,W_p)`$ recurs on subsets of uniformly positive reciprocal sum in infinitely many sets, by finiteness of the divisors. It has finite $e$ by (2), and $`F^{[p]}\mid Z_p`$ by injectivity. This proves the induction step. But $h(A)$ increases by at least one each time and is bounded by $K$ from $`A^{[p]}\mid B_p`$. This proves (4).

## Reducing the remaining factors to small total log measure

Fix $z>0$, keep $a=z/r$ and $`D_p^*=D_{rp}(z)`$, and put $`\ell_p=g_r(z)-g_{rp}(z)`$. Choose $0\lt u\lt v\lt z$ such that $`g_r`$ is affine on a neighborhood of $[u,v]$. Write $`D=D_r(v)`$, so the slope there is $h(D)/r$ by (3). Applying (3) to $`D_{rp}(v)`$ at $u$ gives

~~~math
     \frac{h(D_{rp}(v))}{p}
          \le h(D)+\frac r{v-u}\big(g_r(u)-g_{rp}(u)\big).            \tag{9}
~~~

Exclude primes with $`g_r(u)-g_{rp}(u)\ge(v-u)/(8r)`$. They have finite reciprocal sum by (4).

For all but finitely many primes, powering by $p$ is injective on the distinct roots of $D$. Indeed $D$ has no full substitutions at sufficiently large primes by (5), and the directional lemma leaves at most a bounded number of individual failures on **every** finite set of the remaining primes. We then have

~~~math
                          D^{[p]}\mid D_{rp}(v).
~~~

To see this, the lattice optimizer at $`P_{rp}`$ embeds by $`T\mapsto T^p`$ in the optimizer at $`P_r`$ by [nesting on a subset of positions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). All selected positions fit since $p\lfloor vm/(rp)\rfloor\le\lfloor vm/r\rfloor$. On those positions the lattice kernel is exactly the kernel for $`P_{rp}`$ in the shortened word. Thus the earlier gcd at $`P_r`$ divides the substituted gcd, using that substitution preserves coprimality over $\mathbb Q$. Taking nontorsion parts gives $`D\mid D_{rp}(v)(T^p)`$. The power map is unramified at nonzero roots and injective on the distinct roots here, which gives the assertion with multiplicities.

Take

~~~math
       A=\gcd\big(D,D_p^*(T^p)\big),\qquad Y_p=D_p^*/A^{[p]} .
~~~

This is a polynomial quotient by the same injectivity. We have $`P_r\mid A`$ since $`P_{rp}\mid D_p^*`$. Also $A$ is one of finitely many divisors of $D$, with finite $e(A)$ by (2) applied at any one occurrence. Nesting at $rp$ gives $`D_p^*\mid D_{rp}(v)`$. Since $`A^{[p]}`$ takes exactly the common multiplicities of $`D^{[p]}`$ and $`D_p^*`$, we have

~~~math
       Y_p\mid D_{rp}(v)/D^{[p]},\qquad
           \alpha_p:=h(Y_p)/p\le 1/8                                \tag{10}
~~~

by (9). This use of $A$ permits $z$ itself to be a break of the profile.

We work with the primes giving one fixed $A$. Take any finite set of them, after omitting a fixed initial segment. Discard $`O_D(1)`$ primes and use $`O_D(1)`$ colors by the directional lemma at $D$. Within a color the product power is injective on $D$, hence on $A$. Work in one such color $\mathcal P$. In particular (8) holds there and for any two distinct primes $p,q$ in the color,

~~~math
                 e(A^{[pq]})\le e(A) .
~~~

The cost of the bounded number of discarded primes in the sum of $`\ell_p/p`$ is bounded independently of the finite set.

## The cost of possible intersections

Every irreducible factor $R$ of $`Y_p`$ has $`R(T^p)`$ irreducible. Indeed if $`\beta^p`$ is a root of $R$ and $`[\mathbb Q(\beta):\mathbb Q(\beta^p)]\lt p`$, the [relative norm argument](harmonic-averaging-of-the-earlier-count-at-prime-powers.md#coprime-pullbacks-and-the-reciprocal-weights) gives a nontorsion unit in $`\mathbb Q(\beta^p)`$ of log measure $`H_R/p`$. This contradicts (10) and $H'\sim H$. The full degree ratio $p$ gives irreducibility. Thus if $`Y_p(T^p)`$ and $`Y_q(T^q)`$ share a root with $p\lt q$, some $`R(T^p)`$ equals $`S(T^q)`$ with $`S\mid Y_q`$. Comparing exponents gives a full substitution at $q$ in $R$.

For each $p\in\mathcal P$ put

~~~math
          L_p=\{q\in\mathcal P:q>p,
                 \ Y_p\text{ has an irreducible full substitution at }q\}.
~~~

For $q>p$ in the color the $`q`$th power is injective on the distinct roots of $`A^{[p]}`$. No factor there is a full substitution at $q$. By the [one-direction counts](directional-counts-without-restrictions-on-the-primes.md#counting-fibers-of-the-same-type) for $`Y_p`$ we therefore have

~~~math
     s_p(q)\le 2+b_q,\qquad b_q\ge0,\qquad
               \sum_{q>p} b_q\le 2h(Y_p) .
~~~

Indeed one root per fiber suffices for $`A^{[p]}`$, and the sum of the positive excesses above one for $`Y_p`$, after the directional deletions, is at most twice the height parameter. Here $`s_p(q)`$ still refers to $`D_p^*=A^{[p]}Y_p`$. By (10), $`s_p(q)\le q/2`$ for sufficiently large $p$.

Let $`U_q`$ be the product of the full substitutions at $q$ in $`Y_p`$, with all their multiplicities, for this fixed $p$. It is also the full substitution part of $`D_p^*`$ at $q$. If $`q\in L_p`$ then by (5), $`a/p\ll_K s_p(q)/q`$. Thus for $`q>C_1p`$ with $`C_1`$ sufficiently large depending on $a,K$, we have $`s_p(q)\le2b_q`$ on $`L_p`$. For the bounded ratio range $`\sum_{p\lt q\le C_1p}1/q\ll_{C_1}1/\ln p`$ by the elementary upper bound for the number of primes. Consequently

~~~math
       \sum_{q\in L_p}\frac{s_p(q)}q
                           \ll_{a,K}\alpha_p+\frac1{\ln p}.           \tag{11}
~~~

For any subset $`J\subseteq L_p`$ put $`U={\rm lcm}_{q\in J}U_q`$ with empty value one. We have

~~~math
   e(U)+|\langle v_{A^{[p]}},v_U\rangle|
                    \ll_{A,K}\sum_{q\in J}\frac{s_p(q)}q .            \tag{12}
~~~

Indeed the excess bound follows from (2) and (5). The vector of $`U_q`$ belongs to the range of $`\Pi_q`$ by (2), since $`U_q`$ is a substitution. Its unsubstituted polynomial has finite excess by splitting the first $m$ shifts into orthogonal residue classes and comparing the comparable widths $m$ and $\lfloor m/q\rfloor$ for each fixed $q$. The vector of $U$ belongs to the sum of the corresponding projection ranges. To check this, adjoin the products one at a time. At each step the new factor is $`U_q`$ divided by its gcd with the previous least common multiple, has finite excess by (2), and still consists entirely of irreducible full substitutions at $q$.

The squared norm of the projection of $`v_{A^{[p]}}`$ on this sum of ranges is bounded by

~~~math
        \sum_{q\in J}\|\Pi_q v_{A^{[p]}}\|^2
           =\sum_{q\in J}\frac{e(A^{[pq]})}q
           \le e(A)\sum_{q\in J}\frac1q .
~~~

The projections commute, so this follows by simultaneous decomposition. Since $`s_p(q)\ge1`$, Cauchy–Schwarz proves (12). The projection bound here lets us pay the first power of the sum on the right of (12).

## Summing the small losses

Select a random subset $\mathcal T$ of the color, independently keeping every prime with a fixed probability $\delta>0$ to be chosen. For $p\in\mathcal T$ take $`J=L_p\cap\mathcal T`$ and $U$ as in (12), and write

~~~math
      Z_p=Y_p/U,\qquad W_p=Z_p(T^p),\qquad
      t_p=\sum_{q\in J}\frac{s_p(q)}q,\qquad
      d_p=e(A)-e(A^{[p]}).
~~~

Then $`W_p`$ are pairwise coprime by the intersection test above. The comparison (3) at $A$ and the equality at $`D_p^*`$ give

~~~math
 \begin{aligned}
    -2\langle v_A,v_{W_p}\rangle
        &=e(A^{[p]})+e(Y_p)-e(D_p^*)
                               +2\langle v_{A^{[p]}},v_U\rangle
        \\ &\ge \ell_p+a\alpha_p+e(Y_p)-d_p-O_{A,K}(t_p).
 \end{aligned}                                                        \tag{13}
~~~

Also $`e(Z_p)\le2 e(Y_p)+O_K(t_p)`$. Expand the nonnegative squared norm

~~~math
                 \left\|v_A+\frac14
                         \sum_{p\in\mathcal T}v_{W_p}/p\right\|^2 .
~~~

The cross terms between distinct $`W_p`$ are nonpositive and their squared norms are $`p e(Z_p)`$. Thus (13) gives

~~~math
    \sum_{p\in\mathcal T}
       \frac{\ell_p+a\alpha_p+e(Y_p)/2}{p}
       \le 4e(A)+\sum_{p\in\mathcal T}\frac{d_p+O_{A,K}(t_p)}p .
~~~

Conditional on keeping $p$, the expectation of $`t_p`$ is at most $`C_{a,K}\delta(\alpha_p+1/\ln p)`$ by (11). Take expectations and divide by $\delta$. The sum of the $`d_p`$ over the entire color is at most $e(A)$ by (8). Choose $\delta$ sufficiently small depending only on $a,K,A$ to absorb the term involving $`\delta\sum\alpha_p/p`$. Since $`\sum_p1/(p\ln p)`$ converges, this proves

~~~math
        \sum_{p\in\mathcal P}\frac{\ell_p+\alpha_p+e(Y_p)}p
                                      \ll_{a,K,A} 1 .                \tag{14}
~~~

The bound is independent of the finite set. Sum over its bounded number of colors and the finitely many choices of $A$. For the discarded primes the loss is bounded by $`g_r(z)`$, and the initial exception in (9) costs a finite sum by (4). This proves $`\sum_p \ell_p/p\lt\infty`$ at each fixed $z$. To conclude (1), on each affine piece of $`g_r`$ the difference $`g_r-g_{rp}`$ is convex, so its maximum is at an endpoint. It suffices to sum the pointwise estimates at the endpoints of $I$ and its finitely many interior breaks.

## Extra factors at a differentiability point

Suppose $`g_r`$ is differentiable at $z$. We may use $v=z$ in (9), taking $u$ just to its left. For all sufficiently large primes, $`A=D_r(z)`$ by nesting and injectivity, and $`Y_p=D_{rp}(z)/D_r(z)^{[p]}`$. In this case

~~~math
       \boxed{\displaystyle
          \sum_{p\ {\rm sufficiently\ large}}
               \left(\frac{h(Y_p)}{p^2}+\frac{e(Y_p)}p\right)
                                    \lt\infty .}                      \tag{15}
~~~

Indeed (14) handles the retained primes. Both $`h(Y_p)/p`$ and $`e(Y_p)`$ are bounded on all sufficiently large primes by (3), (2) and $`e(D_r(z)^{[p]})\le e(D_r(z))`$ from the individual injectivity. Thus (4) handles the initial exceptional set in (9) and the bounded number of primes omitted from any finite set costs a bounded amount. Formula (15) retains multiplicities and controls the actual quotient of the nontorsion parts in the stabilized record limit. It allows additional factors of small normalized cost.
