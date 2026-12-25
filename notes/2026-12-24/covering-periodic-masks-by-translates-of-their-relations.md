# Covering periodic masks by translates of their relations

## A bound beyond the inverse of the log measure

Take a nontorsion unit $\alpha$ with $H=\ln M(\alpha)$ sufficiently small. Assume its minimal polynomial has exponent gcd one and no nontorsion unit of at most its degree has log measure at most $H/2$. These are the [hypotheses at the retained minima](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs).

For a finite $A\subset\mathbb Z$ put $u=\ln\sqrt2$ and define

~~~math
  C(A)=\min_{M}\{\ln\det M+u(|A|-\mathop{\mathrm{rank}}M)\},
        \qquad D(A)=C(A)-H|A|.
~~~

Use all sublattices of the integer relations among the powers at positions in $A$, with Euclidean covolume in the span and $\det0=1$. For nonempty $A$ write $`z_q(A)`$ for the total variation distance from uniform of a uniformly chosen position reduced modulo $q$.

**Theorem.** There are absolute constants $c,c'\gt 0$ such that for every nonempty finite mask and every integer $q\ge1$,

~~~math
  \boxed{\displaystyle
    B=qH\ \le\ \exp(c H^{-1/3}\ln(1/H))
       \quad\Longrightarrow\quad
    D(A)\ge
      \frac{c' H|A|\,z_q(A)}{\sqrt{(1+B)\ln(2+B)}} .}                 \tag{1}
~~~

In particular, if $`D(A)\le\delta H|A|`$ with $\delta\to0$, total variation tends to zero uniformly up to any cutoff within (1) satisfying $B\ln(2+B)=o(\delta^{-2})$. The [single-basis inequality (14)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#a-finite-inequality-for-integer-relations-at-any-stride) gives this conclusion if $`b_q=o(\delta^{-1})`$ where $`b_q=\ln M(\alpha^q)`$. This earlier estimate can still be preferable when the degree drops. The new estimate is useful even when $`b_q=B`$.

We first work on one period. The key point is that a few random translates leave some labels uncovered, yet the translated spaces of relations can exhaust the entire coordinate space on the covered labels. At specialization this would charge more than the available cost. We ensure concentration of the number of uncovered labels by bounding Fourier coefficients using short arithmetic progressions.

## Passing to the cost of one period

Use greatest-rank minimizers. We recall two properties of the [lattice minimization](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The cost is submodular, and inclusion of sets gives inclusion of the minimizing lattices under zero padding. Indeed the sum and intersection of two minimizers have combined log covolume at most the sum of the original two, by projecting off the common span and using the volume inequality for concatenated bases. Ranks add across sum and intersection. For nested masks the sum and intersection must then be optimal on the larger and smaller masks respectively. The greatest-rank optimizer is saturated in the kernel and unique by the same sum argument. Also $C$ is increasing, by taking the kernel of projection onto a deleted coordinate. A nonzero integral coordinate image has covolume at least one.

The cost is translation invariant, and $D$ is nonnegative. Indeed every lattice of relations of rank $r$ has log covolume at least $rH$ by the [leading coefficient bound](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#a-finite-inequality-for-integer-relations-at-any-stride). In particular the codimension of an optimizer is at most $D(A)/(u-H)$.

For $J\subseteq\mathbb Z/q$ choose one representative of each label and put

~~~math
       C_q(J)=\lim_{N\to\infty}\frac{C(J+q[0,N))}{N},
                 \qquad E_q(J)=C_q(J)-H|J|.
~~~

All intervals of positions are integral. The limit exists by subadditivity, and changing representatives changes the finite cost by $O(1)$ as $N\to\infty$ with all other data fixed, since adding one coordinate costs at most $u$. Thus $`C_q`$ is increasing and cyclically invariant, and $`E_q`$ is nonnegative, cyclically invariant and submodular. For the full inverse image of $J'\subseteq\mathbb Z/d$ under reduction modulo a divisor $d$,

~~~math
                     E_q(J)=(q/d)E_d(J').                             \tag{2}
~~~

This follows by counting the periods in the same list.

## The formal rank of an optimizing lattice

Let $`t=|J|`$, $\beta=\alpha^q$, $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]$, $`b=b_q=B/e`$. Fix $N$. Write the rows of the optimizer $M$ on the $N$ periods as polynomial vectors, sending the coordinate at $a+qj$ to $T^j$ in column $a$. Let $V$ be their span over $\mathbb Q(T)$ of dimension $s$, with $k=t-s$. Write $`C_N=C(J+q[0,N))`$. Projection onto $s$ pivot columns is injective on $V$, hence $`\mathop{\mathrm{rank}}M\le Ns`$. In particular

~~~math
                     k\le \frac{C_N/N-Ht}{u-H}.                       \tag{3}
~~~

Use a polynomial module basis for $V\cap\mathbb Q[T]^J$ to specialize $V$ at $T=\beta$. This basis has rank $s$ there since the module is a direct summand over $\mathbb Q[T]$. Let $`r_*`$ be the rank over $\mathbb Q(\beta)$ of the map on this specialization taking $v$ to $`\sum_{a\in J} v_a\alpha^a`$. Write $h(V)$ for the circle mean of the log Euclidean norm of the primitive integral tuple of maximal minors, after all common polynomial factors are removed. Then

~~~math
                h(V)+b r_*+u k\ \le\ C_N/N .                         \tag{4}
~~~

To prove this, take the submodule of polynomial vectors of $V$ whose evaluated rows are relations. It still has rank $s$ since it contains $M$. For a polynomial basis of this submodule make the minors integral with integer content one, retaining polynomial factors. Call their height $\widetilde h$. At $\beta$ the basis loses at least $`r_*`$ dimensions. Thus every maximal minor is divisible by the minimal polynomial of $\beta$ to power $`r_*`$, by Smith form over $\mathbb Q[T]$. Consequently $`\widetilde h\ge h(V)+b r_*`$ by Gauss's lemma and nonnegativity of log measure for nonzero integer polynomials.

Here are details of the upper bound for $\widetilde h$, refining the [polynomial module estimate (5)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#the-cost-of-a-common-system-of-polynomial-relations). Form $`M_l=\sum_{j=0}^{l-1}T^j M`$ for $l\to\infty$ at fixed $N$. The estimate there gives
$`\ln\det M_l\ge l\widetilde h-O(1)`$. Indeed the $l+O(1)$ shifts of the module basis there contain $`M_l`$ in their saturated coefficient lattice of rank $sl+O(1)$ and log determinant at least $l\widetilde h-O(1)$. The rank of $`M_l`$ is at least $sl$ by taking shifts of $s$ formally independent rows. Completing it with a bounded number of shifts of basis rows costs only $O(1)$ in log determinant.

For the reverse estimate take first the $\lfloor l/N\rfloor$ disjoint shifts by multiples of $N$, with the full original costs on those blocks. Adjoin the other shifts one by one. Each new rank costs at most $u$ on average in log determinant, since every quotient of $M$ by a primitive sublattice has this upper bound by optimality against that sublattice. Projecting further off the preceding span cannot increase the volume, and enlarging the lattice within the preceding span can only decrease its covolume. Hence

~~~math
      \ln\det M_l\le
         u(sl+O(1))+\lfloor l/N\rfloor(C_N-uNt).
~~~

Divide by $l$ to get (4). The case $s=0$ follows directly. In particular if $k=0$, then (4) charges $b$ times the rank of the label powers over $\mathbb Q(\beta)$. By the [rank gain from the conjugate ratios (2)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows), this gives

~~~math
          C_N/N-Ht\ \ge\ \tfrac12 B(t/q)(1-t/q)
                                  \qquad(k=0).                        \tag{5}
~~~

## Progressions and Fourier coefficients

We show that for each $d\ge2$ dividing $q$, a progression $P$ of length $l$ between $d/6$ and $d/2$ with invertible step modulo $d$ satisfies

~~~math
                            E_d(P)\gg dH.                              \tag{6}
~~~

Assume the bound on $B$ in (1), with $c$ sufficiently small. By translation take representatives $0,v,\ldots,(l-1)v$ with $v$ a positive integer coprime to $d$. Suppose $`E_d(P)\lt lH/10`$. Take $N$ sufficiently large that $`C_N/N\le 6lH/5`$ on this progression, with stride now $d$. By monotonicity this upper bound applies to every initial segment of $j$ labels with the same representatives. Denote the corresponding formal spaces by $`V_j`$, dimensions by $`s_j`$, and codimensions by $`k_j=j-s_j`$. Regard rows as polynomials of degree less than $j$ in $X$, with $X^i$ representing label $iv$. By (4), $`k_j\le 6lH/(5u)`$. In particular $l\to\infty$ in any violating sequence as $H\to0$, since for bounded $l$ we would have $`k_l=0`$, contrary to (5).

By nesting of optimizers both $`V_j`$ and $`XV_j`$ lie in $`V_{j+1}`$, since adding $v$ translates the actual list into the next one. Thus $`k_j`$ is nonincreasing once $`s_j\gt 0`$, since $`V_j+XV_j`$ has dimension at least $`s_j+1`$. Some $3l/4\le j\lt l$ has $`k_j=k_{j+1}`$, by the bound $`k_j=O(lH)`$. Put $`s=s_j`$. Then

~~~math
            V_j=R(T,X)\mathop{\mathrm{span}}_{\mathbb Q(T)}
                                    \{1,X,\ldots,X^{s-1}\},
                         \qquad \deg_X R\le k_j .                      \tag{7}
~~~

In fact $`\dim(V_j+XV_j)=s+1`$. For $s\gt 1$ the space of $`f\in V_j`$ with $`Xf\in V_j`$ has dimension $s-1$ and its sum with its shift equals $`V_j`$ by dimension. Induct to obtain (7), starting with a single generator. Normalize $R$ to have integral coefficients primitive over $\mathbb Z[T]$. The indicated basis has full rank at every specialization since $R$ never becomes the zero polynomial there.

We must have $R(\alpha^d,\alpha^v)=0$. Otherwise the rank $`r_*`$ in (4) is $`\min(s,e_d)`$ where $`e_d=[\mathbb Q(\alpha):\mathbb Q(\alpha^d)]`$, since $\alpha^v$ generates the full extension by coprimality. By the [tiling proof (4)](comparing-shift-laws-for-a-unit-and-its-powers.md#tiling-the-roots-over-each-conjugate), $`e_d`$ divides $d$, and equality would force exponent gcd divisible by $d$. Thus $`e_d\le d/2`$. We obtain

~~~math
     b_d r_* = dH\min(s/e_d,1)
             \ge \min(2sH,dH)>6lH/5,
~~~

since $s\ge3l/4-O(lH)$, contradicting (4).

Take an irreducible factor $`R_0`$ vanishing at that point. It depends on $X$, and its exponent span in $X$ is between one and $`k_j\lt d`$. It cannot be cyclotomic in a monomial. That would force $`dv_1+vv_2=0`$ for a nonzero integral pair with $`|v_2|\lt d`$, impossible. Remove any monomial factors. By the [height charge (1)](charging-a-factor-after-combining-equal-exponents.md#the-height-charge) with variables $T,X$ and exponents $X^i$, each of the $s$ dimensions of (7) costs at least $`m(R_0)`$ in $`h(V_j)`$, where $m$ is log Mahler measure over both variables. By (4), $`m(R_0)\ll H`$. But the [bound in one variable (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives

~~~math
            m(R_0)\gg
               \left(\frac{\ln\ln(3k_j)}{\ln(3k_j)}\right)^3 .
~~~

Here $`k_j\ll lH\le B`$. The last bound forces $\ln(2+B)\gg H^{-1/3}\ln(1/H)$, excluded by choosing the absolute constant $c$ in (1) small enough. This proves (6).

For nonzero $w\bmod q$ write $`\widehat J(w)=q^{-1}\sum_{a\in J}\exp(2\pi\mathrm i wa/q)`$. We obtain

~~~math
                    \max_{w\ne0}|\widehat J(w)|\ll E_q(J)/B .         \tag{8}
~~~

Indeed average the cyclic translates of $`1_J`$ with probability weights $(1+\cos(2\pi wj/q+\theta))/q$ on shifts $j$, choosing the phase so the result is $`|J|/q+|\widehat J(w)|\cos(2\pi wi/q)`$ at $i$. For any such average $f$, submodularity gives
$`\int_0^1 E_q(\{i:f(i)\ge y\})\,dy\le E_q(J)`$ by the [ordered increment argument](fourier-bias-and-entropy-on-arcs-of-positions.md#from-one-coefficient-to-every-arc). If the coefficient is nonzero, levels strictly between $`|J|/q`$ and $`|J|/q+|\widehat J(w)|/2`$ select the inverse image of a progression as in (6) at $d=q/\gcd(w,q)$. In that cyclic image the arc is centered at zero with radius between $1/6$ and $1/4$ in turns. Its length in points can exceed $d/2$ by rounding, but is at most $(d+1)/2$. In this case intersect with a translate displaced by one image point to obtain length $(d-1)/2$ at cost at most twice the original by submodularity. Equations (2) and (6) prove (8).

## Random translates of the mask and the relations

We prove the periodic estimate with $`a=1-|J|/q`$ and $\rho=1-a$,

~~~math
       \frac{E_q(J)}B\gg\frac{\rho a}{\sqrt{(1+B)\ln(2+B)}}.          \tag{9}
~~~

For bounded $B$ this follows from the [finite lattice bound (14)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#a-finite-inequality-for-integer-relations-at-any-stride) on the $N$ periods at price $u$, since their deviation is $a$ and $`b_q\le B`$. We can assume $B\to\infty$. First treat $1/8\le\rho\lt 1$. Put $`\delta=E_q(J)/B`$, $L=\ln(2+B)$, $w=(BL)^{-1/2}$. Suppose

~~~math
                           \delta=o(aw).                              \tag{10}
~~~

Let $l$ be the first positive integer with $a^l\le w$. Thus $aw\lt a^l\le w$ and $l=O(L)$. Take $l$ independent uniform translates of $J$ in $\mathbb Z/q$. Write $`J_i`$ for their union through step $i$, starting with $`J_0=\varnothing`$, and $`Y=1-|J_l|/q`$. We show three estimates.

**The number missed.** We have $\mathbb E Y=a^l$ and $Y=(1+o(1))a^l$ in probability. Indeed for the complement $D$ of $J$ set $`r_t=|D\cap(D+t)|/q`$. Then

~~~math
      \mathbb E Y^2=q^{-1}\sum_t r_t^l,\qquad
      q^{-1}\sum_t r_t=a^2,\qquad
      q^{-1}\sum_t(r_t-a^2)^2=\sum_{w'\ne0}|\widehat J(w')|^4
                                   \ll a\delta^2
~~~

by Parseval, (8), and $`\sum|\widehat D|^2=a`$. For $l\ge2$, Taylor's formula on $[0,a]$ gives
$`\mathop{\mathrm{Var}}Y\ll l^2 a^{l-1}\delta^2`$. Dividing by $a^{2l}$ gives $`O(l^2\delta^2/(a\,a^l))=o(1)`$ since $L^2 w\to0$. For $l=1$ the variance vanishes.

**The cost of the union.** We have

~~~math
                    \mathbb E E_q(J_l)\le E_q(J)/\rho .             \tag{11}
~~~

For fixed sets $X,S$ and one independent uniform translate $T$ of $J$, add the sites of $S$ in fixed order to $X\cup T$. A site in $T$ costs zero, and otherwise its marginal increment in $`E_q`$ is at most that when adding to $X$ in the same order by submodularity. Thus the expected increase is at most $`a(E_q(X\cup S)-E_q(X))`$, also valid for negative increments. Take $`X=J_i`$ and $S$ a further independent translate. Successive mean increments are bounded above by $a$ times the preceding increment, proving (11). By nonnegativity, (10) and $a^l\gt aw$ this gives $`E_q(J_l)=o(Ba^l)`$ in probability.

**The rank covered.** Use the standard representatives in $[0,q)$ and choose $N$ sufficiently large, with all parameters so far fixed, that

~~~math
       0\le C(U+q[0,N'))/N'-C_q(U)\le Baw/L
~~~

for every $U\subseteq\mathbb Z/q$ and $`N'\in\{N,N+1\}`$. This is possible by the finite number of masks. Let $V$ be the formal row space in (3) at $J,N$, padded to $q$ columns. Write $`k=|J|-\dim V`$. Then $k\ll B(\delta+aw/L)=o(Baw)$ by (3).

Let $\tau$ act on coordinate vectors over $\mathbb Q(T)$ by shifting one place, multiplying by $T$ at the wrap. For every subspace $W$ in the $q$ columns,

~~~math
    \mathbb E_j\dim(W\cap\tau^j V)\le \frac{\dim W\dim V}q             \tag{12}
~~~

with $j$ uniform modulo $q$. Indeed subtract the right side from the left to get a supermodular function of $W$, by the dimension formula for sums and intersections. It is invariant under $\tau$ since $\tau^q=T$. Its maximizing subspace of greatest dimension is unique, since the sum of two maximizers is a maximizer. Thus it is invariant under $\tau$. The polynomial $X^q-T$ is irreducible over $\mathbb Q(T)$ by Eisenstein, so the only invariant subspaces are zero and the whole space. The function vanishes on both, proving (12).

For the shifts used to construct $`J_l`$, sum the corresponding spaces $\tau^j V$. At each step (12) shows that in expectation the remaining ambient codimension shrinks by a factor at most $a+k/q$. The formal space for the optimizer on $`J_l`$ with $N+1$ periods contains this entire sum. Indeed each actual translated list fits into those periods and the optimizers nest. The extra period accommodates every wrap. Let $`k_l`$ denote its codimension **inside** the $`|J_l|`$ columns. Subtracting the expected number of omitted labels gives

~~~math
       \mathbb E k_l
             \le q((a+k/q)^l-a^l)
             \le l k\,a^{l-1}\exp(lk/(qa))=o(1).                     \tag{13}
~~~

In fact $lk/(qa)=o(LHw)=o(1)$ and $lk a^{l-1}=o(LBw^2)=o(1)$.

With probability tending to one $`k_l=0`$, $Y\sim a^l$, and the cost per period at $N+1$ minus $`H|J_l|`$ is $o(Ba^l)$. Yet (5) gives a lower bound $BY(1-Y)/2$ on that excess. This contradiction proves (9) in the specified density range.

If $0\lt \rho\lt 1/8$, take $\lceil1/(4\rho)\rceil$ independent translates. Some union has density at least $1-\exp(-1/4)\gt 1/8$ by averaging, and every union has density at most $3/8$. Its excess is at most the sum of the excesses by submodularity and nonnegativity. Applying the established case gives (9). The empty and full masks are immediate.

## Arbitrary sets of positions

Put $`m_a=\#\{i\in A:i\equiv a\bmod q\}`$ and $`J_j=\{a:m_a\ge j\}`$ for $j\ge1$. Then

~~~math
                         D(A)\ge\sum_{j\ge1} E_q(J_j).                 \tag{14}
~~~

Indeed use the $N$ translates $A+iq$, $0\le i\lt N$. The sum of their costs $C$ dominates the sum of the costs of their multiplicity levels by submodularity. One can insert each set into the previous nested levels by taking unions and passing intersections to the next level. Level $j$ contains $`N-O_{A,q}(1)`$ common full periods on $`J_j`$, by intersecting the intervals of period indices contributed by the original positions. Use monotonicity of $C$, divide by $N$ and pass to the limit. Subtracting $`H|A|=H\sum_j|J_j|`$ proves (14).

The triangle inequality gives

~~~math
             |A|z_q(A)\le\sum_{j\ge1}|J_j|(1-|J_j|/q)
~~~

by writing the occupancy vector as the sum of the indicators of $`J_j`$. Together (9) and (14) prove (1).

## What the lattice bound implies for ordinary subset sums

For independent fair bits put $`Y_A=\sum_{i\in A}X_i\alpha^i`$. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) yields throughout the range of (1)

~~~math
   \ln|\mathop{\mathrm{supp}}Y_A|\ \ge\ -\ln\max_y\Pr(Y_A=y)
       \ \ge\ \frac{H|A|}{48}
         \left(1+\frac{c' z_q(A)}{\sqrt{(1+B)\ln(2+B)}}\right).      \tag{15}
~~~

This transfer loses a constant factor. The [sharper direct binary estimate (11)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#ordinary-binary-sums) is stronger when $`b_q\le\ln(1/H)/2`$. At the [retained minimizing prime inputs](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) all ordinary binary partitions on $A\subseteq[0,n)$ agree with those of the lift, so (15) holds there as well.

In particular take the [retained dyadic indices](fourier-bias-and-entropy-on-arcs-of-positions.md#bounds-at-the-prime-minima) with $S$ the full binary log count and $X=S-nH\ll S H^{33/100}$. For $`|A|\gg n`$ and $D(A)\ll X$, (1) gives $`z_q(A)=o(1)`$ uniformly through any cutoff

~~~math
                          q=o\left(\frac{H^{-1-66/100}}{\ln(1/H)}\right).
~~~

This last assertion assumes a small lattice excess on the lift. The ordinary support bound (15) alone does not give it, and the full-word positive rate remains open.
