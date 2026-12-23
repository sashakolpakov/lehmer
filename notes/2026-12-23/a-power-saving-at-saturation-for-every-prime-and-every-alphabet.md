# A power saving at saturation for every prime and every alphabet

## Counts at one multiplier

Let $p$ be prime, $x\ne0$ modulo $p$, $P=\ln p$, $`N=\lceil\log_2 p\rceil`$, and

~~~math
 A_m=\sum_{i=0}^{m-1}\{0,x^i\},\qquad
 S(j)=\ln|j A_m|,\qquad S=S(1),\qquad s=S/m,\qquad L=\ln(1/s).
~~~

All repeated sums use the same positions. For the integer relation lattice $`\Lambda_m`$ of the list of powers, put

~~~math
 B_m(t)=\min_{R\subseteq\Lambda_m}\{\ln\det R+t(m-\mathrm{rank}\,R)\}.
~~~

Use Euclidean covolume in the span. The full lattice costs $P$. Let $`h_d`$ be the least positive log Mahler measure of a unit through degree $d$.

**Theorem.** For all sufficiently small $s$, with no order condition, simultaneously for all integers $j\ge1$,

~~~math
 \boxed{\displaystyle
       S(j)\ge B_m(\ln j+L/2-C)-C s^{1/20}S .}                       \tag{1}
~~~

With order at least $3N$ or at least $m$ one has, for absolute $c,C>0$,

~~~math
 \boxed{\displaystyle
   S(j)\ge\min\left\{P-C s^{1/20}S,\quad
       \min_{2\le d\le N}
       \big(m h_d+d\ln j+c d s^{-1/3}L\big)\right\}.               \tag{2}
~~~

The second alternative holds with the degree and log measure of a unit reducing to the specified $x$. For example, at $m=qN$ and large $q$, one may replace $s$ on the right by $(\ln2)/q$. Compared with the [long-width lower bound (2)](the-minimum-at-every-long-width-from-one-binary-count.md#a-lower-bound-with-the-full-coefficient-of-the-measure), the error at the first entry decreases from a reciprocal logarithm with iterated logarithms to a power. The other entry retains the full linear term even arbitrarily close to that cutoff.

## Passing the half logarithm to a quotient

Fix a monic integer polynomial $F$ of positive degree with constant term $\pm1$. Use $`S_F`$ for the log number of binary remainders in $m$ places, $`v=S_F/m`$, $`H_F=\ln M(F)`$. Let $\Lambda$ be any integer lattice containing the lattice of fitting multiples of $F$. Use $`S_\Lambda(j)`$ for log support modulo $\Lambda$ with digits through $j$, and $`B_\Lambda`$ for the same lattice minimum inside $\Lambda$. For small $v$,

~~~math
 B_\Lambda(\ln j+\tfrac12\ln(1/v)-C_0)
       \le S_\Lambda(j)+O\big(v^{1/20}(S_F-mH_F)\big).                \tag{3}
~~~

We give details of the quotient step in the [half-logarithm estimate](the-half-logarithm-with-constant-loss-for-every-dimension.md#using-only-prefix-centers). Keep the entire initial construction at $F$, including its ordinary optimizer $M$ at $u=\ln\sqrt2$, the projection $E$ off $M$ of dimension $k$, the shortened projection body $`K_0`$, and the scale $A=v^{-1/20}$. The error parameter $Y$ there satisfies $`Y\ll S_F-mH_F`$ since the gcd of the optimizer is a multiple of $F$.

In the [integrated posterior calculation](a-projected-center-at-the-logarithmic-penalty.md#integrating-the-posterior-over-the-center) use the class of the **digit** word modulo $\Lambda$ as output. The prefix uses $j$ signs and the suffix one per site. Add their fixed multiplicities and divide by two to obtain the digits. The auxiliary projected sign word still determines the output since the integer kernel of its projection consists of multiples of $F$ and is saturated. Two sign words in one output class differ by an element of $2\Lambda$, even for a quotient with torsion.

In the notation of that calculation, with its ambient length set to $m$, replace the two projected groups by $`P_m\Lambda`$ and $E\Lambda$. The fiber group stays $`P_m M`$. Indeed $M$ is saturated in the ambient integer lattice, so $`\Lambda\cap\mathrm{span}\,M=M`$. Thus the normalizing integral has exactly the same upper bound, with the center now uniform on the image of $`jK_0`$ modulo $2E\Lambda$. This proves

~~~math
       S_\Lambda(j)\ge\ln\det M+\ln\mathrm{vol}(jK_0\bmod 2E\Lambda)
                           -k\ln2-O(Y/A).
~~~

The [section and quotient estimates (6)–(8)](the-half-logarithm-with-constant-loss-for-every-dimension.md#separating-the-two-sets-of-directions) apply to the enlarged projected group. The column norm bounds use only the unchanged projection. The last trial lifts to $\Lambda$ with kernel $M$, giving (3).

## Obtaining a recurrence even if the full lattice minimizes

If $`A_m`$ fills the field, (1) holds immediately. Otherwise set $b=\lfloor m/480\rfloor$. At price $u$ we must have $`B_b(u)<P`$. In fact equality implies that every rank-$`r`$ sublattice of $`\Lambda_b^\vee`$ has determinant at least $e^{-ur}$. For a primitive sublattice, its orthogonal kernel in $`\Lambda_b`$ has determinant $p$ times that of the sublattice by a dual basis completion. Test this kernel in the minimum. Saturating gives the general case. Each of 480 consecutive blocks has this same kernel and generates the prime cycle. The [binary block lemma](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#binary-sums-on-disjoint-blocks) would give coverage since $480e^{-2u}=240$.

Take greatest rank in ties. On widths through $b$ the costs at $u$ are at most $48S$ by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Hence on $[b/2,b]$ the codimensions are $O(S)=o(b)$ as $s\to0$, positive and nonincreasing. At a consecutive equality at $w,w+1$ the optimizer at $w$ consists of the fitting multiples of a primitive polynomial $F$ vanishing at $x$ with nonzero endpoints, by [shift inclusion and saturation](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Its degree equals the codimension. Jensen on the orthogonalized shifts bounds $`H_F`$ by $48S/(w-\deg F)=O(s)$, so both endpoints are units and we make it monic. The same lattice is a trial at $F$ itself. Thus the binary comparison gives log support at $F$ at width $w$ at most $96S$. Concatenation gives $`S_F\ll S`$ at width $m$. Formula (3) with $`\Lambda=\Lambda_m`$ now gives (1) with an absolute constant.

## Keeping the exact slope and alphabet coefficient

Fix $j$ and put $`t=\ln j+L/2-C_1`$, with $`C_1`$ a sufficiently large absolute constant. We may take $s$ so small that $t\ge u$. If $`B_m(t)=P`$ use (1), choosing $`C_1`$ at least as large as the constant inside its argument. Otherwise take the last equal pair of codimensions at $w,w+1$ through $m$ at price $t$. Indeed on $[m/2,m]$ the codimensions are positive and bounded above by those at $u$, hence by $48S/u$. Let $F$ now denote the polynomial from this pair and $D$ its degree. We have $m-w\le D$, since every subsequent step strictly decreases the positive codimension. Also $`D\le P/t<N`$ for small $s$.

The optimizer at $u$ at width $w$ lies inside the fitting multiples of $F$ by nesting. Its determinant has logarithm at most $48S$ and its rank is at least $w-48S/u$. Jensen on an integer echelon basis gives $`H_F=O(s)`$ and again the endpoints are units. The same inclusion and concatenation give $`S_F\ll S`$ with an absolute constant independent of $`C_1`$. Thus (3) applies at this $t$ by choosing $`C_1`$ large enough once.

If the order is at least $3N$ or at least $m$, each irreducible factor of $F$ vanishing at $x$ is nontorsion. Otherwise the relation holds at a root of unity of order at least the order of $x$. For $w\le3N$ or order at least $m$ apply the [cycle determinant lower bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) to the optimizer at $u$ at width $w$. Its log determinant would be at least $(w-48S/u)(\ln2)/3$, impossible. In the remaining case apply that bound to the first $3N-D$ shifts of $F$. Further shifts cannot decrease the volume. The price term $tD$ then brings the cost above $P$.

Let $`E_F(v)`$ be the log volume of the first $v$ shifts less $`vH_F`$. It is nonnegative, nondecreasing and concave from zero by Jensen and translation of the orthogonalization trial. Put

~~~math
           Z=B_m(t)-mH_F-D\ln j.
~~~

Since $w-D\ge m-2D$,

~~~math
     Z\ge E_F(w-D)+(L/2-C_1-2H_F)D
                   \gg E_F(m)+DL .
~~~

By the [recurrence volume bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width), $`S_F-mH_F\ll E_F(m)+D\ll Z`$. Consequently the error in (3) is $O(s^{1/20}Z)$ and

~~~math
              S(j)\ge mH_F+D\ln j+Z/2 .                             \tag{4}
~~~

Choose a root $\alpha$ of a marked factor, of degree $d$. To bound its degree in terms of $Z$, set $l=\min(m,\lceil Z/s\rceil)$. If $l=m$, then $`S_F\ll ms`$ and $ms\ll Z$. Otherwise the same recurrence volume bound at $l$ gives log support $O(ls+Z)=O(ls)$, since $l\ge D$, $`E_F(l)\le E_F(m)`$ and $`H_F=O(s)`$. In both cases $ls\ll Z$. The [fourth-root degree estimate with substitutions](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) at $\alpha$ gives

~~~math
                    d\ll l s^{4/3}/L\ll Z s^{1/3}/L.
~~~

Substitute in (4), using $D\ge d$ and $`H_F\ge\ln M(\alpha)\ge h_d`$. This proves (2).

## The threshold at every bit length

At order at least $3N$ take $`m=\lceil P/h_N\rceil`$. Along any sequence where $`h_N\to0`$ we get

~~~math
             |A_m|\ge p^{\,1-O(h_N^{1/20})}.
~~~

Indeed the linear entry in (2) is at least $P$, and $`s\le P/m\le h_N`$. More generally if $`0<\theta<1`$ and $`|A_m|\le p^{1-\theta}`$ with $s$ sufficiently small and $`C s^{1/20}<\theta`$, a unit of degree $d$ reducing to $x$ must satisfy

~~~math
           m\ln M(\alpha)+c d s^{-1/3}\ln(1/s)
                        \le\ln |A_m|.
~~~

This applies to a shrinking deficit $\theta$. It does not show that all residues occur at the threshold. A positive lower bound independent of $N$ for the rate at $m=N$ remains open.
