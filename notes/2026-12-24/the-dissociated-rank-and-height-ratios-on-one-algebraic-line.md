# The dissociated rank and height ratios on one algebraic line

## The bound at every multiplier

Let $p>2^{n-1}$ be an odd prime and let $x$ have order at least $n$ modulo $p$. Write $d$ for the largest number of positions in $[0,n)$ on which all binary subset sums of the powers $x^i$ are distinct. Put

~~~math
      S_v=\ln\left|\sum_{i\lt v}\{0,x^i\}\right|,\qquad S=S_n .
~~~

All lists start at zero. We prove, with absolute constants, for all large $n$,

~~~math
               \boxed{\displaystyle d\gg S/\ln\ln\ln n.}           \tag{1}
~~~

This improves the [short prefix bound (1)](../2026-12-22/a-short-prefix-at-large-thresholds-and-the-size-of-a-dissociated-set.md) when $S/n$ is small enough, for example at $S/n\le(\ln n)^{-a}$ with fixed $a>0$. The [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) still gives $S\ll d\ln(2n/d)$.

Here is a stronger structural statement. On the lattice of integer relations at $x$ among the first $w$ powers, set

~~~math
 B_v(w)=\min_M\{\ln\det M+v(w-\mathop{\mathrm{rank}}M)\},
            \qquad u=\ln\sqrt2,\qquad B(w)=B_u(w).
~~~

Use sublattices $M$, their covolumes in their spans, and greatest rank in ties. Let $`G_w`$ be the primitive polynomial gcd of the rows of the optimizer at $u$, with positive leading coefficient, whenever it is nonzero. Group the nontorsion irreducible factors by algebraic line. Two factors are on the same line if some nonzero integer powers of two of their roots agree up to a root of unity. This is transitive by conjugating to align the intermediate root.

Take $R$ to be the largest number of distinct positive absolute logarithmic Weil heights on a **single line** in a single $`G_w`$, for $`C_0d\le w\le n`$, with $`C_0`$ sufficiently large and absolute. Use $R=0$ if there are no such heights. Then

~~~math
                \boxed{\displaystyle
                  S\ll d\big(1+\ln\ln(3+R)\big).}                    \tag{2}
~~~

In fact it suffices to count the heights in the earliest such prefix, since the [two shift inclusions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) give $`G_{w+1}\mid G_w`$.

If $S/d$ is sufficiently large we will find a prefix with $w/d\ge\exp(cS/d)$ and a subset of heights on one line with many prime ratios. With

~~~math
       s=B(w)/w,\quad L=\ln(1/s),\quad N=\lceil s^{-1/2}L\rceil,
                       \quad Q=C_1 N\ln N ,
~~~

every member of the subset has at least $cN^{3/2}/(\ln L)^2$ other members in it whose ratio to that member is $q/q'$ for primes $q,q'$ in $[Q,2Q]$. The subset has at least $\exp(c\sqrt N L/(\ln L)^2)$ members. These conditions are necessary. We have not ruled out such a configuration or established a uniform linear lower bound on $d$.

## One budget for all changes of width

The [lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`S_w\le2B(w)\le96S_w`$. Hence for $w\ge d$,

~~~math
              B(w)\le48d\ln(\mathrm e w/d).                          \tag{3}
~~~

We need to compare several widths without losing $O(d)$ at each comparison. Use the [dual sampling weights (2)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#a-weight-budget-from-sampling-a-dual-family) at the original length $n$, with sites numbered from one. We have nonnegative $`a_j`$ of sum at most $8192d$. For $i>8192d$ let $`E_i`$ be perpendicular to the optimizer at $u/2$ in width $i$. For $`y\in E_i`$,

~~~math
                           y_i^2\le\sum_{j\lt i}a_j y_j^2 .
~~~

For $`2\cdot8192d<w<W\le n`$ set $b=\lfloor w/2\rfloor$, $\Delta=8192d/b$ and $`c_j=b^{-1}\sum_{l=0}^{b-1}a_{j-l}`$ with zero padding. For $i>w$ the same inequality holds with $`c_j`$ by deleting the first $l$ sites and averaging, as the restriction lies in $`E_{i-l}`$ by shift inclusion. Also $`c_j\le\Delta`$. For any $`0<m\le1`$ this gives

~~~math
       B(W)\le B_{u+\frac12\ln(1/m)}(w)
                   +\frac{\Delta Wm}{2}
                   +\frac12\sum_{w/2\lt j\le W}a_j .                   \tag{4}
~~~

Indeed repeat the [scaled extension argument (6)–(8)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#extending-by-one-relation-at-a-time) with $`p_j=1`$ for $j\le w$ and $`p_j=m+c_j/\Delta`$ otherwise. With scaling $`\sqrt{m/p_j}`$, the cost at $u$ corrected by adding $`\frac12\sum_{j\le i}\ln(p_j/m)`$ starts at $`B_{u+\frac12\ln(1/m)}(w)`$ and ends at least at $B(W)$. At a new site $i$ the squared length added is at most $`m/p_i+m\Delta`$ by $`c_j\le\Delta p_j`$ and the averaged inequality. Thus each corrected increment is at most $`\frac12\ln(1+\Delta p_i)\le(\Delta m+c_i)/2`$. Summing the $`c_i`$ uses only the displayed range of $`a_j`$.

## A prefix where the price can be raised

For large enough $w/d$ the optimizer at $u$ is nonzero by (3). Its codimension is nonincreasing with width and at most $B(w)/u$. Whenever it is unchanged from $w$ to $w+1$, the [consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) makes the optimizer at $w$ the lattice of fitting multiples of $`G=G_w`$. Indeed $`B(w)<\ln p`$ by (3). Take such a width and write $X=B(w)$, with $s,L,N,Q$ as above.

Factor $G=FC$ into its nontorsion and cyclotomic parts, with multiplicities. The [prefix lift (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) applies since $p>2^{w-1}$ and the order is at least $w$. Thus $G$ is monic with unit end coefficients and $F(x)=0\bmod p$. Write $D=\deg G$, $f=\deg F$, $H=\ln M(G)=\ln M(F)$ in Mahler measure notation, and $`E_P(j)`$ for the log volume of the first $j$ shifts of a polynomial $P$ less $j\ln M(P)$. Then

~~~math
 \begin{gathered}
       X=(w-D)H+E_G(w-D)+uD,\qquad
       DL+E_G(w)\ll X,\quad H\ll s,\qquad
       f\ll Xs^{1/3}/L .                                             \tag{5}
 \end{gathered}
~~~

The last bound is the [total degree estimate (1)](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part).

Select $N$ distinct primes in $[Q,2Q]$ with $`C_1`$ sufficiently large. Call this width good if for each line and every subset $A$ of its positive heights,

~~~math
          |\{qh:h\in A,\ q\text{ selected}\}|\ge K|A|,
                   \qquad K=\lceil\sqrt N(\ln L)^2\rceil .           \tag{6}
~~~

We claim that at a good width, for every $u\le v\le 5L$,

~~~math
                 B_v(w)\le X\big(1+O((\ln L)^{-2})\big).              \tag{7}
~~~

Here are the details of the required precision in removing $C$. If $C=1$ the trial given by $F$ already suffices. Otherwise use the [cyclotomic separation proof (9)–(15)](separating-the-cyclotomic-part-with-an-individual-correction-at-each-prime.md#fitting-the-primes-at-a-shorter-width) with its $g=w$ and with $J=N/K$. Its use of the height count is to assign $K$ primes per height with disjoint outputs. By Hall's theorem (6) does so on each line independently. Assign each irreducible factor all the primes of its height on that line. The resulting subpolynomials are integral, with each factor used $K$ times. The [sorted outputs (1)](../2026-12-23/sorting-the-powered-layers-through-all-cyclotomic-orders.md#one-polynomial-for-a-prime) consist only of powers twisted by roots of unity. Thus outputs assigned on different lines cannot coincide, giving exactly the coprimality needed there.

Let $Z$ be the variational maximum for $F$ at $\lfloor w/2\rfloor$ and $`Y=E_C(w)`$. Since $J/\sqrt N\le(\ln L)^{-2}$, the bound (15) there gives mixed term bounded below by $-O((X+Z+Y)/(\ln L)^2)$. More explicitly, the terms with $J/\sqrt N$ or $J/\sqrt Q$ obey this bound directly. For the auxiliary width $w'=\lceil X\sqrt N/L^2\rceil$, the coefficients $XJ/(w'L^2)$ and $JQw'/(wL)$ are $O(J/\sqrt N)$, using $sN^2\asymp L^2$ and $X\to\infty$ by (5). The coefficient $Jw'/(Q\lceil X/L\rceil L)$ is even smaller. The remaining terms are $O((X+Z+Y)/L)$ by (5).

Keeping the actual maximum for $G$ in the [sum of the two tests after (15)](separating-the-cyclotomic-part-with-an-individual-correction-at-each-prime.md#summing-the-estimates) gives for an absolute $`c_2>0`$

~~~math
             Z+c_2Y\le E_G(w)+D/2+O((X+Z+Y)/(\ln L)^2).
~~~

First absorb to get $Z+Y\ll X$, then reinsert. By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) the increase from $Z$ to $`E_F(w)`$ is at most $O(X/L)$ since $\ln(w/f)\gg L$. Also $`E_G(w)\le E_G(w-D)+O(X/L)`$ by the same bound. Consequently

~~~math
          E_F(w)\le E_G(w-D)+O(X/(\ln L)^2).
~~~

Testing the fitting multiples of $F$ in $`B_v(w)`$ gives (7) since $DH+vf\ll X/L$ by (5).

## Summing over prefixes

Take $`A_0`$ a sufficiently large absolute constant and $`A\ge A_0`$. For every integer $i\ge0$ with $2d\exp(2^i A)\le n$, select one width

~~~math
                d\exp(2^i A)\le w_i<2d\exp(2^i A)
~~~

where the codimension is unchanged at the next site. Such a width exists by (3) and monotonicity of the codimensions, since the codimension at the first integer in the interval is less than half its length. If no index is available, the Sauer bound gives $S\ll d A$.

Suppose every selected width is good. In (4) take $`w=w_i`$, $W$ the next selected width or finally $n$, and $m=w/(W(i+1)^2)$. By (3), $`L_i=\ln(w_i/B(w_i))\ge 2^i A/2`$. Since $W\le2d\exp(2^{i+1}A)$ the price $u+\frac12\ln(1/m)$ is at most $`5L_i`$. Thus (7) gives

~~~math
       B(W)\le (1+O((\ln L_i)^{-2}))B(w_i)
                 +O(d/(i+1)^2)+\tfrac12\sum_{w_i/2\lt j\le W}a_j .
~~~

Successive selected widths at least double. Each weight enters at most twice, so the additive errors sum to $O(d)$. The product of the multiplicative factors is bounded by an absolute constant since $`\sum_{i\ge0}(\ln L_i)^{-2}\ll1`$. We conclude

~~~math
                          S\le 2B(n)\ll B(w_0)+d\ll d A .            \tag{8}
~~~

## A line with many prime ratios

If $S/d$ is large, choose $`A=c_3S/d`$ with $`c_3`$ sufficiently small in (8). Then some selected width fails (6). Work on its failing line, with a nonempty set $A'$ of heights for which the number of outputs is below $`K|A'|`$. By Cauchy–Schwarz the number of ordered coincidences $qh=q'h'$ among those outputs is at least $`N^2|A'|/K`$. Of these exactly $`N|A'|`$ have $h=h'$. Each pair of distinct heights admits at most one ordered pair of primes by unique factorization. Joining the corresponding heights gives a graph of average degree $\gg N^2/K$. Deleting vertices of degree below half the original average until none remain leaves a nonempty induced subgraph of the claimed minimum degree.

For its vertex set of size $r$, the [prime intersection bound (4)](../2026-12-23/expansion-of-height-sets-by-distinct-primes.md#counting-intersections-of-unit-translates) gives average degree at most

~~~math
                     \frac{18N\ln r}{\ln(2+N/\ln(2r))}.
~~~

Indeed one can restrict to a connected component, where heights differ by rational products of the selected primes, or apply the bound componentwise. Thus $\ln r\gg\sqrt N L/(\ln L)^2$, using $\ln N\asymp L$ if $\ln r\le N^{3/4}$ and the trivial comparison otherwise. Since $L\ge A/2$, this proves (2). Finally by the [cubic degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and bounded-degree finiteness, every nontorsion irreducible factor has log measure $\gg (\ln\ln n/\ln n)^3$. The total log measure at each such prefix is bounded by (5) and the prefix lift. Hence $R\ll(\ln n)^3$, proving (1).
