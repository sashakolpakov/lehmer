# From additive returns to few conjugates or overlap

## Two alternatives for ordinary sums

Let $\beta$ be a nontorsion algebraic unit of degree $d$, with sufficiently small positive $H=\ln M(\beta)$. Put

~~~math
                T=\ln(e/H),\qquad J=\ln(eT).
~~~

Use **either** row below. There are absolute positive constants $\kappa,c,C$.

~~~math
 \begin{array}{c|c|c}
     \nu & K & D\\ \hline
      2 & J^2 & dH T^{9/2}
      \\ 3 & J   & dH^{\kappa}
 \end{array}
~~~

For every $m$ distinct nonnegative exponents, sample two lists of $h$ of them independently and uniformly with replacement. Condition on equality of the sums of the corresponding powers of $\beta$. Let $L$ count distinct exponents occurring in both lists.

**Theorem.** In each row at least one of the following holds.

* For all such lists, $1\le h\le m$, $0<\rho\le1$ and $y=h/(mH^2)$,

~~~math
      \boxed{\displaystyle
         \Pr(L\le(1-\rho)h\mid\text{equal sums})
               \le [C\max(y^{1/3},yK^2)^\rho]^h.}                    \tag{1}
~~~

* On each of the contracting and expanding sides, at most $CD$ conjugates carry at least $H/2$ of the sum of the absolute log moduli. In particular, for the number $Y_N$ of distinct ordinary binary sums on the first $N$ positions,

~~~math
          \boxed{\displaystyle
             \ln(Y_{N+1}/Y_N)\gg H/D^{1/3}
                            \qquad\text{at every }N\ge1.}             \tag{2}
~~~

The first row gives disjointness probability at most $e^{-ch}$ through $h=c m H^2/J^4$ unless the second alternative holds. The second row extends this through $h=c m H^2/J^2$ at the expense of a weaker concentration conclusion. The estimates use no initial hypothesis about the angles, the radii or their multiplicities in a grid. Both alternatives still allow $H\to0$.

The proof tests a projection onto just the conjugates of small log modulus in absolute value. Crowding near **any** vector in its orbit forces a set of nearly returning times. In the second row we use addition of these times and a progression in a set of small doubling. An integral Vandermonde product then bounds the number of conjugates that can account for these returns.

## An integer bound at the grid

Write $z=\exp(-h_z+2\pi\mathrm i\theta_z)$ for a contracting conjugate and measure angles in turns. For an integer $q\ge1$ and $0<v<1/4$, let $S$ be any subset of contracting conjugates satisfying

~~~math
       \|q\theta_z\|\le v,\qquad
       q h_z\le v,\qquad \sum_{z\in S}h_z\ge a_0 H ,
~~~

where $`\|\cdot\|`$ is distance to the nearest integer and $0<a_0\le1$. If $v/a_0$ is sufficiently small, then

~~~math
        \boxed{\displaystyle
            |S|\ll d\,\frac{v}{a_0}\ln(ea_0/v).}                    \tag{3}
~~~

Indeed $|S|\ge a_0 qH/v$. Use the nonzero algebraic integer

~~~math
             \prod_{0\le i\lt j\lt l}(\beta^{qj}-\beta^{qi}),
                      \qquad l=\lfloor c_0 a_0/v\rfloor
~~~

with a sufficiently small absolute $c_0>0$ and $l\ge2$. On $S$ each factor has modulus at most $(1+2\pi)lv\le1/2$ by telescoping. Elsewhere Hadamard on the Vandermonde with nodes $1,z^q,\ldots,z^{q(l-1)}$ bounds the determinant by $l^{l/2}\max(1,|z|)^{q l^3}$. Taking absolute norms gives

~~~math
            (\ln2)\binom l2 |S|
                     \le \tfrac12 d l\ln l+q l^3 H .
~~~

The last term is at most $c_0 |S|l^2$. Absorb it to obtain (3).

## A projection onto selected conjugates

Take a conjugation-invariant set $Z$ of contracting roots with $H_0=\sum_{z\in Z}h_z\ge H/2$. Let $\Pi$ be orthogonal projection onto the real span of the real and imaginary parts of $(z^j)_{j\ge0}$ for $z\in Z$, and set

~~~math
    a=1-e^{-2H_0},\qquad u_i=\Pi e_i/\sqrt a,\qquad
            b=c_1/T,\qquad B=\ln(e/b),\qquad
            w(R)=1+\frac{\min(1,b/R^2)}{4bB}.
~~~

Use the continuous extension at zero. The absolute $c_1>0$ will be sufficiently small. In the [weighted projection construction (3)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#a-metric-that-allocates-more-weight-to-late-sites) use $\sigma=1$. This gives a matrix $G\succeq I$ and $v_i=G^{-1/2}u_i$ satisfying

~~~math
 \|v_0\|^2\in[3/4,1],\qquad v_{i+1}=A v_i,\quad\|A\|\le1,\qquad
                   a\sum_{i\ge0}w(\|v_i\|)v_i v_i^*=I .              \tag{4}
~~~

Here and below vector norms are Euclidean. To check the use of a subset, the product of the moduli of the selected roots is $e^{-H_0}$. The determinant and projection calculations in that construction use exactly this product for the restricted shift. The map sending $\beta^j$ to $v_j$ is well defined and additive on $\mathbb Z[\beta]$ since evaluation at each selected root kills the minimal polynomial.

For $`R=\|Y\|`$, let $N(Y,s)$ count $i\ge0$ with $`\|v_i-Y\|\le sR`$. Consider the test

~~~math
        a R^2 w(R)(N(Y,s)-1)_+\le C_0 s^\nu
      \quad\left(\sqrt b\lt R\le2,\quad \sqrt b/R\le s\le1/8\right),    \tag{5}
~~~

with a sufficiently large absolute $C_0$. We first prove that violation of (5) forces a subset $S\subseteq Z$ of mass at least $c b H$ with

~~~math
           |S|\ll
            \begin{cases}
                d H T^{7/2} & \nu=2,
                \\ d H^{2\kappa} & \nu=3 .
            \end{cases}                                             \tag{6}
~~~

## Adding the return times

Suppose (5) fails and let $E$ be the set of visiting indices, $n=|E|$. By (4), $N(Y,s)\ll1/(H R^2w(R))$, by testing on $Y/R$ and comparing the weights at comparable radii. Increasing $C_0$ as needed, we can assume $s$ smaller than any prescribed absolute constant. Put

~~~math
        W=(H R^2w(R))^{-1},\qquad r=\lfloor1/(100s)\rfloor,
                  \qquad U=(E-E)\cap\mathbb Z_{\ge0}.
~~~

Then $n\gg C_0s^\nu W$ and $n\ge H^{-1/2}$ for all sufficiently small $H$, since $R^2w(R)\ll1$ and $s\ge\sqrt b/2$. For each $j\in U$ we have $`\|A^jY-Y\|\le2sR`$ by applying the contraction to the earlier visit. Hence $`\|A^jY-Y\|\le2ksR`$ for all $j\in kU$. Fix $i_0\in E$. Then $`\|v_{i_0+j}-Y\|\le R/4`$ on $5rU$. This proves

~~~math
                              |5rU|\ll W                              \tag{7}
~~~

by (4). The same argument shows $`\|A^jY-Y\|\le4ksR`$ for each nonnegative $j\in kU-kU$, by comparing the two sums.

We claim there are integers $q,L_0\ge1$ with

~~~math
        \left\|\frac1{L_0}\sum_{j=0}^{L_0-1}u_{qj}\right\|\ge R/2,
       \qquad L_0\gg
       \begin{cases}
             sW & \nu=2,
             \\ H^{-\eta} & \nu=3
       \end{cases}                                                   \tag{8}
~~~

for an absolute $0<\eta<1$. It suffices to find an interval of $L_0$ consecutive integers $j\ge0$ with $`\|v_{i_0+qj}-Y\|\le R/2`$. Moving the average back to start at zero can only increase its norm by contraction, and the change from $v$ to $u$ can only increase it again.

For $\nu=2$ divide $E-\min E$ by the gcd $q$ of its differences, giving a set $P$ of maximum $m_0\ge n-1$. Put $U_0=U/q$ and $V=P-P\bmod m_0$. Use the [cyclic covering argument](overlap-or-a-grid-at-the-scale-of-the-total-contraction.md#from-a-crowded-ball-to-a-progression-of-returns). In detail, $V$ generates the group, contains zero and has at least $n-1$ elements. Each element of $V$ has a representative in $2U_0$ since $p-p'$ is represented by $p+(m_0-p')$. Adding $0,m_0,\ldots,rm_0$ to representatives of $rV$ gives disjoint lists inside $3rU_0$. Thus $|rV|\ll W/r$ by (7). If $kV$ with $k=\lfloor r/2\rfloor$ fails to fill the group, take a shortest path to distance greater than $k$ and center disjoint translates of $V$ at every third vertex through distance $k-1$. This gives $|rV|\gg rn\gg C_0 r s^2 W$, a contradiction for large $C_0$. Using the representatives in $2kU_0$, every integer from $2km_0$ to $(2k+r)m_0-1$ lies in $5rU_0$ by adding copies of $m_0$. This gives $L_0=rm_0\gg sW$.

For $\nu=3$ there is a power of two $k\le r$ with $|2kU|\le16|kU|$. Otherwise iterating would give $|5rU|\gg r^4|U|\gg C_0 r^4s^3 W$, contradicting (7). By [Green and Ruzsa, Section 5, (5.1) and the paragraph below it](https://arxiv.org/pdf/math/0505198#page=10), $2kU-2kU$ contains a proper generalized arithmetic progression of bounded rank and size $\gg |kU|$, since an integer group has no nontrivial finite subgroup. One side has length $L_0\gg n^{1/D_0}$ with an absolute $D_0\ge1$ bounding the rank. Taking differences on that side, $qj\in4kU-4kU$ for $0\le j<L_0$ with some $q>0$. Therefore $`\|A^{qj}Y-Y\|\le16ksR`$. This proves (8) with $\eta=1/(2D_0)$.

## Transferring the average to roots

Write $\mathcal B$ for the Blaschke product of $Z$ normalized by $\mathcal B(0)=e^{-H_0}$. Put $f(X)=L_0^{-1}\sum_{j=0}^{L_0-1}X^{qj}$. The projection kills $f\mathcal B$ by evaluation at the roots. On the circle of turns with normalized measure, (8) implies

~~~math
          H R^2\ll\|\Pi f\|^2\le\int |f|^2|1-\mathcal B|^2,
                 \qquad \int|1-\mathcal B|^2\le2H .
~~~

The geometric sum bound therefore gives

~~~math
           \int_{\|qx\|\le w}|1-\mathcal B|^2\gg H R^2,\qquad
              w=C_2/(L_0R),\qquad v=C_3 w/R^2                       \tag{9}
~~~

with sufficiently large absolute $C_2,C_3$. In the first row

~~~math
       w\ll H R w(R)/s\ll H/\sqrt b,\qquad v\ll H/b^{3/2}
~~~

by $s\ge\sqrt b/R$ and $R^2w(R)\ll1$. Here $w(R)$ is the weight in (4), while $w$ alone denotes the arc parameter. In the second row $v\ll H^\eta/b^{3/2}$. In particular $v<1/4$ and $v/R^2$ is small in both rows.

Around each point $j/q$ consider arcs of radii $w/q$ and $v/q$. Remove cells carrying more than $v/q$ of the log mass of $Z$ on the larger arc. There are at most $qH/v$ of them, costing at most $8Hw/v$ in (9). Let $S$ be the roots in $Z$ on the retained larger arcs. The [boundary derivative calculation](overlap-or-a-grid-at-the-scale-of-the-total-contraction.md#the-angular-scale) gives, for $F=Z\setminus S$,

~~~math
       \int_{I}|1-\mathcal B_F|^2\ll Hw/v
~~~

on the retained smaller arcs $I$. Indeed on the retained arcs of radius $v/(2q)$ the integral of the absolute derivative of $|1-\mathcal B_F|^2$ is $O(qH/v)$, since every root of $F$ has angular distance at least $v/(2q)$ there. On each such arc bound the function by its mean plus the integral of its absolute derivative and integrate over the smaller arc. Use the normalization at zero for all subproducts.

Since $Hw/v=HR^2/C_3$, taking $C_3$ large gives $\int |1-\mathcal B_S|^2\gg HR^2$. Thus $\sum_{z\in S}h_z\gg HR^2$. The angles and the individual masses satisfy the hypotheses of (3) by the retained cells. Also $`1/L_0=\|f\|^2\ge\|\Pi f\|^2\gg HR^2`$, so $v\gg H/R\gg H$. Thus the logarithm in (3) is $O(T)$. Taking $a_0=c_2R^2$ there shows $|S|\ll d v T/b$. This proves (6), with for instance $\kappa=\eta/4$, since fixed powers of $T$ are absorbed by $H^{-\eta/2}$ for sufficiently small $H$.

## Choosing the roots and obtaining the count

If contracting roots with $h_z\ge c_3 H/D$ carry at least $H/2$, they already give the concentration conclusion on this side. Otherwise take $Z$ to be all contracting roots with $h_z<c_3 H/D$, for a sufficiently small absolute $c_3$. They have total mass at least $H/2$. In the first row (6) would give total mass on $S$ at most $O(c_3 H/T)$, contradicting the lower bound $c b H$ for small $c_3$. In the second row it would give $O(c_3 H^{1+\kappa})$, also impossible. Thus (5) holds for this choice.

We give the parameter details for using (5). With Haar probability on the character torus of $\mathbb Z[\beta]$, let $y_\xi$ be the angle at $\xi$ in radians. For a finite set $I$ of positive exponents use density proportional to $\exp(t\sum_{i\in I}\cos y_{\beta^i})$ and let $Q(\xi)$ be the mean of $\cos y_\xi$. Let $\mathcal P(t)$ be the limiting log normalizer per site for consecutive intervals and set

~~~math
             t=\lambda H,\qquad p(\lambda)=\mathcal P(t)/H,
                   \qquad M=p'_+(\lambda).
~~~

We use [the weighted estimate (6)–(7)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#bounding-every-regular-mean-simultaneously) with (5) at this one scale. It gives

~~~math
            Q(1)\ll b(M+H\gamma),\qquad
          \gamma=(4bB)^{-1},\qquad 0<\lambda\le c_4/K .             \tag{10}
~~~

Here the estimate uses the same tilt on all powers even though the projection uses only $Z$. In its proof all nonzero labels are regular and their means are at most $M$ by the orbit argument, independently of the projection. The second derivative inequality uses only additivity, and its coefficient $t/a$ is $O(\lambda)$ since $H_0\ge H/2$. All remaining frame and ball bounds are (4) and (5). The activity cutoff in that estimate is a small constant times $\gamma b/B$ when $\nu=2$ and $\gamma b$ when $\nu=3$. These are comparable to $1/K$. At the initial label $`\|v_0\|^2\ge3/4`$, giving the factor $O(b)$ in (10).

The [boundary estimate](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) yields $p\le\lambda\sup_I Q(1)+H\lambda^2/2$. Hence for an absolute $C_4$,

~~~math
          p(\lambda)\le C_4 b\lambda p'_+(\lambda)+C_4 H\lambda .
~~~

Take $u=c_4/K$ and subtract $C_4 Hu$ on $[u/2,u]$. Multiplying the difference by $\lambda^{-1/(C_4 b)}$ gives a nondecreasing function by the differential inequality and local absolute continuity. Since $p(u)\le u$,

~~~math
       p(u/2)\le C_4 H u+u\,2^{-1/(C_4 b)}\ll Hu
~~~

by choosing $c_1$ small enough. Here $C_4$ depends on the fixed $C_0$ but is independent of $c_1$. Convexity gives $M\ll H$ through $u/4$. At label one the second derivative inequality also gives $Q(1)\ll\lambda M$ by (4), since positive exponents have no zero neighbors at that label. Thus $p(\lambda)\ll H\lambda^2$ through $u/4$, and $M\ll H\lambda$, $Q(1)\ll H\lambda^2$ through $u/8$.

The [site insertion and marked product argument](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#from-pressure-to-individual-counts) now gives (1). Specifically the log normalizer on arbitrary $m$ sites is at most $m(t^2/4+Ct^3/H)$ for $0<t\le cH/K$. Inserting a mark $z$ on each shared exponent bounds the conditional moment $\mathbb E z^L$ by $(Cz)^h$ for $z=C'\max(y^{1/3},yK^2)\le1$ with $C'$ sufficiently large. Markov's inequality gives (1), with the other values of $z$ trivial after increasing the constant.

Reflect the exponents about their maximum to use the inverse unit, preserving all list equalities and overlaps. Thus failure of (1) forces the concentration conclusion on **both** sides. The [quadratic drift estimate (1)](one-more-binary-position-from-a-quadratic-drift-in-contracting-coordinates.md#growth-at-every-width) then gives (2).

Both bounds hold at any prime reduction on the widths where the corresponding equalities lift. For instance at the [two-list test](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime) on an $n$-bit prime with $M_j\ge2^{-m/2}$ in its notation, the [norm bound for digits through the exponential cap](a-thin-shell-estimate-for-the-volume-gained-by-one-power.md#from-volume-to-finite-digit-counts) includes all binary words and all lists of length at most $n$ on the first $n$ powers. When the proof of (1) uses the selected roots and (10), the [transfer via signed counts](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#transfer-to-prime-cycles-without-lifting-individual-returns) also works on the inputs of that transfer because it requires only the log normalizer bound above.

## At the length in the integer test

Here is a consequence at the exact length in the [integer comparison for disjointness](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts). At an $n$-bit prime, retain the inputs in [the large-time test (1)](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-return-ratio-and-its-correction), using the notation $m,A_i,q$ there. Take

~~~math
             u_i=m i^2 A_{i-1}/A_i,\qquad h_*=\lceil u_q\rceil .
~~~

Along any such sequence with $q/m\to0$, write $P_j$ for the conditional probability of disjointness at length $j$ on the first $m$ sites. For either row of the table, either the concentration conclusion holds with its binary estimate (2), or

~~~math
               \boxed{\displaystyle
                 -\ln P_{h_*}\gg h_*/K^2 .}                          \tag{11}
~~~

To check the scales, the [dissociated dimension bound (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset) and the [shattering bound](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments) give log binary count $O(q\ln(em/q))=o(m)$ on these sites. The equalities lift at the retained input. Thus $H\to0$ at the recovered unit by the [triangular Gaussian lower bound](../2026-12-19/a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff). Its degree is $d\ll\sqrt m$, so $H\gg1/\ln^3(2m)$ by the [degree estimate](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence). Consequently $q\sim mH/2$ and $`h_*\sim q^2/m`$ by the [smooth rate and crossing limits](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#why-the-size-of-the-correction-matters).

If (1) holds, take $l=\lfloor c mH^2/K^2\rfloor$ with $c>0$ small enough that $\Pr(L\le l/2)\le e^{-l}$ at length $l$. Then $u_l\gg l$ since the expected number of matched pairs of slots is exactly $u_l$ by deletion, and is at least the expected number of shared indices. The [smooth variation calculation (5)](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#smooth-variation-on-both-intervals) gives $u_i\ge(1-o(1))u_l$ for $`l\le i\le2h_*`$. It applies here by exact transfer and $d\ln(4m)=o(l)$, since the error in the log ratio is $O(\sqrt{d\ln(4m)/l})$ and the main term is nondecreasing.

Insert $j=\lfloor c' l\rfloor$ pairs at distinct unused sites of a disjoint returning multiplicity table at $`h_*`$, with $c'>0$ small. The inserted pairs are recoverable and carry factorial weight one. With $a_i=A_i/(i!)^2$ this gives

~~~math
         P_{h_*}^{-1}\ge \binom{m-2h_*}j\frac{a_{h_*}}{a_{h_*+j}}
                =\binom{m-2h_*}j\prod_{i=h_*+1}^{h_*+j}\frac{u_i}m
                \ge 2^j,
~~~

proving (11). The required lower bound in the integer comparison is $`h_*-h_*^2/m+O(h_*^3/m^2)`$. In particular the second row still loses a factor of order $J^2$ on the side where (11) applies.
