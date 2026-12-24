# Self-resultants and a common order near the cube of the degree

The [one-power estimate (13)](#an-unconditional-estimate-with-one-power-fixed) and [binary collision consequence (21)](#the-first-extra-binary-collision-in-a-finite-quotient) hold without the common-order exception in the two-power test below.

Take a monic irreducible polynomial $P$ of a nontorsion unit of degree $d$, with log measure $H\le1$, and suppose no quotient of distinct conjugates is a root of unity. Let $`z_1,\ldots,z_d`$ be the roots. Fix $`a\ge a_0`$ as in the [neighboring records estimate (4)](resultants-of-neighboring-records-in-the-first-collision-series.md#the-estimate-for-one-pair-of-polynomials). Average uniformly over coprime integers $`ad\le u,v<2ad`$. Write

~~~math
 R_{uv}=\ln|\mathop{\mathrm{Res}}(P_v,P_u)|,\qquad
 B_{uv}=\sum_{i,j}\max(v\ln|z_i|,u\ln|z_j|),
~~~

where $`P_m`$ is the monic polynomial on the $`m`$th powers of the roots. The resultants are nonzero by the distinct heights of different powers. We have $`ad^2H\le B_{uv}\le 4ad^2H`$ by summing first in either list and using the unit norm.

## A restriction at a fixed dilation scale

Put $L=\ln\ln d$ and $Y=\exp(C\ln d/L)$ for a sufficiently large absolute constant $C$. Use sufficiently large degrees throughout. Call $P$ exceptional if for **one integer**

~~~math
                  d^3/Y^{10}\le J\le Yd^3
~~~

at least $d/Y^{25}$ roots are each within $\exp(-d^2H/L^5)$ of a primitive $`J`$th root of unity.

**Theorem.** For each fixed $a$, outside this exception,

~~~math
        \boxed{\displaystyle
          \mathbb E\left|\frac{R_{uv}}{B_{uv}}-1\right|\le L^{-2}.}       \tag{1}
~~~

In particular the same common order must work for $d^{1-o(1)}$ conjugates if (1) fails. Its size is $d^{3+o(1)}$ and the distance bound is $\exp(-d^{2-o(1)})$. The roots need not be near the same point of the circle.

At the [first collision indices](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#one-alphabet-and-two-lengths) use the selected polynomial of degree $`d=r_k`$ and $`c_k=d/(k-d)`$. Give the summand zero at exceptional polynomials. Then

~~~math
 \sum_{k\ge A}\frac{c_k}{k}\,
       \mathbb E\left|\frac{R_{uv}}{B_{uv}}-1\right|
                    \ll_a (\ln\ln A)^{-1}.                            \tag{2}
~~~

The same holds on the dyadic indices with weights $`r_k/k`$. Indeed the [summation argument for neighboring records](resultants-of-neighboring-records-in-the-first-collision-series.md#summation-on-the-first-collision-indices) applies to (1). The relative mean is bounded at all degrees by (4) there with $Q=P$, including the finitely many small degrees by finiteness. These are estimates for the full ordinary integer resultants. They leave open both the exceptional case and divergence on indices whose resultants agree closely with the radial prediction.

## From a loss to a graph of very close powers

In the following argument constants may depend on $a$. We use $H=d^{-o(1)}$ from the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). Set

~~~math
                       T=d^2H/L^4.
~~~

If (1) fails, there is a bipartite graph on two copies of the roots with at least $`c_a d^2/L^2`$ edges. Every edge $(i,j)$ has a label $`(v_{ij},u_{ij})`$ in the exponent box, all labels are distinct, and

~~~math
              |z_i^{v_{ij}}/z_j^{u_{ij}}-1|\le e^{-T}.                 \tag{3}
~~~

To see this, use [the estimates (5) and (10)](resultants-of-neighboring-records-in-the-first-collision-series.md#two-different-exponent-pairs-force-a-common-denominator) with $P=Q$. Truncating normalized distances at $d^{-100}$ gives a log sum with mean absolute deviation from $`B_{uv}`$ at most $d^{1+o(1)}$. Of the losses removed by truncation, mark only the worst exponent pair for each ordered root pair. The remaining losses have mean at most $d^{3/2+o(1)}$. A marked loss of size at most $2T$ costs on average $`O_a(T)`$ since there are at most $d^2$ marks and $`\gg_a d^2`$ labels. Thus the event that some marked loss exceeds $2T$ has probability $`\gg_a L^{-2}`$, using $`R_{uv}\ge0`$ to bound the relative shortfall by one and the truncated sum to bound the excess. Choose one such mark per label. No root pair was marked twice, and a loss of this size implies (3).

The discriminant of the product of $`P_1,\ldots,P_X`$ gives a useful bound for any $1\le X\ll d$. All the nodes $`z_i^m`$ for $1\le m\le X$ are distinct by the hypotheses. The number of ordered pairs of distinct nodes with quotient within $e^{-T/3}$ of one is

~~~math
            \ll \frac{dX\ln(2d)+dX^3H}{T}.                           \tag{4}
~~~

Indeed the product has degree $dX$ and log measure $O(X^2H)$. The truncated log discriminant, truncating distances divided by the larger modulus at $(2d)^{-10}$, is at most $O(dX\ln(2d)+dX^3H)$. For clarity, write $w$ for the ratio of the smaller to the larger node in modulus. For $\gamma=(2d)^{-10}$ replace each $`\ln\max(|1-w|,\gamma)`$ by the upper bound $`\gamma+\ln|1-e^{-2\gamma}w|`$ from [inequality (7)](resultants-of-neighboring-records-in-the-first-collision-series.md#the-angular-estimate). The sum of the latter logarithms over all ordered pairs including the diagonal is nonpositive by the positive angular kernel there. Deleting the diagonal costs $O(dX\ln(2d))$. Summing the log larger modulus costs at most twice the degree times the log measure. Each counted pair loses at least $T/4$ under removal of truncation, and the actual log discriminant is nonnegative. This proves (4).

## Rectangles with an exact equality of products

Call a rectangle of four edges balanced if, writing $`r_{ij}=v_{ij}/u_{ij}`$,

~~~math
                       r_{ij}r_{kh}=r_{ih}r_{kj}.
~~~

We claim that **for every fixed $M>0$** the number of balanced rectangles is $`O_M(d^4/L^M)`$. Only distinct rows and distinct columns need to be considered. This claim also applies to any subgraph.

Suppose instead that there are at least $d^4/L^M$ such rectangles along a sequence. In this part of the proof write $K$ for positive factors at least one of size $(\ln d)^{o(1)}$, allowed to increase by fixed products and powers. We first find a subgraph of at least $d^2/K$ edges on which

~~~math
           v_{ij}=a_i b_j,\qquad u_{ij}=c_i e_j                       \tag{5}
~~~

with positive integers on the vertices.

In fact take $`P_0=L^{2M+10}`$. Discard rectangles in which two opposite labels share a prime above $`P_0`$ between any of their coordinates. By distinctness of labels there are $`O(d^4/P_0)`$ of these, summing $O(d^4/p^2)$ over such primes. We can also discard every rectangle where any coordinate has its part supported on primes at most $`P_0`$ greater than $`\exp(10(\ln P_0)^2)`$. For a uniformly sampled integer up to $2ad$, the mean of this part raised to $`s=1/\ln P_0`$ is at most

~~~math
       \prod_{p\le P_0}\left(1+\frac{p^s-1}{p-p^s}\right)
                     \ll P_0^4.
~~~

Expand the positive divisor sum and use the bound $1/m$ for divisibility by $m$. In bounding the product use $p^s\le e$, $p^s\le p/2$ for $p\ge7$ and large $`P_0`$, and the harmonic sum. Thus the discarded fraction of labels in the entire box is $`O(P_0^{-6})`$, and each costs at most $d^2$ rectangles.

For any prime above $`P_0`$ appearing in a remaining rectangle, equality of products and coprimality force it to appear in exactly two adjacent entries of the same coordinate, with the same valuation. Indeed the two opposite corners are forbidden to share it, and the two coordinates have opposite signs in the valuation of the ratio. Fix a corner $`(i_0,j_0)`$ in at least $d^2/K$ remaining rectangles. Strip small primes from all coordinates, denoting stripped values by primes on the symbols. At the opposite corner we have

~~~math
 v'_{ij}
   =\frac{v'_{i j_0}}{\gcd(v'_{i j_0},v'_{i_0 j_0})}
    \frac{v'_{i_0 j}}{\gcd(v'_{i_0 j},v'_{i_0 j_0})}
~~~

and the same for $u'$. Restrict to the most frequent two small-prime parts at this opposite corner, of which there are at most $`\exp(20(\ln P_0)^2)=K`$ choices. Absorb these constants into the row factors to obtain (5).

By keeping only rows of degree at least $d/K$ and taking the rows neighboring a popular column among them, we can keep at least $d/K$ rows of degree at least $d/K$ with $`a_i\asymp A`$ and $`c_i\asymp D`$ for some common $A,D$. Here and below retain all edges incident to the selected rows in (5). Every active column now has $`b_j\asymp d/A`$ and $`e_j\asymp d/D`$. Since the pairs of row factors are distinct in any one column and conversely, we have

~~~math
                    d/K\le AD\le Kd.                                \tag{6}
~~~

## Why the row denominators must be small

Take any subset of $m\gg K^3$ of these rows, increasing $K$ if needed. At least $m^2/K$ ordered pairs of distinct rows have at least $d/K$ common neighbors. This follows by Cauchy–Schwarz on column degrees and deleting the diagonal. For each such pair $i,k$, the gcd $g$ of $`b_j`$ over their common neighbors is at most $K$. Indeed in a fixed row their labels are distinct and there are at most $O(d^2/(ADg))$ possible pairs $`(b_j,e_j)`$ with $`g\mid b_j`$, so (6) applies.

If $l$ divides both $`c_i,c_k`$, eliminate $`z_j`$ from (3) by taking powers $`c_k/l,c_i/l`$ on the two edges. Over their common neighbors this gives

~~~math
 \left|\frac{z_i^{g a_i c_k/l}}{z_k^{g a_k c_i/l}}-1\right|
                                                          \le e^{-T/3}. \tag{7}
~~~

For the gcd step one can express $g$ as an integral combination of the $`b_j`$ with polynomially bounded total absolute coefficients. Modulo the first $`b_j`$, reach the residue of $g$ in at most that many steps in the subgroup generated by the others, and correct by a multiple of the first. This also covers the zero residue. Thus all errors in (3) are multiplied by at most a polynomial in $d$.

Suppose first that $D\le d^{1/4}$. At least $d/(KD)$ rows have the same $`c_i`$. Use (7) with $`l=c_i=c_k`$ on these rows. It gives at least $d^2/(KD^2)$ distinct pairs of nodes at $X\ll KA\ll Kd/D$, with $X$ also capped by the largest exponent needed. Applying (4) gives

~~~math
                \frac{d^2}{KD^2}\le
                     K\left(\frac{\ln(2d)}{DH}+\frac{d^2}{D^3}\right).
~~~

In this use and below, (4) is unchanged for $X\le Kd$ since the same proof works there. By $H=d^{-o(1)}$ we get $D\le K$.

To exclude $D>d^{1/4}$, put $`L_0=(\ln d)^{20}`$. For any $d^{1/4}\ll Z\ll d$ there are only

~~~math
                    O(Z\ln L_0/\ln d)                               \tag{8}
~~~

integers up to $Z$ with no divisor in $`[L_0,d^{1/20}]`$. Indeed the product of all prime factors below $`L_0`$ with multiplicity must be less than $`L_0`$, by stopping at the first crossing. All remaining prime factors exceed $d^{1/20}$. There are $O(W/\ln d)$ products of such primes up to $W$ for $`Z/L_0\le W\le Z`$. To see this, there are at most $21$ factors, the last prime has at most $O(W/(b\ln d))$ choices given the product $b$ of the earlier ones by the elementary prime upper bound, and the reciprocal sum of primes from $d^{1/20}$ to $O(d)$ is bounded by partial summation. Include the empty product and sum over the initial factor below $`L_0`$.

Each value of $`c_i`$ occurs in at most $KA\le Kd/D$ rows, by counting the possible $`a_i`$ and using degree at least $d/K$ and distinct labels in a column. Thus by (8) at least $d/K$ rows have a divisor of $`c_i`$ in the indicated interval. The harmonic sum gives some $l$ there dividing $`c_i`$ on at least $d/(l(\ln d)^2)$ rows. Use (7) for these rows. By (6) its powers are at most $Kd/l$, so (4) yields

~~~math
        \frac{d^2}{K l^2(\ln d)^4}\le
                   K\left(\frac{\ln(2d)}{lH}+\frac{d^2}{l^3}\right).
~~~

This contradicts $`L_0\le l\le d^{1/20}`$. We have now proved $D\le K$ in all cases.

## Ruling out the resulting common value

In the popular column, fix a common value of $`c_i`$ on at least $d/K$ rows. Thus there are distinct integers $`v_i\in[ad,2ad)`$ such that the $`z_i^{v_i}`$ are all within relative error $e^{-T}$ of a single value by (3).

For $`L_0\le B\le d^{1/20}`$ write $`m_l`$ for the number of these integers divisible by $l$, $`B\le l<2B`$. For each $l$ the $`z_i^{v_i/l}`$ lie near the $l$ branches of the $`l`$th root of the common value. Two in the same branch have quotient within $e^{-T/3}$ of one, by taking the local logarithm of the relative error. This gives at least $`m_l^2/l-m_l`$ ordered distinct pairs. Different $l$ give disjoint node pairs because the row and $`v_i/l`$ determine $l$. Use **one** discriminant (4) at $X=\lceil2ad/B\rceil$ for the entire interval. With $`S=\sum_{B\le l<2B}m_l`$, Cauchy–Schwarz gives

~~~math
            S^2/B^2\ll S+K d^2/B^3,
              \qquad S\ll B^2+K d/\sqrt B.
~~~

Sum over doubling intervals from $`L_0`$ to $d^{1/20}$. At most $`O(d^{1/10}+Kd/\sqrt{L_0})`$ integers in the cluster have any such divisor. Together with (8) this contradicts the size $d/K$. This finishes the proof of the balanced rectangle claim.

## Orders on paths of length two

Delete all edges not in an unbalanced rectangle. Only $`O_M(d^2/L^M)`$ edges are lost for every fixed $M$. Indeed a graph of density $\rho$ has at least $\rho^4d^4-O(d^3)$ rectangles by Cauchy–Schwarz twice, and all rectangles on the deleted edges would be balanced.

For each remaining vertex there is now a root of unity $`\xi_i`$ of order $`J_i\ll d^4`$ within $e^{-T/2}$ of $`z_i`$. To see this, eliminate the other three vertices around an unbalanced rectangle using (3). The result gives $`z_i^b`$ within $d^{O(1)}e^{-T}$ of one for a nonzero signed difference $b$ of two products of four label coordinates. For example at $i$ the two products are $`v_{ij}u_{kj}v_{kh}u_{ih}`$ and $`v_{ih}u_{kh}v_{kj}u_{ij}`$. Taking a $`|b|`$th root gives the assertion. The approximation is unique among roots of order up to this bound by their inverse-polynomial separation. Also

~~~math
                     \xi_i^{v_{ij}}=\xi_j^{u_{ij}}                   \tag{9}
~~~

holds exactly by the same separation, now at the endpoints of an edge.

For an integer $J\ll d^4$ the multiplicity of order $J$ in either part is at most

~~~math
                            O(L^4 J/d^2).                            \tag{10}
~~~

Indeed apply the [single return bound (8)](resultants-of-neighboring-records-in-the-first-collision-series.md#the-angular-estimate) to $P$ at $J$. It gives
$`\sum_i\ln_+(d^{-80}/|z_i^J-1|)\ll JH+\sqrt{Jd}\ln d`$.
The proof there allows any fixed multiple of $d^4$. Each root counted costs at least $T/3$. Even one requires $J\gg d^2/L^4$ since $H=d^{-o(1)}$, after which the first term dominates. This proves (10).

Choose $C$ in $Y$ large enough that $\tau(m)\le Y^{1/20}$ for $m\le d^{20}$, where $\tau$ counts divisors. For example the primes at most $\sqrt{\ln d}$ contribute at most $(1+20\ln d/\ln 2)^{\sqrt{\ln d}}$ to $\tau(m)$, while the total multiplicity of larger primes is at most $40\ln d/L$ and each contributes at most two per occurrence.

We claim that for every fixed $M$ at most $`O_M(d^3/L^M)`$ paths $i,j,k$ with distinct endpoints have

~~~math
                   \mathop{\mathrm{lcm}}(J_i,J_j,J_k)>Yd^3.              \tag{11}
~~~

Take endpoints $i,k$ in the first part and put $`D=\mathop{\mathrm{lcm}}(J_i,J_k)`$. For a middle vertex $j$ put $`b=J_j/\gcd(J_j,D)`$. Equation (9) implies $`b\mid u_{ij},u_{kj}`$ since the powers of $`\xi_j`$ there have orders dividing $D$. Eliminating $`\xi_j`$ gives a point

~~~math
              (A,B)=(v_{ij}u_{kj}/b,\ v_{kj}u_{ij}/b)
                \in\Gamma=\{(s,t)\in\mathbb Z^2:\xi_i^s=\xi_k^t\}.
~~~

The lattice has index $D$, by taking the image of $`(s,t)\mapsto\xi_i^s/\xi_k^t`$. For fixed $b$ and $(A,B)$ there are at most $\tau(Ab)\tau(Bb)\le Y^{1/10}$ possible $j$ by assigning the factors and using distinct labels.

Group $b$ into doubling intervals $`B_0\le b<2B_0`$. If the square $[-X,X]^2$, $`X=4a^2 d^2/B_0`$, contains two independent points of $\Gamma$, it contains $O(X^2/D)$ lattice points. Indeed take a shortest nonzero lattice vector of length $s$. Lines parallel to it through lattice points have spacing $D/s$, so the count is $O((1+X/s)(1+Xs/D))$. Independence gives $s\ll X$ and $D/s\ll X$. Thus this interval costs $`O(Y^{1/10}d^4/(D B_0))`$ paths. As $Db$ is the lcm in (11), summing these bounds for intervals meeting (11) gives $O(d/Y^{9/10})$ per endpoint pair.

All other squares are nested and their lattice points are on a **single line** through the origin for those endpoints. Hence $`A/B=r_{ij}/r_{kj}`$ is constant on the remaining paths. Every two such middle vertices give a balanced rectangle. Cauchy–Schwarz and the balanced rectangle bound with arbitrarily large exponent show that their number summed over endpoint pairs is $`O_M(d^3/L^M)`$. Interchanging parts interchanges the coordinates in the labels. This proves (11) in both directions.

## Concentration at one near-cubic order

For any fixed $D\le d^9$, among the vertices in either part at most $O(d/Y)$ satisfy

~~~math
                  \mathop{\mathrm{lcm}}(D,J)\lt D d^3/(Y^3 J).              \tag{12}
~~~

In a doubling interval $`Z\le J<2Z`$ the integer $J/\gcd(D,J)$ then has fewer than $d^3/(Y^3 Z)$ choices. The gcd has at most $Y^{1/20}$ choices, and each order occurs $O(L^4 Z/d^2)$ times by (10). Summing over $O(\ln d)$ intervals proves the assertion.

Apply (12) to paths $i,j,k$, first adjoining $`J_j`$ to $`J_i`$ and then $`J_k`$ to $`\mathop{\mathrm{lcm}}(J_i,J_j)`$. Outside $O(d^3/Y)$ paths, allowing also the reverse orientation, we may start at the endpoint with $`J_i\ge J_k`$. Thus

~~~math
           \mathop{\mathrm{lcm}}(J_i,J_j,J_k)
                   \ge \frac{d^6 J_i}{Y^6 J_j J_k}
                   \ge \frac{d^6}{Y^6 J_j}.
~~~

The intermediate lcm is $O(d^8)$, so (12) applies. Together with (11) this shows that, for every fixed $M$, only $`O_M(d^3/L^M)`$ paths have a middle vertex of order outside $[d^3/Y^{10},Yd^3]$. Summing the resulting degree-square estimate by Cauchy–Schwarz, we may delete all such vertices in both parts while retaining $`\gg_a d^2/L^2`$ edges.

There remain $`\gg_a d^3/L^4`$ paths, of which all but a negligible fraction have triple lcm at most $Yd^3$. Thus some fixed endpoint $i$ has $`\gg_a d/L^4`$ different other endpoints $k$ with $`\mathop{\mathrm{lcm}}(J_i,J_k)\le Yd^3`$. The reduced numerator and denominator of $`J_k/J_i`$ are both at most $Y^{11}$. Pigeonholing gives at least $d/Y^{25}$ vertices of one common order in the required interval. The approximating errors $e^{-T/2}$ are smaller than $\exp(-d^2H/L^5)$. This proves (1).

## An unconditional estimate with one power fixed

At a single varying exponent the possible exception disappears. Write $`R_m=\ln|\mathop{\mathrm{Res}}(P_m,P)|`$. For every integer $d^{3/2}\le X\le d^2$ we have

~~~math
 \boxed{\displaystyle
    \frac1X\sum_{X\le m<2X}
            \left|\frac{R_m}{mdH}-1\right|
       \le \kappa\frac{d^{3/2}}X +\frac{d^{1/2+o(1)}}{\sqrt X}.}           \tag{13}
~~~

Here $\kappa=1/2$ in general and $\kappa=1/(2\sqrt 2)$ for reciprocal $P$. In particular the normalized mean is at least $1-1/(2\sqrt 2)-o(1)$ for reciprocal $P$ already at $X=\lceil d^{3/2}\rceil$. At $X=\lceil d^{3/2}(\ln\ln d)^{1+\epsilon}\rceil$ the left side of (13) has a convergent sum with either weight in (2), **including every polynomial**, with tail $`O_\epsilon((\ln\ln A)^{-\epsilon})`$. Use the same partial sums $O(\ln\ln A)$ of the weights and the same summation, taking $X\ge2$ for the finitely many small degrees.

We first prove the estimate with coefficient one on $d^{3/2}/X$ and then use the symmetries of the roots. Put $`B_m=\sum_{i,j}\max(m\ln|z_i|,\ln|z_j|)`$, so $`mdH\le B_m\le (m+1)dH`$. Use the same normalized distance truncation at $d^{-100}$ as for (3). Its mean absolute error from $`B_m`$ is $d^{1+o(1)}$. Indeed the angular bound in [the proof of (5)](resultants-of-neighboring-records-in-the-first-collision-series.md#the-angular-estimate) now uses $`\sqrt{m E_P(m) E_P(1)}`$ and $`\sum_m E_P(m)\le d^{1+o(1)}`$. Mark a single worst loss per ordered pair $i,j$, using the smallest index at ties. The other losses have total mean at most $d^{3/2+o(1)}$ by the [return argument (9)–(10)](resultants-of-neighboring-records-in-the-first-collision-series.md#two-different-exponent-pairs-force-a-common-denominator). In detail the determinant there is now $`|m-m'|\le X`$ with at most two choices for $m$ at each value. For a positive loss different from the mark, both roots return near one at this determinant. The common reduced denominators $`J_i,J_j`$ divide it, and each loss is bounded by the smaller of the two single return losses there. The number of choices is $`O(X/\mathop{\mathrm{lcm}}(J_i,J_j))`$, so the same gcd sum and single return bound apply.

For $t>0$ make a bipartite graph on two copies of the roots, including the edge $(i,j)$ when its marked loss exceeds $t$. Write $`m_{ij}`$ for its marked index, and $E(t)$ for its number of edges. For sufficiently large absolute $`C_0`$ and

~~~math
                     t\ge t_0=C_0dH\sqrt X
~~~

we will show

~~~math
              E(t)\le d^{3/2}+X d^{1+o(1)}\sqrt{H/t}.               \tag{14}
~~~

The edge condition gives $`|z_i^{m_{ij}}/z_j-1|\le e^{-t}`$. In the proof below, any distinct nodes $`z_i^b,z_k^c`$ with positive powers $b,c\le 4X$ having quotient within $e^{-t/3}$ of one must satisfy

~~~math
                  t\ll d\ln d+d H\max(b,c).                         \tag{15}
~~~

Indeed use the proof of (4) on just the one or two distinct lists $`P_b,P_c`$. In particular at each row the edge indices are distinct, since repeated indices would contradict (15) on two columns at power one. Also any two different indices $m,m'$ in a row have

~~~math
                     \gcd(m,m')\ll d H X/t .                          \tag{16}
~~~

Raise the corresponding column roots to $m'/\gcd(m,m')$ and $m/\gcd(m,m')$ to obtain (15) at these powers. All polynomial factors in the errors are harmless since $`t\ge t_0`$.

For fixed distinct rows $i,k$, each common column $j$ gives a pair $`(m_{ij},m_{kj})`$. No two such pairs are proportional. If they were $(bq,cq)$ and $(bq',cq')$, write $g=\gcd(q,q')$. By (16) both $bg,cg$ are $O(d H X/t)$. Eliminating the columns and using Bézout on $q,q'$ gives $`z_i^{bg}/z_k^{cg}`$ within $e^{-t/3}$ of one. By (15) this requires $t^2\ll d^2H^2 X$, impossible for our choice of $`C_0`$.

Consequently if the rows have at least two common columns, the nonzero determinant of their two index pairs puts both row roots within $e^{-t/2}$ of roots of unity of orders $`J_i,J_k\le4X^2`$, exactly as in the proof of (9). These approximations are unique for each participating row. As for (10) the multiplicities $`\mu_J`$ satisfy

~~~math
                        \mu_J\ll JH/t .
~~~

Indeed the return estimate gives $`\mu_J t\ll JH+\sqrt{Jd}\ln d`$. If $JH\le t$, the square-root term is $o(t)$ since $`t\ge t_0`$, so a positive multiplicity forces $JH\gg t$. In this range and above it the square-root term is negligible compared to $JH$.

All index pairs of those two rows lie in the lattice $`\xi_i^b=\xi_k^c`$ of index $`\mathop{\mathrm{lcm}}(J_i,J_k)`$ because their errors are smaller than inverse-polynomial separation. There are two independent lattice points in the square of radius $2X$, so by the lattice count used for (11) the number of common columns is $`O(X^2/\mathop{\mathrm{lcm}}(J_i,J_k))`$. Sum over such ordered row pairs. The gcd matrix bound in [the proof of (10)](resultants-of-neighboring-records-in-the-first-collision-series.md#summing-the-return-losses) applied to $`\mu_J/\sqrt J`$ gives a total at most

~~~math
 X^2 d^{o(1)}\sum_J\mu_J^2/J
                       \ll X^2d^{1+o(1)}H/t .
~~~

All other ordered pairs of distinct rows have at most one common column, giving at most $d^2$ additional paths. Cauchy–Schwarz on column degrees gives
$E(t)^2/d\le E(t)+d^2+X^2d^{1+o(1)}H/t$.
This proves (14), absorbing the additional $O(d)$ for $t\le dXH$. For larger $t$, (15) makes the graph empty once $t$ exceeds a sufficiently large constant times $dXH$, and the same absorption applies up to that constant.

Finally the relative shortfall from $`B_m`$ is at most one by integrality. Thus in addition to the truncation error and unmarked losses, each marked loss $s$ need cost at most $\min(1,s/(dXH))$ in the normalized estimate. Summing over all marked losses and averaging gives

~~~math
 \begin{aligned}
    \frac1{dX^2H}\int_0^{dXH}E(t)\,dt
       &\le \frac{d^2 t_0}{dX^2H}+\frac{d^{3/2}}X+
                    \frac{d^{1/2+o(1)}}{\sqrt X}.
 \end{aligned}
~~~

The first term is $O(d^2/X^{3/2})$, absorbed by the last since $X\ge d^{3/2}$. The mean truncated error and unmarked losses after normalization cost $d^{1/2+o(1)}/X$. Replacing $`B_m`$ by $mdH$ costs at most $1/X$ plus a factor $1+1/X$ on the error. This proves the preliminary estimate.

For the general improvement, conjugate both roots of each marked pair. The normalized distances and therefore the marked index and loss are unchanged. Except for pairs of real roots the marks come in equal pairs at the same index. Thus one may cap each such mark at $1/2$ in normalized units, since for the pair $\min(1,2s/(dXH))=2\min(1/2,s/(dXH))$. This halves the upper integration limit for these marks. There are only $O(\sqrt d\ln d)$ real roots. Indeed apply the single return argument at power two with truncation $\gamma=d^{-1/2}$. The same upper half of [the proof of (8)](resultants-of-neighboring-records-in-the-first-collision-series.md#the-angular-estimate), retaining the additive $d\gamma$, gives

~~~math
             \sum_i\ln_+\frac{\gamma}{|z_i^2-1|}
                    \ll 2H+d\gamma+\sqrt d\ln d .
~~~

Each real root with $`|\ln|z_i||\le\gamma/10`$ costs at least one. The other real roots number at most $20H/\gamma$ by the unit norm. Thus the real-real pairs cost $O(d(\ln d)^2/X)$ in the normalized mean, absorbed in the second term of (13). This proves the general coefficient.

For reciprocal $P$ use instead the $d/2$ inverse pairs on each side. Choose a representative in each pair. Simultaneous inversion preserves the normalized distances, so marks still come in equal pairs at the same index. At depth $`t\ge t_0`$ each ordered pair of inverse classes carries at most one such pair of marks. Indeed otherwise a row representative would have powers $m,n$ within the stated relative error of a column root and its inverse. Then $`|z_i^{m+n}-1|\ll e^{-t}`$, impossible by the single return bound since

~~~math
                t\ll XH+\sqrt{Xd}\ln d
~~~

would contradict $`t\ge C_0 dH\sqrt X`$ for sufficiently large $`C_0`$ and $X\le d^2$.

The resulting graph has signed edge indices $\pm m$, so the indicated power of the row representative is close to the column representative. The row gcd estimate (16) is unchanged, raising to signed powers and inverting nodes as necessary, since different columns are different inverse classes. Proportional signed path pairs are excluded by the same Bézout step, allowing either representative of the second row. For nonproportional pairs the determinant has magnitude at most $8X^2$, and the same lattice count in the symmetric square and the same return bounds apply. Thus the graph of pairs of marks has at most $(d/2)^{3/2}+X d^{1+o(1)}\sqrt{H/t}$ edges by (14) with $d/2$ vertices per side. Count each edge twice and integrate up to $dXH/2$. This gives the coefficient $1/(2\sqrt 2)$ in (13).

## Mixed resultants when the degree or exponent ranges separate

There is also an unconditional version for two polynomials. Let $P,Q$ satisfy our initial polynomial hypotheses, of degrees $d,f$ with $d^{\epsilon}\le f\le d$ for fixed $\epsilon>0$, and write $`H_P,H_Q`$ for the log measures. Use either different degrees or $P=Q$. For positive integers $U,V$ with $UV\asymp df$, average over coprime integers $u\in[U,2U)$ and $v\in[V,2V)$, using $`R_{uv},B_{uv}`$ as at the start with $`P_v,Q_u`$ in place of $`P_v,P_u`$. Then

~~~math
 \boxed{\displaystyle
     \frac{\max(d,f,U,V)}{\min(d,f,U,V)}> Y^{50}
      \quad\Longrightarrow\quad
      \mathbb E\left|\frac{R_{uv}}{B_{uv}}-1\right|\le L^{-2}.}       \tag{17}
~~~

Use sufficiently large $d$ depending on $\epsilon$ and the comparison constants in $UV\asymp df$. In particular at **fixed** $a$, with $U=af,V=ad$, the full two-sided summability in (2) applies to the neighboring record resultants on all indices where $`d^{\epsilon}\le f<d/Y^{50}`$. With the notation of [the comparison of neighboring records](resultants-of-neighboring-records-in-the-first-collision-series.md#a-summable-error-with-no-cutoff-on-the-ranks), the rank weights are unchanged. If the previous record is much smaller than $d^\epsilon$, (17) by itself gives no estimate.

For the proof set

~~~math
            Z=\max(VH_P/d,UH_Q/f),\qquad T=df Z/L^4 .
~~~

Here $`Z\gg\sqrt{H_P H_Q}=d^{-o(1)}`$ or larger, and $`df Z\le B_{uv}\le 4df Z`$. There are $\gg UV$ coprime labels by the same counting as for (1) when the smaller side tends to infinity. For bounded smaller side, take any fixed coordinate in its interval and count the integers coprime to it. The graph construction for (3) gives $\gg df/L^2$ distinct edges if (17) fails. Indeed the same truncated and unmarked estimates are $`\sqrt{df}\,d^{o(1)}`$ and $(df)^{3/4}d^{o(1)}$. In the angular proof the sums over the chosen intervals are still bounded by (6) of the neighboring records note, since $U,V\ll d^2$. In its return proof the signed determinant is at most $4UV$, and there are at most two solutions for each signed determinant because the marked label is primitive and its two coordinates are at least $U,V$. All rational denominator and truncation estimates therefore apply.

The separation hypothesis implies

~~~math
                 (d/f) Z^2/(H_P H_Q)>Y^{20}.                         \tag{18}
~~~

Indeed otherwise $d/f\ll Y^{20}$, and both $V/d$ and $U/f$ would be $\ll Y^{10}d^{o(1/L)}$ using the polylogarithmic lower bounds on $`H_P,H_Q`$. Their product is bounded below, contradicting the separation hypothesis. In particular $`dZ/(fH_Q)>Y^8`$ for large $d$.

Use the smaller side $Q$ as the rows, with roots $`y_i`$, so the edge condition is $`|y_i^{u_{ij}}/z_j^{v_{ij}}-1|\le 2e^{-T}`$. The balanced rectangle claim now holds with bound $`O_M(d^2 f^2/L^M)`$. To check the changes, the number of labels with either coordinate divisible by a prime $p$ is $O(UV/p)$, also for an unbalanced box. Thus stripping small primes and fixing a corner work as before. A dense family of balanced rectangles would yield

~~~math
             u_{ij}=a_i b_j,\qquad v_{ij}=c_i e_j
~~~

on at least $df/K$ edges with $K=(\ln d)^{o(1)}$. Keeping neighbors of a popular column as before gives at least $f/K$ rows of degree at least $d/K$ with $`a_i\asymp A,c_i\asymp D`$. Distinct labels now give $f/K\le AD\le K f$ by counting row pairs of factors in the popular column, and column pairs of factors of sizes $O(U/A),O(V/D)$ in a row. At least $f^2/K$ ordered distinct row pairs have $d/K$ common neighbors. The gcd of their $`b_j`$ is at most $K$ by the same counting argument. Apply (7) with $l=1$. This gives at least $f^2/K$ distinct node pairs on the first $K f$ powers of $Q$ with quotient within $e^{-T/3}$ of one. By (4) the count is at most

~~~math
             K\frac{f^2\ln(2d)+f^4 H_Q}{df Z}
                      =o(f^2/K)
~~~

by $`dZ/(fH_Q)>Y^8`$, a contradiction. No divisor sieve on the rows is needed here.

Deleting the edges outside unbalanced rectangles leaves $\gg df/L^2$ edges, with roots of unity as in (9) of orders $O((UV)^2)$. The multiplicities on side $F=P,Q$ are now $`O(JH_F/T)`$ by the return argument for (10), since $T\gg d^{1+\epsilon-o(1)}$. For paths with both endpoints in the $Q$ rows the upper bound (11) becomes

~~~math
       \mathop{\mathrm{lcm}}(J_i,J_j,J_k)\le Y f^2 d                    \tag{19}
~~~

except for $`O_M(f^2 d/L^M)`$ paths. Indeed in the lattice argument the square radius is now $`4UV/B_0`$ and the number of paths per endpoint pair from independent squares violating (19) is $O(d/Y^{9/10})$. The dependent squares use the balanced rectangle bound as before.

For any fixed $D\le d^9$, on a side $F$ with $`n_F`$ vertices at most $`O(n_F/Y)`$ vertices have

~~~math
             \mathop{\mathrm{lcm}}(D,J)\lt D n_F T/(Y^3 J H_F).
~~~

This follows exactly as for (12), using the corresponding multiplicities. Start with the larger-order endpoint, adjoin the $P$ middle vertex and then the other $Q$ endpoint. Except for $O(f^2 d/Y)$ paths this gives

~~~math
       \mathop{\mathrm{lcm}}(J_i,J_j,J_k)
          \ge \frac{df T^2}{Y^6 H_P H_Q J_j}.
~~~

Combining with (19) and $`J_j\le Y f^2 d`$ would imply
$`(d/f) Z^2/(H_P H_Q)\le Y^8 L^8`$, contrary to (18). There are $\gg f^2 d/L^4$ paths, so the exceptional paths cannot exhaust them. This proves (17).

## The remaining large degree jumps in the dyadic series

At fixed $a$ take $U=af,V=ad$ as in the neighboring record comparison. We can include even $2\le f\le d^{1/20}$ by proving

~~~math
                \mathbb E\left|\frac{R_{uv}}{B_{uv}}-1\right|
                              \ll_a 1/f.                             \tag{20}
~~~

Consequently on **all** dyadic indices with preceding record degree $`f<d/Y^{50}`$ the sum in (2) with dyadic weights converges. For $f\ge d^{1/20}$ use (17). For the rest, each degree $d$ has total dyadic weight at most two by summing $d/2^t$ over $2^t>d$. The selected degrees are strict records. Upon ordering the distinct large jumps by increasing $d$, the next preceding degree is at least the current $d\ge f^{20}$. Thus $1/f$ is summable on these jumps. This last argument concerns the dyadic weights only.

To prove (20), use the same marks and graph as in the proof of (17), keeping one edge per label having a marked loss above $2T$, now with

~~~math
                     T=d^{9/10}f\max(H_P,H_Q).
~~~

The relative mean from the other errors is $`O_a(d^{-1/10})`$ by the truncated and unmarked estimates and the bound $`O_a(T)`$ on the mean smaller marked loss. Thus $`O_a(d)`$ edges suffice. Fix two distinct $Q$ rows $i,k$. At every common column $j$ form the pair

~~~math
                   (A,B)=(u_{ij}v_{kj},u_{kj}v_{ij}).
~~~

It has positive coordinates at most $`O_a(df)`$ and $`y_i^A/y_k^B`$ is within $e^{-T/2}$ of one. We prove that there are at most $d^{4/5+o(1)}$ common columns.

If all pairs are proportional, write $`(A,B)=q_j(b,c)`$ with $b,c$ coprime, and $`g=\gcd_j q_j`$. For $m>0$ common columns there are at least $`m/O_a(f^2)`$ distinct $`q_j`$ since for each pair the two $u$ coordinates determine the two $v$ coordinates, hence the column. Consequently $`g\max(b,c)\ll_a d f^3/m`$. Bézout as in (7) gives $`|y_i^{gb}/y_k^{gc}-1|\le e^{-T/3}`$. The two-list proof of (15) applies to $Q$ even for larger powers, using truncation at $(2d)^{-10}$, degree at most $2f$ and log measure at most $`g(b+c)H_Q`$. It gives
$`T\ll_a f\ln(2d)+d f^4 H_Q/m`$.
Hence $`m\ll_a d^{1/10}f^3\ll d^{2/5}`$.

Otherwise a nonzero determinant gives approximating orders $`J_i,J_k\ll_a d^2 f^2`$ on the two rows. Each common column has an approximating order $`J_j\le v_{ij}J_i`$, by taking a $`v_{ij}`$th root of the approximation on row $i$. The errors throughout are at most $e^{-T/3}$ with room to spare, and the edge equalities between these roots of unity are exact. The return bound gives

~~~math
       J_i,J_k\gg_a T/H_Q\ge d^{9/10} f\cdot c_a,\qquad
       \mu_J(P)\ll_a (JH_P+\sqrt{Jd}\ln d)/T .
~~~

Here the bound on $`J_i,J_k`$ uses the angular estimate on $Q$ of degree $f$, so $`T\gg f(\ln d)^2/H_Q`$. All the relevant orders are $`O_a(d^3 f^2)`$, within the range of the single return argument.

Put $`D=\mathop{\mathrm{lcm}}(J_i,J_k)`$ and $`b_j=J_j/\gcd(J_j,D)`$. As in (11), $`b_j`$ divides both $v$ coordinates and $`(A/b_j,B/b_j)`$ is in the lattice of index $D$. Group by $`b_j\in[B_0,2B_0)`$. The nested squares containing only proportional points give in total $`O_a(d^{2/5})`$ columns by the proportional argument. On independent squares the count in a doubling interval is at most

~~~math
                          d^{o(1)}(df)^2/(DB_0)
~~~

by the divisor bound exactly as in (11). Thus columns with $`Db_j>W=d^{13/10}f`$ in these squares total at most $d^{7/10+o(1)} f$.

For the others there are at most $W\tau(D)/D$ possible orders $`J_j`$ since the gcd with $D$ divides $D$. Use $`D\ge J_i\gg_a d^{9/10}f`$, $`J_j\le W`$ and the full multiplicity estimate above. This yields at most

~~~math
            d^{o(1)}\frac{W}{D}
                  \frac{WH_P+\sqrt{Wd}\ln d}{T}
                         \le d^{4/5+o(1)}
~~~

columns. This proves the common-column bound. If the graph has $E$ edges, Cauchy–Schwarz on the $d$ column degrees gives
$E^2/d\le E+f^2 d^{4/5+o(1)}$.
Since $f\le d^{1/20}$ this gives $E=O(d)$ as required for (20).

## The first extra binary collision in a finite quotient

Let $\alpha$ be a root of $P$, with $H\le1/50$. For each $`X\le m<2X`$ as in (13), work in

~~~math
       O=\mathbb Z[\alpha],\qquad I_m=P(\alpha^m)O,\qquad O/I_m.
~~~

In this finite ring both $\alpha$ and $\alpha^m$ satisfy every integral polynomial relation of $\alpha$. Let $`l_m`$ be the least length at which two binary words agree in the ring but have **different** values in $O$, reading powers from exponent zero. Then

~~~math
 \boxed{\displaystyle
       \frac1X\sum_{X\le m<2X}\left|\frac{l_m}{dm}-1\right|
              \le \kappa\frac{d^{3/2}}X+
                           \frac{d^{1/2+o(1)}}{\sqrt X},\qquad
        \mathbb P\{l_m>(d+1)m\}\le \frac{d^{1+o(1)}}X .}             \tag{21}
~~~

Here $\kappa$ is as in (13) and probability is uniform on the same interval. Thus the summability consequence following (13) applies also to the relative error in this first extra collision. The inequality on the right concerns a rectangular word with $m$ positions in each row.

Indeed $P(\alpha^m)\ne0$ by height. The index of its principal ideal is the absolute determinant of multiplication on the power basis, giving

~~~math
                \ln[O:I_m]=\ln|N(P(\alpha^m))|=R_m .
~~~

By [the binary rate bound (3) and the paragraph following its proof](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error) there are at least $e^{lH}$ distinct binary values in $O$ at length $l$. Thus $`l_m\le\lfloor R_m/H\rfloor+1`$. Conversely a nonzero signed difference in $`I_m`$ has absolute norm at least $`e^{R_m}`$ and at most $`l_m^d e^{l_m H}`$ by multiplying the embedding bounds. Since $`R_m\le d^2\ln2+(m+1)dH`$ and $H=d^{-o(1)}$, the upper bound makes $`l_m`$ polynomial in $d$. Hence

~~~math
                   l_m=R_m/H+O(d\ln d/H).
~~~

This proves the first bound by (13), absorbing $O(\ln d/(XH))$. If $`l_m>(d+1)m`$ then $`R_m-B_m\ge (m-d)H`$. The mean positive excess is at most $d^{1+o(1)}$ by the angular truncation in the proof of (13). Markov's inequality gives the second bound.

In particular every shortest nonzero signed relation $F$ of degree $q$ at $\alpha$ gives an extra collision through $F(X^m)$ at length $qm+1$. Indeed $F(\alpha^m)$ vanishes modulo $`I_m`$ by divisibility by $P$, but cannot vanish in $O$. The [same rate estimate](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error) gives $q\ll d\ln(2d)$ by injectivity at length $q$. Vanishing in $O$ would require $`P_m\mid F`$ by preservation of degree, whereas $`mH=\ln M(P_m)>\tfrac12\ln(q+1)\ge\ln M(F)`$ for large $d$. When $q>d$, (21) produces an earlier extra collision for all but a vanishing fraction of the strides.
