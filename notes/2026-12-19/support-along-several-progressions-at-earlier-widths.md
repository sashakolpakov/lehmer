# Support along several progressions at earlier widths

At strict records of the ordinary two-block loss we bound how much two readings of the same bits can predict about one another. The bound adds the prediction deficits at **all distinct ratios of strides** in a fixed range and then adds over pairs of nearby records. A loss already visible on one shorter progression can reduce the bound at every incident pair. Only finite cyclic counts enter the tests.

## The finite counts

Use the [ordinary minimizing pairs](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) at $n_j=2^j$. Write $Y_m(x)$ for the number of subset sums on the first $m$ powers starting at exponent zero. At the selected multiplier $x_j$ in its own prime cycle put

~~~math
   S_j=\ln Y_{n_j}(x_j),\qquad s_j=S_j/n_j,\qquad
   Q_j=2S_j-\ln Y_{2n_j}(x_j),\qquad b_j=Q_j/(2S_j).
~~~

Assume $s_j,b_j\to0$. Fix $`1<\rho<2`$ and keep the records

~~~math
             \mathcal R=\{j:Q_j\ge\rho\max_{j_0\le i\lt j}Q_i\},
~~~

including a sufficiently late starting index $j_0$. The choices at ties can be arbitrary.

Fix integers $K,h\ge1$. For $`i<j`$ in $\mathcal R$ with $j-i\le h$ and $1\le u,v\le K$ take

~~~math
        m=\min\{\lceil n_i/u\rceil,\lceil n_j/v\rceil\}.
~~~

Read the **same** binary polynomial $W$ of degree below $m$ in both cycles. Define

~~~math
 \begin{aligned}
 I_{ij}(u,v)&=\ln Y_m(x_i^u)+\ln Y_m(x_j^v)
            -\ln\#\{(W(x_i^u),W(x_j^v)): W\text{ as above}\},
 \\ \Gamma_{ij}&=\sum_{r\in\{u/v:1\le u,v\le K\}}
                         \max_{u/v=r,\ 1\le u,v\le K} I_{ij}(u,v).
 \end{aligned}
~~~

These numbers are nonnegative. Each ratio counts once. For each pair of strides the maximum may also include all shorter lengths down to any fixed positive fraction of $m$.

Within each individual word allow $i=j$ in the definition of $I$, now using only $u>v$. Write

~~~math
      C_j=\sum_{r\in\{u/v:1\le v\lt u\le K\}}
                       \max_{u/v=r,\ 1\le v\lt u\le K} I_{jj}(u,v).
~~~

We deduct these deficits from the loss available after testing shorter progressions. For $1\le v\le K$ put $l_v=\lceil n_j/v\rceil$ and $m_v=\lfloor n_j/(2v)\rfloor$. Define

~~~math
 \begin{aligned}
    Q_j(v)&=2\ln Y_{m_v}(x_j^v)-\ln Y_{2m_v}(x_j^v),
    \\ D_j&=\max_{A}\sum_{v\in A}(S_j-\ln Y_{l_v}(x_j^v)),
    \\ B_j&=\left(\min\{Q_j-D_j,\ \min_{1\le v\le K}Q_j(v)\}-C_j\right)_+ .
 \end{aligned}
~~~

Here $A$ runs over sets of pairwise coprime integers in $[1,K]$ whose members are coprime to six, and $y_+=\max(y,0)$. In particular $0\le B_j\le Q_j$. One may simply use $Q_j$ in place of $B_j$ for a weaker conclusion.

## Bounds at records

**Theorem.** For any set $J$ of records in an interval of fixed length, and any weights $0\le t_i\le1$,

~~~math
   \boxed{\displaystyle
      \sum_{i\lt j,\ i,j\in J} t_i t_j\Gamma_{ij}
            \le\sum_{j\in J}t_j^2 B_j+o\left(\sum_{j\in J}Q_j\right).}   \tag{1}
~~~

In (1) use the same definition of $\Gamma_{ij}$ for all the indicated pairs. Errors tend to zero relative to the displayed scale as the left endpoint tends to infinity. In particular

~~~math
           \Gamma_{ij}\le2\sqrt{B_i B_j}+o(Q_j).                         \tag{2}
~~~

The following sum is over the records through $N$. Put
$Z_j=\sum_{i\in\mathcal R,\ 1\le j-i\le h}2^{(j-i)/2}\Gamma_{ij}$. Then

~~~math
 \boxed{\displaystyle
      \sum_{j\in\mathcal R,\ j\le N}\frac{Z_j+Q_j-B_j}{S_j}
      \le (1+o(1))\sum_{j\in\mathcal R,\ j\le N}\frac{Q_j}{S_j}.}      \tag{3}
~~~

In particular, for every fixed $T>1$,

~~~math
     \sum_{\substack{j\in\mathcal R,\ j\le N\\ Z_j+Q_j-B_j\ge TQ_j}} b_j
          \le (1/T+o(1))\sum_{j\in\mathcal R,\ j\le N} b_j.              \tag{4}
~~~

Thus, for example, at most half the record loss can occur at records where the weighted deficits together with the amount already deducted reach twice the two-block loss, up to a vanishing fraction. The constants do not grow with either fixed range $K,h$. Equations (3) and (4) also hold for Abel sums as the real parameter increases to one.

## Separating the polynomials at different widths

Use the nontorsion polynomial $P_j$ of the full gcd at threshold $\ln\sqrt 2$, with multiplicities, at a minimizing lift. Write $H_j=\ln M(P_j)$, $X_j=S_j-n_j H_j$. For $G_{j,u}$ raise its roots to power $u$, keeping the maximum multiplicity over each fiber. Use $E_A(w)$ for the log volume of the first $w$ coefficient shifts of a monic polynomial $A$ minus $w\ln M(A)$.

In a bounded index interval all the $s_j$ are asymptotic to one another by [the overlapping words estimate (11)](the-joint-count-at-two-consecutive-minima.md#how-much-of-a-divergent-abel-sum-must-come-from-the-large-joint-counts). The [two width comparison (3)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#two-finite-comparisons-at-a-change-of-minimizer) and [full gcd estimate (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give

~~~math
     X_j=(1+o(1))Q_j=o(S_j),\qquad
     H_j\sim s_j,\qquad \deg P_j=o(X_j).
~~~

For records $`i<j`$ in this interval, trial of the older multiplier at $n_j$ gives

~~~math
   S_j\le n_jH_i+X_i+o(X_i)
~~~

by [the later-width upper bound (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). Since $X_i\le(1/\rho+o(1))X_j$, we have $H_i>H_j$ for all sufficiently late such pairs.

Put $n=\max_{j\in J} n_j$, $X=\sum_{j\in J}X_j$, using nonempty $J$. All degrees below are $o(X)$ and all shift excesses at $n$ are $O(X)$ for fixed lists of powers. For individual $G_{j,u}$ this follows from [the power estimates (13)–(14)](one-representative-per-power-fiber-at-a-binary-minimum.md#comparing-two-powers), with absolute excess bound $O(X_j)$ at $n_j$ and hence a bound at $n$ depending only on the interval length. For fixed products, substitutions, gcds and exact quotients use the [signed combination and gcd inequalities (5)–(6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) and orthogonal shift classes for substitutions. The log measures are $o(1)$. Changing the shift count from $n$ to any comparable width costs $o(X)$ by [additive width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error).

For any fixed list the $G_{j,u}$ at distinct pairs $(j,u)$ are pairwise coprime eventually. At one index this is the cited comparison (14). For distinct indices suppose $A=G_{i,u}$ and $B=G_{j,v}$ have common factor $C=\gcd(A,B)\ne1$. Then $P_i$ and $C(T^u)$ meet. Their gcd must be all of $P_i$. Otherwise this gcd and its complement in $P_i$ have a nontorsion root each, and the [minimality comparison (4)](one-representative-per-power-fiber-at-a-binary-minimum.md#statement) on both gives $2S_i\le n_iH_i+O(X)$, impossible since $X=o(S_i)$. Thus $G_{i,u}\mid C$ by the maximum multiplicity rule. Likewise $G_{j,v}\mid C$, giving equality of the two powered polynomials. Their log measures are

~~~math
      \frac{u}{r_i(u)} H_i,\qquad \frac{v}{r_j(v)} H_j
~~~

by [fiber uniformity](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-arithmetic-bound), where $r_i(u),r_j(v)$ are the common fiber sizes. The coefficients of the two measures range over finite sets of positive numbers and $H_i/H_j\to1$. Equality would force $H_i=H_j$, a contradiction.

## The joint deficit is an angular scalar product

Use the vectors $w_A$ of the [angular comparison (10)–(12)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess) at common shift count $n$. Thus $`\|w_A\|^2=2 E_A(n)+o(X)`$, products give vector sums to error $o(\sqrt X)$ and coprime integral polynomials have scalar product at most $o(X)$. We claim

~~~math
          I_{ij}(u,v)=-\langle w_{G_{i,u}},w_{G_{j,v}}\rangle+o(X).    \tag{5}
~~~

The same identity holds for $i=j$ and distinct strides, using the same-width coprimality. Here are details justifying the mixed-width use of [the joint excess formula (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess). Let $A$ denote either powered polynomial or their product. With $d_A=\deg A$, let

~~~math
      U_m(A)=\tfrac12\sum_{A(z)=0}\ln^+
                 \left(\frac{\min(m,1/|\ln|z||)}{d_A}\right),
                            \qquad 1/0=\infty,
~~~

counting multiplicity. Then the log number of remainders of binary words modulo $A$ equals

~~~math
                   m\ln M(A)+E_A(n)+U_m(A)+o(X).                      \tag{6}
~~~

Indeed $m\asymp n$ and the [recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) gives at most $m\ln M(A)+O(X)$. In the proof of the joint formula the full gcd $F'$ of this remainder reading is a multiple of $A$. The excess above $m\ln M(F')$ is nonnegative and $O(X)$. Thus the minimizing codimension and $\deg F'$ are $o(X)$, and $E_{F'}(n)=O(X)$. The quotient $C'=F'/A$ satisfies $E_{C'}(n)+n\ln M(C')=O(X)$ by the quotient bound and comparability of widths. It is cyclotomic by the same minimality comparison, since $X=o(S_j)$.

For the cyclotomic removal in that proof one needs arbitrarily many fixed odd primes $p$ at which raising all roots of $A$ to power $p$ with summed multiplicities gives pairwise coprime outputs of excess $O(X)$ with a bound independent of $p$. Take a large fixed finite list of primes in $[M,2M]$ above $K$. As in that proof omit at most $\log_2 u$ exceptions for $G_{i,u}$, and likewise for the second factor. In detail, for $w=u\prod p$ the [divisibility (1)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-arithmetic-bound) gives $r_i(w)\mid u$ since no listed odd prime divides any other prime factor of $w$ minus one. Each prime with $r_i(up)>r_i(u)$ costs a factor at least two in $r_i(w)$ by successively deleting such primes, using uniformity on all divisors. At each deletion the pair witnessing the increase at $up$ still lies in one fiber before deletion and in different fibers afterwards. The remaining powers yield precisely $G_{i,up}$ and $G_{j,vp}$, or their product. The coprimality just proved applies to the entire fixed list, and the individual excess bound and the signed combination estimate give the required uniform bound.

Consequently the [negative correlation argument following (13)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#negative-correlation-would-repeat-at-every-large-prime) gives $E_{F'}(n)=E_A(n)+E_{C'}(n)+o(X)$. The trial of the fitting multiples of $A$ at width $m$ gives $E_{F'}(n)\le E_A(n)+o(X)$ by the fixed-factor width comparison and the full gcd cost identity, so $E_{C'}(n)=o(X)$. The remaining projection argument in the proof of (14) applies directly. For $k=\deg C'$ the disjoint block determinant bound gives $k\ln(n/k)=o(X)$, interpreted as zero when $k=0$. The lattice of projected relations has rank $k$ and every sublattice has log determinant at least minus a constant times the minimizing codimension, by lifting along the fitting multiples of $F'$. Thus its reduction of the projected cube costs $o(X)$ on the log scale by the Gaussian bound there. The extra roots contribute $o(X)$ to the radial term and changing its denominator from $d_A+k$ to $d_A$ costs $O(k)$. This proves (6).

By [the higher threshold comparison (8)–(9)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#the-higher-threshold-preserves-all-nontorsion-factors) each fixed reading at $x_i^u$ leaves at most $\exp(o(X_i))$ remainders modulo $G_{i,u}$. Apply the bound within a fixed reading to the polynomial $W(T^u)$ padded to $n_i$, whose partition at the prime is the native one. The analogous statement holds at $j$. The two remainders determine their product remainder by coprimality, and each remainder determines the corresponding reading. Thus (6) computes each required log count up to $o(X)$. The two radial terms add up to the product radial term with error at most $(\deg G_{i,u}+\deg G_{j,v})\ln(2)/2$ by changing denominators. Subtracting proves (5).

## Adding all ratios in a multiplicative box

Work along an arbitrary sequence of bounded intervals. Pass to a subsequence with fixed record positions relative to the left endpoint. For each of these finitely many positions we may also assume either that a fixed first collision occurs on its nontorsion roots throughout, or that every fixed power eventually acts injectively. Indeed use the least noninjective exponent, with infinity if there is none.

If there is a fixed first collision at $i$, all incident deficits in (5) are $o(X)$. In fact [the orthogonality formula (3)](additivity-at-every-power-after-a-first-collision.md#a-polynomial-of-negligible-excess) at $i$ applies with the other factor $G_{j,v}$. For clarity, with $L$ the first collision divided by its least prime, the polynomial $U=G_{i,uL}(T^L)$ has excess $o(X_i)$ and contains $G_{i,u}$. These facts hold also at our comparable width. It is coprime to $G_{j,v}$ since a common root would give an intersection of $G_{i,uL},G_{j,vL}$. Pair the vector of $G_{j,v}$ with the two complementary factors of $U$. Both scalar products are at most $o(X)$ and their sum is $o(X)$ by Cauchy–Schwarz, proving the assertion. We may drop all such positions since the right side of (1) is nonnegative termwise.

For each remaining index $j$ and fixed $w$ divisible by every integer through $K$ we have

~~~math
                         E_{G_{j,w}}(n)\le B_j+C_j+o(X).                   \tag{7}
~~~

To see this write $e_v=E_{G_{j,v}}(n_j)$. By the [positive divisor formula (4)](additivity-at-every-power-after-a-first-collision.md#a-positive-divisor-formula) at $w$, the decrease $e_1-e_v$ for $v\mid w$ is, to error $o(X_j)$, the sum of nonnegative weights indexed by the divisors greater than one of $v$. Thus $e_w\le e_v+o(X_j)$ and $e_w\le e_1-\sum_{v\in A}(e_1-e_v)+o(X_j)$ for each allowed $A$. By [the progression comparison (9)](additivity-at-every-power-after-a-first-collision.md#how-much-support-a-progression-can-miss) and the joint formula at each injective stride,

~~~math
      S_j-\ln Y_{l_v}(x_j^v)=e_1-e_v+o(X_j),\qquad
      Q_j(v)=e_v+U_{n_j}(P_j)+o(X_j).
~~~

Here $e_1\le X_j+o(X_j)=Q_j+o(X_j)$ by the full excess identity. This proves (7).

For every fixed $k,u,v$ the angular pushforward and its adjoint in (10) of the angular comparison give

~~~math
 \begin{aligned}
    \langle w_{G_{i,ku}},w_{G_{j,kv}}\rangle
      &=\langle w_{G_{i,u}},w_{G_{j,kv}(T^k)}\rangle+o(X)
      \\ &\le \langle w_{G_{i,u}},w_{G_{j,v}}\rangle+o(X).
 \end{aligned}                                                       \tag{8}
~~~

Indeed the power maps now preserve all roots. The extra quotient $G_{j,kv}(T^k)/G_{j,v}$ is integral and coprime to $G_{i,u}$ by separation at $ku,kv$. Thus a deficit can only increase, to this precision, under a common dilation of the strides. This holds also within one index for $u\ne v$.

Let $N_0$ be the least common multiple of $1,\ldots,K$ and use

~~~math
       \mathcal B_l=\left\{N_0\prod_{p\le K}p^{a_p}:0\le a_p\lt l\right\},
       \qquad W_j=\sum_{w\in\mathcal B_l} w_{G_{j,w}},
~~~

with the product over primes and with the positive integer $l$ fixed first. We claim

~~~math
             \|W_j\|^2\le2|\mathcal B_l|B_j+O_K(|\mathcal B_l|X/l)+o_l(X).
~~~

Indeed (7) bounds the sum of diagonal terms by $2|\mathcal B_l|(B_j+C_j)+o_l(X)$. For each ratio above one choose the pair $u,v$ attaining the maximum in $C_j$. At least $(1-O_K(1/l))|\mathcal B_l|$ positive integers $k$ give $ku,kv\in\mathcal B_l$. Indeed take $k$ from the same box with the exponent ranges shortened at the top by $\lceil\log_2 K\rceil$. These ordered pairs of strides are disjoint for different ratios. Their reverses count separately in the squared norm. Every other off-diagonal scalar product is at most $o(X)$ by coprimality. Thus (5) and (8) subtract at least $2(1-O_K(1/l))|\mathcal B_l| C_j-o_l(X)$ from the diagonal bound. Since $C_j=O_K(X)$ this proves the claim.

For different indices the same count uses every positive ratio in $\Gamma_{ij}$, with no reversal factor. Thus

~~~math
      \langle W_i,W_j\rangle
          \le -(1-O_K(1/l))|\mathcal B_l|\Gamma_{ij}+o_l(X).
~~~

Expand $`0\le\|\sum_j t_j W_j\|^2`$ and divide by $2|\mathcal B_l|$. Each $\Gamma_{ij}=O_K(X)$ by (5) and Cauchy–Schwarz. Let the widths grow first and then $l\to\infty$. This proves (1) by the subsequence argument, uniformly in the bounded nonnegative weights. For (2) divide by $Q_j$, take subsequential limits of all coefficients and optimize the resulting homogeneous inequality for two nonnegative weights. This also works if either limiting diagonal coefficient is zero.

## From short intervals to all records

First the records carry a positive fraction of the entire loss. Between a record $i$ and the next, $Q_{i+k}\le\rho^k Q_i$ by induction on the running maximum. Successive $S_{j+1}/S_j\to2$, so for any $`\rho<\theta<2`$ and late $i$, $b_{i+k}\le(\rho/\theta)^k b_i$ until the next record. The sum of all $b_j$ diverges by [the overlapping words estimate (11)](the-joint-count-at-two-consecutive-minima.md#how-much-of-a-divergent-abel-sum-must-come-from-the-large-joint-counts) and $s_j\to0$. Summing the geometric bound through $N$, then taking $\theta$ arbitrarily close to two, gives

~~~math
        \sum_{j\in\mathcal R,\ j\le N} b_j
               \ge (1-\rho/2-o(1))\sum_{j=j_0}^N b_j.                \tag{9}
~~~

Fix $l>h$ and apply (1) to the records of each interval of $l$ consecutive indices, restricted to $[j_0,N]$. Take $`t_j=\sqrt{S_*/S_j}`$ where $`S_*`$ is the least $S_j$ therein, and divide by $`S_*`$. The error is $o_l(\sum Q_j/S_j)$ within the interval since all ratios of these $S_j$ are bounded for fixed $l$. Sum over all starting positions, including truncated intervals at either end, so that each individual record is counted $l$ times. A pair with $j-i\le h$ is counted at least $l-h$ times. All other pair contributions are nonnegative. This yields

~~~math
  (1-h/l)\sum_{\substack{i,j\in\mathcal R,\ j\le N\\1\le j-i\le h}}
              \frac{\Gamma_{ij}}{\sqrt{S_i S_j}}
       \le \sum_{j\in\mathcal R,\ j\le N}\frac{B_j}{S_j}
                    +o_l\left(\sum_{j\in\mathcal R,\ j\le N}\frac{Q_j}{S_j}\right).
~~~

Initial bounded errors disappear by (9). Now $\sqrt{S_j/S_i}=(1+o(1))2^{(j-i)/2}$ uniformly over the indicated pairs. Let $N\to\infty$, then $l\to\infty$, to prove (3). Nonnegativity gives (4). Multiplying the partial sum inequalities by $(1-z)z^N$ and summing proves the Abel versions by divergence of the denominator.

For instance, the record test for convergence of the losses can discard the exceptional set in (4). To use it without the assumption $b_j\to0$, also retain every index with $b_j\ge\eta(s_j)$ for any fixed positive function $\eta$ tending to zero at zero. Indeed if $s_j\to0$ and the retained losses were summable, these additional indices would force $b_j\to0$. Then (4) and (9) contradict summability. If the minimum rate is positive the entire series is summable by the usual forward comparison. The estimates here leave open the sum on the retained records.

## An estimate without restricting the endpoints to records

Define $\Gamma_{ij}$ in the same way for any two widths. Put

~~~math
   Z_j^*=\sum_{\substack{1\le j-i\le h,\ i\ge j_0\\ Q_j\ge\rho Q_i}}
                         2^{(j-i)/2}\Gamma_{ij}.
~~~

Under the same vanishing-rate and vanishing-loss assumptions,

~~~math
   \boxed{\displaystyle
      \sum_{j=j_0}^N\frac{Z_j^*}{S_j}
        \le(3+2\sqrt2)\sum_{j=j_0}^N\frac{B_j}{S_j}
                       +o\left(\sum_{j=j_0}^N b_j\right).}             \tag{10}
~~~

One may replace the right side, up to the same error, by the sharper expression

~~~math
       \sum_{j=j_0}^N\frac{B_j}{S_j}
            +2\sum_{\substack{j_0\le i\lt j\le N
                          \\ \rho^{-1}Q_i\lt Q_j<\rho Q_i}}
                    \frac{\min(B_i,B_j)}{\sqrt{S_i S_j}}.              \tag{11}
~~~

This charges only near ties for the extra terms. In particular, if $B_j=o(Q_j)$, the sum of the $b_j$ at indices with $`Z_j^*\ge\epsilon Q_j`$ is $o(\sum_{j=j_0}^N b_j)$ for each fixed $\epsilon>0$.

To see this, use an arbitrary bounded interval in the proof of (1). Whenever $Q_j\ge\rho Q_i$, the older trial still proves $H_i>H_j$. Thus the argument bounding each such pair, including the removal of positions with a fixed first collision, applies unchanged. Among the remaining positions every fixed power eventually preserves all roots. Pass to a subsequence on which for each pair and every fixed pair of positive integers $u,v$, intersection of $G_{i,u}$ and $G_{j,v}$ is eventually always present or eventually always absent. This simultaneous selection is possible by diagonal extraction.

For a pair with some such intersection, separation as above forces equality of the two polynomials. Both powers act injectively, so $uH_i=vH_j$. Therefore $u=v$ and $H_i=H_j$ eventually. Moreover $Q_i\sim Q_j$ along this subsequence. Indeed the older trial gives $X_j\le(1+o(1))X_i$ and [the earlier-width comparison (16)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#a-single-comparison-with-all-previous-widths) gives the reverse.

For every such pair choose a single fixed witnessing $u$. Multiply the base $N_0$ of the box by the product of these witnesses. This keeps (7) valid and the count of pairs in each ratio unchanged to the stated accuracy, since the common multiplier $k$ can simply include the new base. For a pair with a witness the powered polynomials now agree at every stride of the box, by taking further powers. Hence $W_i=W_j$ and

~~~math
    \langle W_i,W_j\rangle\le
               2|\mathcal B_l|\min(B_i,B_j)+O_K(|\mathcal B_l|X/l)+o_l(X).
~~~

All other pairs have cross scalar product at most $o_l(X)$ by coprimality, and the selected pairs with $Q_j\ge\rho Q_i$ still contribute the full negative bound from their ratios.

Consequently (1) holds over arbitrary intervals of fixed length with only the selected pairs on its left and with the addition of $`2\sum_{i<j}t_i t_j\min(B_i,B_j)`$ on its right, summing only over the near ties in (11). Repeating the interval average, count the correction terms at most the interval length times. They are bounded in the limit by

~~~math
       2\sum_{j=j_0}^N\frac{B_j}{S_j}
                         \sum_{k\ge1}2^{-k/2}
                  +o\left(\sum_{j=j_0}^N b_j\right).
~~~

Indeed at each fixed gap $k$ use $\min(B_j,B_{j+k})\le B_j$ and $S_j/S_{j+k}\to2^{-k}$. For the tail use the summable geometric majorant from $S_{j+1}/S_j\to2$. This also bounds the correction terms uniformly as the interval length grows. Thus (11) and then (10) follow, since $1+2\sum_{k\ge1}2^{-k/2}=3+2\sqrt2$.
