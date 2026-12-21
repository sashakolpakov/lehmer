# A power saving in the degree at the minimum shift volume

## Minimizing over all fitting shifts

Let $P$ be monic integral of degree $d_P$ with unit constant coefficient. Write $H_P=\ln M(P)$ and

~~~math
       E_P(v)=\tfrac12\ln\det\mathop{\mathrm{Gram}}
              (P,XP,\ldots,X^{v-1}P)-vH_P .
~~~

Use the Euclidean coefficient metric and set $E_1(v)=E_P(0)=0$. The excess $E_P(v)$ is nonnegative, nondecreasing and concave by Jensen and successive orthogonalization. Consider

~~~math
        t=t(n)=\min_P\left(H_P+\frac{E_P(n-d_P)}{n-d_P}\right)
~~~

over $d_P<n$ with at least one nontorsion root. Products, repeated factors and cyclotomic factors are allowed. The minimum exists for $n\ge3$ since a bound on $H_P$ bounds the coefficients in each degree. This is the least log volume per shift using **all** fitting shifts. The [minimum over arbitrary sublattices](the-global-binary-minima-agree-to-first-order.md#the-comparison) is a separate statistic.

Let $G$ be any minimizer and put

~~~math
      D=d_G,\qquad h=H_G,\qquad Y=n(t-h),\qquad L=\ln(1/t).
~~~

**Theorem.** For sufficiently small $t$,

~~~math
                \boxed{\displaystyle D \sqrt L\ll t^{1/4} Y .}             \tag{1}
~~~

The saving is relative to the excess even if $Y/(nt)$ is arbitrarily small. In particular, if $t_j=t(2^j)\to0$, writing $D_j$ for the degree at any choice of minimizer, then

~~~math
             \sum_{j\ge2}\frac{D_j}{2^j t_j^{1+c}}<\infty
                             \qquad (0\le c<1/4).                    \tag{2}
~~~

After removing a small common part of the powered polynomials, almost every remaining polynomial still has **all** its nontorsion factors. This turns an estimate for a single multiplicity rank into a bound for the entire noncyclotomic part. A second average bounds the cyclotomic part.

## Starting estimates

Write $E_P=E_P(n)$ when no shift count appears. For a polynomial of degree at most $D$ with a nontorsion root, minimality gives

~~~math
                    E_P\ge n(t-H_P)-Dt.                              \tag{3}
~~~

Also $E_G(n-D)=(n-D)(t-h)$ and $E_G\le Y$ by concavity. We record why

~~~math
    DL\ll Y,\qquad
    d_P L\ll E_P,\qquad E_P(8n/t)\ll E_P(\lfloor nt^{1/4}\rfloor)
                                     \quad(P\mid G).                 \tag{4}
~~~

The log volume of the first $D$ shifts of $G$ is at least $(D/2)\ln2$. In the quotient by $G$, two consecutive blocks of $D$ powers are integral bases, so this follows by [complementary volumes and the disjoint block estimate](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width). Concavity makes $n-D>D$ for small $t$, and monotonicity of the volume then gives $D\ll nt$. For any nonconstant $P\mid G$, take $\lfloor t^{-1/2}\rfloor$ such blocks of length $d_P$. They fit within $nt^{1/4}$, and the linear term costs at most $d_P\sqrt t$. This proves both degree bounds. The last estimate follows from the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $\ln(nt^{1/4}/D)\gg L$. In particular $Y>0$.

Use all $m\asymp Q/\ln Q$ primes $q\in[Q,4Q]$ with $Q=t^{-1/12}$ in the first pass, by the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Put $\epsilon=t^{1/4}$ and $\Gamma=D+Y/\sqrt Q$. Round widths to integers. Constants below are absolute. In the first pass we will prove $DL\ll t^{1/48}Y$. This creates room to repeat the argument with larger primes.

## Keeping the cost of the first powered layer

Write $G_i=G_{q,i}$ for the $`i`$th powered layer at $q$. At $y\ne0$ it takes the $`i`$th largest multiplicity in $G$ among its $q$ preimages, zeros included. Write $d_i=d_{G_i}$. By [interleaving and sorting (4)–(5)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials),

~~~math
   \sum_i d_i=D,\qquad \sum_i H_{G_i}=qh,\qquad
   \sum_i E_{G_i}(2qn)\le E_G(4q^2n)+Dqh\ll Y .                      \tag{5}
~~~

Suppose $r\ge2$ is the maximum number of distinct nontorsion roots in one fiber. We show that in this case $DL\ll\Gamma$, which suffices for the current pass by absorption. The case $r=q$ is impossible since (3) summed over all layers would give at least $q(Y-Dt)$ in (5).

For $2\le r<q$ use the [centered polynomial and split densities (8)–(10)](the-global-minimum-and-collisions-at-small-primes.md#centering-one-multiplicity-level). We detail the choice of cap because an error of order $Y/L$ would be too large. In each fiber with a strict multiplicity gap after the first $r$ positions, take their mean position modulo $q$ with multiplicity the gap. This gives a monic integral polynomial $B$ with unit constant coefficient, a nontorsion root, $d_B\le D/r$ and $H_B\le h/r$. Thus

~~~math
               E_B\ge Y+nh(1-1/r)-Dt.                               \tag{6}
~~~

Split the density of $U=G_1(X^q)$ at cap $b=n+D$, using the same rotation labels $f$ and multiplicities $m_f=\max f$ as in the linked construction. Use $\bar h_U$ for the total mean error and $\omega_i$ for the density of $U_i=G_i(X^q)$. Take the limits of vanishing auxiliary error and smoothing and average over cyclotomic embeddings as there. Put $w=\lfloor n/q^2\rfloor$ and $A_i=E_{G_i}(w)$. By the same block argument as (4), $A_i\gg d_i L$ since $H_{G_i}\le qt$ and $w\gg D/\sqrt t$. The width comparison in (4) applies from $w$ to $2n/q$ since $\ln(w/D)\gg L$. Thus the [saturated interval estimate (3)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#splitting-the-density-of-a-product) gives

~~~math
     \frac{n\bar h_U}{q}\ll
       \frac{E_U(b-d_U)+d_U}{qL}\ll \frac{A_1}{L}.                    \tag{7}
~~~

Indeed $d_U\le qD=o(n)$, $\ln((b-d_U)/d_U)\gg L$ and the shift count in each residue class modulo $q$ is at most $2n/q$.

The [quadratic comparison](the-global-minimum-and-collisions-at-small-primes.md#comparing-the-two-quadratic-forms) at this cap gives

~~~math
 \begin{aligned}
 E_G-E_B
    &\ge \frac1{2q}\left(\sum_i\|\omega_i\|_V^2-
                          \|\omega_r-\omega_{r+1}\|_V^2\right)
                   -O(D+A_1/L),
 \\ \frac{\|\omega_i\|_V^2}{2q}&\ll A_i,\qquad
 \frac1{2q}\sum_{i\ne r}\|\omega_i\|_V^2
                \ge\sum_{i\ne r}A_i-O(A_1/L).
 \end{aligned}                                                      \tag{8}
~~~

Here are the error terms. In summing over rotations of $B$, the coefficient on the mean error of a label is the single gap, at most $m_f$, so its cost after averaging is at most $n\bar h_U/q$. For the rotations of $G$ it costs at most $D\bar h_U$. The resultant subtraction costs $O(q^2Dt+qD\bar h_U)$, which is $O(D)$ since $\bar h_U\ll qY/n\ll qt$. For the upper norm estimate use the split inequality at $b-d_{U_i}$ and the width comparison as in (7), with additional terms $O(d_i(1+\bar h_U))$. For the last lower bound use the other split inequality at $qw$ and $E_{U_i}(qw)=qA_i$. The sum of the means over $i$ is at most $q\bar h_U$ by the multiplicities, so the cost after division by $q$ is at most $qw\bar h_U\le n\bar h_U/q$.

By (5) and (8) we have $E_B\ll Y$. Hence (6) implies $Y\gg nt$. Summing (3) for the first $r$ layers gives $rnt\le nqh+O(Y)+qDt$, whence $q-r\gg q$. The layers from $r+1$ through $q-1$ are identical cyclotomic polynomials, since over a root of unity at least $q-1$ preimages have the same order. Therefore $A_{r+1}\ll Y/q$ by (5). In expanding the square in (8), the cross term and the lost $r+1$ term cost $O(Y/\sqrt q)$. As $r\ge2$, the retained $A_1$ absorbs the error $O(A_1/L)$. By (6),

~~~math
        DL\ll (D-d_r)L\ll\sum_{i\ne r} A_i\ll \Gamma
~~~

since $d_r\le D/2$. We can henceforth assume injectivity on distinct nontorsion roots for every selected prime.

## A common estimate for the cuts

We give the interaction estimate used three times below. Take $M\le m$ of our primes. For each of them let $F_q=B_qR_q$ divide $G$, with $B_q$ containing a nontorsion root and with the power $q$ injective on the distinct roots of $B_q$. Assume that there is a common monic integral $J$ with unit constant term such that

~~~math
       R_q\mid J(X^q),\qquad \gcd(B_q,J(X^q)/R_q)=1,
       \qquad d_J\le MD,\qquad H_J\le 4MQt .
~~~

Suppose any $y$ occurs in the list of powered $B_q$ at most $k$ times, counting distinct primes. Set $Z=\sum_q E_{B_q}$. Then $Z\ge M(Y-Dt)$ by (3), and for an absolute $c_0>0$,

~~~math
 (1-O(\epsilon+MQD/n)) Z+c_0\sum_q E_{R_q}
 \ \le\ \sum_q E_{F_q}
      +O\left(MD+\sqrt{k Z(E_J+d_J)}+\frac{MD}{n}(E_J+d_J)\right).
                                                                         \tag{9}
~~~

We use the [variational bounds (10)–(11)](the-global-binary-minima-agree-to-first-order.md#bounding-the-total-interaction-at-the-cut), with $\mathcal B,\mathcal E$ the pairing and energy of the circle kernel $V(x)=-\ln|2\sin\pi x|$, and $\mu_P$ the sum of the Poisson measures of the folded roots. Optimize for $B_q$ at shift count $v=n-\lfloor\epsilon n\rfloor$, giving a density $\nu_q$ with potential error $\delta_q\ll E_{B_q}/n$ by (4). Put $\rho=\sum_q\pi_q\nu_q$ where $\pi_q$ pushes forward by multiplication by $q$ on the circle. Its mass is at most $MD$ and its density at most $Mn$ since $D\le\lfloor\epsilon n\rfloor$.

As in the [estimate for the pushed densities](the-global-binary-minima-agree-to-first-order.md#the-sum-of-the-pushed-densities), sort the powered $B_q$, with multiplicities retained, at shift scale $Mn$. At most $k$ sorted polynomials are nonconstant. Their variational upper bounds sum to $O(Z)$ by interleaving and sorting, since $4qMn\le 8n/t$, (4) controls the change in width, and the correction is $O(M^2DQt+MD)$. The potential of $\rho$ is at most the sum of their potentials plus $\sum_q q\delta_q$. Integration against $\rho$ therefore gives

~~~math
      \mathcal E(\rho)\ll \sqrt{k Z\mathcal E(\rho)}+Z+MDQZ/n,
        \qquad \mathcal E(\rho)\ll k Z .
~~~

Testing against $J$ at shift count $n$ gives

~~~math
 \sum_q\mathcal B(\nu_q,\mu_{J(X^q)})=\mathcal B(\rho,\mu_J)
     \ge -O\left(\sqrt{k Z(E_J+d_J)}+\frac{MD}{n}(E_J+d_J)\right).
~~~

By coprimality, the [folded resultant subtraction](the-global-binary-minima-agree-to-first-order.md#testing-the-common-layer) bounds the sum of the pairings against $J(X^q)/R_q$ from above by $O(M^2QDt+MQD Z/n)=O(MD+MQD Z/n)$. Test the variational bound for $F_q$ at $n$ with $\nu_q$ plus the optimizer for $R_q$ at $n-v$. This gives

~~~math
 E_{F_q}+D/2\ge E_{B_q}(v)+E_{R_q}(n-v)
                         +\mathcal B(\nu_q,\mu_{R_q})-D\delta_q .
~~~

Concavity retains at least $(1-\epsilon)E_{B_q}$, and (4) retains an absolute fraction of $E_{R_q}$. Summation proves (9). In each use $MQD/n=o(1)$ by (4) and $M\le m\ll Q/L$. Once $Z=O(MY)$ is proved, the term $MQD Z/n$ is $O(MD)$ since $MQY/n\le MQt=O(1)$. Giving the larger width to $B_q$ avoids an error proportional to $Y/L$.

## A bound on all the nontorsion factors

Write $S$ for the entire noncyclotomic part of $G$. By injectivity at nontorsion roots, the layers $G_{q,2},\ldots,G_{q,q-1}$ are identical and purely cyclotomic. Thus $E_{G_{q,2}}+d_{G_{q,2}}\ll Y/q$ by (5). Cut off $\gcd(G,G_{q,2}(X^q))$ and call the remaining divisor $F_q$. It contains $S$ and has at most one distinct preimage at each output because a surviving multiplicity must exceed the second largest. Every cyclotomic order in $F_q$ is prime to $q$, since otherwise at least $q-1$ preimages would have that order. Apply (9) to the original polynomial $G$, with $M=k=1$, $J=G_{q,2}$ and retained part $F_q$. The square root term costs $O(\sqrt{E_{F_q}Y/q})$. First absorb to get $E_{F_q}\ll Y$, then use (3) and (4) to obtain

~~~math
              E_{F_q}\le Y+O(\Gamma),\qquad
                      (D-d_{F_q})L\ll\Gamma .                       \tag{10}
~~~

Let $P_q$ be the polynomial obtained by powering $F_q$ by $q$ with multiplicities retained. Sort this list by multiplicity in descending order. As in the [common rank argument](the-global-binary-minima-agree-to-first-order.md#a-single-rank-across-the-different-primes), (4), (5) and (10) give a sum of excesses plus degrees of $O(mY)$ for the sorted list. Pick a rank $m^{1/8}\le j\le m^{1/6}$ at which the polynomial $J$ satisfies $j(E_J+d_J)\ll mY/\ln m$. Use

~~~math
              R_q=\gcd(F_q,J(X^q)),\qquad B_q=F_q/R_q .
~~~

Every $B_q$ contains a nontorsion root. Indeed fix a root of $S$ and among all its positive rational absolute logarithmic height ratios with other roots of $S$, including itself, maximize the $q$-adic valuation of the height of the varying root divided by the fixed height. The resulting $z$ has $z^q$ occurring for no other prime $q'$ on the list. Otherwise a competing root has height $q/q'$ times the height of $z$, contradicting maximality. Thus $z$ survives since $j>1$.

At any output, subtracting its multiplicity in $J$ and keeping the positive part leaves fewer than $j$ contributing primes. So (9) applies with $M=m$ and $k=j$. The square root term is $O(\sqrt{ZmY/\ln m})$. Since $\Gamma=o(Y)$, (10) and (3) imply first $Z=O(mY)$ and then $\sum_q E_{R_q}=o(mY)$.

Discard the $o(m)$ primes with $E_{R_q}\ge Y/2$. By (3), on every remaining prime $R_q$ is purely cyclotomic. Consequently **all of $S$** survives in $B_q$. In particular the polynomials obtained by raising $S$ to these prime powers, retaining multiplicities, have overlap at most $j$ at every root.

Each of these polynomials divides $G_{q,1}$. Their lcm has degree at least $(1-o(1))m d_S/j$. At $N=\lceil Y/t\rceil\le n$ the log volume of the first $N$ shifts of $G$ is at most $Nh+E_G\le 2Y+t$. Apply the [successive resultant bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) to get

~~~math
 \min\{N/Q,(1-o(1))m d_S/j\}\ll\sqrt m(D+Y/\ln Q)\ll\sqrt m Y/L.
~~~

The first entry is too large since $N/Q\ge Y/(tQ)$. Therefore

~~~math
                       d_S L\ll m^{-1/3}Y.                          \tag{11}
~~~

## A common cyclotomic polynomial

Keep the $M=(1-o(1))m$ remaining primes. Sort $P_q$ and, separately, $F_q$ from (10) in descending order of multiplicities. For ranks in $[M/3,2M/3]$ the first sorted list is purely cyclotomic by the overlap bound. Its polynomial at each such rank is exactly the cyclotomic part of the corresponding polynomial in the second list, since powering permutes each set of primitive roots of order prime to $q$.

Write the second sorted list as $T_i$. Every $T_i$ divides $G$ and contains $S$. As above the first sorted list has total excess $O(MY)$. For the second list sort at **total width** $n$. The [volume inequality for gcd and lcm](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) gives

~~~math
     \sum_i E_{T_i}(n-d_{T_i})\le\sum_q E_{F_q}+MDt
                              \le M(Y+O(\Gamma)).
~~~

Here the linear terms at width $n$ cancel by preservation of products and the correction is at most $D\sum_q H_{F_q}$. Each summand is at least $Y-Dt$ by minimality. Concavity bounds the cost of increasing the shift counts to $n$ by a factor $1+O(D/n)$. The total degree deficit is $O(M\Gamma/L)$ by (10) and product preservation. Consequently some middle rank has polynomials $A$ and $T=SA$ in the respective lists satisfying

~~~math
      E_A\ll Y,\qquad E_T\le Y+O(\Gamma),\qquad
                            (D-d_T)L\ll\Gamma .                       \tag{12}
~~~

Indeed apply averaging to the three nonnegative quantities $E_A/Y$, $(E_T-Y+Dt)/\Gamma$ and $(D-d_T)L/\Gamma$ on the middle ranks.

For each retained prime put $C_q=\gcd(T,F_q)=SA'_q$. As $`\mathop{\mathrm{lcm}}(T,F_q)`$ is a divisor of $G$ containing $S$, its excess at its fitting width is at least $Y-Dt$. Applying the same volume inequality to this pair, then concavity, (10) and (12), gives

~~~math
              E_{C_q}\le Y+O(\Gamma),\qquad
                       (D-d_{C_q})L\ll\Gamma .                        \tag{13}
~~~

For the degree use $d_{C_q}\ge d_T+d_{F_q}-D$. Each $A'_q$ divides $A$ and its orders are prime to $q$, so $A'_q\mid A(X^q)$. The quotient is coprime to $S$. Now apply (9) to $C_q$, with common $J=A$, retained part $S$, removed part $A'_q$ and $k=j$. We have $Z=M E_S\ge M(Y-Dt)$, and the square root term is $O(\sqrt{j ZY})$. Thus (13) gives first $Z=O(MY)$, then

~~~math
      \frac1M\sum_q E_{A'_q}\ll \Gamma+\sqrt{j/M}\,Y .
~~~

By (4) and (13), $`(D-d_S)L\ll\Gamma+\sqrt{j/M}\,Y`$. Combining with (11) gives $DL\ll D+Q^{-1/2}Y+m^{-1/3}Y$. Absorb $D$ and use $m\asymp t^{-1/12}/L$ to obtain $DL\ll t^{1/48}Y$.

## A second choice of the prime range

We now have $D\ll nt^{1+1/48}/L$. Repeat with $Q=t^{-1/2}/16$ and the same $\epsilon$. Here $4q^2 n\le 8n/t$, $4qmn\le 8n/t$ and $q^2 t\le1$. In the argument at (7), $w/D\gg t^{-1/48}$, so $\ln(w/D)\gg L$ as needed. Use $\lfloor t^{-1/100}\rfloor$ disjoint blocks for the bound $A_i\gg d_iL$, since $qt\ll\sqrt t$. The mean and resultant errors in (8) still satisfy $q^2Dt+qD\bar h_U=O(D)$. These checks give the same alternative of $DL\ll\Gamma$ or injectivity. The proof of (9) and (10) only needs the width bounds just checked, $MQD/n=o(1)$ and $MQt=O(1)$.

In the common rank argument choose $2\le j\le J_0$ for a sufficiently large absolute constant $J_0$. The bound on the sum over ranks gives $j(E_J+d_J)\ll mY/\ln J_0$ with an absolute constant by harmonic averaging. Thus the square root term in (9) is $O(\sqrt{ZmY/\ln J_0})$. The other error involving $J$ is $O((mD/n)mY)=o(mY)$. We obtain $Z=O(mY)$ and

~~~math
           c_0\sum_q E_{R_q}\le O(mY/\sqrt{\ln J_0})+o(mY).
~~~

Choose $J_0$ large enough that $\sum_q E_{R_q}\le mY/8$ eventually. After discarding the primes with $E_{R_q}\ge Y/2$ there remain $M\ge 3m/4$. This constant proportion suffices in both subsequent estimates. In (11) the first entry still exceeds the upper bound since $1/(tQ)\gg t^{-1/2}$ and $\sqrt m\ll t^{-1/4}$. We get $d_S L\ll jY/\sqrt m\ll Y/\sqrt m$. The middle ranks of the retained list still exceed $j$, and (12)–(13) and the last application of (9) give $(D-d_S)L\ll\Gamma+Y/\sqrt m$. Thus in either alternative

~~~math
        DL\ll D+Y/\sqrt m\ll D+Yt^{1/4}\sqrt L .
~~~

Absorption proves (1).

## Summing over widths

For each fixed $P$ its score is nonincreasing by concavity. Hence $t(n)$ is nonincreasing. By the width comparison in (4) from $n$ to $2n$ we have $E_G(2n)\le Y+O(Y/L)$. Testing $G$ there gives

~~~math
        t(2n)\le h+\left(\tfrac12+O(1/L)\right)Y/n,
              \qquad Y/n\le 3(t(n)-t(2n))
~~~

for sufficiently small $t$. At $n=2^j$, (1) bounds the summand of (2) by a constant times

~~~math
    t_j^{1/4-c-1}(t_j-t_{j+1})
       \le \int_{t_{j+1}}^{t_j} u^{1/4-c-1}\,du .
~~~

This proves (2). For example the generating function with coefficients $D_j/(2^j t_j)$ has a finite Abel limit even if $t_j\to0$. The remaining question concerns the excess itself. For a positive limit of $t_j$ it would suffice to prove summability of $Y_j/(2^j t_j)$, where $Y_j$ is the excess parameter of the minimizer. Indeed if $t_j\to0$, testing the minimizer from the next width back at $n=2^j$ gives $t_j-t_{j+1}\ll Y_{j+1}/2^{j+1}$ by monotonicity of the excess and $D_{j+1}=o(n)$. Summability would force $\sum_j\ln(t_j/t_{j+1})<\infty$, a contradiction. The degree estimate (1) gives no upper bound for the excess in terms of the degree. The [last coordinate formula](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#recovering-the-ordinary-binary-minimum) relates the corresponding series to ordinary binary counts.
