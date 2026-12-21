# A cube root bound for the degree of a near minimizer

## A bound with the actual error in the minimum

For a monic integer polynomial $P$ with unit constant term write $d_P=\deg P$, $H_P=\ln M(P)$ and let $E_P(v)$ be the log volume of its first $v$ coefficient shifts minus $vH_P$. Use $E_P=E_P(n)$ and $E_1(v)=0$. At width $n$ put

~~~math
          t_n=\min_P\left(H_P+\frac{E_P(n-d_P)}{n-d_P}\right)
~~~

over $d_P<n$ with at least one nontorsion root. Include products and repetitions. For any candidate $G$ put

~~~math
  D=d_G,\quad h=H_G,\quad t=h+\frac{E_G(n-D)}{n-D},\qquad
  Y=n(t-h),\quad \Delta=n(t-t_n).
~~~

**Theorem.** For sufficiently small $t$, set

~~~math
   \Lambda=\ln(n/D),\qquad \sigma=h+\frac{t-h}{\Lambda},\qquad
                     L=\ln(1/\sigma).
~~~

With absolute constants,

~~~math
       \boxed{\displaystyle D L\ll \Delta+\sigma^{1/3}Y .}            \tag{1}
~~~

In particular every exact minimizer satisfies

~~~math
             D\ln(1/t_n)\ll t_n^{1/3} n(t_n-h).
~~~

This strengthens the [fourth root estimate](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#minimizing-over-all-fitting-shifts). The change of exponent comes from choosing the number of primes after measuring the excess per degree. The proof also uses the actual multiplicities in the rotation estimate. A bound by the maximum multiplicity at every level would give too large an error.

## Parameters for the proof

We use the notation of the [earlier proof](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#starting-estimates) and specify all changes to the estimates. Its starting block argument applies to $G$ without minimality, giving $D\ll nt$, $E_G\le Y$ and $D\ln(1/t)\ll Y$. Thus

~~~math
   t/\Lambda\le\sigma\le t,\qquad
   \ln(1/t)\le L\le\ln(1/t)+\ln\Lambda\le(1+o(1))\Lambda.
~~~

For $P\mid G$, blocks of $d_P$ powers repeated $\lfloor \sigma^{-1/6}\rfloor$ times give $E_P\gg d_P L$, since the log measure is at most $\sigma$. These blocks fit even within $n\sqrt\sigma$. For $n\sqrt\sigma\le a\le b\le n/\sigma^2$ the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_P(b)\ll E_P(a)$ because $\ln(a/D)\gg\Lambda$. At a shift count $v\asymp n$ the potential error of the optimizing density satisfies

~~~math
          \delta_P\ll E_P/(n\Lambda)                                  \tag{2}
~~~

by the saturated interval bound (6) there. Zero polynomials are never used and the constant one has zero excess and error.

For every candidate $P$ of degree at most $D$, testing the minimum gives

~~~math
            E_P\ge n(t-H_P)-Dt-\Delta .                              \tag{3}
~~~

It suffices to prove (1) along sequences with $\Delta=o(Y)$, since $DL\ll Y$ already and any unbounded ratio in (1) would require $\Delta=o(Y)$. Put $z=DL/Y$, so $z\ll1$, and use the prime range

~~~math
   Q=cL\min\{(z\sigma)^{-1/2},\sigma^{-2/3}\},\qquad
    Q\le q\le 4Q,\qquad m=\#\{q\}\asymp Q/L.                          \tag{4}
~~~

Here $c>0$ is a sufficiently small absolute constant. For each fixed $c$ we have $\ln Q\asymp L$ with absolute comparison constants eventually. This convention applies throughout, with all constants independent of $c$ once the widths are sufficiently large. The elementary prime bounds are as in the earlier proof. In particular,

~~~math
    mQD\sigma\ll c^2Y,\qquad
    mQD/(n\Lambda)\ll c^2,\qquad
    Q\sigma=o(1),\qquad qD/n\le e^{-(1/3-o(1))\Lambda}.              \tag{5}
~~~

The second inequality uses $Y/(n\Lambda)\le\sigma$. All the enlarged shift counts $4q^2n,4qmn$ fit below $n/\sigma^2$.

## The rotation estimate with a separate width for each layer

Let $G_i=G_{q,i}$ put at each nonzero output the $`i`$th largest multiplicity in $G$ among its $q$ preimages, zeros included. Put $d_i=d_{G_i}$. Then

~~~math
    \sum_i d_i=D,\qquad \sum_i H_{G_i}=qh,\qquad
    \sum_i E_{G_i}(2qn)\le E_G(4q^2n)+Dqh\ll Y                       \tag{6}
~~~

by [interleaving (5)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials). Define

~~~math
                    \Gamma=\Delta+D+Y/\sqrt Q=o(Y).
~~~

We prove that either $DL\ll\Gamma$ or every selected $q$ acts injectively on the distinct nontorsion roots of $G$.

Let $r$ be the maximum number of distinct nontorsion roots in a fiber for one $q$. If $r=q$, (3) summed over the layers gives at least $q(Y-Dt-\Delta)$ in (6), impossible. For $2\le r<q$ take the centered polynomial $B$ and split densities at cap $n+D$ from the [first layer argument](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#keeping-the-cost-of-the-first-powered-layer). We have $H_B\le h/r$ and

~~~math
                 E_B\ge Y+nh/2-Dt-\Delta.                            \tag{7}
~~~

Put $U_i=G_i(X^q)$, $U=U_1$, $A_i=E_{G_i}(\lfloor n/q\rfloor)$ and use $\omega_i$ for the split density of $U_i$ with circle energy $`\|\omega_i\|_V^2`$. Since $\ln(n/(qD))\gg\Lambda$, the total mean error satisfies

~~~math
                  n\bar h_U/q\ll A_1/\Lambda,\qquad
                     \bar h_U\ll q\sigma .                           \tag{8}
~~~

Indeed split the shifts of $U$ into residue classes and use the saturated interval bound with cap $n+D$, as in (7) of the earlier proof. We have $A_i\gg d_i L$ by the same block argument with $\lfloor\sigma^{-1/6}\rfloor$ blocks, since $qh\ll L\sigma^{1/3}$ and $n/q\gg D\sigma^{-1/6}$. The split upper bound gives $`\|\omega_i\|_V^2/(2q)\ll A_i`$ by concavity.

There are two changes to the lower bound in [the quadratic comparison](the-global-minimum-and-collisions-at-small-primes.md#comparing-the-two-quadratic-forms).

* For multiplicity labels $f,g$, write $s_i(f)$ for their sorted entries, $\delta_f=s_r(f)-s_{r+1}(f)$ and $c_f$ for the vector with the gap at the mean position of the first $r$ entries, zero elsewhere. In the subtraction, the coefficient

~~~math
 e_{fg}=\sum_i s_i(f)s_i(g)-\delta_f\delta_g-f\cdot g+c_f\cdot c_g
~~~

satisfies $e_{ff}=0$ and $0\le e_{fg}\le\sum_i s_i(f)s_i(g)$. The lower bound is the top-set intersection estimate (8) of the linked proof, and the upper bound uses $c_f\cdot c_g\le\delta_f\delta_g$. After averaging over embeddings, the log norm of each nonzero resultant has favorable sign. Sum the remaining positive terms with this upper bound as in the [all-level estimate (7)](counting-sender-and-receiver-patterns-at-a-global-minimum.md#splitting-the-common-density). After division by $q$, the cost is at most a constant times

~~~math
       \frac1q\sum_i d_{U_i}(H_{U_i}+\bar h_{U_i})
              \le D(qh+\bar h_U)=O(D).
~~~

Indeed $d_{U_i}=qd_i$, $H_{U_i}=H_{G_i}$ and $\bar h_{U_i}\le\bar h_U$.

* Keep the first layer at $\lfloor n/q\rfloor$ and test each other nonconstant layer at $w_i=d_i\lfloor\sigma^{-1/6}\rfloor$. The [split upper bound for a subproduct](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#estimates-for-subproducts) gives

~~~math
  \frac{\|\omega_i\|_V^2}{2q}\ge E_{G_i}(w_i)-w_i\bar h_{U_i}
~~~

by testing at $qw_i$. At the first layer the mean cost is $O(A_1/\Lambda)$. On the remaining layers it totals $O(D\sigma^{-1/6}q\sigma)=o(D)$, while the disjoint blocks give $E_{G_i}(w_i)\gg d_iL$. This avoids any condition on $q^2D/n$.

The averaged mean costs in testing $G$ and $B$ are still $O(D\bar h_U+n\bar h_U/q)=O(D+A_1/\Lambda)$. In particular

~~~math
      E_G-E_B\ge
            \frac1{2q}\left(\sum_i\|\omega_i\|_V^2-
                           \|\omega_r-\omega_{r+1}\|_V^2\right)
                             -O(D+A_1/\Lambda).
~~~

First $E_B\ll Y$ by (6), so (7) forces $Y\gg nt$. Summing (3) over the first $r$ layers then gives $q-r\gg q$. As in the earlier proof the layers from $r+1$ to $q-1$ are identical cyclotomic polynomials, hence $A_{r+1}\ll Y/q$. The cross term and the lost $r+1$ term cost $O(Y/\sqrt q)$. The first layer survives since $r\ge2$, absorbing the $A_1/\Lambda$ error. The other retained layers give the degree estimate above. Thus

~~~math
               DL\ll (D-d_r)L\ll E_G-E_B+D+Y/\sqrt q
                                   \ll\Gamma .                       \tag{9}
~~~

Here $d_r\le D/2$. This proves the alternative.

## Different errors for the two kinds of cut

Assume now injectivity for all selected primes. Use the [common estimate for the cuts](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#a-common-estimate-for-the-cuts). We detail how to apply it when $Q^2t$ may be large. At $M\le m$ primes let $F_q=B_qR_q$ divide $G$, with $B_q$ containing a nontorsion root and injective on powering by $q$. Suppose the powered $B_q$ have overlap at most $k$ at any root, counting distinct primes. Let $J$ be a common monic integral polynomial with unit constant coefficient satisfying

~~~math
       R_q\mid J(X^q),\qquad \gcd(B_q,J(X^q)/R_q)=1,\qquad
                      d_J\le MD,\quad H_J\le4MQh .
~~~

Write $Z=\sum_q E_{B_q}\ge M(Y-Dt-\Delta)$ by (3) and $W=E_J+d_J$. For an absolute $c_0>0$ we have

~~~math
 \begin{aligned}
 (1-O(\sqrt\sigma)) Z+c_0\sum_q E_{R_q}
   \le {}&\sum_q E_{F_q}
      +O\left(MD+\sqrt{k ZW}+\frac{MD}{n}W\right)
       \\ &+O\left(MD H_J + M Qd_J h +\frac{Qd_J Z}{n\Lambda}\right).
 \end{aligned}                                                       \tag{10}
~~~

To verify this, assign $\lfloor n\sqrt\sigma\rfloor$ shifts to $R_q$ and the remaining shifts to $B_q$. The width comparison above retains an absolute fraction of $E_{R_q}$, and concavity retains $(1-O(\sqrt\sigma))E_{B_q}$. The optimizer $\nu_q$ for $B_q$ has error $\delta_q\ll E_{B_q}/(n\Lambda)$ by (2). In the estimate of the energy of $\rho=\sum_q\pi_q\nu_q$, with $\pi_q$ pushforward by multiplication by $q$ on the circle, sorting the powered list at scale $Mn$ costs $O(M^2QD h+MD)=O(MY)$ by (5). The pushed potential errors after integration cost $O(MDQZ/(n\Lambda))=O(Z)$. Thus the energy is $O(kZ)$ by the same quadratic inequality. Testing $J$ at $n$ gives the two terms involving $W$. For each $q$, the folded resultant estimate against $J(X^q)/R_q$ costs at most

~~~math
                    D H_J+4Qd_J(h+\delta_q).
~~~

Summing gives exactly the second error line in (10). The remaining cross term is bounded below by $-D\delta_q$ per prime, absorbed since $D/n\ll\sqrt\sigma$.

For $J$ cyclotomic with $d_J\le D$, the last line of (10) costs $O(MD)+O(QD Z/(n\Lambda))$, with $QD/(n\Lambda)=o(1)$. Once $Z=O(MY)$ it is $O(MD)$ since $Y/(n\Lambda)\le\sigma$ and $Q\sigma=o(1)$. For general $J$ it costs $O(c^2(MY+Z))$ by (5). We will only need the second bound to retain a fixed fraction of the primes.

## Extracting the nontorsion part

In the notation of the [two cuts](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#a-bound-on-all-the-nontorsion-factors) let $S$ be the full noncyclotomic part of $G$. For each prime use $J=G_{q,2}$, a cyclotomic polynomial with $W\ll Y/q$ by (6) and the identical layers $2,\ldots,q-1$. Apply (10) to $G$ with $M=k=1$, retaining $F_q=G/\gcd(G,J(X^q))$. This contains $S$, has injective powering, and all its cyclotomic orders are prime to $q$. We get first $E_{F_q}=O(Y)$ and then

~~~math
             E_{F_q}\le Y+O(\Gamma),\quad (D-d_{F_q})L\ll\Gamma,      \tag{11}
~~~

using (3) and $\sqrt\sigma\ll Q^{-1/2}$.

Write $P_q$ for $F_q$ powered by $q$ with multiplicities retained. Sort these polynomials in descending order of multiplicities. The sum of excesses and degrees of the sorted list is $O(mY)$ by interleaving, the width comparison and the sorting correction $O(m^2QDh)$ in (5). For a large fixed $J_0$ choose a rank $2\le j\le J_0$ with $jW\ll mY/\ln J_0$ for the polynomial $J$ at this rank. This is harmonic averaging. Set $R_q=\gcd(F_q,J(X^q))$ and $B_q=F_q/R_q$. Each $B_q$ has a nontorsion root by [maximizing a height ratio valuation](the-global-binary-minima-agree-to-first-order.md#one-sparse-output-at-every-prime) among roots of $S$. Its powered polynomial has multiplicities given by subtracting the common threshold in $J$ from those of $P_q$ and taking positive parts. Hence $k=j$ suffices.

Use (10) with $M=m$. The term $(mD/n)W$ is $o(mY)$ by (5). For small enough $c$, absorption first gives $Z\ll mY$ by (11), uniformly in $J_0$. By (3) and (11),

~~~math
           c_0\sum_q E_{R_q}
             \le O\left(c^2+(\ln J_0)^{-1/2}\right)mY+o(mY).
~~~

Take $c$ sufficiently small and $J_0$ sufficiently large to obtain $\sum_q E_{R_q}\le mY/8$. Discard primes with $E_{R_q}\ge Y/2$. This retains $M\ge 3m/4$ primes and (3) forces every retained $R_q$ to be purely cyclotomic. Thus the powered copies of $S$ at the retained primes have overlap at most $J_0$.

Use $N=\lceil Y/\sigma\rceil\le 1+nt/\sigma$. The log volume of the first $N$ shifts of $G$ is $O(Y)$ since $Nh\le Y+h$, the excess is nondecreasing, and $N\le n/\sigma^2$ is in range of the width comparison when $N>n$. The [successive resultant bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives

~~~math
       \min\{N/Q,Md_S/J_0\}\ll\sqrt m Y/L .
~~~

Its implied constant is independent of $c,J_0$. Since $Q\le cL\sigma^{-2/3}$, the ratio of $N/Q$ to the right side is at least a constant times $L^{3/2}/(\sigma Q^{3/2})\ge c^{-3/2}$. Decrease $c$ if necessary at the start. This proves $d_S L\ll Y/\sqrt m$.

## The remaining degree and the choice of scale

Use the [common cyclotomic polynomial construction](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#a-common-cyclotomic-polynomial) on the retained list. Here are the estimates with the new errors. Sort $P_q$ and $F_q$ separately. In the middle third of the ranks, the first sorted polynomial is exactly the cyclotomic part of the second, since the nontorsion overlap is bounded and powering preserves the cyclotomic part of each $F_q$. The first list has total excess $O(MY)$ by (5), (6), (11) and sorting. The second sorted list consists of divisors of $G$ containing $S$. At total width $n$ their fitting excesses sum to at most $M(Y+O(\Gamma))$ by (11) and the degree correction $MDh$. Each fitting excess is at least $Y-Dt-\Delta$. Changing to shift count $n$ costs at most a factor $1+O(D/n)$ by concavity. Their total degree deficit is $O(M\Gamma/L)$. By averaging, some middle rank therefore gives $A,SA$ with

~~~math
               E_A\ll Y,\qquad E_{SA}\le Y+O(\Gamma),
                            \qquad (D-d_{SA})L\ll\Gamma .
~~~

The gcd $C_q=\gcd(SA,F_q)=SA'_q$ has the same last two bounds by the volume inequality for gcd and lcm at total width $n$, using the lower bound $Y-Dt-\Delta$ for the fitting excess of the lcm. This lcm still divides $G$ and contains $S$. Each $A'_q$ divides $A(X^q)$ since its orders are prime to $q$. Use (10) on the $C_q$ with $B_q=S$, $R_q=A'_q$, $J=A$ and $k=J_0$. The sharper cyclotomic estimate after (10) now applies. We obtain first $Z=O(MY)$ and then

~~~math
          (D-d_S)L\ll\Gamma+\frac1M\sum_q E_{A'_q}
                          \ll\Gamma+Y/\sqrt m .
~~~

Thus in this case and also in (9), $DL\ll D+\Delta+Y/\sqrt m$. Absorbing $D$ gives by (4)

~~~math
          z\ll \Delta/Y+(z\sigma)^{1/4}+\sigma^{1/3}.
~~~

If the middle term dominates, $z^{3/4}\ll\sigma^{1/4}$. This proves (1) in all cases.

## The endpoint in the series

For exact minimizers $G_n$ use $D_n=d_{G_n}$. At all widths and for every fixed $\eta>0$,

~~~math
 \boxed{\displaystyle
    \sum_{n\ge3}
      \frac{D_n}{n^2 t_n^{4/3}
            (1+\ln(1+|\ln t_n|))^{1+\eta}}<\infty .}                 \tag{12}
~~~

Indeed if $t_n$ has positive limit this follows from the [dimension estimate (2)](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#recovering-the-ordinary-binary-minimum). Otherwise put $l_n=\ln(1/t_n)$. The [last shift comparison (3)–(5)](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#the-cost-of-changing-the-minimizer) gives $Y/(n^2 t_n)\ll l_{n+1}-l_n=O(1/n)$ at $G_n$. Use (1) with $\Delta=0$ and $\sigma\le t_n$ to bound the summand by

~~~math
                 O\left(\frac{l_{n+1}-l_n}{l_n(\ln l_n)^{1+\eta}}\right).
~~~

The integral test gives (12). In particular the projection dimension has a finite sum after any fixed power normalization $t_n^{-a}$ with $a<4/3$.

The corresponding sum for the deficit of the last coordinate remains open. At this endpoint it would suffice to show that the ratio of that deficit $u_n-v_n$ to $D_n/n$ grows more slowly than $t_n^{-1/3}\ln(1/t_n)$ along even one subsequence if $t_n\to0$. Indeed (1) and the last shift comparison force the opposite lower bound at every sufficiently late index in that case.
