# A quadratic comparison through larger stride changes

Use the [fixed cutoff test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts) at $B=2^n$, with $\lambda=(\ln2)/150$. One binary word of length $m$ supplies every residue list for every stride through $r$. Each list starts at weight one and continues with powers of the same multiplier. Write $`S_r(m)`$ for the natural log of the number of different arrays and put $`D_r(m)=2S_r(m)-S_r(2m)`$. A pass at $r$ means $`S_r(B)\le\lambda B`$. The prime is in $(2^{B^3},2^{B^6}]$ and the multiplier has order at least $`\lceil\log_2 p\rceil`$.

## Finite consequences

Let $`t=T_n`$ be the largest passing stride over all inputs, $`n^+=n+\lceil10\log_2(n+2)\rceil`$ and $`K=T_{n^+}-t+1`$. Use $`P_n(j)`$ for the maximum of $`D_1(B)/S_1(B)`$ among inputs passing at $t-j$.

**Theorem.** Fix $`0<\eta<1/6`$. Suppose $t$ tends to infinity, $j\ge0$ is an integer, and

~~~math
                K+j\le t^{2/3-\eta},\qquad
                n(K+j)\le t^{1+\eta/4000}.                          \tag{1}
~~~

Then

~~~math
 \boxed{\displaystyle
       (1-o(1))\frac j{t^2}\le P_n(j)\ll_\eta\frac{K+j}{t^2}.}       \tag{2}
~~~

For every input passing at $r=t-j$ the [comparison on dyadic intervals](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#a-comparison-using-only-counts-at-the-same-prime) holds as well. With at most $`O_\eta(1)`$ exceptional indices $`0\le k<\lfloor\log_2 t\rfloor`$,

~~~math
              D_r(m)\asymp_\eta r^2 D_1(B)
                       \quad (2^kB\le m<2^{k+1}B).                   \tag{3}
~~~

The upper bound holds at every one of these lengths. For $K+j\le t^{1/2-\eta}$ the [previous theorem](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#the-individual-input) already gives both conclusions independently of $n$.

In particular suppose uniform exponential growth fails, so $`T_n\to\infty`$. On a set of indices of natural density one, for any fixed $\gamma>0$,

~~~math
       \boxed{\displaystyle
             t\le n^{3-\gamma}\quad\Longrightarrow\quad
                           P_n(K)\asymp_\gamma K/t^2 .}              \tag{4}
~~~

Indeed [summing the log increments](the-two-block-loss-up-to-logarithmic-factors.md#from-the-estimate-to-the-two-counts) gives $K\le1+(t/n)\ln^4 n$ on one such set. When $K=1$ use the previous theorem. Otherwise $\ln n=O(\ln t)$ and $t/n\le t^{2/3-2\eta}$ for some fixed $`0<\eta<1/6`$ if $`0<\gamma<3`$. Thus (1) holds with $j=K$. For $\gamma\ge3$ the implication is eventually vacuous. This leaves the fastest scale $t=n^{3+o(1)}$ outside the density-one conclusion. Even a comparison on every scale would still leave the question whether these counts can occur as $t$ tends to infinity.

## An estimate on an individual input

For the proof let $t$ now denote any passing stride tending to infinity. Let $H$ be the log Mahler measure of the [irreducible lift](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input), and $`h_B`$ the least positive log measure of a unit through degree $B$. Write

~~~math
         \Delta=S_t(B)-BtH,\qquad M=\max(1,t\Delta/B).
~~~

For fixed $`0<\delta<1/6000`$ assume

~~~math
    h_B\ge 3\lambda/(4t),\qquad M\le t^{2/3-1000\delta},
                       \qquad nM\le t^{1+\delta}.                   \tag{5}
~~~

We will prove

~~~math
 \boxed{\displaystyle
        \Delta\asymp_\delta t^2(S_1(B)-BH)
                         \asymp_\delta t^2D_1(B).}                  \tag{6}
~~~

It suffices to consider $M\ge t^{1/3}$. Smaller values are covered by the previous theorem.

Use the [fixed fraction of the strides and the circle estimates (3)–(5)](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#passing-to-a-smaller-fixed-fraction-of-the-strides). We recall the setup to specify the required uniformity. Write the lift as $P(X^e)$ after removing full substitutions. The degree $d$ of $P$ is preserved by taking any prime exponent. For an integral unit polynomial $F$ let $`d_F=\deg F`$, $`H_F=\ln M(F)`$ and $`J_F(v)`$ be the log covolume of the first $v$ coefficient shifts less $`v H_F`$. Here $M(F)$ denotes Mahler measure. For a sufficiently large fixed power of two $a$, put

~~~math
 \begin{gathered}
      s=\lfloor t/a\rfloor,\qquad L=\lceil B/(ea)\rceil,\qquad
      Q=\prod_{i\le s}P(X^i),\quad D_0=\Delta/e,
      \\ w=Ls^9,\qquad W=Ls^{11}t^8,\qquad
      L_F=J_F(W)+d_F,\qquad X=s^2 J_P(w).
 \end{gathered}
~~~

The [lattice comparison](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants) yields a multiple $G=QNC$, where $N$ is entirely nontorsion and $C$ cyclotomic, with

~~~math
          D:=d_G\le L_G\ll D_0,\qquad
             H_N\ll M/t,\qquad H_N/h_B\ll M .                      \tag{7}
~~~

Indeed the earlier argument uses only $`D_0/L\ll M/t`$ and $\ln(t/M)\gg\ln t$ here. Increasing $W$ by $t^8$ costs an absolute factor by width comparison. We have $\ln W\ll n$ by $ed t^2\ll\Delta\le B$.

Assume for a contradiction that $`D_0=o(X)`$ along a sequence. Bounds written with $\ll$ on signed pairings are one-sided unless absolute values are shown. Use the kernel $`-\ln|1-e^{2\pi i x}|`$ in turns with pairing $\mathcal B$ and squared norm $\mathcal B(f,f)$. Let $`f_q`$ denote pushforward by $q$ and $`q^* f(x)=q f(qx)`$. Write $`\mu_F`$ for the sum of Poisson measures at the folded roots and $`\nu_F`$ for the optimizer at $W$, of mass $`d_F`$, cap $`W+d_F`$ and potential error $`\delta_F\ll L_F/W`$. For a nonnegative test $g$,

~~~math
    -\|g\|_1\delta_F\le\mathcal B(\mu_F-\nu_F,g)
                              \le\|g\|_\infty\delta_F .
~~~

Use $`\nu,\delta_P`$ for $P$ at $w$. By the same estimates,

~~~math
 \begin{gathered}
     A=\|\nu\|^2\sim 2X/s^2,\qquad
     \xi=d(H+\delta_P)\ll A t^{-4/3},\qquad A\gg d t^{1/3}\ln t,
     \\ \rho_j=\sum_{i\le j}i^*\nu,\qquad
     \|\rho_s\|^2+L_Q+L_{NC}\ll X .
 \end{gathered}                                                       \tag{8}
~~~

## Two ranges of primes

Put $Y=X t^{1/3-495\delta}$. By the [separation and middle layer estimates (6)–(7)](the-two-block-loss-up-to-logarithmic-factors.md#separating-the-factors-only-to-the-accuracy-needed), we have $`L_N+L_C\ll Y`$. To verify the parameters, use the averaging range $T=t/\sqrt M$. Then $n/T\le t^\delta/\sqrt M$ and

~~~math
          TDM/t+nDM\ln^2(t)/T\ll D\sqrt M\, t^{2\delta}\ll Y.
~~~

The diagonal and auxiliary errors there are absorbable since $n\ln^2(t)/T=o(1)$.

Fix a finite list of primes $l\ge5$, to be specified at the end. For each $l$ let $`C'_l`$ have multiplicity at order $i$ equal to that of $C$ at $li$. Among the middle layers of $NC$ at $l$ we can choose $`R_l=N_l C'_l`$ with

~~~math
      L_{R_l}\ll X/l,\qquad L_{N_l}\ll Y/l,\qquad
      d_{N_l}\le 2D/l,\qquad H_{N_l}\le 2H_N.
~~~

The constants here are absolute. This follows by averaging the two interleaving bounds as in the cited proof, using $`l D H_N=o(X)`$ for fixed $l$. Below $F$ runs over $N$ and these finitely many $`N_l`$.

Use primes $q$ and $r$ in the respective ranges

~~~math
 \begin{aligned}
    t^{1/3+100\delta}\le q&\le t^{1/3+101\delta},
    \\ t^{2/3-104\delta}\le r&\le t^{2/3-103\delta}.
 \end{aligned}                                                       \tag{9}
~~~

Partition each into intervals $[U,2U)$ and $[V,2V)$ respectively, starting from the lower endpoint and dropping a possible last incomplete interval. Endpoints can be assigned to just one interval. There are $O(\ln^2 t)$ pairs of intervals. In each pair

~~~math
                  t^{1-4\delta}\le UV\le t^{1-2\delta}.
~~~

We refer to such a pair as one rectangle. Call an irreducible full at a prime $p$ if it is a polynomial in $X^p$.

For each $F$ use the [compression estimate for every partition](compressing-nonfull-fibers-without-a-measure-floor.md#a-bound-for-an-arbitrary-list-of-primes) in the $q$ interval with exclusion fraction $t^{-\delta}$. In the nonfull part at $q$, let $`B_q(F)`$ be the product of factors removed before transferring their powered multiplicities. Make the additional exclusions needed for

~~~math
         d_{B_q(F)}\le D t^\delta/U,\qquad
                H_{B_q(F)}/h_B\le M t^\delta/U .                    \tag{10}
~~~

By the [conditional entropy estimate (4)](compressing-nonfull-fibers-before-averaging-prime-powers.md#summing-the-transfers) they number $O(U t^{-\delta}\ln t)$. For the $r$ interval discard $O(M\ln t)=o(V/\ln t)$ primes by the [labelled edge argument](many-distinct-factors-in-a-short-common-collision.md#the-primes-with-collisions-outside-full-substitutions), so that the distinct nonfull roots have distinct $`r`$th powers and different retained $r$ give disjoint powered images of the roots of $F$. Take simultaneous exclusions for our fixed list of polynomials. Both prime ranges lose a vanishing proportion in every interval.

For each rectangle and each irreducible factor of any $F$, count its full primes among the retained primes in the two intervals. If **both counts are below 16**, omit all pairs $(q,r)$ full for this factor from the rectangle. This omits $O(M)$ pairs in total per rectangle, with implied constant allowed to depend on the finite list. Use $\mathcal A$ for the remaining pairs over all rectangles. Then

~~~math
 \chi=\sum_{(q,r)\in\mathcal A}(qr)^*\rho_{\lfloor s/(qr)\rfloor}
           =\sum_{i\le s} b_i i^*\nu ,
     \qquad b_i=\#\{(q,r)\in\mathcal A:qr\mid i\}.
~~~

These weights are bounded by an absolute constant, since all primes are larger than $t^{1/3}$. Moreover

~~~math
                 \sum_{(q,r)\in\mathcal A}\frac1{qr}\to c_\delta>0.
~~~

Indeed without exclusions the sum is a product of two sums of reciprocal primes with limits given by the logarithms of the two exponent ratios in (9). Dropping the final intervals loses $O(1/\ln t)$, and the additional pair exclusions cost $O(M\ln^2(t)t^{-1+4\delta})=o(1)$.

The [harmonic test calculation](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#a-harmonic-sum-of-tests) now gives

~~~math
      \mathcal B(\mu_{NC},\chi)\le -c_0 X,\qquad \|\chi\|^2\ll X      \tag{11}
~~~

for some $`c_0>0`$ depending only on $\delta$. To detail the change, for fixed positive $u,v$ with $\gcd(u,v)=1$ we have

~~~math
     \frac2{s^2}\sum_{k\le s/\max(u,v)} k b_{kv}
                      \longrightarrow\frac{c_\delta}{\max(u,v)^2}.
~~~

Eventually every $qr$ is coprime to $v$ and the error from summing multiples of $qr$ is $O(s)$ per pair. There are $O(t^{1-2\delta})$ pairs. For the tail of the reduced ratios the cited argument needs only bounded nonnegative weights and (8), including the prime rotation bound. Thus
$`\mathcal B(\rho_s,\chi)\ge(c_\delta(1-1/\sqrt8)-o(1))s^2 A/2`$.
The lower replacement error for $`\mu_Q`$ is $`O(Ds\delta_P)`$ and the upper pairing of $`\mu_G`$ is $`O(\sqrt{X L_G}+L_G)`$ since the cap of $\chi$ is $O(W)$, proving (11).

## The part nonfull at the first prime

We prove that for each $F$ in the fixed list, and $l=1$ or any fixed prime on the list,

~~~math
                         |\mathcal B(\mu_F,\chi_l)|=o(X).            \tag{12}
~~~

Work in a single rectangle, with a bound saving a fixed power of $t$. Write $J=\lfloor s/(UV)\rfloor\le t^{4\delta}$ and for each $j\le J$ set $`f=(j^*\nu)_l`$. Thus $`f=g(j/g)^*\nu_{l/g}`$ with $g=\gcd(j,l)$, $`\|f\|^2\le l j A`$ and cap at most $j(w+d)$. The pairing for this $j$ sums

~~~math
               \mathcal B((\mu_F)_{qr},f)
               \quad ((q,r)\in\mathcal A,\ qrj\le s).
~~~

Here $l$ is coprime to $qr$, so the pushing operation commutes with those pullbacks.

Write $`F=E_q(X^q)U_q`$ with all full irreducibles at $q$ in the first factor. For $`U_q`$ the compression estimate gives replacement densities with pushes $`v_q`$ satisfying

~~~math
     \sum_I\left\|\sum_{q\in I}v_q\right\|^2
       \ll Z:=U Y+U^3 D M/t+nDM t^{2\delta}/U
       \ll U^2 X t^{-80\delta}                                      \tag{13}
~~~

for every partition of any subset of the retained primes. Indeed use $m\asymp U/\ln t$ in that estimate, $\ln W\ll n$ and absorb powers of $\ln t$ into $t^\delta$. The ratios in the last bound use $Y/(UX)\le t^{-95\delta}$, $UM/t\le t^{-899\delta}$ and $nM t^{2\delta}/U^3\le t^{-297\delta}$.

For any set $I$ of second primes within the interval,

~~~math
              \left\|\sum_{r\in I}r^* f\right\|^2
                                 \ll_l |I| V j A .                   \tag{14}
~~~

The diagonal is immediate. Distinct $r,r'$ contribute $`\mathcal B(f_r,f_{r'})\ll_l j(r+r')\xi`$ from the displayed form of $f$ and the distinct-power estimate. Thus the total upper error is acceptable since $V\xi\ll A$.

First include every retained pair with $qrj\le s$, even the omitted pairs. For each $q$ the allowed $r$ make a prefix of the ordered list. Decompose this prefix into aligned dyadic intervals with at most one per scale. Group $q$ by their interval at a fixed scale. The sum of the squared norms of the corresponding tests is $`O_l(V^2 j A)`$ by disjointness and (14). Cauchy–Schwarz and (13) give a cost $`O_l(\sqrt Z V\sqrt{j A}\ln t)`$ for all scales. Subtracting the omitted pairs costs $`O_l(\sqrt{Z M V j A})`$ by (13) for singletons and (14). This is smaller since $M=o(V)$. The replacement errors through every $j$ cost $O(U^2 V^2 J^2(w+d) Z/W)$ by the potential comparison in the compression estimate, which is $o(X t^{-1})$ by (13) and $w/W\ll t^{-10}$. Summing the main terms over $j\le J$ gives

~~~math
             O_l\left(X t^{-40\delta}\sqrt J\ln t\right)
                          =O_l(X t^{-36\delta}).
~~~

## Removing repeated full substitutions inside the first one

Fix $q$ in this rectangle. At most $`1+O(Mt^\delta/U)<q/2`$ distinct nonfull preimages occur over any powered root of $F$, by (10) and the relative norm estimate. The [middle layer argument (6)](compressing-nonfull-fibers-before-averaging-prime-powers.md#the-middle-layers) gives

~~~math
                      L_{E_q}\ll (Y+U D H_F)/U\ll Y/U .
~~~

This uses that more than half the layers are $`E_q`$. Our next step is to remove some factors from $`E_q`$ while retaining enough of this estimate.

For each irreducible of $F$ count its full primes in the retained first interval and call this count $k$. There exists a subproduct $`E'_q`$ of $`E_q`$ with the following properties, retaining or removing a factor with all its multiplicities.
* Every retained factor comes from $k\le t^{40\delta}$.
* Every removed factor comes from $k\ge2$.
* We have

~~~math
             L_{E'_q}\ll Y/U+nDM t^{-37\delta}/U^3.                  \tag{15}
~~~

To prove this, mark the primes $p\ne q$ at the factors full there. Fullness is unchanged on removing the $q$ substitution. Choose $O(Ut^{-40\delta}\ln t)\le U t^{-39\delta}$ retained primes other than $q$ hitting every factor with $k>t^{40\delta}$. Independent uniform choices miss each such factor with probability at most $\exp(-c t^{40\delta}/U)$ per draw, and a union bound proves existence. Starting from $`S=E_q`$ delete all factors full at the chosen primes successively, writing $`S=A_0(X^p)S'`$ at each nonempty step.

We first verify the transfer costs at every such step. In the compression procedure for $S'$ at $p$, the degree removed is $O(D t^\delta/U^2)$ and the log measure removed is $`O(h_B M t^\delta/U)`$. Indeed each irreducible $`J_0`$ of $S'$ corresponds to the irreducible $`J_0(X^q)`$ in $F$, with unchanged multiplicity. The map raising roots to $p$ permutes each set of $`q`$th roots onto the set of $`q`$th roots of the powered value. Thus the numbers of preimages are unchanged, and equality of the powered conjugacy classes downstairs is equivalent to equality upstairs. Use the tie order in $F$ also on the sublist. A factor discarded on this sublist was discarded upstairs, since any eligible winner upstairs still present wins in the sublist. Degrees upstairs are multiplied by $q$ while log measures are identical. This proves both bounds by (10).

Consequently, with $`Z_1=nDM t^{2\delta}/U^3`$,

~~~math
                       \|(\nu_{S'})_p\|^2\ll L_{S'}+Z_1 .           \tag{16}
~~~

In detail, each removed or added product in compression has maximum multiplicity $O(Mt^\delta/U)$ since its log measure is at most that multiple of $`h_B`$. Its degree is $O(Dt^\delta/U^2)$. The [multiplicity estimate (4)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) bounds its cost by $`O(Z_1)`$. By product comparison and the triangle estimate for products, the compressed polynomial has cost $`O(L_{S'}+Z_1)`$. It has the same powered measure and injective powering on distinct roots. To check (16), put $`g=(\nu_{S'})_p`$, test $`\mu_{S'}`$ against $`p^*g`$ from below and the compressed polynomial against that test from above using its optimizer at $Wt^4$. As in [the comparison (15) at larger width](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#summing-the-costs-of-the-powered-densities), the errors are $`O(pD L_{S'}/W+p t^{-4}(L_{S'}+Z_1))`$. The squared norm of the pushed compressed optimizer is $`O(L_{S'}+Z_1)`$ by the rotation estimate since $`pH_{S'}=o(1)`$. Cauchy–Schwarz proves (16).

Use the [deletion calculation (9)–(10)](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#charging-only-the-degree-removed) with no cyclotomic terms. For completeness let $`\mathcal L_S`$ be the exact variational maximum at $W$, between $`J_S(W)`$ and $`J_S(W)+d_S/2`$, and $`Z_2=\|\nu_S-\nu_{S'}\|^2`$. Testing against $`\nu_{S'}`$ and using (16) gives

~~~math
    \mathcal L_{S'}+Z_2/2\le\mathcal L_S+
               O\left(\sqrt{L_{A_0}(L_{S'}+Z_1)}
                                    + D L_{A_0}/W\right).
~~~

The term for $S$ uses cap minus mass exactly $W$ as in that calculation. Testing against $`p^*`$ of the optimizer of $`A_0`$ at $\lfloor W/p^2\rfloor$ gives

~~~math
       pJ_{A_0}(\lfloor W/p^2\rfloor)
           \ll \sqrt{pL_{A_0}Z_2}+L_S/p+D L_{S'}/W.
~~~

Here the test has cap $O(W/p)$ and mass at most $D$. Width comparison and absorption imply $`pL_{A_0}\ll Z_2+L_S/p+D L_{S'}/W+p d_{A_0}`$. Bound the first square root by a sufficiently small multiple of $`pL_{A_0}`$ plus $`O((L_{S'}+Z_1)/p)`$. Using $`d_S,d_{S'}\le D/U`$ gives

~~~math
       \mathcal L_{S'}\le (1+O(1/p))\mathcal L_S+
                       O\left((D/U+Z_1)/p+p d_{A_0}\right).
~~~

Indeed the terms involving $`\mathcal L_{S'}/p`$ move to the left. Now $`\sum p d_{A_0}\le D/U`$ by the actual degrees deleted and $\sum 1/p\le t^{-39\delta}$ over these steps. Iteration proves (15).

## Full at the first prime and nonfull at the second

A full factor at $q$ contributes through $`q\mu_{E_q}`$ after powering by $q$. First consider the part $`E'_q`$ kept in (15). Write $`E'_{q,r}`$ for its product of factors nonfull at $r$. For any subset of the second interval, including the restrictions in $\mathcal A$ and $qrj\le s$, we have

~~~math
 \left|\sum_r\mathcal B((\mu_{E'_{q,r}})_r,f)\right|
    \ll_l \sqrt{j A}\sqrt{V L_{E'_q}+V^3 d_{E'_q}H_{E'_q}}
              + O\left(\frac{j(w+d)V^2}{W}
                     (L_{E'_q}+V d_{E'_q}H_{E'_q})\right).            \tag{17}
~~~

Indeed $r$ acts injectively on the nonfull roots and the powered lists for distinct $r$ are disjoint. Both statements descend from the originals in $F$ by the bijection of $`q`$th roots under powering by $r$. For each $r$, interleaving the full factors at $r$ as in the middle layer argument, followed by product comparison, gives
$`L_{E'_{q,r}}\ll L_{E'_q}+Vd_{E'_q}H_{E'_q}`$.
The rotation and distinct-power estimates now bound the squared norm of the sum of pushed optimizers by $`O(V L_{E'_q}+V^3 d_{E'_q}H_{E'_q})`$. The potential errors in the squared norm are absorbed since $V^2 D/W=o(1)$. Pair against $f$ and use the cap to obtain (17).

Multiply by $q$ and sum over $q$ and $j$. Since $`L_{E'_q}\ll t X`$, $J\le t^{4\delta}$ and $w/W\ll t^{-10}$, the total cap error is $O(X/t)$. The square of the first contribution from $`V L_{E'_q}`$, divided by $X^2$, is

~~~math
     \ll_l J\frac{U^2}{VX}
              \left(\frac YU+\frac{nDM t^{-37\delta}}{U^3}\right)
            \ll t^{-25\delta}.                                       \tag{18}
~~~

Here $JUV\le s$, $U Y/(VX)\le t^{-290\delta}$ and $nM t^{-37\delta}/(UV)\le t^{-32\delta}$. For the height contribution we use

~~~math
         \sum_q d_{E'_q}\ll D t^{40\delta}/U,\qquad
             \sum_q H_{E'_q}\ll (M/t)t^{40\delta}
~~~

since a retained irreducible is counted at most $t^{40\delta}$ times before removing its full substitution. Thus by Cauchy–Schwarz the corresponding squared relative cost is

~~~math
               \ll_l J\,\frac{V D M}{U X t} t^{80\delta}
                       \ll t^{-1000\delta}.                           \tag{19}
~~~

For the removed part take an irreducible $I$ of $F$, of multiplicity $`m_I`$, counted at $k\ge2$ full first primes. For each contributing $q$ choose $b$ equal to the product of $\min(3,k-1)$ other such primes. We have
$`I=I_0(X^{qb})`$ with $`I_0`$ irreducible. Since $r$ is coprime to $b$ the contribution before multiplicity is

~~~math
                        q\sum_r\mathcal B((\mu_{I_0})_r,f_b) .
~~~

As $b$ is coprime to $jl$, the rotation bound and [degree preservation on products of primes in one interval](overlapping-fourier-projections-at-two-full-primes.md#a-bound-on-the-energy-of-the-test-frequencies) give

~~~math
                \|f_b\|^2\ll_l j(A+2b\xi).
~~~

Indeed the product of distinct odd primes in $[U,2U)$ is coprime to its totient, and $`H/h_B<2`$. Put $`u_I=H_I/h_B`$. The [powered correlation estimate (2)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) at $W$ gives

~~~math
      \left\|\sum_r(\nu_{I_0})_r\right\|^2
                    \ll V(n+V^2/t)d_I u_I/(qb).
~~~

Here $`L_{I_0}\ll n d_I/(qb)`$ by irreducibility, different $r$ have disjoint images, and the number of preimages at a nonfull prime is at most $`u_I`$ by the relative norm argument. The potential term is absorbed since $V^2 D/W=o(1)$. Replacing each measure by its optimizer in the pairing costs at most $`O(r j(w+d)n d_I/(qb W))`$ before the multiplier $q$. After summing with multiplicities the errors cost $O(J^2 U V^2(w+d)nD/W)=O(X/t)$.

For the main terms use $`\sum_I m_I\sqrt{d_I u_I}\ll\sqrt{DM}`$. Including the possible $k$ choices of $q$ per factor and summing over $j$, the squared relative cost is bounded by

~~~math
           O_l\left(
              J \frac{D}{X}\left(\frac{nM}{UV}+\frac{M V}{Ut}\right)
                       \max_I k^2(1/b+t^{-4/3})\right).
~~~

For $k=2,3$ we have $1/b\le1/U$. For $k\ge4$ use $k\le 2U$ and $b\ge U^3$. Thus the maximum is $O(1/U)$ since $U^3\le t^{4/3}$. This again gives $`O_l(t^{-100\delta})`$. This finishes the terms nonfull at $r$.

## Full at both primes

We spell out why the [overlapping projection estimate](overlapping-fourier-projections-at-two-full-primes.md#counting-the-overlaps-in-the-other-factor) still gives a power saving with the additional index $j$. Take one irreducible $I$ counted at $k$ first primes and $m$ second primes. We may assume $km>0$ and $\max(k,m)\ge16$ by the pair exclusions. Let $b$ be the part of the gcd of its positive exponents supported on these primes, with all prime powers included. Write $`I=I_0(X^b)`$. Use the optimizer $v$ of $`I_0`$ at $\lfloor W/b\rfloor$. This width divided by $`d_{I_0}`$ is $\gg W/D$. Then

~~~math
        \|v\|^2\ll n d_I/b,\qquad \delta_{I_0}\ll n d_I/W,\qquad
 \mathcal B((\mu_I)_{qr},f)=qr\,\mathcal B(\mu_{I_0}, f_{b/(qr)}).
~~~

As $`f_{b/(qr)}`$ has cap at most $j(w+d)$, the total error in replacing the measures by the optimizers, over all $j$, pairs and factors with multiplicities, is $O(J^2 U^2 V^2(w+d)n D/W)=O(X/t)$.

Let $`\Pi_u`$ keep the positive Fourier frequencies divisible by $u$ in the energy norm. Let $\mathcal H$ consist of frequencies $h$ for which $b\mid hqr$ for at least one contributing pair. Use two disjoint sets of eight full primes from the larger list. At least one entire set divides $h$ via its product, since the pair removes only one prime from that list. Both products exceed $t^{4/3}$, so the same rotation estimate as for $`f_b`$ above gives

~~~math
              \sum_{h\in\mathcal H}\frac{|\widehat f(h)|^2}{h}
                              \ll_l j A t^{-4/3}.
~~~

On the other side use

~~~math
      \sum_q\|\Pi_q v\|^2+\sum_r\|\Pi_r v\|^2+
           \sum_{q,r}\|\Pi_{qr}v\|^2\ll n d_I u_I/b .                 \tag{20}
~~~

Indeed $`I_0`$ is nonfull at all these primes. For a prime $h$ on the lists or a product $h=qr$ coprime to its totient, the relative norm bound gives degree drop at most $`u_I`$. The powered coincidence count is then at most $`d_{I_0}u_I`$. Apply the powered correlation estimate at $\lfloor W/b\rfloor$ and divide by $h$ to bound the projection by $`O(n d_I u_I/(bh))`$. In this application the smoothing errors are harmless even when $b$ is large, since $W/b\gg t^8$ and the width is at least a large power of $t$ times $`d_{I_0}`$. If $q\mid r-1$, use the projection at $r$ alone. Each $r-1$ has $O(1)$ such prime factors. This proves (20).

For a fixed $h\in\mathcal H$ and contributing pair put $y=hqr/b$. The number of permitted pairs at $h$ is at most

~~~math
      1+k\mathbf1_{q\mid y}+m\mathbf1_{r\mid y}
                                      +km\mathbf1_{qr\mid y},
~~~

since $b/\gcd(b,h)$ must divide every such pair product. Applying Cauchy–Schwarz first at each $h$ and then over $h$, as in the cited estimate, bounds the squared contribution for $I,j$ by

~~~math
 \begin{aligned}
    &O_l\left(j A t^{-4/3}\, b UV
         \sum_{q,r}\left(\|v\|^2+k\|\Pi_q v\|^2
                      +m\|\Pi_r v\|^2+km\|\Pi_{qr} v\|^2\right)\right)
    \\ &\qquad\ll_l j A t^{-4/3} UV\, n d_I u_I\, km.
 \end{aligned}
~~~

The coefficient $b UV$ comes from $b^2/h=bqr/y$. This argument allows any subset of pairs. Sum with multiplicities and then over $j$. Since $km\ll UV\ll t$, the squared relative cost is

~~~math
           O_l\left(J\frac{nDM}{UV X}\,t^{-1/3}\right)
                                    \ll_l t^{-100\delta}.
~~~

Together with (13)–(19), after summing $O(\ln^2 t)$ rectangles this proves (12).

## The cyclotomic part and the return to finite counts

For a fixed prime $l$ in our list, $`C\mid C(X^l)C'_l(X^l)`$ with cyclotomic quotient of degree $O(lD)$. Its upper pairing with $\chi$ is $`O(lDs(H+\delta_P))=o(X)`$ by the [cyclotomic resultant bound](many-distinct-factors-in-a-short-common-collision.md#one-test-for-the-whole-prime-interval) and bounded weights. Thus

~~~math
  \mathcal B(\mu_C,\chi)
     \ge\mathcal B(\mu_{NC}+\mu_{R_l}-\mu_N-\mu_{N_l},\chi_l)-o(X)
     \ge\mathcal B(\nu_{NC},\chi_l)-O(X/\sqrt l)-o(X).
~~~

For the second step use (12), the lower potential comparison, and $`L_{R_l}\ll X/l`$. For fixed primes $l,h$, the [prime push estimate (6)](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#a-harmonic-sum-of-tests) gives

~~~math
    \mathcal B(\chi_l,\chi_h)
              \le O(X\min(l,h)/\max(l,h))+o(X),
~~~

where the constant multiplying the ratio is absolute. This uses just the bounded weights in $\chi$ and (8). In particular the cost for $`R_l`$ above has an absolute leading constant. Choose a fixed list of $m$ primes greater than $m+5$, separated by factors of at least two. Their average push has squared norm $`O(X/m)+o_m(X)`$. Averaging the lower bound and using $`L_{NC}\ll X`$ gives

~~~math
                \mathcal B(\mu_C,\chi)\ge -O(X/\sqrt m)-o_m(X).
~~~

The coefficient $`c_0`$ in (11) is independent of this list. Taking $m$ sufficiently large and then $t$ large contradicts (11) by (12) at $F=N,l=1$.

We have proved $`X\ll_\delta\Delta/e`$. The [return to the ordinary count](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#returning-to-the-same-multiplier) now proves (6) unchanged. Indeed $`S_1(B)-BH\ll e(J_P(w)+d)\ll_\delta\Delta/t^2`$, so $`S_1(B)/B<2h_B`$. The fitted ordinary gcd can have no extra nontorsion factor. The ordinary two-block comparison then gives the second comparison of (6), and the bound on every earlier row gives $`\Delta\ll t^2(S_1(B)-BH)`$.

Return to the notation of (1), using $r=t-j$ for the passing stride. As in [the proof of the earlier finite bound](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#returning-to-the-same-multiplier), $`(t+K)h_B\ge\lambda-O(n^{-3})`$ implies $`h_B\sim\lambda/t`$ and $`\Delta=S_r(B)-BrH\ll B(K+j)/t`$. Hence $M\ll K+j$. Taking $\delta=\eta/2000$, (5) holds with $r$ as the passing stride. The same estimates hold at the original maximum. Thus (6) and the [lower construction for the shorter list](an-abel-limit-for-the-loss-from-joining-two-ordinary-blocks.md#producing-the-loss-at-the-shorter-stride) prove (2). Finally the proof of [(16) on dyadic intervals](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#a-comparison-using-only-counts-at-the-same-prime) needs only $`X\ll_\delta\Delta/e`$ and the angular lower bound in (8), both proved here. This proves all the stated consequences.
