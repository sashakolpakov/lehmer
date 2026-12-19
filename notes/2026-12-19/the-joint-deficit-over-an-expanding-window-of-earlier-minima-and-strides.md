# The joint deficit over an expanding window of earlier minima and strides

At a change of minimizing multiplier, the two readings can share some of the information in the same input word. We bound the total size of that defect on a growing window. The saving is relative to the **loss in doubling the newer word**, which can itself be a vanishing fraction of the log count. The bound covers every stride through the one spanning the newer word.

## The finite estimate

Use the [joint minimum experiment](the-joint-count-at-two-consecutive-minima.md#a-test-using-only-finite-counts). At $n=2^j$ choose any pair $(p_j,x_j)$ minimizing the number $Y_n(x_j)$ of distinct sums of subsets of the first $n$ powers, over primes with $n^2$ bits and multipliers of order at least $n^2$. Write

~~~math
     S_j=\ln Y_n(x_j),\qquad s_j=S_j/n,\qquad
     b_j=1-\frac{\ln Y_{2n}(x_j)}{2S_j},\qquad
     \delta_j=\ln(s_{j-1}/s_j).
~~~

The $\delta_j$ are eventually nonnegative. Fix a sufficiently large starting index $j_0$ and write $t_N=\sum_{j=j_0}^N\delta_j$. Let $\eta(s)>0$ be any function tending to zero at zero, for example $1/\ln(e/s)$. At indices with $0<b_j<\eta(s_j)$ take

~~~math
     l_j=\left\lfloor
       \frac1{10}\min\{j,\log_2(1/s_j),\log_2(1/b_j)\}
                            \right\rfloor,\qquad
                  l_j\le h\le 2l_j,\quad 1\le q\le 2^h .
~~~

Use indices with $l_j\ge1$ for this test. Put $i=j-h$ and $m=2^i$. With $W$ ranging over all binary polynomials of degree below $m$, including zero, define

~~~math
 \begin{aligned}
    V_{j,h,q}&=\ln Y_m(x_j^q),

    \\ J_{j,h,q}&=\ln\#\{(W(x_i),W(x_j^q))\},

    \\ I_{j,h,q}&=S_i+V_{j,h,q}-J_{j,h,q}\ge0.
 \end{aligned}
~~~

Each coordinate uses its own prime. Both readings use exactly the same bits. At $q=2^h$ the stride traverses the newer width in steps of $2^h$.

Let $\mathcal L$ be the indices where this window test is used. Put $I_j=\max_{h,q} I_{j,h,q}$ there and let $I_j^{(2)}$ denote the same maximum restricted to $q\ge2$, with empty maximum zero.

**Theorem.** If $s_j\to0$, then

~~~math
 \boxed{\begin{aligned}
      \sum_{\substack{j\le N\\j\in\mathcal L}}
                           \frac{I_j^{(2)}}{S_j}&=o(t_N),
      \\ \sum_{\substack{j\le N\\j\in\mathcal L}}
              \delta_j\min\left\{1,\frac{I_j}{b_j S_j}\right\}
                                                &=o(t_N).
 \end{aligned}}                                                        \tag{1}
~~~

No hypothesis on $b_j\to0$ is needed. In the first line there is no truncation. The second line also includes the unpowered reading. Both estimates also hold for Abel sums, replacing $t_N$ by $\sum_{j\ge j_0}\delta_j r^j$ and weighting all summands by $r^j$ as $r\uparrow1$.

For any fixed $\epsilon>0$ retain the untested indices and the indices passing **all** tests

~~~math
                   I_{j,h,q}\le\epsilon b_j S_j.                      \tag{2}
~~~

Write $\mathcal K$ for the retained set. Uniform exponential growth of ordinary binary sums at every sufficiently large prime at its own bit length and every multiplier of order at least that length is equivalent to convergence of either $\sum_{j\in\mathcal K}\delta_j$ or $\sum_{j\in\mathcal K}b_j$. Indeed if the growth fails then $s_j\to0$ and

~~~math
       \sum_{\substack{j\le N\\j\in\mathcal K}}\delta_j
                         =(1-o(1))t_N,\qquad
       \sum_{\substack{j\le N\\j\in\mathcal K}} b_j
                         \ge(1/2-o(1))t_N .                            \tag{3}
~~~

The first assertion follows from the second line of (1). For the rest use [the minimum comparison (4) and (11)](the-joint-count-at-two-consecutive-minima.md#how-much-of-a-divergent-abel-sum-must-come-from-the-large-joint-counts), which gives $\delta_j\le(2+o(1))b_j$ when $s_j\to0$, and $b_j\le \delta_{j+1}$ eventually in either case. The positive limit case gives convergence over all indices by telescoping. If $b_j\to0$ as well as $s_j\to0$, one may dispense with the cutoff $\eta$ and use the windows at every sufficiently large index.

The main estimate is a comparison of two quotient volumes. It makes the contribution to the joint deficit sublinear in the larger of two excesses when the other is relatively small.

## Removing a whole polynomial from the joint relation lattice

Work for now at a common width $m$ with nontorsion algebraic units $\alpha,\beta$. Use the ordinary log support $S_A$ at $\alpha$, $S_B$ at $\beta$, and $S_G$ for the pair. For any reading use its integer polynomial relation lattice, and take the greatest-rank minimizer at $u=\ln\sqrt2$ of log covolume plus $u$ times codimension. Write $A$ for the monic gcd of the minimizing rows at $\alpha$ and $G$ for the analogous polynomial of the pair. Write $h_T=\ln M(T)$, $d_T=\deg T$, and $E_T(w)$ for the log volume of the first $w$ coefficient shifts of $T$ minus $w h_T$.

Suppose $(S_A+S_B)/m\to0$. By inclusion of minimizing lattices, $A\mid G$. Assume $\beta$ is not a root of $A$. Let

~~~math
              X_A=S_A-m h_A,\qquad X_G=S_G-m h_G.
~~~

We claim

~~~math
   \boxed{\displaystyle
     S_A+S_B-S_G
        \ll X_A+\sqrt{X_A X_G}+o(X_G).}                               \tag{4}
~~~

The error is uniform as the joint rate tends to zero. We remove all of $A$, including any auxiliary and cyclotomic factors. No equality of the joint polynomial with a least common multiple is assumed.

### The projected volume for the pair

For a polynomial $T$ vanishing in a reading let $\mathcal T_T$ be all its fitting integral multiples and $D_T=\ln\det\mathcal T_T=(m-d_T)h_T+E_T(m-d_T)$. Project orthogonally off their span. Let $Z_T$ be the projection of the centered unit cube in $m$ dimensions, $L_T$ the projection of the **reading's** relation lattice, and $V_T$ the volume of $Z_T$ modulo $L_T$ in Euclidean quotient volume. Volume on a fundamental domain is used even at lower lattice rank.

For $A$ at the first reading and $G$ at the joint one, the [projected volume formula (3)–(5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives

~~~math
   S_T=D_T+\ln V_T+o(X_T),\qquad
       E_T(m)\ll X_T,\qquad d_T\le k_T=o(X_T),                        \tag{5}
~~~

where $k_T$ is the codimension of the respective greatest-rank minimizing lattice. For any monic integral $T$ vanishing at $\beta$ with unit constant term and $d_T\le m$ we have $S_B\le D_T+\ln V_T+d_T\ln2$ using the reading at $\beta$.

We spell out the scope of the formula for the joint reading. Its kernel consists of the fitting multiples of the least common multiple of the two minimal polynomials, and is saturated. A shift acts by the invertible map $(a,b)\mapsto(\alpha a,\beta b)$ on the product of the two unit rings. The additive image is torsion-free. Thus the sublattice inclusion, endpoint and saturation arguments and the binary comparison all apply. The common divisor and codimension estimates in (3) of the cited proof use the earlier entropy bound, the early relation estimate and shifted rows. The earlier entropy bound for support uses a common divisor of the minimizing rows, the projected kernel determinant bound and injectivity of doubling, exactly as in the [two-reading argument for (9)](the-joint-count-at-two-consecutive-minima.md#when-the-nontorsion-parts-are-disjoint). Its suffix entropy is unchanged by shifting the suffix. The early relation estimate uses the same orthogonal quotient bounds and saturation. In particular the common polynomial is monic with unit constant term by the small rate and Jensen on the echelon residuals. For the short suffix collision estimate in (6) of the projected volume proof, integrate on the product of the two character tori. Orthogonality gives exactly the joint kernel and the shift preserves Haar measure. The remaining arguments through (15) there concern projections of fitting shifts, triangular rounding, and the inclusion of their lattices in the reading kernel. Equality of the two readings determines the projected class modulo that kernel. These steps give (5) for the pair with the same constants.

### Projection to the remaining polynomial

Put $R=G/A$. This is a monic integral polynomial with unit constant term and $R(\beta)=0$. Use the reading at $\beta$ for $V_R$. We have

~~~math
                        \ln V_R\le \ln V_G+O(k_G).                    \tag{6}
~~~

Indeed in the ambient coefficient space the projection space for $R$ is contained in that for $G$. Let $\pi$ be orthogonal projection between them and $W=\ker\pi$. Then $\pi Z_G=Z_R$ and $\pi L_G\subseteq L_R$, since every joint relation is a relation at $\beta$. Every sublattice of $L_G$ has log determinant at least $-O(k_G)$ by the [lifting estimate preceding (16)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#doubling-the-width). The same is true of $L_G\cap W$.

The central section of $`Z_G\cap\sqrt{d_G}\,\mathbb B`$ in $W$ has volume at least $e^{-O(d_G)}$, where $\mathbb B$ is the Euclidean unit ball. This is the [central section estimate used in (15)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial). A coset of $L_G\cap W$ has at most $e^{O(k_G)}$ points in that ball by the same Gaussian estimate as for (16) there. Thus the half-sized section has volume at least $e^{-O(k_G)}$ modulo $L_G\cap W$. Over each point in $\tfrac12 Z_R$ choose a lift in $\tfrac12 Z_G$ and add the half-sized section. The result lies in $Z_G$. Integrate in fibers modulo $L_G$ over the base reduced modulo $\pi L_G$, which is a lattice since it is contained in $L_R$. The base volume can only decrease on reducing further modulo $L_R$ and is then at least $2^{-d_R}V_R$ by dilation. This proves (6).

### A comparison with leading coefficient one

At common shift count $m$ use the [capped variational formula and pairing estimate (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). Write $\mathcal L_T$ for its maximum and $f_T$ for the centered log modulus on the circle. Thus $E_T(m)\le\mathcal L_T\le E_T(m)+d_T/2$. The hypotheses on $m/d_T$ hold since $d_G=o(X_G)$ and $X_G\le S_G=o(m)$.

If $\nu_R$ is the maximizing density for $R$, then $\nu_R+d_A$ is admissible for $G$. Adding the constant changes neither the nonconstant Fourier energy nor the pairing with $f_G$. Since $f_R=f_G-f_A$,

~~~math
       \mathcal L_R
           \le \mathcal L_G+\int\nu_R f_A
           \le \mathcal L_G+2\sqrt{\mathcal L_R\mathcal L_A}
                               +3\mathcal L_A .
~~~

Solving the quadratic first bounds $\sqrt{\mathcal L_R}$ by $\sqrt{\mathcal L_G}+3\sqrt{\mathcal L_A}$. Hence

~~~math
           E_R(m)\le E_G(m)+O(\sqrt{X_A X_G}+X_A)+o(X_G).
~~~

By the decreasing nonnegative increments of $E_G$ its increase from $m-d_G$ to $m$ is $o(X_G)$, using (5). It follows that

~~~math
          D_R-D_G
           \le -m h_A+O(\sqrt{X_A X_G}+X_A)+o(X_G)
~~~

since $d_G h_G=o(X_G)$. Apply the upper bound for $S_B$ with $R$, (6) and the lower bound for $S_G$ in (5). This proves (4).

## Applying the comparison at many powers

Assume $s_j\to0$. At each minimizing pair let $\alpha_j$ be its native lift with the same labeled binary partition through width $2n$. Let $F_j$ be the actual gcd at width $n$ and threshold $u$ for this lift. Put $H_j=h_{F_j}$, $X_j=S_j-n H_j$, and let $P_j$ consist of all nontorsion factors of $F_j$ with multiplicities. The [two consecutive minima estimates (4), (5), (11)](the-joint-count-at-two-consecutive-minima.md#quantities-at-one-minimum) give eventually

~~~math
 \begin{gathered}
      a_j=X_j/S_j\le(2+o(1)) b_j,\qquad
      \delta_j\ll a_j,\qquad b_{j-1}\le\delta_j\le(2+o(1))b_j ,

      \\ d_{F_j}+E_{F_j}(n)\ll X_j,\qquad
                 \sum_{j_0\le j\le N}b_j\ll 1+t_N.                    \tag{7}
 \end{gathered}
~~~

In particular $b_j>0$ eventually since $d_{F_j}\ge1$. In what follows take $j\to\infty$ on $\mathcal L$. Then $b_j\to0$ and $l_j\to\infty$. For all the indicated $h,q$ the bounds in (7) give

~~~math
     b_i\le 3^h b_j,\qquad
     s_i/s_j=1+O(3^h b_j),\qquad
     S_i/S_j=(1+o(1))2^{-h},
     \qquad H_i/H_j=1+O(3^h b_j).                                    \tag{8}
~~~

Indeed sum the geometric bounds on $\delta_k$ for $i<k\le j$, then use $H_k=(1-a_k)s_k$. We have $6^h b_j=o(1)$ and $2^h s_j=o(1)$ by the choice of $l_j$.

### Divisibility and support at the chosen stride

At each $q$ let $C_q$ be the monic polynomial on the $q$-th powers of the roots of $F_j$, using maximum multiplicity in each fiber. Then uniformly

~~~math
          h_{C_q}\le qH_j,\quad d_{C_q}+E_{C_q}(m)\ll X_j,\qquad
                      V_{j,h,q}\le m h_{C_q}+O(X_j).                 \tag{9}
~~~

For the second estimate apply [the powered layer estimate (8)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#all-the-layers-of-a-powered-polynomial) to $F_j$ and use $q\le1/s_j$. The conditions (1) there follow from (7) and $b_j\le(s_j-s_{j+1})/s_j$. Also $d_{C_q}/m\ll 2^h b_j s_j=o(1)$. The last estimate is the recurrence upper bound, since $C_q$ vanishes at $\alpha_j^q$. The finite counts agree with the native ones, since the $m$ stride positions all fit in the $n$ sites of the newer reading. Thus $V_{j,h,q}/m=o(1)$ uniformly by (9), and the joint rate tends to zero too.

Take $A=F_i$ and $G$ the joint gcd at width $m$ for $\alpha_i,\alpha_j^q$. We have $A\mid G$ and $C_q\mid G$. For the second divisibility send an integer relation $W$ to $W(X_0^q)$ by isometric insertion of zeros in width $n$, with $X_0$ the indeterminate. By variational inclusion the image of the joint minimizing lattice is contained in the one at $\alpha_j$. Thus $F_j\mid W(X_0^q)$ for each minimizing row. All roots are nonzero, so the multiplicity at each image must be at least the maximum in its fiber, proving the assertion.

Whenever $F_i$ and $C_q$ have no common nontorsion root, $h_G\ge H_i+h_{C_q}$. By (9),

~~~math
         X_G\le S_i+V_{j,h,q}-m(H_i+h_{C_q})\le X_i+O(X_j).
~~~

Also $\alpha_j^q$ is not a root of $F_i$. Applying (4) gives

~~~math
            I_{j,h,q}\ll X_i+\sqrt{X_i X_j}+o(X_j).                  \tag{10}
~~~

In particular we never need to replace $H_i$ by the measure of the individual unit $\alpha_i$.

### The only possible overlap

Suppose $F_i$ and $C_q$ have a common nontorsion root. We prove

~~~math
                     P_j(X_0)=P_i(X_0),\qquad q=1.                \tag{11}
~~~

The argument for [overlaps at tied minimizers (15)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#overlaps-at-two-different-minimizing-units) needs a width adjustment here. Work entirely at the older width $m$. Use $Z_T=d_T+E_T(m)$. Apply [the gcd estimate (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) to $F_i,C_q$. It bounds $Z$ for their gcd and both quotients by $O(X_i+X_j)=o(S_i)$ by (7)–(9). Every such polynomial $T$ with a nontorsion root has

~~~math
                    S_i\le m h_T+O(Z_T)
~~~

by minimality at $m$ and the recurrence bound. Thus $P_i\mid C_q$. Otherwise the gcd and the remaining factor of $F_i$ would give $2S_i\le m H_i+o(S_i)$, which is impossible.

Now $F_j$ and $F_i(X_0^q)$ have a common nontorsion root. The sum of their $Z$ costs at width $m$ is $O(X_j+q X_i)$ by the orthogonal residue classes of the shifts. This is $o(S_i)$ since $2^h b_j+6^h b_j=o(1)$. Both degrees are $o(m)$ and log measures tend to zero. The same gcd argument gives $P_j\mid P_i(X_0^q)$ since $mH_j\le S_i$.

Consequently $P_i$ is exactly the nontorsion part of $C_q$. By [the power fiber estimate (4)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#setup-and-results), all nonempty nontorsion fibers at $F_j$ have a common size $r$ with equal multiplicities within a fiber, since $q a_j=o(1)$. Therefore $H_i=qH_j/r$. By (8) the integer $q-r$ is $O(q3^h b_j)=o(1)$. Hence $r=q$, giving $P_j(X_0)=P_i(X_0^q)$. Now [the bound for the actual gcd (14)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#at-most-a-double-substitution-for-the-actual-gcd) forces $q\le2$. Since $b_j\to0$ along the tested indices, the [exclusion of the sign pairing](one-representative-per-power-fiber-at-a-binary-minimum.md#excluding-the-sign-pairing) rules out $q=2$. This proves (11).

In particular any overlap implies $H_j=H_i$. Use the older minimizing unit at the later width $2^h m$. By the [relative growth bound (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width),

~~~math
          X_j\le \ln Y_n(\alpha_i)-nH_i\ll(1+h)X_i .
~~~

Together with (7)–(8), this proves at any such overlap

~~~math
                      \delta_j\ll (1+h)2^{-h} b_{j-h}.                \tag{12}
~~~

## Summing without a loss for the number of strides

Define $M_j$ on $\mathcal L$ to be the maximum of $I_{j,h,q}$ over the pairs without a common nontorsion root as above, using zero if empty. Equations (7), (8), (10) give, uniformly,

~~~math
    \frac{M_j}{S_j}\ll e_j+\sqrt{e_j b_j}+o(b_j),\qquad
             e_j=\max_{l_j\le h\le2l_j} (1+h)2^{-h} b_{j-h}.         \tag{13}
~~~

For any fixed $L$ the indices in $\mathcal L$ eventually have $l_j\ge L$. For these indices, bound the maximum by the sum and interchange the order to get

~~~math
      \sum_{\substack{j\le N,\ j\in\mathcal L\\ l_j\ge L}}e_j
           \le\left(\sum_{h\ge L}(1+h)2^{-h}\right)
                          \sum_{i\le N} b_i ,
~~~

starting the inner counts where defined. By (7), $t_N\to\infty$ and then $L\to\infty$ give $\sum_{j\le N,\ j\in\mathcal L} e_j=o(t_N)$. Cauchy–Schwarz in (13) yields

~~~math
                \sum_{\substack{j\le N\\j\in\mathcal L}}
                                M_j/S_j=o(t_N).
~~~

This proves the first line of (1) since (11) shows $I_j^{(2)}\le M_j$ eventually. At indices with an overlap, (12) gives $\delta_j\ll e_j$. At all remaining indices $I_j=M_j$ and $\delta_j\ll b_j$ by (7). This proves the second line. The Abel assertions follow by multiplying the nonnegative partial sums by $(1-r)r^N$ and summing, since the denominator diverges. The proof also works throughout any set of tested indices along which $b_j\to0$.

This bounds the part of the possible divergence on which even one of the indicated comparisons fails. It leaves open the sum over indices where all comparisons hold, and over the untested large losses.

## Comparing with the actual cost of changing minimizers

Assume $s_j\to0$ and $b_j\to0$. Test all sufficiently large indices, without $\eta$. Use the [two crossed counts (12)–(15)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#two-finite-comparisons-at-a-change-of-minimizer) and define

~~~math
        g_j=\ln Y_{n/2}(x_j)-S_{j-1},\qquad
        r_j=\ln Y_n(x_{j-1})-S_j,\qquad
        w_j=(g_j+r_j)/S_{j-1}.
~~~

Let $\mathcal I$ denote the set of large consecutive joint counts from the [two consecutive minima test](the-joint-count-at-two-consecutive-minima.md#a-test-using-only-finite-counts). Then

~~~math
     \boxed{\displaystyle
        \sum_{j_0\le j\le N}\min\{w_j,I_j/S_{j-1}\}=o(t_N),
        \qquad
        \sum_{\substack{j_0\le j\le N,\ j\in\mathcal I
                         \\ I_j\le\epsilon(g_j+r_j)}}w_j\sim t_N .}       \tag{14}
~~~

In particular the whole asymptotic weight of the disjoint changes is retained even when the tolerable defect in every comparison is an arbitrarily small fixed fraction of the two crossed costs themselves.

Indeed the cited (12) gives $g_j+r_j\le 2g_j+r_j\le(1+o(1))X_j$ by nonnegativity. At any overlap the bound just before (12) of the present note therefore implies $w_j\ll e_j$, since $S_j/S_{j-1}\le2$. Else $I_j=M_j$. Summing proves the first assertion from (13). Every excluded comparison with $I_j>\epsilon(g_j+r_j)$ charges at least $\min(1,\epsilon)w_j$ to the first sum. The [asymptotic (14) for the disjoint changes](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#where-the-accumulated-decrease-occurs) now proves the second assertion. Again both estimates hold for Abel sums.

The maxima in this note may include **every tie at each earlier width $m$**, without requiring consistency across tests. Keep the newer minimizers for $b_j$ and the crossed costs fixed. In (8) use the bound $b_i\le\delta_{i+1}$ for any earlier tie and then (7) along the fixed choices. In (12)–(13) replace $b_{j-h}$ on the right by $\delta_{j-h+1}$. Their total through $N$ is bounded by $t_N$ up to the initial constant, so the summations are unchanged.
