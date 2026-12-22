# A larger range for the box of middle powers

Use the experiment of [the simultaneous multiplicity bound](the-multiplicities-on-an-entire-box-of-middle-powers.md#a-simultaneous-lower-bound). At a prime of bit length at least $n$, let $x$ have order at least $n$. Let $s$ be the log number of binary sums on the first $n$ powers divided by $n$. Fix $`0<q\le1/2`$, independently retain the sites with probability $2q$ to form $U$, and draw the sum $Y$ of a uniform subset of $U$. Write $`C_U`$ for the count of subsets at each sum. For a prescribed $k$-element subset ($k\ge1$) $D$ of the middle half and $L\ge1$, use

~~~math
 Z=1-\min_{a\in[-L,L]^D\cap\mathbb Z^D}
          \frac{C_U(Y+\sum_{i\in D}a_i x^i)}{C_U(Y)}.
~~~

Put $T=\ln(1/s)$ and let $`h_n`$ be the least positive log measure of a unit of degree at most $n$. For some absolute $\eta>0$ and sufficiently small $s$ in terms of $q$ we have

~~~math
 \boxed{\displaystyle
 s\le(1+\eta)h_n
 \quad\Longrightarrow\quad
 \frac{\mathbb E Z^2}{k^2 L^2}
        \ll_q (s-h_n)\frac{s^{1/3}}T+\exp(-s^{-1/3}).}                \tag{1}
~~~

Under the same hypothesis, one can replace $`s-h_n`$ by $`\min\{s-h_n,Q_n/n\}`$, where $`Q_n=2ns-S_{2n}`$ and $`S_{2n}`$ is the log binary count on the first $2n$ powers at the same prime and multiplier.

There is a stronger conclusion at the original minima. Suppose uniform exponential growth fails. For $n=2^j$ let $`s_j`$ be the minimum of $s$ over all $n$-bit primes and multipliers of order at least $n$, and $`T_j=\ln(1/s_j)`$. For every positive function $\omega(t)\to0$, outside a set of $j$ of natural density zero,

~~~math
 \boxed{\displaystyle
       kL\le \omega(T_j)T_j s_j^{-5/6}
          \quad\Longrightarrow\quad \mathbb E Z^2=o(1).}             \tag{2}
~~~

This holds uniformly over all minimizing pairs and choices of $D,L$ in the stated range. In particular one can take $`kL\le s_j^{-5/6}`$. For $`kL\le T_j^{1/2-\delta}s_j^{-5/6}`$ with any fixed $\delta>0$, the exceptional indices even have finite sum of reciprocals. As in the [random deletion application (8)](the-multiplicities-on-an-entire-box-of-middle-powers.md#long-words-and-prescribed-deletions-in-a-random-set), when $`q<1/2`$ and $L=1$ the least conditional probability of a pattern on $D\setminus U$ is then $`(1-o(1))2^{-|D\setminus U|}`$ in probability after revealing the full sum and the other omitted bits.

## Paying for a random mask at the terminal width

For a monic integer polynomial $P$ of degree $d$ with unit constant term let $`F_P(m)`$ be the log covolume of its lattice of fitting multiples in width $m\ge d$, and $`E_P(w)=F_P(w+d)-w\ln M(P)`$. Write $`\mathcal H_m^P(t)`$ for the expected entropy of the binary remainder modulo $P$ when retaining each site with probability $t$ and using independent fair bits there, with the mask known.

We use [conditions (3) for the determinant comparison](the-binary-support-at-the-width-of-the-determinant-excess.md#an-estimate-using-the-actual-determinant). Take $P$ irreducible nontorsion with no substitution $`P_0(X^a)`$ for $a>1$, and $H=\ln M(P)$ small. Put $J=\ln(1/H)$. Suppose

~~~math
 \begin{gathered}
 0\lt u\le H,\qquad K=\ln(1/u)\le\kappa/H,\qquad
 B\ge K\ln K,\qquad X=dB,\qquad E_P(\lfloor X/u\rfloor)\le 2X,
 \\ h_{D_*}\ge u/2,\qquad D_*=\max\{d,\lceil C_2 X u^{1/3}/K\rceil\},
 \qquad \sigma=1+HB+\sqrt{HBJ}.
 \end{gathered}                                                       \tag{3}
~~~

At some $`m\in[N_0,2N_0]`$, $`N_0=\lceil A_0 X/u\rceil`$, we claim

~~~math
        \mathcal H_m^P(1)-\mathcal H_m^P(q/2)\ll_q d\sigma.            \tag{4}
~~~

Here $`A_0,C_2`$ are sufficiently large absolute constants. The smallness of $\kappa$ may depend on $q$.

Indeed the [two minimizations](the-binary-support-at-the-width-of-the-determinant-excess.md#two-minimizations-with-different-thresholds) give this terminal width $m$ and a terminal polynomial $R=P A$ of degree $r$, where $A$ is a product of cyclotomic factors, possibly one. By [the quantitative removal bound (10)](the-binary-support-at-the-width-of-the-determinant-excess.md#quantitative-removal-of-the-cyclotomic-part),

~~~math
       r+\ln|\{\text{binary remainders modulo }A\text{ at width }m\}|
                  \ll d\sigma,\qquad F_R(m)\ge F_P(m)-O(d\sigma).
~~~

We detail the modification for random masks. Write $`\tau=\epsilon_0/K`$ for the parameter called $t$ in the minimizations, with $`\epsilon_0`$ sufficiently small in terms of $q$. The [terminal hypotheses verified there](the-binary-support-at-the-width-of-the-determinant-excess.md#recovering-the-binary-count-at-the-terminal-width) apply to the [fixed point choice of weights](a-fixed-point-for-the-weights-at-the-square.md#growing-on-both-sides). For an auxiliary random initial interval $I$ these give weights $`w_i\ge1`$ with $`\mathbb E_I w_i\le5/4`$. Let $V$ be the orthogonal complement of the real span of the fitting multiples of $R$, and $\Lambda=V\cap\mathbb Z^m$. By [the normalized integral estimate (13)](a-fixed-point-for-the-weights-at-the-square.md#the-normalized-integral), for each fixed $\gamma>0$,

~~~math
 \int_{V/\Lambda}\exp\left(-\gamma\sum_i w_i
                    \mathop{\mathrm{dist}}(y_i,\mathbb Z)^2\right)\,dy
 \le \exp\big(O_\gamma(m e^{-c_\gamma/\tau})\big)
          \int_V\exp\left(-\gamma\sum_i w_i y_i^2\right)\,dy .         \tag{5}
~~~

The measures are Euclidean, with the quotient integrated over one period. On $I$ the nearest Gaussian is bounded above by the summed Gaussian there. The cited proof takes $\gamma=4\pi^2/5$ and works unchanged for any fixed positive $\gamma$. In the initial and quotient lattice sums this multiplies the Gaussian exponent by a fixed positive factor, preserving a bound of the form $`e^{-c_\gamma/\tau}`$ per rank in the logarithm. The new phase estimate uses the omitted tail for a density proportional to $`e^{-\gamma z^2/U_K}`$ with $`U_K\ll\tau`$, again of this form. Neither the weights nor their mean bound depends on $\gamma$.

The expected collision probability for the mask of density $q/2$ modulo $R$ is the Haar probability integral on $V/\Lambda$ of

~~~math
       \prod_i(1-(q/2)\sin^2(\pi y_i))
       \le e^{-2q\sum_i\mathop{\mathrm{dist}}(y_i,\mathbb Z)^2}
       \le\mathbb E_I e^{-q\sum_i w_i\mathop{\mathrm{dist}}(y_i,\mathbb Z)^2}.
~~~

The first inequality uses $`|\sin(\pi y)|\ge2\mathop{\mathrm{dist}}(y,\mathbb Z)`$ and the second uses Jensen. The torus is the character group of the remainder lattice since the relation kernel is saturated. The volume of one period is $`e^{F_R(m)}`$ by complementary minors. The right integral in (5) at $\gamma=q$ is at most $(\pi/q)^{r/2}$ since $`w_i\ge1`$. Choose $`\epsilon_0`$ small and $`\kappa\le\epsilon_0`$ so that $`me^{-c_q/\tau}\ll m u^2\ll Xu\le d\sigma`$. Thus by entropy versus collision and Jensen,

~~~math
                \mathcal H_m^R(q/2)\ge F_R(m)-O_q(d\sigma).
~~~

The readings modulo $P,A$ together determine the one modulo $R$ by coprimality over the rationals. The entropy loss to retain just $P$ is at most the log support cost above for $A$. The [two-copy entropy inequality](the-cost-of-predicting-all-the-bits-at-the-determinant-crossing.md#two-copies-and-the-two-endpoint-errors) gives $`\mathcal H_m^P(1)\le F_P(m)+(d/2)\ln(\pi e/2)`$. This proves (4).

## Fitting this width inside a word of small excess

Let $\beta$ be a nontorsion algebraic unit with minimal polynomial $P$, degree $d$ and log measure $H$. For now write $s$ for its own log binary count divided by $n$ and suppose $`s\le(1+2\eta)h_n`$. Write $T=\ln(1/s)$ and $`X_0=n(s-H)`$.

The [two-block bounds (1) and (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give a monic multiple $G$ of $P$ with unit constant term, degree below $n$ and log measure at most $s$. Since $`s<2h_n`$, all extra factors are cyclotomic, so $H=\ln M(G)$ and $`h_n\le H\le s`$. By those bounds, [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) and the [degree estimate (8)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime),

~~~math
 \begin{gathered}
 E_P(n)\ll E_G(n)+\deg G\ll X_0,\qquad d\ll X_0 s^{1/3}/T,
 \\ X_0\ll 2ns-\ln|\{\text{binary sums at }\beta\text{ of length }2n\}|.
 \end{gathered}                                                       \tag{6}
~~~

Allow the largest substitution $`P(X)=P_0(X^a)`$, including $a=1$. Then $`P_0`$ is the minimal polynomial of $\beta^a$, of degree $d/a$ and log measure $H$. We will use (3) at $`P_0`$. With sufficiently large fixed absolute $C$ put

~~~math
     X_1=C(X_0+n e^{-s^{-1/3}}),\qquad
     X=X_1/a,\qquad B=X_1/d,\qquad u=64 A_0 X_1/n .
~~~

Take $\eta$ sufficiently small after $`C,A_0`$. Since $s-H\le2\eta H$, we have $`0<u\le H`$ for small $s$. Hence $J\le K\le s^{-1/3}$ and $K\le\kappa/H$ eventually. From (6), $B\ge K\ln K$ for $C$ large, since $K\ln K\le s^{-1/3}T/3$. For $w=\lfloor X/u\rfloor$ we have $aw\le n$. Splitting by residue classes of coefficient positions gives

~~~math
             a E_{P_0}(w)=E_P(aw)\le E_P(n)\le 2X_1 .
~~~

Also $`D_*\le n`$ in (3) since $X\ll ns$, so $`h_{D_*}\ge h_n\ge u/2`$. This verifies (3).

The resulting $m$ satisfies $m\asymp n/a$ and $m\le n/(8a)$, since $n/a\ge n/d\to\infty$. Let $`J_{n,i}^{\beta}(q)`$ be the expected information about a fair bit at $i$ from the sum at $\beta$ when the other sites carry fair bits on a known random mask of density $q$. Every offset of a block of $m$ positions of stride $a$ can be placed at $i$ when $`n/4\le i<3n/4`$. Adding back the independent summands outside that block decreases information. Thus by [differentiating the masked entropy](the-multiplicities-on-an-entire-box-of-middle-powers.md#the-entropy-estimate-for-one-direction) and using its concavity in the mask density,

~~~math
 \begin{aligned}
 J_{n,i}^{\beta}(q)
 &\le \frac1m\frac{d}{dq}\mathcal H_m^{P_0}(q)
   \le \frac{2}{mq}\left(\mathcal H_m^{P_0}(1)-\mathcal H_m^{P_0}(q/2)\right)
 \\ &\ll_q \frac{d\sigma}{n}
  \ll_q \frac{X_1}{n}\left(\frac1B+H+\sqrt{\frac{HJ}{B}}\right)
  \ll_q \frac{X_1}{n}\frac{s^{1/3}}T .
 \end{aligned}                                                       \tag{7}
~~~

The last inequality uses $B\gg s^{-1/3}T$ and $J=T+O(1)$. The factor $a$ cancels because (4) uses degree $d/a$.

## The prime estimate

Return to $s$ at the prime. The [weighted lift (1)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at parameter $\lceil(\ln2)/s\rceil-1$ gives a nontorsion unit $\beta$ reducing to $x$ with rate $s'$ at width $n$ satisfying

~~~math
                s\le s'\le s+O(e^{-cT/s}) .
~~~

Also $`h_n\le s`$ by the [full gcd estimate](the-multiplicities-on-an-entire-box-of-middle-powers.md#keeping-the-whole-polynomial). If $`s\le(1+\eta)h_n`$, then $`s'\le(1+2\eta)h_n`$ for all small $s$. In (7) with rate $s'$ we have $`s'-H\le s-h_n+O(e^{-cT/s})`$ and $e^{-(s')^{-1/3}}\ll e^{-s^{-1/3}}$. Moreover by (6) at $\beta$ and reduction of its length-$`2n`$ sums,

~~~math
            n(s'-H)\ll 2ns'-S_{2n}=Q_n+O(ne^{-cT/s}).
~~~

The expected information with site $i$ singled out can only decrease under reduction. By [the two-color intersection bounds (3)–(4)](the-multiplicities-on-an-entire-box-of-middle-powers.md#an-intersection-on-each-fiber),

~~~math
            \mathbb E Z^2\ll k^2L^2\max_{i\in D}J_{n,i}^{x}(q).
~~~

Indeed omit the site itself in each color for an upper bound on the squared Hellinger distance and use its comparison with the information about the added bit. This proves (1).

## Summing at the original minima

For the dyadic minima in (2), write $`\sigma_j`$ for the minimum over nontorsion units at length $2^j$. Under failure, $`s_j\to0`$. Outside a set $\mathcal E$ with $`\sum_{j\in\mathcal E}1/j<\infty`$ we may assume both that $`s_j=\sigma_j`$ with all the same labeled partitions and that $`s_j\le(1+\eta)h_n`$. The first fact is the [original width comparison](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). For the second, the [log ratio proof for regular indices](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices) gives $`O_\eta(\ln^2(2J'))`$ exceptions through $J'$ for this fixed tolerance. This implies finite reciprocal sum by dyadic grouping.

Choose a native unit with the same labeled partition as the given minimizer. The information about a bit with a mask of all other positions depends only on that partition. By (6) and (7) we get, uniformly,

~~~math
 \boxed{\displaystyle
  \frac{\mathbb E Z^2}{k^2L^2}
    \ll_q \frac{s_j^{1/3}}{T_j}
        \left(\sigma_j-\sigma_{j+1}+e^{-s_j^{-1/3}}\right)
                  \qquad (j\notin\mathcal E).}                       \tag{8}
~~~

Indeed the length-$`2n`$ log count at this unit is at least $`2n\sigma_{j+1}`$. This transfer only identifies the partition at length $n$.

Finally group the remaining indices by $`b\le T_j<b+1`$ for integers $b$. The drops $`\sigma_j-\sigma_{j+1}`$ in each group sum to at most $e^{-b}$ by monotonicity. With $`kL\le\omega(T_j)T_j s_j^{-5/6}`$ the contribution of the drops in (8) summed over a group is thus $o(b e^{b/3})$. The exponential error tends to zero after this rescaling. By the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md), $`s_j\ge h_{2^j}\gg(\ln j/j)^3`$ on the retained indices, so every group reached through $J'$ satisfies $b e^{b/3}\ll J'$. Summing the geometric bounds gives a Cesàro mean tending to zero for the worst expectations in (2), since $0\le Z\le1$ and $\mathcal E$ has density zero. On each dyadic block of indices discard the terms above the square root of its mean. Their relative number tends to zero, proving (2).

For the range $`kL\le T_j^{1/2-\delta}s_j^{-5/6}`$, the sum of the drop contributions on the same group with weights $1/j$ is $`O_{q,\delta}(b^{-1-2\delta})`$ since $j\gg b e^{b/3}$ there. Discard indices on which the rescaled drop contribution exceeds $b^{-\delta}$. The sum of their reciprocals is finite by summation over $b$, and the rescaled exponential error tends to zero throughout.

This still allows the log rate to decrease to zero. A fixed positive chance of a fixed fractional loss in the displayed range on a set of indices of positive upper density would contradict (2).
