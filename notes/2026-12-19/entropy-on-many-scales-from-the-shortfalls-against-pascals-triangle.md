# Entropy on many scales from the shortfalls against Pascal's triangle

Suppose the counts agree with the [integer targets](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) and the log number of ordinary subset sums grows faster than $n/k$. Then almost the entire log cost of a return is already present at every fixed fraction of the word length, and the ratio in the [two-shift test](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#one-ratio-at-one-displacement-with-no-auxiliary-checks) must diverge. The result uses only shortfalls below the targets. It also gives a bound on the projection norms simultaneously over a range of widths.

## Finite quantities

For an odd prime $p$ of bit length $n$, take $y$ of order at least $n$ and put $N=n+1$. Write $v_i=y^{N-i}$ for $1\le i\le N$. Use independent signed digits $\xi_i$ with probabilities $1/4,1/2,1/4$ at $-1,0,1$. Put $X_i=\sum_{j\le i} v_j\xi_j$ and $R_i=\Pr(X_i=0)$. Use $\mathbb Q$ for the law conditioned on $X_N=0$. Define

~~~math
 \begin{gathered}
 S=\ln\#\left\{\sum_{i=1}^N v_i a_i:a_i\in\{0,1\}\right\},
 \qquad h=S/N,
 \\ \mu_i=\mathcal L_{\mathbb Q}(X_i/v_i\mid \xi_i=0),\qquad
 w_i=\mathbb Q(\xi_i=0)\Big/\sum_j\mathbb Q(\xi_j=0),
 \\ D=\sum_i w_i\mathop{\mathrm{TV}}(\mu_i,\mu_i(\cdot+1)),\quad
 e=\tfrac12\sum_i w_i\|(T-I)\sqrt{\mu_i}\|_2^2,\quad
 B=\sum_i w_i\|(T+T^{-1}-2I)\sqrt{\mu_i}\|_2^2 ,
 \end{gathered}
~~~

where $T f(x)=f(x+1)$. Let $\rho_m$ be the unconditioned law of an independent signed reading on the first $m$ powers starting with one. Write

~~~math
 J(m)=1-\sum_i w_i \mathbb E_{a\sim\rho_m}
                        \mathop{\mathrm{TV}}(\mu_i,\mu_i(\cdot+a)),
 \qquad A=1+\sum_{j=1}^{2k^3}(T_k(j)-J(j))_+ .
~~~

Put $`z=\min\{\ln(1/h),\ln(k/A)\}`$. Here $T_k(j)$ is the [binomial tail](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question). We consider $k\to\infty$, $N\ge k$, $A=o(k)$. These hypotheses include either version of the discrepancy test, with or without the constant Fourier contribution removed. The bit length $n$ and the length $N$ change the log count by at most $\ln2$.

## Theorem

We have $h\to0$. Put $`\delta_* = C_0((A/k)^{1/6}+h^{1/8})`$ with a sufficiently large absolute $C_0$. Let $h_i^\pm$ be the mean relative entropy under $\mathbb Q$ of the conditional law of digit $i$ given its past or future respectively, against the independent law. For every $`\delta_*\le\delta\le1/4`$,

~~~math
 \boxed{\begin{aligned}
    &\ln(R_{\lfloor\delta N\rfloor}/R_N)
       +\sum_{\delta N\le i\le (1-\delta)N}(h_i^++h_i^-)
       \ll N\left(\frac1{k\delta}
                   +\frac{h\ln(2/\delta)}{z}\right),
    \\ &D^2\ll h\left(\delta+\frac1z\right)
                  +\frac{\ln^2(2/\delta)}{k}.
 \end{aligned}}                                                       \tag{1}
~~~

The endpoint norms $F_i$ defined below at one fixed threshold satisfy

~~~math
 \boxed{\displaystyle
       F_{\lfloor\delta N\rfloor}^2
             \ll \frac1{k\delta^2}+\frac{h}{\delta z}.}          \tag{2}
~~~

All constants are absolute. In particular a nontorsion unit reducing to $y$ exists with log measure $O(1/k+h/z)$.

If $kh\to\infty$, then $D^2=o(h)$, $B/e^2\to\infty$ and, for every fixed $0\lt c<1$,

~~~math
      -\ln R_{\lfloor cN\rfloor}\sim-\ln R_N\asymp S .
~~~

Indeed take fixed small $\delta$ in (1) and then let it decrease. We use the [single-digit comparison](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) and the [interpolation of first and fourth moments](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#the-dimension-bound-follows-from-a-bounded-ratio),

~~~math
        h\asymp e\asymp -(\ln R_N)/N,\qquad
              e^3\ll D^2 B,\qquad D^2\le 2e\le 2 D.                 \tag{3}
~~~

Consequently any fixed bound on $B/e^2$ or $h/D^2$ forces $S=O(N/k)$, with the constant allowed to depend on that bound. For the full absolute discrepancy $o(k)$ one also has $S\gg N/k$. Indeed by monotonicity $J(k)\le1-c_0$ for an absolute $c_0>0$, by comparison over the previous half of the terms with the [normal tails](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail). For the centered comparison the constant term is $o(1)$, since it is bounded by $e^{2S}/p$ from the support of the signed readings at each cut and $S=o(N)$. Apply the [all-length loss bound](a-square-root-bound-for-the-loss-of-all-matches.md#statement) and (3). The case of large $B/e^2$ and concentration of entropy near the ends remains open.

## A block of conditional digits from one terminal match count

Write $g_i^+=\mathbb E_{\mathbb Q}(\xi_i\mid \xi_{\lt i})$. A key estimate, valid without smallness assumptions, is

~~~math
   \boxed{\displaystyle
      \sum_{i=m}^N \mathbb E_{\mathbb Q}
        \min\left(1,\sum_{t=i-m+1}^i(g_t^+)^2\right)
                                    \ll N(1-J(m)) .}                 \tag{4}
~~~

The minimum comes after summing the conditional means squared on each history. It is needed because relative entropy can be large on rare histories.

Work at a fixed cut $i\ge m$ in unscaled coordinates. Write $A_0$ for the independent law of $X_{i-m}$, $\rho$ for the law of the block's signed increment, $`A_1=A_0*\rho`$ and $L(x)$ for the independent probability of suffix reading $-x$ after the block. Thus $\rho$ is $\rho_m$ multiplied by $v_i$. Put $R=R_N$. The terminal state under $\mathbb Q$ has law $\sigma(x)=A_1(x)L(x)/R$.

Use $\mathcal H^2$ for squared Hellinger distance with convention $\sum(\sqrt P-\sqrt Q)^2$. For every displacement $t$,

~~~math
      R^{-1}\sum_x A_1(x)(\sqrt{L(x)}-\sqrt{L(x+t)})^2
                         \le4\mathcal H^2(\sigma,\sigma(\cdot+t)).
                                                                         \tag{5}
~~~

Use the [square of four weights](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#a-square-of-four-weights) with $a=A_1,b=L,v=t$. The products at equal arguments sum to $R$ and the crossed products sum to at most $R$ since the full unconditioned signed reading is an autocorrelation. Thus the summed squared differences on all four sides are bounded by four times the squared distance along the diagonal joining the equal-argument products, which proves (5).

Compare the true block history, including $X_{i-m}$, to the law with the same initial state distribution and fresh independent digits. Their squared Hellinger distance is

~~~math
 R^{-1}\sum_x A_0(x)\mathbb E_{v\sim\rho}
       \left(\sqrt{L(x+v)}-\sqrt{\mathbb E_{v'}L(x+v')}\right)^2 .
~~~

Indeed the true density relative to the independent initial law $A_0$ and independent digits is $L(x+v)/R$. The comparison density averages this over $v$. The displayed distance is at most twice the sum of the corresponding variances of $\sqrt{L(x+v)}$ with weights $A_0(x)/R$.

For fixed $x$ write $f(v)=\sqrt{L(x+v)}$ and use four independent binary readings $U,V,U',V'$ on the block. Put $v=U-V,w=U'-V'$. Replacing $U$ by $U'$ gives $v'=U'-V,w'=U-V'$ by exchanging the two positive readings. The two pairs have the same law and $v+w=v'+w'$. Hence

~~~math
    \mathbb E(f(v)-f(v'))^2\le 4\mathbb E(f(v)-f(v+w))^2 .
~~~

Use the triangle inequality through $f(v+w)$ and square. Exchanging the two negative readings gives the same bound. The sum of the two resampling costs dominates $`\mathop{\mathrm{Var}}(f(v))`$ by conditioning on one reading and using Jensen for the other. After averaging with $A_0(x)/R$ the right side uses exactly $A_1$ in (5). This proves that the squared Hellinger distance of the block histories is at most a constant times $\mathbb E_{t\sim\rho}\mathcal H^2(\sigma,\sigma(\cdot+t))$.

To replace $\sigma$ by the omitted law rescaled by $v_i$ costs $O(h_i^-)$ in squared Hellinger distance. Indeed its density relative to $\sigma$ is the reverse zero probability divided by its mean, which is at least $1/2$. Use Pinsker for the squared deviations from $1/2$ and bound squared Hellinger by chi-squared divergence. By the [per-site square comparison](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-two-chain-rules), $h_i^-\ll 1-\langle\sqrt{\mu_i},T\sqrt{\mu_i}\rangle$. This is at most a constant times the loss at length $m$ at the same cut, since the length-one loss is half the total variation from the unit shift, and the losses are [nondecreasing at each cut](the-entire-match-series-in-one-prime-field.md#evaluating-the-tail) by the same Fourier calculation on a single array. Squared Hellinger distance is at most twice total variation. Thus the squared distance of the histories is bounded by a constant times this cut's loss.

Finally, let $Z_j$ be the likelihood ratio of the true history to the comparison history through $j$ block digits, $Z_0=1$, and use $\mathbb E_0$ for expectation under the comparison law. Write $c_j$ for the conditional squared Hellinger distance of the next true digit to its original law, at the history of length $j$. The state and block history determine the current prefix sum, hence the true transition by conditional independence. The likelihood ratio chain gives

~~~math
         \mathcal H^2_{\rm block}=
                   \sum_{j=0}^{m-1}\mathbb E_0\sqrt{Z_j}\,c_j .
~~~

Indeed telescope the expectations of the square roots. At histories with $Z_j\le4$ one may replace $\sqrt{Z_j}$ by $Z_j/2$ for a lower bound. The true probability of ever exceeding four is at most $4\mathcal H^2_{\rm block}$, by stopping at the first such index or at the end and using contraction of squared Hellinger distance. On the crossing event $(\sqrt Z-1)^2\ge Z/4$ for the stopped ratio. The squared conditional digit mean is at most $4c_j$ by Cauchy–Schwarz. This proves the claimed truncated bound at one cut. Sum using $w_i\ge1/(2N)$ to obtain (4).

## Projection estimates relative to the total log count

Monotonicity, $J(1)=1-D/2$ and the binomial comparison give

~~~math
          1-J(m)\ll \sqrt{m/k}+A/m\qquad(1\le m\le k).              \tag{6}
~~~

Indeed average over $m\le j<2m$, using $1-2\Phi(-\sqrt{j/k})\ll\sqrt{j/k}$ with $\Phi$ the standard normal distribution function. Taking $m$ near $A^{2/3}k^{1/3}$ gives $D\ll(A/k)^{1/3}$ and $h\to0$ by (3). Also $S\ge\ln N$ since the first $N-1$ singleton powers are distinct and nonzero, so $z\le S$ for large $N$.

At width $j$ take the largest-rank minimizing sublattice $M_j$ of the integer kernel of the reading on $j$ consecutive sites, with cost

~~~math
             C(j)=\ln\det M_j+\tau d_j,\qquad
                         d_j=j-\mathop{\mathrm{rank}}M_j .
~~~

Fix a sufficiently large absolute threshold $\tau$ as in [the endpoint projection estimates](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes). Use projection $P_j$ off the span of $M_j$ and write

~~~math
   \alpha_j=\|P_j\mathbf e_j\|,\quad
   \alpha_j'=\|P_j\mathbf e_1\|,\quad
   F_j=\max(\alpha_j,\alpha_j'),\quad
   U_j^-=\langle P_j\mathbf e_j,\xi_{\le j}\rangle .
~~~

Here $\mathbf e_i$ is a coordinate vector. Write $U_i^+$ for the reverse version of $U^-_{N+1-i}$ starting at the other end of the list. The quantities $C(j),d_j$ are unchanged by reversal. We will use $g_i^-$ for conditional means given the future. The following bounds need only $h\to0$.

First, $C(j)\le C(N)\ll S$ by monotonicity and the binary atom comparison in the cited estimates. As in [the shorter predictor argument](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#a-shorter-proof-of-the-predictor-estimate-for-this-ratio),

~~~math
             \sum_j F_j^2\ll S,\qquad F_j^2\ll S/j.                 \tag{7}
~~~

Indeed the cost increment dominates half the squared endpoint projection in either order by intersecting with a coordinate hyperplane, and both norms are nonincreasing by padding. On every width $j\ge N h^{2/5}$ the maximum column norm of $P_j$ is $O(h^{3/10})$ by padding from an interval of length at least $j/2$. Hadamard on $d_j$ independent columns gives $d_j\ll S/z$, since the volume of these columns is at least $1/\det M_j$ by the covolume formula for a projected integer lattice.

For each digit list of width $u$ with $Nh^{1/4}/2\le u\le N$ take its own return conditioning and index the sites $1,\ldots,u$. All kernels are unchanged, since a common multiplier of the weights is irrelevant. Use the same notations locally. Put $E_0=S/z$. We claim, uniformly in these widths,

~~~math
 \begin{aligned}
     -\ln R_u &= C(u)+O(E_0),
     \\ \sum_{i\ge Nh^{1/4}/2}^{u}
       \left(h_i^--\mathbb E_Q(g_i^-)^2+
                        \mathbb E_Q(g_i^--U_i^-)^2\right)&\ll E_0 .
 \end{aligned}                                                       \tag{8}
~~~

Here expectations use the return at width $u$. Each summand is nonnegative by the exponential moment bound $\ln\cosh^2(t/2)\le t^2/4$ on the reference digit, tilting by $2g_i^-$. The corresponding estimate in reverse order follows identically.

For the proof we give the scale choices and estimates in the shorter predictor argument. Take lengths $l$ in $[Nh^{3/8},Nh^{1/3}]$ decreasing geometrically with sufficiently large fixed ratio. For $r=\lfloor l/(100A_0)\rfloor$ with the fixed constant $A_0$ in the [unequal exponent atom estimate preceding (5)](a-square-root-bound-for-the-loss-of-all-matches.md#entropy-at-a-variable-distance-from-both-ends), apply that estimate to the length-$`l`$ list itself. Its atom and all its prefix lattices are unchanged, and (3) at this length gives $l D_l\ll\sqrt{lS}$ for its own loss $D_l$, since the log support is at most $S$. This gives

~~~math
    \ln\max_x\Pr(X_l=x)
        \le-C(r)+ O\left(d_r+\frac{(lS)^{3/2}}{r^2}+
                          \sum_{j\le r}(j/r)^2 F_j^2\right).
~~~

This probability is for independent digits. All chosen widths $r$ exceed $Nh^{2/5}$ for sufficiently small $h$. The estimate only requires $r$ greater than a large constant times $lD_l$, and an interval of length $l$ for the overlapping exponents. Its early step error is $O((lD_l)^3/r^2)$, and the remaining drop terms are summed by parts using $d_j\le j F_{\lceil j/2\rceil}^2$. These inputs hold also for sublists by the same proofs. In particular $(lS)^{3/2}/r^2\ll S\sqrt{S/l}\le S h^{5/16}=o(S/z)$.

The last coordinate on $M_j$ maps onto the integers and $d_j$ is nonincreasing for all $j\ge Nh^{2/5}$, by the endpoint estimates since $ND\ll\sqrt{NS}$. When $d_j=d_{j-1}$ the log determinant increase is $-\tfrac12\ln(1-\alpha_j^2)$, with the same value in reverse order. At a drop the cost increase is at most $\tau$ by padding. Hence

~~~math
         C(l)-C(r)\ll d_r+\sum_{r\lt j\le l} F_j^2 .
~~~

With geometric ratio greater than $200A_0$ the intervals $(r,l]$ are disjoint. Also for fixed $j$ the weights $(j/r)^2$ sum to $O(1)$ over $r\ge j$. Thus the sums involving $F$ total $O(S)$ by (7) over $\gg z$ scales. At one length $l$ we obtain

~~~math
       \sum_{i\le l}h_i^-\ge-\ln\max_x\Pr(X_l=x)
                                 \ge C(l)-O(S/z).                     \tag{9}
~~~

Indeed the initial $l$ sites must give a prescribed reading once the later digits are given.

Put $\widetilde g_i^-=\mathbb E_Q(\xi_i\mid X_i,P_i\xi_{\le i})$. For every interval $[a,b]\subset(l,u]$,

~~~math
 \begin{aligned}
       C(b)-C(a-1)&=\tfrac12\sum_{i=a}^b\alpha_i^2+O(S/z),
       \\ \sum_{i=a}^b \mathbb E_Q(2\widetilde g_i^- U_i^--(U_i^-)^2)
                          &\ge\tfrac12\sum_{i=a}^b\alpha_i^2-O(E_0).
 \end{aligned}                                                       \tag{10}
~~~

The first estimate follows by the same determinant increments, $d_l\ll S/z$ and $\sum_{i>l}\alpha_i^4\ll S h^{3/5}$. To recall the [Bessel calculation after (10)](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#the-entropy-of-the-returning-digits), we may use $\xi_i$ in place of $\widetilde g_i^-$ by conditional expectation. The vectors $u_i=(I-P_i)\mathbf e_i/\sqrt{1-\alpha_i^2}$ are orthonormal after padding and perpendicular to the span of $M_{a-1}$. Bessel's inequality applied to $\xi_i-U_i^-=\sqrt{1-\alpha_i^2}\langle u_i,\xi\rangle$ bounds the sum below by

~~~math
     -\mathbb E_Q\|P_{a-1}\xi_{\lt a}\|^2+
                       \sum_{i=a}^b\alpha_i^2\mathbb E_Q\langle u_i,\xi\rangle^2.
~~~

The first cost is at most $d_{a-1}$ by the [subgaussian return bound (4)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-of-a-return-and-its-linear-forms). The same estimate allows replacement of $u_i$ by $\mathbf e_i$ at cost $O(\sum_{i>l}\alpha_i^3)\ll S h^{3/10}$. Replacing $\mathbb E_Q\xi_i^2$ by $1/2$ costs $O(\sum_{i>l}\alpha_i^2\sqrt{h_i^-})\ll S h^{3/10}$ by Pinsker and $\sum h_i^-\le S$.

This proves (10). To remove the extra information, use

~~~math
 \begin{aligned}
    I_i&=\mathsf I_Q(\xi_i;P_i\xi_{\le i}\mid X_i),\qquad
                \sum_{i>l} I_i\ll d_l\ll E_0 ,
    \\ h_i^-+I_i&\ge \mathbb E_Q(\widetilde g_i^-)^2,\qquad
          \mathbb E_Q(\widetilde g_i^--g_i^-)^2\le 2 I_i .
 \end{aligned}
~~~

Use the [projection chain rule (7)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-that-is-lost-under-projection) for the sum. Since $g_i^-=\mathbb E_Q(\xi_i\mid X_i)$ by conditional independence, $h_i^-+I_i$ is exactly the mean conditional relative entropy after revealing the projection. The two inequalities follow from the exponential tilt and Pinsker respectively.

Take $(l,u]$ in (10) and combine with (9). By the [projected entropy bound](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#entropy-of-the-transitions-at-interior-cuts), $-\ln R_u=\sum h_i^-\le C(u)+O(d_u)$. Completing the square gives

~~~math
 \sum_{i>l}\big(h_i^-+I_i-\mathbb E_Q(\widetilde g_i^-)^2+
                 \mathbb E_Q(\widetilde g_i^--U_i^-)^2\big)\ll E_0,
 \qquad -\ln R_u\ge C(u)-O(E_0).
~~~

Each summand is nonnegative. The squared norm difference $\mathbb E_Q(\widetilde g_i^-)^2-\mathbb E_Q(g_i^-)^2$ equals $\mathbb E_Q(\widetilde g_i^--g_i^-)^2$ by the tower property. Hence (8) follows by the last information bounds and the squared triangle inequality.

## From conditional digits to projection norms at many widths

Return to width $N$. For an integer $L$ with $Nh^{1/4}\le L\le N/4$ put $\theta=L/N$, $t=F_{\lfloor L/2\rfloor}^2$. By (10) on the reversed list and $2gU-U^2\le g^2$, using also $\sum_{i>l}\mathbb E_Q(\widetilde g_i^--g_i^-)^2\ll E_0$ in reverse order,

~~~math
       L F_{2L}^2\ll E_0+
                    \sum_{L\le N+1-i\le2L}\mathbb E_Q (g_i^+)^2 .    \tag{11}
~~~

Indeed $F$ is nonincreasing and the squared endpoints agree except at drops, of which there are at most $d_{L-1}\ll S/z$ here.

Let $1\le m\le L/2$ and write $\epsilon_m=1-J(m)$. Take every block of $m$ consecutive sites meeting the interval on the right in (11). Each site there occurs $m$ times, the number of blocks is at most $3L$, and all reversed widths in the blocks are at least $L/2$. On each block $b$ write

~~~math
          G_b=\sum_{i\in b}(g_i^+)^2,\qquad V_b=\sum_{i\in b}(U_i^+)^2 .
~~~

By (4), the total expectation of $G_b$ on $G_b\le1$ is $O(N\epsilon_m)$, and the sum of the probabilities of $G_b>1$ has the same bound. On the latter event bound $G_b$ by twice $V_b$ plus twice the squared prediction errors summed in the block. These errors cost $O(m E_0)$ in total by (8). The linear forms in $V_b$ have fourth moments $O(t^2)$ by the subgaussian bound, so $\mathbb E_Q V_b^2\ll m^2t^2$. Cauchy–Schwarz gives

~~~math
       \sum_b\mathbb E_Q G_b
          \ll N\epsilon_m+mE_0+mt\sqrt{LN\epsilon_m}.
~~~

Divide by $m L$ and use (11). This gives the finite comparison

~~~math
       F_{2L}^2\le C\left(\frac{h}{\theta z}
                +\frac{\epsilon_m}{m\theta}
                + F_{\lfloor L/2\rfloor}^2\sqrt{\frac{\epsilon_m}{\theta}}\right).
                                                                         \tag{12}
~~~

To apply (6), take $m=\lfloor c_1 k\theta^2\rfloor$ with a sufficiently small fixed $c_1>0$. This is in range since $N\ge k$ and we restrict to $\theta\ge C_2(A/k)^{1/3}$ with a sufficiently large absolute $C_2$. In fact

~~~math
             \epsilon_m/\theta
                   \ll\sqrt{c_1}+\frac{A}{c_1 k\theta^3}
~~~

can be made so small that the final coefficient in (12) is below $10^{-3}$. We obtain

~~~math
       F_{2L}^2\le C'\left(\frac{h}{\theta z}
                                      +\frac1{k\theta^2}\right)
                           +10^{-3} F_{\lfloor L/2\rfloor}^2 .        \tag{13}
~~~

For clarity, start from $j=\lfloor\delta N\rfloor$ and apply (13) with $L=\lfloor j/2\rfloor$, using $F_j\le F_{2L}$. Replace $j$ by $\lfloor j/4\rfloor$ and continue as long as $L\ge N\theta_0$, where $\theta_0=\max(h^{1/4},C_2(A/k)^{1/3})$. Each width decreases by a factor at most five for large $N$, so the first two terms sum geometrically with the factor $10^{-3}$. The initial ratio $\delta/\theta_0$ is at least a constant times $\exp(z/8)$ by the choice of $`\delta_*`$. At the stopping width use (7). After $s$ iterations the remaining term is $O((5/1000)^s h/\delta)$ with $s\gg z$. This proves (2). To see the assertion on a unit, use the [consecutive-width lifting argument](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#a-polynomial-valid-at-nearly-every-cut) at a pair of equal codimensions between $N/2$ and $3N/4$, which exists since $d_{\lfloor N/2\rfloor}=o(N)$. The resulting polynomial has log measure bounded by a constant times the squared endpoint norm, and has a nontorsion irreducible factor reducing to zero. Apply (2) at $\delta=1/4$ and monotonicity.

## Summing over the interior

On any interval of forward widths above $Nh^{1/4}$, (8) bounds the sum of $h_i^-$ by $C E_0+C\sum_i F_i^2$ on that interval. Indeed the second moment of each linear predictor is at most the squared endpoint norm. The reflected statement holds for the forward entropies. By (2) and monotonicity,

~~~math
       \sum_{j\ge\delta N} F_j^2
               \ll N\left(\frac1{k\delta}
                         +\frac{h\ln(2/\delta)}{z}\right).
~~~

Use (8) for the two return costs at widths $\lfloor\delta N\rfloor,N$ and the first line of (10) for the difference in costs. This proves the first line of (1).

Finally group the sites with $\delta N\le \min(i,N+1-i)$ by distances in $[uN,2uN)$ for $u=\delta,2\delta,4\delta,\ldots$ through $1/2$. By (8) and (2) the sum of both entropies on such a group is at most

~~~math
                       C N\left(\frac1{ku}+\frac{h}{z}\right),
~~~

using monotonicity beyond $1/4$. By the single-site comparison, the square of the corresponding total variation at one cut is at most a constant times the sum of its two entropies. Since $w_i\le2/N$, Cauchy–Schwarz bounds the contribution to $D$ by $O(1/\sqrt k+\sqrt{uh/z})$. The remaining ends cost $O(\sqrt{\delta h})$ by the full entropy sums. Sum over the groups and square to prove the second line of (1).

The dichotomy in (1) leaves a specific possible obstruction to the log count estimate $S=O(N/k)$. If $kh$ is unbounded we can pass to a subsequence with $kh\to\infty$. On that subsequence the sum of the two conditional entropies at every fixed interior fraction is $o(S)$, while the total is comparable to $S$. The projection and match estimates here do not exclude this concentration.
