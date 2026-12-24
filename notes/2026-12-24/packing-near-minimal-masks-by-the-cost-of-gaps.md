# Packing near-minimal masks by the cost of gaps

## A logarithmic gain for every unit

Let $\alpha$ be a nontorsion algebraic unit and $H=\ln M(\alpha)\to0$. For a finite set $A$ of integer positions let $K(A)$ denote minus the log collision probability of a uniform binary sum on the corresponding powers. Put

~~~math
     L=\ln(1/H),\qquad
     \mathcal E(H)=\sqrt H\,\exp(-\pi^2/(8H)),\qquad
     D_A=K(A)-|A|H+C_0|A|\mathcal E(H)
~~~

for a sufficiently large absolute $`C_0`$. Take a family of $N\ge1$ sets in $[0,n)$ of size $m\ge1$ with $`D_A\le D=o(mH)`$, and set

~~~math
      \epsilon=D/(mH),\qquad
      \eta=\max(H,\epsilon)^{1/8},\qquad
      G=\ln(1/\eta)=\tfrac18\min(L,\ln(1/\epsilon)).
~~~

**Theorem.** If distinct members have intersection size at most $vm$ for a fixed $`0<v<1`$, then

~~~math
              \boxed{\displaystyle
                \ln N\ll_v\frac{D}{G}\ln(n/m).}                      \tag{1}
~~~

In particular when $\epsilon\le H^a$ for a fixed $a>0$ we gain a full factor $L$ over the [earlier packing bound](nearly-minimal-binary-sums-force-many-overlapping-translates.md#recovering-the-set-from-few-of-its-positions). This includes the minimizing prime cycles at all retained dyadic widths below. There is no hypothesis on how the log measure is distributed among the contracting roots.

The proof uses two alternatives. Either sums of almost periods supply enough shifts to recover a set from a small sample, or most of the shift probability lies on a short arithmetic progression. In the latter case a large gap forces a sequence of increasingly costly positions. We use this to approximate at least half the family by unions of $O(D/G)$ progressions of one common step. The step need not be bounded.

## Two costs from the same prediction

Use the [contracting projection](nearly-minimal-binary-sums-force-many-overlapping-translates.md#from-the-projection-to-the-collision-probability)

~~~math
       u=\frac{\Pi e_0}{1-e^{-2H}},\qquad
       u_0=1,\qquad |u_j|\le1,\qquad
       W=\sum_{j\ge1}u_j^2=(e^{2H}-1)^{-1},
       \qquad \nu(j)=u_j^2/W\quad(j\ge1).
~~~

Here $\Pi$ projects onto the real span of the real and imaginary parts of the contracting power sequences. The same probability $\nu$ works on all sets. For $i\in A$ put $`Z_i=\sum_{j\ge1:i+j\in A}u_j^2`$. We need two estimates,

~~~math
 \begin{aligned}
      H\sum_j\nu(j)|A\triangle(A+j)| &\ll D_A,
      \\ \sum_{\substack{i\in A\\1+Z_i\le 2\kappa/H}}
                         \frac1{1+Z_i}&\ll D_A
 \end{aligned}                                                       \tag{2}
~~~

for a sufficiently small absolute $\kappa>0$. Differences use the integer line. In particular $D>0$ by the first bound, since each positive shift changes every nonempty finite set.

The first bound is the [boundary estimate (1)](nearly-minimal-binary-sums-force-many-overlapping-translates.md#a-boundary-estimate-at-each-length). For the second, the same proof gives

~~~math
       K(A)\ge\sum_{i\in A} f(Z_i),\qquad
       f(w)=\ln\frac{J(\pi^2 w)}{J(\pi^2(w+1))},\qquad
       J(s)=\int_{-1/2}^{1/2}e^{-s t^2}\,dt .
~~~

Indeed apply the [truncated Gaussian estimate (2)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) in decreasing order of position, testing the linear functional that takes value $`u_j`$ at the power $i+j$. We have $`f(Z_i)\ge f(W)\ge H-C_0\mathcal E(H)`$, and $`f(w)\ge c_1/(1+w)`$ by positivity, continuity and $f(w)\sim1/(2w)$ at infinity. With $`4\kappa<c_1`$, each indicated position therefore costs at least $`c_1/(2(1+Z_i))`$ above the common lower bound. This proves (2).

## Counting sums of almost periods

Assume $N\ge2$, so $n/m\ge2-v$. Average uniformly over the family and write $`d(j)=\mathbb E_A |A\triangle(A+j)|/m`$. This is even and subadditive. Define

~~~math
     P=\{0\}\cup\{j\ge1:d(j)\le\epsilon/\eta\},\qquad
     k=\lfloor\delta\eta/(2\epsilon)\rfloor,\qquad
     Q=k(P-P)
~~~

where $\delta>0$ is sufficiently small depending only on $v$. The last expression is a $k$-fold sumset. Since $\epsilon\le\eta^8$, we have $k\to\infty$. Also $P$ is finite since $d(j)=2$ for $j\ge n$. By (2),

~~~math
         \nu(P^c)\ll\eta,\qquad |P|-1\gg1/H .                         \tag{3}
~~~

The size bound uses $`\|\nu\|_\infty\le1/W`$. For every $j\in Q$ we have $d(j)\le\delta$, whence $`|Q|\le m/(1-\delta/2)`$ by counting ordered pairs of positions. If

~~~math
                            |Q|\ge mG/D,
~~~

the [sampling decoder](nearly-minimal-binary-sums-force-many-overlapping-translates.md#recovering-the-set-from-few-of-its-positions) proves (1). In detail, average $`r=\lceil m/(\delta|Q|)\rceil`$ independent uniform samples from $A$ after replacing each sampled site $a$ by $`m\,1_{a+Q}/|Q|`$. The expected squared Euclidean distance of this average from $`1_A`$ is at most $`m^2/(r|Q|)+\delta m`$ by independence and Jensen, including the average over $A$. Threshold at $1/2$. The mean symmetric difference is at most $8\delta m$, so nearest-neighbor decoding succeeds with probability at least $1/2$ for $`16\delta<1-v`$. Hence $Nm^r\le2n^r$. Since $`r\ll_v m/|Q|\le D/G`$, this gives (1).

## A short progression and all its shifts

Suppose henceforth $`|Q|<mG/D=G/(H\epsilon)`$. Let $q=\gcd P$, $P'=P/q$, $s=\max P'$ and $`b=|P|-1`$. Then

~~~math
      \boxed{\displaystyle
          s\ll_v\frac{G}{H\eta},\qquad
          \max_{|j|\le s} d(qj)\ll_v G\epsilon/\eta^2.}              \tag{4}
~~~

Here $P$ can have holes inside $q[0,s]$. To prove (4), reduce $P'-P'$ modulo $s$, obtaining a symmetric generating set $B$ containing zero in the cyclic group of order $s$. We have $`|B|\ge b`$ since $0,s\in P'$ and the other elements are distinct modulo $s$. If $lB$ is not the full group, a shortest path of length $l$ from zero exists in the graph with steps in $B$. The translates of $B$ centered at every third vertex on that path are disjoint. Hence $`|(l+1)B|\ge lb/3`$.

Take $l=\lfloor k/3\rfloor$. For each residue in $(l+1)B$ choose one representative in $(l+1)(P'-P')$. Adding any of $0,s,\ldots,(k-l-1)s$ keeps us in $Q/q$, so

~~~math
                  |Q|\ge (k-l)|(l+1)B|.
~~~

If $lB$ were not full then $`|Q|\gg k^2 b\gg_v\eta^2/(H\epsilon^2)`$, impossible since $\eta^2/(G\epsilon)\to\infty$. Thus $`|Q|\gg ks`$ and the first bound follows.

The same disjoint translates along a longest shortest path show the diameter is at most $3s/b$. Therefore any $`|j|\le s`$ is a sum of at most $3s/b$ elements of $P'-P'$ modulo $s$. Each summand has magnitude at most $s$, so at most $1+3s/b$ further copies of $\pm s$ give equality in the integers. Subadditivity now gives $d(qj)\ll(s/b)\epsilon/\eta$, proving (4).

## The cost of crossing a gap

Order the positions in each residue class modulo $q$ separately. In that class measure lengths in steps of $q$. For each $i\in A$ count the positions from the current site through the next $s$ steps,

~~~math
                 w_i=|A\cap(i+q[0,s])|.
~~~

Thus $`w_i\ge1`$ and for the next occupied site $i'$ of this class we have $`w_{i'}\ge w_i-1`$. Indeed all the counted sites other than $i$ remain in the new window. From (3) and $`|u_j|\le1`$,

~~~math
                1+Z_i\le w_i+W\nu(P^c)\le w_i+C\eta/H
~~~

with $C$ absolute. Put $T=\kappa/H$, $`B_0=\sqrt{\eta}/H`$. Then $`1\ll B_0\ll T`$ with $`B_0/T\to0`$. Call a site low if $`w_i<T`$. By the second part of (2) we have

~~~math
      \sum_{i\ {\rm low}}\frac1{w_i+C\eta/H}\ll D,\qquad
          \#\{i\ {\rm low}\}\ll D/H=\epsilon m.                       \tag{5}
~~~

Keep the other sites. In each class cut between consecutive kept sites if there is an intervening occupied site with $`w_i<B_0`$. The total number of nonempty runs of kept sites is $O(D/G)$, counting across all residue classes.

Indeed start at the last kept site of each run. The sequence reaches below $`B_0`$ before any further kept site, either by the cut rule or because the last site of the class has count one. On this descent every integer between $`\lceil B_0\rceil`$ and $\lceil T\rceil-1$ occurs at least once, since a step down is at most one. The positions charged are low and disjoint for different runs. Their cost per run in (5) is at least

~~~math
         \sum_{a=\lceil B_0\rceil}^{\lceil T\rceil-1}
                 \frac1{a+C\eta/H}
               \gg\ln(T/B_0)\gg G,
~~~

using $`\eta/H=o(B_0)`$. This proves the count and shows $D\gg G$ since some sites are kept.

## Filling the uncut gaps

Replace each run by the progression from its first to its last kept site with step $q$. We show that the mean number of added points outside $A$ is $o(m)$.

Consider two consecutive kept sites in a run at distance more than $s$ steps. The first has count at least $T$, so there are at least $T-1$ low sites between them. Let $b'$ be their number. Every such site has count at least $`B_0`$ by the cut rule. The distance between the kept sites is $`O(s b'/B_0)`$. Indeed, in the ordered list starting at the first kept site we may advance $`\lfloor B_0\rfloor-1`$ occupied sites in at most $s$ steps, or reach the second kept site sooner. Repeat until reaching that site. The additive last window is absorbed because $`b'\ge T-1\gg B_0`$. By (4)–(5) the total length of all these gaps in steps is at most

~~~math
            O_v(s\epsilon m/B_0)
                      \ll_v G\epsilon\eta^{-3/2}m=o(m).
~~~

In a gap of at most $s$ steps, the first kept site supplies at least $T$ members of $A$ within $s$ steps of each inserted point. This is because the entire window starting there lies within that distance. Thus by counting directed pairs from $A$ to its complement the mean number of such insertions outside $A$ is at most

~~~math
        \frac mT\sum_{|j|\le s}d(qj)
             \ll_v mG^2\epsilon\eta^{-3}=o(m).                         \tag{6}
~~~

Together with the discarded low sites this proves the claimed approximation on average. By Markov at least half the family has error $o(m)$.

Concatenate the residue classes of $[0,n)$ in residue order, keeping the sites increasing in each. This is a single permutation of the ambient list. After permutation each approximant is a union of at most $k'=O(D/G)$ intervals, where $k'\ge1$ and $k'=o(m)$. Round the endpoints of half-open intervals down to multiples of $\lfloor(1-v)m/(8k')\rfloor$. This changes at most $(1-v)m/4$ positions. Together with the approximation error this permits unique decoding of a member of the selected half from the rounded union, since the minimum distance is $2(1-v)m$. The $2k'$ endpoints, padded with empty intervals, form a weakly increasing list from $`O_v(nk'/m)`$ possible grid points. Thus $`N/2\le(C_v n/m)^{2k'}`$ by the multiset coefficient bound. This completes the proof of (1).

## A gain when the shift distribution is spread out

Define the [projection fourth moment](../2026-12-18/the-sparse-pressure-at-maximal-projection-fourth-moment.md#the-distribution-forced-by-near-equality)

~~~math
       \rho=H\sum_{j\ge1}u_j^4,\qquad
            u=\frac{\Pi e_0}{1-e^{-2H}},
~~~

where $\Pi$ projects onto the real span of the real and imaginary parts of the contracting power sequences. Then $`0<\rho\le H/(e^{4H}-1)`$, and for $`D_A\le D=o(mH)`$ on the family,

~~~math
                 \boxed{\displaystyle
                      \ln N\ll_v \rho D\ln(n/m).}                    \tag{7}
~~~

Indeed $`\nu(j)=(e^{2H}-1)u_j^2`$ and hence $`\sum_j\nu(j)^2\ll H\rho`$. Average over the family. A set of shifts of $\nu$-mass at least one half has mean symmetric difference at most $C D/H$ for each shift, with $C$ an absolute constant. By Cauchy–Schwarz we can retain a finite set $P$ of $\gg1/(H\rho)$ such shifts. Put $k=\lfloor\delta mH/(CD)\rfloor$ with $\delta>0$ sufficiently small in terms of $v$. Every shift in the $k$-fold sumset $Q=kP$ has mean symmetric difference at most $\delta m$. Thus

~~~math
      m/(1-\delta/2)\ge |Q|\ge k(|P|-1)+1\gg_\delta m/(D\rho).
~~~

The first inequality counts the at most $m^2$ ordered pairs per set. The [sampling decoder](nearly-minimal-binary-sums-force-many-overlapping-translates.md#recovering-the-set-from-few-of-its-positions) now uses $`\lceil m/(\delta |Q|)\rceil=O_\delta(D\rho)`$ samples. This proves (7) and gives the logarithmic gain also when $\rho\ll1/L$.

## At the minimizing prime cycle

Suppose uniform exponential growth fails. At $n=2^j$, take a minimizing $n$-bit prime and multiplier $x$ of order at least $n$. Write $`S_v`$ for the log binary count on its initial $v$ powers and put $`s=S_n/n`$, $m=n/2$. Use the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) and the fixed integer $a$ in their definition. Write $`\sigma_j`$ for the algebraic minimum log count per position at width $2^j$ and $`z_j=1-\sigma_{j+a}/\sigma_j`$. On the retained bands $`s\sim\sigma_j\to0`$, $`z_j\le\sigma_j^{33/100}`$, and a fitted unit $\alpha$ has the same binary equalities through $2n$. Put $H=\ln M(\alpha)\sim s$ and continue to use $L=\ln(1/H)$.

Let $N$ be the largest number of $m$-sets in $[0,n)$ with pairwise intersection size at most $3m/4$ and with collision cost at $x$ at most $`S_m`$. Set $g=\min(\rho,1/L)$. Then

~~~math
                \boxed{\displaystyle
              \frac{\ln N}{n}\ll g\big(s z_j+\mathcal E(s)\big).}   \tag{8}
~~~

To see the scale of the excess, the [uniform volume estimate (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) applies here. Indeed $`T=2S_n-S_{2n}\ll ns z_j`$ by (5) of the retained-band estimate, $`T/S_n\to0`$, and $`jz_j s^{1/3}/L=o(1)`$ by the other retained inequality $`jz_j\le\sigma_j^{-1/4}`$. Thus $`X=S_n-nH\asymp T=o(ns)`$. At both widths $w=m,n$ we have $w\gg X/s$ with ratio tending to infinity and so

~~~math
         S_w=\ln\mathop{\mathrm{vol}} K_w+o(X),\qquad
      K_w=\sum_{i\lt w}[-1/2,1/2]\alpha^i
~~~

in real power-basis coordinates. Indeed the error $R$ in the volume estimate is $O(Xs^{1/3}/L)$. The body $`K_m`$ has full dimension since the degree is $o(n)$.

Let $`T_\alpha`$ be multiplication by $\alpha$ and project along its contracting and neutral space onto its expanding space. Then

~~~math
       \mathop{\mathrm{vol}}K_n
       =\mathop{\mathrm{vol}}(K_m+T_\alpha^m K_m)
       \ \ge\ e^{mH}\mathop{\mathrm{vol}}K_m.
~~~

In product coordinates take a fiber of $`K_m`$ of maximal volume over this projection, or approach the supremum. Its translates by points of $`T_\alpha^m K_m`$ show that every fiber over a translate of the projection of $`T_\alpha^m K_m`$ contains a copy. That projection has volume $e^{mH}$ times the projected volume of $`K_m`$. Integrating proves the inequality, since the largest fiber volume times the projected volume bounds the original volume above. The fixed coordinate conversion cancels on the two sides. Consequently

~~~math
              S_m-mH\le X+o(X)\ll n s z_j .
~~~

In particular the family satisfies the hypotheses with $`D\ll n(s z_j+\mathcal E(s))=o(mH)`$, since $H\le s$. Thus $\epsilon\ll H^{33/100}$ and $G\gg L$. Apply (1) and (7) to prove (8).

For example, define $`L_s=\ln(1/s)`$. On the full set of retained indices we have

~~~math
     \sum_{j\le J\ {\rm retained}}
        \frac1j\frac{L_s^{3/2}\ln N}{n s^{4/3}}
                                  =o(\ln J).                         \tag{9}
~~~

Indeed $`j s^{1/3}\gg\ln j\gg L_s`$ by the [retained lower bound](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Thus the drop contribution is $`O(z_j/\sqrt{L_s})`$, summing to $O(\sqrt{\ln J})$ by the [telescoping estimate](nearly-minimal-binary-sums-force-many-overlapping-translates.md#a-smaller-threshold-on-average-over-widths). The remaining term is $o(1/j)$ since $\mathcal E(s)$ decays faster than every fixed power of $s$.

Consequently it would suffice for uniform exponential growth to exhibit families with $`\ln N\gg ns^{4/3}/L_s^{3/2}`$ at some minimizing input on each sufficiently large index in a set of positive upper logarithmic density, allowing alternatively $`s\ge s_0`$ for a fixed $`s_0>0`$. Indeed the omitted indices have finite reciprocal sum and $s\to0$ on the others under failure. This reduces the target log family size by a factor $`L_s`$ compared with the version using $`\sqrt{L_s}`$ in the Abel test. Finding so many separated admissible masks is still open.

## An entropy version directly at every prime

There is no truncation error when using the drop of the Shannon entropy to estimate the packing of masks with small Shannon entropy. In this section use **any** prime $p$ and nonzero multiplier $x$. Write $H(A)$ for the Shannon entropy in nats of the fair binary sum at $x$ on $A$, and $`H_k=H([0,k))`$. Set

~~~math
     u=H_n/n,\qquad \Delta=u-H_{2n}/(2n),\qquad
     L_u=\ln(1/u),\qquad m=n/2
~~~

for even $n$. Assume $u\to0$ and $\Delta/u\to0$. If a family of $N$ half-size masks in $[0,n)$ has pairwise intersections at most $3m/4$ and $`H(A)\le H_m`$ throughout, then

~~~math
          \boxed{\displaystyle
          \ln N\ll\frac{n\Delta}{\min(L_u,\ln(u/\Delta))}.}          \tag{10}
~~~

The additional ingredient is a reciprocal bound on retained Walsh mass. Use the notation of the [Walsh estimate (1)–(2)](charging-the-walsh-coefficients-of-one-bit-to-the-drop-at-twice-the-width.md#a-bound-at-every-prime-without-a-remainder-term). With independent fair signs $`X_i`$ write $`M_n`$ for the conditional mean of $`X_0`$ given the sum with bits $`(1+X_i)/2`$ at width $n$, and $c(F)$ for its Walsh coefficients. Put $`V=\mathbb E M_n^2`$. For $J\subseteq[0,n)$ containing zero, let $M(J)$ condition instead on the binary sum on $J$, and put

~~~math
              Q(J)=V^{-1}\sum_{F\subseteq J}c(F)^2 .
~~~

By that proof $`M_n`$ is the conditional mean of $M(J)$ given the full sum. Thus $`\mathbb E M(J)M_n=V`$. Since $M(J)$ depends only on signs in $J$, Cauchy–Schwarz gives $\mathbb E M(J)^2\ge V/Q(J)$. Here $Q(J)>0$ since $`c(\{0\})=V>0`$ in the regime considered. Apply the [chain rule and conditional mean comparison (5)–(6)](charging-the-walsh-coefficients-of-one-bit-to-the-drop-at-twice-the-width.md#reading-the-bits-in-order) with $`J_i=(A-i)\cap[0,n)`$ to obtain

~~~math
       2n\Delta\ge H(A)-m(H_n-H_{n-1})
                  \ge\frac V2\sum_{i\in A}\big(1/Q(J_i)-1\big).      \tag{11}
~~~

In particular the first inequality uses $`H(A)\le H_m`$. We have $\Delta>0$ for $u$ small by the first and last entropy increments, as in the same proof.

Put $D=2n\Delta$ and use $\epsilon=D/(mu)=4\Delta/u$, $\eta=\max(u,\epsilon)^{1/8}$ and $G=\ln(1/\eta)$. For the shift law use $\nu(j)$ proportional to $`c(\{j\})^2`$ on $`1\le j<n`$. By the Walsh estimate,

~~~math
       \sum_{j\ge1} c(\{j\})^2
          =2u+O(u^2+\sqrt{u\Delta}),\qquad
       V\le 2u,\qquad \|\nu\|_\infty\ll u ,
~~~

where singleton coefficients past the width are zero. Hence $V\sim2u$ and all other Walsh sets together have mass $O(u^2+\sqrt{u\Delta})$. Since $1/Q-1\ge1-Q$, (11) gives the first part of (2) with $u,D$ in place of $`H,D_A`$. Run the proof through (4) unchanged with those substitutions. In the progression alternative the same forward counts $`w_i`$ satisfy

~~~math
          Q(J_i)\ll u w_i+\nu(P^c)+u+\sqrt{\Delta/u}
                              \ll u w_i+\eta.
~~~

Indeed the positive singleton terms on $P$ that survive come from the forward window. Thus for $`w_i<\kappa/u`$ with $\kappa$ sufficiently small we have $`Q(J_i)\le1/2`$. Formula (11) implies (5) with $u$ in place of $H$. The remaining descent and filling proof is unchanged. This gives (10).

## A smaller family sufficient at entropy minimizers

Set $n=2^j$. Among $n$-bit primes and multipliers of order at least $n$ let $`u_j`$ be the minimum $`H_n/n`$ and take $`N_j`$ to be the maximum family size in (10) over these minimizers. If uniform exponential growth fails, then

~~~math
       \boxed{\displaystyle
          \sum_{j\le J}\min\left(\frac1j,\frac{\ln N_j}{2^j u_j}\right)
                           \ll 1+\ln\ln J }                          \tag{12}
~~~

for large $J$, starting with $j$ large enough that the experiment is defined. Consequently it would suffice to find $`\ln N_j\gg 2^j u_j/j`$ on a set of positive upper logarithmic density. The sets and all entropies in this test are defined in the original prime cycles.

Indeed let $`s_j'`$ be the algebraic minimum fair entropy per position at width $2^j$ and $`\ell_j=\ln(1/s_j')`$. By the [dyadic entropy comparison (11)](charging-the-walsh-coefficients-of-one-bit-to-the-drop-at-twice-the-width.md#a-summable-test-on-dyadic-widths), outside indices with finite reciprocal sum we have $`u_j=s_j'\to0`$ and $`\Delta/u_j\le z_j'=1-s_{j+1}'/s_j'`$ at each minimizer. The [degree bound for this minimum](../2026-12-23/a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#entropy-and-the-height-at-the-initial-minimum) gives $`s_j'\gg(\ln j/j)^3`$. We may also omit indices with $`z_j'>(s_j')^{1/4}`$, since there $`1/j\ll z_j'(s_j')^{1/12}`$ and the latter terms have finite sum by integration of $t^{-11/12}$ on the disjoint intervals $`[s_{j+1}',s_j']`$.

At every remaining large index (10) gives $`\ln N_j/(2^j u_j)\ll z_j'/\ell_j`$. This is $`O(\ln\ell_{j+1}-\ln\ell_j)`$ since $`\ell_{j+1}\sim\ell_j`$ there. Summing gives (12) by monotonicity and $`\ell_{J+1}=O(\ln J)`$. This argument also gives, for any fixed $\gamma>0$, a convergent series if the second entry of the minimum in (12) is divided by $`(1+|\ln\ln(1/u_j)|)^{1+\gamma}`$, by integrating $t^{-1-\gamma}$ in the variable $`t=\ln\ell_j`$ on the remaining large indices.

In particular, even the smaller family target

~~~math
        \boxed{\displaystyle
              \ln N_j\ge \frac{2^j u_j(\ln\ln j)^2}{j\ln j}}          \tag{13}
~~~

on a set of positive upper logarithmic density would suffice. Indeed $(\ln\ln j)^2/\ln j$ is eventually decreasing to zero. Along a sequence of $J$ for which the set contributes $\gg\ln J$ to the harmonic sum, (13) makes the left side of (12) at least a constant times $(\ln\ln J)^2$. Finding such a family remains open.
