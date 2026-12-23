# A change of minimizer for the Shannon entropy of one binary word

A change between different algebraic lines gives two readings of the same fair binary word whose Shannon entropies differ by a quantity tending to zero **in nats**. Their joint entropy is asymptotic to the sum. The argument works even if the wait for the next line exceeds every fixed power of the starting width. Both readings can be exact global minimizers when just the last bit has a chosen bias. There is also an exact tie while keeping every small set of input bits independent and fair.

## The finite experiment

For each integer $m$ use $N=m^3$, all $N$-bit primes $p$, and all $x$ of order at least $N$ modulo $p$. With independent fair bits write

~~~math
     Y_m(x)=\sum_{i=0}^{m-1} b_i x^i\bmod p,\qquad
     h_m(x)=\mathsf H(Y_m(x)),\qquad
     a_m=\min_{p,x} h_m(x),\qquad s_m=a_m/m.
~~~

Use nats. Two readings at the same prime always use the same bits. Put $`c_j=2a_j-a_{j-1}-a_{j+1}`$. For all sufficiently large widths under the failure assumption below, $`c_j\ge0`$.

**Theorem.** Suppose uniform exponential growth of the ordinary binary support at the full bit length fails. Then $`s_m\to0`$. At arbitrarily large $m$, each of at least $2^{N-O(m^2\ln m)}$ primes admits $x,y$ as above with

~~~math
 \boxed{\begin{aligned}
  &h_m(x)=a_m,\qquad
       0\le h_m(y)-a_m\le
       \min\left\{\frac{a_{m-1}}{2(m-1)},\ \max(c_{m-1},c_{m+1})\right\},

  \\ &\mathsf H(Y_m(x),Y_m(y))=(2+o(1))a_m,
  \\ &x^u\ne y^v\qquad (1\le |u|,|v|\le N^8).
 \end{aligned}}                                                      \tag{1}
~~~

The first upper bound is at most $`(1+o(1))s_m/2`$. The effective sizes $`\exp h_m`$ therefore have ratio $`1+O(s_m)`$. The comparisons in the first line are exact finite comparisons. If $`r_z`$ counts the words giving $z$ then

~~~math
                2^m h_m(x)=m 2^m\ln 2-\ln\prod_{r_z>0}r_z^{r_z}.
~~~

Thus clearing denominators and exponentiating uses only integers, also when comparing different widths. A fixed fractional saving in the joint entropy for every pair meeting the first and third lines at small rates would suffice for uniform growth. The existence of such a saving remains open.

There is a second experiment using the same admissible primes and multipliers. Keep all but the last bit fair and independently take the last bit to be one with probability $t\in[0,1/2]$. Write $`h_{m,t}`$ and $`a_{m,t}`$ for the corresponding entropy and its minimum. Under the same failure assumption, at arbitrarily large $m$ there exists one $t$ such that the conclusion of (1) holds with **both** entropies equal to $`a_{m,t}`$ and with the joint entropy asymptotic to $`2a_{m,t}`$. In particular one can instead insist on a dyadic $t$ of denominator $2^m$, keep one exact minimizer, and have a gap $O(m2^{-m})$ for the other. These assertions concern the biased experiment.

A third experiment keeps all small collections of bits independent and fair. Let $w$ be the uniform law on the binary words of length $m$ and use
$`k=\lfloor a_m/\ln^2(1/s_m)\rfloor`$. Under the same failure assumption, at arbitrarily large $m$ there is a law $q$ with

~~~math
 \begin{gathered}
    \text{every set of at most }k\text{ bits independent and fair},
         \\ \|q-w\|_{\rm TV}\le\frac{1/2+o(1)}{m},\qquad
         D(q\Vert w)\le (1/2+o(1))s_m
 \end{gathered}
~~~

for which two multipliers with lifts on distinct lines attain the **exact** entropy minimum. They occur together at the same number of primes as in (1), with the same short power exclusions. Both fair entropies are within $`(1/2+o(1))s_m`$ of $`a_m`$, one within $`o(s_m)`$. The joint entropy under either law is $`(2+o(1))a_m`$. Here $D$ denotes relative entropy in nats. The full word law $q$ may have dependencies among larger collections of bits.

## Entropy and the height at the initial minimum

Use first all monic irreducible polynomials $P$ of nontorsion algebraic units. Write $`h_P(j)`$ for the fair entropy modulo $P$ on $j$ sites, $`h_P(0)=0`$, and $`S_P(j)`$ for the log support size. Set $`H_P=\ln M(P)`$ and $`d_P=\deg P`$. The minima of the entropies are attained, since only finitely many partitions of the word set are possible at each width.

The increments $`\Delta h_P(j)=h_P(j)-h_P(j-1)`$ are nonnegative and nonincreasing. Indeed the increment is the information about the first bit in the reading, since conditioning on that bit leaves a shifted reading and multiplication by $X$ is invertible. Adding an independent new summand can only decrease this information. The pointwise minimum of concave sequences is concave by the midpoint inequality.

Under failure, fixed units with arbitrarily small $`H_P`$ give a minimum log support per site tending to zero by [norm packing](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units), hence also a minimum entropy per site tending to zero. Every entropy minimizer then has a binary collision and degree smaller than the width. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
                         h_P(j)\le S_P(j)\le96 h_P(j).
~~~

These algebraic entropy minima equal $`a_j`$ for large $j$. Indeed every modular reading with a collision lifts with the whole partition by the [ternary polynomial and norm argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). Every minimizing unit is realized with the same partition by the [degree-one prime argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings). Its degree is below $j$ and its log measure is small by the native bound below. The same reasoning applies with one biased bit, since entropy on the first $j-1$ fair positions is a lower bound and adding the last bit costs at most $\ln2$. In particular the moduli used in a biased minimum have a collision already on the fair prefix. We henceforth use the algebraic minima, which agree with the finite ones in the whole range needed.

For small $`S_P(j)/j`$, put $`G=G_P(j)`$ equal to the primitive gcd of the greatest-rank minimizing lattice at threshold $\ln\sqrt2$ in the kernel modulo $P$, as in the [projected volume estimate (3)](removing-one-factor-from-a-joint-binary-reading.md#the-volume-of-the-joint-reading). Write $`E_G(j)`$ for log covolume of the first $j$ coefficient shifts less $`jH_G`$. The [native estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and the [peak bound (1)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md) give

~~~math
 \begin{aligned}
    &P\mid G,\qquad jH_P\le jH_G\le S_P(j),\qquad
                         E_G(j)\ll S_P(j)-jH_G,
    \\ &h_P(j)\ge jH_G(1-Ce^{-c/H_G})+c(S_P(j)-jH_G).
 \end{aligned}                                                       \tag{2}
~~~

In particular if $`h_P(j)/j\to0`$ then $`H_P\le(1+o(1))h_P(j)/j`$. We also have, uniformly as $`H_P\to0`$,

~~~math
         \Delta h_P(j)\ge \lim_{v\to\infty}h_P(v)/v
                                     \ge H_P(1-Ce^{-c/H_P}).          \tag{3}
~~~

For the last bound take $v$ arbitrarily large for fixed $P$. Norm packing gives $`S_P(v)/v\le H_P+O_P((\ln v)/v)`$ and the peak bound allows replacing $G$ by $P$.

As in [the initial comparison (3)–(5)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#starting-before-a-change), the degree bound for small measures gives $`s_j\gg(\ln\ln j/\ln j)^3`$. There are arbitrarily large $n$ minimizing $`s_v(\ln v)^3`$ on their respective tails $v\ge n$. For each such $n$, every nontorsion unit of degree at most $m\ge n$ has log measure at least

~~~math
             (1-o(1))s_n\left(\frac{\ln n}{\ln m}\right)^3.         \tag{4}
~~~

Indeed test the entropy at $v=\lceil m(\ln m)^6\rceil$ using the log support upper bound $vH+O(m\ln v)$ for a candidate with log measure $H\le1$. The error in the rate is $O((\ln m)^{-5})$, negligible uniformly relative to the displayed quantity by the lower bound on $`s_n`$.

Fix a fair minimizer $P$ at $n$. Then $`H=H_P\sim s_n`$ by (2) and (4). Say that irreducibles lie on the same line if some nonzero powers of a choice of their roots agree up to a root of unity. Every unit on the line of $P$ has log measure a positive integer multiple of $H$. Indeed the [reduced class product argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line) applies with (4). The two reduced class products have a common field of degree at most $`d_P`$ and their classes modulo torsion generate a cyclic group. If the initial reduced product had exponent of magnitude at least two in that group, a Bézout generator in the common field would have log measure at most $H/2$, contradicting (4).

## A degree bound throughout a long wait

For any minimizing unit $\beta$ at width $j$, fair or with just the last bit biased, its minimal polynomial $U$ cannot have the form $Q(X^q)$ with $`q>1`$ for all sufficiently large widths. In fact $Q$ would be the minimal polynomial of $\beta^q$. On the fair prefix of length $a=j-1$, splitting into residue classes gives a direct sum of independent readings at $\beta^q$ on lengths $`a_i`$ summing to $a$. At least two lengths are positive since $`q\le d_U<j-1`$. By concavity,

~~~math
              h_U(a)=\sum_i h_Q(a_i)> h_Q(a).
~~~

Equality would force all the increments of $`h_Q`$ through $a$ to coincide, by comparing the average on each positive shorter prefix to the full average. The first increment is $\ln2$, impossible since $`h_U(a)=o(a)`$. After adding the last bit the strict inequality persists. Its entropy increment in its own residue class is the information about that bit through $`a_i`$ preceding fair positions at $\beta^q$. This is at least the increment with $a$ preceding fair positions, by aligning the last sites using invertibility and adding independent summands. Thus $Q$ would be a strictly better competitor.

Write $L=\mathbb Q(\beta)$ and let $K\subseteq L$ be the field of the reduced class product of $\beta$. Adjoin to $K$ all roots of unity in $L$ to obtain $F\subseteq L$, and put $q=[L:F]$. All conjugates over $K$ differ from $\beta$ by roots of unity. Hence

~~~math
          \mathop{\mathrm{Norm}}_{L/F}(\beta)/\beta^q
                   \text{ is a root of unity in }L .
~~~

It belongs to $F$, so $\beta^q\in F$. Thus the degree of $\beta^q$ is at most $`d_U/q`$, and the minimal polynomial of $\beta^q$ composed with $X^q$ must equal $U$, by degree and divisibility. This forces $q=1$. The [abelian subfield bound (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) now gives

~~~math
       [L:K]\le [\mathbb Q(\mu(L)):\mathbb Q]\ll (\ln j)^3,          \tag{5}
~~~

where $\mu(L)$ denotes the roots of unity in $L$. Its hypotheses hold since $`d_U<j`$ and $`H_U=o(1)`$ by (2) applied to the fair prefix. On the initial line $`[K:\mathbb Q]\le d_P`$, by equality of stabilizers of the reduced classes after aligning conjugates.

Consider any such winner $U$ on the initial line at $j\ge n$, and any fair width $m\ge n$ with $`|m-j|\le1`$. Its entropy is at most $`m s_n+O(1)`$ since the fair minimum rates decrease and changing one bit costs at most $\ln2$. By (2) and the integer multiple property,

~~~math
         H_U=H,\qquad h_U(m)\sim mH,\qquad S_U(m)\sim mH.
~~~

Indeed $mH\to\infty$, and the peak bound leaves $o(mH)$ for $`S_U(m)-mH_{G_U(m)}`$. We claim that for any $V$ on a different line with $`h_V(m)=O(mH)`$,

~~~math
         \mathsf H(Y_m(U),Y_m(V))=h_U(m)+h_V(m)+o(mH),               \tag{6}
~~~

where $`Y_m(U)`$ denotes the fair remainder modulo $U$ and likewise for $V$.

* For $n\le m\le n^2$, (2) gives $`E_{G_U(m)}(m)=o(mH)`$ and $`H_{G_U(m)}-H=o(H)`$. By (4) the quotient of $`G_U(m)`$ by $U$ is cyclotomic. Thus $`G_U(m)`$ is coprime to $V$.
* For $m\ge n^2$, (5) gives $`d_U\ll n(\ln m)^3`$. The [Vandermonde bound (4)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) gives $`E_U(m)\ll n(\ln m)^4=o(mH)`$, uniformly by the lower bound on $`s_n`$.

In both cases apply the [product estimate (1) and entropy conclusion (6)](removing-one-factor-from-a-joint-binary-reading.md#the-product-estimate), removing $`G_U(m)`$ in the first range and $U$ in the second. The joint log support is comparable to $mH$ since it lies between $`S_U(m)`$ and $`S_U(m)+S_V(m)`$ with $`S_V(m)\le96h_V(m)`$. This proves (6).

## The crossing and its two one-sided costs

If a different line ties at $n$, take $m=n$ and the two winners there. Otherwise take the first $`l>n`$ with a fair winner $V$ outside the initial line. Such a width exists since $`s_j\to0`$ whereas winners on that line have log measure at least $`H>0`$. Take any winner $U$ at $l-1$. Put

~~~math
             b=h_V(l-1)-a_{l-1},\qquad d=h_U(l)-a_l .
~~~

Both are nonnegative. They satisfy three bounds,

~~~math
 \begin{aligned}
     b+d&=\Delta h_U(l)-\Delta h_V(l)
                  \le s_{l-1}-H_V(1-Ce^{-c/H_V}),
     \\ b&\le c_l,\qquad d\le c_{l-1}.
 \end{aligned}                                                       \tag{7}
~~~

The first uses concavity at $U$ and (3) at $V$. The other two follow by applying the midpoint inequality at $l$ for $V$ and at $l-1$ for $U$ and bounding the neighboring entropies below by the corresponding minima.

Choose $m=l-1$ if $b\le d$, and $m=l$ otherwise. In either case the gap is at most $`s_{m-1}/2`$ and at most the indicated neighboring curvature in (1). Also $`s_m\sim H`$ by the estimate at $U$ and the bounded gap. Thus (6) gives the joint assertion. More precisely, combining (4) at degree cutoff $l$ with (7), in the unequal case we have

~~~math
       \boxed{\displaystyle
          \frac{|h_U(m)-h_V(m)|}{s_m}\le
            \frac12\left(1-\left(\frac{\ln n}{\ln m}\right)^3\right)
                      +o(1).}                                       \tag{8}
~~~

In particular the gap is $`o(s_m)`$ whenever $\ln m\sim\ln n$. The estimate still permits a gap comparable to $`s_m`$ if the wait is longer.

## An exact tie with a variable final bit

In the initial tie case keep the last bit fair. Otherwise vary its probability $t$ on a word of length $l$ as above. At zero the minimizing units all belong to the initial line. At $1/2$ one outside it attains the minimum. The minima over the initial line and over its complement are continuous in $t$, each being the minimum of finitely many continuous functions from the partitions of the word set. Thus there is an exact tie between the two groups of units. Set $m=l$ and take one winner $U$ on the initial line and one $V$ outside it. Both have fair entropy at most $`a_m+\ln2`$. The degree argument for a biased winner applies to $U$, so $`a_{m,t}\sim a_m\sim mH`$ and (6) applies at the fair law. Changing the last bit from fair to biased alters each entropy, including the joint one, by at most $\ln2$, since the summand is independent of all earlier bits. This proves the entropy assertions at the tie.

For the dyadic alternative use the last point $`t_0`$ on the grid of step $2^{-m}$ with all minimizers on the initial line and the next point $`t_1`$. Take an initial-line winner at $`t_0`$ and an outside winner at $`t_1`$. Coupling the last bits by a common uniform variable makes the two readings at a fixed unit differ by a fixed vector times a Bernoulli variable of mean $2^{-m}$. Thus the two entropies differ by at most the binary entropy of $2^{-m}$, which is $O(m2^{-m})$. This also bounds the change of the minimum, giving the claimed gap at $`t_0`$. Again (6) applies to the fair readings and changing the last bit costs at most $\ln2$. If the initial tie already occurred at $n$ one can keep $t=1/2$.

## Keeping many bits exactly independent at a tie

Return to the fair crossing (7) and the selected width $m$. Write $`a=a_m`$, $`s=s_m`$. The following strengthening of (6) covers all close competitors. For any fixed $`C>0`$, suppose $X$ lies on the initial line and

~~~math
                   h_X(m)\le a+C.
~~~

Then $`E_X(m)=o(a)`$ uniformly, even for full substitutions.

To prove this write $X(T)=R(T^q)$ with $q$ maximal. Let $j=\lfloor m/q\rfloor$. A collision gives $`q\le d_X<m`$. The fair entropy at $X$ is the sum over the $q$ residue lists of entropies at $R$ at lengths $j$ or $j+1$. Hence $`h_R(j)/j\le(a+C)/(qj)\to0`$ since $qj\ge m/2$. In particular $j\to\infty$ by the first-bit lower bound, so $qj\sim m$. The polynomial $R$ is irreducible on the initial line. By (2), $`H_R=H`$, and $`h_R(j)\sim jH`$. As before, (2) gives $`E_{G_R(j)}(j)=o(jH)`$ and $`H_{G_R(j)}-H=o(H)`$.

For $j\le n^2$ apply (4) at degree cutoff $n^2$ to see that $`G_R(j)/R`$ is cyclotomic. The [cyclotomic removal bound (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) gives $`E_R(j)=o(jH)`$. For $`j>n^2`$ use (5), whose field argument uses only the absence of full substitutions and $`d_R<j`$, then the Vandermonde bound as before. Thus in both ranges $`E_R(j+1)=o(jH)`$ by concavity of the shift excess. The shifts of $X$ separate orthogonally into the $q$ residue classes, giving $`E_X(m)\le q E_R(j+1)=o(a)`$.

Consequently for every such $X$ and every $Z$ outside the initial line with $`h_Z(m)\le a+C`$, the [entropy product estimate (6)](removing-one-factor-from-a-joint-binary-reading.md#entropies-of-the-two-readings) gives

~~~math
                   I_w(Y_m(X),Y_m(Z))=o(a)                          \tag{9}
~~~

for mutual information under the uniform input law $w$. Indeed the joint log support is between $a$ and $192(a+C)$ and one can remove $X$ itself.

If the initial line and its complement already tie, use $q=w$. Otherwise call the group containing the exact fair winner the first group, and the other the second group. Fix the second-group candidate $T$ in (1), whose gap is $g\le(1/2+o(1))s$. Let $`Y=Y_m(T)`$. We construct a second input law $\eta$ that preserves the low-order marginals while reducing the entropy at $T$. Below the letter $q$ again denotes an input law.

For each value $y$ of $Y$ write $`w_y`$ for the conditional uniform law given $Y=y$, and $`p_y`$ for its original probability. Consider nonnegative weights $`\rho_y`$ summing to one such that the mixture of the $`w_y`$ has every marginal on up to $k$ bits uniform. These constraints are equivalent to the vanishing of the expected products of the corresponding nonempty sets of signs $`(-1)^{b_i}`$, by Fourier inversion on the binary cube. Including the total mass, there are at most

~~~math
     r=\sum_{i=0}^k\binom mi\quad\text{constraints},\qquad
     \ln r\le k\ln(\mathrm e m/k)=o(a).
~~~

The last estimate follows from $k=\lfloor a/\ln^2(1/s)\rfloor$ and $s\to0$. The weights $`p_y`$ are feasible. Every vertex of the feasible polytope has at most $r$ positive entries, since a linear dependence on a larger support would allow a perturbation in both directions. Express $p$ as a convex combination of vertices. Draw $m^2$ independent vertices according to this combination and average their weights to obtain $\bar\rho$. Put $`\eta=\sum_y\bar\rho_y w_y`$.

One may choose the draws so that averages against $\bar\rho$ differ from averages against $p$ by at most $m^{3/4}=o(a)$ for **all** the following functions of $y$,

~~~math
    -\ln p_y,\qquad
    \mathsf H_{w_y}(Y_m(B))\quad (h_B(m)\le a+2).
~~~

Indeed the functions are bounded between zero and $m\ln2$. There are at most $1+m3^m$ of them, since every indicated irreducible $B$ divides a nonzero ternary word difference. Hoeffding's inequality on the independent vertex averages gives exceptional probability $2\exp(-\Omega(m^{3/2}))$ per function, enough for the union bound. Fix such a choice. Its support on values of $Y$ has size at most $m^2r$. Hence

~~~math
 \begin{aligned}
  \mathsf H_\eta(Y)&=o(a),\qquad
  D(\eta\Vert w)=D(\bar\rho\Vert p)\le a+o(a),
  \\ \mathsf H_\eta(Y_m(B))&\le h_B(m)+o(a)\qquad(h_B(m)\le a+2),
  \\ \mathsf H_\eta(Y_m(B))&\ge h_B(m)-o(a)\qquad
                    (B\text{ in the first group},\ h_B(m)\le a+2).
 \end{aligned}                                                       \tag{10}
~~~

For the upper entropy bound first disclose $Y$, paying $o(a)$, then use the sampled conditional entropies. For the lower bound conditioning only reduces entropy, and (9) applies between $T$ and each indicated $B$.

Interpolate with $`q_t=(1-t)w+t\eta`$, $0\le t\le1/m$. Each entropy lies between the mixture of the two entropies and that mixture plus the entropy of a Bernoulli variable of parameter $t$, at most $O((\ln m)/m)=o(s)$. Thus (10) puts the first-group minimum at $a+o(s)$ uniformly on this interval. A candidate with fair entropy above $a+2$ cannot interfere since its entropy is at least $(1-t)(a+2)$. Meanwhile the value at $T$ is at most

~~~math
                            a+g-ta+o(s).
~~~

One can choose $t=(1/2+o(1))/m$ with $ta-g$ larger than the sum of the errors, giving a second-group winner. By continuity the two group minima coincide at some earlier parameter $`t_*`$. With $`q=q_{t_*}`$, total variation is at most $`t_*`$, and convexity gives $`D(q\Vert w)\le t_*D(\eta\Vert w)\le(1/2+o(1))s`$. Any tied first-group winner has fair entropy $a+o(s)$ by (10). A tied second-group winner has fair entropy at most $`(a+o(s))/(1-t_*)\le a+(1/2+o(1))s`$. Apply (9) to the two winners for the fair joint assertion. Entropy concavity gives the joint lower bound under $q$ by keeping just the term with weight $`1-t_*`$. The upper bound follows from subadditivity.

## Common primes

In all cases the two units are on different lines. Their degrees are less than $m$ by a fair collision and both log measures tend to zero by (2). The [common-prime proof](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings) therefore supplies $2^{N-O(m^2\ln m)}$ distinct primes with simultaneous degree-one reductions preserving both word partitions and excluding all the indicated short power equations. Indeed the joint field degree is at most $m^2$, its log discriminant is $O(m^2\ln m)$, and excluding the short power equations by norms deletes only polynomially many primes. Preservation of the partitions preserves their joint refinement under every bit law. For the experiment with law $q$, every competing modular reading with a collision still lifts with its whole partition. Without a collision its entropy is the input entropy $m\ln2-D(q\Vert w)$, much larger than the common minimum. Thus the ties persist in the global modular minimum. Naming an exact winner $x$ gives (1) and its variants.
