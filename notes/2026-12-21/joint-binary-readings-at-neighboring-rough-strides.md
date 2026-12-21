# Joint binary readings at neighboring rough strides

All logarithms are natural. In the additive group of a prime field put

~~~math
     A_N(x)=\Big\{\sum_{i\lt N} b_i x^i:b_i\in\{0,1\}\Big\},
                         \qquad S_N(x)=\ln|A_N(x)| .
~~~

Positions start at zero. For a fixed finite set $I$ of distinct positive strides with $b=\max I$, put $m=\lceil N/b\rceil$ and consider

~~~math
       U_I(N,x)=\left\{\left(\sum_{i\lt m} b_i x^{ai}\right)_{a\in I}:
                                       b_i\in\{0,1\}\right\}
                         \subseteq A_N(x)^I.
~~~

**Every coordinate reads the same bits.** Write $`V_I=\ln|U_I|`$. Use $2N$-bit primes $p$ and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$.

## Two evaluations of a single binary polynomial

For integers $k\ge3$ set $`I_k=\{k!-1,k!+1\}`$. Define

~~~math
                  R_{k,N}=\max_{p,x}
                           \frac{V_{I_k}(N,x)}{S_N(x)} .
~~~

We have $`0\le R_{k,N}\le2`$. Uniform growth means $`S_v(x)\ge cv`$ for some $c>0$ at all sufficiently large $v$-bit primes and every multiplier of order at least $v$.

**Theorem.** The limits satisfy

~~~math
 \boxed{\displaystyle
   \lim_{k\to\infty}\liminf_{N\to\infty}R_{k,N}
     =\lim_{k\to\infty}\limsup_{N\to\infty}R_{k,N}
     =\begin{cases}
           0&\text{under uniform growth},
           \\ 2&\text{under failure}.
       \end{cases}}                                                   \tag{1}
~~~

Thus it suffices to save **any fixed positive power** of $`|A_N(x)|`$ over the Cartesian square bound at arbitrarily large $k$ and then arbitrarily large $N$ for each such $k$. One may restrict to

~~~math
            S_N(x)<\epsilon N,\qquad
              |S_{2N}(x)/S_N(x)-3/2|<\epsilon                         \tag{2}
~~~

for any fixed $\epsilon>0$, using zero for an empty maximum. One may also discard a vanishing fraction of the primes at each fixed $k$.

In fact take lists $`I_k`$ of any fixed size $r$ such that

~~~math
        \min_{a\in I_k}\{\text{least prime factor of }a\}
                         \longrightarrow\infty,\qquad
        \frac{\min I_k}{\max I_k}\longrightarrow1,\qquad
                       \min I_k\longrightarrow\infty .              \tag{3}
~~~

Then the alternatives in (1) are $0$ and $r$. For instance take $1+j k!$ with $j=k,\ldots,k+r-1$. Pairwise coprimality is unnecessary. The larger alternative holds even with the negative log of the largest point probability of the joint reading of fair bits in place of $`V_{I_k}`$. Thus all the Rényi entropies have the same limits after this normalization.

Under growth use $`S_N(x)\ge S_{2N}(x)/2\ge cN`$ and $`V_I\le m\ln2`$. The substantive implication concerns failure. Each separate reading might retain almost all the original count and yet the joint set could be as small as one copy, for example if all outputs determined one another. We must control extra polynomial factors in the **joint** kernel that might create such dependence. The [earlier joint comparison at ordinary minima](../2026-12-19/one-bound-for-divisor-and-ratio-losses-in-joint-binary-counts.md#finite-data-and-the-result) required a vanishing relative loss at a doubling. In (2) this loss is close to a quarter of the log count for two independent blocks.

## Which factors can have a large correlation

Suppose uniform growth fails and use the [degree records and crossing width](a-single-square-root-for-all-coprime-strides.md#choosing-a-width-where-the-excess-and-the-linear-term-agree). Thus $P$ is the minimal polynomial of a nontorsion unit $\alpha$ of degree $d$, and $`P_a`$ that of $\alpha^a$. Every $`P_a`$ has degree $d$ and log Mahler measure $aH$, where $H=\ln M(P)\to0$. Write $H'$ for the least positive log measure of a unit through degree $\lfloor d(\ln d)^5\rfloor$. For $T=nH$ we have

~~~math
  H'\sim H,\quad n=O(d(\ln d)^4),\quad d\ln(2n/d)=o(T),\quad
       S_n(\alpha)\sim2T,\quad S_{2n}(\alpha)\sim3T .                  \tag{4}
~~~

Use the [normalized vectors and estimates (3)–(4)](a-summable-loss-for-prime-strides-inside-one-word.md#the-cost-of-a-shorter-stride) at the common width $n$. For monic integral polynomials $A$ of unit constant term use

~~~math
             h_A=\ln M(A),\qquad e(A)=E_A(n)/T
~~~

where $`E_A(l)`$ is the log volume of the first $l$ coefficient shifts minus $`l h_A`$. Degrees $o(T)$, bounded log measures and bounded $e$ suffice for the rules

~~~math
  \|v_A\|^2=2e(A)+o(1),\quad v_{AB}=v_A+v_B+o(1),\quad
             \langle v_A,v_B\rangle\le o(1)\quad\text{if coprime}.
                                                                         \tag{5}
~~~

Also raising roots to a fixed power $u$ with summed multiplicities acts by $`\pi_u`$, and substitution of $z^u$ acts by its adjoint. Changing the width by a fixed positive factor changes $e$ by $o(1)$, by [the width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). All these errors take the record limit first, for any fixed finite list.

Fix a large constant $C$ and put $J=\ln(1/H)$. At each record and each fixed $a\ge2$ maximize

~~~math
                     -\langle v_{P_a},v_B\rangle
~~~

over monic integral $B$ with unit constant term, $\deg B\le T/\sqrt J$, $`h_B\le1`$, $e(B)\le C$, subject to the following restriction. No root $\beta$ of $B$ may be written

~~~math
               \beta=\xi\gamma^a,\qquad
               \gamma\in\mathbb Q(\beta),\qquad
               \xi\ \text{a root of unity}.                           \tag{6}
~~~

This excludes all cyclotomic factors. The constant polynomial is allowed with vector zero. The list is finite by coefficient bounds. Take a common subsequence along which the maxima tend to $`b_a`$ and $`e(P_a)`$ tends to $`E_a`$ for every fixed $a$. We have $`E_1=1`$ and $`E_a\le1`$. Write $`p_-(a)`$ for the least prime factor.

**Lemma.** For every finite set $D$ of pairwise coprime integers at least two,

~~~math
                 \sum_{a\in D} b_a^2\le 8C,\qquad
                 \sum_{a\in D} (1-E_a)\le1 .                         \tag{7}
~~~

In particular $`b_a\to0`$ and $`E_a\to1`$ uniformly as $`p_-(a)\to\infty`$, since any sequence with least prime factor tending to infinity has a pairwise coprime subsequence.

To prove (7), put $`M=\prod_{a\in D}a`$. The second assertion is [the rotation bound (10)–(11)](a-single-square-root-for-all-coprime-strides.md#grouping-the-losses-by-the-exact-order-of-a-rotation). For the first choose maximizing $`B_a`$ and nonnegative integer weights $`k_a`$. Take the input polynomials $`B_a^{k_a}`$, using **multiplicity** rather than $`k_a`$ separate copies. For each raise the roots to power $`m_a=M/a`$, using the layers $`G_{a,i}`$ of [the common power calculation (7)–(8)](the-loss-on-arbitrary-families-of-rough-strides.md#a-common-power-and-its-multiplicity-layers). The multiplicity at $z$ in layer $i$ is the $i$-th largest among the $`m_a`$ preimage multiplicities. We have

~~~math
         \sum_i e(G_{a,i})\le Ck_a^2+o(1),\qquad
         -\langle v_{P_M},v_{G_{a,1}}\rangle\ge k_a b_a+o(1).          \tag{8}
~~~

Here is why those estimates and the pooling step work under the new hypothesis. The interleaving inequality for the first estimate uses only the degree and log measure bounds, and (5) gives $`e(B_a^{k_a})=k_a^2 e(B_a)+o(1)`$. For $`z=\beta^{m_a}`$ in a layer, some prime $q\mid a$ has the property that $z$ has no $`q^{v_q(M)}`$-th root in $\mathbb Q(z)$. Otherwise Bézout combines the prime power roots to give an $a$-th root there, and $`\gcd(m_a,a)=1`$ then gives an $a$-th root of $\beta$ in $\mathbb Q(\beta)$. This contradicts (6). Consequently every layer is coprime to $`P_M`$, whose roots have $M$-th roots in their own fields. Since $`B_a^{k_a}`$ divides $`G_{a,1}(X^{m_a})`$, the complementary factor is coprime to $`P_a`$. Apply (5) to that quotient and move the adjoint to $`P_a`$ to get the second estimate in (8).

If the same $z$ occurs in a first layer at another stride $a'$, the entire $q$-part of $M$ divides $`m_{a'}`$. Thus its preimage field over $\mathbb Q(z)$ has degree divisible by $q$, by the norm and Bézout. For several such missing primes the degree is divisible by their product. In particular if an irreducible occurs with multiplicity at least $h$ in $l$ first layers, in each of the $l$ lists it occurs with that multiplicity in at least $2^{l-1}$ layers. Indeed the other $l-1$ strides provide distinct missing primes, and all conjugates of a preimage of maximum multiplicity over $\mathbb Q(z)$ have that multiplicity.

For completeness sort the pooled layers into polynomials $`U_j`$ by decreasing multiplicities at every irreducible. Comparisons by lcm and gcd and [submodularity (7)](a-summable-loss-for-prime-strides-inside-one-word.md#a-factor-shared-by-four-powers) give $`\sum_j e(U_j)\le C\sum_a k_a^2+o(1)`$. Give $`U_1`$ weight one. For each $l\ge2$ distribute weight one equally on the indices

~~~math
                      (l-1)2^{l-2}\lt j\le l2^{l-1} .
~~~

Call the weights $`\lambda_j`$, truncated at the length of the pooled list. By the preceding multiplicity count the cumulative weight on all layers reaching any threshold $h$ is at least the number of first layers reaching it. Summing over $h$ shows that $`\prod_a G_{a,1}`$ divides $`\prod_j U_j^{\lambda_j}`$ after clearing denominators. Also

~~~math
             \sum_j\lambda_j^2
                \le1+\sum_{l\ge2}\frac{1}{(l+1)2^{l-2}}\le2 .
~~~

The quotient is coprime to $`P_M`$ and has bounded energy by the [signed combination estimate](removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md#the-circle-estimates-and-the-order-of-limits). Therefore by (5), (8) and Cauchy–Schwarz,

~~~math
           \sum_a k_a b_a
               \le-\sum_j\lambda_j\langle v_{P_M},v_{U_j}\rangle+o(1)
               \le 2\sqrt{2C\sum_a k_a^2}+o(1) .
~~~

Pass to the limit, then use homogeneity and continuity to choose $`k_a=b_a`$. This proves the lemma.

## Paying for every exceptional coordinate

Fix $r$ and take $C=100(r+1)^2$ above. Hold the $r$-element set $I$ fixed while passing to the records. Let $b=\max I$, $u=\min I$, $`Y=\min_{a\in I}p_-(a)`$, $w=\lceil n/b\rceil$, $`R=\prod_{a\in I}P_a`$. Write $Z$ for minus the log of the largest point probability of the joint reading at $\alpha$ of $w$ fair bits. Equality of tuples is exactly equality of remainders modulo $R$ because the irreducibles have distinct measures. Each coordinate is a restriction of the $n$-word and hence

~~~math
           Z\le V_I(n,\alpha)\le r S_n(\alpha)=(2r+o(1))T .
~~~

Use the [ordinary collision estimate (1) and its largest atom version](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) with polynomial $R$ at $w$. Its small rate condition holds since $T/w\to0$ for fixed $I$. We obtain a monic integral multiple $F$ of $R$, with unit constant term, satisfying

~~~math
    \deg F=O_{I}(T/J),\qquad
    \frac{Z}{T}=\frac{w h_F}{T}+e(F)+o(1).                             \tag{9}
~~~

Indeed the negative log collision probability is at most $`r S_n(\alpha)`$, so the theorem bounds the log measure by $`O_I(H)`$ and the excess at $w-\deg F$ by $`O_r(T)`$. The log reciprocal of the collision rate is at least $`J-O_I(1)`$, giving the degree estimate. The width comparison permits $n$ in $e(F)$.

By the [cyclotomic removal lemma](removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md) take a divisor $R B$ of $F$ with all roots nontorsion and $e(R B)\le e(F)+o(1)$. To justify retaining all the $`P_a`$ together, in that proof each $`D_q`$ contains every nontorsion factor with no degree drop at the auxiliary prime $q$. Every $`P_a`$ has this property at every $q$. Impose retention of their product in the final choice of divisor there. Hence

~~~math
     \frac{Z}{T}\ge\sum_{a\in I} a/b+\frac{h_B}{bH}
                   +e(RB)-o(1),\qquad
     h_B\le(2r+o(1))bH,\qquad e(B)\le C .                              \tag{10}
~~~

In fact $e(R)\le r+o(1)$ by coprimality in (5), and $e(B)\le2e(RB)+2e(R)+o(1)$ by the signed combination bound and (5). The degree bound in (9) also gives $\deg B\le T/\sqrt J$ eventually.

Assume $u/b\ge1/2$ and $Y>8(r+1)$. Call $a$ exceptional if some root of $B$ has representation (6). For every such $a$ choose one corresponding irreducible factor. Its log measure is at least $aH'$. Indeed $\gamma$ is a nontorsion algebraic unit of degree at most that of $\beta$ and absolute logarithmic height $1/a$ times that of $\beta$.

**No one factor can be chosen twice.** Otherwise use the same conjugate $\beta$ for both $a,a'$ by transporting the representations. In the multiplicative group of its field modulo torsion, divisibility by both $a$ and $a'$ gives divisibility by $`l=\mathop{\mathrm{lcm}}(a,a')`$ by Bézout. Explicitly take powers of the two roots with exponents $c,c'$ such that $c l/a+c'l/a'=1$, and multiply them. Thus the factor costs at least $l H'$. Since $a,a'$ are distinct, $l\ge uY$ by taking the smaller stride times a nontrivial divisor of the larger. This contradicts (10). Writing $s$ for the number of exceptional coordinates, we obtain

~~~math
                            h_B/(bH)\ge s u/b-o(1).                   \tag{11}
~~~

For a nonexceptional coordinate the correlation with the **whole** $B$ is at most $`b_a+o(1)`$ after changing sign, by its defining maximum. For the exceptional set $D$ use

~~~math
            e(B)+\left\langle\sum_{a\in D}v_{P_a},v_B\right\rangle
                           \ge -\tfrac12\left\|\sum_{a\in D}v_{P_a}\right\|^2
                                 -o(1)\ge-s-o(1)
~~~

by (5). Thus (11) pays for the entire possible decrease at these coordinates up to $s(1-u/b)+o(1)$.

Finally, for $a\ne a'$ in $I$ no root of $`P_{a'}`$ satisfies (6) at $a$. It already has such a representation at $a'$ by degree preservation, so the same lcm argument would give $a'H\ge uY H'$. Also $`\deg P_{a'}=d\le T/\sqrt J`$ eventually by (4) and $\ln(n/d)\ge J$ for late records. Hence every negative cross term in $e(R)$ costs at most $`\max_{a\in I} b_a+o(1)`$. Expanding (10) now gives

~~~math
 \liminf\frac ZT\ \ge
     \ 2r-2r(1-u/b)-
       \sum_{a\in I}(1-E_a)
           -\left(r+\binom r2\right)\max_{a\in I} b_a .              \tag{12}
~~~

The lower limit is along the selected records. By (7), the right side tends to $2r$ as in (3). This proves the near equality at the algebraic inputs.

## Returning to the prime field

Fix a large $k$ and $`I=I_k`$. Increase the algebraic width $n$ to the next multiple $n'$ of $b$, at a cost of $`O_I(1)`$ on log counts. The new common length $n'/b$ is exactly $\lceil n/b\rceil$. We also have

~~~math
          \ln|A_{n'}(\alpha)-A_{n'}(\alpha)|=(2+o(1))T.              \tag{13}
~~~

For the upper bound project the digit cube off the fitting shifts of $P$, as in [the volume bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Representatives of distinct readings give disjoint translates of a cell of the projected integer lattice. The negative log cell volume is $`(n'-d)H+E_P(n'-d)=2T+o(T)`$. The cells fit in a projection of a translated cube of side three, hence a ball of radius $O(\sqrt{n'})$ in dimension $d$, of log volume at most $O(d\ln(2n'/d))=o(T)$. The same proof works for any fixed bounded integer alphabet. The lower bound uses zero in the ordinary set.

Fix one late record so (2) holds strictly with $n'$ in place of $N$ and $`S_{2n'}(\alpha)<2n'(\ln2)/8`$. Use [repetition and reduction](a-summable-loss-for-prime-strides-inside-one-word.md#the-count-in-one-prime-cycle) with an auxiliary prime $l\sim N/n'$ and $l n'\le N$. For a root $\theta^l=\alpha$, the powers $1,\theta,\ldots,\theta^{l-1}$ are independent over $\mathbb Q(\alpha)$ for large $l$. At length $l n'/b$ split the **common word** into its $l$ residue classes. In coordinate $a$ the class with residue $i$ contributes a reading at $\alpha^a$ times $\theta^{ai}$. These multipliers are linearly independent over the base field as $l>b$. Hence two words have equal joint readings precisely when their tuples agree on every residue class. There are $l$ independent copies of the algebraic experiment, so both log support and minus log peak multiply by $l$. The possible extra $o(l)$ bits at length $\lceil N/b\rceil$ cannot increase the peak probability, by convolution.

The entire binary partition through $2N$ survives on a positive proportion of the primes at one eligible $x$ per such prime, as in the cited argument. Each coordinate uses only the first $N$ sites, so equality of tuples and their probabilities survive. The upper bound for differences transfers as well, since algebraic equalities still hold on reduction, and at most $o(l)$ additional positions contribute at most $o(l)\ln3$ to the log count. Thus for each fixed $k$ and arbitrarily accurate approximations to the chosen record limits, all sufficiently large $N$ admit the required multipliers on a positive proportion of the primes. The proportion may depend on $k$ and the accuracy. This proves (1) by (4), (12) and (3).

## One exact collision and the values it can carry

There is a version involving just one output set. In the two-stride problem let $a=k!-1$, $b=k!+1$, $m=\lceil N/b\rceil$ and

~~~math
      D_{k,N}(x)=
       \{f(x^b): f(x^a)=0,\quad
                  f(X)=\textstyle\sum_{i\lt m}e_i X^i,\quad e_i\in\{-1,0,1\}\}.
~~~

This lies in $`A_N(x)-A_N(x)`$. With the same restrictions as in (1),

~~~math
 \boxed{\displaystyle
   \lim_{k\to\infty}\liminf_{N\to\infty}
       \max_{p,x}\frac{\ln |D_{k,N}(x)|}{\ln |A_N(x)-A_N(x)|}
     =\begin{cases}
            0&\text{under uniform growth},
            \\ 1&\text{under failure}.
       \end{cases}}                                                 \tag{14}
~~~

Again the inner upper limit gives the same result. Under growth use $`|D_{k,N}|\le3^m`$ and $`S_N\ge cN`$. Under failure, some first coordinate of $`U_{I_k}`$ has at least $`\exp(V_{I_k}-S_N)`$ different second coordinates. Choose a representative word in this fiber and subtract it from the others. The differences vanish **exactly** in the first coordinate and stay distinct in the second. Apply the simultaneous estimates (12)–(13) after reduction.

The same proof permits requiring vanishing at all but one stride in a list as in (3). For any choice of the remaining stride the count is at least $`\exp(V_I-(r-1)S_N)`$. Thus to prove growth it would suffice, even for one prescribed such family, to show a loss of any fixed positive power of the difference count for arbitrarily large $k$ and then arbitrarily large $N$. This loss remains open.
