# Entropy from any fixed number of choices at a random power

Each step of a walk chooses an exponent and then a letter. Reveal the exponents and ask how much entropy remains in the sum. We allow any fixed number of letters with any probabilities. Their values can be **arbitrary distinct elements of the field**, chosen before sampling, and can vary as the field changes.

The proof uses the entropy of a letter given a partition of its alphabet. This treats a collision that permits different substitutions at different positions. Repeating the list before rotating it keeps the cost of the wrap small, even when the letter values have no short representations.

## The sampling theorem

Use either of two settings.

* At an $n$-bit prime $p$ take $`x\in\mathbb F_p^\times`$ of order at least $n$, $1\le N\le n$, and put

~~~math
 \gamma=\min\left(\{1/100\}\cup
      \{\ln M(\beta):\ \beta\text{ a nontorsion algebraic unit of degree }
           \le n/20\text{ reducing to } x\}\right).
~~~

* In characteristic zero take $x$ a nontorsion algebraic unit, $\gamma=\ln M(x)$ and any positive $N$. The alphabet may lie in any field containing $x$.

Here $M(\beta)$ denotes Mahler measure. Take $`0<\sigma\le\gamma`$ with $\sigma\to0$ and $B=N\sigma\to\infty$. Use nats. Fix a finite alphabet $\mathcal A$ of size $s\ge2$ and a probability law $\pi$ of full support and entropy $h$. Choose distinct values $`a_u`$ for $u\in\mathcal A$ in the field. Take independent uniform positions $`I_1,\ldots,I_k`$ in $[0,N)$, where $k/B$ tends to a positive finite limit. Independently sample iid letters $`X_j`$ of law $\pi$. Write $E(I)$ for the entropy at the realized list of

~~~math
                         \sum_{j=1}^k x^{I_j} a_{X_j}.
~~~

For every fixed $\epsilon>0$ we have, uniformly in the alphabet values,

~~~math
   \boxed{\displaystyle
       \Pr\{E(I)<\min(kh,B)-\epsilon B\}
                         \le \exp(-\Omega_\epsilon(B)).}              \tag{1}
~~~

The bound also holds without replacement. Constants can depend on the fixed law and limiting sample ratio. Uniformity in (1) refers to each choice before drawing the positions. A simultaneous conclusion holds for any family of $\exp(o(B))$ choices, by a union bound. Zero-probability letters can simply be discarded.

The [earlier binary comparison](../2026-12-21/overlap-at-every-prescribed-translation-below-the-mask-threshold.md#several-prescribed-multipliers-on-one-random-list) permits one nonzero multiplier per colour with a fair bit. The [polynomial alphabet comparison](the-rank-of-translated-polynomial-spaces-and-entropy-of-paired-bits.md#the-sampling-theorem) uses an upper bound on how many letters can lie in each affine subspace. For example, the three vertices of a triangle fail that condition because two vertices on a line already exceed $\sqrt3$. They are allowed in (1).

## One power in a disclosed block

Here is a consequence for the [unlabelled walk](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#bounds). Suppose uniform exponential growth fails. Take nontorsion units $\alpha$ of degree $d$ at successive strict records of positive log measure $H\to0$. Every power $\alpha^r$ has degree $d$ and log measure $rH$ by [norm descent](the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices). Take any reductions $x$ at $n$-bit primes with $d\ln(6n)=o(nH)$. Such primes can be taken arbitrarily large at each unit by the [selection of long reductions](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth).

Write $K$ for the first positive count at which the entropy of the walk in **bits** is at most the count. Then $K\sim nH/\ln2$ by the [sparse sum law and bracketing](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#the-abelian-direction). Split the first $n$ exponents into consecutive blocks of any fixed length $r\ge2$, dropping an incomplete last block. Draw $k$ blocks uniformly with or without replacement. Reveal the block indices. In each slot choose an offset independently and uniformly from $0,\ldots,r-1$ and add the corresponding power. If $k/K\to t\in(0,\infty)$, the entropy in **bits** given the realized blocks satisfies

~~~math
    \boxed{\displaystyle
         \frac{\mathsf H_2(\text{sum at the given blocks})}{K}
                 \longrightarrow \min(t\log_2 r,1)}                 \tag{2}
~~~

in probability, with exponentially small failure at fixed tolerance. Thus after revealing all but the last two binary digits of each exponent, $K/2+o(K)$ draws suffice for $K-o(K)$ bits. At that count the sum and the revealed blocks leave only $o(K)$ bits of uncertainty about all the chosen offsets combined.

Indeed apply (1) at $\alpha^r$ with $N=\lfloor n/r\rfloor$, $\sigma=rH$ and letters $1,\alpha,\ldots,\alpha^{r-1}$. Then $B\sim nH$. All readings have log support at most $nH+O(d\ln(6n))$ by the [embedding count](signed-sums-on-shifted-intervals-and-distinct-conjugate-orbits.md#how-much-is-lost-by-adding-coordinates). All equalities are reflected by reduction since nonzero differences have absolute norm at most $`e^{nH}(2k)^d<p`$ eventually. This also proves (2) for nonuniform offsets with $`\log_2 r`$ replaced by the entropy of the offset.

More generally, draw $k$ independent uniform exponents on the full interval and reveal the containing part of each exponent for **any partition into $o(n)$ intervals**. The conditional entropy in bits is $(1+o(1))K$ for every fixed $t>0$. To see this choose a fixed $r$ with $`t\log_2 r>1`$ and reveal the aligned $r$-blocks as well, disclosing the exact exponent for a final incomplete block. This last block has probability below $r/n$ on each draw. Conditioning on its occurrences and using (2) on the remaining draws gives $(1+o(1))K$ bits in mean. Given the aligned blocks the interval labels cost $o(K)$ in mean, since only $o(n)$ aligned blocks cross any boundary, each permitting at most $r$ labels. Dropping the extra information proves the assertion, also in probability by the uniform support upper bound.

## The input on individual powers

For a list of field elements called directions, give each direction an independent Poisson number of offers of mean $v$. Reveal all the counts and independently accept each offered copy with probability $`p_0`$. Write $`f_v`$ for the conditional entropy of the sum of accepted directions given the counts, averaged over them. The list is allowed to have repeated values.

We use the following scalar input for **each fixed integer $q\ge2$**. For any $\eta>0$, on a further subsequence of every subsequence there is $`L_0>0`$ such that for all sufficiently small fixed $`\delta_0>0`$, eventually, putting $`p_0=e^{-L_0/\delta_0}`$ and $`v_0=\delta_0\sigma/p_0`$,

~~~math
        f_{v_0}((x^i)_{i\in I})\ge
               \sigma|I|-\eta qB
                    \qquad (I\subseteq[0,qN)).                      \tag{3}
~~~

In characteristic zero use [the sparse probe bound](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) and the [scaling and large-support cases](../2026-12-21/overlap-at-every-prescribed-translation-below-the-mask-threshold.md#sparse-probes-on-the-doubled-interval). These hold on arbitrary sets. Bernoulli and Poisson offers at this rate differ by $`O(qN v_0^2)=o(B)`$ in entropy, by coupling at fixed parameters and charging $\ln2$ per unmatched coin.

At a prime we detail the change from two copies in that proof to $q$ copies. Let $\rho$ be the minimum log binary support per position over nonempty masks in the first $n$ positions, and take a subsequence on which it converges. If it stays positive, each mask through $qn$ has rate at least $\rho/q$ by keeping its largest piece on a length-$`n`$ block. The same large-support case applies. Otherwise use the [proof of the doubled cutoff](../2026-12-21/overlap-at-every-prescribed-translation-below-the-mask-threshold.md#why-the-prime-cutoff-works-up-to-twice-the-bit-length). In its notation $`C_t(m)`$ minimizes log covolume plus $t$ times codimension among sublattices of integral relations on the first $m$ sites. Write $`D_t(m)`$ for the codimension of a largest-rank minimizer. With $a=\ln\sqrt2$ and $`b=C_a(n)/n`$, the bounds there give

~~~math
       b\le96\rho,\qquad D_a(2n)\le 4nb/\ln(1/b).
~~~

Thus $b\to0$. At width $2n$ the minimizer is nonzero, so its codimension cannot increase at subsequent widths by the [shift inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Put $`v_*=\ln(1/b)/(32b)`$. Testing the old minimizer and using subadditivity gives

~~~math
         C_{v_*}(2qn)\le 2C_{v_*}(qn)
              \le 2qnb+2v_*D_a(2n)\le 2qnb+n/4<\ln p .
~~~

The [common factor and projection proof](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) now applies at widths $qn,2qn$. The factor through $x$ has degree at most $`D_a(2n)=o(n)`$ and divides the minimizing relations at $a$ on the original mask attaining $\rho$. As in the doubled proof those rows have rank at least $(1-48\rho/a)$ times the mask size and log determinant at most $48\rho$ times that size. Thus the factor has log measure $o(1)$ and yields a nontorsion unit, with the root-of-unity exclusion still using only the original $n$ positions. Its log measure is at least $\gamma$. The projection bound costs at most $`40v_*e^{-2v_*}`$ times the number of offered positions in log multiplicity, or $o(B)$ on average at fixed probe parameters. Apply the characteristic-zero estimate there, first using Bernoulli offers. This proves (3).

## Comparing lists of differences

The function $`f_v`$ increases with the list and is submodular on labelled lists. Adding one independent term increases entropy by its information in the enlarged sum. More independent noise decreases this information. This proof works given all counts, including those of directions not used.

Suppose each direction in a target list is a sum of at most $C$ entries of a source list, and each source entry occurs at most $C$ times across these expressions. Then

~~~math
           f_{v'}(\text{target})\le
                 (1+C^2v'/v)f_v(\text{source}).                      \tag{4}
~~~

This is the [list comparison (4)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#entropy-of-a-block-subspace). For clarity, split the source offers into $C$ independent groups of rate $v/C$ and reveal the group counts. For a new coin on a target direction use one group per summand, adding the same coin times the summand to each group and using plain noise for unused groups. The sum of their outputs is the target test in source noise. Given the coin and counts the outputs are independent. Hence their separate informations sum to an upper bound. Summed over target directions this costs at most $`C f'_{v/C}(\text{source})`$, by the reuse bound and Poisson differentiation in the common rate. That derivative is at most $`C f_v(\text{source})/v`$ by concavity from independent addition. Insert all target offers at this initial cost and condition on the source to obtain (4). Group counts can be pooled since the coin sum law depends only on their totals per direction.

For a list $E$ let $E^\pm$ include each direction and its negative. We also have

~~~math
                  f_v(E^\pm)+f_v(E)\le2 f_{2v}(E).                 \tag{5}
~~~

Indeed with three independent copies $`A_1,A_2,A_3`$ of the sum for $E$, the pair $`(A_1+A_3,A_2+A_3)`$ determines $`A_1-A_2`$. Given the difference it still has entropy at least that of $`A_3`$, by conditioning further on the first two sums. Condition throughout on all three lists of counts.

## An inequality on partitions

For a partition $P$ of $\mathcal A$ define

~~~math
       r(P)=\mathsf H(X\mid P(X))/h,\qquad
       d(P)=\frac{\#\{\{u,v\}:u\ne v,\ P(u)=P(v)\}}{\binom{s}{2}},
~~~

where $X$ has law $\pi$ and $P(X)$ is its class. Write $P\wedge Q$ for the common refinement and $P\vee Q$ for the partition generated by identifying every pair identified in either. Both $r$ and $d$ increase under identifications and are supermodular. Indeed $\mathsf I(P(X);Q(X))\ge\mathsf H((P\vee Q)(X))$ since the latter class is determined by each of the two. The joint labels determine the meet and conversely. For $d$ use inclusion and exclusion on pairs.

A pattern $\mathcal P$ assigns a partition $`P_i`$ to each $`0\le i<N`$. Extend $r,d$ by averaging over sites. At site $i$ put in the list $E(\mathcal P)$ the directions $`x^i(a_u-a_v)`$ for **all ordered distinct pairs** in a common class of $`P_i`$. The following consequence of (3) is the main comparison. For each tolerance $\epsilon>0$ and fixed $s$, choose $q$ sufficiently large in (3) and $\eta$ sufficiently small. There is a constant $`C_*`$ depending only on the tolerance and $s$ such that for any list $E$ of directed pairs at the $N$ sites generating the respective partitions by connectivity,

~~~math
              \boxed{\displaystyle
                 f_{C_*v_0}(E)\ge B(r(\mathcal P)-\epsilon).}        \tag{6}
~~~

All rates here use the same $`p_0`$. The statement is uniform over the values of the distinct letters, all patterns and the nonconstant letter law. Only scalar probes are assumed in (3).

### Removing the dependence on the starting position

Repeat the pattern $q$ times on consecutive periods, using the actual powers through $qN$. Let $`F_v(\mathcal P)`$ be the mean of $`f_v`$ on the complete ordered pair lists of these repetitions over the $N$ choices of cyclic phase, divided by $qB$. This function is invariant under rotating the pattern. A phase is a subinterval of $q+1$ copies of the original pattern, up to a common invertible scaling. By subadditivity,

~~~math
              F_v(\mathcal P)\le
                       (1+1/q) f_v(E(\mathcal P))/B .                \tag{7}
~~~

If some fixed distinct pair lies together on a fraction $\rho'$ of the sites, (3) gives $`F_v(\mathcal P)\ge\rho'-\eta`$ for all $`v\ge v_0`$. Indeed retain just that one ordered difference wherever available, then divide by $`a_u-a_v`$.

For two patterns the common pair list is exactly the list of their meet. Every ordered pair in the join is obtained by following a path of at most $s-1$ edges in the union at the same site. Thus (4) applies from the union to the join with a constant depending only on $s$. By submodularity on lists, for $T\ge1$,

~~~math
   F_v(\mathcal P\vee\mathcal Q)+F_v(\mathcal P\wedge\mathcal Q)
      \le(1+C_s/T)\big(F_{Tv}(\mathcal P)+F_{Tv}(\mathcal Q)\big).   \tag{8}
~~~

Here we used exactly the same phase on both lists before averaging.

### A maximizing pattern is almost constant

Fix $`0<\eta<1/10`$. Use the finite maximum

~~~math
       D_v=\max_{\mathcal P}
             \big\{r(\mathcal P)+\eta d(\mathcal P)^2
                                      -F_v(\mathcal P)\big\}.
~~~

It is nonincreasing and between zero and $1+\eta$, the lower bound following from the pattern of singleton classes. Take $\tau>0$ small in terms of $s,\eta$, then $T$ large enough that $`C_s/T\le\tau`$. Among $`v=v_0,Tv_0,\ldots,T^{J-1}v_0`$ for $J>2/\tau$ there is a $v$ with $`D_v-D_{Tv}\le\tau`$.

Let $\mathcal P$ maximize at $Tv$ and take **any** rotate $\mathcal Q$. Write $d=d(\mathcal P)=d(\mathcal Q)$ and $e=d(\mathcal P\vee\mathcal Q)-d$. Both patterns attain the same maximum. Supermodularity implies $d(\mathcal P\wedge\mathcal Q)\ge d-e$. Therefore the sum of the two squared terms for join and meet exceeds or equals $2d^2+e^2$. This follows by expanding the squares about $d$ and using the nonnegative sum of the linear terms. Using (8) and $`F_{Tv}(\mathcal P)\le1+\eta`$ gives

~~~math
         2D_v\ge2D_{Tv}+\eta e^2-2\tau(1+\eta).
~~~

In particular $e\le\sqrt{5\tau/\eta}$. The fraction of sites on which the partitions differ is at most $2\binom{s}{2} e$, since at each disagreement the join adds at least one pair to one of the two partitions. Choose $\tau$ so that this fraction is at most $\eta$. Averaging over rotations shows that some partition occurs on at least $1-\eta$ of the sites. Indeed two independent uniform sites have the same partition with probability at least $1-\eta$, bounded above by the largest frequency.

If this partition is discrete, $r(\mathcal P)\le\eta$. Otherwise some fixed pair occurs together on at least $1-\eta$ of the sites, giving $`F_{Tv}(\mathcal P)\ge1-2\eta`$. In both cases $`D_{Tv}\le3\eta`$. Thus **all** patterns satisfy $`F_{T^Jv_0}(\mathcal P)\ge r(\mathcal P)-3\eta`$.

### Returning to the given directed edges

Take $1/q\le\eta$. By (7), with $`v_1=T^Jv_0`$,

~~~math
              f_{v_1}(E(\mathcal P))\ge B(r(\mathcal P)-4\eta).
~~~

Paths as in (8) allow (4) from $E^\pm$ to $E(\mathcal P)$. Thus $`f_{v_2}(E^\pm)\ge B(r(\mathcal P)-5\eta)`$ for $`v_2`$ a sufficiently large fixed multiple of $`v_1`$. If $`f_{2^m v_2}(E)\ge B`$ the desired lower bound holds there. Otherwise, among $m\ge 1/\eta$ successive doublings up to this rate there is one with $`f_{2u}(E)-f_u(E)\le \eta B`$. By (5) and monotonicity,

~~~math
          f_{2^m v_2}(E)\ge f_u(E)\ge f_{v_2}(E^\pm)-2\eta B .
~~~

Taking $7\eta\le\epsilon$ proves (6). This comparison also covers multiple copies of a directed edge by keeping just one.

In terms of the desired offer rate $`\delta\sigma/p_0`$, set $`\delta_0=\delta/C_*`$ and $`L=C_*L_0`$. Thus $`p_0=e^{-L/\delta}`$ and (6) holds on the subsequence from (3) with $L$ fixed **before** choosing a sufficiently small fixed $\delta$.

## From the partition bound to a random sum

We prove (1) first with replacement. Let $Y$ be the observed sum. Given $I,Y$ draw $X'$ independently from the conditional law of the word $X$. The two words are conditionally independent with this law. Record $`W=(I_j,X_j,X'_j)_{1\le j\le k}`$. It is exchangeable and each of $(I,X)$ and $(I,X')$ has its original product law. A letter $l=(i,u,v)$ has value $`g_l=x^i(a_u-a_v)`$. The sum of the values is zero. The entropy identity is

~~~math
            \mathsf H(W)=k(\ln N+2h)-\mathbb E E(I).                \tag{9}
~~~

Indeed given $I$, the sampled sum is determined by each word, and its entropy is counted just once.

### A prefix and a short block

Take a small fixed $\kappa>0$. Use a prefix $A$ of length $j$ followed by a block of $m$ letters, with sum of values $Z$. We can take

~~~math
       j\le\kappa m,\qquad j+m\le k/2,\qquad
       \theta=m/B\gg_\kappa1,\qquad b_j-b_{j+m}\le\kappa ,
~~~

where $`b_l`$ is the entropy of the next letter given the first $l$ letters. By exchangeability $`b_l`$ decreases. Up through $k/2$ it lies in $`\ln N+O_s(1)`$ by (9) and the upper bound $\ln N+2\ln s$. Use a fixed number of successive blocks exceeding this bounded variation divided by $\kappa$, each at least $1/\kappa$ times the preceding total, starting with a sufficiently small fixed fraction of $k$.

Let $`P_A`$ be the one-letter law after the prefix. Both the block and the suffix determine $Z$ given $A$, since the sum of all values vanishes. Charging their mutual information and bounding each remaining one-letter entropy by $`b_j`$ gives

~~~math
        \mathsf H(W)\le k\,\mathbb E\mathsf H(P_A)
                       -\mathsf H(Z\mid A)+O_s(j).                   \tag{10}
~~~

In particular $`\mathsf H(Z\mid A)=O_s(k)`$ from (9), even with arbitrary field elements in the alphabet.

Mark letters with $`P_A(l)\ge\zeta/N`$ for a small fixed $\zeta>0$. At each site $i$ form the partition $`P_i`$ into connected components of the marked pairs $(u,v)$ there. Put $`r_*=\mathbb E r(\mathcal P)`$ for the resulting random pattern.

We claim

~~~math
   \mathbb E\mathsf H(P_A)\le\ln N+(1+r_*)h+
             O_{\pi,s}(\sqrt\kappa+\zeta\ln(1/\zeta)).              \tag{11}
~~~

The first two entries of a letter cost at most $\ln N+h$ on average. The unmarked mass is at most $s^2\zeta$. Record the unmarked flag and pay the full alphabet cost on failure. For a marked pair, use as comparison law for $v$ the restriction of $\pi$ to $`P_i(u)`$, normalized. The resulting cost is $`-\ln(\pi(v)/\pi(P_i(v)))`$, a bounded nonnegative function of $A,i,v$. We may include its value for unmarked letters for an upper bound.

Conditional on $A$, the law of $(i,v)$ is within $`O_s(\sqrt\kappa)`$ in mean total variation of the uniform position and independent letter of law $\pi$. Indeed the remaining list $(I,X')$ is independent of its own prefix before the other word in $A$ is disclosed. That extra disclosure has entropy at most $j\ln s$. Thus the expected divergence of the remaining list from product is at most $j\ln s$. By subadditivity and exchangeability each marginal has expected divergence at most $j\ln s/(k-j)$. Apply Pinsker. Under the reference law the mean cost above is exactly $`r_* h`$. This proves (11).

### Charging the block sum

Given $A$, use the marked directed pairs as the source list of (6). Keep each marked letter with distinct endpoints once. Give its value independent Poisson offers of mean $`\delta\sigma/p_0`$ and acceptance probability $`p_0=e^{-L/\delta}`$. Call the resulting sum $`Y_*`$ and its counts $C$. By (6), for any fixed accuracy $`\epsilon_0>0`$, passing to the indicated subsequence,

~~~math
                \mathsf H(Y_*\mid A,C)\ge B(r_*-\epsilon_0).        \tag{12}
~~~

For precision, we give the transfer from this independent experiment to the block. Given the prefix, the block has expected divergence at most $\kappa m$ from $`P_A^{\otimes m}`$ by the choice of $`b_j-b_{j+m}`$. The information of one letter on the rest given the prefix is at most $\kappa$ by the same choice and exchangeability. These are the assumptions of the [dummy-slot comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available).

Take an independent binomial count with parameters $m,1/2$ and sum the values of this many initial block letters. Write $Q$ for the resulting sum law given $A$. Its mean entropy is at most $\mathsf H(Z\mid A)+\kappa m+\ln(m+1)$ by (5) of that comparison. In particular it is $`O_s(B)`$, with constants allowed to depend on the limiting ratio $k/B$. This bound replaces the embedding count used there. All the remaining inequalities of that comparison use only the additive group. Explicitly, writing $`\Delta_{p_0}(Q,g)`$ for the entropy increase on adding $g$ with probability $`p_0`$ and zero otherwise, they give

~~~math
 \mathbb E\sum_{l\ \mathrm{marked}}\Delta_{p_0}(Q,g_l)
       \ll \frac{Np_0}{\zeta}
         \left(1+\frac1\theta+\ln(1/p_0)
                            (\sqrt\kappa+O(m^{-1/2}))\right).
~~~

Indeed the mean divergence in its (7) is at most twice the mean entropy of $Q$ divided by $m$, plus $2\kappa$. Use its total variation estimate (6) and the mass threshold $\zeta/N$ in its one-coin comparison (8).

Add the independent probes to the thinned sum. Each offer costs at most its initial information gain by data processing. The result has entropy at least that of the independent probes given the prefix and counts by conditioning also on the thinned sum. Hence

~~~math
 \mathsf H(Y_*\mid A,C)
   \le \mathsf H(Z\mid A)
      + B\left[\kappa\theta+
            O\left(\frac{\delta(1+1/\theta)+L\sqrt\kappa}{\zeta}\right)
                       +o(1)\right].
~~~

Fix $`\epsilon_0,\zeta`$ first, then $L$ from (6), then sufficiently small $\kappa$, and finally sufficiently small $\delta$ using the lower bound on $\theta$. By (9)–(12),

~~~math
           \mathbb E E(I)\ge (1-r_*)kh+r_*B
~~~

up to arbitrarily small multiples of $B$. The right side is at least $\min(kh,B)$ regardless of $`r_*`$. The argument gives the bound on a further subsequence of every subsequence, hence on the full sequence. Changing one sampled position changes $E(I)$ by at most $h$, by conditioning on the digit for that slot. Bounded differences gives the exponential assertion. For sampling without replacement condition on all positions being distinct, an event of probability $\exp(-O(k^2/N))=\exp(-o(B))$. This completes the proof.

## A test with four choices

For example at an $n$-bit prime use $K$ from the unlabelled walk. Draw $\lfloor K/2\rfloor$ independent uniform block indices in $[0,\lfloor n/4\rfloor)$ and reveal them. In each block choose one of the four powers uniformly and independently. Write $`E_4`$ for the mean entropy in bits of the resulting sum given the blocks. Then

~~~math
  \boxed{\text{Uniform exponential growth}\quad\Longleftrightarrow\quad
       E_4\le (1-c)K\text{ for some absolute }c>0
                  \text{ at every sufficiently large input}.}      \tag{13}
~~~

One may restrict the test to order above $p^{1/3}$. Under failure (2) gives $`E_4/K\to1`$ on the selected reductions. Conversely uniform growth gives $K\gg n$ by the [walk bounds (1)](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#bounds), since $A\le K+1$ there. Put $m=\lfloor K/2\rfloor$ and $N=\lfloor n/4\rfloor$. The expected number of blocks occurring exactly twice is $\binom m2 N^{-1}(1-1/N)^{m-2}\gg K$. In each such block interchanging the two offsets changes no sum and costs $3/4$ bit in mean, by first revealing the unordered pair. These swaps are independent on disjoint slot pairs. This proves a fixed loss.

The size of the four-letter alphabet is fixed. The number of positions and $K$ still vary. What remains open is to force a fixed loss also when $K/n$ is small, where the repeated-block argument alone gives only $O(K^2/n)$ bits.
