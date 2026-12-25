# Predicting the positions of a return from a fraction of its draws

## A family of sets in the original prime cycle

Use [the list of actual powers](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) at a minimizing pair on the retained bands under failure of uniform growth. Thus $n$ is the bit length, $S=ns$ is the full binary log count, $s\to0$, and we take $2l$ independent uniform draws from $[0,n)$ with $2l/S\to t$. Write $\alpha$ for the lifted minimizing unit and $H=\ln M(\alpha)\sim s$ for its log Mahler measure. There are $l$ signs of each kind. Condition on the signed sum of their powers returning to zero. We work in the range $`0\lt t<1`$.

**Theorem.** There is a deterministic family $\mathcal F$ of $\exp(o(S))$ sets of positions of size $(t+o(1))n$. With probability tending to one, some member contains all but $o(S)$ of the draws, counted with multiplicity. In fact we can choose a random member $`A_*`$ under this law such that for any prescribed positive fraction of the slots, of either sign in any proportions, an observer given those draws can predict $`A_*`$ up to $o(n)$ symmetric difference in probability.

The family can be chosen with the following restriction. For each fixed $m\ge2$, uniformly in $A\in\mathcal F$, intervals $I\subseteq[0,n)$ and residues $a\bmod m$,

~~~math
      \boxed{\displaystyle
            \#\{i\in A\cap I:i\equiv a\bmod m\}
                       =\frac{|A\cap I|}m+o(n).}                       \tag{1}
~~~

The same holds for any fixed Boolean combination of members and their cyclic translates. Consequently every Fourier coefficient $`\sum_{i\in A} e^{2\pi\mathrm i \theta i}`$ is $o(n)$ for $\theta=r/m+O(1/n)$ with $r/m$ fixed and nonintegral, by partial summation in (1).

Localization to a single interval is not forced at exponential precision. At the same return exponent one can restrict **all** draws to any fixed finite union of intervals of total size $(t+o(1))n$. Indeed this restriction costs $(t\ln(1/t)+o(1))S$ in negative log probability. The two halves are still independent copies. By the [embedding count (9)](what-a-partial-word-reveals-about-a-return.md#costs-on-a-single-interval) on each piece, their common output support has size at most $\exp(tS+o(S))$. Cauchy–Schwarz and the unrestricted return estimate give equality in the exponent. This comparison of exponents does not determine which shapes occur with high conditional probability.

The [character estimate (14)–(15)](#one-character-for-many-tests-of-membership) below uses one character per set to recover simultaneous intersections of translates. It also bounds the packing number of any family satisfying the same entropy constraint.

## Conditional one-draw laws

Throughout the proof use probabilities under the return unless stated otherwise. For a prescribed group of slots $P$ write $`Y_P`$ for its draws in the prescribed order. Write $`D_P`$ for their relative entropy from independent uniform positions. The [partial word theorem (1)](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) gives

~~~math
       D_P=|P|\ln(1/t)+o(S)                                           \tag{2}
~~~

whenever $P$ and its complement have sizes bounded below by a fixed positive multiple of $S$. Indeed this divergence is the conditional mean of the log likelihood ratio. The estimate is uniform by taking subsequences. In particular disjoint groups with a positive fraction left unused have mutual information $o(S)$, for any fixed positive proportions.

Use a group $P$ containing a fixed positive fraction of each sign with a fixed positive fraction of each sign left over. Given $`Y_P`$, let $`q_+,q_-`$ be the laws of one more draw of each sign. Write $U$ for the uniform law on the positions. Then

~~~math
                \mathbb E D(q_\pm\Vert U)=\ln(1/t)+o(1).               \tag{3}
~~~

For either sign the increment of $`D_P`$ on adjoining one slot of that sign is the expected divergence in (3). It increases weakly with inclusion of the conditioning group by separate exchangeability of the two signs and conditioning reducing entropy. Bound it above and below by the average increments from adding or removing a sufficiently small fixed fraction of that sign. Apply (2) to each endpoint.

If $B$ is a disjoint group of positive fraction leaving a positive fraction outside $P\cup B$, put $`Q_{P,B}=\bigotimes_{i\in B}q_{\mathop{\mathrm{sign}}(i)}`$. By (2)–(3) and the chain rule,

~~~math
        \mathbb E D(\mathcal L(Y_B\mid Y_P)\Vert Q_{P,B})=o(S).        \tag{4}
~~~

Indeed subtract the sum of the single-draw divergences in expectation from $`D_{P\cup B}-D_P`$.

## The two signs predict the same set

For a small fixed $\eta>0$ take the union $J$ of the two sets where $`q_\pm(i)\ge\eta/n`$. We claim

~~~math
                         \mathbb E |J|\le tn+o(n).                    \tag{5}
~~~

Choose $B$ as in (4) with at least $\gamma S$ draws of each sign for a fixed $\gamma>0$. Write $`Z_B`$ for its signed sum. The partial word theorem gives $`\mathsf H(Z_B)\le tS+o(S)`$. We will prove

~~~math
                 \mathsf H(Z_B\mid Y_P)\ge s\mathbb E |J|-o(S).       \tag{6}
~~~

Partition $J$ into disjoint sets $`J_+,J_-`$ on which the respective probabilities are at least $\eta/n$. Given $`Y_P`$ use the reference law $`Q_{P,B}`$. For each plus draw taken at $`i\in J_+`$ mark the draw independently with probability $`\eta/(n q_+(i))`$, and likewise for minus draws. All others stay unmarked. Use the same marking kernel under the true law, so (4) is unchanged. Under the reference law and given the marks, the marked draws are independent and uniform on their respective sets, independent also of the unmarked draws.

Fix a small $\delta>0$. For each sign with $`|J_\pm|\ge\delta n`$, except with reference probability $`\exp(-\Omega_{\delta,\eta,\gamma}(S))`$, the number $`m_\pm`$ of marks of this sign is at least $`\gamma\eta s|J_\pm|/2`$ by the binomial tail bound. The true probability of the exceptional event is $o(1)$ by (4), comparing the joint laws including $`Y_P`$ and the marks and using binary relative entropy. Ignore smaller sets of sites for this estimate.

For good marks the reference sum given $`Y_P`$ and the marks has Rényi entropy at least

~~~math
                    s(|J|-2\delta n)-o(S)
~~~

at order $\tau=c/(c-1)$ for fixed $c>\max(1,2/(\gamma\eta))$. Indeed keep just the indicated uniform draws. In the [trial comparison for prescribed counts (10)–(11)](what-a-partial-word-reveals-about-a-return.md#costs-on-a-single-interval), for each retained sign use $n^3$ cells per site of $`J_\pm`$ with success probability $`m_\pm/(n^3 |J_\pm|)`$. Conditioning on the mean counts and comparing samples costs $o(S)$. The total site activity is at most $`O_\delta(s)`$ on disjoint sets and at least $\gamma\eta s/2$ on each kept site. The [rare trial estimate (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) on width $n$ gives the claimed rank bound. Independent unmarked sums cannot decrease Rényi entropy.

Use the [variational inequality (4)](shannon-entropy-on-critical-samples.md#variational-identities) for each good conditioning. The true Shannon entropy is at least the reference Rényi entropy minus $c$ times the conditional divergence of the draws. In expectation this divergence is $o(S)$ by the chain rule in (4). Dropping the bad cases and letting $\delta$ decrease proves (6), hence (5).

Each law $`q=q_\pm`$ has $q(J)\ge1-\eta$. Take $\eta\to0$ slowly enough that (5) holds. Set $`z=|J|/n`$ and let $`H_{\rm bin}`$ denote binary Shannon entropy in nats. Grouping by membership in $J$ gives

~~~math
      D(q\Vert U)\ge (1-\eta)\ln(1/z)-H_{\rm bin}(\eta)
                 +(1-\eta)D(q(\cdot\mid J)\Vert U_J)
~~~

with $`U_J`$ uniform on $J$. By Jensen, (3) and (5), $\mathbb E z\to t$, $\mathbb E\ln(1/z)\to\ln(1/t)$ and both expected conditional divergences tend to zero. Since $-\ln z$ has second derivative at least one on $(0,1]$, we have $z\to t$ in mean square. Pinsker's inequality gives for this choice $J=J(P)$,

~~~math
           |J|/n\to t,\qquad
            \|q_\pm-U_J\|_{\rm TV}\to0                                \tag{7}
~~~

in probability and in mean. We may always replace an atypical size by a fixed set of size $\lfloor tn\rfloor$ on an event of probability tending to zero.

## Recovering the set from another group

Let $B$ be as in (4), allowing just one sign. All but $o(S)$ draws of $B$ lie in $J(P)$ in probability, by (7) and the expected number of misses given $`Y_P`$.

Here is a useful comparison. Let $J'$ be any random set of size $(t+o(1))n$ in probability, with all but $o(S)$ draws of $B$ in $J'$ in probability. If

~~~math
                         I(J';Y_P,Y_B)=o(S),
~~~

then $`|J'\triangle J(P)|=o(n)`$ in probability. In fact compare the joint law to the law keeping the marginal of $`Y_P`$, drawing $`Y_B`$ from $`Q_{P,B}`$, and drawing $J'$ independently from its own marginal. Divergence is $o(S)$ by (4) and the information hypothesis. On the event that both sizes are within $\epsilon n/8$ of $tn$, the two sets differ on at least $\epsilon n$ positions and both distances in (7) are below $\epsilon/8$, each reference draw misses $J'$ with probability at least $\epsilon/4$ given $`Y_P,J'`$. The chance of fewer than $`\epsilon |B|/8`$ misses together with these conditions is exponentially small in $S$ under the reference law. The true probability is $o(1)$ by binary divergence, proving the comparison.

In particular draw $J'$ from the conditional law of $J(P)$ given $`Y_B`$, independently of $`Y_P`$ given $`Y_B`$. It satisfies the hypotheses since $`I(J';Y_P,Y_B)=I(J(P);Y_B)=o(S)`$ by (2). Thus $`Y_B`$ predicts $J(P)$ with expected symmetric difference $o(n)$, by using the set minimizing expected error given those observations. Also $I(J';J(P))=o(S)$. For their common marginal law $\nu$, let $`D_J`$ be the ball of sets of symmetric difference at most $\delta n$ from $J$, taking $\delta\to0$ slowly enough that $`J'\in D_{J(P)}`$ with probability tending to one. Binary divergence gives

~~~math
   \mathbb E\left[
          \Pr(J'\in D_J\mid J)\ln(1/\nu(D_J))\right]
                    \le I(J';J)+\ln 2=o(S),
                       \qquad J=J(P).                                 \tag{8}
~~~

Thus for typical $J$ these balls have mass at least $\exp(-o(S))$. A deterministic family of $\exp(o(S))$ centers from the support covers a set of $\nu$-probability tending to one at distance $\delta n$. Indeed if the typical lower bound is $`e^{-r_n}`$ with $`r_n=o(S)`$, take $`\lceil S e^{r_n}\rceil`$ independent centers and average the missed probability. The same conclusion holds with centers restricted to any subfamily of probability tending to one. For this use (8) with $`D_J`$ intersected with that subfamily.

Fix $P$ to contain one eighth of each sign, rounded down. If $\widetilde P$ is disjoint and contains any fixed positive fractions up to one eighth of each sign, then

~~~math
                 |J(P)\triangle J(\widetilde P)|=o(n)                 \tag{9}
~~~

in probability. Use a common $B$ disjoint from both leaving a positive fraction unused and apply the comparison with $J'=J(\widetilde P)$. Its information hypothesis follows from (2) on the three groups. Choose $`A_*`$ to be a nearest center to $J(P)$ in the family from (8). All but $o(S)$ draws outside $P$ land in $`A_*`$ in probability by (7), since $`A_*`$ is determined by $`Y_P`$.

For the draws of $P$ themselves use a disjoint $\widetilde P$ as in (9). With high probability $`A_*`$ is within $o(n)$ of $J(\widetilde P)$. On typical $`Y_{\widetilde P}`$, both one-draw laws there give each such center mass $1-o(1)$ uniformly by (7). Under $`Q_{\widetilde P,P}`$ the probability of missing any one such center on at least $\epsilon S$ slots of $P$ is exponentially small in $S$ at fixed $\epsilon>0$. This holds simultaneously for the $\exp(o(S))$ centers by a union bound. Apply (4) with the roles changed to conclude that $`A_*`$ contains all but $o(S)$ draws of $P$ in probability.

Finally, given any prescribed positive fraction of the draws use a sufficiently small positive fraction $B$ of those observations. Choose $\widetilde P$ of both signs disjoint from $P$ and $B$ as in (9), leaving a positive fraction unused. Then $`Y_B`$ predicts $J(\widetilde P)$ to $o(n)$ expected error by the posterior argument, and hence also predicts $`A_*`$ by (9). This proves the prediction claim.

## An entropy cost of the predicted set

For a mask $A\subseteq[0,n)$ take an independent Poisson number of draws of mean $s$ at each position of $A$. Give each draw an independent binomial digit of parameters $(K,1/2)$, with $K$ a fixed positive integer. Let $`h_K(A)`$ be the expected Shannon entropy of the resulting sum of powers with these coefficients **given the counts**, calculated at the lifted unit. For fixed counts the contributions at different sites are independent. Thus $`h_K`$ is nondecreasing and submodular by the [mutual information argument](fourier-bias-and-entropy-on-arcs-of-positions.md#from-one-coefficient-to-every-arc). It is translation invariant and

~~~math
          |h_K(A)-h_K(A')|\le s\ln(K+1)|A\triangle A'|.               \tag{10}
~~~

For the canonical $P$ we claim

~~~math
                     \mathbb E h_K(J(P))\le tS+o_K(S).                \tag{11}
~~~

First choose a small fixed $\epsilon>0$ and a disjoint $\widetilde P$ containing a fixed positive fraction less than $\epsilon/2$ of each sign. Take $B$ disjoint from $\widetilde P$ containing $1-\epsilon$ of each sign, up to rounding. Give the slots of $B$ independent binomial digits of parameters $(K,1/2)$ and keep their signs. Under the return the entropy of this new sum is at most $`tS+o_K(S)`$. Indeed the counts by sign and coefficient cost $`O_K(\ln(2+S))`$ nats to specify. Given these counts the sum has the law for any fixed assignment with those counts by exchangeability. With high probability all groups have proportions tending to positive limits. Include the omitted slots with coefficient zero and apply the [integer combination theorem (2)](what-a-partial-word-reveals-about-a-return.md#integer-combinations-of-partial-sums) with one row. Atypical assignments cost $`O_K(S)`$ nats each by the embedding bound. Equality at the unit and at the prime agrees for the original return and for these bounded-coefficient list readings.

Conditioning on the positions in $B$ only reduces this entropy on average. At fixed positions the signs can be removed by binomial symmetry, which just translates the sum. Write $`f(Y_B)`$ for the entropy at fixed positions. Changing a single position changes $f$ by at most $\ln(K+1)$ by removing its independent term and inserting the new one. Hence (4) gives

~~~math
                \mathbb E\mathbb E_{Q_{\widetilde P,B}} f
                            \le tS+o_K(S).
~~~

Indeed for fixed $`Y_{\widetilde P}`$ the Doob increments under the reference product law have conditional range at most $\ln(K+1)$. Hoeffding's lemma gives log moment generating function for centered $f$ bounded by $`z^2 |B|\ln^2(K+1)/8`$ at $z$ of either sign. By relative entropy and optimization the change in mean is at most $`\ln(K+1)\sqrt{|B|D/2}`$ with $D$ the conditional divergence. Average and use Cauchy–Schwarz.

By coupling (7) one draw at a time we may replace the reference product law by uniform independent draws on $J(\widetilde P)$ at cost $`o_K(S)`$ in the expectation. Change the number of draws to an independent Poisson variable of mean $`s|J(\widetilde P)|`$ conditional on this set. The expected number added or removed is at most $\epsilon t S+o(S)$ by (7) and the Poisson variance. Each change costs at most $\ln(K+1)$. The resulting expected entropy is precisely $`\mathbb E h_K(J(\widetilde P))`$. Now use (9)–(10) and let $\epsilon$ tend to zero at fixed $K$ to prove (11).

## A single residue class costs more per site

Put $`d_K=4^{-K}\binom{2K}K`$. For every fixed integer $m\ge1$ let $`H_m=\ln M(\alpha^m)`$ and $`b_m=H_m/H`$. Thus $`1\le b_m\le m`$. For $A$ contained in one residue class modulo $m$ we claim

~~~math
              h_K(A)\ge
       s|A|\left(1+\ln b_m-b_m d_K\right)-o_{K,m}(S).                 \tag{12}
~~~

For $m=1$ this applies to every set. For fixed $m\ge2$ we have $`b_m\ge2`$ at the minimizing inputs. Indeed by the [exponent gcd and index calculation (7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted), $`b_m=m/[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]`$ and the denominator divides $m$. Equality of the denominator with $m$ would make the minimal polynomial of $\alpha$ a polynomial in $T^m$, excluded at these minima.

To prove (12) it suffices by subsequences to take $`|A|\gg n`$. Shift and divide the indices by $m$ to obtain a set of indices $I$ for $\beta=\alpha^m$, preserving the distribution of readings up to a fixed nonzero scalar. Use Haar probability on the characters of the additive group $\mathbb Z[\beta]$ and put

~~~math
       w_i(\chi)=\left|\frac{1+\chi(\beta^i)}2\right|^{2K},\qquad
                 W(\chi)=\frac1{|I|}\sum_{i\in I} w_i(\chi).
~~~

Conditional on the total count $r$, the positions are independent uniform draws from $I$. By character orthogonality the expected collision probability given these positions, averaged over the positions, is $\int W^r$. Hence the expected conditional Shannon entropy is at least $-\ln\int W^r$ by Jensen.

For every fixed $`0<\theta<1`$,

~~~math
        \ln\int\exp(\theta H_m|I| W)
               \le (\theta d_K+o(1))H_m|I| .
~~~

Indeed each $`w_i`$ is a convex combination of the constant one, with weight $`d_K`$, and positive harmonics $\Re\chi(\beta^i)^j$ with the same weights for each $i$. Apply convexity of log integral of exponential, invariance of Haar law under positive integer powers of a character, and the [uniform subcritical bound (1)](a-power-saving-and-local-ratios-for-equal-subset-sums.md#a-uniform-bound-for-every-unit) at $\beta$. Now use $z^r\le (r/(eL))^r e^{Lz}$ for $z\ge0$, $`L=\theta H_m |I|`$. With probability tending to one $`r=(1+o(1))s|I|`$ by Poisson concentration. Thus the bound on expected entropy per $`s|I|`$ is at least $`1+\ln(\theta b_m)-\theta b_m d_K-o(1)`$, using nonnegativity on exceptional counts. Letting $\theta$ increase to one proves (12).

## From low entropy to local equidistribution

For every interval $I\subseteq[0,n)$ we have $`h_K(I)\le s|I|+o_K(S)`$ uniformly by the embedding count. Indeed when the total count is at most $n$ all coefficients are at most $Kn$. The remaining expectation costs $`o_K(S)`$ by the Poisson tail and the bound $r\ln(K+1)$ given total count $r$.

Choose $K\to\infty$ slowly enough for (11), the interval bound and (12) to hold with errors $o(S)$ for each fixed $m$, by a diagonal choice. Since $`d_K\to0`$, writing $`E(A)=h_K(A)-s|A|`$ yields

~~~math
 \begin{aligned}
      E(A)&\ge-o(S) && \text{for all masks},
      \\ E(I)&=o(S) && \text{for all intervals},
      \\ E(A)&\ge(\ln 2)s|A|-o(S)
                 && \text{in any one class modulo fixed }m\ge2.
 \end{aligned}                                                       \tag{13}
~~~

By (7) and (11), $E(J(P))=o(S)$ in probability. Thus in (8) we can choose all the centers with $E(A)=o(S)$ and $`|A|=(t+o(1))n`$, uniformly.

Unions and intersections of any bounded number of such low-cost sets still have $E=o(S)$ by submodularity and the first bound in (13). A cyclic translation has this property too. Cut at the point of wrap by intersection with intervals, translate the two pieces and take their union.

Suppose (1) fails. Intersect the offending set with the indicated interval and with $[0,n')$, where $n'$ is the largest multiple of $m$ at most $n$. The result still has $E=o(S)$. Work cyclically on $[0,n')$, where translation still has the same property. Pass to a subsequence on which the $m$ densities within the residue classes converge. They cannot all be equal. Choose a threshold strictly between two distinct limits and avoiding every limit. Let $R$ be the nonempty proper set of residues above it.

Given any fixed $\delta>0$, take a sufficiently large fixed number of independent uniform translations by multiples of $m$. Keep points where the fraction of translated sets containing the point exceeds the threshold. This is a union of intersections of a bounded number of low-cost sets. For each point the expected fraction equals its class density, so by the binomial variance bound some choice yields a set differing in at most $\delta n$ sites from the union of the classes in $R$.

Intersect translates of this last set by $-j$ for every $j\in R$. The result still has $E=o(S)$ and differs by at most $m\delta n$ positions from the union of the classes in

~~~math
          \bigcap_{j\in R}(R-j)=\{a\in\mathbb Z/m:R+a=R\}.
~~~

This is a proper subgroup, giving one residue class modulo a divisor of $m$ at least two. By monotonicity of $`h_K`$, the last bound of (13) on the portion inside that class gives excess for the whole result at least

~~~math
            (\ln 2)s(n'/m-m\delta n)-s m\delta n-o(S).
~~~

For sufficiently small fixed $\delta$ this contradicts $E=o(S)$. This proves (1) for the original sets and their unions and intersections after cyclic translations. Inclusion–exclusion gives every fixed Boolean combination.

## One character for many tests of membership

There is a uniform statement for **all** sets with the entropy bound used here. Let $`K=K_n\to\infty`$ be any integers. Take any family of $A\subseteq[0,n)$ with

~~~math
             |A|=(t+o(1))n,\qquad h_K(A)\le tS+o(S)
~~~

uniformly. The family above meets these hypotheses for the slowly growing $K$ selected there. Use Haar probability on characters of $\mathbb Z[\alpha]$. Write

~~~math
          w(z)=\left|\frac{1+\chi(z)}2\right|^{2K}.
~~~

For each $A$ there is a set of characters of measure $\exp(-tS+o(S))$ on which

~~~math
       \sum_{0\le i\lt n}|w(\alpha^i)-{\bf1}_A(i)|=o(n).                \tag{14}
~~~

The approximation extends simultaneously to every fixed finite list of nonzero integer polynomials $g$. For $`d_g=\deg g`$, write

~~~math
        A_g=\{0\le i\lt n-d_g:\ i+j\in A
                    \text{ whenever }[T^j]g\ne0\}.
~~~

We can require on the same set

~~~math
   \boxed{\displaystyle
       \sum_{0\le i\lt n-d_g}
              |w(\alpha^i g(\alpha))-{\bf1}_{A_g}(i)|=o(n).}          \tag{15}
~~~

All error bounds can be taken uniform in $A$ and the witnessing characters. The sets of characters may depend on $A$. By diagonalization one may require (14)–(15) for all $g$ of degrees and coefficient magnitudes at most a common bound tending to infinity sufficiently slowly.

In particular **every** such family with distinct members separated by at least $\delta n$ in symmetric difference, for fixed $\delta>0$, has at most $\exp(o(S))$ members. This applies regardless of how the family was constructed.

### An exponential moment on independent coefficient vectors

Take a list of $O(n)$ formally independent vectors $T^i g(T)$ in $\mathbb Q[T]$ with $0\le i\lt n$ and $g$ from a fixed finite list. Write $`z_j`$ for their evaluations at $\alpha$. Then

~~~math
                 \ln\int\exp\left(H\sum_j w(z_j)\right)=o(S)         \tag{16}
~~~

uniformly over these choices. For any fixed $`K_0`$ eventually $`w\le w_0`$, the analogous weight for $`K_0`$. Its Fourier expansion is the expectation of $\chi(Bz)$ where $B$ is the difference of two independent binomial digits of parameters $`(K_0,1/2)`$. Thus $`\Pr(B=0)=d_{K_0}`$. By orthogonality the integral of $`\prod_j(1+H(w_0(z_j)-1))`$ is the return probability using independent copies of $B$ on the vectors, independently retained with probability $H$ each. Apply the [rare trial bound (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) at infinity. There are only boundedly many trials per site for fixed polynomials. Each vector incurs either one rank charge $H$ or an omitted mass $`(1-d_{K_0})H`$, since the formal vectors are independent and all its nonzero marks are on that line. With $L$ vectors this bounds the log probability by $`-(1-d_{K_0})HL+o(S)`$. Expanding the logarithms of the factors of the integrand now bounds the left side of (16) above by $`d_{K_0}HL+O(H^2 L)+o(S)`$. Let $`K_0\to\infty`$ after taking the sequence limit.

### Attaining the exponential moment

Set $`W_A=|A|^{-1}\sum_{i\in A} w(\alpha^i)`$. The Poisson total in the definition of $`h_K(A)`$ belongs to $`s|A|\pm S^{2/3}`$ with probability $1-o(1)$. By nonnegativity of entropy and averaging, some count $r$ in this range has expected conditional entropy at most $tS+o(S)$. The same Jensen bound as for (12) gives

~~~math
                  \int W_A^r\ge \exp(-tS-o(S)).
~~~

For fixed $\epsilon>0$, the part where $`W_A\le1-\epsilon`$ is at most

~~~math
      \max_{0\le v\le 1-\epsilon} v^r e^{-H|A|v}
                  \int \exp(H|A| W_A)
                    \le \exp(-(t+c_\epsilon)S)
~~~

for some $`c_\epsilon>0`$ eventually, since $`r,H|A|\sim tS`$, $\ln v-v$ has a strict maximum at one and (16) applies. Thus $`W_A\ge1-o(1)`$ on a set of measure at least $\exp(-tS-o(S))$, taking the tolerance down slowly. This set also has measure at most $\exp(-tS+o(S))$ by (16). All choices of tolerances can be uniform in $A$.

### Ruling out extra hits

For $`i\in A_g`$ we have

~~~math
    1-w(\alpha^i g(\alpha))
       \ll_g \sum_{j:\,[T^j]g\ne0}\big(1-w(\alpha^{i+j})\big).
~~~

Indeed $1-w(z)$ is comparable with $`\min(1,K|1-\chi(z)|^2)`$ with absolute constants, and the character of the sum is a product. Summing over $`A_g`$ gives $o(n)$ on the set just found.

On the complementary starts fix one residue class modulo $`d_g+1`$, and write $D$ for its intersection with $`[0,n-d_g)\setminus A_g`$. Use all $T^i$ for $i\in A$ together with $T^i g(T)$ for $i\in D$. These polynomials are independent because the latter supports are mutually disjoint and each has a nonzero coordinate outside $A$. By (16) the event $`W_A\ge1-o(1)`$ together with

~~~math
                    \sum_{i\in D} w(\alpha^i g(\alpha))\ge\epsilon n
~~~

has measure at most $\exp(-(t+\epsilon)S+o(S))$. Delete these events for each residue and polynomial and take $\epsilon$ to zero slowly. This preserves measure $\exp(-tS+o(S))$ and proves (15), including (14) by taking $g=1$.

Finally for separated masks the witnesses in (14) are disjoint by the triangle inequality. Their union lies in the event $`\sum_{i\lt n}w(\alpha^i)\ge(t-o(1))n`$, of measure at most $\exp(-tS+o(S))$ by (16). Dividing by the uniform lower bound on each witness measure proves the packing assertion.

## Joint phase statistics in the prime cycle

The characters can be taken directly in the original finite group. In fact the following gives the distribution of the phases on the complement of each set. Use the hypotheses on $A,K$ from [the character statement](#one-character-for-many-tests-of-membership). Write

~~~math
      z_i(\xi)=\exp(2\pi\mathrm i\xi x^i/p),\qquad 0\le i\lt n .
~~~

Take independent circle variables $`Z_i`$ with $`Z_i=1`$ on $A$ and uniform on the circle elsewhere. Prescribe any family of $\exp(o(S))$ sets of starts $D$ in $[0,n)$, allowed to depend on $A$. For each $A$ there are

~~~math
                       p\exp(-tS+o(S))
~~~

frequencies $\xi$ satisfying (14)–(15) at $x$ and the following additional conclusion. For each fixed $k$, continuous function $F$ of $k+1$ circle variables and fixed $\delta>0$, uniformly over those frequencies, the prescribed sets and strides $q=1$ or $\delta n\le q\le n$,

~~~math
 \boxed{\displaystyle
   \sum_{\substack{i\in D\\i+kq\lt n}}
    \left(F((z_{i+jq}(\xi))_{j=0}^k)
              -\mathbb E F((Z_{i+jq})_{j=0}^k)\right)=o(n).}           \tag{17}
~~~

In particular one can take all intervals, or all starts having any specified membership pattern in $A$ at the tested sites. The independence here describes empirical averages over starts. Each $`z_i`$ is determined by the same frequency.

### Exponential moments with complex phases

For the fixed-degree polynomials in (16), the proof works at the prime. Indeed the comparison using fixed $`K_0`$ involves only bounded coefficients. Every return at the prime is a return at the unit by the [norm estimate](entropy-for-site-dependent-digits-at-every-position.md#reduction-and-upper-bounds). The lower bound on the integral of $`W_A^r`$ still holds for the growing $K$, since reduction preserves all collisions. This proves the assertions through (15) with the normalized counting measure on frequencies in place of Haar measure at the unit.

Consider a fixed nonzero integer polynomial $g$ of degree at most $k$. For $q$ as in (17) take starts $i$ with $`i+kq<n`$ such that the supports of $T^i g(T^q)$ are pairwise disjoint and each meets the complement of $A$. Denote their set by $E$. For any complex $\lambda$ with $`|\lambda|=1`$, writing $\chi(y)=\exp(2\pi\mathrm i\xi y/p)$, we have

~~~math
  \ln\mathbb E_\xi\exp\left(
         H\sum_{a\in A}w(x^a)+
         H\sum_{i\in E}\mathop{\mathrm{Re}}\big(\lambda\chi(x^i g(x^q))\big)
                         \right)\le o(S).                             \tag{18}
~~~

To see this, replace $w$ by the fixed $`w_0`$ as in (16). For each summand $f$ before multiplication by $H$, use the factor $1+H(f-1)$. Their product equals the exponential with exponent $H\sum(f-1)+O(nH^2)$, with $nH^2=o(S)$. After expansion and character averaging only zero sums remain. Taking absolute values of their coefficients bounds the integral of this product by the one for $\lambda=1$. Each extra start then uses an independent mark $\pm1$ with equal probabilities on retention, and each old site uses the difference of binomial marks. The formal directions are independent by the support assumptions. For $q=1$ the [rare trial bound (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) therefore gives log return probability at most

~~~math
              -(1-d_{K_0})H|A|-H|E|+o(S).                             \tag{19}
~~~

The power of $T$ at a site and the polynomial mark are both included in this test of formal independence.

For $q\ge\delta n$ split the $n$ coordinates into consecutive blocks of length $q$ and one possible shorter block. First take the sums separately in each block, with exponents measured from the beginning of that block. This is a vector of bounded length. A polynomial $T^i g(T^q)$ becomes a vector mark at the site $i\bmod q$ with entries in consecutive blocks starting at $\lfloor i/q\rfloor$. The singleton sites likewise become coordinate vectors. This relabeling preserves formal independence, so the same bound (19) holds for the log largest atom of the vector by (6), using width $n$ and zero trials at unused sites.

Recombining the blocks costs $o(S)$ in this bound. In detail, for any fixed target let $\mathcal Y$ be the possible vectors of block values at the prime recombining to that target. Choose one binary word for each of the $\exp(S)$ full binary sums, and express it in the same block coordinates. Adding these representatives to every element of $\mathcal Y$ gives $`|\mathcal Y|\exp(S)`$ distinct vectors. The recombined sum determines the representative, after which subtraction recovers the vector. But each resulting block of length $b$ has bounded coefficients for fixed $`K_0,g`$ and therefore at most $\exp(bH+o(S))$ possibilities by the [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Multiplying over the bounded number of blocks gives $`|\mathcal Y|\le\exp(o(S))`$. This proves (19) for the recombined value as well. Restoring the constants in the exponential and letting $`K_0\to\infty`$ proves (18).

### Removing biased frequencies

For a Fourier monomial with integer exponents given by the coefficients of $g$, the expectation in (17) equals one when its support lies inside $A$, and zero otherwise. On the first set the total error is $o(n)$ by (14), since $`|1-z_a|^2\le4(1-w(x^a))`$ on $A$ and each position occurs at most $k+1$ times. On the remaining starts split into at most $k+1$ disjoint-support lists using $\lfloor i/q\rfloor\bmod(k+1)$. For each list $E$, (18) and (14) bound the fraction of frequencies satisfying (14) and

~~~math
           \mathop{\mathrm{Re}}\sum_{i\in E}\lambda\chi(x^i g(x^q))
                         \ge \epsilon n
~~~

by $\exp(-(t+\epsilon)S+o(S))$. Use $`\lambda\in\{1,-1,\mathrm i,-\mathrm i\}`$. Even after summing over the prescribed sets and all the strides the deleted measure is negligible compared with $\exp(-tS+o(S))$, since $\ln n=o(S)$. By a diagonal choice over integer coefficient vectors, positive rational $\delta$ and tolerances, this proves (17) for all Fourier monomials. The constant monomial has zero error. Uniform approximation by trigonometric polynomials gives the assertion for continuous $F$.
