# Weighted partitions of a return and cubes of signings

## Counting colors at fixed positions

Let $p$ be an odd prime of bit length $n$ and let $x$ have order at least $n$ modulo $p$. For even $m$ take ordered lists $I$ of $m$ positions in $[0,n)$, allowing repetitions. A signing $\sigma$ of some slots $J$ returns if

~~~math
       \sum_{j\in J}\sigma_j=0,\qquad
       \sum_{j\in J}\sigma_j x^{I_j}=0\bmod p .
~~~

Write $N(J)$ for the number of returning signings on $J$, with $N(\varnothing)=1$. Write $`A_I`$ for the returning signings on the whole list, $`N_I=|A_I|`$, $`M=\sum_I N_I`$. Sample $I$ with law $`\mu(I)=N_I/M`$. For fixed positive weights $`w=(w_1,\ldots,w_q)`$ define

~~~math
        Z_w(I)=\sum_{J_1\sqcup\cdots\sqcup J_q=[m]}
                  \prod_{i=1}^q w_i^{|J_i|} N(J_i).
~~~

Empty parts are permitted. Thus $`Z_w`$ counts a signing and a color for each slot with a separate return in each color. Use $`Z_{[q]}`$ for unit weights. We give a typical count and a distinct bound on exponentially rare lists. The latter gives a [sufficient counting problem](#a-condition-allowing-exponentially-rare-lists) for exponential growth.

Suppose uniform exponential growth fails. Take minimizing inputs on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), so that

~~~math
 S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|\to\infty,\qquad
 S=o(n),\qquad S/m\to a .
~~~

For $`0<a<\ln2`$ we have, under $\mu$,

~~~math
 \boxed{\displaystyle
     \frac1m\ln Z_w(I)\ \longrightarrow
       \ \max_{\varnothing\ne B\subseteq[q]}
             \left(\ln\left(2\sum_{i\in B} w_i\right)-a|B|\right).}    \tag{1}
~~~

For $a\ge\ln2$ the limit is $`\ln\max_i w_i`$, in probability. In the range $`0<a<\ln2`$ the probability of deviation by any fixed positive amount is exponentially small in $m$. For unit weights in this range the rate for $q$ colors is the maximum of $\ln(2j)-ja$ over $1\le j\le q$. Once $q\ge1/(e^a-1)$ adding more colors does not increase the rate.

## The entropy input

We use two facts from the [four-signing calculation (10)](a-test-using-four-signings-of-the-same-list.md#the-four-possible-ranks). First $`m^{-1}\ln N_I\to\ln2-a`$ with exponential tails. Second any permutation-invariant event of probability $\exp(-o(m))$ under $\mu$ gives, on conditioning, a position law with relative entropy $o(m)$ from uniform independent positions. Therefore a permutation-invariant event exponentially unlikely under independent positions is exponentially unlikely under $\mu$. Otherwise apply the second fact on a subsequence, using that conditioning on an event costs at least the negative log of its original probability in relative entropy.

Given the list take independent vector digits of a common fixed finite rational law $D$ on the slots. The [critical sample bound (2)](critical-samples-with-several-simultaneous-linear-images.md#the-cost-of-a-vector-on-one-row) implies that the negative log largest atom of their weighted sum using the powers of $x$ is at least

~~~math
          m\min_V\{a\dim V-\ln\Pr(D\in V)\}-o(m),                     \tag{2}
~~~

where $V$ ranges over affine rational subspaces meeting the support. We use integer digits only. Here we take stride $n$, one period, and $m$ sampled positions. The [coupling and bounded differences proof (6)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#lower-bounds-inside-any-deterministic-set) applies to the vector law as well. The number of repeats is $o(m)$ in mean, and changing one position changes the min-entropy by at most the log alphabet size by comparison with deletion. Thus (2) has exponentially small lower tails at each fixed tolerance per slot, first for independent positions and then under $\mu$ by the preceding paragraph. In the calculations below only finitely many laws are used. The asymptotic inequalities with $o(m)$ hold at every fixed positive tolerance times $m$ with this tail convention.

For the upper bound in (1) put $`W=\sum w_i`$ and take $`D=\pm e_i`$ with probability $`w_i/(2W)`$ for each sign. The ratio $`Z_w/(2W)^m`$ is the probability of separate weighted returns with balance. Dropping balance and using (2) gives the desired upper bound from spaces through the origin, since dimension $b$ captures at most $b$ axes. A space of dimension $b$ missing the origin contains at most one sign per axis and meets at most $b+1$ axes, since its linear span has dimension $b+1$. For its set of axes the loss $\ln2$ in mass exceeds the saved rank price $a$. This proves the full upper bound.

## A finite splitting inequality

Write $`Z_w(J)`$ for the same count on a subset of slots. For any two positive weights $u,v$,

~~~math
               Z_{(u,v)}(J)\ge ((u+v)/2)^{|J|}N(J)^2 .               \tag{3}
~~~

Indeed two returning signings on $J$ give a two-color partition into agreements and disagreements. The first signing returns on each part by taking half the sum and difference, using that $p$ is odd. The map is bijective. Weight each agreement by $u$ and disagreement by $v$. After factoring out $`((u+v)/2)^{|J|}`$ the sum is

~~~math
       \sum_{D\subseteq J}
          \left(\frac{u-v}{u+v}\right)^{|D|}
          \left(\sum_{\sigma\ \mathrm{returning\ on}\ J}
                             \prod_{i\in D}\sigma_i\right)^2 .
~~~

The odd terms vanish by sign reversal and the even terms are nonnegative. Keep the empty term. In particular $`Z_{[2]}=N_I^2`$ exactly.

For a vector $w$ of other colors put $c=u+v$ and

~~~math
              B_{w,c}(I)=\sum_{J\subseteq[m]} (2c)^{|J|}Z_w(J^c).
~~~

The finite inequality used to split one color is

~~~math
             Z_{(w,u,v)}(I)\, B_{w,c}(I)\ge Z_{(w,c)}(I)^2 .         \tag{4}
~~~

To see this, sum (3) times $`Z_w(J^c)`$ over $J$, then use Cauchy–Schwarz with the terms in $`B_{w,c}`$. Each split introduces just one auxiliary digit law, with the merged color replaced by a zero.

## Splitting the maximizing family

Choose a maximizing set of colors in (1) and drop the other colors for a lower bound. Normalize the chosen weights to sum to one. A single color gives the assertion from $`N_I`$. Otherwise each chosen weight is at least $1-e^{-a}$ by comparison with deleting it. This remains true after merging colors. Merge the two largest weights repeatedly until only two remain. We claim that at every stage of this procedure, for $j$ current colors,

~~~math
                        Z\ge 2^m\exp(-jam-o(m)).                     \tag{5}
~~~

For two colors this follows from (3) and the lower bound on $`N_I`$. Work backwards. In a split with $r=j-2$ unaffected colors of weights $`w_i`$, the merged weight $c$ is at least every $`w_i`$. The ratio $`B_{w,c}/2^m`$ is bounded above by the probability of a zero vector sum for digits of mass $c$ at zero and $`w_i/2`$ at each of $`\pm e_i`$. An affine space of dimension $b\le r$ captures at most $c$ plus the $b$ largest unaffected weights. For spaces through zero this is immediate. Other spaces meet at most $b+1$ axes in one sign each, and the extra weight fits inside $c$. The captured mass is therefore at most

~~~math
            1-(r-b)(1-e^{-a})\le e^{-a(r-b)} .
~~~

By (2) we have $`B_{w,c}\le 2^m\exp(-ram+o(m))`$. Substituting in (4) proves (5), since $2(j-1)-r=j$. Restoring the normalization proves (1).

## Affine cubes and the total over lists

Use coordinatewise multiplication in the sign cube. For $`F\subseteq A_I`$ let $`U_l(F)`$ count all ordered tuples $`b,h_1,\ldots,h_l`$ in the sign cube with

~~~math
               b\prod_{j=1}^l h_j^{v_j}\in F
                         \qquad(v\in\{0,1\}^l).
~~~

Degenerate cubes count. Then

~~~math
                         U_l(A_I)=Z_{[2^l]}(I).                      \tag{6}
~~~

Indeed the $l$ direction signs at each slot form its color. The equations for the corners are the Walsh transform of the equations for the separate colors of the base signing. This transform is invertible over the rationals for balance and over the odd prime field for the reading.

This proves the remaining case of (1) in probability, with the value stated for $a\ge\ln2$. Indeed the [two-signing calculation](high-girth-contractions-for-all-returning-signings.md#when-the-price-reaches-the-log-of-two) gives $`\mathbb E_\mu\ln N_I=o(m)`$ in that range. Choose $2^l\ge q$. A cube is determined by its base and $l$ neighbors, so $`(\max_i w_i)^m N_I\le Z_w(I)\le(\max_i w_i)^m N_I^{l+1}`$. Apply Markov's inequality to $`\ln N_I`$.

We now allow every fixed $a>0$. Put $c(a)=a$ for $a\le1$ and $c(a)=1+\ln a$ otherwise. For each fixed $q\ge1$ we have

~~~math
       \boxed{\displaystyle
          \lim\frac1m\ln\frac{\sum_I Z_{[q]}(I)}{M}
                    =\ln q+c(a)-c(qa).}                             \tag{7}
~~~

In particular for $a\ge1$ the ratio has zero exponential rate simultaneously for every fixed number of colors. This conclusion concerns the sums over lists, including the exceptional lists.

For an even number $l$ of slots write $`M_l`$ for the total count of signed balanced returns over all lists of length $l$, with $`M_0=1`$. For $l/m$ with a positive limit, the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) and the central binomial coefficient give

~~~math
 \ln(M_l/(2n)^l)=-m f(l/m)+o(m),\qquad
 f(y)=\begin{cases}y(1+\ln(a/y))&0\lt y\le a,\\ a&y\ge a,\\0&y=0.\end{cases}
~~~

For positive limiting fractions this follows along every convergent sequence. For fractions tending to zero only the upper bound is needed, and follows from $`M_l\le(2n)^l`$ and continuity at zero. Thus the upper bounds are uniform by subsequences. Sum $`\binom{m}{l_1,\ldots,l_q}\prod_j M_{l_j}`$ over even compositions allowing zeros. After removing $(2n)^m$ the log rate is bounded above by the maximum of $`\sum_j(-y_j\ln y_j-f(y_j))`$ on the simplex. The summand is linear up to $a$ and concave thereafter with matching slope. Equal fractions maximize it, and even sizes within $`O_q(1)`$ of equal give the lower bound. Dividing by $M$ gives (7).

## A condition allowing exponentially rare lists

Here is a finite criterion for the original growth problem. For a nonempty subfamily $`F\subseteq A_I`$ let

~~~math
             \rho(F)=\frac{\#\{(b,c,d)\in F^3:bcd\in F\}}{|F|^3}.
~~~

This is a probability over three independent uniform elements of $F$. For $\beta,\delta>0$ let $`\mathcal B_{\beta,\delta}`$ be the event that **some** such $F$ satisfies

~~~math
                      |F|\ge e^{\beta m},\qquad
                      \rho(F)\ge e^{-\delta m}.
~~~

The family may be chosen after seeing the entire list. An upper bound $`|F F|\le e^{\delta m}|F|`$ on the number of distinct pair products suffices for the second condition, by Cauchy–Schwarz.

**Criterion.** Uniform exponential growth is equivalent to the existence of constants $\beta>0$ and $D>0$ such that for each $\delta>0$ there are $`m_0`$ and $\eta>0$ for which

~~~math
              \mu(\mathcal B_{\beta,\delta})\ \ge\ e^{-Dm}            \tag{8}
~~~

for every eligible prime and multiplier and every even $`m_0\le m\le\eta n`$. The lower bound on the fraction may be exponentially small with any fixed exponent. The condition remains equivalent if the bound on $`|F F|`$ is required.

In the failure direction, on the minimizing inputs take $S/m\to a\ge1$ fixed. For every fixed integer $l\ge2$,

~~~math
 \boxed{\displaystyle
     \limsup\frac1m\ln\mu(\mathcal B_{\beta,\delta})
       \le -\tfrac12\big((l+1)\beta-(2^l-l-1)\delta\big).}           \tag{9}
~~~

Indeed by [Bennett and Tao, Corollary 2.4](https://arxiv.org/pdf/2306.16558#page=11), the log of $`U_j(F)^{1/2^j}`$ is convex as a function of $(j+1)/2^j$. Apply this with counting measure and the indicator of $F$ at orders $1,2,l$. Since $`U_1(F)=|F|^2`$ and $`U_2(F)=|F|^3\rho(F)`$, the extrapolation gives

~~~math
                    U_l(F)\ge |F|^{l+1}\rho(F)^{2^l-l-1}.
~~~

For completeness the convexity here has a short entropy proof. Write $`U_j=U_j(F)`$ and $`A_h`$ for the number of bases given $j$ directions $h$. For a uniform ordered $j$-cube the directions have probabilities $`A_h/U_j`$, and $`\sum_h A_h^2=U_{j+1}`$ by pairing bases. On dropping any one direction, a tuple $h'$ of $j-1$ directions has probability $`A_{h'}^2/U_j`$ by the same pairing. Thus, for $j\ge2$, comparing Shannon entropy to orders two and one half and applying the entropy covering inequality for all one-coordinate deletions gives

~~~math
  2\ln U_j-\ln U_{j+1}
      \le \mathsf H(h)\le \frac{j}{j-1}(2\ln U_{j-1}-\ln U_j).
~~~

The covering inequality follows by expanding each projection in coordinate order and observing that conditioning on fewer coordinates increases entropy. Rearrangement gives the claimed convexity on three consecutive arguments.

On the event in (9), (6) thus bounds $`Z_{[2^l]}`$ below by $\exp(m((l+1)\beta-(2^l-l-1)\delta))$. Also $`N_I^2=Z_{[2]}\le Z_{[2^l]}`$ since colors may be unused. Multiply the square roots of the two bounds and sum over the event. Now (7) proves (9). In fact for $B=(l+1)\beta-(2^l-l-1)\delta$ one may use $\min(-B/2,\ln2-B)$ on the right, since $`N_I\le 2^m`$ also. Choose $l$ large enough that $(l+1)\beta>2D$, then a sufficiently small **fixed** $\delta$. This contradicts (8) at the nearest even $m$ to $S$.

Conversely, under uniform growth, on every sparse sequence $m\to\infty$, $m/n\to0$, the [pairing argument](a-test-using-four-signings-of-the-same-list.md#typical-lists-under-uniform-growth) gives (8) with probability tending to one for every $`\beta<(\ln2)/2`$ and fixed $\delta>0$. To spell this out, up to a fraction $\gamma$ of exceptional slots, a returning signing consists of pairs of equal or opposite powers canceling in adjusted signs. This holds with probability tending to one for each fixed $\gamma>0$. Fix one such witnessing signing on the list, and freeze its exceptional signs. Allow a free simultaneous flip on each pair. All choices return modulo the prime. Ordinary balance prescribes a feasible binomial level on the pairs with opposite powers, within $\gamma m/2$ of the middle, since exceptional signs have total modulus at most $\gamma m$. Thus the balanced family has density at least $\exp(-O(\gamma m+\ln(2m)))$ in a coset of size at least $2^{(1-\gamma)m/2}$ by the binomial entropy bound. Its pair products belong to the underlying subgroup. Take $\gamma$ small enough for both required inequalities. The sequential assertion gives the uniform cutoffs of (8) by contradiction.

For example a single sufficient test takes $\beta=1/4$, $D=1$ and $\delta=1/512$. At $l=7$ one gets $B=2-120/512>1+\ln2$ and the strengthened upper bound is strictly below $-1$. Establishing (8) unconditionally remains open.
