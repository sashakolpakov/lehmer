# Expansion on every translate of a subcube of a binary table

## Distances at all radii

Use the [binary table](one-binary-table-for-all-blocks-of-a-prime-cycle.md#a-question-about-integer-polynomials) with a nontorsion common root $\alpha$. Thus $m=qt$, $q\ge2$, $t=4k+1$, $\beta=\alpha^{2q}$ and $\Theta=\alpha^{qk}(\alpha^{2qk}-1)$. At every pair of inputs,

~~~math
   \Theta\sum_{i\lt m}(a_i-a'_i)\alpha^i
                =\sum_{j\lt t}(f_j(a)-f_j(a'))\beta^j .                \tag{1}
~~~

Indices start at zero. Write $H=\ln M(\alpha)$ for log Mahler measure. Both $\alpha$ and $\beta$ are units and $\mathbb Q(\alpha)=\mathbb Q(\beta)$ by the [singleton rows](one-binary-table-for-all-blocks-of-a-prime-cycle.md#the-algebraic-index-paid-by-the-table). Hence $\ln M(\beta)=2qH$.

**Theorem.** There is an absolute $C$ with the following property. Fix an integer $w\ge1$ and any $\eta>0$. If $q\ge(2w)^{Cw}$, there is a set $D$ of input coordinates such that

~~~math
   \boxed{\begin{aligned}
      |D|&\gg_{w,\eta} t \min(1,qH)^{w+1+\eta},
      \\ d_{\rm Ham}(f(a),f(a'))&> w\, d_{\rm Ham}(a,a')
         &&\text{if }a\ne a'\text{ and }a=a'\text{ off }D .
   \end{aligned}}                                                    \tag{2}
~~~

This is simultaneous over every choice of the frozen input bits. In fact, for any nonzero $`e\in\{0,\pm1\}^D`$, every representation

~~~math
           \Theta\sum_{i\in D}e_i\alpha^i=\sum_{j\lt t}b_j\beta^j,
                       \qquad b_j\in\mathbb Z,
~~~

has $`\sum_j|b_j|>w|\mathrm{supp}(e)|`$. The same $D$ works for every table at the given $\alpha,q,k$. One may take $w$ of order $\ln q/\ln\ln q$ for large $q$, with constants in the size bound depending on $w$. At $qH$ bounded below, each fixed $w$ gives a fixed positive fraction of the **output** length once $q$ is sufficiently large.

There is also a local conclusion on almost all input coordinates. Increasing $C$ if necessary, a set of at most $\sqrt q$ residue classes modulo $2q$ can be removed so that every change on $h$ remaining sites with **nonzero change of input sum** changes more than $w+1-h$ output bits. In particular the sensitivity lower bound for a single bit can use order $\ln q/\ln\ln q$.

## Removing short mixed relations

Set $s=w+2$ and $K=s-1$. Consider two lists of labels $\Theta\alpha^i$ for $`i<m`$ and $\alpha^{2qj}$ for $`j<t`$. A word consists of integer coefficients on the two lists. Its size is the number of nonzero coefficients. A return has sum zero. It is primitive if nonempty with no nonempty proper returning subword, keeping the original coefficients. A mixed word uses both lists.

For fixed $`2\le l<s`$, the primitive returns of size $l$ with coefficients of magnitude at most $K$ have at most $(2w)^{O(w)}$ patterns up to a common translation of the **exponents of $\alpha$**, retaining list labels. Indeed fix ordered list labels and coefficients, with at most $(4K)^l$ choices. Divide by the power of the last term and use the [balanced assignment bound (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) with $l-1$ moving terms and one constant. A single equation witnesses its hypothesis because the return is primitive. Distinct integer exponents give distinct powers. This also gives a bound depending only on $A,K$ through any fixed size $A$.

In a mixed pattern one output exponent fixes the residue of every input exponent modulo $2q$. Remove all possible input residues in these patterns through size $s-1$. Their number is at most $(2w)^{O(w)}\le\sqrt q$. At least $m/2$ input positions remain since each residue occurs at most $\lceil t/2\rceil$ times. Any mixed return with nonzero total input contribution contains a mixed primitive by splitting into primitives. This proves the local conclusion when $h\le w+1$ by (1), and larger $h$ give it immediately.

## The output scale

Let $d$ be the largest size of a subset of $1,\beta,\ldots,\beta^{t-1}$ with all binary sums distinct. Put $\delta=d/t$. Then

~~~math
                         \delta\gg \min(1,qH).                         \tag{3}
~~~

Here is a direct proof at every length. Write $h=\ln M(\beta)$ and take the [contracting reading](counting-possible-replacements-of-one-sparse-digit-at-once.md#a-deterministic-bound-for-a-group-of-sites) on $\beta^i$ giving $`v_0=1`$ and $`\sum_{i\ge1}v_i^2=1/(e^{2h}-1)`$. Use a mask $J$ sampling sites independently with probability $`p_0=\min(1,h)/16`$. Use independent uniform signs on $J$ and observe their sum of powers $Y$. At a present site $i$, given $Y,J$ and the earlier signs, subtract those earlier terms, divide by $\beta^i$ and use the sign of the reading as estimator. Averaged conditional on presence at $i$, its error probability is at most $`p_0/(e^{2h}-1)\le1/32`$ by the variance of the remaining signed terms. The entropy chain rule and the binary error bound give

~~~math
             \mathsf H(Y\mid J)\ge
                        tp_0(\ln2-h_2(1/32)),
~~~

where $`h_2`$ denotes binary entropy in nats. Sign sums and binary sums have equal support sizes at each mask. Since $`\mathbb E|J|=tp_0`$, some nonempty mask has log binary count at least $`(\ln2-h_2(1/32))|J|/2`$ and size $`\gg tp_0`$. Indeed smaller masks than $`c tp_0`$ contribute at most $`c tp_0\ln2`$ to the expectation, for arbitrarily small fixed $c$. By the Sauer–Shelah inequality its lexicographically first representatives shatter a fixed positive fraction of its positions. Such a set is dissociated since replacing a larger equal-sum pattern by a smaller one contradicts minimality. This proves (3).

## Returns on lists with different weights

Give each input site activity $z/(2q)$ and each output site activity $z$ with $z=\lambda\delta$, $`0<\lambda\le1`$. For fixed $A\ge4$ and integer bound $K\ge1$, take words with coefficient magnitudes at most $K$, and exclude words containing any nonempty returning subword of size below $A$. For every target $y$ the sum of the products of the activities over occupied positions, over all such words with sum $y$, is at most

~~~math
                       \exp(C_{A,K}\,d\lambda^A).                    \tag{4}
~~~

The constant is independent of the stride. We give details of the extension of the [residual estimate on several lists](short-equations-with-arbitrary-coefficients-at-every-prime.md#several-lists). Simply assigning all positions the input activity would give a much smaller subcube.

### Splitting the activity between lists

Use first the [list estimate (3)](all-fixed-powers-after-removing-short-zero-subsums.md#a-pressure-estimate-on-lists-with-no-short-relations), with the base $\beta$ and length $t$. Take any finite number of lists $`(c_\ell\beta^j)_{0\le j<t}`$ with $`c_\ell\in\mathbb Q(\beta)^\times`$, allowing omission of sites. Give list $\ell$ a share $`p_\ell\ge0`$ with $`\sum p_\ell\le1`$ and assign its sites activity $`\lambda\delta p_\ell`$. If the assembled list has no nonzero relation on at most $A+1$ sites with coefficients bounded by $W(A,K)$, its return count with alphabet bound $K$ has log at most $`O_{A,K}(d\lambda^A)`$.

For the proof we may reduce to one sufficiently large prime with scalar reduction of $\alpha$. Such primes exist by the [fixed-source estimate](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source). Preserve the order bound at length $t$, nonzero multipliers and all equalities and inequalities needed for dissociation and bounded relations, by omitting primes dividing finitely many denominators and nonzero norms. Take $\ln p$ larger than the total number of presented sites and $t$. The target estimate then transfers back. Zero shares may be omitted. For bounded $t$ the absence of short relations gives the estimate directly by bounding the nonempty terms by $`\sum_{j\ge A}(2K\lambda d)^j/j!`$. For larger $t$ take $\lambda$ sufficiently small throughout the induction. As in the [extension to all densities](short-equations-with-arbitrary-coefficients-at-every-prime.md#removing-short-returns-at-every-input-and-every-target), this suffices even for $\delta$ close to one.

Here are the changes in the proof of the list estimate. In its induction put $N=A+2$, $u=\lambda^{1/N}$ and $r=2\lambda\delta/u$. Give each site $i$ of list $\ell$ mask probability $`r_i=rp_\ell`$, scaling all these probabilities together for the auxiliary masks. The sum of probabilities is at most $tr$.

* The base quadratic bound and the [Poisson bound on nonzero character means](a-uniform-power-saving-for-sparse-signed-returns.md#random-masks-and-a-uniform-bound-on-all-character-means) require the total coupling summed over lists and harmonics, using one common upper bound per site of each harmonic list. It is $`O_K(\lambda\delta)`$ in both cases. In the latter proof the independent Poisson means are fixed multiples of $`r_i`$, so each list contributes $`O_K(ur p_\ell)`$ to this sum. Translate all lists by the same exponent, extend each to length $2t$ and split it in half. Hölder with reciprocal exponents proportional to the couplings and the [translated dissociated set bound](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray) give log integral $`O_K(t(\lambda\delta)^2/\delta)`$. The extra list at the translated target has coupling $ru$ and fits the same estimate. Dividing by $tru$ gives the required $`O_K(\lambda)`$ bound. Fixed repetitions and fixed enlargements of probabilities cost only fixed factors.
* The [mask moment comparison (4)](near-cubic-pressure-for-every-fixed-digit-alphabet.md#high-moments-on-an-independent-mask) still holds along the probabilities $`s p_\ell`$. In the variance inequality the coefficient is bounded by $`s p_\ell`$ and the derivative in $s$ weights the corresponding difference by $`p_\ell`$. Thus the same differential inequality holds. The [maximum comparison (6)](all-fixed-powers-after-removing-short-zero-subsums.md#a-maximum-over-any-fixed-number-of-independent-tests) already allows unequal probabilities.
* In the [successive neighbor tests](all-fixed-powers-after-removing-short-zero-subsums.md#successive-neighbor-tests), the only other adjustment is to the witness deletion after (8). If $Y$ denotes the set of eligible witnesses and $`v_j`$ their individual inclusion probabilities, use $`D=\sum_{j\in Y}v_j`$ in place of $`v|Y|`$. An independent test succeeds with probability at least $1-e^{-D}$. After discarding $D\ge1$, the deletion sum is bounded by $`2\mathbb E[D\mathbf1_{D<1}]`$ since the individual odds are at most $`2v_j`$. This gives (9) there with the same powers.
* In the [rank and contour argument](all-fixed-powers-after-removing-short-zero-subsums.md#the-rank-and-the-contour-shift) the expected sampled rank is bounded by the induction hypothesis at parameter $2\lambda/u$ with the same shares and the enlarged alphabet, since each word survives with probability the product of its site probabilities. Nonsaturation still allows all active sites to be called exceptional since then the minimizing determinant is at least $p$ and $\ln p$ dominates the total number of sites. The change of measure from probabilities $`r_i/2`$ to $`r_i`$ uses the same bound on each individual conditional odds ratio. In Hölder over masks and sites use $`\sum r_i\le tr`$ wherever the original argument sums inclusion probabilities. The one-site contour estimates are unchanged. Consequently the induction step in (4) there still increases the exponent by $1/(2N)$ with no dependence on the number of lists.

For parameters bounded away from zero the unrestricted product costs at most $\exp(2K t\lambda\delta)$, completing the weighted list estimate.

### Forming symbols before splitting lists

Apply the [symbol construction](all-fixed-powers-after-removing-short-zero-subsums.md#combining-disjoint-symbols) using **two** original lists and exponents at base $\alpha$. A type retains both list labels, coefficients and offsets from the least exponent. A small symbol is a union of fewer than $A$ sites of nonzero total label. Its label is $\alpha^j F$ with anchor $j$ and $F\ne0$ determined by the type. Starting with singletons, combine disjoint symbols whenever their labels have a minimal relation of the forbidden size and coefficient range of the weighted list estimate with alphabet one. Keep the original coefficients in a union. Set aside unions of size at least $A$ as large symbols. The absence of short returning subwords ensures smaller unions have nonzero label.

There are boundedly many types in terms of $A,K$ alone. Indeed at each size the types being combined and the integer coefficients are already bounded, and the relative anchors in a minimal relation have boundedly many choices by the balanced assignment estimate with the $F$'s absorbed into the coefficients. This applies also to the final large unions. Each original position belongs to boundedly many symbols. At termination the surviving small symbols contain no forbidden relation or pair overlapping in an original site. The [bounded degree random restriction (11)](all-fixed-powers-after-removing-short-zero-subsums.md#containing-every-admissible-support-with-positive-probability) therefore embeds each such set in a list with no forbidden relation at probability at least $`c_{A,K}`$ to the power of its cardinality. The bounded degree here uses the same relative anchor bound.

Now split the anchor lists for each type by residue modulo $2q$. Each piece is a sublist of a geometric list of length $t$ at base $\beta$, since all exponents lie in $[0,2qt)$. A type using an output site has **one** anchor residue since the offset to that site is fixed. Its product weight is at most $z$. A pure input type has at most $2q$ pieces and each weight is at most $z/(2q)$. Thus the sum of the per-list activity bounds over all the pieces is $`O_{A,K}(z)`$, including the factor $`1/c_{A,K}`$ to pay for the restriction. The weighted list estimate bounds the residual count by $`\exp(O_{A,K}(d\lambda^A))`$ at zero and hence at every target by Fourier inversion with nonnegative factors after allowing both signs. Here we can take $\lambda$ sufficiently small in terms of $A,K$ and enlarge it by a constant for the list estimate. Larger $\lambda$ use the unrestricted product on the original two lists.

Each large type also has at most $t$ occurrences with weight at most $z^A$ if it contains an output, or at most $2qt$ occurrences with weight at most $(z/(2q))^A$ otherwise. Allowing all such symbols independently costs at most $`\exp(O_{A,K}(tz^A))`$. The target after their removal is arbitrary, as permitted above. This proves (4).

## Packing the changes on the input side

Keep the allowed input coordinates after the residue deletion and sample each independently with probability

~~~math
                      \rho=\frac{z^{w+1}}{2\mathrm e q}.
~~~

First delete sites to hit every pure input primitive of size below $s$ with coefficients $\pm1$. This takes at most $`O_w(m\rho^2)`$ deletions in expectation. In fact no singleton vanishes and there are only $`O_w(m)`$ such primitives by translation.

Call an input support bad if some signing of it has a representation by integer output coefficients with total absolute value at most $w$ times the support size. Require bad supports to be nonempty. In the remaining sample choose a maximal disjoint family of bad supports, fixing one witnessing equation on each. Delete their union of size $R$. The undeleted set has the property in (2).

Add the witnessing equations. The input word has size exactly $R$, coefficients $\pm1$ and no short returning subword of size below $s$. The output word has total absolute value at most $wR$ even if the witnesses share output coordinates. Record its coefficients of magnitude at least $s$ separately. From the remaining output repeatedly remove pure output primitive returns of size below $s$. This can only reduce total absolute value. Change the signs of the output coefficients to put both lists on the same side. The remaining combined word has a prescribed target determined by the recorded coefficients, alphabet bound $K=s-1$ and no returning subword below size $s$, by the excluded mixed patterns.

For fixed $`A\ge\max\{s,4\}`$ the weight of all such descriptions is at most

~~~math
                  \exp\big(O_{A,w}(tz^s+d\lambda^A)\big).            \tag{5}
~~~

Here each recorded coefficient $b$ costs $`z^{|b|}`$, and the remaining sites have their earlier activities. For $z\le1/2$ the recorded coefficients cost at most $(1+2z^s/(1-z))^t$. From the remaining combined word first extract primitive returns of sizes $s$ through $A-1$, then use (4) at the residual target. The extracted primitive returns have boundedly many types as above. Each mixed or pure output type costs at most $tz^s$ in total weight, and each pure input type costs at most $m(z/(2q))^s$. Allowing arbitrary subsets of these returns gives (5).

A description with input size $R$ that can result from the packing has weight at least

~~~math
                 (z/(2q))^R z^{wR}=(\mathrm e\rho)^R.
~~~

It specifies all $R$ input sites, so the probability of obtaining that description is at most $\rho^R$. The empty packing is included. Consequently (5) bounds $\mathbb E e^R$, and Jensen gives

~~~math
                       \mathbb E R\ll_{A,w} tz^s+d\lambda^A.          \tag{6}
~~~

Choose $A\ge (w+1)(1+w/\eta)$ as well as $`A\ge\max\{s,4\}`$, and put $\lambda=c\delta^{\eta/(w+1)}$ with $c>0$ sufficiently small in terms of $w,\eta$. Then $m\rho=t z^{w+1}/(2\mathrm e)$, and

~~~math
       \frac{tz^s+d\lambda^A}{t z^{w+1}}
          =z+\delta^{-w}\lambda^{A-w-1}\le c+c^{A-w-1}.
~~~

The initial sample has expected size at least $m\rho/2$. The two deletion costs together are at most $m\rho/4$ for sufficiently small $c$. Some remaining set has size at least $`m\rho/4\gg_{w,\eta}t\delta^{w+1+\eta}`$. Apply (3) to finish the proof.

For example, flipping each bit of $D$ independently with probability $p$ at any fixed input gives expected output distance at least $`wp|D|`$. The size bound depends on the output scale $qH$ and the required expansion factor. It does not rule out the existence of the binary table.

## A random perturbation of the whole input

Fix $\kappa>0$ and an integer $w\ge1$. Suppose $qH\ge\kappa$. For every sufficiently small fixed $c>0$ depending on $w,\kappa$ and all sufficiently large $q$ depending on $w,\kappa,c$, flip every input position independently with probability $c/q$, producing a random set $J$ of flipped bits. Then

~~~math
 \boxed{\displaystyle
      \Pr\{\exists a:\ d_{\rm Ham}(f(a),f(a\oplus J))\le w|J|\}
                                    \le e^{-ct/2}.}                   \tag{7}
~~~

Here $a\oplus J$ toggles exactly the coordinates in $J$. Even the event that **some signing** of $J$ has an output representation of total absolute value at most $`w|J|`$ obeys this bound. Thus one sample tests every row simultaneously.

Use all coordinates without removing any residues. Put $z=(2\mathrm e c)^{1/(w+1)}$ and $\rho=c/q$, and use (4) with $A=s+1=w+3$. For each exceptional $J$ choose one witnessing equation. Again set aside output coefficients of magnitude at least $s$ and remove pure output primitives below size $s$. Now extract all mixed and pure input primitives below size $s$ that occur. Each mixed type has at most $t$ occurrences of weight at most $z^2/(2q)$ because at least one input occurs and the size is at least two. Each pure input type has at most $m$ occurrences of weight at most $(z/(2q))^2$. Extract also all remaining primitives of size exactly $s$, at total log cost $`O_w(tz^s)`$ as in (5). Applying (4) to the remainder and using $z/\delta\le1$, the sum of weights of descriptions, including the one for the empty word, is at most

~~~math
          \exp\big(O_w(tz^s+d(z/\delta)^s+t z^2/q)\big).
~~~

The description includes the extracted primitives, so it still specifies $J$ and has weight at least $`(\mathrm e\rho)^{|J|}`$. The probability of that exact $J$ is at most $`e^{-\rho m}(\mathrm e\rho)^{|J|}`$ since $(1-\rho)^{-1}\le\mathrm e$ here. By (3), $\delta$ is bounded below in terms of $\kappa$. The displayed exponent is at most $ct/2$ by taking $c$ small and then $q$ large, proving (7).

In particular, for fixed $c$ in this range, as $t$ grows the probability of a distance below $wct/2$ at even one row tends to zero by (7) and the binomial lower tail. The constants depend on the requested factor $w$. This does not prove a contradiction with table existence.

## Walsh mass above a multiple of the stride

Put $`g_j(a)=(-1)^{f_j(a)}`$. For $S\subseteq[0,m)$ write $`\chi_S(a)=(-1)^{\sum_{i\in S}a_i}`$ and $`\widehat g_j(S)=\mathbb E_a g_j(a)\chi_S(a)`$ with uniform input. Define a probability measure on normalized degrees by

~~~math
       \mu(B)=\frac1t\sum_{j\lt t}\sum_{S:\,|S|/q\in B}
                                      |\widehat g_j(S)|^2 .
~~~

The total mass is one by Parseval. For every fixed $M\ge0$ and $\eta>0$, for all sufficiently large $q$ depending only on $M,\eta$, we have

~~~math
    \boxed{\displaystyle
           \mu((M,\infty))\gg_{M,\eta}
                      \min(1,qH)^{\,M+1+\eta}.}                       \tag{8}
~~~

This is uniform in the table length. At least this fraction of the output bits has real multilinear degree greater than $Mq$, since each bit contributes at most $1/t$ and the Walsh and real multilinear degrees agree for a nonconstant bit by the invertible affine change of variables.

For any random set $J$ independent of the uniform input $a$, orthogonality gives

~~~math
    \frac1t\mathbb E_{a,J}d_{\rm Ham}(f(a),f(a\oplus J))
        =\frac1t\sum_{j\lt t}\sum_S|\widehat g_j(S)|^2
                          \Pr\{|S\cap J|\text{ is odd}\}.             \tag{9}
~~~

Indeed the indicator of a change is $`(1-g_j(a)g_j(a\oplus J))/2`$ and toggling $J$ multiplies $`\chi_S`$ by $`\chi_S(\mathbf1_J)`$.

For independent flips at rate $c/q$, the probability on the right is $`(1-(1-2c/q)^{|S|})/2\le\min(c|S|/q,1/2)`$. Thus in the range of (7),

~~~math
    \mu((M,\infty))\ge
                wc(1-e^{-ct/2}-e^{-ct/8})-2Mc .                      \tag{10}
~~~

In fact outside the failure event of (7) and the binomial lower tail $`|J|<ct/2`$, of probability at most $e^{-ct/8}$, every distance exceeds $wct/2$. For $qH\ge\kappa>0$ one can first fix an integer $w>2M$, then a sufficiently small fixed $c>0$ depending on $w,\kappa$, then take $q$ sufficiently large depending on these choices. This gives a positive lower bound for all sufficiently large $t$.

### Using the random set left by the packing

To handle all lengths and the dependence on $qH$, retain the randomness of the set $D$ in the packing proof. The following version holds for any fixed real $w>0$, $\varepsilon\in(0,1)$ and $\xi>0$. For all sufficiently large $q$ there is a random $D$, independent of $a$, satisfying the distance inequality in (2) for every realization and

~~~math
 \Pr(i\in D)\le\rho,\qquad
 \mathbb E|D|\ge(1-\varepsilon)m\rho,\qquad
 q\rho=c_0\delta^{w+1+\xi},                                          \tag{11}
~~~

where $`c_0>0`$ and the threshold on $q$ depend only on $w,\varepsilon,\xi$.

Indeed put $s=\lfloor w\rfloor+2$, $K=s-1$ and use the same definition of bad supports with output cost at most $w$ times the input size. The number of removed residues is bounded in terms of $w$ alone, so a fraction $`O_w(1/q)`$ of the positions is excluded. Take

~~~math
   A\ge\max\{4,s,(w+1)(1+w/\xi)\},\qquad
   \lambda=c_1\delta^{\xi/(w+1)},\quad z=\lambda\delta,\quad
   \rho=\frac{z^{w+1}}{2\mathrm e q}.
~~~

Choose the least such integer $A$. The argument for (5)–(6) uses integrality of $s,K,A$ and the weight bound $z^{wR}$, valid also for real $w$. If $s=2$ the initial deletion for pure input primitives is empty. The expected fraction of $m\rho$ lost to the excluded positions and both deletions is at most

~~~math
    O_{A,w}\left(q^{-1}+\rho+z^{s-w-1}
                                   +\delta^{-w}\lambda^{A-w-1}\right).
~~~

Here $s-w-1>0$ and $`\delta^{-w}\lambda^{A-w-1}\le c_1^{A-w-1}`$. Take $`c_1`$ sufficiently small and then $q$ large to bound this by $\varepsilon$. Each site survives with probability at most $\rho$ because it must belong to the initial sample. This proves (11) with $`c_0=c_1^{w+1}/(2\mathrm e)`$.

Use $J=D$ in (9). The left side is at least $`w\mathbb E|D|/t`$ by expansion, including the empty set with zero contribution. The probability on the right is at most $`\min(1,\rho|S|)`$ by the union bound, without any independence between surviving positions. Hence

~~~math
      w(1-\varepsilon)
          \le\int\min\{x,1/(q\rho)\}\,d\mu(x)
          \le M+\frac{\mu((M,\infty))}{q\rho}.                        \tag{12}
~~~

Take $w=M+\eta/2$, $\xi=\eta/2$ and $\varepsilon=(w-M)/(2w)$. By (11) and (3) this gives (8).

In particular, along any sequence with $q\to\infty$ and $qH\ge\kappa>0$, every weak limit of the normalized degree measures has infinite first moment, also if limits are taken on the compactified half-line $[0,\infty]$. For any fixed $B>0$ take $w=2B$, $\varepsilon=1/4$ and $\xi=1$ in (11). The truncation level $1/(q\rho)$ in (12) is bounded above by a fixed $R$ depending only on $B,\kappa$ by (3). The bounded continuous function $\min(x,R)$ therefore has integral at least $3B/2$ in every such limit. Let $B$ grow. This restricts the degree distribution of possible tables and leaves their existence open.
