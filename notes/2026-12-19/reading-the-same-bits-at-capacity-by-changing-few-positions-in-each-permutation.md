# Reading the same bits at capacity by changing few positions in each permutation

Let $\beta$ be a nontorsion algebraic unit with $H=\ln M(\beta)$. Use $N$ independent fair bits. A reading with permutation $\pi$ of $[0,N)\cap\mathbb Z$ is

~~~math
                Y_\pi(X)=\sum_{i=0}^{N-1} X_i \beta^{\pi(i)} .
~~~

All readings use the **same word**, without complementing or omitting bits. They can be taken instead at a finite-field multiplier $y$ provided equality of ordinary readings there implies equality at $\beta$ on this width. Write $S$ for the log number of distinct ordinary readings in the chosen setting. Use natural logarithms, and take $H\to0$ and $NH^2\to\infty$.

Prescribe arbitrary permutations $\sigma_1,\ldots,\sigma_D$, allowing repetitions. A change in a row means replacing $\sigma_v$ by a permutation $\pi_v$. Its cost is the number of positions $i$ where $\pi_v(i)\ne\sigma_v(i)$. Except in the second round of the adaptive procedure, the changes are chosen before observing any readings.

## Entropy and recovery

**Theorem 1.** Fix $\epsilon>0$. Suppose $\ln(2D)=o(NH)$. One can change at most $C_\epsilon NH$ positions in each row so that, simultaneously on **every** set $I$ of rows, the log support, Shannon entropy and collision entropy of the resulting tuple are at least

~~~math
          \boxed{\displaystyle
                N\big(\min\{\ln2,|I|H\}-\epsilon\big).}                \tag{1}
~~~

In fact for any prescribed family of $\exp(o(N))$ masks $J$ of sites, the same changes work simultaneously with the right side replaced by

~~~math
                      \min\{|J|\ln2, N|I|H\}-\epsilon N               \tag{2}
~~~

when all rows read just the bits in $J$. A mask is applied to the input, independently of the row. At $S=(1+o(1))NH$ the bounds are sharp up to $\epsilon N+o(N)$, by counting the bits and the possible outputs separately. This includes the case of prescribing the *same* permutation in every row.

**Theorem 2.** Fix $\epsilon>0$. For a prescribed list with the indicated number of rows, changes of cost at most $C_\epsilon NH$ in each row suffice for the following conclusions.

1. At $\lceil(\ln2+\epsilon)/H\rceil$ rows, a fraction $1-o(1)$ of all words are uniquely determined among all words. The same conclusion holds simultaneously on every mask, with the same upper bound for the fraction of ambiguous words.
2. At $\lceil(\ln3+\epsilon)/H\rceil$ rows, every word is uniquely determined.
3. At $\lceil(\ln2+\epsilon)/H\rceil$ rows, every word is uniquely determined if the rows are divided into two rounds. The changes to the second list may depend on the first tuple of readings. The prescribed permutations for both rounds are still fixed in advance.

The constants in the cost do not depend on the unit, the width or the prescribed rows.

At $S\sim NH$, even adaptive recovery on a fraction $1-o(1)$ requires at least $(\ln2-o(1))/H$ rows. Indeed the tree of observations with $t$ rows has at most $\exp(tS)$ leaves. The order $NH$ of the editing cost is necessary for a result uniform over prescriptions at $t=O(1/H)$. If all prescribed permutations agree and the union of the changed input positions in a nonadaptive list has size $m$, the joint log support is at most $m\ln2+S$. Expose these bits and one common reading of the rest. Thus for near-full entropy one needs $m\ge(1-o(1))N$, forcing some row to change $\gg NH$ positions.

The proofs below use random permutations close to the given ones. The [uniform permutation argument](../2026-12-13/random-permutations-that-recover-every-subset-of-a-prime-power-list.md#counting-the-differences-that-survive) achieved the two nonadaptive constants by permuting the entire list. Here the density of positions available to move can be as small as a constant times $H$. A separate construction is needed to handle differences on very few sites, since independent edits in the rows could leave some positions unchanged in every row.

## Application to the slopes at the original prime

Under failure of uniform growth use the [near-minimum at the original prime](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion), with prime bit length $n=2^j$, multiplier $y$, minimum rate $\rho$ and [lift](all-short-strides-at-one-near-minimum-in-the-original-prime.md#preserving-the-excess-and-the-prime) $\beta$. We have $H\sim\rho\gg(\ln j/j)^3$, $d\ln(2n)=o(nH)$ at $d=\deg\beta$, and equality of the binary partitions at $y$ and $\beta$ through width $n$. For every width $n/4\le N\le n$ we have $S\sim NH$ by the [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) and the [embedding upper bound](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact).

In particular take any prime $q\in[n/4,n]$ as $N$ and prescribe all the affine permutations

~~~math
                   \sigma_{v,a}(i)=[vi+a]_q,\qquad
                   v\in\mathbb F_q^\times,\quad a\in\mathbb F_q ,
~~~

where brackets mean least nonnegative residue. Theorem 1 applies to this whole family, including opposite slopes, and to any prescribed multiplicative or additive arrangements within it. One can for example use every interval of input positions as a mask. At $|I|H\to c$ the entropy per input site on the full word can be made arbitrarily close to $\min(c,\ln2)$ by changing at most $O_\epsilon(qH)$ positions per row. The [bounds for the prescribed slopes themselves](many-readings-on-the-same-mask-at-a-near-minimum.md#uniform-bounds-on-all-masks) use selected slope families and give the sharp leading entropy in the range $|I|H=o(1)$.

Thus on these sequences the number of readings needed for almost-everywhere recovery or two-round recovery, multiplied by $\rho$, tends to $\ln2$ even with arbitrarily prescribed starting orders and a vanishing fraction of changes per row. Here one can let $\epsilon$ tend to zero sufficiently slowly to retain $C_\epsilon H=o(1)$.

## Shuffling a small random subset of a row

We work at $\beta$ for the probability estimates. Since equalities of binary readings lift, upper bounds on collision probabilities then hold in the finite-field setting. Let $s$ be fixed and assign a column $`u_i\in\{-1,0,1\}^s`$ to each site. Suppose there are $s+1$ affinely independent columns $v_0,\ldots,v_s$, each occurring at least $\gamma N$ times for fixed $\gamma>0$. For any $\eta>0$ we can choose $A=A(s,\gamma,\eta)$ so that a random edit of a prescribed row gives

~~~math
          \Pr\left(\sum_i u_i\beta^{\pi(i)}=0\right)
                        \le \exp(-(1-\eta)s NH).                     \tag{3}
~~~

Select sites independently with probability $\alpha=AH$ and uniformly permute the assigned exponents within the selected sites. If more than $2\alpha N$ are selected, use the original row instead. The cost is thus at most $2ANH$. We will use the same choice of $A$ for any fixed finite list of parameters by increasing it as needed.

### A bound on the character torus

Write $\theta_i$ for the phase in turns of a Haar character of the additive group $\mathbb Z[\beta]$ at $\beta^i$. With $`\|x\|`$ the distance to the nearest integer and $\Theta(t)=\sum_{k\in\mathbb Z}e^{-tk^2}$, the [progression estimate in (2)](../2026-12-13/random-permutations-that-recover-every-subset-of-a-prime-power-list.md#a-bound-using-all-conjugates) gives for any $g>0$ and positive integer $r$

~~~math
       \int\exp\left(-g\sum_{i\lt N}\|\theta_i\|^2\right)
          \le\exp\left(-\frac Nr\ln
                        \frac{\Theta(t)}{\Theta(te^{2rH})}\right),
                        \qquad t=\frac{\pi^2}{gr}.                   \tag{4}
~~~

This uses the integral estimate in that proof, before the cost of conditioning on digit counts. Take $r=\lceil1/H\rceil$. If $g/H$ is larger than a sufficiently large constant depending on $\eta$, the integral is at most $\exp(-(1-\eta/2)NH)$. Indeed by Poisson summation $`\Theta(t)=\sqrt{\pi/t}\,\Theta(\pi^2/t)`$ and $1\le rH\le2$, so the log ratio in (4) can be made uniformly as close as desired to $rH$.

### Keeping the symbol counts while shuffling

Except with probability $O_s(\exp(-c_\gamma\alpha N))$, the number $M$ selected is between $\alpha N/2$ and $2\alpha N$, and each frequent column has at least $\gamma\alpha N/2$ selected copies by the binomial tail bound. Fix any good vector of selected counts, with empirical distribution $\mu$ on the columns. Each $\mu(v_j)\ge\gamma/4$.

To bound the joint probability of this count vector and a zero sum, perform a comparison experiment. Select sites with the original independent selectors. At each selected site independently draw a new column from $\mu$, and elsewhere keep the original column. Evaluate with the original exponents. Given the specified original counts among the selected sites, further conditioning on the new counts equaling them makes this the desired uniform shuffle, by passing to the inverse permutation. The latter conditioning costs at most $(N+1)^{3^s}$ since the multinomial vector is at its integer mean, hence a mode. Dropping the original count restriction now gives an upper bound using independent columns throughout. There are at most $(N+1)^{3^s}$ count vectors to sum over.

At a site with original column $u$ the new law is $(1-\alpha)\delta_u+\alpha\mu$. At a phase tuple $w$ in the product of $s$ circles its characteristic function has modulus at most

~~~math
      \exp\left(-c_\gamma\alpha
                   \sum_{j=0}^s\|\langle v_j-u,w\rangle\|^2\right)
       \ \le
      \ \exp\left(-c_{\gamma,s}\alpha
                   \sum_{j=1}^s\|\langle v_j-v_0,w\rangle\|^2\right).
~~~

For the first bound expand the squared modulus, keeping the pairs between the fixed column and the frequent columns. Use $1-\alpha\ge1/2$ and $`|\sin(\pi x)|\ge2\|x\|`$. The second follows by the triangle inequality. The integer matrix with rows $v_j-v_0$ for $j\ge1$ is nonsingular, so acting on $s$ independent Haar characters preserves the joint Haar law by surjectivity on the torus. Fourier inversion and (4) with $g=c_{\gamma,s}\alpha$ now give the bound $\exp(-(1-\eta/2)s NH)$ for each independent experiment. Choose $A$ large enough for this and for the discarded binomial tails to cost less than $\exp(-2sNH)$. The polynomial factors are absorbed since $\ln N=o(NH)$. This proves (3).

## Entropy for every sublist at once

For a ternary difference let $m$ be the number of positions differing from a most frequent symbol. For any small fixed $\delta>0$, the number with $m\le\delta N$ is at most

~~~math
              3\sum_{m\le\delta N}\binom Nm 2^m
                 \le\exp\big((h_2(\delta)+\delta\ln 2+o(1))N\big),      \tag{5}
~~~

where $h_2(x)=-x\ln x-(1-x)\ln(1-x)$. Every other difference has two distinct symbols each occurring at least $\delta N/2$ times. Independently edit all rows as in (3) with $s=1$ and $\gamma=\delta/2$.

Fix $I,J$ and draw two independent fair words on $J$, extended by zero elsewhere. Each given difference has probability at most $2^{-|J|}$. For the probability $P_{I,J}$ that they give the same tuple in the edited rows, (3) and (5) yield

~~~math
         \mathbb E_{\rm edits}P_{I,J}
          \le 2^{-|J|}\exp\big((h_2(\delta)+\delta\ln 2+o(1))N\big)
                       +\exp(-(1-\eta)|I|NH).
~~~

Choose $\delta,\eta$ sufficiently small in terms of $\epsilon$. By Markov's inequality the probability of missing the bound (2) for $-\ln P_{I,J}$ is at most $\exp(-c_\epsilon N)$ for large $N$. It suffices to test lists up to $\lceil(\ln2)/H\rceil$ by monotonicity. Their number is at most $(D+1)^{\lceil(\ln2)/H\rceil}=\exp(o(N))$. Taking the union bound over these lists and the masks proves (2) for collision entropy. Both Shannon entropy and log support dominate it. This proves Theorem 1.

## Excluding every sparse difference

Fix a constant $\kappa>0$. We show that for some $\delta=\delta(\kappa)>0$, at most $\kappa/H$ prescribed rows, with changes in at most $O_\kappa(NH)$ positions of each, exclude every nonzero ternary difference with $m\le\delta N$. A constant nonzero difference never vanishes because the geometric sum at $\beta$ is nonzero. In the finite setting we will only need to exclude differences of binary words, so it again suffices to work at $\beta$.

### Assigning a small list of coefficients to many possible positions

Take any set $E\subseteq[0,N)$ of at least $N/2$ positions. Place $b\ge1$ nonzero coefficients with at most two distinct integer values at uniformly chosen distinct positions of $E$. The probability of any specified value of their sum against the powers of $\beta$ is at most

~~~math
                        \left(C\sqrt{\frac b{NH}}\right)^b .          \tag{6}
~~~

We can assume $b\le NH$. On the character torus write $e(u)=\exp(2\pi i u)$. For $0<t\le H$ we have

~~~math
     \int\exp\left(t\sum_{i\in E}\cos(2\pi\theta_i+\phi)\right)
                  \le \exp(C N t^2/H)                               \tag{7}
~~~

uniformly in $\phi$. Expanding each exponential in the two characters with frequencies $\pm1$, the phases can only reduce the integral from its value at $\phi=0$. At zero phase adjoining all omitted positions increases the integral by positivity. The log of this last integral is at most $N$ times the limiting pressure, since integrals on concatenated blocks are supermultiplicative by keeping just the terms with zero sum on each block. Now use the [pressure bound (1)](a-cubic-bound-for-sparse-signed-returns.md#the-bound) at $\lambda=t/H$. The same inequality holds with each phase $\theta_i$ replaced by $c\theta_i$ for any fixed nonzero integer $c$ by Haar invariance.

For two possible coefficients $c_1,c_2$ and the prescribed target $v\in\mathbb Z[\beta]$, the count for the chosen multiplicities is the corresponding coefficient of

~~~math
      \int\overline{\chi(v)}
              \prod_{i\in E}
                 \big(1+z_1 e(c_1\theta_i)+z_2 e(c_2\theta_i)\big)
                                                            \,d\chi .
~~~

Use a zero multiplicity if only one value occurs. On both circles of radius $x=\frac12\sqrt{bH/N}$, the absolute integral is at most $\exp(Cb)$. Indeed $`|1+u|\le\exp(\mathop{\mathrm{Re}}u+|u|^2/2)`$, and Cauchy–Schwarz separates the two sums of cosines to which we apply (7) at $t=2x$. The coefficient is at most $x^{-b}\exp(Cb)$. Divide by the number of assignments of the two types, at least $\binom{|E|}b\ge (N/(2b))^b$, proving (6).

### Editing a group of input positions

For a group $B$ with $|B|\le N/8$, change a prescribed permutation by choosing a uniform injection from $B$ into its complement and interchanging the assigned exponents at every matched pair. The cost is at most $2|B|$. Fix a difference with $m\le N/8$ deviations from its majority symbol, and let $b$ be the number of these deviations in $B$. For $b\ge1$ the chance of a zero sum in this edited row is at most

~~~math
                    \left(C\left(\frac mN+\frac b{NH}\right)\right)^{b/4}.
                                                                        \tag{8}
~~~

For $b=0$ use one.

To see this, first expose the partners of the majority sites in $B$. The probability that at least half of the remaining $b$ partners are deviations is at most $2^b(2m/N)^{b/2}$ by sampling without replacement. Otherwise expose which of the $b$ sites have deviation partners and the locations of these partners. The remaining $b'\ge b/2$ partners are uniform distinct majority sites from a set of size at least $N-2|B|-m\ge N/2$. Subtract the constant majority vector. All terms of the sum except the new locations of the $b'$ nonzero coefficients are now fixed. The prescribed permutation maps their allowed locations to an exponent set of the same size. Apply (6) with $b'$ and combine with the first probability, using the trivial bound one when the right side of (8) exceeds one.

### Random groups covering every position

Use $R=24$ independent partitions, each into $K=\lfloor\kappa/(RH)\rfloor$ labeled groups. In one partition give each input position an independent uniform label. Edit $K$ rows, using one group in each, with the injections independent given the partition. With probability $1-o(1)$ all groups in all partitions have size at most $2N/K$ by the binomial tail estimate, since $N/K\gg_\kappa NH\gg\ln N$. Only this event is used, so the costs are $O_\kappa(NH)$ and each group has size at most $N/8$ eventually.

For the fixed difference the counts $b_i$ of deviations in the $K$ groups have multinomial law of total $m$ and equal probabilities. The probability of surviving a whole partition and satisfying the size bound there is at most

~~~math
     \mathbb E\prod_{i=1}^K
         \left(\frac{C(mH+b_i)}{NH}\right)^{b_i/4}
        \ \le\ \left(\frac{C_\kappa(1+mH)}{NH}\right)^{m/4}.            \tag{9}
~~~

The first inequality uses (8) and drops the size restriction after the conditional estimate. To prove the second use concavity of the fourth root. For $x=mH$,

~~~math
    \mathbb E\prod_{i=1}^K (x+b_i)^{b_i}
          =\frac{m!}{K^m}[z^m]
                   \left(\sum_{b\ge0}\frac{(x+b)^b z^b}{b!}\right)^K .
~~~

Here the constant term is one. Expanding $(x+b)^b$ and using $b^l/l!\le e^b$ bounds the series at $0<z<1/e$ by $\exp(e xz)/(1-ez)$. Take $z=(2e)^{-1}\min(1,m/K)$. Since $K(1+x)z\ll_\kappa m$, the coefficient estimate gives at most $(C_\kappa(1+m/K))^m$ for the expectation. This proves (9).

For $m\ge1$ we have $(1+mH)/(NH)\le2\sqrt{m/N}$ eventually by $NH^2\to\infty$. Raising (9) to power $24$ bounds the probability of survival and the size restrictions by $(C_\kappa(m/N)^3)^m$. There are at most $3(2eN/m)^m$ differences at distance $m$ from a majority symbol. The sum of the resulting bounds for $1\le m\le\delta N$ tends to zero for sufficiently small fixed $\delta=\delta(\kappa)$, by geometric domination and convergence at each fixed $m$. Together with the group-size estimate this proves the claimed exclusion by $RK\le\kappa/H$ rows.

## Recovery at the two thresholds

Use $\kappa=\epsilon/4$ and spend the rows just constructed first. Every surviving nonzero difference has two symbols of frequency at least $\delta/2$. Use (3) independently on the further prescribed rows with $s=1$ and $\gamma=\delta/2$. For any fixed input there are at most $2^N$ possible competitors. Over all inputs there are at most $3^N$ ternary differences. Hence with $(\ln2+\epsilon/2)/H$ further rows the expected fraction of inputs with any competitor tends to zero, and with $(\ln3+\epsilon/2)/H$ further rows the expected number of surviving nonzero differences tends to zero. Round up and take $\eta$ sufficiently small in terms of $\epsilon$. This proves the one-round conclusions. Any ambiguous word on a mask remains ambiguous after every extension off the mask, by taking the same extension for its competitor. The fraction bound thus holds for every mask at once.

For the two-round assertion, in the first round use the sparse exclusions and $\lceil(\ln2+\epsilon/3)/H\rceil$ further rows. We show that these may be edited so that **every** fiber has fewer than $\exp(\tau N)$ words, for any fixed $0<\tau<\epsilon/10$.

Use the [selection of tuples from a large fiber](../2026-12-14/how-many-permuted-readings-recover-a-word-after-the-native-degree.md#making-every-remaining-fiber-small-in-the-first-round). Choose a fixed integer $s$ with $s\epsilon/3>\ln2$. Any family of at least $\exp(\tau N)$ words contains $w_0,\ldots,w_s$ for which the columns

~~~math
                    u_i=(w_l(i)-w_0(i))_{1\le l\le s}
~~~

include $s+1$ affinely independent patterns of frequency at least some fixed $\gamma>0$. Indeed choose $w_l$ successively at Hamming distance greater than $\xi N$ from the real span of the constant vector and the preceding words, with $h_2(\xi)+\xi\ln 2<\tau$. For $\xi<1/2$ this is possible by deleting up to $\xi N$ positions and using at most $2^{s+1}$ binary patterns in each projected span, by pivot coordinates. An affine hyperplane containing all but $\xi N$ columns would express one word, taking the last nonzero coefficient, by that span off the omitted sites. Choose $3^s\gamma<\xi$ and discard patterns less frequent than $\gamma$ to get the claim.

For a fixed such tuple, equality in a row forces the vector sum in (3) to vanish. Take $\eta$ so small that $(1-\eta)s(\ln2+\epsilon/3)>(s+1)\ln2$. The union bound over at most $2^{(s+1)N}$ tuples proves existence of the first round. For any resulting fiber there are at most $\exp(2\tau N)$ pair differences. They have already passed the sparse exclusions. Use (3) with $s=1$ to choose $\lceil\epsilon/(3H)\rceil$ further edited rows separating this fiber, since $2\tau<\epsilon/3$. The total fits the stated budget for small $H$. Separate choices on the finitely many first-round outcomes give the two-round procedure.

## Recovery with no changes to the slopes

Return to the selected near-minimum, prime $q\in[n/4,n]$ and width $N=q$. Now keep the permutations $\sigma_{v,a}$ exactly. Use either of the two slope families in the [many-readings theorem](many-readings-on-the-same-mask-at-a-near-minimum.md#uniform-bounds-on-all-masks), including arbitrary common nonzero dilations. In particular one family is the prescribed interval $1,\ldots,\lfloor n^{1/3}/j\rfloor$. As there, we use a relative proportion $1-o(1)$ of the primes in that interval of widths.

**Theorem 3.** Fix $\epsilon>0$ and draw one uniform full binary word. With probability at least $1-\exp(-(\ln n)^{4+\epsilon/2})$ it has the following property. In either family, under every common dilation, **every** list of at least

~~~math
           \boxed{\displaystyle
                \left\lceil\frac{(2+\epsilon)\ln\ln n}{H}\right\rceil} \tag{10}
~~~

distinct slopes recovers the word uniquely, for every choice of offsets. The same event ensures unique recovery of its restriction to every mask. For a single prescribed list of slopes the factor $2+\epsilon$ can be replaced by $1/2+\epsilon$, with probability at least $1-\exp(-(\ln n)^{1+\epsilon/2})$, still simultaneously over all masks and offsets.

More generally, at $t$ distinct slopes in either family, for any mask of size $m$ and $b$ as in (11) below, the maximum number of words in a fiber has log at most $O(m(1+b)e^{-2b})$. Thus as soon as $tH\to\infty$, even the negative log peak per retained site tends to $\ln2$ on all nonempty masks.

### Keeping the full slope in the cyclic quotient

Use the [cyclic quotient](many-readings-on-the-same-mask-at-a-near-minimum.md#a-cyclic-quotient-with-a-controlled-size) $R_q$ with $z$ the image of $\beta$. At any slope list $I$ of size $t\le\lceil(\ln n)/\rho\rceil$, the [image estimate (6)](many-readings-on-the-same-mask-at-a-near-minimum.md#a-large-family-and-a-prescribed-interval) gives

~~~math
   B_I=\ln\#\{(F(z^v))_{v\in I}:F\in\mathbb Z[T]\}
                 =(1+o(1))tqH,
        \qquad b=\min\{B_I/q,\tfrac12\ln q\}.                        \tag{11}
~~~

For larger lists retain just this many indices. Equality of readings implies equality in the quotient, where offsets can be canceled by units since $z^q=1$. Write $\Lambda$ for the kernel on $\mathbb Z^q$ of this tuple of evaluations.

Every rank-$`r`$ sublattice of $\Lambda$ has determinant at least $\exp(rb)$. Indeed the [proof of (7) by shift invariance](many-readings-on-the-same-mask-at-a-near-minimum.md#from-the-ring-to-the-bits) used a fixed truncation only at the last step. A largest-rank sublattice minimizing log determinant per rank has rational span equal to the constant vectors, the augmentation space or the whole space. The respective determinant lower bounds are $\sqrt q$, $\sqrt q\exp(B_I)$ and $\exp(B_I)$. These yield the stated estimate. Zero padding gives the same bound for the kernel $\Lambda_J$ on any mask $J$.

The scaled lattice $e^{-b}\Lambda_J$ therefore satisfies the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). For any $\sigma>0$, with absolute $c>0$,

~~~math
          \sum_{u\in\Lambda_J}e^{-\|u\|_2^2/(2\sigma^2)}
                  \le(1-\exp(-c e^{2b}/\sigma^2))^{-m}.               \tag{12}
~~~

After fixing one word in a fiber, all differences belong to $\Lambda_J$ and have squared norm at most $m$. Multiply (12) by $\exp(m/(2\sigma^2))$ at $\sigma^2=c e^{2b}/(2+2b)$ to get the asserted log size bound.

On the full mask a particular signed difference $u$ is compatible with a uniform word with probability $`2^{-\|u\|_2^2}`$. Summing over the nonzero differences in $\Lambda$ and using (12) gives the bound

~~~math
                 (1-\exp(-c' e^{2b}))^{-q}-1
~~~

on the probability of a competitor, for an absolute $c'>0$. This one bound covers every offset because the quotient condition omits the offsets. For a mask, extend any competitor by the given word outside it, so the same event controls all masks.

At the list size in (10), $e^{2b}\ge(\ln n)^{4+\epsilon}$ eventually by (11). There are at most $2q^{t+1}$ lists including the dilations at this size. Their log number is $O((\ln n)^4)$ by $H\gg(\ln j/j)^3$. Taking the union bound, and noting that more readings preserve recovery, proves (10). For the smaller prescribed list we have $e^{2b}\ge(\ln n)^{1+\epsilon}$ and no list union is needed, proving the last probability estimate.

The unedited result leaves a factor of order $\ln\ln n$ above the information bound for unique recovery of almost all words. The sharp leading entropy at $tH$ bounded away from zero and infinity was proved here with changes to the permutations. Neither argument gives a uniform positive lower bound on $H$.
