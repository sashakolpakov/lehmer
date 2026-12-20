# Independent signs on a cube of neighbouring positions

Under failure of exponential growth, at the critical size **even the best choice of a signing** is hard to predict by polynomials of bounded degree. The degree can be any fixed constant. This includes real thresholds and the sign of a sine of a real polynomial, with unrestricted coefficients.

The reason is simultaneous independence on a cube. Each coordinate of a support has just two neighbouring positions to choose from. A box of these choices can give successful supports at all its vertices. Across the positions, the truth tables of the signs on the vertices must then occur in nearly uniform proportions. We prove this for every fixed dimension.

## A test at one exact size

Use the [sequence of primes under failure of exponential growth](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-single-coefficient-in-the-prime-cycle). Write $n=\lceil\log_2 p\rceil$ and let $k$ be the least even integer at least the base-two logarithm of the number of distinct binary sums of the first $n$ powers of $x$. Here $x$ has order at least $n$, $k\to\infty$ and $k=o(n)$. Choose a uniform $k$-set $S$ in $[0,n)$ with all gaps greater than $g=\lfloor(1-\delta)n/k\rfloor$, for fixed $0<\delta<1$. Gaps can include the wraparound gap or use just the line. Label the sites $s_1<\cdots<s_k$.

Success means there are signs $e_j$ with

~~~math
                 \sum_j e_j=0,\qquad
                 \sum_j e_j x^{s_j}=0\bmod p .
~~~

Let $z$ be the vector of the $n$ membership bits of $S$. A predictor gives $k$ signs $h_j(z)$, one for each rank in the sorted set. For each $j$ it can use any of

~~~math
         \mathop{\rm sgn} P_j(z),\qquad
         \mathop{\rm sgn}\sin(2\pi P_j(z)),\qquad
         (-1)^{Q_j(z)},
~~~

where $P_j$ is a real polynomial and $Q_j$ a polynomial over the two-element field. Take the sign at zero to be positive. Each degree is at most a fixed $D$. The coefficients may depend arbitrarily on the input $p,x,n,k$ and on $j$. One can also include the sorted positions as real variables, since those too will be affine in the bits used in the proof.

**Theorem.** On the same sequence, for every fixed $D$ and $\epsilon>0$,

~~~math
 \begin{aligned}
        \Pr(S\text{ successful})&=e^{-o(k)},
        \\ \Pr\left(\exists\text{ successful signing }e:
               \frac1k\#\{j:e_j=h_j(z)\}\ge\frac12+\epsilon\right)
                         &\le e^{-c k} .
 \end{aligned} \tag{1}
~~~

Here $c>0$ is uniform over the predictors. Consequently the second event has exponentially small probability even conditional on success. A list of $e^{o(k)}$ predictors has the same conclusion by a union bound. In particular a proof that on every sufficiently sparse eligible input such a list captures a fraction $e^{-o(k)}$ of successful sets, for one fixed degree and advantage, would establish exponential growth. It suffices to do this along the sequences of long reductions used in the exact size theorem. This prediction step remains open.

## A random box of masks

Let $K$ be a uniform $k$-set of centres in $[0,n-1)$ with line gaps greater than $g-1$. At the $j$-th centre $i$ choose $i+u_j$ according to a mask $`u\in\{0,1\}^k`$. The positions remain ordered. The following estimate allows much more information than (1). After seeing $K$, choose arbitrary predictors from the same three classes in the **mask bits**, and ask for a signing at the positions selected by $u$.

**Mask estimate.** For every fixed $D,\epsilon$, except for a fraction at most $e^{-c k}$ of centre sets, simultaneously for all such predictors, at most a fraction $e^{-c k}$ of masks admit a successful signing predicted on at least $(1/2+\epsilon)k$ sites. We impose no further spacing test on these masks.

To see the implication for (1), note that for fixed $K$ all membership bits are constants, individual mask bits or their complements. Each sorted position is affine in its mask bit. A successful predicted $S$ has at least $2^{k-2}$ preimages $(K,u)$, since one can subtract either zero or one from each site except for the two possible endpoint restrictions. The new gaps are greater than $g-1$. The [spacing counts](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions) of centre sets and original sets have ratio $e^{o(k)}$ since $k/n\to0$ and $\delta$ is fixed. This proves the second bound in (1) from the mask estimate. The first bound is the exact size theorem.

Fix $r\ge1$ and write $`V=\{0,1\}^r`$, $m=2^r$. Independently at each centre draw a uniform label

~~~math
         a=(h,b_0,b_1)\in\mathcal A=[r]\times\{0,1\}^2,\qquad
                         u^\nu_j=b_{\nu_h}\quad(\nu\in V).
~~~

Here $`[r]=\{1,\ldots,r\}`$. Thus each vertex is a mask. For fixed $K$ and any mask family $F$ of relative size $\alpha$,

~~~math
                  \Pr(u^\nu\in F\text{ for every }\nu)\ge\alpha^m .  \tag{2}
~~~

Indeed, condition on the partition by $h$. There are two independent choices of bits on each part. Starting with the mean of the indicator of $F$, duplicate the parts one at a time. At each step the new mean of the product is the mean square of the previous conditional mean given the bits outside the part being duplicated. Jensen gives (2), including empty parts.

Suppose every vertex has a successful signing. Let $`E_j\in\{\pm1\}^V`$ be the table of signs at the $j$-th centre. Our main estimate is that, for any fixed $r$ and $\eta>0$,

~~~math
 \Pr_{K,a}\left(\begin{array}{c}
          \text{there exist successful signings at all vertices with}
             \\ \displaystyle
          \max_{e\in\{\pm1\}^V}
          \left|k^{-1}\#\{j:E_j=e\}-2^{-m}\right|\ge\eta
                       \end{array}\right)
                             \le e^{-c_{r,\eta}k}.                   \tag{3}
~~~

In particular one may choose all the signings jointly after seeing the whole box. The estimate controls a failure of independence, with no choice of predictor involved.

## Why the tables obstruct prediction

At one site restrict a predictor to these $m$ masks as a function of $\nu$. Each mask bit is a constant, one coordinate of $\nu$ or its complement. Therefore its truth table belongs to a family $\mathcal T_{r,D}$ of size $\exp(o(m))$ as $r$ tends to infinity at fixed $D$.

Here are details for the periodic thresholds. Multilinearize in $\nu$, with $s=\sum_{\ell=0}^{\min(D,r)}\binom r\ell$ coefficients. Reduce every coefficient modulo one since all monomials are integer-valued at the vertices. At any vertex the new evaluation belongs to $[0,s]$. All thresholds are among at most $(2s+1)m$ affine hyperplanes in the coefficient space, obtained by prescribing evaluations in $\tfrac12\mathbb Z$. These hyperplanes determine the table, including equality. An arrangement of $N$ hyperplanes in dimension $s$ has at most $(N+1)^{2s}$ faces of all dimensions for $s\ge1$. Indeed choose up to $s$ hyperplanes cutting out the affine span of a face and then count open regions there. The region bound $\sum_{\ell=0}^s\binom N\ell$ follows by adding one hyperplane at a time and counting the new regions on that hyperplane. This also treats ordinary thresholds using just $m$ hyperplanes. Over the two-element field there are at most $2^s$ tables. These bounds give the claim.

For a uniform random sign table $E$,

~~~math
           \mathbb E\max_{T\in\mathcal T_{r,D}}
                 m^{-1}\#\{\nu:E(\nu)=T(\nu)\}<1/2+\epsilon/2
~~~

for sufficiently large fixed $r$. Indeed the probability of exceeding $1/2+\epsilon/4$ for a given table is at most $\exp(-m\epsilon^2/8)$ by the independent fair bit tail bound. Sum over the tables. Fix this $r$, then take $\eta$ in (3) with $2^m\eta<\epsilon/2$. Outside the exceptional event of (3), even choosing the best table at each site gives mean agreement over the box strictly below $1/2+\epsilon$ whenever all signings exist.

For each $K$ let $\alpha_K$ be the largest relative size of a predicted family of masks in the mask estimate. A maximum exists because the domains are finite. A box in that family gives agreement at least $1/2+\epsilon$ averaged over all sites and vertices. Thus (2) and (3) give $\mathbb E_K\alpha_K^m\le e^{-c_{r,\eta}k}$. Markov's inequality proves the mask estimate.

## The entropy budget for the box

We prove (3). The [long reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes) preserve every binary equality at a nontorsion algebraic unit $\beta$ with

~~~math
      H=\ln M(\beta)\to0,\qquad N=n-1,\qquad NH/k\to\ln2 .
~~~

Assume (3) fails. Pass to a subsequence on which the bad event has probability $e^{-o(k)}$. Condition on it and choose a violating collection of signings deterministically. Order the centres in an independent uniform permutation. The resulting exchangeable full word $W$ records centres, labels and sign tables. Each letter has vector value

~~~math
                \beta^i(e_\nu\beta^{b_{\nu_h}})_{\nu\in V}.
~~~

All coordinate sums vanish. Write $L_t$ for the number of allowed line sets of $t$ centres under the same gap restriction. The entropy of the ordered positions and labels, hence also of $W$, is

~~~math
                \ln(k!L_k)+k\ln|\mathcal A|-o(k)
                    \ge k\ln N-O_{\delta,r}(k).                     \tag{4}
~~~

We describe the block comparison in sufficient detail to track projections. In the [exchangeable block estimate](one-step-position-changes-force-new-signs-on-half-the-common-sites.md#a-second-coordinate-from-the-allowed-moves) use these full letters, a short full prefix $P$, a following short block and a suffix of length $j$. Given $P$, mark all full letters whose next-letter probability is at least $\alpha/N$. For a nonempty subset $J\subseteq V$ let $Y_J$ be the block sum projected on $J$. Set

~~~math
 \begin{aligned}
      R_J&=\mathsf H(Y_J\mid P),\qquad t=|J| ,
        \\ D_J&=j\ln(|\mathcal A|2^t)
          -\mathsf H(\text{suffix labels and signs on }J
                        \mid P,\text{suffix positions}).
 \end{aligned}
~~~

The suffix labels here are the **full** labels $a$. For every $J$,

~~~math
               0\le D_J\le tk\ln2-R_J+O_{\delta,r}(k-j+1)+o(k).    \tag{5}
~~~

Indeed, keep the full prefix and block but project the suffix signs to $J$. This word still contains all ordered positions and labels. Given $P$, the block and the projected suffix each determine $Y_J$, so their conditional mutual information is at least $R_J$. Charge the full prefix and block together at most $(k-j)(\ln N+O_r(1))$ and the suffix positions at most $\ln(j!L_j)$. Compare with (4) using the [spacing count ratio](choosing-one-of-two-neighbours-at-almost-every-position-of-a-spaced-sample.md#an-entropy-bound-for-a-uniform-family-of-positions) to get (5).

Use the following two consequences of the same comparison.

* For any set $U=U(P)$ of sites, the expected number of suffix positions in $U$ is $k\mathbb E|U|/N$ up to arbitrarily small errors on scale $k$. This is the [conditional position estimate](one-step-position-changes-force-new-signs-on-half-the-common-sites.md#when-the-second-charge-is-unavoidable), since (4) gives position deficit $o(k)$ before revealing the prefix and symbols cost $O_r(1)$ per slot.
* Suppose at each site of a set $U$ the projected marked vectors with $\beta^i$ stripped off generate, by bounded integer combinations, $t$ triangular vectors with fixed nonzero pivots. The pivots may depend on $\beta$ but must be common over those sites. Then $R_J\ge tH\mathbb E|U|-\xi k$, for arbitrarily small $\xi>0$. More generally each pivot can have its own site set, with the counts added. This is the [triangular probe comparison](one-step-position-changes-force-new-signs-on-half-the-common-sites.md#a-second-coordinate-from-the-allowed-moves). The hypotheses on the full letters follow from (4), the bounded alphabet and the common block sum, whose entropy given the prefix is $O_{\delta,r}(k)$ by the full-word entropy deficit. The comparison uses the entropy drop of the full letters and can measure their sums in any of the stated projections. There are only finitely many projections and bounded combinations, so the same block parameters work throughout.

For brevity write errors as $o(k)$ in the rest of the comparison. Formally, along a further subsequence take the marking threshold $\alpha$ tending to zero sufficiently slowly and the relative errors and $(k-j)/k$ tending to zero. At each fixed tolerance choose the threshold first, then the block parameters for that threshold and all projections as in the cited estimates, and then the inputs sufficiently late. This diagonal convention needs no uniform rate in the dimension of the box.

## From a pair to every projection

We claim that $D_J=o(k)$ for every nonempty $J$. Say a site is complete for $J$ if every possible label and sign pattern on $J$ occurs in at least one marked full letter there. Use the same definition for $J=\varnothing$, testing just labels. Whenever $D_J=o(k)$, all but an expected $o(N)$ sites are complete for $J$. Here $D_\varnothing=o(k)$ follows from (4) by the same calculation as (5) with no sum.

Indeed $D_J$ is a conditional relative entropy from independent uniform symbols. The sum of the expected individual marginal divergences is at most $D_J$. By Pinsker and Cauchy–Schwarz the expected count of missing patterns sampled in the suffix differs from its uniform prediction by $o(k)$, where the missing lists at each site are determined by $P$. Missing patterns require unmarked full letters. These have probability at most $|\mathcal A|2^m\alpha$ per remaining slot by exchangeability and the marking threshold. Each incomplete site has a missing proportion at least $1/(|\mathcal A|2^t)$. The position estimate after (5) proves the assertion.

For $t=1$ take a label with zero displacement. At every site complete for the empty set there is a pivot of absolute value one after stripping off the power. Thus $R_J\ge NH-o(k)$ and (5) gives $D_J=o(k)$.

For $t=2$, every pair of displacements $00,01,10,11$ occurs among the labels, since the vertices differ in some coordinate. At a site complete for labels, call it free if, for some one label, both relative signs occur in the marked projection. Let $F$ be the number of free sites and $B$ the number of other label-complete sites. Thus $\mathbb E(F+B)=N-o(N)$. At a free site with displacements $a,b$ giving both orientations, bounded signed sums give

~~~math
                  (2\beta^a,0),\qquad (0,2\beta^b).
~~~

Using the first vector to eliminate the first coordinate from twice a marked vector for each of $a0,a1$ gives $(0,2)$ and $(0,2\beta)$ up to sign. Hence both $(0,2(1+\beta))$ and $(0,2(1-\beta))$ are available. At the other label-complete sites, subtract twice two vectors for $00,01$ with first coordinate oriented positive. At least one of the same second pivots is available. Choose the pivot giving at least half of these sites, in addition to all free sites. Both possible pivots are nonzero. The first pivot can always be one using $00$. The triangular comparison gives

~~~math
                    R_J\ge H\mathbb E(2F+3B/2)-o(k).                 \tag{6}
~~~

On each of the $B$ sites, the label and the first sign determine the second sign on marked letters. Flag unmarked letters, at entropy cost $o(k)$ by their expected count and concavity of binary entropy. The position estimate gives $D_J\ge(k/N)\mathbb E B\ln2-o(k)$. But (5) and (6) give $D_J\le(k/(2N))\mathbb E B\ln2+o(k)$. Therefore $\mathbb E B=o(N)$ and $D_J=o(k)$.

Now let $t\ge3$. By induction all but an expected $o(N)$ sites are complete for **every** projection of $J$ omitting one sign. Fix the single label $(1,0,0)$, for which every displacement vanishes. At any of these sites the marked projections with this label form a set of sign vectors in $t$ dimensions whose projections deleting one coordinate are all full.

Such vectors span $\mathbb Q^t$. Otherwise the last coordinate is a linear form in the first $t-1$, since these range over their entire cube. A linear form taking only the values $\pm1$ there must be a signed coordinate. Indeed its squared value is identically one, so averaging the square against each product of two distinct signs shows that every pairwise product of coefficients vanishes. This would force two signs to agree up to a fixed sign, contradicting the full projection obtained by omitting a third coordinate.

There are only finitely many possible bases of these sign vectors at fixed $t$. By clearing denominators, bounded integer combinations give the coordinate vectors times a common positive integer. Hence $R_J\ge tNH-o(k)$, and (5) completes the induction.

Finally take $J=V$. Under the product reference used for $D_V$, the table frequencies on the suffix are within $\eta/2$ of uniform except with probability $e^{-\Omega_{r,\eta}(k)}$, by the independent bit tail bound for each indicator. Removing $k-j=o(k)$ slots cannot remove the stipulated deviation of at least $\eta$. Conditional on the full prefix and suffix positions the actual law is therefore supported on this exceptional event, which costs relative entropy $\Omega_{r,\eta}(k)$. This contradicts $D_V=o(k)$ and proves (3).

## The remaining issue

The proof uses the fixed dimension of the box before passing to large inputs. In particular (1) does not treat an arbitrary rule for selecting signs. An exact computation of a signing by a growing-degree polynomial, or a rule predicting only a bounded number of signs near an end of the support, would leave (1) intact.
