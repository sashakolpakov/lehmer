# Critical samples with several simultaneous linear images

## The cost of a vector on one row

For a random vector $Z$ of finite support in a rational vector space and $`\rho>0`$, define

~~~math
       D_\rho(Z)=\min_{V}
           \big(\rho\dim V-\ln\Pr(Z\in V)\big),                       \tag{1}
~~~

where $V$ ranges over rational affine subspaces meeting the support. We can always replace $V$ by the affine span of its intersection with the support, so this is a finite minimum. For scalar $Z$ the answer is the smaller of $`\rho`$ and the negative log largest atom. For vector polynomials, dimension in (1) counts independent **rational coefficient vectors** before evaluation.

Suppose uniform exponential growth fails. Use any minimizing pair $(p,x)$ in the [retained dyadic bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), with $p$ an $n$-bit prime and $x$ of order at least $n$. Write

~~~math
 S_j=\ln\left|\sum_{i=0}^{j-1}\{0,x^i\}\right|,\qquad
 S=S_n,\qquad s=S/n\to0,\qquad Q=2S-S_{2n}=o(S).
~~~

Take an integer $`1\le q\le n`$ and sample a uniform $m$-set $A$ of labels from $[0,q)$, where

~~~math
                     qs\to\infty,\qquad qs/m\to\rho\in(0,\infty).
~~~

Fix positive integers $r,B$ and a nonnegative integer $K$. At each starting site $i$ of a finite set $J$ take an independent random polynomial vector $`V_i(T)`$ of length $r$, degree at most $K$ and integer coefficients in $[-B,B]$. Within each vector the coefficients may have any joint law. For example a single digit or a vector of digits may be fed through a polynomial matrix, which may vary with the site and need not have full rank. Put

~~~math
      Z_a(T)=\sum_{t:\ a+qt\in J}T^t V_{a+qt}(T),\qquad
      Y=\sum_{i\in J}x^i V_i(x^q)\ \in\mathbb F_p^r,\qquad
      E(Y)=-\ln\max_y\Pr(Y=y).
~~~

Thus $`Z_a`$ is the formal Laurent polynomial on one row, including all collisions of its coefficients.

**Theorem.** If $Q=O(qs)$, with probability tending to one we can delete $o(m)$ labels from $A$, leaving $A'$, so that

~~~math
        \boxed{\displaystyle
           E(Y)\ge\sum_{a\in A'}D_\rho(Z_a)-o(|J|).}                  \tag{2}
~~~

This holds simultaneously for every $`J\subseteq A'+q\mathbb Z`$ contained in any interval of $`N\sim(\ln p)/s`$ consecutive integers, with $N$ [specified below](#transfer-and-the-matching-upper-bound). Every law may be chosen after seeing the retained sample. The probability defining $E$ is then over the independent inputs. Without the condition on $Q$ the result still holds for a fixed number of consecutive periods, with the deletion allowed to depend on that number.

**Full sample.** No labels need to be deleted in (2) if the row sizes $`n_a=|J\cap(a+q\mathbb Z)|`$ obey

~~~math
                 \sum_{a\in A} n_a^2\le C_0\frac{|J|^2}{m}
~~~

for any fixed $`C_0\ge1`$. This includes every pattern with $`\max_a n_a\le C_0|J|/m`$. The laws may still vary arbitrarily from site to site. The condition is on the distribution of selected starts across labels, with no lower bound on the fraction of periods used.

**Sharpness.** At $q=n$, let $J=A'+qD$ for any finite set $D$ of period indices within the stated span restriction. Suppose the law at $a+qt$ depends only on $t$, and write $Z$ for the common formal row law. Then simultaneously

~~~math
        \boxed{\displaystyle
               E(Y)=|A'|D_\rho(Z)+o(|J|).}                           \tag{3}
~~~

In particular, (3) holds on the **entire** sample $A$ with $J=A+qD$ and coefficient $m$ in place of $`|A'|`$. The periods, their number and the laws at different periods may all vary. In both formulas the errors divided by $`|J|`$ tend to zero uniformly over the indicated nonempty tests, and empty tests have zero cost. The sample still has vanishing density among all sites.

The [Rényi entropy formulas](#rényi-entropies-and-different-laws-at-the-sites) below give exact values for every fixed integer order at least two on the full sample, including scalar laws that vary within a period under the condition in (12).

For example use just one period and choose a uniform vector in the $r+1$ points consisting of zero and the coordinate vectors. They are affinely independent, so (3) gives

~~~math
              \frac{E(Y)}{|A'|}
               =\min_{0\le j\le r}
                    \left(j\rho+\ln\frac{r+1}{j+1}\right)+o(1).
~~~

At $r=2$ and $`\rho=(\ln3)/2`$ the minimum is on a line. As another example, on $l$ consecutive periods let $`V_i(T)=X_i+T X'_i`$ for two vectors of $r$ independent fair bits, all bits independent. The endpoint coefficients of the formal row are bits and the interior coefficients are sums of two bits, all independent across coordinates and powers. Each has largest atom $1/2$. By additivity below, (3) gives

~~~math
             E(Y)=|A'|r(l+1)\min(\rho,\ln2)+o(l|A'|).
~~~

This accounts for the overlap from the matrix $`[I_r\quad T I_r]`$, whose rank is $r$ despite its $2r$ columns.

## Affine slices and products

For $Z$ of law $`\mu`$, the weights $`w(z)=\exp(D_\rho(Z))\mu(z)`$ satisfy

~~~math
           w\ge0,\qquad \sum_{z\in V} w(z)\le e^{\rho\dim V}
                          \quad\text{for every affine }V .           \tag{4}
~~~

Products of weights on separate factors satisfying (4) again satisfy (4). Project an affine subspace to the first factor. Each nonempty fiber is affine with dimension equal to the original dimension minus that of the projection. Sum over each fiber and then over the projection, and iterate. Consequently $`D_\rho`$ is additive on independent vectors in a direct sum, using products of minimizing slices for the opposite inequality. It is invariant under injective affine maps, by restriction to the image.

For independent $Z,Z'$ in the same space,

~~~math
         D_\rho(Z)\le D_\rho(Z+Z')\le D_\rho(Z)+D_\rho(Z').          \tag{5}
~~~

For the first inequality condition on $Z'$ and translate each tested slice. For the second, membership in two minimizing slices forces the sum into their affine sum, whose dimension is at most the sum of the dimensions. Also $`D_\rho(Z)`$ is at most the log support size by using a singleton.

## Arbitrary vectors on fixed packets of periods

Use the lifted algebraic unit $`\alpha`$ with log measure $`H\sim s`$ and degree $d$ satisfying $`d\ln(4n)=o(ns)`$ from the [retained band estimates](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Write $`\rho_q=qH/m`$ and $C=2(K+1)B$.

Fix a positive packet length $L$. One packet is a vector polynomial of length $r$ with powers $`0,\ldots,L-1`$ and coefficients in $`[-C/2,C/2]\cap\mathbb Z`$. Its alphabet $`\mathcal P`$ lies in $`\mathbb Q^R`$, $R=rL$. At each pair $(a,j)$ of label and packet index the output from a letter $z$ is

~~~math
                        \alpha^{a+qLj} z(\alpha^q).
~~~

For a finite set $I$ of these pairs let $F(I)$ be the log maximum weight of a fiber of their summed output. Word weights are products of arbitrary weights (4) at the pairs, with parameter $`\rho_q`$. On this finite alphabet the constraints reduce to a fixed finite list by taking affine spans. Every weight is at most one, and the total at one pair is at most $`\exp(\rho_q R)`$. There are at most $`C_L`$ vertices of the weight polytope, uniformly in $`\rho_q`$, by counting sets of active constraints. We allow $r,B,K$ in $`C_L`$. A maximum can be attained with vertex weights by optimizing one pair at a time.

We first claim that for any fixed positive integer $b$ and any $`\epsilon>0`$,

~~~math
     I_b=A\times[0,b),\qquad
     \Pr\{F(I_b)>\epsilon m\}\le e^{-\Omega_\epsilon(m)}.             \tag{6}
~~~

The probability constant may depend on the fixed data and sequence. We give details of the passage from scalar digits in the [weighted fiber proof (4)–(6)](the-critical-binary-count-on-random-rows-with-a-fixed-number-of-periods.md#the-largest-atom-with-weights-supplied-after-sampling).

If (6) fails, condition on the event along a subsequence where its probability is $e^{-o(m)}$. Choose maximizing vertex weights and target deterministically given the sample. Draw $`h\ge2`$ independent words given the sample from this fiber with probabilities proportional to their weights. Order the labels uniformly. Write $`Y_0`$ for the ordered positions and $`\mathcal Y`$ for the letters consisting of these positions and the $h$ words of $b$ packets there. Write $`\ell`$ for the total log weight of all the words. With Shannon entropy in nats,

~~~math
       \mathsf H(\mathcal Y)+\mathbb E\ell
         =\mathsf H(Y_0)+h\mathbb E F(I_b)
         \ge m\ln q+h\epsilon m-o(m),
~~~

since $m=o(q)$. At a position concatenate each word's $b$ packets as one vector polynomial of degree below $Lb$. Form its differences from the first word, giving a polynomial vector of length $r(h-1)$. Their evaluations at $`\alpha^q`$, multiplied by $`\alpha^a`$, sum to zero.

Use a prefix $P$ of length $v$ and a following block as in the [exchangeable block comparison (6)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber). Given $P$ let $`\pi`$ be the next-letter law and $`\nu`$ its label marginal. Mark letters of conditional mass at least $`\eta/q`$ and let $`d_a`$ be the formal rank of the marked difference vectors at $a$. The comparison gives for any fixed $`\xi>0`$

~~~math
       \mathsf H(\mathcal Y)
       \le m\,\mathbb E\mathsf H(\pi)-H\mathbb E\sum_a d_a
              +\xi m+O(v).                                         \tag{7}
~~~

Indeed the alphabet per label is fixed, the letters are exchangeable, their values have zero total, and $`\mathsf H(\mathcal Y)\ge m\ln q-o(m)`$. Apply the [varying stride rank estimate (3)](the-critical-binary-count-on-random-rows-with-a-fixed-number-of-periods.md#a-rank-estimate-with-a-varying-stride) at length $Lb$ in dimension $r(h-1)$ to one probe per distinct marked direction. As in the cited proof, pass to the further subsequence there and fix the probe constant first. At fixed $`\eta`$ take the allowed entropy drop sufficiently small, so $v/m$ is as small as required and the block size has a fixed positive lower bound in units of $qH$. Then choose the probe intensity sufficiently small relative to that lower bound. All implicit constants here may depend on $h,L,b$ and the fixed data.

The chain rule giving the full prefix first bounds $`\mathsf H(Y_0)`$ by
$`v(\ln q+hb\ln|\mathcal P|)+(m-v)\mathbb E\mathsf H(\nu)`$. Thus $`\mathbb E\|\nu-\mathrm{Unif}\|_1=O(\sqrt{v/m})+o(1)`$ by Pinsker. At $a$ the marked arrays lie in the inverse image of their difference span. Its dimension is $`bR+d_a`$ since concatenation is injective and the kernel is the diagonal. For each possible choice of the $b$ weight vectors, the product bound (4) now gives total weight on the marked arrays at most

~~~math
                         e^{\rho_q(bR+d_a)} .
~~~

Sum over the at most $`C_L^b`$ choices to dominate the actual weights, which may depend on unseen positions. The entropy inequality against these weights at each label gives, with $`\ell_1`$ the log weight of the next letter,

~~~math
 \begin{aligned}
     \mathbb E[\mathsf H(\pi)+\ell_1]
        &\le \ln q+b(\ln C_L+R\rho_q)+
                         \frac{\rho_q}{q}\mathbb E\sum_a d_a
        \\ &\qquad +O\big(\eta\ln(1/\eta)+\sqrt{v/m}\big)+o(1).
 \end{aligned}
~~~

Here the unmarked letters have total probability at most $`|\mathcal P|^{hb}\eta`$. We included their flags and digits in the error and used their nonpositive log weights. By exchangeability $`m\mathbb E\ell_1=\mathbb E\ell`$. Multiply by $m$ and use (7). The ranks cancel since $`m\rho_q/q=H`$. Taking the fixed errors arbitrarily small forces $`h\epsilon\le b(\ln C_L+R\rho)`$ in the limit, impossible for $h$ chosen sufficiently large at the start. This proves (6).

## One deletion through all packet indices

Keep $L$ fixed and now assume $Q=O(qs)$. Let $D(v)$ be the log maximum number of pairs $(a,b)$ with fixed $`a+\alpha^v b`$, where both entries range over scalar readings at $`\alpha`$ of $v$ digits in $`\{0,\ldots,C\}`$. Each pair of values counts once. The [join estimates (7)–(9)](the-critical-binary-count-on-random-rows-with-a-fixed-number-of-periods.md#passing-to-arbitrarily-many-periods) and [alphabet comparison at the prime width](the-critical-binary-count-on-random-rows-with-a-fixed-number-of-periods.md#returning-to-the-prime) give

~~~math
         D(v)\le d\ln(1+4Cv),\qquad
         D(v)\le D(n)=O_C(Q)\quad(v\le n).
~~~

Packets have disjoint output intervals on consecutive blocks, and we can translate the signed coefficient alphabet by $C/2$. At a join of length $v$ children there are thus at most $`\exp(rD(v))`$ pairs of vector readings for a given sum. Each pair contributes at most the product of the maximal fiber weights of its two children.

The function $F$ is translation invariant in packet index, nonnegative, superadditive on disjoint sets by combining targets, and decreases by at most $`\rho_q R`$ when one pair is deleted, by fixing its letter and summing the weights. Thus $`f(A)=\lim_{j\to\infty}F(I_j)/j`$ exists by superadditivity. Joining $2^k$ copies of $`I_b`$ in a binary tree and letting $`k\to\infty`$ gives

~~~math
          b f(A)\le F(I_b)+r\sum_{j\ge0}2^{-j-1}D(2^j bLq).
~~~

The sum is at most $`O_C(Q)+o_{b,L}(bLqH)`$, with the first constant independent of $b,L$. Indeed the terms above width $n$ cost $`O_C((bLq/n)d\ln(4n))`$ when $`bLq\le n`$, and $`O_C(d\ln(4bLq))`$ otherwise. For any tolerance on $f(A)/m$, choose $b$ sufficiently large at fixed $L$, then use (6) at that fixed $b$ and take the sequence limit. We obtain $f(A)=o(m)$ with probability tending to one.

The [deterministic deletion estimate (11)](the-critical-binary-count-on-random-rows-with-a-fixed-number-of-periods.md#removing-rows-once) uses only the four properties of $F$ just verified. For any $`\lambda>0`$, deleting at most $`4\rho_q R f(A)/\lambda^2`$ labels ensures $`F(I)\le\lambda|I|`$ for all remaining finite sets of pairs. Indeed the copies used in that estimate translate by a whole packet and the loss per erased incidence is at most $`\rho_q R`$. Take $`\lambda`$ tending to zero sufficiently slowly. Scaling each independent packet law by (4) gives, after deleting $o(m)$ labels, simultaneously for all such sets and independent packet letters $`Z_{a,j}`$,

~~~math
      E\left(\sum_{(a,j)\in I}\alpha^{a+qLj}Z_{a,j}(\alpha^q)\right)
          \ge \sum_{(a,j)\in I} D_\rho(Z_{a,j})-o(|I|).              \tag{8}
~~~

Here $E$ denotes negative log largest atom also at the unit. Replacing $`\rho_q`$ by $`\rho`$ costs at most $`R|\rho_q-\rho|`$ per packet in (1). The same deletion works if the packet grid starts at any integral period offset, since the entire output is multiplied by a single nonzero scalar.

For a single packet per label at the same index, (8) needs no assumption on $Q$. Apply (6) with $b=1$, take a maximal disjoint family of violating sets with $`F(I)>\lambda|I|`$, and delete all labels they meet. Superadditivity bounds their total size by $`F(I_1)/\lambda=o(m)`$ for sufficiently slowly decreasing $`\lambda`$.

## From packets to arbitrary overlapping inputs

For a fixed number of consecutive periods take a single packet long enough to contain them and the extra $K$ periods of their outputs. Each nonempty row gives one letter in $`\mathcal P`$ because at most $K+1$ sites contribute at any coefficient. Apply (8), translating the common starting period if necessary.

For arbitrarily many periods, fix $`L>K`$ and divide the period indices into intervals of length $L$. Choose the offset so that at most $`K|J|/L`$ starts fall in the last $K$ periods of their interval, by averaging over $L$ offsets. Omit those starts temporarily. Every remaining input contributes entirely within its packet, whose coefficients lie in $[-C/2,C/2]$. Apply (8) to the pairs with at least one remaining input. There are at most $`|J|`$ of them. On each row the formal sum of these packets is a direct sum of independent letters on disjoint coefficient ranges. Its cost (1) is exactly the sum of the packet costs. By (5), adding back the omitted inputs increases the total cost by at most

~~~math
                    r(K+1)\ln(2B+1)\,K|J|/L .
~~~

Their independent addition cannot decrease the negative log largest atom. This proves (2) at the unit up to this extra error for fixed $L$. For each successive tolerance first choose a fixed $L$ making that error small enough, then a sequence threshold after which the deletion fraction, the failure probability and the packet error in (8) are all below the tolerance. Taking tolerances to zero along these thresholds proves the assertion uniformly with a single deletion for each sample.

## Transfer and the matching upper bound

Take

~~~math
          N=\left\lceil\frac{\ln p-d\ln(C\ln p/H)}{H}\right\rceil
                      -1-Kq\sim\frac{\ln p}{s}.
~~~

The [norm criterion (13)](the-critical-binary-count-on-random-rows-with-a-fixed-number-of-periods.md#returning-to-the-prime) applies to every output coordinate. After a shift, each difference has width at most $N+Kq$ and coefficients bounded by $C$. If it is nonzero at the unit, its absolute norm is at most $`(C(N+Kq))^d\exp((N+Kq)H)<p`$. Thus all equalities agree exactly at the prime. The asymptotic uses $`H\sim s`$, $`s\ge(\ln n)/n`$, $`d\ln(4n)=o(ns)`$ and $`q\le n`$. In particular the range includes any fixed number of consecutive periods. This proves (2).

For the full sample assertion, fix the deletion of (2) and consider a test on the original rows. The omitted inputs are independent of all the retained inputs, so restoring them cannot lower $E(Y)$. By (5) the total cost of their rows in (2) is at most

~~~math
   r(K+1)\ln(2B+1)\sum_{a\in A\setminus A'}n_a
     \le r(K+1)\ln(2B+1)\sqrt{C_0|A\setminus A'|/m}\,|J|
     =o(|J|).
~~~

This proves (2) with the sum over all $A$, uniformly under the stated second moment condition. In particular $J=A+qD$ satisfies it with $`C_0=1`$.

For (3) take $q=n$ and let $A'$ in this argument stand for either the retained labels or the entire sample. First consider a single packet index with the same law $`Z_*`$ at every retained label, and let $V$ attain (1) for this law. Write $`l=\dim V`$. With probability $`\Pr(Z_*\in V)^{|A'|}`$ all letters belong to $V$. Choose $l$ coefficient coordinates giving an injective projection on $V$. Over the unit, the sum of the letters weighted by $`\alpha^a`$ is then determined by the sums of these $l$ coordinates and the fixed scalar $`\sum_{a\in A'}\alpha^a`$, by affine reconstruction. Evaluating at $`\alpha^q`$ and reducing the original outputs can only decrease the number of possible values.

For each selected coordinate the number of possible sums is at most $`|CU|`$, where $U$ is the ordinary binary sumset of length $n$ at the unit and $CU$ denotes repeated addition. This follows by shifting the coefficient alphabet to $[0,C]$. The [bounded alphabet estimate](the-critical-binary-count-on-random-rows-with-a-fixed-number-of-periods.md#returning-to-the-prime) gives $`\ln|CU|\le S+O_C(Q)`$. Counting on the indicated event therefore bounds the negative log largest atom of the packet sum at the prime by

~~~math
           -|A'|\ln\Pr(Z_*\in V)+l(S+O_C(Q))
                     = |A'|D_\rho(Z_*)+o_L(m),                      \tag{9}
~~~

since $`S/m\to\rho`$, $`|A'|\sim m`$ and $`l\le rL`$.

For arbitrary $D$ trim the last $K$ periods of packets as before, omitting at most $`K|D|/L`$ period indices. There are at most $`|D|`$ nonempty packet indices. Negative log largest atom is subadditive for independent sums by combining maximizing values. Use (9) on each packet and bound the cost of each omitted input by the log alphabet size. The sum of the retained packet costs per row is at most $`D_\rho(Z)`$ by direct sum additivity and the first inequality of (5). Consequently

~~~math
      E(Y)\le |A'|D_\rho(Z)+o_L(|J|)
                  +r(K+1)\ln(2B+1)\,K|J|/L.
~~~

This upper bound holds for every fixed $`L>K`$ on every sample with $`|A'|\sim m`$. Taking the sequence limit and then $`L\to\infty`$ gives (3) in both versions.

## Rényi entropies and different laws at the sites

Fix an integer $`h\ge2`$ and write

~~~math
    H_h(X)=-\frac{1}{h-1}\ln\sum_z\Pr(X=z)^h,\qquad
    \Delta_h X=(X_2-X_1,\ldots,X_h-X_1)
~~~

for independent copies $`X_1,\ldots,X_h`$. For these assertions take the range $N$ above with $B$ doubled. Use (2) and (3) in dimension $r(h-1)$ with coefficient bound $2B$, so the deletion can depend on $h$. The original assertions can hold on the same rows by zero padding.

For the vector polynomial inputs of (2) we have

~~~math
     H_h(Y)\ge\frac{1}{h-1}\sum_{a\in A'}D_\rho(\Delta_h Z_a)
                                 -o(|J|).                            \tag{10}
~~~

All full sample and equality assertions above apply as well. Indeed, for any finite law $`\mu`$ on an additive group, the atom of the difference vector at $`(y_2,\ldots,y_h)`$ has mass

~~~math
         \sum_z\mu(z)\prod_{j=2}^h\mu(z+y_j)\le\sum_z\mu(z)^h
~~~

by Hölder, with equality at the origin. Thus $`E(\Delta_h Y)=(h-1)H_h(Y)`$. Differences commute with forming each formal row and with evaluation. The vector of differences at each site is a single allowed input, with independence between sites.

### A quotient formula at every integer order

For any finite law of a rational vector $Z$ in a space of dimension $u$, set

~~~math
  C_h(Z)=\min_W\big(\rho\dim W+H_h(Z\bmod W)\big).
~~~

The minimum runs over rational linear subspaces $W$. Only the partition of the support into cosets matters for the entropy term, so we can restrict to spans of differences within those cosets. We claim that

~~~math
            \boxed{\displaystyle
                    D_\rho(\Delta_h Z)=(h-1)C_h(Z).}                 \tag{11}
~~~

For the upper bound take the slice $W^{h-1}$, whose mass is the probability that all $h$ copies are equal modulo $W$.

For the lower bound pull an arbitrary affine slice of codimension $k$ in the difference coordinates back to the $h$ independent copies. Write the resulting event as

~~~math
                \mathcal E=\left\{\sum_{j=1}^h L_j Z_j=b\right\}
~~~

with rational linear maps to $`\mathbb Q^k`$. Their images span $`\mathbb Q^k`$, since taking differences is onto. Also $`\sum_j L_j=0`$ by invariance under a common translation. Thus discarding any one map leaves the images spanning the same space.

For each $i$ order the indices other than $i$. For $`j\ne i`$ let $`\pi_{ji}`$ be $`L_j`$ followed by the quotient by the sum of the images preceding $j$ in this order. Then

~~~math
             \sum_{j\ne i}\mathop{\mathrm{rank}}\pi_{ji}=k.
~~~

On $`\mathcal E`$, knowing $`Z_i`$ and the inputs later than $j$ determines $`\pi_{ji}Z_j`$, by passing to that quotient.

Write $`\mu`$ for the law of $Z$ and $`p_{ji}`$ for the law of $`\pi_{ji}Z`$. On tuples in the support define

~~~math
        W_i(z_1,\ldots,z_h)=
          \mu(z_i)\prod_{l\ne i}p_{il}(\pi_{il}z_i)
                          \prod_{j\ne i}\frac{\mu(z_j)}{p_{ji}(\pi_{ji}z_j)} .
~~~

All denominators are positive. Every projection mass cancels on multiplying over $i$, so $`\prod_i W_i=\prod_j\mu(z_j)^h`$. In summing $`W_i`$ over $`\mathcal E`$ with $`z_i`$ fixed, sum the other inputs from first to last in their chosen order. Each ratio is a conditional mass on one projected fiber, so its sum over the permitted values is at most one. This remains true after earlier variables have been eliminated, since they have zero image in the quotient used at the current step. Thus by Hölder on $h-1$ factors,

~~~math
 \begin{aligned}
          \sum_{\mathcal E} W_i
          &\le\sum_z\mu(z)\prod_{l\ne i}p_{il}(\pi_{il}z)
          \\ &\le\prod_{l\ne i}\left(\sum_y p_{il}(y)^h\right)^{1/(h-1)}
            =\exp\left(-\sum_{l\ne i}H_h(\pi_{il}Z)\right).
 \end{aligned}
~~~

Apply Hölder to the geometric mean of the $`W_i`$ on $`\mathcal E`$. There are $h(h-1)$ ordered projections, with rank sum $hk$. Each contributes at least $`C_h(Z)-\rho\dim\ker\pi_{il}`$ to the entropy sum, so

~~~math
       -\ln\Pr(\mathcal E)
          \ge \frac1h\sum_i\sum_{l\ne i} H_h(\pi_{il}Z)
          \ge (h-1)C_h(Z)-\rho\big((h-1)u-k\big).
~~~

The dimension in the last term is exactly that of the tested slice. This proves (11).

### Different laws at the sites

For scalar digits $`X_i`$ with laws $`\mu_i`$ on $`[-B,B]\cap\mathbb Z`$, (10) gives

~~~math
    \boxed{\displaystyle
      H_h\left(\sum_{i\in J}x^i X_i\right)
        \ge\sum_{i\in J}\min\big(\rho,H_h(X_i)\big)-o(|J|).}         \tag{12}
~~~

Indeed the only linear subspaces for one digit are zero and the whole line. Apply (11) to each digit and use direct sum additivity of (1) on the independent difference vectors at distinct powers on each row. The same reasoning for vector digits $`X_i`$ of length $r$ without polynomial overlap gives $`\sum_{i\in J}C_h(X_i)-o(|J|)`$.

The masks in (12) use the retained rows or satisfy the full sample condition of (2). The laws may vary arbitrarily by site. At $q=n$ we have **equality up to $`o(|J|)`$ on the entire sample** for $J=A+qD$ whenever for each period $`t\in D`$ either all $`H_h(X_{a+qt})\le\rho`$ or all $`H_h(X_{a+qt})\ge\rho`$ as $a$ varies. Different periods can use different alternatives. This includes a common scalar law repeated across labels in each period. Even on a general permitted mask, if all sites are in the first alternative, (12) matches the input entropy since grouping atoms cannot increase $`H_h`$.

In the vector case the sufficient condition for equality on $J=A+qD$ at $q=n$ is that for each $t$ a common subspace $W$ minimizes $`C_h(X_{a+qt})`$ for all labels $a$. This includes the two scalar alternatives. In one such period let $`U_0`$ be its output, and let $`R_0`$ be the list of all input cosets modulo $W$. Given the list, each input lies in a specified translate of $W$. Choosing the same $`\dim W`$ coefficient coordinates on each translate as in (9), we see that $`U_0`$ has at most $`\exp(M)`$ possible values at each list, for $`M=(\dim W)(S+O_B(Q))`$. The affine translation terms are now fixed by the list. Consequently

~~~math
   \sum_y\Pr(U_0=y)^h
   \ge\sum_{y,z}\Pr(U_0=y,R_0=z)^h
   \ge e^{-(h-1)M}\sum_z\Pr(R_0=z)^h .
~~~

This gives $`H_h(U_0)\le M+H_h(R_0)=\sum_{a\in A}C_h(X_{a+qt})+o(m)`$ by independence and $`S/m\to\rho`$. Add over independent periods, using $`|J|=m|D|`$ and the fact that grouping their outputs into one sum cannot increase $`H_h`$. This proves the stated equalities.
