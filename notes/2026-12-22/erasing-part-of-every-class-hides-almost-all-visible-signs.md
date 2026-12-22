# Erasing part of every class hides the whole signing

Use the [equal partition experiment](the-probability-of-bisecting-every-class-of-an-equal-partition.md#the-threshold-for-existence) at the threshold $qH\to\ln 2$. Thus $\beta$ runs through nontorsion algebraic units of degrees $d$, with $H=\ln M(\beta)\to0$ and no torsion quotient between distinct conjugates. Write $M=nH$, $F=[0,n)\cap\mathbb Z$ and $k=n/q$. Assume $d\ln(6n)=o(M)$ and $q\ln(n+1)=o(n)$. These hold at the long factorial widths of that experiment. Then $k\ln2\sim M$.

A uniform ordered partition $C$ into $q$ equal classes gives each position $i$ a label $`C_i`$. A solution is a choice of signs $\sigma$ such that each class separately has

~~~math
           \sum_{C_i=j}\sigma_i=\sum_{C_i=j}\sigma_i\beta^i=0 .
~~~

The result also holds with $\beta$ replaced by a reduction at an $n$-bit prime. Every modular return lifts, since the log absolute norm of a nonzero signed sum would be at most $`M+d\ln(6n)<\ln p`$ by the embedding bound. We work at the unit throughout the proof.

## A prediction bound even with one prescribed completion

Condition on **any** family of partitions of probability $\exp(-o(n))$ admitting solutions. Choose any one solution for each partition, for example the unique one extending a fixed prescription as in the [sparse prescription criterion](the-probability-of-bisecting-every-class-of-an-equal-partition.md#a-finite-test-with-exactly-one-completion). Erase the labels at a set $R$, retaining all the other labels. Write $V=F\setminus R$. Use any of the following choices.

* In each class erase a uniform subset of size $\lfloor\lambda k\rfloor$, independently between classes, with $`0<\lambda<1`$ fixed.
* Erase a uniform subset of $\lfloor\lambda n\rfloor$ positions independently of the partition.
* Erase one fixed residue class modulo any fixed integer $l\ge2$.

**Theorem.** Even including the signs at erased positions, in natural units,

~~~math
          \boxed{\displaystyle
               \mathsf H(\sigma\mid R,C_V)=n\ln 2-o(n).}         \tag{1}
~~~

For every $\epsilon>0$, any rule given $`(R,C_V)`$ which lists at most $2^n e^{-\epsilon n}$ possibilities for the whole signing has probability at most $`\exp(-\Omega_\epsilon(n))`$ of including the answer. Constants can depend on the fixed erasure parameter. The same exponential conclusion holds for a rule trying to guess at least a fraction $1/2+\epsilon$ of the visible signs correctly, by the Hamming ball bound.

One may also test just the visible signs or any other set of at least $cn$ positions selected from the observation, for fixed $c>0$. Extend a list by allowing all signs outside those positions. Its fractional size in the sign cube stays unchanged.

Thus even when a known prescription isolates the solution, the retained labels do not allow a positive prediction advantage on an event of subexponential cost. This gives an additional requirement for the obstruction at the threshold. It leaves open whether such an obstruction exists.

## Reduction to predicting the visible signs

It suffices to prove maximal entropy up to $o(n)$ and the exponential list bound for just $`\sigma_V`$ given $`(R,C_V)`$, for each fixed choice of erasure parameter. Indeed choose a smaller fixed erasure fraction and first hide $R'\subseteq R$. The larger erasure can be simulated using just $R'$ and the labels outside it. In each class choose the additional positions uniformly among those visible, or in the second experiment choose the additional positions uniformly on the entire visible set. In the deterministic experiment take for $R'$ one residue class inside $R$ modulo a sufficiently large fixed multiple of $l$.

The signs outside $R'$ given this finer observation have entropy at least $`|F\setminus R'|\ln 2-o(n)`$. The simulation uses independent randomness, so this is also a lower bound for the entropy in (1). Let the smaller erasure fraction tend to zero after taking the limit. For the list claim choose it so that $`|R'|\ln2<\epsilon n/2`$. Simulate the coarser observation and project its list onto the sites outside $R'$. This gives a list saving at least $\epsilon n/2$ in log size on the finer visible experiment, and its probability of success is at least the original one. The visible list bound holds also for randomized rules by fixing their randomness.

## Two completions of the visible information

We may condition further on any event of probability $\exp(-o(n))$ in this experiment. Against independent uniform labels the label law still costs only $o(n)$ in relative entropy, including the cost of the equal sizes, at most $q\ln(n+1)$. In the random cases compare the joint law of the labels and $R$ to independent uniform labels and independent Bernoulli erasures of parameter $\lambda$. The joint cost is still $o(n)$, since conditioning on the erased sizes costs $O(q\ln(n+1))$ by the binomial formula. In the deterministic case use the fixed $R$ as reference.

Write $G$ for $R$ together with the vector of hidden class sizes $`m_j=|\{i\in R:C_i=j\}|`$. Its size vector has entropy at most $q\ln(n+1)$. The chain rule for relative entropy therefore gives

~~~math
         \mathbb E_G D(\mathcal L(C\mid G)\Vert U_C)=o(n),            \tag{2}
~~~

where $`U_C`$ is the independent uniform label law. The visible labels and $R$ determine $G$ since the classes have size $k$.

For fixed $G$ compare the signed labels to independent uniform labels with independent fair signs. The mean divergence $`D_1`$ is at most $n\ln2+o(n)$ by (2). Draw the visible signed labels from their actual marginal, then draw **two conditionally independent copies** of the hidden signed labels given $G$ and the visible signed labels. Relative to the corresponding product reference on $V,R,R$, write $`D_2`$ for the mean divergence. Write $`D_V`$ for the mean divergence on the visible part alone. Then

~~~math
                   D_2=2D_1-D_V.                                    \tag{3}
~~~

We will show that $`D_2\ge 2n\ln2-o(n)`$. Thus $`D_V=o(n)`$ and the visible sign entropy is $`|V|\ln 2-o(n)`$ by conditioning on the visible labels. The same proof under the extra conditioning gives the exponential conclusion. Otherwise on a subsequence the list succeeds with probability $\exp(-o(n))$, and conditioning on success contradicts this entropy lower bound.

## Projecting to one label

In the doubled experiment let $`D_{j,G}`$ be the divergence on retaining only occurrences of label $j$, including their signs, in all three parts. Each site in the projected reference has probability $1/q$ of occurrence and then a fair sign. The [colour divergence inequality (4)](the-probability-of-bisecting-every-class-of-an-equal-partition.md#the-cost-of-requiring-disjointness) gives

~~~math
      \mathbb E_G\sum_j D_{j,G}\le b_q D_2,\qquad
                     b_q=\frac{\ln q}{\ln q-1+1/q}=1+o(1).           \tag{4}
~~~

Indeed at one site, retaining the sign adds the same amount on both sides before multiplication by $`b_q`$. This is the conditional divergence of the sign from a fair sign given the label, averaged over labels. The chain rule proof applies to all sites of the three parts. Apply the same inequality without signs to (2). For a uniform label $j$ and random $G$, with probability tending to one the positions of this label in $R$ have divergence $o(k)$ from independent inclusion with probability $1/q$. This holds for **each** hidden copy since they have the same marginal.

For such a label $`m_j=(\lambda+o(1))k`$, taking $\lambda=1/l$ in the progression case. In fact the divergence dominates minus the log probability that a binomial variable of mean $`|R|/q`$ has the prescribed size, so a fixed relative discrepancy costs order $k$. The divergence of the position set from the uniform $`m_j`$-set on $R$ is also $o(k)$, by conditioning the reference on its size.

We need the following single-label bound for these typical choices of $(G,j)$,

~~~math
                         D_{j,G}\ge 2M-o(M).                           \tag{5}
~~~

Since $qM\sim n\ln 2$, this suffices in (4). More precisely, to disprove the needed lower bound in probability one would have a positive probability of $`D_{j,G}<(2-\epsilon)M`$ along some subsequence. We work on such choices with the position conclusions above. The typical property of $R$ used next also holds with probability tending to one for each fixed choice of probe parameters.

## Entropy available on the erased positions

At each site of $R$ give independent Poisson offers of mean $u=\delta H/p$, disclose the counts, and choose each offered copy independently with probability $p=e^{-L/\delta}$. Here $p$ denotes the coin parameter. Give an accepted copy at $i$ value $`\tau_i\beta^i`$. Let $`g_\tau(u;R)`$ be the entropy of the sum given the counts, for arbitrary fixed signs $`\tau_i`$.

For every $\eta>0$, on a further subsequence of any subsequence we may fix $L$ so that for each sufficiently small fixed $\delta>0$, with probability tending to one over $R$,

~~~math
             \inf_\tau g_\tau(u;R)\ge (1-\eta)M.                      \tag{6}
~~~

Removing $b$ sites on the left loses at most $(L+\delta)Hb$, by the entropy of their coins. This loss bound also holds for $b$ depending on other data, once the set and signs are fixed.

For the progression choice, $\beta^l$ has the same degree by the assumption on conjugate quotients, and log measure $lH$. Divide out the common power. The [sparse entropy theorem (1)](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) applies at sparsity $\delta/l$, with $L$ chosen to be $l$ times the constant of that theorem. With tolerance $\eta/2$ this gives (6) for all sufficiently large widths.

For random erasures first use all positive signs. Under independent erasures the count at each original position is zero off $R$ and Poisson of mean $u$ on $R$. It can be coupled to a Poisson count of mean $\lambda u$ with expected absolute discrepancy $O(u^2)$ per site. Indeed the two probabilities of a positive count are $\lambda u+O(u^2)$, and both expected excesses over one are $O(u^2)$. Given the counts, the choice law does not require $R$. Conditioning on both lists and using shared coins for matched offers costs at most $\ln2$ per unmatched offer. Thus the mean entropy differs from that on the full interval at intensity $\lambda u$ by $O(nu^2)=o(M)$ for fixed parameters.

For each fixed integer $a\ge1$ this argument works also at intensity $u/2^a$ with the same $p$. Choose $`L=2^a L_0/\lambda`$ with $`L_0`$ supplied by the sparse entropy theorem at tolerance $\eta/4$, using sparsity $\lambda\delta/2^a$ there. We obtain mean entropy at least $(1-\eta/4)M-o(M)$ for positive signs at intensity $u/2^a$ on $R$. Changing one erasure changes this entropy by at most $(L+\delta)H$. The bounded differences inequality thus excludes entropy below $(1-\eta/2)M$ with probability $e^{-\Omega(n)}$. This transfers to the conditioned law since its divergence on $R$ is $o(n)$, by applying divergence to the event and its complement.

To obtain uniformity in the signs use the [three-copy comparison](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes). For any signs and any intensity $v$, with $p$ unchanged,

~~~math
                2g_\tau(2v;R)\ge g_\tau(v;R)+g_+(v;R).
~~~

Indeed for three independent sums $X,Y,Z$ at intensity $v$ with the same signs, the pair $(X+Z,Y+Z)$ gives $X-Y$ and retains the entropy of $Z$ upon revealing $X,Y$. Condition on all counts, whose pooling is sufficient for the law of each sum. The difference contains independent offers of each sign on each site, so its entropy is at least the one using just the positive signs. By monotonicity and iteration $`g_\tau(u;R)\ge(1-2^{-a})g_+(u/2^a;R)`$. Choose $a$ large in terms of $\eta$. This proves (6) with no union bound over sign choices.

## The two hidden lists

Fix $G,j$ and write $`m=m_j\sim\lambda k`$. The visible signed set of this label is $Y$, and the two hidden signed sets have $m$ elements each. Order these two sets uniformly and independently, writing $`X_1,X_2`$ for the lists, with position lists $`I_1,I_2`$. For the proof of (5) suppose $`D_{j,G}\le 2M`$. Against the product reference of a uniform visible set of its prescribed size with fair signs and two lists of independent uniform positions in $R$ with fair signs, the divergence of $`(Y,X_1,X_2)`$ is at most $`D_{j,G}+o(k)`$. Indeed conditioning the original reference on the three sizes decreases divergence. Ordering preserves divergence when both laws are ordered this way. Replacing sampling without replacement by independent sampling costs $`O(m^2/|R|)=o(k)`$ per list. In particular

~~~math
    D(\mathcal L(I_a)\Vert\mathop{\rm Unif}(R)^{\otimes m})=o(k)
                          \quad(a=1,2) ,                              \tag{7}
~~~

by the separate position conclusions above. The joint divergence is only known to be $O(k)$.

Shuffle the two ordered hidden lists together uniformly, keeping a tag $a=1,2$ at each slot. Denote this exchangeable sequence by $X$. A letter $(i,\sigma,a)$ has value $`\sigma\beta^i e_a`$ in two coordinates. Its total is known given $Y$, since both coordinates equal the negative sum on $Y$. The shuffled reference can be replaced by independent letters with tags uniform on $`\{1,2\}`$ at additional cost $O(\ln m)$ for the two tag counts. Thus

~~~math
 D_{j,G}+o(k)\ \ge
      \ \ln N_Y+2m\ln(4|R|)-\mathsf H(Y,X),                            \tag{8}
~~~

where $`N_Y`$ counts the possible signed visible sets of the prescribed size in the reference.

Let $A$ be a prefix of $b\le m/2$ slots. We claim that conditional on $A$ and on either tag, the next position law is within $O(\sqrt{b/k})+o(1)$ of uniform on $R$ in expected total variation. To verify this, first fix the tag sequence of the prefix, independent of the lists. Let $`b_1,b_2`$ count the two tags in the prefix and consider tag one. Without revealing anything from list two, the expected divergence of the remaining position list of tag one from independent uniform positions, given its own prefix positions, is $o(k)$ by (7). Its prefix signs can increase this by at most $`b_1\ln2`$. Revealing the first $`b_2`$ signed letters of list two costs another $`O(b_2)`$ in mutual information. Indeed, conditional on all of list one, list two is exchangeable. Its expected full divergence from independent uniform signed positions is $O(k)$ by the joint bound. Its first $`b_2`$ positions with signs cost at most the fraction $`b_2/m`$ of that divergence, by the chain rule and decreasing successive conditional entropies. This bounds the mutual information even with the first prefix given, since that prefix is a function of list one. The unseen positions of tag one are still exchangeable, so subadditivity bounds the next-position divergence by $`(o(k)+O(b))/(m-b_1)`$. Pinsker proves the claim, and exchanging the tags gives the other case.

## Both sums must be paid for

Use the [exchangeable block and independent probe estimate (6)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) on $X$. We detail the application since the visible set is shared.

For fixed small $\kappa>0$ choose a prefix $A$ of length $b$ and a following block $B$ of length $r$ with $b+r\le m$, $b\le\kappa r$, $z=r/M$ bounded below by a positive constant at fixed parameters, and drop in next-letter conditional entropy at most $\kappa$ across this block. Such a choice exists since these entropies decrease and lie between $`\ln(4|R|)-O(1)`$ and $`\ln(4|R|)`$ through half the word by the joint divergence bound. Use more than the bounded variation divided by $\kappa$ successive intervals with endpoints growing by a fixed factor exceeding $1+1/\kappa$, starting at a sufficiently small fixed fraction of $m$.

Write $S$ for the block sum. Given $A$, both the block and the pair consisting of its suffix and $Y$ determine $S$. Their conditional mutual information is at least $\mathsf H(S\mid A)$. Bounding the visible entropy by $`\ln N_Y`$ and every hidden letter by $`\ln(4|R|)`$ gives, by (8),

~~~math
                     D_{j,G}+o(k)\ge\mathsf H(S\mid A).                \tag{9}
~~~

Also $\mathsf H(S\mid A)=O(M)$. For each tag keep a sign of largest conditional mass at every hidden position where the tag and position have joint next-letter mass at least $1/(16n)$. The tag probabilities exceed $1/4$ for the chosen prefixes. By the total variation estimate the expected number of discarded hidden positions per tag is $O(\sqrt\kappa)n+o(n)$. Every retained letter has mass at least $1/(32n)$.

Given $A$, put independent probes as in (6) on the retained letters with their selected signs and tags. Write $Z$ for their sum and $N$ for their counts. On a set $R$ satisfying (6), independence across tags and the deletion estimate give

~~~math
   \mathsf H(Z\mid A,N)
      \ge 2(1-\eta)M-(L+\delta)M\big(O(\sqrt\kappa)+o(1)\big).
~~~

The [independent probe comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) gives the opposite inequality

~~~math
   \mathsf H(Z\mid A,N)
      \le\mathsf H(S\mid A)
          +M\left[\kappa z+
              O\left(\frac{\delta}{z}+L\sqrt\kappa\right)+o(1)\right]. \tag{10}
~~~

Its inputs are exchangeability, the entropy drop, the fixed mass cutoff and the $O(M)$ sum entropy. The block here has those properties without conditioning on $Y$. For clarity, independently mark each slot with probability $1/2$ and insert the first $a$ block letters into the marked slots in order, where $a$ is the number of marks. The resulting sum has entropy given $A$ at most $\mathsf H(S\mid A)+\kappa r+\ln(r+1)$ by the block divergence bound. By (9) of the linked comparison the sum of entropy gains of single independent $p$-coins on retained letters is

~~~math
         O\left(np\left(1/z+
              \ln(1/p)(\sqrt\kappa+O(r^{-1/2}))\right)\right).
~~~

Independent additions only decrease further gains. Multiply by the offer intensity $\delta H/p$ and use $\delta\ln(1/p)=L$ to obtain (10).

Choose $\eta$ for the desired error, then $L$ from (6), then $\kappa$ sufficiently small and finally $\delta$ sufficiently small compared with the fixed lower bound on $z$. All these choices precede choosing the typical $G,j$ in a possible violating sequence. The last two bounds and (9) give $`D_{j,G}\ge 2M`$ up to arbitrarily small multiples of $M$. This proves (5) in probability in the sense required above, and therefore (1).

## Two disjoint places to correct the labels

This gives a finite test with **all signs drawn at random and then held fixed**. At an odd $n$-bit prime $p$ and a multiplier $x$ of order above $p^{1/3}$ use $x^i\bmod p$ for the powers, keeping the counts integral. Take an integer $l\ge2$ and an integer $q\ge2$ dividing $n/2$. Draw independent uniform labels in $`\{1,\ldots,q\}`$ and independent fair signs on all sites.

For $a=0,1$ let $`E_a`$ be the following event. By changing only the labels on the positions $i\equiv a\bmod l$, one can achieve equal class sizes and zero signed counts and sums in every class. No signs can be changed. The two corrections in $`E_0\cap E_1`$ start from the same input and may give different partitions.

**Criterion.** Uniform exponential growth of the ordinary subset sums is equivalent to the existence of an integer $l\ge2$, a constant $\eta>0$ and infinitely many integers $j$ such that at $n=j!$,

~~~math
                \Pr(E_0\cap E_1)\le e^{-\eta n}                       \tag{11}
~~~

for every such $p,x,q$. The criterion also works with $`E_0`$ alone, or with the probability maximized over all fixed choices of signs, since the upper bound under growth below is uniform in them.

Under growth take a [dissociated set](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#a-finite-test-by-existence-at-equal-sizes) $D$ of at least $cn$ positions. Choose $l>4/c$ and write $`R_0`$ for the first erasure set. Fix the signs and the labels outside $`D\cup R_0`$. For each proposed set of replacement labels on $`R_0`$ at most one label assignment on $`D\setminus R_0`$ works, since two would give a nontrivial signed relation by comparing one class. Consequently

~~~math
                       \Pr(E_0)\le q^{2|R_0|-|D|}\le e^{-\Omega(n)}
~~~

uniformly in $q$.

If growth fails, use the [critical inputs with a fixed isolating prescription](the-probability-of-bisecting-every-class-of-an-equal-partition.md#a-finite-test-with-exactly-one-completion) at every sufficiently large factorial width. In particular these come from the unit regime of (1), with

~~~math
      g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
                    \qquad q=\lfloor(\ln2)/g\rfloor .
~~~

Condition on the successful family there, of probability $\exp(-o(n))$, and take the isolated signing. Fix $l$ and write $`R_a`$ for the residue classes above. The joint law of the whole signing and the labels outside $`R_a`$ has divergence $o(n)$ from independent fair signs and independent uniform labels, by (1), (2) and data processing.

Let $B$ record all signs and the labels outside $`R_0\cup R_1`$, and let $`X_a`$ be the labels on $`R_a`$. Keep the law of $B$ and draw $`X_0,X_1`$ independently given $B$ from the two conditional laws. The marginals on $`(B,X_a)`$ are unchanged, so **both corrections exist**. Each completion can even be required to be the unique signing extending the same fixed sparse prescription on its corrected partition. By the chain rule the divergence of this new law from the independent experiment is the sum of the two marginal divergences minus that on $B$, hence $o(n)$. A law supported on an event costs at least minus the log of its reference probability. This proves $`\Pr(E_0\cap E_1)\ge e^{-o(n)}`$, contradicting (11). The required exponential upper bound remains open.

## Counting the corrections under one prescription

In the obstruction above, fix the prescription supplied by the criterion for a unique completion. For $a=0,1$ let $`N_a`$ count assignments of the labels in $`R_a`$ for which the resulting partition has equal classes and the given signing is the unique successful one extending that prescription. For **every** fixed $l\ge2$, with probability at least $\exp(-o(n))$ under the independent experiment, both counts satisfy

~~~math
             \boxed{\displaystyle
                   N_a=q^{|R_a|}2^{-n}\exp(o(n))
                            \qquad(a=0,1).}                          \tag{12}
~~~

Indeed let $\mathcal S$ be all equal partitions with an isolated solution for this prescription. Then $`|\mathcal S|=q^n e^{-o(n)}`$ by the threshold theorem and the equal-size probability. Use the uniform law on $\mathcal S$ with its unique signing. For the projection $`Z_a`$ onto the full signing and the labels outside $`R_a`$, its density relative to the independent experiment is

~~~math
                 L_a(Z_a)=\frac{2^n q^{n-|R_a|}N_a}{|\mathcal S|}.
~~~

We have $`\mathbb E\ln L_a=o(n)`$ under this projected law. Since $`\Pr(\ln L_a<-v)\le e^{-v}`$ for $v>0$, the negative part has expectation at most one and $`\mathbb E|\ln L_a|=o(n)`$. Both marginals are preserved by the conditional independent sampling over $B$. Thus both log densities are $o(n)$ with probability tending to one there, with tolerances tending to zero sufficiently slowly after normalization by $n$. The divergence of this law from the independent experiment is $o(n)$. Applying the binary divergence inequality to the event proves (12).

In particular at least $2^{n-o(n)}$ choices of the whole signing have probability at least $e^{-o(n)}$ over the labels of admitting both counts in (12), by averaging. Every sign is then fixed before the labels are sampled.
