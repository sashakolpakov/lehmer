# One common set for an energy quadruple

Consider a uniform quadruple of successful sets with the first two indicator vectors adding up to the same vector as the last two. On the sequence forced by failure of uniform exponential growth, a short sample from **any one** of the four sets locates almost all four sets. At a position occurring once on each side there are four choices of membership and four choices of the two witness signs. All sixteen patterns are uniform in the prediction below, even for a deterministic choice of witnesses.

## Statement

Use the [energy theorem and its sequence of long prime reductions](the-additive-energy-of-the-rarest-successful-layer.md#an-integer-inequality). At the prime $p$ take $n=\lceil\log_2 p\rceil$, a multiplier $x$ of order at least $n$, and the rarest even size $l$ defined there. A successful $l$-set in $[0,n)$ admits a signing with equally many signs of both kinds and zero signed sum of powers of $x$. Put

~~~math
           K=2l,\qquad c=(\ln2)/2,\qquad M=nH\sim K ,
~~~

where $H\to0$ is the log measure of the lifting unit $\beta$. We have $d\ln^2(6n)=o(K)$ for its degree $d$. All equalities of signed partial sums lift. In fact a nonzero difference has absolute norm at most $(2n)^d e^{nH}\lt p$ and so cannot vanish on reduction. Thus the block entropies below are the same at the unit and in the prime cycle.

Choose an ordered quadruple $(A_1,A_2,A_3,A_4)$ uniformly from the energy count $E$. Write

~~~math
        \mathbf1_{A_1}+\mathbf1_{A_2}
          =\mathbf1_{A_3}+\mathbf1_{A_4}
          =2\mathbf1_J+\mathbf1_V,\qquad
           J\cap V=\varnothing,\quad j=|J|,\quad k=|V|=K-2j .
~~~

Select one witness on each set by any rule, possibly randomized. At each single site in $V$ record which member of each pair contains it and the two signs there. Let $W$ be a uniform ordering of these sites with their patterns, independent of earlier choices given the marked sites. Entropies are in nats.

**Theorem.** There is a deterministic family $\mathcal D$ of $\exp(o(K))$ sets of size $\lfloor cn\rfloor$ and a choice $D=D(V)\in\mathcal D$ such that the following hold.

* The expected number of positions of the quadruple outside $D$ is $o(K)$. For any predetermined collection of $\exp(o(K))$ tests $B\subseteq[0,n)$, simultaneously over those tests and all sixteen patterns $u$,

~~~math
      \max_{B,u}\left|
       \frac{\#\{\text{letters of }W\text{ in }B\text{ with pattern }u\}}K
                        -\frac{|D\cap B|}{16cn}\right|
                  \longrightarrow 0\qquad\text{in probability}.       \tag{1}
~~~

* A uniform sample without replacement of $o(K)$ positions from any one $A_i$, without the signs, suffices to estimate $D$ up to expected symmetric difference $o(n)$. The same holds for a sample of the single sites.
* There is a deterministic $h=o(K)$ such that on revealing $J$, the witness signs there and the first $h$ letters, the next letter has conditional law within $o(1)$ in expected total variation of uniform on $D$ times the sixteen patterns. More strongly, the conditional law of all but $o(K)$ remaining letters has relative entropy $o(K)$ against an independent product with a vanishing fraction of uniform noise, as specified in (9) below.
* The log number of signing witnesses on each of the four sets has expectation $o(K)$. The four full signed sums of a block of the word each carry $cK+o(K)$ nats, jointly $4cK+o(K)$, in the sense of (10) below.

All claims about a fixed number of exposed letters can be read conditionally on $k\ge K/2$, which holds apart from probability $\exp(-\omega(K))$.

## The entropy available for each signing

Let $R$ count ordered representations of the common sum. The [coefficient estimate (4)](the-additive-energy-of-the-rarest-successful-layer.md#from-the-moment-sum-back-to-its-coefficients) and $R\le2^K$ give $\mathbb E\ln R=K\ln2+o(K)$. We need the stronger overlap bound

~~~math
                 \mathbb E j\ln(n/K)=o(K),\qquad
                 \mathsf H(J)=o(K).                                 \tag{2}
~~~

Indeed weight the energy at overlap $j$ by $(n/K)^{j/2}$. If $j/K$ stays bounded below, the [elementary overlap bound](the-additive-energy-of-the-rarest-successful-layer.md#counting-coordinates-equal-to-two) still loses at least $(j/2)\ln(n/K)-O(K)$ in the log relative to $E$. For $j=o(K)$ the target moment bound there with $s=2$ bounds the weighted contribution divided by $E$ by

~~~math
          e^{o(K)}\binom nj (H/2)^{2j}(n/K)^{j/2}\le e^{o(K)}
~~~

by the binomial theorem. Take a maximizing $j$, pass to a subsequence on which $j/K$ converges, and sum over the $O(K)$ choices. Jensen proves the first bound of (2), and the second follows by encoding $j$ and using $\ln\binom nj\le j\ln(n/K)+j\ln(eK/j)$ for $j>0$.

From now on condition on $k\ge K/2$. This changes no displayed asymptotic entropy since the omitted probability is $\exp(-\omega(K))$ and $\ln n=o(K)$. Let $C$ record $J$ and all witness signs on $J$. Its entropy is $o(K)$. Since the law of the common sum before conditioning has masses $R^2/E$, the [energy rate (1)](the-additive-energy-of-the-rarest-successful-layer.md#an-integer-inequality) gives

~~~math
 \begin{aligned}
      \mathsf H(V\mid C)
         &=\ln E-2K\ln2+o(K)=K\ln(ce/H)+o(K),
      \\ \mathsf H(\text{ordered }V\mid C)
         &=\mathbb E k\,\ln(cn)+o(K).
 \end{aligned}                                                       \tag{3}
~~~

For the second line add $\mathbb E\ln(k!)$, using (2) to absorb the difference $2\mathbb E j\ln(n/K)$. We write $`\mathbb E k\,\ln(cn)`$ for $(\mathbb E k)\ln(cn)$.

On the single sites extend each witness by zero outside its owner set. Take the sum and difference for the first pair, then for the second pair. These four sign columns encode the sixteen patterns bijectively. The two products of signs in columns $(1,2)$ and $(3,4)$ are the two owner bits. Each column has both its total power sum at $\beta$ and its integer balance prescribed by $C$.

For a prescribed pair of targets $y$ write $T_y(V)$ for the number of such sign columns. For each of the four targets $y=y(C)$,

~~~math
                       \mathbb E\ln T_y(V)\le cK+o(K).               \tag{4}
~~~

In fact put $r=1/c=2/\ln2$. By the entropy inequality against masses proportional to $T_y(V)^r$ for fixed $C$, and the [uniform target moment bound (3)](the-additive-energy-of-the-rarest-successful-layer.md#a-moment-bound-uniform-in-the-target),

~~~math
 \begin{aligned}
    \mathsf H(V\mid C)+r\mathbb E\ln T_y(V)
      &\le\mathbb E\ln\sum_{|U|=k}T_y(U)^r
      \\ &\le K\ln(2/H)+K((r-2)\ln2-\ln(r/2))+o(K).
 \end{aligned}
~~~

The bound applies uniformly as $k/K\to1$. Outside any fixed neighbourhood of one the probability is $\exp(-\omega(K))$, and the crude log bound $O(K\ln n)$ suffices. Subtract (3) to get (4).

Given $J,V$, the two splits are independent uniform among $R$ choices each. Their joint entropy given $C,V$ is still $2K\ln2+o(K)$, since the extra information costs $o(K)$. They are determined by the four columns. Since $4c=2\ln2$, all four bounds (4) must be sharp and so must the conditional entropy bounds for **every** subcollection of columns. In particular, if $W_F$ keeps the positions and a set $F$ of $u$ columns,

~~~math
         \mathsf H(W_F\mid C)
             =(\mathbb E k)\ln(2^u cn)-ucK+o(K).                     \tag{5}
~~~

This uses (3) and $\ln2=2c$. For the positions with the two owner bits the entropy is $(\mathbb E k)\ln(4cn)+o(K)$. If the witnesses are independently uniform given the quadruple, their extra joint entropy is the expected sum of the four log witness counts. This is $o(K)$ by the same bounds, including the $o(K)$ cost of $C$, proving the witness assertion.

## Tightness in all triple projections

Given $C$ the full word is exchangeable. Choose a prefix of length $b$ followed by a block $B_0$ of length $q$ as in the [exchangeable block argument (5)–(6)](the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings). More explicitly, given small fixed $\kappa,\theta_0>0$, take

~~~math
       b+q\le\theta_0 K\lt K/4,\qquad b/q\le\kappa,\qquad
        h_b-h_{b+q}\le\kappa,\qquad
        h_i=\mathsf H(W_{i+1}\mid C,W_1,\ldots,W_i).
~~~

Here $q/K$ is bounded below at fixed parameters. Indeed the total deficit from $\ln(16n)$ per letter is $O(K)$ by (5), so the nonincreasing $h_i$ stay within $O(1)$ of this maximum up to $K/4$. Use sufficiently many adjacent intervals at fixed geometric scales. Write $A=(C,W_1,\ldots,W_b)$ and $P_A$ for the conditional law of the next full letter. Write $P_A^F$ for its projection. The value $S_F(B_0)$ is the vector of signed power sums for those columns on the block.

The entropy loss from the prescribed totals gives

~~~math
   \mathsf H(W_F\mid C)
       \le b\ln(16n)+\mathbb E[(k-b)\mathsf H(P_A^F)]
                    -\mathsf H(S_F(B_0)\mid A).                      \tag{6}
~~~

Indeed after the full prefix the block and the remaining word in this projection have a common function given $A$, namely the block sum.

Fix a triple of columns $F$ and take two of them as $G$. Use the [active directions and plane estimate (7)](the-real-moments-between-one-and-three-signings.md#what-each-active-direction-contributes) with a small threshold $a/n$ in $P_A^F$. Thus $s_i$ counts the active directions up to sign at site $i$ in the triple, and $a_i$ counts their distinct projections to $G$. In particular $s_i=4$ means all directions are active. We have

~~~math
 \begin{aligned}
     \mathsf H(S_G(B_0)\mid A)&\ge H\,\mathbb E\sum_i a_i-\epsilon K,
     \\ \mathsf H(S_F(B_0)\mid A)&\ge H\,\mathbb E\sum_i c_{s_i}-\epsilon K,
             \qquad c_s=s-\binom{s}{2}/6.
 \end{aligned}                                                       \tag{7}
~~~

For clarity the [probe comparison (4)–(10)](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) uses the full four-column letters and the averaged conditional entropies $h_i$. All letter values are projected before summation. A direction in the triple has a full letter of mass at least $a/(4n)$ among its lifts. The dummy-slot sum has embedding bound $4M+o(M)$ even for the full vector. An arbitrary finite list of such applications can therefore be made on the same block, with the same parameters. Take $a,\theta_0,\epsilon$ small, choose the [flagged coin theorem](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) error small compared with $\epsilon$, then $\kappa$ small relative to its constant and $a,\epsilon$, finally its jump rate parameter small relative to the lower bound on $q/K$. Its subsequence extraction suffices. All errors below can tend to zero by a diagonal choice. Equivalently, at each fixed tolerance the indicated bounds are attainable eventually, since otherwise a violating subsequence would admit a further subsequence with the construction. We take $b+q=o(K)$ this way.

Put $t=r-2\in(0,1)$ and

~~~math
       R_i=a_i^{1-t}s_i^t,\qquad D_i=(1-t)a_i+t c_{s_i},
       \qquad \bar R=n^{-1}\sum_i R_i,\quad \bar D=n^{-1}\sum_i D_i .
~~~

Combine (5)–(7) with weights $1-t,t$ for $G,F$. The [one-letter inequality (8) and site comparison (10)](the-real-moments-between-one-and-three-signings.md#the-one-letter-estimate) give

~~~math
     \ln(2^{r-1}c)-1
        \le \mathbb E\big[\ln(\bar R+16a)-\bar D\big]+o(1),
             \qquad R_i\le 2^{r-1}c D_i.                             \tag{8}
~~~

Here the error includes the vanishing block and threshold errors. To handle random $k$, subtract $\ln(2n)$ per letter before replacing $(k-b)/K$ by one on the upper bound. The remaining log term is bounded for each fixed $a$.

Equality in the site comparison is possible only at $s_i=0,4$, since $0<t<1$ and all intermediate cases in that comparison are strict. Also $\ln(2^{r-1}c d')-d'$ has unique maximum at $d'=1$. Consequently the fraction of sites of intermediate type tends to zero in mean, and the fraction of sites with $s_i=4$ tends to $1/r=c$ in mean. Indeed over the compact simplex of type frequencies any fixed separation from those conditions incurs a strict loss as $a\to0$, with the log tending to minus infinity if $\bar R\to0$.

Let $I_F$ be the sites of type four, trimmed or padded deterministically to size $\lfloor cn\rfloor$. The expected positional mass outside $I_F$ is $o(1)$. Inactive sites had mass at most $4a$ in total. The discarded or intermediate sites have expected size $o(n)$, and the expected divergence of the position law from uniform on $[0,n)$ is $O(1)$ by $h_b\ge\ln(16n)-O(1)$. Apply data processing to the discarded-site event under the joint law of $A$ and the next position versus the same $A$ with an independent uniform position.

For the triple in (7) the entropy charge is now at least $3cK-o(K)$. Hence (5) and (6) force $P_A^F$ to be uniform in expected total variation up to $o(1)$ on $I_F$ times the eight sign choices. Indeed compare to

~~~math
             Q_I=(1-\xi)\mathrm{Unif}(I)+\xi\mathrm{Unif}([0,n))
~~~

times independent fair signs. Take $\xi\downarrow0$ sufficiently slowly that the expected missed mass times $\ln(1/\xi)$ vanishes. The expected cross entropy weighted by $k-b$ is at most $(\mathbb E k-b)\ln(8cn)+o(K)$, and (5)–(7) give the matching entropy lower bound. Since $k-b\ge K/4$, Pinsker's inequality proves the assertion.

The four triples have the same position law, hence their sets agree up to expected symmetric difference $o(n)$. Use just one such $I=I(A)$. The owner bits with position are also uniform up to $o(1)$ on $I$ times their four choices. The same cross entropy proof applies using their entropy following (5), with no charge needed. All nonconstant sign products of order at most three are controlled by the triples. The product of all four signs is the product of the two owner bits. Thus Fourier inversion on the sixteen signs, summing absolute errors over the positions, gives

~~~math
      \mathbb E\left\|P_A-\mathrm{Unif}(I)
                       \otimes\mathrm{Unif}(16)\right\|_{\rm TV}=o(1).
~~~

## Almost the entire word

For every nonempty $F$ of size $u$ use $u$ independent sign directions, for example the all-positive vector and its single flips in coordinates two through $u$. At all but $o(n)$ sites of $I$ in expectation, every specified full letter there has mass at least $1/(32n)$ under $P_A$. The same probe comparison now gives

~~~math
                    \mathsf H(S_F(B_0)\mid A)\ge ucK-o(K)
~~~

by taking one such letter per direction per good site. This application at the fixed threshold $1/(32n)$ can be included in the parameter choice for (7).

Write $W'$ for the $k-b-q$ letters following the block. We obtain the conditional product estimate

~~~math
 \boxed{\displaystyle
 \mathbb E D_{\rm KL}\left(
    \mathcal L(W'\mid A)
    \,\middle\Vert\, (Q_I\otimes\mathrm{Unif}(16))^{\otimes(k-b-q)}
                                   \right)=o(K).}                    \tag{9}
~~~

In fact by the chain rule and the common block sum,

~~~math
    \mathsf H(W\mid C)
      \le (b+q)\ln(16n)+\mathsf H(W'\mid A)-4cK+o(K).
~~~

Use (5) to see that $\mathsf H(W'\mid A)\ge(\mathbb E k-b-q)\ln(16cn)-o(K)$. The matching cross entropy bound follows from the one-letter law by exchangeability given $A$. In particular $h=b$ is sufficient for the prediction assertion. The product comparison is on the entropy scale. By exchangeability we can omit any $q$ fixed slots after the prefix.

For any block $U$ of $w$ slots after the prefix, with $q\le w\le k-b-q$ and its indices specified given $A$,

~~~math
             \boxed{\mathsf H(S_F(U)\mid A)=ucK+o(K).}                \tag{10}
~~~

Indeed the sum is shared by $U$ and its complement after the prefix. The upper bound follows as in (6) by subtracting the mutual information of these two groups instead. For the lower bound take $q$ slots of $U$. Their sum has the same conditional entropy as for $B_0$ by exchangeability. Their mutual information with the rest of $U$ given $A$ is $o(K)$ by (9), since the law of $U$ is a marginal of the law there up to a permutation, and divergence against a product dominates mutual information. Reveal the rest of $U$, which only translates that sum.

## A short list of common sets

Let $Y$ be the first $\lfloor K/8\rfloor$ positions of $W'$ without their signs. We have $\mathsf I(I;Y)=o(K)$, where $\mathsf I$ denotes mutual information. Indeed revealing $C$ costs $o(K)$. Given $C$ the information shared between the first $b$ letters and the full letters of this test is at most

~~~math
       b\left(\ln(16n)-h_{b+\lfloor K/8\rfloor}\right)=O(b)
~~~

by the chain rule and exchangeability. The fraction of test slots outside $I$ tends to zero in probability.

There is a deterministic list $\mathcal D$ of $\exp(o(K))$ candidate sets, one of which contains all but $o(K)$ of the test slots in probability. To verify this, let $p_Y$ be the conditional probability of covering all but a slowly vanishing fraction of the test under the actual conditional law of $I$ given $Y$. Let $q_Y$ be the probability for an independent draw from the marginal law of $I$. Then

~~~math
            \mathbb E p_Y=1-o(1),\qquad
            \mathbb E[p_Y\ln(1/q_Y)]\le \mathsf I(I;Y)+\ln2=o(K)
~~~

by binary data processing, with zero contribution when $p_Y=0$. Thus for some $\alpha_K\to0$ with $\alpha_K K\to\infty$, $q_Y\ge e^{-\alpha_K K}$ with probability tending to one. Draw $\lceil e^{2\alpha_K K}\rceil$ candidate sets independently and then fix a successful list by averaging.

For any deterministic family of $\exp(o(K))$ tests, the empirical pattern frequencies on $W'$ agree with the product predictions in (9) up to $o(1)$ in probability uniformly. Indeed at any fixed tolerance Hoeffding's inequality and the union bound give conditional reference probability $e^{-\Omega(K)}$ for failure, so (9) and binary data processing give actual failure probability $o(1)$. This holds also for the test slots of $Y$, and for the full word by $b+q=o(K)$. Apply it to $\mathcal D$. The best candidate for $Y$ differs from $I$ by $o(n)$ in probability. Choosing $D$ to maximize $|V\cap D|$ on the list with fixed tie breaking therefore also gives $\mathbb E|I\triangle D|=o(n)$. This proves (1), the assertion about the next letter and the expected coverage, using (2) for the doubles.

In each member $A_i$, by (1) and (2), the empirical frequency of any test from the list is $|D\cap B|/(cn)+o(1)$ uniformly in probability. The same holds on $V$. Choose a sample size $s=o(K)$ tending to infinity with $\ln|\mathcal D|=o(s)$. On a uniform sample without replacement the frequencies still satisfy this estimate by the sampling inequality and a union bound. Thus maximizing the observed frequency finds a set differing from $D$ by $o(n)$ in expectation.

The dictionary also removes the conditioning in (10) for a block of size $w=w(k)$ specified given $k$, with $q\le w\le k-b-q$. For the lower bound place it after the exposed prefix by exchangeability and use (10). For the upper bound, conditional on $C$ the two projected parts share their block sum. Their combined entropy before subtracting that mutual information is at most $(\mathbb E k)\ln(2^u cn)+o(K)$. Indeed for each part we can reveal $D$ at entropy cost $o(K)$ and use the product cross entropy bound with $Q_D$ and independent signs, choosing $\xi$ to decrease slowly enough for the expected missed fraction. Subtract (5), then use $\mathsf H(C)=o(K)$. Thus the vector of $u$ partial sums has entropy $ucK+o(K)$ even without the extra information.

## Even after the entire common sum is known

Here is a stronger prediction obstruction using the two splits as conditionally independent samples. Let $z=2\mathbf1_J+\mathbf1_V$ have the energy law $R(z)^2/E$. For **one** ordered representation of $z$ choose a successful witness on each member. The mark at a single site records its owner and sign, with four possibilities.

Fix any $\epsilon>0$. There exists $\delta>0$ such that along the sequence, except for $z$ of total probability at most $e^{-\delta K}$, the following holds simultaneously for every subfamily of at least $R(z)e^{-\delta K}$ representations and every choice of their witnesses. If the representation is uniform in that subfamily, with mark law $\pi_i$ at each single site, then

~~~math
          \frac1k\sum_{i\in V}\sum_{u=1}^4
                    \left(\pi_i(u)-\frac14\right)^2\le\epsilon .       \tag{11}
~~~

We can include $k<K/2$ among the exceptions.

To prove this, suppose otherwise and let $\delta$ decrease to zero along a violating subsequence. Restrict the law of $z$ to the exceptional set of probability $e^{-o(K)}$. For each of these sums, fix offending subfamilies and witnesses, and draw two independent uniform representations from the chosen subfamily. The proof of (1) still applies. Indeed the exponential overlap moment used in (2) changes by at most a factor $e^{o(K)}$, and the exponential coefficient tail still gives $\mathbb E\ln R=K\ln2+o(K)$. The conditional entropy of the common sum changes in (3) only by adding the log probability of the restriction and changing the expectation of $\ln R$. The joint entropy of the two splits given the sum remains $2K\ln2+o(K)$ by their subfamily sizes. These are all the distributional inputs up to (5), and the later steps need only those entropy estimates, the prescribed totals and a uniform ordering.

By (1) with the whole interval as test, the expected fraction of single sites with identical marks in both representations tends to $4/16=1/4$. By conditional independence this fraction in expectation is $1/4$ plus the expected left side of (11), a contradiction.

In particular under the original law take one uniform representation given $z$ and fix a witness rule for it. An observer sees $z$, receives any advice $L$ with $\mathsf H(L\mid z)=o(K)$, and then learns a uniformly selected single site $i$. The optimal probability of predicting the mark is $1/4+o(1)$. This holds even for randomized advice. Indeed draw two independent copies of the representation given the same $z,L$. Each has conditional entropy $K\ln2+o(K)$ given that information. Forgetting $L$ leaves joint entropy at least $2K\ln2-o(K)$ given $z$, so the same argument applies. The expected mean square posterior deviation tends to zero, hence so does the expected maximum deviation. The advice may for example specify all marks on any $o(K)$ sites chosen in advance given $z$.

## What a finite obstruction would have to detect

The deleted block has a necessary minimum size. For $K\sim nH$, every choice of the block in (9)–(10) obeys

~~~math
             \liminf\frac{q\ln(n/K)}K\ge 4c=2\ln2.                 \tag{12}
~~~

Indeed (10) for all four columns on $B_0$ gives entropy $4cK+o(K)$, while the joint sum has at most $\binom nq16^q$ possibilities. Now use $q=o(K)$ and $q\ln(K/q)=o(K)$.

There is also a finite consequence using only marked sets. Fix one witness per successful set, for instance the lexicographically first. For a candidate $D$ of size $\lfloor cn\rfloor$ count the ordered lists of $m$ **distinct** sites in $D$ with one of the sixteen patterns at each site that extend to an energy quadruple, using its fixed witnesses and requiring these sites to be singles. Denote the count by $N_m(D)$. For every fixed $0<\gamma<1$ take $m=\lfloor(1-\gamma)K\rfloor$. Then along the same sequence,

~~~math
              \max_D N_m(D)=(16\lfloor cn\rfloor)^m e^{-o(K)}.       \tag{13}
~~~

To see this, by (9) choose a value of $A$ for which the divergence is $o(K)$, $k-b-q\ge (1-\gamma/2)K$, and the conditional expected fraction of letters outside $I$ is $o(1)$. Under the actual law the list is extendible and with probability tending to one contains at least $m$ hits of $I$. Thus under the product reference law the event that the **first $m$ hits of $I$** exist and form a distinct extendible list has probability at least $e^{-o(K)}$, by binary data processing. Conditional on having enough hits the reference list is independent uniform on $I$ times the sixteen patterns, proving (13).

Consequently a uniform exponential saving in (13) for even one fixed $\gamma$ at every sufficiently large eligible input with $l$ sufficiently small relative to $n$ would prove uniform growth. This would require an obstruction to completing marked partial lists. The entropy argument alone leaves room for a sublinear number of positions to carry the linear entropy in (12).
