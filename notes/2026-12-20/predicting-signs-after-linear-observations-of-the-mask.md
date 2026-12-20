# Predicting signs after linear observations of the mask

The [cube estimate](independent-signs-on-a-cube-of-neighbouring-positions.md#a-random-box-of-masks) concerns polynomial prediction of a signing when a bit at each centre chooses between two neighbouring positions. We can give the predictor **linear observations of the entire mask first**, and allow arbitrary dependence on those observations. For instance one can give all relative bits within groups of 1000 sites, leaving only one common flip unknown per group. The predictor can also see all the centres.

## The experiment

Take the sequence of long prime reductions forced by failure of uniform exponential growth in the [exact size theorem](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-single-coefficient-in-the-prime-cycle). The prime has bit length $n$, the multiplier $x$ has order at least $n$, and $k$ is the least even integer at least the base-two log of the number of binary sums of its first $n$ powers. We have $k\to\infty$, $k=o(n)$. Fix $0<\delta<1$. Draw a uniform $k$-set $K$ in $[0,n-1)$ with line gaps greater than $\lfloor(1-\delta)n/k\rfloor-1$. Write its sorted positions as $i_j$.

A mask $u\in\mathbb F_2^k$ chooses the positions $i_j+u_j$. Call a signing $`e\in\{\pm1\}^k`$ successful for $u$ if

~~~math
             \sum_j e_j=0,\qquad
             \sum_j e_j x^{i_j+u_j}=0\bmod p .
~~~

Use a binary linear map $L$ on the mask and write $C=\ker L$, $d=\dim C$. We require, for some fixed $\gamma>0$,

~~~math
                   \dim(C|_J)\ge\gamma |J|
                        \quad\text{for all }J\subseteq[1,k] .         \tag{1}
~~~

Here $C|_J$ is the projection onto $J$. Thus the unobserved bits must be spread across the mask. We can take $L$ fixed for each input, or allow it to depend on a list of features $\phi_j(i_j)$ each taking at most a fixed number of values. The feature functions and the rule taking this list to $L$ are fixed before sampling $K$.

Draw $u$ uniformly. Given $K$ and $Lu$, choose any $k$ polynomials $Q_j$ over $\mathbb F_2$ of degree at most a fixed $D$ in the mask bits. Predict the signs by $(-1)^{Q_j(u)}$. The choice of the polynomials may be an arbitrary function of the supplied data.

**Theorem.** For every fixed $\epsilon>0$, except for a proportion at most $e^{-ck}$ of the pairs $(K,Lu)$, the following holds for every choice of the polynomials. Among masks consistent with the observations, the fraction admitting **any** successful signing with at least $(1/2+\epsilon)k$ correct predictions is at most $e^{-ck}$. The positive constant $c$ is uniform in the observation rule subject to the fixed parameters above.

The result extends to predictions of the form

~~~math
             \mathop{\rm sgn}P_j(u),\qquad
             \mathop{\rm sgn}\sin(2\pi P_j(u))
~~~

for real polynomials of degree at most $D$, provided $C$ has a linear parametrization $z\mapsto Gz$ from $\mathbb F_2^d$ with each row of $G$ of weight at most a fixed $B$. Take sign at zero positive. For the binary predictions alone the rows can be arbitrarily dense.

For example partition the ranks into groups of size at most $B$. Observe the sum modulo two of each bit with the first bit of its group. Now $C$ consists of words constant on each group, so (1) holds with $\gamma=1/B$ and the parametrization uses rows of weight one. In particular all three kinds of predictions can be chosen using the detailed relative positions within every group.

For a different example divide the ranks into $B$ parts of common size $d$ and take $C$ to consist of the concatenations of $B$ invertible linear images of the same $d$-bit string. Any $J$ contains at least $|J|/B$ coordinates in one part, proving (1). This allows dense linear observations in the binary prediction theorem.

These estimates are relevant even though successes are allowed to be rare. In the experiment before conditioning on the observations the probability that the mask admits a successful signing is $e^{-o(k)}$ by the [preimage count](independent-signs-on-a-cube-of-neighbouring-positions.md#a-random-box-of-masks). Thus a prediction rule as above giving fixed advantage on even a fraction $e^{-o(k)}$ of the successful pairs $(K,u)$ along every such sequence would prove growth. The exponential exception for $(K,Lu)$ is essential in this formulation.

## Cubes in a single fibre

Fix $r\ge1$, write $`V=\{0,1\}^r`$, $m=2^r$, and choose an injective linear parametrization $G$ of $C$, with bounded row weight when required. Fix the choice as a function of the features. Independently of a uniform mask $U$ take $d$ independent rows $Z_\ell\in\mathbb F_2^r$ of law $\mu$. Set

~~~math
                  D'=GZ,\qquad u^\nu=U+D'\nu
                          \quad(\nu\in V).
~~~

All vertices have the same observations. Use one of two laws.

* In the binary case take $\mu$ uniform on $\mathbb F_2^r$.
* For the real predictors take zero with probability $1/2$ and each coordinate vector with probability $1/(2r)$.

For each fixed $K,LU$ and mask family $F$ of relative size $\alpha$ in this fibre,

~~~math
               \Pr(u^\nu\in F\text{ for every }\nu\mid K,LU)
                                            \ge\alpha^{2^r}.         \tag{2}
~~~

In the first case the $r$ directions are independent uniform elements of $C$. Induct on $r$, adjoining the last direction by comparing two independent uniform origins in the same fibre with the earlier directions held fixed. The probability is the mean square of the conditional probability for the smaller cube, giving the bound by Jensen. In the second case randomly assign each of the $d$ latent coordinates a direction uniformly in $[1,r]$, then activate it with probability $1/2$. Conditional on this partition, the origin in the fibre is a fixed representative plus $G$ applied to independent fair bits. Each part has two independent choices of these bits at its ends, since XOR with independent fair bits gives the second choice. Duplicate one part at a time and use Jensen just as in the [box inequality](independent-signs-on-a-cube-of-neighbouring-positions.md#a-random-box-of-masks).

The label at a rank $j$ is $(U_j,D'_j)$ with $D'_j$ the row there. Each mask bit on this cube is affine over $\mathbb F_2$ in $\nu$. In the second case it is also a real multilinear polynomial of degree at most $B$, since it is a parity of at most $B$ variables and a constant. Thus in the binary case the polynomial predictors restrict to polynomials of degree at most $D$ over the same field. In the second case even the real polynomials before the sign or sine operation have degree at most $BD$ on the cube. In either case all predictions at one rank belong to a family of $\exp(o(m))$ truth tables as $r\to\infty$, by the [count of polynomial tables](independent-signs-on-a-cube-of-neighbouring-positions.md#why-the-tables-obstruct-prediction). Crucially the coefficients chosen using $K,LU$ stay fixed throughout the cube.

We will prove for every fixed $r,\eta>0$ the estimate

~~~math
   \Pr\left(\begin{array}{c}
          \text{there are successful signings at all vertices with}
           \\ \displaystyle
          \max_{a\in\{\pm1\}^V}
               \left|k^{-1}\#\{j:(e_j^\nu)_{\nu\in V}=a\}
                                   -2^{-m}\right|\ge\eta
                    \end{array}\right)\le e^{-c_{r,\eta}k}.           \tag{3}
~~~

To deduce the theorem, a uniform table has mean best agreement with the permitted truth tables less than $1/2+\epsilon/2$ for large fixed $r$ by the independent fair bit tail bound and a union bound. Choose $2^m\eta<\epsilon/2$. A box of masks each giving advantage at least $\epsilon$ then implies the exceptional event in (3), by averaging over the vertices. Let $\alpha$ be the maximum fraction of masks giving the advantage, for each $K,LU$. The maximum exists by finiteness of all truth tables. Apply (2) to a family attaining it. We get $\mathbb E\alpha^m\le e^{-c_{r,\eta}k}$, and Markov proves the theorem.

## Entropy with correlated labels

We verify (3) by extending the [entropy argument for independent labels](independent-signs-on-a-cube-of-neighbouring-positions.md#the-entropy-budget-for-the-box). Suppose the exceptional event has probability $e^{-o(k)}$ on a subsequence. Condition on it, choose a violating collection of signings deterministically, and independently order the centres by a uniform permutation. Write $W$ for this exchangeable word of centres, labels and sign tables, and $\mathcal I$ for its ordered centres. The sorted centres recover $G$, and the $k$ labels recover $U,Z$ since $G$ is injective.

The lifts at the [long prime reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes) preserve the equalities at a unit $\beta$ with $H=\ln M(\beta)\to0$ and $NH/k\to\ln2$, where $N=n-1$. Each full letter at position $i=i_j$ has the vector value

~~~math
                  \beta^i(e_j^\nu\beta^{u_j^\nu})_{\nu\in V}.
~~~

The total in every coordinate is zero. Let $L_t$ count allowed line sets of $t$ centres at the same gap threshold, and put

~~~math
                 A=k\ln2+\mathbb E d\cdot\mathsf H(\mu).
~~~

Expectations here use the conditioned law, allowing $d$ to depend on the features. We have

~~~math
 \begin{aligned}
     \mathsf H(\mathcal I)&=\ln(k!L_k)-o(k),
        \\ \mathsf H(W)&=\ln(k!L_k)+A-o(k)
                              \ge k\ln N-O_{\delta,r}(k).
 \end{aligned} \tag{4}
~~~

In fact the joint divergence of $(\mathcal I,U,Z)$ from the original experiment is $o(k)$. Given $\mathcal I$, the sum of the marginal divergences of the $Z_\ell$ from $\mu$ is at most the joint conditional divergence, on average $o(k)$. By Pinsker and Cauchy–Schwarz, the expected negative log probability of $Z$ under its original product law differs from $\mathbb E d\cdot\mathsf H(\mu)$ by $o(k)$, since $\ln\mu$ is bounded on its fixed support. This proves (4) by the entropy identity.

Use the same short full prefix $P$, short block and suffix of length $j'=k-o(k)$ as in the cube estimate. Mark each full letter with next-letter probability at least $\alpha_0/N$ given $P$. We use the diagonal convention of that estimate, taking $\alpha_0$ slowly to zero, with the block parameters at each fixed tolerance chosen for all the finitely many projections together. Two consequences of the block argument apply unchanged.

* The expected number of suffix centres in any set of sites determined by $P$ is $k/N$ times the expected size of the set, up to $o(k)$. The [position estimate](one-step-position-changes-force-new-signs-on-half-the-common-sites.md#when-the-second-charge-is-unavoidable) uses the first line of (4) and bounded symbol cost.
* For $J\subseteq V$ let $R_J$ be the conditional entropy given $P$ of the block sum projected to $J$. If at sites in $U_l(P)$ bounded integer combinations of the projected marked vectors, after stripping off $\beta^i$, give triangular vectors with fixed nonzero pivot at coordinate $l$, then
  $R_J\ge H\sum_l\mathbb E|U_l|-o(k)$.
  This is the [triangular probe comparison](one-step-position-changes-force-new-signs-on-half-the-common-sites.md#a-second-coordinate-from-the-allowed-moves). The full word is exchangeable with bounded symbols at each site, has the entropy lower bound in (4), and its total is zero. In particular the block sum has entropy $O_{\delta,r}(k)$ given the prefix by the full entropy deficit and the common information of block and suffix. The comparison does not require independence of the labels.

The important change to the entropy upper bound is that the **suffix labels together cost at most $A+o(k)$ given the suffix centres**. Give the missing sorted ranks and their feature values. This costs at most $\ln\binom{k}{j'}+O(k-j')=o(k)$ and reconstructs $G$ from the suffix centres. Giving $U,Z$ now suffices, at cross entropy $A+o(k)$ against their original conditional product law as above. No missing centre itself is supplied.

Let $t=|J|$ and let $D_J$ denote $j't\ln2$ minus the entropy of the sign tables on $J$ in the suffix given $P$ and the suffix positions and labels. Then

~~~math
                    0\le D_J\le tk\ln2-R_J+o(k).                    \tag{5}
~~~

To see this, retain the full prefix and block and project only the suffix signs to $J$. The resulting word retains all centres and labels and has the entropy in (4). Charge the prefix and block at most $(k-j')(\ln N+O_r(1))$, the suffix positions at most $\ln(j'!L_{j'})$, and the labels as just shown. Subtract at least $R_J$ since the block and the projected suffix each determine the projected block sum given $P$. The [spacing count ratio](choosing-one-of-two-neighbours-at-almost-every-position-of-a-spaced-sample.md#an-entropy-bound-for-a-uniform-family-of-positions) absorbs the remaining position cost into $o(k)$. This proves (5).

## Availability of pairs of displacements

We need only the following consequence of (1). Given $P$, at all but an expected $o(N)$ sites, every pair of distinct vertices has each of the four possible displacement pairs represented by at least one marked letter. We prove a version that will also supply the information for higher projections.

Fix vertices $\nu\ne\nu'$ and a specified pair of bits. Among any set of at least $\lambda k$ sorted ranks, with fixed $\lambda>0$, the original conditional label law given $\mathcal I$ has exponentially small probability of seeing that pair on fewer than $c_\lambda k$ of these ranks. The constant is uniform over sets of ranks and allowed $G$. To prove this, in the binary case take at least $\gamma\lambda k$ independent rows by (1). The corresponding labels are independent and uniform, so the pairs are independent and uniform.

In the real case take as many independent rows. A nonsingular minor gives each such row a distinct matched column with entry one, by the determinant expansion. Select columns independently with probability $1/2$. Each row has probability at least $2^{-B}$ that its matched column alone among its nonzero columns is selected. Fix a selection retaining at least $2^{-B}\gamma\lambda k$ such rows. Given all unselected latent rows of $Z$, on each retained rank the parity of the difference between the two displacements is a fixed bit plus the inner product of its matched latent row with $\nu+\nu'$. Either parity has probability at least $1/(2r)$. The independent $U$ bits thus give probability at least $1/(4r)$ for the specified pair, independently over retained ranks. The independent bounded summand tail bound finishes the proof in both cases.

We apply this uniform statement to sets of suffix ranks fixed given $\mathcal I,P$. The mean divergence of the law of $(U,Z)$ given $\mathcal I,P$ from its original law given $\mathcal I$ is $o(k)$. Indeed the cost of conditioning on the bad event was $o(k)$, and revealing $P$ given $\mathcal I$ costs $O_r(k-j')$. For each choice of $\mathcal I,P$, compare with the **original law given $\mathcal I$ alone**, holding the chosen rank set fixed. By the two-event divergence inequality an event of reference probability at most $e^{-ck}$ has actual probability at most $(D+\ln2)/(ck)$ for divergence $D$. Consequently any selected set of size at least $\lambda k$ contains at least $c_\lambda k$ occurrences of the pair except with probability $o(1)$ under our conditioned experiment.

The same argument with a single vertex gives a positive fraction of zeros or ones, as needed. By exchangeability an expected $o(k)$ suffix letters are unmarked, from the threshold and the fixed number of symbols. Select the suffix ranks whose sites lack a marked occurrence of the specified pair. On these ranks each actual occurrence would be unmarked, so the expected number of selected ranks is $o(k)$, taking $\lambda$ arbitrarily small. The position estimate after (4) then gives the required $o(N)$ bound on sites.

For higher projections we need a strengthened form. Call a label at a site complete for $J$ if every sign pattern on $J$ occurs in some marked full letter with that label there. If $D_J=o(k)$, all but an expected $o(k)$ of the actual suffix labels are complete for $J$ at their sites. Indeed, given $P$ and the suffix positions and labels, the divergence of the suffix signs on $J$ from the uniform product law is $D_J$ on average. By subadditivity and Pinsker the mean count of missing patterns actually sampled differs from its uniform prediction by $o(k)$. An incomplete label has a missing proportion at least $2^{-t}$ and sampling any missing pattern requires an unmarked letter.

Thus for any fixed list of projections with $D_J=o(k)$, we can require the marked representatives of each pair of displacements to have labels complete for **all** projections in the list. The same proof selects the suffix ranks at sites where such a representative is unavailable. Every actual occurrence of the pair there is unmarked or has an incomplete label, jointly costing an expected $o(k)$. We obtain the same conclusion on all but an expected $o(N)$ sites.

## Charging each sign coordinate

We now prove $D_J=o(k)$ for every projection. For one coordinate, use displacement zero to get a first pivot of one after orienting the sign. Thus $R_J\ge NH-o(k)$, and (5) gives the claim since $NH/k\to\ln2$.

For two coordinates call a site good if the four displacement pairs are represented. Call a good site free if some one label gives both relative signs on marked letters. Write $F_0,B_0$ for the numbers of free and other good sites, with $\mathbb E(F_0+B_0)=N-o(N)$. On the $B_0$ sites a marked letter's label and first sign determine its second sign. Flag unmarked letters at cost $o(k)$ by concavity of binary entropy and their small expected count. The position estimate gives

~~~math
                      D_J\ge(k/N)\mathbb E B_0\ln2-o(k).
~~~

The first pivot one is available on all good sites using pair $00$. On the free sites with both relative signs at displacement $a,b$, we can form $(2\beta^a,0)$ by signed addition of two marked vectors. Use this to eliminate the first coordinate from twice a marked vector at each of $a0,a1$, obtaining $(0,2)$ and $(0,2\beta)$ up to sign. Both second pivots $2(1+\beta)$ and $2(1-\beta)$ are available. On the remaining good sites twice the difference of vectors for $00,01$ oriented with positive first sign gives one of those pivots up to sign. Pick the pivot available on at least half of these sites and on all free sites. The two alternatives are nonzero. The triangular comparison gives

~~~math
             R_J\ge H\mathbb E(2F_0+3B_0/2)-o(k).
~~~

By (5) this gives $D_J\le(k/(2N))\mathbb E B_0\ln2+o(k)$. Therefore $\mathbb E B_0=o(N)$ and $D_J=o(k)$.

For $t\ge3$ apply the strengthened availability statement to all projections deleting one coordinate of $J$, using the induction hypothesis. On all but an expected $o(N)$ sites, for each $\nu\in J$ take a label of displacement zero at $\nu$ complete for all these projections. The sign patterns on $J$ represented at that label span $\mathbb Q^t$. Indeed if they did not, the last sign would be a linear form in the preceding $t-1$ signs on the entire cube. Its square is identically one there, so averaging against each product of two distinct coordinates shows that all pairwise products of coefficients vanish. The last sign would equal one other sign up to a fixed sign, contradicting the full projection deleting a third coordinate.

By clearing denominators in the finitely many possible sign bases we obtain a common integer multiple of the coordinate vector at $\nu$ by bounded integer combinations. This works on the actual marked vectors because all share the same diagonal displacement factors at that label and the factor at $\nu$ is one. The labels used for different coordinates need not coincide. We obtain $R_J\ge tNH-o(k)$ and hence $D_J=o(k)$.

Finally $D_V=o(k)$ is impossible under the conditioned violation of (3). Removing $o(k)$ positions leaves a deviation at least $\eta/2$ on the suffix, whereas independent uniform tables have such a deviation with probability at most $e^{-\Omega_{r,\eta}(k)}$ by the independent bit tail bound for each table indicator. This contradicts the divergence bound, proving (3) and the theorem.

The observation condition (1) allows the unknown dimension to be an arbitrarily small fixed proportion of $k$. It gives no uniform exponent when that proportion tends to zero, and it excludes observation schemes that disclose all the individual bits on a positive proportion of sites.
