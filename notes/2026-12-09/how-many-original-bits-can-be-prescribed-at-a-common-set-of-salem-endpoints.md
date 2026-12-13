# How many original bits can be prescribed at a common set of Salem endpoints?

A mask $`I`$ is *shattered at* $`a`$ if every binary assignment on $`I`$ extends to a full binary word with endpoint $`a`$. Write $`U(I)`$ for the set of all such endpoints, $`n`$ for the total number of sites and $`r=|I|`$. For any list in an abelian group admitting an additive map to $`\mathbb C`$ that sends each site value to a point of modulus one, every mask with $`U(I)\ne\varnothing`$ satisfies $`2r\le n`$ and
```math
 \ln |U(I)|\le\inf_{\lambda>0}
 \left(\frac{\lambda(n-2r)}{\pi}+(n-r)L(\lambda)\right),
 \qquad L(\lambda)=\frac2\pi\int_0^{\pi/2}
                    \ln(1+e^{-\lambda\cos t})\,dt.                       \tag{1}
```
In particular, if $`0<n-2r=o(n)`$, then
```math
 \ln|U(I)|\le (2/\sqrt6+o(1))\sqrt{(n-r)(n-2r)}.                      \tag{2}
```
The error here is uniform in the list. The archived half-site bound applies even to centers admitting a translate of the whole signed box on $`I`$. Equation (1) counts centers admitting all prescribed assignments in their own fibers. [A signed box at a typical endpoint](a-full-signed-box-around-a-typical-ordinary-prime-endpoint.md)

Fix a Salem number $`\beta`$ and an integer $`k\ge2`$ with $`\beta^k<\sqrt2`$. At each width there is a single deterministic mask, periodic with period $`2k`$ away from the ends and a bounded number of sites, such that
```math
 \frac{|I_n|}{n}\longrightarrow\frac{1-1/k}{2},\qquad
                   \Pr\{Y_n\in U(I_n)\}\longrightarrow1.               \tag{3}
```
Here $`Y_n`$ is the endpoint of an ordinary tape of independent fair bits. The same mask and probability work at every sufficiently large reducing prime at its original width $`n=\lfloor\log_2p\rfloor`$, for every reducing root.

Thus, writing $`H=\ln\beta`$, a single mask can approach one half within $`H/\ln2+O(H^2)`$ at almost every fair endpoint as $`H`$ tends to zero, with the width limit first at each fixed source. In the other direction, even subexponentially many masks per width require deficit at least $`(3/2-o(1))H^2`$ to reach nonvanishing fair mass. These are estimates on individual sources, including along a hypothetical sequence with $`H\to0`$. The elementary shattering estimate for individual fair endpoints gives deficit $`O(\sqrt H)`$ and allows a different mask at each endpoint.

## Two extreme assignments and the common endpoint count

Project the complex reading to a line at angle $`\theta`$. Write $`w_i=|\mathop{\mathrm{Re}}(e^{i\theta}z_i)|`$ for the projected width of site $`i`$, with $`z_i`$ its complex value. Put $`J=I^c`$, $`W_I=\sum_{i\in I}w_i`$ and $`W_J=\sum_{j\in J}w_j`$. Choose assignments on $`I`$ with maximum and minimum projection. At each $`a\in U(I)`$ both assignments can be completed. For the maximum assignment let $`C_+(a)`$ be the cost of a chosen completion on $`J`$ measured upward from the minimum projection on $`J`$. For the minimum assignment measure $`C_-(a)`$ downward from the maximum projection on $`J`$. Their sum is $`W_J-W_I`$, independently of $`a`$. In particular $`W_J\ge W_I`$ in every projection and integration gives $`2r\le n`$.

For a given sign the chosen complement words distinguish the endpoints in the original group, even if the complex reading identifies some of them. Each cost sums $`w_j`$ over the sites where the completion differs from its reference extreme word on $`J`$. Cauchy–Schwarz gives
```math
 |U(I)|e^{-\lambda(W_J-W_I)/2}
 =\sum_{a\in U(I)}\sqrt{e^{-\lambda C_+(a)}e^{-\lambda C_-(a)}}
 \le\prod_{j\in J}(1+e^{-\lambda w_j}).
```
Average the logarithm over $`\theta`$, using the mean $`2/\pi`$ for $`|\cos\theta|`$, to get (1). Taking $`\lambda\to\infty`$ gives $`|U(I)|\le1`$ if $`2r=n`$. At a nontorsion Salem source the distinct directions in a neutral embedding actually force $`2r<n`$ for a nonempty $`U(I)`$, by the linked half-site bound.

There is also a count for the weaker condition that a translate of the signed box merely be contained in the ordinary support. Let $`V(I)`$ consist of all such centers. Choose a signed assignment on $`I`$ with maximum projection, of value $`v`$ in the original group. Its projection is $`W_I`$. Every $`a\in V(I)`$ has ordinary full-word representations at both $`a+v`$ and $`a-v`$. Their projection deficits measured from the maximum and minimum of the full list sum to $`W_I+W_J-2W_I`$. Each of the two chosen full words again determines $`a`$. The same Cauchy–Schwarz argument gives
```math
 \ln |V(I)|\le\inf_{\lambda>0}
              \left(\frac{\lambda(n-2r)}{\pi}+nL(\lambda)\right)
                    \qquad (V(I)\ne\varnothing).                         \tag{5}
```
Thus $`\ln|V(I)|\le(2/\sqrt6+o(1))\sqrt{n(n-2r)}`$ near half. At a sufficiently large Salem reduction all inclusions of this type lift too. Fix an ordinary lift of the center, which belongs to the support by the zero perturbation. Each translated signed perturbation has an ordinary representative at the prime. Their difference from the chosen native expression has coefficients of absolute value at most two and hence norm $`O_\beta(\beta^n n^{2s})<p`$, by the same box bound as for ordinary words.

As $`\lambda\to\infty`$, $`\lambda L(\lambda)\to\pi/6`$. Indeed replacing $`t`$ by $`\pi/2-v/\lambda`$ gives an integrand dominated by $`\exp(-2v/\pi)`$ and tending to $`\ln(1+e^{-v})`$. The latter has integral $`\pi^2/12`$ by the alternating reciprocal-square sum. Use $`\lambda=\pi\sqrt{(n-r)/(6(n-2r))}`$ to obtain (2).

There is also a bound at every width with no error term. Since $`\sin x\ge 2x/\pi`$ on $`[0,\pi/2]`$,
```math
 L(\lambda)\le\lambda^{-1}\int_0^\infty\ln(1+e^{-v})\,dv
              =\frac{\pi^2}{12\lambda},\qquad
 \ln |U(I)|\le\sqrt{\frac{\pi}{3}(n-r)(n-2r)}.
```
For example, whenever $`\beta`$ has $`\beta^5\ge2`$, a family of $`e^{o(n)}`$ masks all of density at least $`0.483`$ has exponentially small fair coverage at this Salem source. The stride-five bits bound each atom by $`2^{-\lceil n/5\rceil}`$, and $`(\pi/3)(0.517)(0.034)<(\ln2/5)^2`$. This includes the classical Lehmer number, where $`k=2`$ in (3) gives common shattering on a fixed quarter of the original bits in the large-width limit.

For the Salem word put $`g=\lceil(\ln2)/H\rceil`$. The sites at stride $`g`$ are dissociated by the expanding real embedding, since the ratio between their consecutive weights is at least two. Conditioning on all other bits shows that the fair mass of any single endpoint is at most $`2^{-\lceil n/g\rceil}`$. A collection of $`e^{o(n)}`$ masks covering positive fair mass along a sequence of widths therefore has a member with $`\ln |U(I)|/n\ge(\ln2)/g-o(1)`$. If every mask has size at least $`(1/2-\delta)n`$, (1) bounds the left hand side by
```math
                  (1+o_{\delta\to0}(1))
                      \sqrt{2\delta(1+2\delta)/3}.
```
Indeed insert in (1) the parameter used in (2) for $`r=(1/2-\delta)n`$, which bounds the expression for all larger $`r`$ as well. As $`H\to0`$ the stride rate is $`H(1-O(H))`$. This proves the stated lower bound on $`\delta`$. The family size $`e^{o(n)}`$ and the positive-mass hypothesis are taken separately at each source.

## An estimate at every prime with arbitrary circle readings

Take any list in any abelian group, including the original powers of an arbitrary nonzero prime-field multiplier. Attach arbitrary unit complex labels $`z_j`$ to its sites. Their reading of a binary word $`b`$ is $`\sum_j b_j z_j`$. For each group endpoint $`a`$, let $`w(a)`$ be the angular mean of the projected width of the complex readings attained in its fiber. If $`\nu`$ is any probability law supported on $`U(I)`$, its Shannon entropy in nats satisfies
```math
 H(\nu)\le\inf_{\lambda>0}\left\{
       \lambda\left(\frac{n-2r}{\pi}+
                    \frac{\mathbb E_\nu w(a)}2\right)+(n-r)L(\lambda)
                            \right\}.                                   \tag{6}
```
In the two extreme completions the complex readings of the resulting full words can now differ. Their projections differ by at most the width of the fiber at that angle. Thus the sum of the costs is bounded above by $`W_J-W_I`$ plus this width. For either completion its complement word determines the group endpoint. The entropy of this word under $`\nu`$ is therefore $`H(\nu)`$. The Gibbs entropy inequality for the reference distribution proportional to $`\exp(-\lambda C)`$ on complement words bounds this by $`\lambda\mathbb E_\nu C+\sum_{j\in J}\ln(1+e^{-\lambda w_j})`$. Average the two inequalities and then integrate over the angle to get (6). In particular (1) only needs a circle reading that agrees on equal binary words at the given width.

Put $`D'=n-2r+\pi\mathbb E_\nu w(a)/2`$. Equation (6) implies $`D'\ge0`$, and if $`0<D'=o(n-r)`$ it gives
```math
               H(\nu)\le(2/\sqrt6+o(1))\sqrt{(n-r)D'}.
```
Taking $`z_j=\zeta^j`$ at a single original prime therefore forces mean-width ambiguity in the actual modular fibers at **every** $`|\zeta|=1`$ for which the observed entropy and mask density would violate (1). Each projected width is realized by an actual pair of words equal at the original prime. For example, for $`2r=n`$, $`H(\nu)=o(n)`$, the bound implies $`\mathbb E_\nu w(a)\ge(6/\pi-o(1))H(\nu)^2/n`$. This follows from the display when $`D'=o(n)`$; on subsequences where $`D'/n`$ stays bounded below the assertion follows directly.

There is a stronger one-direction estimate for ordinary Hamming weight. Let $`\Delta(a)`$ be the maximum minus the minimum weight in the fiber and put $`t=(n-2r+\mathbb E_\nu\Delta(a))/(2(n-r))`$ for $`r<n`$. All scalar widths are now one. The same entropy argument gives $`t\ge0`$ and
```math
                   H(\nu)\le(n-r)h(\min(t,1/2)),                       \tag{7}
```
where $`h`$ is binary entropy in nats. Indeed minimize $`\lambda(n-r)t+(n-r)\ln(1+e^{-\lambda})`$ over $`\lambda>0`$. Thus near-half common masks require a spread of Hamming weights in actual endpoint fibers even without an algebraic reading. The assumption that a *common* mask is shattered is important in each of these conclusions.

## A periodic set of prescribed sites

Use the centered interval $`[-\lfloor n/2\rfloor,\lceil n/2\rceil-1]`$ of sites, which multiplies every ordinary endpoint by one common unit. Put $`m=\min(\lfloor n/2\rfloor,\lceil n/2\rceil-1)`$. The two real embeddings are $`\beta,\beta^{-1}`$. The other embeddings have $`s`$ pairs with phases $`\zeta_1,\ldots,\zeta_s`$, choosing one per pair. Put $`O=\mathbb Z[\beta]`$, $`\gamma=\beta^k`$, $`O_0=\mathbb Z[\gamma]`$. This last order has finite index in $`O`$. Indeed distinct conjugates of $`\beta`$ have distinct $`k`$-th powers, since an automorphism sending one of a coincident pair to $`\beta`$ would send the other to a second conjugate of absolute value $`\beta`$. Thus $`\gamma`$ is Salem. The native interior theorem for $`\gamma<\sqrt2`$ gives constants $`C_0,b,c>0`$ such that the stride sites $`ki`$, $`-M\le i\le M`$, realize every point of $`O_0`$ satisfying
```math
 |x_+-C_0\gamma^M|,\ |x_--C_0\gamma^M|\le b\gamma^M,
                     \qquad\|x_{\rm neu}\|\le cM                        \tag{4}
```
for all sufficiently large $`M`$. A fixed finite set $`E`$ of positive non-stride sites has binary sums meeting every additive coset of $`O_0`$ in $`O`$. Indeed the images of the first power basis generate this quotient additively, and multiplication by $`\gamma`$ permutes its elements. Arbitrarily many distinct non-stride copies of each nonzero generating residue are available by shifting through multiples of $`k`$. [Full order box and residue representatives, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md#reserving-one-stride-and-a-finite-set-of-residue-corrections)

Choose one of the two classes modulo $`2k`$ above each nonzero residue class modulo $`k`$. Take their union, delete $`E`$, and trim the outermost $`\lfloor\sqrt n\rfloor`$ sites at each end to form $`I_n`$. Let $`J_n`$ consist of the other non-stride classes with the same deletions and trimming. Each set has asymptotic density $`q=(1-1/k)/2`$. Projecting to the neutral coordinates, the continuous binary zonotopes on $`I_n,J_n`$, divided by $`n`$, converge to the same centrally symmetric body $`qZ`$. Each class equidistributes on the phase torus, and deleting $`o(n)`$ sites changes every normalized support function by $`o(1)`$, uniformly in unit directions. The body $`Z`$ has support function $`\tfrac12\mathbb E|\mathop{\mathrm{Re}}\sum_j\overline w_j V_j|`$ for independent uniform phases $`V_j`$. [Phase equidistribution and support functions](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md#the-two-real-coordinates-and-the-neutral-coordinates)

Uniformly for **every** prescribed word on $`I_n`$, there is a word on $`J_n`$ for which their joint neutral sum is $`o(n)`$. The negative of any normalized point in the first hull is within $`o(1)`$ of the second hull by symmetry and Hausdorff convergence. To round the resulting fractional word, take an extreme point of the fiber over its neutral coordinates. At most $`2s`$ digits are fractional by linear dependence, so rounding costs at most $`2s\sqrt{s}`$ before division by $`n`$. Both words together contribute $`o(1)`$ to either real coordinate when normalized by its outermost power, due to the trimming.

## Completing at typical endpoints

Put $`B=\beta/(\beta-1)`$, the limiting maximum of either normalized real coordinate. Fix $`0<\eta<B/2`$. For all sufficiently large $`n`$ depending on $`\beta,k,\eta`$ we prove completion for every order point whose normalized real coordinates lie in $`[\eta,B-\eta]`$ and whose unnormalized neutral norm is at most $`cn/(8k)`$. The two real scales are $`\beta^{\lceil n/2\rceil-1}`$ and $`\beta^{\lfloor n/2\rfloor}`$.

Fix $`D`$ large enough that $`C_0\beta^{-D}`$ and $`B\beta^{-D}`$ are below $`\eta/4`$. In (4) take $`M=\lfloor(m-D)/k\rfloor`$. After scaling, the two centers are at most $`C_0\beta^{-D}`$, with radii at least $`b_* = b\beta^{-D-k-1}>0`$. At each end the free positions before the first reserved stride site include all of the first $`D`$ positions. Continue inward with the infinite pattern omitting each $`k`$-th position from the first reservation onwards. Its successive gaps are at most two. Every coefficient $`a`$ has a following tail of sum at least $`a/(\beta^2-1)>a`$. Thus the infinite subsums fill the interval from zero to their total, by successively retaining the remainder in the appropriate tail interval. This total is at least $`B(1-\beta^{-D})`$ and contains the given real target minus the reserved center. Use only the leading $`T`$ positions of such a representation, with fixed $`T>D+k+1`$ such that $`B\beta^{-T}<b_*/8`$. For large $`n`$ these end choices are outside the trimmed masks and $`E`$, and avoid the reserved stride block. The two ends contribute $`o(1)`$ to the opposite normalized real coordinates. The $`I_n,J_n`$ choices and any eventual bits on $`E`$ contribute $`o(1)`$ to both real coordinates. Hence the residual obeys the two real bounds of (4).

The end digits contribute at most $`2T\sqrt{s}`$ in neutral norm. Pick a binary correction on $`E`$ putting the residual in $`O_0`$. This costs a bounded amount in neutral norm. The residual then has neutral norm at most $`cn/(8k)+o(n)\le cM`$ eventually. Equation (4) supplies the final ordinary digits on disjoint sites. This proves common shattering at every order point in the specified box.

Under fair bits the mean of the unnormalized neutral vector is bounded by geometric summation. Its expected squared deviation from the mean is $`ns/4`$. The neutral bound thus fails with probability $`O_{\beta,k}(1/n)`$. For the real bounds choose any fixed positive integer $`t`$. If both bit values occur among the $`t`$ extreme positions at each end, the two normalized real coordinates are in $`[\eta_t,B-\eta_t]`$ with $`\eta_t=\beta^{-t}`$ for all sufficiently large $`n`$. The omitted infinite tail only moves the maximum of the finite interval inward. This event has probability at least $`1-4\cdot 2^{-t}`$. Apply the fixed-$`\eta_t`$ proof and then take $`t\to\infty`$, proving (3).

The same mask is shattered at a positive fraction of the distinct endpoints under uniform counting measure, for each fixed source. For any fixed sufficiently small $`\eta`$ the completed box has volume $`\gg_{\beta,k}\beta^n n^{2s}`$ in the embedding space. Fundamental cells of the order have fixed bounded diameter and every radius tends to infinity, so the box contains $`\gg_{\beta,k}\beta^n n^{2s}`$ order points. The full support contains at most $`O_\beta(\beta^n n^{2s})`$ points by the surrounding embedding box. Choosing $`k=\lceil(\ln2)/(2H)\rceil-1`$ gives the claimed near-one mask density when this integer is at least two.

## A positive-density mask for every fixed Salem number below the square root of two

For every fixed Salem number $`1<\beta<\sqrt2`$, some deterministic masks of density bounded below by a positive constant depending on $`\beta`$ are shattered at $`1-o(1)`$ of the fair endpoint mass. They are also shattered at a positive fraction of the distinct endpoints. This includes genuine Salem sequences tending to the plastic number, even where no $`k\ge2`$ satisfies the hypothesis of (3). The following positive lower density can depend on the member of that sequence. [Salem's construction from Pisot numbers](https://webhomes.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf#page=6)

Use (4) directly at $`\gamma=\beta`$ and write $`C_0,b,c`$ for its constants. Put $`\ell=\lfloor(1-\epsilon)m\rfloor`$, reserving the entire centered interval $`[-\ell,\ell]`$. Choose $`0<\epsilon<1/4`$ with $`2\epsilon\sqrt s<c(1-\epsilon)/4`$. On each outer wing prescribe every other site, except for the $`\lfloor\sqrt n\rfloor`$ outermost sites and a fixed $`Q`$ innermost sites, all of which are free. These masks have limiting density $`\epsilon/2`$.

We show that each wing can approximate the target in its own expanding direction to within $`b\beta^\ell/4`$ of the prescribed central residual $`C_0\beta^\ell`$. Consider the positive wing, and let $`m_+`$ be its largest index. Its $`Q`$ inner positions, at $`\ell+1,\ldots,\ell+Q`$, have total weight $`A_Q\beta^\ell`$, where $`A_Q=\sum_{j=1}^Q\beta^j`$. Among the remaining free higher sites consecutive powers grow by at most $`\beta^2<2`$, and the smallest is at most $`\beta^{\ell+Q+2}`$. Hence the maximum gap of the finite binary sums of these higher free weights is at most $`\beta^{\ell+Q+2}`$. In fact for increasing positive weights $`a_j`$ with $`a_{j+1}\le2a_j`$, the quantity $`a_j-\sum_{i<j}a_i`$ is nonincreasing. On adjoining $`a_j`$, the maximum gap between sums is at most the maximum of its previous bound and this new quantity, by taking a union with the translated set. Induction bounds all gaps by $`a_1`$.

Subtract the real value of the prescribed wing bits, the intended core value $`C_0\beta^\ell`$, and the midpoint $`A_Q\beta^\ell/2`$ from the target. For normalized target in $`[\eta,B-\eta]`$ with $`\eta>0`$ fixed, the result lies between zero and the total of the higher free sites for all sufficiently large $`n`$. Indeed the prescribed bits are trimmed at the outer end and contribute $`o(\beta^{m_+})`$, whereas the outer $`\lfloor\sqrt n\rfloor`$ unprescribed digits alone have total $`(B-o(1))\beta^{m_+}`$. Choose the nearest higher free sum. The amount left for the lower $`Q`$ digits, after dividing by $`\beta^\ell`$, lies in
```math
 \left[A_Q/2-\beta^{Q+2}/2,\ A_Q/2+\beta^{Q+2}/2\right].
```
Because $`A_Q/\beta^Q\to B>\beta^2`$, this interval stays inside $`[\alpha\beta^Q,A_Q-\alpha\beta^Q]`$ for some $`\alpha>0`$ and all large $`Q`$. For every prescribed fixed accuracy, the bits $`\beta,\ldots,\beta^Q`$ approximate every point of that inner interval to that accuracy once $`Q`$ is sufficiently large. This is the finite real-mesh consequence of Feng's gap theorem at $`\beta<\sqrt2`$ and $`\beta^2`$ Salem, including the finite-width trimming of the unrestricted sum near the upper endpoint. Choose $`Q`$ to obtain accuracy $`b/4`$, independent of $`n`$. This proves the claimed approximation. The negative wing in its own expanding direction has exactly the same proof. [Feng, Theorem 1.4](https://arxiv.org/pdf/1109.1407) · [Finite real mesh inside the interval](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#a-real-mesh-inside-the-native-covering)

In either expanding coordinate the opposite wing costs $`O_\beta(\beta^{-\ell})`$, so the residual lies inside the core's real allowances $`b\beta^\ell`$. Both wings together cost at most $`(2\epsilon m+O(1))\sqrt s`$ in unnormalized neutral norm regardless of all digit choices. If the target neutral norm is at most $`c(1-\epsilon)m/4`$, the remaining order point therefore fits in the neutral ball of radius $`c\ell`$. The reserved block supplies all missing digits exactly at that same endpoint. As in the proof of (3), this box contains a $`1-o(1)`$ share of the fair pins after letting $`\eta`$ decrease, and a positive fraction of all distinct pins for any fixed sufficiently small $`\eta`$.

There is also an unbounded-degree family with the same lower density at all members. Fix $`\beta`$ in this interval and take its positive real $`q`$-th root $`\alpha`$ for any prime $`q`$ such that $`[\mathbb Q(\alpha):\mathbb Q(\beta)]=q`$. All but finitely many primes qualify. Indeed a smaller extension degree $`e<q`$ gives $`N(\alpha)^q=\beta^e`$ in $`\mathbb Q(\beta)`$; Bézout then makes $`\beta`$ a $`q`$-th power there. Such a root would be a unit of bounded degree and height $`h(\beta)/q`$, which can happen for only finitely many primes by Northcott finiteness. The binary word at $`\alpha`$ splits into $`q`$ lanes with base $`\beta`$, independent over its field since $`1,\alpha,\ldots,\alpha^{q-1}`$ are linearly independent. Thus the fiber at a given endpoint is exactly the product of its lane fibers. Use a copy of the mask on each lane. Taking widths to infinity first at each fixed $`q`$, the same lower density works and the fair success probabilities multiply and tend to one. The stride dissociation bound on the largest atom likewise multiplies across lanes, so the lower density deficit from (1) for positive fair mass still uses $`H=\ln\beta`$. The Mahler measure of $`\alpha`$ is $`\beta`$, since its minimal polynomial is that of $`\beta`$ evaluated at $`T^q`$. At any sufficiently large reducing prime, norm bounds $`n^{q[\mathbb Q(\beta):\mathbb Q]}\beta^n<p`$ at $`n=\lfloor\log_2p\rfloor`$ again preserve the full partition. The threshold in the prime and width can depend on $`q`$.

At width $`n=\lfloor\log_2p\rfloor`$ the absolute norm of every nonzero signed difference of ordinary words is $`O_\beta(\beta^n n^{2s})<p`$ eventually since $`\beta<2`$. A difference vanishing at any reducing root would have norm divisible by $`p`$. Thus the entire fiber partition, with its fair measure and shattering assertions, agrees with the native one. The powers of $`H`$ in the construction and common-endpoint obstruction differ. A uniform positive lower bound for the ordinary binary growth rate remains open.
