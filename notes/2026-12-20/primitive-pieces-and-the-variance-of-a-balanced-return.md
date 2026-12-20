# Primitive pieces and the variance of a balanced return

Take two independent lists of random length, each conditioned to return. Partition the first into primitive returns and draw a fresh valid signing on the combined list. The variance of the original length is exactly the expected sum of the **squared signed overlaps** of that new signing with the pieces of the first list.

For powers at a sparse factorial crossing, the piece containing a typical visit must grow without bound in probability. We compute even the leading probability that the visit is in **any** short returning part. Thus replacing the squared overlaps by the squares of the piece sizes would lose the possibility of a uniform variance bound.

## The random lists

Take labels $g_i$ in an odd prime field, with visit probabilities $p_i$ on the positions. A valid signing of a list $W$ assigns a sign to each slot so that the total sign vanishes in the integers and the signed sum of the labels vanishes in the field. Slots are distinct even when their positions agree. Write $T(W)$ for the number of valid signings, including $T(\varnothing)=1$.

Start with a Poisson length of mean $s>0$, independent visits, and independent fair signs. Condition on the signing being valid. Call the resulting signed list a return, with length $L$ and $\mu=\mathbb E L$. Equivalently, if $M_m$ is the probability of a valid signing before conditioning at length $m$, then

~~~math
           Z(s)=\sum_{m\ge0} M_m s^m/m!,\qquad
           \Pr(L=m)=\frac{M_m s^m}{m! Z(s)} .
~~~

Given the unsigned list of positions the signing is uniform among the valid ones.

On any nonempty list admitting a valid signing, call the list primitive if $T=2$. Its two signings are opposite. This is equivalent to a valid signing having no nonempty proper part that is itself valid with the inherited signs. Indeed, flipping a part preserves validity exactly when that part returns, by injectivity of doubling in both groups.

Use the [primitive partition](../2026-12-13/primitive-switches-preserve-the-binary-fiber-marginals.md#a-uniform-signing-is-a-mixture-of-independent-flips) $\Pi(W)$ on the **unsigned** list. On a primitive list take one block. On the empty list take none. Otherwise draw two independent uniform valid signings conditioned on being neither identical nor opposite. Split at their agreement and disagreement sets, then repeat independently on the two parts. Each block $A$ at termination admits a signing $\epsilon_A$ unique up to reversal.

## Exact variance and size bias

Take independent returns $D,E$. Given their positions, sample $\Pi(D)$ and independently sample a uniform valid signing $\sigma$ on all slots of $D\cup E$, with the slot sets taken disjointly. Then

~~~math
      \boxed{\displaystyle
        \mathop{\mathrm{Var}} L
             =\mathbb E\sum_{A\in\Pi(D)}
                  \left(\sum_{i\in A}\epsilon_A(i)\sigma_i\right)^2 .} \tag{1}
~~~

Equivalently, give $D$ weight $|D|/\mu$ relative to its old law and mark a uniform slot in it. Keep the law of $E$ unchanged. Taking $A$ to be the block of the mark, we have

~~~math
      \boxed{\displaystyle
       \frac{\mathop{\mathrm{Var}} L}{\mu}
          =\mathbb E_{\rm mark}
             \frac{1}{|A|}\left(\sum_{i\in A}
                                    \epsilon_A(i)\sigma_i\right)^2
          \le\mathbb E_{\rm mark}|A| .}                              \tag{2}
~~~

For the proof let $C_{ij}(W)$ be the mean of $\eta_i\eta_j$ under a uniform valid signing $\eta$ on $W$. The primitive partition followed by independent fair orientations of its blocks produces exactly this uniform law. In fact the first of the two signings used to split a nonprimitive list is uniform, since every first signing has $T(W)-2$ permitted partners. Given the split, the restrictions of the first signing are independent uniform valid signings on the parts. Each such pair of restrictions determines the second signing by reversal on the disagreement set. Induction proves the assertion. It follows, extending block vectors by zero, that

~~~math
             C(W)=\mathbb E\sum_{A\in\Pi(W)}
                                      \epsilon_A\epsilon_A^{\mathsf T}.
~~~

Pool $D,E$ in uniformly random order, writing $W$ for the resulting unsigned list. Conditionally on $W$ the original signs and the color $+1$ on $D$, $-1$ on $E$ have the law of $\eta$ and $\eta\eta'$ respectively, with coordinatewise product and independent uniform valid $\eta,\eta'$ on $W$. Indeed for any fixed coloring and original signs giving two returns the probability of that ordered outcome is

~~~math
         \frac{(s/2)^{|W|}}{|W|! Z(s)^2}
                           \prod_{i\in W}p_{I_i},
~~~

where $I_i$ is the visited position in slot $i$. The binomial number of interleavings cancels the two length factorials to give this common weight. The correspondence to the two signings is bijective by adding and subtracting their return equations.

Consequently

~~~math
       2\mathop{\mathrm{Var}} L
          =\mathbb E(|D|-|E|)^2
          =\mathbb E\sum_{i,j\in W} C_{ij}(W)^2 .
~~~

For one factor of $C(W)$ split at the colors just obtained. Here we allow either part to be empty. Given the two parts, $\eta$ has independent uniform valid restrictions, each with mean zero at each slot. Therefore $C(W)$ is the conditional mean of the block diagonal matrix with blocks $C(D),C(E)$. For each use the primitive partition formula. For the other factor use a fresh uniform valid $\sigma$ on $W$. Taking the entrywise inner product gives the sum in (1) and its counterpart for $E$. Their expectations agree by symmetry. This proves (1), and marking a slot gives (2).

## A finite experiment at the crossing

Take an odd $n$-bit prime, labels $g_i=x^i$ for $0\le i<n$ with $x$ of order at least $n$, and uniform visits. Use the [first factorial crossing and finite polynomial](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-finite-test). Thus $q$ is the first $h\ge1$ with $h\le n/2$ and $(2h)^{2h}D_h\ge(2h)!$, where $D_h$ is the probability of equal sums on a uniform ordered pair of disjoint $h$-sets. Write

~~~math
         P(t)=\sum_{0\le m\le n}M_m(nt)^m/m!,
             \qquad tP'(t)=qP(t),\qquad s=nt .
~~~

Assume throughout the rest of the note that the crossing exists and $q/n\to0$ along an arbitrary sequence with $n\to\infty$. Use the same $s$ in the preceding experiment. In a **finite** version condition each original return to have length at most $n$, before marking. Sign the combined list without any further cutoff. Denote expectation in this marked experiment by $\mathbb E_{\rm fin}$.

Then, with $`\mathcal D=t\,d/dt`$,

~~~math
      q\le nt\le16q,\qquad
      \frac{\mathcal D^2\ln P(t)}q
           =\mathbb E_{\rm fin}
                  \frac{1}{|A|}\left(\sum_{i\in A}
                               \epsilon_A(i)\sigma_i\right)^2
                       +O(e^{-n}) .                                  \tag{3}
~~~

Here and below the inequalities hold eventually. Thus a uniform bound on the marked expectation when $q/n$ is sufficiently small would imply uniform binary growth by the [prescribed mean theorem (1)](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-finite-test). Such a bound is open.

To prove (3), note first that $q\to\infty$ since at each fixed $h$ revealing all but one of the distinct positions gives at most one possible completion. The full mean is at most $s$ by the [Fourier integral for the full series](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-infinite-series-and-positivity), since the average cosine is at most one. The cutoff can only reduce the mean. For the upper bound on $s$, at argument $nt=16q$ the term of length $2q$ is at least

~~~math
       \frac{(n)_{2q}}{n^{2q}}\,4^{-q}\binom{2q}q
                   D_q\frac{(16q)^{2q}}{(2q)!}
                           \ge 8^{2q} e^{-o(q)} ,
~~~

by taking distinct visits, with $(n)_j$ a falling factorial. The total through length $1.1q$ is at most
$\exp(1.1q(1+\ln(16/1.1))+o(q))$ by the factorial bound. The exponent coefficient is strictly below $2\ln 8$. Hence the cutoff mean there exceeds $q$ eventually, proving the estimate by monotonicity.

For $nt\le16q=o(n)$, the sum of $m^j(nt)^m/m!$ over $m>n$ is at most $e^{-3n}$ eventually for $j=0,1,2$, by the ratio bound and Stirling. The full first and second moments are $O(n^2)$ by the same cutoff and $Z\ge1$. Truncation changes the variance by $O(e^{-n})$. The sum on the right of (1) is bounded by $|D|^2$, so conditioning $D,E$ to have lengths at most $n$ changes its expectation by $O(e^{-n})$ as well, using independence for the tail of $E$. The new mean of $|D|$ is exactly $q$. Marking now proves (3).

## Short pieces at every sparse crossing

Fix an integer $K\ge2$. In the finite marked experiment let $B_K$ be the event that the mark lies in **some** valid part of $D$ of size at most $K$, with the originally sampled signs. Then

~~~math
     \boxed{\displaystyle
        \Pr_{\rm fin}(B_K)=\frac{nt^2}{2q}+O_K(nt^3/q),\qquad
        \Pr_{\rm fin}(|A|\le K)\le\Pr_{\rm fin}(B_K)=O_K(q/n).}       \tag{4}
~~~

For the inequality we may couple the original signs on $D$ to the partition by taking independent orientations after partitioning. Their marginal is correct, so containment in this coupling suffices. In particular $\mathbb E_{\rm fin}|A|\to\infty$. The use of the signed sum in (3) is essential to the proposed bound.

### Lifting bounded relations

Let $S$ be the log number of binary sums of the $n$ powers. For a uniform frequency $\xi$ put $R=|n^{-1}\sum_{i<n}\exp(2\pi\mathrm i\xi x^i/p)|$. By taking distinct slots in the two-list power moment,

~~~math
          \mathbb E R^{2q}\ge \frac{(n)_{2q}}{n^{2q}}D_q
                                    \ge e^{-2q-o(q)} .
~~~

The contribution of $R<1/4$ is at most $4^{-2q}$. Thus $\Pr(R\ge1/4)\ge e^{-o(n)}$. The [all-prime bound (4)](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments) gives $S=o(n)$.

Use the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) with the full interval. It gives a nontorsion unit $\beta$ reducing to $x$ and an orthogonal projection of the integer relation lattice such that nonzero projected vectors have norm at least $e^u$ with $u\to\infty$. This is the rank-one case of the projected determinant bound there. Relations with zero projection vanish at $\beta$. Every relation using at most $K$ signed slots, **even with repetitions**, has coefficient vector of Euclidean norm at most $K$. It therefore lifts, as does every vanishing part. The converse holds by reduction.

For this count drop the integer sign constraint and call a nonempty signed tuple ordinary primitive if its field sum vanishes with no proper nonempty vanishing part. At each fixed length $2\le m\le K$ there are $O_m(n)$ such ordered signed tuples. Indeed fix all signs and the first position, and divide the relation at $\beta$ by the negative of its first signed power. The remaining $m-1$ terms sum to one without vanishing subsums. The [unit-equation bound used in the fixed-site count](from-weighted-returns-to-the-full-expansion-on-a-random-set.md#counting-the-intermediate-sizes-by-stopping-the-merges) gives $O_m(1)$ tuples of ratios, since the product group has rank at most $m-1$. Each ratio fixes the corresponding position by nontorsion. At length two the only possibilities are two visits to the same site with opposite signs.

### Counting the slots

For a prescribed ordered tuple of $m$ positions with prescribed signs, the expected number of occurrences on distinct ordered slots in a full return is at most $(t/2)^m$. Indeed marking those slots cancels the factorials in the series and leaves the ratio of the series for the required residual target to the zero-target series. This ratio is at most one since it is a Fourier coefficient of the positive exponential weight divided by its constant coefficient. For residual target zero there is equality. In particular the residual integer sign need not be zero for the upper estimate.

Every short valid part is a union of ordinary primitive parts, by extracting minimal vanishing parts successively. Thus every slot counted by $B_K$ is in one of those ordinary pieces. The expected number of slots in ordinary primitive parts of sizes three through $K$ is $O_K(nt^3)$ by the preceding tuple count.

Finally count ordered pairs of slots at the same position with opposite signs. Their expected number in a full return is exactly $2n(t/2)^2=nt^2/2$. Each gives a valid part. To count each possible first slot just once, the overcount is bounded by the number of ordered triples with a shared first slot and two distinct opposite partners there. Its expectation is at most $2n(t/2)^3$. Thus the expected number of slots in some valid part of size at most $K$ is $nt^2/2+O_K(nt^3)$. This statistic is bounded by $|D|$, so truncation changes the expectation by $O(e^{-n})$, absorbed since $nt\ge q\ge1$. Dividing by the cutoff mean $q$ gives (4).
