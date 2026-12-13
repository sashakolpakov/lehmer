# The fraction of Salem endpoints admitting every prescribed prefix

Fix a Salem number $1<\beta<\sqrt2$. Put $\eta=\beta^{-1}$, $R=(1-\eta)^{-1}$, and write $y'$ for the conjugate of $y\in\mathbb Z[\beta]$ at $\eta$. Denote the set of distinct binary sums at width $n$ by $S_n$ and its cardinality by $Y_n$. A prefix specifies the digits at exponents $0,\ldots,b-1$. Fix a nonempty family $\mathcal F$ of binary prefixes of length $b$, and let $C_n$ count the endpoints admitting every one of them. Define the closed interval
$$
 I=\bigcap_{P\in\mathcal F}\big(P(\eta)+\eta^b[0,R]\big)
$$
and put $|I|=0$ if the intervals are disjoint. For every fixed $\epsilon>0$,
$$
 \#\left\{N\le n\le2N:\left|C_n/Y_n-|I|/R\right|>\epsilon\right\}
                       =O_{\beta,\mathcal F,\epsilon}(1).               \tag{1}
$$
For the family of all $2^b$ prefixes, $|I|/R=(2\beta^{-b}-1)_+$. More generally the relative length is the positive part of $\eta^b-(\max_{P\in\mathcal F}P(\eta)-\min_{P\in\mathcal F}P(\eta))/R$. These are fractions of **distinct endpoints**. In particular (1) gives their ordinary Cesàro limits as well. It leaves open possible exceptional individual widths.

## Counting in the contracting real coordinate

For each fixed interval $J\subset[0,R]$, write
$$
 A_n(J)=\beta^{-n}\#\{y\in S_n:y'\in J\},\qquad
 U_n=\max_{0\le i\le n} A_i([0,R]).
$$
The native support estimate gives $U_n\asymp_\beta(1+n)^{d-2}$, where $d=\deg\beta$. The other input is the finite real mesh: for every compact subinterval of $(0,R)$, all of its points lie within $o_\beta(\eta^m)$ of the set of the contracting coordinates $P(\eta)$ of length-$m$ binary words, uniformly there as $m\to\infty$. Indeed reversing bits and multiplying by $\beta^{m-1}$ gives the binary real mesh inside the full expanding interval at any prescribed fixed accuracy. The accuracy can then tend to zero. [Native support estimate and Feng's finite real mesh](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#a-real-mesh-inside-the-native-covering) · [Feng, Theorem 1.4](https://arxiv.org/abs/1109.1407)

Here is a counting inequality uniform over incoming widths. For fixed positive-length intervals $J,K\subset[0,R]$ and $0<\delta<1$, some $M=M(\beta,J,K,\delta)$ satisfies
$$
       \frac{A_{n+m}(K)}{|K|}\ge(1-\delta)\frac{A_n(J)}{|J|}
                     \qquad(n\ge0,\ m\ge M).                           \tag{2}
$$
Trim a small fixed fraction of $K$ to stay inside $(0,R)$. Fit a grid of copies of $\eta^m J$ separated by gaps of size $\delta\eta^m|J|/10$ there, and approximate the required translations by $P(\eta)$ with error less than a third of a gap. For large $m$ all required translations lie in a fixed compact interior interval, including when $J$ meets an endpoint. The resulting copies are disjoint, remain in $K$, and number at least $(1-\delta)|K|/(\eta^m|J|)$ by taking the initial trimming and endpoint losses sufficiently small. For every such prefix the full endpoints $P(\beta)+\beta^m y$ with $y'\in J$ are distinct; different prefixes in the collection have disjoint contracting intervals. Multiplication by $\beta^{-(n+m)}$ gives (2).

For any fixed finite list of positive-length $J$, applying (2) in both directions between $J$ and $[0,R]$ gives one $M$ such that, for $n\ge M$,
$$
 (1-\delta)\frac{|J|}{R}U_{n-M}
     \le A_n(J)\le \frac{|J|}{(1-\delta)R}U_{n+M}.                    \tag{3}
$$
For the lower bound use as incoming width an index attaining the earlier running maximum; arbitrary gaps $m\ge M$ are allowed. For the upper bound use the one outgoing width $n+M$.

If $I$ has positive length, use (3) for $I,[0,R]$ and each interval $J_P=(I-P(\eta))/\eta^b$. Within $I$ the scaled number of endpoints admitting the specific prefix $P$ is exactly $\eta^b A_{n-b}(J_P)$. It is at most $A_n(I)$. If $U_{n+M}\le (1+\delta)U_{n-b-M}$, each of these numbers and $A_n(I)$ differs from $(|I|/R)U_{n-b-M}$ by $O(\delta U_{n-b-M})$, and $A_n([0,R])=(1+O(\delta))U_{n-b-M}$. The union bound for missing one of the fixed prefixes proves the desired approximation on choosing $\delta$ sufficiently small for $\mathcal F$ and $\epsilon$. Every admissible endpoint lies in $I$. For an empty or singleton $I$ there are no admissible endpoints: at finite width the upper endpoint of every tail interval is strictly unattainable, and a singleton common intersection uses an upper endpoint.

For the remaining widths sum $\ln U_{n+M}-\ln U_{n-b-M}$ over $N\le n\le2N$. Positivity of the increments bounds the sum by $(b+2M)\ln(U_{2N+M}/U_{N-b-M})=O_{\beta,b,M}(1)$ when $N$ is large. Each exceptional width costs at least $\ln(1+\delta)$. This proves (1). The same proof with (3), a fixed finite grid and monotonicity yields a uniform statement for the one-dimensional projection: for all but $O_{\beta,\epsilon}(1)$ widths in $[N,2N]$, its uniform-endpoint distribution function is within $\epsilon$ of that of the uniform distribution on $[0,R]$, simultaneously at every real argument.

## The ordinary fair word has a different limit

Let $\nu_\eta$ be the law of $\sum_{i\ge0}\epsilon_i\eta^i$ for independent fair bits. At **every** width tending to infinity, the probability that the endpoint of the fair word admits all of $\mathcal F$ tends to $\nu_\eta(I)$.

Indeed both the contracting coordinate and the expanding coordinate divided by $\beta^{n-1}$ have the truncated law converging to $\nu_\eta$. This law has no atoms: along a fixed stride $s$ with $\eta^s<1/2$, each infinite digit string gives a distinct sum, and the other strides supply independent noise. The neutral vector has norm $o(n)$ in probability by its bounded mean and coordinate variances $O_\beta(n)$. Remove a fixed small boundary strip from $I$ and from the expanding interval $[0,R]$. For each $P\in\mathcal F$, the required tail value $(y-P(\beta))/\beta^b$ is now an order point. At its own width $n-b$ the two normalized real coordinates stay in compact subintervals of $(0,R)$, and its neutral norm is $o(n)$ in probability. Such points are represented by binary sums for all sufficiently large widths. To retain the linear neutral margin when applying the full-interior argument, use the central native box with its positive linear neutral radius and the two real steering wings of fixed length chosen for the given real subintervals. These wings consume bounded neutral norm; the original central radius still accommodates $o(n)$. This applies also at even widths by taking wing lengths differing by at most one. Removing the boundary strips costs arbitrarily little in the limit by non-atomicity, with no independence between the real coordinates required. Necessity of the interval test gives the reverse bound. [Full real-interior steering using two fixed wings](exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

## Full radicals and finite reductions

If $\gamma^m=\beta$ with $[\mathbb Q(\gamma):\mathbb Q(\beta)]=m$ and all $b=mq+r$ initial bits are requested, the distinct-endpoint fractions at $\gamma$ have limit
$$
            (2\eta^{q+1}-1)_+^r(2\eta^q-1)_+^{m-r}
$$
with the same bounded exceptional count per dyadic width interval, for fixed $m,b,\beta$ and fixed error. Omit a factor of exponent zero. Apply (1) to each lane, whose width is $\lfloor n/m\rfloor$ or $\lceil n/m\rceil$; the uniform law on distinct endpoints is their product by field independence. For the fair endpoint law each factor is instead the corresponding $\nu_\eta$-probability, with convergence at every width. This refines the exact existence threshold at full radicals. [All-prefix existence criterion](when-one-binary-endpoint-realizes-every-initial-bit-string.md)

For a fixed such unit or full radical, at every sufficiently large degree-one reducing prime, its signed partitions at width $n=\lceil\log_2p\rceil$ agree with the native ones. Indeed a nonzero signed value there has absolute norm at most $n^{\deg\gamma}\beta^{n-1}<p$ (use the seed degree at the seed). Hence all the fractions and the distinction between width exceptions and individual primes transfer with their stated quantifiers.

## Computable fractions at hyperbolic units

Fix instead any algebraic unit $\alpha$ having no conjugate of modulus one, and retain any fixed finite prefix family. At all widths the distinct-endpoint fractions approach a computable periodic sequence of real algebraic numbers with exponentially decaying error. The fair endpoint probabilities approach a single computable algebraic limit with exponentially decaying error. If some finite witness exists, all these limiting fractions are positive.

Indeed, the finite carry automaton recognizes pairs of equal words of the same length by reading from highest exponent to lowest. For each prescribed prefix $P$, guess a second word and check both equality and that its last $b$ input digits in this order give precisely $P$ (in the reversed order). Determinize and intersect over $P\in\mathcal F$. This language recognizes exactly the original words at flexible endpoints. For distinct-endpoint counting intersect it also with the regular language of least representatives, one per value. Both counts therefore have nonnegative integral transfer matrices. Write $\Lambda=\lim Y_n(\alpha)^{1/n}$. The native count satisfies $Y_n=\Lambda^n(c_{n\bmod h}+O(e^{-c n}))$ with positive, computable algebraic constants. The restricted count is at most $Y_n$, so its own trimmed matrix has spectral radius at most $\Lambda$. Its peripheral eigenvalues of modulus $\Lambda$ are $\Lambda$ times roots of unity; the polynomial factors in its scalar count on residue classes must be constant by boundedness after division by $\Lambda^n$. This gives the assertion for the ratio, including zero constants. For fair words the denominator is $2^n$ and the same argument applies. The resulting periodic constants agree because the fair probability is nondecreasing with width: use a common new last bit on all witnesses. Finally, when one witness has width $W$, extension with every suffix supplies at least $Y_{n-W}$ distinct flexible endpoints and passes on at least $2^{-W}$ of all fair tapes for $n\ge W$. [Finite equality automaton, canonical representatives, and the peripheral spectrum](periodic-leading-constants-for-the-binary-counts-of-a-hyperbolic-unit.md)

## Joint distribution at the two real places

Return to a fixed Salem number $1<\beta<\sqrt2$. Associate to $y\in S_n$ its real coordinates $(y',\beta^{1-n}y)\in[0,R]^2$. For each $\epsilon>0$, outside at most $O_{\beta,\epsilon}(1)$ widths in each $[N,2N]$, the uniform measure on distinct endpoints differs from uniform area on $[0,R]^2$ by at most $\epsilon$ on **every affine half-plane**. The same uniform assertion holds for all axis-parallel rectangles. In particular the marginals in every real direction, at every real threshold, are approximated simultaneously.

To prove this, use $A_n(J)$ for $\beta^{-n}$ times the count with both coordinates in an axis-parallel rectangle $J$, and put $\mathcal U_n=\max_{i\le n}\beta^{-i}Y_i=U_n$. Relation (2) holds with interval length replaced by area, for positive-area rectangles $J,K\subset[0,R]^2$, all $n\ge n_0(J,K,\delta,\beta)$ and all $m\ge M(J,K,\delta,\beta)$. Attach $l=\lfloor m/2\rfloor$ low bits and $h=m-l$ high bits. Let $P,Q$ denote their binary polynomials, each read inward from its own end, and use $P^*,Q^*$ for reversal at the respective prescribed lengths (including zero digits). The new real coordinates arising from $(u,v)$ are
$$
 \big(P(\eta)+\eta^l u+\eta^{n+l}Q^*(\eta),\quad
       Q(\eta)+\eta^h v+\eta^{n+h}P^*(\eta)\big).
$$
Use the one-dimensional disjoint grids from (2) independently in both target directions. Each cross term, divided by its respective scale $\eta^l$ or $\eta^h$, is at most $R\eta^n$. Choosing $n_0$ sufficiently large makes it smaller than a third of each intercell gap measured in these rescaled coordinates; choose the mesh errors smaller than a sixth of those gaps. Thus the actual rectangles remain disjoint even when one end choice is held fixed, and remain inside $K$ after trimming the edges. Their count is at least $(1-\delta)|K|/(\eta^{l+h}|J|)$ by using smaller individual trimming parameters. For each chosen pair of end strings, the affine map is injective on the incoming endpoints counted in $J$. Its image lies in the corresponding rectangle. This proves the claim.

Use $J=[0,R]^2$ in either direction to get (3) with area and $R^2$ instead of length and $R$. Omitting incoming widths below $n_0$ does not change the running maximum for all sufficiently large $n$, since $U_n\asymp_\beta n^{d-2}\to\infty$. The same telescoping argument applies to a fixed finite grid. For a grid of $s$ squares in each direction, the boundary of any line meets at most $O(s)$ closed cells, uniformly including lines along grid edges. Rectangle boundaries have the same bound. Approximate the test set from inside and outside by grid unions, choosing $s$ large and then the counting error in each cell small. Grid edges can be assigned to one cell; alternatively each vertical or horizontal line has at most one endpoint since each real embedding is injective. This proves the simultaneous estimates.

Finally prescribe a fixed finite family of **pairs** of inward-read low and high strings, of common respective lengths $l,h$. Each pair requests a representation with both ends, and one endpoint must admit every pair. Let $I_-$ be the intersection of the intervals $P(\eta)+\eta^l[0,R]$ for its low strings, and define $I_+$ with $Q,h$ for its high strings. Up to the same bounded number of widths per dyadic interval at each fixed error, the distinct-endpoint fraction is
$$
                               |I_-|\,|I_+|/R^2 .                       \tag{4}
$$
Indeed the image with one fixed pair is a translated, diagonally scaled copy of the core $S_{n-l-h}$, and its area scale $\eta^{l+h}$ exactly equals its counting normalization. The cross translations in the displayed formula tend to zero. Trim or enlarge the fixed overlap rectangle by a sufficiently small fixed margin in each coordinate; then (3) for the finitely many resulting core rectangles gives the count for every pair inside the trimmed rectangle. All eligible endpoints lie in the enlarged rectangle. Subtract the individual missing counts as in (1) and then make the margin small. This also covers zero-length intersections by using only the upper estimate.

Under fair sampling the limit in (4) becomes $\nu_\eta(I_-)\nu_\eta(I_+)$ at every width. The two real coordinates converge jointly to independent copies of $\nu_\eta$: use the first and last $\lfloor n/2\rfloor$ digits for the respective approximations, with uniformly vanishing errors. Removing any fixed pair of end strings changes the neutral norm by $O_{\beta,l,h}(1)$ after the unit rotation of the core. The same full-interior steering argument therefore works simultaneously for all pairs away from the boundary. No statement about uniform occupancy throughout the neutral zonotope is needed.
