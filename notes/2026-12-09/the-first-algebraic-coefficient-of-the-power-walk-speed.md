# The first algebraic coefficient of the power-walk speed

Let $v_\alpha(\tau)$ be the limiting ordinary distance per site after $\lfloor\tau n\rfloor$ nonholding steps on the generators $\pm\alpha^j$, $0\le j<n$. At a fixed algebraic unit $1<M(\alpha)<2$ the same limit holds at every sufficiently large degree-one reducing prime at $n=\lfloor\log_2p\rfloor$. Write $f(\tau)=\mathbb E|N_+-N_-|$ for independent Poisson counts of mean $\tau/2$. For the real degree-ten Lehmer root $\lambda$,
```math
              v_\lambda(\tau)=f(\tau)-15\tau^3+O_\lambda(\tau^4)
                    \qquad(\tau\downarrow0).
```
In contrast, there is an absolute $H_0>0$ such that every fixed nontorsion unit of log measure below $H_0$ satisfies $v_\alpha(\tau)=f(\tau)+O_\alpha(\tau^4)$. Full-degree radicals preserve the entire speed curve and thus these coefficients. All the limits here take $n\to\infty$ first at fixed clock proportion. The dependence of the remainder on the source is essential to the proof. [Speed curve, exact five-term patterns and short-relation gap](when-a-random-short-power-walk-first-admits-an-algebraic-shortcut.md)

## Counting integer relations with repeated sites

Fix a nontorsion algebraic unit $\alpha$, of degree $d$ and log measure $H>0$. For every specified nonzero $y$, the number of signed **multisets** of $s$ integer powers of $\alpha$ summing to $y$, with no nonempty zero submultiset, is at most $C_\alpha^s$. Multiplicities and exponents, including negative exponents, are unrestricted. One can take $C_\alpha\le[C d(1+H)(1+H^{-1})]^C$ for an absolute $C$. This extends the corresponding result with distinct exponents. We give the changes needed to control arbitrarily many copies of one exponent. [Distinct-site theorem and density iteration](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md)

Restrict allowable exponents to a finite set $U$ and put $D\ge |U|/s$. Put
```math
 A=\sum_{|z|\ne1}\ln\!\frac4{1-e^{-|\ln|z||}},\qquad
 G(K)=1+\left\lceil\frac{A+d\ln(8K)}H\right\rceil ,
```
with the sum over conjugates and $K\ge2$ integral. Split the sorted allowable exponents into bins of $L=5KG(K)$ distinct positions, possibly with a shorter last bin. Call a bin heavy when it contains at least $K$ occurrences of the candidate word, counting multiplicity. Record the $q\le s/K$ heavy bin indices and the masses of all segments between their boundaries, including the masses $r_I$ of the heavy bins themselves. Binomial and weak composition counts give a total log cost $O((s/K)(\ln(2+D)+\ln(2K)))$. Indeed the bin count is at most $1+Ds/L$, and at most $2q+1$ segments share $s$ occurrences. When $q=0$ this record costs nothing.

As in the distinct-site theorem, record the normalized left sums $b_j=\alpha^{-j}\sum_{i<j}c_i\alpha^i$ at the at most $2q$ heavy-bin boundary cuts $j$, in increasing order. The coefficients $c_i$ are signed multiplicities. Distinct algebraic integer values of $b_j$ differ by at least one in some embedding by their norm. Real and imaginary cells of side $1/3$ at every embedding thus distinguish them.

At a conjugate $z$ with $|z|\ne1$, let $a_z=|\ln|z||$. The diameter of the possible values at a cut $j$, conditional on the record of masses, is at most
```math
             \frac{2K}{1-e^{-a_z}}+
                 2\sum_{I\ {\rm heavy}} r_I e^{-a_z\,\mathrm{dist}(j,I)} .
```
Here $I$ denotes the integer hull of the exponents in the bin. Use the left sums at expanding embeddings and the differences of the right sums at contracting embeddings, since the target is fixed. Each light-site coefficient has magnitude below $K$. Each heavy bin contributes at most its recorded total multiplicity from either configuration. No boundary crosses the interior of a heavy bin. Thus for each $I$ the sum of $`e^{-a_z\,\mathrm{dist}(j,I)}`$ over the cuts is at most $C/(1-e^{-a_z})$. Indeed there are at most two coincident boundaries at an endpoint and the other distinct exterior cuts are integers. Consequently the sum of those diameters over cuts is $O((qK+s)/(1-e^{-a_z}))$. By concavity of the logarithm, the log cost for this real coordinate at all the cuts is $O(q[1+\ln(K+s/q)+\ln(1/(1-e^{-a_z}))])$ when $q>0$. Use the same bound twice for a complex conjugate pair.

For a unit-circle coordinate the spread at the next cut conditional on the preceding value is at most twice the mass of the intervening segment. The initial boundary to the left of all allowable sites has value zero. Jensen's inequality bounds the log cost for these coordinates by $O(dq\ln(2+s/q))$. Summing both estimates, and using $q\le s/K$, the entire log cost of the record is at most
```math
             \frac{Cs}{K}\bigl(\ln(2+D)+A+d\ln(2K)\bigr).
```
The dependence on multiplicities enters through their total mass, including for adjacent heavy bins.

The record fixes both heavy and light targets. Heavy occurrences use at most $5G(K)s_H$ sites if their mass is $s_H$. For the light part compare any two candidate words for its fixed target. Cut their merged occurrences wherever successive occupied positions are separated by more than $G(K)$. Each cluster has at most $4K$ occurrences. Otherwise its first $4K+1$ occurrences have span at most $4KG(K)$ and can meet at most two bins because any full intervening bin has $5KG(K)$ distinct positions. The two light words together have fewer than $4K$ occurrences in two bins. This argument allows repeated positions.

Each cluster contributes the same value in both words. If it failed, use the rightmost cluster with a nonzero difference, normalized at its initial exponent. At expanding embeddings the earlier difference gives a bound $2K |z|^{-G(K)}/(1-|z|^{-1})$. At contracting embeddings the cluster itself gives $2K/(1-|z|)$ and at unit-circle embeddings it gives at most $4K$. The norm bound $\exp(A-HG(K))(8K)^d<1$ contradicts integrality. A light cluster of a competing word must meet a reference word's support, since otherwise the cluster would be a zero submultiset. Thus all possible light occurrences lie on at most $(8KG(K)+1)s_L$ positions. Both nonempty children have nonzero targets because the original word has no zero submultiset.

For completeness put $B=C(2+d+A)(1+H^{-1})$. Choosing $K=\lceil\sqrt D\rceil$ reduces both children to density parameter $D^{2/3}$ whenever $D>(100B)^{16}=D_0$. At a common level the children have total mass at most $s$, and the displayed record cost there is $O(s B\ln(2D)/\sqrt D)$. Summing over the deterministic sequence $D,D^{2/3},\ldots$ costs $O(s)$ because the nonterminal values increase by the power $3/2$ when traced backwards from $D_0$ or above. At terminal density $D_0$, allowing repetition costs at most $2^s\binom{\lfloor D_0s\rfloor+s}{s}\le[2e(D_0+1)]^s$. This establishes the result uniformly in the finite set $U$, hence on all integer exponents. The bound $A=O(d^3+d^2H)$ follows from the conjugate separation estimate in the distinct-site theorem. In particular the number of minimal zero multisets of mass $s$, normalized to minimum exponent zero, is at most $2C_\alpha^{s-1}$ by deleting one occurrence there.

## Savings at a positive proportion of the original width

Poissonize the signed steps so each positive and negative label has an independent count of mean $\tau/2$. This gives the same limiting speed by de-Poissonization. The expected distance after freely cancelling opposite steps at the same site is exactly $nf(\tau)$. In a shortest representation, partition the equality with that freely cancelled input into inclusion-minimal zero submultisets. A component giving a saving has $r$ original occurrences and fewer replacement occurrences. Its total mass $s$ satisfies $r\le s<2r$, and every such component is nonformal. The expected number of ways to choose original occurrences of a specified signed multiset of multiplicities $m_1,\ldots,m_k$, of mass $r$, is $(\tau/2)^r/\prod_i m_i!$. This upper bound still applies after free cancellation.

For a normalized primitive template of mass $s$ there are at most $n$ translations and $2^s$ ways to select an original submultiset. Thus the expected total saving from components with $r\ge4$ is at most
```math
           n\sum_{r\ge4} r(\tau/2)^r
                      \sum_{s=r}^{2r-1}2^{s+1}C_\alpha^{s-1}
                      =O_\alpha(n\tau^4)
```
for all sufficiently small $\tau>0$. This controls the contribution of all longer relations even as $n$ tends to infinity at fixed $\tau$. Components giving a negative saving cannot occur in a shortest representation.

For Lehmer's number there are no savings for $r<3$. At $r=3$ there are exactly 120 signed three-term input patterns up to translation, with three distinct signed sites and a saving of one. They contribute at most $120n(\tau/2)^3$ in expectation. For a lower bound, take patterns whose sites and possible two-term replacements are inside the window, losing $O(1)$ translates per pattern. For each require the specified three signed draws and no others in a bounded neighborhood containing every potentially overlapping triple. These isolated occurrences are disjoint, survive free cancellation and can all be replaced. Each has probability $(\tau/2)^3 e^{-C\tau}$ using a fixed sufficiently large neighborhood. Distinct patterns cannot describe exactly the same three signed labels at the same translate. Thus the expected saving is bounded below by $120(n-O(1))(\tau/2)^3e^{-C\tau}$. Division by $n$ and passage to the limit give the claimed cubic coefficient.

For log measure below $H_0$ the absence of nonformal zero multisets of mass at most five excludes all saving components with $r\le3$. The same all-arity tail bound proves the second assertion. For a walk holding with probability one half replace $\tau$ throughout the speed formula by $\tau/2$.

## All orders and a quantitative truncation

For every fixed unit as above there are coefficients $a_j(\alpha)$ and a constant $B_\alpha$ with the following bounds. For $R\ge2$,
```math
 |a_R(\alpha)|\le [B_\alpha\ln(2R)]^R,\qquad
 \left|v_\alpha(\tau)-\sum_{j=1}^R a_j(\alpha)\tau^j\right|
          \le 4[B_\alpha\tau\ln(2R)]^{R+1}
          \quad\text{if }B_\alpha\tau\ln(2R)\le1/2 .
```
Thus at each fixed order its coefficient is determined entirely by local replacements using at most that many original terms. Choosing $R=\lfloor\exp(1/(4B_\alpha\tau))\rfloor$ gives an error at most $\exp[-\exp(c_\alpha/\tau)]$ for all sufficiently small $\tau>0$ and some $c_\alpha>0$. This is a bound for finite truncations of the asymptotic expansion.

To prove it, before cancelling any opposite copies form a hypergraph on the separately labeled occurrences of an input word. Add an edge for each group of $r$ input occurrences admitting a replacement by $l<r$ terms when the signed equality is itself an inclusion-minimal zero sum. Include the formal edge of two opposite occurrences at the same site with replacement length zero. Give the edge weight $r-l$, taking the best available weight when several such replacements exist. The original distance is the total number of occurrences minus the maximum total edge weight of a disjoint matching. Indeed any matching gives actual replacements, while decomposing an equality with a shortest word gives a matching of all its positive-saving components; a negative-saving component would contradict shortestness. All possible replacements use the given $n$ generators.

Restrict to edges with at most $R$ original occurrences. The expected error in distance per site under Poissonization is at most $2(C'_\alpha\tau)^{R+1}$ provided $C'_\alpha\tau\le1/2$. This follows by the same bound on the expected weights of *all* larger occurrences as in the preceding section, increasing $C'_\alpha$ to absorb $r$, the choices of arity and the number of templates. Denote the truncated distance on a multiset $M$ by $g_R(M)$.

At finite $n$ expand the normalized Poisson expectation using inclusion and exclusion. Its coefficient of $\tau^j$ is
```math
 \frac{1}{n\,2^j j!}
    \sum_{b_1,\ldots,b_j}
       \sum_{I\subseteq[1,j]}(-1)^{j-|I|}
                     g_R(\{b_i:i\in I\}_{\mathrm{multi}}),
```
where $b_i$ range over the $2n$ signed labels. This is the power series of the ordinary Poisson expectation: multiply the exponential generating series for a prescribed number of draws by $e^{-n\tau}$. At fixed $n$ it converges absolutely for all complex $\tau$ since $0\le g_R(M)\le |M|$.

The inner sum is bounded in absolute value by $j2^j$, and for $j\ge2$ vanishes unless the hypergraph induced on the $j$ occurrences is connected. If disconnected, the truncated distance adds over its components for every subset of those occurrences, so the mixed difference cancels. Each connected configuration has exponent span at most $C(1+d/H)j\ln(2R)$. To see this, replace each edge by the closed interval from its smallest to largest input exponent. A nonformal edge with $r$ inputs has length at most $2r(d/H)\ln(2r)$ by the primitive gap bound. A formal one has length zero. When the hypergraph is connected these intervals cover the full span. From a finite interval cover of an interval choose a minimal subcover; no point belongs to the interiors or endpoints of three chosen intervals, since one of those three would be covered by the two with extreme endpoints. The sum of the sizes of the chosen edges is therefore at most $2j$. This proves the span bound, also when several labels coincide.

Fix the least exponent. On this span the number of unordered multisets of $j$ signed labels is at most $[C(1+d/H)\ln(2R)]^j$ by weak compositions. In the ordered sum each has multiplicity at most $j!$. There are at most $n$ least exponents. Absorbing $j$ into the base bounds the coefficients for **all** $j$ by $[B_\alpha\ln(2R)]^j$, uniformly in $n$. For each fixed $R,j$ the normalized coefficients converge as $n$ increases: only finitely many signed patterns occur after translation, and any edge and its witnessing replacement have total exponent span bounded by $2R(d/H)\ln(2R)$ unless formal. Thus all translates off a fixed boundary strip have the same finite hypergraph. For $j\le R$ increasing $R$ further does not change the coefficient; call this stable value $a_j(\alpha)$. The geometric majorant bounds the uniform tail of the truncated Poisson series, and the preceding real-probability estimate bounds the gap to the ordinary distance. Taking $n\to\infty$ proves the inequalities after increasing $B_\alpha$.

## What bounded-order information can distinguish uniformly

For each fixed $j$, the coefficients $a_j(\alpha)$ range over a finite subset of $(2^j j!)^{-1}\mathbb Z$ independent of the unit. In fact $|a_j(\alpha)|\le\exp(Cj^6\ln(2j))$ for an absolute $C$. The same bound holds directly for the order-$`j`$ coefficient of the finite Poissonized expected distance divided by $n$, on every prime power list with $n\le C_0\ln p$ and multiplicative order at least $n$, with $C$ depending only on $C_0$.

Indeed, fix a signed generator in a nonformal primitive relation on at most $2j$ terms. Dividing by its power turns the rest into a nondegenerate representation of $1$ or $-1$. There are at most $\exp(Cj^5\ln(2j))$ ordered choices, including signs and repeated exponents, by the prescribed-sum estimate. A formal opposite pair gives only one possibility. For a connected configuration on $j$ occurrences, specify one root and grow a sequence of at most $j-1$ overlapping edges, always adding at least one new vertex. Each new edge meets an existing occurrence. There are at most $j$ choices of this anchor and at most $2^{2j}$ ways to choose its input terms from a prescribed primitive representation. Even allowing arbitrary repeated copies of the same label the resulting normalized configurations number at most $\exp(Cj^6\ln(2j))$ after enlarging $C$. In the prime group allow $2n$ choices of the root, canceled up to a factor of two by the normalization. In the native limit each finite oriented relative configuration has $n+O(1)$ translates, proving the denominator statement using the coefficient formula. [Uniform prescribed-sum bound with repeated exponents, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md) · [Characteristic-zero unit equation theorem](https://doi.org/10.1215/00127094-2009-056)

At fixed source, counting the native lattice points in the product of conjugate boxes gives $K_n\le O_\alpha(n^d M(\alpha)^n)$ for its binary support. Indeed all coordinates have magnitude at most $n\max(1,|z|)^{n-1}$, and the order is a lattice of fixed covolume in the real embedding space. At all large reducing primes this upper bound still holds. For the lazy power walk $P^s(0,0)\ge P^n(0,0)\ge1/K_n$ for $s\le n$, by nonnegativity of the lazy Fourier eigenvalues and the original return comparison. Bounded differences at time $s$ bounds its mean distance above by $\sqrt{2s\ln K_n}$. Coupling the number of nonholding jumps at time $2\tau n$ to $\lfloor\tau n\rfloor$ costs $O(1+\sqrt{\tau n})$ in expected distance. Consequently $v_\alpha(\tau)\le 2\sqrt{\tau H}$ for $0<\tau\le1/2$. Subadditivity in the clock parameter gives $v_\alpha(\tau)\le C_\tau\sqrt H$ for every fixed $\tau>0$. If a family with $H\to0$ exists, its curves therefore tend pointwise to zero on positive clock proportions, even on a subsequence where the exact coefficients eventually stabilize at every fixed order and $a_1=1$. This does not provide such a family. [Return and distance comparison](distance-travelled-by-the-random-walk-on-the-original-power-generators.md)

There is a corresponding statement about actual optimal paths at the original prime. Write $u=\ln(2K_n)/n$, let $u\to0$, and set $\tau=\sqrt u$. Give each signed generator an independent Poisson count of mean $\tau/2$. Then, in probability, the shortest length is $o(\tau n)$, while the distance calculated by the matching that permits at most
```math
               R=\left\lfloor c\left(
                 \frac{\ln(1/\tau)}{\ln(2+\ln(1/\tau))}
                 \right)^{1/4}\right\rfloor
```
original occurrences per saving component is $(1-o(1))\tau n$, for a sufficiently small absolute $c$. This counts disjoint replacements of the original occurrences. Thus, in every decomposition of a shortest representation into minimal relations, all but $o(\tau n)$ original occurrences must belong to components larger than $R$, in probability.

For the proof, couple the Poisson walk to a lazy walk of $\lfloor2\tau n\rfloor$ clock steps with the same sequence of nonholding jumps. The expected discrepancy in their numbers of jumps is $O(1+\sqrt{\tau n})$. The return bound just used gives an expected true distance of $O(n\sqrt{\tau u}+1+\sqrt{n\tau})=o(\tau n)$. For a fixed $r$, the preceding unit equation estimate bounds the number of improving patterns, including all possible replacement lengths below $r$ and with one of their sites anchored, by $\exp(Cr^5\ln(2r))$. Summing all possible savings with $2\le r\le R$ bounds their expectation by $n\sum_{r=2}^R\exp(Cr^5\ln(2r))\tau^r=O(n\tau^2)$. Here treat $r=2$ separately and take $c$ small enough that for $3\le r\le R$ the factor before $\tau^r$ is at most $\tau^{-(r-1)/2}$. There is no single-step saving. The original sample has $(1+o(1))\tau n$ occurrences in probability, and Markov's inequality gives the claim for the truncated distance. In any component the original mass is its replacement length plus its saving. The total replacement length is $o(\tau n)$; all components of size at most $R$ have $o(\tau n)$ total savings by the same uniform pattern bound.

## A signed Laplacian moment at the original prime

The third coefficient also evaluates an exact spectral statistic at finite $n$. On the original graph write $d_0(x)$ for the distance from zero, $\widehat d_0(h)=p^{-1}\sum_x d_0(x)e^{-2\pi i hx/p}$ and
```math
                   L(h)=1-\frac1n\sum_{j=0}^{n-1}\cos(2\pi h y^j/p).
```
The quantity $T=n^2\sum_{h\ne0}\widehat d_0(h)L(h)^3$ is real. At every sufficiently large reducing prime of Lehmer's number and each of its reducing roots one has
```math
                   T=\frac{177}{2}-\frac{1410}{n}.
```
At every sufficiently small-support high-order mark the exact value is $T=-3/2$. More explicitly there is an absolute $\delta>0$ such that at every sufficiently large prime, at all marks of order at least $(\log_2p)^2$, observing $T\ne-3/2$ certifies $K_n(y)\ge p^\delta$. The exceptional value itself gives no upper bound on support.

Indeed the Poissonized walk has Fourier transform $e^{-n\tau L(h)}$. Its finite normalized distance therefore has cubic coefficient $-T/6$. The free distance has coefficient $1/4$ since $f(\tau)=\tau-\tau^2/2+\tau^3/4+O(\tau^4)$, by conditioning on zero through three Poisson draws. If every word input of length at most three has its freely cancelled distance, the finite cubic coefficient agrees exactly. This applies at small-support marks by the coefficient one-norm five exclusion above. For the Lehmer root all two-step distances agree with the free ones. Each of the six five-term shapes gives twenty oriented input triples before translation, and these are all distinct. Its exponent width $w$ permits $n-w$ translates for which the input and its necessary replacement are both present. The signed pair representing a reducible triple is unique, by the absence of a nonformal four-term relation. Hence a boundary translate with the replacement outside the window gives no shortcut. Summing the six widths gives $19+15+19+14+15+12=94$. Thus exactly $120n-1880$ oriented triples save one step, each appearing with cubic coefficient $1/8$ in the unnormalized expectation. The normalized cubic coefficient is $1/4-(120n-1880)/(8n)$ as asserted.

An exact finite example is $p=67038055501$, $y=12$, $n=35$ and $\mathrm{ord}_p(12)=16759513875$. Counting distances for the $70^2$ ordered two-step and $70^3$ ordered three-step words gives $T=675/14$. This uses $T=n^2(-3+3\mathbb E D_2-\mathbb E D_3)$ from expanding the third Laplacian power. In particular $T>0$ in this example and at every sufficiently large reduction of the source, so some nonzero frequency has $\widehat d_0(h)>0$. A conditionally negative definite translation-invariant distance has $\widehat d_0(h)\le0$ for all nontrivial $h$, as follows by testing its quadratic form on the character. Thus these actual word metrics rule out a nonnegative spectral representation of their mean distance with weights $-\widehat d_0(h)$ at all nonzero modes.
