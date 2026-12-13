# How much of the next power block fits inside a randomly thinned prefix

Take the original powers $1,y,\ldots,y^{n-1}$ in $\mathbb F_p^\times$. Write $b$ for the maximum number of these sites with all binary sums distinct. Use a prefix of length $k$ and the following $t$ consecutive sites, with $k+t\le n$. Let $A=4096$, $q=Ab/(k+1)\le1/2$, $1\le t\le1+1/q$, and $q\le\lambda\le1$. Retain each prefix site independently with probability $\lambda$, obtaining $J$, and draw independent fair bits on $J$ with actual endpoint $X$. Put $L=\lfloor\lambda/q\rfloor$.

With probability at least $1-t2^{-L}$ the **ordinary binary sumset of this same thinned prefix** contains the entire translate
$$
 X+\left\{\sum_{s<t} h_s y^{k+s}: h_s\in\mathbb Z,\;
                           \sum_{s<t}|h_s|\le\lfloor L/2\rfloor\right\}.
                                                                            \tag{1}
$$
There is a single coloring of the retained sites on this event such that each requested letter can be implemented by changes within its own color. The list of future sites, signs and repetitions can be chosen after seeing the entire thinned word. If up to $d_0$ further sites are forbidden, the same conclusion holds with radius $\lfloor L/2\rfloor-d_0$. All modifications take place strictly **before every site being requested**. No future digit can serve as a repair for another. The numerical constants can be reduced by using the finite estimate below.

In particular, if $b=o(n)$ and $k\asymp n$, the first $\asymp\lambda k/b$ immediately succeeding bits of the original word have all their subset sums inside this random translate, with probability tending to one provided $\lambda k/b\to\infty$ and enough sites remain. One may let $\lambda\to0$. Taking $\lambda=1$ uses the complete fair prefix exactly as sampled. The number of images in (1) depends on possible coincidences among its signed sums. A uniform positive growth exponent would require a further lower bound on growth or a contradiction to these simultaneous repairs.

## Paying for the excluded suffix

For any site set $I$ write $f(I)$ for the Shannon entropy of the fair binary sum on $I$. Adding a site increases this entropy by the mutual information of its bit with the enlarged endpoint. Adding other independent sites can only reduce that increment by data processing. For a Bernoulli $q$-mask $I$ in $[0,\ell)$ put $G(\ell)=\mathbb E_I f(I)$. Intervals translated in the exponents have the same expected entropy, since multiplying the endpoint by $y$ is a bijection. Thus $G(\ell+1)-G(\ell)$ is nonincreasing by coupling and the preceding data-processing inequality. If $\Delta_I(v)=H(X_I+Bv)-H(X_I)$ for a fresh fair bit $B$, then
$$
 \mathbb E_I\Delta_I(y^\ell)
   =\frac{G(\ell+1)-G(\ell)}q
   \le\frac{G(\ell+1)}{q(\ell+1)}.
$$
For $\ell=k+s$ the event that all $s$ intervening sites $k,\ldots,k+s-1$ are absent has probability $(1-q)^s$. Conditioning on this event leaves precisely a mask from the allowed prefix. The increment is nonnegative, so for that prefix mask $J_0$,
$$
 \mathbb E\Delta_{J_0}(y^{k+s})
 \le \frac{(1-q)^{-s}}{q(k+s+1)}
      \min\{H(Y_n),\; b[1+\ln(1+q(k+s+1)/b)]\}.                     \tag{2}
$$
Here $Y_n$ is the original fair full endpoint. The first bound in the minimum follows by monotonicity in the site set. For the second, the lexicographically least representatives of the support on any $I$ shatter only subsets of at most $b$ sites: otherwise a signed relation on one shattered set lets the larger pattern be replaced in a representative. Sauer's inequality gives $f(I)\le b[1+\ln(1+|I|/b)]$; take expectations and apply Jensen.

For a fixed $J_0$, if $X_{J_0}+v$ is outside its binary support and the new bit is one, observing $X_{J_0}+Bv$ pins that bit. The same happens with a missing $X_{J_0}-v$ and bit zero. Hence the probability that either sign is unavailable from the actual fair word is at most $2\Delta_{J_0}(v)/\ln2$. In (2), $qs\le1$ gives $(1-q)^{-s}\le e^2$ and $q(k+s+1)/b\le A+1/b$. The failure probability for this word and one color is therefore at most $2e^2[1+\ln(A+2)]/(A\ln2)<1/16$.

## One coloring works for all requests

Independently assign each prefix site a label $c\in\{1,\ldots,L\}$ with probability $q$ per color, an unused retained label with probability $\lambda-Lq$, or an erased label with probability $1-\lambda$. Give the retained sites fair bits. The single-color estimate applies to each $c$. For a fixed future target, availability of either signed change is increasing in the indicators that each colored site permits a positive or negative oriented flip. At a single site these oriented indicators are mutually exclusive. They are negatively associated: on its support each increasing function of a subset of the indicators is its value at zero plus a nonnegative linear combination of that subset. Two functions of disjoint coordinates have nonpositive covariance. Independent products preserve this property by conditioning successively on the site vectors. The same covariance inequality holds for pairs of decreasing functions. Consequently the probability that all colors in a specified collection fail the bidirectional test is at most $(1/16)$ raised to its size.

A union bound over color subsets shows that at least half the colors succeed for the target except with probability at most $2^L(1/16)^{L/2}=2^{-L}$. A second union bound covers all $t$ future sites. For a requested list, assign each signed letter a different successful color, greedily. Forbidden sites can remove at most one color each. Applying each change to the original fair word inside its assigned color realizes (1). Averaging over the auxiliary coloring gives the probability statement for $J$ and its actual fair word.

The [previous common-reserve theorem](a-whole-ball-of-signed-power-sums-inside-one-original-binary-reserve.md) allows an adaptive pool of interior sites and can impose lower bounds on the number of flips. The [prescribed-site version](how-many-prescribed-bits-can-all-be-changed-at-most-fair-endpoints.md) supplies many disjoint modifications for designated target bits. Estimate (2) permits requiring the entire common reserve to end at a predetermined time before an entire following block, with arbitrary thinning. The factor $(1-q)^{-s}$ records precisely what was spent to impose that constraint.

## A count of primitive representations avoiding a prescribed gap and deletions

Let $D\subset[0,k)$ be any forbidden set, take $s\ge0$ with $k+s<n$, and write $f=|D|$. Let $N_w$ count signed representations of $y^{k+s}$ using exactly $w$ different sites of $[0,k)\setminus D$ with no nonempty vanishing subsum among their terms. For every $0<q<1$,
$$
 \sum_{w\ge1}N_w(q/2)^w\ge
 1-\frac{(1-q)^{-(s+f)}H(Y_{k+s+1})}{q(k+s+1)\ln2}.                 \tag{3}
$$
Condition the mask on deleting both the gap and $D$ in (2). For a single requested sign, symmetry by global bit complementation makes its failure probability at most the expected entropy increment divided by $\ln2$. A successful shift of the thinned fair word supplies a signed representation aligned with its available flips. Removing any nonempty vanishing subsum preserves this alignment and gives a primitive representation. A given such representation is present with the required orientations with probability $(q/2)^w$. A union bound proves (3).

Suppose $n=\lfloor\log_2p\rfloor$, $\operatorname{ord}(y)\ge n$, $k\asymp n$, and $H=H(Y_n)=o(k)$. At every prescribed target and forbidden set with $s+f=o(k/H)$ and $k+s<n$,
$$
 \liminf\,\frac{H}{k}\max_{w\ge1}N_w^{1/w}\ \ge\ 2\ln2.              \tag{4}
$$
The assertion is uniform in marks, targets and deletion sets in the indicated sequential sense. Indeed fix $a>1/\ln2$ and take $q=aH/k$. The right side of (3) stays bounded below by a positive constant. For each fixed $w$, the number of nondegenerate representations at the prescribed target is bounded solely in terms of $w$ at the indicated widths and orders, by the [prescribed-sum theorem for geometric powers](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers). In particular every bounded set of weights contributes $o(1)$ to the left of (3). If $(q/2)\max_w N_w^{1/w}\le1-\epsilon$ along a subsequence, all larger weights have an arbitrarily small total contribution by summing a geometric series. This contradicts (3). Let $a\downarrow1/\ln2$ to get (4). With $s+f\le c k/H$ one can use any $a>0$ satisfying $e^{ac}<a\ln2$, obtaining $2/a$ on the right of (4). Such choices exist for $c<(\ln2)/e$. This count concerns representations with the specific future tip, none of the intervening sites, and all the prescribed deletions.

Exact enumeration over the binary masks and fair words checked prefix pinning and the unrelaxed $G(k+s+1)$ bound in (2) in 864 cases at primes 5, 7, 11 and 13 for every nonzero multiplier, $k=3,4,5$, $s=0,1,2$ and $q=1/4,1/2,3/4$. The mask and failure probabilities were rational; Shannon entropies were evaluated numerically.
