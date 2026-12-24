# A growing exponent for signed returns at every prime

Take an odd prime $p>2^{n-1}$ and $x$ of order at least $n$ modulo $p$. Write $d$ for the largest number of positions in $[0,n)$ on which all binary sums of the powers are distinct. Set $\delta=d/n$. Use the two finite quantities

~~~math
 \begin{aligned}
  g(x)&=\min\left\{\sum_{j\lt n}|m_j|:
       m\in\mathbb Z^n\setminus\{0\},\quad \sum_{j\lt n}m_j x^j=0\bmod p\right\},
  \\ Z_x(z)&=\sum_{\substack{v\in\{0,\pm1\}^n\\ \sum_j v_j x^j=0\bmod p}}
                         z^{|\mathrm{supp}\,v|}.
 \end{aligned}
~~~

**Theorem.** There is an absolute constant $C$ such that for every integer $a\ge2$, on putting $`W_a=(Ca)^{Ca}`$,

~~~math
     \boxed{\quad 0\lt\lambda\le1/W_a,\quad [g(x)>W_a\ \text{or}\ \delta^5\le\lambda^a]
           \quad\Longrightarrow\quad
            \ln Z_x(\lambda\delta)\le d\lambda^a .\quad}             \tag{1}
~~~

In particular, put $L=\ln(1/\lambda)$. For sufficiently large $L$ and either $g(x)\ge1/\lambda$ or $\ln(1/\delta)\ge L^2/\ln L$,

~~~math
           \ln Z_x(\lambda\delta)
                \le d\exp\left(-c\, L^2/\ln L\right).                \tag{2}
~~~

Take $a=\lfloor c L/\ln L\rfloor$ for a sufficiently small absolute $c>0$. More generally when $\min(L,\ln g(x))$ is sufficiently large, one can use it in place of $L$ in the choice of $a$. The estimate tracks the growing exponent and the actual size of coefficients one must exclude. The second case applies to **every** multiplier at sufficiently small rank relative to the activity, even when there are short relations. We give the corresponding statement for random subsets below.

The reason we can iterate with an absolute cost is to put one random nonzero multiplier at each occupied site. When bounding a lattice rank we need a larger digit alphabet. We absorb this alphabet into the distribution of the multiplier. The next step still has one cosine per occupied site.

## Counting with random multipliers

For any law $\mu$ on $`\mathbb F_p^\times`$, let $`Z_\mu(z)`$ be the expectation of the signed count after replacing $x^j$ by $`b_jx^j`$, with the $`b_j`$ independent of law $\mu$. Write $`Z_J(u)`$ for the signed count on a particular set $J$ of occupied positions with particular multipliers, and

~~~math
                  P_\mu(v)=d^{-1}\ln Z_\mu(v\delta).
~~~

We always have $`0\le P_\mu(v)\le 2v`$ for $v\ge0$. Fix $a,\lambda$ as in (1). Set

~~~math
    u=\lambda^{1/(32a)},\qquad T=128 a^2,\qquad
           D=32a,\qquad q=16a.
~~~

The constant $C$ in (1) will be chosen large compared to all absolute constants below. We use independent positions with occupancy probability $r=2v\delta/u$, each occupied position receiving an independent mark of law $\mu$. Throughout we use $`0<v\le\lambda^{3/4}`$, so $r\le1/4$. Then

~~~math
                       dP_\mu(v)\le\mathbb E_r\ln Z_J(u).             \tag{3}
~~~

Indeed $`Z_\mu(v\delta)=\mathbb E_{r/2} Z_J(u)`$. Tilt this last law by $`Z_J(u)`$. The expectation of $`\ln Z_J(u)`$ under the tilt is at least the log of the original expectation by convexity of $z\ln z$. With all other positions fixed, multiplying the count on them by the factor for a new mark $b$ increases it by a ratio in $[1,1+2u]$. The lower bound follows by inclusion, the upper bound by averaging the product of nonnegative factors $`1+2u\cos(2\pi y b_jx^j/p)`$ at uniform $y$ modulo $p$. Thus the tilted conditional probability of each given mark $b$ is at most $(1+2u)r\mu(b)/2\le r\mu(b)$. This bound survives conditioning just on the earlier sites. We can couple sequentially with the density $r$ process, retaining every mark already present in the tilted outcome. Monotonicity gives (3).

## Paying for exceptional positions

For each realization take $`\Lambda_J`$ to be the lattice of integer relations on its marked labels. Minimize

~~~math
               \ln\det M+A(|J|-\mathrm{rank}\,M)
                  \qquad(M\subseteq\Lambda_J)
~~~

over sublattices, with Euclidean covolume, taking greatest rank in ties. Write $`l=\mathrm{rank}\,M`$, $\Pi$ for the orthogonal projection off its span. Choose $`e^A=C_0\sqrt T`$ with a sufficiently large absolute $`C_0`$.

We use two facts from the [rank and projection estimates](near-cubic-pressure-for-every-fixed-digit-alphabet.md#bounding-the-sampled-rank-using-a-larger-fixed-alphabet). Here are their parameter dependences.

* Since $\det M\le e^{Al}$, there are at least $e^l$ vectors of $M$ in $[-B,B]^J$ for $`B=\lceil C_1 e^A\rceil`$ with $`C_1`$ absolute. Indeed the section of the unit cube by the span has volume at least $e^{-O(l)}$ by the Gaussian rounding argument there. Dilate by $B/2$, average the point count over translates modulo $M$ and subtract one point from the others.
* If $M$ is saturated in $\mathbb Z^J$, restricting the signed count to $M$ costs at most $`O(|J|u^T)`$ in its logarithm. In the [projection estimate](near-cubic-pressure-for-every-fixed-digit-alphabet.md#projection-and-insertion-with-several-digits) the cost is at most twice the log of the sum over $`y\in\Pi\Lambda_J`$ of $`e^{-c\ln(1/u)\|y\|^2}`$ with absolute $c>0$, since the alphabet is always $0,\pm1$. The lattice $`e^{-A}\Pi\Lambda_J`$ is weakly stable by minimality. The [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) therefore bounds this cost by $`-2|J|\ln(1-u^{c' e^{2A}})`$ with absolute $c'>0$, as required.

Let $\mu'$ be the law of $kb$ modulo $p$, with $b$ of law $\mu$ and $k$ independent uniform on $[1,B]\cap\mathbb Z$. We will have $`B<p`$. By the first fact and the independent sampling,

~~~math
          \mathbb E_r l\le\ln\mathbb E_r e^l
             \le\ln Z_{\mu'}(Br)=dP_{\mu'}(2Bv/u).                   \tag{4}
~~~

In fact each nonzero integer digit in the box chooses one sign and one of $B$ absolute values. This is why $B=O(a)$ suffices at **every** iteration.

Call $j$ exceptional if $`\Pi_{jj}<1-(10T)^{-2}`$, also calling all sites exceptional when $M$ is nonsaturated. In the latter case the saturation intersects $`\Lambda_J`$ exactly in $M$ by minimality. The index of $M$ in that saturation is then $p$ by the modular map. Thus $Al\ge\ln p\gg n$. In either case the number of exceptional sites is $O(T^2 l)$, using the trace in the saturated case.

Use the [single-cosine insertion and contour argument](all-fixed-powers-after-removing-short-zero-subsums.md#the-rank-and-the-contour-shift) with cutoff $T$. For clarity, in the saturated case use the character torus of $\mathbb Z^J/M$. In the other case use the modular average directly. Insert the factors $e^{4u\cos\theta}$ divided by their constant Fourier coefficient, one at a time. They dominate $1+2u\cos\theta$ coefficientwise for small $u$. The sum of their nonconstant coefficients is $O(u)$, and beyond frequency $T$ the sum is $O(u^T)$ with an absolute constant by Taylor expansion. The log increment is bounded by the weighted sum of the incoming cosine means against the preceding normalized product. These means are nonnegative, and are bounded above by the modular means after adding all other occupied sites, by monotonicity and restriction as in that argument. For restriction, add a common large positive cosine coupling on generators of $`\Lambda_J/M`$. The corresponding normalized kernel converges to Haar measure on the modular subgroup by concentration and subgroup invariance. The preceding product tilts this limit.

For a regular incoming site $i$ use $`w_j=\Pi_{ij}/\Pi_{ii}`$ and $t=T\ln(1/u)$. The rational direction $w$ annihilates $M$ and has $`w_i=1`$. Shifting the contour by $\mathrm i t w$ bounds the incoming mean at positive frequency $k$ by

~~~math
 \exp\left(-k t+4u\sum_{j\ne i}(\cosh(tw_j)-1)\right)
                         \ll u^T .
~~~

Indeed $`\sum_{j\ne i}w_j^2\le 2(10T)^{-2}`$, so the positive error is $O(u^{4/5}\ln^2(1/u))$ uniformly in $T$. This gives, with $E$ the exceptional sites,

~~~math
  \ln Z_J(u)\ll |J|u^T+
           u\sum_{i\in E}\sum_{k=1}^T Q_{J\setminus\{i\}}(k b_i x^i), \tag{5}
~~~

where $`Q_I(c)`$ is the modular mean of $\cos(2\pi yc/p)$ under density proportional to $`\exp(4u\sum_{j\in I}\cos(2\pi y b_jx^j/p))`$.

## The uniform moment at an incoming site

First suppose $`g(x)>W_a`$. Use only laws supported on positive integers at most $B^{4a}$ reduced modulo $p$. Choose $C$ large enough that

~~~math
                       (T+D) B^{4a}\le W_a\lt g(x)\le p.             \tag{6}
~~~

Conditional on any particular incoming site and its mark $`b_i`$, for $1\le k\le T$ the label $`c=k b_i x^i`$ is nonzero. It cannot be represented as a sum of fewer than $D$ signed labels on the other positions, even allowing repeats and different permissible marks at one position. Otherwise collection at each position gives a relation of cost at most $(T+D)B^{4a}$ whose integer coefficient at $i$ is nonzero.

Dominate the marked process off $i$ by independent Bernoulli variables at all pairs $(j,b)$ with $j\ne i$, with probabilities $2r\mu(b)$. Indeed at each $j$ the independent set of marks hits any subset of $\mu$-mass $h$ with probability at least $1-e^{-2rh}\ge rh$. Equivalently, one can first take independent Poisson arrivals of means $2r\mu(b)$, keep the first mark when there is one and thin to total probability $r$, then enlarge the occupancy indicators to probabilities $2r\mu(b)$. Use a uniform random order of arrivals in the first step.

Apply the [character moment bound (1)](character-means-on-all-submasks-at-a-prescribed-word-distance.md#uniform-moments-with-a-local-distance-condition) at density $2r$ and $K=1$. The maximum there includes the original marked process by (6). Since $2ru/\delta=4v$ and $u^D=\lambda$, it gives

~~~math
      \left\|Q_{J\setminus\{i\}}(k b_i x^i)\right\|_{q}
             \le (C_2 a)^{C_2 a}(4v+\lambda)
             \le \lambda^{2/3}.                                      \tag{7}
~~~

Here and below $C$ in (1) is taken sufficiently large. The bound is uniform in the mark and in the number of possible marks.

## Iteration

By (3) and (5) the first error after division by $d$ is $O((r/\delta)u^T)$. For each $k$ use Hölder on masks and occupied positions. Their total mass is $nr$, the exceptional mass is at most $`O(T^2 d P_{\mu'}(2Bv/u))`$ by (4), and the integral of the $q$-th power in (7) is at most $nr\lambda^{2q/3}$. Consequently

~~~math
 \begin{aligned}
 P_\mu(v)
 &\ll (r/\delta)u^T+
      u T^3 \lambda^{2/3}(r/\delta)^{1/q}
                       P_{\mu'}(2Bv/u)^{1-1/q}
 \\ &\le
      \lambda^{3a}+\lambda^{1/2}P_{\mu'}(2Bv/u)^{1-1/q}.
 \end{aligned}                                                       \tag{8}
~~~

In the last line we absorb the absolute implied constant as well, using $u^T=\lambda^{4a}$ and $r/\delta\le 1$.

Start with $`\mu_0`$ concentrated at one and put $`\mu_{j+1}=\mu_j'`$, $`v_j=(2B/u)^j\lambda`$. Through $j=4a$ we have $`v_j\le\lambda^{3/4}`$ since $(2B)^{4a}\le\lambda^{-1/8}$. Every law used satisfies (6). Starting at $`P_{\mu_{4a}}(v_{4a})\le2v_{4a}\le1`$, backward induction gives

~~~math
             P_{\mu_j}(v_j)\le\lambda^{(4a-j)/4}.
~~~

Indeed the loss on an exponent at most $a$ from the power $1-1/q$ is at most $1/16$, leaving more than $1/4$ gain after absorbing the first term. This proves (1) under the first alternative.

## Separating the short returns

Here we prove the second alternative of (1) in a more general form. For an integer $k\ge 2$ let $`R_k(z)`$ count signed returns, including the empty word, **without any nonempty returning subword of size below $k$**. A subword keeps the original signs. There is an absolute $`C_9`$ such that for integers $a\ge k$,

~~~math
 \boxed{\quad \delta^{k-1}\le\lambda^a,\quad
    0\lt\lambda\le (C_9 a)^{-C_9 k^2 a}
          \quad\Longrightarrow\quad
                    \ln R_k(\lambda\delta)\le d\lambda^a .\quad}     \tag{9}
~~~

For sufficiently small $\delta$, $`R_6=Z_x`$ by the [signed short exclusions](all-fixed-powers-after-removing-short-zero-subsums.md#short-exclusions-and-root-moments). Thus (9) proves the second case of (1) for $a\ge6$ after increasing $C$. For $`2\le a<6`$ use the [fixed sixth-power bound](all-fixed-powers-after-removing-short-zero-subsums.md) and decrease the permitted activity to absorb its constant.

To prove (9) set $A=2a$, $\rho=\sqrt\lambda$. Use the parameters $T,D,q,B$ from the iteration with $A,\rho$ in place of $a,\lambda$. Write

~~~math
               W=(T+D)B^{4A},\qquad \ln W=O(a\ln(2a)).
~~~

We can take $`C_9`$ large enough that $p>W$ since $n\ge1/\delta\ge\lambda^{-a/(k-1)}$. Throughout the proof any factor $W^{O(k^2)}$ with an absolute implied constant can be bounded by $\rho^{-\epsilon}$ for any prescribed fixed $\epsilon>0$ by choosing $`C_9`$ sufficiently large in advance.

### A list with no short integer equation

Take any sublist of the $n$ positions with labels $`c_jx^j`$, where $`c_j\ne0`$ takes at most $`M\le W^{C_{10} k}`$ distinct values, with $`C_{10}`$ an absolute constant to be fixed below. Suppose there is no nontrivial integer relation on fewer than $k$ distinct positions with coefficient one-norm at most $W$. We claim that its full signed count $`Z_{\rm list}`$ satisfies

~~~math
                 \ln Z_{\rm list}(\rho\delta)
                         \le \tfrac12 d\rho^A.                        \tag{10}
~~~

Use (3)–(8), multiplying each fixed $`c_j`$ by the independent random mark at position $j$. All the arguments through (5) are unchanged, using $nr$ as an upper bound for the expected number of occupied positions. At each stage the actual marks have site-dependent laws dominated by $M$ times a single probability law $\nu$, the uniform mixture of the distributions of $cb$ for the $M$ possible $c$ and the current random multiplier $b$.

With the incoming position $i$, mark and frequency $1\le m\le T$ fixed, write $`c=m b_i c_i x^i`$. Call the outcome bad if $c$ has a representation by fewer than $D$ signed terms on the other occupied positions. In (7) multiply the mean by the indicator of a good outcome. The submask form of the [character estimate](character-means-on-all-submasks-at-a-prescribed-word-distance.md#uniform-moments-with-a-local-distance-condition) still gives (7) with $\rho$ in place of $\lambda$. Indeed use the dominating mask of density $2Mr$ and law $\nu$ as in the Poisson coupling above. The maximum includes the actual list on good outcomes even if the dominating mask has extra representations. Its moment costs at most

~~~math
       (C_2 A)^{C_2 A}(4M v+\rho)\le \rho^{2/3},
                       \qquad v\le\rho^{3/4}.
~~~

On bad outcomes take a shortest representation and group the repetitions into $h$ distinct positions with signed coefficients $`1\le |m_j|\le D`$. There is no nonempty vanishing subsum. Together with the incoming position they give an integer equation of cost at most $W$ on the fixed list, because each random multiplier has a representative between one and $B^{4A}$. Thus $h\ge k-1$.

Fix the ordered coefficients and the actual marks first. By the [balanced assignment bound (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) with one fixed term there are at most $`(2h+2)^{C_{11} h}`$ ordered position tuples. The probability of each tuple with distinct positions and specified marks $`z_j`$ is at most $`(Mr)^h\prod_j\nu(z_j)`$. Summing over the marks gives

~~~math
    \Pr(\mathrm{bad}\mid i,b_i)
           \le\sum_{k-1\le h\lt D}\big((C_{12} A)^{C_{12}} M r\big)^h
           \le W^{O(k^2)}r^{k-1}.
~~~

Use $Q\le1$ in (5) on these outcomes and allow all occupied sites. The added error in (8) is at most

~~~math
          W^{O(k^2)}u r^k/\delta
          \le W^{O(k^2)}\delta^{k-1}\rho^{3k/4-(k-1)/(32A)}
          \le \rho^{A+1}
~~~

since $\delta^{k-1}\le\rho^A$. The backward induction goes through with this error. In fact at the last application the three terms are bounded by $\rho^{3A},\rho^{A+7/16-1/4},\rho^{A+1}$, giving (10).

### Combining positions and counting the choices

We track the costs in the [disjoint symbol construction](all-fixed-powers-after-removing-short-zero-subsums.md#combining-disjoint-symbols). A symbol is a nonempty signed word. Its anchor is its least position $j$. Its type records the signs and offsets from $j$, so its label is $c x^j$ for a constant $c$ fixed by the type. Start with the singletons of a return counted by $`R_k`$. Whenever there is an integer relation on fewer than $k$ remaining symbols of coefficient one-norm at most $W$, take a minimal nonempty subsum and merge its symbols, keeping the original signs. All supports are disjoint. Set aside any union of size at least $k$. All remaining symbols have nonzero labels by the defining restriction on the word, so every merger uses at least two symbols. Stop when no such relation exists. The two resulting collections determine the word.

The number of possible types of a merged symbol with $j$ sites is at most $`W^{C_{10} j}`$, increasing the absolute constant as needed. To verify this, record a rooted ordered tree of mergers, with $j$ signed leaves. Internal vertices have arity at least two and the sum of their arities is at most $2j-2$. There are at most exponentially many trees and leaf signings in $j$ by a traversal. At a vertex with $h$ children and fixed child types, choose the integer coefficients of the equation in at most $(2W)^h$ ways. By the same balanced assignment bound the relative anchors in a minimal equation have at most $(2h)^{O(h)}$ choices. Indeed divide by the first anchor and use differences in $(-n,n)$, splitting each difference range into two intervals of length at most $n$ and absorbing its start into the coefficient. This costs at most $2^{h-1}$ more choices. The relative anchors determine the new type. Multiplication over the tree gives the bound.

Consider the initial signed singletons and all symbols of size below $k$ obtainable by these mergers, retaining only nonzero labels. Use as forbidden edges all pairs with overlapping supports and all minimal integer equations as above. Each symbol has at most $W^{O(k^2)}$ neighbors in these edges. For overlaps, specify a position and the type and offset of a second symbol. For an equation, choose at most $k-1$ further types of size below $k$, the coefficients, and the relative anchors as above. This also proves the bound for a fixed absolute $`C_{10}`$ on the total number of small types used in (10).

There is a random edge-free family $U$ that contains any specified edge-free family $F$ with probability at least $`\eta^{|F|}`$ for some $\eta\ge W^{-O(k^2)}$. Indeed sample independently with probability $1/(2+2\Delta)$ for maximum neighbor count $\Delta$, then delete every symbol in a fully sampled edge. It suffices to sample $F$ and omit its external neighbors. The final small symbols from the merger procedure form such an $F$. Every $U$ has distinct anchors and satisfies the hypotheses of (10).

Fix the symbols set aside, which prescribe a target for the remaining labels. Put $z=\lambda\delta$. Every small symbol with $j$ positions has weight $z^j\le z$. By the containment bound the sum over possible $F$ is at most the expected count on $U$ at activity $z/\eta\le\rho\delta$. Allow both signs on the labels of $U$. The count at any target is at most the count at zero by Fourier inversion with nonnegative factors. Hence (10) bounds this sum by $\exp(d\lambda^a/2)$. Dropping all restrictions on the large symbols costs in the logarithm at most

~~~math
      n\sum_{j\ge k}(W^{C_{10}}z)^j
        \le d\,W^{O(k)}\delta^{k-1}\lambda^k
        \le d\lambda^a/2 .
~~~

This proves (9).

## Ordinary subsets at every prime

Let $I$ be formed by independent retention of each position at probability $b/n$, or be uniform of size $b$ for integer $b$. Write $L(I)$ for the fewest deletions making all binary sums on $I$ distinct. For an absolute $`C_7`$ and sufficiently small $\delta$ put

~~~math
           R=\ln(1/\delta),\qquad
           b=\left\lfloor d\exp(-C_7\sqrt{R\ln R})\right\rfloor .
~~~

Then at every input,

~~~math
          \boxed{\displaystyle
                \ln\mathbb E e^{L(I)}\le d\delta^5.}             \tag{11}
~~~

In particular $\mathbb E L(I)\le d\delta^5$ and
$\Pr(L(I)>d\delta^5+v)\le e^{-v}$ for $v\ge0$. The conclusion also holds at every smaller sample size. It uses no choice of a multiplier or prime subsequence. This is a sample of size $`d\,\delta^{o(1)}`$ with an expected deletion fraction at most $\delta^{5-o(1)}$.

Indeed the [disjoint packing argument](../2026-12-22/the-fraction-of-a-random-set-lost-to-subset-collisions.md#an-exponential-moment-by-packing-relations) gives $`\mathbb E e^{L(I)}\le Z_x(\mathrm e b/n)`$. A maximal family of disjoint returning supports in $I$ has union of size at least $L(I)$, and one signing of its union contributes to the count. A prescribed support of size $k$ is retained with probability at most $(b/n)^k$ for both laws. Set

~~~math
        a=\left\lfloor c_1\sqrt{R/\ln R}\right\rfloor,
                      \qquad \lambda=\delta^{5/a}.
~~~

For large $R$ we have $`a\ln W_a\le5R`$ if $`c_1>0`$ is small enough. For $`C_7>6/c_1`$ we also have $\mathrm e b/n\le\lambda\delta$. Use (1) with $\delta^5=\lambda^a$.

In terms of the log count $`s=n^{-1}\ln|\sum_{j<n}\{0,x^j\}|`$, one may instead take $`b=\lfloor ns\exp(-C_8\sqrt{U\ln U})\rfloor`$ with $U=\ln(1/s)$ and obtain $\ln\mathbb E e^{L(I)}\ll ns^6$. Indeed $\delta\ln 2\le s\le\delta\ln(\mathrm e/\delta)$ by the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum), so $R=U+O(\ln U)$ and a larger absolute $`C_8`$ suffices.

The floor does not affect the sample asymptotic. Indeed the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) provides a marked irreducible factor of degree $f\ll n s^{4/3}$ by (1) there and the trivial upper bound $ns$ for its doubling loss, while its log measure is at least $\ln(2f)/(108 f)$ by the [elementary degree bound (5)](one-base-digit-common-to-all-short-relations.md#frobenius-descent-and-the-sizes-of-the-powers). Thus $ns^{7/3}\gg1$ and $\delta\gg n^{-3/7}/\ln(2n)$ by Sauer. In particular $`d\exp(-C_7\sqrt{R\ln R})\to\infty`$.

### Counting only the extra deletions

In fact at $b=\lfloor d\exp(-\sqrt R\ln R)\rfloor$ we can let $k=\lfloor(\ln R)^{1/4}\rfloor$ for sufficiently large $R$. Write $`L_{<k}(I)`$ for the fewest deletions needed to meet every signed return in $I$ on between one and $k-1$ positions. Then at every prime

~~~math
       \boxed{\displaystyle
                \ln\mathbb E\exp(L(I)-L_{\lt k}(I))
                    \le d\delta^{k-1}.}                              \tag{12}
~~~

Indeed let $a=\lceil 2(k-1)\sqrt R/\ln R\rceil$ and $\lambda=\delta^{(k-1)/a}$. Then $a\ge k$ and $`C_9 k^2 a\ln(C_9 a)=O(k^3\sqrt R)=o(\sqrt R\ln R)`$, whereas $\ln(1/\lambda)\sim\frac12\sqrt R\ln R$. Thus $\mathrm e b/n\le\lambda\delta$ and (9) applies. Delete a minimum set for the short returns first. A maximal packing on what remains now gives a word counted by $`R_k`$, still supported on the original random set, of size at least $`L(I)-L_{<k}(I)`$. This proves (12).

## A power of the original multiplier

There is a stronger conclusion at the same prime and length if the multiplier may be replaced by a power. Let $`s_*`$ be the minimum log count per position among powers of the initial multiplier whose orders are at least $n$. Suppose $`s_*`$ is sufficiently small. There is a power $y$ of order at least $n$ with

~~~math
    s_*\le t=\frac1n\ln\left|\sum_{j\lt n}\{0,y^j\}\right|\le 3\sqrt{s_*},
       \qquad g(y)\ge t^{-1/7}.                                      \tag{13}
~~~

Indeed start at a minimizing power and use the [single-digit theorem (2)–(3)](one-base-digit-common-to-all-short-relations.md#at-the-same-prime-and-the-same-length) at a prime between $`s_*^{-1/2}`$ and $`2s_*^{-1/2}`$. Its cost exclusion is at least $`s_*^{-1/7}`$ for small $`s_*`$.

Use $d,\delta,R$ for this new list. Set $b=\lfloor d\exp(-\sqrt R\ln R)\rfloor$. Then for both sampling laws there is an absolute $`c_2>0`$ with

~~~math
     \boxed{\displaystyle
      \ln\mathbb E e^{L(I)}\le d\exp(-c_2 R\ln R).}                   \tag{14}
~~~

Indeed $t\le\delta\ln(\mathrm e/\delta)$ gives $\ln g(y)\ge R/8$ for large $R$. Apply (2) with $L=\sqrt R\ln R-1$ and use the packing bound again. The sample still has size $`d\,\delta^{o(1)}`$ and its expected deletion fraction now falls below **every** fixed positive power of $\delta$.

This yields a test involving just subset counts on a single list. For $n$-bit primes, uniform exponential growth is equivalent to the existence of $A>0$ and $`0<\delta_0<e^{-2}`$ such that whenever $`\delta<\delta_0`$, for a uniform $b$-set with $b$ as in (14),

~~~math
         \mathbb E\big[\,|I|-\max_{J\subseteq I}
                \{|J|:|\sum_{j\in J}\{0,x^j\}|=2^{|J|}\}\,\big]
                                   \ge b\delta^A .                   \tag{15}
~~~

Here the test applies to every $x$ of order at least $n$ using its own $d,\delta$. One can additionally require $g(x)\ge\delta^{-1/8}$. Under uniform growth there are no inputs at sufficiently small $\delta$ by Sauer. Under failure take any sequence with rate tending to zero. Equations (13) and (14) give powers at those same primes with $\delta\to0$ violating (15) for every fixed $A$. The lower bound (15) is open.
