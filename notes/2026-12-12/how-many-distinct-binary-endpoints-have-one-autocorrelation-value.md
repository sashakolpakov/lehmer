# How many distinct binary endpoints have one autocorrelation value?

For a binary word $U$ of width $n$, write $C_U(T)=U(T)U(T^{-1})$. Fix a Salem number $1<\lambda<\sqrt2$, an integer $q\ge1$, and a root $\alpha$ of $T^q-\lambda$. Put $H=\log M(\alpha)$. The field $K=\mathbb Q(\alpha)$ has an involution $\iota$ with $\iota\alpha=\alpha^{-1}$. Indeed, an embedding of $\mathbb Q(\lambda)$ at a neutral conjugate extends to $K$, where the image of $\alpha$ has modulus one. Complex conjugation there sends this generator to its inverse and preserves the generated field. The involution is nontrivial since $\alpha$ is nontorsion. Let $F=K^\iota$.

Write $A_n$ for the distinct width-$`n`$ binary endpoints. For $a\ne0$ let $f_n(a)$ count the $u\in A_n$ with $u\iota(u)=a$. This equation uses the relative field norm, so $C_U(\alpha)$ depends only on $U(\alpha)$. There is an exact maximum
```math
 \lim_{n\to\infty}\frac{\log n}{n}\log\max_a f_n(a)=(\log 2)H .
```
For fixed $0<\theta<1$, put $L_n=\exp(\theta (\log2)nH/\log n)$. Write $T_n$ for the number of $a$ with $f_n(a)\ge L_n$, and $D_n$ for the minimum number of endpoints whose deletion makes every nonzero fiber smaller than $L_n$. Then
```math
 \lim_{n\to\infty}\frac{\log T_n}{n}
 =\lim_{n\to\infty}\frac{\log D_n}{n}=(1-\theta)H.
```
The results hold along every sequence of degree-one prime reductions of this fixed $\alpha$, with $n=\lfloor\log_2 p\rfloor$. The factor paired with $u$ in the original binary set is the reversal $\alpha^{n-1}\iota(u)$. Hence every norm fiber is a family of ordered pairs realizing one ordinary product. The leading coefficient for this particular pairing is exactly half the unrestricted two-factor coefficient. [Unrestricted product fibers at Salem radicals](ordinary-product-fibers-on-radicals-of-small-salem-numbers.md) · [Earlier upper estimate and prime transfer](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md)

## Upper bounds in the fixed field

Each endpoint has $|N_{K/\mathbb Q}u|\le n^{[K:\mathbb Q]}e^{(n-1)H}$. Consequently $\log |N_{F/\mathbb Q}a|\le nH+O_K(\log n)$ at every represented norm. Given its principal ideal $(a)$ in $F$, there are at most $\tau_F((a))$ ideals $(u)$ above it of relative ideal norm $(a)$, where $\tau_F$ counts integral ideal divisors. At a split prime with exponent $e$ there are $e+1$ ways to distribute that exponent. At an inert or ramified prime the exponent is forced if possible. For each candidate ideal of $K$ there are at most $n^{O_K(1)}$ possible generators from the endpoint box. The archimedean log moduli are $O_\alpha(n)$ in absolute value, by the upper word bounds and the nonzero integral norm. Ratios of generators lie in the fixed unit lattice, with finite torsion. The same polynomial bound holds for represented $a$ generating any prescribed ideal of $F$. [Unit theorem and ideal norms](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

At fixed $F$, ideals of norm at most $e^B$ have $\log\tau_F\le(\log2+o(1))B/\log B$. For fixed $0<\gamma<1$, at most $\exp((1-\gamma+o(1))B)$ of these ideals satisfy $\log\tau_F\ge\gamma(\log2)B/\log B$. Apply both estimates with $B=nH+O_K(\log n)$ and absorb the polynomial generator costs. The first gives the upper coefficient for the maximum. For the second take $\gamma<\theta$ and then let $\gamma\uparrow\theta$. This gives the upper bound on $T_n$. Deleting all the endpoints in these large fibers costs at most $T_n\max f_n$, giving the same exponential upper rate for $D_n$. [Divisor count and its tail](how-many-ordinary-salem-products-have-many-factorizations.md#counting-ideals-with-many-divisors)

## Binary choices at split primes

Fix $0<\rho<1$ and take $k=\lfloor\rho nH/\log n\rfloor$. Choose $k$ degree-one principal prime ideals $\mathfrak p_i$ of $K$ of norms $O_K(k\log(2k))$, one per orbit of $\iota$, avoiding ramification over $F$. The prime ideal theorem for the principal class supplies these ideals. Higher residue degrees account for at most $O_K(\sqrt X)$ prime ideals below norm $X$. Every remaining degree-one ideal splits over $F$, since its relative residue degree is one and $K/F$ is quadratic. Each conjugate pair consumes at most two candidates. [Landau's theorem in Pollack and Troupe, Theorem 2.1](https://www.pollack-math.net/irreddiv-bams.pdf#page=4)

Choose a generator $a_i$ of each ideal, adjusted by a unit to have logarithmic moduli within $O_K(1)$ of $\log N\mathfrak p_i/[K:\mathbb Q]$ at every place. Independently choose $a_i$ or $\iota(a_i)$ and multiply the chosen generators to obtain $b$. The $2^k$ resulting principal ideals are distinct and every $b$ has exactly the same relative norm. Also
```math
 \log |N_{K/\mathbb Q}b|
   =\sum_i\log N\mathfrak p_i\le(\rho+o(1))nH .
```
The logarithmic moduli at every place lie in an interval of length $O_K(n)$. Partition them into intervals of a sufficiently small fixed width, the arguments at complex places into fixed arcs, and the signs at real places into their two values. One cell contains at least $2^k/n^{O_K(1)}$ choices. Fix a member $b_0$. For the retained $b$, all archimedean components of $b/b_0$ are within any prescribed fixed tolerance of one when the cell sizes are sufficiently small.

## Placing all choices in one binary window

Take the largest odd $m$ with $qm\le n$. The radical binary window gives a full-rank lattice $\Lambda\subset\mathcal O_K$, a fixed nonempty open set $V$ in the archimedean space $K_{\mathbb R}$, and a coordinatewise scaling $E_m$ which divides by $\lambda^m$ at the places above the expanding Salem place and leaves all other places unchanged. Every $v\in\Lambda$ with $E_mv\in V$ belongs to $A_n$. For the weighted archimedean product $\mathcal N(z)=\prod_v |z_v|^{d_v}$, with the usual weights one and two, each fixed $z$ with nonzero components satisfies $\log\mathcal N(E_m^{-1}z)=nH+O_{z,\alpha,q}(1)$. This follows from $[K:\mathbb Q(\lambda)]\log\lambda=qH$. [Construction of the radical window](ordinary-product-fibers-on-radicals-of-small-salem-numbers.md#a-binary-window-in-the-extension-field)

Choose such a $z$ in $V$, and choose an integer $D\ge1$ with $D\mathcal O_K\subset\Lambda$. Put $t=(E_m^{-1}z)/b_0$ componentwise, so $\log\mathcal N(t)\ge(1-\rho-o(1))nH$. There are $\gg_{K,D,\delta}\mathcal N(t)$ different $g\in D\mathcal O_K$ with $|g_v/t_v-1|<\delta$ at every place, for any fixed $\delta>0$. Indeed, write $d=[K:\mathbb Q]$, $R=\mathcal N(t)^{1/d}$. By the unit theorem choose a unit $e$ such that all $|t_v/e_v|$ are between fixed multiples of $R$. Multiplication by $e$ preserves the lattice. The permitted neighborhood of $t/e$ contains a Euclidean ball of radius $c_{K,\delta}R$. A fixed lattice has at least a constant times $R^d$ points in any such translated ball as $R\to\infty$, by tiling with its bounded fundamental domain.

Choose $\delta$ and the preceding cell sizes small enough that products of $z$ with both relative perturbations remain in $V$. Then all $gb$ lie in $A_n$ for every chosen $g$ and retained $b$. For each fixed $g$ these endpoints are distinct and give one relative norm $N_{K/F}(g)N_{K/F}(b_0)$ at least $2^k/n^{O_K(1)}$ times. Letting $\rho\uparrow1$ proves the maximum lower bound.

For the tail take $\theta<\rho<1$. There are $\exp((1-\rho-o(1))nH)$ or more admissible scalars. Their endpoints $gb_0$ are distinct. At most $\exp(O_K(n/\log n))$ such endpoints can share one norm by the upper bound. Thus at least $\exp((1-\rho-o(1))nH)$ different norms have fibers strictly larger than $L_n$. Since these fibers are disjoint, at least one deletion from each is necessary. Taking $\rho\downarrow\theta$ proves both lower rates. The fixed-field prime transfer for the autocorrelation table applies since $H\le\log\lambda<\log2$. [Transfer of both the endpoint and autocorrelation partitions](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md#at-the-original-prime-and-width)

## An entire multiplicative cube for a Salem number

For $q=1$ one can keep every choice of conjugate prime factor. Call $c\prod_{i=1}^k y_i^{\epsilon_i}$, with independent binary digits $\epsilon_i$, a multiplicative cube of rank $k$ if all its $2^k$ values are distinct. Let $k_n$ be the maximum rank of such a cube contained in a single nonzero relative-norm fiber of the ordinary endpoints. Then
```math
                    \lim_{n\to\infty}\frac{\log n}{n}k_n=H .
```
In fact, for each fixed $0<\theta<1$, the number of distinct norms supporting an entire cube of rank at least $\lceil\theta nH/\log n\rceil$ is $\exp((1-\theta)nH+o(n))$. The same statements hold at the prime reductions in the theorem.

Use the same $k$ split pairs with $k=\lfloor\rho nH/\log n\rfloor$. Choose totally positive principal generators $a_i$ by using the identity class in the narrow ideal class group and adjusting by totally positive units. At all neutral places prescribe a fixed negative logarithm less than the negative of a covering radius for those unit logarithms. Split the remaining norm logarithm equally between the two real places. After adjustment the neutral moduli are at most one, and the two real logarithms both equal $(\log N\mathfrak p_i)/2+O_K(1)$. The involution exchanges the real places and acts as complex conjugation at each neutral place. Thus every one of the $2^k$ choices $b$ has neutral moduli at most one. Its two real logarithms equal $B+\Delta_b$ and $B-\Delta_b$, respectively, where $2B$ is independent of the choices, $2B\le(\rho+o(1))nH$, and $|\Delta_b|\le C_0 k$ for a fixed $C_0$.

Set $J=\lceil C_0 k/H\rceil+2$, $m=n-2J$. The reserved $2J$ sites cost $o(n)$ at the fixed source. For one constant $C>H+3$, prescribe the real logarithms of a common multiplier $g$ near
```math
          (m-1+J)H-B-C,\qquad -JH-B-C
```
and its neutral components near $e^{-C}$. Take the target positive in both real places. The weighted log sum of this target vector is $(m-1)H-2B-[K:\mathbb Q]C\ge(1-\rho-o(1))nH$. The preceding lattice count gives $\exp((1-\rho-o(1))nH)$ or more choices of $g\in D\mathcal O_K$ with additive errors at most one in the log moduli and the correct real signs. Here choose $D$ with $D\mathcal O_K\subset\mathbb Z[\lambda]$.

For a particular $b$, choose $j$ nearest to $J+\Delta_b/H$. Then $0\le j\le2J$. The expanding real logarithm of $\lambda^{-j}gb$ after subtracting $(m-1)H$, and its contracting real logarithm without such normalization, both lie between $-C-1-H/2$ and $-C+1+H/2$. The neutral moduli are bounded by one. This order point therefore belongs to $A_m$ by the Salem interior theorem, uniformly over the choices once $m$ is sufficiently large. Translating its binary word by $j$ sites puts $gb$ itself into $A_n$. The allowed shift can differ for each $b$ because the resulting endpoint is always exactly $gb$. [Interior theorem with both real values in a prescribed compact positive interval](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

The full family $gb$ has one relative norm and is a multiplicative cube with directions $\iota(a_i)/a_i$. Its ideal valuations distinguish all $2^k$ points. Thus $\rho\uparrow1$ gives the lower rank limit, and the upper limit follows by comparing $2^{k_n}$ with $\max f_n$. For the count of norms containing cubes use $\rho>\theta$ and vary $g$. For one fixed $b$, the distinct values $gb$ have at most $\exp(O_K(n/\log n))$ instances of any given norm. This proves the lower count on letting $\rho\downarrow\theta$. A cube of the indicated rank automatically gives a fiber of size at least $L_n$, so the upper tail proved above applies. At reducing primes every endpoint and norm comparison transfers, preserving the distinct cube points and their product identities.

## Distinct coefficient profiles in one sample

Choose **any one** binary representative per endpoint. The full Laurent polynomial $C_U(T)$ has at most $n^{1+(\log2)/(2\log\vartheta)}$ width-$`n`$ binary preimages, with $\vartheta$ the plastic number. This follows by assigning the reciprocal partners of the nonreciprocal irreducible factors, using Smyth's measure bound, and accounting for the possible initial monomial shifts. Dividing by this polynomial loss leaves the maximum coefficient $(\log 2)H$ on the $n/\log n$ scale, uniformly over the representative choices. In particular, exponentially many different integer autocorrelation profiles on that scale evaluate to a single sample even after repeated representations of each endpoint have been eliminated. [Formal ambiguity bound](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md#the-ambiguity-in-the-full-autocorrelation)

For a fixed $s>0$ the tail also gives
```math
 \lim_{n\to\infty}\frac1n\log\sum_{a\ne0} f_n(a)^{s\log n}
                  =H\max(1,s\log2).
```
Indeed each threshold supplies the lower rate $H(1-\theta+s\theta\log2)$. For the upper bound divide the normalized logarithms of $f_n$ into intervals of fixed mesh, use the count at the left endpoint and the weight at the right one, then let the mesh decrease to zero. In the first interval the total number of norms is at most $|A_n|\le\exp(nH+O_\alpha(\log n))$ by the archimedean word box. The normalized maximum is at most $1+o(1)$ by the maximum bound. All limits here keep the algebraic source fixed. An absolute positive coefficient at every slow high-order mark remains open.

## A finite fiber requiring four different formal profiles

At width 20, take $p=2^{89}-1$ and $x=73305401628558440997814828$. The sample $C_U(x)=199493867912139053023799760$ occurs at 158 binary words with 48 distinct first endpoints and 26 full integer autocorrelation profiles. For each of these profiles collect the endpoints admitting it. After removing subsets of other such sets, exactly four sets remain. They partition the 48 endpoints and have sizes 10, 10, 14 and 14. Thus even optimally choosing among every binary representation of each endpoint requires four different formal profiles in this fiber. The verifier enumerates the full cube in Gray-code order and computes each lag as the number of occupied pairs at that distance. [Exhaustive finite verifier](verify_arithmetic_autocorrelation_fiber.py)

The same fiber contains a complete rank-five cube of 32 endpoints. Exactly eight vertices lie in each of the four maximal profile sets. In three of the five coordinate directions, all 16 edges cross between these sets. In the other two directions all edges stay within them. Thus 48 of the 80 elementary edges must change the formal autocorrelation, and one can attain exactly 48 by selecting a maximal profile on each class. The verifier also checks that no word representing any of these 48 endpoints has an autocorrelation value outside the stated sample.
