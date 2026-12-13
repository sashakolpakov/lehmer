# The full short-ratio walk and smooth prime ideals

Fix a Salem number $1<\lambda<\sqrt2$, put $K=\mathbb Q(\lambda)$, $d=[K:\mathbb Q]$, and $H=\log\lambda$. Let $A_j$ consist of the nonzero ordinary subset sums of the first $j$ powers of $\lambda$. Fix $C>0$, take $m=\lfloor C\log n\rfloor$ and form $D_m=A_m/A_m$, with one copy of each distinct ratio, including 1. Give every ratio equal probability. Let $\rho_{n,m}$ be the top eigenvalue of this multiplicative averaging operator on $A_n$, killing a step that leaves $A_n$.

For $y\in D_m$, write its principal fractional ideal as $I_y/J_y$ with coprime integral ideals. Write $s_n(D_m)$ for the fraction of $y$ for which every prime ideal dividing $I_yJ_y$ has norm at most $n$. Then
```math
             \rho_{n,m}=s_n(D_m)+O_{K,C}(1/\log n).
```
This also gives the top eigenvalue at all sufficiently large degree-one prime reductions at the natural width $n=\lfloor\log_2p\rfloor$, using the smooth fraction of the corresponding uniquely lifted ratios. In particular,
```math
   \rho_{n,m}\to1\quad(CH\le1),\qquad
   0<\liminf_n\rho_{n,m}\le\limsup_n\rho_{n,m}<1
                         \quad(CH>1).
```
At the boundary one has
```math
       1-\rho_{n,m}=(1+o(1))(1-s_n(D_m))
                      \asymp_K \frac{\log\log n}{\log n}
                                  \qquad(CH=1).
```
The boundary case is specific to the uniform law on *all* distinct short ratios. At $CH=1$ the minimum top eigenvalue over symmetric step laws on these same ratios tends to zero. [Worst symmetric walk and its transition](simultaneous-invariance-under-every-ratio-of-short-ordinary-words.md)

## Counting ratios with a prescribed prime divisor

Put $X=\lambda^{m-1}m^{d-2}$. Dividing all short endpoints by one totally positive maximal-order unit gives integral points in a real and complex product box of radii $O_K(X^{1/d})$. The binary interior also contains the images, under one common nonzero scalar, of *all* maximal-order points in a smaller product box $\mathcal B$ of side lengths comparable to $X^{1/d}$. The scalar absorbs a fixed conductor integer. We take the smaller box with all coordinate moduli bounded above and below by fixed positive multiples of $X^{1/d}$. Uniformly, $|A_m|\asymp_K X$. [Binary boxes, balancing and the primitive sieve](fixed-moments-of-the-number-of-ordinary-salem-factorizations.md#the-archimedean-window)

There are $\gg_K X^2$ pairs of relatively prime elements in $\mathcal B^2$, where coprimality means coprime principal ideals. Indeed impose coprimality first at the primes of norm at most a fixed $Z$, using the Chinese remainder theorem and box lattice counts. The density is a product of $1-(N\mathfrak p)^{-2}$, bounded below independently of $Z$. An ideal of norm $q$ has $O_K(1+X/q)$ points in the outer box, by norm separation and ball packing. For a prime dividing a nonzero element there $q\le O_K(X)$, so the bound is $O_K(X/q)$. The fraction of pairs lost to larger common primes is $O_K(\sum_{N\mathfrak p>Z}(N\mathfrak p)^{-2})$ and tends to zero. Two primitive pairs giving the same ratio differ by a common unit, and the annular box bounds all log moduli of such a unit by constants. This gives bounded multiplicity. Thus $|D_m|\asymp_K X^2$, including the trivial upper bound from $|A_m|$. If a prime of norm $q$ divides $J_y$, every integral endpoint denominator realizing $y$ is divisible by it, also after common unit normalization. Counting the other endpoint freely gives
```math
   \#\{y\in D_m:\mathfrak p\mid J_y\}/|D_m|\ll_K 1/q .
```
The same argument applies to $I_y$.

The same packing estimate holds at every power $\mathfrak p^j$: if this power divides the numerator or denominator ideal of a uniform ratio $y\in D_m$ its probability is $O_K(q^{-j})$. Consequently
```math
                     \mathbb E_{y\in D_m}|v_\mathfrak p(y)|^2\ll_K 1/q
```
by summing $(2j-1)q^{-j}$.

## Steps with large denominator primes

For $Q\ge n$, let $B_Q$ be the part of the averaging matrix consisting of directions $y$ whose reduced denominator has a prime with norm in $(Q,2Q]$. Retain the original common weight $1/|D_m|$. A step from an endpoint $u$ can stay at an integral endpoint only if $J_y\mid(u)$. Since $\log |Nu|\le nH+O_K(\log n)$, the row can use only $O_K(n/\log Q)$ such denominator primes. Counting directions prime by prime gives total row weight $O_K(n/(Q\log Q))$. Every column has total weight at most the fraction of these directions in the whole walk, which is $O_K(1/\log Q)$ by the dyadic prime ideal bound. The Schur norm estimate therefore gives
```math
                 \|B_Q\|_{2\to2}\ll_K
                      \frac{\sqrt{n/Q}}{\log Q}.
```
Sum over $Q=2^j n$, $j\ge0$. Steps with a large numerator prime satisfy the same bound by transposition. The matrix of all nonsmooth steps is dominated entrywise by the sum of these nonnegative pieces. Its operator norm is $O_K(1/\log n)$, while the smooth part has operator norm at most its original fraction of $D_m$. This proves the claimed upper estimate.

## One vector for the smooth part of the uniform law

Fix a sufficiently small constant $\epsilon>0$ depending on the field and put $Y=\epsilon n$. Only $O_{K,\epsilon}(1/\log n)$ of the ratios have a prime divisor of $I_yJ_y$ in $(Y,n]$, by the same dyadic count over a fixed number of intervals. It suffices for the lower bound to use those supported at primes of norm at most $Y$. Their total signed valuation budget obeys
```math
        \sum_\mathfrak p |v_\mathfrak p(y)|\log N\mathfrak p
                 \le 2\log(O_K(X))=O_{K,C}(\log n).
```
Their archimedean log moduli are $O_{K,C}(\log n)$ by the ordinary word bounds and nonzero integral norms of their numerator and denominator. They are positive at both real places.

Here are details that give one vector for all such directions. Choose independent ideal exponents distributed according to the squares of the normalized first Dirichlet sine vectors on $0,\ldots,L_\mathfrak p$, with $L_\mathfrak p=\lfloor(Y/N\mathfrak p)^{1/2}\rfloor\ge1$ for primes of norm at most $Y$. The resulting integral ideal $I$ always has $\log NI\le O_K(Y)$: group the primes in dyadic intervals below $Y$ and use $\sum_{N\mathfrak p\le t}\log N\mathfrak p\ll_K t$. For each narrow ideal class choose a fixed integral ideal in its inverse class. Choose a totally positive generator $b(I)$ for the product of $I$ with this correction, balanced by totally positive units so that its logs all differ from the mean log norm by $O_K(1)$. Make these choices on fractional ideals as well. The shifted ideal $I\cdot(y)$ belongs to the same narrow class as $I$. The element $b(I)y/b(I\cdot(y))$ is consequently a totally positive unit, whose coordinates in a fixed free unit basis are $O_{K,C}(\log n)$, uniformly in $I$. This follows from the balanced logs, the bound on the archimedean logs of $y$, and cancellation of the class correction. Give the fixed free unit coordinates independent sine-squared laws of length $\lfloor\sqrt n\rfloor$ and use the uniform torsion law. If $e$ is the resulting unit, then $b(I)e$ is integral and positive at both real places, with all archimedean log moduli bounded by $O_K(\epsilon n+\sqrt n)$. Choose $\epsilon$ small enough. One common nonzero scalar puts the whole support in $A_n$ by the variable-width Salem window. [Common scalar for such integral points and ideal-class normalization](simultaneous-invariance-under-every-ratio-of-short-ordinary-words.md#the-scale-of-the-transition-including-its-logarithmic-correction)

Push this product probability to the scaled endpoints and use its square root as a unit vector. Translation by $y$ on the parameter space shifts the ideal exponents by $v_\mathfrak p(y)$ and translates the unit by the correction just described, which may depend on $I$. It is a bijection on the unrestricted parameter group as a set and intertwines the map to the field. On a sine path of length $L+1$ a shift by one gives affinity $\cos(\pi/(L+2))$. Applying the triangle inequality to the square roots extended by zero, a shift by $j$ thus has affinity at least $1-O(j^2/(L+1)^2)$. Affinities on independent coordinates multiply; their resulting deficit is at most the sum of the nonnegative coordinate deficits. The conditional unit affinity has deficit $O_{K,C}((\log n)^2/n)$ uniformly in $I$. After averaging the ideal overlap and then pushing forward, the deficit on a retained direction $y$ is therefore at most
```math
 O_{K,C}((\log n)^2/n)
      +O\!\left(\sum_{N\mathfrak p\le Y}
                     v_\mathfrak p(y)^2/L_\mathfrak p^2\right).
```
Affinity can only increase under the common pushforward. Averaging the displayed bound with the original uniform weights of the retained directions costs at most the corresponding average over all $D_m$ of its nonnegative right side. Since $1/L_\mathfrak p^2\ll N\mathfrak p/Y$, the prime valuation second-moment estimate bounds the second term by $O_K(\pi_K(Y)/Y)=O_K(1/\log n)$. Other directions give nonnegative contributions to the Rayleigh quotient. Reinstating the possible prime divisors in $(Y,n]$ costs the already bounded fraction $O_{K,\epsilon}(1/\log n)$. This proves the lower estimate.

At a reducing prime, equality of two ratios and every edge between width-$`n`$ endpoints can be read from comparisons of two endpoint products of width at most $n$. These transfer exactly since $2H<\log2$. The full matrices and their eigenvalues agree. [Ordinary product transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#upper-estimate-and-exact-transfer)

## Positive masses on both sides above the critical prefix

Write $U=CH$, so $X=n^{U+o(1)}$. When $U<1$, all primes in the short ratios have norm at most $O_K(X)<n$. When $U=1$ they have norm at most $O_K(n(\log n)^{d-2})$. The reciprocal-prime sum from $n$ to that endpoint is $O_K((\log\log n)/\log n)$ by summing over dyadic intervals. This gives the first limit and the upper bound $1-s_n(D_m)\ll_K(\log\log n)/\log n$ at the critical value.

For fixed $U>1$, we show that a positive fraction of the distinct primitive ratios in the smaller box are smooth, and a positive fraction have a prime exceeding $n$. We give the details so that no asymptotic for smooth numbers in an archimedean sector is needed. For fixed large $Z$ let
```math
        \delta_Z=\prod_{N\mathfrak p\le Z}(1-1/N\mathfrak p).
```
There are $\gg_{K,U}\delta_Z X$ points in $\mathcal B$ whose norms are $n$-smooth over prime ideals and which avoid every prime of norm at most $Z$. To see this choose a fixed integer $r>U$, and fixed exponents $0<a<b<1/U$ with $1-1/U<ra<rb<1$. List products $Q$ of $r$ distinct primes of norms in $[X^a,X^b]$. The sum of $1/NQ$ over unordered such products is bounded below by a positive constant for all large $n$: the prime ideal theorem gives $\sum_{X^a\le N\mathfrak p\le X^b}1/N\mathfrak p\to\log(b/a)>0$, and repetitions have vanishing contribution. For each $Q$ there are $\gg_K\delta_Z X/NQ$ elements of $\mathcal B$ divisible by $Q$ and avoiding the fixed small primes, uniformly in $Q$ for large $n$ after fixing $Z$. For this uniform lattice count, a nonzero ideal $J$ has a fundamental parallelepiped of diameter $O_K((NJ)^{1/d})$, by choosing fixed class representatives and balancing the actual principal scaling with the unit lattice. For every fixed small-prime modulus $M$ the boxes therefore contain each allowed coset inside $Q$ with its expected density times $1+o(1)$, uniformly because $NQ\le X^{rb}$ and $rb<1$. The constants in the lower bound after the factor $\delta_Z$ can be chosen independently of $Z$; only the width threshold changes. The remaining ideal quotient of each counted element has norm $O_K(X/NQ)< n$ by $ra>1-1/U$. All prescribed primes have norm less than $n$. Each element occurs a bounded number of times because its norm is $O_K(X)$ and each prescribed prime has norm at least $X^a$. This proves the assertion about smooth elements.

There are also $\gg_{K,U}\delta_Z X$ elements avoiding the small primes which have a prime of norm exceeding $n$. Choose any $1/U<a'<b'<1$ and use the same argument with just one prescribed prime in $[X^{a'},X^{b'}]$. Now form either pairs of smooth elements or pairs with a rough first and a smooth second element from these two sets. Each pair type occurs $\gg_{K,U}\delta_Z^2 X^2$ times. The number sharing any larger prime is $O_K(X^2\sum_{N\mathfrak p>Z}(N\mathfrak p)^{-2})=O_K(X^2/Z)$, by the packing estimate. Since $\delta_Z\gg_K(\log Z)^{-O_K(1)}$ by the prime harmonic bound, taking a sufficiently large fixed $Z$ leaves a positive proportion of primitive pairs of each type. Their multiplicities as ratios are bounded in the annular box. A primitive rough numerator retains its large prime in the reduced ratio. This proves the two strict inequalities above the critical value. The smooth-fraction identity determines the eigenvalue up to $O(1/\log n)$ without evaluating that fraction at a general supercritical $C$.


## The size of the deficit at the boundary

When $U=1$, $X\asymp_K n(\log n)^{d-2}$. A Salem field has $d\ge4$. Consider a prime ideal $\mathfrak q$ of norm $q$ such that $n<q\le n(\log n)^{(d-2)/2}$. There are $\gg_K X^2/q$ primitive ordered pairs $(a,b)$ in $\mathcal B^2$ with $\mathfrak q\mid(a)$, uniformly over this interval. To see this, impose first the fixed coprimality conditions at primes of norm at most $Z$. Inside $\mathfrak q\times\mathcal O_K$ their density is the product of $1-(N\mathfrak p)^{-2}$ there. The lattice count has relative error $o_{K,Z}(1)$ uniformly because $X/q\gg_K(\log n)^{(d-2)/2}$ and the fixed-modulus fundamental parallelepipeds have diameter $O_{K,Z}(q^{1/d})$. For a common prime $\mathfrak p\ne\mathfrak q$ of norm above $Z$, the two box counts are at most $O_K(X/(q N\mathfrak p))$ and $O_K(X/N\mathfrak p)$, taking zero if the norm is too large. The total lost to these is $O_K((X^2/q)/Z)$. A common divisor $\mathfrak q$ costs at most $O_K(X^2/q^2)$. Choose $Z$ large once. This proves the uniform claim.

Since the norm of every element in the box is $O_K(X)<n^2$ for large $n$, at most one of the indicated prime ideals divides a given first entry. The pairs can therefore be added before taking ratios. Primitivity and the annular bounds again give bounded multiplicity and keep the large factor in the numerator ideal. Finally
```math
 \sum_{n\lt N\mathfrak q\le n(\log n)^{(d-2)/2}}\frac1{N\mathfrak q}
               \asymp_K \frac{\log\log n}{\log n}.
```
For example, partition the range into full dyadic intervals; on each the prime ideal theorem gives comparable upper and lower bounds $1/\log n$ for all sufficiently large $n$. This proves the matching lower bound on the nonsmooth fraction. The $O(1/\log n)$ norm error then gives the stated relative approximation at $CH=1$.

The gap has two-sided estimates throughout the interval where $m/\log n$ stays between positive constants. When $X\le n$ it has order $(X/n)^2/\log X$, and above $n$ it has order $(1+\log(X/n))/\log X$. In particular the error $O_K(1/\log n)$ in the smooth-fraction approximation has the right order for some prefixes where every short ratio is smooth. [Uniform gap across all comparable prefix lengths](the-dickman-function-in-the-uniform-walk-on-all-short-word-ratios.md) · [Returns for the uniform walk at a prefix of scale proportional to the full width](linear-time-returns-of-the-uniform-short-ratio-walk.md)

## Radical extensions

The same smooth-fraction formula, phase limits and full prefix transition hold at every fixed complex root $\alpha^q=\lambda$ of a fixed Salem number $1<\lambda<\sqrt2$. Here $A_l$ is the binary set at $\alpha$, $K=\mathbb Q(\alpha)$, $H=\log M(\alpha)$, $u$ is the real dimension of its neutral embeddings, and one uses $X=e^{mH}m^u$. Replacing a fixed multiplicative factor in $X$ affects constants only in the displayed transition estimates. At $CH=1$ the interval for the boundary lower bound can end at $n(\log n)^{u/2}$; one has $u>0$.

There are two inputs to check in this extension. First the unit-normalized outer box and the scalar-times-lattice interior box both have side lengths comparable to $X^{1/[K:\mathbb Q]}$, with an annular product inside the latter. The lane construction gives a radius proportional to $m$ at each neutral place, and the two fixed real base places provide the expanding and contracting scales. Thus every prime and ratio sieve above, including the primitive-pair estimate at each intermediate prime, applies unchanged. [Two boxes at all radical embeddings](the-largest-product-count-certified-by-all-ratios-from-one-prefix.md)

Second, if the distinguished positive real lifts occur, each nonzero word and hence each ratio is positive at those two lifts. In the absence of a positive lift no real sign condition is needed because the local binary window is centered at zero. In the ideal parameter lift take classes modulo principal ideals generated with precisely the required signs. This quotient is finite, and the corresponding allowed units have a finite-index unit log lattice. All balancing, correction and affine-width estimates above use only that lattice, the same signs and the absolute log bounds on the integral support. The common scalar therefore exists at each fixed radical. Its product-table comparisons transfer because $2H\le2\log\lambda<\log2$. [Unit corrections and the radical scalar window](simultaneous-invariance-under-every-ratio-of-short-ordinary-words.md#the-scale-of-the-transition-including-its-logarithmic-correction)
