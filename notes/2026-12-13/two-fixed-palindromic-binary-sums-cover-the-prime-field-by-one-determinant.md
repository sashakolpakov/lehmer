# Two fixed palindromic binary sums cover the prime field by one determinant

Let $`x\in\mathbb F_p^\times`$, and let $`C_N(x)`$ be the set of values of binary polynomials of width $`N`$ satisfying $`W(T)=T^{N-1}W(T^{-1})`$. Take a reciprocal nontorsion algebraic unit $`\alpha`$ of degree $`d`$ with $`H=\ln M(\alpha)`$, and suppose its minimal polynomial has root $`x`$ modulo the odd prime $`p`$. Put $`Q=\ln p`$. Along any sequence with $`H\to0`$ and $`d\ln(2+Q/H)=o(Q)`$, the least width for the existence of two nonzero $`a,b\in C_N(x)`$ with

```math
                        aC_N(x)-bC_N(x)=\mathbb F_p                      \tag{1}
```

is $`(1+o(1))Q/H`$ at **every** such reduction, in every reciprocal signature. The same asymptotic holds for the first width admitting even one determinant $`az-bw=x^{N-1}/2`$ with $`a,b,w,z\in C_N(x)`$. Both relative errors are $`O(H^2+d\ln(2+Q/H)/Q)`$. Upper bounds hold at every width beyond the specified upper threshold, simultaneously for both parities. The two fixed palindrome values work for every target.

For **ordinary binary subset sums** $`A_n(x)`$ on the first $`n`$ powers, the first width for two fixed nonzero $`a,b\in A_n`$ to give $`aA_n-bA_n=\mathbb F_p`$ is

```math
       n=\frac{Q}{2H}\left(1+O\left(H^2+\frac{d\ln(2+Q/H)}{Q}\right)\right).
```

The first width admitting even one ordinary determinant $`az-bw=1/2`$ has the same estimate. These ordinary assertions hold without reciprocity. In both the ordinary and the palindromic problem the critical-width conclusions hold unconditionally, with additive error $`O_\alpha(\ln\ln p)`$, for each **fixed Salem number** $`1<\alpha\le\sqrt2`$ at all its sufficiently large reducing primes. This includes the degree-ten Lehmer number.

In the varying near-one regime we also obtain pointwise lower bounds on the actual count from four independent fair binary words, allowing repeated endpoint values according to their multiplicities. At ordinary width $`n=\lceil\theta Q/H\rceil`$ or palindrome width $`N=2\lceil\theta Q/H\rceil`$ or $`2\lceil\theta Q/H\rceil+1`$, with fixed $`1/2<\theta<1`$, for every $`t\in\mathbb F_p`$,

```math
            p\Pr(AD-BC=t)\ \ge\ 1-p^{1-2\theta+o(1)}.                  \tag{7}
```

Here $`A,B,C,D`$ are values of four independent fair words of the indicated type. The little-oh is uniform along the specified sequences of units and reductions. At most a proportion $`O(p^{1-2\theta+\varepsilon+o(1)})`$ of **fair initial pairs** fails to give every remaining target with relative error at most $`p^{-\varepsilon}`$ for fixed $`0<\varepsilon<2\theta-1`$.

The earlier eight-product coverage has the same width. For the stronger conclusion (1), the argument below counts ordinary binary sums on two disjoint masks, retains values that both masks realize up to translation, and uses a single projection in the prime plane. [Width threshold for eight products](when-one-palindromic-subset-sum-of-small-order-forces-binary-growth.md#the-first-width-for-a-prescribed-sum-of-eight-products)

## Two disjoint masks in a binary cube

Let $`C=C_0+C_1\subset\mathbb F_p`$, where $`C_1`$ is symmetric about a point, meaning $`C_1=t_1-C_1`$ for some $`t_1`$. This holds for the subset sums of any list by taking $`t_1`$ to be its full sum. Set $`b_0=|C_0||C_1|/|C|`$. If $`b_0>3\sqrt p`$, there are **fixed** nonzero $`a,b\in C`$ such that $`aC-bC=\mathbb F_p`$.

There are also many available ratios when $`b_0/\sqrt p\to\infty`$. There is one probability law $`\nu`$ on $`C`$ such that, for uniform $`\lambda\in\mathbb F_p^\times`$, all but a proportion at most $`9p/(\eta b_0^2)`$ of ratios admit $`a,b\in C^\times`$ with $`b/a=\lambda`$ and

```math
   \max_{t\in\mathbb F_p}\left|p\Pr(aZ-bZ'=t)-1\right|\le\eta,          \tag{2}
```

whenever $`0<\eta<1`$ and $`b_0>3\sqrt p`$. Here $`Z,Z'`$ are independent with law $`\nu`$. This law is built from two uniform choices within a common set of endpoints.

Since $`C_0-C_1=C-t_1`$, averaging provides $`\tau`$ for which $`B=C_0\cap(\tau+C_1)`$ has size at least $`b_0`$. For $`z,z'\in B`$ the set $`C`$ contains both $`z+z'-\tau`$ and $`z-z'+t_1+\tau`$. Thus $`C`$ contains $`u+B+B`$ and $`v+B-B`$, where $`u=-\tau`$, $`v=t_1+\tau`$. If $`v\ne0`$, remove the edges joining elements at distance $`v`$ by retaining an independent set in the induced graph of the prime cycle with step $`v`$. Its maximum degree is two, so one may retain at least one third of $`B`$. Continue to call this set $`B`$, and put $`b_*=|B|>\sqrt p`$. No element of $`v+B-B`$ then vanishes. If $`v=0`$, retain all of $`B`$.

For each $`\lambda\ne0`$ let $`f_\lambda`$ be the probability law of $`X-\lambda Y`$ for independent uniform $`X,Y\in B`$. Counting pairs of equal differences and averaging over $`\lambda`$ gives

```math
 \mathbb E_\lambda\sum_t(f_\lambda(t)-1/p)^2
 =\frac{(p-b_*)^2}{p(p-1)b_*^2}\le\frac1{b_*^2}.                       \tag{3}
```

Indeed identical pairs always agree, and a prescribed pair with both coordinates different agrees for exactly one nonzero $`\lambda`$. Choose $`\lambda`$ at or below the mean. The squared norm of $`f_\lambda`$ is then less than $`2/p`$, so $`\Omega=B-\lambda B`$ has size greater than $`p/2`$. In particular $`\Omega-\Omega=\mathbb F_p`$. If $`v\ne0`$, represent $`(\lambda-1)v`$ in $`\Omega-\Omega`$ and rearrange to obtain
$`b=v+z_1-z_2`$, $`a=v+z_3-z_4`$ in $`C`$ with $`b=\lambda a`$. Both are nonzero by the thinning. If $`v=0`$, the $`b_*^2>p`$ input pairs to $`z_1-\lambda z_3`$ have a collision. Both coordinate differences are nonzero and give the same conclusion. The set $`aC-bC`$ contains a translate of $`a(\Omega+\Omega)`$ and hence the entire field.

For the probability statement, set $`\nu`$ equal to the law of $`u+X_1+X_2`$ for independent uniform picks in the thinned $`B`$. The difference in (2), up to a translation and a nonzero scaling, has law $`f_\lambda*f_\lambda`$. At every residue, Cauchy–Schwarz bounds $`|(f_\lambda*f_\lambda)(t)-1/p|`$ by $`\sum_y(f_\lambda(y)-1/p)^2`$. By (3), the fraction of ratios for which this last quantity exceeds $`\eta/p`$ is at most $`p/(\eta b_*^2)`$. Each other ratio also has $`|\Omega|>p/2`$ since $`\eta<1`$, so has the required representatives. This proves (2).

## Retaining the exponent on each side of a partition

In $`K=\mathbb Q(\alpha)`$ let $`\iota`$ take $`\alpha`$ to $`\alpha^{-1}`$, let $`F=K^\iota`$, and write $`D=[F:\mathbb Q]=d/2`$. Independently of the signature, there is a partition of the first $`r`$ successive powers into two masks whose ordinary native binary support sizes $`R_0,R_1`$ satisfy

```math
                  \ln(R_0R_1)\ge r J(2H),                                \tag{4}
```

where $`J(h)=h-(113/2940)h^3-O(h^4)`$ is a finite-width lower bound for the negative logarithm of the fair binary collision probability per site at small log measure $`h`$. Choose an absolute constant in the fourth-order term large enough that the bound holds uniformly.

Starting with $`\alpha`$, square while the generated field shrinks. Each proper drop halves the field degree because the preceding unit is quadratic over the next field. It preserves log Mahler measure because the two conjugates over each new embedding square to the same value. The process stops, giving $`\beta=\alpha^k`$ for a power of two $`k\le d`$, with $`[K:\mathbb Q(\beta)]=k`$ and $`\mathbb Q(\beta^2)=\mathbb Q(\beta)`$. Consequently $`\ln M(\beta^2)=2H`$. For an exponent $`i`$, use the parity of $`\lfloor i/k\rfloor`$ as its mask. Within a residue class modulo $`k`$ and one mask, the sites are one consecutive progression with ratio $`\beta^2`$. Its ordinary binary law has collision probability at most $`\exp(-l J(2H))`$ and hence support at least $`\exp(l J(2H))`$ at length $`l`$, including an empty lane. The $`k`$ lanes are independent over $`\mathbb Q(\beta)`$ since $`1,\alpha,\ldots,\alpha^{k-1}`$ are a basis. Multiplying the sizes on each mask and summing log counts over both gives (4), including a window starting at exponent one. This deduction does not require any bound on the orders of ratios between conjugates. [Finite seven-site binary collision inequality](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md#fair-binary-differences-and-the-full-cube) · [Field tower and independent masks](../../solved-conjectures/research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#two-independent-parts-at-every-source)

For odd width $`N=2r+1`$, let $`U`$ range over ordinary binary sums on exponents $`1,\ldots,r`$, and take $`V=U+\iota(U)\in F`$. Multiplying its reduction by $`x^r`$ gives a palindrome with middle bit zero. For even width $`N=2r`$, use exponents $`0,\ldots,r-1`$ and take

```math
       V=(1+\alpha)(U+\alpha^{-1}\iota U)
          =(1+\alpha)U+(1+\alpha^{-1})\iota U\in F .
```

Its reduction times $`x^r/(1+x)`$ is a palindrome. In our asymptotic regime $`x\ne\pm1`$ eventually: each equality implies that $`p`$ divides a nonzero norm of $`\alpha\mp1`$ bounded by $`2^d e^H`$.

Each map $`U\mapsto V`$ has at most $`(2r+1)^D`$ **distinct ordinary values** in any fiber, also when restricted to either mask. Subtract one $`U`$ in the fiber from the others. An ordinary difference $`w`$ of this kind obeys $`\iota w=-w`$ in the odd case, or $`\iota w=-\alpha w`$ in the even case. At contracting and neutral embeddings the ordinary expansion gives $`|\sigma w|\le r`$. At expanding embeddings use the expansion of $`\iota w`$ at that embedding, which has modulus at most $`r`$. In the even case division by $`|\sigma\alpha|\ge1`$ preserves the bound. All such differences lie in a real linear space of dimension at most $`D`$ in Minkowski coordinates, since the solution space of either involution equation in $`K`$ has dimension one over $`F`$. In the norm $`(d^{-1}\sum_\sigma|\sigma w|^2)^{1/2}`$ distinct integral points have distance at least one by AM–GM and the nonzero integral norm. Packing balls of radius one half proves the bound. [Trace fiber packing](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-of-the-reciprocal-trace-powers.md#how-many-native-sums-have-one-trace)

Let $`C_i`$ be the reduced $`V`$ values on mask $`i`$ and $`C=C_0+C_1`$. At an embedding $`\tau`$ of $`F`$, set $`\rho_\tau=\max(|\sigma\alpha|,|\sigma\alpha|^{-1})`$ for either extension. Then $`\sum_\tau\ln\rho_\tau=H`$ with both complex embeddings counted. For either parity, every $`V`$, and every difference of two such $`V`$'s, has modulus at most $`4r\rho_\tau^r`$. In the even case each site contributes the four powers with exponents $`i,i+1,-i,-i-1`$. Thus the reduction is injective on the full native set if

```math
                        rH+D\ln(4r)\lt Q.                                  \tag{5}
```

Indeed all the $`V`$'s are sums of $`\alpha^i+\alpha^{-i}`$, hence lie in $`\mathbb Z[\alpha+\alpha^{-1}]`$, also for even widths. A nonzero difference vanishing at the marked scalar reading in $`F`$ then has norm divisible by $`p`$. Moreover $`\ln |C|\le rH+D\ln(C_*r)`$ with an absolute $`C_*`$. Partition the archimedean intervals and disks into cells of diameter less than one, counting two real dimensions per complex place. Distinct integral points cannot occupy the same product cell by the norm. Together with (4) and the fiber bound this proves, under (5),

```math
        \ln\frac{|C_0||C_1|}{|C|}
            \ge r\,[J(2H)-H]-O(d\ln(2r)).                              \tag{6}
```

## The first width and the distribution at a fixed multiple

Set $`E=H^2+d\ln(2+Q/H)/Q`$. Choose $`r=\lceil(1+A E)Q/(2H)\rceil`$ for an absolute constant $`A`$ large enough. Here $`J(2H)-H=H-O(H^3)`$ and $`E=o(1)`$. Thus (5) holds and the right side of (6) exceeds $`Q/2+\ln 3`$ eventually. The disjoint-mask lemma gives (1) at each of $`N=2r,2r+1`$, since scaling $`C`$ by the appropriate nonzero scalar puts it inside $`C_N(x)`$. For $`t\ge0`$ the shift $`T^tW(T)`$ sends width $`N`$ palindromes to width $`N+2t`$ and multiplies values by $`x^t`$. This extends (1) to all larger widths.

For the lower bound, put $`j=N-1`$ and suppose that $`2(az-bw)=x^j`$. Lift each of the four entries to its width-$`N`$ binary palindrome. The polynomial $`D(T)`$ equal to the determinant of the lifts satisfies $`D(T)=T^{2j}D(T^{-1})`$. Hence $`w=2D(\alpha)-\alpha^j`$ vanishes at the marks $`x`$ and $`x^{-1}`$. It is a nonzero algebraic integer, because $`\alpha^j`$ is a unit and $`2D(\alpha)`$ belongs to twice the integral order. The two distinct scalar readings give a surjection $`\mathbb Z[\alpha]/(w)\to\mathbb F_p^2`$ by interpolation. Therefore

```math
        2Q\le\ln|N_{K/\mathbb Q}(w)|
                 \le2jH+d\ln(4N^2+1).
```

For every $`N`$ at most the upper width just found, $`\ln(4N^2+1)=O(\ln(2+Q/H))`$. This proves the lower width estimate. Full coverage implies a representation of the displayed target, giving both first-width results.

More precisely, for fixed $`1/2<\theta<1`$ take $`r=\lceil\theta Q/H\rceil`$ and either $`N=2r`$ or $`2r+1`$. Then (5) holds and $`b_0\ge p^{\theta-o(1)}`$ by (6). For any fixed $`0<\varepsilon<2\theta-1`$, there is a single probability law on genuine binary palindromic values such that, for all but a proportion $`p^{-(2\theta-1-\varepsilon)+o(1)}`$ of nonzero slopes, two fixed nonzero factors of that slope give (2) with relative error at most $`p^{-\varepsilon}`$. Scaling the law and representatives from $`C`$ in (2) by the same nonzero scalar permutes the output values and preserves the claim. The estimates permit varying fields and every reducing prime in the stated regime. The unresolved step toward Lehmer is a width bound by an absolute multiple of $`\ln p`$ independent of the unit's measure.

## Counting four fair words at every target

For any two independent field-valued random variables with laws $`\mu_0,\mu_1`$, let $`\mu=\mu_0*\mu_1`$, $`\kappa_i=\sum_t\mu_i(t)^2`$ and $`q=p\kappa_0\kappa_1`$. For independent $`Z,Z'`$ with law $`\mu`$ put $`f_\lambda(t)=\Pr(Z-\lambda Z'=t)`$ and $`\Delta_\lambda=\max_t|pf_\lambda(t)-1|`$. Averaging over nonzero $`\lambda`$ gives

```math
                 \mathbb E_\lambda\Delta_\lambda\le q.
```

Indeed for $`f_{i,\lambda}`$ defined in the same way from $`\mu_i`$, the pair count in (3) gives $`\mathbb E_\lambda\|f_{i,\lambda}-1/p\|_2^2=(p\kappa_i-1)^2/(p(p-1))\le\kappa_i^2`$. Now $`f_\lambda=f_{0,\lambda}*f_{1,\lambda}`$. Subtract $`1/p`$, apply Cauchy–Schwarz to this convolution at each target and then across the slopes.

Write $`v=\mu(0)`$ and $`r_\lambda=\Pr(A\ne0,\ B=\lambda A)`$ for independent $`A,B`$ with law $`\mu`$. Then $`r_\lambda=f_\lambda(0)-v^2`$ by exchanging the iid entries. Cauchy–Schwarz on $`\mu_0*\mu_1`$ gives $`v^2\le\kappa_0\kappa_1`$. Consequently

```math
          \sum_{\lambda\ne0}|r_\lambda-1/p|\le2q,\qquad v\le q.
```

For the latter inequality use $`q\ge1/p`$ since each $`\kappa_i\ge1/p`$. For fixed nonzero $`A,B`$ at slope $`\lambda=B/A`$, two new fair samples $`C,D`$ satisfy $`p\Pr(AD-BC=t\mid A,B)\ge1-\min(1,\Delta_\lambda)`$ for every $`t`$. The total mass of the nonzero pairs is $`(1-v)^2`$. Thus for the four independent samples

```math
   p\Pr(AD-BC=t)\ge(1-v)^2-\sum_{\lambda\ne0}
           r_\lambda\min(1,\Delta_\lambda)\ge1-5q.                      \tag{8}
```

For $`0<\eta<1`$, the probability of a zero initial entry or of $`\Delta_{B/A}>\eta`$ is at most $`2v+2q+q/\eta\le5q/\eta`$. In particular when $`q\to0`$ the factors can be selected by drawing actual fair words. The support-only mask lemma also applies to alphabets for which bounds on fair atom probabilities are unavailable.

For the ordinary prime sums, take the masks from (4) with $`r=n`$. For each mask $`i`$ its native fair collision probability is at most $`\exp(-|M_i| J(2H))`$, using independence over the $`k`$ lanes and the finite-width native collision bound inside every progression. If $`nH+d\ln(2n)<Q`$, reduction is faithful on the ordinary native digits since every nonzero difference has absolute norm at most $`n^d e^{(n-1)H}`$. Thus
$`q\le\exp(Q-n J(2H))`$. Choosing $`n=\lceil(1+A E)Q/(2H)\rceil`$ as above gives $`q<1/20`$ for large enough $`A`$ and all large marks. The resulting good initial pair gives ordinary full coverage. Conversely, one half-target determinant implies that the nonzero integral value $`2(AD-BC)-1`$ at the lift is divisible at the mark. Its norm is bounded by $`(4n^2+1)^d e^{2(n-1)H}`$. The logarithm gives the claimed ordinary lower width. Padding the ordinary words by zeros extends coverage to every larger width.

For palindromes the trace fibers cost a factor at most $`(2r+1)^D`$ in each mask's collision probability, by applying Cauchy–Schwarz to the squared mass of every fiber and then summing. Under (5) all resulting trace values survive distinctly, giving $`q\le\exp(Q-r J(2H)+d\ln(2r+1))`$. In even widths the common nonzero scaling above preserves the collision probabilities. In odd widths the independent fair middle bit may be included in either mask and cannot increase its collision probability after reduction. The same argument for the ordinary law and both palindrome laws proves (7) and its fair-pair assertion at the indicated widths. These bounds guarantee a pointwise **lower** estimate for the four-word law even at the most undersupplied target.

For the upper side of the first-width estimates the cubic collision bound gives the more explicit relative slack
```math
              \frac{113}{735}H^2
                +O\!\left(H^3+\frac{d\ln(2+Q/H)}Q\right).
```
Indeed $`J(2H)=2H(1-(113/735)H^2-O(H^3))`$. For the ordinary width it suffices to choose $`n=\lceil(Q+\ln 20)/J(2H)\rceil`$ since faithfulness there already follows from $`d\ln(2+Q/H)=o(Q)`$. Thus for its upper side the second term can be reduced to $`O(H^3+1/Q)`$. For the palindrome upper side choose $`r`$ large enough that $`rJ(2H)\ge Q+d\ln(2r+1)+\ln20`$, where (5) still holds at the first such width. These choices give $`q\le1/20`$ and therefore a fixed pair with full coverage.

## A fixed Salem source

Fix a Salem number $`1<\alpha\le\sqrt2`$ and consider all its reducing primes tending to infinity. Put $`H=\ln\alpha`$. One has $`\mathbb Q(\alpha^2)=\mathbb Q(\alpha)`$: otherwise the two conjugates over $`\mathbb Q(\alpha^2)`$ are $`\alpha,-\alpha`$, while a Salem number has just one conjugate outside the unit circle. The even and odd power masks therefore use the ordinary positive real ratio $`z=\alpha^2\le2`$. The real binary support at $`z`$ of length $`l`$ has maximum consecutive gap at most one. Indeed its hull is $`[0,(z^l-1)/(z-1)]`$, and adjoining the translated copy at $`z^l`$ leaves distance at most one between the two hulls since $`z\le2`$. Merging the two finite point sets preserves the unit gap bound, by induction starting with $`\{0,1\}`$. Consequently their size is at least $`c_\alpha z^l`$ for every $`l`$. Across the two masks in a window of length $`r`$ their product of sizes is at least $`c_\alpha^2 e^{2rH}`$.

Apply the support lemma first to the ordinary cube. For its full support the field box count gives $`\ln |A_r|\le rH+O_\alpha(\ln(2r))`$ by partitioning cells at the embeddings of $`K`$. For either palindrome parity apply the same estimate in $`F`$ and the polynomial trace-fiber bound above. For both types the mask intersection parameter satisfies $`\ln b_0\ge rH-O_\alpha(\ln(2r))`$ once reduction is faithful. At $`r=\lceil Q/(2H)+C_\alpha\ln(2Q)\rceil`$ the relevant difference norms are below $`p`$, while $`b_0>3\sqrt p`$ for a sufficiently large constant $`C_\alpha`$. This proves the fixed-pair upper bounds at ordinary width $`r`$ and palindrome widths $`2r,2r+1`$. The preceding nonintegral-target norm inequalities give the matching lower bounds up to $`O_\alpha(\ln(2Q))`$. This argument uses the count of distinct real sums. The near-one fair-law rate (7) uses the separate collision bound.
