# When sparse tags have a common ordinary endpoint above the half width

Fix a Salem number $1<\lambda<\sqrt2$, write $H=\log\lambda$, $u=[\mathbb Q(\lambda):\mathbb Q]-2$, and let $A_n$ be the nonzero ordinary binary sums on $1,\lambda,\ldots,\lambda^{n-1}$. Suppose $j\sim n/2$ and $2\le s\le j+1$. Over all pairs of binary polynomials $U,V$ of degrees at most $j$, with constant coefficients one and at most $s$ occupied sites apiece, write
```math
 M_{n,j,s}=\min_{U,V}\#\big(A_n\cap U(\lambda)A_n\cap V(\lambda)A_n\big),
 \qquad R_{n,j,s}=\lambda^{n-2j}(n/s^2)^u .
```
There are constants depending only on $\lambda$ such that
```math
 M_{n,j,s}\asymp_\lambda R_{n,j,s}\quad\text{when } R_{n,j,s}\ge C_\lambda,
 \qquad M_{n,j,s}=0\quad\text{when } R_{n,j,s}\le c_\lambda
```
at all sufficiently large widths in the stated regime. The lower bound holds for **every** pair, and all three endpoints in each solution are ordinary and unshifted. The same bounds hold at every sufficiently large degree-one reduction at $n=\lfloor\log_2p\rfloor$.

For fixed $s$ the transition in the maximal tag degree is $n/2+(u/(2H))\log n+O_\lambda(1)$, with a further shift $-(u/H)\log s$ if $s$ varies. For example the prescribed pair $1+T^i,1+T^{i+1}$ always has a common endpoint when $i\le n/2+(u/(2H))\log n-C_\lambda$ and $i\sim n/2$. The minimum is over all pairs. For $s=2$ the upper bound can use two binomials of consecutive degrees a bounded distance from $j$. [Earlier two-tag reduction](two-prescribed-binomial-steps-into-one-ordinary-endpoint.md) · [Norm estimates at the half width](a-one-bit-change-of-the-tag-at-the-exact-half-width.md)

In fact the specified consecutive binomials have this same transition at **every** index, with matching bounds on both sides. For arbitrary specified tags a lattice index and the neutral moduli determine the count up to constants outside the bounded transition regime. [Individual-pair formula](#the-count-for-each-individual-pair)

## Lower count on ordinary endpoints

Write $O=\mathbb Z[\lambda]$, and let $z_+,z_-,z_0$ denote the expanding, contracting and neutral components of an order point $z$. For any closed interval $J\subset (0,L)$, with $L=(1-\lambda^{-1})^{-1}$, there is $\epsilon_{\lambda,J}>0$ such that every order point with
```math
 z_+/\lambda^{m-1},\ z_-\in J,\qquad \|z_0\|\le\epsilon_{\lambda,J} m
```
is an ordinary binary sum of width $m$, for all sufficiently large $m$. Indeed the native centered box has neutral radius proportional to its width. Moving its two real centers to any compact interior interval uses wings of fixed width depending on $\lambda,J$. Their neutral displacement is uniformly bounded, leaving a positive linear neutral radius in the interior. Centering and uncentering an exponent interval rotates its neutral components. [Native centered box, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class) · [Moving both real centers with bounded wings](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

Put $d=\deg U$, $e=\deg V$. The expanding evaluations divided by $\lambda^d,\lambda^e$ respectively, and the two contracting evaluations, are all in $[1,L]$. Every neutral modulus of a tag is at most $s$. Choose small fixed $0<a<a'<L$ such that $J=[a,a'L^2]\subset(0,L)$. Consider nonzero order points $g$ in the box
```math
      g_+\in [a,a']\lambda^{n-1-d-e},\quad
      g_-\in[a,a'],\quad
      |g_{0,i}|\le \epsilon n/s^2\quad\text{at each neutral pair}.
```
The normalized real coordinates of $gUV$ at width $n$ lie in $J$. Those of $gV$ at width $n-d$ and $gU$ at width $n-e$ lie there as well. All three widths are at least $n-j\gg n$. With $\epsilon$ small enough their neutral vectors meet the preceding interior condition. Hence $t=gUV$ and both its quotients are ordinary. The elements $g$ give distinct nonzero $t$.

This translated box has product of radii $W\asymp_\lambda\lambda^{n-d-e}(n/s^2)^u\gg_\lambda R_{n,j,s}$. Uniformly in its aspect ratios it contains $\gg_\lambda W$ order points once $W$ exceeds a field constant. One proof scales the lattice by the inverse radii. The covolume is then $O_\lambda(1/W)$ and the integral norm gives first minimum $\gg_\lambda W^{-1/[K:\mathbb Q]}$, with $K=\mathbb Q(\lambda)$. Minkowski's second theorem bounds the last minimum by $O_\lambda(W^{-1/[K:\mathbb Q]})$. A fundamental cell of correspondingly bounded diameter, or a parallelepiped from independent short vectors, gives the claimed count in the scaled unit box. Complex discs may be replaced by inscribed squares. This proves the lower estimate.

## An extremal pair

If $s\ge3$, choose an integer $i\in[j-C_\lambda,j]$ such that all neutral conjugate powers at $i$ have real part greater than $3/4$. Such indices occur with bounded gaps by compactness of the simultaneous phase orbit closure. Use the two sites $0,i$ and add at most $s-3$ sites in the middle third where the same real-part condition holds, excluding $b=\lfloor j/2\rfloor$. Use as many as possible; that third contains a positive lower density of good sites, so the resulting size is $\gg_\lambda s$, also for bounded $s$. This gives the tag $P$; take $U=P,V=P+T^b$. Their evaluations generate coprime ideals in the maximal order, because their difference is a unit. Each tag has expanding modulus $\gg_\lambda\lambda^j$, contracting modulus at least one, and all neutral moduli $\gg_\lambda s$, even after the added bit of real part at least $-1$. The least common multiple ideal therefore has norm $\gg_\lambda \lambda^{2j}s^{2u}$.

For $s=2$ choose $i\in[j-1-C_\lambda,j-1]$ with every $z^i$ sufficiently close to one at neutral conjugates $z$. Take $U=1+T^i$ and $V=1+T^{i+1}$. Their neutral moduli are bounded below because the finitely many $z$ differ from $-1$. Their common ideal divisor divides $(1-\lambda)$ by $V-\lambda U=1-\lambda$. Their least common multiple satisfies the same lower bound after changing the constant.

Every common target is an algebraic integer in this least common multiple ideal. The ordinary endpoint box has product of radii $O_\lambda(\lambda^n n^u)$. In any ideal of norm $N$ the nonzero integral norms are at least $N$. The box therefore contains $O_\lambda(1+\lambda^n n^u/N)$ ideal points by scaling the box and packing separated points. If $R_{n,j,s}$ is sufficiently small even its largest possible nonzero norm is strictly below the ideal norm, so there is no nonzero common target. This proves both upper statements.

The signed differences between any two native endpoints, or between an endpoint and a tagged endpoint, have absolute norm bounded by $\exp((n+j)H+O_\lambda(\log n))$. All these comparisons and the distinct targets therefore transfer at natural width: the bound is eventually below $p$ since $2H<\log 2$. This argument holds simultaneously for every admissible tag pair.

## The difference sets in other signatures

There is a version requiring only full ordinary volume at a fixed nontorsion algebraic unit $\beta$. Write $H=\log M(\beta)$ and $u$ for its neutral dimension. Suppose $|A_n(\beta)|\gg_\beta e^{nH}n^u$. In this paragraph include zero in $A=A_n(\beta)$ and set $\Delta=A-A$. For any two nonzero evaluated tags $U,V$ of the stated width and sparsity,
```math
 \#\big((\Delta\cap U\Delta\cap V\Delta)\setminus\{0\}\big)
 \ \ge\ \frac{|A|^3}{|A-UA|\,|A-VA|}-1
 \ \gg_\beta e^{(n-2j)H}(n/s^2)^u-1
```
where the last notation means a constant times the displayed positive term, minus one. The finite inequality holds in every field. Map $A^3$ by $(a,b,c)\mapsto(a-Ub,a-Vc)$. Cauchy–Schwarz gives at least $`|A|^6/(|A-UA|\,|A-VA|)`$ ordered collisions. Each collision gives a common difference and each such difference contributes at most $|A|^3$ collision pairs, including difference zero. At the fixed source each of the two image-coordinate sets lies in a lattice box with product of radii $O_\beta(e^{(n+j)H}n^u s^u)$, proving the claim by packing. Conversely the coprime one-bit tags produce an upper bound $O_\beta(1+e^{(n-2j)H}(n/s^2)^u)$ on the count for a chosen pair and an empty nonzero intersection when the expression is sufficiently small. To get the needed nonneutral bounds also for nonreal expanding or contracting embeddings, leave an increasing gap after the constant bit and before the leading bit, so these two bits dominate at their respective ends. The binomial case uses the same recurrence and fixed common-divisor argument. Thus full-volume sources in any signature have the same minimum-count transition for nonzero common differences, and the ordinary result above gives it for unshifted Salem sums.

## The count for each individual pair

There is a stronger estimate which takes both the common ideal divisors and the separate neutral moduli of the **specified** tags into account. Keep the fixed small Salem source and identify each polynomial with its order value. For degrees $d,e\le j\sim n/2$ and constant bits one, let
```math
 \mathcal L=\{g\in\mathbb Q(\lambda):gU,gV\in O\},\qquad D=[\mathcal L:O],
 \qquad h_\sigma=\max(|\sigma(UV)|,|\sigma U|,|\sigma V|)
```
at each neutral embedding. The lattice $\mathcal L$ contains $O$ with finite index since it is contained in $U^{-1}O$. Define
```math
     T(U,V)=D\,\lambda^{n-d-e}\,n^u\prod_{\sigma\ {\rm neutral}}h_\sigma^{-1}.
```
The individual number $`\#(A_n\cap U A_n\cap V A_n)`$ is $\asymp_\lambda T(U,V)$ when $T(U,V)\ge C_\lambda$, is zero when $T(U,V)\le c_\lambda$, and is always $O_\lambda(1+T(U,V))$. All constants are independent of the two input tags and of their degrees in this range.

Indeed $t=gUV$ is a common nonzero endpoint exactly when the three order points $gUV,gV,gU$ are ordinary nonzero endpoints. Every such $g$ belongs to $\mathcal L$. Since $\mathcal L$ is an $O$-module, $gO\subseteq\mathcal L$ shows that $|Ng|\ge 1/D$ for $g\ne0$ by comparison of covolumes. In the lower-bound box for $g$ now take the radius at each neutral pair to be $\epsilon n/h_\sigma$. This simultaneously makes each of the three products small enough in the neutral coordinates. Their positive real coordinates have the same interior estimates as above, and all three are indeed in $O$ for $g\in\mathcal L$. The product of the radii is comparable to $T(U,V)/D$. After scaling, the lattice has covolume $\asymp_\lambda1/T(U,V)$ and first minimum $\gg_\lambda T(U,V)^{-1/[K:\mathbb Q]}$. The same last-minimum and lattice-count argument therefore proves the lower estimate, uniformly even if a neutral value approaches zero or $D$ grows with the width. For the upper estimate, in any actual solution the neutral bounds for all three endpoints give $|\sigma g|\le n/h_\sigma$, while the expanding and contracting bounds give $|g_+|\ll_\lambda\lambda^{n-d-e}$ and $|g_-|\ll_\lambda1$. Norm packing in $\mathcal L$ proves the upper count, and the minimum nonzero norm excludes all solutions when the parameter is sufficiently small.

In particular take the **prescribed pair** $U=1+\lambda^i$, $V=1+\lambda^{i+1}$ with $i\sim n/2$. Since $V-\lambda U=1-\lambda$, one has $1\le D\le |N(1-\lambda)|$. At each neutral conjugate $z$, the same identity gives $h_\sigma\ge |1-z|/2$ and one always has $h_\sigma\le4$. Thus at every such index,
```math
                       T(U,V)\asymp_\lambda \lambda^{n-2i-1} n^u .
```
This gives the matching upper bound and nonexistence for these exact two steps once $i\ge n/2+(u/(2H))\log n+C_\lambda$. In the other direction their number of common ordinary endpoints is $\asymp_\lambda\lambda^{n-2i-1}n^u$ up to the lower edge of the fixed-width transition interval. A single tag can be very small at a neutral place; the constraint on the complementary quotient controls that place through the other tag. The result transfers with the entire ordinary endpoint graph at the reducing primes in the statement.

The upper bound for these two prescribed binomials, including emptiness when $e^{(n-2i-1)H}n^u$ is sufficiently small, holds for every fixed nontorsion algebraic unit in every signature. At expanding places $|1+\beta_v^i|\asymp_\beta |\beta_v|^i$, at contracting places it is bounded away from zero for large $i$, and the same neutral identity and lattice-index estimate apply. At fixed full-volume sources the signed common-difference lower bound therefore matches this prescribed-pair upper bound too. In particular this upper proof uses no estimate for individual cyclotomic values.

## The exit index on thickened sums in every signature

Let $K_n$ be an integer digit cap tending to infinity with $\log K_n=o(n)$. Let $B$ consist of the nonzero values of all length-$`n`$ words with digits in $[-K_n,K_n]\cap\mathbb Z$, equivalently the nonzero values of the $K_n$-fold sum of the ordinary difference set. Write $d_0=[\mathbb Q(\beta):\mathbb Q]$. At every fixed nontorsion algebraic unit $\beta$, with no assumption on ordinary support entropy, the count
```math
              \#\big(B\cap(1+\beta^i)B\cap(1+\beta^{i+1})B\big)
```
is $\asymp_\beta T_i$ above a fixed field constant, is zero below another fixed positive field constant, and is always $O_\beta(1+T_i)$, for $i\sim n/2$, where
```math
                 T_i=K_n^{d_0}e^{(n-2i-1)H}n^u .
```
The centered digit zonotope, with the rounding margin at the boundary, contains and is contained in fixed comparable products of coordinate balls with radii of the following sizes: $K_n|\beta_v|^{n-1}$ at expanding embeddings, $K_n$ at contracting embeddings, and $K_n n$ at neutral embeddings. These comparisons with the discrete set are for **all order points** and allow different field-dependent constants on the two sides. [Shape and integral rounding for thickened sums](mahler-measure-from-one-step-on-the-thickened-binary-subset-sums.md#shape-of-the-integer-digit-sums)

As above, parametrize a common target as $gUV$ for $U=1+\beta^i,V=1+\beta^{i+1}$. Requiring all three products has, up to fixed factors, the effect of dividing each coordinate radius by $\max(|U_v|,|V_v|,|U_v V_v|)$. At expanding places this divisor is comparable to $|\beta_v|^{2i+1}$, at contracting places it is comparable to one, and at neutral places it stays between two fixed positive bounds by $V-\beta U=1-\beta$. The lattice index $D$ from the individual-pair count stays bounded by $|N(1-\beta)|$. The product of the resulting radii times $D$ is comparable to $T_i$. The earlier lattice proof, now in origin-centered boxes with the zero point deleted, gives the result. For $H<\log 2$ these triple counts also transfer at natural width for every sufficiently large reducing prime, since $i\sim n/2$ and direct differences in the tagged equalities have absolute norms at most $\exp((n+i)H+O_\beta(\log(nK_n)))$.

Let $e_n$ be the first $i\ge\lceil n/2\rceil$ for which this specified pair has no common target in $B$. The uniform estimates on both sides of the transition give
```math
                e_n=\frac n2+\frac{d_0\log K_n+u\log n}{2H}+O_\beta(1).
```
For example measuring the change in $e_n$ on replacing $K_n=n$ by $n^2$ gives $(d_0/(2H))\log n+O_\beta(1)$ independently of the neutral signature. A full Lehmer-equivalent finite assertion is the existence of $a,C>0$ such that every sufficiently large prime mark of order above $p^{1/3}$ with fewer than $e^{an}$ ordinary sums has **some absent common target pair**, meaning an index in $[\lceil n/2\rceil,\lceil n/2+C\log n\rceil]$ where the indicated triple intersection in $B$ is empty for $K_n=n$. Under failure of Lehmer take a unit with $H$ so small that $H<a$, $2H<\log 2$, and $(d_0+u)/(2H)>C$. All these pairs coexist at every sufficiently large reducing prime, contradicting the proposed absence. The other implication uses the ordinary all-prime support criterion.

There is also a finite lower bound on $e_n$ requiring only a binary collision. If $|A_n(x)|<2^n$ counting zero as an endpoint, subtract the two colliding binary words and drop their leading zeros to get a monic signed polynomial $F(T)$ of degree $d<n$ with $F(x)=0$. Every monomial $T^{n+r}$, $r\ge0$, can then be written at $x$ with digits of absolute value at most $2^r$ on the first $n$ positions. For $r=0$ use the shifted relation $T^{n-d}F$ to replace $T^n$. To pass from $r$ to $r+1$, shift a representation by one position and replace its coefficient at $T^n$ using the same relation, at most doubling the digit cap. Thus if $r=2i+1-n\ge0$ and $2^r+1\le K_n$, the product $(1+x^i)(1+x^{i+1})$ itself belongs to the thickened set, provided it is nonzero and $i+1<n$. The other three monomials occupy distinct low sites for $i\ge1$. Both quotients belong already to the ordinary set. Below $2i+1=n$ the four terms fit directly. High mark order ensures the tags are nonzero here. In particular for $K_n=n$ an early-absence criterion with $C<1/(2\log 2)$ can hold only if every eligible mark already satisfies the exponential ordinary alternative. The gap between this general collision-based extension and the fixed-source exit index is quantitative.

## A missing pair certifies an explicit free progression

There is a sharper entirely finite conclusion. Fix an integer $K\ge2$, write $L=1+\lfloor\log_2(K-1)\rfloor$, and include zero in the count $Y_n=|A_n(x)|$. Suppose $i\ge2$, $i+1<n$, both $1+x^i$ and $1+x^{i+1}$ are nonzero, and
```math
  B\cap(1+x^i)B\cap(1+x^{i+1})B=\varnothing
```
for the nonzero $K$-digit set $B$. Necessarily $D=2i+1-n\ge0$. For **every** positive integer $g$ with $gL>D$, the powers on the progression
```math
                      1,x^g,x^{2g},\ldots,x^{g\lfloor(n-1)/g\rfloor}
```
have distinct binary subset sums. In particular, taking $g=1+\lfloor D/L\rfloor$ gives
```math
                         Y_n\ge 2^{\lceil n/g\rceil}.
```
These conclusions hold over any field for $x\ne0$. No asymptotic or lift is used.

To prove them, assume that two different subsets on the progression coincide. Their difference gives a signed polynomial $F(T)$ with leading coefficient one after an optional sign change, degree $d\le n-1$, all exponents divisible by $g$, and $F(x)=0$. For each $0\le a<g$ shift this relation by $n+a-d$. This exponent is nonnegative. It expresses $x^{n+a}$ as an ordinary signed combination of exponents below $n$, because the largest possible lower exponent is $n+a-g<n$. Every exponent on the right is congruent to $n+a$ modulo $g$. By induction for every $q\ge0$,
```math
 x^{n+a+qg}=\sum_{0\le k\lt n,\, k\equiv n+a\bmod g}c_k x^k,
                  \qquad |c_k|\le2^q .
```
For the induction multiply the representation by $x^g$. Among positions in $[n,n+g-1]$ only $n+a$ is in the relevant residue class. Replace this single overflowing coefficient by its first signed representation. Every low-site coefficient has magnitude at most twice the old cap, proving the formula.

When $0\le D<gL$, put $D=a+qg$; then $q\le L-1$. The term $x^{2i+1}$ thus fits on the original positions with cap at most $2^{L-1}\le K-1$. Adding the other three monomials $1,x^i,x^{i+1}$ puts the product $(1+x^i)(1+x^{i+1})$ in $B$, since these three sites are distinct and the product is nonzero. Its two quotients are already ordinary endpoints. If $D<0$ all four distinct monomials fit without any folding. This proves the contrapositive.

For example, with natural width, $K_n\to\infty$, and high-order prime marks, an absent pair at $i\le n/2+C\log K_n$ certifies exponential ordinary growth. Indeed $D\le2C\log K_n+1$ and $L=(\log K_n)/\log 2+O(1)$, so the resulting stride is bounded solely in terms of $C$ for all sufficiently large caps. The conclusion identifies a specific free arithmetic progression for each observed failure. Equivalently, when $Y_n<2^{\lceil n/g\rceil}$ the explicit common target exists at **every** eligible index with $2i+1<n+gL$.
