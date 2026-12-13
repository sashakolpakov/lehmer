# Affine lines through multipliers with many outer-annulus frequencies

Let $n=\lceil\log_2p\rceil$ for an odd prime $p$. At $x\in\mathbb F_p^\times$ of order greater than $2n^2$, put
```math
 R_h(x)=\left|\frac1n\sum_{j=0}^{n-1}\exp(2\pi i h x^j/p)\right|,\qquad
 N_\delta(p,x)=\frac1p\#\{h\in\mathbb F_p:R_h(x)\ge1-\delta\}.
```
Choose $g=g(n)\to\infty$, put $\delta=\exp(-n/g)$, and define $E$ to consist of the eligible $x$ with $N_\delta(p,x)\ge\exp(-\eta n)$. For every fixed $0<\eta\le1/5$ and $g=o(n^{1/4})$, the following hold at every sufficiently large prime.

- Each nonzero sum in $E+E$ identifies its unordered pair, including repeated elements. A subset of $E$ containing at most one of each opposite pair is additive Sidon.
- If an integer line $aX+bY+c=0$ with $ab\ne0$ and $\max(|a|,|b|,|c|)\le\exp(n/(100g^2))$ meets $E\times E$ modulo $p$, its rational equation defines $Y=X$ or $Y=-X$. In particular distinct elements of $E$ have circular distance greater than $\exp(n/(100g^2))$.

For example, whenever $x$ and $x+1$ are both eligible, at least one has annulus fraction strictly below $\exp(-n/5)$. This is a uniform positive exponent for one of the two neighboring multipliers.

For $0<\eta\le1/20$ and $g=o(n^{1/6})$ there is a bound for **all** coefficient sizes. Every map $T(z)=az+b$ in the prime field with $ab\ne0$ satisfies
```math
                      |E\cap T(E)|\le2.                                  \tag{1}
```
For each $t\in E$, all ratios $u/v\ne1$ from $`u,v\in(E-t)\setminus\{0\}`$ identify their ordered pair uniquely. Equivalently, each product determines its unordered pair. This includes equal factors. Two matches in (1) are possible whenever $E$ contains distinct elements $x,y$ with $x+y\ne0$, by the involution $z\mapsto x+y-z$.

These conclusions concern the positions of multipliers in $\mathbb F_p$. The annulus still tests the full Mahler gap because $\ln(1/\delta)=o(n)$. A uniform positive exponent would imply that for some fixed $\eta>0$ the set $E$ is eventually empty. The spacing and incidence estimates allow isolated elements. An earlier result on small binary support obtains additive Sidon and a spacing of order $p^\theta$ after discarding exceptional primes. Here the narrower spectral test bounds the degrees enough to lift every relevant additive relation at each prime. The all-prime spacing scale above is smaller than the density-one spacing in that result. [Outer-annulus criterion](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#counting-the-eigenvalues-in-one-shrinking-outer-annulus) · [Density-one spacing for small binary-support multipliers](../../solved-conjectures/research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md)

## A common polynomial with controlled degree and measure

We show that each $x\in E$ is a root modulo $p$ of a monic irreducible nontorsion unit polynomial $P$ with
```math
             d=\deg P\le5g,\qquad H=\ln M(P)\le\eta+o(1).              \tag{2}
```
The error is uniform over the eligible multipliers. If $R_h(x)\ge1-\delta$, all $n$ phases are within chordal distance $\sqrt{2n\delta}$ of the unit complex number in the direction of their mean. Adjacent division gives the phases at frequency $(x-1)h$ on the first $m=n-1$ powers. Their centered representatives $z_j\in(-p/2,p/2)$ satisfy $|z_j|/p\le w$ for $w=2\sqrt{n\delta}$. Since $x\ne1$, this gives distinct starting residues for distinct $h$. The definition of $E$ and $\eta\le1/5$ ensure more than one such start.

Take $L=\lceil4g\rceil$ and an alphabet of integers from zero through $\lfloor\exp(n/(4g))/(2L)\rfloor$. There are more than $p$ words on the first $L$ positions: their log count is at least $n-O(g\ln(2g))>\ln p$. Subtract an equal-endpoint pair, trim its zero ends and divide out its coefficient gcd. This gives a primitive relation $F(x)=0\bmod p$ of degree below $L$, two nonzero end coefficients and coefficient one-norm at most $\exp(n/(4g))$. The gcd is prime to $p$ since each coefficient has magnitude below $p$. Because $`w\,\|F\|_1=o(1)`$, every available translate annihilates the integer sequence $z_j$ exactly. Continue the sequence in both directions over $\mathbb Q$ by the recurrence.

At a nonzero start the primitive minimal recurrence $D$ of this sequence divides $F$, has positive degree $r<L$ and satisfies $D(x)=0\bmod p$. The narrow-orbit determinant inequality applied to its $m$ entries gives
```math
 M(D)^{m-2r+1}\le p(2\sqrt r\,w)^r .
```
In particular $M(D)<2$: the negative term $-rn/(2g)$ in the log of the right hand side dominates $O(r\ln n)$ and the $O(r)$ difference between $\ln p$ and $(m-2r+1)\ln2$. The nonzero leading and constant coefficients of $D$ thus have modulus one. Choose a monic irreducible factor $P$ vanishing at $x$. It has degree $d<L\le5g$, measure below two, and $`\|P\|_1\le2^d M(P)`$. Hence $`w\|P\|_1=o(1)`$. Its translates annihilate the integer orbit for **every** start counted at this same $x$. For each nonzero start the resulting sequence extends by $P$ and has minimal recurrence $P$, by irreducibility. It cannot be cyclotomic: the order of a root reduced from a degree-$`d`$ cyclotomic polynomial is at most its original order $k\le2\varphi(k)^2=2d^2$. [Narrow-orbit determinant and recurrence](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

The normalized orbit segments live in the $d$-dimensional real recurrence space, in a ball of sup radius $w$. Every difference of distinct segments has nonzero starting residue modulo $p$ before normalization, and has the same minimal recurrence $P$. The determinant inequality applied to this difference bounds its normalized sup norm below by
```math
             (2\sqrt d)^{-1}(M(P)^{m-2d+1}/p)^{1/d}.
```
Packing balls of half that radius and comparing volumes bounds the fraction of starts above by
```math
 \frac{2^d}{p}+2^d(4\sqrt d\,w)^d M(P)^{-m+2d-1}.
```
The first term is $o(e^{-\eta n})$ and $d\ln(2d)=o(n)$. Since $w<1$ and $M(P)<2$, comparison with $N_\delta\ge e^{-\eta n}$ proves (2). [Packing at a fixed marked polynomial](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#counting-at-every-prime)

## Lifting at every prime

Let $h_0=\tfrac12\ln((1+\sqrt5)/2)>1/5$. Each label in (2) has $H<h_0$ for large $p$. Smyth's theorem makes it reciprocal because $e^{h_0}$ lies below the plastic number. Its degree is at least four. An odd-degree irreducible reciprocal polynomial has a root at $1$ or $-1$, and a nontorsion reciprocal quadratic unit has integral trace of modulus at least three. Thus every labeled root $\alpha$ has logarithmic Weil height $h(\alpha)=H/d\le(\eta+o(1))/4$. All its conjugates have modulus less than two. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For labels of degrees $d_1,\ldots,d_j$, and an integral polynomial expression $A$ in their roots, form the product of its nonzero values over the full Cartesian product of root lists. The empty product is one. This product is a nonzero rational integer by integrality and Galois invariance. If each complex value has modulus at most $B\ge1$, the product has magnitude at most $B^{d_1\cdots d_j}$. When this bound is below $p$, every modular zero lifts exactly. Indeed choose a single prime over $p$ in the common splitting field, and lift each prescribed root there using the reduction of the complete monic factorization. A nonzero expression vanishing at that prime would force its integer product to be divisible by $p$. This works with repeated residues or labels and with genuine zero values elsewhere in the Cartesian product.

For the pair-sum equation use $j=4$ and $B=8$. Its log product bound is $O(g^4)=o(n)$. For the line of integer coefficient height $K$ use $j=2$ and $B=5K$. Then $25g^2\ln(5K)\le n/4+o(n)<\ln p$ in the asserted range, uniformly even when the line is chosen after seeing the residues. For (1), use the determinant of the three rows $(1,X_i,Y_i)$, taking six labeled roots. Its absolute value is bounded by $24$ at every conjugate tuple. The log product bound is $O(g^6)=o(n)$.

## The additive and affine conclusions

If $x+y=z+w$, the exact root equality also holds with the last two roots negated and total zero. The sum of the four heights is less than $h_0$. Beukers and Zagier's integer-sum criterion therefore implies the same equality for the inverses. Reduce at the chosen prime. If the common sum is nonzero, $x^{-1}+y^{-1}=z^{-1}+w^{-1}$ implies $xy=zw$. Sum and product determine the pair with multiplicity. At zero every pair has the form $(x,-x)$, and multiple such pairs are possible. [Beukers and Zagier, Corollary 2.1](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=3)

For the small-coefficient line, the lifted roots obey $\beta=(u/v)\alpha+t$ with coprime nonzero integers $u,v$ and rational $t$. They have the same degree $d$. For two embeddings the relation on differences shows that $(\alpha_i-\alpha_j)/v$ and $(\beta_i-\beta_j)/u$ are algebraic integers, by Bézout's identity. Hence $v^{d(d-1)}$ divides the nonzero discriminant of the first polynomial, and $u^{d(d-1)}$ divides that of the second. Hadamard's inequality on the Vandermonde determinant bounds each absolute discriminant by $d^d\exp(2(d-1)h_0)$. Thus $|u|,|v|\le d^{1/(d-1)}\exp(2h_0/d)<2$ for $d\ge4$. Consequently $\beta=s\alpha+t$ with $s=\pm1$ and the rational algebraic integer $t$ lies in $\mathbb Z$. The integer-sum criterion applied to $\beta,-s\alpha$ gives $\beta^{-1}-s\alpha^{-1}=t$. If $t\ne0$, this forces $\alpha\beta=-s$ and $d\le2$. Therefore $t=0$ and the line is one of the two stated. An integer translation between distinct elements cannot be either line, proving the circular distance bound. [Native discriminant and affine-line argument](../../solved-conjectures/research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md#excluding-rational-affine-pairs)

Finally suppose $g=o(n^{1/6})$, $\eta\le1/20$, and a line of slope and intercept both nonzero meets $E\times E$ in three distinct points. Lift its vanishing collinearity determinant. The lifted projective points are distinct because their reductions are. The three coefficients of the lifted line are nonzero because they reduce, using the cross product of the first two rows, to nonzero multiples of the coefficients of the original line. For each lifted point $(1:\alpha:\beta)$ the logarithmic projective height is at most $h(\alpha)+h(\beta)$, by the local height formula. The sum for the three points is at most $3(\eta+o(1))/2\le0.075+o(1)$. Beukers and Zagier's line theorem bounds this sum below by $\ln\rho>0.08$, where $\rho$ is the positive solution of $1=\rho^{-6}+\rho^{-2}/2$. This proves (1). Horizontal or vertical lines and lines through the origin fall outside this conclusion. [Beukers and Zagier, Corollary 2.4](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=4)

For $t\in E$ and $\lambda\ne0,1$, the line $Y=t+\lambda(X-t)$ already contains $(t,t)$. Its slope and intercept are nonzero because $t\in\mathbb F_p^\times$. At most one further point can represent the ratio $\lambda$. Ratio one consists of diagonal pairs. Rewriting an equality of two nonzero products as a ratio equality gives the stated multiplicative Sidon property, also when either product is a square.

## A single frequency outside a finite list of multipliers

There is a version with no lower bound on the number of nonconstant frequencies. Form the fixed list of all monic irreducible integer unit polynomials of degree less than $50$ and Mahler measure less than $2$. It is finite because each coefficient is bounded by $2\binom{49}{\lfloor49/2\rfloor}$. Let $`E^*`$ consist of every eligible $x$ outside the roots modulo $p$ of this list for which even one $h\ne0$ satisfies $R_h(x)\ge1-\delta$. The pair-sum and small-coefficient line conclusions hold for $`E^*`$ when $g=o(n^{1/4})$. The arbitrary-slope bound (1) and the translated multiplicative Sidon conclusion hold for $`E^*`$ when $g=o(n^{1/6})$.

Indeed a single nonzero frequency already supplies the label of degree $d\le5g$ and measure $M(P)<2$. Outside the specified roots we have $d\ge50$. Thus $h(\alpha)<\ln(2)/50$. Four of these heights sum to less than $h_0$, and six sum to less than $\ln\rho$. The discriminant step now gives $|u|,|v|\le d^{1/(d-1)}2^{2/d}<2$. Every product bound used to lift modular relations holds with the same degree limit and the same bound of two on conjugate moduli. This proves the assertions.

The finite exclusion preserves the uniform-gap test. Its cyclotomic roots are ineligible at large $p$. For each remaining polynomial $P$ on the list, its bounded coefficients annihilate the integer orbit for every nonconstant counted frequency at its reducing root, because $w\to0$. The packing argument therefore gives $N_\delta\le2^d/p+\exp[-n\ln M(P)+o(n)]$ there, also if only the constant frequency occurs. The positive minimum of $\ln M(P)$ on this fixed nontorsion list gives the required uniform saving on all the excluded residues.

The constant two in (1) is attained for $`E^*`$ at arbitrarily large primes. Fix a nontorsion unit $\alpha$ with $1<M(\alpha)<2$, for instance the plastic number. For a chosen root $\beta_j^j=\alpha$, its Weil height is $h(\alpha)/j$ and $[\mathbb Q(\beta_j):\mathbb Q]\le j[\mathbb Q(\alpha):\mathbb Q]$. Hence $M(\beta_j)\le M(\alpha)$. The degrees tend to infinity by finiteness at bounded degree and bounded measure. Fix one such $\beta_j$ of degree at least $50$. At arbitrarily large primes splitting its minimal polynomial completely, its distinct conjugates reduce to distinct eligible marks and avoid the finite low-degree list. For eligibility one discards primes dividing norms of $\beta_j^i-1$ through $i=2n^2$; on a dyad the discarded count is polynomial in $\ln p$, while the completely split primes have positive density. The nonzero resultants against the fixed low-degree list exclude only finitely many more primes. The fixed-unit support bound for the unsigned walk gives $N_\delta\ge\exp[-n\ln M(\beta_j)-o(n)]$ at each such mark. As $\ln M(\beta_j)<\ln2$, each has a nonzero counted frequency. There are at least $50$ such marks, so two are distinct with nonzero sum. Their involution exhibits two matches. [Fixed-unit annulus lower bound](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#counting-the-eigenvalues-in-one-shrinking-outer-annulus)
