# How a third disjoint signed relation removes the integral index

Fix monic integral unit polynomials $P,C$, with $P$ nontorsion and irreducible. Suppose $A=PC$ is signed, with coefficients in $`\{-1,0,1\}`$, and there exists a signed $V_0=PD_0$ with $`|\mathop{\mathrm{Res}}(C,D_0)|=1`$. For $i=1,2$ take independent differences $Z_i$ of two independent fair binary words of width $n$. Place them in disjoint intervals after $A$, as $B_i=T^{s_i}Z_i$. Write $\lambda_2(P)$ for the limiting two-word collision exponent at $P$. Then
```math
 \lim_{n\to\infty}-\frac1n\log\Pr\big((A,B_1,B_2)=(P)\text{ in }\mathbb Z[T]\big)
                       =2\lambda_2(P).                                  \tag{1}
```
The denominator is the width of each tail. Each pair has a native $P$-return on the stated event. Two such independent returns thus suffice for the full integral ideal at their unrestricted exponential rate. With just one long tail a nontorsion cofactor can impose a strictly larger cost, even when all three input constraints here hold. [One-tail exact rate and an explicit example](what-exact-integral-generation-costs-two-disjoint-signed-relations.md)

Here is a quantitative fixed-block construction. Fix $L$ large enough that $V_0,TV_0,\ldots,T^{d-1}V_0$ all fit in a width-$`L`$ binary difference, where $d=\deg C$. Build each tail from $N$ independent blocks of width $L$, conditioning each block on native return at $P$. In this law the exact-ideal probability converges, as $N\to\infty$, to
```math
   \prod_{p}\prod_{q\mid\bar C\,\mathrm{distinct\ monic\ irreducible}}
                          (1-p^{-2\deg q})>0.                             \tag{2}
```
The inner factorization is in $\mathbb F_p[T]$ and includes repeated factors only once. In fact the product is at least $\zeta(2)^{-d}$. For $C=1$ the assertion follows immediately from the two native returns. Assume $d>0$ below.

## The finite quotients and the block law

Let $R=\mathbb Z[T]/(C)$, with $T$ a unit. Divide each native-return block by $P$ and view its cofactor $D$ in $R$. Its law is symmetric, with positive mass at zero and at every $T^j D_0$ for $0\le j<d$. These $d$ values are an integral basis since $D_0$ is a unit in $R$. Each complete tail in the ring is a sum of independent copies of $D$, rotated by successive powers of $T^L$. The leading monomial of a whole tail acts by a unit and may be removed throughout.

For any fixed $M$, either of these walks converges to the uniform law on $R/MR$. Indeed every nontrivial additive character of this finite group distinguishes zero from some point in every rotated basis. The Fourier coefficients of every such step are bounded in absolute value by a common constant less than one. The two walks are independent. At a fixed finite set of rational primes this gives exactly the factors in (2) by the Chinese remainder theorem, both between distinct primes and between distinct irreducibles at one prime. A proper ideal in $R$ lies in a maximal ideal. Since $R$ is integral over $\mathbb Z$, its maximal ideals are exactly the kernels given by one prime and one such irreducible. It suffices to bound the probability that a common maximal ideal occurs in a characteristic tending to infinity.

## A bound at one scalar or extension-field mark

Let $x$ be any root of $\bar C$ in a finite extension of $\mathbb F_p$ and let $h$ be its multiplicative order. We will use the following bound on the largest mass of one tail evaluated at $x$, for $p,h$ sufficiently large in terms of the fixed block law:
```math
 \sup_v\Pr(D_{\rm tail}(x)=v)
 \le \frac1p+O_L\!\left(\frac{1/N+1/h+1/p}{\sqrt N}
                                  +e^{-c_L N}\right).                    \tag{3}
```
Constants with subscript $L$ may depend on all the fixed polynomials. The following elementary argument covers arbitrary extension degrees. Each of the $N$ independent increments puts mass at least some fixed $b_L>0$ at both $0$ and $a_i=D_0(x)x^{Li}$, which is nonzero. Before projection the number of ordered equal pairs among the $a_i$ is $O_L(N+N^2/h)$ because the order of $x^L$ is at least $h/L$. Choose an $\mathbb F_p$-linear functional to $\mathbb F_p$ for which the projected values $z_i$ have equal-pair count
```math
                    E\ll_L N+N^2/h+N^2/p .
```
A uniformly random linear functional has this bound in expectation. A mass of the original law is bounded by a mass of the projection.

For $u\in\mathbb F_p$ write $`w(u)=\sum_i\|u z_i/p\|_{\mathbb R/\mathbb Z}^2`$ with residues lifted to integers. Comparing the two specified atoms in the squared modulus of each characteristic function, the product is at most $\exp[-c_Lw(u)]$ in absolute value. Put $`S_t=\{u:w(u)\le t\}`$. For a sufficiently small absolute $c>0$, the real part of $\sum_i e^{2\pi i u z_i/p}$ is at least $N/2$ on $S_{cN}$. Parseval gives $|S_{cN}|\le4pE/N^2$. At all sufficiently large $p,h,N$ this is strictly less than $p$. The triangle inequality gives $jS_t\subset S_{cN}$ for $j=\lfloor\sqrt{cN/t}\rfloor$ and $0<t\le cN$. Cauchy–Davenport then yields
```math
              |S_t|\le1+O\big((pE/N^2)\sqrt{t/N}\big).
```
Integrating these level sizes against $c_L e^{-c_Lt}$ and using the trivial bound for $t>cN$ proves (3) by Fourier inversion. [Cauchy–Davenport theorem](https://doi.org/10.1112/jlms/s1-10.37.30)

## Summing over nontorsion roots

Let $Q$ be a fixed noncyclotomic irreducible factor of $C$. All of its characteristic-zero roots are nontorsion, and its constant coefficient is a unit. Put $`b_j=|\mathop{\mathrm{Res}}(Q,T^j-1)|`$. This positive integer satisfies $\log b_j\le j\log M(Q)+(\deg Q)\log 2$. Consequently the number of primes $p>Y\ge2$ at which any root has order at most $r$ is $O_Q(r^2/\log Y)$. In particular, after excluding finitely many small primes all root orders exceed the threshold for (3).

Fix a cutoff $Y$ larger than those exceptional primes. For $Y<p\le N^2$ there are at most $\deg Q$ marks per prime in an algebraic closure. Use independence to square (3) at each. The $p^{-2}$ contributions sum to $O_Q(1/Y)$ and the $N^{-3}$ contributions sum to $O_L(1/N)$. For the $1/(Nh^2)$ contributions first take dyadic order ranges $r\le h<2r$ below $N$. Each costs $O_L(1/(N\log Y))$ by the resultant count. Orders at least $N$ cost $O_L(1/N)$ in total. The terms $1/(Np^2)$ and the exponential error are smaller. Thus the limsup of the probability of a common mark in this range is $O_Q(1/Y)$.

For $p>N^2$, first expose the first tail. The probability that its cofactor vanishes identically modulo $Q$ tends to zero. Indeed its distribution in $\mathbb Z[T]/(Q,M)$ becomes uniform for each fixed $M$, by the preceding finite-quotient result. When the value is nonzero, its resultant with $Q$ has logarithmic absolute value $O_L(N)$, by multiplying the archimedean bounds for the fixed block sums at the finitely many conjugates. Therefore there are $O_L(N/\log N)$ candidate primes above $N^2$. Apply (3) to the second tail at their candidate roots. For orders above $\sqrt N$, the $1/(h\sqrt N)$ term costs $O_L(1/\log N)$ in total. For orders at most $\sqrt N$, subdivide dyadically again. The dyadic range at $r$ costs $O_L(r/(\sqrt N\log N))$ since the primes exceed $N^2$. Summing up to $\sqrt N$ again costs $O_L(1/\log N)$. All remaining terms of (3) sum to $o_L(1)$. There are finitely many such $Q$.

## The cyclotomic factors

For a cyclotomic irreducible factor $Q$, let $\zeta$ be a root and put $f=\deg Q$. Write each tail value in the integral power basis of $\mathbb Z[\zeta]$. Its coordinates have variances $O_L(N)$, since its independent summands are centered and the rotations by powers of $\zeta$ range over a fixed finite set. The probability of lying outside a box of side $2K\sqrt N$ centered at zero is $O_L(K^{-2})$. Within and beyond that box every individual lattice point has mass $O_L(N^{-f/2})$. Indeed a positive fraction of the $N$ rotations are the identity. At each of those steps the law contains zero and the basis $D_0(\zeta)\zeta^j$, $0\le j<f$, with probabilities bounded below. These elements are an integral basis since $D_0(\zeta)$ is a unit in the order. As in the proof of (3), on the character torus the resulting bound is $`\exp[-c_L N\sum_j\|\theta_j\|^2]`$ in the dual coordinates of this basis. Integration gives the asserted point bound.

Inside the box, at $p\le\sqrt N$ an irreducible residue condition of degree $u$ occupies $p^{f-u}$ classes modulo $p$ in the full lattice. Each class has at most $O_{K,f}((\sqrt N/p)^f)$ points in the box. Its vanishing probability there is $O_{K,L}(p^{-u})$. By independence, common vanishing of both boxed vectors at the same residue prime with $Y<p\le\sqrt N$ costs $O_{K,L}(1/Y)$ in total.

For $p>\sqrt N$, first expose one boxed vector. The zero vector has probability $o(1)$, and a nonzero one has absolute norm $O_{K,L}(N^{f/2})$. Only $O_{K,L}(1)$ primes above $\sqrt N$ can divide that norm. In the second box, fix every coordinate except the constant coordinate. At each root modulo $p$ this last coordinate has at most one allowed residue class, hence $O_K(1)$ choices. The point bound gives $O_{K,L}(N^{-1/2})$ total mass per root. Summing the two ranges and removing the boxes bounds the limsup of the large-prime probability by $O_L(K^{-2})+O_{K,L}(1/Y)$. First send $Y$ to infinity and then $K$ to infinity.

## Recovering the unrestricted exponential rate

Every modular root of $C$ is a root of the reduction of at least one of its finitely many rational irreducible factors. The two preceding estimates therefore prove that the probability of a common maximal ideal above primes exceeding $Y$ tends to zero in the successive limits $N\to\infty$, $Y\to\infty$. Together with finite-quotient convergence this proves (2).

For arbitrary width $n$ use $N=\lfloor n/L\rfloor$ full blocks and require identical binary digits in the leftover positions of each difference. Their cost is bounded below by $2^{-2L}$ for both tails together. The full-block native events have probability $\rho_L(P)^{2N}$, where $\rho_L$ is the ordinary two-word return probability. Thus (2) bounds the limsup exponent in (1) by $-2\log\rho_L(P)/L$ for every sufficiently large fixed $L$. Sending $L$ to infinity gives (1), since the unrestricted event requires two independent returns and concatenation gives existence of their native exponent. The block construction establishes equality of exponential rates. Its positive limiting density (2) pertains to the block-conditioned law.

For the explicit signed choice $P$ equal to Lehmer's polynomial and $C=P(T^{11})$, equation (1) permits three disjoint raw generators to realize the principal source at native cost. With one independent tail the cofactor norm, conditioned on a native return and with the unit seed planted, instead has simple prime divisors of product exceeding $\exp(n/100)$ carrying spurious scalar roots of high order, except with exponentially small probability. [The two-generator obstruction](what-exact-integral-generation-costs-two-disjoint-signed-relations.md#an-extra-root-in-characteristic-above-the-thirty-second-power-of-the-width)

## When a single signed cofactor is unavailable

For the principal target $(P)$ in (1), there is an exact replacement for the signed unit-seed hypothesis. Require that the ideal generated by $A$ and **all** signed $P$-relations equals $(P)$. This condition is necessary even to realize the target using arbitrarily many signed polynomials. It is sufficient for (1) and (2). Indeed in $R$ a finite list of signed-return cofactors $D_j$ then generates the unit ideal. The vectors $T^iD_j$ for $0\le i<d$ generate $R$ additively. Every one occurs with positive probability in any sufficiently long native-return block. In every finite quotient a nontrivial character is nontrivial on at least one vector of this finite generating set after any rotation. At any extension-field mark some $D_j(x)$ is nonzero, so (3) holds with a common positive lower bound for its mass and the zero mass. In the cyclotomic lattice bound the vectors generate the full additive lattice. Each power-basis vector is a fixed integral combination of them, so the sum of squared phase distances for these generators bounds a positive constant times the sum for a basis. All three estimates therefore persist. If the generating-ideal condition fails, the probability of the principal target is identically zero.

There is also an unconditional fixed-ideal formulation for every nontorsion $P$ admitting a nonzero signed relation. Let $G$ be the full monic gcd over $\mathbb Q$ of all its signed relations, including cyclotomic factors and multiplicities. Choose signed relations $A,V$ with actual monic gcd $G$ and with $A$ monic of unit constant coefficient. Such a pair exists by trimming and combining finitely many valuation witnesses on disjoint supports. Put $I=(A,V)$ in $\mathbb Z[T]$. The same disjoint tails now satisfy
```math
      \lim_{n\to\infty}-\frac1n\log\Pr((A,B_1,B_2)=I)=2\lambda_2(P).   \tag{4}
```
Thus the full raw ideal can be fixed exactly at the native rate even when it has finite positive index in $(G)$. The index is fixed by the chosen source and signed witnesses. [Construction of the two witnesses](what-exact-integral-generation-costs-two-disjoint-signed-relations.md#an-integral-test-using-one-cut-of-the-two-colors)

To prove (4) now let $C=A/G$, $D=V/G$ and $R=\mathbb Z[T]/(C)$. Since $C,D$ are rationally coprime, multiplication by $D$ is injective on $R$ with index $`e=|\mathop{\mathrm{Res}}(C,D)|`$. Two ordinary words agreeing at $P$ always agree modulo $G$ by the definition of $G$. Among each such fiber their residues modulo $I$ take at most $e$ values, since $(G)/I$ has order $e$. Cauchy–Schwarz gives
```math
              \rho_L(P)/e\le \Pr(Z_{\rm block}\in I)\le\rho_L(P).
```
Condition all blocks on this integral event. For each block $Z$ the class of $Z/G$ belongs to $DR$, so there is a unique class $H_Z\in R$ with $[Z/G]=D H_Z$. This transformation commutes with shifts. The distribution of $H_Z$ is symmetric and has positive mass at $0,1,T,\ldots,T^{d-1}$ using the signed blocks $T^iV$. Here $d=\deg C$ in the new ring. Equality of $(A,B_1,B_2)$ with $I$ is precisely generation of $R$ by the transformed tails, since $D$ is injective and monomial shifts are units modulo $C$. The finite-quotient, nontorsion-root and cyclotomic arguments give (2) for the transformed tails at each fixed sufficiently large $L$. Sending $L$ to infinity proves (4). For $C=1$, $A=G$ and the two tail memberships alone suffice.

## An uncut finite test without a prescribed source

Let $b_n\to\infty$ be positive integers with $b_n=o(n)$. Sample three independent ordinary binary differences of widths $b_n,n,n$ and place them in disjoint consecutive intervals, starting the first at zero. Call them $A,B_1,B_2$. Require $A(0)\ne0$. Test whether their actual monic rational gcd $G$ has a nontorsion factor and
```math
                      [(G):(A,B_1,B_2)]\le b_n .
```
The exact exponential rate per long width of this event is
```math
                   2\inf_P\lambda_2(P),                                  \tag{5}
```
where $P$ ranges over monic nontorsion irreducible unit polynomials. In particular the event has a positive exponential rate if and only if Lehmer's conjecture holds. The index cutoff can independently be replaced by any prescribed sequence tending to infinity.

Indeed expose $A$ with nonzero constant term. At most $b_n$ candidate irreducibles divide it. Its two independent tails both return at any fixed candidate with probability $\rho_n(P)^2\le\exp(-2n\lambda_2(P))$ by concatenation. This bounds the liminf exponent by (5) from below. For the reverse, any $P$ without a nonzero signed relation has $\lambda_2(P)=\log 2$. Lehmer's degree-ten polynomial has $\lambda_2(P)\le\log\tau<\log2$. Thus the infimum is approached by polynomials admitting signed relations. Fix any such $P$ and use the signed witnesses of (4). In the first short interval there is probability at least $4^{-b_n}=\exp(-o(n))$ of seeing precisely its fixed witness $A$ padded by zeros. The event in (4) for its two long tails now gives the required gcd and a fixed finite index within the growing cutoff. This proves (5). The final equivalence follows from $I(\log M(P))\le\lambda_2(P)\le\log M(P)$ with $I$ positive and increasing on positive arguments. [Native support and maximum-atom inequalities](three-ordinary-words-at-every-superlinear-degree-window.md#the-rate-at-one-unit)
