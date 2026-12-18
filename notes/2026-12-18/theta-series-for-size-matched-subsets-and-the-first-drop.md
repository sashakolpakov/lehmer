# Theta series for size-matched subsets and the first drop

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $x\in\mathbb F_p^\times$, and take

```math
m=\left\lfloor\frac{\sqrt n}{3}\right\rfloor,\quad
B=\lceil4\ln(2m)\rceil,\quad r=1-1/B,\quad
\lambda=-\ln r,\quad K=\lceil12B\ln(2m)\rceil .
```

At each position $i$ use $K$ independent binary digits, where digit $h$ equals one with probability $r^{2h-1}/(1+r^{2h-1})$ for $1\le h\le K$. Write $U_i$ for their number of ones and take an independent second copy $V_i$. Define $c_j(p,x)$ as the probability that the two arrays at width $j$ have equal total size and equal weighted sum. Equivalently, for $D_i=U_i-V_i$ the two conditions are

```math
\sum_{i\lt j}D_i=0\quad\text{in }\mathbb Z,\qquad
\sum_{i\lt j}D_i x^i=0\quad\text{in }\mathbb F_p .
```

Use the same $r,K$ at every width in a ratio, and set $c_0=1$, $q_m=c_m/c_{m-1}$. These probabilities are rational.

**Theorem.** Fix any real $1<t\le2$ and any density-one set $\mathcal P$ of primes. The following are equivalent.

1. Every nontorsion algebraic unit has Mahler measure at least $t$.
2. At every sufficiently large prime, every multiplier of order at least $n$ satisfies $q_m\le(1-1/(3m))/t$.
3. At every sufficiently large prime of $\mathcal P$, every multiplier of order at least $n$ satisfies $q_m<1/t$.

In particular this tests the degree-ten benchmark at equality, and tests any smaller positive gap with the same rational statistic. If $`\mu_*`$ denotes the infimum over nontorsion units, then on every such $\mathcal P$,

```math
\limsup_{p\to\infty,\ p\in\mathcal P}\ \max_{\mathop{\mathrm{ord}}_p(x)\ge n}q_m(p,x)=1/\mu_*.
```

At $t$ equal to the degree-ten Salem benchmark, statement 1 is equivalent to absence of a first drop of the unrestricted dyadic scores. The equivalence does not establish statement 1. [The dyadic first-drop equivalence](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## From finite subsets to a theta series

Let $\Theta(v)=\sum_{k\in\mathbb Z}e^{-v k^2}$ and write $\rho_\lambda(L)=\sum_{z\in L}e^{-\lambda\lVert z\rVert^2}$ for a lattice $L\subseteq\mathbb Z^j$ of any rank. The generating function for the digit difference at a single position is

```math
F_K(z)=\prod_{h=1}^K\frac{(1+r^{2h-1}z)(1+r^{2h-1}z^{-1})}{(1+r^{2h-1})^2}.
```

The Jacobi triple product gives $F_\infty(z)=\Theta(\lambda)^{-1}\sum_{k\in\mathbb Z}r^{k^2}z^k$ on the unit circle. There is also an exact finite coefficient formula. Before dividing by the denominator, the coefficient of $z^k$ equals $r^{k^2}{2K\brack K+k}_{r^2}$ for $|k|\le K$, where the bracket is a Gaussian binomial coefficient. Pulling a monomial out of each negative-power factor gives the finite binomial product with successive exponents $1-2K,3-2K,\ldots,2K-1$, to which the finite $q$-binomial theorem applies. [Jacobi triple product, DLMF 20.5.3](https://dlmf.nist.gov/20.5.E3) · [Finite binomial expansion, DLMF 17.2.35](https://dlmf.nist.gov/17.2.E35)

Let $C_j^K(L)$ be the probability that the vector of differences belongs to $L$. Integrate $\prod_{i<j}F_K(z_i)$ on the compact subgroup of the $j$-torus annihilating $L$, with probability Haar measure. Character orthogonality gives $C_j^K(L)$. Every factor in the integrand is positive. At $a=r^{2h-1}$ the normalized factor is between $((1-a)/(1+a))^2$ and one. Therefore, uniformly in $j\le m$ and in the lattice,

```math
S_j(L)\ \le\ C_j^K(L)\ \le\ e^{\varepsilon_m} S_j(L),\qquad
S_j(L)=\frac{\rho_\lambda(L)}{\Theta(\lambda)^j},\qquad
\varepsilon_m=O\!\left(mB(2m)^{-24}\right).
\tag{1}
```

Indeed $\sum_{h>K}r^{2h-1}=r^{2K+1}/(1-r^2)\le B(2m)^{-24}$. Thus the ratio of successive finite probabilities is within factors $e^{\pm\varepsilon_m}$ of the Gaussian ratio. This relative comparison applies even to exponentially rare agreement events.

## The marked polynomial at the tested width

Suppose $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Consider all nonzero integer polynomials of degree below $m$, with coefficients of magnitude at most $K$, vanishing at $x$. It is enough to consider those having coefficient sum zero, since these are exactly the nonzero differences contributing to $c_m$. If none exists, the ratio is the single-site probability of zero, at most $e^{\varepsilon_m}/\Theta(\lambda)=o(1)$ by (1).

Otherwise choose for each such polynomial a primitive irreducible factor $P$ marked by $P(x)=0$, choosing positive leading coefficient. The content has absolute value at most $K<p$. To prove uniqueness, observe that each factor has measure at most $K\sqrt m$, and the nonzero resultant of any two distinct marked factors would be divisible by $p$ while being bounded in magnitude by $2^{m^2}(K\sqrt m)^{2m}<p$. Here $m^2\le n/9$ and $m\ln(K\sqrt m)=o(n)$. The resultant bound follows by bounding each difference of two roots $z,w$ by $2\max(1,|z|)\max(1,|w|)$ in the product formula. The measure bound uses Parseval's inequality and multiplicativity. The factor $P$ cannot be $T$ or $T-1$, since $x$ has order at least $n$. Nor can it be cyclotomic: the index of a cyclotomic polynomial of degree $d$ is at most $2d^2$, by the prime-power factorization of $\varphi$, and $2m^2<n$.

Consequently, within the digit box and through width $m$, the joint difference lattice is described by the primitive polynomial

```math
Q(T)=(T-1)P(T).
```

Every admissible difference is a multiple of both coprime factors over $\mathbb Q$, and hence of their product over $\mathbb Z$ by Gauss's lemma. Conversely every such multiple has both required vanishing properties. Hence both finite collision probabilities agree with those on the native coefficient lattices $L_j(Q)$ of integral multiples of $Q$ of degree below $j$. The infinite theta masses for the comparison (1) may now be taken on those native lattices.

## The strict upper bound from equal sizes

Write $a$ for the positive leading coefficient of $P$ and $b=\deg Q$. At $j>b$ let $\delta_j$ be the distance of the last shifted coefficient vector $T^{j-b-1}Q$ from the real span of the earlier shifts. Thus $\delta_j$ minimizes the coefficient two-norm of $Q$ times a real monic cofactor of degree $j-b-1$. At width $j$ the shifts form an integral basis of $L_j(Q)$ by Gauss's lemma, including when $a>1$. Slicing by the last cofactor coefficient $k$ gives a coset of $L_{j-1}(Q)$ at perpendicular distance $|k|\delta_j$. Gaussian mass in the parallel span is maximal at the centered translate by Poisson summation. This gives the upper bound

```math
\frac{S_j(L_j(Q))}{S_{j-1}(L_{j-1}(Q))}
\le\frac{\Theta(\lambda\delta_j^2)}{\Theta(\lambda)}.
\tag{2}
```

For every possible $P$, the root at one gives the lower bound

```math
\delta_j\ \ge\ M(P)\sqrt{\frac{j}{j-1}}.
\tag{3}
```

For a proof, let $\beta$ run over the roots of $Q$ with multiplicities. Replace each root outside the unit circle by $1/\overline\beta$, leaving all others fixed, and write $O(z)=\prod_\beta(1-\beta' z)$ for the resulting product. On the circle $|z^b Q(1/z)|=M(P)|O(z)|$. In fact $M(Q)=M(P)$ and $`|1-\beta z|=|\beta|\,|1-z/\overline\beta|`$ for exterior roots. The reversed real monic cofactor has constant coefficient one. Its product with $O$ therefore has the form $1+\sum_{i=1}^{j-1}u_i z^i$ and vanishes at one. Thus $\sum_i u_i=-1$ and $\sum_i |u_i|^2\ge1/(j-1)$. Parseval proves (3). This proof retains the leading coefficient in $M(P)$.

At the tested width put $v=\min(2,M(P))\sqrt{m/(m-1)}$. Since $\Theta$ decreases, (1)–(3) imply

```math
q_m\le e^{\varepsilon_m}\frac{\Theta(\lambda v^2)}{\Theta(\lambda)}
\le\frac{1}{\min(2,M(P))}
\sqrt{\frac{m-1}{m}}\left(1+o(1/m)\right)
\le\frac{1-1/(3m)}{\min(2,M(P))}.
\tag{4}
```

The error is uniform. Indeed $v^2\le6$ for large $m$ and $1/\lambda\ge B-1$. Poisson summation $`\Theta(s)=\sqrt{\pi/s}\,\Theta(\pi^2/s)`$ gives a relative upper error $O(\exp(-\pi^2(B-1)/6))=o(1/m)$ using just the dual zero term in the denominator. A nonzero qualifying relation ensures $m>b$. Any primitive, noncyclotomic $P$ marked as above either defines a nontorsion unit or has measure at least two, because its nonzero constant and leading coefficients are both bounded in magnitude by its measure. This proves implication 1 to 2, including the case without a nonzero relation. Statement 2 implies statement 3.

## Width monotonicity from theta correlation

Let $L_j$ be the size-matched relation lattice at any multiplier $x\ne0$ in the prime field, or the coefficient lattice of multiples of a fixed polynomial $Q$ with nonzero constant coefficient. At a fixed parameter $\lambda$ let $s_j=S_j(L_j)/S_{j-1}(L_{j-1})$. Then for every $1\le h\le j$,

```math
s_j\ge s_h .
\tag{5}
```

Indeed, in $L_{j+1}$ take the sublattices with last coordinate zero and with first coordinate zero. Deleting the zero and shifting in the second case identifies both isometrically with $L_j$. Their intersection has Gaussian mass $\rho_\lambda(L_{j-1})$. Regev and Stephens-Davidowitz proved that two sublattices of any lattice are positively correlated under its discrete Gaussian measure, via a quadratic theta inequality. Applying their theorem gives $\rho_\lambda(L_{j+1})\rho_\lambda(L_{j-1})\ge\rho_\lambda(L_j)^2$, hence (5). In the prime case the shift preserves the zero weighted sum because $x$ is invertible and preserves the sum of coefficients. In the native case it uses coprimality of $Q$ and $T$. By (1), at the same finite parameters the ratios satisfy $q_j\ge e^{-2\varepsilon_m}q_h$ through width $m$. [Regev and Stephens-Davidowitz, Theorem 5.1](https://arxiv.org/pdf/1502.04796#page=8)

For completeness the suffix comparison used for the fixed-source lower bound also admits an elementary asymptotic proof. Fix a monic $Q$ and $h>\deg Q$. At width $j\ge h$ let $U$ be $L_{j-1}(Q)$ padded by a final zero and $W$ its sublattice supported on the $h-1$ sites immediately preceding the final site. Choose the last shift $v_0=T^{j-b-1}Q$. Its distance from the span of $W$ is $\delta_h$. Decompose $U+k v_0$ into cosets of $W$. For every translate of $W$ in its span the Gaussian sum is its common zero-frequency term times a factor between $1-E$ and $1+E$, where

```math
E=\sum_{0\ne y\in W^*}\exp(-\pi^2\lVert y\rVert^2/\lambda).
```

Here $`W^*`$ is the dual in its span. It is fixed up to an isometry at fixed $h$. If $E<1$, project the remaining cosets orthogonally onto the complement of that span and pair each with its negative before adding $k v_0$. The two exponential weights after the shift have average at least the unshifted weight times $\exp(-\lambda k^2\delta_h^2)$, by $\cosh u\ge1$. Summing over cosets and $k$ yields

```math
s_j\ge\frac{1-E}{1+E}
\frac{\Theta(\lambda\delta_h^2)}{\Theta(\lambda)},\qquad j\ge h.
\tag{6}
```

The dimension in $E$ depends only on the fixed suffix length. The zero lattice has $E=0$. This proof and (5) both allow $j$ to grow arbitrarily fast as $\lambda\to0$.

## Sharpness at each fixed source

Fix a nontorsion unit with monic minimal polynomial $P$ and write $Q=(T-1)P$. At any fixed $h>\deg Q$, Poisson summation in the two fixed spans gives $s_h\to1/\delta_h$ as $\lambda\to0$ because the ranks differ by one and the covolume quotient is exactly $\delta_h$. The lengths $\delta_h$ tend to $M(P)$. To see the upper limit directly, the minimum defining $\delta_h/M(P)$ is, by the circle identity used for (3), the minimum norm of $O(z)C(z)$ with $C(0)=1$ and $\deg C\le h-1-b$. For $0<t'<1$ the Taylor polynomials of $1/O(t'z)$ approximate it uniformly on the closed unit disk and have constant coefficient one. As $t'\uparrow1$, $O(z)/O(t'z)$ tends to one almost everywhere on the circle. Each factor $(1-w)/(1-t'w)$ for $|w|\le1$ is bounded in magnitude by two, since $|1-w|\le |1-t'w|+(1-t')|w|$ and $|1-t'w|\ge1-t'$. Dominated convergence gives convergence in coefficient two-norm by Parseval. Together with (3) this proves the limit.

Consequently if $m\to\infty$ and $\lambda\to0$, then $s_m\to1/M(P)$ without any relative-growth assumption. For the lower limit first use (5) at an arbitrary fixed $h$, and then send $h$ to infinity. Estimate (6) gives the same conclusion. For the upper limit use (2), $\delta_m\ge M(P)$, and the one-dimensional Poisson formula. Estimate (1) transfers this to the finite statistic with the stated $B,K$.

Finally suppose a fixed nontorsion unit has $M(P)<t$. At all sufficiently large primes splitting completely in its normal closure, the reduction $x$ has order at least $n$ because for $1\le i<n$ the nonzero integral norm of $\alpha^i-1$ has magnitude at most $2^dM(P)^i<p$, where $d=\deg P$ and $M(P)<2$. For any digit difference $F$ of degree below $m$, the norm of $F(\alpha)$ when nonzero has magnitude at most $(Km)^dM(P)^{m-1}<p$. This proves equality of the finite partitions through width $m$ under reduction, including after imposing equal sizes. Thus $q_m(p,x)\to1/M(P)>1/t$ on these splitting primes. They have positive density by Chebotarev's theorem and so meet $\mathcal P$ in a set of positive density. This proves the converse. The limsup formula follows from (4) and the same fixed-source argument applied to measures approaching $`\mu_*<2`$.
