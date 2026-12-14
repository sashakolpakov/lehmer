# Rotations of residue roots with many different return times

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, of degree $d$ and logarithmic Mahler measure $H$. Suppose first that $P\bmod\ell$ is squarefree at each prime in a finite set $S$, and write $D_\ell$ for its set of $d$ geometric roots. For $s\ge1$ prime to these primes define

```math
 A_{\ell,s}=\frac1{sd}\sum_{\zeta^s=1}|D_\ell\cap\zeta D_\ell|,
 \qquad e=[\mathbb Q(\alpha):\mathbb Q(\alpha^s)] .
```

This fraction measures how many roots stay in the set after a uniformly chosen rotation. The roots may have different multiplicative orders. Then

```math
 \sum_{\ell\in S}(sA_{\ell,s}-e)\ln\ell
 \le e\ln(d/e)+2s(1-e/d)H.                                      \tag{1}
```

In particular, suppose distinct conjugates of $\alpha$ never have a root of unity as their ratio. Then $e=1$ for every $s$. If $d\to\infty$, $s/\ln d\to\infty$, and $A_{\ell,s}\ge\delta_\ell$ at the primes of $S$, then $\liminf H\ge\frac12\sum_\ell\delta_\ell\ln\ell$. More generally the same conclusion holds if $e\ln(2d)/s\to0$. Any strict positive lower bound for $H$ gives a positive fraction of dissociated original positions at every width and on the short prime list whenever $P$ is the marked collision factor. [All-width extraction and short-list transfer](a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## Counting pairs of roots with the same power

Put $f=\mathop{\mathrm{MinPoly}}(\alpha^s)$ and $b=d/e$. Its logarithmic measure is $(s/e)H$ by counting the $e$ extensions of each embedding. Each $f$-root occurs $e$ times among the $s$-th powers of the roots of $P$. For each $z$ in the residue field closure, put $`c_z=|\{x\in D_\ell:x^s=z\}|`$. The multiplicity in the reduction of $f$ is $c_z/e$. Counting ordered pairs gives $\sum_z c_z^2=sdA_{\ell,s}$.

Squarefree reduction puts the splitting field of $P$ inside the maximal unramified extension of $\mathbb Q_\ell$, by lifting its simple roots there. Two distinct conjugates of $\alpha^s$ with equal reductions have difference of valuation at least one, normalized by $v(\ell)=1$. Consequently

```math
 v_\ell(\mathop{\mathrm{disc}} f)\ge
 \sum_z(c_z/e)(c_z/e-1)=b(sA_{\ell,s}/e-1).
```

The absolute discriminant is an integer and is at most $b^b M(f)^{2(b-1)}$ by Hadamard's inequality for the Vandermonde rows. Combining the primes gives (1).

There is a related bound allowing repeated residual roots if $e=1$. Define $A_{\ell,s}$ by replacing each intersection size by the degree of the gcd of $\bar P(X)$ and $\zeta^d\bar P(X/\zeta)$, retaining multiplicities. Then

```math
 \sum_{\ell\in S}(sA_{\ell,s}-1)\ln\ell
 \le \ln(sd)-d^{-1}\ln|\mathop{\mathrm{disc}}P|+2(s-1/d)H.           \tag{2}
```

Indeed the $s$ monic polynomials $u^dP(X/u)$, $u^s=1$, have mutually disjoint root sets because $e=1$. Their product is rational and monic integral. At a prime above $\ell$ in the cyclotomic field of the $s$-th roots, the valuation of a pairwise resultant is at least the gcd degree of its two reductions. This is the nullity of multiplication by one polynomial modulo the other, and the valuation bound follows by Smith normal form over the local integers. The cyclotomic field is unramified at $\ell$ and the $s$ rotations reduce bijectively to the $s$ rotations in the residue field. Summing over ordered distinct rotations gives $(s^2dA_{\ell,s}-sd)\ln\ell$ in the log discriminant of the product, in addition to the individual absolute discriminant product $|\mathop{\mathrm{disc}} P|^s$. The product polynomial has degree $sd$ and log measure $sH$, giving (2).

## A positive fraction from one densely occupied order, however large

Fix $\delta,\eta>0$ and an auxiliary prime $\ell$. Suppose at least $\delta d$ distinct roots mod $\ell$ have one exact order $r$ and these roots fill at least $\eta\varphi(r)$ of the primitive roots of that order. For units whose positive powers all keep degree $d$, these conditions give

```math
                  \liminf_{d\to\infty}H\ge(\delta\eta/2)\ln\ell. \tag{3}
```

The estimate allows $r/d$ to grow without a fixed upper bound. Taking $\delta=\eta=1$ covers every power-preserving irreducible lift of $\Phi_r$ for $r$ prime to $\ell$. For bounded degrees there is a positive minimum whenever $H\le1$, since bounded measure bounds every coefficient in fixed degree. Hence a positive lower bound for the retained fraction holds over all degrees in this class.

Here are details of the divisor choice, including its size for use in (2). Put $L=\ln d$. As $\delta d\le r$ and $\eta\varphi(r)\le d$, the elementary bound $\varphi(r)^2\ge r/2$ gives $r\le2(d/\eta)^2$. For any $s\mid r$ the primitive roots of order $r$ occupy, within each coset of $\mu_s$ they meet, a fraction

```math
 \rho=\prod_{p\mid s,\ v_p(s)=v_p(r)}(1-1/p).
```

Indeed in exponent coordinates a coset fixes the exponent modulo $r/s$. Primitivity excludes multiples of the primes of $r$, and only the displayed primes are free to vary to a multiple of themselves in an occupied coset.

One can choose $s\ge L^{3/2}$ with $\rho=1-o(1)$. If some exact prime power $p^v$ in $r$ is at least $L^2$, use $s=p^v$ for $p>\sqrt L$ and $s=p^{v-1}$ otherwise. If all exact prime powers are smaller, primes at most $L^{3/4}$ contribute at most $2L^{3/4}\ln L=o(L)$ to $\ln r$. At least two distinct larger primes divide $r$, since one exact prime power contributes at most $2\ln L$. Their product works. In all cases $\ln(sd)=O_\eta(\ln d)$.

Let $t$ count the observed distinct roots of exact order $r$. They lie in at most $\varphi(r)/(s\rho)$ cosets. Cauchy–Schwarz on their occupancies counts at least $t^2s\rho/\varphi(r)$ ordered pairs with quotient in $\mu_s$. Each pair counts in the corresponding rotated gcd, even if additional roots of $P$ are repeated. Thus $A_{\ell,s}\ge (t/d)(t/\varphi(r))\rho$. Now (2) proves (3).

## Many different small returns, each of vanishing degree fraction

Take the primes $u$ in $[y,2y]$ for $y>7$, let $k$ be their number, and take $s=5^{\lceil\ln y\rceil}$. Put

```math
 C(X)=\prod_{y\le u\le2y,\ u\ {\rm prime}}\Phi_{5su}(X),
 \qquad d=\deg C=4s\sum_u(u-1),\qquad n=d/2 .
```

For every nontorsion irreducible reciprocal $P$ of degree $d$ congruent to $C$ modulo $6$ and satisfying $[\mathbb Q(\alpha):\mathbb Q(\alpha^s)]=1$, one has

```math
 \liminf_{y\to\infty}M(P)\ge\sqrt6 .
```

Consequently for all sufficiently large $y$ more than $`30\%`$ of the original positions can be retained with distinct subset sums whenever such a $P$ supplies the signed equalities. In fact the all-width extraction at $k'=1$ gives an asymptotic lower fraction at least $1/2-e^{-5/4}\sqrt{(\ln2)/2}>3/10$. Every order $5su$ is prime to six, and each primitive order set is a union of whole $\mu_s$-cosets, since the fixed exponents modulo $5u$ already enforce primitivity. The reductions therefore have simple roots and $A_{2,s}=A_{3,s}=1$. Also $s/\ln d\to\infty$. Apply (1).

Despite this bound, both scalar trace gcds occupy $O(1/k)$ of the degree at every $m\le Bn$ for each fixed $B$. A primitive root $z$ of order $5su$ satisfies $z^m+z^{-m}\in\mathbb F_\ell$ only when $5su$ divides $m(\ell-1)$ or $m(\ell+1)$. For $\ell=2,3$ this forces $5su\mid m$. If two different primes $u$ were detected, their product would divide $m/(5s)\le Bd/(10s)=O_B(ky)$. The prime number theorem gives $k\sim y/\ln y$, so the last bound is smaller than $y^2$ for large $y$. At most one order contributes, and its $\varphi(5su)/d=O(1/k)$ bounds the trace gcd fraction by inverse pairing. Each individual order does return by time $5su=O(d/k)$.

These congruences admit irreducible power-preserving reciprocal lifts. At seven prescribe the minimal polynomial of an element of order $7^n+1$ in $\mathbb F_{7^{2n}}^\times$. This polynomial is reciprocal and has degree $2n$, since every proper subfield has at most $7^n$ elements. Lift its coefficients and the prescribed ones modulo six simultaneously, preserving reciprocity. Subtracting a sufficiently large multiple of $42(X^{d-1}+X)$ keeps both reductions. On $|X|=2$ the new degree-$`(d-1)`$ term then dominates the sum of the absolute values of the remaining terms including the linear term, since $2^{d-1}>2$. Rouché's theorem puts exactly one root outside that circle. Irreducibility follows modulo seven. A root-of-unity ratio between two distinct conjugates would carry under an embedding of the normal closure to two conjugates with the modulus of that unique exterior root. This proves the power-preserving assertion. The construction establishes existence in the algebraic congruence class. It does not assert that these particular large-root lifts divide a signed collision.

The universal positive fraction remains open for residual root sets with small rotation overlaps and small scalar gcds. Neither the existence of a densely occupied primitive order nor that of a large overlap is known for every possible small-measure source. [Scalar gcd bounds and the remaining regime](which-gcd-cases-give-a-uniform-fraction-of-the-original-positions.md)
