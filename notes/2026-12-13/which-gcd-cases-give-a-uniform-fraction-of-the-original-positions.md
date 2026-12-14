# Which gcd cases give a uniform fraction of the original positions?

At an input prime $q$ put $N=\lceil\log_2q\rceil$ and $a=\lfloor\log_2N\rfloor\ge6$. The multiplier has order at least $N$. If the list of $a$ powers has a collision, take a monic irreducible factor $P$ of a signed collision polynomial vanishing at that multiplier modulo $q$. All signed equalities on the list are then exactly the equalities at a root $\alpha$ of $P$. A set of positions with distinct binary sums satisfies the weighted cap, including at zero. We treat reciprocal $P=X^nF(X+X^{-1})$ of degree $2n$ and write $H=\ln M(P)$. [Short-list transfer and extraction](decoding-a-binary-power-cube-from-its-real-relation-space.md)

With $C_m(z+z^{-1})=z^m+z^{-m}$ define the fraction detected at the auxiliary prime $\ell$ by

```math
 g_\ell(m)=\frac{\deg\gcd(\overline F,\overline C_m^\ell-\overline C_m)}n .
```

For **every fixed** $\epsilon>0$ and $C>0$, if $g_\ell(m)\ge\epsilon$ for **either** $\ell=2$ or $\ell=3$ at any $1\le m\le Cn$, a constant $\delta(\epsilon,C)>0$ of the original positions can be retained. The constant applies to every polynomial shape, degree, input prime and time in this case. For instance $\epsilon=1/16$, $C=1$ gives at least **one position per 82,500** as a fraction of the list. When both gcds reach $3/8$ at the same time $m\le n$, the sharper joint estimate gives $2/45$. [Joint certificate and all-width extraction, equation (2)](a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## One prime and any fixed positive fraction

Put $R_2=3$ and $R_3=4$. Every solution to $z+z^{-1}\in\mathbb F_\ell$ satisfies $z^\ell=z$ or $z^\ell=z^{-1}$, so $z^{R_\ell}=1$. Thus $Y^\ell-Y$ divides $C_{jR_\ell}(Y)-2$ modulo $\ell$ for every positive $j$. Substitute $Y=C_m(T)$. Multiplication by $2-C_{jR_\ell m}(T)$ on $\mathbb Z[T]/F$ then has nullity at least $ng_\ell(m)$ modulo $\ell$, including when $\bar F$ has repeated factors. Its determinant is a nonzero integer since $\alpha$ is nontorsion. Smith normal form shows that each such determinant is divisible by $\ell^{ng_\ell(m)}$.

For $J\ge2$, take the product of these determinants for $1\le j<J$ with multiplicities $J-j$. For $V_J(Z)=\prod_{j=1}^{J-1}(1-Z^j)^{J-j}$ the Vandermonde determinant on $1,Z,\ldots,Z^{J-1}$ and Hadamard's inequality give $\sup_{|Z|=1}|V_J(Z)|\le J^{J/2}$. Its degree is $v=J(J-1)(J+1)/6$. Each trace embedding contributes $|V_J(z)V_J(z^{-1})|$, where $z$ is the $mR_\ell$-th power of one of the reciprocal roots in that pair. By the maximum modulus principle this is at most $J^J\max(|z|,|z|^{-1})^v$. Consequently

```math
 H\ \ge
 \ \frac{3n}{mR_\ell(J+1)}
 \left(g_\ell(m)\ln\ell-\frac{2\ln J}{J-1}\right).
 \tag{1}
```

Choose $J$ so $2\ln J/(J-1)<\epsilon\ln2/2$. Equation (1) gives $H>3\epsilon\ln2/(8C(J+1))$, independent of $n$. For the numerical example take $J=512$. Using $0.69<\ln2<0.7$, $\ln3>1$ and the separate values of $R_2,R_3$ gives $H>1/30000$ at either prime. Take $k=\lceil\ln3/H\rceil\le33000$ in the linked extraction inequality. Its parenthesis is at least $1/2-e^{-2}\sqrt{(\ln2)/2}>2/5$. This proves the announced fraction.

## A family with both gcds zero and at least 30% of the positions retained

Take $j\ge0$, $s=5^j$, $h=5s$, $2n=4s$. Suppose $P$ reduces modulo both $2$ and $3$ to

```math
 \Phi_h(X)=1+X^s+X^{2s}+X^{3s}+X^{4s}.
```

Every reduced root has order $h$ since $h$ is prime to six. For the trace of its $m$-th power to be scalar, $h$ must divide $m(\ell-1)$ or $m(\ell+1)$. This first occurs at $m=h>n$ at both primes. Thus **every gcd in the original time range has degree zero**.

Nevertheless $P$ divides $X^h-1$ modulo $6$. Therefore $\alpha^h-1\in6\mathbb Z[\alpha]$ and its nonzero absolute norm is at least $6^{2n}$. The triangle inequality at all embeddings bounds the same norm by $2^{2n}M(P)^h$. Hence

```math
                 H\ge (4/5)\ln3.
```

The extraction inequality with $k=1$ gives a fraction greater than $3/10$. Indeed $3^{8/5}>11/2$, $e^{9/8}>3$ and $\sqrt{(\ln2)/2}<3/5$. This works for **every** eligible lift in these congruence classes. They contain actual irreducible nontorsion examples at every $j$. One is $\Phi_h(X)-6X^{2s}$, which has a real root above one by its signs at one and infinity. It is irreducible modulo two because the order of $2$ modulo $5^{j+1}$ is $4\cdot5^j$, using $v_5(2^4-1)=1$ and lifting the exponent.

## Signed collisions with both gcds zero

There are also signed collision polynomials having this behavior. Set $s=11^j$, $h=11s$, and $2n=10s$. Every nontorsion reciprocal lift with reduction $\Phi_h$ at $2$ satisfies $H\ge(2/11)\ln2$. Indeed each $1-\alpha^{ih}$ lies in $2\mathbb Z[\alpha]$, for $i=1,2,3$. Their product with multiplicities $3,2,1$ is $V_4(\alpha^h)$, whose norm is divisible by $2^{12n}$. The same norm is at most $16^{2n}M(P)^{10h}$ by the circle bound for $V_4$. Division gives the claim. Since $2^{2/11}>1.1237$, at least $2/45$ of the original positions have distinct subset sums for every such marked factor.

In particular consider the actual signed return $P_j(X)=B(X^s)$, where

```math
 B(X)=X^{10}-X^9+X^8+X^7+X^6-X^5+X^4+X^3+X^2-X+1.
```

Modulo two this is $\Phi_h$ after substitution and is irreducible, since two has order ten modulo eleven and the integer $2^{10}-1$ is divisible by eleven exactly once. Modulo three all roots of $B$ have exact order $121$. This follows by polynomial division in $\mathbb F_3[X]$, which gives $X^{121}\equiv1\bmod B$ and $\gcd(B,X^{11}-1)=1$. Thus every root of $P_j$ modulo three has order $121s$. The orders $11s$ at two and $121s$ at three imply that $P_j$ is nontorsion, since reduction of a root of unity can only remove powers of the residue characteristic from its order. Neither scalar gcd sees a root through time $n=5s$. Each fixed $P_j$ also occurs as a collision polynomial on actual short prime lists. Completely split primes in its splitting field have positive density. Those at which a reducing root has order less than $\lceil\log_2 q\rceil$ have density zero, by counting dyadic prime divisors of the norms of $\alpha^v-1$ for $v=O(\ln q)$. Eventually the short list is wide enough to contain $P_j$. [Degree-one reductions and the order estimate](when-one-prime-certifies-a-failure-of-the-three-doubling-rate.md#prime-witnesses-from-one-fixed-unit)

## What remains in a finite split

A finite exhaustive partition suffices if every part has a positive bound independent of the degree. Equation (1) handles all gcds above any chosen positive cutoff together. In particular, along any sequence with retained fraction tending to zero, for every fixed $C>0$ one must have

```math
       \max_{\ell\in\{2,3\},\,1\le m\le Cn}g_\ell(m)\longrightarrow0 .
```

The time range cannot be made exhaustive just by choosing a larger fixed $C$. For each $\ell=2,3$ choose a generator of the subgroup of order $\ell^n+1$ in $\mathbb F_{\ell^{2n}}^\times$. Its degree is $2n$, since every proper subfield has at most $\ell^n$ elements. Its monic minimal polynomial is reciprocal, since the $\ell^n$-power map inverts the generator. Lift both reciprocal polynomials simultaneously coefficient by coefficient modulo $6$, keeping the polynomial monic and reciprocal with constant one. Subtracting a sufficiently large multiple of $6X^n$ gives a real root above one. The result is irreducible modulo two and hence over the rationals. For $n$ large compared with fixed $C$, the order $\ell^n+1$ exceeds $Cn(\ell+1)$ at each prime, so both gcds vanish throughout this entire range. The same construction works simultaneously for any prescribed finite set of auxiliary primes by the Chinese remainder theorem. This construction gives no sequence with vanishing retained fraction. A uniform positive estimate covering the whole remaining case is open.

A sparse polynomial over any auxiliary prime can detect a positive fraction of the degree even throughout this remaining regime. Its number of terms, the span divided by the degree, and the fraction detected suffice to give an explicit positive bound on the original positions. A separate discriminant estimate also pools residue roots with different return times. [Sparse modular polynomials](a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md) · [Pooling different return times](rotations-of-residue-roots-with-many-different-return-times.md)
