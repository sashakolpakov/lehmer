# How many sign orientations of a parity mask lift to a reciprocal factor

Fix a width $`m`$ and an even degree $`2\le d<m`$. Let $`R`$ be a monic reciprocal polynomial of degree $`d`$ over the field of two elements with constant term one. Draw a binary polynomial $`J`$ uniformly from the multiples of $`R`$ of degree less than $`m`$, including zero. At each occupied site of $`J`$, independently assign a fair sign. Write $`D`$ for the resulting signed polynomial. This is exactly the difference of two independent fair words conditional on $`R`$ dividing their symmetric difference modulo two. Conditioning further on unequal words costs at most $`(1-2^{-(m-d)})^{-1}`$ in upper bounds.

Set $`b=\lfloor(m-d)/d\rfloor`$. There is an absolute constant $`C`$ such that, for $`b\ge1`$, the conditional probability that $`D`$ has **any** monic reciprocal integral divisor of degree $`d`$, with constant term one and reduction $`R`$, is at most

```math
                         \min\{1,(C b^{-1/4})^d\}.                              \tag{1}
```

The same bound already holds for the less restrictive test over an explicit finite ring, with its modulus of order $`\sqrt b`$ as described below. If the integral divisor must be irreducible and have logarithmic Mahler measure at most a fixed $`S`$, the bound improves to

```math
                         \min\{1,e^{o_S(d)}(C b^{-1/2})^d\}.                    \tag{2}
```

One can require the divisor in (2) to be noncyclotomic. Both bounds average over masks satisfying the prescribed exceptional parity condition. For example, if $`v`$ is either upper bound, at most a fraction $`v^{1-\theta}`$ of those masks have a successful sign fraction exceeding $`v^\theta`$, for any fixed $`0<\theta<1`$. A separate deterministic bound below works from a given mask without averaging.

## The exact conditional orientation law

Represent $`J,R`$ by polynomials with zero-one coefficients. Write each sign as $`1-2e_j`$, with independent fair bits $`e_j`$ on the support of $`J`$. Thus $`D=J-2E`$, where $`E`$ ranges over the submasks of $`J`$. For $`n=2^l`$, fix any monic reciprocal lift $`F`$ of $`R`$ modulo $`2n`$ of degree $`d`$, with constant term one. There are exactly $`n^{d/2}`$ such lifts. Their coefficients below the leading and above the constant coefficient are determined by $`d/2`$ entries.

In the free rank-$`d`$ quotient modulo $`F`$ over the integers modulo $`2n`$, the power-basis coordinates of $`J`$ are even. Their halves define a vector $`a=a(F,J)`$ modulo $`n`$. Write $`v_j`$ for the power-basis vector of $`T^j`$ in the same quotient reduced modulo $`n`$. Character orthogonality gives the following exact formula conditional on $`J`$.

```math
 \Pr(F\mid D\bmod 2n\mid J)
 =\frac1{n^d}\sum_{u\in(\mathbb Z/n)^d} e^{-2\pi i u\cdot a/n}
       \prod_{j\in\mathop{\mathrm{supp}}J}
       \frac{1+e^{2\pi i u\cdot v_j/n}}2.                                    \tag{3}
```

If $`R`$ and $`J/R`$ are relatively prime modulo two, the events in (3) for distinct lifts $`F`$ are disjoint. To see this, suppose two factorizations coincide modulo two. Inductively, if their monic first factors and cofactors agree modulo $`2^i`$, subtract the two factorizations and divide by $`2^i`$ modulo two. The difference of their first factors after division has degree less than $`d`$, and its product with $`J/R`$ vanishes modulo $`R`$. Coprimality gives equality of the first factors and then the cofactors modulo $`2^{i+1}`$. The sum of (3) over reciprocal lifts is the exact all-lifts probability in this case.

Modulo four the overlaps have a linear-algebra formula even without coprimality. Write $`H=J/R`$ over the binary field, lift its coefficients to zero and one, and set $`C_0=(J-RH)/2`$ over the integers with these representatives. In the binary quotient $`A=\mathbb F_2[T]/(R)`$, put

```math
 W=\mathop{\mathrm{span}}\{T^j:j\in\mathop{\mathrm{supp}}J\},\qquad
 V=\{HG\bmod R:G(0)=0,\ T^dG(1/T)=G(T),\ \deg G\lt d\}.
```

A monic reciprocal lift has form $`R+2G`$. Its complementary factor can be written $`H+2K`$, so divisibility is equivalent to $`E=C_0-HG`$ in $`A`$. The reduction of $`E`$ is uniform on $`W`$. Consequently the probability of **some** reciprocal lift modulo four is

```math
 \mathbf 1_{C_0\in W+V}\;2^{\dim(W\cap V)-\dim W}.                            \tag{4}
```

In particular if $`R^2`$ divides $`J`$, all the mod-four lifts give the same orientation test. For $`R=T^2+T+1`$, direct enumeration illustrates both possibilities. On the support $`J=R`$, two of eight orientations pass each of the two lifts and the passing sets are disjoint. On $`J=T^4+T^2+1=R^2\bmod 2`$, the same two of eight orientations pass both lifts. They even pass all four reciprocal lifts modulo eight, because the product of $`T^2+cT+1`$ and $`T^2-cT+1`$ is $`T^4+T^2+1`$ modulo eight for every odd $`c`$.

## All levels with a prescribed binary reduction

Conditional on $`R\mid J`$, the entire mask is $`R H`$ over the binary field with $`H`$ a uniform width-$`m-d`$ word. Since $`R(0)=1`$, the first $`m-d`$ coefficients of $`J`$ are independent fair bits, by triangular back substitution. Take absolute values in (3) and discard every site after the first $`bd`$. Averaging over those independent coefficients bounds its expectation by

```math
 \frac1{n^d}\sum_u\prod_{j=0}^{bd-1}
 h((u\cdot v_j)/n),\qquad h(z)=\frac{1+|\cos(\pi z)|}{2}.
```

Each consecutive block of $`d`$ vectors is a basis over the integers modulo $`n`$. The first is the power basis and each later one is its image under a power of the invertible map of multiplication by $`T`$. Apply Hölder with exponent $`b`$ to the product of the $`b`$ block functions on the uniform finite group of characters. In each resulting sum the $`d`$ coordinates in that basis are uniform and independent. The upper bound for one fixed lift is therefore

```math
         \left(\frac1n\sum_{a=0}^{n-1} h(a/n)^b\right)^d
                     \le \left(\frac1n+\frac{C_0}{\sqrt b}\right)^d.          \tag{5}
```

Indeed $`h(z)\le e^{-c\|z\|^2}`$, where the norm denotes distance to the nearest integer. The Gaussian sum on the nonzero grid points is at most twice the corresponding decreasing integral on the positive half-line. Multiply (5) by $`n^{d/2}`$ and take a power of two between $`\sqrt b`$ and $`2\sqrt b`$ to prove (1), uniformly in the chosen binary polynomial.

For a fixed integral polynomial, integral divisibility implies success for every $`n`$. Let $`n`$ tend to infinity in (5) and take a union bound over the possible bounded-measure irreducibles of this degree. The catalogue has size $`\exp(O_S(d/\log(2d)))`$, uniformly in $`R`$. This proves (2). If only noncyclotomic divisors are wanted, delete the cyclotomic polynomials in this catalogue before the union. At any specified finite degree they can also be excluded by their residues with sufficiently large modulus. Every coefficient of either an integral monic degree-$`d`$ polynomial of measure at most $`e^S`$ or a degree-$`d`$ cyclotomic polynomial has magnitude at most $`e^S\binom d{\lfloor d/2\rfloor}`$ for $`S\ge0`$. Any modulus larger than twice that number distinguishes distinct such polynomials. [Bounded-Mahler catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

## A test for an individual mask

Let $`s=s(R,J)`$ be the maximum number of pairwise disjoint bases in $`\{T^j\bmod R:j\in\mathop{\mathrm{supp}}J\}`$, counting the sites individually. Each chosen binary basis remains a basis modulo $`n`$ for every lift $`F`$, since its determinant stays odd. For $`s\ge1`$, repeat the Hölder argument on these $`s`$ blocks at this fixed mask. Use the modulus of the individual sign characteristic function $`g(z)=|\cos(\pi z)|`$ in place of $`h`$. The single-lift probability is at most

```math
 \left(\frac1n\sum_{a=0}^{n-1}|\cos(\pi a/n)|^s\right)^d
                         \le(1/n+C_1/\sqrt s)^d.                              \tag{6}
```

Thus the bounds (1) and (2) hold pointwise with $`s`$ in place of $`b`$, after increasing the absolute constant. This uses a matrix calculation entirely on the binary mask. If $`t=\lceil\log_2(8d)\rceil`$ and $`L=\lfloor b/t\rfloor`$, a random admissible mask satisfies $`s\ge L/2`$ except with probability at most $`2^{-L/2}`$. For this, group the first $`b`$ consecutive full blocks into $`L`$ packets of $`t`$ blocks. Within one packet, if the span already chosen has codimension $`r`$, some $`r`$ vectors of the next full block form a basis modulo that span. Each survives independently with probability $`1/2`$, so the expected remaining codimension is at most $`r/2`$. The probability a packet fails to span is at most $`d2^{-t}\le1/8`$. The packets use independent mask bits. Failure of at least half the packets has probability at most $`2^L(1/8)^{L/2}`$, as claimed.

## A matching count in the range of dyadic mixing

At a fixed support with $`s`$ disjoint power bases, define

```math
 E_g(d,n,s)=\left(\sum_{a=0}^{n-1}|\cos(\pi a/n)|^s\right)^d-1.
```

For each reciprocal lift $`F`$, the conditional probability in (3) is between $`(1-E_g)n^{-d}`$ and $`(1+E_g)n^{-d}`$. Indeed the zero character contributes exactly $`n^{-d}`$. Apply the proof of (6) to the sum over nonzero characters alone. Every change of basis permutes the nonzero vectors, so the missing zero subtracts exactly one from each of the identical sums in Hölder. This proves the relative error. It tends to zero when $`s/(n^2\log(d+1))\to\infty`$, since the positive-frequency part of the unnormalized scalar sum is $`O(e^{-cs/n^2})`$ once $`s/n^2\ge1`$.

If $`R`$ and $`J/R`$ are relatively prime modulo two, uniqueness of the lift for each orientation now gives

```math
 (1-E_g)n^{-d/2}
 \ \le\ \Pr(\text{some reciprocal lift divides }D\bmod 2n\mid J)
 \ \le\ (1+E_g)n^{-d/2}.                                                      \tag{7}
```

The average over masks reaches the same conclusion with fewer blocks. Put $`E_h=(\sum_{a=0}^{n-1}h(a/n)^b)^d-1`$. Averaging the nonzero-character argument for (5) shows that the mean absolute error from $`n^{-d}`$ for each lift is at most $`n^{-d}E_h`$. Sum over the lifts. Except on a set of admissible masks of probability at most $`E_h/\epsilon`$, every mask with $`\gcd(R,J/R)=1`$ satisfies (7) with relative error $`\epsilon`$. Here $`E_h\to0`$ already when $`b/(n^2\log(d+1))\to\infty`$.

One can delete all residues of individual cyclotomic polynomials from (7). A nonconstant $`R`$ comes from at most two cyclotomic polynomials. Indeed write its possible index as $`2^a u`$ with $`u`$ odd. In characteristic two the reduction is the reduction of $`\Phi_u`$ raised to exponent one for $`a=0,1`$ or $`2^{a-1}`$ for $`a\ge2`$. This follows by factoring $`T^k-1`$ or by the cyclotomic doubling identity. Its roots have exact order $`u`$ and all have that prescribed multiplicity, since $`T^u-1`$ is separable. Thus $`u`$ is determined and at most two values of $`a`$ are possible. If deleting these residues leaves $`q`$ of the $`n^{d/2}`$ reciprocal lifts, the probability at a coprime mask with $`s`$ disjoint bases lies between $`(1-E_g)q/n^d`$ and $`(1+E_g)q/n^d`$. This gives the same leading term as (7) when $`E_g\to0`$ and $`n^{d/2}\to\infty`$. Such a surviving residue establishes divisibility only at the stated finite precision. It can still arise from a product of cyclotomic factors or fail to lift to any integral factor.

A sparse support can force a large exception even for nontorsion factors. For the degree-ten Lehmer polynomial $`A=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$, take $`R=A(T^q)\bmod2`$ and $`J`$ its nine-site support in any sufficiently long window. With probability $`2/2^9`$, the orientation is exactly $`A(T^q)`$ or its negative. Every root is nontorsion, and the degree-$`10q`$ reciprocal polynomial has Mahler measure $`M(A)`$ for every $`q\ge1`$. This example makes the role of the actual occupied bases in (6) explicit. The bounds on signs do not rule out all orientations of every exceptional support.
