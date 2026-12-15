# The first extra Fibonacci equality at a Salem reduction

Fix a Salem number $\lambda<2^{1/4}$ of degree $d$, let $\alpha=\lambda$ or $-\lambda$, and put $H=\ln\lambda$. On $m$ positions let $I_m(\alpha)$ be the set of sums $\sum_{j<m}e_j\alpha^j$ for binary words with no adjacent ones. In a quotient of $O=\mathbb Z[\alpha]$ by an ideal of finite index $D$, let $a_D$ be the first width where two such words with **different values in the number field** agree in the quotient, and $b_D$ the first width where all $D$ classes occur. With constants independent of the ideal,
```math
 a_D=W_D+O_\lambda(1),\qquad b_D=W_D+O_\lambda(1),\qquad
 W_D=\frac{\ln D-(d-2)\ln\ln D}{H}.                                \tag{1}
```
In particular this holds for every reducing root at every sufficiently large prime, with $D=p$. Below the window, every modular Fibonacci relation is divisible by the given minimal polynomial. Above it, choose one path word per different native endpoint, uniformly, and sample two independently. At each width $m\ge W_D+t$ with $t\ge0$, the fraction of their modular coincidences which are also native is at most $\min(1,C_\lambda e^{-Ht})$. The endpoint weighting matters to this last assertion.

## A real interval for both signs

More generally suppose a real conjugate has absolute value $\beta>1$. Put $q=1/(\pm\beta)$, with the sign of that conjugate, and let $K$ consist of all infinite sums $\sum_{j\ge0}e_j q^j$ without consecutive ones. The two possible initial blocks $0$ and $10$ give $K=qK\cup(1+q^2 K)$. Write $r=|q|$. For $q>0$ the convex hull of $K$ is $[0,1/(1-r^2)]$: maximize each pair of successive digits by taking its first site. For $q<0$ the hull is $[-r/(1-r^2),1/(1-r^2)]$, with the two alternating words attaining its endpoints.

The images of the positive-base hull overlap exactly when $r+r^2\ge1$. For the negative base, the right endpoint of the first image is $r^2/(1-r^2)$ and the left endpoint of the second is $1-r^3/(1-r^2)$, giving $r^3+2r^2\ge1$. Both conditions are equivalent to $\beta\le\phi=(1+\sqrt5)/2$. In that case the hull satisfies the same two-map identity as $K$, so contraction gives the whole interval. Each finite prefix covers a subset of a translate of $q^mK$. Comparing lengths and reversing the $m$ positions, which preserves legal words, proves
```math
                       |I_m(\alpha)|\ge\beta^m\qquad(1<\beta\le\phi). \tag{2}
```
When $\beta>\phi$ the first two images are disjoint, so every finite legal word has its own endpoint. At equality the one common point requires an extremal infinite tail in each branch. For the positive base one of those tails is the infinite alternating maximum; for the negative base both tails are infinite extrema. Two finite words extended by zeros cannot realize such a double coding. Thus the exact finite count for $\beta\ge\phi$ is $F_{m+2}$, counting the empty prefix in the usual Fibonacci convention $F_0=0,F_1=1$.

If the real conjugate is the only expanding one and $s$ conjugates have modulus one, a nonzero difference of width $m$ has absolute norm at most $C_\alpha\beta^m m^s$. This follows by summing a geometric series at every off-circle conjugate and using the bound $m$ at each neutral conjugate. If the difference belongs to the ideal, its principal ideal is contained there, so $D$ divides that nonzero integer norm. Thus, for $1<\beta\le\phi$,
```math
 \frac{\ln D-s\ln\ln D}{\ln\beta}-O_\alpha(1)
 \le a_D\le \frac{\ln D}{\ln\beta}+O(1).                               \tag{3}
```
The upper bound follows by pigeonholing (2). For a Pisot number and its negative $s=0$, giving an additive-constant window for the first extra equality. For every Salem number through $\phi$, both signs have the first-order limit $a_D/\ln D\to1/\ln\beta$. Complete coverage in (1) uses the additional bound $\lambda<2^{1/4}$.

## Covering the quotient with separated sites

Set $\gamma=\lambda^2$, $O_2=\mathbb Z[\gamma]$ and $s=d-2$. Distinct conjugates of $\lambda$ have distinct squares: an automorphism carrying one of an opposite pair to the unique expanding conjugate would give a second expanding conjugate. Thus $\gamma$ is Salem of degree $d$, and $O_2$ has finite index in $O$. The single-window theorem for $\gamma<\sqrt2$ states that in every ideal quotient of $O_2$ of index $D_2\to\infty$, the least *unrestricted* binary width giving full coverage is
```math
           (\ln D_2-s\ln\ln D_2)/\ln\gamma+O_\gamma(1).
```
It applies to any finite-index ideal of this order. The proof uses the integral norm lower bound $D_2$ for each nonzero ideal element to bound the covering radius of the scaled ideal lattice, and a fixed inner window meeting each remaining class. Its constants depend on the fixed Salem number. [Single-window theorem and ideal covering argument](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

At a prime reducing root the image of $O_2$ is already the full prime field since it contains the rational integers. Use only even sites. They read successive powers of $\gamma$ for either sign of $\alpha$, and are mutually nonadjacent. Doubling the unrestricted width at $\gamma$ proves the coverage upper bound in (1).

For a general ideal $\mathfrak a$ use its contraction to $O_2$. The index $D_2=|O_2/(O_2\cap\mathfrak a)|$ lies between $D/[O:O_2]$ and $D$. Fix a finite initial set of odd sites whose subset sums represent every additive class in $O/O_2$. Such a set exists because the odd powers generate those classes, and multiplication by $\gamma$ acts invertibly on this finite additive quotient, so each needed generator occurs arbitrarily often. Leave one vacant position after this fixed block and start the even lane beyond it. Its initial even shift multiplies by a power of $\gamma$, a unit of $O_2$, preserving complete coverage of the image of $O_2$. The two parts combined represent the full quotient while preserving the constraint. Their width cost beyond twice the single-window bound is fixed. Replacing $D_2$ by $D$ changes the estimate by $O_\lambda(1)$.

## Distinct native values and the fraction of extra equalities

For all sufficiently large widths,
```math
                         |I_m(\alpha)|\asymp_\lambda\lambda^m m^s.       \tag{4}
```
For the lower bound, at even sites the unrestricted native supports at $\gamma$ have size at least $c_\gamma\gamma^k k^s$ on $k=\lceil m/2\rceil$ positions. This also follows directly from the single-window theorem: take the ideal $hO_2$, of index $h^d$, with $h=\lfloor(c\gamma^k k^s)^{1/d}\rfloor$. For sufficiently small fixed $c>0$ the covering width is at most $k$, so there are at least $h^d$ native values. For the upper bound, the Minkowski embeddings lie in a box with expanding radius $O_\lambda(\lambda^m)$, contracting radius $O_\lambda(1)$, and neutral radii $O_\lambda(m)$. Counting translates of a fixed lattice cell gives the bound in (4).

The upper bound in (4) gives the coverage lower bound in (1). Its lower bound gives the first-extra-equality upper bound there, by taking a sufficiently large fixed additive offset so the native support exceeds $D$. The norm estimate in (3) supplies the lower bound for that first equality. Finally, two independent uniformly chosen native endpoints agree natively with probability $1/|I_m(\alpha)|$ and agree after reduction with probability at least $1/D$ by Cauchy–Schwarz. Their conditional native-agreement probability is therefore at most $D/|I_m(\alpha)|$. Equation (4) gives the stated exponential bound beyond the window.

For two uniform *words* one instead has the general estimate $D\exp(-m J(H))$, where $J(H)$ is any native Fibonacci min-entropy lower bound per site. Indeed native collision probability is at most the native peak, and modular collision probability is again at least $1/D$. One can take $J(H)\ge H(1-C e^{-c/H})$ for sufficiently small $H>0$. The additive-constant transition for uniformly chosen native endpoints does not require a corresponding estimate for uniformly chosen words. [Native word estimate (2)](the-largest-fibonacci-coefficient-in-a-cyclic-subset-sum.md#the-native-multiplicity-estimate)

## A finite example for both signs

Lehmer's polynomial $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ vanishes at $17$ modulo $23$. Its reflected polynomial vanishes at $6$. Through width nine every native Fibonacci word has a different endpoint, since its degree is below ten. The modular support sizes at widths one through nine are respectively
```text
17    2  3  5  7  11  14  18  21  23
 6    2  3  5  8  11  17  20  22  23
```
Thus the first extra equality occurs at width four or five according to the sign; complete coverage occurs at width nine for both. The table follows from $I_m=I_{m-1}\cup(x^{m-1}+I_{m-2})$ starting with $`I_{-1}=I_0=\{0\}`$.
