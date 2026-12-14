# One gcd class at the original prime, with a bound at every prime where the order drops

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Let $B_a(x)$ be the greatest number of positions in the first $a$ powers of $x$ passing the nonempty weighted test at every residue. Each subset $I$ has weight $2^{-|I|}$. Let $D_a(x)$ be the corresponding maximum for distinct subset sums.

For a list with a collision, take every minimal signed zero sum and all spacings between two positions in its support. Minimality means no nonempty proper subword with the same signs sums to zero. Let $g$ be the gcd of all these spacings, and set $y=x^g$. There are two possibilities.

* If $`\mathop{\mathrm{ord}}_p(y)\ge n`$, then $g_a(y)=1$ at the **same prime and original width**, and every passing selection at $y$ gives a passing selection of equal size at $x$.
* If $`\mathop{\mathrm{ord}}_p(y)<n`$, then $D_a(x)\ge\lceil1467a/5000\rceil$ at **every prime**. The bound improves to $\lceil1467a/2500\rceil$ whenever the minimal polynomial of the lifted power corresponding to $y$ is reciprocal.

Thus one uniform fraction $c>0$ for eligible colliding lists with $g=1$ gives the fraction $\min(c,1467/5000)$ for all inputs in the same range of primes. The reduction applies both to $B_a$ and to $D_a$. The gcd-one lower bound remains open. This sharpens the order-drop estimate of $0.2925a$ for sufficiently large primes in the [original permutation proof](../2026-12-13/removing-independent-residue-classes-without-shortening-the-original-list.md). The fractions here are lower bounds.

The same conclusion holds with a second gcd. On a colliding list, choose the irreducible marked polynomial $P$ of a collision at $x$. Let $h$ be the gcd of the positive exponents occurring in $P$ and write $P(X)=Q(X^h)$. Taking $y=x^h$ gives either an eligible mark with exponent gcd one, or the same order-drop estimates. In this version the reciprocal hypothesis is on $Q$. Either gcd gives an exhaustive reduction on its own.

## Transferring the entire mask

Use $s$ for the chosen stride. In the first version $s=g$. Every signed relation is a disjoint union of minimal subwords with the original signs, so two sums equal at $x$ agree separately in every exponent class modulo $s$. Dividing all spacings of the original minimal words by $s$ gives minimal words at $y$ on the shorter prefix of length $\lceil a/s\rceil$. Their spacings already have gcd one, which persists at width $a$. In the second version $s=h$. The short signed relations at $x$ lift to a root $\alpha$ of $P$. Here $\beta=\alpha^h$ has minimal polynomial $Q$ and $[\mathbb Q(\alpha):\mathbb Q(\beta)]=h$, so independence of $1,\alpha,\ldots,\alpha^{h-1}$ gives equality separately in every exponent class. Some nonzero signed lane polynomial vanishes at $\beta$, hence is divisible by $Q$, and $Q(y)=0$ in the prime field. Thus $Q$ qualifies as a marked factor at $y$ and its exponent gcd is one. [Original-prime lifting](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

For either version, send each residue class at $x$ in increasing order to a consecutive block of the same length at $y$, using disjoint consecutive blocks. Equality of the original sums implies equality within each block after multiplying its subtotals by the appropriate nonzero scalar. Adding gives equal sums at $y$. Each fiber at $x$ therefore maps into one fiber at $y$ under a permutation of the positions. Cardinality and the empty word are preserved. This proves $B_a(x)\ge B_a(y)$ and $D_a(x)\ge D_a(y)$ for the original **nonempty** cap, even in the zero fiber.

## The lower bound when the new order is small

Assume $s\ge2$ and $`u=\mathop{\mathrm{ord}}_p(y)<n`$. For $a\ge7$, the marked lift $\alpha$ exists and is nontorsion. For clarity, the signed resultant bound $a^{3a/2}<p$ holds because $n\ge2^a$. If the mark were cyclotomic of degree at most $a-1$, its order would be at most $2(a-1)^2<n$, contrary to eligibility. Put $\beta=\alpha^s$, $d=[\mathbb Q(\beta):\mathbb Q]$, and let $M$ be its Mahler measure. A nonzero minimal signed word in one class gives, after division of the spacings by $s$, a nonzero polynomial vanishing at $\beta$ of degree at most $\lfloor(a-1)/s\rfloor$. For $s=h$ the same follows by decomposing any nonzero collision at $\alpha$ into its lanes and using field independence. Hence $2\le d\le(a-1)/s$. In each original class the binary partition is exactly the one at $\beta$ on that class length by short-prefix lifting. Ordinary dissociated selections in all these classes can be united.

The nonzero integer norm of $\beta^u-1$ is divisible by $p$. Bounding each conjugate factor gives
```math
            p\le 2^d M^u,\qquad \log_2 M\ge1-\frac{d}{n-1}.
```
If the minimal polynomial $Q$ of $\beta$ is reciprocal and $y\ne y^{-1}$, the norm is divisible by $p^2$. Indeed the operator of multiplication by $X^u-1$ on the free integer module $\mathbb Z[X]/Q$ has a cokernel of dimension at least two after reduction modulo $p$: evaluation at the two distinct common roots $y,y^{-1}$ maps that cokernel onto $\mathbb F_p^2$. Its nonzero determinant is the norm up to sign. Thus the reciprocal case gives $\log_2 M\ge2-d/(n-1)$. For $a\ge21$ we have $u\ge n/s>2$.

For $a\le6$, one can keep $\min(2,a)$ positions since $x\ne\pm1$ when $a\ge2$. For $7\le a\le20$ and $d\ge3$, the first $d$ positions in each of the $s$ lanes exist and have distinct sums by linear independence at $\beta$. This gives at least $sd\ge6$ original positions. If $d=2$, the largest conjugate modulus of a nontorsion quadratic unit is at least $\varphi=(1+\sqrt5)/2$. Its conjugates are real, and the integral trace has magnitude at least one for norm $-1$ and at least three for norm $+1$. Every other position in each lane then has distinct sums since $\varphi^2>2$. These estimates cover every small width in the first bound.

The reciprocal estimate also holds at the small widths. The short-prefix transfer for $2\le a\le6$ follows from the sharper resultant bound $a^{3(a-1)/2}<p$ and the small-conductor check. In that range $s\ge2$ forces $d\le2$. A reciprocal nontorsion quadratic unit has largest conjugate modulus at least $(3+\sqrt5)/2>2$, which gives distinct sums on the entire lane. For $7\le a\le20$ the order satisfies $u\ge n/s>2$. If $d\ge6$ the first $d$ sites in each lane already give $sd\ge12$ distinct-sum positions. Otherwise the nontrivial irreducible reciprocal polynomial has even degree at most four and at most two exterior roots. Its largest conjugate modulus $b$ satisfies $b\ge\sqrt M\ge 2^{1-d/(2(n-1))}>17/10$. Keep positions $0,1\bmod 3$ in each lane. At the more expensive of the two residues the normalized sum of all smaller magnitudes is at most $(b^{-1}+b^{-3})/(1-b^{-3})<1$, because $b^3-b^2>2$. This gives at least two thirds of the sites with distinct sums, regardless of the argument of that conjugate. [Short-prefix transfer including the small widths](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For $a\ge21$,
```math
    \frac d{n-1}\le\frac{a-1}{2(2^a-1)}<\frac1{200000}.
```
Consequently $M^4>15999/1000$ in general and $M^2>15999/1000$ in the reciprocal case. For the first inequality use $16\cdot2^{-4/200000}\ge16(1-4\ln(2)/200000)>15999/1000$; the second has a smaller exponent loss.

For a unit of measure $m$, the signed-support covering inequality on any prefix of length $l$ gives the following lower bound for the dissociated fraction, for $0<q,t<1$:
```math
 \frac{D_l}l\ge
 \frac{\ln(1+q(1-t))-\ln\vartheta(-m^2\ln q)}{\ln(1/t)},\qquad
 \vartheta(v)=\sum_{k\in\mathbb Z}e^{-vk^2}.
```
Integer amplification lets one also use one half of this bound evaluated at $m=M^2$ for the original measure $M$, uniformly in the prefix length. [Support covering and proof of amplification](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#numerical-constant-and-integer-amplification)

Take $q=2/3$, $t=37/40$ and $z_0=q^{16}(2001/2000)$. For $m^2\ge15999/1000$, concavity gives $(3/2)^{1/1000}\le1+1/2000$, so $q^{m^2}\le z_0$. Since $k^2\ge1+3(k-1)$ for $k\ge1$, the theta term is at most $1+2z_0/(1-z_0^3)$. The following exact comparison certifies a strict lower bound of $1467/2500$ before amplification.

~~~python
from fractions import Fraction

q = Fraction(2, 3)
t = Fraction(37, 40)
z = q**16 * Fraction(2001, 2000)
ratio = (1 + q * (1 - t)) / (1 + 2*z / (1 - z**3))
assert ratio**2500 * t**1467 > 1
~~~

In the general case apply the amplified bound on each lane and sum to get $1467a/5000$. In the reciprocal case apply the unamplified bound and sum to get $1467a/2500$. Rounding up is valid because the sizes are integers.

## A positive fraction inside the gcd-one class

At widths $a\ge23$, let $`r=\mathop{\mathrm{ord}}_p(x)`$ at the eligible input itself and let $C$ be any positive integer with $r\le Cn$. Even if the spacings have gcd one, at least $1467a/(5000C)$ original positions have distinct sums. For a reciprocal mark at least $1467a/(2500C)$ positions have distinct sums.

Indeed take the original marked root $\alpha$ of degree $d<a$, or keep all sites if the list is already dissociated. The same norm argument at $x$ gives $C\log_2 M(\alpha)\ge1-(d+1)/n$. At a reciprocal mark it gives $C\log_2 M(\alpha)\ge2-(d+2)/n$. Here $r\ge n>2$ and $(a+1)/2^a<1/200000$. The same rational comparison applies after integer amplification by $2C$ in general and by $C$ in the reciprocal case. In particular, any sequence of eligible failures with retained fractions tending to zero must have $r/n\to\infty$ even after the gcd-one reduction.

For fixed $C$ the same fractions hold at all sufficiently large primes under the weaker hypothesis $\phi(r)\le Cn$, where $\phi$ is Euler's totient function. In the norm argument replace $X^r-1$ by $\Phi_r(X)$. Its resultant with the marked polynomial is divisible by $p$, and by $p^2$ in the reciprocal case, since $x,x^{-1}$ are distinct roots of exact order $r$. The root product gives $\ln p/\phi(r)\le\ln M(\alpha)+d\ln\lVert\Phi_r\rVert_1/\phi(r)$, with $2\ln p$ in the reciprocal case. The last error tends to zero uniformly on this schedule. Thus $C\ln M(\alpha)\ge\ln2-o(1)$, or $2\ln2-o(1)$ in the reciprocal case, which suffices by the strict rational margin above. Any sequence with vanishing retained fractions therefore gives gcd-one inputs with $\phi(r)/n\to\infty$. [Cyclotomic resultant and uniform coefficient bound](../2026-12-13/totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)
