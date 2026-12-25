# Simultaneous parity counts at a growing list of periods

## A finite test with no prescribed pairing

Use an odd prime $p$ of bit length $n$ and an element $x$ of multiplicative order at least $n$. Write

~~~math
     Y_I=\sum_{i\in I}\{0,x^i\},\qquad
     s_*=\min_{\varnothing\ne I\subseteq[0,n)}\frac{\ln|Y_I|}{|I|}.
~~~

As in [the two-block test](signed-returns-on-two-copies-of-the-same-subset.md#a-test-on-long-blocks-in-the-prime-cycle), let $D$ be the first length $l$ with a collision between two distinct words with digits $0,\ldots,l^4$ at $1,x,\ldots,x^{l-1}$. Define

~~~math
        w(y)=\sqrt{y\ln(2+1/y)}\quad(y>0),\qquad
        \mathcal B_D(Q)=\sum_{q\in Q}w(q/D).
~~~

Fix $K\ge1$ and $\epsilon>0$. Choose a set $Q$ of positive integers with $\mathcal B_D(Q)\le K$. For example one can use **all** $2^j-1,2^j+1$ with $j\ge1$ and $2^j\le D$ for an absolute $K$. Indeed, counting down $i$ steps from the largest $j$, each term is $O(\sqrt{(i+1)2^{-i}})$.

Take a length $L\le\min(n,KD)$. For each $q\in Q$ prescribe the parity of the number of occupied positions in **each** residue class modulo $q$. Define

~~~math
   G=\mathop{\rm lcm}_{q\in Q}(T^q-1)\ \text{ in }\mathbb F_2[T],
             \qquad M=(L-\deg G)_+ .
~~~

Here $a_+=\max(a,0)$ and the empty lcm is one. A consistent prescription leaves exactly $M$ free binary digits. Indeed the difference between two indicator polynomials modulo two has all the required zero parities precisely when divisible by $G$.

**Theorem.** If more than

~~~math
                 2^{(M-8D/9)_++\epsilon D}                          \tag{1}
~~~

different supports in $[0,L)$ with the prescribed parities can be signed to have one and the same sum modulo $p$, then

~~~math
             |Y_I|\ge\exp(c_{K,\epsilon}|I|)
                    \qquad(\varnothing\ne I\subseteq[0,n))          \tag{2}
~~~

for a positive constant depending only on $K,\epsilon$. Each support can choose arbitrary signs for its terms. It can also add an arbitrary even correction $2\sum_{i\in J}b_i x^i$ with $`b_i\in\{-1,0,1\}`$ and a fixed $J\subseteq[0,n)$ of size at most $KD$. All the signs and correction coefficients can vary with the support.

In particular, along any sequence with $`s_*\to0`$, in **every** consistent parity class the $2^M$ binary words have at least

~~~math
                      2^{\min(M,8D/9)-o_K(D)}                        \tag{3}
~~~

distinct sums. This remains true for any choice of one signing and correction per word. For $M\le8D/9$ one loses only $o_K(D)$ bits. The estimate for $M>8D/9$ allows many more free digits than the degree lower bound. With one period $q$, length $L=q+m$ and all parities zero, the support polynomial is $(1+T^q)W$ modulo two with $\deg W<m$. This recovers the paired test including overlaps.

## Counting every multiple of a period

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, with degree $d$ and $H=\ln M(P)$, where $M(P)$ denotes Mahler measure. Write $R_q=|\mathop{\rm Res}(P,T^q-1)|$. For $q\ge1$ and **every** integer $b\ge2$,

~~~math
       0\le\frac{\ln R_q}d
             \le\frac{\ln b}{b-1}+\frac{b+1}{3}\frac{qH}{d}.           \tag{4}
~~~

Indeed consider the [Vandermonde product](../2026-12-17/a-weighted-sum-of-short-residual-orders-at-a-prime-multiplier.md#the-finite-inequality)

~~~math
                V_b(Z)=\prod_{j=1}^{b-1}(1-Z^j)^{b-j}.
~~~

Its degree is $b(b^2-1)/6$. On the unit circle its modulus is that of the Vandermonde on $1,Z,\ldots,Z^{b-1}$ and is at most $b^{b/2}$ by Hadamard. The maximum principle applied to the polynomial and its reversal gives the same bound times $\max(1,|Z|)^{b(b^2-1)/6}$ everywhere. Evaluate at every conjugate of $\alpha^q$ retaining repetitions from $\alpha$. Since $T^q-1$ divides $T^{qj}-1$ and all resultants are nonzero integers, each $R_{qj}$ is a multiple of $R_q$. Thus

~~~math
 R_q^{b(b-1)/2}\le\prod_{j=1}^{b-1}R_{qj}^{b-j}
        \le b^{db/2}\exp\!\left(qH b(b^2-1)/6\right).
~~~

This proves (4). With $u=qH/d$ take $b=\max(2,\lceil\sqrt{\ln(2+1/u)/u}\rceil)$ to obtain

~~~math
                    d^{-1}\ln R_q\ll w(u)+u .                       \tag{5}
~~~

For $0<u\le1$ use $\ln b\ll\ln(2+1/u)$ and $b-1\ge b/2$. For $u>1$ take $b=2$.

## A sum over periods and primes

For each auxiliary prime $\ell$ let $G_\ell$ be any divisor over $\mathbb F_\ell$ of $\prod_{q\in Q}(T^q-1)$, allowing a finite multiset $Q$. Write $g_\ell=\deg\gcd(P\bmod\ell,G_\ell)$. The following bound holds for $0<H\le1$ with an absolute implied constant, where $B=\mathcal B_d(Q)$.

~~~math
        \boxed{\displaystyle
        \frac1d\sum_\ell g_\ell\ln\ell
            \ll B\sqrt{H\ln(2+1/H)}+B^2 H .}                       \tag{6}
~~~

Multiplication by the full product on $\mathbb Z[T]/(P)$ has determinant of absolute value $\prod_{q\in Q}R_q$. Its nullity modulo $\ell$ is the gcd degree with the full product, hence at least $g_\ell$. This follows by dividing both polynomials by their gcd. Row reduction modulo $\ell$ then shows that $\ell^{g_\ell}$ divides the determinant, including when factors are repeated. For $y>0$ use

~~~math
 w(Hy)\le\sqrt H\left(w(y)+\sqrt{y\ln(1/H)}\right),\qquad
                 \sqrt y\le w(y)/\sqrt{\ln 2}.
~~~

Sum (5) and use $\sum_{q\in Q}q/d\le B^2/\ln2$ to obtain (6). In particular when $B$ is bounded and $H\to0$, the **entire** logarithmically weighted gcd degree is $o(d)$.

## The length visible from the finite cycle

Argue along a putative sequence with $`s_*\to0`$. Use the [common lift and the projection estimate](signed-returns-on-two-copies-of-the-same-subset.md#two-readings-in-the-lift-suffice) with a mask attaining $`s_*`$. They give a nontorsion unit $\alpha$ reducing to $x$, with $`H\le2s_*`$ eventually and $D,d\to\infty$. Among words with a common reading at $x$, supported on a fixed set of $O_K(D)$ positions with coefficient norms $O_K(\sqrt D)$, the number of readings at $\alpha$ is $\exp(o_K(D))$. In detail, subtract a fixed word. For the projection of its differences the rank bound is $O_K(D)$, the squared radius is $O_K(D)$ and the parameter $t$ in that estimate tends to infinity. The logarithm of the projection count is $O_K(Dte^{-2t})$. Equal projections give equal readings.

We improve the comparison between $D$ and $d$ by counting a central part of a digit box. For fixed $\lambda>9/8$, take $l=\lceil\lambda d\rceil$, $A=l^4$, and independent uniform digits $a_i$ from $0$ to $A$ for $0\le i<l$. At each real embedding and one embedding per complex pair $z=\sigma\alpha$ consider the centered reading

~~~math
                    \sum_{i=0}^{l-1}(a_i-A/2)z^i .
~~~

Divide by $\max(1,|z|)^l$, using the same divisor on both real coordinates of a complex reading. The expected squared Euclidean norm in the resulting $d$ coordinates is at most $dl A^2$ by independence. At least half the words therefore lie in the ball of radius $A\sqrt{2dl}$.

In the original centered coordinates use cubes of side $1/2$. Two different algebraic readings cannot lie in one cube since the absolute norm of their nonzero difference would be less than one. After the divisions the boxes have volume $2^{-d}e^{-lH}$ and diameter at most $\sqrt d$. All boxes meeting the ball are inside the concentric ball enlarged by $\sqrt d$. The Euclidean ball of radius $R$ in $d$ dimensions has volume at most $(C R/\sqrt d)^d$, by integrating a Gaussian. The number of boxes used by the central half is at most $(C' A\sqrt l)^d e^{lH}$. Its logarithm is at most $(9/2)d\ln l+O_\lambda(d)$, while the log number of central words is at least $4l\ln l-\ln 2$. Two different words have equal readings at $\alpha$, hence also at $x$. Letting $\lambda$ decrease gives

~~~math
                         D\le(9/8+o(1))d.                           \tag{7}
~~~

## Bounding the size of one class of equal sums

Under (7), $\mathcal B_d(Q)=O_K(1)$ since $w$ is increasing and $w(2y)\le\sqrt2 w(y)$. Apply (6) to $G_2=G$ and take $G_\ell=1$ at other primes. Put $\bar P=P\bmod 2$ and $g=\deg\gcd(\bar P,G)$. We have $g=o_K(d)$.

Select one signed and corrected representative per support in the proposed family. There are $\exp(o_K(D))$ readings at $\alpha$ by the projection estimate. Within one reading the difference of any two representative polynomials is divisible by $P$ over the integers. Modulo two, the signs disappear and the corrections vanish. The differences of indicator polynomials are therefore divisible by both $\bar P$ and $G$. If $\deg G\ge L$ there is only one support. Otherwise, fixing a reference support, the possible differences lie among the multiples of $\mathop{\rm lcm}(\bar P,G)$ of degree less than $L$. There are exactly

~~~math
                        2^{(M-d+g)_+}
~~~

such multiples. Since $d-g\ge(8/9-o_K(1))D$ by (7), after summing over the readings this contradicts (1). Thus (2) holds. Dividing $2^M$ by the maximum number of words per sum proves (3).

There is also a quantitative bound for arbitrary finite $Q$. Keep the restrictions on $L,J$ and the threshold (1), and drop the restriction on $\mathcal B_D(Q)$. For any real $Z\ge D$ satisfying $\sum_{q\in Q}w(q/Z)\le1$ we have

~~~math
                         s_*\gg_{K,\epsilon} D/Z .                  \tag{8}
~~~

Indeed, along a sequence violating (8) we have $`s_*Z/D\to0`$, so the same lift gives $U=HZ/d\to0$ by (7). In (5) write $u=U(q/Z)$. Summing as in (6) bounds $g\ln2/d$ by $O(\sqrt{U\ln(2+1/U)}+U)$, which tends to zero. This gives the same contradiction. One may compute the bound using a different list of periods covering the given ones by divisibility. More precisely, keep $M$ from the original constraints, but use any list $Q'$ in the condition on $Z$ such that each $q\in Q$ divides at least one member of $Q'$. Then $G$ still divides the product for $Q'$, which is all the gcd estimate requires.

## Factors of many different degrees over a finite field

Here is a separate consequence for the minimal polynomial, uniform even when $\ell$ varies. Fix $C>0$ and $\eta>0$. Set

~~~math
       J=\lfloor\log_\ell(Cd\ln\ell)\rfloor .
~~~

For every $1\le j\le J$ count the irreducible factors of $\bar P=P\bmod\ell$ of degree $j$, and the self-reciprocal irreducible factors of degree $2j$. A self-reciprocal factor here means that its roots are closed under inversion. With $i=J-j$, cap each multiplicity at

~~~math
         b_j=\ell^{\max(0,\lfloor i-(2+\eta)\log_\ell(1+i)\rfloor)} .
~~~

If a factor qualifies twice use the larger cap, counting it only once. Let $E$ be the resulting total degree, zero for $J<1$. Then for $0<H\le1$,

~~~math
              \boxed{\displaystyle E/d\ll_{C,\eta}
                                \sqrt{H\ln(2+1/H)}.}                \tag{9}
~~~

In particular a fixed positive fraction at these degrees, with the indicated multiplicity caps, gives a uniform height gap. No one degree needs a positive fraction.

Indeed a nonzero root of degree $j$ satisfies $z^{\ell^j-1}=1$. For a self-reciprocal irreducible of degree $2j$ inversion acts on the orbit as a nonidentity involution commuting with Frobenius. It is the $`j`$th power of Frobenius, so $z^{\ell^j+1}=1$. Since $b_j$ is a power of $\ell$, both multiplicities are covered by taking the two periods

~~~math
                        q=b_j(\ell^j\pm1)
~~~

at each $j$. Thus $E\ln\ell\le\sum_q\ln R_q$, with repetitions allowed. Each such period satisfies

~~~math
        q/d\le 2C\ln\ell\left(2^{-i}+(1+i)^{-2-\eta}\right).
~~~

Write $a_i=2^{-i}+(1+i)^{-2-\eta}$. Both $\sum_i a_i$ and $\sum_i w(a_i)$ converge, the latter by comparison with $\sum_{i\ge1}i^{-1-\eta/2}\sqrt{\ln(2+i)}$. Since $\ln\ell\ge\ln2$, the displayed period bound gives $\sum_q w(q/d)\ll_{C,\eta}\sqrt{\ln\ell}$ and $\sum_q q/d\ll_{C,\eta}\ln\ell$. Apply (5) and the inequalities used in (6), then divide by $\ln\ell$. This gives (9).

The estimates leave open polynomials whose reductions have most of their degree outside these factors or above the multiplicity caps. In the finite test the missing step is forcing a class above (1) or obtaining a positive exponent by a different argument when all these classes are small. Many ordinary collisions on a long word alone give no such inference in this proof.
