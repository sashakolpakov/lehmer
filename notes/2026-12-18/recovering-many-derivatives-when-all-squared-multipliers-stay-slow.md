# Recovering many derivatives when all squared multipliers stay slow

Use ordinary binary sums at the same prime and width, changing the multiplier by repeated squaring. If every reading stays slow, then at many multipliers the ordinary sum almost determines **all** its lifts to a high prime power, including the Hasse derivatives through the corresponding depth. The extra information per bit can be made smaller than any prescribed power of the original rate. We give a lower bound on the multiplicity forcing this.

## Statement in finite groups

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Put
~~~math
 y_j=x^{2^j},\qquad k=\lfloor\log_2 n\rfloor,\qquad
 m=\lceil4\log_2\ln n\rceil .
~~~
For any $J\ge k$ test all the multipliers $y_0,\ldots,y_J$. A binary word is $W=\sum_{i=0}^{n-1} b_i T^i$ with $`b_i\in\{0,1\}`$. Use independent uniform bits. Suppose
~~~math
         -\ln\max_a\Pr(W(y_j)=a\bmod p)\le ns
                           \qquad(0\le j\le J).                        \tag{1}
~~~
In particular (1) holds if all the ordinary supports have size at most $e^{ns}$.

At $y=y_j$ choose any integer lift $z$ and define the extra reading at depth $t$ by
~~~math
               W(z+V)\pmod{(p,V)^t}.
~~~
In other words read the coefficient of $V^l$ modulo $p^{t-l}$ for $0\le l<t$. This determines all $t$ Hasse coefficients over $\mathbb F_p$ and the sums at **every** lift of $y$ modulo $p^t$. Changing $z$ gives the same partition by translation in $V$.

**Theorem.** For each fixed $B\ge2$ there is $c_B>0$. For sufficiently large $p$ and sufficiently small $s>0$ in terms of $B$, set $t=\lfloor c_B/s\rfloor$. For every $0\le i\le J-k$ some $i\le j<i+m$ satisfies
~~~math
 \boxed{\displaystyle
   \max_{a\in\mathbb F_p}
      \#\{ W(z+V)\bmod(p,V)^t:\ W(y_j)=a\bmod p\}
                               \le \exp(n s^B).}                       \tag{2}
~~~
With $J=2k$ disjoint windows give $\gg\ln n/\ln\ln n$ distinct indices, at strides at most $n^2$. There are no exceptional primes. We count indices even if the multipliers repeat. Even with $J=k$ the conclusion concerns a stride below $2^m\le2(\ln n)^4$. This still leaves the positive rate at the initial multiplier open.

## A polynomial at each reading

Let $u=\ln\sqrt2$. At a multiplier $y$ use the integer kernel $\Lambda(y)$ of ordinary evaluation modulo $p$ on the first $n$ positions. Minimize over sublattices $M\subseteq\Lambda(y)$ the quantity
~~~math
               (n-\mathrm{rank}\,M)v+\ln\det M
~~~
and denote the minimum by $B_v(y)$. The determinant here is Euclidean covolume in the span. Choose a minimizer of largest rank. We take $L=\ln(1/s)$ and $v=(B+2)L$.

All $y_j$ have order at least $n$. Just before a first drop the order would lie in $[n,2n)$, which forces a positive absolute rate by the [cycle bound](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition), as in [the window argument](joining-short-windows-of-ordinary-power-strides-at-every-prime.md#joining-the-windows). For every $y=y_j$, $B_u(y)\le48ns$ by the [comparison with a binary atom](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). The codimension at $u$ is $O(ns/L)$ by [the active coordinate estimate](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#the-binary-count-at-every-prime). Using this lattice at $v$ gives
~~~math
                            B_v(y)\ll_B ns.                            \tag{3}
~~~

For a polynomial $F$ let $D_F(w)$ be the log volume of its first $w$ coefficient shifts. Write $G_j$ for the primitive gcd of all rows of the chosen minimizer at $y_j$, with positive leading sign. It exists by (3), since the zero lattice costs $nv$. The [shift and saturation argument (6)–(7)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#capturing-every-relevant-minimizing-lattice) gives
~~~math
 G_j(y_j)=0\bmod p,\qquad
             \deg G_j+D_{G_j}(4n)\le C_B ns.                           \tag{4}
~~~
Indeed in that argument the lattice made of translates at width $5n$ costs at most $5B_v(y_j)$. Its saturation consists of the shifts of the gcd. Its index is less than $p$ by (3), so the gcd still vanishes at $y_j$. The degree is at most the original codimension, and there is room for $4n$ shifts. Jensen gives $\ln M(G_j)\le C_B s$, forcing both end coefficients to have modulus one for small $s$ since the constant coefficient is nonzero by shift invariance. Every irreducible factor vanishing at $y_j$, called marked below, is nontorsion by [the cycle exclusion for small shift volumes](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#ordering-the-differences-of-exponent-vectors).

## A factor has to disappear

Fix $0\le i\le J-k$. Take any marked irreducible factor of $G_i$ and one of its roots $\alpha$. For an algebraic unit $\gamma$ write $P_\gamma$ for its minimal polynomial, $d(\gamma)$ for its degree and $H(\gamma)=\ln M(P_\gamma)$. Reduction at $\alpha\mapsto y_i$ marks $P_{\alpha^{2^l}}$ at $y_{i+l}$ for every $l$.

Suppose $P_{\alpha^{2^l}}$ divides $G_{i+l}$ throughout $0\le l\le m$. Then $\beta=\alpha^{2^m}$ has $H(\beta)\le C_B s$. Also
~~~math
      d(\beta)=d(\alpha)\frac{H(\beta)}{2^mH(\alpha)}
                         \ll_B \frac{ns}{\ln n\,(\ln\ln n)^3}.         \tag{5}
~~~
Indeed the absolute logarithmic height $H(\gamma)/d(\gamma)$ scales by the power. Use $d(\alpha)\le n$, $2^m\ge(\ln n)^4$ and the [degree lower bound and bounded-degree finiteness](joining-short-windows-of-ordinary-power-strides-at-every-prime.md#joining-the-windows) giving $H(\alpha)\gg(\ln\ln n/\ln n)^3$.

From now on **all** ordinary binary equality tests propagate without requiring further divisibility by the $G_j$. Take $\gamma=\beta^{2^r}$ with $0\le r\le k-m$ and $H(\gamma)\le h_0$ for a small absolute $h_0>0$. If a difference of two length-$`n`$ words vanishes at the reducing root but not at $\gamma$, its absolute norm is at least $p$ and at most
~~~math
        n^{d(\gamma)}\exp(nH(\gamma))\le
                 \exp(o(n)+n h_0)\lt p
~~~
by (5). The reverse implication holds by reduction. Thus the ordinary support sizes agree. At the finite multiplier the [binary support comparison](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives log size at most $96ns$. The [native binary estimate](prime-strides-with-full-width-binary-growth-at-every-very-slow-prime.md#preserving-the-binary-partition) bounds the log size below by $n I(H(\gamma))$ with $I$ increasing and positive on positive arguments. Taking $s$ sufficiently small forces $H(\gamma)<h_0/2$. Since $H(\gamma^2)\le2H(\gamma)$ the induction continues, starting at $\beta$.

This gives $H(\alpha^{2^k})<h_0/2$. On the other hand let $h$ be the gcd of $2^k$ and all positive exponents appearing in $P_\alpha$. The [cyclotomic containment estimate (1)–(2)](the-cyclotomic-field-between-a-unit-and-its-powers.md) gives for $\xi=\alpha^h$
~~~math
      d(\alpha)=h d(\xi),\qquad
      H(\alpha^{2^k})\ge\frac{2^k}{2h} H(\xi)
                         \gg\frac{2^k}{d(\alpha)}\gg 1.
~~~
Here $d(\xi)H(\xi)\gg1$ by the same degree bound, and $2^k>n/2$. Choose $h_0$ below the resulting absolute lower bound. This contradiction proves that for some $i\le j<i+m$,
~~~math
    A=G_j(T)\quad\text{has a marked factor }P
                 \text{ absent from }D=G_{j+1}(T^2).                  \tag{6}
~~~
In fact take the last power before the first failed divisibility. If $P$ divided $D$, evaluation at the corresponding root would give the next divisibility.

## Amplifying the resultant at a change

Both $A$ and $D$ vanish modulo $p$ at $y_j$. We claim that for every marked irreducible factor $R$ of $D$,
~~~math
         \boxed{\displaystyle
               \mathrm{ord}_R A\ \gg_B\ \frac1s\,\mathrm{ord}_R D .}  \tag{7}
~~~
In particular $R\ne P$. The amplification uses the full power of $p$ supplied by the multiplicity left over after taking a gcd.

By (4), splitting the shifts of $D$ into even and odd classes, both polynomials satisfy
~~~math
          \deg F+D_F(n)\ll_B ns\qquad(F=A,D).
~~~
Take an integer $1\le l\le c'_B/s$ for a small constant $c'_B$, so $\deg A+l\deg D\le n$. Put $C=\gcd(A,D^l)$. By the [resultant and shift inequality (3)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at common width $n$ and the [Toeplitz power estimate (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial),
~~~math
  \ln|\mathrm{Res}(A/C,D^l/C)|
      \le D_A(n)+D_{D^l}(n)
      \le D_A(n)+l^2(D_D(n)+\deg D/2)
      \ll_B ns l^2 .
~~~
Shortening a shift list cannot increase the log volume. Write $a=\mathrm{ord}_R A$, $b=\mathrm{ord}_R D$. The first quotient still contains $P$, and the second contains $R^{(lb-a)_+}$. Since $P$ and $R$ share $y_j$ upon reduction, their nonzero integer resultant is divisible by $p$. Multiplicativity yields
~~~math
             (lb-a)_+\ln p\ll_B ns l^2,\qquad
             a\ge lb-O_B(s l^2).
~~~
Choose $l=\lfloor c'_B/s\rfloor$, making $c'_B$ small enough that the error is at most $l/2$. This proves (7). A bound using only divisibility by $p$ once would give a square root loss here.


## The number of possible lifted words

Choose a marked $R$ of $D$, which exists since $D(y_j)=0\bmod p$. Decrease $c_B$ so that (7) guarantees $R^t\mid G_j$. Thus every row of the minimizing lattice $M$ at $y_j$ is divisible by $R^t$ in $\mathbb Z[T]$. In particular it vanishes in the extra reading, since $R(z+V)\in(p,V)$.

Project $\Lambda(y_j)$ orthogonally off the span of $M$ and scale by $e^{-v}$. Every sublattice of the resulting lattice has covolume at least one by [the minimizing span argument](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Indeed lifting a rank-$`r`$ sublattice back over $M$ would otherwise improve the minimum. In any nonempty ordinary fiber subtract one representative from all words. Their differences lie in $\Lambda(y_j)$ and the scaled projections have norm at most $e^{-v}\sqrt n$. Two identical projections mean that the original words differ by an element of $M$, since $M$ is primitive in $\Lambda(y_j)$. Thus equal projections give the same extra reading. They even give the same remainder modulo $G_j$ over the integers, so the estimate also bounds the number of those remainders in each ordinary fiber.

The [stable Gaussian point count with zero excess](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#the-binary-count-at-every-prime) now bounds the log number of projections by
~~~math
             -2n\ln(1-e^{-2v})+4\pi\mathrm e\,n v e^{-2v}
                      \le n s^B
~~~
for sufficiently small $s$, since $v=(B+2)\ln(1/s)$. This proves (2). In particular the entropy gain from the extra reading is at most $ns^B$ nats, for any distribution on binary words.

There is also a restriction on the new factor. Since $R^t\mid G_j$, (4) gives $\ln M(R)\ll_B s^2$. For remainders modulo $R^t$ the log support is at most $96ns+ns^B$ by (2) and the ordinary support bound. The [quadratic repeated-root bound (1)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md) therefore gives
~~~math
                \deg R\ll_B \frac{ns^3}{\ln(1/s)}.                    \tag{8}
~~~
Indeed if $r=t^2\deg R/n$, then $r\ln(2+1/r)\ll_B s$, first giving $r\ll_B s$ and then $r\ll_B s/\ln(1/s)$. There must be room for this repeated factor and the different disappearing factor in the very same polynomial of relations.

Consequently an all-slow sequence must exhibit these high multiplicities repeatedly when the list is long. The argument has not excluded such sequences, and fast growth at a powered multiplier alone would still leave the growth at $x$ to be proved.
