# The binary collision rate up to the last fraction of the prime

Let $p$ be an odd prime, $b=\ln p$ and $x$ have multiplicative order $r$ modulo $p$. At length $j$ let $K_j$ be the negative log probability of agreement of two independent uniform subsets of $1,x,\ldots,x^{j-1}$. We give a lower bound valid before $K_j$ is within a vanishing fraction of $b$, even for lengths much greater than the bit length of the prime. The estimate retains a logarithmic contribution per dimension on top of the main term.

## A lower bound at a single length

Write $a=K_j/j$, $L=\ln(1/a)$. Assume that $a$ is sufficiently small, that either $j\le r$ or $\varphi(r)> b$, and that

~~~math
                         K_j\le (1-C\ln L/L)b                         \tag{1}
~~~

for a sufficiently large absolute $C$. At $j\le\lceil\log_2 p\rceil$ with order at least the bit length, these conditions hold automatically for sufficiently small $a$.

Let $`J(t)=\int_{-1/2}^{1/2} e^{-t y^2}\,dy`$ and

~~~math
      \Phi(H)=\ln\frac{J(\pi^2/(e^{2H}-1))}
                          {J(\pi^2/(e^{2H}-1)+\pi^2)} .
~~~

This is increasing from zero and $\Phi(H)=H-O(\sqrt H\exp(-\pi^2/(8H)))$ for small $H$ by the [truncation integral (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs).

**Theorem.** There is a monic integer polynomial $Q$ with unit constant coefficient, $Q(x)=0\bmod p$, of degree $1\le D\ll K_j/L$. It has a nontorsion irreducible factor vanishing at $x$ modulo $p$. For $H=\ln M(Q)$ we have

~~~math
      \boxed{\displaystyle
         K_j\ge j\Phi(H)+\frac D2\ln\frac{\pi}{2 e a}-O(aD).}          \tag{2}
~~~

The implied constants are absolute. Under the weaker assumption $K_j\le(1-C/L)b$, the same conclusion holds with $O(D)$ in place of $O(aD)$. One can use the positive log measure of the indicated irreducible factor in place of $H$ while keeping the same $D$. A stronger bound in the proof permits any number of disjoint blocks of length $D$ fitting in the first $j-D$ positions.

## A tie near the end of the word

Let $\Lambda_i$ be the integer kernel of evaluation at $x$ in width $i$ and choose the greatest-rank minimizer $M_v(i)$ in

~~~math
        B_v(i)=\min_{M\subseteq\Lambda_i}
                  \big((i-\mathrm{rank}\,M)v+\ln\det M\big).
~~~

Use covolumes in spans. Put $v_0=\ln\sqrt2$. We first give a rate comparison for any $x$ without an order restriction,

~~~math
           K_j\le B_1(j)\le K_j+O(K_j/L) .                            \tag{2a}
~~~

The first inequality follows from the [central section bound (1)](a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group), since $1>\ln2$. For the second, $B_{v_0}(j)\le48K_j$ by the [binary atom bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Put $k=\lfloor a^{1/4} j\rfloor$. If $B_1(k)=b$, the [block estimate (4)](the-total-log-excess-of-ordinary-binary-collisions-in-a-prime-cycle.md#a-tail-bound-with-a-cost-proportional-to-the-log-of-the-prime) gives $b-K_j\ll b e^{-c/a^{1/4}}$, proving (2a). That estimate only requires one full minimizing lattice, here available at $k$.

Otherwise take threshold $\lambda=\sqrt a$. Its first nonzero minimizer occurs by width $1+48K_j/\lambda=o(k)$, by deletion. Through $k$ the minima are below $b$, giving saturation and positive codimension. The [early recurrence argument](a-single-real-recurrence-for-the-binary-collision-probability-at-a-prime.md#choosing-one-recurrence-from-an-early-width) therefore gives two consecutive widths $M,M+1$ of order $O(j\sqrt a)$ whose minimizers are the shifts of a monic polynomial of degree $D_0\ll K_j/L$ with unit ends. The argument uses only the bound on $B_{v_0}(j)$ and saturation in this initial range. Let $h_j$ be the log Gaussian cost for this polynomial. The [upper comparison (5)](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#an-upper-bound-from-an-early-recurrence) with $q=C_1L$ gives

~~~math
         h_j-K_j\ll D_0(\sqrt a+qM/j)+M e^{-cq}+j e^{-c/\sqrt a}
                     \ll K_j/L
~~~

for sufficiently large absolute $C_1$. The [projected lattice calculation in (8)](the-total-log-excess-of-ordinary-binary-collisions-in-a-prime-cycle.md#a-comparison-across-and-beyond-the-crossing) gives $B_1(j)\le h_j+O(D_0)$. Indeed minimize the determinant in the projection, bound its log Gaussian mass by the negative log of this minimum plus $O(D_0)$, and test the preimage in $B_1(j)$. This argument works at every width. It proves (2a).

At threshold $\sqrt a$ translations of the first nonzero minimizer activate every site by width $\lfloor j/2\rfloor$. The [active determinant estimate (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) shows that for $\lfloor j/2\rfloor\le i\le j$ the codimension of $M_{\sqrt a}(i)$ is $O(K_j/L)$. This also bounds the codimension at all larger thresholds. Take $u=\ln L$ under (1), and $u=1$ under the weaker hypothesis. Testing the minimizer at one in the objective at $u$ gives

~~~math
           B_u(j)\le B_1(j)+O(u K_j/L)
                         \le (1+O(u/L))K_j\lt b.
~~~

All earlier minima at $u$ are also below $b$. Their lattices are proper and saturated in the integer lattice because the saturation index divides $p$ and cannot exceed the determinant. Throughout the second half the codimensions decrease weakly, by taking the two translates of each minimizer. Since they are $O(K_j/L)=o(j)$, some consecutive widths have equal codimension. Take the **last** such pair $m,m+1$ through $j$, with codimension $D$. Every step after the tie is a strict decrease, and the final codimension is positive. Thus $j-m\le D$.

By the [consecutive shift argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the lattice at $m$ is generated by the fitting shifts of a primitive polynomial $Q$ of degree $D$ vanishing at $x$, with both ends nonzero. Orthogonalization, Jensen and Parseval give

~~~math
            (m-D)H\le\ln\det M_u(m)\le B_u(j)\le(1+o(1))K_j.
~~~

Thus $H=O(a)$ and the ends are units. Change sign to take $Q$ monic. If a cyclotomic factor of conductor $k$ reduces to zero at $x$, then $r\mid k$, so $\varphi(k)\ge\varphi(r)$, while $D\le B_u(j)/u<b$. This excludes such a factor when $\varphi(r)> b$. When $j\le r$, the first $m$ powers of a primitive $`k`$th root are distinct. The [full cycle inequality (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give $\ln\det M_u(m)>(m-D)(\ln2)/3$ since all rows vanish at that root. This contradicts the displayed upper bound. Thus at least one nontorsion irreducible factor vanishes at $x$ and $H>0$.

## Paying for the first blocks before continuing at the limiting rate

Write $K_m(Q)$ for the log collision cost when ordinary sums are evaluated in $\mathbb Z[X]/(Q)$. The [displacement estimate (1)](ordinary-collision-probabilities-on-both-sides-of-a-prime-reduction.md#a-bound-for-a-single-displacement), summed over the projection of $\Lambda_m$ off $M_u(m)$, gives

~~~math
                K_j\ge K_m\ge K_m(Q)-C D e^{-c e^{2u}} .             \tag{3}
~~~

Indeed the projection has rank $D$ and each rank-$`l`$ sublattice has determinant at least $e^{ul}$ by minimality, exactly as in the [coset sum comparison](ordinary-collision-probabilities-on-both-sides-of-a-prime-reduction.md#a-uniform-comparison-for-all-masks). For $u=\ln L$ we have $e^{-c e^{2u}}=o(a)$, and for $u=1$ the error in (3) is $O(D)$.

Let $v_i$ be the columns of the powers modulo $Q$ in the power basis. Define

~~~math
                 Z_l=\int_{\mathbb T^D}
                     e^{-\pi^2\sum_{i\lt l}\|v_i^{\mathsf T}y\|^2}\,dy
~~~

using Haar probability and distance to integers. Fourier inversion and the cosine bound give $e^{-K_m(Q)}\le Z_m$. Each block of $D$ consecutive columns is unimodular by the unit ends. For any integer $q\ge1$ with $qD\le m$, Hölder on the $q$ consecutive blocks gives

~~~math
                  Z_{qD}\le J(q\pi^2)^D\le(\pi q)^{-D/2}.
~~~

For each subsequent position the negative log integral increases by at least $\Phi(H)$ by the [one-phase comparison (1)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list). Its log volume increment is at least $H$ since the Gram determinant of the remainder columns equals the squared volume of the shifts of $Q$. Orthogonalizing the last shift again gives a monic multiple. This reasoning requires no irreducibility or simplicity of the roots. Consequently

~~~math
        K_j\ge j\Phi(H)+
            D\left(\tfrac12\ln(\pi q)-(q+1)\Phi(H)
                                         -C e^{-c e^{2u}}\right)       \tag{4}
~~~

for every $qD\le j-D$. Taking $q=1$ shows $\Phi(H)\le a$ for small $a$. Now $q=\lfloor 1/(2a)\rfloor$ fits since $D\ll aj/L$. Inserting this choice proves (2), with the indicated change of error when $u=1$.

## A finite lower bound without the chosen polynomial

Let $h>0$ be a lower bound on the log measures of nontorsion units through degree $\lfloor b\rfloor$. Fix any $0<\epsilon<1$. For sufficiently small $h$ in terms of $\epsilon$ and every $x$ with $\varphi(r)>b$, we obtain

~~~math
      \boxed{\displaystyle
       K_j\ge j\Phi(h)\qquad
               \left(1\le j\le(1-\epsilon)\frac b h\right).}          \tag{5}
~~~

Indeed a strict failure gives $a<\Phi(h)\le h$ and $K_j<(1-\epsilon)b$, so the weaker version of (1) holds. Even with error $O(D)$ the net dimension term in (2) is positive for small $a$, contradicting this failure. The argument also works with the additional restriction $j\le r$ in place of the totient hypothesis. One can take $\epsilon=C'/\ln(1/h)$ for a sufficiently large absolute $C'$.

Thus at these lengths the loss per position from the available lower bound $h$ is at most $O(\sqrt h e^{-\pi^2/(8h)})$, with the explicit dimension contribution (2) at small rates. This does not give an absolute positive choice of $h$ independent of the degree.
