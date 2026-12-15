# The exact integral ideal of occupied positions below the binary half rate

For a nonzero scalar $\alpha$ in a field, let $Y_n$ count the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$. For every nonzero signed return $W=\sum_{i=0}^{n-1}w_iX^i$ with coefficients $0,\pm1$ and $W(\alpha)=0$, form its **occupied-position polynomial** $U_W=\sum_{w_i\ne0}X^i$ over the integers. Let $I_n$ be the ideal they generate in $\mathbb Z[X]$, let $g_n$ be their monic gcd modulo two, and let $G_n$ denote any integer lift of $g_n$. The scalar may be an algebraic unit or a multiplier in a finite prime cycle.

If a single binary endpoint at width $n$ has more than $2^{\lfloor n/2\rfloor}$ representations, then

~~~math
                I_n=(2,G_n),\qquad \sum_W A_W(X)U_W(X)=2                \tag{1}
~~~

for integer polynomials $A_W$ of degrees below $n-1$. In particular every odd prime field sees gcd one simultaneously, and the only integral obstruction is exactly the binary gcd. The hypothesis holds if $Y_n<2^{\lceil n/2\rceil}$. Conversely, failure of (1) implies the positive bound $Y_n\ge2^{\lceil n/2\rceil}$.

## Polarization in the integral quotient

Write $A=\mathbb Z[X]/I_n$ and $x$ for the class of $X$. The large fiber supplies a nonzero return, which can be shifted down to remove its initial zeros since $\alpha\ne0$. This gives a support polynomial with constant term one, making $x$ a unit. For any two zero-one words $u,v$ in one endpoint fiber, the following equality holds in $A$:

~~~math
                   \sum_{i=0}^{n-1} x^i(u_i-v_i)^2=0.
~~~

For distinct words the left side is $U_{u-v}(x)$. Fix an anchor in the fiber, and write $y,z$ for differences from the anchor. The quadratic expressions at $y,z,y-z$ are zero. Subtracting gives $2\sum_i x^iy_i z_i=0$ in $A$.

Suppose $2\ne0$ in $A$. Its annihilator $`\{a\in A:2a=0\}`$ is a proper ideal. Choose a maximal ideal containing it, with residue field $K$ and with $\xi$ the image of $x$. In $K$ we have $\sum_i\xi^iy_i z_i=0$, including when $K$ has characteristic two. All $\xi^i$ are units, so the associated diagonal bilinear form is nondegenerate. The span of the anchored fiber lies in its orthogonal complement, giving dimension at most $\lfloor n/2\rfloor$. Projection to pivot coordinates injects the fiber into a binary cube of that dimension, contradicting its size. Therefore $2=0$ in $A$ and $I_n$ is precisely the inverse image of $(g_n)$ under reduction modulo two.

There is a finite Smith normal form for this certificate. Put $m=\max_W\deg U_W\le n-1$ and take the matrix of $X^jU_W$ for $0\le j<m$ in $2m$ coefficient rows. Quotienting first by the shifts of one monic degree-$`m`$ support gives the power basis modulo that support. Multipliers of degree below $m$ then span the images of all the other polynomial multiples by monic division. Thus the cokernel is exactly $\mathbb Z[X]/I_n$, which under the large-fiber hypothesis is the additive group $(\mathbb Z/2)^{\deg g_n}$. This gives the degree bound in (1). A free summand, a Smith invariant divisible by four, or one divisible by an odd prime certifies the stated positive lower bound at this width.

For the plastic polynomial $P=X^3-X-1$, take $U=X^3+X+1$ from $P$ and $V=X^4+X^3+X^2+1$ from $(X-1)P$. Already at width five one has

~~~math
                  2U+(X^2+1)\big[V-(X+1)U\big]=2 .
~~~

Every signed support modulo two is divisible by $\bar P$. Thus two in (1) is sharp. [Signed-return gcd modulo two](when-signed-returns-detect-the-minimal-polynomial-modulo-two.md)

## The native common endpoints generate the unit ideal

Suppose $\alpha$ is an algebraic unit in characteristic zero. For a return $W$, let $s_W$ be the common endpoint obtained by summing separately over its positive positions and its negative positions. These two subsets are disjoint. Evaluation gives $U_W(\alpha)=2s_W$. Substituting into (1) and cancelling two in $\mathbb Z[\alpha]$ yields

~~~math
                          \sum_W A_W(\alpha)s_W=1 .
~~~

In particular no prime ideal contains all these common endpoints, including prime ideals above two. In any finite nonzero quotient of $\mathbb Z[\alpha]$ every residue can be attained as the common endpoint of a single disjoint equal-sum pair at all sufficiently large widths. Apply the disjoint-copy argument below to the shifts of $s_W$ in that quotient, with $T$ the period of the unit $\alpha$. Disjointness ensures both component endpoint sums add. This applies also to a prescribed simultaneous target in several quotient rings whenever it lies in the image of the original order in their product.

## Which ordinary coordinates are detected at this width?

Fix the same large fiber $F$ and use only the unshifted support vectors of its pairs. Over any field of characteristic different from two, the linear span of these vectors contains every coordinate unit vector outside a set of size at most $2(n-\lceil\log_2|F|\rceil)$. In particular at a largest fiber the exceptional set has size at most $2\log_2Y_n$.

To see this, extend the scalar field to an infinite field of the same characteristic. In the orthogonal complement of the support vectors choose a vector nonzero everywhere on the union of supports of that complement, by avoiding finitely many proper hyperplanes. If its support has size $s$, polarization makes the anchored fiber span totally isotropic for a diagonal form of rank $s$. Its dimension is at most $n-\lceil s/2\rceil$ by passage to the nondegenerate quotient. The pivot-coordinate count supplies the claimed upper bound on $s$. For every coordinate outside that union its unit vector is in the support span, and membership descends to the original field by the rank test.

## Prescribing residue patterns of a single actual collision

Let $A_0$ be any finite nonzero quotient ring of $\mathbb Z[X]$ in which the image of $X$ is a unit, of period $T$. Let $q$ be the characteristic and take $D=\lceil\log_2|A_0|\rceil$. Each element of the image of $I_n$ in this ring occurs as the occupied-position residue of a single actual nonzero signed return at **every** width

~~~math
                    M\ge\big((q-1)D+q\big)(n+T-1).                     \tag{2}
~~~

Indeed the shifts of the $U_W$ generate the image of $I_n$ additively. At most $D$ shifts suffice, by adding one generator outside the current subgroup at a time. Each addition at least doubles its size. Express the desired residue using coefficients in $[0,q-1]$ on the chosen shifts. Realize each term by a copy of its signed word shifted forward, past all preceding copies, to the prescribed residue modulo $T$. Each copy uses at most $n+T-1$ positions including padding. The supports are disjoint, so the sum is signed, vanishes at $\alpha$, and has the prescribed ordinary occupied-position residue. Add $q$ disjoint copies of a fixed return with identical shift modulo $T$ to guarantee a nonzero word for a zero target.

In odd characteristic (1) makes every target possible. For a missing-position target subtract it from $1+\cdots+X^{M-1}$ to obtain the occupied-position target. Products of finite rings allow simultaneous prescriptions. For example $K_p=X^L-1$ over each of finitely many odd primes prescribes the number of missing positions in each class modulo $L$, reduced modulo every one of those primes. At any three sufficiently large widths one can prescribe identical reduced missing masks. Their autocorrelations then also agree in quotients preserved by inversion.

There is an exact eventual description also at powers of two. After one large-fiber witness, each later ideal contains two. The monic binary gcds eventually stabilize, since strict divisibility decreases their degrees. Write $g$ for their eventual value, the gcd of all reduced native returns. For every fixed finite ring $A_0$ above, the eventual occupied-position residues are **exactly** $2A_0+G A_0$ at every sufficiently large width, with $G$ any integral lift of $g$. Necessity follows from the global ideal. For sufficiency apply (2) after stabilization. In particular every lift permitted by this single binary gcd is attained. The onset from (2) is explicit given a width realizing $g$ after the first witness. These are individual return words in finite quotients. Equality of complete integer masks at prescribed widths and the uniform positive growth estimate remain open. [Exact mask equalities at several widths](what-the-missing-positions-in-three-binary-collisions-determine.md)
