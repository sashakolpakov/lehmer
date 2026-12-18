# Separating small powers in the Frobenius cosets of prime-order resultants

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit of degree $`d`$ and log Mahler measure $`0<H\le B`$ for fixed $`B`$. Put $`T=4d\ln(2d)`$, and let $`Q`$ consist of the primes $`T\le q\le2T`$. Write $`C_q=|\mathrm{Res}(P,\Phi_q)|`$ for the primitive cyclotomic resultant. For each prime $`\ell\mid C_q`$ different from $`q`$, consider the subgroup

~~~math
                  L_{q,\ell}=\langle-1,\ell\rangle
                        \ \subset\ (\mathbb Z/q\mathbb Z)^\times .
~~~

Choose positive integers $`k=o(\sqrt T)`$ and $`A=o(T^{1/3})`$. Retain the full $`\ell`$-part of $`C_q`$ when $`\ell\ne q`$, the subgroup $`L_{q,\ell}`$ has index greater than $`k`$, and $`1,\ldots,A`$ lie in pairwise distinct cosets of $`L_{q,\ell}`$. Denote the product of the retained prime powers by $`C_q'`$, taking the empty product to be one. Thus at every retained prime, the powers $`\zeta_q,\ldots,\zeta_q^A`$ of a primitive $`q`$th root belong to distinct Frobenius orbits even after identifying each orbit with its inverse.

For each fixed $`0<\epsilon<1`$, all but at most $`d/2+o_{\epsilon,B}(d)`$ of the $`(4+o(1))d`$ prime indices satisfy

~~~math
         (1-\epsilon)(q-1)H\le\ln C_q'\le(1+\epsilon)(q-1)H.            \tag{1}
~~~

The same retained factors give a polynomial on $`X_0(2)`$ whose middle Newton slope recovers $`H`$ to relative error tending to zero. The estimates are uniform in $`P`$ for the chosen functions $`k,A`$.

## A finite bound for the discarded factors

If $`P`$ is reciprocal up to sign, let $`S=P`$ and $`m=1`$. Otherwise take $`S`$ to be the monic product of $`P`$ and its monic reciprocal, and put $`m=2`$. Then $`S`$ is reciprocal up to sign and squarefree, of degree $`md`$ and log measure $`mH`$. For integers $`1\le b<T`$ put

~~~math
 N_b=md\,b(b+1)/2,\qquad
 E_b=\frac{N_b\ln N_b+(2N_b-2)mbH}{2m}.
~~~

For each pair $`q,\ell`$ with $`q\ne\ell`$, let $`J_b(q,\ell)`$ count unordered pairs of distinct exponents in $`[1,b]`$ in the same coset of $`L_{q,\ell}`$. Then

~~~math
 \sum_{q\in Q}\sum_{\substack{\ell\mid C_q\\ \ell\ne q}}
      J_b(q,\ell)v_\ell(C_q)\ln\ell\ \le\ E_b .                       \tag{2}
~~~

In particular, for $`2k<T`$ and $`A<T`$, the total logarithm of the discarded factors with $`\ell\ne q`$ is at most $`E_{2k}/k+E_A`$.

To prove (2), fix $`1\le a<c\le b`$. The polynomials $`G_a(X)=S(X^a)`$ and $`G_c(X)=S(X^c)`$ are coprime. Indeed, all roots of $`S`$ have the same positive absolute logarithmic height $`H/d`$, by conjugation and inversion. If $`y`$ were a common root, $`a h(y)=c h(y)=H/d`$ would force $`a=c`$. Each $`G_a`$ is squarefree since $`S`$ has distinct nonzero roots in characteristic zero.

Fix $`\ell`$. The finite module $`\mathbb Z_\ell[X]/(G_a,G_c)`$ has length $`v_\ell(|\mathrm{Res}(G_a,G_c)|)`$, by the determinant of multiplication by $`G_c`$ on the free quotient by $`G_a`$. The $`\Phi_q`$ for $`q\in Q`$, $`q\ne\ell`$, are pairwise coprime over $`\mathbb Z_\ell`$: their reductions have distinct primitive root orders. The module surjects onto the product of its quotients obtained by imposing each $`\Phi_q=0`$.

In each unramified local factor at order $`q`$, write $`z`$ for the image of $`X`$. If $`a,c`$ share a coset, then $`z^c=(z^a)^{\pm\ell^j}`$ for some $`j\ge0`$. Frobenius automorphisms and reciprocity of $`S`$ give the same valuation to $`S(z^a)`$ and $`S(z^c)`$. The quotient by both has the same length as the quotient by $`S(z^a)`$ alone. Summing over all local factors, with their residue degrees, gives exactly $`m v_\ell(C_q)`$. Here the automorphism $`z\mapsto z^a`$ of the full cyclotomic algebra preserves its norm, and reciprocation preserves the absolute norm of $`P(\zeta_q)`$. Thus one pair of exponents pays for all its qualifying orders simultaneously.

The monic product $`D=\prod_{a=1}^b G_a`$ has degree $`N_b`$, log measure $`mbH`$ and nonzero integral discriminant. Each pair resultant occurs squared in the discriminant product formula. The individual discriminants are nonzero integers. Hadamard's inequality for the Vandermonde determinant gives $`|\mathrm{disc}(D)|\le N_b^{N_b}M(D)^{2N_b-2}`$. Summing the local lengths over primes and pairs proves (2).

If the subgroup index is at most $`k`$, distributing $`2k`$ exponents among at most $`k`$ cosets gives at least $`k`$ colliding pairs, by Cauchy–Schwarz. If any two of the first $`A`$ exponents share a coset, then $`J_A\ge1`$. Applying (2) twice gives the stated total bound.

## The prime window and the middle slope

Uniformly for the chosen cutoffs one has $`E_{2k}/k+E_A=o(dTH)`$. Indeed its two contributions are

~~~math
 O\bigl(dk\ln(2dk)+dk^2H\bigr),\qquad
 O\bigl(dA^2\ln(2dA)+dA^3H\bigr).
~~~

The terms containing $`H`$ have the required size by the two cutoff conditions. For the logarithmic terms use the degree-height bound $`H\gg(\ln(3d))^{-3}`$. Thus for each fixed $`\eta>0`$, at most $`o(d)`$ indices lose more than $`\eta(q-1)H`$ from the two unramified-prime tests. The primes $`q`$ for which $`q\mid C_q`$ divide $`P(1)`$, since $`\Phi_q(X)\equiv(X-1)^{q-1}\pmod q`$. There are at most $`(H+d\ln2)/\ln T=o_B(d)`$ of these, as $`1\le |P(1)|\le 2^d e^H`$. Finally, the raw norm lies within any fixed relative tolerance of $`(q-1)H`$ outside at most $`d/2+o(d)`$ indices, by the global upper and lower exception counts. Using half the tolerance there and half for the deletions proves (1). [Uniform exception counts and degree-height bound](../../research/lehmer-mahler-measure/only-unit-circle-conjugates-contribute-a-linear-exceptional-order-count.md)

Let $`U(z)=\Delta(2z)/\Delta(z)`$, and sum only over retained primes in

~~~math
 b_q=\sum_{\ell\ {\rm retained}}\lfloor d\log_2\ell\rfloor v_\ell(C_q),
 \qquad
 Z(Y,z)=\prod_{q\in Q}
       \left(1+Y^{q^2-1}U(z)^{(q+1)b_q}\right).                       \tag{3}
~~~

The modular unit $`U`$ has a simple pole at cusp zero. The power $`U^{q+1}`$ is the normalized norm of $`U(qz)`$ from $`X_0(2q)`$ to $`X_0(2)`$. At cusp zero, the negative Newton slopes in $`Y`$ are $`b_q/(q-1)`$, each repeated $`q^2-1`$ times. This includes zeros. Newton polygons of products have the combined multiset of slopes because products of initial forms are nonzero. Since $`\log_2\ell\ge1`$, the normalized slope $`(\ln2)b_q/[d(q-1)]`$ lies between $`(1-1/d)\ln C_q'/(q-1)`$ and $`\ln C_q'/(q-1)`$. [The modular unit, norm and Newton polygon](the-middle-newton-slope-on-a-fixed-modular-curve-for-binary-collisions.md)

The prime number theorem and partial summation give $`|Q|\sim4d`$ and $`\sum_Q(q^2-1)\sim7T^3/(3\ln T)\sim(28/3)dT^2`$. Each index has weight at most $`4T^2`$. The exceptional indices of (1) therefore carry at most $`(2+o(1))dT^2`$ of horizontal length. This is less than half the total. For either middle convention, the median $`s`$ of the normalized negative slopes satisfies $`s/H\to1`$.

## Distinct auxiliary primes and ordinary subset sums

Along a sequence with $`H\to0`$, $`\gg H^{-1/2}`$ distinct auxiliary primes survive both tests. To see this, take the indices satisfying (1) at tolerance $`1/2`$ and the raw upper bound $`\ln C_q\le(3/2)(q-1)H`$. There are at least $`(7/2-o(1))d`$ such indices, since the raw upper bound fails at $`o(d)`$ indices. Each has a retained factor. Counting retained incidences on these indices gives multiplicities $`r_\ell`$. The finite cubic incidence inequality yields

~~~math
       \sum_\ell r_\ell^3
       \ \le\ \frac{9d}{8\ln T}\sum_q\ln C_q
       \ \ll\ d^3 H .
~~~

Here the sum on the right runs over the selected indices. Hölder's inequality then shows that any $`o(H^{-1/2})`$ auxiliary primes touch only $`o(d)`$ of them. The same argument with an arbitrarily small fixed tolerance in (1) shows that the normalized median still recovers $`H`$ after deleting any such additional set of primes. [Finite cubic incidence inequality](ordinary-subset-growth-from-primes-shared-by-cyclotomic-resultants.md#the-finite-incidence-bound)

For the prime-field consequence, put $`n=\lceil\log_2p\rceil`$ and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y_b(x)`$ count the distinct ordinary subset sums of $`1,x,\ldots,x^{b-1}`$. If $`j\to\infty`$, $`j^2=o(n)`$ and $`Y_j(x)\le e^{j/4}`$, the short-collision theorem identifies the polynomial $`P`$ and gives $`(\ln Y_n(x))/n\ge I(H)`$. Here $`I(h)=v\,\mathrm{arctanh}(v)-h`$, with $`v=\sqrt{1-e^{-2h}}`$, is continuous, increasing and positive at $`h>0`$. One can construct (3) from $`P`$, or directly from the finite cyclic boxes if $`2T\le\lfloor\ln p/(32j)\rfloor`$. As $`d\to\infty`$, any lower bound $`\liminf s\ge\delta>0`$ thus gives $`\liminf(\ln Y_n(x))/n\ge I(\delta)`$. Establishing such a positive lower bound on the surviving contributions remains open. [Finite cyclic recovery and ordinary subset-growth bound](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md)
