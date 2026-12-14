# A coefficient congruence that raises a Pisot shift

Let $P$ be the monic minimal polynomial of a Pisot number $\theta$, of degree $d$. Write $q=|P(0)|$, $`\sigma=\mathop{\mathrm{sgn}}P(0)`$, $A=\sigma P$ and $Q=z^dP(1/z)$. Thus $A(0)=q$ and $Q(0)=1$. Assume the coefficientwise congruence

~~~math
A+Q\equiv0\pmod{q+1}.
~~~

Every noncyclotomic irreducible factor of the shift-one polynomial $Q+zA$ occurs in a polynomial $`z^n U\pm U^*`$ with $n\ge2$ and $U$ the monic minimal polynomial of a Pisot number. Here $`U^*`$ denotes reversal in the actual degree of $U$. For a unit seed the congruence just asks whether $P$ and its reversal agree modulo two. The uniform lower bound for shifts of order at least two therefore applies to this part of shift one. [Uniform shift-two bound](a-finite-prefix-cutoff-for-all-pisot-shifts-of-order-two.md) · [Shifts of order at least three](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

## The integral transformation

Use reversal in **degree $d$** for the intermediate polynomials, even if their degree drops. Set

~~~math
D=Q+z\frac{qA-Q}{q+1},\qquad
C=\frac{A-qQ}{(q+1)z}-A,\qquad
E=z^d D(1/z).
~~~

Both quotients are integral by the congruence and $A(0)=qQ(0)$. The leading coefficients of $qA$ and $Q$ agree, so $\deg D\le d$. As $D(0)=1$, $E$ is monic of degree exactly $d$. Direct expansion gives

~~~math
E=-\sigma C,\qquad D-\sigma z^2 E=(1-z)(Q+zA).
~~~

On the unit circle $|A|=|Q|$ and $Q$ has no zero. For $0\le u<1$, Rouché's theorem gives $D_u=Q+uz(qA-Q)/(q+1)$ exactly one open-disk zero, counted with multiplicity. It starts at $1/\theta$ and stays real and positive by conjugation and $D_u(0)=1$. At $u=1$, any interior zero of $D$ must likewise be positive and simple, and there is at most one. A circle zero requires equality in $|qA-Q|\le(q+1)|Q|$, hence $A=-Q$ there. Substitution in $D$ then forces $z=1$.

Consequently $E$ has at most one exterior root, which is positive and simple, and its only possible circle root is $1$. Factor exactly as

~~~math
E=z^h(z-1)^l U .
~~~

Here $h=d-\deg D$, and $l$ is the multiplicity at $1$. If there is no exterior root, $U=1$ by Kronecker's theorem. Otherwise the exterior root belongs to one monic irreducible factor, all of whose remaining roots lie strictly inside the disk after the displayed removals. Every other monic factor has been accounted for by Kronecker's theorem. Thus $U$ is precisely a Pisot minimal polynomial. This also allows $U$ itself to be reciprocal. Reversing in degree $d$ now gives the exact identity

~~~math
(1-z)(Q+zA)
  =(z-1)^l\bigl((-1)^lU^*-\sigma z^{h+2}U\bigr).
~~~

For $U=1$ the right-hand side contains only cyclotomic factors. For $U\ne1$ it gives the claimed shift $h+2$, with every noncyclotomic factor preserved. Reciprocal seeds are also included directly. In that case $q=1$, $Q=A$, and $Q+zA=(1+z)Q$.

There is a sharper test if the proposed output is smaller than Lehmer's number $1.1762808182\ldots$. Write $A/Q=q+u_1z+u_2z^2+O(z^3)$. The known lower bounds at shifts of order at least three and at shift two for nonunit seeds force $h=0$ and $|U(0)|=1$. Cancelling the common factor of $C,D$ gives $`C/D=\pm U/U^*`$. Its constant term must be $+1$, since the opposite sign gives an exterior root at least the smallest Pisot number. The shift-two census then forces its linear coefficient to be $2$. Direct expansion gives

~~~math
C(0)=\frac{u_1}{q+1}-q,\qquad
\left.\frac{d}{dz}(C/D)\right|_{z=0}=\frac{u_2}{q+1}-u_1-(q-1)C(0).
~~~

Thus a sub-Lehmer output passing the congruence requires both $u_1=(q+1)^2$ and $u_2=(q+1)^2(q+2)$. For a unit seed these coefficients must be $4$ and $12$. [Shift-two census outside the first two coefficients](the-exact-shift-two-minimum-for-nonunit-pisot-seeds.md) · [Sharp minimum from shift three on](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

## An example and the limit of the reduction

Take $P=z^3-4z^2+1$. The signs at $-1,0,1,4$ locate one root in each of $(-1,0),(0,1),(1,4)$, and the rational-root test proves irreducibility. The congruence holds. The transformation gives $E=z^3-4z^2+2z-1$ and

~~~math
z^2 E-E^*=(z-1)(z^4-3z^3-3z+1).
~~~

The quartic is the original shift-one polynomial. Its two trace values $z+z^{-1}$ solve $y^2-3y-2=0$, with one in $(-2,2)$ and one above $2$. There is no cyclotomic root since these trace values are conjugate. As the quartic has just one exterior root and constant term $1$, Kronecker's theorem gives irreducibility. Thus the two representations give the same Salem number.

Boyd's numbers $\sigma_{23}=1.2816913715\ldots$ of degree $26$ and $\sigma_{31}=1.2851991792\ldots$ of degree $44$ admit only shift-one representations, over both signs and all Pisot seeds. They cannot occur in $Q+zA$ with the displayed congruence. The other sign of the shift-one construction has its exterior root at least $\theta$, which is larger than $1.3$. Thus changing the seed, the sign, or the cyclotomic factors cannot give either of these two numbers a representation satisfying this transfer. Whether every sufficiently small Salem number would admit such a representation remains open. [Boyd, pp. 1245 and 1255](https://doi.org/10.1090/S0025-5718-1978-0491587-8) · [Boyd’s table, entries 23 and 31](https://www.cecm.sfu.ca/organics/papers/boyd/paper/html/Salem.html) · [Smyth, §3.1](https://arxiv.org/pdf/1408.0195#page=7) · [Exterior root for the other sign](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)
