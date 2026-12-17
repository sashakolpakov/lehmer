# The supersingular pole of the score generating function

The mod-two score series determines a meromorphic modular function $`J`$ at an odd level. A first dyadic drop at width $`D`$ forces its pole order at **every** marked supersingular elliptic curve to be exactly $`D/128-1`$ times the vanishing order of the elliptic invariant $`j`$. Thus an upper bound strictly below three times that vanishing order at **one** such curve would exclude every drop.

## The series and its odd-level realization

Let $`G_n=\min_P2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units, where $`P^{[n]}`$ raises all roots to power $`n`$ with multiplicity. Let $`T_n`$ be the score of the degree-ten Lehmer polynomial. The first dyadic drop is the least $`D\in\{64,128,256,\ldots\}`$ with $`G_D<T_D`$. For $`m=2^v u`$ with $`u`$ odd put

~~~math
 w(m)=64\cdot 2^v u^4,\qquad \eta_m=(G_{w(m)}/1024)\bmod 2,
 \qquad H(z)=\sum_m (\eta_m-\eta_{2m})\Delta(mz).
~~~

Here the bits take values zero or one and $`\Delta(z)=q\prod_{n\ge1}(1-q^n)^{24}`$. The arithmetic input is that $`H=0`$ when there is no drop. In the drop case the active set $`I=\{m:\eta_m-\eta_{2m}=1\}`$ is finite, $`A=D/128`$ is a power of two at least four, and $`m=A`$ is active. Every other active $`m=2^v u`$ has $`2^v\le A/16`$. [Proof for the original dyadic widths](the-critical-period-at-the-original-dyadic-first-drop.md#isolating-the-first-dyadic-loss-in-the-period)

Write bars for coefficientwise reduction modulo two at the Tate cusp and define $`J(q)=\bar H(q)/\bar\Delta(q)`$. For the odd parts $`u`$ in $`I`$ choose a common odd multiple $`U`$, taking $`U=1`$ if $`I`$ is empty. On $`X_0(U)`$ write $`j_u`$ for the pullback of $`j`$ by the quotient by the cyclic subgroup of order $`u`$, with expansion $`j(q^u)`$. Then

~~~math
 C_u=\frac{j}{j_u}=\frac{\bar\Delta(q^u)}{\bar\Delta(q)},
 \qquad J=\sum_{2^v u\in I} j^{1-2^v}C_u^{2^v}.
~~~

Indeed $`j(q)=1/\bar\Delta(q)`$ since $`E_4(q)\equiv1\pmod2`$, and $`\bar\Delta(q^{2^v u})=\bar\Delta(q^u)^{2^v}`$ by Frobenius. Each $`C_u`$ is a unit on the locus of smooth elliptic curves, including supersingular points. It is the ratio of the two weight-twelve discriminants of the source and target of an odd-degree isogeny, in the displayed order of the Fourier expansions. Pullback of differentials through the isogeny identifies their Hodge lines there, and both discriminants are nowhere zero. The Tate normalization factor is a power of the odd integer $`u`$, hence one in characteristic two. The formula gives a meromorphic modular function at odd level for either arithmetic outcome. [Discriminant and modular invariant](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf#page=18)

## The local calculation

Work over $`\overline{\mathbb F}_2`$ at a supersingular point $`x`$ on a common fine odd-level curve. Write $`h`$ for the Hasse invariant. In characteristic two it has weight one, Fourier expansion one, and vanishes precisely at the supersingular smooth elliptic curves. The weight-zero identity $`j=h^{12}/\bar\Delta`$ follows at the Tate cusp and hence everywhere. In particular $`e_x=\mathop{\mathrm{ord}}_x(j)>0`$. [Hasse invariant](https://math.mit.edu/nt/Murilo2020-02-26.pdf#page=1) · [Katz's Fourier expansion principle, Theorem 10.3](https://janschuetz.perso.math.cnrs.fr/skripte/lecture_notes_arithlang.pdf#page=80)

After a drop the term with $`m=A`$ has $`u=1`$ and $`C_1=1`$. Every other term contains a smaller power of $`j^{-1}`$. In the local ring at $`x`$ this gives

~~~math
 j^{A-1}J=1+\sum_{2^v u\in I,\,2^v u\ne A}j^{A-2^v}C_u^{2^v}
      \equiv 1\pmod {j^{A-\lfloor A/16\rfloor}}.
~~~

The left side is a unit with residue one. Consequently $`\mathop{\mathrm{ord}}_x(J)=(1-A)e_x`$. The quotient of these orders is the same at every lift to a finer odd level. At the benchmark $`J=0`$, whose pole order is zero. As $`A\ge4`$ after a drop, the benchmark persists exactly when the pole order is strictly less than $`3e_x`$ at any one marked supersingular curve.

One can fix the curve $`y^2+y=x^3`$ and make the bound numerical. Over $`\overline{\mathbb F}_2[[t]]`$ take the family $`y^2+txy+y=x^3`$. Its Weierstrass invariants are $`c_4=t^4`$ and $`\Delta_E=1+t^3`$, so $`j=t^{12}/(1+t^3)`$. Every odd-level marking at $`t=0`$ lifts over this strictly henselian base, since the odd-order torsion is finite étale. The local congruence then gives a pole of exact order $`12(A-1)`$ in $`t`$ after a drop. Thus **a pole order below 36 along this family** would suffice. Determining that bound for the score-defined function remains open. [General Weierstrass invariants](https://ritzenth.pages.math.cnrs.fr/web//cours/elliptic-curve-course.pdf#page=7)

For example, if the first drop were at $`512`$, then $`A=4`$ and no other index could be active, since its two-part would have to be at most $`1/4`$. In that case $`H(z)=\Delta(4z)`$ and $`J=j^{-3}`$. This gives the boundary pole order $`36`$ on the displayed family. Excluding that possibility already requires information about the scores.

## The minimum Katz weight

After a drop the smallest nonnegative integral weight of a holomorphic Katz form at any odd level with expansion $`\bar H`$ is exactly $`12A`$. For existence, let $`F_u`$ be the weight-twelve form with expansion $`\bar\Delta(q^u)`$ at the common odd level. The form

~~~math
 \sum_{2^v u\in I} h^{12(A-2^v)} F_u^{2^v}
~~~

has weight $`12A`$ and the required expansion. At every supersingular point only the term $`\bar\Delta^A`$ survives and its value in the Hodge line is nonzero.

If some form of weight $`k<12A`$ had the same expansion at another odd level, multiply it by $`h^{12A-k}`$ and pull both weight-$`12A`$ sections to a common full odd level at least three. Choose the geometric component through the common Tate cusp. The Fourier expansions agree there in the common cusp parameter, so the sections agree on that component. Its finite map to the compactified $`j`$-line is surjective, since a finite map cannot contract a curve to a point. It therefore contains a supersingular point. At that point the raised lower-weight form vanishes and the displayed form is nonzero, a contradiction. In the no-drop case the zero form represents the expansion in weight zero. An odd-level realization in weight at most $`47`$ is consequently equivalent to persistence.
