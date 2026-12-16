# The first failure of the three-isogeny parity at a dyadic score drop

Let $`b_n`$ be the integer coefficients of the logarithmic derivative $`D(q)=q\mathcal B'(q)/\mathcal B(q)=1+\sum_{n\ge1}b_nq^n`$ of the level-eight Catalan lift of the dyadic score bits. Let $`J`$ be the first index at which the degree-ten benchmark loses at width $`64\cdot 2^J`$, and put $`J=\infty`$ if it persists. The verified initial widths give $`J\ge3`$. For a positive noninteger $`u`$ set $`b_u=0`$. [Definition of the scores and their lift](the-fourier-growth-of-the-logarithmic-derivative-at-a-first-drop.md)

Under persistence $`b_{3n}\equiv b_{n/3}\pmod2`$ for every positive integer $`n`$. At a finite first drop the **least** $`n`$ violating the congruence is exactly

~~~math
                         n_J=\frac{2^J-(-1)^J}{3} .                      \tag{1}
~~~

Thus testing only the Jacobsthal numbers $`n_j`$ for $`j=3,4,\ldots`$ suffices. The first failed test identifies the first losing dyadic width. An alternative using one coefficient per width is

~~~math
              J=\min\{j\ge3: b_{2^j-1}\text{ is odd}\},
~~~

with minimum of the empty set equal to infinity. Establishing the required parities for every width of the unrestricted minimum remains open.

## The first three changed coefficients

All series in the proof are now over $`\mathbb F_2`$. Put $`A=\sum_{m\ge1}q^{m^2}`$, $`P=A+A^2`$ and $`X=P+P^2=\sum_{m\ {\rm odd}}q^{m^2}`$. The persistent lift reduces to $`P`$. At a finite $`J`$ the lift reduces to $`B_J=\sum_{h=0}^{J-1}X^{2^h}=P+P^{2^J}`$. These identities follow by reduction of the theta quotient and the dyadic Catalan blocks. Since $`qP'=qB_J'=X`$, the two logarithmic derivatives reduce to

~~~math
        D_\infty=1+P,\qquad D_J=\frac{X}{B_J}
          =\frac{1+P}{1+P^{K-1}},\qquad K=2^J .
~~~

Their finite-branch difference has coefficients $`1,0,1`$ at indices $`K-1,K,K+1`$ and vanishes at every earlier index. Indeed it is $`(1+P)P^{K-1}/(1+P^{K-1})`$. The numerator equals $`P^K(1+P)/P`$, with $`P^K=q^K+O(q^{2K})`$ and $`(1+P)/P=q^{-1}+q+O(q^2)`$ by $`P=q+q^2+O(q^4)`$. Dividing by $`1+P^{K-1}`$ first changes the numerator at degree $`2K-2>K+1`$. [Dyadic blocks and theta reduction](a-level-eight-modular-function-for-the-dyadic-first-drop.md#a-fixed-modular-curve-and-two-cusp-values)

The positive coefficients of $`D_\infty`$ select squares and twice squares. For any odd prime $`\ell`$, $`\ell n`$ is of either type exactly when $`n/\ell`$ is a positive integer of the same type. Thus the persistent coefficients satisfy the congruence with $`3`$ replaced by $`\ell`$. For $`\ell=3`$ the first multiple of three at or above $`K-1`$ is $`K-1`$ for even $`J`$ and $`K+1`$ for odd $`J`$. At either index the coefficient changed by one, and the coefficient at $`n_J/3`$ still agrees with persistence when that index is integral. This proves (1). For every $`j\ge3`$, $`2^j-1\equiv7\pmod8`$ excludes both squares and twice squares, proving the one-coefficient version.

The same tests apply to the Catalan lift of the bits $`\mathbf1_{G_m\ge t^m}`$ at the same dyadic widths whenever the initial three bits pass. They pass, in particular, for each fixed $`1<t<M(P_0)`$, with $`P_0`$ the degree-ten benchmark polynomial. A first failure is permanent by $`G_{2m}\le G_m^2`$, and occurs precisely when some input has measure below $`t`$. Consequently proving the parity test at all the indicated indices for one such fixed threshold would prove a positive uniform gap. [Fixed-threshold score bounds](the-fourier-growth-of-the-logarithmic-derivative-at-a-first-drop.md#application-to-a-positive-gap)

## A square product at the four three-isogenous Tate parameters

Let $`B=\overline{\mathcal B}`$ be the reduction of the actual lift and let $`\zeta\in\mathbb F_4`$ have order three. Use the chosen Fourier branch $`B`$ at each of the four three-isogenous Tate parameters and form the product

~~~math
              \mathcal N(q)=B(q^3)\prod_{a=0}^{2}B(\zeta^a q^{1/3}).
~~~

It lies in $`q^4\mathbb F_2[[q]]`$ with leading coefficient one. Multiplying $`q^{1/3}`$ by $`\zeta`$ permutes the last three factors, as does conjugating their coefficients over $`\mathbb F_2`$. Their product begins with $`q`$, and the first factor begins with $`q^3`$. In the ring with parameter $`q^{1/3}`$ the chain rule gives the logarithmic derivative of this product as $`3\bar D(q^3)+(1/3)\sum_a\bar D(\zeta^a q^{1/3})`$. In characteristic two the multipliers $`3`$ and $`1/3`$ both equal one, giving the Fourier operator $`T_3\bar D`$ whose positive coefficients are $`(b_{3n}+b_{n/3})\bmod2`$.

Consequently persistence is equivalent to $`\mathcal N`$ being a square in $`\mathbb F_2[[q]]`$, or equivalently to vanishing of all its odd-power coefficients. At finite $`J`$ its first odd power with a nonzero coefficient is exactly $`4+n_J`$. Indeed division by $`q^4`$ leaves a unit with the same logarithmic derivative. Its first odd coefficient is the first nonzero coefficient of its logarithmic derivative, since $`q\,d/dq`$ selects precisely the odd powers and division by a unit of constant one preserves their first index.

For a finite branch, $`B`$ descends to the level-one $`j`$-line in characteristic two, so the product is the norm along the level-one isogeny correspondence. Under persistence the displayed formula specifies the branch at each parameter.

## Every odd isogeny prime detects a finite branch infinitely often

Fix any odd prime $`\ell`$ and let $`h_n=(b_{\ell n}+b_{n/\ell})\bmod2`$. At a finite first drop infinitely many **odd** $`n`$ have $`h_n=1`$. The full discrepancy sequence, and the sequence obtained by keeping its odd indices and setting its even indices to zero, are both nonautomatic in base two. In particular, validity of the congruence outside finitely many indices suffices for persistence.

The series $`X`$ equals the modular discriminant modulo two and hence equals $`1/j`$, since $`j\Delta=E_4^3`$ and $`E_4\equiv1\pmod2`$. Thus $`D_J=X/B_J`$ is a rational function $`f(j)`$ on the level-one $`j`$-line. Its poles are simple and occur at the inverses of the nonzero trace-zero elements of $`\mathbb F_{2^J}`$. In fact $`B_J'(X)=1`$ and $`B_J^2+B_J=X^{2^J}+X`$. These finite nonzero $`j`$-values are ordinary, since in characteristic two only $`j=0`$ is supersingular. [Discriminant modulo two](https://arxiv.org/abs/1204.1036) · [Sutherland on supersingular invariants in characteristic two](https://doi.org/10.1112/S1461157012001106)

For a rational function $`F(j)`$ let $`T_\ell F`$ sum $`F`$ over the $`\ell+1`$ cyclic subgroups of order $`\ell`$, evaluating it at the quotient curves. It is again rational in $`j`$, as a symmetric rational function of the roots of the classical modular polynomial $`\Phi_\ell(j,Y)`$. At the cusp the quotient invariants are $`j(q^\ell)`$ and $`j(\zeta^i q^{1/\ell})`$ for $`0\le i<\ell`$, with $`\zeta`$ a primitive $`\ell`$th root. The integral product formula for $`\Phi_\ell`$ reduces at two since $`\ell`$ is odd. Summing the expansions gives $`[q^n]T_\ell f=h_n`$ for $`n\ge1`$, because the factor $`\ell`$ from the root filter equals one in characteristic two. Its constant is zero. [Classical modular polynomial and its cusp expansions](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec19.pdf#page=9)

Choose an ordinary $`\ell`$-isogeny component containing a pole of $`F`$. The depth of a vertex is the $`\ell`$-adic valuation of the conductor of the endomorphism order. Over $`\overline{\mathbb F}_2`$ every vertex has a descending neighbor. From a vertex of positive depth exactly one of the $`\ell+1`$ kernels leads to its parent at the preceding depth and every other kernel leads deeper. Indeed the ordinary isogeny volcano theorem applies over a finite field large enough to contain the neighbors under consideration; over the algebraic closure all $`\ell+1`$ cyclic subgroups are available at each step. The exceptional invariants $`0,1728`$ both reduce to the supersingular point here. [Kohel's ordinary volcano theorem in Sutherland, §§2.9–2.12](https://arxiv.org/pdf/1208.5370#page=7)

Take a pole at maximal depth $`d`$ among the poles of $`F`$ in this component. At any descending child $`j_1`$ of that pole, $`T_\ell F`$ has a pole, and is regular at depths greater than $`d+1`$. For the first assertion, specialize $`j=j_1+u`$ in the modular polynomial over $`\overline{\mathbb F}_2[[u]]`$. Its root corresponding to the parent is simple at $`u=0`$ because exactly one kernel leads there. It lifts uniquely by Hensel's lemma and is nonconstant, since $`\Phi_\ell(j,Y)`$ is monic in $`j`$ even after fixing $`Y`$. Evaluating $`F`$ on this branch gives a pole. All other roots are integral over the local ring and reduce to regular points of $`F`$, so their contributions cannot cancel it. The same regularity argument applies at a vertex with no polar neighbor. Thus the maximal polar depth increases by exactly one. It follows in particular that $`T_\ell f`$ is nonconstant. More generally the functions $`f,T_\ell f,T_\ell^2 f,\ldots`$ are linearly independent in characteristic two, since the latest iterate in any finite sum has a pole deeper than those of all earlier iterates.

Finally $`X(q)`$ is transcendental over $`\mathbb F_2(q)`$. In the binary kernel of its coefficient sequence, the subsequence on $`2^k n+1`$ for $`k\ge3`$ starts with one and has its next one at $`n=2^{k-2}-1`$. The least positive odd square root of one modulo $`2^k`$ larger than one is $`2^{k-1}-1`$. These different gaps give infinitely many kernel subsequences, and Christol's theorem gives transcendence. Every nonconstant rational function of $`X`$ is therefore transcendental over $`\mathbb F_2(q)`$. In particular $`h(q)=T_\ell f`$ is nonautomatic. The integral Euler product $`\mathcal B/q=\prod_{m\ge1}(1-q^m)^{e_m}`$ gives $`b_n=-\sum_{m\mid n}m e_m`$. Its parity depends only on the odd part of $`n`$, so $`h_{2n}=h_n`$. Hence $`h+h^2`$ keeps exactly the odd discrepancies. This rational function of $`X`$ still has a pole, so its coefficient sequence is also nonautomatic and has infinite support. Even a single violation repeats under every doubling of its index. [Christol, Kamae, Mendès France and Rauzy](https://www.numdam.org/item/BSMF_1980__108__401_0/) · [Euler product for the score lift](the-fourier-growth-of-the-logarithmic-derivative-at-a-first-drop.md#euler-products-and-a-borcherds-criterion)

## The tripling difference on the genus-zero curve

There is an exact modular function for the difference of the **original score lift modulo two** at two isogenous arguments. Let $`q=e^{2\pi iz}`$ and reduce the integral Laurent expansion of $`h=(\eta(z)/\eta(3z))^{12}`$ modulo two. Set $`u=1/(1+h)`$, which begins with $`q`$. This is a rational coordinate on $`X_0(3)`$ in characteristic two. Write $`B(q)=\overline{\mathcal B}(q)`$ as above. Then

~~~math
 B(q)+B(q^3)=
 \begin{cases}
    u, & J=\infty,\\[2pt]
    u+u^{2^J}, & J<\infty.
 \end{cases}
~~~

Both outcomes descend to the same genus-zero modular curve. The only pole is at $`u=\infty`$, above the supersingular invariant $`j=0`$. Its order is one under persistence and exactly $`2^J\ge8`$ at a finite drop. In particular an independent upper bound of seven on this pole order would settle the benchmark. At any one fixed threshold $`1<t<M(P_0)`$ the same bound for the corresponding tripling difference would prove a positive uniform measure gap. Equivalently, specialize this modular function at $`u=\omega`$ with $`\omega^2+\omega+1=0`$. Its value is $`\omega`$ under persistence. At a finite drop the value is zero for even $`J`$ and one for odd $`J`$. A bound on pole order or a determination of this value directly from the unrestricted arithmetic minima remains open.

Indeed the classical formulas give $`j(z)=(h+27)(h+243)^3/h^3`$ and $`j(3z)=(h+27)(h+3)^3/h`$. After reduction at two, they yield the particularly simple pair

~~~math
        X(q)=u(1+u)^3,\qquad X(q^3)=u^3(1+u),\qquad
        X(q)+X(q^3)=u+u^2.
~~~

Under persistence, $`P(q)+P(q^3)`$ therefore satisfies $`S+S^2=u+u^2`$ and has zero constant term. Of the two solutions $`u,u+1`$ this selects $`u`$. At a finite drop apply $`\sum_{h'=0}^{J-1}(\cdot)^{2^{h'}}`$ to $`X(q)+X(q^3)`$ and telescope. The coordinate $`u`$ has one simple pole on the curve, which gives the claimed orders. In both cases differentiation in $`u`$ gives one, so the order of the pole records information lost by differentiation in characteristic two. [Elkies, *Elliptic and modular curves over finite fields and related computational issues*, equations (26)–(27)](https://people.math.harvard.edu/~elkies/xisog.pdf#page=20)

The same parametrization gives an explicit square root for the four-parameter product under persistence. Put $`P=P(q)`$, $`P_3=P(q^3)`$. The four roots $`v`$ of $`v(1+v)^3=X(q)`$ label the four quotients, with reciprocal invariants $`X'=v^3(1+v)`$. One root is $`u`$, tending to zero at the chosen cusp, and the other three tend to one. For the root $`u`$ the zero-constant solution of $`P'+(P')^2=X'`$ is $`P_3=P+u`$. For each of the other three it is $`1+P+v`$, since $`X+X'=v+v^2`$. Those three solutions are precisely $`P(\zeta^a q^{1/3})`$ at the other quotient nomes. Evaluating the monic quartic at $`1+P`$ gives

~~~math
 (1+P_3)\prod_{a=0}^2 P(\zeta^a q^{1/3})
     =(1+P)P^3+X=P(1+P)^3.
~~~

It follows that the chosen-branch product has the closed form

~~~math
 \mathcal N=P(1+P)^3\frac{P_3}{1+P_3}
     =\left[u^2(1+u)^2\frac{1+P}{1+P_3}\right]^2,
~~~

since $`X(q)X(q^3)=u^4(1+u)^4`$. The distinction between $`P_3`$ and $`1+P_3`$ in the intermediate quartic identity specifies the sheet above the quotient curve.

## The Fricke trace at every odd degree

For odd $`N\ge3`$, let $`w_N`$ be the Fricke involution on $`X_0(N)`$, which sends a cyclic isogeny to its dual. Set $`\delta_N=1`$ for $`N\equiv3,5\pmod8`$ and $`\delta_N=0`$ for $`N\equiv1,7\pmod8`$. The series $`F_N(q)=B(q)+B(q^N)`$ extends to a rational function over $`\mathbb F_2`$ on this curve. Summing over the two orientations gives the constant

~~~math
 F_N+w_N^*F_N=
 \begin{cases}
   \delta_N,&J=\infty,\\
   0,&J<\infty.
 \end{cases}
~~~

To construct the function, take a generic cyclic isogeny $`\phi:E\to E'`$ of degree $`N`$ over an algebraic closure of $`K=\mathbb F_2(X_0(N))`$. Both curves are ordinary. The two classes of geometric points $`Q`$ of exact order eight on $`E`$ modulo sign label the two roots $`T_E(Q)`$ of $`T^2+T=1/j(E)`$. This identification is natural under isomorphisms and Galois action. Indeed, in the model $`y^2+xy=x^3+a`$ with $`a=1/j(E)`$, the label is $`x(Q)^4/a^{1/2}`$, and the automorphisms of an ordinary curve with this model fix the abscissa. [Eight-torsion calculation](eight-torsion-and-the-dyadic-score-on-one-ordinary-elliptic-curve.md#what-the-double-cover-parametrizes) · [Cyclic isogenies and the Fricke involution, Elkies](https://abel.math.harvard.edu/~elkies/M263.12/index.html)

Since $`N`$ is odd, $`\phi`$ transports these two classes bijectively to those of $`E'`$. Thus $`U=T_E(Q)+T_{E'}(\phi Q)`$ is independent of $`Q`$. Switching classes adds one to both terms. The sum depends only on the isomorphism class of the generic isogeny, so every automorphism of the algebraic closure over $`K`$ fixes it. Moreover $`U^2+U=1/j(E)+1/j(E')`$ is a separable equation over $`K`$. Thus $`U`$ belongs to the separable closure of $`K`$ and is fixed by its Galois group, which gives $`U\in K`$. [The cyclic isogeny moduli problem in good characteristic, Milne](https://www.jmilne.org/math/CourseNotes/MFc.pdf#page=107)

At the standard cusp the right side expands as $`X(q)+X(q^N)`$ and has zero constant term. Hence $`U`$ is regular there and has value zero or one. Choose $`U_N`$ from $`U,U+1`$ with value zero. The identity $`P^2+P=X`$ implies its expansion is $`P(q)+P(q^N)`$, by uniqueness of the solution with zero constant term. On reversing the isogeny the composite $`\widehat\phi\phi=[N]`$ acts on the original two classes. It exchanges them precisely when multiplication by $`N`$ represents the nonidentity in $`(\mathbb Z/8\mathbb Z)^\times/\{\pm1\}`$. Therefore $`U_N+w_N^*U_N=\delta_N`$. [Dual isogenies, Sutherland](https://math.mit.edu/classes/18.783/2013/LectureNotes7.pdf#page=2)

The score series satisfies $`B=P`$ under persistence and $`B=P+P^{2^J}`$ at a finite drop. Thus $`F_N=U_N`$ in the first case and $`F_N=U_N+U_N^{2^J}`$ in the second. In the latter case the two values of $`\delta_N`$ satisfy $`\delta_N+\delta_N^{2^J}=0`$, proving the formula. At degree three, $`U_3=u`$ and reversal sends $`u`$ to $`1+u`$. The two cusp values $`F_3(\infty),F_3(0)`$ are consequently $`(0,1)`$ under persistence and $`(0,0)`$ at every finite first drop.

For a fixed $`1<t<M(P_0)`$, replace $`c_h`$ by $`\mathbf1_{G_m\ge t^m}`$ at $`m=64\cdot2^h`$. These bits form an initial run of ones by the score inequalities. The run is infinite exactly when every nontorsion unit has measure at least $`t`$. The same proof applies to its generating function. An independent derivation of Fricke trace one from these minimizing scores at **one** degree $`N\equiv3,5\pmod8`$ would therefore prove a positive uniform gap. The formula computes the trace conditional on the run and leaves that arithmetic evaluation open.
