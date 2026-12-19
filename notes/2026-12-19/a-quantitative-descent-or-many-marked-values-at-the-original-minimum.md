# A quantitative descent or many marked values at the original minimum

At a fixed stride a [failure of the one-class test](the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#the-universal-bound-and-strict-descent) strictly decreases the binary count after taking the power. Here even a small fraction of the possible log count in the marked class forces a decrease. The estimate is simultaneous over **all strides**, including composites, and uses the original prime and word length.

At a prime stride we can do better when doubling the width nearly doubles the log count. At a minimizing multiplier, any two specified classes then already give nearly the full log count of one class in signed zero sums. This second assertion needs only comparison with a few multipliers at the same prime. The proof uses reduction of a selected rotation of a polynomial and includes primes with no nontrivial roots of unity of the given stride in the prime field.

## Finite statements

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Write

~~~math
       B_v(z)=\left\{\sum_{i=0}^{v-1} b_i z^i:b_i\in\{0,1\}\right\},
             \qquad S_v(z)=\ln|B_v(z)|,\qquad S=S_n(x),\quad s=S/n .
~~~

For any integer $q\ge2$ put $y=x^q$ and require $y$ of order at least $n$. Write

~~~math
   T_q(x)=\left\{\sum_{i=0}^{n-1} b_{qi}x^{qi}:
         b_j\in\{-1,0,1\},\quad \sum_{j=0}^{qn-1}b_j x^j=0\right\},
                    \qquad \tau_q=\ln |T_q(x)|.
~~~

**Theorem 1.** There are absolute $c,s_0>0$ such that whenever $s\le s_0$ and $S_n(y)\ge S$,

~~~math
             \boxed{\displaystyle \tau_q\ge\frac{c}{q^2} S_n(y).}    \tag{1}
~~~

For $q>1/s$ the factor $c/q^2$ can be replaced by $1-\ln2$. Thus (1) holds simultaneously for all eligible strides if $x$ minimizes the binary count even just at this prime. More generally (1) still holds if

~~~math
        S_n(y)\ge S-\exp(c s^{-1/3}\ln(1/s)).                         \tag{2}
~~~

Consequently one fixed stride giving a small marked log count relative to $S_n(y)$ requires a drop by at least the amount in (2), regardless of the degree of a lift.

**Theorem 2.** Fix a prime $q$ and $0\lt\delta\lt 1/2$. Assume $s\to0$, $S_{2n}(x)=(2-o(1))S$, (2) and

~~~math
                 S_n(\omega x)\ge (1/2+\delta) S
          \qquad(\omega\in\mathbb F_p,\ \omega^q=1).
~~~

Then $S_n(y)=S_{qn}(x)+o(S)\ge (2-o(1))S$, and for any two distinct indices $0\le i,j\lt q$,

~~~math
 \boxed{\displaystyle
      \ln\left|x^i(B_n(y)-B_n(y))\cap x^j(B_n(y)-B_n(y))\right|
                          =(1+o(1))S_n(y).}                           \tag{3}
~~~

In fact $S_{\lfloor n/q\rfloor}(y)=(1+o(1))S$. The intersection in (3) counts all values $t$ attainable with $t,-t$ on the two classes in a signed zero sum supported there. In particular $\tau_q=(1+o(1))S_n(y)$.

Thus a fixed prime stride with a positive proportional deficit in the marked log count, at a multiplier with $S_{2n}(x)\sim 2S$, forces either the drop beyond (2) or a rotation with at most $(1/2+o(1))S$ log count. The latter option is absent when $q\nmid p-1$.

If uniform exponential growth fails, the hypotheses of Theorem 2 hold on a set of dyadic blocks of natural density one, for every bit length in each block, every absolute minimizing pair and each fixed prime $q$. At these minima $S_n(y)\sim q S$. This implication is proved below. The results leave open a bound at arbitrary $x$ with a substantially smaller count at its power. That case is necessary for the uniform gap.

## Estimates at a short width in the original prime

We give the details needed to use the lattice estimates at the actual prime, including when the word at a smaller width has a different minimizing multiplier. All asymptotic statements below are as $s\to0$. We use $v\le n$, a residue $z$ of order at least $v$ and $L=S_v(z)$ with $\rho=L/v\to0$. Write $\Lambda$ for the integer kernel on these sites. Define

~~~math
       C_t=\min_{M\subseteq\Lambda}
                 \big((v-\mathop{\mathrm{rank}}M)t+\ln\det M\big)
~~~

over sublattices, with Euclidean covolume in the span and $\det0=1$. Let $M_t$ be the minimizer of greatest rank, $u=\ln\sqrt2$, $`D=v-\mathop{\mathrm{rank}}M_u`$ and $F$ the primitive gcd of the rows of $M_u$, with positive leading coefficient. For a polynomial $A$ denote its degree by $d_A$, log Mahler measure by $h_A$ and the log volume of the first $m$ consecutive coefficient shifts less $m h_A$ by $E_A(m)$. Use $X=L-vh_F$.

We will use the following estimates with absolute constants,

~~~math
 \begin{aligned}
      & d_F\le D,\quad D\ln(1/\rho)\ll X,\quad
           E_F(v)\ll X,\quad C_u\le vh_F+O(X),
      \\ & 2L-S_{2v}(z)\gg X\ge \exp(c_1\rho^{-1/3}\ln(1/\rho)).
 \end{aligned}                                                       \tag{4}
~~~

Here $F$ is monic with unit constant term and $F(z)=0\bmod p$.

For justification at width $v$ use [the common lifting argument](the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small). The proof of the lift there uses the small rate $\rho$, order at least $v$ and $\ln p\gg v$. It gives a nontorsion unit $\alpha$ reducing to $z$ with the same $M_u$, taking threshold $U=\ln p/(5D)\gg1/\rho$. In detail the binary comparison gives $C_u\le48 L$ and $1\le D\ll L$. Padding $M_u$ to width $v+D$ as a trial at $U$ costs at most $C_u+2DU<\ln p$. The consecutive codimension argument gives a polynomial vanishing modulo the prime and dividing the rows at $U$, with a nontorsion irreducible factor vanishing there as in that proof. Nesting gives the same largest-rank minimizers through $U$ at the native unit. In each modular fiber the loss in log count on lifting is at most $O(v(1+U)e^{-2U})=o(D)$ by (9) there, using $v/D\ll U$.

Thus the [native two-block estimates (1), (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) apply with log count $L+o(D)$ and the same $F$. The native log count at $2v$ is at least the modular one. The term $o(D)$ is absorbed using the codimension estimate there. Since the minimal polynomial of $\alpha$ divides $F$, we have $h_\alpha\le h_F\le\rho$. The [degree lower bound for log measure](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) yields $\ln D\ge\ln\deg\alpha\gg \rho^{-1/3}\ln(1/\rho)$, proving (4).

In particular $n$ grows faster than every fixed power of $1/s$ whenever the hypotheses of Theorem 1 hold with $s\to0$, by (4) at $n$.

### A polynomial controlling the projections

For the same word put $t=2\ln(v/D)$, let $P$ be the normalized primitive gcd of the rows of $M_t$ and write $Z=2L-S_{2v}(z)$. In the applications $Z=o(L)$. We claim

~~~math
    0\le L-vh_P\ll Z+Dt,\qquad
                 d_P+E_P(v)\ll Z+Dt,\qquad P(z)=0\bmod p .           \tag{5}
~~~

Also, if the rows of $M_t$ split into relations on the classes modulo a stride $q$ dividing $v$, then

~~~math
                   q S_{v/q}(z^q)\le L+o(X).                         \tag{6}
~~~

Indeed project a modular fiber off the span of $M_t$ after subtracting one word. The number of projected values has log at most $O(v(1+t)e^{-2t})=o(D)$ by the same [projection estimate (9)](the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) with $U$ replaced by $t$. That Gaussian argument uses only the projected lattice determinant inequalities at the threshold in question. Equal projections give differences in the real span of $M_t$, and these differences belong to $M_t$ by primitivity in the kernel. Hence their class readings are equal when the rows split, proving (6).

To prove (5), by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) $P\mid F$, so $P$ is monic with unit constant term and $h_P\le h_F$. The [shift extension for the actual gcd](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) gives

~~~math
          (v-d_P)h_P+E_P(v-d_P)\le C_t+Dt\le L+O(X+Dt) .
~~~

For clarity, adjoin the translates by one more position of the original minimizing lattice until the next rank increase is one. There are at most $D$ such steps by codimension. The minimizing span uses both endpoints by the same isometric inclusion argument applied to a shift or inverse shift. Each added projected lattice costs at most $t$ times the rank increase by optimality of $M_t$. With the initial codimension already in $C_t$ this gives the first inequality after saturation and restriction to width $v$. By (4), $D=o(L/\ln(1/\rho))$ when $Z=o(L)$. Thus $Dt=2D\ln(1/\rho)+2D\ln(L/D)=o(L)$ and the cost is below $\ln p$. The determinant bound applies before saturation at the extended width, so the saturation index is prime to $p$. Hence all fitting shifts of $P$ at the extended width are relations. In particular $P(z)=0\bmod p$.

For any monic integer $A$ with unit constant term reducing to zero at $z$ and $1\le d_A\le m$, we have

~~~math
        S_m(z)\le(m-d_A)h_A+E_A(m-d_A)+O(d_A\ln(2m/d_A)).             \tag{7}
~~~

Indeed use the [projection volume upper bound](crossing-at-an-ordinary-minimum.md#using-the-polynomial-at-all-widths) for the remainder modulo $A$. Its projected cube has volume at most $\binom m{d_A}^{1/2}$ by the formula for a zonotope and Cauchy–Binet, and the unit cells add at most $d_A\ln 2$ to the log volume. By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
        E_P(2v-d_P)\le (1+o(1))E_P(v-d_P)+O(d_P)
~~~

since $d_P\le D=o(v)$. Apply (7) at $2v$ with $A=P$, noting $d_P\ln(4v/d_P)\ll Dt$. Then

~~~math
       2L-Z\le 2v h_P+(1+o(1))(L-vh_P)+O(X+Dt).
~~~

This proves both estimates of (5) by (4) and monotonicity of the excess.

## When the minimizing rows split

Use $v=qm\le n$, $z=x$, with the same notation as in (4)–(6), and assume $y=x^q$ has order at least $n$. Suppose that every row of $M_t$ is a sum of relations on the classes modulo $q$. Then

~~~math
                        S_v(y)\le L-c_2 X                             \tag{8}
~~~

with an absolute $c_2>0$, for all sufficiently small $\rho$.

Indeed $M_u\subseteq M_t$, so the smaller threshold also splits. At that threshold the minimizing lattice in width $v$ is exactly the direct sum on the $q$ classes of the greatest-rank minimizing lattice for $y$ in width $m$. Each class minimizer embeds into the full one by isometric inclusion. Conversely the full minimizer lies in the direct sum of the class kernels by splitting. The greatest-rank minimizer in that direct sum is the product of the individual ones, by the variational inequalities or by projecting to each class. For the latter argument, any nonzero projection off a class minimizing span would produce a lattice of rank $j>0$ with determinant strictly greater than $e^{uj}$ by optimality in the class, but at most $e^{uj}$ by contraction of a rank-$`j`$ quotient of $M_u$. Primitivity then gives inclusion in each class minimizer.

Let $G$ be the gcd at $u$ for $y$ at width $m$. The direct sum gives $F=G(X_0^q)$, with $X_0$ denoting the polynomial variable. Write $L'=S_m(y)$, $X'=L'-mh_G$. By (6), $L\le q L'\le L+o(X)$, so $L'/m\to0$. Thus $qX'=qL'-vh_F\ge X$. Apply (4) to $y$ at $m$. Concatenating $\lfloor q/2\rfloor$ pairs and at most one singleton block gives $S_v(y)\le qL'-c_3 q X'$, proving (8).

## Proof of Theorem 1

For any $a\le n$, successive recovery of the classes gives

~~~math
            qS_a(y)\le S_{qa}(x)+(q-1)\tau_q.                         \tag{9}
~~~

Indeed fix a total and the first $i$ class readings. Subtract one such tuple of readings from the others. The first $i$ classes have zero differences and can be discarded. Divide by $x^i$ and pad on the right. The next difference after division belongs to $T_q(x)$, and the last class is determined.

Taking $a=n$ and bounding $S_{qn}(x)$ by $\ln p$ proves the claim for $q>1/s$ under $S_n(y)\ge S$. Under (2) this gives the factor $1-\ln 2-o(1)$ in that range by (4), taking $c\lt c_1$.

It remains to rule out a sequence with $s\to0$, $2\le q\le1/s$, (2) for a sufficiently small absolute $c$ and

~~~math
                         \tau_q=o(S_n(y)/q^2).
~~~

Put $m=\lfloor n/q\rfloor$, $v=qm$, $z=x$, $L=S_v(x)$. Truncation costs at most $q\ln2$, so $\rho=L/v\sim s$ by (4). That same bound at both $n$ and $v$ implies that the error allowed in (2), even with any fixed power of $q$ added, is $o(X)$ and $o(S/q^2)$, where $X$ is at width $v$. By (9) at $a=n$ and concatenation, $S_n(y)\le S+\tau_q$. Thus $S_n(y)=S+o(S/q^2)$ and $\tau_q=o(S/q^2)$. It follows from (9) and the cost $O(q^2)$ of truncating $qn$ to $qv$ that

~~~math
                 qL-S_{qv}(x)=o(S/q).
~~~

Grouping the $q$ blocks in pairs gives $Z=2L-S_{2v}(x)=o(S/q^2)$. Similarly put $L'=S_m(y)$. By (9) at $a=m$ and the union of the classes,

~~~math
                 L\le qL'\le L+(q-1)\tau_q=L+o(S/q).
~~~

Hence $L'/m\sim s$. As $S_v(y)\ge S-o(S/q^2)$ we have $qL'-S_v(y)=o(S/q)$, and pairing gives $2L'-S_{2m}(y)=o(S/q^2)$.

Apply (4)–(5) to $x$ at $v$ with $P$ as there, and (4) to $y$ at $m$ with $G$ its gcd at threshold $u$. We obtain

~~~math
 \begin{aligned}
   L-v h_P+E_P(v)+d_P\ln(2v/d_P)&=o(S/q^2),
   \\ L'-m h_G+E_G(m)+d_G\ln(2m/d_G)&=o(S/q^2).
 \end{aligned}                                                       \tag{10}
~~~

To check the logarithmic factors, both codimensions at $u$ are at most $\epsilon S/(q^2\ln(1/s))$ with $\epsilon\to0$. Insert this upper bound in $D\ln(2n/D)$ by monotonicity. Since $\ln q\le\ln(1/s)$ and $\epsilon\ln(1/\epsilon)\to0$, the result is $o(S/q^2)$.

### Cancelling an auxiliary factor in the residue field

Set $A=G(X_0^q)$. Insertion into the sites divisible by $q$ is isometric and takes the modular kernel for $y$ at width $m$ into the one for $x$ at width $v$. By inclusion of minimizing spans and nesting, the class minimizer at $u$ maps into $M_t$. Therefore $P\mid A$, by taking gcds of the inserted rows over the rationals. Put $R=A/P$. Orthogonal grouping of the $v$ shifts gives $E_A(v)=q E_G(m)$. Also $h_A=h_G$. Consequently

~~~math
           v h_R+E_R(v)+d_R\ln(2v/d_R)=o(S/q),                       \tag{11}
~~~

using zero for the degree term when $R=1$. Indeed $v h_R=v h_G-v h_P\le qL'-L+o(S/q^2)$, the degree term is at most $q d_G\ln(2m/d_G)$, and we use the [signed combination estimate (6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) for the centered log modulus of $R$ as that of $A$ less that of $P$.

Let $\zeta$ be a primitive complex $q$-th root of unity, and $J$ the monic lcm of the rotations $\zeta^{-i d_R}R(\zeta^i X_0)$ for $0\le i<q$. Its coefficients are rational by Galois symmetry and integral by monicity and integrality of the roots. Its constant term is a unit. Thus by rotation invariance $J=J_0(X_0^q)$ for a monic integer $J_0$. We have

~~~math
        v h_J\le q v h_R,\qquad
        E_J(v)\le 2q E_R(v)+q^2 d_R h_R,\qquad
        d_J\ln(2v/d_J)\le q d_R\ln(2v/d_R).
~~~

For the middle inequality use the [common-width argument (5)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) at width $2v$. Compare the successive lcm with the next input by the [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations), retaining each gcd as an output. Average over embeddings of the cyclotomic field so the nonzero resultant terms have nonnegative average by integrality of the norm. The sum of log measures and the sum of degrees are preserved. Subtract $2v$ times the sum of log measures from both sides. The correction on the output side is at most $q^2 d_R h_R$, and each output has at least $v$ shifts since $q d_R=o(S)$. Use monotonicity on the outputs and subadditivity on the inputs.

All three bounds are $o(S)$ by (11). Thus $J(x)\ne0$, since otherwise (7) gives $L=o(S)$. For every row $B$ of $M_t$, the product $JB$ is divisible by $A$ since $P\mid B$ and $R\mid J$. Its reading on each class vanishes at $x$ by $G(y)=0$ and $A=G(X_0^q)$. As $J=J_0(X_0^q)$ this reading equals $J(x)$ times the corresponding reading of $B$. Hence the rows split. Now (8) contradicts $S_v(y)\ge L-o(X)$ by (2). This proves (1) for some positive absolute constant, decreasing $c$ in both (1) and (2) if necessary.

## Proof of Theorem 2

Use $v=qm$, $m=\lfloor n/q\rfloor$ again. This time $q$ is a fixed prime. By truncation $Z=o(S)$, so as in (10) we have

~~~math
                 v h_P=S+o(S),\quad
           E_P(v)+d_P\ln(2v/d_P)=o(S).                               \tag{12}
~~~

Consider the rotations $P_i(X_0)=\zeta^{-i d_P}P(\zeta^i X_0)$, $i\in\mathbb Z/q$. For each nonempty subset $I$ of these indices define $U_I$ by the following root multiplicities, using zero for the maximum over the empty set,

~~~math
       \mathop{\mathrm{mult}}_w U_I =
        \left(\min_{i\in I}\mathop{\mathrm{mult}}_w P_i
                -\max_{i\notin I}\mathop{\mathrm{mult}}_w P_i\right)_+ .
~~~

This is the number of positive integer levels at which the rotations with multiplicity at least that level are exactly $I$. Use monic normalization. Thus $P=\prod_{I\ni0}U_I$. Distinct subsets of the same cardinality give coprime polynomials since the sets at a point are nested. The polynomials have algebraic integer coefficients in the cyclotomic field and unit constant terms.

Every $U_I$ has degree at most $d_P$, log measure at most $h_P$ and excess $o(S)$ at shift count $v$, in every embedding. For the excess, take the gcd over $I$ and divide it by its gcd with the lcm over the complement, using one for the empty lcm. Apply the [gcd and quotient bounds (5)–(6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) and (12). All intermediate degrees are $O_q(d_P)$ and log measures $O_q(h_P)$. The nonnegative excesses are small in every embedding since their average is small and $q$ is fixed. The same cost bounds with constants depending on $q$ hold for products of any subcollection, using the signed combination bound again.

### Which factors can vanish at the given residue

Reduce the cyclotomic integers at a prime over $p$ and write $\bar\zeta$ for the reduced root of unity, still primitive since $p>q$ eventually. Some $U_I$ with $0\in I$ vanishes at $x$ by (5). We show that $I$ must be the singleton $`\{0\}`$.

The full set gives the gcd of all rotations, a polynomial in $X_0^q$. If it vanishes at $x$, all rows of $M_t$ split by this common divisor. This contradicts (8) because $S_v(y)\ge S-o(X)$ by (2), truncation and (4).

For $2\le |I|\lt q$ put $a(I)=|I|^{-1}\sum_{i\in I} i$ in $\mathbb Z/q$, and define

~~~math
                  R=\prod_{2\le |I|\lt q,\ a(I)=0} U_I .
~~~

It is integral since the Galois action sends $U_I$ to $U_{bI}$ under $\zeta\mapsto\zeta^b$. The translates of $I$ have the same degree and measure, since translating by $-a$ takes a root $w$ to $\zeta^a w$ preserving multiplicity. There are $q$ translates, exactly one centered and $|I|$ containing zero. Hence

~~~math
                d_R\le d_P/2,\qquad h_R\le h_P/2,\qquad E_R(v)=o(S).
~~~

Suppose $U_I(x)=0$ for such a partial set $I$ containing zero. Frobenius gives $U_{pI}(x)=0$. If $pI\ne I$, the resultant of these two polynomials is a nonzero algebraic integer divisible by the prime of reduction. The log of the absolute rational norm is at least $\ln p$. Yet by the [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $2v$, the log absolute resultant at each embedding is at most the sum of the two input log shift volumes, which is $O_q(S)$ by (12), the preceding bounds and subadditivity. Their sum is $o(\ln p)$, impossible. Thus $pI=I$. In particular $p a(I)=a(I)$, so $\omega=\bar\zeta^{a(I)}$ lies in the prime field. The centered translate gives $R(\omega x)=0$. By (7),

~~~math
       (1/2+\delta)S-O(q)\le S_v(\omega x)\le v h_R+o(S)\le S/2+o(S),
~~~

again impossible. This proves the singleton assertion.

### Keeping the count on one class

Write $`H=U_{\{0\}}`$, an integer polynomial by Galois invariance. We have $H(x)=0$ and (7) gives $v h_H\ge S-o(S)$. Distinct roots of $H$ have distinct $q$-th powers. Indeed at any such root the multiplicity in $P$ is strictly greater than that of every other point of its rotation orbit.

Let $G$ be the gcd for $y$ at width $m$ and threshold $u$. The rate at that width tends to zero since $S_m(y)\le S$. As in Theorem 1, $H\mid P\mid G(X_0^q)$. Distinct roots of $H$ contribute their multiplicities separately to $G$ after powering, since none is zero. By (4),

~~~math
            S\ge S_m(y)\ge m h_G\ge qm h_H\ge S-o(S).                 \tag{13}
~~~

### Any two specified classes

Put $B=B_m(y)$ and $A=B_n(y)$. For $1\le a\lt q$ we have $B+x^a B\subseteq B_n(x)$. By (13) a maximal disjoint family of translates of $B$ by elements of $x^a B$ has size $\exp(o(S))$. Its translating set $V$ satisfies $x^a B\subseteq V+B-B$ by maximality. Concatenate $q$ blocks, each scaled by the corresponding power of $y^m$, and absorb the final fewer than $q$ bits into the translating set. This gives

~~~math
          x^a A\subseteq V'+A-A,\qquad |V'|\le\exp(o(S)).
~~~

We have $S-o(S)\le\ln|A|\le q S+O(q)$ by (13) and concatenation. Moreover

~~~math
                  \ln |A+A-A|\le \ln|A|+o(S).                        \tag{14}
~~~

Indeed use the lift at $n,y$ from (4), taking the native support as an upper bound for the sum of three copies. Its binary log count is $\ln |A|+o(S)$. The [digit enlargement (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) bounds the extra cost by $o(S)$, since the native codimension is $o(S)$ and the negative set is a translate.

Hence $|A+x^a A|\le|A|\exp(o(S))$. Some fiber of this sum on pairs has size at least $|A|\exp(-o(S))$. Subtracting one fixed pair gives that many different elements of $(A-A)\cap x^a(A-A)$. Take $a=|j-i|$ and scale by $x^{\min(i,j)}$ for (3). The upper bound follows from (14) since $T_q(x)\subseteq A-A$ and $0\in A$. This completes the proof.

The same covering of $x^a A$ for every $a$ gives a further conclusion,

~~~math
                    S_{qn}(x)=S_n(y)+o(S).                            \tag{15}
~~~

Indeed the sum of the $q$ classes is covered by $\exp(o(S))$ translates of the sum of $2q-1$ signed copies of $A$. Apply the same digit enlargement. The lower bound follows by using only the zeroth class.

## Density one for absolute minimizing pairs

Suppose uniform exponential growth fails. Write $s(w)$ for the minimum binary log count per bit at width $w$ over nontorsion algebraic units, and $s_j=s(2^j)$. For large $j$, $s_j$ is nonincreasing with limit zero. Use [the original prime theorem (1), (6)–(7), (11a)](the-original-prime-width-at-almost-every-dyadic-scale.md) with its fixed $A$ and exceptional sets $`\mathcal E,\mathcal E_{*}`$. Outside $\mathcal E$ every minimizing pair over primes of bit length $n\in[2^j,2^{j+1})$ has $S=n s(n)$. Outside $`\mathcal E_{*}`$ we have $s(w)\sim s_j$ for all widths $w$ in that band, and $s_{j+1}\sim s_j$. Both exceptional sets have finite sum of $1/j$ by (2) and (12) there.

For any fixed integer $b\ge2$ exclude the exceptional sets and their backward shifts by up to $\lceil\log_2 b\rceil$ places. The remaining bands have density one, and throughout them $s(bn)\sim s_j$. For an absolute minimizing pair at $n$, the order of $x$ exceeds $bn$ eventually. Indeed the lift $\alpha$ in (4) at $n$ has degree $o(n)$ and log measure $o(1)$, so if the order were $i\le bn$ then the nonzero norm of $\alpha^i-1$ would be divisible by $p$ while having log absolute value at most $\deg(\alpha)\ln2+i h_\alpha=o(n)$. Now the all-prime lower bound (11a) at $bn$ gives $S_{bn}(x)\ge bn s(bn)$ since $s_j\to0$. Concatenation gives the other direction, hence

~~~math
                         S_{bn}(x)\sim b S .
~~~

Take $b=2,q$ for a fixed prime $q$. The order bound with $b=q$ gives eligibility of both $x^q$ and every $\omega x$ in Theorem 2. Thus all its comparisons hold by minimality. In this case (15) gives $S_n(x^q)\sim q S$. Consequently the log counts on the left of (3) and $\tau_q$ are both asymptotic to **$`q S`$** at these minima. One density-one set of bands works for every fixed $q$ by diagonalization. For example, for the first $r$ primes remove only the tail of the union of their exceptional sets of bands past a cutoff so large that the remaining sum of $1/j$ there is below $2^{-r}$. The union of all removed tails has finite sum of $1/j$.
