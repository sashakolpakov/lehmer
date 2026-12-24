# Full binary coverage at the degree threshold at large orders

## A missing residue at the original length

Let $p$ be an $n$-bit prime, $P=\ln p$, $`x\in\mathbb F_p^\times`$, and

~~~math
   A_m=\sum_{i=0}^{m-1}\{0,x^i\},\qquad
   S(j)=\ln |jA_m|,\quad S=S(1),\quad s=S/m,\quad L=\ln(1/s).
~~~

The set $`jA_m`$ uses digits from zero through $j$. Write $`h_d`$ for the least positive log Mahler measure of an algebraic unit of degree at most $d$.

**Theorem.** Let $j$ be a positive integer. There are absolute $`c,c_0>0`$ such that the following holds for $s$ sufficiently small. Suppose the multiplicative order of $x$ is at least $3n$ or at least $m$. If even one residue is missed with digits through $j$, there is a nontorsion algebraic unit of degree $2\le d\le n$ and log measure $H$, with minimal polynomial vanishing at $x$ modulo $p$, such that

~~~math
     \boxed{\displaystyle
           m H+d\ln j+c d\,s^{-1/3}L\le S(j)< P .}                  \tag{1}
~~~

If up to $`c_0/s`$ digits have been prescribed at arbitrary sites $J$ and a residue is missed, the same unit conclusion holds for the restricted count with

~~~math
           m H+d\ln j+c d\,s^{-1/3}L\le S_J(j)< P .                            \tag{2}
~~~

Here $`S_J(j)`$ is the log number of readings with those prescribed digits. It is independent of their assigned values by translation. In particular the alternative $P-O(s^{1/20} S)$ in the [support estimate (2)](a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#counts-at-one-multiplier) can be replaced by $P$.

For $`h_n`$ sufficiently small and $`\mathrm{ord}_p(x)\ge3n`$, take $`m=\lceil P/h_n\rceil`$. Then $`s\le h_n`$, and

~~~math
 \boxed{\displaystyle
      \sum_{0\le i\lt m,\ i\notin J}\{0,x^i\}=\mathbb F_p
                  \qquad (|J|\le c_0/h_n).}                          \tag{3}
~~~

Indeed (2) is impossible since $mH\ge P$. Prescribed bits merely translate the sum on the other sites. Thus even without any assumption that $x$ minimizes a count, the coefficient of $`P/h_n`$ for full binary coverage is one. The [earlier binary block argument](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#a-missing-residue-at-one-prime) required a large multiple of this length. The [earlier estimate at this precise length](a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#the-threshold-at-every-bit-length) supplied a lower bound on the number of residues.

## When the full lattice minimizes

For $v$ positions take the integral lattice $`\Lambda_v`$ of coefficient vectors whose polynomial is zero at $x$ modulo $p$. Use covolumes in the real spans and put

~~~math
        B_v(t)=\min_{R\subseteq\Lambda_v}
                  \{\ln\det R+t(v-\mathrm{rank}\,R)\}.
~~~

The whole lattice costs $P$ at every positive width. Our main claim needs **no order condition**. For a sufficiently large absolute $C$, at every $j\ge1$ put $t=\ln j+L/2-C$. For $s$ sufficiently small,

~~~math
 \boxed{\displaystyle
       S_J(j)\ge B_m(t)\qquad(|J|\le c_0/s).}               \tag{4}
~~~

There is no additive error. In particular $`B_m(t)=P`$ forces full coverage. We prove this by first making a small real correction after projecting off a lattice of polynomial multiples. A second correction inside that lattice finishes the integer representation.

We use two covering results in the repo. Their roles and normalizations are as follows.

* The [oblique cube bound](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#selecting-directions-using-rank-increases) gives sup norm covering radius at most $1.47$ inside the span of a final lattice. It applies when for every rank-$`h`$ projection one can start with an interval lattice of projection trace sufficiently small compared with $h$, whose dual sublattices have covolume at least $e^{-10^{-5}a}$ in rank $a$. Each subsequent extension must be primitive of rank increase one with quotient length at most $e^{10^{-5}}$ and normalized perpendicular increment having a coordinate of modulus at least $e^{-10^{-5}}$. The strict numerical margin in that proof permits a sufficiently small fixed bound on the initial trace divided by $h$.
* For a centered zonotope $K$ in Lewis coordinates and a lattice $\Gamma$ spanning a subspace $W$, the [central section estimate (5)](one-metric-for-all-alphabets-and-all-images.md#the-lattice-minimum-in-this-metric) gives $`\Gamma+C_1 e^t (K\cap W)`$ covering $W$ when all rank-$`a`$ sublattices of the dual have determinant at least $e^{-ta}$. The dual is taken inside $W$.

The first result uses the comparison in [Sections 6–7 of Letwin, Reis and Rothvoss](https://hexagonmath.org/pdf/2612.01564v1#page=20), and the second uses [their Lemma 4.3](https://hexagonmath.org/pdf/2612.01564v1#page=13).

## A short interval for the integer correction

Fix a sufficiently small absolute $\delta>0$ for the first covering result, then $`C_2`$ sufficiently large depending on $\delta$. Take $`\lambda=C_2s`$ and decrease the bound on $s$ as needed. We can suppose $\lambda\le10^{-7}$. At the price $\lambda$ choose greatest-rank ordinary minimizers $`M_v`$. For $v\le m$ their codimensions are at most

~~~math
       B_v(\lambda)/\lambda
              \le 48 S/\lambda = 48m/C_2 <\delta m/10 .
~~~

Here we used $\lambda\le\ln\sqrt2$ and the [binary determinant comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) on the shorter list. On $[\delta m,2\delta m]$ they are nonzero, and both endpoints are active by uniqueness under translation. Both translates lie in the next minimizer by [determinant submodularity](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Thus codimensions do not increase. Choose consecutive widths $w,w+1$ in this interval of equal codimension $D$.

For any minimizer $`M_v`$, every rank-$`a`$ sublattice of its dual in its span has determinant at least $e^{-\lambda a}$. For a primitive sublattice project $`M_v`$ onto its span, obtaining the dual there, and compare the kernel as a trial. Saturation proves the bound for all sublattices.

If $D=0$ then $`M_w=\Lambda_w`$. For any interval of length $w$ the corresponding relation lattice has the same property. After deleting $J$ choose the starting interval for the oblique bound by averaging over disjoint length-$`w`$ intervals. We detail the deletion argument below. Once shortened, adding any new retained site increases the rank by one and costs quotient length one, since the retained initial block generates $`\mathbb F_p`$. Thus the entire shortened modular lattice has covering radius at most $1.47$ in sup norm in this case.

Suppose now $D>0$. Then $`M_w`$ is primitive in $\mathbb Z^w$, since saturation in the kernel holds by optimality and a further index would be $p$, impossible since $`\ln\det M_w\le P-\lambda D`$. The same holds at $w+1$. Their spans are the fitting multiples of a single primitive polynomial $F$ of degree $D$, by [growth by one under shifting](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#moving-backwards-from-the-original-width). Thus they are the full lattices $`\mathcal T_F(w)`$ and $`\mathcal T_F(w+1)`$ by Gauss's lemma, and $F(x)=0\bmod p$. The new top shift has perpendicular length at most $e^\lambda$, by testing the preceding lattice with a zero coordinate. This length is at least the magnitude of the leading coefficient, and the other end gives the corresponding bound on the constant. Thus both ends are units.

At every longer width the same bounds on perpendicular lengths hold by translating the old orthogonalization trial. Dual sublattice bounds persist by projecting onto the old span, since the new rank-one kernel in the dual has generator of length at least $e^{-\lambda}$. Write $V$ for the $D$ by $m$ matrix of remainders of the powers modulo $F$ in its integral power basis and $`v_i`$ for its columns. Put $`G_I=V_I V_I^{\mathsf T}`$ for a sublist. On an interval $I$ of length at least $b=2w+1$,

~~~math
 \begin{aligned}
    v_i^{\mathsf T}G_I^{-1}v_i&\le 1-e^{-2\lambda}\le2\lambda
                                               &&(i\in I),
    \\ v_i^{\mathsf T}G_I^{-1}v_i&\le e^{2\lambda}-1\le3\lambda
                                               &&(i\text{ just outside } I).
 \end{aligned}                                                       \tag{5}
~~~

Indeed the square root of the determinant ratio on adding an endpoint is the perpendicular length just bounded, by complementary minors and the identity minor on an initial power basis. Translation acts unimodularly. For the first line take a subinterval of length $w+1$ having $i$ as an endpoint and then enlarge the interval, which only decreases the inverse quadratic form.

## Deletions and two projections

Write $`I_0=[0,m)`$, $`I=I_0\setminus J`$ and $`f=|J|`$. Choose $`c_0`$ so that $\lambda(1+f)\le10^{-6}$ and $2\lambda f\le10^{-6}$. This is possible since $`\lambda=C_2 s`$. Use $b=2w+1$ also in the full case $D=0$. In that case take the lattices below to be the modular kernels on the intervals and omit the zero-dimensional remainders. Otherwise take the lattices of multiples of $F$.

On any interval of length at least $b$ the coordinate restriction of the lattice to the deleted sites is onto the full integer group there. To verify this, use the [primitive projection argument (5)](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#deleting-the-prescribed-sites). In the nonfull case the quadratic form of the remaining columns is at least $1-2\lambda f$ times the original by (5), so the coordinate map has full real rank. In the full case this rank is automatic. The coordinate functionals have norms at most one in the dual. On $a$ deleted sites they span a lattice with determinant at most one, whose saturation has determinant at least $e^{-\lambda a}$. The index is therefore below two, proving primitivity and surjectivity.

In particular any integral remainder can still be realized after deletion in the nonfull case. The lattice shortened by requiring zeros at deleted sites has every rank-$`h`$ dual sublattice of determinant at least $e^{-\lambda(h+f)}$. Indeed its dual is the projection of the old dual off the coordinate functionals, by primitivity. Lift a basis and adjoin those functionals, whose covolume is at most one. The original dual determinant bound gives the claim.

Let $U$ be the original lattice in width $m$ just considered and $U'$ its shortening, omitting the deleted sites. To apply the oblique cube bound average over disjoint $b$-site intervals inside $`I_0`$. For each projection of rank $h$ an initial shortened interval span has projection trace at most $2hb/m$. At each new retained site the lattice gains a generator of endpoint coefficient one by the surjectivity above. For $D>0$ the squared length of its perpendicular part is at most $1+3\lambda/(1-2\lambda f)$ by least squares on the old columns, using the second part of (5). This holds if several deleted sites have been passed, by using the whole intervening interval before adding the new site. For $D=0$ the squared length is one. Thus the hypotheses stated above are met by taking $\delta$ small enough and we have

~~~math
             \mathrm{span}(U')\subseteq U'+[-1.47,1.47]^I.           \tag{6}
~~~

For $D=0$ this proves coverage even for binary digits. Given an integral representative of a residue, subtract a lattice point chosen by (6) to leave each coordinate within $1.47$ of $1/2$. Only zero and one are possible. This proves (4) in that case.

Continue with $D>0$. In orthonormal coordinates let $E$ project off $U$, so $E$ has the row space of $V$. Every column has squared norm at most $2\lambda$ by (5). Write

~~~math
        B=(E_I E_I^{\mathsf T})^{-1/2},\qquad E'=B E_I ,
        \qquad I_D\preceq B\preceq (1-2\lambda f)^{-1/2}I_D .
~~~

Then $E'$ is the orthogonal projection off $U'$ in orthonormal coordinates and its column norms are at most $2\sqrt\lambda$. If $R$ is any intermediate lattice $`U\subseteq R\subseteq\Lambda_m`$ with corresponding shortening $R'$, we have

~~~math
               E'R'=B E R,\qquad \det R'\ge\tfrac12\det R .                  \tag{7}
~~~

Indeed $U$ already lets us clear all the deleted coordinates and projects to zero. Restriction $T$ from the real span of $R$ to the deleted coordinates maps $R$ onto $\mathbb Z^J$. The kernel covolume is $`\det R'=\det R\,\sqrt{\det(TT^{\mathsf T})}`$ by factoring out the orthogonal quotient. Now $`TT^{\mathsf T}\succeq I_f-E_J^{\mathsf T} E_J`$ since $U\subseteq R$. Its determinant is at least $`1-\mathrm{tr}(E_J^{\mathsf T}E_J)\ge1-2\lambda f`$. The codimension stays unchanged.

## Projected cubes with small columns

We use this consequence of the central section estimate. Suppose $Y$ has orthonormal rows and column norms at most $\omega$. If the dual of a lattice $\Delta$ spanning $W$ in the target has all rank-$`a`$ determinants at least $\eta^a$, then

~~~math
             W=\Delta+(W\cap Y[-C_3\omega/\eta,C_3\omega/\eta]^I)    \tag{8}
~~~

for an absolute constant $`C_3`$, using $I$ for the column labels.

Indeed, omit zero columns and put the zonotope in [Lewis coordinates](one-metric-for-all-alphabets-and-all-images.md#the-common-metric). With columns $`y_i`$, its weights $`w_i`$ and normalizing matrix $A^{-1/2}$ satisfy

~~~math
      A=\sum_i y_i y_i^{\mathsf T}/w_i,\qquad
      w_i^2=y_i^{\mathsf T}A^{-1}y_i .
~~~

Thus $`A\succeq I/\max_i w_i`$ and $`\max_i w_i\le\omega^2`$. The dual in the transformed span is obtained by the inverse adjoint of the restriction of $A^{-1/2}$ to $W$. This map on the dual expands every length by at least $1/\omega$. Apply the central section estimate there and transform back. Dimension zero is immediate.

## Rounding within a minimizing span

Set $`a=\ln j+L/2-C_4`$ with $`C_4`$ a sufficiently large fixed constant. We can take $s$ small enough that $a>\lambda$. Take $R$ to be the greatest-rank minimizer at $`B_m(a)`$, of codimension $r$. By shift and price inclusion $R$ contains every fitting translate of $`M_w`$ and therefore contains $U$. Projection off $U$ identifies $ER$ as an ordinary minimizer within $`E\Lambda_m`$ at price $a$ since the common kernel $U$ contributes the same log determinant to all trials containing it. Hence

~~~math
  \begin{aligned}
   \det D_1&\ge e^{-a h}&&\text{for rank-}h\text{ sublattices of }(ER)^\vee,
   \\ \det D_2&\ge e^{a h}&&\text{for rank-}h\text{ sublattices of }
                                  \mathrm{proj}_{(ER)^\perp} E\Lambda_m .
  \end{aligned}                                                       \tag{9}
~~~

The first bound tests kernels, the second adjoins lifts of a basis. Saturation within the ambient lattice holds by optimality.

By (7) the first bound carries to $(E'R')^\vee$ with $e^{-a}$ replaced by $e^{-a}/2$. The second holds without weakening after applying $B$ and taking the corresponding orthogonal quotient. Indeed the induced map on quotients expands lengths since distance to a subspace cannot decrease under $`B\succeq I_D`$. Write $\pi$ for orthogonal projection off $R'$ in $\mathbb R^I$ and $\Lambda'$ for the shortened modular lattice. The second bound thus holds on $\pi\Lambda'$.

Apply (8) to $E'$ and $E'R'$. It takes sup radius at most $`4 C_3 e^a\sqrt\lambda\le j/100`$ to correct in the projection of the span of $R'$. Lift that correction and subtract a preimage in $R'$. The remaining vector lies in $\mathrm{span}(U')$, where (6) applies. Thus

~~~math
          \mathrm{span}(R')\subseteq R'+
                           [-1.47-j/100,1.47+j/100]^I.               \tag{10}
~~~

In particular for $r=0$ we have $R'=\Lambda'$ and this covers every residue by rounding about $j\mathbf1/2$, since $`1.47+j/100<1+j/2`$.

## Counting after rounding

Suppose $r>0$. Then $`B_m(a)<P`$ since ties go to the larger rank, and $R$ is primitive in $\mathbb Z^m$ by the index argument above. Consequently $R'$ is primitive in $\mathbb Z^I$. The lattice $\pi\mathbb Z^I$ has determinant $1/\det R'$ by factoring out the kernel. Its dual is an integral lattice so all dual subdeterminants are at least one. The columns $`u_i`$ of $\pi$ have norms at most $2\sqrt\lambda$ since $U'\subseteq R'$. By (8) and smallness of $s$, choose $`v_0\in\mathbb Z^I`$ with

~~~math
          \pi(v_0-j\mathbf1/2)\in\pi[-j/200,j/200]^I .
~~~

In the $r$-dimensional projection space form

~~~math
          D_0=\sum_i[-\|u_i\|u_i,\|u_i\|u_i].
~~~

Then

~~~math
     D_0\subseteq \sqrt r\,\mathbb B_2^r
                      \cap\pi[-2\sqrt\lambda,2\sqrt\lambda]^I,
           \qquad \mathrm{vol}_r D_0\ge 2^r .
~~~

The containments follow from $`\sum_i\|u_i\|^2=r`$ and orthogonal contraction. In the zonotope volume formula, each absolute maximal minor of the columns $`u_i`$ times the product of the corresponding lengths dominates the square of that minor by Hadamard. The squares sum to one by Cauchy–Binet.

Average translates of $`e^a D_0`$ over a period of $\pi\mathbb Z^I$ and subtract one lattice point in a translate achieving at least the mean. This gives at least $2^r e^{ar}\det R'$ points of $\pi\mathbb Z^I$ in $`2e^aD_0`$. Each coset of $\pi\Lambda'$ contains at most $`e^{C_5r}`$ of these points. Indeed subtract one point and scale by $e^{-a}$. The resulting points belong to a ball of radius $4\sqrt r$ in a lattice with all subdeterminants at least one by (9). The [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at scale one gives this bound.

Choose one point per occupied coset, lifting each by $v\in\mathbb Z^I$. By choosing $`C_4`$ large enough,

~~~math
                 2e^aD_0\subseteq\pi[-j/200,j/200]^I .
~~~

Thus $`v+v_0-j\mathbf1/2`$ is within $j/100$ in sup norm of the span of $R'$. Subtract an element of $R'$ by (10). The resulting integral representative of $`v+v_0`$ is within $`1.47+2j/100<1+j/2`$ of the center in each coordinate. Hence it uses digits from zero through $j$. Different selected cosets give distinct modular readings. Together with (7) and $r\ge1$,

~~~math
  S_J(j)\ge \ln\det R'+r(a+\ln2-C_5)
           \ge\ln\det R+r(a-C_5)\ge B_m(a-C_5).
~~~

This proves (4) with $`C=C_4+C_5`$.

## Extracting the unit from a single omission

Now $`S_J(j)<P`$ implies $`B_m(t)<P`$ at $t=\ln j+L/2-C$. We give details to isolate the point where the order hypothesis enters. We may assume $t\ge\ln2$. Choose the last consecutive pair $w,w+1$ of equal codimension at price $t$ through width $m$, reusing $w,D,F$ for this step. On $[m/2,m]$ the codimensions are positive, nonincreasing and at most $48 S/u$ with $u=\ln\sqrt2$, by price inclusion. Positivity follows by monotonicity of $`B_v(t)`$ in $v$, since dropping an endpoint from a lattice by intersecting with a coordinate hyperplane cannot increase the cost. Thus the pair exists and

~~~math
                m-w\le D,\qquad D\le P/t\lt n .
~~~

The first inequality counts the strict decreases after the pair. Once again the optimizer at $w$ consists of the fitting multiples of $F$ with $F(x)=0\bmod p$.

The optimizer at price $u$ in width $w$ lies inside those multiples. Its log determinant is at most $48S$ and its rank at least $w-48 S/u$. On an integral echelon basis Jensen gives a lower bound of $`H_F=\ln M(F)`$ on each log orthogonalization length, since after subtracting lower degree rows the quotient by $F$ retains a nonzero integral leading coefficient. Hence $`H_F=O(s)`$, forcing both endpoints of $F$ to be units. Denote by $`S_F(l)`$ the log number of binary readings modulo $F$ through length $l$ over the integers. The same optimizer is a trial in the binary determinant comparison for reduction modulo $F$, so $`S_F(w)\ll S`$ and by concatenation $`S_F(m)\ll S`$.

Suppose an irreducible factor vanishing at $x$ is cyclotomic. Its complex roots have order at least the order of $x$. For $w\le 3n$ or order at least $m$, the [cycle determinant bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) applied to the optimizer at $u$ would give a log determinant at least $(w-48S/u)(\ln2)/3$, impossible. In the remaining case use the same bound on the first $3n-D$ shifts of $F$. Further shifts have orthogonalization lengths at least one and the term $tD$ brings the cost above $P$. Thus a marked factor supplies a nontorsion unit of degree $d\le D$ and log measure $`H\le H_F`$.

Write $`E_F(v)`$ for the log volume of the first $v$ shifts of $F$ less $`v H_F`$. This is nonnegative, nondecreasing and concave from zero by Jensen and translation of the orthogonalization trial. By testing the cost at width $w$ and using $w-D\ge m-2D$ we have

~~~math
   Z=B_m(t)-mH_F-D\ln j
       \ge E_F(w-D)+D(L/2-C-2H_F)
       \gg E_F(m)+DL .
~~~

Take $l=\min(m,\lceil Z/s\rceil)$. If $l=m$ we have $`S_F(l)\ll ls`$ as above. Otherwise $l\ge D$, so the [recurrence volume bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives $`S_F(l)\le l H_F+O(E_F(l)+D)\ll ls`$. In either case $ls\ll Z$. Evaluating at the marked unit only reduces the number of readings. The [fourth-root degree estimate including substitutions](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives

~~~math
                d\ll l s^{4/3}/L\ll Z s^{1/3}/L .
~~~

Substituting into (4) proves (1) and (2), hence (3).

## An unconditional length through the full range of orders

For every fixed $\epsilon>0$ and sufficiently large $n$, every $x$ of order at least $n$ has full binary coverage at

~~~math
          m=\left\lceil(4/9+\epsilon)P
                     \left(\frac{\ln n}{\ln\ln n}\right)^3\right\rceil .
                                                                    \tag{11}
~~~

This holds after fixing any $`\lfloor c_1 m/P\rfloor`$ bits for some absolute $`c_1>0`$.

Indeed by the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), $`h_n\ge(9/4-o(1))(\ln\ln n/\ln n)^3`$ by eventual monotonicity of the lower bound and finiteness at bounded degree. For order at least $3n$, apply (2) directly with $s\le P/m=o(1)$, since $`m h_n>P`$. At orders $`n\le R<3n`$ the [period estimate (1)](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#the-threshold-and-the-exponent) requires at most

~~~math
             O(1+(\ln n)^{e^\gamma\ln2-1/2})=o(m/P)
~~~

complete periods, where $\gamma$ is Euler's constant. Each fixed position can spoil at most one period, leaving enough identical copies of the period if $`c_1`$ is sufficiently small.

By the same argument, (3) holds for every order at least $2e^\gamma P$, with a possibly smaller absolute $`c_0`$, since boundedly many periods suffice between that endpoint and $3n$. The unconditional length in (11) still grows faster than $n$. The question of a uniform positive exponential rate at length $n$ remains open.
