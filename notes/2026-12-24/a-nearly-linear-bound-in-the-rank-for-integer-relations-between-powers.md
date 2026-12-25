# A nearly linear bound in the rank for integer relations between powers

## An estimate independent of the ambient width

Write

~~~math
       F(t)=(\ln(2t))^{2/3}(\ln\ln(4t))^{1/3}\qquad(t\ge1).
~~~

Use either a nontorsion algebraic unit $x$ and **arbitrary distinct integer positions**, or an odd prime $p$, $`n=\lceil\log_2p\rceil`$, a multiplier $x$ of order at least $n$ and arbitrary distinct positions in $[0,n)$. In the second case all sums of powers are taken modulo $p$.

**Theorem.** For an absolute constant $K$, every lattice $M$ of integer relations on these powers, of rank $b\ge1$, has Euclidean covolume in its span satisfying

~~~math
                \boxed{\displaystyle
                     \ln\det M\ge b\exp(-K F(b)).}                    \tag{1}
~~~

For every set $J$ of $t$ positions as above, take independent fair bits $`B_i`$ and $`Y_J=\sum_{i\in J} B_i x^i`$. With an absolute constant $K'$,

~~~math
    \boxed{\displaystyle
       \ln|\mathop{\rm supp}Y_J|\ge-\ln\max_y\Pr(Y_J=y)
                           \ge t\exp(-K' F(t)).}                     \tag{2}
~~~

Thus every such set has at least $\exp(t^{1-o(1)})$ ordinary subset sums as $t\to\infty$. This strengthens the [square root estimate in the rank](../2026-12-18/the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md). The error depends just on the chosen positions through their **number**. When $t=n$, the [bound using the degree](arbitrary-rows-at-every-large-integer-stride.md#removing-every-exceptional-stride) gives a better rate. Neither bound gives a constant positive rate on the full word.

The same proof treats many complete residue classes and arbitrary deletions in them. The [stride conclusion](#binary-sums-in-arbitrary-classes) has a rate depending on the number of classes and a lower bound on the stride, independently of the number of periods.

## Two settings for the dimension estimate

Use a real parameter $L\to\infty$ and a fixed $C\ge10$. Take a set $A$ of $1\le t\le L^C$ labels, a nontorsion unit $\alpha$, a row space $U$ on $A$ and its bilinear annihilator $W$. Write $d=\dim W$, $h=h(W)=h(U)$, using complementary minors. We use two settings.

* **Integer labels.** Take $A\subset\mathbb Z$ and $U\subseteq\mathbb Q^A$ a space of relations at $\alpha$. Use log covolume of the saturated integer lattice for height. In this setting take $L=t$.
* **Residue labels.** Take $A\subseteq\mathbb Z/q$ for an integer $q$ with $L\le\ln q$ and $`b_q/q\ge L^{-C}`$, where $`b_q=\ln M(\alpha^q)`$. Use an admissible row space over $\mathbb Q(T)$ with the [height and specialization conventions](the-height-of-relations-on-labels-generated-by-few-shifts.md#a-lower-bound-per-independent-relation) at $T=\alpha^q$.

In either setting we prove

~~~math
               \boxed{\displaystyle
                       d+h\ge t\exp(-O_C(F(L))).}                      \tag{3}
~~~

It suffices to consider $`d+h<t`$, so $U\ne0$. Here is the common framework for the proof.

In the integer case apply [the hypersurface theorem (2)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations) with the $t$ individual positions as shifts and the standard basis as words. Replace the labels by their images in the free abelian group $G$ given there, keeping their indexing. They remain distinct and a homomorphism $\ell:G\to\mathbb Z$ takes them back to the original positions. In the field of fractions of $\mathbb Q[G]/(P)$ put $`z_i=X^i`$ for every $i\in G$. These are nonzero and $`z_i z_j=z_{i+j}`$. At the point prescribed there, all $`z_i`$ evaluate to $\alpha^{\ell(i)}$. In this setting take the column space $W$ over that fraction field by scalar extension.

In the residue case put $G=\mathbb Z/q$ and use $`z_i=\alpha^i`$ for the representative in $[0,q)$. A product with indices reduced modulo $q$ needs a factor that is a power of $\beta=\alpha^q$. We write such factors formally as powers of $T$ in coefficient matrices. Take the column space by specializing $W$ at $\beta$ and extending scalars to $\mathbb Q(\alpha)$.

In both fields the resulting column space contains $`(z_i)_{i\in A}`$. On projecting to any subset, dimension and height over the original base field do not increase. The sum of the heights of a coordinate projection and its kernel is at most the original height. In the residue case these operations commute with specialization since all the heights are at most $`h<b_q`$. These are the [projection and kernel inequalities (8)](sampling-additive-relations-between-labels.md#how-many-centers-remain-free), also valid for constant rational spaces by the same minor argument.

On **any** distinct labels $D\subseteq G$, every row space $V$ of identities on their $`z_i`$ has

~~~math
                            h(V)\ge L^{-C}\dim V .                     \tag{4}
~~~

In the integer case the identities must hold in the fraction field. Use [the common polynomial on all sumsets (4)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations), since $m(P)\gg(t^2\ln(2t))^{-3}\ge t^{-7}$ up to an absolute factor. In the residue case the identities must hold at specialization on all polynomial rows. Use [the admissible height estimate (9)](counting-labels-by-heights-of-generic-sections.md#specialization-and-the-lower-height-bound) with $`b_1\ge b_q/q`$.

On subsets of the original labels generated by few shifts we will use a much larger lower bound in place of (4). We give its precise size [after the grouping step](#reducing-the-number-of-free-coordinates).

## Counting sums for a partition into groups

Use the integer $w\ge2$ least with $w^3\ln w\ge\ln L$, and put

~~~math
              B=w^2\ln w\asymp F(L).
~~~

Let $I\subseteq A$ be nonempty. Partition it into nonempty groups $`I_c`$ with centers $`c\in I_c`$. Suppose all differences $i-c$ in a group belong to $`\Sigma_{\lceil L^C\rceil}(\mathcal S)`$ for one common set of at most $L^{1/2}$ shifts in $G$. Here $`\Sigma_m`$ consists of sums of at most $m$ signed members of the set, repetitions and the empty sum allowed. Initially use singletons on $A$ and no shifts.

Project $W$ onto $I$. Take a basis $`(u_{bi})`$ of its annihilator given by signed primitive minors and zeros using a pivot minor, over the original base field. Use their values $`u^*_{bi}`$ in the working field, by specialization in the residue case. Form the matrix and its nullity

~~~math
               M_{bc}=\sum_{i\in I_c}u^*_{bi} z_i/z_c,\qquad
                            a=\dim\ker M .
~~~

The kernel contains $`(z_c)_c`$. Expanding each coordinate by the corresponding column $`(z_i/z_c)_{i\in I_c}`$ injects the kernel into the projected space. Thus $1\le a\le d$.

We claim that there are finite nonempty sets $V,V'$ in $G$ such that

~~~math
 \begin{gathered}
     |wI+V|\le L^{10C} a^w |V|,\qquad |V'-V|\le2|V'|,\qquad
                    \ln |V'|\ll_C|\mathcal S|\ln L .                 \tag{5}
 \end{gathered}
~~~

Here $wI$ is the set of sums of exactly $w$ labels. This is the [shifted sum estimate (2)](grouping-arbitrary-labels-by-conditioning-on-a-sum.md#a-fixed-number-of-labels-together-with-the-old-shifts) with growing $w$ and with no upper bound for $`|G|`$. We check both changes.

Put $N=\lceil L^{4C}\rceil$. Take $`V=\Sigma_m(\mathcal S)`$ and $`V'=\Sigma_{m'}(\mathcal S)`$ with $1\le m\le L^{6C}$ and $1\le m'\le L^{8C}$ so that

~~~math
                    |\Sigma_{m+N}|\le2|V|,\qquad
                    |\Sigma_{m'+m}|\le2|V'|.
~~~

Indeed try $\lceil L\rceil$ consecutive positive multiples of $N$, then of $m$. Doubling at every step would contradict $`|\Sigma_l|\le(2l+1)^{|\mathcal S|}`$ since $`|\mathcal S|\le L^{1/2}`$.

Use $a$ free coordinates of the kernel and solve for the others by Cramer's rule, with common nonzero determinant $`D_0`$ of order $e\le t$, using one at order zero. Every $`D_0 z_i`$ is a linear combination of the $a$ free $`z_c`$ with coefficients made by summing products of $e$ entries $`u^*_{bi}`$ times monomials of group indices in $`\Sigma_{(t+1)\lceil L^C\rceil}`$. Indeed each matrix entry contributes one group offset and expansion from a center contributes at most one more. In the residue case include the powers of $T$ for every wrap.

For each label $s\in wI+V$ choose one representation. Multiplication expresses $`D_0^w z_s`$ using products of $w$ free coordinates times a monomial with index in $`\Sigma_{m+N}`$, since $w(t+1)\lceil L^C\rceil\le N$. Any wraps, including the one for the representation of $s$, again contribute powers of $T$. The coefficient matrix on columns indexed by $s$ thus has rank $`R\le 2|V|a^w`$. Its formal kernel satisfies (4), by these identities and $`D_0\ne0`$. In the integer case all computations up to here were in the fraction field. There is no need for $`D_0`$ to stay nonzero at $\alpha$.

Let $\rho$ be the Euclidean norm of the primitive minor tuple used for the rows, evaluated on the circle in the residue case. The coefficient one-norm of each column is at most

~~~math
                     \big((2t)^{4(t+1)}\rho^e\big)^w .
~~~

This follows from expanding at most $t!$ permutations with at most $t$ choices in each entry and at most $t$ free coordinates. For $`s_0=|wI+V|`$ one has $`\ln s_0\le w\ln t+\ln|V|\ll_C L`$. On $R$ independent rows use Hadamard on each of at most $`s_0^R`$ maximal minors. Removing a common integral factor cannot increase the height. The kernel height is thus at most

~~~math
             R\left(\tfrac12\ln s_0+4w(t+1)\ln(2t)+we h\right)
                                    \le R L^{5C}
~~~

for large $L$. By (4) it is at least $`(s_0-R)L^{-C}`$, proving (5).

## Grouping with a growing number of draws

We construct new groups using (5). In the [conditioning argument](grouping-arbitrary-labels-by-conditioning-on-a-sum.md#how-much-information-remains-after-conditioning-on-the-total), we now let the number of draws and the number of regroupings tend to infinity. We retain at least $1/w$ of the labels per round. We keep the old shifts available when applying the Fourier argument, so their number does not enter the bound for the new shifts.

Use natural logarithms for entropy $\mathsf H$, mutual information $\mathsf I$ and relative entropy $\mathsf D$. Write $`S_l`$ for a sum of $l$ independent uniform labels in $I$ and $`U_r`$ for a sum of $r$ independent uniform elements of $V'$, all independent. Write $`S_0=0`$. Put

~~~math
        h_{l,r}=\mathsf H(S_l+U_r)-\mathsf H(S_{l-1}+U_r)
                             \qquad(l,r\ge1).
~~~

This is the information about one designated label in the sum. It lies between zero and $\ln t$ and is nonincreasing in either index by data processing. Starting at $(1,1)$ iterate $(l,r)\mapsto(wl+w,wr)$. Telescoping gives a pair with

~~~math
       w(h_{l,r}-h_{wl+w,wr})\le B/16,\qquad
                                 \ln(l+r)\ll_C B .                   \tag{6}
~~~

Indeed more than $16w\ln t/B$ steps suffice, each increasing $l+r$ by a factor at most $2w$, and $\ln t\le C w^3\ln w$.

Draw $`X=(X_1,\ldots,X_w)`$ uniformly from $I^w$. Independently draw $`N_i`$ with law $\nu$ of $`S_l+U_r`$ and $`U_0'`$ uniform on $V$, using fresh randomness for each. Put

~~~math
       Y=\sum_i X_i,\quad R=(X_i+N_i)_i,\quad N_*=\sum_i N_i,\quad
                           T_0=Y+U_0'.
~~~

We have

~~~math
                    \mathsf I(X;R\mid T_0)\le B/8                     \tag{7}
~~~

eventually. Indeed $`R,T_0`$ are conditionally independent given $X$, and $`\mathsf I(X;R)=wh_{l+1,r}`$. Also

~~~math
  \begin{aligned}
   \mathsf I(T_0;R)&\ge\mathsf I(T_0;Y+N_*)
         \\ &=\mathsf I(Y;Y+N_*)-\mathsf I(Y;Y+N_*\mid T_0).
  \end{aligned}
~~~

The first term on the right is $`\sum_{i=1}^w h_{wl+i,wr}\ge wh_{wl+w,wr}`$. For the subtracted term, subtract $`T_0`$ in the first conditional entropy and drop the conditioning. This gives the upper bound

~~~math
       \mathsf H(N_*-U_0')-\mathsf H(N_*)
             =\mathsf I(U_0';N_*-U_0')
             \le\ln|V'-V|-\ln|V'|\le\ln2 .
~~~

For the inequality, keep one uniform $V'$ draw in $`N_*`$ and use data processing for the other independent summands. This proves (7) using (6).

For $x\in I^w$ let $`P_x`$ be the law of $R$ given $X=x$ and $`Q_s`$ the law of $R$ given $`T_0=s`$. For any $D\subseteq I$ with $`|D|\ge(1-1/w)|I|`$ restrict the experiment to $X\in D^w$, leaving these reference laws fixed. This event has probability at least $1/4$. Since the original expectation of $`\mathsf D(P_X\Vert Q_{T_0})`$ is the left side of (7), the restricted expectation is at most $B/2$.

In the restricted experiment draw $X'$ as a conditionally independent copy of $X$ given $`T_0`$. Define

~~~math
              f(g)=\sum_{z\in G}\sqrt{\nu(z)\nu(z-g)} .
~~~

Then

~~~math
 \begin{aligned}
  \mathbb E\prod_{i=1}^w f(X_i-X_i')
    &=\mathbb E\|\mathbb E[\sqrt{P_X}\mid T_0]\|_2^2
    \\ &\ge\left(\mathbb E\langle\sqrt{P_X},\sqrt{Q_{T_0}}\rangle\right)^2
                  \ge\exp(-\mathbb E\,\mathsf D(P_X\Vert Q_{T_0}))
                  \ge e^{-B/2}.
 \end{aligned}
~~~

Here we used the product form of $`P_x`$, Cauchy–Schwarz and Jensen first under $`P_x`$ and then over $`X,T_0`$. Since $0\le f\le1$, all $w$ factors are at least $\tau=e^{-B}$ with probability at least $e^{-B/2}/2$ for large $L$.

Let $b$ be the maximum over $x\in D$ of the number of $y\in D$ with $f(x-y)\ge\tau$. Given $`T_0=s`$, each tuple is independently uniform on the same $`n_s`$ possibilities with $`s-\sum_i x_i\in V`$. At most $b^w$ of them qualify as partners of any first tuple. The probability of this total is $`n_s/(|D|^w|V|)`$, hence

~~~math
         \tfrac12 e^{-B/2}
           \le \frac{b^w|wI+V|}{|D|^w|V|}
           \le L^{10C}\left(\frac{ab}{|D|}\right)^w .
~~~

Thus for a constant $`C_1`$ depending only on $C$ we have

~~~math
                       b\ge g:=\frac{|I|}{a}\exp(-C_1 B),             \tag{8}
~~~

using $\ln L/w\le B$. Starting at $D=I$, remove a center and all its qualifying neighbors, including the center since $f(0)=1$, and repeat while the size requirement for $D$ holds. This covers a subset $I'$ of size at least $`|I|/w`$ in disjoint groups of size at least $g$, all using the same function $f$.

## Keeping the number of generators small

We prove a relative form of the Fourier bound. Put $`H=\Sigma_{2rm'}(\mathcal S)`$, so $H$ contains all differences of two elements of $rV'$. Choose a maximal subset $\Delta$ of the finite set $`\{g:f(g)\ge\tau\}`$ for which no sum with coefficients in $`\{-1,0,1\}`$, not all zero, belongs to $H$. Every qualifying difference lies in

~~~math
                     \Sigma_{|\Delta|}(\Delta)+H
~~~

by maximality and symmetry. We claim

~~~math
                        |\Delta|\le4e^{2B}l\ln t .                     \tag{9}
~~~

Integrate over the characters of $G$ with Haar probability. Partition the support of $\nu$ into at most $t^l$ subsets each contained in a translate of $rV'$. This is possible since $`S_l`$ takes at most $t^l$ values. Write $`\sqrt\nu=\sum_j g_j`$ for its restrictions to these disjoint subsets. Define two probability densities using unnormalized Fourier sums,

~~~math
                   D=|\widehat{\sqrt\nu}|^2,\qquad
                   D_0=\sum_j|\widehat{g_j}|^2 .
~~~

By orthogonality $D$ has real Fourier coefficients $f$, and the Fourier coefficients of $`D_0`$ vanish off $H$. Cauchy–Schwarz gives $`D\le t^l D_0`$. The product

~~~math
            P_\Delta(\chi)=\prod_{g\in\Delta}
                        (1+(\tau/2)\mathop{\rm Re}\chi(g))
~~~

has integral one against $`D_0`$, by the defining property of $\Delta$. Thus

~~~math
     |\Delta|\tau^2/4 \le \int D\ln P_\Delta
                      \le \int D\ln(D/D_0)\le l\ln t .
~~~

The lower bound uses $\ln(1+x)\ge x-x^2$ for $`|x|\le1/2`$. The middle inequality is nonnegativity of relative entropy against $`P_\Delta D_0`$. This proves (9).

For the next shift set take $\Delta$ and the doubles $2^j s$ of each old shift $s$ for $`0\le j\le\lfloor\log_2(2rm')\rfloor`$. Binary expansion of the signed coefficient of each old shift expresses every element of $H$ using at most one copy of each such power for that shift. Even when some generators coincide, the total word length is at most the number of generators before removing repetitions. Thus the number and word length are both at most

~~~math
               \exp(O_C(B))+O_C(\ln L)\,|\mathcal S| ,
~~~

by (6), (9) and $m'\le L^{8C}$. Perform $w$ rounds, starting with no shifts and each time using the new groups on $I'$. Since $w\ln\ln L=o(B)$, the bound stays at most $`\exp(C_2 B)`$ for some constant $`C_2`$ depending only on $C$. This verifies inductively the required bounds $L^{1/2}$ on the number of shifts and $L^C$ on word length, as $B=o(\ln L)$. Throughout we have at least $t/w^w=t\exp(-o(B))$ labels.

## Reducing the number of free coordinates

In any new group of a round, every space $V$ of relations on the group of height at most $h$ satisfies

~~~math
                       h(V)\ge e^{-C_3 B}\dim V                       \tag{10}
~~~

for some $`C_3`$ depending only on $C$. Here in the integer case we require the relations to hold at the original unit. Indeed applying $\ell$ to the group differences gives words of length at most $`\exp(C_2 B)`$ in at most $`\exp(C_2 B)`$ integer shifts. Apply [the height bound (3) on the number of shifts](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations) with the original $t$ as size bound. A singleton has no relations. In the residue case use [the bound per independent relation (1)](the-height-of-relations-on-labels-generated-by-few-shifts.md#a-lower-bound-per-independent-relation) after translating by the center. Use $`\delta=(C_2+1)B/\ln L`$, so $L^\delta/\ln L\to\infty$ and $\delta\to0$.

Write $a'$ for the kernel dimension on the new groups. Choose $a'$ free group coordinates in that kernel. On the union of the free groups the projected column space in the working field contains each separate column of powers on one free group extended by zeros on all other free groups. Indeed prescribe a unit vector on the free coordinates, solve the kernel equations and expand using the group columns, then multiply by the power at the chosen center.

Take the annihilator of this last projection over the original base field. Project it onto one free group at a time and continue with the kernel. Write $`V_c`$ for the projected row spaces. The separate columns just constructed show that each $`V_c`$ gives relations on the powers in its group. In the integer case these identities specialize at $\alpha$ because they are identities of Laurent polynomials on the chosen hypersurface. In the residue case use commutation with specialization under the projection and kernel inequalities above. The dimension and height inequalities for successive projections give

~~~math
              \sum_c (|I_c|- \dim V_c)\le d,\qquad
                                      \sum_c h(V_c)\le h .
~~~

Thus (8) and (10) give

~~~math
                a'g\le d+e^{C_3B}h,\qquad
                 a'\le a\,\frac{d+h}{t}\exp(C_4 B)                    \tag{11}
~~~

for an appropriate $`C_4`$, using $`|I|\ge t/w^w`$. This also covers free groups with zero row space.

If $`d+h<t\exp(-(C_4+C+1)B)`$, then after $w$ rounds the kernel dimension is at most

~~~math
              t\exp(-(C+1)wB)\le L^C\exp(-(C+1)w^3\ln w)<1 .
~~~

The column of center powers is always a nonzero kernel vector. This contradiction proves (3).

## Passing to an integer lattice of any rank

First work at a nontorsion unit. Inside the given lattice choose a nonzero sublattice of minimum log covolume per rank $u$. Such a minimum exists by integrality of squared covolumes at the finitely many ranks. Write $`b_0`$ for its rank and restrict to the $t$ positions it uses. It suffices to consider $u\to0$ since every fixed positive lower bound implies (1) after increasing $K$. More explicitly, the following argument applies once $u$ is below a sufficiently small absolute constant.

The rational row space $U$ of the sublattice has height $`h\le b_0u`$ by saturation. Write $`d=t-b_0`$. The [active coordinate projection inequality (5)](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#the-unit-and-the-used-positions) gives

~~~math
             d\ln(1/(1-e^{-2u}))\le 2b_0 u .
~~~

Indeed the projection off the kernel of a used coordinate in the sublattice has rank one and length at most $e^u$ by minimality. Its coordinate is a nonzero integer, so the projection of the corresponding axis onto the row span has norm at least $e^{-u}$. The complementary projection of $\mathbb Z^t$ has covolume $e^{-h}$, by extending a basis of the saturated lattice to an integer basis. Applying Hadamard to $d$ independent projections of coordinate axes proves the bound. Also $d\ge1$ since the column of powers is nonzero.

For small $u$ this gives $`d\le 2b_0u`$, whence $`t\le2b_0`$ and $d+h\le3tu$. The parameter $t$ can be taken arbitrarily large by taking $u$ small. Apply (3) with $L=t,C=10$. We obtain $u\ge\exp(-O(F(t)))$. The original log covolume per rank is at least $u$, and $`t\le2b_0\le2b`$. This proves (1).

For the prime case use [one lattice for all subsets at the prime](a-square-root-bound-on-arbitrary-rows-at-a-large-stride.md#one-lattice-for-all-subsets-at-the-prime). We spell out the rank issue. Choose a nonzero sublattice of the given lattice of minimum slope $u$ as above. If $`u<1/8`$ then **this very sublattice**, padded with zeros, lies in the greatest-rank minimizer of log covolume plus $1/8$ times codimension on the first $n$ positions. Indeed any nonzero orthogonal quotient of the chosen sublattice has log covolume per rank at most $u$ by minimality on kernels. Projecting it further off the minimizing span could only decrease volume. But every positive-rank sublattice of the projected full modular kernel has log covolume per rank greater than $1/8$ by lifting and using the rank tie rule. This gives containment in the span, hence containment by primitivity in the modular kernel. All rows in the greatest-rank minimizer are relations at one nontorsion unit by the cited result. Apply the integer case at rank $`b_0\le b`$. This gives (1) without requiring $x$ to minimize any cost among multipliers.

Finally (1) gives a bound $\exp(-K F(t))$ for log covolume per rank on every nonzero relation lattice on $J$. At any lower positive price $v$ the minimum of log covolume plus $v$ times codimension is exactly $vt$, by using the zero lattice. Apply the [absolute Fourier lower bound (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) with $v$ a small absolute multiple of this bound. By inversion the largest atom is at most the mean absolute characteristic function, at most $\exp(-vt/2)$. This proves (2).

## Binary sums in arbitrary classes

There is an absolute $`K_C`$ for each fixed $C\ge10$ with the following property. For the unit and integer stride of the residue setting, on **any finite list of distinct integer positions** in $m\le L^C$ residue classes modulo $q$, every nonzero relation lattice satisfies

~~~math
                  \frac{\ln\det M}{\mathop{\rm rank}M}
                             \ge \exp(-K_C F(L)).                     \tag{12}
~~~

To see this take $`u=\exp(-K_C F(L))`$. We have $`mu<b_q`$ since $m\le L^C$, $q\ge e^L$ and $`b_q/q\ge L^{-C}`$. A strict violation gives, by [the polynomial module and projection argument (2)](a-square-root-bound-without-a-cutoff-on-the-number-of-classes.md#the-lattice-estimate-at-a-unit), a nonzero admissible space $U$ on some $t\le m$ labels with

~~~math
                 d\ln(1/(2u))\le 2h\le 2u(t-d) .
~~~

Only $`mu<b_q`$ is needed for this step. Then $d+h\le3tu$, contradicting (3) when $`K_C`$ is large enough. This proves (12).

In particular fix $\eta>0$ and $A>0$. At every minimizing multiplier for the [price one eighth lattice cost](a-square-root-bound-without-a-cutoff-on-the-number-of-classes.md#the-binary-estimate) at an $n$-bit prime, take any integer stride

~~~math
           \exp((\ln n)^\eta)\le q\le n,\qquad
                           1\le m\le\min(q,(\ln n)^A).
~~~

For any $m$ classes and any nonempty $J$ in them among the first $n$ positions,

~~~math
       \boxed{\displaystyle
         \frac{-\ln\max_y\Pr(Y_J=y)}{|J|}
                  \ge\exp(-O_{A,\eta}(F(\ln n)))
                  =(\ln n)^{-o(1)}.}                                 \tag{13}
~~~

Indeed we can assume $\eta\le1$. The [transfer and block decomposition](a-square-root-bound-without-a-cutoff-on-the-number-of-classes.md#transfer-and-arbitrary-multipliers) gives either log covolume per rank at least $1/8$ or the unit bound $`b_q/q\gg(\ln n)^{-3}`$. Use (12) with $L=(\ln n)^\eta$ and $C>\max(10,4/\eta,A/\eta)$ and pass to Fourier averages just as in (2).

At every eligible multiplier the same estimate holds for an integer $1\le a\le n$ independent of the selected positions and stride, when in each list $i=r+aj$, $`0\le r<a`$, the selected $j$ use at most $m$ classes modulo $q$. In particular (13) holds for ordinary individual positions as soon as $q/\gcd(q,a)\ge\exp((\ln n)^\eta)$. There are at most $`n^{o_\eta(1)}`$ exceptions among integers $q\le n$ for $`0<\eta<1`$ by the divisor bound there.

This gives the stated rate on every choice of a fixed power of $\ln n$ classes. It still allows a vanishing rate and does not treat $m=q$ in this range of strides.
