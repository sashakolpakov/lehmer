# One seven-term relation at a slow multiplier

There is an absolute $\delta>0$ with the following properties. Let $x_1,x_2$ be nontorsion algebraic units with $\omega=x_2/x_1$ a root of unity and $\ln M(x_i)<\delta$. Normalize a signed word by shifting its least exponent to zero and making its constant coefficient one.

1. If $W_i(x_i)=0$ for signed words with seven distinct terms, then $W_2(\omega T)=W_1(T)$. Writing $g$ for the gcd of the exponents of either word, we have $\omega^{2g}=1$. In particular there is at most one normalized seven-term word at one multiplier.
2. If $x_1$ has a seven-term signed word, no nonzero integer word of coefficient cost at most six vanishes at $x_2$. The cost is the sum of the absolute values of the coefficients and includes repeated summands.

These statements give an exact formula for the intersection of the restricted threefold and fourfold sums of powers at a slow prime-field multiplier. In particular, if this intersection is nonempty and the ordinary threefold sum has any collision, then the original binary sums grow exponentially.

## Two algebraic functions

Argue by contradiction along a sequence with both logarithmic Mahler measures tending to zero. Write $x_i=\xi_i x$ for roots of unity $\xi_i$, and put $h=h(x)$ for the common absolute logarithmic Weil height. The seven-term structure theorem gives
```math
 W_i(T)=A_i(T)+\sigma_iT^{s_i}+T^{2s_i}A_i(1/T),
 \qquad A_i=1+c_iT^{a_i}+e_i T^{D_i},\qquad 0\lt a_i\lt D_i\lt s_i.
```
The coefficients $c_i,e_i,\sigma_i$ are signs. We have $D_i=o(\deg x_i)$ and therefore $D_i h\to0$. The equation at $x_i$ is quadratic in the high coordinate $Y_i=x_i^{s_i}$, with coefficients depending only on the two low coordinates $x_i^{a_i},x_i^{D_i}$. Its leading and constant coefficients are nonzero at the marked point since $D_i<\deg x_i$ eventually. [Exact seven-term structure and the end widths](a-small-factor-of-a-seven-term-signed-word-forces-exact-reciprocity.md)

For the mixed case put the seven-term word first. A cost-six word at the second point has a high coordinate $Y_2=x_2^{s_2}$ given by a rational function of its low coordinates. The possibilities are the quotient of a signed trinomial and its reversal, up to sign, or
```math
                   -\epsilon(1+2e T^{D_2})/(2e+T^{D_2})
```
at $T=x_2$, with $e,\epsilon$ signs. These descriptions exclude zeros of their denominators at the marked point, and $D_2 h\to0$ in both cases. Smaller nonzero costs are already excluded. For each type $s_i h$ is bounded away from zero: its defining word has span at most $2s_i$ and is a sum of at most seven signed monomials counted with multiplicity. The sparse-phase lemma gives $2s_i h>10^{-10}$. [Cost-six classification and height controls](the-strides-and-triple-sums-of-a-slow-multiplier.md#accounting-for-repeated-summands) · [Sparse-phase bound](sparse-relations-with-eighteen-root-of-unity-terms.md)

In the torus with these low coordinates and two independent high coordinates, impose the two equations for $Y_1,Y_2$, on the open set where their leading and constant coefficients and rational denominators are nonzero. The fibers over the low coordinates are finite. Each irreducible component of the closure therefore has codimension at least two. There are finitely many systems, since the exponents $a_i,D_i,s_i$ occur in the point, while the equations use just its coordinates and the signs. The rank-one intersection theorem gives a bounded nonzero integral multiplicative relation on the coordinates of the point of one such component. The bound depends on the component. [Amoroso, Leroux and Sombra, Theorem 3.1 and Remark 3.2](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

If the relation involves only low coordinates, divide its vector by its gcd. The resulting primitive character has one of finitely many possible root-of-unity values. Change the low coordinates by a unimodular monomial map, fix this character, delete its coordinate, and restrict the two equations to the same nonvanishing open set in the new torus. The two high coordinates remain independent ambient coordinates, and the fibers are still finite. Each step lowers the low dimension, with finitely many choices at every node. The low exponents after these changes are bounded linear combinations of the original low exponents. In dimension zero a low-only relation is impossible. Hence some relation involves a high coordinate, and after a subsequence it gives fixed coprime positive integers $p,q$ such that
```math
       \ell=p s_1-q s_2,\qquad |\ell|=O(D_1+D_2).
                                                        \tag{1}
```
Indeed, a multiplicative relation between root-of-unity multiples of powers of the nontorsion $x$ is an integer relation between their exponents. Both high coefficients must be nonzero and have opposite signs because $(D_1+D_2)h\to0$ and $s_i h$ is bounded below. Dividing both high coefficients by their gcd preserves the asserted bound. [Finite descent for a pair of graphs](when-two-six-term-collisions-force-exponential-growth.md#a-bounded-integer-relation-between-the-two-shifts)

## Lifting the relation between powers

Work over $K=\mathbb C(T)$. Put $A_i^+=A_i(\xi_iT)$ and $A_i^-=A_i((\xi_iT)^{-1})$. For a seven-term input the polynomial over $K$ is
```math
          F_i(Y)=A_i^-Y^2+\sigma_iY+A_i^+.                         \tag{2}
```
It is geometrically irreducible. Before the substitution $T\mapsto\xi_iT$, its discriminant $1-4A_i(T)A_i(1/T)$ is a rational Laurent polynomial with highest coefficient $\pm4$ and value $-3$ or $-35$ at $1$. A rational Laurent polynomial which is a square in $\mathbb C(T)$ has even orders at zero and all its other zeros. Factoring its numerator over $\mathbb Q$ consequently makes it a rational Laurent square times its highest coefficient. The two displayed values at $1$, divided by either possible highest coefficient, are nonsquares in $\mathbb Q$. Substituting $\xi_iT$ is an automorphism over $\mathbb C$ and preserves irreducibility.

Put $c=\xi_1^{ps_1}/\xi_2^{qs_2}$. At $T=x$ the marked high coordinates satisfy $Y_1^p=cT^\ell Y_2^q$. We need this equality on some pair of algebraic functions over $K$. For two quadratic inputs first form
```math
 L(T,Z)=\mathop{\mathrm{Res}}_Y(F_1(Y),Y^p-cT^\ell Z^q),
 \qquad J(T)=\mathop{\mathrm{Res}}_Z(F_2(Z),L(T,Z)).
```
In the mixed case use the linear equation of the rational graph for $F_2$, clearing its denominator. The marked values imply $J(x)=0$. Since $p,q$ are fixed, the determinant expansions have bounded size. Before collecting coefficients they involve a bounded number of monomials with root-of-unity coefficients, expanding each integer multiplicity into individual terms. Their Laurent span is $O_{p,q}(D_1+D_2+|\ell|)$, whose product with $h$ tends to zero. A nonzero Laurent polynomial made of at most a fixed number of such terms and vanishing at $x$ must have span times $h$ bounded below by a positive constant depending only on the number of terms. This is the fixed-arity version of the sparse-phase lemma: in its mean-square proof use angular error below $1/(2k^2)$ for at most $k$ terms, which holds at sufficiently small height by the same discriminant and degree estimates. Thus $J$ vanishes identically. When $x_1=x_2=x$, unphased integer coefficients and span $o(\deg x)$ suffice directly. [Fixed-arity sparse-phase argument](when-two-six-term-collisions-force-exponential-growth.md#from-an-equality-at-one-root-to-a-rational-identity)

The first resultant $L$ is a nonzero polynomial in $Z$ over $K$: it is a nonzero scalar times the product over the two roots $U$ of (2) of $U^p-cT^\ell Z^q$. All leading coefficients are nonzero in $K$. The vanishing second resultant therefore gives roots $U_i$ of the respective equations in a common algebraic closure with
```math
                          U_1^p=cT^\ell U_2^q .                      \tag{3}
```
This only asserts existence of compatible branches, which suffices.

For either quadratic root $U$ let $U'$ denote its conjugate over $K$. No positive power of $U$ lies in $K$. Otherwise $U/U'$ is a root of unity and hence constant, whereas
```math
       2+U/U'+U'/U=\frac{(U+U')^2}{UU'}=\frac1{A_i^+A_i^-}
```
is nonconstant. This immediately rules out the mixed case of (3), since its $U_2$ belongs to $K$.

## Uniqueness for two quadratics

For two quadratic inputs, (3) and the nonrationality of positive powers imply $K(U_1)=K(U_2)$: both quadratic fields are generated by the common element $U_1^p$. For $v_i=U_i/U_i'$ we obtain $v_1^p=v_2^q$. By Bézout there is an element $Z$ of norm one in the common field such that $v_1=Z^q$ and $v_2=Z^p$. Indeed if $bq+ep=1$ take $Z=v_1^b v_2^e$. Hence $t=Z+Z^{-1}$ belongs to $K$ and is nonconstant by the preceding trace identity. Write $C_j$ for the polynomial determined by $C_j(Z+Z^{-1})=Z^j+Z^{-j}$. Then
```math
       A_1^+ A_1^-=\frac1{C_q(t)+2},\qquad
       A_2^+ A_2^-=\frac1{C_p(t)+2}.                                \tag{4}
```
Both Laurent products have precisely the poles $0,\infty$, as their two extreme coefficients are nonzero. Therefore the preimages under $t$ of the finite root sets of $C_p+2$ and $C_q+2$ agree. A pole of $t$ contributes a zero on the right of (4), so there are no additional points to account for. The nonconstant rational map $t$ of the projective line is surjective, and the root sets themselves agree. For a primitive $`2q`$th root $z$, the point $z+z^{-1}$ is a root of $C_q+2$, hence also of $C_p+2$. It follows that $z^p=-1$, so $q\mid p$. Interchanging the two gives $p\mid q$, and coprimality gives $p=q=1$.

Now $U_1=cT^\ell U_2$. Substitute into $F_1$ and compare the two quadratic equations at $U_2$. By irreducibility they are proportional, and their nonzero middle coefficients give
```math
                      A_1^+=(\sigma_1/\sigma_2)cT^\ell A_2^+ .
```
Both polynomials have value one at zero. Thus $\ell=0$, $s_1=s_2=s$, $c=\sigma_2/\sigma_1$, and $A_1(T)=A_2(\omega T)$. Comparing the trinomial exponents gives common $a,D$ and $\omega^{2a}=\omega^{2D}=1$. Since $c=\omega^{-s}=\pm1$, also $\omega^{2s}=1$. These identities give $W_1(T)=W_2(\omega T)$ including its reflected terms, and $\omega^{2g}=1$ for $g=\gcd(a,D,s)$. This contradicts any failing sequence and proves both assertions for one absolute threshold.

## A finite binary test and an exact intersection

Let $p$ be a sufficiently large prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $y$ have order at least $n$ in $\mathbb F_p^\times$. Write $S_a(y)$ for the binary subset sums of its first $a$ powers, starting at $1$. For integer $w\ge1$ let $A_w$ consist of its first $w$ powers, let $R_j(w)$ be their sums using exactly $j$ distinct positions, and put $E(w)=|R_3(w)\cap R_4(w)|$. There exists $c_0>0$ such that, for any integer $B\ge1$, the assumption
```math
          \frac{\ln |S_a(y)|}{a}\le c_0\min\{1,(\ln p)/B\}          \tag{5}
```
has the following consequences simultaneously for all $1\le w\le B+1$.

* Either $E(w)=0$ throughout, or there is one span $L\le B$ and one nonzero residue $z$ such that $R_3(w)\cap R_4(w)$ consists exactly of $z y^j$ for $0\le j<w-L$. In particular $E(w)=(w-L)_+$.
* If any $E(w)$ is positive, every ordinary three-term multiset of powers through exponent $B$ has a different sum. In particular, writing $3A_w=A_w+A_w+A_w$, the finite test
```math
            \left(\binom{w+2}{3}-|3A_w|\right) E(w)>0                \tag{6}
```
implies $\ln|S_a(y)|>c_0a$ whenever $w-1\le B\le\ln p$. The same implication with the factor $`\min\{1,(\ln p)/B\}`$ holds for general $B$.

Indeed (5) yields one nontorsion unit lift $x$ of $y$, of degree less than $a$, and identifies all signed equalities on the original binary list. The binary Gram estimate gives $H=\ln M(x)\le2\ln |S_a(y)|/a$ for $c_0<1/8$. For an integer word of cost at most seven and span at most $B$, the norm of its value at $x$ after a translation into $[0,B]$ has absolute value at most $7^a e^{BH}<p$ for sufficiently small fixed $c_0$. Thus every modular equality tested here lifts to $x$ and every native equality reduces. This also gives $`\mathop{\mathrm{ord}}_p(y)>B`$, as otherwise $`T^{\mathop{\mathrm{ord}}_p(y)}-1`$ would lift. [Original binary lift and norm estimates](a-small-factor-of-a-seven-term-signed-word-forces-exact-reciprocity.md#common-values-of-three-site-and-four-site-sums)

An overlap between an equal triple and quadruple would leave a nonzero signed word of cost at most five, excluded at small $H$. The two sides therefore give a normalized seven-term word with one side of size three and the other of size four. Its triple is an arithmetic progression about the common center of the two sides, by reciprocity. There is just one possible normalized word. Its triple sum $z$ at shift zero is nonzero, since a zero triple would also lift a cost-three relation. Every translate fitting in the window supplies the common residue $y^j z$, and every common residue arises this way. They are distinct because the order exceeds $B$. Once there is such a word, any triple-multiset collision would give a nonzero native word of cost at most six, ruled out by the mixed theorem.

Set $E(0)=0$. In characteristic zero at any nontorsion unit of sufficiently small $H$, the unrestricted sequence has generating function either zero or
```math
               \sum_{w\ge0}E(w)t^w=\frac{t^{L+1}}{(1-t)^2}.
```
The same formula holds through the coefficient of $t^{B+1}$ under (5), with the zero series when no witness fits. These tests leave open the binary growth exponent when the observed sums obey the indicated patterns.

## Seven summands with repetitions

The two assertions in the opening also hold for **every integer word of coefficient cost seven**, normalizing its constant coefficient to be positive. Its entries can have absolute value greater than one. In a slow sequence its form is still
```math
           W=A+\sigma T^s+T^{2s}A(1/T),\qquad 0<\deg A\lt s.            \tag{7}
```
Here $A$ is a signed trinomial or a binomial whose two coefficient magnitudes are one and two. In fact the latter has constant coefficient one after normalization.

To see this, write each coefficient of $W$ as the sum of its absolute value many copies of its sign. List the seven exponents in nondecreasing order, with repetitions. Normalize the lowest exponent to zero, write $N$ for the highest, and denote by $D_1,D_2$ the widths of the three lowest and three highest entries. At a nontorsion factor of degree $d$ with $H\to0$, reciprocity holds eventually, and $N/d\to\infty$ by the bounded-term form of Dobrowolski's lemma, also valid with integer coefficients at distinct occupied sites. We claim $D_i=o(d)$ for both ends.

For the upper end assume $D=D_2>0$. If the top two entries have different exponents, the leading coefficient is a sign. After division by the leading monomial on the circle of radius $e^{u/D}$, the top two entries give the same binomial of logarithmic mean zero as in the signed case. The five remaining entries have combined modulus at most $5e^{-u}$, including when the second and third exponents coincide. If the top two entries coincide, their coefficient has magnitude exactly two since $D>0$. Divide by the actual leading monomial including that coefficient. The leading model is now the constant one and the remaining modulus is at most $(5/2)e^{-u}$. Normalization also removes the leading-coefficient term in Jensen's formula. In both cases the logarithmic mean is bounded above by $2\sqrt5 e^{-u/2}$, using the signed-case integral majorant in the first case and $\log(1+t)\le2\sqrt t$ in the second. For the factor, with $\ell_z=\max(0,\log |z|)$, integration and the disk-and-slit bound consequently give
```math
 (1-3H)^2\le10d\sum_z\ell_z^2
            \le 40(d/D)H\log(2e\sqrt5/H)
```
for $H\le1/10$. Thus $D/d\to0$. There is nothing to estimate when $D=0$. Reversing the polynomial treats $D_1$. [Jensen integral and disk-and-slit bound](how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md#a-bound-from-the-three-highest-terms) · [Integer-coefficient sparse and house bounds](../../research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#factors-of-the-integer-relation)

Split the seven entries as the first three, the single fourth, and the last three, obtaining $W=A+\sigma T^s+T^mB$. Each end has cost exactly three, and the middle sign $\sigma$ is the original sign of the fourth entry. Copies at a common site always have the same sign. If $s=O(D_1+D_2)$ along a subsequence, merge the first four entries as $C=A+\sigma T^s$. The Laurent polynomial $C(T)C(1/T)-B(T)B(1/T)$ vanishes at the reciprocal factor and has span $O(D_1+D_2)=o(d)$. Its constant coefficient is nonzero: the squared coefficient lengths of the two packets are congruent to their costs, four and three, modulo two. This remains true at coincident sites. Interchanging ends rules out $m-s=O(D_1+D_2)$ in the same way. This excludes a central entry coalescing with either packet whenever $D_1+D_2>0$. If both widths are zero, at most three sites are occupied. An exterior conjugate of modulus $R$ has $d\log R\ge(\log2)/4$. Each of the two extreme gaps is at most $\log 7/\log R$ by the root equation, reversing at the lower end. This gives $N=O(d)$, a contradiction. The remaining case therefore has a separate central site and at least one nonconstant end packet.

For clarity, the algebraic steps in the seven-term structure proof still give (7). Each nonconstant end packet is a signed trinomial or a binomial of magnitudes one and two, with nonzero constant and leading coefficients. A constant packet is $\pm3$. On the nonvanishing open set the quadratic obtained by eliminating the central site has finite fibers as before; there are fewer low coordinates if a packet is binomial or constant. All end evaluations and their inverses are nonzero since their degrees are less than $d$. The same bounded integer relation and resultant give a coprime $0<P<Q$ and the norm identity
```math
       (A/A^-)^{Q-P}(B/B^-)^P=T^{2(Qs-Pm)},\qquad C^-(T)=C(1/T).
```
The discriminants at $1$ are unchanged since squares of signed sums of three entries belong to $`\{1,9\}`$. The endpoint slopes $0,1$ are excluded by the four-versus-three parity argument just given. If one ratio has a finite nonzero zero or pole, each such order is simple, since the additional binomials have simple roots. Cancellation in the norm identity forces $Q-P=P$.

If both ratios are monomials, the end packets are reciprocal signed trinomials or constants: a binomial with unequal magnitudes is never reciprocal up to sign. Centering the packets gives $C,E$ invariant under inversion, either constant or nonconstant Laurent polynomials. The signed-case proof treats two nonconstant packets. In the case of exactly one constant packet its equations $C+\sigma Z^{\pm P}+E Z^{\pm Q}=0$ show $Z$ cannot be constant, since the other packet varies. Thus $t=Z+Z^{-1}$ is nonconstant. But the same subtraction gives ratios $E=-\sigma S_P(t)/S_Q(t)$ and $C=-\sigma S_{Q-P}(t)/S_Q(t)$, both nonconstant because their numerators have smaller degrees than their denominators. This rules out a constant packet. In the surviving cases $P=1,Q=2$; the quadratic comparison with matching middle sign gives $B=T^{2s-m}A(1/T)$, proving (7). [Single-word quadratic and Chebyshev deductions](a-small-factor-of-a-seven-term-signed-word-forces-exact-reciprocity.md#the-quadratic-field-of-the-two-equations)

If $A=2+eT^D$ with $e$ a sign, at an exterior conjugate $z$ we have $|A(1/z)|\ge1$, $|A(z)|\le3|z|^D$. Its quadratic gives $|z|^{2s}\le |z|^s+3|z|^D\le4|z|^s$, so $s\log|z|\le\log4$. The same house bound gives $s=O(d)$, contrary to $N=2s$ and $N/d\to\infty$. This excludes a doubled constant coefficient and leaves the binomial $1\pm2T^D$.

For pairs, the preceding quadratic comparison applies to these binomials as well. In the geometric nonsquareness test the highest coefficient of $1-4AA^-$ now has magnitude eight, whereas its value at $1$ is still $-3$ or $-35$. Their ratio cannot be a rational square. Both extreme coefficients of $AA^-$ are nonzero and all other steps through (4) apply unchanged. Thus the uniqueness statement, twist constraint (with $g$ the actual support gcd), and incompatibility with any word of cost at most six hold for all integer cost-seven words.

In particular (5) and (6) hold with $E(w)$ replaced throughout by
```math
                     E_{\rm ord}(w)=|3A_w\cap4A_w|,
```
where *both* sums permit repetitions. If a common value occurs, its representing triple and quadruple have disjoint multisets of sites, since a common site would leave a relation of cost at most five. They form the two signed sides of the unique normalized word, and every allowed translate gives one common value. The triple sum is nonzero and distinct translates give distinct residues by the same norm and order argument. Hence the intersection is exactly one progression, with the same hinge and generating-function formulas for its own span. In the repeated case one of its sides can fail the distinct-site requirement for the restricted intersection; that restricted intersection is then empty. At any slow multiplier at which $E_{\rm ord}(w)>0$, all three-term multisets are individually distinguishable. Formula (6) with $E_{\rm ord}$ therefore tests growth using only the sizes of ordinary sumsets and their intersection.

There is just one possible pattern when a balanced witness uses repeated terms. In (7), $A=1+2eT^D$ gives $W(1)=2+4e+\sigma$. Three terms on one side and four on the other require $|W(1)|=1$, hence $e=-1$, $\sigma=1$. Its equality is
```math
               1+y^s+y^{2s}=2y^D+2y^{2s-D},\qquad 0\lt D\lt s .
```
Thus even in the ordinary intersection the triple uses three distinct sites in arithmetic progression. The quadruple either has four distinct sites or consists of two doubled sites reflected about the same midpoint. This describes every representation at the common values: any such representation paired with one on the opposite side must give a translate of the same word, and distinct translates have different values.

For a finite example let $y=116$ and $p=y^4-2y^3+y^2-2y+1=177955369$, a prime. The order is $29659228$, the original width is $a=4$, and all 16 binary sums there are distinct. In the seven-position window the repeated-site identity above has $s=2,D=1$, with three translates. There is also the triple collision $1+2y^5=2y+y^6$, obtained by multiplying the quartic by $T^2-1$. Enumeration gives $|3A_7|=83$ out of 84 possible multisets, $|3A_7\cap4A_7|=3$, and $|R_3(7)\cap R_4(7)|=0$. Thus the ordinary-size test detects this pattern even when the restricted intersection is empty.

```python
from itertools import combinations, combinations_with_replacement

p, y = 177955369, 116
sites = [pow(y, j, p) for j in range(7)]

def sums(k, choose):
    return {sum(t) % p for t in choose(sites, k)}

three = sums(3, combinations_with_replacement)
assert len(three) == 83
assert len(three & sums(4, combinations_with_replacement)) == 3
assert not (sums(3, combinations) & sums(4, combinations))
```
