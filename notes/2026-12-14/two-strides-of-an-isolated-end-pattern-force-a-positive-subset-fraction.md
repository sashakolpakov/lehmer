# Two end patterns at different strides force a positive fraction

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with logarithmic Mahler measure $H$. Fix two nonconstant integer polynomials $A_1,A_2$. Suppose two nonzero integer relations at $\alpha$ have the form
```math
       F_i(X)=X^{b_i}A_i(X^{k_i})+P_i(X),\qquad
       G_i=b_i-\deg P_i\ge1,\qquad i=1,2 .
```
Here $k_i$ are any positive integers and the remainders $P_i$ are nonzero. On each interval of $G_i$ consecutive exponents in $P_i$, assume that the sum of the absolute coefficients is at most $K\ge1$. Put $G=\min(G_1,G_2)$. The remainders may extend over arbitrarily many such intervals.

There is a finite exceptional set of **exact stride ratios**. For each pair of exterior roots $\xi,\eta$ of $A_1,A_2$, respectively, include $u/v$ in lowest positive terms if $\xi^v=\eta^u$. An exterior pair gives at most one ratio, since its absolute values exceed one. If $k_1/k_2$ lies outside this finite set, then for constants $C,H_0>0$ depending only on the two polynomials,
```math
    0\lt H\lt H_0\quad\Longrightarrow\quad
             \frac{G}{d}\le C H\ln(2K/H).                                      \tag{1}
```
In particular, **two distinct strides suffice for any one fixed irreducible end pattern** $A_1=A_2$. Conjugates of an exterior algebraic number have the same positive absolute logarithmic height, so an equality of their coprime positive powers requires the two exponents to agree. If the polynomial has no exterior roots the exceptional set is empty.

The exceptional ratios can be found by finitely many ordinary polynomial gcds. For coprime positive integers $u,v$, the test is whether
```math
          \gcd\big(A_1(Y^u),A_2(Y^v)\big)
```
has an exterior root. Indeed an exterior root $w$ gives $\xi=w^u$, $\eta=w^v$. Conversely if $\xi^v=\eta^u$, choose integers $a,b$ with $au+bv=1$ and take $w=\xi^a\eta^b$. Put $D_0=(\deg A_1)(\deg A_2)$ and $`B=\max(1,\ln\|A_1\|_1,\ln\|A_2\|_1)`$. The absolute logarithmic heights of $\xi,\eta$ are at most $B$ by multiplicativity of Mahler measure and its coefficient-norm bound. The degree of $w$ is at most $D_0$, and $0<h(w)\le B$. There is an effective lower bound $c>0$ for the positive heights in this range. Indeed the primitive minimal polynomials have coefficients bounded by $2^{D_0}e^{D_0 B}$ and there are finitely many. Enumerating them and discarding zero and roots of unity gives such a $c$ (take $c=1$ if the list is empty). Since $u h(w)=h(\xi)$ and $v h(w)=h(\eta)$, it suffices to test $1\le u,v\le B/c$. This bound is independent of the input degree, both strides and the gap.

At an original prime $p$ put $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$ and require $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Two signed collisions supported among the first $a$ powers then give such relations at their common marked root. For a reciprocal mark one can also use opposite ends of a single collision, reading its reversal as the second relation. Outside the exceptional ratios, for each $\epsilon>0$ the condition $G\ge\epsilon d\ln(2K)$ guarantees a positive fraction of the original positions with distinct sums, uniformly in the prime, both strides and its prescribed width. Indeed (1) bounds $H$ below by a positive constant as $H\ln(2K/H)/\ln(2K)\to0$ uniformly in $K$. Apply the all-width dissociation bound and transfer the selection to the prime. This test permits gcd-one lists of arbitrarily high multiplicative order. The assertion that every such list has a uniform positive fraction remains open. [Signed lifting at the original width](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) · [Dissociation at positive logarithmic measure](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

There is a second useful version. Outside the exceptional ratios, if each signed relation has at most a fixed $k$ terms, it suffices that $G_i$ exceed a fixed positive fraction of the span of its own relation. In fact the sparse-factor inequality gives $`d\le C_k H\,\mathrm{span}(F_i)`$ for $H\le1$. Inequality (1) would otherwise force $1\ll H^2\ln(2k/H)$ as $H\to0$. The signed terms away from the two displayed ends may occur at arbitrary positions. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## Two estimates on conjugates

Give each conjugate $z$ probability $1/d$ and set $X=d\log^+|z|$. Then $\mathbb EX=H$. The one-sided quadratic capacity inequality gives
```math
                  \mathbb E X^2\ge (1-3H)_+^2/10 .
```
In particular, for $H\le1/6$, the part with $X\ge T_0=1/(200H)$ contributes at least $1/40-1/200=1/50$, since $X^2\le T_0 X$ below that cutoff. [Quadratic capacity inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

The following bound controls angles even for a growing integer power $l$. If $H\le1$ and $0<s=l/d\le1/4$, the discrepancy from uniform measure of the arguments of $z^l$ on all circle arcs is $O(s^{1/4})$ with an absolute constant. Indeed $\beta=\alpha^l$ has degree $D\ge d/l=1/s$, since $\alpha$ satisfies $Y^l-\beta=0$ over its field. Its absolute logarithmic height is $sH\le s$. Conjugates of $\beta$ occur equally often in the powered list.

For details write its conjugates as $w_j$ and reflect them to $t_j=e^{-|\ln|w_j||}w_j/|w_j|$ in the disk. For $\rho=e^{-1/D}$ the discriminant of the integral minimal polynomial gives
```math
       \sum_{k\ge1}\frac{\rho^k}{k}\left|\sum_j t_j^k\right|^2
                    \ll D^2s+D\ln(2D).
```
To obtain this expand $-\ln|1-\rho t_i\bar t_j|$, bound the diagonal by $D\ln(2D)$, and use $|w_i-w_j|\le\max(1,|w_i|)\max(1,|w_j|)|1-t_i\bar t_j|$ off the diagonal. Smoothing costs $O(D)$ since $`|1-\rho u|\ge\sqrt{\rho}\,|1-u|`$ on the unit disk. Replacing each $t_j^k$ by the $`k`$th power of its angular projection costs at most $2kDs$ in their sum by the unit norm. Cauchy–Schwarz and the Erdős–Turán inequality through $J=\lfloor s^{-1/4}\rfloor$ bound the discrepancy by
```math
  O\!\left(J^{-1}+Js+\sqrt{(s+\ln(2D)/D)\ln(2J)}\right)=O(s^{1/4}).
```
Here $\ln(2D)/D\ll s\ln(2/s)$ and $\rho^J$ is bounded below. All these estimates are unchanged for negative exponents after reflecting the angles. [Folded discriminant estimate](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md)

## How two near zeros give a short angular test

Argue by contradiction with $H$ arbitrarily small and $\lambda=G/d\ge L H\ln(2K/H)$, where $L$ is a sufficiently large constant depending only on the two end polynomials. For $X\ge T_0$ use the relations at $z$ and sum successive windows of the remainder. This gives
```math
 |A_i(z^{k_i})|
     \le\frac{K}{|z|^{G_i}-1}
     \le 2K e^{-\lambda X}.
```
This step charges the local coefficient mass once, independently of how long the word is. Let $m=\max(\deg A_1,\deg A_2)$. Polynomial factorization places $z^{k_i}$ within $C_0 K^{1/m}e^{-\lambda X/m}$ of a root of $A_i$ (enlarge $C_0$ for both degrees and take $H$ small). Every root assigned this way has modulus at least one, since $|z|>1$ and the finite set of roots strictly inside has positive distance from the exterior. Write $\delta(X)$ for this error bound.

First consider a point assigned to a unit-circle root $\zeta$ at stride $l=k_i$. With $s=l/d$ we have $s X\le e^{sX}-1\le\delta(X)$ and the angle of $z^l$ lies within $C\delta(X)$ of $\arg\zeta$. If the assigned class is nonempty, the radial inequality at $T_0$ gives $s\le H^B$ for any fixed $B$, by taking $L$ large enough. For that class we also have
```math
    X\le T_{\max}=\frac{\ln(2K)+C_1+m\ln(1/s)}{\lambda}.
```
Using the angle discrepancy, the probability of assigned points with $X\ge t$ is at most $C(\delta(t)+s^{1/4})$ for $t\ge T_0$. Its square moment above $T_0$ is bounded by $T_0^2$ times the probability at $T_0$, plus the integral of $2t$ times this upper bound up to $T_{\max}$. The exponential term tends to zero: $\delta(T_0)\le H^B$ after increasing $L$, and $\lambda^{-1}=O(1/H)$. The discrepancy contributes at most
```math
       C s^{1/4} T_{\max}^2
           \ll H^{-2}s^{1/4}(1+\ln(1/s))^2=o(1)
```
by taking $B>16$. There are only finitely many assignments of this kind. This use of the radial distance extends the [fixed-stride end-block estimate](../2026-12-09/what-a-gap-before-one-fixed-coefficient-block-forces-in-the-prime-cycle.md).

It remains to treat assignment to a pair of strictly exterior roots $\xi,\eta$. Relabel the two patterns if necessary so $k_1\le k_2$, and write $q=k_2/d$. For positive constants $c,C$ depending only on their roots, these points satisfy
```math
           c/q\le X\le C/q,\qquad q\le C H .
```
The relative errors at $\xi,\eta$ are bounded by $q^B$ for any prescribed $B$, on increasing $L$. Indeed $\lambda X\ge cL(H/q)\ln(2K/H)$, which dominates any prescribed multiple of $\ln(2K/q)$ uniformly for $0<q\le C H$. Here and below constants are uniform over a finite list of roots.

Put $J=\lceil q^{-12}\rceil$, and reduce $k_1/k_2=u/v$ to lowest terms. If $v>J$, Dirichlet approximation gives integers $1\le j\le J$ and $0\le i\le J$ with
```math
              0\lt l=|jk_1-ik_2|\le k_2/J .
```
At the assigned points the angle of $z^{jk_1-ik_2}$ lies within $C J q^B$ of the fixed angle $j\arg\xi-i\arg\eta$ modulo $2\pi$. This center may vary with the strides. The discrepancy bound holds for every arc, and $l/d\le q^{13}$. The whole assignment therefore contributes at most
```math
       C q^{-2}\big(Jq^B+q^{13/4}\big)=o(1)
```
to $\mathbb E X^2$.

If $v\le J$, the exact equality $(z^{k_1})^v=(z^{k_2})^u$ gives $|\xi^v/\eta^u-1|\le C J q^B$ by multiplying the relative errors, with $B>13$. Unless the ratio is one, the fixed-base complex logarithm bound gives $|\xi^v/\eta^u-1|\ge(2J)^{-C_2}$ for a constant depending only on $\xi,\eta$. Use the linear form $v\log\xi-u\log\eta-2j\log(-1)$ with a nearest integer $j=O(J)$ when the ratio is near one. Taking $B>12(C_2+2)+3$ rules out this case. Equality is precisely an excluded stride ratio. [Baker and Wüstholz, *Logarithmic forms and group varieties*](https://doi.org/10.1515/crll.1993.442.19)

Every assignment on $X\ge T_0$ has now been excluded or contributes $o(1)$ to its square moment. This contradicts the lower bound $1/50$ and proves (1). The finite exceptional set describes the cases left by this test. It makes no assertion that the weighted bound fails at those ratios.

## Several copies of a reducible pattern

Fix a single polynomial $A$ and let $r$ count the distinct absolute values greater than one among its complex roots. The same bound (1), with a constant depending only on $A$, holds for $r+1$ copies of this end pattern at distinct positive strides. Take the smallest of their gaps and the largest allowed window mass. This also covers $r=0$, when one copy suffices.

To see this, make root assignments simultaneously for all $r+1$ copies at a conjugate with $X\ge T_0$. A unit-circle assignment is already covered by the unit-circle argument above. In the remaining assignments two of the chosen exterior roots have equal modulus. Divide their approximating powers, taking the larger stride in the numerator. The resulting $z^l$, at a positive difference $l$ of strides, is within $C\delta(X)$ of a fixed unit-circle number. This follows by division since the approximated denominator has modulus at least one. There are only finitely many choices of indices and roots, independently of the strides. The same unit-circle argument bounds the second moment on each choice by $o(1)$. This contradicts the tail bound $1/50$.

## At a positive Salem root, a polynomial test allows much smaller gaps

Let $b>1$ be a positive Salem root of degree $d$, so $H=\ln b$. Consider any finite collection of end polynomials $E_i(X)$ in actual exponents, with the same gap and local mass conventions. They may vary with the input and their degrees and number of terms are unrestricted. For an integer $R\ge0$ form the following rational linear program, with zero coefficients above the degree:
```math
 \mu_R=\max\left\{\sum_{j=0}^R s_j:
  \ s_j=\sum_i c_i[t^j]E_i(1+t)\ge0\ \text{for every }j,\quad
                       \sum_i|c_i|\le1\right\}.
```
When $b\le2$ one has
```math
                  \mu_R(b-1)^R(b^G-1)\le K .
```
Indeed $0<b-1\le1$, so the nonnegative coefficients give $\sum_i c_iE_i(b)\ge\mu_R(b-1)^R$ at an optimizer. The local window bound gives $|E_i(b)|\le K/(b^G-1)$ for every row. All coefficients and constraints in the program are known from the signed words.

Write $V_d=\tfrac14(\ln\ln d/\ln d)^3$. Voutier's bound $H>V_d$ gives
```math
       G\le V_d^{-1}\ln\big(1+K/(\mu_R V_d^R)\big)\qquad(\mu_R>0).
```
In particular fix $K,R$, a positive lower bound on $\mu_R$ and $\delta>0$. A gap of at least $(12R+\delta)(\ln d)^3/(\ln\ln d)^2$ bounds the degree of every such Salem mark $b\le2$. This follows by expanding the last logarithm as $3R\ln\ln d+o(\ln\ln d)$ for $d\to\infty$. When $R=0$ the exact upper bound is $4\ln(1+K/\mu_0)(\ln d/\ln\ln d)^3$. Bounded degree below this measure ceiling gives a uniform positive fraction by finiteness, and $b>2$ gives distinct sums on all positions. [Voutier's explicit bound](https://arxiv.org/abs/1211.3110)

For two triples $E_i=X^{n_i}-X^{n_i-v_i}-1$, $0<v_i<n_i$, there is an exact classification for this program. If $(n_1,v_1)$ and $(n_2,v_2)$ are unequal and componentwise comparable, then $\mu_2\ge1/2$. In all other cases $\mu_R=0$ at every $R$. All exponents may grow. Indeed the constant of each shifted polynomial is $-1$, and for $j\ge1$ its coefficient is
```math
       [t^j] E_i(1+t)=\sum_{h=n_i-v_i}^{n_i-1}\binom{h}{j-1}.
```
If $n_1\ge n_2$ and $v_1\ge v_2$, match the two intervals from their right endpoints. Every matched term in the first interval is at least its counterpart. A strict increase of $v$ raises the linear coefficient. At equal $v$, a strict increase of $n$ raises the quadratic coefficient. Taking $c_1=1/2,c_2=-1/2$ gives the claim. In the crossing case $n_1>n_2$ and $v_1<v_2$, nonnegativity at degree $n_1$ forces $c_1\ge0$, at degree zero gives $c_2\le-c_1$, and at degree one gives $c_1v_1+c_2v_2\ge0$. These imply $c_1=c_2=0$. At identical triples every feasible combination is the zero polynomial.

For the crossing case there is a separate arithmetic estimate. Among all distinct pairs of these trinomials there is exactly one pair, up to a common power substitution, sharing a positive root. Three distinct end triples therefore give a positive fraction under a polylogarithmic gap condition with arbitrary exponents. [Exact classification and root separation](the-only-two-distinct-trinomials-sharing-a-positive-root.md)

## A single signed word of at most six terms

Suppose the original prefix has a signed relation with at most six terms and its mark is a positive Salem root $b$. Except for the following single form, its degree is less than 12000, $\ln b>1/300$, and one can retain every 208th position with distinct sums, or every 145th for the weighted cap. Normalize the least exponent to zero. The remaining form, up to overall sign, is
```math
       X^m A(X)\pm A^*(X),\qquad A=X^D-X^u-1,\quad 0\lt u\lt D ,
```
where $`A^*(X)=X^DA(1/X)`$ and the two triples lie on opposite sides of a largest gap. The previous six-term reduction already gave an absolute gap outside a larger family of reciprocal trinomial pairs. The argument here gives the explicit degree and percentages in the positive Salem case. [Previous six-term factor bound](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md) · [Positive exterior root of a reciprocal trinomial pair](../../research/lehmer-mahler-measure/the-real-exterior-root-in-a-six-term-salem-factor.md)

Write $h=\ln b$. Leading-term comparison gives $b<2$, hence $0<h<\ln2$. A largest spacing $G$ between consecutive occupied sites satisfies $G\ge d/5$, since the span is at least the marked degree. Read the word in either direction, using reciprocity of the mark. For either end polynomial $E$ the pointwise estimate is $|E(b)|b^G\le t$, where $t$ is the total number of terms on the other side. This uses the total mass directly. If an end has one or two terms, its magnitude is at least $h$ and $t\le5$. If the sides both have three terms, a triple normalized to be monic has magnitude at least one unless its polynomial is $X^D-X^u-1$. In all these easy cases $h\exp(dh/5)\le5$.

Suppose both ends have the latter sign pattern, with polynomials $A,B$ in their respective directions. If $b^G<6$ then $h b^G<6\ln2<5$. Otherwise $|A(b)|,|B(b)|\le1/2$. From $b^u(b^{D-u}-1)\le3/2$ at each triple we obtain $b^D\le(3/2)b/(b-1)\le3/h$. Writing the full word as $`X^m A\pm B^*`$, evaluation at $b,b^{-1}$ gives
```math
      A(b)A(b^{-1})=B(b)B(b^{-1}).
```
If $A\ne B$, the Laurent polynomial on the two sides of this identity has nonzero difference. In $A(X)A(X^{-1})$ the largest positive exponent is $D$ with coefficient $-1$. The other positive distances are $u$ with coefficient $+1$ and $D-u$ with coefficient $-1$. They cancel precisely when $u=D/2$. Thus this product determines both $D$ and $u$. Clearing the negative powers now gives $d\le2\max(\deg A,\deg B)$ and hence $dh\le2\ln(3/h)$. This last bound implies $h\exp(dh/5)\le 3^{2/5} h^{3/5}<5$ as well. Equality $A=B$ gives exactly the displayed remaining form.

For $d\ge12000$, the function $V_d\exp(dV_d/5)$ is increasing. With $t=\ln d$ the logarithmic derivative of $V_d$ is at least $-3/t$, and $dV_d$ increases for $t>3$. At 12000, $V_d>1/300$ since $\ln12000<9.4$, $\ln9.4>2.24$ and $(2.24/9.4)^3/4>1/300$. Thus $V_d\exp(dV_d/5)>e^8/300>5$ there, and the logarithmic derivative of the product is bounded below by $-3/t+(dV_d/5)(1-3/t)>0$ thereafter. This contradicts $h\exp(dh/5)\le5$. On $16\le d<12000$ the function $V_d$ decreases, so $h>1/300$ still holds. For $d<16$ the house bound $h\ge\ln2/(4d)$ suffices. Finally $208/300>\ln2$ and $145/300>\ln\varphi$. The positive fraction for arbitrary signed words, including arbitrary identical end triples, remains open. [Voutier](https://arxiv.org/abs/1211.3110) · [Dimitrov](https://annals.math.princeton.edu/articles/22975) · [Positive-real weighted cap](full-weighted-subset-bounds-below-the-golden-ratio.md)

## An explicit finite bound for a positive Salem root

Take the same end polynomial $A(Y)=Y^2-Y-1$ at two distinct strides. Suppose $b>1$ is a Salem mark, $K\le8$ and $G\ge d$. Then $d<2500$, $\ln b>1/256$, and at every original width one may keep every 178th position with distinct sums, or every 124th for the weighted cap.

Indeed $A(y)-A(x)=(y-x)(y+x-1)$ for real $y>x\ge1$. Set $x,y$ to the two powers of $b$. Their difference is at least $b-1$. The window estimate above, before imposing any lower bound on $\lambda X$, gives
```math
                       (b-1)(b^G-1)\le 2K\le16 .
```
For $d\ge2500$, Voutier's bound gives $\ln b>V=2/(\ln d)^3$ since $\ln\ln d>2$. The quantity $V(e^{dV}-1)$ increases on this range: its logarithmic derivative with respect to $\ln d$ is at least $-3/\ln d+dV(1-3/\ln d)>0$. At 2500 we have $\ln 2500<8$, $V>1/256$, $dV>9$ and $e^9>4097$. This contradicts the displayed inequality. For $16\le d<2500$, the function $\ln t/t$ decreases between $t=\ln16$ and $t=8$ and $\ln8/8>1/4$, so Voutier gives $\ln b>1/256$. For smaller degrees Dimitrov's house bound gives $\ln b\ge\ln(2)/(4d)>1/256$. Finally $e^{178/256}>2$ and $e^{124/256}>\varphi$, with $\varphi=(1+\sqrt5)/2$. The largest term proves ordinary dissociation at the first stride. The full positive-real weighted bound at the golden ratio proves the second assertion. [Voutier's height bound](https://arxiv.org/abs/1211.3110) · [Dimitrov's house theorem](https://annals.math.princeton.edu/articles/22975) · [Full positive-real weighted bound](full-weighted-subset-bounds-below-the-golden-ratio.md)


The two relations can occur together at eligible gcd-one inputs. For the reciprocal degree-ten polynomial
```math
      S=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1
```
the following signed words are multiples of $S$:
```math
 \begin{aligned}
 F_2&=X^{30}A(X^2)+X^{20}+X^{19}+X^{16}+X-1,
 \\ F_3&=X^{24}A(X^3)+X^{14}-X^{12}-X^7-X^3+1 .
 \end{aligned}
```
Both gaps are ten. The maximal coefficient mass in ten successive sites is three in both tails. The trace polynomial $R$ below is irreducible, with four roots in $(-2,2)$ and one in $(2,5/2)$. The irreducibility of $S$ then makes its exterior root $b$ a Salem number with $b<2$. For unbounded primes dividing values of $S$, reduction of a root of $S$ gives an eligible multiplier at all sufficiently large such primes. Indeed, if its order is $t$, then $`p\le |\mathop{\mathrm{Res}}(S,X^t-1)|\le2^{10} b^t`$, giving $t\ge\lceil\log_2 p\rceil$ eventually. At the prescribed widths all signed relations then lift, and $S$ itself is a minimal word with adjacent occupied positions. Both isolated ends fit once the width reaches 35. [Transfer at the original prime](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

~~~gp
S=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; A=y^2-y-1;
R=y^5+y^4-5*y^3-5*y^2+4*y+3;
if(!polisirreducible(S)||!polisirreducible(R)||S!=x^5*subst(R,y,x+1/x)||polsturm(R,[-2,2])!=4||polsturm(R,[2,5/2])!=1,error("Salem trace"));
P=[x^20+x^19+x^16+x-1,x^14-x^12-x^7-x^3+1];
for(i=1,2,my(k=i+1,b=36-6*i,F=x^b*subst(A,y,x^k)+P[i]);if(F%S||b-poldegree(P[i])!=10||vecmax(abs(Vec(F)))!=1,error("signed relation")));
window(P)=vecmax(vector(poldegree(P)+1,n,sum(j=n-1,n+8,abs(polcoef(P,j)))));
if([window(P[1]),window(P[2])]!=[3,3],error("window masses"));
~~~
