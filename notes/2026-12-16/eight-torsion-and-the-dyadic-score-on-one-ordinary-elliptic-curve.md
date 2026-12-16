# Eight-torsion and the dyadic score on one ordinary elliptic curve

The parity series of the dyadic Graeffe minima has a modular lift at level eight in both outcomes of the first-drop problem. Over a field of characteristic two the two outcomes have different effects on points of order eight. One absolute trace at an elliptic curve over $\mathbb F_2$ distinguishes them, independently of how late a first drop might occur. [Level-eight lift and persistence of the parity bits](a-level-eight-modular-function-for-the-dyadic-first-drop.md)

For the minimal polynomial $P$ of a nontorsion algebraic unit, form $P^{[m]}$ by raising each root to the $`m`$th power, keeping multiplicities. Put $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, with the sum of absolute coefficients as norm. Let $`P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$. For $`m_h=64\cdot 2^h`$ set $`c_h=(G_{m_h}/1024)\bmod 2`$. The first-drop theorem gives $c_h=1$ up to the first strict loss by $P_0$ and $c_h=0$ thereafter. Denote the index of that loss by $J$, allowing $J=\infty$. Its existence is equivalent to a unit having measure below $M(P_0)$. [Dyadic score theorem](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

In characteristic two take the modular parameter $a=1/j$. At the cusp its expansion is $a(q)=\sum_{u\ge1,\ u\ {\rm odd}}q^{u^2}$. The parity series is the germ $B(q)=\sum_{h\ge0}c_h a(q)^{2^h}$. Its coefficient at $q^{2^h}$ is exactly $c_h$. Consider the fixed double cover with coordinate $T$ and map $a=T^2+T$. Use its branch with $T=0$ above the cusp $a=0$. On this cover the continued series is the following polynomial map in either outcome,

~~~math
 \mathcal B(T)=
 \begin{cases}
 T,& J=\infty,\\ T+T^{2^J},& J<\infty .
 \end{cases}                                                        \tag{1}
~~~

Indeed the sum of the first $J$ powers of $T^2+T$ telescopes to $T+T^{2^J}$. For $J=\infty$ the last power tends to zero in the formal neighborhood of $T=0$. These germs determine the functions in (1). In particular the second sheet $T+1$ has the same finite-branch value, while the persistent value changes by one. Evaluation away from the cusp uses (1). Substitution into the infinite formal sum over a finite field need not converge.

## What the double cover parametrizes

Over a perfect field of characteristic two, let $a\ne0$ and consider the ordinary elliptic curve

~~~math
                  E_a:\quad y^2+xy=x^3+a .
~~~

Its $j$-invariant is $1/a$. Over an algebraic closure, the two roots of $T^2+T=a$ encode the two distinct $x$-coordinates of points of exact order eight on $E_a$. The four primitive points occur in pairs under negation. To see this, the duplication formula is $x(2Q)=u^2+a/u^2$ for $u=x(Q)\ne0$. The unique nonzero geometric point of order two has abscissa zero. Both points of order four have abscissa $c=a^{1/4}$. Setting $x(2Q)=c$ gives $u^4+cu^2+a=0$. Squaring after division by $c^2$ yields

~~~math
                    T=u^4/c^2,\qquad T^2+T=a .
~~~

Conversely the unique fourth root of $c^2 T$ recovers $u$, and taking the unique square root in the squared equation recovers the duplication equation. Either point above this $u$ doubles to a point of order four. All these identifications commute with Frobenius. The rational eight-torsion criterion for this family is also classical. [Nart and Ritzenthaler, Lemma 2.2](https://arxiv.org/pdf/0905.0546#page=6)

## A trace test with a fixed separation

At either point of the cover above an ordinary parameter, the discrepancy of the continued score from the torsion equation is

~~~math
          \mathcal B(T)^2+\mathcal B(T)+a=
          \begin{cases}0,& J=\infty,\\ a^{2^J},& J<\infty.\end{cases}       \tag{2}
~~~

Every finite drop therefore fails the equation at every ordinary parameter. A single ordinary point at which the actual score satisfies the equation implies persistence.

More explicitly, on $\mathbb F_{2^s}$ the finite map in (1) is additive, its kernel has $2^{\gcd(s,J)}$ elements, and its image has absolute trace zero. The kernel consists of the elements fixed by the $`J`$th Frobenius power. The trace assertion follows from invariance of the absolute trace under Frobenius. In the persistent case the map is the identity, and exactly $2^{s-1}$ inputs have output of trace one. For $s\ge2$ the number of such inputs above ordinary parameters is $2^{s-1}$ for even $s$ and $2^{s-1}-1$ for odd $s$, since only $T=0,1$ lie over $a=0$.

Take $a=1$ and either root $\omega$ of $\omega^2+\omega+1=0$ in $\mathbb F_4$. On the one curve $E_1/\mathbb F_2$ this gives the exact criterion

~~~math
      J=\infty
      \quad\Longleftrightarrow\quad
      \operatorname{Tr}_{\mathbb F_4/\mathbb F_2}\mathcal B(\omega)=1 .
~~~

Frobenius exchanges the two primitive abscissa parameters on this curve. If a drop occurs, $\mathcal B(\omega)$ belongs to $\mathbb F_2$ for either parity of $J$, and its trace from $\mathbb F_4$ is zero. The elliptic curve and its Frobenius are explicit. Identifying how the **minimizing scores** transform at this fiber remains open. Either candidate in (1) agrees with the arithmetic prefix through every checked width below its drop.

There is a positive-gap version independent of benchmark optimality. Fix $t>1$ and use $c_h=\mathbf 1_{G_{2^h}\ge t^{2^h}}$. Doubling gives $G_{2m}\le G_m^2$, and $\lim_m m^{-1}\ln G_m=\inf_P\ln M(P)$. If the infimum is at least $\ln t$, the score lower bound $G_m\ge\inf_P M(P)^m$ keeps all bits equal to one. If the infimum is smaller, the bits eventually vanish. Thus the same continuation and trace criterion apply, including $J=0$. Proving trace one for the actual series for any single $t>1$ would give that uniform lower bound. [Score estimates and the threshold bits](the-level-and-cm-value-of-the-dyadic-first-drop.md)

## Why a proof needs arithmetic of the unrestricted minimum

Even the same degree-ten normalization and the same order-$`31`$ reduction admit arbitrarily late finite drops in a minimum over two Salem polynomials. To see this, take the alternative benchmark $A=P_0-2(X^9+X)$. Its trace polynomial, defined by $A(X)=X^5 g(X+X^{-1})$, is

~~~math
 g(Y)=Y^5-Y^4-5Y^3+3Y^2+4Y-1 .
~~~

Modulo two this quintic is irreducible. Indeed any root $z$ of $A$ modulo two has order $31$, and the orbit length of $z+z^{-1}$ under squaring is the least $r>0$ with $2^r=\pm1\bmod31$, namely five. Sign changes of $g$ give one root in each of $(-2,-3/2)$, $(-1,-1/2)$, $(0,1/2)$, $(1,3/2)$ and $(9/4,5/2)$. The trace field is totally real, and the discriminant $Y^2-4$ of $X^2-YX+1$ is negative at four embeddings. The resulting quadratic extension therefore has degree ten over the rationals. Thus $A$ is an irreducible Salem polynomial. Its measure exceeds $\phi=(1+\sqrt5)/2$ since $9/4>\phi+1/\phi$. Its reduction modulo two is exactly that of $P_0$.

Take $f(X)=X^2-X-1$, $`f^*(X)=1-X-X^2`$ and $`F_n(X)=X^nf(X)+f^*(X)`$ for $n\ge3$. These reciprocal monic polynomials have constant term one. For $0\le s<1$, Rouché's theorem on the unit circle gives $`X^nf+s f^*`$ exactly one exterior root since $`|f|=|f^*|`$ there and $f$ has no unit-circle zero. Passing to $s=1$ gives at most one exterior root, counting multiplicity. For all large $n$ there is one real root $\lambda_n>\phi$, tending to $\phi$. Indeed $F_n(\phi)=-2\phi$ and $F_n(\phi+\epsilon)>0$ eventually for each $\epsilon>0$. Reciprocity gives exactly one interior root, $1/\lambda_n$. The monic minimal polynomial $Q_n$ of $\lambda_n$ has unit constant term, so it must contain this interior root and has measure $\lambda_n$. [Salem’s construction from a Pisot number, Smyth, §3](https://webhomes.maths.ed.ac.uk/~chris/papers/Salem_survey270814.pdf#page=6)

Its degree $d_n$ grows linearly in $n$. The equation $F_n(\lambda_n)=0$ gives $0<|f(\lambda_n)|\ll\phi^{-n}$, and all the other conjugates $z$ have $|f(z)|\le3$. The norm of $f(\lambda_n)$ is a nonzero integer, giving $d_n\ge n\ln\phi/\ln3-O(1)$, while $d_n\le n+2$. For large $n$ this also proves that $Q_n$ is a Salem polynomial. No quotient of distinct conjugates of either Salem number is torsion. An automorphism sending one member of such a pair to the unique exterior root would give two distinct conjugates of the same exterior modulus.

For the score $`C_m(P)=2^{\deg P}\|P^{[m]}\|_1`$ one has $2^{\deg P} M(P)^m\le C_m(P)\le 4^{\deg P} M(P)^m$. In the minimum over $A,Q_n$ the first dyadic width $m=64\cdot 2^h$ at which $A$ loses is therefore of order $n$. Indeed $\ln(M(A)/\lambda_n)$ tends to the positive constant $\ln(M(A)/\phi)$. The upper bound for $A$ lies below the lower bound for $Q_n$ whenever $m\ln(M(A)/\lambda_n)<(d_n-20)\ln2$. The upper bound for $Q_n$ is smaller than the lower bound for $A$ once $m\ln(M(A)/\lambda_n)>(2d_n-10)\ln2$. Passing to the next dyadic width costs a factor of at most two.

A strict loss persists. Root squaring gives $C_{2m}(Q_n)\le2^{-d_n} C_m(Q_n)^2$, while the score bounds give $C_{2m}(A)\ge2^{-30} C_m(A)^2$. Eventually $d_n>30$. The normalized score $C_m(A)/1024$ is odd at every dyadic width by its reduction modulo two, while $C_m(Q_n)/1024$ is even. Hence these two-polynomial minima have the same parity normalization as the unrestricted problem and realize arbitrarily late finite branches of (1). The comparison uses a different degree-ten polynomial from $P_0$. It shows precisely why the curve's Frobenius and agreement at the cusp require an additional argument about which polynomials attain the unrestricted scores.
