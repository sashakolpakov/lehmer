# The elliptic fiber of the level-three threshold product

Fix $1<t\le2$. For $m\ge1$, let $G_m$ be the least $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[m]}$ has the $m$th powers of the roots of $P$, with multiplicity, and the coefficient norm is the sum of absolute values. In the punctured unit disk set

```math
 S_t=\{m\ge1:3\nmid m,\ G_m\ge t^m\},\qquad
 X_t(q)=q^{-1}\prod_{m\in S_t}(1-q^m)^{12}.
```

The following are equivalent.

1. Every nontorsion algebraic unit has Mahler measure at least $t$.
2. There exists one $q$ with $0<|q|<1$ such that $X_t(q)=-27$ and $X_t'(q)=0$.
3. At $q_*=-e^{-\pi/\sqrt3}$, the value $X_t(q_*)$ is algebraic.

In the first case, $X_t(q_*)=-27$ and this fiber has exact multiplicity three at $q_*$. If any unit has measure below $t$, the fiber over $-27$ is simple everywhere, including away from the unit disk. If the first missing index is large, exactly three simple preimages replace the triple one in a fixed disk about $q_*$. Their pairwise separations are of order $|q_*|^{M/3}$ when $M$ is that first index. The ordinary argument-principle integral around this disk counts three with multiplicity in either case. A Schwarzian differential distinguishes them by the presence of double poles. The existence of a multiple preimage for the actual scores at a fixed $t>1$ remains open.

## The arithmetic alternatives and the elliptic point

For every candidate polynomial, $M(P)^m\le\|P^{[m]}\|_1\le2^{\deg P}M(P)^m$ by Mahler measure and the coefficient majorant of the product of the root factors. Thus if all measures are at least $t$, $S_t$ contains every positive integer prime to three. A fixed counterexample gives $G_m\le4^{\deg P}M(P)^m<t^m$ for all sufficiently large $m$. In that case $S_t$ is finite. It contains $1,2$, since every nontorsion unit has degree at least two and $P^{[m]}$ is monic with unit constant term, giving $G_m\ge8$. [Threshold comparison and level-three modular equation](a-cubic-modular-equation-at-any-fixed-growth-threshold.md)

Denote the full product by $X(q)=(\eta(\tau)/\eta(3\tau))^{12}$, with $q=e^{2\pi i\tau}$. It is a coordinate on the genus-zero curve $X_0(3)$, with a simple pole at infinity and a simple zero at the other cusp. Let $\tau_*=(1+i/\sqrt3)/2$. The matrix with rows $(1,-1),(3,-2)$ fixes $\tau_*$ and has order three. The Fricke involution sends $\tau_*$ to $\tau_*-1$. Eta inversion gives $X(-1/(3\tau))=729/X(\tau)$ in the upper half-plane notation. All the Euler factors are positive at the real negative nome $q_*$, so $X(q_*)<0$. It follows that $X(q_*)=-27$. The quotient map at the order-three point has local degree three, and the curve coordinate has local degree one. The zero of $X+27$ therefore has exact order three. [Maier, Tables 1–2 and genus-zero Hauptmoduln](https://arxiv.org/pdf/math/0611041) · [Dedekind eta transformations, DLMF §23.18](https://dlmf.nist.gov/23.18)

For the finite case write $A(q)=\prod_{m\in S_t}(1-q^m)$, $D=12\deg A$ and

```math
                         F(q)=A(q)^{12}+27q=q(X_t(q)+27).
```

This polynomial is monic, has integer coefficients and constant term one. Modulo two its derivative is identically one. Thus its discriminant is odd and every root is simple in characteristic zero. There is at least one such point in $(-1,0)$ since $2\in S_t$, $F(-1)=-27$ and $F(0)=1$. This proves the equivalence of statements 1 and 2. For statement 3, Gelfond–Schneider makes $e^{-\pi/\sqrt3}=\exp((i/\sqrt3)\log(-1))$ transcendental with $\log(-1)=i\pi$. A nonconstant rational function with algebraic coefficients takes a transcendental value at a transcendental input. Thus the finite product has transcendental value at $q_*$. [Gelfond–Schneider theorem](https://encyclopediaofmath.org/wiki/Gel%27fond-Schneider_method)

## A global contour count in the finite case

The discriminant has exact valuation $3D$ at three. In an algebraic closure of $\mathbb Q_3$ normalize the valuation by $v_3(3)=1$. Each root $\alpha$ of $F$ is a unit, since $F$ is monic with unit constant term. Hence $v_3(A(\alpha))=1/4$. The identity

```math
          F'(\alpha)/27=1-12\alpha A'(\alpha)/A(\alpha)
```

has right side of valuation zero, since the second term has valuation at least $3/4$. The product of the $D$ derivatives is the discriminant up to sign. This gives the valuation claim.

There are no roots on the unit circle. Indeed $A^{12}$ is reciprocal, so a unit-circle root $\zeta$ and its conjugate would imply $\zeta^{D-2}=1$ by subtracting $q^DF(1/q)$ from $F(q)$. Since $3\nmid D-2$, the cyclotomic field of $\zeta$ is unramified at three. Its valuation group at a prime over three, in the preceding normalization, is $\mathbb Z$, incompatible with $v_3(A(\zeta))=1/4$. [Ramification in cyclotomic fields](https://encyclopediaofmath.org/wiki/Cyclotomic_field)

Put $h=D/2-1$. The number of roots of $F$ in the open unit disk is exactly

```math
  \frac1{2\pi i}\oint_{|q|=1}\frac{F'(q)}{F(q)}\,dq
      =1+\#\{\zeta:\zeta^h=-1,\ |A(\zeta)|^{12}>27\}.                \tag{1}
```

In fact $F(e^{i\theta})/e^{i\theta}=27+E(\theta)e^{ih\theta}$ where $E(\theta)=|A(e^{i\theta})|^{12}\ge0$, by writing each $1-e^{im\theta}$ in terms of its half-angle sine and taking its twelfth power. This loop crosses the negative real axis precisely at the listed points. At each crossing its imaginary derivative equals $-hE(\theta)<0$, contributing $+1$ to the winding about zero. There is no crossing through zero. Multiplication by $e^{i\theta}$ adds one to the winding. This proves (1).

## Local size of the splitting

Take a fixed small closed disk centered at $q_*$ contained in $0<|q|<1$ with no other zero of $X+27$. Write $r=|q_*|<1/5$ and $c=X'''(q_*)/6\ne0$. Suppose the first missing index $M$ among integers prime to three tends to infinity. The assertions below hold uniformly over every choice of the later omissions. Let $\mathcal M$ denote all missing indices and put

```math
            D_M(q)=-12\sum_{m\in\mathcal M}\log(1-q^m),
                     \qquad X_t(q)=X(q)e^{D_M(q)}.
```

At $q_*$ the first term of $D_M/12$ is $q_*^M$. In the expansion of $-\log(1-q^m)$ the omitted indices greater than $M$ contribute at most $r^{M+1}/(1-r)$ to the sum of linear terms, and the terms of degree at least two in the $q^m$ contribute $O(r^{2M})$. Thus $\delta_M=X_t(q_*)+27$ is real, has modulus $\asymp r^M$, and has sign $-(-1)^M$ for all sufficiently large $M$. In particular the elliptic value actually moves.

For bounded $w$ and $q=q_*+r^{M/3}w$, the product difference $E_M=X_t-X$ satisfies $E_M'(q)=O(Mr^{M-1})$, uniformly on this scale. To see this differentiate the sum defining $D_M$, bound the derivative by $C M|q|^{M-1}$ near $q_*$ and use $(1+O(r^{M/3}/r))^M=1+o(1)$. Taylor expansion at $q_*$ therefore gives

```math
    r^{-M}\big(X_t(q_*+r^{M/3}w)+27\big)
             =c w^3+\delta_M/r^M+O_R(Mr^{M/3}) \qquad(|w|\le R).
```

The three roots of the cubic on the right are uniformly bounded, uniformly separated, and their derivative moduli are bounded below, because $|\delta_M|/r^M$ stays in a compact subinterval of $(0,\infty)$. Rouché's theorem on small circles about each root, of radius a sufficiently large constant times $Mr^{M/3}$ in the $w$ coordinate, gives exactly one root per circle. Uniform convergence on the boundary of the original fixed disk ensures it contains exactly three roots altogether. Equivalently these roots are

```math
              q_*+\omega(-\delta_M/c)^{1/3}+O(Mr^{2M/3}),
                                     \qquad \omega^3=1,                  \tag{2}
```

using the real cube root. One root is real and the other two are conjugate. Thus a location error of order $r^{M/3}$ can conceal the loss of ramification even though the local contour counts in the two alternatives agree.

## The differential equation and the pole at each simple preimage

In a local logarithm coordinate $s=\log q$ put $U(s)=X_t(e^s)$, and use $\{U,s\}=U'''/U'-\tfrac32(U''/U')^2$ for its Schwarzian derivative. Define the meromorphic function

```math
 \mathcal D(s)=\{U,s\}+U'(s)^2 R(U(s)),\qquad
 R(u)=\frac1{2u^2}+\frac4{9(u+27)^2}-\frac4{9u(u+27)}.                 \tag{3}
```

For the full product this is identically zero after removing the singularities in the formula. To verify the coefficients, a local inverse $s=s(u)$ of the full uniformizer has Möbius monodromy, so $\{s,u\}$ is single valued. Its only singularities are the two cusps $u=0,\infty$ and the order-three point $u=-27$. At a finite cusp the inverse is Möbius-equivalent to the logarithm of a parameter with simple zero, giving double-pole coefficient $1/2$. At the elliptic point the inverse is analytic in $(u+27)^{1/3}$ with nonzero linear coefficient. Its Schwarzian has double-pole coefficient $(1-1/9)/2=4/9$. At infinity $\{s,u\}=1/(2u^2)+O(u^{-3})$ since $q=u^{-1}+O(u^{-2})$. These conditions uniquely give the rational function $R$, including the cross term. The chain rule for the Schwarzian yields (3) with zero right side for the full product. [Signature and coordinate of $X_0(3)$, Maier](https://arxiv.org/pdf/math/0611041)

If $S_t$ is finite, at any point $s_1$ above $U(s_1)=-27$ one has $U'(s_1)\ne0$. Its Schwarzian is regular there and $\mathcal D$ has principal term $4/(9(s-s_1)^2)$. Thus the defect has a fixed double-pole coefficient however late the first omission. It is locally nonintegrable in absolute value for planar area at each such point. Even the three roots in (2) suffice for this distinction in one fixed disk. A proof of regularity of the defect throughout that disk from independent information on the minimizing scores would exclude sufficiently late omissions. The arithmetic and differential calculations above do not supply that regularity.
