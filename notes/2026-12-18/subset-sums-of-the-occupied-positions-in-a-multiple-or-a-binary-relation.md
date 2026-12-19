# Subset sums of the occupied positions in a multiple or a binary relation

The positions of the nonzero coefficients of an integer polynomial form a set of integers. Use those integers as the summands, with no powers taken. A small log measure forces exponentially many subset sums of these positions, even when the polynomial has extra factors. For binary collisions of bounded span relative to the marked degree at the original prime multiplier we obtain a related estimate without assuming the collision polynomial has small measure.

## The results

For a nonempty finite list $S$ in an abelian group put

~~~math
    A(S)=-\ln\max_y\Pr\left(\sum_{i\in S} i B_i=y\right),\qquad
    \Sigma(S)=\left\{\sum_{i\in S} i b_i:\ b_i\in\{0,1\}\right\},
~~~

using independent fair bits and counting repeated labels separately. Then $\ln|\Sigma(S)|\ge A(S)$. For a polynomial $P$ let $S(P)$ be its set of nonzero coefficient positions in $\mathbb Z$ and let $m(P)$ denote logarithmic Mahler measure. Fix $K\ge1$.

**A multiple with extra factors.** Let $P\ne0$ be integral and vanish at a nontorsion algebraic unit $\alpha$ of degree $d$. Suppose its exponent span, the difference of the largest and smallest positions, is at most $Kd$. For $h=m(P)>0$ sufficiently small in terms of $K$,

~~~math
                   \boxed{\displaystyle A(S(P))\gg_K h^{-1/3}.}         \tag{1}
~~~

Thus $|\Sigma(S(P))|\ge \exp(c_K h^{-1/3})$. This allows arbitrary cyclotomic factors, repeated factors and additional nontorsion factors within the span bound. The assumption on $h$ refers to the entire polynomial.

**Binary collisions at the original multiplier.** Let $p$ be a sufficiently large prime, $n=\lceil\log_2 p\rceil$, and $x$ have order at least $n$ modulo $p$. Write

~~~math
               g=\frac1n\ln|\Sigma(1,x,\ldots,x^{n-1})|
~~~

in the additive group of the prime field. For $g$ sufficiently small in terms of $K$, there is a single marked nontorsion algebraic unit of degree $d\ll ng$ and log measure at most $2g$, with minimal polynomial vanishing at $x$ modulo $p$. For **every** nonzero signed polynomial $P$ of width $n$ vanishing at $x$ modulo $p$ whose exponent span is at most $Kd$, we have

~~~math
   \boxed{\displaystyle
      A(S(P))\gg_K
      g^{-1/3}\frac{\ln(1/g)}
       {\min\{\ln(n/d),\,\ln(1/g)+\ln\ln(3d)\}} .}                    \tag{2}
~~~

Width $n$ means degree below $n$. Signed means coefficients in $`\{0,1,-1\}`$. The subset sums on the left are again taken in $\mathbb Z$. In particular when $n/d\le g^{-C}$ for fixed $C$ the lower bound is $\gg_{K,C}g^{-1/3}$. No constraint on the other factors or on $m(P)$ is imposed in (2). These estimates leave open a uniform positive lower bound on $g$.

## The size of a simultaneous short arc

For any nonempty finite list $S$ in a finitely generated abelian group, let $\chi$ be a Haar random character with values in $\mathbb R/\mathbb Z$. Write $`\|x\|`$ for distance to the nearest integer. We will use

~~~math
       \boxed{\displaystyle
       \Pr\big(\max_{i\in S}\|\chi(i)\|\le\epsilon\big)
                 \ge \exp\big(-C A(S)\ln(2/\epsilon)\big)}
                  \qquad(0<\epsilon\le1/4).                            \tag{3}
~~~

The constant is absolute and there is no cost in the number of positions.

Let $w$ be the number of sites. The [binary atom and determinant comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives an integer lattice $M$ of relations on the list, of rank $w-k$, satisfying

~~~math
                   k\ln\sqrt2+\ln\det M\le48A(S).
~~~

Write $M_0$ for its saturation in $\mathbb Z^w$, $D=\det M_0$, and let $\pi$ project orthogonally off its span. Then $L=\pi\mathbb Z^w$ is a rank $k$ lattice of determinant $1/D$. Each projection corresponds to at most $[M_0:M]$ distinct group sums.

On $\mathbb R/\mathbb Z$ put $`f(x)=(1-2\|x\|/\epsilon)_+`$. The autocorrelation of $f$ divided by $\int f^2$ is a function $\varphi$ supported on $`\|x\|\le\epsilon`$, with $|\varphi|\le1$. It is the characteristic function of a symmetric integer random variable $Z$ with probabilities $|\widehat f(j)|^2/\int f^2$. Parseval for $f$ and its derivative gives mean zero and variance at most $C/\epsilon^2$. Take $w$ independent copies forming a vector $V$. Then $\mathbb E|\pi V|^2\le Ck/\epsilon^2$.

At least half the mass has projection in the ball of radius $C'\sqrt{k}/\epsilon$. This ball contains at most $D(C''/\epsilon)^k$ points of $L$. Indeed $k$ independent projected coordinate vectors of lengths at most one generate a sublattice. The centered orthogonal box with side lengths their Gram–Schmidt lengths is a fundamental domain up to null sets, by successive rounding from the last vector. It lies in the ball of radius $\sqrt k/2$. Pack translates separately in each coset of this sublattice and use that a ball of radius $R\sqrt k$ in dimension $k$ has volume at most $(C R)^k$ by Gaussian integration. For $k=0$ the count is one.

Consequently at least half the mass of the group sum with digits $V$ is supported on at most $(\det M)(C''/\epsilon)^k$ values. Its collision probability is at least the reciprocal of four times this number by Cauchy–Schwarz. By character orthogonality that probability is the integral of $\prod_{i\in S}|\varphi(\chi(i))|^2$, at most the probability in (3). This proves (3), absorbing the factor four since any nonzero site gives $A(S)\ge\ln2$. The all-zero list satisfies (3) directly.

For a set $S$ of integers, suppose that for each integer $1\le q\le J$,

~~~math
               \max_{i\in S}\|(i-i_0)q/d\|>\delta,
                        \qquad i_0=\min S .                            \tag{4}
~~~

Here $0<\delta\le1/4$. The translates by $q/d$, $0\le q\le J$, of the event in (3) with $\epsilon=\delta/4$ are disjoint. A point in two translates would first bound all the differences of the character values on $i$ by $2\epsilon$, and then those on $i-i_0$ by $4\epsilon$. Hence

~~~math
                A(S)\gg \frac{\ln(1+J)}{\ln(2/\delta)}.                \tag{5}
~~~

## Two ways to force the arc exclusion

Let $P$ be any nonzero integer polynomial vanishing at the unit $\alpha$ above, of exponent span at most $Kd$. Write $Q$ for the minimal polynomial of $\alpha$. In either of the following two cases we prove (4) for $S=S(P)$, with constants $c_K,\eta_K>0$ and $h$ sufficiently small.

~~~math
 \begin{array}{c|c|c}
 \text{Hypothesis}&\delta& J\\ \hline
 m(P)\le h
       & \eta_K
       &\lfloor\exp(c_K h^{-1/3})\rfloor
 \\ A(1,\alpha,\ldots,\alpha^{N-1})\le Nh
       & \eta_K\,d/N
       &\lfloor\exp(c_K h^{-1/3}\ln(1/h))\rfloor
 \end{array}                                                          \tag{6}
~~~

The second row uses the additive group of $\mathbb Q(\alpha)$ and allows arbitrary $m(P)$. There $d/N\le h/\ln2$, since the first $\min(d,N)$ powers are rationally independent. The first row and (5) prove (1).

Remove the initial monomial of $P$. Suppose contrary to (4) that all its remaining positions $i$ admit integers $j_i$ with $|j_i-\theta i|\le\delta$, $\theta=q/d$, $1\le q\le J$. Lift $X^i$ to $X^iY^{j_i}$. Select a primitive irreducible integral factor $F(X,Y)$ of the lifted polynomial such that $Q$ divides $F_0=F(X,1)$. Such a factor exists by specialization. The width of the linear form $j-\theta i$ on the exponent support adds in a product, as both extreme parts multiply. All factors have nonzero constant coefficient and width at most $2\delta$. Hence

~~~math
      |j-\theta i|\le 2\delta\ \text{on }F,\qquad
      d\le D=\deg F_0=\deg_X F\le Kd,\qquad
      1\le b=\deg_Y F\le\theta Kd+2\delta .
~~~

Here the terms of each factor have distinct $X$-exponents. The lower bound on $b$ uses $\theta d\ge1$.

### Which relations in the strip lift to multiples

Let an integral polynomial $W(X,Y)$ have $X$-degree below $v$ and support in $|j-\theta i|\le\tau$, with $\tau=1/(64K)$. If $Q\mid W(X,1)$ and $\delta v\le d/32$ then

~~~math
                              F\mid W .                                \tag{7}
~~~

Indeed, for $W\ne0$ the $Y$-resultant is divisible by $Q$. If nonzero, the difference of its largest and smallest $X$-exponents is at most

~~~math
           2(2\delta\deg_Y W+\tau b)/\theta
             \le 4\delta v+2\tau Kd+8\tau\delta d\lt d.
~~~

In a resultant term the sum of the $Y$-indices is $b\deg_Y W$, giving this bound as in the [strip resultant argument (7)](a-short-arc-exclusion-for-the-occupied-coefficient-positions.md#a-shift-lattice-supported-in-a-strip). Since $Q(0)\ne0$ this is impossible. Irreducibility over $\mathbb Q(X)$ and primitivity give (7) over the integers for integral $W$.

Write $`\Omega_v=\{0\le i\lt v:\|i\theta\|\le\tau\}`$. There are $\gg_K v$ such indices by counting pairs of the $v$ points in the same interval of a partition into $\lceil1/\tau\rceil$ equal intervals and taking absolute index differences. Lifting each retained position $i$ using the nearest integer $j$ to $i\theta$ is isometric in coefficient norm. By (7) any rank $r$ integral lattice of relations at $\alpha$ on $\Omega_v$ has log determinant at least $r m(F)$. Indeed the lifted vectors are $F$ times integral cofactors. An echelon basis of cofactors in lexicographic order keeps its integral leading coefficients under Gram–Schmidt on the products, and Jensen and Parseval give residual lengths at least $\exp m(F)$.

In the second row of (6) take $v=N$. The negative log peak on the mask is at most $Nh$, since adding independent bits cannot increase the peak. By the binary atom comparison used in (3),

~~~math
           |\Omega_N|\min(\ln\sqrt2,m(F))\le 48 Nh .
~~~

Consequently $m(F)\ll_K h$ in this row. For either $F$ or $F+ZG$ with an extra variable $Z$ and $G$ supported in the same strip as $F$, specialization $Y=1$ increases log measure by at most $4\delta\ln2$. In fact substitute $X=z^q$, $Y=z^{-d}y$ and then set $y=z^d$. The $z$-exponents have range at most $4\delta d$ before the last substitution, so the [circle preimage comparison](a-short-arc-exclusion-for-the-occupied-coefficient-positions.md#a-derivative-in-a-rational-direction) applies. Hence $m(F_0)\ll_K h$ as well. In the first row of (6) this last estimate follows directly since $F_0$ divides $P$ over the integers.

### Cancelling the additional common factors

Set $G=Y\partial_Y F$, $G_0=G(X,1)$. Then $Q\nmid G_0$. Otherwise (7) applied with $v=D+1$ would give $F\mid G$, impossible since $G\ne0$, its partial degrees do not exceed those of $F$, and $G$ has zero constant coefficient. Choose $\eta_K$ small enough for $2\delta\le\tau$ and $\delta(D+1)\le d/32$ throughout.

For small $h$, $m(F_0)\ll_K h$ implies that both end coefficients of $F_0$ are units. Cancel the full common divisor from $G_0/F_0$, writing it as $R/B$ with $B$ monic. Then

~~~math
 \begin{gathered}
        Q\mid B,\qquad d\le d'=\deg B\le Kd,\qquad
        m(B)\ll_K h,
        \\ R\in\mathbb Z[X],\qquad (R,B)=1,\qquad \deg R\le Kd .
 \end{gathered}                                                       \tag{8}
~~~

It is important to use $B$ as the denominator in the next estimate. Removing the other factors without cancelling them against the numerator could change the size of the ratio.

### The common lower bound

Write $D_B(v)$ for the log volume of $v$ shifts of $B$ and $E_B(v)=D_B(v)-v m(B)$. Set $U=h^{-1/3}$. Take $T=A_K$ a sufficiently large fixed constant in the first row, and $T=1/h$ in the second. Put $n_0=\lfloor Td'\rfloor$ and $B_0=E_B(n_0)/d'$. We claim that

~~~math
              B_0\gg_K U\ln T,\qquad
              \int w\ln|G_0/F_0|\gg_K B_0                             \tag{9}
~~~

for a probability density $w\le2T$ on the unit circle.

Indeed the [fourth root determinant estimate (2)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) applies to the whole multiple $B$ at $v=\lfloor c'_K d U^4\ln U\rfloor$. Subtracting $v m(B)+d'$ gives $E_B(v)\gg_K d U\ln U$ for $c'_K$ sufficiently small, since the positive term scales as $(c'_K)^{1/4}$ and the subtraction as $c'_K$. The [width comparison (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) from $n_0$ to $v$ proves the first assertion of (9).

Now use the [optimizing density estimate (3)–(4)](negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density). Its proof after the determinant lower bound only needs a monic integral denominator and coprimality. Explicitly, the optimizing density $\nu$ of mass $d'$ has energy $E\gg d' B_0$ and mean correction $\bar h\ll E/(n_0\ln T)$. The nonzero resultant gives

~~~math
       \int \nu\ln|R/B|\ge E-(d'+\deg R)(m(B)+\bar h).
~~~

This is at least $E/2$ for $T$ sufficiently large in terms of $K$ and $h$ small. Take $w=\nu/d'$.

### Controlling the upper bound

In the first row it remains to bound $m(F)$. Take $M=\lceil C T\rceil$, $v=Md'$ with $C$ a large constant depending on $K$. Reduce $\eta_K$ so $\delta v\le d/32$. Intersect the lattice of integral multiples of $B$ below degree $v$ with the coordinate space on $\Omega_v$. Its rank is at least $|\Omega_v|-d'\gg_K v$ for large enough $C$. Its log covolume is at most $D_B(v-d')$ by projection onto the omitted coordinates, whose image is integral. Every retained vector is a relation at $\alpha$ since $Q\mid B$. The log determinant bound after (7), followed by the width comparison from $n_0$ to $v$, now gives

~~~math
                 m(F)\ll_K h+\frac{(1+\ln C)B_0}{CT}.                  \tag{10}
~~~

The implied constant is independent of $C$. In the second row we already have $m(F)\ll_K h$.

Finally apply the [directional derivative and circle preimage bounds (9)–(10)](a-short-arc-exclusion-for-the-occupied-coefficient-positions.md#a-derivative-in-a-rational-direction) to $F,G$ with multiplier $j$. Namely $\int_{\mathbb T^2}|G/F|^{1/2}\ll\sqrt b$, and for $Z=T^2 b$,

~~~math
        \int\ln^+|G_0/(ZF_0)|\le m(F)-m(F_0)+O(1/T+\delta).
~~~

This calculation concerns the two polynomials $F,G$ before cancelling common factors. Using $b\le Kq+2\delta$ and (9) yields

~~~math
              c''_K B_0\le \ln q+O_K(\ln T+1+T m(F)+T\delta).
~~~

In the first row (10) permits absorption of the term involving $B_0$ by fixing $C$ large enough. The remaining terms except $\ln q$ are $o(B_0)$. In the second row $T h=1$, $T\delta\ll1$ and $\ln T=o(B_0)$ so the same conclusion follows. We get $\ln q\gg_K U\ln T$, contradicting $q\le J$ for sufficiently small $c_K$. This proves (6).

## Returning to one original prime multiplier

For the multiplier of (2), take the marked $\alpha$ of the [full-width transfer (1) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width). It has degree $d\ll ng$, log measure at most $2g$ and

~~~math
            A(1,\alpha,\ldots,\alpha^{n-1})\le 2ng .
~~~

Every signed collision with at most $\exp(c/g)$ occupied positions vanishes at this same $\alpha$. If $P$ has more positions, $|\Sigma(S(P))|\ge |S(P)|$ by the singleton subsets. Thus $A(S(P))\gg 1/g$ by the binary atom comparison, which suffices for (2).

For the remaining $P$ use the second row of (6) with

~~~math
             N=\min(n,\lceil d\ln(3d/g)/g\rceil).
~~~

We have $A(1,\alpha,\ldots,\alpha^{N-1})\ll Ng$ in both cases. For the shorter choice, counting endpoints in boxes of side $1/4$ over the real and imaginary parts of one embedding per archimedean place gives log support at most

~~~math
                       d\ln(CN)+N\ln M(\alpha).
~~~

Indeed two distinct endpoints in the same box would have a nonzero algebraic integer difference with every conjugate of modulus less than one. Each conjugate of an endpoint lies in a disk of radius $N\max(1,|\sigma\alpha|)^N$, giving the claimed count. Now $d\ln(CN)\ll Ng$ by the displayed choice of the shorter width.

Take $h$ a sufficiently large fixed multiple of $g$. Then $\ln(N/d)$ is bounded above by a constant times the denominator in (2), and $N/d\gg1/g$. Apply (5) with the second row of (6) to prove (2). The auxiliary width $N$ only appears in the proof. The signed collisions in the conclusion are measured at the original multiplier and width.
