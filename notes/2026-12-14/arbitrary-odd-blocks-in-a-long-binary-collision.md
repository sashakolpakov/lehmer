# Arbitrary odd blocks in a long binary collision

Let $A,B$ be nonconstant integer polynomials with nonzero constant terms, and let $A(1),B(1),c$ be odd integers. Put
```math
 W(T)=A(T)+cT^s+T^m B(T),\qquad
 \deg A\lt s\lt m,\qquad D=\max(\deg A,\deg B),\quad
 L=\max(\|A\|_1,\|B\|_1,|c|).
```
Assume $B(T)\ne T^{2s-m}A(1/T)$. There are effective bounds depending only on $D,L$ on the degree of every nontorsion reciprocal irreducible factor of $W$, and on the shift $m$ at which any such factor can occur without dividing an end block. They hold at every middle position, for arbitrary numbers of occupied sites and arbitrary root multiplicities in the blocks. For a central sign the same conclusions hold if, at either $e=1$ or $e=-1$, the pair $(A(e),B(e))$ is nonzero and the two absolute values differ by an amount other than one.

One consequence allows the block widths to tend to infinity. For signed blocks and a central sign, if $m/[D\log^8(2m)]\to\infty$, then eventually **every nontorsion reciprocal factor divides an end block**. In particular $D\le m^{1-\epsilon}$ suffices for any fixed $\epsilon>0$. At an eligible prime-field root where both blocks are nonzero, a qualifying relation within the logarithmic exponent budget gives a uniform binary growth rate of at least $(1-\theta^{-2})/2$, where $\theta>1$ solves $\theta^3=\theta+1$. The finite-prime test and a family showing why its coefficient conditions matter appear below.

## Why the only possible slope is one half

Write $A^-(T)=A(T^{-1})$ and similarly for $B$. At a reciprocal factor root $x$, the two original equations at $x,x^{-1}$ imply that $U=x^s,V=x^m$ satisfy $A+cU+BV=0$ and $A^-+c/U+B^-/V=0$, with the coefficients evaluated at $x$. Eliminating $U$ gives
```math
      G(V)=A^- B V^2+(AA^-+BB^--c^2)V+AB^-=0.
```
Over $K=\mathbb Q(T)$ its discriminant at $T=1$ is congruent to $5\pmod 8$ because each of the three odd squares is one modulo eight. Thus $G$ is irreducible: a rational-function square regular and nonzero at one specializes to a rational square. Work in the quadratic field $E=K(V)$ and put $U=-(A+BV)/c$. Both $U,V$ have degree two and
```math
                N(U)=A/A^-,\qquad N(V)=AB^-/(A^- B).
```
The second formula is the product of the quadratic roots; for the first multiply $A+BV$ by its quadratic conjugate and use the sum and product of those roots. The original inverse equation also holds in $E$ by $G(V)=0$.

For coprime $0\le P\le Q$, $Q\ge1$, let $r=Qs-Pm$. We prove that
```math
                          U^Q=T^r V^P                                \tag{1}
```
cannot hold in $E$. At either endpoint $Q=1$, the equation combined with $cU=-(A+BV)$ would give a nonzero linear or constant equation for $V$. In the interior, choose integers $a,b$ with $Qa-Pb=r$. The two normalized elements $T^{-a}U,T^{-b}V$ satisfy the same power identity without the monomial. Bézout yields $Z\in E^\times$ with
```math
                    U=T^a Z^P,\qquad V=T^b Z^Q .
```
Let a prime denote the nontrivial automorphism of $E/K$, and set $w=Z/Z'$, $t=w+w^{-1}\in K$. We have $w^Q\ne1$ since $V$ is quadratic. Subtract the conjugate of $A+cU+BV=0$ multiplied by $w^Q$ from the original equation. Substitution gives
```math
 A=-cU\frac{w^{Q-P}-1}{w^Q-1},\qquad
 BV=-cU\,w^{Q-P}\frac{w^P-1}{w^Q-1}.
```
Define $C_j$ by $C_j(w+w^{-1})=w^j+w^{-j}$; these are polynomials by the usual order-two recurrence. Taking norms of the last two equations gives
```math
 AA^-=c^2\frac{2-C_{Q-P}(t)}{2-C_Q(t)},\qquad
 BB^-=c^2\frac{2-C_P(t)}{2-C_Q(t)}.                                  \tag{2}
```
In particular $t$ is nonconstant because $AA^-$ has nonzero extreme coefficients at exponents $\pm\deg A$.

The involution $T\mapsto T^{-1}$ extends to $E$ by $V\mapsto V^{-1}$: replacing $T$ by $T^{-1}$ in $G$ reverses its three coefficients. It takes $U$ to $U^{-1}$ by the inverse equation. It commutes with quadratic conjugation, since conjugating the latter by the involution again gives the unique nonidentity automorphism fixing $K$. Using the Bézout expression for $Z$ as a product of integral powers of $T^{-a}U$ and $T^{-b}V$ shows that the involution takes $Z$ to $Z^{-1}$. Consequently it fixes $t$ and the rational map $t(T)$ takes the same value at $0$ and $\infty$ on the projective line.

For every nonidentity $`Q`$th root of unity $\zeta$, the value $v=\zeta+\zeta^{-1}$ is a pole of $(2-C_P)/(2-C_Q)$, since $\zeta^P\ne1$. By (2) and surjectivity of $t$, its nonempty inverse image lies in $`\{0,\infty\}`$, the poles of $BB^-$. Since $t(0)=t(\infty)$, all of these $v$ must coincide. There are $\lfloor Q/2\rfloor$ distinct values, so $Q\le3$.

At $Q=3,P=1$, the formulas $2-C_3(t)=(2-t)(t+1)^2$ and $2-C_2(t)=(2-t)(t+2)$ give
```math
                 BB^-=J^2,\qquad AA^-=J(J+c),\qquad J=c/(t+1).
```
For $P=2$ interchange the packets. At $T=1$, $J$ is regular and $J(1)=\pm B(1)$ in the first case. Thus $A(1)^2=J(1)(J(1)+c)$ would be even, impossible. This also describes the cubic obstruction if irreducibility of $G$ is checked in some other way: for $c=\pm1$ and $A(1)B(1)\ne0$, a product of two consecutive nonzero integers cannot be a nonzero square.

It remains only to consider $Q=2,P=1$. Then $V=T^{-r}U^2$. The equations at $T,T^{-1}$ give two quadratics in $U$,
```math
             A+cU+T^{-r}B U^2=0,\qquad T^r B^-+cU+A^-U^2=0 .
```
Both are multiples of the same minimal polynomial. Their middle coefficients are equal and nonzero, so they coincide. This forces $B=T^r A^-$, precisely the excluded reflection. This proves the assertion about (1).

## Explicit degree and shift bounds

For a reciprocal factor of degree $d$, take the Laurent resultant in $V$ of $G$ and $[-(A+BV)]^Q-c^Q T^rV^P$. It vanishes at every root of the factor and is nonzero over $K$ by the preceding proof. The coefficients of $G$ have exponents in $[-D,D]$, those of the second input in $[\min(0,r),\max(QD,r)]$. The determinant terms use at most $Q$ coefficients of $G$ and two from the other polynomial. This proves for every such rational approximation
```math
                          d\le4QD+2|Qs-Pm|.
```
For $m\ge2D$, Dirichlet approximation through denominator $\lfloor\sqrt{m/(2D)}\rfloor$ gives $d\le4\sqrt{2mD}$. Indeed one may allow error $m/(1+\lfloor\sqrt{m/(2D)}\rfloor)$ for $|Qs-Pm|$, and reducing the fraction only decreases either bound. The displayed square-root bound is strict since this error bound is strictly less than $\sqrt{2mD}$. [Finite resultant degree argument](a-finite-degree-cutoff-for-three-block-relations-with-odd-coefficient-sums.md#an-effective-degree-cutoff-for-every-middle-position)

For a nontorsion root $x$ of the factor put $H=d h(x)=\ln M(x)$, with $h$ the absolute logarithmic height. If neither packet vanishes at $x$, all their inverted evaluations are nonzero as well. The three Laurent coefficients of $G$ have exponents in $[-D,D]$ and coefficient one-norms at most $3L^2$. Their projective logarithmic height at $x$ is at most $2D h(x)+\ln(3L^2)$ by shifting exponents into $[0,2D]$ and comparing coefficients place by place. The quadratic root bound costs an additional $\ln2$ at the archimedean places, using the product formula for the nonzero leading coefficient. Thus
```math
                  (m-2D) h(x)\le \ln(6L^2).
```
Write $K_0=\ln(6L^2)$. For $m\ge4D$ the two inequalities imply
```math
              H<8\sqrt2 K_0\sqrt{D/m},\qquad H<64D K_0/d.          \tag{3}
```
Use Voutier's $H>\tfrac14(\ln\ln d/\ln d)^3$ for $d\ge3$. At degree one a nontorsion rational number has $H\ge\ln2$. In degree two a nonunit has $H\ge\ln2$, while a reciprocal quadratic unit of infinite order has integral trace of absolute value at least three. [Voutier, main theorem](https://arxiv.org/abs/1211.3110)

Here are two numerical ways to use (3).

* Let $N$ be the first integer at least $\max(21,5D)$ with $N/(\ln N)^3>256DK_0$. Every nontorsion reciprocal factor has degree less than $N$. Indeed $d\le D$ for a factor of an end, and $d<5D$ if $m<4D$. Otherwise use the second inequality in (3), $\ln\ln d>1$ for $d\ge21$, and monotonicity of $d/(\ln d)^3$. Define
```math
       v_n=\min\left(\frac{\ln2}{4},\ \min_{3\le j\le n}\frac14
                     \left(\frac{\ln\ln j}{\ln j}\right)^3\right),
```
omitting an empty inner minimum. Then $h(x)\ge v_N/N$ on the candidate degrees. At every $m>2D+N K_0/v_N$ any nontorsion reciprocal factor must divide an end, simultaneously for all placements of $s$.
* For just one host, it is enough that $m\ge4D$ and
```math
                      m\ge128D (K_0/v_{m+D})^2 .                     \tag{4}
```
Since $d\le m+D$, this contradicts the first inequality in (3) for a factor outside the ends. As $v_n\gg1/\ln^3(2n)$ and $L\le D+1$ for signed blocks with a central sign, the stated unbounded-width consequence follows.

For instance take $B=1+T+T^3$ and $A=\prod_{j=0}^{k-1}(1+T^{4^j}+T^{2\cdot4^j})$ with $k\ge2$. Each of the $3^k$ terms of $A$ has coefficient one by uniqueness of its base-four digit expansion, and $\Phi_3$ divides each of its $k$ factors since $4^j\equiv1\pmod3$. Both coefficient sums are odd. Their different spans exclude the indicated reflection for every placement. With $c=-1$ these are signed relations to which (4) applies even as the number of sites and the multiplicity of a packet root tend to infinity.

## Binary sums at the actual prime

Let $p$ be sufficiently large, $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, and suppose $y\in\mathbb F_p^\times$ has order at least $\lceil\log_2 p\rceil$. Write $S_a(y)$ for the sums of all subsets of its first $a$ powers. Assume the blocks are signed, $c=\pm1$, $m+\deg B\le\ln p$, $W(y)=0$, and $A(y)B(y)\ne0$. If either shift cutoff above applies, then
```math
              \frac{\ln |S_a(y)|}{a}\ge\frac{1-\theta^{-2}}2,
             \qquad \theta^3=\theta+1,\quad\theta>1.                 \tag{5}
```
Indeed a smaller rate gives an ordinary binary collision at width $a$. A monic irreducible factor of its trimmed signed difference selects a nontorsion unit $x$ of degree $d<a$ reducing to $y$. The factor has measure at most $\sqrt a$ by Jensen and Parseval, and the norm bound $a^a(\sqrt a)^a<p$ identifies the binary partition at $x$ and $y$. A cyclotomic label of degree below $a$ would give order at most $2a^2<\lceil\log_2 p\rceil$. The all-width binary Gram inequality gives $(1-e^{-2H})/2\le(\ln |S_a(y)|)/a$, hence $H<\ln\theta$. By Smyth the factor is reciprocal. [Natural-width transfer](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies) · [Binary Gram inequality](counting-common-refinements-of-binary-sums-at-prime-roots.md#passing-from-a-joined-reading-to-a-product-polynomial) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

The norm of $W(x)$ has magnitude at most $(1+\lfloor\ln p\rfloor)^a\exp((\ln p)H)<p$ for all sufficiently large $p$, uniformly in the packets: $a\ln(1+\ln p)=o(\ln p)$ and $\ln\theta<1$. Reduction forces $W(x)=0$ while $A(y)B(y)\ne0$ ensures that neither end vanishes at $x$. This contradicts the shift cutoff. The permitted exponent span here can exceed the natural binary width, and (5) imposes no condition on the least cost of another relation at $y$.

## A test for arbitrary packet parities

The degree and shift cutoffs above also apply under the following simple condition for a central sign $c=\pm1$. For at least one $`e\in\{1,-1\}`$, set $a=A(e),\ b=B(e)$ and check
```math
                  (a,b)\ne(0,0),\qquad \big||a|-|b|\big|\ne1.        \tag{6}
```
The same excluded reflection and other hypotheses remain in force. This includes odd sums and also many pairs with different parities. For example, $a=2,b=5$ suffices irrespective of the packet widths, number of sites, and multiplicities.

Here is an exact Laurent-polynomial test which also treats an arbitrary nonzero integer $c$. Put $X=AA^-$, $Y=BB^-$ and $v=T+T^{-1}$. These two Laurent polynomials are polynomials in $v$. Form
```math
                  \Delta=(X+Y-c^2)^2-4XY .
```
Assume $\Delta$ is not of the form $(v^2-4)J(v)^2$ for a polynomial $J\in\mathbb Q[v]$, including $J=0$. Then the cutoffs hold unless the reflected case applies or one of the following **two exact placements and identities** occurs, where $D_A=\deg A,\ D_B=\deg B$:
```math
 \begin{array}{c|c}
    2(3s-m)=2D_A+D_B &(X-Y)^2=c^2Y
    \\ 2(3s-2m)=D_A+2D_B &(X-Y)^2=c^2X .
 \end{array}                                                        \tag{7}
```
Each row requires both equalities. Thus for fixed $A,B,m$ there are at most two additional middle positions to check.

To prove the test, if $G$ is irreducible, the proof of (2) applies. If it splits, its discriminant has a rational square root $S$. All poles of $S$ lie at zero and infinity, so $S$ is a Laurent polynomial and $S^-=\pm S$. An antisymmetric Laurent polynomial is $(T-T^{-1})J(T+T^{-1})$ for a rational polynomial $J$, by subtracting its opposite powers in pairs. The hypothesis on $\Delta$ therefore gives $S^-=S$ and $S\ne0$. Write $V_+,V_-$ for the two rational roots. The quadratic formula and the product of the roots give
```math
             V_+(1/T)=1/V_-(T),\qquad U_+(1/T)=1/U_-(T),
```
and likewise with the signs reversed, using the inverse equation for $U$. A symbolic identity (1) on one branch now implies the same identity on the other by inversion. Both linear endpoint tests still hold, since a nonzero linear polynomial cannot vanish at two distinct roots.

In the interior perform the identical Bézout construction on both branches, writing $Z_+,Z_-$ for the resulting functions and $w=Z_+/Z_-$. Take the product over both branches in place of the quadratic norm. The products of $U_+,U_-$ and $V_+,V_-$ are the same expressions as before, and this proves (2). Inversion takes $Z_+$ to $Z_-^{-1}$, so it fixes $w$ and therefore fixes $t=w+w^{-1}$. The pole argument again gives $Q\le3$. At $Q=2$, the two quadratics compared above share the two distinct roots $U_+,U_-$, which forces the same reflection. At $Q=3$, eliminating $J$ from the square identities following (2) gives the appropriate Laurent identity in (7). The norms of (1) also give
```math
                (A/A^-)^{Q-P}(B/B^-)^P=T^{2r}.
```
Taking orders at zero gives $2r=(Q-P)D_A+PD_B$. With $r=Qs-Pm$ this is the indicated placement for $Q=3$. Therefore every resultant used for (3) is nonzero outside the listed alternatives, giving both cutoffs also in this setting.

For (6), at a fixed point $e=\pm1$ one has $\Delta(e)=((a-b)^2-1)((a+b)^2-1)$. The second condition in (6) is exactly $\Delta(e)\ne0$, so an antisymmetric square is excluded. In the first row of (7), (2) would require $a^2=j(j+c)$ and $j=\pm b$ integral. A product of consecutive integers can be a square only if the product is zero: in the positive case the two neighboring positive magnitudes would be coprime squares. Thus $a=0$ and $|b|\le1$. The second row would give the swapped conditions. Both alternatives violate (6). More generally, the Laurent identities alone can be checked at either fixed point; the tests for the two rows need not use the same point.

## What can survive at a degenerate endpoint

Dropping one odd-sum condition without a replacement really can leave factors of unbounded degree at arbitrarily long shifts, even for fixed signed packets of widths three and four. Take
```math
         P=T^3-T-1,\qquad Q=1-T^2-T^3=T^3P(1/T).
```
The identity $-TP+(1-T)Q=1$ gives for each $k\ge5$
```math
       \frac{(T^kP-Q)((1-T)T^k+T)}{T}
                =-Q-T^{k-1}+T^{2k-1}(1-T)P .                        \tag{8}
```
The ends are $A=-Q=-1+T^2+T^3$ and $B=(1-T)P=-1+T^2+T^3-T^4$. Their sums are one and zero; at both $e=\pm1$ their absolute values differ by one. Their degrees exclude reflection at every shift.

The cubic $P$ has one real root $\theta>1$. Its other two roots are conjugate of modulus $\theta^{-1/2}<1$, by the negative discriminant and the unit norm. For $0<u<1$, on the unit circle one has $|uQ|<|T^kP|$. Rouché's theorem gives exactly one exterior root of $T^kP-uQ$. Passing to $u=1$ leaves at most one exterior root. For all large $k$, Rouché on any sufficiently small fixed circle around $\theta$, lying outside the unit disk, gives one root there of $T^kP-Q$. This unique exterior root $\lambda_k$ is real, tends to $\theta$, and differs from $\theta$ since $P,Q$ are coprime. Its minimal polynomial is a unit polynomial and has an interior conjugate by the unit norm. The ambient polynomial is reciprocal up to sign. The reciprocal of that interior conjugate must therefore be the sole exterior root $\lambda_k$ itself, so the minimal polynomial is reciprocal. Its Mahler measure is $\lambda_k$. Its degree tends to infinity, since at bounded degree and bounded measure only finitely many monic integer polynomials occur, and $\theta$ is never attained. Neither $A$ nor $B$ vanishes at $\lambda_k$ for all sufficiently large $k$.

At $k=8$ the same example gives exactly
```math
       T^8P-Q=(T-1)(T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1).
```
Thus the finite-degree conclusion can fail at a single degenerate fixed-point pattern. This family concerns the limit of the degree cutoff; its exterior roots tend to the plastic number.
