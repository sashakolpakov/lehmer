# A level-eight modular function for the dyadic first drop

The dyadic minimum has a parity generating function over the field of two elements. It has a characteristic-zero modular lift at **one fixed level in both possible outcomes**. Its values at two specified cusps distinguish the outcomes. A first drop also determines the exact least weight of any odd-level holomorphic form giving its parity coefficients. The ordinary series $\sum_{n\ge1}G_nq^n$ itself has an obstruction to meromorphic modularity at every finite index. [Ordinary integer score series](why-the-integer-score-series-has-no-meromorphic-modular-model.md)

## The dyadic coefficients

Let $G_n$ be the minimum of $2^{\deg P}\|P^{[n]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[n]}$ has as roots the $n$th powers of all roots of $P$, with multiplicity, and the one-norm sums the absolute coefficient values. Write $T_n$ for the score of the degree-ten polynomial $P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. Put

~~~math
 c_h=(G_{64\cdot 2^h}/1024)\bmod 2,\qquad
 X(q)=\sum_{u\ge1,\ u\ {\rm odd}} q^{u^2},\qquad
 B(q)=\sum_{h\ge0} c_h X(q)^{2^h}\quad\text{in }\mathbb F_2[[q]] .
~~~

Thus the coefficient at $2^h$ is the actual parity $c_h$. More generally the coefficient at $2^h v$ for $v$ odd is $c_h$ if $v$ is a square and zero otherwise. This extension of the dyadic coefficients by odd squares is part of the definition.

Write $J$ for the first $h$ at which $G_{64\cdot 2^h}<T_{64\cdot 2^h}$, allowing $J=\infty$. Then $c_h=1$ precisely for $h<J$. Indeed, the degree-ten score divided by $1024$ is odd at every power of two. Its parity is the resultant with $X^{64\cdot2^h}-1$ modulo two, and the roots of $P_0$ modulo two have order 31. Every strict improvement has winning degree at least 56, giving divisibility by $2^{56}$, and doubling preserves a strict improvement. The established initial values give $J\ge3$. A finite $J$ is equivalent to some nontorsion unit having measure less than $M(P_0)$. [Dyadic score and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Order 31 of the roots modulo two](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

## A fixed modular curve and two cusp values

Use $q=e^{2\pi iz}$, $\theta(z)=\sum_{n\in\mathbb Z} q^{n^2}$ and put

~~~math
 V=\frac{\theta(z)-\theta(2z)}{2\theta(z)},\qquad W=V(1-V).
~~~

The series $V$ and $W$ belong to $q\mathbb Z[[q]]$, each with leading term $q$. The function $V$ is meromorphic on $X_1(8)$. Indeed $\theta(z)^2$ and $\theta(z)\theta(2z)$ are binary quadratic theta series of weight one, on $\Gamma_0(8)$ with characters $\chi_{-4}$ and $\chi_{-8}$ respectively. At the diamond operator $\langle5\rangle$ the characters are $+1$ and $-1$. Hence $V$ goes to $1-V$. The character quotient is quadratic with kernel containing $\Gamma_1(8)$, so $W$ is meromorphic on $X_0(8)$. One representative for the diamond operator is the matrix with rows $(5,3)$ and $(8,5)$. It carries infinity to $5/8$. [Theta series of binary quadratic forms](https://magma.maths.usyd.edu.au/magma/handbook/text/1673) · [Modular curves and cusp expansions](https://www.jmilne.org/math/CourseNotes/MF.pdf)

Let $C_r=\binom{2r}{r}/(r+1)$ be the Catalan numbers. Group their generating function by dyadic intervals of leaf counts, putting

~~~math
 P_h^*(w)=\sum_{1\le m<2^h} C_{m-1}w^m,\qquad
 \mathcal B(z)=\sum_{h\ge0}c_h\left(P_{h+1}^*(W)-P_h^*(W)\right).
 \tag{1}
~~~

The coefficients count ordered full binary trees by their number of leaves. Splitting at the root gives $P=w+P^2$ for their full series $P(w)$, with zero constant term. Hence $P(w)=(1-\sqrt{1-4w})/2$ near zero, and $P(W)=V$ there. Modulo two the equation gives $P(w)=\sum_{h\ge0}w^{2^h}$ by repeated squaring, so the $h$th difference in (1) reduces to $W^{2^h}$. Also

~~~math
 \bar V=\sum_{n\ge1}(q^{n^2}+q^{2n^2}),\qquad
 \bar W=\bar V+\bar V^2=X(q).
~~~

The first equality follows by reducing the numerator after division by two and using $\theta\equiv1\pmod2$. The second follows by cancellation of the even squares. Thus (1) lifts exactly $B(q)$.

The function (1) extends meromorphically to $X_1(8)$ in either case. Its extension and its cusp values are

| First strict improvement | Function on $X_1(8)$ | Value at $\infty$ | Value at $5/8$ |
| --- | --- | ---: | ---: |
| $J=\infty$ | $V$ | $0$ | $1$ |
| $J<\infty$ | $P_J^*(W)$ | $0$ | $0$ |

For finite $J$ this follows by telescoping and $P_J^*(0)=0$. For infinite $J$ it follows from the analytic identity at infinity and then continuation. The evaluation at $5/8$ uses the continued function. Termwise substitution of $W=0$ into the expansion at the other cusp need not give its value there.

Consequently any independent proof that the value at $5/8$ is nonzero, or even that (1) fails to descend to $X_0(8)$, would prove persistence. At infinity the two candidate expansions can agree through arbitrarily long finite prefixes modulo two as $J$ varies. In fact the reduction of $P_J^*(W)$ first differs from $\bar V$ at $q^{2^J}$ with coefficient one. This exhibits the missing arithmetic input despite a common transformation law at fixed level.

## An exact denominator at the cusp of ramification

At the cusp $1/4$ we have $V=1/2$ and $W=1/4$ by the theta calculation below. The actual value $\mathcal B(1/4)$ is rational in both outcomes. It is $1/2$ under persistence. If the first drop is at $J$, its reduced denominator is exactly

~~~math
                         2^{\,2^{J+1}-J-1}.
~~~

Indeed, put $b_m=\binom{2m}{m}/4^m$. Then $C_{m-1}/4^m=(b_{m-1}-b_m)/2$, so for $M=2^J$ the finite lift gives $1-2\mathcal B(1/4)=b_{M-1}$. The exponent of two in $\binom{2k}{k}$ is the sum of the binary digits of $k$, by the factorial valuation formula. At $k=M-1$ this is $J$. Thus $b_{M-1}$ has reduced denominator $2^{2M-2-J}$, exceeding one for $J\ge3$. Subtraction from one keeps its numerator odd, and division by two supplies the remaining factor. In particular

~~~math
          J=\infty
             \quad\Longleftrightarrow\quad
                   2^{11}\mathcal B(1/4)\in\mathbb Z .
~~~

The first possible finite index $J=3$ already gives denominator $2^{12}$. The level-eight transformation law and integrality of the expansion at infinity allow every finite candidate $P_J^*(W)$, so the required bound at $1/4$ would need an additional arithmetic property of the actual minima.

## The boundary slope before taking parities

The same construction accepts the full log scores. Put $a_h=\ln G_{64\cdot2^h}/(64\cdot2^h)$ and $h_*=\inf_P\ln M(P)$. Then $a_h$ decreases to $h_*$ by the dyadic score inequalities. Along the real branch write $4W=1-t^2$ and define, for $0\le t\le1$,

~~~math
 F(t)=\sum_{m\ge1}a_{\lfloor\log_2 m\rfloor}
                   C_{m-1}4^{-m}(1-t^2)^m .
~~~

This series is absolutely convergent even at $t=0$. It uses no threshold and no choice of minimizing polynomial. The branch parameter is $t=1-2V$. The endpoint $t=0$ is also reached at the cusp $1/4$: for $z=1/4+iy$, $\theta(2z)=\sum_n(-1)^n e^{-4\pi yn^2}$ decays exponentially up to a power of $y$ by Poisson summation, while the even and odd terms of $\theta(z)$ have phases $1$ and $i$ and their counts with Gaussian weights are of order $y^{-1/2}$. We first use real $t$ and then prove the same criterion on the vertical approach to this cusp.

For every $0<\eta<1$ we have

~~~math
 \lim_{t\downarrow0}\frac{F(0)-F(t)}{t}=\frac{h_*}{2},\qquad
 F(0)-F(t)=\tfrac12 h_* t+O(t^{1+\eta})
 \quad\Longleftrightarrow\quad
 a_h-h_*=O(2^{-h\eta/2}).                                             \tag{2}
~~~

To prove the limit, replacing the weights by $1$ gives $P((1-t^2)/4)=(1-t)/2$. Hence the nonnegative weights $2C_{m-1}4^{-m}(1-(1-t^2)^m)/t$ sum to one. Their total contribution on any fixed finite prefix tends to zero, so averaging the convergent sequence $a_{\lfloor\log_2 m\rfloor}$ gives $h_*$.

For the rate, subtract the limiting weight $h_*$. The remaining weights are nonnegative and decreasing. The factorial formula and Stirling's bounds give $C_{m-1}4^{-m}\asymp m^{-3/2}$. At $t=2^{-h/2}$ the block $2^{h-1}\le m<2^h$ thus contributes at least a constant times $t(a_h-h_*)$ to the residual difference. This proves necessity. Conversely the asserted estimate on $a_h-h_*$ bounds the residual by a constant times

~~~math
  \sum_{m\ge1} m^{-(3+\eta)/2}\min(1,mt^2)=O(t^{1+\eta})
~~~

by splitting at $m=t^{-2}$. This proves (2).

In particular, an expansion $F(0)-F(t)=c t+O(t^{1+\eta})$ with **any** real $c$ and any fixed $0<\eta<1$ would already give a positive uniform gap. The first limit forces $2c=h_*$. If $h_*=0$, the right side of (2) contradicts the unconditional lower bound $a_h\gg(\ln h/h)^3$ at large $h$. If the infimum is attained, the elementary score bound at the attaining polynomial gives $a_h-h_*=O(2^{-h})$. In that case the residual is even $O(t^2)$ by the same sum bound. For benchmark optimality the required slope is $\ln M(P_0)/2$. Obtaining a power remainder for the unrestricted scores or establishing that slope remains open. [Lower estimate for unrestricted scores](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity)

Both conclusions of (2) hold on the **actual vertical path** $z=1/4+iy$, $y\downarrow0$, with absolute values in the remainder estimate. Write $\theta(z)=A_0+iB_0$ for the positive Gaussian weights of the even and odd integers, respectively, and put $s=\theta(2z)>0$. Jacobi's product identity $\vartheta_3(v)\vartheta_4(v)=\vartheta_4(v^2)^2$ in the nome $v=e^{-2\pi y}$ gives $(A_0+B_0)(A_0-B_0)=s^2$. For $t=s/(A_0+iB_0)$ it follows that

~~~math
 \Re(t^2)=|t|^4,\qquad |4W|^2=|1-t^2|^2=1-|t|^4<1 .
~~~

Thus the defining series converges along the whole path from infinity, with $\Re(t)>0$, and $\arg t\to-\pi/4$. The identity for constant weights still gives $(1-t)/2$. Since $|1-(1-t^2)^m|\le\min(2,m|t|^2)$, splitting the Catalan sum at $m=|t|^{-2}$ bounds the total absolute kernel mass by $O(|t|)$. The finitely many initial terms have mass $O(|t|^2)$, so replacing the scores by their limit incurs $o(|t|)$. This proves the slope formula. The same split gives the upper remainder in (2). For the converse choose a height with $|t|^2=2^{-h}$ by continuity, taking heights tending to zero. On $2^{h-1}\le m<2^h$ we have $m\arg(1-t^2)\in[0.4,1.1]$ for large $h$ because $t^2/|t|^2\to-i$. Thus $\Re(1-(1-t^2)^m)$ is bounded below by a positive constant on this block. It is nonnegative on all the other blocks. The earlier lower bound for the residual now holds for its real part. Poisson summation more precisely gives $s\sim y^{-1/2}e^{-\pi/(16y)}$ and $A_0+iB_0\sim(1+i)/(2\sqrt{2y})$. Thus $t\sim\sqrt2(1-i)e^{-\pi/(16y)}$. The required power saving in $t$ is an exponential improvement at a fixed rational cusp. [Jacobi duplication identity](https://dlmf.nist.gov/20.7.E11)

There is also a sharp limitation on analytic continuation. Write $\Phi(z)=\sum_{m\ge1}a_{\lfloor\log_2m\rfloor}C_{m-1}(z/4)^m$, so $F(t)=\Phi(1-t^2)$. **The unit circle is a natural boundary for $\Phi$ in either outcome.** Indeed, put $H(z)=\sum_{m\ge1}a_{\lfloor\log_2m\rfloor}z^m$. Then

~~~math
 (1-z)H(z)=a_0 z-\sum_{j\ge1}(a_{j-1}-a_j)z^{2^j}.
~~~

Doubling a winner of degree $d$ gives $a_{j-1}-a_j\ge d\ln(2)/(64\cdot2^j)$. Thus the lacunary series has radius one and Hadamard's gap theorem gives a natural boundary. If $\Phi$ continued across any open arc, $H$ would continue across a smaller arc as well. To see this, set $v=4u(1-u)$ and $D=z\,d/dz$. Inside the disk we have

~~~math
 H(z)=4D(2D-1)\int_0^1\frac{\Phi(vz)}{v}\,du .
~~~

The integrand at $v=0$ has a removable singularity. The beta integral gives $4m(2m-1)\int_0^1v^{m-1}du=4^m/C_{m-1}$, proving the identity coefficientwise. In a small neighborhood of an interior point of a continuation arc, the dilated arguments $vz$ stay in the disk or the continuation neighborhood, giving the claimed continuation of the integral. This contradiction proves the boundary assertion. In particular $\Phi$ is transcendental over $\mathbb C(z)$. Its composition with $4W$ cannot be a meromorphic modular function on any congruence subgroup, since on a common finite cover both modular functions would be algebraically dependent. The one-sided error in (2) is still meaningful at this natural boundary. [Hadamard's gap theorem](https://encyclopediaofmath.org/wiki/Hadamard_theorem) · [Function fields of modular curves](https://www.jmilne.org/math/CourseNotes/MF.pdf)

## Approximation along a single sequence approaching a cusp

The unthresholded $F$ above has a quantitative obstruction to approximation at the cusp. No exponent of Hölder continuity is needed. Set $s=|t|$ and $L=\ln(1/s)$. Throughout $|1-t^2|\le1$, $\Re t>0$, one has

~~~math
 \liminf_{t\to0}
   \left(\frac{L}{\ln L}\right)^3
   \Re\!\left(\frac{F(0)-F(t)}{t}\right)\ \ge\ \frac{9}{64}.           \tag{3}
~~~

On the vertical path $z=1/4+iy$ this gives a test using **any fixed meromorphic germ** $A$ in the local parameter $t$, also allowing convergent Puiseux germs on a fixed finite cover. If

~~~math
 \liminf_{y\downarrow0}
 \frac{|F(t(y))-A(t(y))|}
 {|t(y)|\,y^3\bigl(\ln(1/y)\bigr)^3}
       < \frac{576}{\pi^3},
 \qquad\text{then}\qquad \inf_P\ln M(P)>0.                            \tag{4}
~~~

Thus one sequence of heights suffices. A modular function meromorphic at this cusp qualifies as a comparison germ on a common finite cover. In particular an error $o(|t(y)|y^3\ln^3(1/y))$ suffices. Establishing this accuracy from the unrestricted arithmetic scores remains open.

To prove (3), the previously established degree-height estimate gives $a_h\ge(9/(4(\ln2)^3)-o(1))(\ln h/h)^3$. The shift of six in the dyadic index from $2^h$ to $64\cdot2^h$ preserves the constant. Put $H=\lfloor\log_2(L/s^2)\rfloor$ and $b=a_H$. Since $H\sim2L/\ln2$, we have

~~~math
                  b\ge(9/32-o(1))(\ln L/L)^3 .
~~~

Write $w_m=C_{m-1}4^{-m}$ and $z_0=1-t^2$. The difference $F(0)-F(t)$ has kernel $w_m(1-z_0^m)$. In its weights decompose $a=b+(a-b)_+-(b-a)_+$, with $a=a_{\lfloor\log_2m\rfloor}$. The constant contributes exactly $bt/2$ by the Catalan identity on the principal branch. The negative part is supported at $m>L/s^2$ by monotonicity, and $w_m=O(m^{-3/2})$ bounds its total absolute contribution by $O(bs/\sqrt L)$.

For the positive part write $d_m=w_m(a-b)_+$, a decreasing nonnegative sequence. The real part of $\sum_m d_m(1-z_0^m)$ is nonnegative. To control its projection on $t$, use conjugation to take $\arg t\le0$. Then $z_0=\rho e^{i\theta}$ with $0\le\theta=O(s^2)$ and $\rho\le1$. For $\theta>0$ every partial sum $\sum_{m=1}^k\sin(m\theta)$ is at least $-\tfrac12\tan(\theta/4)$ by the finite cosine formula. Abel summation with the decreasing weights $d_m\rho^m$ gives $\sum_m d_m\rho^m\sin(m\theta)\ge-O(s^2)$. The same estimate holds at $\theta=0$. Projection on the direction of $t$ has real-part multiplier $\cos(\arg t)>0$ and sine-sum multiplier $\sin(-\arg t)\ge0$. After division by $s$ the positive part therefore contributes at least $-O(s)$ to the left-hand slope. Combining the three parts proves (3). [Degree-height estimate for the unrestricted scores](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity) · [Louboutin's bound as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

If the gap vanishes, the cusp limit in (2) gives $F(t(y))=F(0)+o(s)$. Any Puiseux germ achieving a finite lower limit in (4) must then have constant $F(0)$, with every nonconstant term of exponent at most one absent. It consequently equals $F(0)+O(s^{1+\delta})$ for some $\delta>0$. By (3) the approximation error has lower limit at least $576/\pi^3$ in the normalization of (4), since $L\sim\pi/(16y)$. This proves (4). The argument leaves the comparison germ and sequence unspecified and requires a single germ for the entire sequence.

## The least possible weight at odd level

For finite $J$, define $D=2^{J-1}$. The least weight of a holomorphic Katz form of any odd level with Fourier expansion $B$ in characteristic two is **exactly $12D$**. A level-one classical form realizes the bound after reduction. For infinite $J$, there is no such form of any integral weight at any odd level.

To see this, work over $k=\overline{\mathbb F}_2$ and let $A$ be the weight-one Hasse invariant, whose expansion is $1$ and which vanishes at supersingular elliptic curves. The modular discriminant reduces to $X(q)$ by the odd-square identity. As a weight-zero function this expansion is $\Delta/A^{12}=1/j$, since $c_4=A^4$ by the expansion principle. [Hasse invariant and expansion principle](https://janschuetz.perso.math.cnrs.fr/skripte/lecture_notes_arithlang.pdf) · [Nicolas and Serre on the discriminant modulo two](https://arxiv.org/abs/1204.1036)

If $J<\infty$, put $S_J(t)=\sum_{h<J}t^{2^h}$. If a holomorphic form $f$ of weight $w$ at odd level realizes the expansion, $f/A^w=S_J(\Delta/A^{12})$ by the expansion principle on a connected full odd-level cover. At a supersingular point $\Delta$ is a unit. The highest power $D$ gives a pole of order $12D\,\mathrm{ord}(A)$ with no cancellation, forcing $w\ge12D$. The characteristic-zero form

~~~math
 \sum_{h<J} E_4^{\,3(D-2^h)}\Delta^{2^h}
~~~

has weight $12D$ and the required reduction since $E_4\equiv1\pmod2$.

If $J=\infty$, squaring the series gives $B^2+B=1/j$ in weight-zero coordinates. This equation defines an irreducible separable quadratic extension of $k(j)$, because the pole of $1/j$ at zero is simple, whereas every pole of $t^2+t$ in $k(j)$ has even order. If a holomorphic form $f$ of odd level $N$ gave $B$, the same equation for $f/A^w$ would embed this quadratic extension in $k(X(N'))$, taking a multiple $N'\ge3$ of $N$ still odd. The full level curve with fixed Weil pairing has geometric group $\mathrm{SL}_2(\mathbb Z/N')/\{\pm I\}$ over $k(j)$. It has no quotient of order two. Indeed the upper and lower elementary matrices with off-diagonal entry one generate this group and have odd order dividing $N'$. This excludes the embedding. [Poonen on full level in characteristic $p$, §§1 and 3](https://arxiv.org/pdf/math/0601141)

## A small space of divided congruences

At level one there is a second meaning of proximity to modularity. A divided congruence here is a rational sum of classical holomorphic forms of possibly different weights whose combined expansion is integral at two. The actual series $B$ is the reduction of such a sum of weights at most four **if and only if $J=\infty$**.

Indeed the integer series $K=(E_4-1)/240$ has coefficient $\sigma_3(n)$ at $q^n$. Its parity is the parity of the number of odd divisors, which is one precisely when the odd part of $n$ is a square. Thus $\bar K=\bar V$. Every level-one divided congruence of weights zero through four over $\mathbb Q$ is $a+bK$ with $a,b$ integral at two, as seen from the coefficients at $1=q^0$ and $q$. These two coefficients of $B$ are $0$ and $1$, forcing $\bar K$ as the only match. [Level-one Eisenstein series and dimensions](https://www.jmilne.org/math/CourseNotes/MF.pdf)

The cusp test and the weight-four criterion both require a statement about the unrestricted parities at all widths. Modularity on $X_1(8)$ itself is unconditional. The nonzero cusp value for the actual minima remains open.

At any fixed $0<\lambda\le\ln M(P_0)$, the same lift and cusp table also apply with $c_h=\mathbf1_{a_h\ge\lambda}$. Monotonicity again makes these bits an initial run. The value at $5/8$ is one precisely when $h_*\ge\lambda$. Thus a nonzero cusp value at a single positive threshold suffices for a positive gap, independently of benchmark optimality.
