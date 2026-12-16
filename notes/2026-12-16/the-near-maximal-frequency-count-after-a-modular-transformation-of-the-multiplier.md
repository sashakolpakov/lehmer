# The near-maximal frequency count after a modular transformation of the multiplier

At a prime $p$ set $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$ and $e(t)=\exp(2\pi i t)$. For $z\in\mathbb F_p$ write

~~~math
 E_p(z)=-\log\left(\frac1p\#\left\{\xi\in\mathbb F_p:
               \left|\sum_{j=0}^{a-1} e(\xi z^j/p)\right|\ge a-1\right\}\right).
~~~

Logarithms other than $\log_2$ are natural. Suppose that along a sequence of primes tending to infinity some $x\in\mathbb F_p^\times$ satisfies $\operatorname{ord}_p x\ge n$ and $E_p(x)=o(a)$. Let $d$ be the degree of its short marked unit as specified below. For a fixed matrix $g=\left(\begin{smallmatrix}A&B\\ C&D\end{smallmatrix}\right)\in\mathrm{GL}_2(\mathbb Z)$ put

~~~math
 g(z)=\frac{Az+B}{Cz+D},\qquad
 J_g=\int_0^1\log\max\{|Ae(t)+B|,|Ce(t)+D|\}\,dt .
~~~

At every sufficiently large prime of the sequence $g(x)$ is defined. For each fixed transformation except $z,-z,1/z,-1/z$ one has the asymptotic equivalence

~~~math
           \frac{E_p(g(x))}{a}\sim\min\left\{J_g d,\frac12\log a\right\}. \tag{1}
~~~

For the four listed transformations $E_p(g(x))/a\to0$. For $g(z)=z+1$ the positive constant in (1) is $J_g=\int_0^1\log^+|1+e(t)|\,dt=0.3230659\ldots$. Every other positive $J_g$ is at least this large. The action in (1) changes the multiplier in the finite field. A modular transformation law for a generating function would act on its complex argument $\tau$ with nome $q=e^{2\pi i\tau}$. The analytic input in (1) is equidistribution of conjugates and Gaussian summation on the lattice of word relations. The theorem is conditional on a sequence with $E_p(x)=o(a)$ and gives no existence claim for such a sequence. [Shifted circle integral](the-first-ordinary-binary-collision-at-a-shifted-power-of-a-slow-multiplier.md#the-archimedean-cost-at-a-shifted-power)

## The short marked unit and its transformed measure

The short-return estimate at $x$ supplies a monic irreducible integer polynomial $P$ with a nontorsion unit root $\alpha$, $P(x)=0\bmod p$, $H=\log M(P)\to0$, $d=\deg P\to\infty$, and $d\log a=o(a)$. To recall the reduction, close phases force a fair binary collision probability at least $e^{-E_p(x)-4}$ at width $a-1$, by passing to adjacent differences. This exceeds the diagonal term. A signed collision has a marked unit factor of degree $d<a$, initially with $H\le(\log a)/2$. Its other signed equalities at this width lift by the resultant bound $d\log a+aH<\log p$. The native peak estimate then gives $H\to0$, and the marked degree bound gives $d\le(2+o(1))E_p(x)/\log a$. Bounded-degree finiteness gives $d\to\infty$. This factor is unique among marked nontorsion unit polynomials of degree below $a$ and measure tending to one that are monic and irreducible. Indeed two distinct such polynomials would have nonzero resultant divisible by $p$, but the root-product estimate $|\operatorname{Res}(P_1,P_2)|\le 2^{d_1d_2}M(P_1)^{d_2}M(P_2)^{d_1}$ is $\exp(O(a^2))<p$. [Short marked factor and degree estimate](independent-short-fourier-phases-at-unusually-slow-binary-multipliers.md#a-sharper-bound-when-the-observed-fourier-count-is-subexponential-in-loss)

Each fixed nonzero linear form $u\alpha+v$ has nonzero integer norm at most $(|u|+|v|)^d e^H<p$ for large $p$, as $d\to\infty$ and $d<a$. Hence the numerator, denominator and their difference at $x$ are eventually nonzero. Put $y=g(x)$, $\beta=g(\alpha)$. Substitution by a unimodular integer matrix and its integral inverse preserves the content of homogeneous integral polynomials. Consequently, up to sign, the primitive minimal polynomial of $\beta$ is

~~~math
 Q(Y)=\prod_{P(z)=0}\big((Cz+D)Y-(Az+B)\big).
~~~

It has degree $d$ since $g$ is invertible over $\mathbb Q$. It vanishes at $y$ modulo $p$. If $H_g=\log M(Q)$, the product formula for Mahler measure gives $H_g/d$ as the conjugate average of $f(z)=\log\max(|Az+B|,|Cz+D|)$. The function $f(z)-\log^+|z|$ is bounded and continuous, including near either zero of a linear form since the forms have no common zero. The conjugate average of $\log^+|z|$ is $H/d\to0$. Bilu's equidistribution theorem gives $H_g/d\to J_g$. If some matrix entry has magnitude at least two, Jensen's circle formula for its row gives $J_g\ge\log2$. Among the other unimodular matrices, either both rows are signed coordinate vectors or exactly one row has two nonzero entries, since two such rows would have even determinant. In the latter case the integral equals that for $z+1$. In the former case $J_g=0$ and $H_g=H$. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

## An upper bound for the number of frequencies

Let $Q$ now be any primitive irreducible integer polynomial of degree $d\le a-1$, with $Q(y)=0\bmod p$, $y\ne1$ and $K=\log M(Q)$. Assume $d\log(a^3)+aK<\log p$. We claim

~~~math
                     E_p(y)\ge(a-1)\min(K,\tfrac12\log a)-O(a).       \tag{2}
~~~

At a counted frequency put $z_j=e(\xi y^j/p)$ and take the unit complex number $w$ in the direction of their sum. Then $\sum|z_j-w|^2\le2$, so $\sum_{j<a-1}|z_{j+1}-z_j|^2\le8$. As $|1-e(t)|\ge4\|t\|$, rescaling by $y-1$ injects the counted frequencies into phase vectors $t_j=\xi' y^j/p$, $0\le j<m=a-1$, with $\sum\|t_j\|^2\le1/2$. On that ball the periodization of $\exp(-a\|t\|_2^2)$ is at least $e^{-a/2}$. Fourier transformation of this Gaussian and averaging over $\xi'$ gives

~~~math
 e^{-E_p(y)}\le e^{a/2}(\pi/a)^{m/2}
        \sum_{v\in\mathbb Z^m:\,V(y)=0\bmod p} e^{-\pi^2\|v\|^2/a},
 \qquad V(T)=\sum_{j<m}v_jT^j .
~~~

The sum over $\|v\|_\infty>a^2$ contributes at most $e^{-c a^3}(C\sqrt a)^m$ as follows by removing half of the Gaussian exponent on that region. For every remaining mode the resultant bound $|\operatorname{Res}(Q,V)|\le (ma^2)^d\exp((m-1)K)<p$ holds, including for nonmonic $Q$ by retaining its leading-coefficient factor. Thus all surviving small modes are integral multiples of $Q$, by the common root and Gauss's lemma. In the enlarged sum over all such multiples, the Gram–Schmidt lengths of the shifts $Q,TQ,\ldots,T^{m-d-1}Q$ are each at least $M(Q)$. Each residual is the product of $Q$ with a real monic polynomial, whose coefficient two-norm is at least its Mahler measure by Parseval and Jensen. Successive one-dimensional Gaussian summation over integer coefficients bounds the sum by $(1+C\sqrt a/M(Q))^{m-d}$. At step length $b$ the sum on any translate is at most its central value by Poisson summation, and that value is at most $1+C\sqrt a/b$. Substitution and $\log(1+C e^t)\le\max(0,t)+O(1)$ prove (2). A previous near-maximal count used the same shift directions with a compact test kernel for small measures. [Earlier degree and measure estimate](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#adding-the-degree-and-measure-terms)

## A lower bound in the subtorus of a nonmonic recurrence

For a primitive irreducible marked $Q$ of degree $1\le d\le a$, including nonmonic polynomials, one always has

~~~math
 E_p(y)\le\min\left\{(a-1)K+\tfrac d2\log(ad)+O(d),\quad
                               \tfrac a2\log a+O(a)\right\}.             \tag{3}
~~~

Let $L\subseteq\mathbb Z^a$ be spanned by the coefficient vectors of $Q,TQ,\ldots,T^{a-d-1}Q$. It is primitive because every integral polynomial in their rational span is a multiple of $Q$ in $\mathbb Z[T]$ by Gauss's lemma. Hence the annihilator of $L$ in $\mathbb R^a/\mathbb Z^a$ is the connected torus $W/(W\cap\mathbb Z^a)$ where $W=L_{\mathbb R}^\perp$. All $p$ distinct vectors $\xi(1,y,\ldots,y^{a-1})/p$ lie on this torus. Primitivity gives the same covolume $D_L$ for the two integral lattices $L$ and $W\cap\mathbb Z^a$. For example the Hodge dual of the wedge of a basis of $L$ is a primitive integer vector of complementary maximal minors spanning the exterior line of the orthogonal lattice.

To bound $D_L$ write $c$ for the leading coefficient of $Q$, let $y_i$ be its distinct complex roots, and take the $d$-by-$a$ evaluation matrix $Z=(y_i^j)_{i,0\le j<a}$. Its rows span the complexification of $W$. The complementary maximal minors of the shift matrix and $Z$ are proportional up to the alternating signs. Their ratio in absolute value is $|c|^{a-d}/|\prod_{i<h}(y_i-y_h)|$, as seen by using the first $d$ columns for evaluation and the remaining columns for the triangular shift minor. Cauchy–Binet, Hadamard on the complex rows, and the nonzero integer discriminant give

~~~math
 D_L\le\frac{|c|^{a-d}}{|\prod_{i<h}(y_i-y_h)|}\,
                   a^{d/2}\prod_i\max(1,|y_i|)^{a-1}
      =\frac{a^{d/2} e^{(a-1)K}}{\sqrt{|\operatorname{disc}Q|}}.
~~~

The open ball of radius $r=1/(8\pi)$ in $W$ embeds in its torus since nonzero integer vectors have length at least one. By averaging the translates of this ball, one translate contains at least $p\kappa_d r^d/D_L$ phase points, where $\kappa_d$ is the unit ball volume. Subtract one of these points from all of them. The resulting distinct frequencies have real lifts of norm at most $2r$. Each is counted since the real-part deficit of its sum is at most $2\pi^2(2r)^2<1$. Now $\kappa_d\ge(2/\sqrt d)^d$ gives the first bound in (3). The identical argument in the full $a$-torus, of covolume one, gives the second. This extends the marked monic ellipsoid bound with the leading coefficient included in the covolume. [Monic ellipsoid construction](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#a-lower-bound-from-any-marked-unit-polynomial)

For the transformed polynomial, $K=H_g=O_g(d)$, so $d\log(a^3)+aK=O_g(a^2)=o(\log p)$. The error $d\log(ad)/a$ in (3) tends to zero because $d\log a=o(a)$. Equations (2) and (3) sandwich $E_p(g(x))/a$ between $\min(H_g,\tfrac12\log a)-O(1)$ and $\min(H_g,\tfrac12\log a)+O(1)$. As $d\to\infty$, the scale on the right of (1) diverges at every $g$ with $J_g>0$. Using $H_g/d\to J_g$ proves (1), including when the two entries of the minimum are asymptotically equal. At a signed coordinate permutation $H_g=H=o(1)$, and the first bound in (3) gives $E_p(g(x))=o(a)$.

## The sharp unconditional bound for two adjacent multipliers

Let $\varphi=(1+\sqrt5)/2$. Over all sufficiently large primes and multipliers of order at least $n$, one has the sharp bound

~~~math
 \liminf_{p\to\infty}\ \min_{\operatorname{ord}_p x\ge n}
             \frac{\max(E_p(x),E_p(1+x))}{a}=\ln\varphi .
                                                                    \tag{4}
~~~

Moreover, there is an absolute $\eta>0$ such that for every sufficiently large prime the inequality $\max(E_p(x),E_p(1+x))\le a(\ln\varphi+\eta)$ forces $x^2+x-1=0\pmod p$. Both multipliers in this case have between $c\varphi^n$ and $C\varphi^n$ distinct ordinary subset sums of their first $n$ powers, for absolute $c,C>0$.

To prove this, fix $\ln\varphi<b<\ln2$ and consider pairs with both losses at most $ba$. The high-order condition ensures both elements differ from zero and one when $p$ is large. For either element $y$ the adjacent-difference binary collision estimate gives probability at least $e^{-E_p(y)-4}$ at $m=a-1$ sites. Indeed the phases $z_j$ in a counted sum have $|z_j+z_{j+1}|\ge1$ by the triangle inequality on the remaining $a-2$ terms. The numbers $q_j=|z_j+z_{j+1}|^2/4$ then lie in $[1/4,1]$ and satisfy $\sum(1-q_j)\le2$ by the squared-distance estimate used above. Thus $\prod q_j\ge e^{-4}$, and character orthogonality after rescaling by $y-1$ gives the collision bound. This exceeds $2^{-m}$, so a difference of distinct binary words vanishes at $y$. Trimming gives a monic signed polynomial with constant term a unit, up to an overall sign. Some monic irreducible factor $Q$ vanishes at $y$ and has unit constant term, degree below $a$, and $K=\ln M(Q)\le\frac12\ln a$ by Jensen and Parseval. A cyclotomic factor for the second element is allowed.

Estimate (2) first gives $K=O_b(1)$ uniformly. With this information its Gaussian proof sharpens to
~~~math
                         K\le E_p(y)/a+o(1).                           \tag{5}
~~~
Use the periodization of $e^{-t\|v\|^2}$ with $t=\sqrt a$. The cost on the phase ball is $e^{t/2}$, and the same cutoff $a^2$ for the Fourier modes has a negligible Gaussian tail. For the shift directions of length at least $e^K$, Poisson summation bounds each one-dimensional progression by its central value at length $e^K$, which is
~~~math
       \sqrt{t/\pi}\,e^{-K}
       \left(1+O_b\big(\exp(-t e^{-2K})\big)\right).
~~~
The Fourier prefactor is $(\pi/t)^{m/2}$. Every direction without a shift contributes $(\pi/t)^{1/2}\le e^{-K}$ eventually. This proves (5) uniformly. For any fixed marked unit polynomial the same argument and (3) give $E_p(y)/a\to K$ along its reductions with $y\ne1$, without a prior loss bound.

Write $P_1,P_2$ for the factors at $x,1+x$ and $K_1,K_2$ for their logarithmic measures. Their common modular root makes $p$ divide $\operatorname{Res}(P_1(X),P_2(1+X))$. Its absolute value is at most $3^{d_1d_2}e^{d_2K_1+d_1K_2}<p$, by the product over pairs of complex roots. Hence it vanishes. By monicity and irreducibility $P_1(X)=P_2(1+X)$. We have actual units $\alpha,1+\alpha$ of the same degree $d$. Zagier's sharp inequality at $-\alpha$ gives
~~~math
                   K_1+K_2\ge \tfrac d2\ln\varphi .                    \tag{6}
~~~
Its exceptions here would have $\alpha^2+\alpha+1=0$, which forces $x^3=1$. Its equality condition is that $-\alpha$ or $1+\alpha$ be a primitive tenth root of unity. [Zagier, *Algebraic numbers close to both 0 and 1*, Theorem 1](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2152970/fulltext.pdf#page=3)

In particular $d$ is bounded when both losses are at most $ba$. Bounded degree and bounded measure give finitely many possible monic polynomials, by the elementary symmetric coefficient bounds. Suppose a sequence has limiting upper joint loss at most $\ln\varphi$ after division by $a$. Pass to a fixed pair of polynomials. By (5) each measure is at most $\varphi$, so (6) gives $d\le4$. In degree four, (6) would be an equality with both measures equal to $\varphi$. Zagier’s equality condition would make one of the measures equal to one, a contradiction. In odd degree there is a real conjugate. In degree two with no real conjugates, both units have conjugate moduli one, and the equalities $|z|=|1+z|=1$ again give $z^2+z+1=0$. For a real conjugate $r$ of a unit of measure at most $\varphi$ the modulus lies in $[1/\varphi,\varphi]$, by applying the measure bound also to the inverse unit. The same constraint applies to $r+1$. The only possible $r$ are $1/\varphi$ and $-\varphi$, as $1+1/\varphi=\varphi$ and $2/\varphi>1$. This gives exactly $P_1=X^2+X-1$. Finiteness of the pairs below $b$ gives the claimed positive separation after this quadratic is removed.

The quadratic splits at infinitely many primes, for example at primes congruent to one modulo five. Both marked measures are $\varphi$. Since $p\mid R_k$ at the order $k$ of either reduction and $R_k\le4\varphi^k$, these orders exceed $n$ eventually. Equation (5) and (3) at the fixed quadratic give both losses equal to $(\ln\varphi+o(1))a$. This proves sharpness in (4).

For ordinary subset sums it suffices to count at the real number $\varphi$. Conjugation preserves all binary equalities, and inversion at width $n$ just reverses all positions and multiplies by a common scalar. A signed word $W$ of length $n$ has $|W(\varphi)|=O(\varphi^n)$ and $|W(-1/\varphi)|=O(1)$. Hence every nonzero norm is $O(\varphi^n)<p$, so equality transfers exactly to the finite field. Distinct sums at $\varphi$ are separated by a fixed positive distance by the same norm bound on the inner conjugate, giving the upper count. For the lower count, all words without adjacent ones give distinct sums. At the largest differing power $j$, the sum of any such lower positions is strictly below $\varphi^{j-1}/(1-\varphi^{-2})=\varphi^j$. The number of these words is the Fibonacci number $F_{n+2}$, of order $\varphi^n$. This proves the two support estimates. A bound on the original multiplier alone, without the shifted count, remains open.
