# Two adjacent binary rows at arbitrary stride

Let $Q\ge2$, $m\ge1$ be integers, $p$ a prime of bit length $2Qm$, and $`x\in\mathbb F_p^\times`$ of order greater than $\sqrt p$. Use natural logs and put

~~~math
 B=\sum_{j=0}^{m-1}\{0,x^{Qj}\},\qquad
 S=\ln |B|,\qquad \kappa=\ln\frac{|B+B|}{|B|},\qquad
 T=\ln\frac{|B+xB|}{|B|},\qquad V=\frac{Qm}{S}.
~~~

A collision means $`T<S`$, so two different **pairs of elements** of $B$ give the same sum. Write $j\cdot B$ for a sum of $j$ copies and $zB$ for scalar multiplication. Complementing the bits shows $-B$ is a translate of $B$. Thus $`0<\kappa\le\min(S,2T)`$ by Cauchy–Davenport and Ruzsa's triangle inequality.

## Lower bounds in the prime cycle

For every sufficiently large $Q$, uniformly in $m,p,x$,

~~~math
 \boxed{\displaystyle
    T\ge c\min\{S,\exp(c V^{1/3}\ln V)\}.}                            \tag{1}
~~~

Here and below $c>0$ and $C$ are absolute constants which may change between estimates. In particular $`|B+xB|\ge |B|^{1+c}`$ once $V$ exceeds a sufficiently large constant times $`(\ln(3+S)/\ln\ln(10+S))^3`$.

The sharper bound when $T/S$ is small is

~~~math
 \begin{aligned}
   E(v)&=\exp\left((v/12)^{1/3}
          \big(\ln v+\tfrac32\ln\ln v-C\big)\right),
   \\ T&\ge\min\{S/\ln V,E(V)\}.
 \end{aligned} \tag{2}
~~~

When $S\le m/90$, the first term in the minimum in (2) can be upgraded to $cS/\ln\ln V$. In particular in the range $m/200\le S\le m/90$ of the [one-dilate test](../2026-12-21/one-dilate-of-the-binary-sums-on-a-single-row.md#the-test), we have both

~~~math
    T\ge c\min\{m,\exp(cQ^{1/3}\ln Q)\},\qquad
    T\ge\min\{c m/\ln\ln Q,E(90Q)\}.                                  \tag{3}
~~~

This removes the stride-dependent divisor $Q(Q-1)/2+2Q$ in the [previous estimate (3)](../2026-12-21/one-dilate-of-the-binary-sums-on-a-single-row.md#unconditional-lower-bounds). The second terms in (1)–(3) still allow bounded $T$ as $m$ grows at a fixed stride and $S/m$ stays bounded away from zero.

## When a collision forces a common number field

Use either of the following hypotheses.

* **One collision and small doubling.** Assume $Q\ge2$, $`T<S`$ and $`\kappa\le c m/\ln(2m)`$.
* **Many collisions.** Assume $Q$ sufficiently large, $T\le cm$ and $`S-T>m\exp(-c m/\kappa)`$.

Then there is a nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$, with

~~~math
 \boxed{\displaystyle
    \mathbb Q(\alpha)=\mathbb Q(\alpha^Q),\qquad
    d=\deg\alpha\le 5\kappa,\qquad
    Q\ln M(\alpha)\le \frac{S+53\kappa}{m}.}                          \tag{4}
~~~

Under the first hypothesis $`Q\ln M(\alpha)<0.8`$ also holds and the entire binary partition at length $2Qm$ agrees at $\alpha$ and $x$. The [earlier one-collision argument](../2026-12-21/one-collision-between-two-binary-rows.md#a-dichotomy-at-a-single-prime) required $S\ge(2\max(2,e^\kappa))^C$. We use its resultant step after a different lift. Under the second hypothesis the lift only needs to keep the number of readings per residue small on one or two rows. The bound on this number is independent of $Q$.

In particular if there is any collision at all and $Q$ is sufficiently large, then

~~~math
              \kappa\ge c\min\{m/\ln(2m),\exp(c V^{1/3}\ln V)\}.
                                                                         \tag{5}
~~~

## From a digit count to a determinant cost

At any nonzero multiplier $z$ write $`A_v(z)=\sum_{i=0}^{v-1}\{0,z^i\}`$, and let $`\Lambda_v`$ be the integer kernel of evaluation modulo $p$ at these $v$ positions. Put

~~~math
 C_v(w)=\min_{M\subseteq\Lambda_v}
      \{\ln\det M+w(v-\mathop{\rm rank}M)\},
~~~

where determinants denote covolumes in real spans. For each $\eta>0$, uniformly in $v,p,z$ and $w$ sufficiently large in terms of $\eta$,

~~~math
 C_v(w)\le (1+\eta)\ln |R\cdot A_v(z)|+\eta v,\qquad
                         R=2\lceil e^{2w}\rceil .                      \tag{6}
~~~

Take the greatest-rank minimizer $M$ with codimension $k$, and $\Pi$ the orthogonal projection off its span. Both $`e^{-w}\Pi\Lambda_v`$ and $`e^w M^\vee`$ are weakly stable, meaning every sublattice has determinant at least one. Indeed a sublattice of the projection lifts with $M$ in the kernel, so comparison with $M$ gives its determinant lower bound before scaling. Conversely every orthogonal quotient of $M$ of rank $a$ has determinant at most $e^{wa}$ by testing its kernel. Dualizing gives the second assertion. The minimizer is primitive in $`\Lambda_v`$ by optimality.

Write $`\Theta_L(t)=\sum_{u\in L}\exp(-\|u\|^2/(2t^2))`$. Choose $`t=L_0 e^w`$ with $`L_0`$ a large constant depending on $\eta$. For independent centered discrete Gaussian coordinates of width $t$, the probability of the zero residue is

~~~math
                     P=\Theta_{\Lambda_v}(t)/\Theta_{\mathbb Z}(t)^v .
~~~

Every residue has probability at most $P$ by Poisson summation on translates. The box $[-R/2,R/2]^v$ meets at most $`|R\cdot A_v(z)|`$ residues, by translation. Its probability exceeds $e^{-\eta v/4}$ for all sufficiently large $w$ by independence and the one-dimensional Gaussian tail since $R/t\to\infty$. Hence $`-\ln P\le\ln|R\cdot A_v(z)|+\eta v/4`$.

On the other hand the [Gaussian estimates (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) give

~~~math
 \begin{aligned}
  \Theta_{\Lambda_v}(t)
   &\le \Theta_M(t)\Theta_{e^{-w}\Pi\Lambda_v}(L_0)
   \\ &\le \frac{(\sqrt{2\pi}t)^{v-k}}{\det M}
       \Theta_{e^w M^\vee}(1/(2\pi L_0))\exp(O_{L_0}(k))
   \\ &\le \frac{(\sqrt{2\pi}t)^{v-k}}{\det M}
                     \exp(\eta v/4+O_{L_0}(k)).
 \end{aligned}
~~~

The last inequality follows upon fixing $`L_0`$ sufficiently large. Since $`\Theta_{\mathbb Z}(t)\ge\sqrt{2\pi}t`$, this gives $`C_v(w)\le-\ln P+\eta v/4+O_{L_0}(k)`$. Use $`k\le C_v(w)/w`$ and take $w$ large to obtain (6).

We recall the [consecutive-width argument](../2026-12-21/a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#a-lift-allowing-very-few-different-readings-per-residue). Below cost $\ln p$ the greatest-rank minimizers are saturated in the ambient integer lattice. Padding on either end preserves inclusion, so codimensions are nonincreasing once the rank is positive. When they agree at two consecutive widths, at the upper width $v$ the minimizer consists of the fitting multiples of a primitive polynomial $G$ vanishing at $z$ modulo $p$, of degree $D$ equal to that codimension, with $G(0)\ne0$. The determinant bound by successive orthogonalization and Jensen's inequality gives

~~~math
          1\le D\le C_v(w)/w,\qquad
          (v-D)\ln M(G)\le C_v(w).                                    \tag{7}
~~~

## Joining adjacent rows without paying for the distance from the first

The [binary digit-place estimate](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md#choosing-the-slope-from-the-binary-observations) gives for integers $h\ge1$

~~~math
                       \ln |h\cdot B|\le S+O(\kappa\ln(2h)).           \tag{8}
~~~

Indeed enlarge the range to $2^j-1$ for the least $j$ that suffices, so the sumset is the sum of the dilates $2^i B$ for $`0\le i<j`$. To append a dilate use $`|X+B+2B|\le |X+B|\,|2\cdot B+2B|/|B|`$ after rescaling, by Ruzsa's triangle inequality. Here $`|2\cdot B+2B|\le |4\cdot B|\le e^{4\kappa}|B|`$ by Plünnecke's inequality.

Put $`A=A_{Qm}(x)`$ and $`C_h=h\cdot B`$. Then

~~~math
           \ln |h\cdot A|\le S+O\big(Q(T+\kappa\ln(2h))\big).          \tag{9}
~~~

To see this, abbreviate $`C_h`$ to $U$. Apply the triangle inequality twice through $B,xB$, using symmetry up to translation, to get

~~~math
                |U+xU|\le |U+B|^2 |B+xB|/|B|^2 .
~~~

At each new row, after rescaling by the last power already present,

~~~math
 |X+U+xU|\le |X+U|\frac{|2\cdot U+xU|}{|U|}
             \le |X+U|\frac{|3\cdot U|\,|U+xU|}{|U|^2}.
~~~

Since $`|U|\ge |B|`$, equation (8) bounds the factor at each step by $\exp(T+O(\kappa\ln(2h)))$. Iterating proves (9).

## Recovering the missing root from one pair

Assume the first hypothesis of (4). Fix $w=100\ln(2m)$ and apply (6) at $z=y=x^Q$, $v\le m$, $\eta=10^{-4}$. Since $\kappa\ge\ln(3/2)$ by Cauchy–Davenport, taking the hypothesis constant small forces $m$ sufficiently large. By (8),

~~~math
               C_v(w)\le (1+\eta)(S+O(w\kappa))+\eta m<0.71m .
~~~

This is below $\ln p$. On $[0.98m,m]$ the codimensions are at most $0.71m/w$, so some consecutive pair agrees. By (7) a primitive irreducible factor $f$ of $G$ vanishing at $y$ modulo $p$ has a root $\beta$ of degree $d\le0.71m/w$, with $`H_\beta=\ln M(\beta)<0.8`$. The order of $y$ is at least $\sqrt p/Q$, exceeding $2m^2$ uniformly for large $m$. Thus $\beta$ is nontorsion, since a cyclotomic polynomial of degree at most $m$ has conductor at most $2m^2$ by $\varphi(l)^2\ge l/2$.

A collision gives polynomials $g,h$ of degree below $m$ with coefficients in $`\{-1,0,1\}`$, with $x=g(y)/h(y)$ and $h(y)\ne0$. Hence $h(\beta)\ne0$ by Gauss's lemma. As in the [one-collision resultant step](../2026-12-21/one-collision-between-two-binary-rows.md#one-collision-recovers-the-missing-root), $P(Z)=g(Z)^Q-Zh(Z)^Q$ vanishes at $y$ modulo $p$. If $P(\beta)\ne0$ its resultant with $f$ is a nonzero multiple of $p$, yet

~~~math
      \ln|\mathop{\rm Res}(f,P)|
          \le Qm H_\beta+d(\ln2+Q\ln m)<\ln p .
~~~

The inequality follows by multiplying the conjugate bounds including the leading coefficient of $f$. Thus $\alpha=g(\beta)/h(\beta)$ satisfies $\alpha^Q=\beta$ and generates the same field. Since degrees agree, the power rule for absolute logarithmic height gives $`Q\ln M(\alpha)=H_\beta`$. This makes $\alpha$ an algebraic unit since $`0.8/Q<\ln2`$. Clearing the denominator in its minimal polynomial relation and reducing via $f$ shows it vanishes at $x$ modulo $p$.

For differences of words at $\alpha$ of length $2Qm$ with digits through $52$, the log absolute norm when nonzero is at most

~~~math
             2mH_\beta+d\ln(104Qm)<\ln p .
~~~

Indeed $d\le0.71m/(100\ln(2m))$ and $\ln(104Qm)\le Q\ln(2m)$ uniformly for large $m$ and $Q\ge2$. Thus even these larger partitions agree on reduction. In particular the row sums lifted at $\beta$ have the same counts as at $y$ for all these digits.

## Allowing ambiguity on the sparse rows

Assume the second hypothesis of (4). Set $n=Qm$, $w=\gamma m/\kappa$ with $\gamma>0$ a small absolute constant, and use (6) for $v\le3n$ at $x$, $\eta=10^{-4}$. Since $\kappa\le2T$, the upper cutoff on $T/m$ can make $w$ as large as needed. Splitting $3n$ sites into three blocks and using (9) gives

~~~math
 C_v(w)\le 3(1+\eta)\big(S+O(Q(T+\gamma m))\big)+3\eta n
                    < n/100.
~~~

Choose $\gamma$ small, then the cutoff on $T/m$ small and $Q$ sufficiently large, using $S\le m\ln2$. Find a consecutive equal-codimension pair in $[2n,3n]$ as before. At the upper width $v$ the polynomial $G$ of (7) has log measure less than $1/100$, so both extreme coefficients are units. Take a root $\alpha$ of an irreducible factor vanishing at $x$ modulo $p$. It is a nontorsion algebraic unit by the same conductor bound and $`\mathop{\rm ord}_p(x)>\sqrt p`$. Put $\beta=\alpha^Q$.

Consider only words on the first two rows, with digits through $52$, padded by zero to width $v$. Inside a fixed modular residue, subtract one such word and project the differences by $e^{-w}\Pi$ for this minimizer. These vectors belong to the weakly stable lattice $`e^{-w}\Pi\Lambda_v`$. They lie in a subspace of dimension at most $2m$, the projected coordinate space of the two rows, and have squared norm at most $2m\cdot52^2 e^{-2w}$. Equal projections give equal readings at $\alpha$ because the difference is in the real span of the fitting multiples of $G$.

Intersect the lattice with this subspace. Its rank is at most $2m$ and it is still weakly stable. Using [the Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at width $1/\sqrt w$ bounds the log number of readings at $\alpha$ per residue by

~~~math
     m\cdot52^2 w e^{-2w}-2m\ln(1-e^{-c_1 w})
            \le \delta=m e^{-c_2 w}\le\kappa/10                      \tag{10}
~~~

for some absolute $`c_1,c_2>0`$ and $w$ sufficiently large. The last comparison uses $\kappa=\gamma m/w$. Restricting the Gaussian estimate to this subspace removes the factor $Q$ from the error. The choices allow the constant in the second hypothesis to be small enough that $S-T>\delta$.

Write $`B'=\sum_{j=0}^{m-1}\{0,\beta^j\}`$. Reduction gives $`|B'|\ge |B|`$. If $\alpha\notin\mathbb Q(\beta)$, then addition of the two rows at $\alpha$ is injective on pairs. This would imply

~~~math
       2S\le\ln |B'+\alpha B'|\le S+T+\delta<2S .
~~~

Thus the two fields agree and $Q\ln M(\alpha)=\ln M(\beta)$.

## Degree and height from the sparse row

In either proof put $`B'=\sum_{j=0}^{m-1}\{0,\beta^j\}`$, with $\delta=0$ in the first. We have

~~~math
      \ln |j\cdot B'|\le S+j\kappa+\delta
            \quad (1\le j\le52),\qquad \ln |B'|\ge S .              \tag{11}
~~~

This follows from the lifting estimates and $`|j\cdot B|\le e^{j\kappa}|B|`$ by Plünnecke. The first $r=\min(m,\deg\beta)$ powers provide a rational basis of the row span, with its binary cube contained in $B'$. By [discrete Brunn–Minkowski with a basis cube](../2026-12-21/a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#a-cube-for-the-addition-of-two-arbitrary-sets), $`|3\cdot B'|\ge 2^r |B'|`$. Thus $r\ln2\le3\kappa+\delta$ and $`r\le5\kappa<m`$. This proves the degree bound in (4).

Under the first hypothesis we already have $`M(\beta)<8`$. Under the second, if $M(\beta)\ge8$, the [large digit collision bound (3)](../2026-12-21/two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#a-uniform-digit-bound-at-one-algebraic-multiplier) with digits $0,1,2$ yields $`|2\cdot B'|\ge (0.999\cdot3)^m`$. This contradicts (11) since $S\le m\ln2$ and $\kappa\le2T\le2cm$. Now $53>2\pi M(\beta)$, so [the all-width digit lower bound (1)](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md) gives $`|52\cdot B'|\ge M(\beta)^m`$. Using (11) once more proves (4).

## Converting the degree into a lower bound

Write $H=\ln M(\alpha)$. Under (4), $H\le54/V$ since $\kappa\le S$. By the [degree and measure estimate](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant), in the [inverted form used for equal digits](../2026-12-21/a-lower-bound-for-the-ratio-at-equal-digit-sizes.md#fitting-the-bases-and-finishing-the-estimate),

~~~math
      \ln(5\kappa)\ge\ln d\ge
          (12H)^{-1/3}
            \left(\ln(1/H)+\tfrac32\ln\ln(1/H)-O(1)\right).
~~~

This applies for all sufficiently large $V$ by finiteness in bounded degree. It gives $\kappa\ge \exp(cV^{1/3}\ln V)$, proving (5) by the first hypothesis of (4).

If $`T<c S`$ for a sufficiently small absolute $c$, then $T\le cm$, and $`m e^{-c_2\gamma m/\kappa}\le\kappa/10\le T/5<S-T`$. Hence the proof under the second hypothesis applies and $\kappa\le2T$ proves (1). If $`T<S/\ln V`$ then the same proof gives $`H\le(1+O(1/\ln V))/V`$. The relative error costs only $O(1)$ inside the parentheses, proving (2) after increasing $C$.

Suppose now $S\le m/90$ and $`T<cS/\ln\ln V`$. By (4), $`H_\beta=QH\le (S+106T)/m<1/50`$ for large $V$. The [binary volume estimate (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) at $\beta$ and the actual ambiguity bound (10) give

~~~math
        m Q H\le\ln|B'|\le S+\delta
               \le S+m\exp(-c_2\gamma m/\kappa)
               \le S+S/\ln V .
~~~

Indeed $`c_2\gamma m/\kappa\ge 2(m/S)\ln\ln V`$ by taking $c$ sufficiently small, which dominates $\ln(m/S)+\ln\ln V$. This gives the claimed upgrade to (2). On $m/200\le S\le m/90$ we have $90Q\le V\le200Q$, so (1) and the upgrade imply (3).
