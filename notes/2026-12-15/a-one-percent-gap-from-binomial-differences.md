# A one-percent gap from the generating function of ordinary subset-sum counts

For each $n$, let $b_n$ be the minimum number of distinct subset sums of $1,x,\ldots,x^{n-1}$ over all nontorsion algebraic units $x$, with $b_0=1$. Equivalently one takes the minimum over prime cycles with $p>n^{n-1}$ and $\mathop{\rm ord}_p x>2n^2$ for $n\ge2$.

Form the entire exponential generating function $B(z)=\sum_{n\ge0} b_n z^n/n!$. A single real-axis asymptotic would settle the degree tail:

~~~math
 \boxed{\quad
 \limsup_{t\to\infty}\frac{\log |B(-t)|}{t}\le\frac12
 \quad\Longrightarrow\quad
 b_n\ge (101/100)^n\quad(n\ge1),\qquad M(x)\ge101/100\quad\text{in every degree}.\quad}
~~~

More generally a proved upper rate strictly below one on **any single specified ray** gives an effective margin above one, depending on the ray and the saving. In probabilistic terms, with $N$ Poisson of mean $t$, one has $\mathbb E[(-1)^N b_N]=e^{-t}B(-t)$. Any absolute exponential decay of this signed expectation as $t\to\infty$ suffices. The necessary ray estimate for the global minima remains unproved.

## Why one ray controls all degrees

Let $L=\lim b_n^{1/n}=\inf_{n\ge1} b_n^{1/n}$. Every unit satisfies $M(x)\ge L$, and $b_n$ grows faster than every polynomial. For $|z|>L$ define $F(z)=\sum b_n/z^{n+1}$. For each $v>L$ one has $b_n\le C_v v^n$, so $B$ is entire of exponential type at most $L$. If $B(-t)$ has upper exponential rate at most $H$, the integral

~~~math
                   -\int_0^\infty B(-t)e^{tz}\,dt
~~~

is holomorphic on $\Re z<-H$. It agrees with $F$ for $\Re z<-L$ by termwise integration wherever both absolute estimates hold; in particular they agree far to the left. The overlap of the half-plane with the exterior of the original disk is connected. [Elementary growth bounds for the minima](a-finite-degree-test-from-binomial-differences-of-subset-sum-minima.md#the-integer-sequence-and-its-lower-growth)

Assume $L\le R=101/100$ and $H\le1/2$. The possible singularities are in $|z|\le R$, $\Re z\ge-1/2$. Here $|z-1|^2\le R^2+2<(7/4)^2$. The explicit integer polynomial $Q$ below contracts this circular segment. Enlarge the disk radius and decrease the left boundary slightly. The contraction persists and the new boundary lies in the domain of $F$. The integer contour integrals below then force $Q^k$ to be a recurrence polynomial for $b_n$ for some $k$. Its roots are zero and roots of unity, contradicting the superpolynomial growth. This proves the boxed implication.

For a general ray $z=t\omega$, $|\omega|=1$, use $`\omega\int_0^\infty B(t\omega)e^{-tz\omega}\,dt`$. A rate $H<1$ continues $F$ to $\Re(z\omega)>H$, removing an open arc of the unit circle. The reflected half-plane is also available since $b_n$ are real. To see effectivity, choose $H<H'<1$ and rotate $\omega z$ so that the missing arc is at $1$. On the surviving unit arc $u=\omega z+(\omega z)^{-1}$ lies in $[-2,2H']$, of length less than four (choose $H'>-1$). A monic scaled Chebyshev polynomial on this interval contracts the arc after multiplication by the required power of $z$. A further power contracts the interior away from the circle. Taking the product with the coefficientwise conjugate, then approximating the lower coefficients by rationals, gives a real monic rational contraction on the intersection with the reflected segment. For a specified algebraic direction and rational upper bound $H<1$, the rational search, integer-polynomial construction and root isolation of the general proof now give a computable $L_H>1$. A computable direction and strict saving also allow rational enclosures by continuity. Consequently, if the infimum of positive log measures is zero, the upper exponential rate of $B$ is exactly one in every direction. [Finite polynomial construction and root test](a-finite-degree-test-from-binomial-differences-of-subset-sum-minima.md#a-polynomial-that-contracts-the-intersection-of-two-disks)

The ray condition can hold for an entire sequence that realizes many of the actual minima. For the plastic number the exact transfer matrix gives reciprocal poles $\mu$ in $|\mu-c|<7/4$ for $c=(18+25i)/41$, with $|c|>3/4$. Its exponential generating function is a finite sum of polynomials times $e^{\mu z}$, including a possible polynomial term from the initial coefficients. In direction $\omega=-\bar c/|c|$ its upper rate is at most $\max(0,7/4-|c|)<1$. This infinite calculation uses all reachable states of the automaton. The global minima agree with this example through widths 9 to 48 and depart by width 512 as shown below. [Rational function and exact disk tests](the-exact-complex-poles-of-the-plastic-subset-count.md)

## Integer samples and an exact finite sum

It suffices to estimate the generating function at **positive integer** values of $t$. One entirely rational sufficient inequality is
~~~math
 2^m\left|\sum_{j=0}^{8m}(-m)^j\frac{(8m)!}{j!}\,b_j\right|
 \le 3^m(8m)!\qquad\text{for all sufficiently large integers }m.       \tag{1}
~~~
Each individual comparison in (1) is finite. Its universal quantifier is the remaining estimate. There is no need to evaluate a large alternating sum with floating-point arithmetic. Indeed $b_j\le2^j$, and the absolute tail beyond $8m$ of $B(-m)$ is at most $(4/3)(e/4)^{8m}$ by the factorial bound and a geometric series. Thus (1) implies $\limsup_m |B(-m)|^{1/m}\le3/2<e^{1/2}$.

The known coefficients through $b_{48}$ allow the six exact comparisons in (1) with $1\le m\le6$. The inequality holds at $m=1,2,3,4$ and fails at $m=5,6$. An eventual bound, or the same bound with any fixed multiplicative constant, suffices for the implication. [Exact sample comparisons](verify_binary_support_through_48.py)

To justify sampling, assume $L\le101/100$ and choose $R'=2$. Put $v_m=B(-m)$ and $G(y)=\sum_{m\ge0}v_m/y^{m+1}$. The kernel
~~~math
                   h(t)=\frac1t+\frac1{1-e^t}
~~~
has a removable singularity at zero and is holomorphic for $|\Im t|<2\pi$. Hence
~~~math
 A(z)=\frac1{2\pi i}\int_{|w|=R'}F(w)h(z-w)\,dw
~~~
is holomorphic for $|\Im z|<2\pi-R'$. Far to the left, expanding both terms in the kernel gives $A(z)=F(z)+e^{-z}G(e^{-z})$. In the second term this uses $`v_m=\int F(w)e^{-mw}\,dw/(2\pi i)`$, which follows from the exponential series. If $\limsup_m |v_m|^{1/m}\le e^{1/2}$, subtracting $e^{-z}G(e^{-z})$ gives the continuation of $F$ to $\Re z<-1/2$ inside the strip. This agrees with the original function in the overlap by continuation to the left along horizontal lines outside the original disk. The strip contains the whole disk of radius $101/100$ and a neighborhood of it. The contour proof of the one-percent result therefore applies. The same sampling argument works for another ray by rotating coordinates before continuing $F$.

## A coefficient inequality with the same one-percent conclusion

Define the forward differences at zero by

~~~math
 e_n=\sum_{j=0}^n(-1)^{n-j}\binom nj b_j .
~~~

**It suffices to bound the positive part of the differences on one residue class modulo five.** More precisely, for any one $`r\in\{0,1,2,3,4\}`$,
~~~math
 \limsup_{\substack{n\to\infty\\ n\equiv r\pmod5}}
          \bigl(\max(e_n,0)\bigr)^{1/n}\le7/4
 \quad\Longrightarrow\quad
 b_n\ge(101/100)^n\text{ for every }n,\quad M(x)\ge101/100\text{ for every }x .
~~~

The same implication holds with the negative part, or with an absolute-value bound on one residue class modulo six. In particular, the single Gram ratio at index $d^2$ is at least $(101/100)^2$ at every admissible degree $d$. The estimate on the forward differences is open. The displayed constants give an implication whose conclusion has no residual search over the original degrees. [Prime-cycle characterization](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md) · [Gram ratios and measure](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## An integer polynomial on two disks

Use the degree-33 monic integer polynomial

~~~math
 Q(z)=z^{21}(z-1)^2\Phi_3(z)\Phi_4(z)\Phi_6(z)\Phi_{10}(z),
 \qquad R=101/100,\quad K=7/4.
~~~

On the closed intersection $E$ of $|z|\le R$ and $|z-1|\le K$ one has $|Q(z)|<15/16$. The choice of cyclotomic factors can be seen on the circle $|z|=1$. There $t=z+z^{-1}$ ranges from $-17/16$ to $2$ on the surviving arc. With $y=t^2-t-1$ the modulus of $Q$ is $|y(y^2-1)|$. Since $|y|\le5/4$ there, the maximum is at most $45/64$. The power $z^{21}$ attenuates the contribution from inside that circle.

For the larger lens $E$, here is an exact bound. Put $u=|z|^2$ and $v=z+\bar z$. If $B(z)=Q(z)/z^{21}=\sum c_j z^j$, write $S_0=2$, $S_1=v$, $S_i=vS_{i-1}-uS_{i-2}$. Then $|Q|^2$ is the rational polynomial

~~~math
 H(u,v)=u^{21}\left(\sum_j c_j^2u^j+
           \sum_{i>j}c_i c_j u^j S_{i-j}\right).
~~~

On the $|z-1|=K$ boundary arc substitute $v=u-33/16$ and $9/16\le u\le R^2$. On the other arc substitute $u=R^2$ and $R^2-33/16\le v\le 2R$. Split each interval into four equal parts. In the Bernstein basis on each part a real polynomial is bounded above by its largest coefficient because the basis functions are nonnegative and sum to one. For the two arcs the resulting upper bounds, rounded upwards to three decimal places, are respectively $818/1000$ and $866/1000$. Both are below $(15/16)^2$. The maximum modulus principle gives the claim throughout $E$. The verifier uses only rational operations. [PARI/GP certificate](verify_binomial_difference_lens.gp)

## From a bound on the differences to a lower bound in every degree

Write $L=\lim b_n^{1/n}$. This limit exists, equals $\inf_{n\ge1}b_n^{1/n}$, and satisfies $L\le M(x)$ for every nontorsion algebraic unit. Also $b_n$ grows faster than every fixed power of $n$. These facts have elementary proofs using independent sublists of powers and submultiplicativity at each fixed unit. [Proofs and the general criterion with any base below two](a-finite-degree-test-from-binomial-differences-of-subset-sum-minima.md)

First suppose $L\le R$ and the upper bound on $e_n$ holds at all indices. The two expansions

~~~math
 F(z)=\sum_{n\ge0} b_n z^{-n-1}
     =\sum_{n\ge0} e_n (z-1)^{-n-1}
~~~

agree near infinity by the binomial theorem. Their domains of convergence contain $|z|>R$ and $|z-1|>K$, respectively. Their overlap is connected, so $F$ extends across the union. By the strict bound on $E$ and continuity, both radii can be enlarged slightly to obtain a lens with boundary $\Gamma$ on which $|Q|\le q<1$. The boundary lies in the domain of $F$.

For an integer polynomial $P=\sum p_jz^j$, the contour integral $`\Lambda(P)=\int_\Gamma P(z)F(z)\,dz/(2\pi i)`$ is the integer $\sum p_j b_j$ by deformation to a large circle. For $0\le j<33$, $|\Lambda(z^jQ^k)|\le C_\Gamma q^k$ with a common finite constant. These integers consequently vanish for every $k\ge k_0$, for one $k_0$ and all 33 choices of $j$. Repeated monic division by $Q$ expands any integer polynomial in powers of $Q$ with remainders of degree below 33. It follows that $\Lambda(z^n Q^{k_0})=0$ for every $n\ge0$.

Thus $Q^{k_0}$ is a constant-coefficient recurrence polynomial for the actual integers $b_n$. Every nonzero root of $Q$ is a root of unity. Solutions of such a recurrence have at most polynomial growth, contradicting the known superpolynomial growth of $b_n$. Hence $L>101/100$ under the stated hypothesis.

## One residue class of differences suffices

Fix $`r\in\{0,\ldots,5\}`$. Write $w=z-1$ and let $\omega=e^{2\pi i/6}$. Near infinity the series using only the differences $e_n$ with $n\equiv r\pmod 6$ is

~~~math
 G_r(w)=\sum_{n\equiv r\ (6)}\frac{e_n}{w^{n+1}}
       =\frac16\sum_{j=0}^{5}\omega^{j(r+1)} F(1+\omega^jw).
~~~

Under the stated one-class estimate the left side is holomorphic on $|w|>K$. For such a $w$, at most one of the six points $1+\omega^jw$ is in $|z|\le R$. Indeed $|1+w|\le R$ puts the argument of $w$ within angle $\theta$ of the negative real axis, where

~~~math
 \cos\theta \ \ge\ \frac{1+|w|^2-R^2}{2|w|}
             \ \ge\ \frac{1+K^2-R^2}{2K}
             \ >\ \frac{\sqrt3}{2}.
~~~

The middle expression increases with $|w|$ for $R>1$, and the last inequality follows by squaring the rational quantities. The allowed angular interval has length less than $\pi/3$. If $F(1+w)$ is the missing value, the filter identity expresses it using the five known values and $G_r$. The identity agrees with the original function wherever all six points are outside the first disk. This follows by continuing in from infinity on a ray: for $|w|>K>1$ each distance $|1+t\omega^jw|$ increases as $t\ge1$ increases. Thus $F$ again extends to the union of the exteriors, and the same degree-33 recurrence argument applies. The consequence is a uniform bound in every original degree from one arithmetic progression of differences.

## One side of the alternating sum

Fix a residue $r$ modulo five and suppose only the positive parts on that class have exponential rate at most $K$. Write $c_j=e_{5j+r}$ and $c_j^{\pm}=\max(\pm c_j,0)$. Under the contrary assumption $L\le R$, the series $A(u)=\sum_j c_j u^j$ continues along the entire positive interval $0<u<K^{-5}$. Indeed substitute $w=t> K$ into the five-term root-of-unity filter, which equals $t^{-r-1}A(t^{-5})$ near infinity. For every fifth root of unity $\eta$,
~~~math
 |1+\eta t|^2\ge 1+t^2-2t\cos(\pi/5)>R^2 .
~~~
The last inequality follows already with $\cos(\pi/6)$ in place of $\cos(\pi/5)$ by the rational comparison in the preceding section. Thus each of the five terms involving $F$ is holomorphic in a neighborhood of every point of this ray. Taking the positive real branch of $u^{-1/5}$ gives the asserted continuation.

The series for $c_j^+$ converges on $|u|<K^{-5}$ by hypothesis. Its difference from $A(u)$ gives a continuation of the series for $c_j^-$ throughout the positive interval. A series with nonnegative coefficients and finite positive radius is singular at the positive endpoint of its disk of convergence, by Pringsheim's theorem. Hence the negative-part series also has radius at least $K^{-5}$. This gives the absolute-value estimate at the same fifth progression. The preceding arc argument applies with five in place of six, since its angular interval has length less than $\pi/3<2\pi/5$. This proves the one-sided implication. Exchanging the two signs gives the other version. [Pringsheim's theorem, Flajolet and Sedgewick, Theorem IV.6](https://ac.cs.princeton.edu/home/AC.pdf)

## Removing oscillations from a known minimizing unit

The implication can be applied after a finite linear combination of shifts. Let $S$ act on sequences by $(Sb)_n=b_{n+1}$. Choose a monic integer polynomial $D$ whose irreducible factors are cyclotomic, equal to $X$, or have a root of modulus greater than $R$. Let $a=D(S)b$. The same one-sided estimate for the binomial differences of **this** sequence on one residue class modulo five gives the all-degree conclusion. The absolute-value version on one class modulo six also applies.

Indeed if $L\le R$, the series of $a_n$ at infinity converges on $|z|>R$ since it uses finitely many shifts of $b_n$. The contour proof gives $Q(S)^{k_0}a=0$ at every index. Consequently $Q(S)^{k_0}D(S)b=0$. Every pole of the series for $b_n$ is a root of that polynomial, and all conjugates of a pole are poles by rationality over $\mathbb Q$. The assumption $L\le R$ excludes each irreducible factor with a conjugate outside that circle. The surviving poles are roots of unity or zero, again contradicting superpolynomial growth.

There is a useful choice of $D$ for the finite minima computed here. Define

~~~math
 \begin{aligned}
 U(X)={}&X^{19}-X^{18}+X^{16}-X^{15}+X^{13}-X^{12}
          -X^{10}+X^9-X^7-X^2+X-1,
 \\ D(X)={}&(X-1)^3(X^2+X+1)(X^3-X-1)U(X).
 \end{aligned}
~~~

The degree-19 factor is irreducible, monic, and negative at $101/100$. It therefore has a real root larger than $101/100$, as does $X^3-X-1$. For the plastic number the ordinary binomial differences have exponential base greater than two. The finite recurrence $D(S)$ annihilates its support counts from index nine on. Thus taking $a_n=(D(S)b)_{n+9}$ removes that known source exactly. The extra shift introduces only a power of $X$ into the recurrence proof. For the true minima the certified $b_0,\ldots,b_{56}$ give $a_0=\cdots=a_{20}=0$. The first remaining value uses $b_{57}$. A uniform estimate on the differences of $a$ would pass directly from ordinary finite-group counts to a lower bound in every degree. [Exact transfer calculation for the plastic number](the-exact-complex-poles-of-the-plastic-subset-count.md) · [Exact minima through 56](the-exact-minimum-subset-sum-series-for-units-of-pisot-measure.md)

This agreement provably ends. For the degree-ten Salem number $\tau$ defined by $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ one has $7/6<\tau<33/28$, by the signs at the endpoints. The plastic number exceeds $33/25$. At $n=512$,
~~~math
 Y_n(\tau)\le1+6n^9(33/28)^n < (33/25)^n < Y_n(\rho).
~~~
The first bound follows from the nonzero integer norm of a signed word: any distinct real endpoints are separated by at least $n^{-9}$ and are in an interval of length $(\tau^n-1)/(\tau-1)$. For the last inequality consecutive real gaps are at most one. The middle comparison is rational. Thus at least one of $a_{13},\ldots,a_{476}$ is nonzero. Otherwise monicity of the degree-27 recurrence and equality at widths 9 through 35 would force $b_n=Y_n(\rho)$ through width 512. The sharper comparison $b_{236}<Y_{236}(\rho)$ now implies that at least one of $a_{21},\ldots,a_{200}$ is nonzero. [Sharper width bound](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md) · [Norm and gap estimates](equal-degree-subset-sum-series-with-opposite-square-root-tests.md#growth-at-a-common-index)

There is a shorter filter that **retains the expanding root** of the plastic polynomial. Keep only $U(S)$ and take $K=351/200$ in place of $7/4$. For this radius use $z^2Q(z)$ in the contour proof. The same four-interval computation gives upper bounds $926/1000$ and $908/1000$ on the squared modulus on the new boundary arcs. The angular comparison still holds because $(1+K^2-R^2)/(2K)$ increases with $K$. It follows that an upper bound of $351/200$ on the positive-part rate of the differences of $U(S)b$ along one fifth progression implies $M(x)\ge101/100$ in all degrees.

For the entire plastic sequence, the ordinary binomial differences after this shorter filter have rate strictly below $351/200$. The surviving recurrence roots are $1$, the primitive cube roots of unity and the roots of $X^3-X-1$. The largest distance of these roots from one is $\sqrt{1+\rho+1/\rho}$. Indeed for either nonreal cubic conjugate $\alpha$ one has $\alpha+\bar\alpha=-\rho$ and $|\alpha|^2=1/\rho$. Since $1<\rho<53/40$, its squared distance is less than $1+53/40+40/53<(351/200)^2$. The factor $U$ is coprime to the cubic, so this filtering preserves the real growing mode $\rho^n$. This gives an infinite model where the proposed signed-sum bound holds while the leading exponential contribution remains present. [Exact lens bounds](verify_binomial_difference_lens.gp) · [Factored generating function](the-exact-complex-poles-of-the-plastic-subset-count.md)

## What the computed differences certify

Using the exact minima through width 48 gives $e_{47}=12{,}148{,}127{,}820$ and $e_{48}=-9{,}057{,}718{,}911$. The maximum of $|e_n|(4/7)^n$ for $0\le n\le48$ occurs at $n=15$ and equals $4560(4/7)^{15}<26/25$. These values give the proposed cancellation estimate on that finite range. The theorem needs its exponential rate as $n$ tends to infinity. For example, a proved recurrence for the actual differences with a certified growth bound would supply it. The known square-root crossing at width 48 is a separate unconditional consequence of the finite calculation. [Exact minima and reproducible computation](binary-subset-sum-minima-through-width-48.md)
