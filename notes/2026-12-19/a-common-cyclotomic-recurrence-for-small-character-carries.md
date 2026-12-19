# A common cyclotomic recurrence for small character carries

Suppose a centered word satisfies an integer recurrence modulo one. A nonzero integer error in one row costs at least the reciprocal squared norm of the coefficients. This can be exponentially small. We replace the polynomial by a single multiple chosen before seeing the word. Every error for the original recurrence then satisfies a common **cyclotomic** recurrence over the integers, as long as the word has sufficiently small total energy. The width needed is polynomial in the degree, with no coefficient norm in the bound.

One consequence concerns the [largest fraction of phase energy](../2026-12-18/the-largest-fraction-of-square-phase-energy-at-an-ordinary-power.md). It gives a lower bound on ordinary binary growth at the same prime. At the square lengths of the [ordered character test](../2026-12-18/an-ordered-character-test-without-a-reserve-of-middle-powers.md), we determine that fraction to within $O((\ln k)^4/k)$ on every early collision with a low reading. This applies even when the irreducible factor detected by the collision has very large coefficients.

The [last part](#eliminating-the-outside-carries-in-the-ordered-test) removes the outside carries in a two-sided test, including the cyclotomic corrections. It also eliminates every root on the unit circle. The remaining data are the growing modes extrapolated across two gaps, with the previous middle readings still taken modulo one.

## Statement

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit, with degree $d$ and $H=\ln M(P)\le\ln 2$. Put

~~~math
    \lambda=1-e^{-2H},\qquad D=d\ln(3W),\qquad s=D/W .
~~~

For an integer $W$ use all words $t\in[-1/2,1/2]^W$ for which $P(S)t$ is integral on every supported row, with $S$ the forward shift. Set $E=\sum_j t_j^2$. Our bounds apply simultaneously to all such words, including every centered character at every prime root of $P$.

There are absolute constants $C,C_0$ such that when $s$ is sufficiently small, with

~~~math
    b=\begin{cases}
       \lambda+Cs & W\ge C_0 d\ln^7(3W),
       \\ \lambda+Cs/(\lambda+\sqrt s) &\text{otherwise},
    \end{cases}
~~~

we have

~~~math
                 \boxed{\quad\max_j t_j^2\le b E .\quad}               \tag{1}
~~~

The same bound holds with each $t_j^2$ replaced by $\sin^2(\pi t_j)$ on both sides. Indeed the ratio of the latter function to the former decreases with $|t_j|$.

If $b\le 1/2$ there is an integer polynomial $Q$, depending on $P,W$ only, of degree $O(D)$ with

~~~math
    E<\frac1{4b}
       \quad\Longrightarrow\quad
       Q(S)\big(P(S)t\big)=0\quad\text{over }\mathbb R .              \tag{2}
~~~

In the first range $W\ge C_0 d\ln^7(3W)$, $Q$ is a product of cyclotomic polynomials, possibly with repetitions or empty. Thus every carry sequence in (2) extends to a quasipolynomial sequence on the integers, with the same period bound for every word. Indeed a power of $T^r-1$ is divisible by $Q$ for a common multiple $r$ of the orders of its roots. The extension is obtained by the recurrence, and on each residue class the corresponding finite differences vanish. In the second range the extra polynomial satisfies $\ln M(Q)\ll s/(\lambda+\sqrt s)$.

In particular, if $H\to0$ in the first range, every fixed energy budget is covered eventually. The cutoff in (2) is $(1+o(1))/(8H)$ as $W\to\infty$ there. In terms of binary Fourier loss $-\sum_j\ln|\cos(\pi t_j)|$ this includes losses below $(1-o(1))\pi^2/(16H)$ by the quadratic lower bound on the loss. The [fixed-polynomial compactness argument](../2026-12-18/a-degree-independent-loss-before-binary-fourier-phases-can-wrap.md) eventually makes the original errors zero. Here the width and polynomial may grow together.

## Choosing one multiple whose errors cost a constant

For a nonzero polynomial $F$ let $T_F(j)$ be the Euclidean volume of its first $j$ coefficient shifts, with $T_F(0)=1$. The successive log ratios decrease and are at least $H_F=\ln M(F)$. Indeed the ratio is the minimum coefficient norm of $F$ times a real monic polynomial of degree $j-1$, for real $F$. Shifting gives monotonicity, and Jensen and Parseval give the lower bound. For $w>d$,

~~~math
                  \ln T_P(w-d)\le(w-1)H+(d/2)\ln w.                  \tag{3}
~~~

One proof uses the matrix of powers through exponent $w-1$ evaluated on the $d$ roots. Its kernel has the shifts of $P$ as a basis, with minor one on the last $w-d$ columns. Complementary minors therefore identify the volume of the shifts with the row volume of the evaluation matrix divided by the absolute Vandermonde determinant. The latter is at least one by the integral nonzero discriminant. Hadamard on the rows gives (3).

Set $\rho=\lambda+\sqrt s$ and $L=\lfloor 10^{-8}\rho W\rfloor$. In what follows $L/D$ is sufficiently large, as follows by taking $s$ sufficiently small. At every integer width $w$ in $[L,2L]$ let $\mathcal L_w$ be all integral multiples of $P$ of degree below $w$, viewed in $\mathbb Z^w$. Minimize

~~~math
            4(w-\mathop{\mathrm{rank}} A)+\ln\det A,\qquad
                            A\subseteq\mathcal L_w                   \tag{4}
~~~

over sublattices, using covolume in the span and $\det 0=1$. Choose a minimizer $A_w$ of largest rank. Existence follows from integrality of squared covolumes. The lattice is saturated in $\mathbb Z^w$ since saturation stays in $\mathcal L_w$ by Gauss's lemma and lowers the objective for a proper enlargement at fixed rank.

Here is the useful consequence of (4). For any real word $z$ of this width whose pairing with $\mathcal L_w$ is integral,

~~~math
       \|z\|_2\lt e^{-4}\quad\Longrightarrow\quad z\perp A_w .            \tag{5}
~~~

Indeed if the pairing is nonzero on $A_w$, its kernel $B$ there has rank one less. By (4), $\det A_w/\det B\le e^4$. A generator modulo the kernel projects to a vector of this length perpendicular to the kernel inside the span. Its pairing with $z$ is a nonzero integer, proving (5).

Both zero paddings of $A_w$ are contained in $A_{w+1}$. To see this, intersect the padded lattice with $A_{w+1}$ and take the sum as well. The product of the two new covolumes is at most the old product, by projecting off the common part and using the volume inequality for concatenated lists. View the intersection at the shorter width, dividing by $T$ for a left padding. The sum of the two rank penalties is unchanged. Both new lattices must be minimizing, so maximal rank at $w+1$ and saturation prove containment.

Write $`r_w=w-\mathop{\mathrm{rank}}A_w`$. Testing the full lattice in (4) and using (3) gives

~~~math
         4r_w+\ln\det A_w\le wH+O(D).
~~~

In particular $r_L<L/2$. The two padded copies of a nonzero span generate at least one more dimension by comparing highest degrees. Thus $r_w$ decreases weakly and there is an $\ell\in[L,2L)$ with $r_\ell=r_{\ell+1}$. At this width the span of $A_\ell$ consists of consecutive shifts of one primitive polynomial $F$. Indeed for a rational polynomial space $V$ of dimension $h$ with $\dim(V+TV)=h+1$, the subspace of elements whose shifts stay in $V$ has dimension $h-1$. When $h>1$ that subspace and its shift span $V$, so induction starting at a line gives the assertion. The first and last coordinates are both active. For example if the last were identically zero, shifting the entire lattice one place within the width would give another minimizer. The intersection and sum argument at equal widths would contradict maximal rank. The first coordinate follows by shifting back.

Consequently $F$ has degree $r=r_\ell$, is divisible by $P$, and its $\ell-r$ shifts are a lattice basis by saturation and Gauss's lemma. Choose positive leading coefficient. Using $T_F(\ell-r)=\det A_\ell$ gives

~~~math
     (4-H)r+(\ell-r)(H_F-H)
        +\big(\ln T_F(\ell-r)-(\ell-r)H_F\big)\ll D .                \tag{6}
~~~

All terms are nonnegative. Therefore $r\ll D$, the last parenthesis is $O(D)$, and $0\le H_F-H\ll D/L$. Write $F=PQ$. Since $D/L\ll\sqrt s$, for sufficiently small $s$ both end coefficients of $Q$ have absolute value one by the measure bound and $F(0)\ne0$. In particular $F$ is monic with unit constant term.

In the first range of the theorem, [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) gives $\lambda\gg(\ln(3W))^{-3}$, and any nontorsion unit factor of $Q$ has log measure $\gg(\ln(3W))^{-3}$ too. But $D/L\ll s/\lambda\ll C_0^{-1}(\ln(3W))^{-3}$. Taking $C_0$ sufficiently large excludes such a factor. Hence $Q$ is cyclotomic in the stated sense and $H_F=H$.

## Extending the recurrence in two steps

For a real solution of $F(S)u=0$ on $m>r$ consecutive sites the square of either endpoint is at most $\beta_m$ times its total squared norm, where

~~~math
            \beta_m=1-\frac{T_F(m-r-1)^2}{T_F(m-r)^2}.
~~~

Indeed only the outermost shift in the row basis uses that endpoint, with coefficient of absolute value one. Projecting the corresponding coordinate vector onto the row span gives the appropriate diagonal entry of the inverse row Gram matrix, namely the ratio of the principal minor to the determinant. Subtract from one to get the projection onto the solution space.

The $\beta_m$ decrease weakly. By (6) and decreasing log ratios, for $m\ge\ell$ we have

~~~math
                  \beta_m\le1-e^{-2H_F}+O(D/m).                      \tag{7}
~~~

For instance the sum of the excess log ratios through $\ell-r$ is $O(D)$, so the last one is $O(D/\ell)$. For $m$ much larger than $\ell$ this observation alone does not give $O(D/m)$. We use the [Gram increment estimate (1)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md) with the same polynomial $F$ on both sides, $k=\ell-r\ge4r$ and $j=m-r$, when $j\ge4k$. This gives (7) using (6). For the intervening widths monotonicity suffices.

Set $m_0=\lfloor W/128\rfloor$. Choosing the absolute constants in the statement sufficiently large, and then the bound on $s$ sufficiently small, gives

~~~math
      \rho\le2b,\qquad
      \beta_\ell\le\min(4/5,2b),\qquad \beta_{m_0}\le b.               \tag{8}
~~~

In the second range this follows because $D/L\ll s/\rho$ and $\sqrt s\le\max(\lambda,2s/\rho)$. In the first range $H_F=H$ and $D/L\ll s/\lambda$ can be made arbitrarily small compared with $\lambda$ by increasing $C_0$. Here $\sqrt s\le\lambda$, and the estimate at $m_0$ costs just $O(s)$.

If $E\ge1/(4b)$, (1) follows from centering. Assume $E<1/(4b)$. Choose a site of maximum absolute value and orient the word so that at least half the length remains from this site, including the site. The argument uses both endpoint inequalities and works unchanged with the reversed unit polynomial, since the coefficients and windows in (5) can be read in the original orientation.

In this half take 64 disjoint intervals of length $m_0$. One of them, $J$, has energy at most $E/64$. Split it into $\lfloor m_0/\ell\rfloor$ disjoint complete intervals of size $\ell$ and discard the remainder. Some complete interval has energy at most

~~~math
          \frac{E}{64\lfloor m_0/\ell\rfloor}
                \le 10 E\ell/W< e^{-8}
~~~

by $\ell\le2\cdot10^{-8}\rho W$ and (8). The word there pairs integrally with all of $\mathcal L_\ell$. Thus (5) gives the **exact real** recurrence $F(S)t=0$ on this interval.

Extend that real solution in both directions on $J$. At each step the next actual value is congruent to the real prediction modulo one since $F$ has unit endpoints and the original word obeys the recurrence modulo one. At a first mismatch let $a$ be the predicted value. Then $|a|\ge1/2$. The energy on the preceding $\ell$ matching sites, in the direction of extension, is at least

~~~math
           (\beta_\ell^{-1}-1)a^2\ge\frac1{40b}
~~~

by (8) and the endpoint estimate on $\ell+1$ sites. This exceeds $E/64$. Therefore the exact real recurrence holds on all of $J$.

Extend from $J$ toward the maximum. If the maximum is already in $J$, one of the two directions in $J$ gives an endpoint interval of at least $m_0/2$ sites at the maximum. In this case use $\beta_{\lfloor m_0/2\rfloor}\le b$, which follows from (7) with the same choice of a sufficiently large $C$. If we reach the maximum from outside it with no mismatch, use the endpoint inequality on the extended interval. In either case (1) follows. At a first mismatch before or at the maximum, the preceding $m_0$ matching sites in the direction of extension have energy at least $(b^{-1}-1)/4$, and are disjoint from the maximum. Adding the squared maximum, which is at most $1/4$, again proves (1).

Finally suppose $b\le1/2$. At the first mismatch in **either** direction from $J$ the energy including that site would be at least

~~~math
    (b^{-1}-1)|a|^2+(1-|a|)_+^2\ \ge\ 1/(4b),\qquad |a|\ge1/2 .
~~~

The minimum occurs at $|a|=1/2$ since $b\le1/2$. This rules out every mismatch and proves (2).

## One interval at the prime of the ordered test

At an odd prime $p$ and $x\ne0$ put $t_j(h)=\langle h x^j/p\rangle$ in centered turns. Let $\Lambda_W$ be the maximum over $h\ne0$ and $0\le j<W$ of $t_j(h)^2/\sum_{i<W}t_i(h)^2$. Write $A_W$ for the analogous maximum with squared sines, restricting the numerator to the **last** site. If $P(x)=0\bmod p$, then (1) gives $A_W\le\Lambda_W\le b$. In the other direction, for $d<W$ and

~~~math
                  p> W^{12d}\exp((W-1)H)
~~~

we have $A_W\ge\lambda-O(W^{-2})$. To see this, take a real solution of $P(S)u=0$ of norm one with last value at least $\sqrt\lambda$, using the endpoint projection formula and Jensen for $P$. Divide by $W$. Every modular relation through width $W$ with coefficients bounded by $W^{10}$ is divisible by $P$, by the absolute algebraic norm bound $(W^{11})^d\exp((W-1)H)<p$. Thus [the Fejér approximation (7)](../2026-12-18/an-ordered-character-test-without-a-reserve-of-middle-powers.md#turning-real-predictions-into-actual-prime-cycle-characters) supplies one frequency with total Euclidean error $O(W^{-9/2})$ in turns. This row has norm $W^{-1}+O(W^{-9/2})$ and its entries have size $O(W^{-1})$. Replacing each squared turn by its squared sine multiplies it by $\pi^2(1+O(W^{-2}))$. This proves the bound.

Now take $n=k^2$, $2^{n-1}<p<2^n$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Suppose a collision occurs by width

~~~math
      w=k\lceil\log_2 k\rceil^2+2k,\qquad
      W=\left\lfloor\frac{n}{4\ln w}\right\rfloor .
~~~

These include all the colliding tests in the ordered criterion. Choose the irreducible factor $P$ supplied by the [short collision lift](../2026-12-18/the-overlap-of-two-translated-binary-count-tables.md#returning-to-one-prime-cycle), of degree $d<w$ and $H\le(\ln w)/2$. It is a nontorsion unit polynomial. The lower estimate at $W$ applies because $12d\ln W=o(n)$ and $WH\le n/8$.

If $A_W\le1/2$, then $H\le(\ln 2)/2+O(W^{-2})$. The lower estimate therefore applies at $n$ as well. Both widths are in the first range of (1), and we obtain

~~~math
   \boxed{\displaystyle
      \max_{R\in\{W,n\}}
          \max\big\{|A_R-\lambda|,\ |\Lambda_R-\lambda|\big\}
             \ll\frac{(\ln k)^4}{k}.}                                \tag{9}
~~~

This extends the comparison of the two lengths to collisions through order $`\sqrt n\,\ln^2 n`$. On any sequence with $A_W\to0$, all characters with bounded energy on the full word have integer $P$-errors satisfying one common cyclotomic recurrence. The same holds on every translate of that word. One may also apply (2) separately to the two outside blocks of the ordered test if their length is increased to $k\lceil\log_2 k\rceil^{11}$ while retaining the collision hypothesis at $w$.

A fixed positive lower bound on $A_W$ throughout these colliding tests would give uniform exponential growth. Indeed (9) and the lower estimate at $W$ make $A_W\to0$ equivalent to $H\to0$ along such a sequence. Under failure of uniform growth the [reduction to the fixed lengths](../2026-12-18/matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths) gives exactly such tests by reducing degree-$`k`$ units of log measure tending to zero. For these choices the short collision polynomial vanishes at the original unit by the same norm estimate, and one takes its original minimal polynomial as $P$. Conversely the [all-prime equivalence](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md) excludes such units under growth. The uniform lower bound remains open. The next section handles unpaid gaps by retaining the actual reductions modulo one in the middle.

## Eliminating the outside carries in the ordered test

Here the outside width $W$ is a free parameter again. Fix $k\ge1$ and put

~~~math
       L_0=[-W-k,-k),\qquad I=[0,k),\qquad R_0=[2k,2k+W).
~~~

At a site $i\in I$ with any previously paid set $`B\subseteq I\setminus\{i\}`$, use the following score in turns. For a pair of frequencies let $u_j=\xi x^j/p$, $v_j=\eta x^j/p$ modulo one and let $`\|a\|`$ denote distance to the nearest integer. Define

~~~math
   J_p(i,B)=\max_{\xi,\eta}
    \frac{\|u_i+v_i\|}
         {\left(1+\sum_{j\in L_0}\|u_j\|^2
                  +\sum_{j\in R_0}\|v_j\|^2
                  +\sum_{j\in B}\|u_j+v_j\|^2\right)^{1/2}} .        \tag{10}
~~~

Keeping this score above a positive constant is equivalent, with a change of constant, to the original squared-sine test. One way follows from $`2\|a\|\le|\sin(\pi a)|\le\pi\|a\|`$. For the other way multiply both frequencies by the same integer to put the target at distance at least $1/6$, as in [the original rescaling argument](../2026-12-18/an-ordered-character-test-without-a-reserve-of-middle-powers.md#random-thinning-at-a-fixed-score).

Define $J_\infty(i,B)$ by an experiment with **only the roots off the unit circle**. Allow pairs of real sequences

~~~math
      u_j=\sum_{P(z)=0,\ |z|>1} a_z z^j,\qquad
      v_j=\sum_{P(z)=0,\ |z|<1} c_z z^j
~~~

with conjugate coefficients at conjugate roots. Maximize the expression (10), replacing the two outside sums by the real energy

~~~math
                  E_\infty=\sum_{j<-k}u_j^2+\sum_{j\ge2k}v_j^2 .
~~~

The target and all earlier sites in $B$ are still reduced modulo one. These sequences decay at their respective infinite ends. One may choose the two sets of coefficients anew at every step.

**Uniform comparison.** Suppose $W\ge C_0d\ln^7(3W)$, $b\le1/2$, $kD/W$ is sufficiently small, $P(x)=0\bmod p$ and

~~~math
               p>(W+2k)^{12d}\exp((W+2k)H).
~~~

Then simultaneously for every $i,B$,

~~~math
    J_\infty(i,B)-O(W^{-4})\le J_p(i,B)
       \le\max\left\{\sqrt b,\ J_\infty(i,B)+O\left(\sqrt{kD/W}\right)\right\}.
                                                                         \tag{11}
~~~

In particular the error in eliminating the carries is small even when the real values predicted in the gap are exponentially large. The proof compares the entire list of future readings together, before reducing those values on the circle.

### Comparing two ellipsoids of future predictions

For a real unit polynomial $F$ as in (6) use the finite real solution space of $F(S)u=0$ with inner product given by the first $W$ sites. Let $A_F$ map those solutions to the next $g=2k$ readings and set $`K_F=A_F A_F^*`$, using the specified inner product. Define $A_\infty,K_\infty$ for $P$ in the same coordinates with **all** sites before the first future reading used in the inner product, extending to minus infinity. The square-summable solutions there are exactly the displayed modes for $u$. Indeed the coefficients of the distinct root modes times $z^j$ can be recovered from $d$ consecutive entries by a fixed Vandermonde inverse. Square summability toward minus infinity forces every coefficient with $|z|\le1$ to vanish.

For the finite model,

~~~math
     \det(I+K_F)
         =\frac{T_F(W+g-r)^2}{T_F(W-r)^2}
         \le\exp(2gH+O(gD/W)).
~~~

For the equality take a basis of solutions defined by the first $r$ values. Each added row multiplies the Gram determinant of these evaluation columns by the reciprocal of one minus the endpoint leverage, by the determinant lemma. The formula for $\beta_m$ telescopes. For the inequality use the log ratio estimate in (7) and $H_F=H$.

For the infinite model $\det(I+K_\infty)=\exp(2gH)$. Indeed apply the same formula for $P$ with the past length tending to infinity. The successive log ratios tend to $H$ by (3) and monotonicity. For fixed future coordinates the images of the past unit balls decrease to the image of the infinite past unit ball. This follows by keeping the last $d$ past coordinates in a fixed compact set and taking a convergent subsequence, then bounding the energy on every finite past. Thus the support functions converge, giving convergence of the matrices by polarization.

Every infinite past solution for $P$ of energy at most one is allowed by the finite $F$ model, since $P\mid F$. Hence $K_\infty\preceq K_F$. Comparing determinants bounds every eigenvalue of $(I+K_\infty)^{-1/2}(I+K_F)(I+K_\infty)^{-1/2}$ between one and $1+\delta$ where $\delta=\exp(C_1gD/W)-1$ for an absolute $C_1$. In particular,

~~~math
                      K_F\preceq (1+\delta)K_\infty+\delta I.        \tag{12}
~~~

For every finite prediction $y$ at past energy $E_0$ there is therefore an infinite prediction $y'$ with

~~~math
   \text{infinite past energy}\le(1+\delta)E_0,\qquad
                            |y'-y|_2^2\le\delta E_0 .                \tag{13}
~~~

Indeed the right side of (12) is the matrix of the map $`(a,z)\mapsto\sqrt{1+\delta}A_\infty a+\sqrt\delta\,z`$ times its adjoint. Comparing support functions puts the image of the finite unit ball inside the image of this joint unit ball. Scaling gives (13). The identical proof with reciprocal polynomials handles predictions toward the left.

### Comparison after reducing the earlier sites

For (10) write $E_0$ for the total outside energy. If $E_0\ge1/(4b)$ the score is at most $\sqrt b$. Otherwise (2) makes both centered outside words exact real solutions of $F=PQ$. Their real continuations agree modulo one with the true readings through the gaps and middle by the unit endpoints. Apply (13) at both ends. The combined middle readings before taking centered representatives change by a vector of norm at most $\sqrt{2\delta E_0}$, and the total outside cost increases to at most $(1+\delta)E_0$.

If $Z$ was the denominator in (10), the new denominator is at most $(1+O(\sqrt\delta))Z$ by the triangle inequality and $\sqrt{E_0}\le Z$. The target distance decreases by at most $\sqrt{2\delta}Z$. Since $J_\infty\le1/2$, this proves the upper estimate. In the opposite direction apply the same Fejér approximation used above, separately on $[-W-k,k)$ and $[0,2k+W)$, to the two infinite solutions. Their outside energy can only decrease on restriction and reduction modulo one. The approximation increases the denominator and decreases the numerator by at most $O(W^{-9/2})$ each. This proves (11).

For example, in the sequence obtained from failure of growth one may take $d=k$, $W=k^3$ and reduce at primes of bit length $k^4$. The [reducing-prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies since $k\ln(k^4)=o(k^4)$, with injectivity on the middle by the norm bound. Then the two scores differ by $o(1)$ uniformly over all choices of previously paid positions. No restriction on their order or on the size of predicted values inside either gap is needed.

## A direct growth criterion on the two infinite ends

In the infinite model alone, for every $k$, every ordered list of distinct middle sites and every $0<u\le1/2$,

~~~math
             \#\{i:J_\infty(i,B_i)\ge u\}\ll kH/u^2 ,                \tag{14}
~~~

where $B_i$ consists of the earlier sites. On the other hand in natural order every site has score at least

~~~math
                     (4+(e^{2H}-1)^{-1})^{-1/2}.                     \tag{15}
~~~

For (15) predict just one site from its entire past using the growing modes. The formula for $\det(I+K_\infty)$ at $g=1$ says that the squared norm of this functional is $e^{2H}-1$. Scale its extremizer to give value $1/2$ and set the second sequence to zero. The denominator charges at most the whole past energy plus one.

To prove (14), discard sites below threshold, which can only improve later scores. Write $a_i$ for the vector representing the combined value $u_i+v_i$ on the direct sum of the two real coefficient spaces with the energy inner product. Let $A$ have the $`a_i^*`$ as rows for the remaining sites. Then

~~~math
                    \ln\det(I+AA^*)\le 8kH .
~~~

Each end separately has log determinant at most $4kH$ by retaining just these sites out of its $2k$ future readings. For positive semidefinite matrices $X,Y$, $\det(I+X+Y)\le\det(I+X)\det(I+Y)$, by factoring out $I+X$ and using $Y^{1/2}(I+X)^{-1}Y^{1/2}\preceq Y$.

Independently retain these sites with probability $v=u^2/100$ and observe the sum of their independent fair bits times $a_i$ plus independent centered Gaussian noise with covariance $vI$. The mask is known. The expected information about the bits is at most

~~~math
     \frac12\mathbb E\ln\det\left(I+\frac1{4v}
                         \sum_{\text{retained }i}a_i a_i^*\right)
      \le\frac12\ln\det(I+A^* A)\le4kH
~~~

by Gaussian maximum entropy, concavity and the determinant identity for rectangular matrices.

At each selected site take a witnessing coefficient vector $z$ and write $`a=\|\langle z,a_i\rangle\|`$. It is positive. Multiply $z$ by an integer no greater than $1/a$ to put this target distance at least $1/6$. For the resulting vector $z'$,

~~~math
      |z'|_2^2+\sum_{j\in B_i}\|\langle z',a_j\rangle\|^2
                                    \le u^{-2}.
~~~

Indeed before multiplication the left side is at most $a^2/u^2$. Add the retained bits in the list order. Given retention of the target, the expected sum of the squared sines on earlier retained sites at $z'$ is at most $\pi^2/100$. With probability at least $1/2$ that sum is at most $1/2$. The corresponding squared modulus of the characteristic function of the previous sum including Gaussian noise, evaluated at $2\pi z'$, is at least $\exp(-4\pi^2/100)/2$. The two conditional laws for the target bit therefore have total variation bounded below by an absolute constant by testing this character. Pinsker gives an absolute positive entropy increment. The sum of the increments telescopes from the Gaussian noise entropy, proving (14).

In particular one may set $k=d$ throughout. A uniform positive fraction of sites with scores bounded below in some order is equivalent to uniform exponential ordinary growth, by (14), (15) and the all-prime equivalence. This version uses only the growing and decaying roots, two square-summable real tails and distances to integers on the earlier middle readings. The missing step is a uniform construction of such an order and coefficients for the root sets of integral unit polynomials.
