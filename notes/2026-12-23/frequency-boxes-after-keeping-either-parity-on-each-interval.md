# Frequency boxes after keeping either parity on each interval

Let $p$ be an odd $N$-bit prime and $x$ a residue of order at least $N$. Write $`A_m(y)`$ for the subset sums of the first $m$ powers of $y$, starting with one. Use natural logarithms and put

~~~math
  S=\ln |A_N(x)|,\qquad \sigma=S/N,\qquad
  R=2S-\ln |A_N(x^2)|.
~~~

Assume $\sigma\le(\ln2)/2$. Then $R\gg1$. Fix $1\le L\le 2N$ and partition $[0,L)$ into $b$ consecutive intervals of integers. Let $I\subseteq[0,L)$ contain **all positions of at least one parity on each interval**. The parity may change between intervals. The full interval and the even positions both work with $b=1$.

Write $e(u)=\exp(2\pi i u)$, and let $`\|u\|`$ be distance to the nearest integer. For $`0<\rho\le1/8`$ consider two frequency sets, both including zero,

~~~math
 \begin{aligned}
 B_I(\rho)&=\{\xi\bmod p:\ \|\xi x^i/p\|\le\rho
                                         \text{ for all }i\in I\},
 \\ C_I(\rho)&=\left\{\xi\bmod p:\left|\sum_{i\in I}e(\xi x^i/p)\right|
                                      \ge(1-\rho^2)|I|\right\}.
 \end{aligned}
~~~

**Theorem.** For either $`D=B_I(\rho)`$ or $`D=C_I(\rho)`$,

~~~math
 \boxed{\displaystyle
       \ln\frac p{|D|}=L\sigma+
                O\big(L\rho+R(b+\ln(1/\rho))\big).}                  \tag{1}
~~~

The error is uniform over all lengths, partitions, masks and radii. Moreover $`B_I(\rho)`$ is covered by at most

~~~math
          \exp\big(O(L\rho+R(b+\ln(1/\rho)))\big)                       \tag{2}
~~~

translates of the **full** box $`B_{[0,L)}(\rho)`$. Thus the same number of lists of phases at the omitted sites suffice to predict all those phases up to error $\rho$ in turns. We also give a ratio estimate for successive lengths in (9).

## Counting on masks that change parity

We use [the doubling and two-block bounds (6) and (6a)](../2026-12-18/what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#small-sums-of-copies-of-the-whole-support) with stride two and deficit $R/2$. They give $`\ln |A_m(x)|\le m\sigma+5R`$ for $m\le N$. Taking $m=1$ shows $5R\ge\ln2-\sigma$. Splitting at $N$ extends the upper bound through $2N$. Now $`A_{2N}(x)`$ contains $`A_N(x^2)`$, and $`A_j(x^2)`$ is contained in $`A_{2j}(x)`$. Splitting at $m$ and $j$ respectively and using the upper bounds on the remainders gives

~~~math
 \begin{aligned}
  m\sigma-6R\le\ln|A_m(x)|&\le m\sigma+5R &&(0\le m\le2N),
 \\ 2j\sigma-6R\le\ln|A_j(x^2)|&\le 2j\sigma+5R &&(0\le j\le N).
 \end{aligned}                                                       \tag{3}
~~~

In particular the square deficit at each length $j\le N$ is at most $16R$. Apply the cited doubling bound (6) at that length, which is valid regardless of the bit length of the prime. Splitting longer lengths at $N$ yields for sums of any $K\ge1$ copies

~~~math
            \ln|K A_m(x)|\le m\sigma+O(R\ln(2K))
                                     \qquad (m\le2N).                 \tag{4}
~~~

Let $`U_I`$ denote the subset sums at $x$ on $I$. We claim

~~~math
                     \ln|U_I|=L\sigma+O(bR).                          \tag{5}
~~~

Restore one interval of length $l$ at a time. Denote the current support there by $A$, the full support there by $W$ and the current support elsewhere by $X$. By (3), $`\ln|A|\ge l\sigma-O(R)`$ using the retained parity. By (4), $`\ln|3W|\le l\sigma+O(R)`$, since the start of the interval just dilates the sums. Choose a maximal set $Z\subseteq X$ with disjoint translates $z+A$. Then $`|Z|\le|X+A|/|A|`$ and $X\subseteq Z+A-A$. Thus

~~~math
                  |X+W|\le |Z|\,|3W|\le e^{O(R)}|X+A|
~~~

by $A\subseteq W$ and central symmetry of $W$. After all restorations use (3).

## A pointwise lower bound for the walk

For an arbitrary list of residues $`a_1,\ldots,a_m`$ let $U$ be its binary support and write

~~~math
    V(\xi)=\sum_{j=1}^m(1-\cos(2\pi \xi a_j/p)),\qquad
    F(t)=-\ln\left(\frac1p\sum_{\xi\bmod p}e^{-tV(\xi)}\right).
~~~

For $t\ge1$ the probability $`P_t`$ with characteristic function $e^{-tV}$ satisfies

~~~math
  \boxed{\displaystyle
    P_t(y)\ge P_t(0)e^{-Cm/t}\quad(y\in U),\qquad
    \ln |U|\le F(t)+Cm/t .}                                           \tag{6}
~~~

Indeed $`P_t`$ is the law of the sum with independent digits given by differences of two independent Poisson variables of mean $t/2$. By Fourier inversion $`P_t(0)=e^{-F(t)}`$ and $`P_t(y)/P_t(0)`$ is the mean cosine at $y$ for the probability on frequencies proportional to $e^{-tV}$.

Start with independent uniform frequencies $`\xi_0,\ldots,\xi_m`$ and weight them by $`\exp(t\sum_{j=1}^m\cos(2\pi\xi_j/p))`$. For $`y=\sum c_j a_j`$ with binary $`c_j`$, the cosine of $`2\pi\sum c_j\xi_j/p`$ has mean $`g^{\sum c_j}`$, where $g$ is the one-coordinate mean cosine at weight $t$. Add to the exponent

~~~math
                    M\sum_{j=1}^m\cos(2\pi(\xi_j-a_j\xi_0)/p).
~~~

The mean cannot decrease with $M\ge0$, by [nonnegative cosine covariance](positive-fourier-vectors-at-the-last-entropy-increment.md#positivity-and-all-interior-translations). The proof there applies on products by making the invertible change of variables on every coordinate. Letting $M$ tend to infinity restricts to the line $`\xi_j=a_j\xi_0`$. This gives $`P_t(y)/P_t(0)\ge g^{\sum c_j}`$.

For completeness $g\ge e^{-C/t}$ uniformly in $p$. With $u$ the distance of a frequency divided by $p$ to the nearest integer, $1-\cos(2\pi u)\asymp u^2$. The denominator in the mean after removing $e^t$ is $\gg1+p/\sqrt t$ by counting $u\le1/(4\sqrt t)$. The numerator for $t(1-g)$ is $O(1+p/\sqrt t)$ by summing over $`k\le u\sqrt t<k+1`$ with weight $O((k+1)^2 e^{-c k^2})$. Thus $g\ge1-C'/t$. For bounded $t\ge1$, $g$ is nondecreasing by variance and $g(1)\ge1/(2e)$ by expanding the numerator in powers of cosine. All moments are nonnegative by character orthogonality and the second is $1/2$. This proves the pointwise bound, and summing over $U$ proves the second part of (6).

## The two sides of the frequency count

Use (6) on the list indexed by $I$ with $t=1/\rho$. For any real phase $v$ the average of

~~~math
       \exp\left(-t\sum_{i\in I}(1-\cos(2\pi(\xi x^i/p-v)))\right)
~~~

over $\xi$ is at most $e^{-F(t)}$. Indeed expand each exponential in characters using the Poisson digits. Only returns survive, with an extra factor of modulus one. On $`B_I(\rho)`$ the exponent at $v=0$ is at least $-2\pi^2 L\rho$. On $`C_I(\rho)`$ take the argument of the sum in turns, rounded to the nearest point of a mesh of spacing at most $\rho$ and size $O(1/\rho)$. Use angle zero for the empty list. The real part after rotation is at least $`(1-O(\rho^2))|I|`$, so the exponent there is at least $-O(L\rho)$. By (5) and (6),

~~~math
            \ln\frac p{|D|}\ge L\sigma-O(bR+L\rho+\ln(1/\rho)).         \tag{7}
~~~

For the other side put $r=\rho/8$. Both sets contain $`B_{[0,L)}(r)`$ by the cosine bound. The periodic function $`(1-\|u\|/r)_+`$ has nonnegative Fourier coefficients

~~~math
             w_k=r\left(\frac{\sin(\pi k r)}{\pi k r}\right)^2
                      \quad(k\in\mathbb Z),\qquad w_0=r,
~~~

by convolving the indicator of $[-r/2,r/2]$ with itself and dividing by $r$. They sum to one. Take independent digits with these probabilities. For $K=\lceil r^{-2}\rceil$ the chance that one digit exceeds $K$ in absolute value is $\le2/(\pi^2 r K)$. Thus with probability at least $e^{-O(Lr)}$ all digits are in $[-K,K]$. On this event the reading on the full interval takes values in a translate of $`2K A_L(x)`$. By Cauchy–Schwarz, the collision probability for two independent readings is at least $`e^{-O(Lr)}/|2K A_L(x)|`$. Fourier inversion expresses this probability as the mean of a product of squared triangular functions, supported in $`B_{[0,L)}(r)`$ and bounded by one. Applying (4) proves

~~~math
            \ln\frac p{|D|}\le L\sigma+O(L\rho+R\ln(1/\rho)).          \tag{8}
~~~

This finishes (1). For (2) take a maximal disjoint family of translates of $`B_{[0,L)}(\rho/2)`$ by points of $`B_I(\rho)`$. They lie in $`B_I(3\rho/2)`$, where the same proof of (7) applies. Divide this bound by the lower bound for the smaller full box from (8). Maximality gives the stated cover.

## Adjacent return probabilities

For $s=1,2$ write $`P_{s,m,t}`$ for the law in (6) on the first $m$ powers of $x^s$, and $`F_{s,m}(t)=-\ln P_{s,m,t}(0)`$. Set $M=2N/s$. For $1\le m\le M$ and $t\ge8$,

~~~math
 \boxed{\displaystyle
  \ln\frac{P_{s,m-1,t}(0)}{P_{s,m,t}(0)}
       =s\sigma+O\left(\frac{N/t+R\ln t}{\min(m,M-m+1)}\right).}      \tag{9}
~~~

Indeed (3) and (6) give $`F_{s,m}(t)\ge sm\sigma-O(N/t+R)`$. On $`B_{[0,sm)}(1/t)`$ the integrand defining the log average is at least $e^{-O(N/t)}$. Hence (8) gives $`F_{s,m}(t)\le sm\sigma+O(N/t+R\ln t)`$. The increments in $m$ are nonincreasing by [cosine covariance](positive-fourier-vectors-at-the-last-entropy-increment.md#positivity-and-all-interior-translations). Bound the increment at $m$ between the average through $m$ and the average from $m$ through $M$. This proves (9).

## The prescribed growth rate

In the [two-stride test (12)](equal-steps-in-the-ordinary-counts-at-one-prime.md#keeping-just-the-first-two-strides), failure of uniform growth allows the additional condition

~~~math
                            R\le (\ln N)^2 .                           \tag{10}
~~~

Indeed fix $q\ge68$ and take a fixed unit as in that proof, with log measure $z$ arbitrarily close to $(\ln2)/q$ from below, having no torsion quotients of distinct conjugates. Its reductions exist at every sufficiently large bit length with $`|A_N(x)|^q\le p`$. For this fixed unit of degree $d$, [packing and the prefix lower bound](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-prefix-that-reaches-the-counting-bound) give

~~~math
                 S\le Nz+d\ln(1+2N),\qquad \ln|A_N(x^2)|\ge2Nz.
~~~

Thus (10) holds eventually for each fixed choice. Taking successively closer fixed choices gives inputs at all sufficiently large lengths with $\sigma\to(\ln2)/q$ and (10).

At any such input, taking $\rho=N^{-3}$ gives

~~~math
         \ln\frac p{|D|}=L\sigma+O((b+\ln N)\ln^2 N).
~~~

In particular this is $L\sigma+o(N)$ even with $b=o(N/\ln^2 N)$ intervals. For $t=N^3$ the return ratios in (9) converge to $2^{s/q}$ throughout any fixed interior fraction of the range.

There is an exact restriction on the full boxes used in the cover. By (3), for $j=\lfloor 5R/(\ln2-\sigma)\rfloor+1$ we have $`|A_j(x)|<2^j`$ once $N$ is large under (10). Subtract two colliding words, remove initial zeros and change the overall sign if needed. This gives one monic signed polynomial $Q$ of degree below $j$, with constant term $\pm1$ and $Q(x)=0\bmod p$. For every $`\xi\in B_{[0,L)}(N^{-3})`$ take the centered representatives $`u_i`$ of $\xi x^i/p$ modulo one. Each sum $`\sum_k Q_k u_{i+k}`$ over a shift fitting in the interval is an integer of absolute value at most $`j N^{-3}<1`$. Hence it vanishes over the reals. The same recurrence works for every length and every full box in (2), after subtracting its translating frequency.

The estimates give necessary conditions for near equality of the two counts. They do not prove the strict saving in the two-stride test.

## Exact Gram determinants from very small angular cutoffs

Assume (10), $\sigma\le(\ln2)/4$ and $N$ sufficiently large. Use the signed polynomial $Q$ just constructed and take any monic irreducible factor $P$ over the integers with $P(x)=0\bmod p$. Such a factor exists since $Q$ is monic and $p$ prime. Put $d=\deg P=O(\ln^2 N)$. For a monic polynomial $G$ let $`T_G(k)`$ be the Euclidean volume of the rows of coefficients of $G,TG,\ldots,T^{k-1}G$, with $`T_G(0)=1`$. Write $`\kappa_d`$ for the volume of the Euclidean unit ball in dimension $d$.

Use the rational cutoff and the two counts

~~~math
 \begin{aligned}
   \delta&=2^{-\lfloor N/(\ln N)^4\rfloor},\qquad
                 Z_m(\xi)=\sum_{i=0}^{m-1}e(\xi x^i/p),
   \\ J_m(h)&=\#\{\xi\bmod p:\ \mathop{\mathrm{Re}} Z_m(\xi)\ge m-h\},
   \\ K_m(h)&=\#\{\xi\bmod p:\ |Z_m(\xi)|\ge m-h\}.
 \end{aligned}
~~~

For both $h=\delta$ and $h=4\delta$ the following are estimates with **relative** error, uniform in $m$,

~~~math
 \boxed{\begin{aligned}
  J_m(h)&=(1+O(dh))\,
       \frac{p\kappa_d(h/(2\pi^2))^{d/2}}{T_P(m-d)}
                    &&(d\le m\le2N),
  \\ K_m(h)&=(1+O(dh))\,
       \frac{p\kappa_d(h/(2\pi^2))^{d/2}\sqrt m}
                  {T_{(T-1)P}(m-d-1)}
                    &&(d+1\le m\le2N).
 \end{aligned}}                                                       \tag{11}
~~~

Consequently the counts alone determine $d$ and the exact integers

~~~math
              T_P(k)^2,\qquad T_{(T-1)P}(k)^2
                         \qquad (0\le k\le N/(\ln N)^7).             \tag{12}
~~~

This includes $k=d^2$ and $k=d^2-1$ in the [single determinant ratio](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md). The identification here concerns the selected polynomial $P$. It does not give a uniform lower bound on the ratio.

### Short lattice vectors from one frequency

Put $r=\exp(-N/(\ln N)^3)$ and $M=2N+d$. There exists a **nonzero** $`\eta\in B_{[0,M)}(r)`$. Indeed repeat the triangular-function proof of (8) at radius $r$ with digit cutoff $K=\lceil r^{-2}\rceil$. For the extra $d$ sites use the trivial factor $(2K+1)^d$ in the support bound. By (4),

~~~math
    \ln\frac p{|B_{[0,M)}(r)|}
      \le 2N\sigma+O(Mr+(R+d)\ln(2K))
      \le N(\ln2)/2+O(N/\ln N).
~~~

This is below $\ln p$. Every root of $Q$ has modulus at most two by comparison of the leading monomial with all smaller powers, so the coefficient norm $`\|P\|_1`$ is at most $3^d$. For the centered representatives $`v_i`$ of $\eta x^i/p$, each sum $`\sum_{k=0}^d P_k v_{i+k}`$ is integral and bounded in absolute value by $`3^d r<1`$. Thus the length-$`M`$ list obeys the real recurrence $P$.

Use the lattice of initial states

~~~math
       \Gamma=\mathbb Z^d+\frac1p(1,x,\ldots,x^{d-1})\mathbb Z,
                 \qquad \det\Gamma=1/p.
~~~

Indeed the extra generator has order $p$ modulo $\mathbb Z^d$. The $d$ states $`w_j=(v_j,\ldots,v_{j+d-1})`$, $`0\le j<d`$, belong to $\Gamma$ and are independent. For the rational companion map $U$ advancing the recurrence by one place, $`w_j=U^j w_0`$ and $P(U)=0$. Dependence of these rational vectors would give a nonzero rational polynomial of degree below $d$ annihilating $`w_0`$. Its gcd with $P$ is one, contradicting $`w_0\ne0`$ by Bézout. Each of the $d$ states therefore supplies a basis vector over the reals whose recurrence extension to length $2N$ has every entry at most $r$ in absolute value. This uses the entire extra stretch of $d$ sites.

### Two ellipsoids in the same initial coordinates

For $w\in\mathbb R^d$ let $`a_i(w)`$ be its recurrence extension with polynomial $P$, starting with the entries of $w$. For $m\ge d$ use the norm of $`(a_i(w))_{i<m}`$. For $m\ge d+1$ use also the norm of the centered partial sums

~~~math
            b_i(w)=\sum_{j\lt i}a_j(w),\qquad
            (b_i(w)-\overline b(w))_{i\lt m},\qquad
            \overline b(w)=\frac1m\sum_{i\lt m} b_i(w).
~~~

Both norms are Euclidean norms of injective linear images. For the second one the first $d$ differences recover $w$. Their volume multipliers, the square roots of the respective Gram determinants of the maps, are

~~~math
             T_P(m-d),\qquad
             T_{(T-1)P}(m-d-1)/\sqrt m .                             \tag{13}
~~~

For the first, append the recurrence equations to the initial-coordinate map on $\mathbb R^m$. The resulting square matrix is lower triangular with diagonal one. The first $d$ columns of its inverse are the recurrence extension, whose maximal minors in absolute value are the complementary minors of the recurrence rows by the inverse minor identity. Cauchy–Binet proves the formula, as in the [recurrence volume computation](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width).

For the second, the list $`(c+b_i(w))_{i<m}`$ satisfies the recurrence $(T-1)P$. Its first $d+1$ coordinates come from $(c,w)$ by a triangular map with diagonal one. Its volume multiplier is therefore $`T_{(T-1)P}(m-d-1)`$. Orthogonally removing the column of ones of length $\sqrt m$ leaves precisely the centered partial sums. This proves (13) without dividing by any value of $P$ on the unit circle.

In each norm the covering radius of $\Gamma$ is at most $\epsilon=2d M^{3/2}r$. Indeed round each coefficient in the real basis $`w_j`$ to a nearest integer. Each basis vector has entries bounded by $r$ in its recurrence extension, hence by $Mr$ in the uncentered partial sums. A Voronoi cell in that norm has volume $1/p$ and lies within radius $\epsilon$ of its center. Thus for a ball of radius $s>\epsilon$ and volume multiplier $V$ in (13), the number of lattice points lies between

~~~math
                   p\kappa_d (s\pm\epsilon)^d/V .
~~~

For $s\asymp\sqrt h$ we have $\epsilon/s=o(h)$. The relative error from these cells is $O(dh)$.

### From the ellipsoids to the counts

Set $s=\sqrt{h/(2\pi^2)}$. The real-part count lies between the first-norm lattice counts at radii $s$ and $s(1+Ch)$. Indeed any point of $\Gamma$ in the smaller ball gives a frequency by its reduction modulo $\mathbb Z^d$. Its recurrence extension has the right phases modulo one since $P(x)=0\bmod p$. Each coordinate has absolute value below $1/2$, so different such points give different frequencies. Use $1-\cos(2\pi u)\le 2\pi^2 u^2$ for the inclusion. Conversely, the centered phases of any frequency counted by $`J_m(h)`$ satisfy

~~~math
     \sum_{i\lt m} u_i^2\le h/8,\qquad
     \sum_{i\lt m} u_i^2\le (1+O(h))h/(2\pi^2).
~~~

For the first inequality use $1-\cos(2\pi u)\ge8u^2$ on $[-1/2,1/2]$. The second follows by Taylor expansion using the first. They satisfy the exact recurrence since $`3^d\sqrt h<1`$, and hence give a point of the larger ball.

For the absolute count first rotate the sum to be positive real. The centered representatives $`u_i`$ of the rotated phases satisfy the same two estimates. Their successive differences are the phases of the frequency $(x-1)\xi$ on the first $m-1$ powers, taken in $(-1/2,1/2)$ since $`2\sqrt h<1/2`$. They satisfy the exact recurrence since $`2\cdot 3^d\sqrt h<1`$. Their initial state gives a point of $\Gamma$ whose second norm is the length of the list $`u_i`$ after subtracting its mean. This gives the upper inclusion. Conversely a state of second norm at most $s$ determines the difference frequency and hence $\xi$ since $x\ne1$. Its first $d$ differences have absolute value at most $`2s<1/2`$, so the map is injective. The centered partial sums agree with the desired phases up to one common rotation. The cosine upper bound for the loss again gives the lower inclusion. The cell estimate and $(1+Ch)^d=1+O(dh)$ now prove (11).

### Reading off integers

Round $`\log_2(J_N(4\delta)/J_N(\delta))`$ to the nearest integer. Equation (11) gives $d$ with error $O(d\delta)$ before rounding. The same works with the absolute counts. For the two targets in (12), form the rational numbers

~~~math
     \frac{J_d(\delta)^2}{J_{d+k}(\delta)^2},
       \qquad
     \frac{(d+k+1)J_d(\delta)^2}{K_{d+k+1}(\delta)^2}.
~~~

Equation (11) and $`T_P(0)=1`$ give relative error $O(d\delta)$ in both cases. Hadamard bounds either target by $(2\cdot 3^d)^{2k}$, whose logarithm is $O(N/(\ln N)^5)$ in the displayed range. Thus the absolute error tends uniformly to zero. Rounding gives the exact determinant.

## Recovering the marked polynomial

Under the assumptions of (11), the counts determine **all coefficients of $P$**, even without knowing $p$ or $x$. After reading $d$ at $m=N$, one only needs the counts at lengths from $d$ through $2d+1$. In particular the marked factor is unique and is independent of which short signed relation supplied it.

### Why there is no ambiguity under reversal

Write $H=\ln M(P)$. First,

~~~math
                   H=\sigma+O((\ln N)^5/N).                          \tag{14}
~~~

For the lower bound pack the algebraic readings at a root of $P$ in the space of its embeddings. Each nonzero difference has some coordinate of absolute value at least one by the integral norm. Around each reading use disjoint open balls of radius $1/2$ in the maximum norm. Each real coordinate or complex pair at an embedding $\alpha$ lies in the ball of radius $`N\max(1,|\alpha|)^N+1/2`$ in its factor, counting complex pairs in dimension two. Reduction to $x$ can only decrease the count, so $S\le NH+d\ln(1+2N)$.

For the upper bound use $h=\exp(-(\ln N)^3)$ in the first line of (11). Its proof still applies since $3^d\sqrt h\to0$, $dh\to0$ and $\epsilon=o(h^{3/2})$ for the cell radius above. The count includes $`B_{[0,N)}(\sqrt{h/(2\pi^2 N)})`$. By (8),

~~~math
    (N-d)H\le\ln T_P(N-d)
       \le\ln(p/J_N(h))+O(1)\le N\sigma+O((\ln N)^5).
~~~

The first inequality follows by Jensen and Parseval on each orthogonalized shift, a product of $P$ with a monic polynomial. The middle one uses $`\kappa_d\le2^d`$. This proves (14).

The polynomial $P$ is not cyclotomic. Otherwise its order $a$ is at least $N$ by reduction, yet $d=\varphi(a)\ge\sqrt{a/2}$ by the prime-power formula. Also (14) gives $`M(P)<6/5`$ since $`2^{1/4}<6/5`$. Here is a direct proof of reciprocity in this range. Write $`P^*(T)=T^dP(1/T)`$ and $c=P(0)=\pm1$. The ratio $`F=P/P^*`$ has integral Taylor coefficients at zero and constant term $c$. Take the finite Blaschke product $B$ of the roots of $`P^*`$ inside the disk, including multiplicities, with $B(0)=1/M(P)$. Then $B$ and $A=FB$ are analytic on the disk and bounded by one, by cancellation of poles and modulus one on the boundary. Any roots on the circle are common to $`P,P^*`$ with the same multiplicity and cancel before taking boundary values.

If $F$ is nonconstant, let $j\ge1$ be its first nonconstant Taylor index. Then $`|A_j-cB_j|\ge1/M(P)`$. On the other hand each of $`A_j,B_j`$ has modulus at most $1-1/M(P)^2$. Indeed average the corresponding function over rotations by the $`j`$th roots of unity. The average is a bounded analytic function of $T^j$, to which the Schwarz–Pick derivative bound at zero applies. These inequalities contradict $`M(P)<6/5`$. Hence $`P=cP^*`$. The sign $-1$ would give the root $1$, excluded by the order condition and irreducibility. Thus $`P=P^*`$.

In the two-stride test with $q\ge68$ and $`|A_N(x)|^q\le p`$, one gets the sharper statement

~~~math
        0\le \sigma-H\le \frac{d\ln(1+2N)}{N},
             \qquad M(P)^q\le p^{1/N}<2 .                            \tag{14a}
~~~

Indeed (14) gives $`H<\ln(49/48)`$ since $\sigma\le(\ln2)/68$. Also $`NH+d\ln(2N)<\ln p`$. A nonzero difference of two algebraic readings therefore has absolute norm below $p$ by the coordinate bounds above, so cannot reduce to zero. The [triangular rounding bound (7)](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-fixed-number-of-copies) gives at least $e^{NH}$ algebraic readings on the full word. Hence $N\sigma\ge NH$, and packing gives the other inequality.

### First differences determine the signs in the Gram data

Put $`D_k=T_P(k)^2`$, $`E_k=T_{(T-1)P}(k)^2`$. On real polynomials give the monomials the inner products

~~~math
        \langle T^i,T^j\rangle=r_{i-j},\qquad
                r_l=\sum_a P_a P_{a+l},
~~~

extending coefficients by zero. This is the coefficient inner product after multiplying by $P$, hence is positive definite. Write $`G_k`$ for the Gram matrix through degree $k-1$ and $`\phi_j`$ for the monic polynomial of degree $j$ orthogonal to all lower degrees. Its squared norm is $`h_j=D_{j+1}/D_j`$. Then

~~~math
          \frac{E_k}{D_{k+1}}
             =\mathbf1^{\mathsf T}G_{k+1}^{-1}\mathbf1
             =\sum_{j=0}^k\frac{\phi_j(1)^2}{h_j}.                    \tag{15}
~~~

For the first equality use the basis $1,T-1,T(T-1),\ldots,T^{k-1}(T-1)$, with just $1$ if $k=0$. Its change of basis has determinant one. Evaluation at one selects the first coordinate there, and the first diagonal entry of the inverse Gram matrix is the indicated cofactor ratio. Using the orthogonal basis instead gives the second equality.

Write $`\phi_j^*(T)=T^j\phi_j(1/T)`$. Reversal preserves the inner product in each fixed degree range by $`r_l=r_{-l}`$. Thus for $j\ge1$,

~~~math
              \phi_j=T\phi_{j-1}+a_j\phi_{j-1}^*,\qquad
              h_j=(1-a_j^2)h_{j-1}.
~~~

Indeed the difference on the left after subtracting $`T\phi_{j-1}`$ has degree at most $j-1$ and is orthogonal to $T,\ldots,T^{j-1}$. The reversal spans this one-dimensional space. Orthogonality of $`\phi_j`$ to that reversal gives the norm formula. Thus $`|a_j|<1`$, and $`\phi_j(1)=(1+a_j)\phi_{j-1}(1)`$ is positive starting with $`\phi_0=1`$.

Successive differences in (15) now give $`\phi_j(1)`$ with its sign, hence $`a_j`$ and the entire polynomial $`\phi_j`$ through $j=d$. Starting with $`r_0=D_1`$, the equation $`\langle\phi_j,1\rangle=0`$ gives $`r_j`$ in turn since $`\phi_j`$ is monic. Finally

~~~math
                   \sum_{l=-d}^d r_l T^{l+d}=P(T)P^*(T)=P(T)^2 .
~~~

Taking the unique monic square root recovers $P$. This step does not require the roots of $P$ to be off the unit circle, or any hypothesis on quotients of distinct roots.
