# All slopes at a change of ordinary minimizer

At an exchange between two nearly smallest binary readings, how many pairs can project to one point on a line? We give an upper bound for **every nonzero slope**, and for projectivities between ratios of the readings. The estimate also controls simultaneous Fourier peaks on a line. The two words may be independent, identical, or arbitrarily coupled.

## The prime and the two counts

At width $m$ take all primes $p$ of $m^3$ bits and all residues of order at least $m^3$. Write

~~~math
 R_z(b)=\sum_{i\lt m} b_i z^i,\qquad A_z=R_z(\{0,1\}^m),\qquad
 D_m=\min_{p,z}|A_z|,\qquad r(m)=\ln D_m/m.
~~~

Powers start at zero. Use the [admissible pairs](the-relative-drops-carried-by-two-ordinary-readings.md#counts-in-prime-cycles) at a common prime. This means that both multipliers $x,y$ meet the order condition and

~~~math
  \min(|A_x|,|A_y|)=D_m,\qquad
  \max(|A_x|,|A_y|)\le\sqrt2 D_m,\qquad
  x^a\ne y^b\quad(1\le |a|,|b|\le m^{24}).
~~~

Write $s=r(m)$. For $B\ge1$ and integer $L\ge0$, let $`X_z(L,B)`$ consist of the points

~~~math
         [F(z):G(z)]\in\mathbb P^1(\mathbb F_p),\qquad
         \deg F,\deg G\le L,\qquad \|F\|_1,\|G\|_1\le B,
~~~

using integer polynomials, with zero allowed and the zero pair at evaluation excluded. The norms are sums of absolute coefficients. This includes ratios with a common denominator, variable denominators, and sums of shifted readings. Negative shifts are allowed when all exponents in a pair fit in one interval of span $L$, by removing a common monomial. In particular $k$ shifted binary words with scalar integer coefficients of magnitude at most $b$, and starting indices of span at most $l$, fit the bounds $L=l+m-1$ and $B=bkm$ when used on either side of the fraction in the same range.

Let $K(L,B)$ be the maximum of

~~~math
               |X_x(L,B)\cap T X_y(L,B)|
                       \qquad(T\in\mathop{\mathrm{PGL}}_2(\mathbb F_p)).
~~~

When $L\ge m-1$ and $B\ge m$ this bounds every fiber of $(u,v)\mapsto u+\lambda v$ on $`A_x\times A_y`$, $\lambda\ne0$. Indeed fixing the output gives an affine bijection between the coordinates. Arbitrary projective changes on **both** sides are absorbed by $T$.

**Theorem.** For all sufficiently large $m$, at every admissible pair with $s$ sufficiently small,

~~~math
 \boxed{\displaystyle
     \frac{\ln K(m,m)}{ms}\le
        \exp\big(-c s^{-1/3}\ln(1/s)\big).}                          \tag{1}
~~~

Here and below constants are absolute. The same estimate holds with $B=\exp(\sqrt m)$ and $L=\lfloor m\exp(c s^{-1/3}\ln(1/s))\rfloor$ for small enough $c$.

There is a stronger bound at selected changes. Put $`s_i=r(2^i)`$ and $`a_i=(1-s_{i+1}/s_i)_+`$. Suppose uniform exponential growth fails. At **every** sufficiently large $i$ with $`a_i\ge i^{-2}`$ there is a width and an admissible pair with

~~~math
 \boxed{\begin{aligned}
        2^i/i^8-1&\le m\le 2^{i+1},
   \\ \ln K\big(\lfloor m(\ln m)^2\rfloor,\exp((\ln m)^2)\big)
                          &\ll (\ln m)^{44}.
 \end{aligned}}                                                       \tag{2}
~~~

At the selected width this holds at each of at least $2^{m^3-O(m^2\ln m)}$ primes. A second choice of exchange below simultaneously preserves the [large joint count on the same bits](#keeping-the-joint-count-on-the-same-bits).

## A bound in terms of the two fields

Use a binary collision at each multiplier, which exists since $s$ is small. After removing initial zeros and normalizing the leading sign, choose a monic irreducible factor vanishing at the multiplier. Its constant term is a unit. Choose roots $\alpha,\beta$ of the respective factors reducing simultaneously to $x,y$. Indeed at any fixed prime over $p$ in a common splitting field, the reductions of the linear factors include the prescribed roots. Write

~~~math
 \begin{gathered}
  K_1=\mathbb Q(\alpha),\qquad K_2=\mathbb Q(\beta),\qquad
  F_0=K_1\cap K_2,\qquad E=K_1 K_2,
  \\ d=[K_1:\mathbb Q],\quad e=[K_2:\mathbb Q],\quad
  D=\max(d,e),\quad f=[F_0:\mathbb Q],\quad n=[E:\mathbb Q].
 \end{gathered}
~~~

Both degrees are at most $m$. Neither unit is torsion, since an order $l\ge m^3$ gives degree $\varphi(l)\ge\sqrt{l/2}>m$. Initially their log Mahler measures $`H_1,H_2`$ are at most $(\ln m)/2$ by Jensen and Parseval on the signed relations. Any nonzero difference of two binary readings at either unit has nonzero integral norm with log absolute value at most $`m\ln m+m(\ln m)/2<\ln p`$. Hence both equality partitions transfer exactly. By [the native measure bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), $`H_1,H_2\le s+O(1/m)\le2s`$.

The units are multiplicatively independent. Otherwise $\alpha^a/\beta^b$ is torsion for some coprime nonzero integers $a,b$. Modulo torsion write $\alpha=\gamma^b$ and $\beta=\gamma^a$ with $\gamma$ a unit in $E$, by Bézout. The [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) and finiteness at bounded degree give absolute logarithmic height $h(\gamma)\gg1/(m^2\ln^3 m)$ since $n\le m^2$. Thus $`|a|,|b|\ll m^2\ln^3 m`$. Clearing the torsion costs at most $2m^4$ by the totient bound. Reduction contradicts admissibility.

By [Amoroso and Viada, Corollary 1.6](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf#page=5),

~~~math
    \frac{nH_1 H_2}{de}\ge (33600\ln(3n))^{-36}.
~~~

Since $n\le de/f$, this gives

~~~math
                  f\ll H_1H_2(\ln(3D))^{36}.                          \tag{3}
~~~

We now prove, for $L\le m^{3/2}$ and $\ln B\le\sqrt m$,

~~~math
 \boxed{\displaystyle
           \ln K(L,B)\ll f\left(\ln(2B)+
                      L\min\{H_1/d,H_2/e\}\right).}                  \tag{4}
~~~

The [earlier projective overlap argument](../2026-12-17/non-affine-projective-overlap-between-two-different-ordinary-power-sums.md#what-an-affine-coincidence-implies) packs affine matches over the intersection field and uses a separate unit equation for non-affine maps. At the present prime sizes we can count cross-ratios directly, with all denominators allowed to vary.

### Transferring cross-ratios

Take a projectivity attaining the maximum. With at most three matches there is nothing to prove. Choose three matched pairs as anchors, and in each list choose one polynomial representation for every point. For two columns write $[u,v]$ for their two-by-two determinant. The cross-ratio with the three anchors at either side is the projective coordinate

~~~math
             \big[\,[u,u_1][u_2,u_3]:[u,u_3][u_2,u_1]\,\big].
~~~

This map sends the anchors to $0,1,\infty$ and is injective. It takes identical values on matched points modulo $p$. Lift each column on its own side by evaluating its polynomials at the corresponding algebraic unit. The anchors still give distinct points. The two lifted cross-ratios are equal in $E$. Indeed the determinant of their coordinate pairs reduces to zero. At an embedding $\sigma$ each coordinate on the first side has magnitude at most

~~~math
                    4B^4\max(1,|\sigma\alpha|)^{4L}
~~~

and likewise on the second. A nonzero determinant therefore has log absolute norm at most

~~~math
             n\ln(32 B^8)+4Ln(H_1/d+H_2/e)
                             \ll m^{5/2}<\ln p
~~~

since $n/d\le e$ and $n/e\le d$. This contradicts divisibility by $p$. Each matched pair now gives a distinct point of $`\mathbb P^1(F_0)`$.

### Packing in the smaller field

Use the chordal distance $`\chi([a],[b])=|[a,b]|/(\|a\|_2\|b\|_2)`$ on the complex projective line. For any two distinct cross-ratios $z,w$,

~~~math
      \left(\prod_{\tau:F_0\hookrightarrow\mathbb C}
                         \chi(\tau z,\tau w)\right)^{1/f}
                \ge \exp(-C(\ln(2B)+L H_1/d)).
~~~

In fact use their integral coordinate pairs in $`K_1`$. The product of the absolute determinants over the embeddings of $`K_1`$ is at least one, and the previous coordinate bounds control both denominators. Each embedding of $`F_0`$ is repeated $d/f$ times. The same argument works in $`K_2`$. Thus in the maximum of the $f$ chordal distances the points are separated by at least $`\epsilon=\exp(-C(\ln(2B)+L\min(H_1/d,H_2/e)))`$.

The projective line is covered by the two charts $[1:z]$ and $[z:1]$ with $`|z|\le1`$. In each chart the chordal distance is at most Euclidean distance of the parameters. Cover each disk by $O(\epsilon^{-2})$ squares of diameter less than $\epsilon$. In the product at most one point belongs to each cell, proving (4).

For (1) the same degree bound as above gives $\ln D\gg s^{-1/3}\ln(1/s)$ and $s^{-1}\ll\ln^3 m$. Indeed each $`H_i\le2s`$ and the degree lower bound for log measure is $\gg(\ln\ln D/\ln D)^3$ for large $D$. In (4) take $L\le m\sqrt D$ and $\ln B\le\sqrt m$. Since the smaller height is at most $2s/D$, the relative loss is at most

~~~math
                 C(\ln(3D))^{36}
                      \left(\frac1{s\sqrt m}+\frac1{\sqrt D}\right).
~~~

This proves both versions of (1).

## Finding the exchange with high degree

Under failure use the [minimum over algebraic units](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) for $m r(m)$ at all large widths. We have $r(m)\to0$ and $r(m)\gg(\ln m)^{-3}$ by the [degree comparison](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease). The sequence $`s_i`$ is nonincreasing by concatenation. A line of nontorsion units allows conjugates, nonzero powers and multiplication by roots of unity, with two units on one line if some pair of conjugates have nonzero powers agreeing modulo torsion.

The [class product](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) of a unit is the product of the conjugates differing from it by roots of unity. This preserves its log measure. The degree of this product is common to the entire line, since the stabilizer is that of the class modulo torsion, unchanged on taking nonzero rational multiples. Call this the reduced degree. It is at most the degree of every member.

Fix $i$ with $`a_i\ge i^{-2}`$. Call a line eligible for this exchange if it contains a unit of log measure below

~~~math
                     s_i(1-1/(2i^2)).
~~~

Every such line has reduced degree $`d_0\gg 2^i/i^6`$. Indeed take a unit witnessing eligibility, and use its class product at width $2^i$. The [embedding packing bound](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-prefix-that-reaches-the-counting-bound) gives

~~~math
          2^i s_i\le 2^i s_i(1-1/(2i^2))+d_0\ln(1+2^{i+1}).
~~~

A minimizing polynomial at width $\lceil 2^i/i^8\rceil$ has smaller degree by a binary collision. At width $2^{i+1}$ the minimizing unit has log measure at most $`s_{i+1}`$, so its line is eligible. Take the first intervening width $l$ with a minimizer on an eligible line. Use an earlier minimizer at $l-1$ and such a new one at $l$. The [one-position comparison](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line) gives $m=l-1$ or $m=l$ where one log count is $mr(m)$ and the other exceeds it by at most $(\ln2)/2$. Indeed the two losses from swapping the competitors at the two widths sum to at most $\ln2$.

Use [simultaneous reduction](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings) to obtain the stated number of primes and the short power exclusions, since the lines are different. We may use the two minimizing polynomials in (4), as their binary partitions are preserved. Now $D\gg m/(\ln m)^6$ by the reduced degree of the new line. The smaller height in (4) is $O(1/D)$, and (2) follows.

## Fourier estimates on every line

Use the finite pieces $X,Y$ of $`X_x(L,B),X_y(L,B)`$, that is, omit infinity. For **any** probability $\mu$ supported on $X\times Y$ put

~~~math
        \widehat\mu(u,v)=\sum_{a,b}\mu(a,b)
                           \exp(2\pi\mathrm i(ua+vb)/p).
~~~

For every $\lambda\ne0$ and every $u,v$,

~~~math
 \boxed{\displaystyle
   \mathbb E_\xi |\widehat\mu(u+\xi,v+\lambda\xi)|^2
       \le K(L,B)\mathbb E_{\xi,\eta}|\widehat\mu(\xi,\eta)|^2.}     \tag{5}
~~~

Expectations are uniform, with independent variables on the right. If $u=v=0$, the left side is also at least the right expectation without the factor $K(L,B)$. Indeed by orthogonality the right expectation is the sum of squares of all masses. On the left, group the phased masses according to $a+\lambda b$ before squaring. Each group has at most $K(L,B)$ entries, giving (5) by Cauchy–Schwarz. The lower bound at zero shift uses nonnegativity.

For example, let $`P_x,P_y`$ be the uniform probabilities on the **distinct** ordinary sums and take $L\ge m-1$, $B\ge m$. For $a,b>0$ the fraction of frequencies with

~~~math
           |\widehat P_x(u+\xi)|\ge a,\qquad
           |\widehat P_y(v+\lambda\xi)|\ge b
~~~

is at most $`K(L,B)/(a^2b^2 |A_x|\,|A_y|)`$, by using the product probability. Alternatively take the **same** random word at both multipliers, with any law. At zero shift the negative log collision probability of the scalar reading differs from that of the pair by at most $\ln K(L,B)$. On supports, the projected count lies between the joint count divided by $K(L,B)$ and the joint count.

### Exponential moments

Let $c(t)=1-\cos(2\pi t/p)$ and choose nonnegative weights $`t_j`$ on positions $0\le j\le L$. Put

~~~math
           W(u,v)=\sum_{j=0}^{L}t_j c(ux^j+vy^j).
~~~

One can instead take $`W(u,v)=\sum_{j=0}^L(t_j c(ux^j)+t'_j c(vy^j))`$ with two nonnegative lists. If $B\ge m^{10}$ and the sum of all weights is at most $B/4$, then for every $\lambda\ne0$

~~~math
  \boxed{\displaystyle
    1\le\frac{\mathbb E_\xi e^{-W(\xi,\lambda\xi)}}
                {\mathbb E_{\xi,\eta}e^{-W(\xi,\eta)}}
                    \le K(L,B)+p^{-1}.}                              \tag{6}
~~~

The denominator in the second version factors into the two individual averages. The upper bound continues to hold on every affine translate of the frequency line.

Indeed $e^{-W}$ is the characteristic function of the two readings with independent Poisson differences across positions, with means $`t_j/2`$ on each sign. The same digits are used for both readings in the first version, and independent digits in the second. The denominator is the atom at zero, which is the largest atom by Fourier inversion and is at least $p^{-2}$. The numerator is the mass of $a+\lambda b=0$, and translating the frequency line only inserts phases. Except with probability at most $`\exp(-c_0 B)`$, the total number of Poisson arrivals is at most $B$, by the exponential moment at one. On this event all outputs lie in $X\times Y$. Thus at most $K(L,B)$ atoms and the discarded mass contribute. Since $`\exp(-c_0B)\le p^{-3}`$ eventually, this proves (6).

At the changes in (2) this controls the logarithm of the ratio by $O((\ln m)^{44})$ simultaneously over all these choices of weights. In particular an upper bound for simultaneous small phase losses follows by multiplying the right-hand estimate for the numerator by $e^h$ when counting the fraction with $W\le h$.

## Keeping the joint count on the same bits

For a second choice of exchange write $`N_j=2^{j^2}`$ and assume failure and

~~~math
             1-r(N_{j+1})/r(N_j)\ge j^{-2}.
~~~

For every sufficiently large such $j$ there is an admissible pair at a width $`N_{j-1}\le m\le N_{j+1}`$ with the following simultaneous bounds. Write $S=mr(m)$ and let $`Y_{\epsilon,\nu}`$ be the joint count on the same bits at $\epsilon x,\nu y$ with $`\epsilon,\nu\in\{1,-1\}`$. For every nonzero $\lambda$, put

~~~math
      Z_{\epsilon,\nu}(\lambda)
           =\#\{R_{\epsilon x}(b)+\lambda R_{\nu y}(b):
                                            b\in\{0,1\}^m\}.
~~~

Then, with absolute $\gamma,C>0$,

~~~math
 \boxed{\begin{aligned}
    \ln Y_{\epsilon,\nu}&\ge 2S-O(s^\gamma S),
    \\ 0\le \ln Y_{\epsilon,\nu}-\ln Z_{\epsilon,\nu}(\lambda)
                           &\le \exp(C\sqrt{\ln m}).
 \end{aligned}}                                                       \tag{7}
~~~

The second estimate is the **additional loss** in passing to any scalar projection. The first error may be larger.

Here are the changes to the [ordinary exchange proof (5)–(9)](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease). Use its initial flat interval $[n,v]$ ending at $`v=2^{\lceil48\log_2 j\rceil}n\le N_j`$, $`N_{j-1}\le n\le N_j`$, with $\rho=(\ln j)^2/j$. Its (5)–(6) give

~~~math
 r(n)\le(1+O(\rho))r(v),\qquad
 H_A\ge r(v)-O(j^{-22})\quad(\deg A\le n j^{24})
~~~

for every irreducible polynomial $A$ of a nontorsion unit. Start at $n$ and pass to the first width with a minimizer on a line of **reduced degree greater than $n j^2$**. No initial minimizer qualifies. A final one at $`N_{j+1}`$ does, since its class product has log measure at most $`r(N_{j+1})`$ and $`r(v)\ge r(N_j)\gg j^{-6}`$. As before choose the two competitors $U,V$ at neighboring widths and use the smaller of the two losses. The later competitor $V$ has degree above $n j^2$. The earlier competitor $U$ is on a line with reduced degree at most $n j^2$. The [degree comparison (4) for a near-minimizer](one-residue-class-after-disclosing-the-other-reading.md#no-full-substitution-near-the-minimum) gives $`d_U\ll n j^8`$ since $\ln m\ll j^2$. Therefore

~~~math
          H_U\ge r(v)-O(j^{-22}),\qquad
          mH_U\le S_U(m)\le S+O(1)\le m r(v)(1+O(\rho)).
~~~

Here $`S_U(m)`$ denotes log support at $U$. The last estimate follows by testing the initial minimizing polynomial at $m$, as in the [proof of (8)](the-relative-drops-carried-by-two-ordinary-readings.md#an-exchange-before-the-end-of-the-drop).

For clarity, the shift excess $`E_U(m)`$, the log volume of the first $m$ shifts minus $`mH_U`$, still satisfies $`E_U(m)+d_U\ll\rho S`$. At $m\le n j^{24}$ the [comparison with the fitted multiple](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants) bounds its degree plus shift excess by $`O(S_U(m)-mH_U)=O(\rho S)`$. Its extra factors are cyclotomic since the available log measure beyond $`H_U`$ is $`O(\rho r(v))`$, below the displayed lower bound for any further nontorsion factor. Apply [cyclotomic removal](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison). At $m>n j^{24}$ instead use the [Vandermonde bound](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities), giving $`E_U(m)\ll d_U\ln(2m)\ll n j^{10}\ll\rho S`$.

Thus $`mH_U=S+O(\rho S)`$ and the shift excess estimate required in [the joint reading argument](the-relative-drops-carried-by-two-ordinary-readings.md#the-cost-of-the-joint-reading) both hold. That argument needs no lower bound for $`H_V`$, and gives the first line of (7), including the simultaneous prime transfer. For the second line apply (4) with $L=m,B=m$ to the two signed supports, which use signed integer coefficients at the original $x,y$. Since $D\ge n$ and $m/n\le 2^{4j}$, the bound is $\exp(O(\sqrt{\ln m}))$. This proves (7).

## An Abel estimate for the cost of projection

Return to the ordinary dyadic indices $i$, the drops $`a_i`$ and the intervals of (2). At width $m$ put

~~~math
 U_m(x,y)=\max_{\lambda\ne0,\ z\bmod p}
                   \#\{(u,v)\in A_x\times A_y:u+\lambda v=z\}.
~~~

Let $`b_i`$ be the minimum of one and the numbers $`\ln U_m(x,y)/(m r(m))`$ over admissible pairs in those intervals. Use one for the empty family. One can instead take $\ln K(m,m)$ as numerator. There is a Fourier version too. Take the maximum of the log ratio on the left in (6) over nonzero slopes, allowing either form of $W$, with $L=m$ and the total weight at most $m^2$.

For all three definitions $`b_i>0`$ for large $i$. In the first two cases $0$ and $1$ are common values. For the third use independent digits with weight one on the constant term alone and slope $-1$. The probability of equal outputs exceeds that of two zeros by at least the probability that each digit has exactly one positive arrival and no negative arrival, an absolute positive constant. In particular $`b_i\gg2^{-i}`$ in all three cases, since $r(m)\le\ln2$.

Define, starting at a sufficiently large index,

~~~math
              F(q)=\sum_i a_i b_i^q\qquad(\mathop{\mathrm{Re}} q>0).
~~~

For real $q\downarrow0$ we have

~~~math
       \boxed{\displaystyle
       F(q)=\sum_i a_i 2^{-qi}+o(1)=O(1+\ln(1/q)).}                   \tag{8}
~~~

Indeed if growth holds then the sum of the drops is finite by telescoping the log ratios, and the comparison follows by dominated convergence. Otherwise (2), (6) and $r(m)\gg(\ln m)^{-3}$ give

~~~math
               2^{-i}\ll b_i\ll i^{55}2^{-i}
                                      \qquad(a_i\ge i^{-2}).
~~~

Also $`\sum_{i\le t}a_i\ll1+\ln t`$ by the same telescoping and $`s_i\gg i^{-3}`$. The terms with $`a_i<i^{-2}`$ have summable majorant and contribute $o(1)$ to the difference in (8). On the other indices the mean value theorem bounds that difference by

~~~math
                Cq\sum_i a_i\ln(2i) e^{-cqi}
                  \ll q(1+\ln(1/q))^2=o(1).
~~~

For the last estimate split at $1/q$ and use dyadic intervals beyond that point with the partial sum bound. The same splitting bounds the right series of (8). It also follows that for every $\epsilon>0$,

~~~math
           \sum_i \frac{a_i}{(1+\ln(1+\ln(1/b_i)))^{1+\epsilon}}
                         <\infty .                                    \tag{9}
~~~

Indeed on the contributing indices the denominator is comparable to $(\ln i)^{1+\epsilon}$ and partial summation applies.

The series is holomorphic in the right half-plane by local uniform convergence. **Meromorphic continuation to a neighborhood of zero would suffice for uniform growth.** Equation (8) excludes a pole, and boundedness on the positive real axis near zero would give $`\sum_i a_i<\infty`$ by monotone convergence. This forces a positive limiting rate since $`-\ln(1-a_i)\le2a_i`$ eventually. Conversely growth makes $`\sum_i a_i`$ finite and gives continuity up to the imaginary axis by absolute convergence. It does not follow from this argument that the series extends beyond that axis.

The bound in (8) improves the $O(1/q)$ estimate for the [different loss in the joint table](the-relative-drops-carried-by-two-ordinary-readings.md#summation-and-the-endpoint) to logarithmic growth for the loss of a scalar projection. Boundedness as $q$ tends to zero remains open.
