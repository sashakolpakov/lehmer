# Degree preservation at overlap minima by mixing the power classes

An overlap restriction changes which multipliers are allowed to compete. We prove that at any sufficiently slow constrained minimum **every fixed power preserves the field degree**. This also gives growth and mixed collisions in the original prime. The comparison needs a strict saving in both the count and the maximum overlap, even if the saving is small compared with the initial overlap.

Two steps are useful here. To remove the cyclotomic part of a recurrence we iterate powers of three, allowing repeated conjugates. To compare overlaps we count the sum of the classes at the shorter stride and estimate the increase in volume on passing to twice the width. The kernel of the map between two recurrence spaces already accounts for the part of the increase coming from the omitted roots.

## Statement at one prime

Take $n=2^k$, an $n$-bit prime $p$ and $y$ of order at least $n$. Write

~~~math
 \begin{aligned}
 B_w(y)&=\left\{\sum_{i=0}^{w-1}b_i y^i:b_i\in\{0,1\}\right\},
      \qquad S_w(y)=\ln|B_w(y)|,
 \\ M_w(y)&=\ln\max_z\#\{(a,b)\in B_w(y)^2:a+y^wb=z\}.
 \end{aligned}
~~~

Use the same notation at algebraic units. Let $R(n)$ be the unrestricted minimum of $S_n(y)/n$ over all such pairs. Consider sequences with $k\to\infty$,

~~~math
     S=S_n(y),\qquad u=S/n\longrightarrow0,\qquad
                     M_n(y)\ll nR(n)/k.                              \tag{1}
~~~

Assume there is no multiplier at **this same prime** of order at least $n$ with both quantities $S_n,M_n$ strictly smaller. The local minimality condition holds at any uncapped winner in the [overlap test](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#two-tests-at-the-original-prime-size) with $0\le t\le\log_2\ln k$, and (1)'s overlap bound then holds since $R(n)\gg(\ln k/k)^3$. The hypothesis $u\to0$ is separate, and holds for these winners if uniform growth fails.

**Theorem.** For every fixed positive integer $N$, eventually the unit $\beta$ supplied by [transport (2)](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap) satisfies

~~~math
      \mathbb Q(\beta^q)=\mathbb Q(\beta)\quad(1\le q\le N).
                                                                         \tag{2}
~~~

In particular, simultaneously at these strides,

~~~math
             S_n(y^q)=qS+O_N(M_n(y)),\qquad
             S_{\lfloor n/q\rfloor}(y^q)=S+O_N(M_n(y)).                 \tag{3}
~~~

In the original word take any $a\ge2$ of the $q$ classes of sites modulo $q$, say $i_1,\ldots,i_a$. In a signed return supported on their union, record the $a$ sums on those classes. There are

~~~math
                      \exp((a-1)S+O_N(M_n(y)))                               \tag{4}
~~~

distinct tuples with **all** coordinates nonzero. The same count holds for maximum multiplicity of a total from the ordinary binary class values, each counted only once. In either set of tuples with its uniform law, every projection onto $b<a$ coordinates has min-entropy $bS+O_N(M_n(y))$. These conclusions concern fixed strides and allow the least stride with a degree loss to tend to infinity.

## The scale for comparing different mixtures

By transport, writing $P$ for the minimal polynomial of $\beta$, $d=\deg P$, $H=\ln M(P)$ for its log Mahler measure and $X=S-nH$, we have

~~~math
      X\sim M_n(y),\quad H\sim u,\quad d=o(X),\quad
         d\ln n=o(nR(n)).
~~~

The partition through any fixed multiple of $n$ agrees with the algebraic one by the norm bound. The full gcd at $n$ is $P$ times a cyclotomic product. In particular $E_P(n)\ll X$ by [the full gcd estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md). We use

~~~math
      E_A(w)=\tfrac12\ln\det\mathop{\mathrm{Gram}}(A,TA,\ldots,T^{w-1}A)
                           -w h_A,\qquad h_A=\ln M(A)
~~~

for monic integer polynomials with unit constant term.

First $[\mathbb Q(\beta):\mathbb Q(\beta^3)]\ne3$. Otherwise the three independent classes give $S_n(y^3)=S_{3n}(\beta)/3=nH+X/3+o(X)$ and $M_n(y^3)=M_{3n}(\beta)/3\sim X/3$ by transport, since each block of length $3n$ splits into three blocks of length $n$. The order is at least $n$ by partition preservation. This contradicts the hypothesis.

If (2) fails, pass to a fixed first collision $q\le N$ along a subsequence, so every proper divisor preserves degree. Write

~~~math
 g=\beta^q,\quad G=\mathop{\mathrm{minpoly}}(g),\quad
 r=[\mathbb Q(\beta):\mathbb Q(g)],\quad f=d/r,\quad h_G=qH/r,
 \qquad m=\lfloor n/q\rfloor,\quad Y=E_G(m).
~~~

In each fiber on conjugates, the indices among the $q$-th roots differ by units modulo $q$, so $2\le r\le\ell$ for the least prime factor $\ell$ of $q$. We have

~~~math
                     d=o(Y),\qquad Y\ll_q X=o(S).                    \tag{5}
~~~

The first assertion follows from the [fourth root bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) at $\lfloor f\min(m/f,1/h_G)\rfloor$ shifts of $G$. The linear term is at most $f$ and the log volume per degree tends to infinity. For the second, [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives $E_G(m)\le E_P(2qm)+d h_G$, and $E_P$ is nondecreasing and subadditive. Constants can depend on $q$ throughout.

For a polynomial $A$ of degree $a$, let $V_w(A)$ be the log volume in its remainder power basis of the image of the centered unit cube on $w$ coefficients, and put

~~~math
 U_w(A)=\tfrac12\sum_{A(z)=0}
         \ln^+\left(\frac{\min(w,1/|\ln|z||)}{a}\right),
                       \qquad 1/0=\infty .
~~~

We use the [volume formulas (3)–(4)](excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#volumes-and-a-first-collision). In particular if $a=o(Y)$, $h_A=o(1)$, $E_A(w)=O(Y)$ and $a=o(w)$, then

~~~math
                  V_w(A)=w h_A+E_A(w)+U_w(A)+o(Y).                    \tag{6}
~~~

This uses concavity to restore the omitted $a$ shifts. The ordinary binary log count of remainders is at most $V_w(A)+a\ln2$. Our proof does not assume $E_P(n)=O(Y)$.

## Removing cyclotomic factors with powers of a single prime

We need the accurate class count

~~~math
                          S_m(g)=V_m(G)+o(Y).                         \tag{7}
~~~

First we give the degree bound for all powers of three. For $i\ge1$,

~~~math
  [\mathbb Q(\beta):\mathbb Q(\beta^{3^i})]\le2,\qquad
  [\mathbb Q(g):\mathbb Q(g^{3^i})]\le 2q .
                                                                         \tag{8}
~~~

Indeed take the splitting field of $T^{3^i}-\beta^{3^i}$ over $\mathbb Q(\beta^{3^i})$. Its group embeds in the affine group modulo $3^i$, whose order has prime-to-three part two. Any element $\sigma$ of three-power order acts on roots of unity of order $3^i$ by an exponent $a\equiv1\bmod 3$. If $\sigma\beta/\beta$ has order $3^j>1$, then $\sigma^{3^{j-1}}\beta/\beta$ has order three. Indeed $1+a+\cdots+a^{3^{j-1}-1}$ has three-adic valuation $j-1$ by factoring into terms $1+b+b^2$ with $b\equiv1\bmod3$. The new automorphism fixes the cube roots of unity, giving all three conjugates over $\mathbb Q(\beta^3)$, already excluded. Thus a Sylow three-subgroup fixes $\beta$, giving the first bound. For the second, $\beta^{3^i}$ has degree at most $q$ over $\mathbb Q(g^{3^i})$.

Let $F$ be the full gcd at threshold $\ln\sqrt2$ for $g$ at width $m$, so $F=GC$. By (6), the radial bound $U_m(G)\le Y+O(f)$ and the [full gcd estimates](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept),

~~~math
 S_m(g)\le m h_G+O(Y),\qquad m h_C\ll Y,\qquad
       \deg F=o(Y),\quad E_F(m)+E_C(m)\ll Y .
~~~

Here the quotient bound follows from the [signed combination inequality (6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations). Every root of $C$ is torsion. Otherwise a nontorsion root has degree $e=o(Y)$ and log measure $O(Y/m)$. Since $kY\ll nR(n)$ by (1), (5), we have $e\ln n=o(nR(n))$. A degree-one reduction at an $n$-bit prime exists by the [prime estimate with trivial extension](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus), as the log discriminant is $O(e\ln(2e))=o(n)$. The log absolute norms for powers through $n$ minus one are at most $e\ln 2+O_q(Y)=o(n)$, giving order at least $n$. The embedding box upper bound gives log count $O_q(Y)+e\ln(2n)=o(nR(n))$, a contradiction.

Use the [angular vectors (10)–(12)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess) at width $m$ and scale $Y$. For each fixed list of polynomials of degree $o(Y)$, bounded log measure and excess $O(Y)$ they give

~~~math
 \begin{aligned}
   \|v_A\|^2&=2E_A(m)+o(Y),\quad
         v_{AB}=v_A+v_B+o(\sqrt Y),
   \\ v_{A^{[3]}}&=\pi_3 v_A+o(\sqrt Y),\qquad
         v_{A(T^3)}=\pi_3^* v_A+o(\sqrt Y),
   \\ \langle v_A,v_B\rangle&\le o(Y)\qquad(\gcd(A,B)=1).
 \end{aligned}
~~~

Here $A^{[a]}$ powers the roots with summed multiplicities. Set $G_i=G^{[3^i]}$. For each fixed $i$ we have

~~~math
                   \|v_{G_i}\|^2\le 4qY+o_i(Y).
~~~

Indeed $G_i$ is the $e_i$-th power of the minimal polynomial $H_i$ of $g^{3^i}$ with $e_i\le2q$ by (8). All $e_i$ occupied layers in interleaving at stride $3^i$ equal $H_i$. Hence

~~~math
 e_i E_{H_i}(m)\le E_G(2\cdot3^i m)+f h_{H_i}=Y+o_i(Y)
~~~

by the [additive width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). The vector rules give the assertion by multiplication. These polynomials are pairwise coprime since their roots have distinct absolute logarithmic heights.

If $D$ is a cyclotomic product supported on orders prime to three, of degree $o(Y)$ and excess $O(Y)$, then for each fixed $i$,

~~~math
                         \langle v_{G_i},v_D\rangle=o(Y).             \tag{9}
~~~

Indeed $D(T^3)/D(T)$ is cyclotomic and has the required size by the signed combination bound. The adjoint rule and coprimality give

~~~math
       \langle v_{G_{i+1}},v_D\rangle
               \le\langle v_{G_i},v_D\rangle+o_i(Y).
~~~

A negative correlation of size $\epsilon Y$ would persist along an arbitrarily long fixed list of successive powers. The sum of $s$ such vectors has norm at most $\sqrt{4qsY+o_{i,s}(Y)}$ by pairwise coprimality. Pairing with $v_D$ contradicts Cauchy for sufficiently large fixed $s$. The upper bound follows from coprimality too.

For general $C=\prod_b\Phi_b^{a_b}$ put $K_i=\prod_b\Phi_b^{a_{3^i b}}$ and let $D_i$ be its part on orders prime to three. The [cyclotomic splitting estimate (13)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#splitting-a-cyclotomic-product-at-one-prime) gives

~~~math
 K_i D_{i+1}=D_i K_{i+1}(T^3),\qquad
 E_{K_i}(m)\ll 3^{-i}Y(1+(1+i)/\ln(m/\deg C)),\qquad
 E_{D_i}(m)\ll_i Y .
~~~

The first excess bound is for $i\ge1$, and $C=1$ needs no argument. Pair the identity with $v_{G_i}$. Applying (9) to both $D$ terms gives

~~~math
     \langle v_{G_i},v_{K_i}\rangle
             =\langle v_{G_{i+1}},v_{K_{i+1}}\rangle+o_i(Y).
~~~

Iterate to any fixed $i$, divide by $Y$, and take the limit superior in absolute value. Cauchy bounds it by $O_q(3^{-i/2})$. Letting $i$ increase proves $\langle v_G,v_C\rangle=o(Y)$.

Thus $E_F(m)=Y+E_C(m)+o(Y)$. Using all fitting multiples of $G$ as a trial at the original threshold gives $E_F(m)\le Y+o(Y)$ by the [cost identity at (18)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-full-coefficient-for-the-peak-and-shannon-entropy), so $E_C(m)=o(Y)$. Now apply the [projected volume calculation following (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess) to the single polynomial $G$. Explicitly, $c=\deg C$ satisfies $c\ln(m/c)=o(Y)$ by the cyclotomic determinant bound, interpreted as zero at $c=0$. The residual rank $c$ in that calculation costs $o(Y)$ in projected volume, and the radial term of $F$ changes by $o(Y)$ on deleting those $c$ roots. This gives $S_m(g)=m h_G+Y+U_m(G)+o(Y)$, proving (7).

## Mixing the classes and then doubling

Put $n_0=qm$. We first have

~~~math
                     S\ge V_{n_0}(P)-o(Y).                            \tag{10}
~~~

Here we use the [product kernel proof (7)–(8)](excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#passing-the-accuracy-through-the-sum-of-classes), with $r$ in place of the degree of the extension there. We include the details of the comparison since $r$ need not divide $q$.

Group the first $n_0$ sites by their residue classes. On $R=\mathbb Z[g]$ the sum map is

~~~math
         R^q\longrightarrow\mathbb Z[\beta],\qquad
                     z\longmapsto\sum_{j=0}^{q-1}\beta^j z_j .
~~~

It is onto, with kernel of rank $(q-r)f$. Give the input the product of the [Lewis metrics](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) for $G$ at width $m$. A fiber on $B_m(g)^q$ has log size at most $F_m+O_q(f)$, where $F_m$ is the maximum minus log covolume among sublattices of this kernel, using volumes in their spans. Indeed differences lie in its ball of radius $\sqrt{qf}$ and the [Gaussian lattice bound (2)](linear-equations-on-several-binary-words.md#counting-in-balls) applies.

For $m\le w\le m+qf$ the minus log covolume of $R$ at width $w$ equals $V_m(G)+o(Y)$ by (6) and the [metric volume comparison](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric). Both the identity and multiplication by $g$ contract from $w$ to $w+1$ and preserve the kernel. By the [consecutive width argument](all-ideals-at-a-single-slow-binary-word.md#the-contribution-of-an-invariant-subspace), at some such $w$ the greatest-rank maximizing sublattice spans a $\mathbb Q(g)$-space, and $F_m\le F_w$. If its dimension is at most $q-r-1$, project isomorphically onto that many coordinates. This contraction gives

~~~math
    F_m\le(q-r-1)V_m(G)+o(Y)
                              \le qV_m(G)-V_{n_0}(P).
~~~

The last inequality has slack of order $S$ since $V_m(G)\sim S/r$ and $V_{n_0}(P)\sim S$ by the volume bounds and $E_P(n)=O(X)$. In the full dimension case the maximizing lattice is the entire kernel by primitivity. In the quotient metric the image of the cube on $n_0$ sites lies in a ball of radius $\sqrt{qf}$ of log volume $O_q(d)$. Thus the minus log covolume of the output lattice is at least $V_{n_0}(P)-O_q(d)$. The covolume identity gives $F_m\le qV_m(G)-V_{n_0}(P)+o(Y)$ also here. Subtract this fiber bound from $qS_m(g)$ and use (7) to obtain (10).

Next we claim

~~~math
              V_{2n}(P)-V_{n_0}(P)\le (2n-n_0)H+o(Y).                \tag{11}
~~~

Take $U=G(T^q)$, of degree $D=qf=o(Y)$, divisible by $P$. At both widths $w=n_0,2n$, splitting shifts by residue gives $E_U(w)=qY+o(Y)$ by the additive width estimate. The radial sum changes by $O(D)$, so (6) gives the volume difference for $U$ as $(2n-n_0)h_U+o(Y)$.

To pass to $P$, let $K_w$ be the cube image in the real remainder space of $U$, and $J$ the kernel of reduction modulo $P$. The log volume of a centrally symmetric convex body differs from the sum of the log volumes of its image and its central kernel section, in compatible measures, by at most the dimension times $\ln2$. Indeed the central section is largest by symmetry and Brunn–Minkowski. Above every point of the half-sized image, the section contains a translate of half the central section by convexity. Integrate both inequalities. Fixed Jacobians cancel in volume ratios.

Within $J$, the section of $K_{2n}$ contains both the section of $K_{n_0}$ and its image under multiplication by $T^{2n-n_0}$. Apply the same volume comparison inside $J$ with the expanding invariant subspace as kernel. The projected volume cannot decrease, and the central section grows by at least the expanding determinant. Multiplication by $T$ on $J$ has characteristic polynomial $U/P$, so the section in $J$ gains log volume at least $(2n-n_0)(h_U-H)-O(D)$. Subtracting proves (11).

Since $M_n(y)\ge 2S-S_{2n}(\beta)$, equations (10)–(11) and $S_{2n}(\beta)\le V_{2n}(P)+d\ln2$ give

~~~math
   M_n(y)\ge S-nH-o(Y),\qquad
                 S-nH\ge E_P(n)+U_n(P)-o(Y).                        \tag{12}
~~~

For the second inequality use the lower side of the volume formulas at $n_0$. Restoring the missing $O_q(d)$ shifts costs $O_q(d E_P(n)/n)=o(Y)$ by concavity, and the radial term changes by $O_q(d)$.

## A competitor that improves both quantities

Use the [first collision construction and determinant contraction (1)](splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison). If $r=\ell$ put $a=r$ and let $\eta$ be the norm of $\beta$ to $\mathbb Q(g)$. Otherwise put $a=1$ and take the product of a power of that norm and a power of $g$ given by Bézout for $r,q$. In both cases $\eta$ is a root of unity times $\beta^a$, generates $\mathbb Q(g)$ and satisfies $\eta^{q/a}=\pm g$. Its minimal polynomial $B$ obeys

~~~math
  \deg B=f,\qquad h_B=aH/r\le H,\qquad
                   E_B(n)\le E_P(n)-\tfrac{r-1}4 Y+o(Y).              \tag{13}
~~~

The contraction applies since $n/(qf)\to\infty$ and $d=o(Y)$. Also $U_n(B)\le U_n(P)/r+O_q(d)$ by the conjugate moduli.

The required upper bound for the competing count is

~~~math
              S_n(\eta)\le nh_B+E_B(n)+U_n(B)+o(Y).                   \tag{14}
~~~

Use the [effective length proof (9)](excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#a-competing-unit-in-the-smaller-field) with ambient polynomial the monic normalization of $G(\pm T^{q/a})$ with the indicated sign. It has degree $O_q(f)$, excess $O_q(Y)$ by orthogonal classes of shifts, and contains $B$ as a factor. These are the only ambient inputs of that proof. In detail, the effective lengths of the ambient roots differ on the log scale from their positive radial logs with denominator the ambient degree by nonnegative errors of total $O_q(f(1+\ln(1+Y/f)))=o(Y)$. The same lengths bound the one-norm on the recurrence subspaces of $B$ by inclusion. Grouping in dyadic intervals and taking successive projected volumes as there costs a further $O_q(f(1+\ln(1+Y/f)))$. Restoring denominator $f$ changes the radial sum by $O_q(f)$. This gives (14) even if $E_B(n)/Y$ is unbounded.

We also need the upper bound

~~~math
                    M_n(\eta)\le S_n(\eta)-nh_B+o(Y).                \tag{15}
~~~

Here a finite sumset argument keeps the error on the smaller scale. Write $A=B_n(\eta)$. Up to translation it is a linear image of a Cartesian product $D_0$ of $q/a$ ordinary sets $B_w(g)$ with $w$ within one of $an/q$, by grouping sites modulo $q/a$. For the negative sign complement alternating bits. Each factor satisfies $S_w(g)\le w h_G+O_q(Y)$ by (6). The excess above the linear term of its full gcd is bounded by the same $O_q(Y)$ since this gcd contains $G$. Its log rate tends to zero, so the [sumset estimate (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) gives $\ln|4D_0|\le\ln|D_0|+o(Y)$, where integer coefficients on sets denote repeated addition.

Choose a largest fiber in $D_0$ and translate it by a representative of each value of the triple sum of the image. Those translates are disjoint subsets of $4D_0$. Therefore $\ln|3A|\le\ln|A|+o(Y)$. Since $-A$ is a translate of $A$, the [overlap injection (11)](guessing-the-block-readings-from-their-total.md#the-worst-overlap-and-one-count-at-zero) gives

~~~math
               M_n(\eta)\le 2S_n(\eta)-S_{2n}(\eta)+o(Y).
~~~

The [continuation estimate (1)–(2)](counting-word-growth-at-all-integer-ratios.md#a-lower-bound-for-the-increase) gives $S_{2n}(\eta)\ge S_n(\eta)+nh_B-o(Y)$ since $f=o(Y)$ and (14) implies small rate. This proves (15).

By (12)–(15) the two savings are simultaneous,

~~~math
 \begin{aligned}
  S_n(\eta)&\le S-n(H-h_B)-\tfrac{r-1}4Y+o(Y),
  \\ M_n(\eta)&\le M_n(y)-\tfrac{r-1}4Y+o(Y).
 \end{aligned}
~~~

The competitor is an algebraic unit in $\mathbb Q(\beta)$. The log absolute discriminant of $P$ is at most $d\ln d+2dH=o(n)$, so $p$ does not divide it. The simple root $y$ therefore gives a degree-one prime at which we can reduce $\eta$ into $\mathbb F_p$. All nonzero binary differences at $\eta$ through $2n$ have log absolute norm at most $f\ln(2n)+2nh_B=o(n)$. The reduction therefore preserves both quantities and has order at least $n$. This contradicts (1) and the local minimality hypothesis, proving (2).

## What this gives on the original sites

By (2) the log measure of $\beta^q$ is $qH$ for each fixed stride. Applying the interleaving bound from (5) with $r=1$ at width $n$ gives $E_G(n)\ll_q X$. Thus at $w=n$, $\lfloor n/q\rfloor$ or $\lceil n/q\rceil$, the volume upper bound gives $V_w(G)\le wqH+O_q(X)$. Both the binary and signed log counts are at most $V_w(G)+O(d)$ by adjoining unit cells, using dilation three for the signed case. The [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) and preservation through $qn$ sites therefore give (3).

Each class in the original word supplies $\exp(S+O_q(X))$ distinct values. For any $a$ classes their sum has at most $e^S$ values, so the largest fiber on the product has size at least $\exp((a-1)S-O_q(X))$. Choosing all but the last coordinate gives the matching upper bound. Subtract a fixed tuple in that fiber to get distinct signed tuples with total zero. By the signed upper bound, tuples with some zero coordinate number at most $a\exp((a-2)S+O_q(X))$, and the total number is at most $\exp((a-1)S+O_q(X))$. As $X=o(S)$ this proves (4).

Fixing $b<a$ coordinates leaves at most $\exp((a-1-b)S+O_q(X))$ completions in either family by the same argument. Thus the largest atom of the projected uniform law is at most $\exp(-bS+O_q(X))$. The reverse bound follows by counting all values on the $b$ coordinates. Taking the negative log proves the min-entropy assertion. The result supplies many mixed relations, without forcing a uniform positive lower bound on $u$.
