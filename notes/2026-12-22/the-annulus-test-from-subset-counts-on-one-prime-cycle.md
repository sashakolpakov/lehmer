# The annulus test from subset counts on one prime cycle

## A finite experiment

The [compact annulus test](a-compact-annulus-with-a-uniform-error-after-every-shift.md#the-finite-calculation) can be run using counts in cyclic groups. No root locations or defining polynomials occur in the experiment. The radius is measured by adding binary digits at the **middle** of a long word.

For each integer $m\ge8$ put

~~~math
   n=m^6,\qquad K=m^5,\qquad N=10n^2 .
~~~

Take primes $p$ of bit length $N$ and $`x\in\mathbb F_p^\times`$ of order at least $N$. For $0\le k\le K$ let $`Y_k`$ count distinct subset sums of the indexed list

~~~math
     2^a x^i,\qquad -n\le i\le n,\qquad
              0\le a< b+k\,1_{\{0\le i<4m\}} .                       \tag{1}
~~~

Use $b=9$ first. Equivalently the word has nine binary digits per position and $k$ additional digits at $4m$ consecutive positions. Each indexed entry is independently available once. Negative exponents can be removed by multiplying the entire list by $x^n$.

Choose a pair minimizing $`\Pi=\prod_{k=1}^K Y_k`$. Use only this pair at this $m$, with any tie choice. Define

~~~math
     s_m=\frac{\ln\Pi}{2nK},\qquad
     b_m=\left\lfloor m\left(\frac{K\ln Y_K}{\ln\Pi}-1\right)
                              \right\rfloor .                         \tag{2}
~~~

The integer in (2) is obtained by comparing powers of positive integers. To test $`b_m\ge l`$, compare $`Y_K^{mK}`$ with $\Pi^{m+l}$.

**Theorem.** The following are equivalent.

1. At every sufficiently large prime of bit length $v$ and every multiplier of order at least $v$, the first $v$ powers starting at one give at least $2^{cv}$ distinct subset sums for an absolute $c>0$.
2. $`\displaystyle\sum_{m\ge8} b_m/m^2<\infty`$.
3. For the same selected pairs, the following series of losses between just the two endpoint counts converges,

~~~math
            \boxed{\displaystyle
                \sum_{m\ge8}\frac1m
                   \left(1-\frac{\ln Y_0}{\ln Y_K}\right)<\infty .}   \tag{3}
~~~

In fact, uniformly over all choices at ties,

~~~math
   \sum_{m\ge M}\left|\frac{b_m}{m^2}-
                        \ln\frac{s_m}{s_{m+1}}\right|\ll\frac1M .      \tag{4}
~~~

The positive series may equivalently be tested by boundedness after inserting $r^m$ for $`0<r<1`$. The argument gives the unconditional bound $3\ln\ln M-3\ln\ln\ln M+O(1)$ for the partial sums of assertion 2 through $M$. Convergence remains open.

**Ordinary binary version.** One can use $b=1$ in (1), so $`Y_0`$ is exactly the ordinary subset count. Cap the minimum $`s_m`$ in (2) at $`c_0=(\ln2)/2^{14}`$. Whenever the cap is reached, put $`b_m=0`$ and set the corresponding summand of (3) to zero. In all other cases use (2) and (3) unchanged. The theorem, including (4), holds with this convention. All comparisons with the cap reduce to integer powers as well.

## The radial quantity read by the central positions

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, with degree $d$, roots $`z_i`$ and log measure $h$. Put $`u_i=|\ln|z_i||`$ and write

~~~math
   L_P(t)=\frac12\sum_i\max(t,u_i),\qquad
   T=\frac{\ln2}{m},\qquad
   G_P(m)=\frac1T\int_0^T L_P(t)\,dt
          =h+\sum_i\frac{(T-u_i)_+^2}{4T}.                           \tag{5}
~~~

Thus $`L_P(0)=h`$ and $`G_P(m)\ge dT/4`$. In particular both $`G_P`$ and its logarithmic derivative at this scale can be recovered to high precision if we can count words with the extra digits. Direct differentiation gives

~~~math
       R_P(m)=-\frac{d\ln G_P(m)}{d\ln m}
              =\frac{L_P(T)}{G_P(m)}-1
              =\frac{\sum_i (T^2-u_i^2)_+}{4T G_P(m)} .              \tag{6}
~~~

Only roots in $`2^{-1/m}<|z_i|<2^{1/m}`$ contribute to the last numerator.

Let $`g_m`$ be the minimum of $`G_P(m)`$ over these polynomials, including the constant competitor $`c_0`$ in the ordinary binary version only. For that competitor put $`L(t)=c_0`$ and $R=0$. The minimum is attained by the degree bound in (5) and finiteness at bounded degree and measure. Each $`G_P(m)`$ decreases to $h$, so $`g_m`$ decreases to the infimum of log measures, capped if applicable. Its positivity in the limit is equivalent to assertion 1 by the [unit and prime cycle comparison](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima).

We prove that every selected pair below the cap comes from a polynomial $P$ with

~~~math
 \begin{aligned}
     s_m&=g_m+O(m^{-3})=G_P(m)+O(m^{-3}),
     \\ \frac{\ln Y_k}{2n}&=L_P(k\ln2/n)+O(m^{-3})
                           \qquad(0\le k\le K).
 \end{aligned} \tag{7}
~~~

In the uncapped case this applies to every selected pair. When the constant competitor is selected, the same comparison of $`s_m`$ and $`g_m`$ holds and the formal constant values replace the other measurements.

## A uniform volume estimate for the digit counts

First work at $\alpha$ in characteristic zero. Assume $d\le4m$ and either $b=9,\ h\le1$ or $b=1,\ h\le1/200$. Then the second estimate in (7) holds uniformly, with $`Y_k`$ now counting at $\alpha$.

Use the real embedding space, one plane per complex pair, and the vectors $`v_i`$ of the powers of $\alpha$. Put $`C_i=2^{b+k1_{\{0\le i<4m\}}}-1`$ and form the symmetric zonotope

~~~math
                       Z=\sum_{i=-n}^n C_i[-v_i,v_i].
~~~

Each position may be replaced, without changing any count, by $`C_i`$ copies of its power, since choosing a subset gives every digit from zero through $`C_i`$. Signed readings of these copies have the same cardinality by translation and doubling.

In each embedding the radius of $Z$ is at most
$`\exp(O(m+\ln n))\max(e^{n u_i},2^k)`$, by summation or the triangle inequality, using $`u_i\le h`$. Conversely $Z$ contains a product of intervals and disks with these latter maximum radii multiplied by $\exp(-O(m\ln m))$. To see this, the first $d$ power vectors form a real basis. Their determinant has magnitude at least $2^{-d/2}$ by the nonzero integral discriminant. The minors of size $d-1$ are bounded by $d!\exp(dh)$ by expanding the real embedding matrix, since a complex pair occurs in two rows. Hence the basis cube contains a ball of radius $\exp(-O(m\ln m))$. Apply this to the three blocks of $d$ positions starting at $-n,0,n-d+1$. Multiplication by the starting power scales each interval or disk by its modulus. The middle block supplies at least $2^k$ copies per position. Taking their sum gives the claimed lower inclusion. Consequently

~~~math
               \ln\mathrm{vol}(Z)=\sum_i\max(nu_i,k\ln2)
                                                  +O(m^2\ln m).       \tag{8}
~~~

The upper count follows by packing balls of radius $1/2$ in the maximum embedding norm, since distinct readings differ by a nonzero algebraic integer even at negative powers. For the lower count we need an error of only $O(m^2\ln m)$ in the logarithm.

### Rounding with repeated columns

Set $l=m^2$. Choose a monic degree-$`l`$ relation expressing the leading power in terms of the preceding $l$ powers, with real coefficients $`c_1,\ldots,c_l`$ valid in all embeddings. We may arrange

~~~math
                        \sum_j c_j^2\le e^{2h+o(1)}-1 .              \tag{9}
~~~

Indeed write $f(w)$ for the log volume of $w$ consecutive coefficient shifts of $P$ and take $w=l+1-d$. The squared norm of the last orthogonal residual is $e^{2(f(w)-f(w-1))}$, including the leading one. The increments decrease weakly by shifting earlier trials. Moreover

~~~math
           f(w)\le (l+1)h+(d/2)\ln(l+1).
~~~

For this bound the [complementary minor identity](the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) expresses the shift volume as the row volume of the first $l+1$ powers in the power basis. Evaluate at all $d$ complex roots. The absolute evaluation determinant is at least one, and Hadamard on the resulting rows gives the bound. Thus the last increment is at most $f(w)/w\le h+o(1)$ uniformly, proving (9).

Order the copies by decreasing exponent. For each copy outside the final $l$ positions use a column with diagonal one and subtract its prediction from the preceding powers, distributing each coefficient $`c_j`$ equally over all copies at that power. These sites occur later in the order. The squared column sum below the diagonal is at most

~~~math
                    \frac{e^{2h+o(1)}-1}{2^b-1}<67/3200
~~~

in both of the stated ranges. On the final $l$ positions use identity columns. The [triangular rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) now covers $Z/32$ by translates, at the distinct signed readings, of 50 times the zonotope of the final $l$ positions with their copies. Indeed all other columns have zero reading. The final positions start at $-n$, away from the enlarged middle. Their log volume is at most $lh+O(d\ln(2l))$, by translating to start at power zero, which preserves volume, and bounding each embedding radius. Comparing volumes proves the lower count.

By (8) the two count estimates differ from $`\sum_i\max(nu_i,k\ln2)`$ by at most $O(m^2\ln m)$. Division by $2n$ proves the asserted accuracy. The average over $k=1,\ldots,K$ differs from (5) by $O(m^{-3})$ as well, since the right Riemann sum for $`L_P`$ has error at most $d\ln2/(2n)$.

## Passing between the minima

For the upper bound on $`s_m`$, take a minimizing polynomial for $`g_m`$ when the constant has not won. The trial $X^2-X-1$ gives $`g_m\le\ln((1+\sqrt5)/2)<1/2`$ for large $m$. Hence $`d\le4g_m/T<4m`$ and $`h\le g_m`$. In the binary case $`h\le c_0`$. There is a reducing prime of the required bit length at which the multiplier has order at least $N$. Indeed the [reducing prime argument (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies with $`\ln(|\mathrm{disc}(P)|d^d)=O(m\ln m)=o(N)`$. It uses [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2) for the identity extension of the root field and discards prime ideals of higher residue degree. The bound $`2^d e^{Nh}<2^{N-1}`$ excludes zeros of $\alpha^j-1$ in reduction for $`1\le j<N`$. Counts cannot increase under reduction, so $`s_m\le g_m+O(m^{-3})`$. The cap gives this directly if it wins the algebraic minimum.

For the reverse direction consider any selected pair below the cap, or the uncapped minimizer. In particular $`s_m<1/2`$ eventually. The base binary list must have a collision since its log count divided by $2n$ is at most $`s_m`$. After translating exponents upwards by $n$, take a primitive irreducible factor $P$ of this collision polynomial vanishing at $x$. Trimming the two ends shows that it is a unit polynomial, which we take monic. Its degree is at most $2n$, and $e^h\le\sqrt{2n+1}$ by Jensen and Parseval. It is noncyclotomic, since a cyclotomic order $l$ would be at least $N$ and $\varphi(l)\ge\sqrt{l/2}>2n$.

Every count transfers exactly to a root $\alpha$ of $P$. Indeed for each nonzero comparison polynomial $R$ from any of the lists, after the same translation,

~~~math
       |\mathrm{Res}(P,R)|\le
          (2n+1)^n\left((2n+1)2^{b+K}\right)^{2n}
                               =\exp(o(n^2))\lt p .
~~~

Thus $R(x)=0$ forces $P\mid R$, and the converse follows by monicity. If $d\ge4m$, the middle positions alone have independent powers over the rationals. They give $`\ln Y_k\ge 4m(b+k)\ln2`$, implying $`s_m\ge\ln2`$ by averaging, a contradiction.

### Bounding the measure from the base count

In the binary version the [binary lattice estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives

~~~math
                   s_m\ge\frac{\min(h,\ln\sqrt2)}{48}.
~~~

Indeed a rank-$`a`$ lattice of integer relations has log covolume at least $ah$, by orthogonalizing an integral echelon basis in increasing degree. Each residual remains divisible by $P$ over the reals, with nonzero integral leading coefficient, so Jensen and Parseval apply. The displayed bound and $`s_m<c_0`$ give $`h<1/200`$.

For the uncapped version we show that $h\ge1$ would give $`s_m>1/2`$. Use independent uniform digits from zero through $511$ in the base word. After revealing all digits before the current one, subtract them and divide out the current power. The observation now has the form $`D_0+\sum_{j=1}^w D_j\alpha^j`$ with $w$ the remaining length. There is a real linear functional on the embedding space taking one to one and values $`a_j`$ on these subsequent powers with

~~~math
                       \sum_j a_j^2\le (e^{2h}-1)^{-1}.
~~~

If one is outside their real span take all $`a_j=0`$. Otherwise take the least squared-norm solution $c$ expressing one by the subsequent powers. It is orthogonal to the kernel, so $`a_j=c_j/\|c\|^2`$ defines such a functional on their span. The polynomial with constant term one from that solution is divisible by $P$ over the reals. Apply Jensen and Parseval to its reversal, using the unit property, to get $`1+\|c\|^2\ge e^{2h}`$.

Subtracting the mean noise from the scalar observation gives an estimator of $`D_0`$ of mean square error at most $(512^2-1)/(12(e^2-1))$. Conditional on the observation, add an independent uniform variable on $[-1/2,1/2]$ to the digit. This preserves its conditional entropy as differential entropy, increasing the mean square error by $1/12$. The Gaussian entropy bound and Jensen therefore give information per digit at least

~~~math
      \ln512-\frac12\ln\left(
         \frac{2\pi e}{12}\left(1+\frac{512^2-1}{e^2-1}\right)\right)
                  >\frac12 .
~~~

The chain rule for the information between the whole word and its reading gives the contradiction, since this information is at most $`\ln Y_0`$. We have proved the required $`h<1`$.

Applying the volume estimate and its average to the transferred counts proves (7), as $`G_P(m)\ge g_m`$. If the cap on the finite minimum was active then $`g_m\le c_0=s_m`$, and the earlier upper bound suffices.

## The derivative error is summable

Both $`G_P(m)`$ and $`g_m`$ are $\gg1/m$ for large $m$, so the comparison errors in (7) are $O(m^{-2})$ in logarithms. Let $`R_m`$ be (6) for the selected lift at $m$ or zero for an active cap. From (6) and (7),

~~~math
                     b_m/m^2=R_m/m+O(m^{-2}).
~~~

For a fixed polynomial $`0\le R_P\le1`$, and $`R_P`$ is Lipschitz with constant three in $\ln m$. Indeed write $`R_P`$ as the ratio of $`\sum_i(1-u_i^2/T^2)_+`$ to $`4G_P/T`$. The numerator is at most $d$ with absolute log-time derivative at most $2d$ away from the finitely many corners. The denominator is at least $d$ and has logarithmic derivative $`1-R_P`$. The same bounds hold for the constant competitor.

Put $`\eta_m=\ln(s_m/s_{m+1})`$. Each selected polynomial has log score within $O(m^{-2})$ of the log minimum. Test the earlier selection at the later index and the later selection at the earlier index. Integrate (6) on the interval in $\ln m$ and use the Lipschitz bound. This yields

~~~math
        \frac{R_m}{m}-O(m^{-2})\le\eta_m
                 \le\frac{R_{m+1}}m+O(m^{-2}).
~~~

For $`e_m=\eta_m-b_m/m^2`$ we obtain $`e_m\ge-O(m^{-2})`$ and $`e_m\le(R_{m+1}-R_m)/m+O(m^{-2})`$. Summation by parts bounds the signed sum of the latter differences from $M$ through any later index by $1/M$. Using $`|e_m|\le e_m+O(m^{-2})`$ proves (4). Thus assertion 2 is equivalent to positivity of the limiting minimum. The [degree lower bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives $`g_m\gg(\ln\ln m/\ln m)^3`$ at large $m$ by the degree restriction on its winner. This proves the stated upper bound on partial sums by telescoping.

Finally write $`D=L_P(T)-h=\tfrac12\sum_i(T-u_i)_+`$. Then $`0\le G_P-h\le D/2`$, so

~~~math
 \frac{D}{2L_P(T)}\le R_P(m)\le \frac{2D}{L_P(T)} .
~~~

By (7) the ratio $`D/L_P(T)`$ differs from $`1-\ln Y_0/\ln Y_K`$ by $O(m^{-2})$, with both quantities defined as zero when capped. This proves equivalence with (3). Positivity gives the Abel formulations by monotone convergence.

In particular, in the ordinary binary version the missing bound concerns the gain from just the extra rows of binary weights over the middle $4m$ sites, measured at the pair selected in (2). The proof controls the approximation error in this reduction. It does not control the sum of those gains by an absolute constant.
