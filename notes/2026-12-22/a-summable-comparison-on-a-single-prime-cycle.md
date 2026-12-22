# A summable comparison on a single prime cycle

## Two integer minima and a doubled word

Let $n=2^j$. Use primes $p$ of bit length $10n^2$ and multipliers $x$ of order at least $10n^2$ modulo $p$. For $m=n,2n$ define the two positive integers

~~~math
 A_m(x,b)=\min_M b^{m-r}\det(MM^{\mathsf T}),\qquad b=2,3 .
~~~

Here $M$ is any integer matrix with $r$ independent rows in $m$ columns such that each row $v$ satisfies $`\sum_{i=0}^{m-1}v_i x^i=0\bmod p`$. Include the empty matrix with Gram determinant one. These tests are finite. In searching for a minimum all maximal minors have magnitude at most $b^{m/2}$ by Cauchy–Binet. In a row basis with any nonsingular set of pivot columns in Hermite normal form, the pivot entries are bounded by its absolute determinant. Cramer's rule expresses the remaining columns in this basis of columns with numerator minors bounded as above and denominator the pivot determinant. Thus all entries can be bounded by $m b^{m/2}$.

Choose a pair $(p,x)$ minimizing $`A_n(x,2)`$, breaking ties arbitrarily. With this same pair throughout put

~~~math
    B_j=\ln A_n(x,2),\qquad b_j=B_j/(2n),\qquad
    a_j=1-\frac{\ln A_{2n}(x,2)}{2B_j},\qquad
    c_j=\frac{\ln A_n(x,3)-B_j}{B_j}.
~~~

Both $`a_j`$ and $`c_j`$ are nonnegative by block concatenation and monotonicity in the penalty. Also $`B_j>0`$, since full rank in the kernel costs determinant at least $p$. Use sufficiently large $j$ or omit any empty initial experiments.

**Theorem.** A uniform positive exponential rate for ordinary binary subset sums at every sufficiently large prime and every multiplier of order at least its bit length is equivalent to

~~~math
          \boxed{\displaystyle\sup_{0\lt z<1}\sum_j a_j z^j<\infty .}    \tag{1}
~~~

If the positive rate fails, $`b_j\to0`$. For some absolute $\delta>0$, uniformly over the choices of ties,

~~~math
      \boxed{\displaystyle
             c_j\ln(1/b_j)\ll b_j^\delta a_j,\qquad
         \sum_j \frac{c_j\ln(1/b_j)}{b_j^\eta}<\infty
                           \quad(0\le\eta<\delta).}                  \tag{2}
~~~

Thus the change from penalty two to three is summable even after increasing its weight by a negative power of the rate. In particular it cannot account for divergence of (1) in the small-rate case. The doubled-word series in (1) itself is still open.

## Identifying the minima

Write $v=(\ln2)/2$. For a nontorsion unit $\alpha$ or a prime multiplier let $`C_m`$ denote the minimum of $`\ln\det L+v(m-\mathrm{rank}\,L)`$ over sublattices of the integer kernel of its first $m$ powers, using covolume in the span. In the prime case $`2C_m=\ln A_m(x,2)`$. Write $b(m)$ for the minimum of $`C_m/m`$ over nontorsion algebraic units. The same finiteness of matrices gives attainment. The sequence $b(2^j)$ is nonincreasing by concatenation.

At each prime in the experiment and either width $m$,

~~~math
                  C_m(x)\ge m b(m).                                 \tag{3}
~~~

In fact the whole minimizing lattice at $x$ lies in the native kernel of some nontorsion unit if its rank is positive. We give the direct argument since the width in this experiment is shorter than the bit length.

Take a minimizing basis of the bounded size above. Pick a nonzero row and a primitive irreducible integer factor $P$ vanishing at $x$. This is possible since its content is too small to vanish and $x\ne0$. The Mahler measure of $P$ is at most the row norm by Jensen and multiplicativity. For every basis row $R$,

~~~math
        |\mathop{\mathrm{Res}}(P,R)|
              \le M(P)^{\deg R}\|R\|_1^{\deg P}
              \le 2^{m^2+O(m\ln m)}\lt p .
~~~

The resultant is divisible by $p$, so $P$ divides every row. By taking an integral row echelon basis and orthogonalizing in increasing degree, each distance is at least $M(P)$. Indeed the residual is still divisible by $P$ over the reals and has nonzero integer leading coefficient divisible by the leading coefficient of $P$, by Gauss's lemma on the original row. Apply Jensen and Parseval. Thus $\ln M(P)\le v$ by comparison with the empty trial. This forces both endpoints to have magnitude one, as $M(P)\le\sqrt2$. A cyclotomic factor of order $l$ would have $l\ge10n^2$ and degree $\varphi(l)\ge\sqrt{l/2}>2n$, impossible. The totient inequality follows prime power by prime power with a possible factor $1/\sqrt2$ at two. This proves (3).

Conversely a native minimizer at $n$ with nonzero lattice has degree below $n$ and log measure at most $v$ by the same leading coefficient argument. The [uniform reducing prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) supplies an eligible reduction in the prescribed prime interval. The estimate uses [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2) with the identity extension of the field of the unit. Its proof applies with bit length $10n^2$, since $d\ln(10n^2)=o(n^2)$ for $d\le n$ and $`v<0.4`$. All native relations reduce. The zero lattice case needs no specific reduction. We conclude that $`b_j=b(n)`$ and

~~~math
                   0\le a_j\le 1-b_{j+1}/b_j .                       \tag{4}
~~~

The limit of $`b_j`$ is positive precisely under the positive rate assertion in (1). For clarity, a uniform lower bound $`H\ge h_0>0`$ on the log measures of nontorsion units implies $`b_j\ge\min(v,h_0)`$ by the leading coefficient argument. Conversely the shifts of each fixed minimal polynomial give $`\limsup b_j\le H`$ by [shift volume convergence](a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-finite-minimization-at-each-width).

At the original width $`N=\lceil\log_2 p\rceil`$, if the ordinary log support is $o(N)$ along eligible multipliers, the [binary comparison and exact lift (1)–(2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) give a unit of log measure $o(1)$. Conversely take a fixed unit of small log measure $`H<(\ln2)/2`$ and arbitrarily large primes admitting a reduction. Such primes exist even by evaluating its monic minimal polynomial at multiples of all primes up to any given bound, using its unit constant term. The order is at least $N$ eventually by the nonzero resultant bound $`2^d e^{NH}<p`$ against $T^i-1$ for $i\le N$. The shifts and the same binary comparison give log support at most $(2H+o(1))N$. This proves the assertion about the limit.

## The same polynomial at three widths

Suppose $`b_j\to0`$. Take $`t=b_j`$, $\ell=\ln(1/t)$, and a minimizing prime pair. The positive-rank lattice at $n$ lifts as in (3) to a unit $\alpha$ reducing to $x$. The native cost at $n$ is exactly $nt$ by (3) and minimization. Work in the native kernel through width $n$, using the greatest-rank minimizer at each width. Denote its codimension by $k(w)$.

For $n/2\le w\le n$, $k(w)\le nt/v=o(n)$ by monotonicity of cost in width. Thus the minimizers are nonzero and their codimensions are nonincreasing by [nesting under both shifts](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Take the last $`w<n`$ with $k(w)=k(w+1)=D$ in this interval. It exists since otherwise each step decreases the codimension. Also $n-w\le D+1$. By the consecutive-width argument at that link the lattice at $w$ consists of all fitting shifts of a primitive polynomial $G$ of degree $D$ with nonzero endpoints. It vanishes at $\alpha$ and at $x$. Here $D\ge1$ since a nonzero constant cannot vanish at $\alpha$.

Use $`f_G,E_G`$ as in the [minimum shift determinant theorem](a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-finite-minimization-at-each-width). We have $`f_G(w-D)+vD\le nt`$, hence $h=\ln M(G)=O(t)$ by Jensen. Normalize $G$ to be monic with unit constant term since $`M(G)<2`$. By concavity and $n-(w-D)=O(D)$,

~~~math
             f_G(n)\le nt-vD+O(tD),\qquad
             nt\le f_G(n-D)+vD\le f_G(n)+vD.                        \tag{5}
~~~

Put $Y=n(t-h)$. The disjoint block argument in [the proof at a minimizer](a-summable-degree-cost-at-the-minimum-shift-determinant.md#at-a-minimizing-polynomial) uses only $D\le n$, $h\ll t$ and $`f_G(n)\le nt`$. It gives $`D\ell\ll E_G(n)\le Y`$ for small $t$, in particular $`h<t`$. For every eligible monic unit polynomial $F$ of degree at most $D$, take its fitting shifts at any nontorsion root. Global minimality at $n$ gives

~~~math
     nt\le f_F(n-d_F)+v d_F\le nH_F+E_F(n)+vD .
~~~

Hence all hypotheses of the [comparison allowing errors](a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-comparison-allowing-errors) hold, without a field condition. For some absolute $\delta>0$ this yields

~~~math
                  D\ell\ll t^\delta Y,\qquad E_G(n)=Y+O(D).           \tag{6}
~~~

Use the shifts of $G$ at the **same prime and multiplier** at width $2n$. The [width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_G(2n)\le Y+O(Y/\ell)`$, so

~~~math
          2nt(1-a_j)= C_{2n}(x)
                  \le 2nh+Y+O(Y/\ell).
~~~

At width $n/2$ test the same shifts at the native root, giving $`(n/2)b_{j-1}\le (n/2)h+Y+O(D)`$. Thus

~~~math
             1-b_j/b_{j-1}\ll \frac{Y}{nt}
                        \ll a_j \le 1-b_{j+1}/b_j .                  \tag{7}
~~~

If $`b_j\to0`$ the relative drops have divergent sum, since otherwise the product of successive ratios would stay positive. Hence (7) makes the series in (1) unbounded. For positive limit (4) gives a convergent series at $z=1$. All coefficients are nonnegative, which proves (1) by monotone convergence.

## The summable change of penalty

At $n$ take the native minimizing lattice from above. All its rows vanish at $x$ and its codimension is at most $D$ by nesting. Using it at penalty three gives

~~~math
        0\le B_jc_j\le D\ln(3/2).
~~~

Now (6)–(7) give the first assertion of (2). By (4) the summand in (2) is at most a constant times $`b_j^{\delta-\eta-1}(b_j-b_{j+1})`$. Decrease $\delta$ below one if needed and integrate $s^{\delta-\eta-1}$ over the disjoint intervals $`[b_{j+1},b_j]`$ to prove convergence.

This also connects the two minimizations quantitatively. Write $t(n)$ for the minimum normalized log shift determinant at $n$ in the linked theorem. By (5) we have $`t(n)\le b_j`$. Conversely let $`G_*`$ attain $t(n)$. Its fitting shifts at a nontorsion root give $`nb_j\le nt(n)+v d_{G_*}`$. Hence by [degree summability (4)](a-summable-degree-cost-at-the-minimum-shift-determinant.md#what-is-summable),

~~~math
          \sum_j\frac{(b_j-t(2^j))\ln(1/t(2^j))}
                         {t(2^j)^{1+\eta}}<\infty
                    \qquad(0\le\eta<\delta)
~~~

when the rate tends to zero.

The proof distinguishes two operations on the same finite data. Increasing the penalty measures the cost of unused dimensions. Doubling the word can also change the minimizing relations. Controlling that second change in (1) remains necessary.
