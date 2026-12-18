# An Abel bound for ordinary powers at one lift of a prime residue

Let $p$ be a sufficiently large prime, $n=\lceil\log_2p\rceil$, and $1\le x<p$ of order greater than $2n^2$ modulo $p$. Lift $x$ to the integer $y=x+pk$, $0\le k<p^2$. At each depth $t\ge1$ take the ordinary subset sums
~~~math
    Y_t(y)=\#\left\{\sum_{i=0}^{n-1}b_i y^i\bmod p^t:
                                  b_i\in\{0,1\}\right\},
    \qquad D(y)=\sum_{t\ge1}
                \left(1-\frac{\ln Y_t(y)}{n\ln2}\right).
~~~
Since $y\ge2$ the integer sums are distinct, so this is a finite sum. At depth one every lift gives the original sums in $C_p$. The subsequent groups are $C_{p^t}$. We keep every depth, including repetitions.

Put $\mathfrak m=(p,X-x)$ in $\mathbb Z[X]$. Write $Y_t^{\rm loc}$ for the number of binary polynomials of width $n$ distinguished modulo $\mathfrak m^t$, counting each class once, and $s_t=(\ln Y_t^{\rm loc})/(n\ln2)$. Thus the Hasse derivative of order $i<t$ at $x$ is read modulo $p^{t-i}$. Write $D_{\rm loc}=\sum_{t\ge1}(1-s_t)$. This is the derivative at $z=1$ of $\sum_{t\ge0}(s_{t+1}-s_t)z^t$ with $s_0=0$. Write $H_j$ for the minimum positive log Mahler measure of an algebraic unit of degree at most $j$.

**Theorem.** At every such pair $(p,x)$,
~~~math
 \begin{aligned}
    1-s_t &\ll \exp\left(-c\exp\left(c\min\{tH_n,t^2/\ln n\}\right)\right),
    \\ D_{\rm loc}&\ll H_n^{-1}+\sqrt{\ln n}.
 \end{aligned}                                                        \tag{1}
~~~
For a proportion $1-o(1)$ of the choices of $k$, uniformly over $(p,x)$,
~~~math
    \boxed{\displaystyle
           D_{\rm loc}\le D(x+pk)\le D_{\rm loc}+o(1).}                \tag{2}
~~~
There is no averaging over primes or multipliers. Only two extra base-$`p`$ digits of the multiplier are used.

There is also a family where the square root term disappears. Let $l=\lfloor n/(16\ln n)\rfloor$. Require
~~~math
       \#\left\{\sum_{i=0}^{l-1} b_i x^i\bmod p:b_i\in\{0,1\}\right\}
                                      \le \exp(l/200).                 \tag{3}
~~~
Then $D_{\rm loc}\ll H_l^{-1}$. In particular consider the maximum over all $n$-bit primes and the multipliers satisfying the order condition and (3), with empty maximum zero. A uniform bound for this maximum of the **median of $D(x+pk)$ over $k$** on any unbounded sequence of widths would be equivalent to uniform exponential growth of ordinary subset sums. The same holds for the minimum over lifts.

## A discriminant estimate including repeated factors

Use the order $`\nu(Z)=\max\{j: Z\in\mathfrak m^j\}`$ for nonzero integer polynomials. Expanding in $U=X-x$ gives
~~~math
             \nu\left(\sum a_i U^i\right)=\min_i(v_p(a_i)+i).
~~~
The order is additive under multiplication. Indeed the terms attaining the minimum give a nonzero homogeneous polynomial over $\mathbb F_p$ in two variables, by replacing $a_iU^i$ with $(a_i/p^{v_p(a_i)}\bmod p) S^{v_p(a_i)}U^i$. These initial polynomials multiply.

For two integer polynomials $A,B$ of degrees $d,e$ suppose $r=\nu(A)\le d$, $s=\nu(B)\le e$. Then
~~~math
                  p^{rs}\mid\mathop{\mathrm{Res}}(A,B).                   \tag{4}
~~~
Translate both polynomials to the variable $U$. In the Sylvester matrix, give row $U^jA$ weight $r+j$ and row $U^jB$ weight $s+j$. In the column of exponent $i$ the valuation is at least the positive part of row weight minus $i$. For each integer $1\le a\le r+s$ there are $a$ columns with $i<a$ and at most $(a-r)_++(a-s)_+$ rows of weight below $a$. Thus every determinant product contains at least $a-(a-r)_+-(a-s)_+$ pairs with column exponent below $a$ and row weight at least $a$. Summing over $a$ counts at most the total valuation of the product, and the sum is $rs$. This proves (4).

Let $F$ be primitive of positive degree $D<n$, with nonzero constant term and leading coefficient prime to $p$. Write $L=\ln M(F)$ and $F=\pm\prod_i P_i^{b_i}$ using distinct primitive irreducible factors with positive leading terms $a_i$ and degrees $d_i$. Write
~~~math
            r=\nu(F),\qquad e_i=\nu(P_i),\qquad
            S_F=\sum_i d_i b_i^2.
~~~
We claim
~~~math
          r^2\le r L/H_n+\frac{S_F\ln n+2DL}{\ln p}.                  \tag{5}
~~~
In fact consider the positive integer
~~~math
    R=\prod_i|\mathop{\mathrm{disc}} P_i|^{b_i^2}
                  \prod_{i\lt j}|\mathop{\mathrm{Res}}(P_i,P_j)|^{2b_i b_j}.
~~~
Each $e_i\le d_i$ by the leading coefficient. If $e_i>0$, then $\nu(P_i')\ge e_i-1$, and the leading coefficient of $P_i'$ is prime to $p$ since $d_i<p$. By (4) applied also to the derivative, $`v_p(\mathop{\mathrm{disc}} P_i)\ge e_i(e_i-1)`$. Hence
~~~math
         v_p(R)\ge r^2-\sum_i b_i^2 e_i\ge r^2-r L/H_n .
~~~
Indeed $r=\sum_i b_i e_i$, and every factor with $e_i>0$ reduces to zero at $x$. Such a factor is neither $X$ nor cyclotomic by the order condition and $\varphi(q)\ge\sqrt{q/2}$. Its log measure is at least $H_n$ if a unit polynomial and at least $\ln2>H_n$ otherwise. Thus $b_i\le L/H_n$ on the indicated factors.

For the upper bound form the confluent Vandermonde matrix on monomials of degree below $D$, taking at each root $\alpha$ of $P_i$ the Taylor rows of orders $0,\ldots,b_i-1$. The squared absolute determinant times $\prod_i a_i^{2b_i(D-b_i)}$ is exactly $R$ by the root formulas for the discriminant and resultant. Each row of order $j$ has norm at most $D^{j+1/2}\max(1,|\alpha|)^D$. Summing the doubled logarithms and including the leading coefficient factors gives $\ln R\le S_F\ln n+2DL$, since $\sum_{j<b_i}(2j+1)=b_i^2$. This proves (5).

## The minimum slope at one root

For $t\ge1$ let $\lambda_t$ be the least log covolume divided by rank among nonzero sublattices of $\mathfrak m^t$ in width $n$. We prove for $1\le t\le n$ that
~~~math
              \lambda_t\gg\min\{tH_n,t^2/\ln n\}.                     \tag{6}
~~~
We may suppose $\lambda_t<\ln p$ since $H_n<0.17$ for large $n$ by the [degree-ten example](one-reversible-pair-for-the-exact-binary-growth-threshold.md). At each width $w$ choose a greatest-rank minimizer of
~~~math
             (w-\mathop{\mathrm{rank}}M)\lambda_t+\ln\det M
~~~
inside the local power, using covolume in the span. At width $n$ the minimizer is nonzero by the tie rule and discreteness. The [padding and equal codimension argument](how-much-one-more-reading-can-reveal-at-every-prime.md#selecting-the-span) applies since $X$ is a unit modulo $\mathfrak m^t$. Once nonzero, the minimizing spans use both end coordinates and their codimensions decrease weakly. Somewhere with $2n\le w<3n$ there are equal consecutive codimensions $D<n$. The minimizer at the shorter width then has the form
~~~math
                  M=\mathfrak m^t\cap F\mathbb Z[X]_{\lt h},
             \qquad h=w-D,
~~~
for a primitive $F$ of degree $D$ with nonzero constant coefficient.

Let $V(F,w)$ be the log covolume of the $h$ shifts of $F$ and put $r=\nu(F)$, $q=(t-r)_+$. A multiple $FA$ belongs to $\mathfrak m^t$ exactly when $A\in\mathfrak m^q$. Hence the index of $M$ in the $h$ shifts is $p^{q(q+1)/2}$. In the power basis in $X-x$ the first $q$ coefficients of $A$ have individual moduli $p^q,\ldots,p$ and $q\le n\le h$. Comparison with zero gives
~~~math
            V(F,w)+\frac{q(q+1)}2\ln p\le h\lambda_t.                 \tag{7}
~~~
In particular $q\ll\sqrt{\lambda_t}$. Also $L=\ln M(F)\le\lambda_t$ by the successive shift bound from Jensen and Parseval. Thus the leading coefficient is prime to $p$. If $F$ is constant it is a unit and (6) follows already. Otherwise the [quadratic multiplicity bound (6)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) yields $S_F\ll V(F,w)\ll n\lambda_t$, since $w\ge2D$. Substituting into (5) gives
~~~math
          r^2\le r\lambda_t/H_n+O(\lambda_t\ln n),\qquad
          t\le r+q\le\lambda_t/H_n+O(\sqrt{\lambda_t\ln n}),
~~~
which proves (6).

The probability of a given signed difference $Z$ of independent uniform binary words is $`2^{-n}2^{-\|Z\|^2}`$. Cauchy–Schwarz and enlarging the collision sum give
~~~math
         (Y_t^{\rm loc})^{-1}\le
                2^{-n}\sum_{Z\in\mathfrak m^t,\ \deg Z\lt n}2^{-\|Z\|^2},
~~~
including zero. Scaling this lattice by $e^{-\lambda_t}$ gives a lattice with all sublattice determinants at least one. The [weakly stable Gaussian bound (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives $1-s_t\ll\exp(-c\exp(2\lambda_t))$. For $t\ge n$, divisibility by $(X-x)^t$ modulo $p$ already separates all binary words. This proves the first line of (1). Bound the function of the minimum by the sum of the two individual bounds and compare the sums with integrals on the positive half-line, scaling $t$ by $H_n$ or $1/\sqrt{\ln n}$. This gives the second line.

## Preserving the whole sum with a single integer lift

Let $h_0$ be the maximum of $\nu(Z)$ over nonzero signed polynomials of width $n$, where signed means coefficients in $`\{-1,0,1\}`$. Then
~~~math
                              h_0\ll(\ln n)^4 .                         \tag{8}
~~~
To see this, in each $Z$ keep only the irreducible factors with positive order, retaining multiplicity. Their product $F$ has the same order as $Z$, nonzero constant term and unit leading coefficient. For positive order we have $L\le\ln M(Z)\le(\ln n)/2$ and $S_F\le nL/H_n$ since the largest multiplicity is at most $L/H_n$. Now (5) and $1/H_n\ll(\ln n)^3$ by the [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) give (8).

For a signed difference $Z$ with $h=\nu(Z)$ write
~~~math
                   W(Y)=p^{-h} Z(x+pY)\in\mathbb Z[Y].
~~~
Its reduction modulo $p$ is nonzero and has degree at most $h$. This follows by expanding in powers of $X-x$. There are at most $h$ residue classes modulo $p^2$ that contain an integer $k$ with $v_p(W(k))\ge h+1$. Otherwise choose $h+1$ such integers distinct modulo $p^2$. The remainder of $W$ modulo the monic product of their linear factors is given by Lagrange interpolation. Every denominator has valuation at most $h$ since each difference has valuation at most one. All remainder coefficients are therefore divisible by $p$. Yet the reduced remainder is $\overline W$, of degree at most $h$ and nonzero.

There are fewer than $3^n$ nonzero signed differences, so except for a fraction at most $h_0 3^n/p^2=o(1)$ of lifts, all these differences satisfy
~~~math
                    h\le v_p(Z(x+pk))\le2h .
~~~
Both the local and scalar counts are consequently $2^n$ for every $t>2h_0$.

For any $t$, evaluation at a lift projects the $Y_t^{\rm loc}$ classes to the scalar endpoints modulo $p^t$. Representatives of two distinct classes have difference of order $h<t$, so a scalar collision requires $\overline W(k)=0$ and has probability at most $h/p$ under uniform choice of $k$. The expected number of ordered equal-image pairs including the diagonal is at most
~~~math
      Y_t^{\rm loc}+t(Y_t^{\rm loc})^2/p\le(1+2t)Y_t^{\rm loc}.
~~~
By Markov's inequality and a union bound, outside a further fraction $O(1/n)$ the actual count is at most $n^2$ times this upper bound simultaneously for $1\le t\le2h_0<n$. Cauchy–Schwarz now gives
~~~math
           \frac{Y_t^{\rm loc}}{n^2(1+2t)}\le Y_t(x+pk)\le Y_t^{\rm loc}.
~~~
The total difference of normalized logarithms is $O(h_0\ln n/n)=o(1)$. This proves (2), with $D(y)\ge D_{\rm loc}$ for every lift.

## A prefix condition removing the square root term

Suppose (3) holds. At width $l$ the negative log largest atom is at most $l/200$. By the [binary atom comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) the minimum over ordinary relation lattices at threshold $u=\ln\sqrt2$ is at most $48l/200<lu$. Hence its greatest-rank minimizer is nonzero. The [common divisor argument (4)](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase) at width $l$ yields an irreducible monic polynomial $P$ of a nontorsion algebraic unit, with
~~~math
               d=\deg P\lt l,\qquad H=\ln M(P)\lt u,\qquad
                                 \overline P(x)=0 .
~~~
Indeed the saturation inequality there only needs $2^{l-1}<p$, and the root order bound holds also at the shorter width. Since
~~~math
                 \ln|\mathop{\mathrm{disc}}P|\le d\ln d+2dH<\ln p
~~~
by Hadamard on the Vandermonde, the reduced root is simple. In particular $\nu(P)=1$.

For $1\le t\le n$ with $\lambda_t\le3\ln\ln n$ we claim
~~~math
                              \lambda_t\ge tH/2 .                      \tag{9}
~~~
A lattice attaining the minimum slope has a basis of lengths at most $ne^{\lambda_t}$ by the [successive orthogonal quotient argument](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial). Indeed each quotient of rank $j$ has determinant at most $e^{j\lambda_t}$ by comparing with its kernel. Take a basis row $Z=P^b A$ with $P\nmid A$. If $b<t$, then $\nu(A)\ge t-b$. Consequently
~~~math
                          p^{t-b}\mid\mathop{\mathrm{Res}}(P,A).
~~~
For a direct proof, the simple root of $P$ lifts to a root modulo $p^{t-b}$ by adjusting one digit at a time using the invertible derivative. At that root $A$ vanishes modulo $p^{t-b}$ by the local power condition. Evaluating the integral Bézout identity for the resultant gives the divisibility.

At any complex root $\alpha$ of $P$ we have $P'(\alpha)^b A(\alpha)=Z^{[b]}(\alpha)$ for the Hasse derivative of order $b$. Its coefficient one-norm is at most $n^{b+3/2} e^{\lambda_t}$. Multiplication over roots, using $`|\mathop{\mathrm{disc}}P|\ge1`$, gives
~~~math
    (t-b)\ln p\le\ln|\mathop{\mathrm{Res}}(P,A)|
       \le nH+d\big((b+3/2)\ln n+\lambda_t\big)
       \le n\big(u+(b+2)/16\big).
~~~
This excludes $b=0$ and implies $t-b\le b$ for $b\ge1$, since $\ln p>0.68n$ for large $n$. Hence all basis rows are divisible by $P^{\lceil t/2\rceil}$. An integral echelon basis and Gram–Schmidt now give (9) by Jensen and Parseval. Indeed orthogonalization preserves divisibility over the reals and the leading coefficient remains a nonzero integer.

At these depths the Gaussian estimate therefore bounds the total deficit by $O(1/H)$. At larger slopes the bound $O(n\exp(-c(\ln n)^6))$ for their sum tends to zero. We obtain
~~~math
                     D_{\rm loc}\ll 1/H\le 1/H_l .                    \tag{10}
~~~

## The converse for the restricted test

If the infimum of the positive log measures is positive, (10) and (2) give uniform boundedness of both the minimum and median over lifts, with the convention on empty families above. Conversely suppose $H_j\to0$ and put $m=\lfloor n/(\ln n)^{10}\rfloor$. Choose $P$ attaining $H_m$ and use the [moving prime estimate](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound) to get an $n$-bit prime with a root $x$ of order greater than $2n^2$. This works at every sufficiently large width. The [norm packing bound (11)](when-the-abel-limit-commutes-with-growing-prime-size.md#a-first-derivative-with-two-sided-bounds) at width $l$ gives ordinary support at most $\exp(lH_m+O(m\ln l))$, which meets (3) eventually.

Since $P\in\mathfrak m$, agreement modulo $P^t$ over the integers implies agreement modulo $\mathfrak m^t$. At width $n$ the same norm packing bound gives
~~~math
                     \ln Y_t^{\rm loc}\le ntH_m+O(mt^2\ln n).
~~~
Summing the resulting deficits through $\lfloor\ln2/H_m\rfloor$ yields
~~~math
                D(y)\ge D_{\rm loc}
                          \ge\frac{\ln2}{2H_m}-\frac12-o(1)
~~~
for **every** lift. Indeed $m\ln n/(nH_m^3)=o(1)$ by the degree lower bound. This proves the equivalence stated after (3), using the [ordinary subset growth criterion](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md).

The local powers refine both scalar reduction modulo $p^t$ and the Hasse readings over $\mathbb F_p$. The estimate (1) does not directly give an upper bound for the sum of deficits of the coarser Hasse readings. For the full local powers it still contains the square root loss at an unrestricted multiplier, and (10) for the restricted test still depends on the log measure. A uniform bound remains open.

## A shorter prefix that also controls the Hasse readings

If (3) holds with $l'=\lfloor n/(\ln n)^4\rfloor$ in place of $l$, the same argument supplies $P$ with $d<l'$ and $H<u$. Write $Y_t^{\rm H}$ for the number of binary word readings modulo $(X-x)^t$ over $\mathbb F_p$. At this single multiplier one has
~~~math
                   \sum_{t\ge1}\left(1-\frac{\ln Y_t^{\rm H}}{n\ln2}\right)
                              \ll H^{-1}\le H_{l'}^{-1}.              \tag{11}
~~~
Indeed use the minimum slopes $\mu_t$ in these Hasse kernels, which increase weakly with $t$. Put $T=\lceil3\ln\ln n/H\rceil$. The degree lower bound gives $d(T+2)\ln n=o(n)$, since $T\ll (\ln n)^3/(\ln\ln n)^2$. For $t\le T$ and $\mu_t\le3\ln\ln n$, take a basis of lengths at most $ne^{\mu_t}$ as above. If a row $Z=P^b A$ has $P\nmid A$ and $b<t$, then $Z^{[b]}$ vanishes modulo $p$ at $x$ and is nonzero at every complex root of $P$. The resultant estimate gives
~~~math
             \ln p\le nH+d\big((b+3/2)\ln n+\mu_t\big)
                          \le nu+o(n)<\ln p.
~~~
Thus $\mu_t\ge\min(tH,3\ln\ln n)$ through depth $T$ and hence at all larger depths. The same Gaussian summation proves (11). The moving witnesses in the converse satisfy this shorter prefix condition too when the infimum is zero, since $m\ln l'=o(l')$. This leaves the problem of an absolute bound even under the shorter prefix condition.
