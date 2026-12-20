# Joint spectral counts on several intervals

The cost of imposing many positive spectral thresholds in one interval is the sum of the thresholds on a maximum-weight independent set of directions. Costs on disjoint intervals add, even for different sets of directions in the same random frequencies. The proof allows all polynomial directions within the given degree and height bounds simultaneously.

## Statement

Suppose uniform binary growth fails and use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Write $x$ for the selected multiplier in the $n$-bit prime field $\mathbb F_p$, $M$ for the log number of distinct binary sums on its first $n$ powers and $h=M/n$. The [lift and scale estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give a nontorsion unit $\beta$ reducing to $x$, of degree $d$ and log measure $H$ with

~~~math
                 H\sim h\to0,\qquad d\ln n=o(M).
~~~

Fix a positive integer $r$. Draw $\xi$ uniformly in $\mathbb F_p^r$. Use a bounded number of disjoint integer intervals $I\subseteq[0,n)$, each of length at least $\gamma n$ for some fixed $\gamma>0$. Each interval has a list $\mathcal V_I$ of polynomial rows $v\in\mathbb Z[T]^r$ with $v(x)\ne0$. Write $`\|v\|_1`$ for the sum of the absolute values of all coefficients over the entire row. Assume

~~~math
    \deg v\le D=o(n),\qquad
    \|v\|_1\le B,\quad B\ge1,\quad d\ln B=o(M).                        \tag{1}
~~~

In particular coefficients bounded by any fixed power of $n$ are allowed. Define

~~~math
 X_{I,v}(\xi)=\frac1{|I|}\sum_{i\in I}
      \cos\left(\frac{2\pi}{p} x^i v(x)\xi\right).
~~~

Assign thresholds $0\le u_{I,v}\le1-\delta$ for fixed $\delta>0$. In each interval take a maximum-weight basis of the rows $v(x)$, with weights $u_{I,v}$. Write $C_I$ for its total weight, zero for an empty list. Then

~~~math
  \boxed{\displaystyle
       \ln\Pr\{X_{I,v}\ge u_{I,v}\ \text{for all }I,v\}
                      =-h\sum_I |I|C_I+o(M).}                         \tag{2}
~~~

Multiplication of the probability by $p^r$ gives the count. The lists, thresholds and intervals can vary with the input. The ranks can equivalently be computed on the rows $v(\beta)$ over $\mathbb Q(\beta)$. No independence assumption connects different intervals.

There is also a simultaneous description of the values attaining this exponent. Within an interval suppress $I$ in the notation and set

~~~math
   \bar u_v=\max\{t\in[0,1]:v(x)\in
                 \mathop{\mathrm{span}}\{w(x):u_w\ge t\}\}.
~~~

We have $\bar u_v\ge u_v$. For every fixed $\epsilon>0$ one can add all the requirements $|X_{I,v}-\bar u_{I,v}|\le\epsilon$ in (2) without changing the exponent. For example the three directions $(1,0),(0,1),(1,1)$ at common level $u$ throughout the word cost $2uM+o(M)$. In one frequency any number of allowed nonzero directions in one interval cost just the largest threshold times $h|I|$ up to $o(M)$.

## Rank and the cost of separating intervals

Every square minor of size at most $r$ has degree at most $rD$ and sum of absolute coefficients at most $r! B^r$. A nonzero value at $\beta$ has log absolute field norm at most $d\ln(r! B^r)+rDH=o(M)$. It cannot reduce to zero since $\ln p\sim n\ln2$. Vanishing at the unit implies vanishing upon reduction, proving the rank assertion.

We use the following estimate also for any bounded number of disjoint subintervals $J$ of arbitrary lengths. In each take at most $r$ directions satisfying the same height and degree bounds, linearly independent at $x$ **within** that subinterval. For arbitrary deterministic phases $\phi_{J,v,i}$,

~~~math
  \ln\mathbb E_\xi\exp\left(
       h\sum_{J,v}\sum_{i\in J}
         \cos(2\pi x^i v(x)\xi/p+\phi_{J,v,i})\right)\le o(M).
                                                                         \tag{3}
~~~

Replacing each exponential by one plus its exponent costs $O_r(nh^2)=o(M)$ in logarithms. In the Fourier expansion take absolute values after integration. This discards the phases and gives an upper bound by the product integral with phases zero. Each contributing term has signed digits in $`\{0,\pm1\}`$ on the indicated sites and directions, and total vector reading zero in the field.

The reading lifts to a zero vector at $\beta$. A nonzero coordinate there would have log absolute norm at most $d\ln(rnB)+(n+D)H=O(M)=o(\ln p)$. For an integer cut $t$ between successive subintervals take the vector sum from sites $i<t$ at $\beta$ and divide it by $\beta^t$. It is integral since $\beta$ is a unit. At each conjugate $z$, each coordinate has absolute value at most

~~~math
                            rnB\max(1,|z|^D).
~~~

For $|z|\ge1$ use the preceding sites. For $|z|<1$ use the negative of the remaining sites. Thus each coordinate has at most $\exp(O(d\ln(2rnB)+DH))=e^{o(M)}$ choices. Indeed partition each real coordinate and each real and imaginary part at one representative of every complex pair into intervals of length $1/4$. Two distinct algebraic integers in the same box would have difference of absolute norm below one. Since the number of cuts and $r$ are bounded, the entire list of partial sums costs $e^{o(M)}$ possibilities. This accounts for shifts of the polynomial rows across interval boundaries. The same boxes also contain all coordinates of $v(\beta)$ under (1). Consequently the number of distinct evaluated rows $v(x)$ in all the lists is at most $e^{o(M)}$ regardless of how many polynomials occur.

Fixing those sums prescribes a target for each subinterval after reduction. The weight at that target is at most the weight at zero, by the triangle inequality for Fourier coefficients of the nonnegative product of $1+h\cos$ factors. At zero the integral factors over the independent directions since the corresponding scalar frequencies are independent uniform variables. Each scalar factor is the signed return series $Z_{|J|}(h/2)$ at $x$, as translation of the exponents preserves uniformity. The [uniform critical bound through the full width](the-critical-abel-average-vanishes-at-the-selected-primes.md#the-abel-average-and-the-spectrum) gives $\ln Z_w(h/2)=o(wh)$ for every $1\le w\le n$. Multiplying and summing over the possible cuts proves (3).

Use the maximum-weight basis in each interval in (3), with zero phases. The exponential Markov bound proves the upper estimate in (2).

## Counting strings of small phases

For a uniform $\eta\in\mathbb F_p$, $0<\rho<1/4$ and $m\le2n$, we will use

~~~math
   \Pr\left\{\max_{0\le i\lt m}\|\eta x^i/p\|_{\mathbb R/\mathbb Z}
                                 \le\rho\right\}
          \ge \exp\big(-mH-O(d\ln(2n/\rho))\big).                    \tag{4}
~~~

The same holds after a common shift of the exponents. Each string in turns is the evaluation of an additive character of $\mathbb Z[\beta]$ obtained by reduction. When $m<d$ partition the full $m$-torus into boxes of side at most $\rho$. Otherwise let $A$ be the $m\times d$ integer matrix of the powers in the power basis. Every string has the form $A y\bmod1$ with $y\in(\mathbb R/\mathbb Z)^d$. Choose $d$ rows with maximal absolute determinant, giving an invertible matrix $U$. We have

~~~math
             |\det U|\le d^{d/2} e^{mH},\qquad
                        |(AU^{-1})_{ij}|\le1 .
~~~

For the first estimate pass to conjugate coordinates, multiplying the absolute determinant by the square root of the absolute discriminant of the power basis, at least one. The column at $z$ has length at most $\sqrt d\max(1,|z|^m)$. The second bound is Cramer's rule.

Represent $Uy$ as $s+b$ with $s\in[0,1)^d$ and $b\in\mathbb Z^d$. Retain $b$ modulo $U\mathbb Z^d$, of index $|\det U|$, and the box of $s$ in a grid of mesh at most $\rho/d$. Two strings with the same data differ by at most $\rho$ modulo one at every position by the second bound. There are at most $|\det U|\lceil d/\rho\rceil^d$ data values. Take the largest class of field frequencies and subtract one member of that class from all of them. This proves (4).

## Forcing the thresholds together

In each interval scan the rows in decreasing order of threshold, keeping each row that increases the rank. This gives a maximum-weight basis since for every $t$ its rows of threshold at least $t$ span all such rows. Integrating their cardinality over $t$ gives $C_I$. For any listed row the minimum threshold among the basis vectors used with nonzero coefficient in its unique expansion is $\bar u_v$.

Fix $0<a<\min(\epsilon/4,\delta/2)$. For each retained basis vector $b$ require it to be active on the first $\lfloor(u_b+a)|I|\rfloor$ sites of that interval. Split at those endpoints, producing at most $r+1$ subintervals. On a subinterval $J$ call every row in the span of its active basis vectors active as well. Then $v$ is active on precisely the first $\lfloor(\bar u_v+a)|I|\rfloor$ sites. Write $r_J$ for the number of active basis vectors. Thus

~~~math
          L=\sum_J r_J|J|
                =\sum_I |I|(C_I+a\,\mathop{\mathrm{rank}}\mathcal V_I)
                     +O(1).                                         \tag{5}
~~~

Let $E$ require $`\|x^i v(x)\xi/p\|_{\mathbb R/\mathbb Z}\le n^{-2}`$ for every active row at every active site. We claim

~~~math
                          \Pr(E)\ge e^{-hL-o(M)}.                     \tag{6}
~~~

In a nonempty subinterval with $r_J>0$, choose $r_J$ columns in which the active basis rows have nonzero minor $P(x)$. Cramer's rule gives for every active row

~~~math
              P(x)v(x)=\sum_b P_{b,v}(x)b(x),
~~~

with the sum over the active basis. Every polynomial here is a minor of degree at most $rD$ and absolute coefficient sum at most $r!B^r$. Set $\rho=n^{-2}/(2r\cdot r! B^r)$. For each active basis vector take the scalar frequency $\eta_b=b(x)\xi/P(x)$. If its phases in turns are within $\rho$ of zero on $J$ extended by $rD$ sites to the right, for every such $b$, then the requirements of $E$ on $J$ follow. These enlarged windows may overlap.

To impose all these conditions multiply the functions

~~~math
           \psi_\rho(t)=\left(1-\|t\|_{\mathbb R/\mathbb Z}/\rho\right)_+
~~~

at the indicated scalar phases. The product is between zero and the indicator of $E$. Its factors have nonnegative Fourier coefficients since the tent is the normalized autocorrelation of an interval. The expectation of the product is therefore at least the product of the expectations grouped by $(J,b)$, by retaining the constant term from each group. Each $\eta_b$ is uniform. On requiring radius $\rho/n^2$ instead of $\rho$ its group product is at least $(1-1/n^2)^{2n}$. By (4) its expectation is at least $\exp(-|J|H-o(M))$, since $rD=o(n)$ and $d\ln(2n^3/\rho)=o(M)$. This proves (6) with no independence required between the enlarged windows.

It remains to bound the contribution from inactive sites. For any fixed $\tau>0$ and any inactive row $v$ on $J$, the probability of $E$ together with

~~~math
     \left|\sum_{i\in J}\cos(2\pi x^i v(x)\xi/p)\right|\ge\tau n
~~~

is at most $2\exp(-hL-\tau M+o(M))$. Indeed add this row on $J$ to all the active bases in (3), using phase zero or $\pi$ on the added row. Independence within $J$ holds by inactivity, and the active basis cosines sum to at least $(1-O(n^{-4}))L$ on $E$. The error in (3) is uniform over these choices. By the bound on distinct evaluated rows and (6) the conditional probability of any such exception given $E$ tends to zero.

Outside the exceptions every $X_{I,v}$ differs from $\bar u_{I,v}+a$ by at most $(r+1)\tau/\gamma+o(1)$. Choose $\tau$ small enough that this is below $a/2$. All thresholds and all the additional $\epsilon$ bounds hold. Equations (5) and (6), followed by $a\downarrow0$, prove the lower estimate in (2).

## Different blocks in the same direction

The result also allows linear combinations across disjoint blocks. Fix a bounded number $b$ of equal-length blocks $[t_j,t_j+m)$ in $[0,n)$, pairwise disjoint. Use intervals $I$ within $[0,m)$ still of lengths at least $\gamma n$. Form a column of $br$ frequencies

~~~math
                     \Xi=(x^{t_1}\xi,\ldots,x^{t_b}\xi)^{\mathsf T}
~~~

by stacking the $r$-vectors, and use polynomial rows of length $br$ satisfying (1). The conclusion (2) and the additional $\epsilon$ bounds hold with the ranks of these rows in $\mathbb F_p^{br}$, even though $\Xi$ is determined by just $r$ frequencies. For example with one frequency and two blocks one can test the cosines of the two phases and of their difference. The cost on the entire pair is $mh$ times the sum of the two largest thresholds, up to $o(M)$.

To see this, in (3) expand the signed digits as before. The vector reading has $r$ components with contributions on the physical subintervals $t_j+J$. The polynomial rows in each physical subinterval are the corresponding $r$ entries of the original rows. The same digit contributes to several subintervals. Lift the zero vector and use all cuts between consecutive physical subintervals, with $br$ replacing the bound on the number of directions per site. There are still only $e^{o(M)}$ lists of partial sums. Fixing one prescribes, for each $J$, the target for its entire $br$-vector of readings before the shifts by $t_j$. To bound its weight apply Fourier inversion with a fresh uniform vector in $\mathbb F_p^{br}$. The independent directions there give the same bound by the product of scalar signed series. Different $J$ use disjoint digits, so this proves (3) in the stated variant.

In (6) use Cramer's rule in the $br$ formal coordinates. Each scalar $\eta_b$ there, as a linear form in the original uniform $\xi$, is either uniform or identically zero. In the second case its product of tents equals one. Positivity still multiplies the lower bounds, and the new form of (3) handles the inactive sites. These are the only changes needed.

## The joint generating function

For nonnegative coefficients $\lambda_{I,v}$ with $\sum_{I,v}\lambda_{I,v}=O(1)$, the same law gives

~~~math
  \frac1M\ln\mathbb E
        \exp\left(h\sum_I |I|\sum_{v\in\mathcal V_I}
                               \lambda_{I,v} X_{I,v}\right)
   =\sum_I\frac{|I|}n
       \max_{A\subseteq\mathcal V_I}
          \left(\sum_{v\in A}\lambda_{I,v}-\mathop{\mathrm{rank}} A\right)+o(1).
~~~

For the lower estimate impose threshold $1-\delta$ on each maximizing subset and zero elsewhere, then send $\delta$ to zero. For the upper estimate work separately in each interval. Maximize $\sum_v b_v$ subject to $0\le b_v\le\lambda_v$ and $`b(A)\le\mathop{\mathrm{rank}} A`$ for every subset, writing $b(A)=\sum_{v\in A}b_v$. Every row with $b_v<\lambda_v$ belongs to a tight set by maximality. Unions of tight sets are tight by submodularity of rank. Their union therefore shows

~~~math
     \sum_v(\lambda_v-b_v)
                =\max_A\left(\sum_{v\in A}\lambda_v-\mathop{\mathrm{rank}}A\right).
~~~

The vector $b$ is a convex combination of indicators of independent sets. Indeed for any linear functional discard its nonpositive coefficients and scan the rest in descending order, keeping rows that increase the rank. The constraints on $b$ for each prefix show by summation by parts that the indicator so obtained has at least the value at $b$. This proves the claim by separation. Bound the contribution of $\lambda_v-b_v$ using $X_{I,v}\le1$. For the remaining exponential use convexity over the choices of independent sets in all intervals and apply (3) uniformly. This proves the formula. Excluding the hypothetical slow sequence remains necessary for uniform growth.
