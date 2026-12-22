# Two counts and the Abel limit of the affine walk

Let $p$ be an $n$-bit prime and $x$ have order at least $n$. Use natural logarithms and put

~~~math
 Y=\sum_{0\le i\lt n}\{0,x^i\},\qquad
 S=\ln|Y|,\quad s=S/n,\quad \lambda=\ln p,\quad
 R=\frac{(Y-Y)\setminus\{0\}}{(Y-Y)\setminus\{0\}}.
~~~

For $z\in R$ set

~~~math
 Y_k(z)=Y+zY+\cdots+z^{k-1}Y,\qquad
 L(z)=\ln |Y_2(z)|-S.
~~~

These are ordinary sets in the prime field. In particular $0\le L(z)\le S$. For the affine walk start at zero and repeatedly multiply by $z$ and add an independent copy of the subset sum of $n$ fair bits. Write $`\mu_{k,z}`$ for the law at time $k$, and $U$ for the uniform law on the field.

## Two counts predict the whole transition

Suppose there is no uniform positive exponential growth rate for $`|Y|`$. Take $n=2^j$ and minimize $`|Y|`$ over the eligible pairs $p,x$. Discard a set of $j$ with finite sum of $1/j$. All the following estimates are as the remaining $j$ tend to infinity, so $s\to0$.

**At every minimizing pair**, uniformly for $z\in R$ and $1\le k\le C\lambda/S$ with any fixed $C$, we have

~~~math
 \boxed{\displaystyle
     H_*(\mu_{k,z})=\min\{\lambda,S+(k-1)L(z)\}+o(kS).}                 \tag{1}
~~~

Here $`H_*`$ can be any Rényi entropy, from log support through Shannon entropy to negative log peak. This includes $`\ln|Y_k(z)|`$. We can include every $`z\in(1+R)\setminus\{0\}`$ as well. The same formula holds if each independent digit is chosen uniformly among distinct values of $Y$. It allows the two laws in any order.

**At $2^{n-o(n)}$ different minimizing primes** we have a stronger conclusion. Fix $`0<\eta<1`$. For all $z\in R$ with $L(z)\ge\eta S$ put $`K_z=\lambda/L(z)`$. Uniformly for these $z$ and any fixed $`0<\epsilon<1`$, the fair-bit walk satisfies

~~~math
 \boxed{\begin{aligned}
    k\le(1-\epsilon)K_z
      &\quad\Longrightarrow\quad |Y_k(z)|\le p^{1-\epsilon+o(1)},
    \\ k\ge(1+\epsilon)K_z
      &\quad\Longrightarrow\quad
        \max_a|p\mu_{k,z}(a)-1|\le p^{-\epsilon+o(1)} .
 \end{aligned}}                                                     \tag{2}
~~~

In particular **every** residue occurs after the transition. The primes can be chosen for any one prescribed minimizing partition of the ordinary binary words. For example $z=x^{n-1}$ belongs to $R$ and has $L(z)\sim S$, so that the criterion uses the order of the original powers. We will also obtain (2) for the uninterrupted word, using $z=x^n$.

The Abel limit for a walk stopped at a geometric time is, uniformly for the same $z$ and $`0<r<1`$,

~~~math
 \boxed{\displaystyle
   \left\|(1-r)\sum_{k\ge1} r^{k-1}\mu_{k,z}-U\right\|_{\rm TV}
                       =1-r^{K_z}+o(1).}                            \tag{3}
~~~

Here total variation is half the sum of absolute differences. This estimates the mixture itself even when the stopping time is hidden. In particular $`r=\exp(-u/K_z)`$ gives $1-e^{-u}+o(1)$. Below we give a converse using the average of the distances at just one value of $u$ and a finite criterion for uniform growth.

## From field ratios to heights

Use the [degree estimates for the consecutive product count](products-of-consecutive-binary-sums-up-to-the-prime-size.md#degree-estimates-on-the-original-minimizing-pairs). There is a nontorsion algebraic unit $\beta$ reducing to $x$ in a field $F=\mathbb Q(\beta)$ of degree $d$ with $H=\ln M(\beta)\sim s$, $H\le s$, $d\ln n=o(S)$ and $\lambda/S=O((\ln n)^3)$. For its ring of integers $\mathcal O$ write $\mathfrak p$ for the degree-one prime of reduction. The absolute discriminant of $F$ is at most $d^d e^{2dH}=\exp(o(S))$ by the Vandermonde determinant. Thus $p$ is prime to the index of the power order. Write $A$ for the native binary sums at $\beta$, including zero. They have the same partition as the field sums and lie in the box

~~~math
  |\sigma a|\le B_\sigma=n\max(1,|\sigma\beta|^{n-1}),
     \qquad \sum_\sigma\ln B_\sigma=S+o(S),
~~~

counting all complex embeddings separately. Each of the two digit laws on $A$ has peak at most $\exp(-S+o(S))$ by the same degree estimates.

Represent $z$ by the reduction of $u=a/b$ with $a,b\in A-A$ nonzero. This lift is unique among such ratios, since any nonzero cross difference has absolute norm at most $`\exp(2S+o(S))<p`$. Also both $a,b$ are units at $\mathfrak p$. Write $(u)=\mathfrak a/\mathfrak b$ in coprime integral ideals and put

~~~math
        h=\ln N\mathfrak b+\sum_\sigma\ln^+|\sigma u|.
~~~

Thus $h\le S+o(S)$, since $\mathfrak b$ divides $(b)$ and $`\prod_\sigma\max(|\sigma a|,|\sigma b|)\le\prod_\sigma 2B_\sigma`$. For $u=\beta^l$ with $l=n-1,n$ the same conclusion holds directly, with $h=lH\sim S$. All the proofs below include these two choices, allowing the additional slope $x^n$ even if outside $R$. For $`z\in(1+R)\setminus\{0\}`$ use a lift $u=(a+b)/b$ instead. This only adds a factor two in the bounds for the numerator.

## Recovering one digit of a sum

Consider the native value $`W=\sum_{i=0}^{k-1}u^i A_i`$ for independent digits. It lies in the fractional ideal $J=\mathfrak b^{-(k-1)}$ with archimedean bounds

~~~math
           D_\sigma=kB_\sigma\max(1,|\sigma u|)^{k-1},\qquad
           \ln\frac{\prod_\sigma D_\sigma}{NJ}
                          = S+(k-1)h+o(S).                          \tag{4}
~~~

Take $k\le C\lambda/S$. For a fixed native value, any difference $v$ of possible first digits is in $\mathfrak a$ by cancellation at the prime divisors of $\mathfrak a$. At embeddings with $`|\sigma u|\le1`$, the remaining terms give $`|\sigma v|\le2kB_\sigma|\sigma u|`$. At the other embeddings use $`2B_\sigma`$. By the product formula,

~~~math
 \ln\frac{\prod_\sigma(2kB_\sigma\min(1,|\sigma u|))}
               {N\mathfrak a}
             =S-h+o(S).
~~~

By [ideal box packing](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds) the number of possible first digits is at most $\exp(S-h+o(S))$, using $h\le S+o(S)$. Subtract the first digit, divide by $u$ and repeat until the last digit is determined. Multiplying by the peak probabilities gives

~~~math
             \max_w\Pr(W=w)
                    \le\exp(-S-(k-1)h+o(kS)).                       \tag{5}
~~~

This estimate also holds for arbitrary independent digit laws on $A$ with the indicated peak bound.

The box in (4) bounds the native support by $\exp(S+(k-1)h+o(S))$. Within one residue class the differences belong to $J\mathfrak p$, so the corresponding bound is $`\exp((S+(k-1)h-\lambda)_++o(S))`$. Combining with (5) gives (1) first with $h$ in place of $L(z)$. Taking $k=2$ and log support shows that $L(z)=h+o(S)$ uniformly, which proves (1). This argument also gives the first line of (2).

## Keeping the same primes for every ratio

Fix the native minimizing unit first. The [prime count for a chosen minimizing partition](the-full-random-subset-transition-around-the-prime-orbit.md#selecting-primes-for-wrapped-intervals) gives $2^{n-o(n)}$ different $n$-bit primes realizing it, with order $>p^{0.49}$. The part of that proof giving this count uses only the discriminant and degree bounds above, $s\to0$ and equality of the minima. It therefore holds with just the exceptional set used here.

We spell out the dependence on the field in the [rectangular large sieve](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#a-rectangular-additive-large-sieve). Put $X=2^n$. On a fractional ideal $J$, take a probability $\nu$ supported in a box with radii $`D_\sigma`$ as in (4), and set $`V=\prod_\sigma D_\sigma/NJ`$. For each degree-one prime $\mathfrak p$ with $`X/2<p<X`$ away from the support of $J$, let $`\nu_{\mathfrak p}`$ denote reduction. Then

~~~math
   \sum_{\mathfrak p}\sum_{\xi\in\mathbb F_p^\times}
           |\widehat\nu_{\mathfrak p}(\xi)|^2
      \le \exp(o(S))(V+X^2)\sum_w \nu(w)^2 ,                         \tag{6}
~~~

where the hats use additive characters without a normalization factor.

Indeed write $\Delta$ for the absolute field discriminant and $\mathfrak D$ for the different. The dual lattice for trace pairing is $J^{-1}\mathfrak D^{-1}$. Nontrivial frequencies at $\mathfrak p$ are the nonzero classes in $\mathfrak p^{-1}J^{-1}\mathfrak D^{-1}$ modulo that dual lattice. Their annihilators are exactly $\mathfrak p$, so all classes are distinct. A nonzero representative of a difference of frequencies at $\mathfrak p,\mathfrak q$ has norm in absolute value at least $1/(X^2 NJ\Delta)$ by inclusion of its principal ideal in $(\mathfrak p\mathfrak q J\mathfrak D)^{-1}$. This bound also works for the nonzero vectors of the dual lattice.

Increase every radius by the same factor at least one to give product $NJ\max(V,2X^2\Delta)$. In real coordinates, using both real and imaginary parts at each complex place, the box of reciprocal radii contains no such nonzero dual differences. The frequency coordinates at a complex place are twice the real and minus twice the imaginary part, so the bound on the corresponding modulus is at most the reciprocal radius. As in the linked proof, majorize the box indicator by a product of rescaled copies of a fixed nonnegative Schwartz majorant of $[-1,1]$ with Fourier support in $[-1,1]$. Poisson summation in the dual quadratic form leaves only diagonal terms. Dividing the integral by the covolume $`2^{-r_2} NJ\sqrt{\Delta}`$ gives an operator bound of $`C_0^d\max(V,2X^2\Delta)/\sqrt{\Delta}`$ for the squared norm, where $`r_2`$ counts complex pairs. This proves (6).

Split the $n$ digit positions into two sets such that both native fair sums have peak at most $\exp(-S+o(S))$. Such a partition exists by applying the [mask estimate (4)](one-random-set-of-powers-for-all-ideal-quotients.md#the-sharp-density-for-a-typical-mask) to a random half and its complement at the zero ideal. The required determinant error is $o(S)$ by the degree estimates. Use this same partition in each of the $k$ digits. Apply (6) separately to the two native laws of the weighted sums. Each satisfies (4) and (5). Writing $B=S+(k-1)h$, we obtain an upper bound for each total energy of

~~~math
                       \exp(o(n))(1+X^2e^{-B}).
~~~

There are at most $`2|A|^4+1=\exp(o(n))`$ slopes to test, and at most polynomially many times. For example, one can use any fixed $C$ above. Divide each total by $1+X^2e^{-B}$ and sum. Over the $X^{1-o(1)}$ available primes, Markov's inequality retains $X^{1-o(1)}$ at which **each** of the two energies at **each** tested slope and time is at most

~~~math
                  p^{o(1)}(p^{-1}+p e^{-B}).                        \tag{7}
~~~

Indeed one may choose one degree-one prime per rational prime in advance and keep at least half of them. All denominators in the chosen tests are local units by the norm bounds. Taking $`k=\lceil(1+\epsilon)K_z\rceil`$ gives $B=(1+\epsilon+o(1))\lambda$. Since the two parts are independent, Fourier inversion followed by Cauchy–Schwarz bounds the pointwise relative error of their sum by the geometric mean of (7) for the parts. More steps cannot increase the error, since multiplication by $z$ permutes the field and addition averages translates. This proves (2), taking $C>3/\eta$. If desired the same sequence of primes works for every fixed $\eta$ by letting $C$ grow sufficiently slowly. In particular $z=x^n$ concatenates the blocks, so **the original word of consecutive powers** has this pointwise transition at length $(1+o(1))\lambda/s$, by monotonicity between block endpoints.

## The Abelian and Tauberian directions

Let $`d_k=\|\mu_{k,z}-U\|_{\rm TV}`$. It is nonincreasing. Both the Abel average $`(1-r)\sum_{k\ge1}r^{k-1}d_k`$ and the left side of (3) are bounded above by $`1-r^{\lceil(1+\epsilon)K_z\rceil}+o(1)`$ by (2) and convexity. For the lower bound use the set $`Y_{\lfloor(1-\epsilon)K_z\rfloor}(z)`$. The supports are nested because zero is a digit, so this one set captures all earlier mass while its uniform measure tends to zero. This gives $`1-r^{\lfloor(1-\epsilon)K_z\rfloor}-o(1)`$ for both quantities. Since $`K_z\to\infty`$, letting $\epsilon\downarrow0$ gives (3) uniformly, by the boundedness of $v e^{-v/2}$ for $v\ge0$.

The converse needs very little once the early supports are controlled. Suppose for a sequence of these walks we know the first line of (2) at every fixed $\epsilon$, and at $`r=e^{-1/K_z}`$ we have $`(1-r)\sum_{k\ge1} r^{k-1}d_k\le 1-e^{-1}+o(1)`$. Then for each fixed $\epsilon>0$,

~~~math
              d_{\lceil(1+\epsilon)K_z\rceil}\longrightarrow0.
~~~

Indeed the mass of times at most $`(1-\delta)K_z`$ contributes at least $1-e^{-(1-\delta)}-o(1)$ to that average. The subsequent times through $`(1+\epsilon)K_z`$ contribute at least $`(e^{-(1-\delta)}-e^{-(1+\epsilon)}+o(1))d_{\lceil(1+\epsilon)K_z\rceil}`$ by monotonicity. Let $\delta\downarrow0$. This Tauberian step alone gives no pointwise estimate like (7). The distinction between the two averages matters in this inference.

## A finite test by one equality

One can ask for a single failure of the two-digit prediction, with no rate of growth or entropy in the test. At a primitive root $g$ write

~~~math
 B_l=\sum_{i=0}^{l-1}\{0,g^i\},\qquad D_l=B_l-B_l,\qquad
 R_l=D_l^\times/D_l^\times,\qquad D_l^\times=D_l\setminus\{0\}.
~~~

Thus a nonzero $z$ belongs to $`R_l`$ exactly when $(a,b)\mapsto a+zb$ on $`B_l^2`$ is not one-to-one. Fix $w=\lceil\ln\ln n\rceil$ and $m=n-w$.

**Criterion.** Uniform exponential growth at all orders at least the bit length is equivalent to the following statement. There exists a fixed integer $k\ge3$ such that, at arbitrarily large bit lengths $n$, for all but a vanishing fraction of the $n$-bit primes, every primitive root $g$ satisfies at least one of these conditions.

* $`R_n=\mathbb F_p^\times`$.
* There is a $`z\in R_{2n}\setminus R_n`$ such that
  ~~~math
                c_0+c_1 z+\cdots+c_{k-1}z^{k-1}=0,
     \qquad c_i\in D_m,\qquad (c_0,\ldots,c_{k-1})\ne0.               \tag{8}
  ~~~

In the second condition one can even require $`z\in R_{n+1}\setminus R_n`$. Thus one can work with a ratio that first appears on adding the very next position. A nonzero coefficient means a nonzero field value, so an internal equality of binary words does not count.

Indeed if $`R_n`$ is proper then $`gR_n\subset R_{n+1}`$ and $`gR_n\ne R_n`$, since $`R_n`$ contains one and $g$ generates the whole group. Under uniform growth $`\ln|B_m|\ge\ln|B_n|-w\ln2\gg n`$. Choose $k$ large enough to have $`|B_m|^k>p`$. Two different tuples give the same sum for every $z$, proving (8).

### Why a fixed number of digits would suffice

Suppose growth fails and fix $k$. We show more. At a fixed positive fraction of primes of **each** sufficiently large bit length, there is a primitive root with $`R_n`$ proper for which, simultaneously for all $1\le l\le n$,

~~~math
 \boxed{\displaystyle
 \left\{z\in R_{2n}:
   \sum_{i=0}^{k-1} c_i z^i=0
   \text{ for some }0\ne(c_i)\in D_l^k\right\}
                     \ \subseteq\ R_{l+C_k}.}       \tag{9}
~~~

Here $`C_k`$ is a positive integer independent of $n,p,l$ and may depend on the fixed unit chosen in the proof. Thus (8) fails even allowing the larger search range $`R_{2n}\setminus R_n`$. Any integer $w=o(n)$ with $w\to\infty$ works in the criterion.

Use the [fixed-unit primitive root construction](fractional-shifts-of-ordinary-windows-at-one-primitive-root.md#choosing-the-primitive-root). Take the positive log measure $H$ sufficiently small that $H\le1/200$, $`(2k+4)H<\ln2`$ and the native support lower bound there applies. Keeping this choice fixed gives a positive fraction of primes at each sufficiently large $n$, with $g$ reducing one of a finite list of units $\beta$ of log measure $H$. The degrees are bounded by a constant depending on this choice. A native difference at width $v\le 2n$ has absolute norm at most $`(2n)^d e^{vH}<p`$. Thus reduction is injective on binary sums at these widths. Moreover $`\ln |B_v|\ge vH`$ for the widths used below by the [native lower bound](../2026-12-20/primitive-root-readings-from-independent-units.md#exact-binary-partitions-through-width-kn). The box estimate gives $`\ln|B_n|\le nH+O_\beta(\ln n)`$ and hence $`|R_n|\le |B_n|^4<p-1`$.

We use a more precise estimate to make the overhead in (9) constant. Write $`b_0`$ for the number of embeddings at which $`|\sigma\beta|=1`$, and put

~~~math
   F_0(v)=vH+b_0\ln v,\qquad T_\sigma(v)=\sum_{i=0}^{v-1}|\sigma\beta|^i .
~~~

Geometric summation gives $`\sum_\sigma\ln T_\sigma(v)=F_0(v)+O_\beta(1)`$. Also $`\ln|B_v|\ge F_0(v)-O_\beta(1)`$ for $1\le v\le 2n$. For $`b_0=0`$ this follows from the native bound. For $`b_0>0`$ take the [count at the central cardinality](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) for this fixed $\beta$ and use exact reduction. Bounded widths can be absorbed in the constant.

Lift $z$ as $u=a/b$ with $a,b$ native differences of width $2n$ and both nonzero modulo the prime. Lift the $`c_i`$ to native differences $`f_i`$ of width $l$, using zero when $`c_i=0`$. The algebraic integer

~~~math
                    \sum_{i=0}^{k-1} f_i a^i b^{k-1-i}
~~~

vanishes at the reducing prime and has absolute norm at most
$`\exp((l+2n(k-1))H+O_{\beta,k}(\ln n))<p`$ by the embedding bounds. It is therefore zero. Cancel initial zero coefficients so $`f_0\ne0`$. Now the same first-digit argument as for (5) puts $`f_0`$ in $\mathfrak a$ and bounds its embedding moduli by $`kT_\sigma(l)\min(1,|\sigma u|)`$. Thus

~~~math
        1\le\frac{|N_{F/\mathbb Q}(f_0)|}{N\mathfrak a}
               \le\exp(F_0(l)-h+O_{\beta,k}(1)).
~~~

Consequently $`h\le F_0(l)+O_{\beta,k}(1)`$. Take $`v=l+C_k`$. The two-digit box in (4), now using $`T_\sigma(v)`$, has at most $`\exp(F_0(v)+h+O_\beta(1))`$ native values. Since $`F_0(v)-F_0(l)\ge C_k H`$, for sufficiently large fixed $`C_k`$ this is strictly smaller than $`|B_v|^2`$. Two different pairs coincide, and they remain different as pairs modulo the prime. This gives $`z\in R_v`$, proving (9). The constants can be chosen for the entire finite list of units.

For a [test using the full width](one-missing-linear-term-in-the-original-subset-sums.md#the-finite-problem) one may instead omit the linear term and require a nonzero constant. Neither test has been established for any absolute $k$.

## The first equality at an actual minimum

Return to every minimizing pair on the indices of (1). Use $`B_l,D_l,R_l`$ as above with $x$ in place of $g$. Put

~~~math
       w_*=\lceil n s^{1/4}\rceil,\qquad m_*=n-w_* .
~~~

Then $`R_{n+1}\setminus R_n`$ is nonempty. For each $z$ in this difference let $q(z)$ be the least $k$ for which (8) holds at width $`m_*`$ in place of $m$. Equivalently this is the first time two different tuples of **digit values** give the same field element. Uniformly,

~~~math
                   \boxed{\displaystyle q(z)\sim\lambda/S.}         \tag{10}
~~~

In particular the transition is from exact injectivity to a forced collision in a relative window tending to zero. Equality of entropy exponents in (1) alone would allow earlier collisions.

Indeed by [(3) of the degree estimates](products-of-consecutive-binary-sums-up-to-the-prime-size.md#degree-estimates-on-the-original-minimizing-pairs),

~~~math
              d\ln n\ll S s^{1/3}\sqrt{\ln(1/s)}
                     =o(w_*H).
~~~

All native differences through width $n+1$ retain their zero tests modulo the prime. A ratio $u$ from this width has $h\le nH+O(d\ln n)$. The proof of the two-digit upper bound, now keeping the radii at width $n$ explicitly, gives $`\ln|B_n+zB_n|\le nH+h+O(d\ln n)`$. For $z$ outside $`R_n`$ the left side equals $2S\ge2nH$, so $h\ge nH-O(d\ln n)$.

To see nonemptiness, $x^{2n}$ cannot belong to $`R_n`$. Such a representation would lift by the norm bound $`\exp(3nH+O(d\ln n))<p`$ on cross differences. The height of $\beta^{2n}$ is $2nH$ on the log scale, too large for a ratio from width $n$. Since $`1\in R_n`$ and $`xR_n\subset R_{n+1}`$, the first power $x^a$ leaving $`R_n`$ is a valid choice, even when $x$ is not primitive. In fact $n\le a\le n+O(d\ln n/H)$ by the same lifting and height argument for $x^{a-1}$.

Fix $\epsilon>0$. For $k\le(1-\epsilon)\lambda/S$, any proposed (8) lifts exactly. After clearing denominators as in the proof of (9), the log norm of a nonzero result is at most

~~~math
             m_*H+(k-1)nH+O(kd\ln n)
                        \le (1-\epsilon+o(1))\lambda.
~~~

The first nonzero coefficient argument then gives $`h\le m_*H+O(d\ln n)`$, since $\ln k=O(\ln n)$. This contradicts the lower bound above. Conversely $`|B_{m_*}|`$ has log at least $`m_*H=(1-o(1))S`$ by the native lower bound and exact reduction. Thus $k\ge(1+\epsilon)\lambda/S$ forces (8) by counting tuples. This proves (10).

One can use this last experiment itself as a criterion, with $`w_*`$ capped at $\lfloor n/2\rfloor$. At a minimizing pair take the least $q(z)$ on the indicated difference, assigning zero if the difference is empty. Uniform growth is equivalent to boundedness of these numbers on some set of dyadic indices of divergent reciprocal sum, allowing a choice of minimizing pair at each index. In fact under growth $`|B_{m_*}|^2\ge |B_n|`$ by splitting the word, so the numbers are uniformly bounded everywhere. Under failure (10) forces divergence outside a set of finite reciprocal sum. We have not bounded this first equality time by an absolute constant.
