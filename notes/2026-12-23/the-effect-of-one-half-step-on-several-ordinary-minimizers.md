# The effect of one half-step on several ordinary minimizers

## A consequence of failure of uniform growth

Suppose the [ordinary binary rates](the-relative-drops-carried-by-two-ordinary-readings.md#counts-in-prime-cycles) $r(n)$ tend to zero. We will obtain arbitrarily many readings at a common prime. The units giving the readings win at **different** lengths. Their steps are chosen so that a single digit alphabet almost fills every marginal. The same digits are used on all sides.

For $`N_j=2^{j^2}`$ call $j$ selected if

~~~math
              r(N_{j+1})\le(1-j^{-2})r(N_j).
~~~

There are infinitely many such $j$ because the rates decrease on powers of two and $`\sum j^{-2}<\infty`$. Take **any** finite list of selected indices $`j_1,\ldots,j_b`$ with $b\ge2$, $`j_{i+1}\ge3j_i`$ and $`j_1`$ sufficiently large. All errors below are uniform as $`j_1\to\infty`$, including in the list size.

At each index there is a dyadic $`n_i\in[N_{j_i-1},N_{j_i}]`$ with a minimizing nontorsion algebraic unit $`\alpha_i`$ of log Mahler measure $`H_i\sim r(n_i)`$. The units are on different lines, meaning that no nonzero powers of conjugates of two different units agree up to a root of unity. At a common $`n_b^3`$-bit prime $p$, take reductions $`x_i`$ of order at least $`n_b^3`$ as below. Write

~~~math
 T=r(n_1)^{-\tau},\qquad q_i\sim T/H_i\ \text{prime},\qquad
 L=\left\lceil n_b/(2\min_i q_i)\right\rceil,\qquad
 K=\left\lfloor\exp(2T-\sqrt T)\right\rfloor .
~~~

Here $\tau>0$ is an absolute constant and $`q_i H_i\ge T`$. In particular $T\to\infty$. Each $`q_i`$ admits at least two choices, and the results hold simultaneously for all independent choices in the prescribed intervals.

For coefficient words $F$ in $L$ positions with digits from zero through $K$, put

~~~math
       z_i=x_i^{q_i},\qquad A_i=\{F(z_i^2)\},\qquad
       \Gamma=\{(F(z_i^2),F(z_j^2))\}\quad(i\ne j),
       \qquad W=L\ln(K+1).
~~~

Use the same $F$ in both coordinates of $\Gamma$. The operations on pairs are componentwise in $`\mathbb F_p^2`$, and $`M=(z_i,z_j)`$. For a finite set $C$ of pairs let $`\pi_\lambda C`$ be its image by $(u,v)\mapsto u+\lambda v$ for $\lambda\ne0$.

**Theorem.** For every pair, and for $C=\Gamma$ or $`C=\pi_\lambda\Gamma`$ at any nonzero slope,

~~~math
 \begin{aligned}
        \ln |C|&=W+O(L e^{-T}),
        \\ \ln |C+C|-\ln |C|&=L\ln2+O(L e^{-T}).
 \end{aligned}                                                       \tag{1}
~~~

The marginal $`\ln|A_i|`$ is $W+O(L e^{-\sqrt T})$. Every fiber of the map from words to that marginal has log size $O(L e^{-\sqrt T})$. There is therefore a single subset of words of log size at least $W-O(L e^{-\sqrt T})$ on which **all** the readings are injective simultaneously. Choose a word greedily and discard all words agreeing with it at any coordinate before the next choice. This removes at most $b$ times the maximum fiber size of words at each step and $\ln b=o(L e^{-T})$ since $`b\le j_b`$ and the bounds on $L,T$ below hold.

For $`|r|\le2L`$ write $`C_r=\Gamma+M^r\Gamma`$. The following estimate applies to $`C_r`$ and every $`\pi_\lambda C_r`$. Writing $`Z_r`$ for either cardinality,

~~~math
 \boxed{\displaystyle
 \ln Z_r=
 \begin{cases}
    2W+O(L e^{-\sqrt T}),&r\text{ odd},
    \\ 2a\ln(K+1)+(L-a)\ln(2K+1)+O(L e^{-T}),
                      &r=2k,\quad a=|k|.
 \end{cases}}                                                        \tag{2}
~~~

Thus one half of the step in the word gives almost the largest possible sumset. Taking the full step returns to roughly the cost of doubling. For odd $r$ the log bound $O(L e^{-\sqrt T})$ holds for the **maximum number of input word pairs giving any one output**, even after projection. In particular for any input law on word pairs, the conditional entropy given the projected sum is at most this error. Even when arbitrary subfamilies replace the two copies of $\Gamma$, the same worst fiber bound applies.

There is also a restriction on shifting the two coordinates differently. For $`|a|,|c|\le 2L`$ let $`D=(z_i^a,z_j^c)`$. If $a\ne c$ and at least one exponent is even, then

~~~math
       \boxed{\displaystyle
       \ln|\Gamma+D\Gamma|=2W+O(L e^{-\sqrt T}).}                    \tag{3}
~~~

This holds with the same projection and worst fiber assertions. If the exponents are odd and unequal, the lower bound is at least $3W/2-O(L e^{-\sqrt T})$, also after any nonzero slope projection.

## The flat intervals and the common prime

Use the [flat interval argument (5)–(6)](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease) at each $`j_i`$. With $`s_i=r(n_i)`$, $`\epsilon_i=(\ln j_i)^2/j_i`$, it gives

~~~math
      (1-O(\epsilon_i))s_i\le H_i\le s_i,\qquad
      H_i\ge r(N_{j_i})-O(j_i^{-22}),\qquad
                        s_i\gg j_i^{-6}.                              \tag{4}
~~~

Indeed the lower bounds on $`H_i`$ hold for any nontorsion unit of degree at most $`n_i j_i^{24}`$. Write $`P_i`$ for the minimal polynomial and $`d_i`$ for its degree. The [primitive class product argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line) shows that any other member of its line has log measure an integer multiple of $`H_i`$. This uses $`d_i<n_i`$ by a binary collision. The measure at every later index in our list is at most $`r(N_{j_i+1})<H_i`$, by the selected drop and (4). This proves the line assertion.

Let $`G_i`$ be the fitted gcd at width $`n_i`$ in the [stride injectivity theorem](injectivity-at-strides-longer-than-the-inverse-rate.md#a-range-determined-by-the-fitted-degree). It contains $`P_i`$ and its log measure is at most $`s_i`$. Thus its additional factors are cyclotomic by (4). Put $`X_i=n_i(s_i-H_i)\ll\epsilon_i n_i s_i`$. With $\rho$ as in (1) of that theorem,

~~~math
        d_i\ln(1/s_i)\ll s_i^\rho X_i,\qquad E_{P_i}(n_i)\ll X_i.     \tag{5}
~~~

Here $`E_P(v)`$ is the log covolume of the first $v$ shifts minus $`vH_P`$. The second bound follows from $`E_{G_i}(n_i)\ll X_i`$ and [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison).

Fix $`0<\tau<\min(1/100,\rho/3)`$. By the prime number theorem, the first three primes at or above $`T/H_i`$ all equal $`(1+o(1))T/H_i`$ uniformly in the list, since the smallest endpoint tends to infinity. We can use at least two of them with

~~~math
      [\mathbb Q(\alpha_i):\mathbb Q(\alpha_i^{2q_i})]=1 .            \tag{6}
~~~

Indeed the [strict comparison at a full fiber](extra-factors-in-the-binary-partition.md#properties-of-each-factor) excludes any expression $`P_i(X)=R(X^a)`$ with $a>1$. The [cyclic group argument (6)](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#a-cyclic-group-and-the-orders-of-the-conjugate-ratios) applies to $`\alpha_i`$. It needs just that substitution exclusion and the absence of a nontorsion unit of degree at most $`d_i`$ and log measure at most $`H_i/2`$, which follows from the degree version of (4). It says that $`e_m=[\mathbb Q(\alpha_i):\mathbb Q(\alpha_i^m)]`$ divides $m$ and is at most $\sqrt m$. Also if $`e_m`$ is ever even, there is one fixed multiple $`w_2`$ of two, at least four, dividing **every** such $m$. For $m=2q$ with $q$ an odd prime, the only possible loss is $`e_m=2`$, which requires $`w_2=2q`$. Thus at most one prime is excluded. This checks the doubled step, where preserving degree at the two separate factors of the exponent alone would not suffice.

Put $`N=n_b`$. The spacing gives $`\prod_i d_i\le N^2`$ eventually, since $`\sum j_i^2\le(9/8)j_b^2`$ and $`N\ge2^{(j_b-1)^2}`$. The compositum $E$ of the chosen fields has degree $`D_*\le N^2`$. Its discriminant satisfies

~~~math
       \ln|\Delta_E|\le D_*\ln D_*+2D_*\sum_i H_i.
~~~

Choose a rational basis among the integral monomials with exponents below the individual degrees. In each embedding bound every entry of the basis row by $`\prod_i\max(1,|\sigma\alpha_i|)^{d_i}`$. Hadamard gives the displayed estimate. Since $`b\le j_b`$, the [degree-one prime argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings) applies with $N^3$ bits. As there, discard primes dividing any norm of $`\alpha_i^a-1`$ for $1\le a\le N^3$, a polynomial number since the log absolute norms are at most $`D_*(\ln2+N^3)`$. This leaves at least $2^{N^3-O(N^2\ln N)}$ primes and yields the claimed reductions.

## A bound on every fiber of a digit box

Here is a uniform estimate used below. Suppose $R$ is monic integral with unit constant coefficient and log measure $h$. Take $m$ distinct integer exponents, with the digit at each exponent restricted to an interval of integers of diameter at most $e^{h-u}$, $u\ge1$. Modulo $R$ every fiber of the reading has log size

~~~math
                                O(m e^{-u}).                          \tag{7}
~~~

Remove a common shift. In the lattice of words in these $m$ positions vanishing modulo $R$, every rank-$`a`$ sublattice has covolume at least $e^{ah}$. Indeed take an integral basis of increasing leading degrees. The successive orthogonal residuals are real multiples of $R$ with nonzero integral leading coefficient. Jensen and Parseval give length at least $e^h$. Thus the lattice scaled by $e^{-h}$ is weakly stable. Subtract a representative of one fiber. Its scaled differences have squared norms at most $me^{-2u}$. The [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at width $e^{-u/2}$ gives

~~~math
       \ln\#\text{fiber}\le \tfrac12 m e^{-u}
                           - m\ln(1-e^{-c e^u})\ll m e^{-u}.
~~~

In all applications the exponents at the original units have magnitude $`O(Lq_i)`$ and the sum of absolute coefficients is $O(LK)$, with absolute constants. In fact $`q_i\ll j_b^7`$ by (4), $L\le N$ and $`T\ll j_b^{6\tau}`$. After removing a common shift any nonzero polynomial value of a word difference at $`\alpha_i`$ has log absolute norm at most

~~~math
          O(d_i\ln(2LK)+L q_i H_i)=o(N^3).
~~~

This makes equality at $`x_i`$ equivalent to equality at $`\alpha_i`$. For common coefficient words read at two powered units, the corresponding minimal polynomials are coprime by the different lines. Their product gives the relation polynomial, and its log measure is the sum of the individual ones. By (6) each $`q_i`$th power has log measure $`q_i H_i\ge T`$ and each $`2q_i`$th power has log measure $`2q_i H_i\ge2T`$.

### Projecting to one scalar

Every set of pairs in (1)–(3) is supported in the product of two individual sets of Laurent polynomial values with the preceding bounds. We show that any $`\pi_\lambda`$ on such a product has maximum fiber of log size $O(L e^{-T})$.

Use the [projective overlap bound (3)–(4)](all-slope-fibers-at-a-change-of-ordinary-minimizer.md#a-bound-in-terms-of-the-two-fields) for $`D=\max(d_i,d_j)`$ and $`f=[\mathbb Q(\alpha_i)\cap\mathbb Q(\alpha_j):\mathbb Q]`$. Its proof only requires multiplicative independence of the units, simultaneous reductions, and a strict upper bound by $\ln p$ for the log absolute norm of the cross-ratio determinant. The first requirement holds because the lines differ. For the last one, taking degree bound $`O(L\max(q_i,q_j))`$ after removing common powers in projective coordinates and coefficient sum bound $O(LK)$ gives

~~~math
 O\big(d_i d_j\ln(2LK)+L\max(q_i,q_j)(d_j H_i+d_i H_j)\big)
                \ll N^2(\ln N)^5=o(N^3).
~~~

Thus the argument applies. With $f\ll(\ln(3D))^{36}$ the log fiber size is

~~~math
 \ll (\ln(3D))^{36}
    \left(\ln(2LK)+L\max(q_i,q_j)\min(H_i/d_i,H_j/d_j)\right).
~~~

To bound the second term one can use the separate degree bounds $`O(L q_i)`$ and $`O(L q_j)`$ in the two charts of that proof. Indeed each bound on the chordal distance uses only the coordinates of one side. This replaces the product of the maximum and minimum by $`\min(q_iH_i/d_i,q_jH_j/d_j)\ll T/D`$. The log fiber size is therefore

~~~math
          O\left((\ln N)^{37}+LT\,\frac{(\ln(3D))^{36}}{D}\right)
                       \ll L e^{-T}.                                  \tag{8}
~~~

Here $`L\gg N/j_b^7`$ and $`T\ll j_b^{6\tau}`$. Also $`\ln D\gg r(n_1)^{-1/3}\gg T^2`$ by the [degree lower bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) and $`H_i,H_j\le r(n_1)`$. A scalar fiber is an affine match with nonzero slope, which is one of the projective matches covered in this calculation.

## Sums at all the aligned and misaligned shifts

Apply (7) to each marginal with $u=\sqrt T$ and to the pair with $u=T$. Indeed the pair using $`2q_i,2q_j`$ has log measure at least $4T$, so even the doubled digits through $2K$ are admissible at $u=T$. There are $(K+1)^L$ words and $(2K+1)^L$ possible coefficient sums of two words. This proves the marginal assertions and (1) using (8), since

~~~math
            \ln(2K+1)-\ln(K+1)=\ln2+O(e^{-T}).
~~~

At an even shift $r=2k$, the coefficient sums are the words $F(X)+X^k G(X)$ for two input words $F,G$. There are $`2|k|`$ single positions and $`L-|k|`$ overlaps, whose digits range independently from zero through $2K$. The same bounds prove the even line in (2). At an odd shift the coefficient positions in

~~~math
                           F(X^2)+X^r G(X^2)
~~~

are disjoint. This time the pair uses the $`q_i`$th and $`q_j`$th powers. Its log measure is at least $2T$, so (7) with $u=\sqrt T$ bounds every input fiber. This proves the odd line and its worst fiber assertion, including after projection by (8).

For (3) suppose $a=2k$. The first component of the output determines

~~~math
                        R(X)=F(X)+X^kG(X)
~~~

up to $\exp(O(L e^{-\sqrt T}))$ possibilities. To see this even for digits through $2K$ use (7) in the first marginal with $u=\sqrt T-\ln 2$. For each possible $R$, subtract $`R(z_j^2)`$ from the second component. The result is $`(z_j^c-z_j^{2k})G(z_j^2)`$. Its scalar factor is nonzero by the order condition and $`q_j |c-2k|<N^3`$. Now the second marginal bounds the number of possible $G$, after which $R$ determines $F$. This proves (3), including its worst fiber version. Interchange the coordinates when $c$ is even. The same proof works with **any** second multiplier different from $`z_j^{2k}`$ on the unprojected pair. For (8) the multiplier must also obey the stated polynomial bounds.

If $a,c$ are odd and unequal, use (3) for $D^2$. When one of the doubled exponents exceeds $2L$ in magnitude, the same proof still works. There are at most $2L$ coefficient positions and all degree bounds have absolute implied constants. As $\Gamma$ is centrally symmetric up to translation, the Ruzsa triangle inequality gives

~~~math
           |\Gamma+D^2\Gamma|\,|\Gamma|
                               \le |\Gamma+D\Gamma|^2 .
~~~

Indeed apply the difference inequality with middle set $D\Gamma$, then use invariance under the invertible map $D$. This proves the stated bound with exponent $3/2$. Use (8) throughout for scalar images.

## Why the correspondence cannot respect the half-step

The conditional ambiguity of the correspondence is small even for addition. For a given sum of two first coordinates, at most $\exp(O(L e^{-\sqrt T}))$ second-coordinate sums occur, by applying (7) to the first reading of the doubled digit box. The reverse assertion holds too. A full step $M^2$ acts by multiplying the digit polynomial by $X$, whenever the last digit is zero. Thus at least $\exp(W-\ln(K+1)-O(L e^{-T}))$ distinct points of $\Gamma$ stay in $\Gamma$ under this map. In contrast, uniformly in every translation $v$,

~~~math
    \boxed{\displaystyle
      \ln\max_v|\Gamma\cap(v+M^r\Gamma)|
                  \le O(L e^{-\sqrt T})\qquad(r\text{ odd},\ |r|\le2L).} \tag{9}
~~~

Indeed each intersection point determines a pair of points with the given difference. Negating the second word is equivalent to complementing all digits and translating. Now apply the odd case of (2) with its fiber assertion. The same conclusion holds after any scalar projection, in the form

~~~math
       \ln\max_t|\pi_\lambda\Gamma\cap(t+\pi_\lambda(M^r\Gamma))|
                                 \ll L e^{-\sqrt T}.
~~~

This bounds actual agreement of functions. For any partial function $f$ whose graph lies in $\Gamma$, and any fixed constants $a,b$ in the prime field, there are at most $\exp(O(L e^{-\sqrt T}))$ inputs in its domain for which the shifted input is also in the domain and

~~~math
                       f(a+z_i u)=b+z_j f(u).
~~~

The obstruction persists if the two sides of this equality may differ by an element of a prescribed set of size $\exp(o(W))$. Sum the bound over all allowed differences. At most $\exp(o(W))$ inputs then qualify.

### Nearby prime steps

There is a restriction even for steps outside the aligned row. Choose the other available primes $`q'_i,q'_j`$ and put

~~~math
            D'=(x_i^{q'_i},x_j^{q'_j}),\qquad E'=M(D')^{-1}.
~~~

The two shifts correspond to the alternative primes and the differences of the prime exponents. In each coordinate the new prime is coprime to the original prime and the difference is $`o(q_i)`$ or $`o(q_j)`$ respectively. For at least one $`R\in\{D',E'\}`$ we have, for **all** nonzero slopes,

~~~math
  \begin{aligned}
       \ln|\pi_\lambda(\Gamma+R\Gamma)|
                   &\ge \tfrac32 W-O(L e^{-\sqrt T}),
       \\ \ln\max_v|\Gamma\cap(v+R\Gamma)|
                   &\le \tfrac12 W+2L\ln 2+O(L e^{-\sqrt T}).
  \end{aligned}                                                      \tag{10}
~~~

The first assertion follows by choosing the larger unprojected sum in

~~~math
           |\Gamma+M\Gamma|\,|\Gamma|
                          \le |\Gamma+D'\Gamma|\,|\Gamma+E'\Gamma|
~~~

and using (2) and (8). For the second use the difference inequality with middle set $I=\Gamma\cap(v+R\Gamma)$. It gives $`|\Gamma-R\Gamma|\,|I|\le|\Gamma-\Gamma|^2`$ since $R$ is invertible. Apply (1) and central symmetry. Thus near equivariance for a different prime and for the short correction to it cannot hold together on subsets of size $\exp((1-o(1))W)$, even if the two subsets are chosen separately.

## The two thresholds in the digit count

To locate the two saturation levels, replace $K$ throughout the word definition by $K(t)=\lfloor e^{2tT}\rfloor$ for $0\le t\le3$. Write $`A_i(t),\Gamma(t)`$ for the resulting sets. Uniformly in this interval, the pair, and the nonzero slope,

~~~math
 \boxed{\begin{aligned}
           \ln|A_i(t)|&=2LT\big(\min(t,1)+o(1)\big),
           \\ \ln|\Gamma(t)|,\ \ln|\pi_\lambda\Gamma(t)|
                      &=2LT\big(\min(t,2)+o(1)\big).
 \end{aligned}}                                                      \tag{11}
~~~

For the first lower bound truncate the digits at the smaller of $K(t)$ and $K$ and use (7). For the second truncate at $\min(K(t),\lfloor e^{4T-\sqrt T}\rfloor)$, use (7) on the product and then (8), whose proof permits $\ln(2LK(t))=O(\ln N)$.

For the upper bounds there are at most $(K(t)+1)^L$ words. Each marginal is also contained in an ordinary reading with digits through $K(t)$ and length $`v_i=2Lq_i\ge n_i`$. Its log count by the [recurrence zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) is at most

~~~math
                v_i H_i+O(E_{P_i}(v_i)+d_i T)
                          =(1+o(1))\,2LT .
~~~

Indeed $`E_{P_i}(v_i)/v_i\le E_{P_i}(n_i)/n_i`$ by concavity from zero. Apply (5) and $`T\le s_i^{-\tau}`$ for the degree term. The pair count is at most the product of the two marginal counts. This proves (11).

The list of units comes from arbitrarily many intervals of decrease, with independent choices of prime steps and a common prime for the readings. These conclusions give necessary properties of such a family under failure. They do not rule out the family or show summability of the decreases.
