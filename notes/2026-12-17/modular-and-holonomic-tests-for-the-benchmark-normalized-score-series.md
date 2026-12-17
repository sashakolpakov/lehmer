# Modular and holonomic tests for the benchmark-normalized score series

Let $`P_0`$ be the degree-ten Lehmer polynomial, $`\tau_0=M(P_0)`$, and $`G_n=\min_P2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Powering the roots retains multiplicity, and the norm sums the absolute coefficients. Use $`T_n`$ for the same score of $`P_0`$ alone. Consider the rational numbers $`u_n=G_n/T_n`$ and their ordinary generating function

~~~math
 F(Q)=\sum_{n\ge1}u_n Q^n,\qquad
 \delta=\ln\tau_0-\inf_P\ln M(P).
~~~

A first drop means some unit has measure strictly below $`\tau_0`$, or equivalently $`\delta>0`$. Let $`j(Q)=Q^{-1}+744+\cdots`$ be the classical modular invariant. The following conditions are equivalent.

1. There is no first drop.
2. $`F(Q)`$ is a rational function of $`Q`$.
3. $`F(Q)`$ is algebraic over the mixed field $`\mathbb Q(Q,j(Q))`$.
4. $`F(Q)`$ satisfies a nonzero linear differential equation with coefficients in $`\mathbb Q[Q]`$.

The modular condition permits rational dependence on the Fourier variable as well as on the modular invariant. The linear differential condition allows arbitrary finite order. There are also two conclusions about exact coefficient agreement with an independently constructed series.

- For a single rational-coefficient series algebraic over $`\mathbb Q(Q,j(Q))`$, agreement with $`u_n`$ at an **unbounded number of indices per dyadic block** along a sequence of blocks would rule out a drop. The matching indices need not be adjacent or have positive density.
- For a single series satisfying such a linear differential equation over $`\mathbb Q[Q]`$, agreement on a **fixed run of consecutive coefficients** at arbitrarily late starts suffices. The necessary run length depends on the span of the coefficient recurrence and the fixed benchmark. It is independent of the starting index.

Neither type of agreement is established for the unrestricted scores. Exact interpolation with level or differential equation changing from block to block does not supply a single such series.

There is an explicit fixed-level comparison for the parity bits $`a_m=(G_{4096m}/1024)\bmod2`$. If the benchmark is optimal then $`Q^{-30}\prod_{m\ge1}(1-Q^m)^{24a_m}=\Delta(z)/\Delta(31z)`$, with $`Q=e^{2\pi iz}`$. A first drop makes all but finitely many of those bits zero. The present tests retain the entire rational score at each index. [Level-31 product and proof](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## Arithmetic input

Put $`d_n=\mathop{\mathrm{den}}(u_n)`$ in lowest terms. It divides $`T_n`$. The score bounds give $`u_n=\exp(-\delta n+o(n))`$ and $`T_n\le4^{10}\tau_0^n`$. If $`\delta>0`$, positivity of the numerator gives $`d_n\ge1/u_n=\exp(\delta n+o(n))`$. If $`\delta=0`$, then $`G_n=T_n`$ for all $`n\ge4096`$ by the bounded-degree comparison, so $`F(Q)`$ differs from $`Q/(1-Q)`$ by a polynomial. This proves the forward implications. [Score limits](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#uniform-control-beyond-the-matched-coefficients) · [Benchmark equality beyond width 4096](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

We use one property of the fixed benchmark. There is a constant $`C`$ such that for every interval $`I`$ of $`H`$ consecutive positive integers and every integer $`D\ge2`$,

~~~math
 \#\{n\in I:D\mid T_n\}\le C(1+H/\ln D).                         \tag{1}
~~~

The cited proof expresses $`T_n`$ by finitely many exponential sums and applies a local zero bound followed by an integral determinant estimate. The uniformity in the divisor and the location of the interval is essential here. [Divisor bound and proof](common-denominators-of-the-score-ratios-at-a-slow-prime.md#how-often-a-divisor-recurs-in-the-benchmark)

## How many denominator primes a drop would force

For $`\delta>0`$, every sufficiently large block $`X<n\le2X`$ has $`d_n\ge e^{\delta X/2}`$ at every index. If the denominator has primes only in a fixed nonempty set $`S`$, some prime $`\ell\in S`$ has $`\ell^{v_\ell(d_n)}\ge e^{\delta X/(2|S|)}`$. For each such $`\ell`$ take its least power above or equal to this threshold. That power divides $`T_n`$ at the given index. By (1), the number of these indices in the whole block is at most

~~~math
 C |S|(1+2|S|/\delta).                                            \tag{2}
~~~

For empty $`S`$ there are no such indices on sufficiently large blocks.

There is also a bound for prime sets growing with the width. For any prime $`\ell`$, use $`\ln T_n\le C_0 X`$ on the block. Summing (1) at its successive powers gives

~~~math
 \sum_{X\lt n\le2X} v_\ell(T_n)\ln\ell
 \le C\sum_{1\le k\le C_0X/\ln\ell}(\ln\ell+X/k)
 \ll X\ln(2X).
~~~

The constant is independent of $`\ell`$. Summing $`\ln d_n`$ over the block gives at least $`\delta X^2/2`$. Thus the denominators on **each** sufficiently large block have at least $`c_\delta X/\ln X`$ distinct prime divisors. More generally, deleting any $`o(X/\ln X)`$ primes leaves a denominator whose logarithm is at least $`(\delta-o(1))n`$ at all but $`o(X)`$ indices. Indeed the deleted primes have total logarithmic contribution $`o(X^2)`$ over the block and Markov's inequality applies.

## Algebraic dependence on modular Fourier series

Let $`\mathcal U`$ be the union, over finite sets of primes $`S`$, of the Laurent series rings $`\mathbb Z[S^{-1}]((Q))`$. It is a field because the reciprocal of a nonzero series only requires inverting its leading coefficient as well. It is relatively algebraically closed in $`\mathbb Q((Q))`$.

For the last assertion, multiply a rational-coefficient Laurent series $`f`$ by a power of $`Q`$ to start in nonnegative degree. If $`f`$ is algebraic over $`\mathcal U`$, choose a polynomial relation $`A(Q,f)=0`$ separable at $`f`$, with coefficients in $`\mathbb Z[S^{-1}][[Q]]`$ for some finite $`S`$, after shifting powers of $`Q`$. Write $`m`$ for the order of $`A_Y(Q,f)`$ in $`Q`$, and $`b\ne0`$ for its leading coefficient. Enlarge $`S`$ to make $`b`$ a unit and include the denominators of the coefficients of $`f`$ through degree $`m`$. For $`k>m`$, truncate $`f`$ just before degree $`k`$, calling the truncation $`f_{\lt k}`$. Taylor expansion in the second variable gives

~~~math
 0=[Q^{k+m}]A(Q,f_{\lt k})+b[Q^k]f .
~~~

Indeed the derivative at the truncation has the same leading term and the quadratic remainder starts at degree at least $`2k>k+m`$. Induction puts every coefficient of $`f`$ in this single localization. The classical expansion $`j=E_4^3/\Delta`$ is integral Laurent, hence $`\mathbb Q(Q,j(Q))\subset\mathcal U`$. Equation (2) now proves transcendence over that field after a drop and the sparse agreement criterion. The same conclusion holds for any fixed finite collection of rational Fourier series with denominators supported on finitely many primes. [Integral expansions of the Eisenstein series and discriminant](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf)

## A linear differential equation would force polynomial denominators

A D-finite power series over $`\mathbb Q(Q)`$ has a polynomial recurrence for its coefficients. After an index shift and clearing fixed integer denominators this takes the form $`\sum_{i=0}^{s}p_i(n)u_{n+i}=0`$, where $`p_i\in\mathbb Z[n]`$ and $`p_0\ne0`$. A span-zero recurrence is impossible at positive scores for large $`n`$. Consider any span $`s\ge1`$ and a start $`N`$ beyond the integer zeros of $`p_0`$ and the onset of the recurrence. Fix an integer $`J>2C`$ and put $`H=Js+1`$. It suffices that the recurrence hold for $`N\le n\le N+(J-1)s`$. Set

~~~math
 V=\prod_{t=0}^{(J-1)s}|p_0(N+t)|.
~~~

For each $`k=0,\ldots,J-1`$, backward substitution expresses $`Vu_N`$ as an integral linear combination of the $`s`$ entries in the block $`N+ks+1,\ldots,N+(k+1)s`$. Indeed each substitution divides by one leading coefficient, and each path uses only strictly increasing indices with no repetitions. The same $`V`$ clears the denominators for every block. If a prime power $`D`$ divides the reduced denominator of $`Vu_N`$, at least one entry of each block has denominator divisible by $`D`$, by the least common multiple bound for an integer linear combination. These $`J`$ distinct entries all have $`D\mid T_n`$. If $`\ln D\ge H`$, equation (1) gives at most $`2C`$ such entries, a contradiction. Consequently

~~~math
 d_N\mid V\cdot\mathop{\mathrm{lcm}}(1,\ldots,\lceil e^H\rceil).
~~~

The second factor is a constant fixed before $`N`$ varies. The first is polynomially bounded in $`N`$. This contradicts the exponential lower bound for $`d_N`$ after a drop. If coefficients of any fixed D-finite comparison series agree with $`u_n`$ on all $`H`$ consecutive positions starting at $`N`$, its recurrence holds on all the required starts. The same contradiction applies however sparse the qualifying starts are. This proves the last equivalence and the consecutive agreement criterion. [Stanley, Theorem 1.5 on D-finite series and polynomial recurrences](https://math.mit.edu/~rstan/pubs/pubfiles/45.pdf#page=2)

## Analytic approximation with an explicit error tolerance

For fixed integral polynomials $`p_0,\ldots,p_s`$, put $`R_n=\sum_{i=0}^s p_i(n)u_{n+i}`$. Its denominator divides $`\prod_{i=0}^s T_{n+i}`$. The upper bound for each benchmark score therefore gives the unconditional numerical alternative

~~~math
 R_n=0\qquad\text{or}\qquad
 |R_n|\ge 4^{-10(s+1)}\tau_0^{-s(s+1)/2}\tau_0^{-(s+1)n}.
~~~

Suppose $`B(Q)=\sum b_n Q^n`$ satisfies a linear differential equation over $`\mathbb Q[Q]`$, with coefficient recurrence of span $`s\ge1`$. If the difference of germs $`F-B`$ extends holomorphically to a disk centered at zero of radius greater than $`\tau_0^{s+1}`$, then **there is no first drop**. Indeed choose $`\tau_0^{s+1}<r`$ inside the disk. Cauchy's coefficient estimate gives $`u_n-b_n=O(r^{-n})`$. Applying the recurrence for $`b_n`$ gives $`R_n=O(n^k r^{-n})=o(\tau_0^{-(s+1)n})`$ for some fixed $`k`$. The displayed alternative forces $`R_n=0`$ eventually, so the consecutive agreement argument applies directly to the actual coefficients. One can equivalently ask for an exponentially small error only on the fixed-length windows in that argument, with the same strict exponential margin. For span one the disk threshold is $`\tau_0^2`$, about $`1.384`$. This criterion permits finite precision at each index. No comparison series attaining this precision on arbitrarily late windows is known.

For modular Fourier series with bounded denominators there is a separate tolerance. Suppose a fixed positive integer $`A`$ clears every coefficient of $`B`$. Then distinct $`u_n`$ and $`b_n`$ have distance at least $`(A\,4^{10}\tau_0^n)^{-1}`$. An error strictly below that amount at unboundedly many indices already excludes a drop: it gives exact equality there, whereas on a drop $`0<u_n<1/A`$ eventually. In particular a disk of holomorphic continuation of $`F-B`$ of radius greater than $`\tau_0`$ is sufficient in this bounded-denominator setting.
