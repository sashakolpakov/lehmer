# Common denominators of the score ratios at a slow prime

Let $`P_0`$ be the degree-ten Lehmer polynomial, $`h_0=\ln M(P_0)`$, and $`T_r=2^{10}\|P_0^{[r]}\|_1`$. The transform raises all roots to their $`r`$th powers. Let $`G_r`$ be the minimum of the corresponding scores $`2^{\deg P}\|P^{[r]}\|_1`$ over minimal polynomials of nontorsion algebraic units. On the integer block $`X<r\le2X`$ write

~~~math
 v_r=G_r/T_r,\qquad L_X=\mathop{\rm lcm}_{X\lt r\le2X}\mathop{\rm den}(v_r),
~~~

where each denominator is positive and in lowest terms. At level parameter $`N=6X+3`$, let $`C_X`$ be the ratio of the two modular forms on this block at $`z=i`$, and $`f_X`$ its primitive integral minimal polynomial. [Square-torus ratio](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#comparing-the-two-series-at-one-complex-multiplication-point)

**Theorem.** Fix $`\delta>0`$. Whenever $`v_r\le e^{-\delta X}`$ throughout a sufficiently large block, the following bounds hold on that same block.

~~~math
 \#\{v_r:X\lt r\le 2X\}\gg_\delta X,\qquad
 \ln L_X\gg_\delta X\ln X,\qquad
 \deg f_X\gg_\delta\varphi(N),\qquad
 \ln M(f_X)\gg_\delta X\varphi(N).
~~~

The first two bounds also hold when the hypothesis is known on a fixed positive proportion of the block, with constants depending on that proportion.

If any prime $`p`$ and multiplier of order at least $`n=\lceil\log_2p\rceil`$ have at most $`e^{n/55}`$ distinct ordinary subset sums of the first $`n`$ powers, all four estimates hold with absolute constants at every sufficiently large $`X`$ with $`n\le30X`$. A single large block with sufficiently small common denominator or modular degree therefore certifies the strict exponential bound for all those prime inputs.

## How often a divisor recurs in the benchmark

There is a constant $`K`$ depending only on $`P_0`$ such that for every integer $`D\ge2`$ and every interval $`I`$ of $`X`$ consecutive positive integers,

~~~math
 \#\{r\in I:D\mid T_r\}\le K(1+X/\ln D).                       \tag{1}
~~~

Each coefficient of $`P_0^{[r]}`$ is a signed sum of $`r`$th powers of products of the roots of $`P_0`$. Choosing signs for the coefficients makes the score one of finitely many sums $`\sum b_j\lambda_j^r`$ including the factor $`2^{10}`$. Every $`\lambda_j`$ is a unit in the fixed splitting field $`E`$.

Choose a place of $`E`$ above an odd rational prime $`\ell`$. Choose $`m`$ making all $`\lambda_j^m`$ sufficiently close to one there for the local logarithm and exponential to be inverse, using the finiteness of the residue rings. Enlarge $`m`$ to kill all root-of-unity ratios among the $`\lambda_j`$. On a residue class $`r=r_0+mt`$ and for a given choice of signs, collect equal bases and discard zero coefficients. This gives $`T_r=\sum_{j=1}^s c_j u_j^t`$ at the indices using this choice. The $`u_j`$ are distinct units, the $`c_j`$ are nonzero algebraic integers, and there are finitely many such expressions. A zero expression realizes no positive score.

For these fixed bases there is an integer $`J`$ such that every nonzero combination $`\sum_j b_j u_j^t`$ with coefficients in the local field has at most $`J`$ nonnegative integer zeros. Normalize $`\max |b_j|_\ell=1`$. The local power series in $`t`$ has coefficients $`w_k=\sum_j b_j(\log u_j)^k/k!`$. The first $`s`$ coefficients have maximum absolute value bounded below uniformly by invertibility of the scaled Vandermonde matrix on the distinct logarithms. These logarithms are strictly inside the exponential's convergence disk, so $`\max_j |(\log u_j)^k/k!|_\ell\to0`$. Every coefficient beyond a fixed $`J`$ is therefore smaller than that uniform lower bound. Strassmann's theorem gives the asserted zero count. [Strassmann's theorem and its application to exponential sums, Conrad](https://kconrad.math.uconn.edu/blurbs/gradnumthy/strassmannapplication.pdf)

Suppose $`D\mid T_r`$ at more than $`J`$ positions of one type in an interval of diameter $`H`$. Let $`t_*`$ be the least of their parameters. The rows $`(u_j^{t-t_*})_j`$ span $`E^s`$, since a nonzero vector in their nullspace would give more than $`J`$ zeros. Select $`s`$ rows of nonzero determinant $`V`$. Multiplying their equations by the adjugate gives $`D\mid Vc_j u_j^{t_*}`$ in the ring of integers, hence $`D\mid Vc_j`$. At each archimedean embedding every determinant entry has magnitude at most $`\exp(O(H))`$. Taking norms gives $`\ln D\le K_0(1+H)`$ uniformly over the finitely many types. For large $`D`$, each interval of length at most $`(\ln D)/(2K_0)`$ therefore contains a bounded number of hits. Partition $`I`$ into such intervals and enlarge the constant for bounded $`D`$. This proves (1).

## Rational values and prime powers

Whenever $`v_r\le e^{-\delta X}`$ its reduced denominator is at least $`e^{\delta X}`$ and divides $`T_r`$. By (1) each such rational value occurs only $`O_\delta(1)`$ times in the block. This proves the distinct-value estimate on any sublist of the indicated size.

Sum the log denominators over the indicated positive fraction of the block. The sum is $`\gg X^2`$ with $`\delta`$ and the fraction fixed. Expand each logarithm in prime-power layers, giving weight $`\ln\ell`$ for each $`\ell^j`$ dividing the denominator. At each index the layers at most $`\sqrt X`$ have total weight at most $`\sqrt X\ln X=o(X)`$. For each larger layer (1) bounds its multiplicity by $`O(X/\ln X)`$. Their sum is thus at most $`O(X/\ln X)\ln L_X`$, which proves the bound on the common denominator.

## Distinguishing rational scores by modular conjugates

Write $`|a|_N`$ for distance to zero modulo $`N`$ and $`\rho=e^{-2\pi}`$. For each unit $`a`$ modulo $`N`$, scalar complex multiplication gives a conjugate $`C(a)`$ of $`C_X`$. It is a weighted mean of the $`v_r`$, with positive weights $`(T_r/r)B^a_{r,N}(i)`$, where

~~~math
 B^a_{r,N}(i)=\sum_{m\equiv\pm ar,\ k\equiv\pm a\bmod N\atop m,k\ge1}
                        m\rho^{mk}.
~~~

This follows from the action of the scalar matrix on the two residue classes in the Siegel-function expansion. [Scalar action and the two positive residue filters](scalar-conjugates-of-the-score-ratio-on-the-square-torus.md#positive-conjugates)

Use units $`a`$ with $`A=|a|_N\ge N/20`$ and $`r=|a^{-1}|_N`$ in the score block. The proportion satisfying the second condition is $`2X/N+o(1)`$, since inverse permutes the units. The first condition excludes at most $`1/10+o(1)`$. Here inclusion-exclusion gives error $`O(2^{\omega(N)})=o(\varphi(N))`$ in counting reduced residues in an interval with a specified relative length. The last estimate follows from the prime factorization of $`\varphi`$. These choices give $`\gg\varphi(N)`$ distinct $`r`$, allowing for the two signs.

At the selected $`r`$, $`m=1,k=A`$ is allowed. At any other index in the block $`m\ge2`$. The total over those other indices before weighting is at most $`\sum_{m\ge2,k\ge A}m\rho^{mk}=O(\rho^{2A})`$, since the residue pairs are disjoint. The ratio of the largest $`T_j/j`$ in the block to $`T_r/r`$ is $`O(e^{h_0 X})`$ by the elementary score bounds. Since $`0<v_j\le1`$, this gives

~~~math
 |C(a)-v_r|\ll e^{h_0 X}\rho^A .
~~~

Two distinct rational values have separation at least $`4^{-20}e^{-4h_0 X}`$ because their denominators are at most $`4^{10}e^{2h_0 X}`$. As $`2\pi(6/20)>5h_0`$, the modular error is smaller than half that separation at large $`X`$. Distinct sampled values force distinct conjugates. The multiplicity bound (1) leaves $`\gg_\delta\varphi(N)`$ of them. Each is at most $`e^{-\delta X}`$ by positivity. For an integer polynomial with nonzero constant term its log Mahler measure is at least the sum of $`-\ln |z|`$ over roots strictly inside the unit circle. Apply this to $`f_X`$.

## What a single small ordinary support forces

At a prime input with $`Y_n(x)\le e^{n/55}`$, the fixed-width inverse gives a nontorsion unit of degree $`d<n/316`$ and log measure $`H<3/160`$. Consequently

~~~math
 \ln v_r\le 2d\ln2+(H-h_0)r-10\ln2 .
~~~

For $`X<r\le2X`$ and $`n\le30X`$, use $`h_0>0.162`$ to get $`\ln v_r<-X/100`$. The theorem applies with $`\delta=1/100`$. [Degree and measure at that same prime input](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

If a unit beats the benchmark, $`G_r^{1/r}/T_r^{1/r}\to e^{h-h_0}<1`$ for $`h=\inf_P\ln M(P)`$. The theorem then applies on every sufficiently large block with any fixed $`0<\delta<h_0-h`$. If the benchmark is optimal, all $`v_r=1`$ from width 4096 onward, so $`L_X=1`$ there. Hence $`\ln L_X=o(X\ln X)`$ on an unbounded sequence suffices for the sharp benchmark. An upper bound of this strength for the actual denominators remains open.

## A saving of one in the degree at a prime width

At every sufficiently large $`X=(q-1)/2`$ with $`q`$ prime, the explicit implication is


~~~math
 \deg f_X\lt X
 \quad\Longrightarrow\quad Y_n(x)>e^{n/55}
 \quad\text{at every eligible prime input with } n\le30X .
~~~

The prime of the subset-sum problem may differ from $`q`$. Here we use the size of the numerator as well as the denominator to separate two score ratios. First, for the same unit supplied by a slow prime input, put $`t=d/n<1/316`$ and $`s=1/55+10^{-7}`$. We claim


~~~math
                      2H+60(\ln2)t<0.162 .
~~~

The power-row bound at $`u=15`$ gives $`s\ge(1/15-t)a(15H)+3(\ln2)t`$ with $`a(v)=(1-e^{-2v})/2`$. Indeed the row has log measure $`15H`$, per-site log support at least $`a(15H)`$, and the degree contribution is $`d\ln8`$. The bound applies since $`15d<n`$. [Power-row inequality with the same marked unit](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

If the claim failed, $`t\ge t_0=(0.162-2H)/(60\ln2)`$ and $`H\ge z=(0.162-60\ln2/316)/2`$. As $`H<3/160`$, one has $`0<t_0\le1/316`$. Replacing $`t`$ by $`t_0`$ in the lower bound preserves the inequality, because $`3\ln2>a(15H)`$. Its resulting right side increases with $`H`$ on this interval. The derivative is at least $`(1-15/316)e^{-9/16}-1/10>0`$. The minimum is therefore at $`H=z`$, where $`t_0=1/316`$. Using $`0.6931<\ln2<0.69315`$ gives $`z>0.01519`$. The first five Taylor terms of $`e^{0.4557}`$ give $`a(15z)>0.18296`$, so this minimum is greater than $`0.01819>s`$. This proves the claim.

Suppose a sequence of these prime widths has slow inputs with $`n\le30X`$. The preceding divisor argument bounds the index of repeats among our scalar conjugates, since their number is $`\gg\varphi(N)`$, so the stabilizer in $`(\mathbb Z/N\mathbb Z)^\times`$ has bounded order. If the degree is below $`X`$, the stabilizer has more than four elements because $`\varphi(3q)=4X`$. Choose $`u`$ in it whose reduction modulo $`q`$ differs from both signs of one, and pass to a subsequence where its order is a fixed integer $`e`$.

For a uniformly chosen unit $`b`$ modulo $`N=3q`$, the following four coordinates of turns jointly equidistribute on the four-torus along this subsequence.

~~~math
               b/N,\quad ub/N,\quad b^{-1}/N,\quad (ub)^{-1}/N .
~~~

At a fixed nonzero Fourier index the character sum has form $`e_N(Ab+Bb^{-1})`$ averaged over the units, with $`A=v+wu`$ and $`B=v'+w'u^{-1}`$. For each nonzero pair $`(v,w)`$ its coefficient $`v+wu`$ is nonzero modulo $`q`$ eventually. Indeed if both entries are nonzero then infinitely many exceptions imply $`(-v)^e=w^e`$ in the integers, forcing $`v=\pm w`$ and then $`u=\pm1\bmod q`$ on those exceptions. A single nonzero entry is immediate. The same reasoning holds for the pair defining $`B`$. The Chinese remainder theorem separates the average modulo $`3`$ from the one modulo $`q`$. The latter has absolute value at most $`2\sqrt q/(q-1)`$ by Weil's Kloosterman bound when both coefficients survive, and $`1/(q-1)`$ when only one does. The Fourier criterion for equidistribution gives the assertion. [Weil's bound for prime Kloosterman sums, Theorem 1](https://users.renyi.hu/~gharcos/weil.pdf)

Choose a fixed $`\epsilon>0`$ so small that $`(1-2\epsilon)h_0>0.162`$. Equidistribution supplies a unit $`b`$ with $`r=|b|_N`$ between $`X`$ and $`(1+\epsilon)X`$, and $`j=|ub|_N`$ between $`(2-\epsilon)X`$ and $`2X`$, with both inverse distances larger than $`N/20`$. Each of these intervals occupies a limiting interval of positive length after dividing by $`N`$. Since $`u`$ stabilizes the CM value, $`C(b^{-1})=C((ub)^{-1})`$. The rational separation estimate above forces $`v_r=v_j`$. On the other hand the score lower bound $`G_r\ge1`$, the degree-ten trial bounds for $`T_r,T_j`$, and the marked unit at width $`j`$ give

~~~math
 \ln(v_j/v_r)
 \le 2d\ln2+2XH-(j-r)h_0+O(1)
 < [0.162-(1-2\epsilon)h_0]X+O(1).
~~~

This is strictly negative for sufficiently large $`X`$. The contradiction proves the finite implication with the stated exponent. The estimate needed for a global conclusion is an upper bound on the actual degrees at unbounded prime widths.

## Testing one scalar of order four

At primes $`q\equiv1\bmod4`$, choose either square root of $`-1`$ modulo $`q`$ and lift it to $`u\equiv1\bmod3`$ modulo $`N=3q`$. The equality $`C(u)=C(1)`$ alone suffices for the same finite conclusion $`Y_n(x)>e^{n/55}`$ through $`n\le30X`$ for every sufficiently large such $`q`$. Indeed it puts $`u`$ in the stabilizer. Its order is already four and its reduction differs from both signs of one, so the preceding four-coordinate argument applies directly, without a degree hypothesis. At the benchmark both values are one for $`X\ge4096`$.

An approximate version measures the size of a drop. Let $`\mathcal T_X`$ be the units $`b\bmod N`$ for which $`r=|b|_N`$ and $`j=|ub|_N`$ both lie in $`(X,2X]`$, and $`|b^{-1}|_N,|(ub)^{-1}|_N\ge N/20`$. At the split primes above,

~~~math
 \lim_{q\to\infty}
 \frac{1}{X\varphi(N)}\sum_{b\in\mathcal T_X}
 \left|\ln C(b^{-1})-\ln C((ub)^{-1})\right|
        =\frac{3}{100}(h_0-h).
~~~

The limit runs over $`q\equiv1\bmod4`$ and allows either root at each prime. To see this, each rational $`v_r`$ is at least $`4^{-10}e^{-2h_0X}`$. The absolute approximation error at the selected inverse scalars is exponentially smaller, so the logarithmic errors are $`o(1)`$ uniformly. Therefore the summand is $`(h_0-h)|r-j|+o(X)`$ uniformly, by the two score root limits. The same Kloosterman calculation gives joint equidistribution for these fixed-order scalars on every such sequence of primes. The limiting block probabilities for $`r`$ and $`j`$ are each $`1/3`$, and each inverse-distance condition has probability $`9/10`$, independently in the limit. Conditional on the block, $`r/X`$ and $`j/X`$ tend jointly to independent uniform variables on $`[1,2]`$ whose mean absolute difference is $`1/3`$. Multiplying gives $`3/100`$. Rectangle boundaries have measure zero.

Thus an average variation of $`o(X)`$ on this portion of the scalar orbit, along unbounded split primes, excludes a first drop. For a positive uniform Mahler gap it suffices that the normalized left side have a limit inferior strictly below $`3h_0/100`$. Proving either upper estimate for the actual scores remains open.
