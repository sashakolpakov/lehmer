# How much one dilation must shorten the diameter of a prime cycle

Let $`D_j(y)`$ be the diameter of the undirected additive Cayley graph of $`\mathbb F_p`$ with generators $`\pm1,\pm y,\ldots,\pm y^{j-1}`$. Set $`n=\lfloor\log_2p\rfloor`$, $`m=\lfloor n/2\rfloor`$, and consider multipliers of order greater than $`p^{1/3}`$. At width $`2m`$ the generators are the union of the first $`m`$ generators with their dilate by $`y^m`$, including both signs. When $`n`$ is odd there is one additional pair.

Let $`H_*`$ be the infimum of $`\ln M(\alpha)`$ over nontorsion algebraic units. Lehmer's conjecture is equivalent to the existence of $`A>0`$ and $`0<\eta<1`$ such that at **every sufficiently large prime and every eligible multiplier**
```math
                  D_n(y)\le\max\{n^A,D_m(y)^{1-\eta}\}.                 \tag{1}
```
In fact, the supremum of such $`\eta`$, with zero included in the supremum, equals
```math
                           \eta_* = \frac{H_*}{2\ln 2-H_*}.              \tag{2}
```
The same supremum is obtained if one may discard a set of primes of density zero. Here $`0\le H_*<\ln2`$, as witnessed on the upper side by the golden ratio. The diameter estimate in (1) asks for a fractional decrease once the longer list still has diameter above a fixed power of the width.

## A finite inequality at every large-diameter multiplier

Put $`Q=\ln p`$. In fact the following endpoint estimate, up to a linear factor in the width, holds at every sufficiently large eligible prime:
```math
          D_n\le 64n\,(3D_m)^{(Q-nH_*)/(Q-mH_*)}.                       \tag{3}
```
For the proof it suffices to consider $`D_n>64n`$. Write $`a=2\sqrt{e}/\pi`$ and take $`w=\ln(D_n/(2an))`$. The coefficient-lattice inverse for the ordinary word metric applies whenever $`2Q/n<w`$ and $`ae^w n<D_n`$. Both inequalities hold here. Its proof supplies a marked irreducible polynomial $`P`$ of degree $`d`$ and an integer $`s`$ with
```math
      1\le d\le s\le Q/w,\qquad
                   (n-2s)H(P)+ws\lt Q .
```
Indeed the proof at level $`w`$ gives the displayed inequality for a marked multiple, and Mahler measure is multiplicative. The order hypothesis ensures the required totient lower bound and excludes cyclotomic factors. Since $`w>3\ln2`$ and $`Q<(n+1)\ln2`$, the inequality forces $`H(P)<\ln2`$. The nonzero extreme coefficients consequently have absolute value one, and a root $`\alpha`$ is a nontorsion unit. Write $`H=H(P)`$. Since $`w-2H>0`$ the inequality yields
```math
                  d\ln(D_n/(64n))\le d(w-2H)\lt Q-nH .                   \tag{4}
```
[Diameter inverse, proof of equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)

For any width $`j`$ a path of length at most $`D_j`$ gives integer coefficients of total absolute value at most $`D_j`$. At each embedding, divide its native word value by $`\max(1,|\sigma\alpha|)^{j-1}`$. Distinct native values in these coordinates are separated in the maximum modulus norm by at least $`e^{-(j-1)H/d}`$ since their original difference has nonzero integral norm. Packing balls of half this radius gives $`p\le(1+2D_j e^{(j-1)H/d})^d`$. In particular
```math
                        d\ln(3D_j)\ge Q-jH .
```
With $`r'=\ln(D_n/(64n))/\ln(3D_m)`$, division in (4) gives the finite certificate
```math
          r'\le\frac{Q-nH}{Q-mH},\qquad
          H\le\frac{Q(1-r')}{n-mr'} .                                 \tag{5}
```
The first fraction decreases with $`H`$ and $`H\ge H_*`$, proving (3). For the raw ratio $`r=\ln D_n/\ln D_m`$, (5) also gives $`H\le Q(1-r)/(n-mr)+O(\ln(2n)/\ln D_n)`$ because $`m/n\le1/2`$.

## An unconditional diameter decrease

Define $`v(t)=(\ln\ln(e^e+t)/\ln(e^e+t))^3`$ and put $`T=\ln D_n`$. For sufficiently large primes the finite argument proves, with absolute constants,
```math
    1-\frac{\ln D_n}{\ln D_m}
          \ge c_1 v(n/T)-C_1\frac{\ln n}{T}
                        \qquad(D_n>n^{A_0}).                          \tag{8}
```
In fact the effective Dobrowolski bound for the marked unit gives $`H\gg v(d)\gg v(n/T)`$ by the degree bound preceding (4), with bounded degrees covered by finiteness. Apply (5) and $`n-rm\ge n/2`$. In particular, if $`T\ge C_2(\ln n)^4/(\ln\ln n)^3`$, then
```math
                   D_n\le D_m^{1-c_2 v(n/T)}.
```
To absorb the error use $`v(n/T)\gg (\ln\ln n/\ln n)^3`$ and choose $`C_2`$ sufficiently large. For every fixed $`\delta>0`$, the exponent decrease is bounded below by a positive constant depending only on $`\delta`$ whenever $`D_n\ge p^\delta`$. The remaining range in (1) allows $`\ln D_n/\ln p`$ to tend to zero. [Voutier's effective height bound](https://arxiv.org/abs/1211.3110)

The normalized ratio in (5) gives a positive, degree-dependent contraction even at the linear threshold. For $`D_n>64n`$, one has $`1-r'\ge c\,v(Q/w)`$ since $`1-(Q-nH)/(Q-mH)=(n-m)H/(Q-mH)`$ and $`d\le Q/w`$. The prefactor $`64n`$ is retained in this version.

## The optimal contraction exponent

For any $`\eta<\eta_*`$ with $`\eta>0`$, the number $`(\ln2)\eta/(1-(1-\eta)/2)`$ is strictly below $`H_*`$. Choose $`A`$ so large that the absolute error in the raw-ratio bound following (5) for $`D_n>n^A`$ is smaller than this strict margin, with room for $`Q/n\to\ln2`$ and $`m/n\to1/2`$. Then $`r>1-\eta`$ would contradict (5). This proves (1).

Conversely take a fixed nontorsion unit $`\alpha`$ with $`0<H<\ln2`$. For its reductions at all sufficiently large root primes, at widths $`j=m,n`$ one has
```math
                      d\ln D_j = Q-jH+O_\alpha(\ln(2n)).              \tag{6}
```
For the lower bound use the packing bound at width $`j`$. For the upper bound let $`R_j`$ be the smallest integer digit height for full coverage at width $`j`$. Any word with digits of height $`R_j`$ costs at most $`jR_j`$ steps. The fixed-unit covering theorem gives $`R_j\ll_\alpha 1+(p/(e^{jH}j^u))^{1/d}`$, where $`u`$ is the number of unit-circle conjugates counting embeddings. The exponential term dominates at both widths because $`H<\ln2`$. Passing to $`D_j`$ costs at most $`\ln j`$ in the logarithm. [Fixed-unit covering estimate](../../solved-conjectures/research/lehmer-mahler-measure/digit-height-for-covering-geometric-powers-and-their-local-quotients.md#lattice-covering-for-all-finite-ideals)

The primes splitting completely in the normal closure form a positive-density set. In each dyadic interval $`X\le p<2X`$ discard prime divisors of the product of the nonzero norms of $`\alpha^i-1`$ for $`i\le(2X)^{1/3}`$. Its log is $`O_\alpha(X^{2/3})`$, so the excluded primes have relative density zero. Every remaining reduction has order greater than $`p^{1/3}`$. Equation (6) gives $`D_n>n^A`$ eventually for any fixed $`A`$, and
```math
           r\longrightarrow \frac{\ln2-H}{\ln2-H/2}.
```
For any $`\eta>\eta_*`$ choose $`H`$ sufficiently close to $`H_*`$ that this limit is greater than $`1-\eta`$. Equation (1) fails on those primes. This proves (2), including the case $`H_*=0`$. [Split primes and the order sieve](https://arxiv.org/pdf/1810.13363#page=4)

For a numerical upper bound, Lehmer's degree-ten unit $`\lambda`$ gives $`\eta_*\le0.132651963`$. Its polynomial is $`X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$. Substituting $`z=X+X^{-1}`$ and dividing by $`X^5`$ gives $`z^5+z^4-5z^3-5z^2+4z+3`$. A Sturm count places four roots in $`(-2,2)`$ and the fifth in $`(2,3)`$, so the only outer root of the degree-ten polynomial is $`\lambda`$. Isolating it in $`(1.17628081825,1.17628081827)`$ and substituting in (2) gives the bound. Thus every larger proposed universal contraction gain has explicit counterexamples on a positive-density set of primes.

## The same optimal exponent for the first Laplacian eigenvalue

Use the lazy walk which stays put with probability one half and otherwise chooses uniformly from the $`2j`$ signed steps, counted with their multiplicities. Its smallest nonzero Laplacian eigenvalue is the explicit finite-field minimum
```math
       \lambda_j(y)=\min_{a\in\mathbb F_p^\times}\frac1j
                      \sum_{i=0}^{j-1}\sin^2(\pi a y^i/p).
```
The value of each summand is independent of the integer representative. There is an absolute constant $`c>0`$ such that at every sufficiently large eligible prime,
```math
                  \lambda_n(y)\ge c\,n^{-5}\lambda_m(y)^{1-\eta_*}.     \tag{9}
```
Moreover $`\eta_*`$ is exactly the largest $`\eta\in[0,1)`$ for which a bound of this form with **any fixed polynomial prefactor** $`c n^{-A}`$ holds. This characterizes Lehmer by a gain between two explicit Fourier minima. At an even width, if $`E_m(a)`$ denotes the displayed average before minimizing, the full energy is exactly $`(E_m(a)+E_m(ay^m))/2`$.

For completeness, the diameter comparison needed here is
```math
           \frac{c}{jD_j^2}\le\lambda_j\le C\frac{(\ln p)^2}{D_j^2}.
```
For the first inequality, at a minimizing nonzero frequency all generator phases have distance at most $`\sqrt{j\lambda_j}/2`$ from the nearest integer, by $`|\sin(\pi t)|\ge2\|t\|_{\mathbb R/\mathbb Z}`$. Some residue has phase distance at least $`1/3`$ and is reachable in $`D_j`$ steps. For the other bound let $`P_j`$ be the lazy transition matrix. Its eigenvalues outside the constant space lie in $`[0,1-\lambda_j]`$. For $`0<\lambda_j<1`$, the degree-$`k`$ Chebyshev polynomial
```math
      \frac{T_k(2t/(1-\lambda_j)-1)}{T_k(2/(1-\lambda_j)-1)}
```
takes value one at $`t=1`$ and has absolute value at most $`2e^{-2k\sqrt{\lambda_j}}`$ on the other eigenvalues. This follows from $`\mathop{\mathrm{arcosh}}((1+x)/(1-x))=2\mathop{\mathrm{arctanh}}\sqrt x`$. Take $`k=\lceil\ln(4p)/(2\sqrt{\lambda_j})\rceil`$. The operator-norm difference from the uniform matrix is strictly smaller than $`1/p`$, so every entry of the polynomial in $`P_j`$ is positive. An entry at graph distance greater than $`k`$ would be zero, giving $`D_j\le k`$. The case $`\lambda_j=1`$ gives a complete graph directly. [Chung, Faber and Manteuffel, spectral diameter bounds](https://doi.org/10.1137/S0895480191217776)

Let $`\beta=(Q-nH_*)/(Q-mH_*)`$. By (3) the two diameter comparisons give $`\lambda_n\gg n^{-3}(\lambda_m/(C Q^2))^\beta\gg n^{-5}\lambda_m^\beta`$. The difference between $`\beta`$ and $`1-\eta_*`$ is $`O(1/n)`$ uniformly since $`H_*\le\ln((1+\sqrt5)/2)`$. Also $`|\ln\lambda_m|=O(\ln p)`$ by the lower diameter comparison and $`D_m\le p`$. This proves (9). On the positive-density split primes for every fixed unit in (6), the comparison gives $`\ln(1/\lambda_j)=2(Q-jH)/d+O_\alpha(\ln n)`$ at both widths. Any exponent gain larger than (2) is therefore impossible, even after allowing an arbitrary fixed power of $`n`$.

One spectral range admits an unconditional strict gain. For every $`\delta>0`$ there exists $`\eta_\delta>0`$ such that $`\lambda_n\le p^{-\delta}`$ implies $`\lambda_n\ge\lambda_m^{1-\eta_\delta}`$ at all sufficiently large eligible primes. The first diameter comparison gives $`D_n\gg p^{\delta/2}/\sqrt n`$. Thus (4) supplies a degree bounded in terms of $`\delta`$ and a nontorsion unit with $`H\ge c_\delta>0`$. In the derivation of (9) use that individual $`H`$ instead of $`H_*`$. The polynomial prefactor is absorbed by reducing the gain, since $`\lambda_m\le(n/m)\lambda_n`$ by nonnegativity of every energy summand. This leaves as the difficult range gaps smaller than every inverse power of $`n`$ but with $`\ln(1/\lambda_n)=o(\ln p)`$ along a sequence of marks.

The same eigenvalue gives an unconditional estimate for the **original binary count** at every sufficiently large eligible prime. Put $`U=\ln(1/\lambda_n)`$ and $`K_n=|S_n(y)|`$. With the function $`v`$ in (8),
```math
                      \frac{\ln K_n}{n}\gg v\left(\frac{n}{1+U}\right).
                                                                         \tag{10}
```
For $`U\ge 10\ln n`$, the lower diameter comparison gives $`D_n\gg e^{U/2}/\sqrt n`$, so $`w\gg U`$, $`d\ll n/U`$ and $`w-2H>\ln n`$. Every nonzero native binary difference has log norm at most $`d\ln n+nH<Q`$ by the coefficient-lattice inverse. The original binary partition therefore transfers to $`\alpha`$, and the finite atom and effective degree estimates give $`(\ln K_n)/n\ge I(H)\gg v(d)\gg v(n/(1+U))`$. For $`U<10\ln n`$ use the unconditional binary bound $`(\ln K_n)/n\gg v(n)`$, which implies (10) since $`\ln(n/(1+U))\sim\ln n`$ in that range. In particular $`\lambda_n\le p^{-\delta}`$ gives $`K_n\ge p^{a_\delta}`$ for some $`a_\delta>0`$. For small fixed $`\delta`$ the exponent can be taken at least an absolute constant times $`v(1/\delta)`$. [All-prime binary bound, equation (5)](how-much-a-powered-binary-word-forces-at-the-original-multiplier.md#an-original-growth-estimate-at-every-sufficiently-large-prime) · [Finite binary atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

At exactly doubled widths the remaining question can be stated as disjointness of two explicitly defined sets of residues. Take $`m=\lfloor(\log_2p)/2\rfloor`$, put $`n_0=2m`$ and define $`L_m(t)=\{a\ne0:E_m(a)<t\}`$. For any $`t>0`$,
```math
 L_m(t)\cap y^{-m}L_m(t)\ \subseteq\ L_{2m}(t)             \subseteq\ L_m(2t)\cap y^{-m}L_m(2t).
```
The left inclusion takes the average of the two half energies. The right uses their nonnegativity. The diameter derivation and the split-prime sharpness apply unchanged at $`n_0`$, since $`Q<(n_0+2)\ln2`$ and the level chosen above exceeds $`4\ln2`$ when $`D_{n_0}>64n_0`$. Consequently Lehmer is equivalent to the existence of fixed $`c,\eta>0`$ such that $`L_m(t)\cap y^{-m}L_m(t)`$ is empty at $`t=c n_0^{-5}\lambda_m^{1-\eta}`$ for every sufficiently large eligible mark. A change of the absolute $`c`$ accounts for the factor two. The numbers in these sets are ordinary frequencies in $`C_p`$.

## The two diameters also estimate a marked measure

If $`\ln D_n/\ln n\to\infty`$, the corresponding raw-ratio estimate for $`H`$ holds in both directions. Apply the same diameter inverse separately at width $`m`$ with level $`\ln(D_m/(2am))`$. Here its polynomial may initially have nonunit ends. Its primitive marked factor $`P'`$ has degree $`O(Q/\ln D_n)=o(Q/\ln Q)`$ and bounded measure since $`m\asymp Q`$ and $`s=o(m)`$. The marked $`P`$ at width $`n`$ has the same degree and measure bounds. If $`P,P'`$ are different, their product is squarefree over the rationals. For a squarefree integer polynomial of degree $`k`$, the absolute discriminant is at most $`k^kM^{2k-2}`$ by the Vandermonde determinant and Hadamard's inequality. For this product the bound is $`e^{o(Q)}<p`$. But $`P`$ and $`P'`$ share the marked root modulo $`p`$, and their leading coefficients are bounded and nonzero modulo $`p`$. This forces $`p`$ to divide the nonzero discriminant. Hence they are the same normalized polynomial. The corresponding elementary box counts then give, at both widths,
```math
 d\ln D_j=Q-jH+O(d\ln n),\qquad
 H=Q\frac{\ln D_m-\ln D_n}{n\ln D_m-m\ln D_n}
                    +O\!\left(\frac{\ln n}{\ln D_n}\right).           \tag{7}
```
The second formula follows by subtracting the two relations after multiplication by the ratio $`r`$. It depends only on the two graph diameters, the prime and the widths. The uniform positive lower bound on $`H_*`$ required for (1) remains open.

The same argument estimates the degree from the intercept. With $`a_m=\ln D_m`$ and $`a_n=\ln D_n`$, put $`\widehat d=Q(n-m)/(na_m-ma_n)`$. The two relations in (7) imply $`\widehat d/d=1+O(\ln n/\ln D_n)`$, because $`na_m-ma_n\ge(n-m)\ln D_n`$. As $`d\ll n/\ln D_n`$, rounding $`\widehat d`$ gives the exact degree whenever $`\ln D_n/\sqrt{n\ln n}\to\infty`$.

For fixed $`\sigma\in(0,1)`$ and $`\delta>0`$, the marked source is already the same at every width $`\sigma n\le j\le n`$ under the polynomial hypothesis $`D_n\ge n^{3+\delta}`$. Indeed the level $`\ln(D_j/(2aj))`$ is at least $`(2+\delta)\ln n-O(1)`$. Each label has degree at most $`(1/(2+\delta)+o(1))Q/\ln n`$ and measure bounded in terms of $`\sigma`$. Any two distinct labels would have a product with nonzero discriminant of absolute value at most $`p^{2/(2+\delta)+o(1)}<p`$ despite sharing the marked root. The same source therefore gives $`d\ln D_j=Q-jH+O_\sigma(d\ln n)`$ throughout that interval.


The same polynomial controls the original binary sums. For $`D_n\ge n^{2+\delta}`$, a nonzero signed-word difference at $`\alpha`$ has log norm at most $`d\ln n+nH<Q`$ for large $`n`$, using $`s\ge d`$ and $`w-2H>\ln n`$. Thus every binary equality transfers at the original width. If $`h_n=\ln|S_n(y)|/n`$ and $`\widehat H`$ is the diameter estimate in (7), there is an absolute $`C`$ such that
```math
 I\!\left(\max\{0,\widehat H-C\ln n/\ln D_n\}\right)
       \le h_n\le \widehat H+C\ln n/\ln D_n
```
when $`\ln D_n/\ln n\to\infty`$. Here $`I`$ is the increasing finite binary atom bound with $`I(s)/s\to1`$ as $`s\downarrow0`$. The upper bound counts binary words in their embedding box. The lower bound applies the atom estimate at the recovered unit. [Finite binary atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
