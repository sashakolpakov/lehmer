# One palindromic collision without a prefix test

## The finite inequality

Let $`n=\lceil\log_2p\rceil`$ for an odd prime $p$ and let $x$ have order at least $n$ in $`\mathbb F_p^\times`$. Write

~~~math
  Y_l(x)=\sum_{i=0}^{l-1}\{0,x^i\},\qquad
  P_m^\pm(x)=\sum_{i=1}^m\{0,x^i\pm x^{-i}\}.
~~~

Let $`Z_m(x)`$ consist of nonzero slopes $z$ for which $a+zb$ takes the same value at **two distinct pairs of residues** in $`P_m^\sigma(x)\times P_m^\tau(x)`$ for some signs $\sigma,\tau$. This set is closed under inversion by exchanging coordinates. Write $`Z_m^{(h)}`$ for the set of products of $h$ of its members, allowing repetition. Set

~~~math
  S=\ln|Y_n(x)|,\quad Q=2S-\ln|Y_{2n}(x)|,\quad
  s=S/n,\quad T=\ln(1/s),\quad \eta=(\ln T)/T .
~~~

**Theorem.** For every $A>0$, outside $`O_A(2^n/n^A)`$ primes of $n$ bits the following holds simultaneously for all $x$ as above. Suppose $s\le\rho$ for a sufficiently small absolute $\rho>0$. For positive integers $C,h$ and every nonzero integer $j$,

~~~math
 \boxed{\begin{aligned}
 x^j\in Z_{Cn}^{(h)}\quad\Longrightarrow\quad
 \ln p &\le 2hCS-\big(h(2C-1)-1\big)Q
       \\ &\qquad +O(hC\eta Q)+2\ln |j|+O_A(\ln n).
 \end{aligned}}                                                     \tag{1}
~~~

The constant in the first error term is absolute. There is no condition on shorter binary words.

In particular fix $`0<\epsilon<1/2`$. At every retained sufficiently large prime, **one collision** at any $`0<|j|\le p^{1/2-\epsilon}`$ gives

~~~math
           \boxed{\displaystyle
                 |Y_n(x)|\ge \exp(c\epsilon n/C)}                     \tag{2}
~~~

with an absolute $c>0$, without any assumption on $s$. Indeed $0\le Q\le S$, so (1) with $h=1$ suffices in the small range. For $C\ge2$ one can absorb the error into the negative term leaving at least $(C-1)Q$ saved. For $s>\rho$ the bound follows directly.

Along a sequence with $s\to0$ we have the simpler exclusion rule

~~~math
 x^j\in Z_{Cn}^{(h)},\quad j\ne0
 \quad\Longrightarrow\quad
 |j|\ge \sqrt p\,\exp\big(-(1+o(1))hCS-O_A(\ln n)\big).               \tag{3}
~~~

Thus the restriction also applies to short signed sums of positions of collisions in the exponent cycle. If the position sum is zero modulo the order, (3) applies only to its nonzero representatives.

## Lifting the two widths simultaneously

We use the same notation for sets over a number field. The [all-prime lift and its rate estimate](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors) at small $s$ give a nontorsion algebraic unit $\alpha$ of degree $d\le n$ reducing to $x$, with $`\ln |Y_n(\alpha)|\le 2S`$. Its log Mahler measure $H$ is at most $2s$ by the same estimates. It is reciprocal by [Smyth's bound as used in the reversal argument](../2026-12-21/the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). Thus $\mathbb Q(\alpha)$ has an involution $\iota$ sending $\alpha$ to $\alpha^{-1}$.

Take all candidate units with these degree and reciprocity conditions, $H\le 2\rho$ and $`\ln|Y_n(\alpha)|\le 2\rho n`$. For two independent uniform binary words of length $l$, Cauchy–Schwarz gives

~~~math
 \Pr(\text{distinct words with equal readings at }\alpha)
                      \ge |Y_l(\alpha)|^{-1}-2^{-l}.                 \tag{4}
~~~

The sum of the probabilities over distinct $\alpha$ is at most $l$, since any two different words give a nonzero polynomial of degree below $l$. At $l=n$ this leaves at most $2n\exp(2\rho n)$ candidates.

Delete primes dividing a nonzero absolute norm of a difference in $`Y_{2n}(\alpha)-Y_{2n}(\alpha)`$ for any candidate. Its log absolute norm is at most $d\ln(2n)+2nH$ by evaluating at every embedding. As $`|Y_{2n}(\alpha)|\le |Y_n(\alpha)|^2`$, this costs at most $n^{O(1)}\exp(10\rho n)$ primes, negligible on taking $`10\rho<\ln2`$. Both counts at every remaining reduction are now exact. In particular, writing

~~~math
 S_l=\ln|Y_l(\alpha)|,\qquad Q_l=2S_l-S_{2l},
~~~

we have $`S_n=S`$ and $`Q_n=Q`$.

## Counting the candidates by shorter words

Here $S,Q$ denote the native quantities for each candidate with $S\le\rho n$. Put $`B=Y_n(\alpha)`$ and write $kB$ for the sum of $k$ copies. The [fixed digit bound (13)](../2026-12-19/common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) and [its estimates (3)](../2026-12-19/common-signed-returns-after-splitting-every-group-of-sites.md#notation-and-the-two-widths) imply

~~~math
             G=\ln(|8B|/|B|)\ll\eta Q,\qquad Q\gg T .                \tag{5}
~~~

Indeed the excess there is $O(Q)$ and is at least a constant times $T$ since the degree of the gcd is at least one. In particular $\eta Q\gg1$. For

~~~math
 R_l=(Y_l(\alpha)-Y_l(\alpha))\cap
                        \alpha^{-l}(Y_l(\alpha)-Y_l(\alpha))
~~~

the [two injections at a cut](../2026-12-21/the-adjacent-drops-of-ordinary-subset-sums-at-one-prime.md#the-increasing-intersections) give
$`Q_l\le\ln |R_l|\le Q_l+2\ln(|3Y_l(\alpha)|/|Y_l(\alpha)|)`$.
The two intervals of sites meeting at zero expand with $l$, so for $l\le n$,

~~~math
                    Q_l\le\ln |R_n|\le Q+2G.                         \tag{6}
~~~

Group $S,Q$ in bins of width $n^{-2}$ in each coordinate. Put $q$ equal to the ceiling of the upper endpoint for $Q$. Choose the greatest $a\ge0$ with $n/2^a\ge10(q+1)$ and put $l=\lfloor n/2^a\rfloor$. This is possible for small $\rho$ and large $n$. Iterating $`2S_t=S_{2t}+Q_t`$ up to $2^a l\le n$ gives

~~~math
 S_l\le 2^{-a}S+(1-2^{-a})(Q+2G)\le Q+O(\eta Q+1),
~~~

since $`2^{-a}S<20s(q+1)`$. In particular $`S_l\le 2(q+1)`$ on shrinking $\rho$. Thus (4) is at least $`\tfrac12\exp(-S_l)`$. Summing again, each bin contains at most

~~~math
                       n^{O(1)}\exp(Q+O(\eta Q))                     \tag{7}
~~~

candidates. In estimates for a bin, $S,Q$ may be evaluated at any member. Indeed $S\ge\ln(n+1)$ by adding nonzero powers one at a time in characteristic zero, so the values of $\eta$ within the bin are comparable.

## Counting the slopes on long blocks

The same returns at one cut can be used independently at all the cuts in a word. For any integer $r\ge1$,

~~~math
             |4Y_{rn}(\alpha)|\,|R_n|^{r-1}\le |8B|^r.              \tag{8}
~~~

Choose one representation $`\sum_{i=1}^r\alpha^{(i-1)n} b_i`$ with $`b_i\in4B`$ for each total in $`4Y_{rn}(\alpha)`$. Independently choose $`y_i\in R_n`$ for $`1\le i<r`$, with $`y_0=y_r=0`$. Output the $r$ entries

~~~math
                       b_i+y_{i-1}-\alpha^n y_i .
~~~

The weighted sum recovers the total and hence the chosen representation. Reading from the left then recovers each $`y_i`$. Both changes in each entry lie in $B-B$, so each output belongs to a fixed translate of $8B$ by complementation. This proves (8).

Put $m=Cn$. For a fixed choice of signs take
$`u\in P_m^\sigma(\alpha)-P_m^\sigma(\alpha)`$ and
$`v\in P_m^\tau(\alpha)-P_m^\tau(\alpha)`$.
The map $(u,v)\mapsto u+\alpha v$ is injective. Applying $\iota$ gives a second equation with coefficients $\sigma,\tau\alpha^{-1}$, and $\alpha^2\ne\pm1$. After multiplication by $\alpha^m$ the output has exponents from zero through $2m+1$ and digits between $-2$ and $2$. This gives at most $`25|4Y_{2Cn}(\alpha)|`$ possibilities by translating the digits and treating the last two sites separately. By (5), (6) and (8), the total number of pairs for all sign choices is bounded by

~~~math
                \exp(2CS-(2C-1)Q+O(C\eta Q)).                        \tag{9}
~~~

Every slope in $`Z_m(x)`$ lifts to a quotient $-u/v$ with both entries nonzero on reduction. This follows by lifting the two pairs of residues by any representing binary words and subtracting.

## Counting the primes

If $x^j$ is a product of $h$ slopes, the reduction kills the algebraic integer

~~~math
             W=\prod_{i=1}^h(-u_i)-\alpha^j\prod_{i=1}^h v_i .
~~~

Here $j$ can be negative since $\alpha$ is a unit. The integer $W$ is nonzero. Indeed each product is nonzero and is carried to itself up to sign by $\iota$. An equality would give $\alpha^{2j}=\pm1$, impossible for $j\ne0$. Multiplication by a power of the unit puts all exponents in $`[0,2hm+|j|]`$. Consequently

~~~math
     \ln |N_{\mathbb Q(\alpha)/\mathbb Q} W|
           \le d\ln(2(2m)^h)+(2hm+|j|)H .                            \tag{10}
~~~

We may take $h,C\le n$ and $`|j|\le 2^n`$. Outside that range (1) is automatic since its main term is $2hC(S-Q)+(h+1)Q$, and
$`S-Q\ge\ln(2-1/|B|)`$ by adding two copies of the same size in a torsion-free group. This last bound also follows by ordering the field additively using a rational basis.

For $`J\le |j|<2J`$ with $J$ a power of two, each norm has at most $n^{O(1)}J$ prime divisors. Sum over these shifts, the $h$ pairs in (9), and the candidates in (7). For each choice of the bin, $h,C,J$, the total number of primes is at most

~~~math
   n^{O(1)} J^2\exp\big(2hCS-(h(2C-1)-1)Q+O(hC\eta Q)\big).           \tag{11}
~~~

Moving $S,Q$ across the bin changes the main exponent by $O(1)$ since $hC\le n^2$. The coefficient $+1$ of $Q$ outside the $h$-fold cost comes from counting candidates only once.

Take the absolute constant in the first error in (1) large enough for (11). If a bin with the specified $h,C,J$ contains any violation of (1) with final error $`B_A\ln n`$, (11) is bounded by $`2^n n^{O(1)-B_A}`$. Discard the primes counted for those bins. There are polynomially many choices, so taking $`B_A`$ sufficiently large proves (1).

In particular the cost $`2\ln|j|`$ has two sources. For any prescribed nonempty finite list $`\mathcal J_n`$ of nonzero integer shifts one can instead use
$`\ln\sum_{j\in\mathcal J_n}(1+|j|)`$
uniformly over that list, with the same bound on the number of exceptions. Use (10) directly and omit the dyadic subdivision. For powers of two the cost through $J$ is only $\ln J+O(1)$.

## Counting and separating the same positions

Suppose uniform exponential growth fails. For every sufficiently large $n$ take the [simultaneous maximizing reductions](../2026-12-21/joint-orders-at-a-maximizing-palindromic-count.md#the-simultaneous-statement-on-a-conjugate-orbit) with $\epsilon=1/2$ in the index bound. Their construction gives at least $`\pi_n/(2d!)`$ choices of prime, where $`\pi_n`$ counts the $n$-bit primes and $`d\le\lfloor\log_2\log_2 n\rfloor`$. Since $d!=n^{o(1)}$, we can avoid all exceptions in (1) with $A=4$. Choose one such prime and any of the indicated multipliers with

~~~math
       r=\mathop{\mathrm{ord}}_p(x),\qquad I=(p-1)/r\le
                        \exp(\sqrt{\ln\ln n}).
~~~

The common unit has $H\to0$. Write $\nu$ for its number of conjugates on the unit circle and $D=d\ln(2d)$. By the [ordinary count (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums),

~~~math
                       S=nH+\nu\ln n+O(D)\sim nH .
~~~

Indeed the differences have log absolute norm at most $`d\ln n+nH<\ln p`$ when nonzero. The [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $H\gg\ln^{-3}(2d)$, so $d\ln n=o(nH)$. In particular $s\to0$ and $\ln n=o(S)$.

In the cycle $\mathbb Z/r\mathbb Z$ let $E$ consist of the positions $j$ where $a+x^j b$ has a collision on $`P_n^+(x)^2`$. Write $`\|j\|_r`$ for distance to zero in this cycle. Then simultaneously

~~~math
 \boxed{\begin{aligned}
  \ln |E| &= 2nH+\nu\ln n+O(D+\ln I)\sim 2S,
  \\ \min_{j\in E\setminus\{0\}}\|j\|_r
                     &\ge \sqrt p\,e^{-(1+o(1))S},
  \\ \min_{i,j\in E,\ i\ne j}\|i-j\|_r
                     &\ge \sqrt p\,e^{-(2+o(1))S}.
 \end{aligned}}                                                     \tag{12}
~~~

The count is the [subgroup estimate](the-first-palindromic-collision-at-every-slope.md#counting-the-slopes-that-have-collided) for $\langle x\rangle$. The two spacings are (3) with $h=1,2$ since inverse slopes are available. A single prime supports unboundedly many such multipliers as $n$ increases, by the simultaneous construction.

In particular the following would suffice for uniform exponential growth. Fix $C,h$ and $`0<\epsilon<1/2`$. At arbitrarily large bit lengths, for each prime and multiplier of order at least $6n$ satisfying the displayed index bound, find **one** $j$ with

~~~math
                 0<|j|\le p^{1/2-\epsilon},\qquad
                                x^j\in Z_{Cn}^{(h)} .
~~~

One may omit $O(2^n/n^4)$ primes at each such length. Under failure the same maximizing inputs above violate this by (3). Conversely under growth the [full coverage argument](../2026-12-21/palindromic-sums-and-nonzero-shifts-in-a-prime-cycle.md#full-palindromic-coverage-at-larger-orders) gives $`P_{Cn}^+(x)=\mathbb F_p`$ for some fixed $C$, using just the positive sites and their reflections. Thus $h=j=1$ works then. The existence of the required shifts is open.
