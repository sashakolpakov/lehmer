# Binary coverage at the sharp time on a single sparse progression

At an $n$-bit prime $p$ take $x$ of order at least $n$. For positions $I$ put
$`Y_I(x)=\sum_{i\in I}\{0,x^i\}`$, and write $`Y_m`$ for the first $m$ positions starting at zero. Put
$`S=\ln|Y_n(x)|`$, $s=S/n$ and $`\lambda=\ln p`$. Write $`h_n`$ for the least positive log Mahler measure of an algebraic unit of degree at most $n$.

## A finite result at the minimum

Suppose $x$ minimizes $`|Y_n|`$ **at this prime** among multipliers of order at least $n$. Assume $s$ sufficiently small and $`s\le(1+\eta)h_n`$ for a sufficiently small absolute $`\eta>0`$. There is a nontorsion unit $`\beta`$ reducing to $x$, of log measure $H$ with $`h_n\le H\le s`$. Put

~~~math
                              M=\left\lceil\lambda/H\right\rceil .
~~~

For **every odd prime power** $`960\le q\le 1/(10s)`$, take any $960$ residue classes modulo $q$. Then

~~~math
   \boxed{\displaystyle
      Y_I(x)=\mathbb F_p,\qquad
      I=\{0\le i\lt M:i\text{ belongs to the chosen classes}\}.}        \tag{1}
~~~

In particular let $q$ be the largest power of three at most $1/(10s)$ and put $r=q/3^7$. Even a **single** residue class modulo $r$ suffices. It contains $O(n)$ positions, since $`r\asymp 1/s`$ and $`H\asymp s`$. This uses $3^7$ classes modulo $q$, of which any $960$ suffice. The first width giving full binary coverage on consecutive positions lies in

~~~math
                         [\lambda/H-O(n),M].                         \tag{2}
~~~

The method uses the [binary block theorem](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#binary-sums-on-disjoint-blocks) and the [resultant comparison for sparse windows](../2026-12-20/full-binary-coverage-on-a-short-list-of-sparse-power-windows.md#a-unit-of-small-degree-at-a-prescribed-multiplier). We show that minimization excludes a degree drop and charge the determinant excess of the original unit even when the stride grows like $1/s$.

## Degree preservation at odd prime powers

Use the [lift and estimates (3)–(5)](choosing-the-spacing-by-repeated-addition-and-counting-every-fiber.md#a-uniform-bound-for-the-representation-counts). Write $P$ for the minimal polynomial of $`\beta`$, $d$ for its degree, $`S'=\ln|Y_n(\beta)|`$, $X=S'-nH$ and $`L=\ln(1/s)`$. Use $`E_P(u)`$ for the log Euclidean volume of the first $u$ coefficient shifts of $P$ minus $uH$. Including the [native two-block estimates (6)](a-larger-range-for-the-box-of-middle-powers.md#fitting-this-width-inside-a-word-of-small-excess) gives

~~~math
  0\lt X\le 2n(s-h_n),\qquad S'-S+d\ll Xs^{1/3}/L=o(X),
      \qquad E_P(n)\ll X.                                           \tag{3}
~~~

In particular $`nH=S-X+(S'-S)\le S`$. Constants are uniform for all sufficiently small $`\eta`$. Also

~~~math
            \mathop{\mathrm{ord}}_p(x)\ge(\lambda-d\ln2)/H,
~~~

by taking the norm of $`\beta^{\mathop{\mathrm{ord}}_p(x)}-1`$. Thus $x^u$ has order at least $5n$ for every positive integer $`u\le1/(10s)`$ for sufficiently small $s$.

First let $`\ell\le 1/(10s)`$ be prime. Put $`\gamma=\beta^\ell`$ and $`e=[\mathbb Q(\beta):\mathbb Q(\gamma)]`$. If $`1<e<\ell`$, then the relative norm of $`\beta`$ has $`\ell`$-th power $`\gamma^e`$. Bézout gives an $`\ell`$-th root of $`\gamma`$ in $`\mathbb Q(\gamma)`$. It generates that field and is a unit differing from $`\beta`$ by torsion, so its log measure is $`H/e<h_n`$, impossible.

Suppose $`e=\ell`$. Then $`\gamma`$ has log measure $H$. Write $`n=\ell v+b`$ with $`0\le b<\ell`$, and $`A_i=\ln|Y_i(\gamma)|`$. The independence of $`1,\beta,\ldots,\beta^{\ell-1}`$ over $`\mathbb Q(\gamma)`$ gives

~~~math
   S'=\ell A_v+b(A_{v+1}-A_v),\qquad
   \ell(A_v-vH)=X+O(\ell)=(1+o(1))X ,
~~~

since $`\ell\le d=o(X)`$ by (3). In particular $`v\to\infty`$ and $`A_v/v\le(1+4\eta)h_n\le(1+4\eta)h_v`$ for small $s$, by $`A_v\le S'/\ell`$ and $`S'\le(1+2\eta)nh_n`$. Take $`\eta`$ small enough for the native estimate (6) cited above with this tolerance. It yields $`2A_v-A_{2v}\gg A_v-vH`$. Concatenating $`\lfloor\ell/2\rfloor`$ disjoint pairs of blocks, the possible unpaired block and the tail gives, with an absolute $`c>0`$,

~~~math
    \ln|Y_n(x^\ell)|\le A_n
       \le\ell A_v-c\ell(A_v-vH)+b\ln2\lt S .
~~~

Here both the rounding loss and $S'-S$ are $o(X)$. This contradicts minimality at $p$. Thus $`\beta^\ell`$ has degree $d$.

Now take $`q=\ell^a`$ for $`\ell`$ odd in the asserted range. Over $`K=\mathbb Q(\beta^q)`$ the splitting group of $`T^q-\beta^q`$ acts on the preimages $`\zeta^i\beta`$ by affine maps $`i\mapsto u i+c`$ modulo $q$, for a primitive $q$-th root $`\zeta`$. No element of $`\ell`$-power order can move zero. Indeed for such an element $`u\equiv1\pmod\ell`$. If $c$ has additive order $`\ell^b>1`$, iterating $`\ell^{b-1}`$ times moves zero to a residue of order $`\ell`$, contradicting the preceding full degree at $`\ell`$. To see this, the geometric sum of $`\ell^{b-1}`$ terms with ratio $u$ has $`\ell`$-adic valuation $b-1$, by factoring into sums of $`\ell`$ terms each congruent to $`\ell`$ modulo $`\ell^2`$ for odd $`\ell`$.

The stabilizer of zero therefore contains a Sylow $`\ell`$-subgroup, so the orbit size of zero $`e=[\mathbb Q(\beta):K]`$ is coprime to $q$. The same norm and Bézout argument as before excludes $`e>1`$. Hence the minimal polynomial $`P_q`$ of $`\beta^q`$ has degree $d$ and log measure $qH$.

## Charging a short relation at the stride

For a monic integral $A$ of degree $a$ write $`V_w(A)`$ for the log volume of its $w-a$ fitting shifts in width $`w\ge a`$. We claim that for every $`1\le D<n`$,

~~~math
                    V_{D+d}(P_q)\le (D+d)qH+O(X).                    \tag{4}
~~~

In the integral power basis of $`\beta^q`$, the matrix of the first $D+d$ powers has Euclidean row volume $`\exp V_{D+d}(P_q)`$. Indeed the kernel lattice has the fitting shifts as a basis by monic division, and the power matrix maps onto $`\mathbb Z^d`$, so complementary volumes agree. Changing to the power basis of $`\beta`$ multiplies the volume by the integer index $`[\mathbb Z[\beta]:\mathbb Z[\beta^q]]\ge1`$. These columns form a subset of the columns in width $q(D+d)$ at $`\beta`$. Cauchy–Binet therefore gives
$`V_{D+d}(P_q)\le V_{q(D+d)}(P)`$.

The [comparison of shifting widths (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_P(u)\ll X`$ throughout $`1\le u\le 2n/s`$. Indeed, for $`u\ge n`$ it gives

~~~math
       E_P(u)\ll\frac{\ln(u/d)}{\ln(n/d)}(E_P(n)+d),
~~~

since the continuous maximum there is at most the finite excess plus $d/2$ and at least half the energy. By (3), $`d\le ns`$ for small $s$, so the log ratio stays bounded. Smaller widths are covered by monotonicity. This proves (4).

Put $`m=\lfloor M/q\rfloor`$. We have $`m\ge 5n`$ for sufficiently small $s$. Each of the $960$ classes contains a block of $m$ powers of $y=x^q$ times a nonzero scalar. Suppose their binary sums miss a residue. Use the [disjoint block argument through (6)–(7)](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#applying-the-lemma-to-powers) with penalty $`\ln2`$, since $`960e^{-2\ln2}=240`$ and $`2\lambda/m\le\ln2`$. It applies unchanged to the different scalar multiples, all of which have the same integer kernel. As $y$ has order at least $5n$, we obtain a monic unit polynomial $F$ of degree $`1\le D<n`$ with $`F(y)=0\bmod p`$, having a nontorsion factor, and

~~~math
      V_w(F)+D\ln2<\lambda,\qquad m-D\le w\le m.                     \tag{5}
~~~

In particular $`H_F=\ln M(F)\ge h_n`$. If $`P_q\mid F`$, then Gram–Schmidt and Jensen give

~~~math
    V_w(F)+D\ln2\ge (m-2D)qH+D\ln2
         \ge\lambda+D\ln2-(2D+1)qH>\lambda ,
~~~

since $`qH\le1/10`$. Thus these polynomials are coprime. Their nonzero resultant is divisible by $p$ because both vanish at $y$. Bounding the Sylvester determinant by the product of the two row volumes gives

~~~math
 \begin{aligned}
   \lambda&\le\ln|\mathop{\mathrm{Res}}(F,P_q)|
        \le V_{D+d}(F)+V_{D+d}(P_q)
       \\ &< \lambda-D(\ln2-qH)-(m-2D-d)h_n+dqH+O(X).
 \end{aligned}                                                       \tag{6}
~~~

Indeed each of the $w-D-d$ omitted shifts of $F$ in (5) contributes at least $`H_F`$ in log volume by Jensen. Now $`m-2D-d\ge 2n`$, $`h_n\ge s/(1+\eta)`$, $d=o(X)$ and $`X\le2\eta S`$. Choosing $`\eta`$ sufficiently small makes (6) impossible. This proves (1).

## How early can a word cover?

For $`d\le u\le M`$, put $`Z_u`$ equal to the volume of the zonotope generated by the first $u$ powers in the power basis of $`\beta`$. Adding the fundamental half-open unit cell to each native value gives disjoint translates contained in the doubled zonotope. By Cauchy–Binet applied to the absolute minors formula for its volume,

~~~math
   \ln |Y_u(x)|\le d\ln2+\ln Z_u
        \le d\ln2+V_u(P)+\tfrac12\ln\binom ud
        \le uH+O(X)+o(S).
~~~

Here $`M\le 2n/s`$, so the width comparison used in (4) applies. Also $`d\ll S s^{1/3}/L`$ and $`d\ln(eM/d)=o(S)`$ by monotonicity in $d$. Smaller widths cannot cover since $d=o(n)$. This proves (2).

If uniform exponential growth fails, at $n=2^j$ consider the minimizing pairs over all primes and multipliers. Outside a set of indices of finite reciprocal sum, the [original-width degree estimates](products-of-consecutive-binary-sums-up-to-the-prime-size.md#degree-estimates-on-the-original-minimizing-pairs) and [regularity of the rates](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices) give $`s\sim h_n\to0`$ and $`d\ln n=o(S)`$. The latter bound uses the lift there, which has $S'=S$ and satisfies (3) by the same native estimates. The exceptional set for regularity also has finite reciprocal sum by the displayed counting bound there. For these pairs the first width hitting $1/2$, even with **signed** digits from any fixed bounded alphabet, when the alphabet contains $0,1$, lies in

~~~math
                          [\lambda/H-o(n), M].                       \tag{7}
~~~

Indeed if $2W(x)=1$ with coefficients of magnitude at most a fixed $B$ and width $`u\le M`$, the algebraic integer $`2W(\beta)-1`$ is nonzero by integrality and has norm divisible by $p$. Its log absolute norm is at most $`uH+d\ln(2BM+1)=uH+o(S)`$ since $`s\ge(\ln n)/n`$. The upper bound uses the ordinary binary digits in (1), even on the single sparse progression.

Thus the time predicted by the lift gives simultaneous exact coverage with many choices of positions. Its ratio to $n$ can still grow like $1/s$. Bounding this ratio absolutely remains open.

## Ordinary growth at the original number of sites

Under the finite hypotheses of (1), take any power $r$ of three with $3^7r\le1/(10s)$. One whole class modulo $r$ covers by applying (1) at $q=3^7r$. Partition the progression starting at zero into consecutive blocks of $n$ sites with a possibly shorter last block. The number of blocks is $\lceil M/(rn)\rceil=\lceil\lambda/(Hrn)\rceil$. Consequently

~~~math
    \ln|Y_n(x^r)|\ge\frac{\lambda}{\lceil\lambda/(Hrn)\rceil}
           \ge\frac{nrH}{1+nrH/\lambda}.
~~~

Thus some power of three $`r\asymp 1/s`$ gives an absolute positive growth rate on the original $n$ sites. On the regular pairs of (7), every such stride with $rs\to0$ satisfies $`\ln|Y_n(x^r)|\sim rS`$. For the upper bound, the lifted sums lie in an embedding box of radii $`n\max(1,|\sigma\beta|)^{rn}`$, whose log count of algebraic integers is at most $nrH+O(d\ln n)$ by [box packing](products-of-consecutive-binary-sums-up-to-the-prime-size.md#degree-estimates-on-the-original-minimizing-pairs).

## An additive pruning rule

There is a version of the [directed cycle test](a-directed-cycle-in-the-ordinary-difference-set.md) that allows independent choices at every shift. Write $`D=Y_n(x)-Y_n(x)`$ and, for a positive integer $b$, start with $`W_0=D`$. Iterate

~~~math
        W_{j+1}=W_j\cap\left(2\sum_{i=0}^{b-1}x^iW_j\right).
                                                                    \tag{8}
~~~

Here $2$ acts by scalar doubling. One may fix a representative signed word of each element of $D$, move its exponents up by $i$ at shift $i$, and perform every reading by addition on the supplied list of consecutive powers. The sets decrease and contain zero.

At the regular minimizing pairs of (7), the least $b$ with a nonzero survivor satisfies

~~~math
        \boxed{\displaystyle
          \lambda/H-n-o(n)\le b\le M-n+1.}                          \tag{9}
~~~

At the upper endpoint every vertex survives. Indeed
$`\sum_{i<b}x^iD`$ contains $`Y_{b+n-1}(x)`$ since each exponent in this interval is available in at least one shifted word and the choices of bits are independent. Thus (1) makes the inner sum in (8) the entire field and $`W_1=W_0`$.

In the other direction every member of $D$ lifts uniquely to a signed sum at $`\beta`$ by the same norm bound as in (7). In an identity $`g=2\sum_{i<b}x^if_i`$ with $`g,f_i\in D`$, the difference of the two lifted sides has log absolute norm, if nonzero, at most

~~~math
                  (b+n)H+d\ln(n+2bn).
~~~

For $b$ up to the upper endpoint of (9) the last term is $o(S)$ since $M=O(n^2)$. If this bound is below $`\lambda`$ all identities lift. Induction on $j$ then places all lifts from $`W_j`$ in $`2^j\mathbb Z[\beta]`$. Only zero survives, proving (9). In fact the same lower bound holds if each summand $`x^i W_j`$ is repeated up to $n^C$ times for any fixed $C$, because this adds only $`O_C(d\ln n)=o(S)`$ to the norm bound.

Consequently uniform growth is equivalent to a nonzero survivor at $b=kn$ for some fixed $k$ at all sufficiently large bit lengths and every minimizing pair over primes and multipliers. In the forward direction one can even require this for every eligible input. Indeed uniform growth gives a positive measure gap by the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). At orders at least $3n$ the [consecutive binary coverage theorem](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#recovering-the-gap-from-ordinary-binary-coverage) therefore gives a fixed $k$ with every vertex surviving. At order $R$ in $[n,3n)$ this follows already with $k=3$ for large $n$. Indeed

~~~math
          \sum_{i=0}^{R-1}x^iD\supseteq
          \sum_{a=0}^{n-1}x^aY_R(x)=Y_{nR}(x)=\mathbb F_p .
~~~

The first inclusion expands the independent binary words inside $D$. Each $x^a$ permutes the powers of one period. The final equality follows from the [full-period bound (1)](../2026-12-20/the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#the-threshold-and-the-exponent), which requires only $o(n)$ periods in this range. This proves the forward implication. If growth fails, (9) forces $`b/n\to\infty`$ on regular minimizing pairs.

The criterion still lacks a proof that a nonzero set can always survive this pruning at a bounded multiple of the bit length.
