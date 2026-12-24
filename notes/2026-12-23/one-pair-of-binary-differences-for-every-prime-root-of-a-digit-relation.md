# One pair of binary differences for every prime root of a digit relation

## Two evaluations of the same short word

Use a bit length $n$ tending to infinity. Write

~~~math
 s=\lfloor\ln\ln n\rfloor,\qquad
 b=\lceil(\log_2 n)/s\rceil,\qquad q=2^b,\qquad
 r=\text{least prime at least }10^7 b .
~~~

More generally all conclusions hold for any integer function $s=s(n)$ tending to infinity with $`s\le(\log_2 n)^{1/5}`$. Thus $s^4\le b=O(\ln n)$, $s\ln q\sim\ln n$ and $10^7 b\le r\le 2\cdot 10^7 b$ by Bertrand's postulate. All results also allow any prime $5\cdot10^6 b\le r\le 2\cdot10^7 b$. At an $n$-bit prime $p$ take any $x$ of order at least $n$. Compare **two different words** on $2s+1$ positions with digits in $`[0,q]_{\mathbb Z}`$. Require their readings to agree both at $x$ and at $x^r$. Equivalently their difference polynomial satisfies

~~~math
     F\ne0,\quad\deg F\le2s,\quad \|F\|_\infty\le q,\qquad
                          F(x)=F(x^r)=0\pmod p .                      \tag{1}
~~~

Here the norm is the largest absolute coefficient. Both readings in the test use the same digit difference. Use the ordinary differences

~~~math
       D_m(x)=\left\{\sum_{i=0}^{m-1} a_i x^i:a_i\in\{-1,0,1\}\right\}.
~~~

**Remaining question.** Is there a constant $C$ such that for arbitrarily large $n$ every input satisfying (1) admits

~~~math
 \boxed{\displaystyle
       0\ne u\in D_m(x),\qquad q u\in D_m(x),\qquad
                              m=\lceil C\ln n\rceil\ ?}               \tag{2}
~~~

There are no preliminary counts of subsets or doubling constants. A positive answer is equivalent to uniform exponential growth of ordinary binary sums on the first $n$ powers at all sufficiently large $n$-bit primes and all multipliers of order at least $n$.

Here are three stronger conclusions.

* In (2) one can demand that a **single pair** of ternary words, chosen using only $n,F$, works at every $p,x$ satisfying (1) with that $F$. The equivalence persists.
* Unconditionally, this simultaneous conclusion for the displayed $s=\lfloor\ln\ln n\rfloor$ holds at
  $`m=O(\ln n\,(\ln\ln\ln n/\ln\ln\ln\ln n)^3)`$.
  For general $s$ the bound is $`O(s\ln q\,(\ln s/\ln\ln s)^3)`$. It includes a binary realization of independently prescribed digits at the different irreducible factors of the common relation.
* For each fixed $`0<h\le10^{-8}`$ a sharp deadline for either version is
  $`m=\lceil (s\ln q)/h+C_1 s(\ln(2s))^6\ln\ln n\rceil`$ with a sufficiently large absolute $`C_1`$. Success for arbitrarily large $n$ is equivalent to $`H_*\ge h`$, where $`H_*`$ is the infimum of log Mahler measures of nontorsion algebraic units. If $`H_*<h`$ there are failures for every sufficiently large $n$.

The upper bound still has a factor growing with $s$. The shorter deadline (2) remains open.

## Passing to an integer divisibility test

From $F$ form the primitive gcd of $F(X)$ and $F(X^r)$ over the rationals. Remove its power of $X$ and all cyclotomic factors. Keep the multiplicities of the remaining irreducible factors and choose the positive leading coefficient. Call the result $G$. Write

~~~math
       G=\prod_{i=1}^v P_i^{e_i},\qquad d_i=\deg P_i,\quad
             H_i=\ln M(P_i),\qquad D=\sum_i e_i d_i .
~~~

For all sufficiently large $n$, every eligible $x$ in (1) is a root of $G$ modulo $p$. Indeed every irreducible primitive factor of $F$ has log measure at most $\ln(q\sqrt{2s+1})$ by Jensen and Parseval. Factorization can be reduced modulo $p$ and the content is smaller than $p$. A factor $P$ giving the root $x$ has to divide $F(X^r)$ over the integers. Otherwise their nonzero resultant is divisible by $p$ while its log absolute value is at most

~~~math
       2sr\ln(q\sqrt{2s+1})+2s\ln((2s+1)q)=o(n)
~~~

by evaluation at the complex roots and the leading coefficient formula. A cyclotomic factor of degree at most $2s$ has order at most $8s^2$ by $\varphi(j)\ge\sqrt{j/2}$, inconsistent with the order requirement.

The $`r`$th power map is injective on the distinct nonzero complex roots of $F$. A collision would put a primitive $`r`$th root of unity in a field of degree at most $`4s^2<r-1`$. Consequently $`P_i`$ and the primitive polynomial on the $`r`$th powers of its roots have the same degree. The second polynomial has log measure $`rH_i`$. Indeed its unscaled leading coefficient is the $`r`$th power of the leading coefficient of $`P_i`$, and it is primitive by reducing the resultant with $Y-X^r$ at each prime. To spell out the last assertion, up to sign this resultant is the product of $`P_i`$ over the roots of $X^r-Y$ with $Y$ indeterminate. Modulo any prime, the latter polynomial is monic in $X$ and has no root in common with the nonzero polynomial $`\bar P_i`$ over the rational function field.

The powered polynomials are distinct and divide $F$ with multiplicity at least $`e_i`$, since substitution by $X^r$ preserves multiplicities at nonzero points in characteristic zero. Hence

~~~math
       H_G:=\sum_i e_i H_i\le\frac{\ln(q\sqrt{2s+1})}{r}
                \le10^{-6},\qquad D\le2s,\qquad d_i\le s.            \tag{3}
~~~

For the last bound, $`P_i`$ and its powered polynomial are distinct by positive measure and both divide $F$. All factors have unit endpoints with the monic normalization because the measure is below two. They have strictly positive log measure by the exclusions and Kronecker's theorem.

## The first length including all multiplicities

Assume $G\ne1$. Define $`m_*(G,q)`$ to be the first length at which two ternary polynomials $f,g$ of degree below that length satisfy

~~~math
         G\mid f-qg,\qquad \gcd(G,g)=1\quad\text{over }\mathbb Q .     \tag{4}
~~~

We prove the uniform estimate

~~~math
 \boxed{\displaystyle
          m_*(G,q)=(\ln q)\max_i\frac{d_i}{H_i}
                              +O\big(s(\ln(2s))^6\ln\ln n\big).}            \tag{5}
~~~

The leading term uses the **largest** individual delay. The word must work at all roots, and at a repeated root the congruence includes the derivative conditions. The estimate holds for any such $G$ satisfying (3) with all factors nontorsion and monic of unit constant term.

By the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution),

~~~math
              H_i^{-1}\ll (\ln(2s))^3,\qquad
              H_i^{-1}\ll(\ln s/\ln\ln s)^3                          \tag{6}
~~~

for large $s$, using bounded-degree finiteness at small measure. For the lower bound in (5), at a root $`\alpha_i`$ of $`P_i`$ we have $`f(\alpha_i)=qg(\alpha_i)\ne0`$. Taking the absolute norm gives

~~~math
                   d_i\ln q\le (m-1)H_i+d_i\ln m .                   \tag{7}
~~~

One need only consider lengths at most the leading term in (5), where $\ln m=O(\ln\ln n)$. This proves the lower bound.

The upper bound will supply a single translate in the binary readings modulo $G$. There will be polynomials $`w_i`$ nonzero modulo $`P_i`$ and zero modulo $`P_j^{e_j}`$ for every $j\ne i$. With the same center $y$ for all choices,

~~~math
             y+\sum_i w_i u_i \pmod G                                \tag{8}
~~~

will be a binary reading of length $m$ for **every** list of integral polynomials $`u_i`$ of degrees at most $2s$ and coefficient bounds $q$. Taking all inputs equal to $0$, $1$, then $q$ and subtracting the first output from the other two gives (4).

### Preparing the binary center

For a monic integral polynomial $B$ with unit constant term let $`k_B`$ be its degree, $`V_{B,j}`$ the power columns of $1,X,\ldots,X^{j-1}$ modulo $B$, and $`\Lambda_B(j)`$ the lattice of integral multiples of $B$ in those $j$ positions. Write

~~~math
             E_B(j-k_B)=\ln\det\Lambda_B(j)-(j-k_B)\ln M(B).
~~~

Put $`Z=\sum_i d_i e_i^2`$ and $`\sigma=\min_i H_i`$. In particular $D\le Z\le D^2$, and by (3) and (6) we have $`Z\le D\max_i e_i\ll s/\sigma`$. For $j\ge D$ we need

~~~math
                     0\le E_G(j-D)\ll Z\ln(2j).                     \tag{9}
~~~

The lower bound is Jensen and Parseval on orthogonalized monic shifts. For the upper bound, apply the [complementary Gram identity](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer) to $`V_{G,j}`$. In the first $D$ coordinates the matrix of evaluations at roots with derivatives of orders $`0,\ldots,e_i-1`$ divided by their factorials has absolute determinant

~~~math
               \prod_{\alpha\ne\beta\ \mathrm{unordered}}
                          |\alpha-\beta|^{e(\alpha)e(\beta)}
                           \ \ge\ 1 .
~~~

This is the confluent Vandermonde determinant, obtained by letting groups of distinct nodes coalesce after dividing out the Vandermonde within each group. The lower bound follows by grouping the factors into powers of absolute resultants and square roots of absolute discriminants. Applying that evaluation matrix to $`V_{G,j}`$ gives rows of norms at most $`j^{l+1/2}\max(1,|\alpha|)^j`$ at derivative order $l$. For each distinct root of multiplicity $e$ the exponents $l+1/2$ sum to $e^2/2$. Hadamard gives (9), using (3).

Take $M=\lceil s^3\rceil$ and $\lambda=10^{-5}$. The [consecutive-width minimization leading to (6)–(7)](exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#a-small-real-representative-in-one-coordinate) now gives a monic multiple $B=G A$ with unit endpoints and

~~~math
        k=\deg B\ll Z\ln(2s),\qquad
               \ln M(A)\ll\frac{\ln(2s)}s .                          \tag{10}
~~~

Indeed use (9) at widths from $M$ to $2M+1$. The bound $`D+E_G(j-D)/(\lambda-H_G)`$ on minimizing codimension is $o(M)$, giving equality at successive widths. The comparison there gives
$`(j-k)\ln M(A)+(\lambda-H_G)(k-D)\le E_G(j-D)`$ at such a width. These steps use no squarefreeness assumption. By (6), $A$ is coprime to $G$. The same dual determinant and increment bounds give, for every $m$ with $M/m=o(1)$, an integral center $`y_B`$ satisfying

~~~math
    (y_B+V_{B,m}[-0.01,0.01]^m)\cap\mathbb Z^k
                        \subseteq V_{B,m}\{0,1\}^m                    \tag{11}
~~~

by the [oblique rounding estimate](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits). In particular the constant here is independent of root multiplicities.

### Isolating a repeated factor

Choose

~~~math
           m=\left\lceil\max_i\frac{d_i\ln q}{H_i}
                     + C_2\frac{Z\ln\ln n}{\sigma}\right\rceil ,
           \qquad l=m-k-2s .
~~~

This has the claimed error since $Z\ll s/\sigma$. We have $m\gg s^4$, $M=o(m)$, $\ln m=O(\ln\ln n)$ and $l\ge D$ for large $s$. Set $`U_i=B/P_i^{e_i}`$. There exists an integral polynomial $`L_i`$ such that

~~~math
   U_i\mid L_i,\quad \deg L_i\lt k,\quad P_i\nmid L_i,\qquad
                         d_i\ln\|L_i\|_1\ll Z\ln(2s).                 \tag{12}
~~~

Indeed the comparison in (10) also gives $`E_B(j-k)\le E_G(j-D)\ll Z\ln(2s)`$. At $v'=j-k$ the same bound holds for $`E_{P_i^{e_i}}(v')`$ by (9) applied to this factor. Use the [potential comparison proving (7)](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) on the quotient of $B$ by $`P_i^{e_i}`$, at $v'\gg k$ with $v'/k\to\infty$. It gives $`E_{U_i}(d_i)\ll Z\ln(2s)`$ since both excesses and degrees are of this order. The argument uses the difference of the two potentials and permits multiplicities. Minkowski on the first $`d_i`$ coefficient shifts of $`U_i`$ now gives (12), as the cofactor has degree below $`d_i`$ and $`P_i\nmid U_i`$. For $`U_i=1`$ one can just take $`L_i=1`$.

For this $i$ write $`e=e_i`$, $`a=d_i`$, $`P=P_i`$, and put

~~~math
       \delta=\frac{1}{1000 s^2 q\|L_i\|_1},\qquad
                          Y=lH_i-a\ln(1/\delta).
~~~

By (10), (12) and the choice of $m$, $Y$ exceeds any prescribed absolute multiple of $Z\ln\ln n$ on choosing $`C_2`$ large enough. We claim that the body

~~~math
                           V_{P^e,l}[-\delta,\delta]^l
~~~

contains an integral remainder **nonzero modulo $P$**.

By the [zonotope volume and subtraction argument](a-common-grid-in-the-differences-at-the-quadratic-width.md#constructing-all-steps-and-all-their-combinations) the logarithm of the number of integral remainders is at least

~~~math
               (l-ea)e H_i+ea\ln\delta=eY-e^2 a H_i.                 \tag{13}
~~~

Indeed the sum of absolute maximal minors for the unit-side cube is at least their Euclidean norm, which by the complementary Gram identity is at least $`\exp((l-ea)eH_i)`$. Average the number of lattice points in translates of the cube image of side $\delta$, then subtract a single point. This uses the entire power $P^e$.

Suppose every such remainder were zero modulo $P$. Let $\alpha$ be a root of $P$. Record the values of the derivatives of orders $j'=1,\ldots,e-1$ divided by $j'!$ at $\alpha$. Together with the known value zero these determine the remainder, by conjugation and the multiplicities. Each recorded value is an algebraic integer. At an embedding with $`\rho=|\sigma'\alpha|`$, its absolute value is at most

~~~math
                 l^{j'+1}\delta\max(1,\rho)^l ,
~~~

using a short real representative, which has the same derivatives at every root through order $e-1$. Rescale all these radii by factors with product one to their geometric mean $l^{j'+1}\exp(Y/a)$. By the norm of a nonzero difference of algebraic integers, distinct recorded values are separated by at least one in maximum distance after this rescaling. Packing real intervals and complex disks gives at most

~~~math
             \exp\big(Y+a((j'+1)\ln l+\ln3)\big)
~~~

choices for this derivative. The log count over all derivatives is at most $(e-1)Y+O(ae^2\ln\ln n)$, contradicting (13) since $ae^2\le Z$. This proves the claim, also when $e=1$.

Choose an integral representative $`v_i`$ of such a remainder and put $`w_i=L_i v_i`$. It is nonzero modulo $`P_i`$ and vanishes modulo the other powers. Since $`B\mid L_iP_i^{e_i}`$, replacing $`v_i`$ by its small real representative in this product preserves the remainder modulo $B$. After multiplication by $`u_i`$ of (8) the result fits in $m$ positions, and the coefficient sup norm is at most $`(2s+1)q\|L_i\|_1\delta`$. Summing this over at most $2s$ factors gives less than $0.01$. The resulting remainder modulo $B$ is integral. Apply (11) and reduce modulo $G$ to get (8) with $`y=y_B\bmod G`$. This proves (5).

### The same two words at every prime

For the ternary pair constructed from (8) the nonzero resultant satisfies

~~~math
        \ln|\mathop{\mathrm{Res}}(G,g)|\le D\ln m+(m-1)H_G=o(n).
~~~

Hence no $n$-bit prime kills the denominator at any root of $G$ modulo $p$. In particular (4) gives (2) simultaneously for all the eligible inputs giving the chosen $F$. We have proved more than just a common ratio. Keeping $`u_i`$ constant and equal over the different factors in (8) puts a translated full progression of steps from $-q$ through $q$ on this denominator in the binary readings. For $G=1$ no eligible input gives $F$ and nothing has to be tested.

Conversely, in the length range of (5) the exact condition for a pair to work at every eligible prime root of the given $F$ is

~~~math
           \prod_i P_i\mid f-qg,\qquad \gcd(g,G)=1.                   \tag{14}
~~~

Indeed each $`P_i`$ has an eligible reduction at some $n$-bit prime by the degree-one argument detailed below, uniformly since $`d_i\le s`$ and $`H_i\le10^{-6}`$. Such a root satisfies (1). If the pair works there, the congruence lifts to an equality at a root of $`P_i`$, since the norm bound for a nonzero value of $f-qg$ is $`\exp((m-1)H_i+d_i\ln((q+1)m))<p`$. Its denominator is nonzero there. The reverse follows from the same resultant bound as for (4). Thus (5) also gives the first simultaneous length for the actual prime problem with the same error, since (7) needs only (14). The extra multiplicities in (4) can be imposed within that error.

The unconditional bound now follows from (5) and (6). If $`H_*\ge h`$, every $`d_i/H_i\le s/h`$ by (3) and we obtain the stated sharp deadline. The existence of a uniform exponential lower bound is equivalent to $`H_*>0`$ by the [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). In particular it implies the existence of an absolute $C$ in (2).

## Failure at every large size below the boundary

Suppose $`H_*<h\le10^{-8}`$. Fix a nontorsion unit $\beta$ of degree $a$ with $`H=\ln M(\beta)<h`$. For every large $n$, use the [root construction](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#realizing-large-delays-at-every-size) to obtain $\theta^t=\beta$ of degree $d=at\le s$, $`s-d=O_\beta(1)`$, and log measure $H$. Let $`P,P_r`$ be the monic minimal polynomials of $\theta,\theta^r$. The $`r`$th powers are distinct among the conjugates, by the same degree argument as before. Take

~~~math
                        F=P P_r .
~~~

This single word has degree $2d\le2s$. Its coefficient one-norm is bounded by $`2^{2d}\exp((r+1)H)<q`$ for large $n$, since $r\le2\cdot10^7 b$, $`H<10^{-8}`$ and $s=o(b)$. The required digit difference follows by separating positive and negative coefficients.

The [degree-one prime argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) gives an $n$-bit prime with a reduction $x$ of $\theta$ of order at least $n$. In this small degree range retain the ordinary prime-counting denominator as well. With $X=2^n$, the main term there is at least $X\exp(-O(d\ln(2d)+\ln n))=X\exp(-o(n))$, since it contains the factor $`\min(1-\beta_0,1/\ln X)`$ in the case of an exceptional zero $`\beta_0`$. Higher residue degrees and the division by the field degree leave $X\exp(-o(n))$ primes. Primes giving smaller order divide the product of the norms of $\theta^j-1$ for $`1\le j<n`$, of log absolute value $O(dn+Hn^2)$. Thus (1) holds. For $`m=O_h(\ln n)`$ any equality in (2) lifts to $f(\theta)=qg(\theta)\ne0$. Indeed the log absolute norm of a nonzero difference is at most $(m-1)H+d\ln((q+1)m)=o(n)$, and the denominator remains nonzero by its reduction. By (7) we must have

~~~math
                     m\ge(1-o(1))\,\frac{s\ln q}{H}.
~~~

This exceeds the proposed deadline for $h$. If $`H_*=0`$, we can choose $H$ small enough to rule out any given constant $C$ in (2), even when the pair may depend on the individual $p,x$. This proves both equivalences.

## Size of the remaining finite search

At any fixed $C$ there are $n^{2+o(1)}$ polynomials $F$ to inspect, since $(2q+1)^{2s+1}=n^{2+o(1)}$. One may take (4) as the test directly, skipping $G=1$. This stronger test is equivalent for the existence of a uniform $C$ by the proofs above. For each $F$ there are at most $9^{\lceil C\ln n\rceil}$ ternary pairs. The gcd, divisibility and coprimality tests use rational polynomial arithmetic and do not require enumerating primes. Given the integer parameters $n,s,b,r,m$, this is a polynomial-size search in the bit length for each fixed $C$. There is no established cutoff in $n$.
