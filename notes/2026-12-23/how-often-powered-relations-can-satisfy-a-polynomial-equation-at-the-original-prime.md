# How often powered relations can satisfy a polynomial equation at the original prime

## A finite condition for exponential growth

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Put

~~~math
   A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
   2\le s\le (\log_2 n)^{1/5},\quad
   b=\lceil(\log_2 n)/s\rceil,\qquad q=2^b .
~~~

Use **one** short relation. For a prime $11b/10\le r\le\sqrt n$ suppose there is a nonzero integer polynomial $F$ of degree at most $2s$ and coefficient magnitudes at most $q$ with

~~~math
                       F(x)=F(x^r)=0\pmod p.                          \tag{1}
~~~

This includes the [single-pair experiment](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#two-evaluations-of-the-same-short-word). The smaller lower endpoint for $r$ also permits known units.

Take the least-degree monic polynomial $P$ at $x$ with integer coefficients of magnitude at most $2^{s+1}$, testing vanishing modulo $p$. It is unique for large $n$. Group its complex roots by root-of-unity quotient and form the monic polynomial $B$ whose roots are the products in the separate classes. These are finite operations. For example a torsion quotient has order at most $2s^4$ by the degree bound on a ratio and $\varphi(l)\ge\sqrt{l/2}$. When there are no such quotients between distinct roots, $B=P$.

If $B$ is nonreciprocal then $`\ln |A|\gg n`$. Otherwise write $d=\deg B=2m$. At **the given prime** form

~~~math
      B_t(X)=\prod_{B(u)=0}(X-u^t),\qquad
      C_t=\big([X^{d-j}]B_t\pmod p\big)_{j=1}^m,\qquad t\in\mathbb Z.
~~~

Equivalently take the characteristic polynomial of the $`t`$th power of the companion matrix of $B$ over $`\mathbb F_p`$. The constant coefficient is one, and the $m$ coordinates give all the free coefficients of the monic reciprocal polynomial.

**Theorem.** Put $K(d)=2^{\lfloor d^{9/10}\rfloor}$. For each fixed $\epsilon>0$ and all sufficiently large $n$, suppose some **nonzero** polynomial in $m$ variables over $`\mathbb F_p`$ of total degree at most $K(d)$ vanishes on $`C_t`$ for at least $n^\epsilon$ different integers $t$ in an interval of $n$ consecutive integers. Then

~~~math
                         \boxed{\ln |A|\ge c n}                       \tag{2}
~~~

for an absolute $c>0$. The starting point of the interval and the polynomial, including its coefficients modulo $p$, are arbitrary.

In fact for every sufficiently large $d$ the number of hits is at most

~~~math
           \exp\big(O(d\ln(2k+1))\big)=n^{o(1)}              \tag{3}
~~~

for any one equation of degree $1\le k\le K(d)$. In particular on **every** choice of more than this many sites, the matrix of all monomials of degree at most $k$ evaluated at $`C_t`$ has the full $\binom{m+k}{k}$ column rank modulo $p$. A union of $n^{o(1)}$ such hypersurfaces has the same $n^{o(1)}$ hit bound. A common equation on many sites therefore suffices for growth even if no low-dimensional linear space is given.

The theorem leaves open the case of a family that avoids all these equations. The number of sites is counted with multiplicity of the coefficient vectors, so even repeated visits to a single vector are controlled.

## Recovering the vectors from shortest digit relations

The [one-factor argument](rank-of-a-family-of-two-evaluation-digit-relations.md#one-factor-and-its-conjugates) applied to (1) gives a monic irreducible polynomial $P$ of a nontorsion unit, of degree $D\le s$ and log measure $H\le0.64$, vanishing at $x$. Its coefficient one-norm is at most $2^D e^H$. Every polynomial of degree at most $s$ in the defining search for $P$ must be divisible by this factor. Otherwise its nonzero resultant has log absolute value at most $`sH+D\ln((s+1)2^{s+1})<\ln p`$, yet is divisible by $p$. This proves the assertion about uniqueness.

The class product $B$ is irreducible, has no torsion quotient between distinct roots, and has log measure $H$, by the same one-factor argument. A nonzero difference between binary words at a complex root of $P$ cannot vanish at $x$, since its log absolute norm is at most $`(n-1)H+D\ln n<\ln p`$. The [binary entropy estimate](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#counting-the-powers-and-their-entropies) therefore gives $`\ln |A|\gg nH`$. For nonreciprocal $B$ use [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169). For bounded degree $d$ use finiteness at bounded measure. Thus it suffices to prove (3) for large $d$ and reciprocal $B$.

For $B=P$, and $2\le t\le n/(20s)$, one can read $`C_t`$ using only the **shortest monic relation** at $x,x^t$ with coefficient magnitudes at most $2^{t+3s}$. It is exactly $`P B_t`$. Indeed its one-norm is at most $2^{2s}e^{(1+t)H}\le 2^{t+3s}$. For any competing relation $U$ of degree at most $2d$ both $U(X)$ and $U(X^t)$ vanish at a root of $P$, by the nonzero norm bound

~~~math
                  2dtH+d\ln((2d+1)2^{t+3s})<\ln p.
~~~

Consequently $P$ and $`B_t`$ divide $U$. They are distinct irreducibles since powering retains degree and multiplies the positive log measure by $t$. This proves the claim. The original coefficient cap $q$ works as well throughout $2\le t\le b$ by $H\le0.64$ and $s=o(b)$ as $n$ grows. For this cap the log norm bound becomes $O(sb+s\ln s)=o(n)$.

## The Laurent polynomials on the conjugate pairs

Choose one root $`u_i`$ from each inverse pair of $B$, and let $K$ be the splitting field. Write

~~~math
     \mathcal R=\{v\in\mathbb Z^m:u^v=\prod_i u_i^{v_i}
                                      \text{ is a root of unity}\}.
~~~

We need the following containment. For large $d$ the orientations can be chosen so that there is a partition into blocks $I$ of a common size $a\gg d/(\ln(3d))^{212}$ and

~~~math
                    \mathcal R\ \subseteq
                     \ \bigoplus_I\mathbb Z\mathbf1_I.                 \tag{4}
~~~

In particular $a>d^{9/10}+2$ eventually. The [alternating block theorem](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md) applies to the reduced unit of polynomial $B$ with measure at most $e^{0.64}$. Here the conjugate lines correspond precisely to inverse pairs by equality of the positive heights and absence of torsion quotients.

For clarity, only the first half of the [multiplicative lattice proof](../2026-12-22/the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices) is used. In the case with independent even sign changes the relation space is zero by projection onto the distinct coordinate characters. In the other case the orientations give independent unsigned alternating groups on the blocks. Subtracting the average of a relation over the alternating group of one block gives a relation of sum zero supported on that block. If nonzero, its orbit spans the full sum-zero space by double transitivity, impossible since distinct lines have nontorsion ratios. Thus (4) holds. We do not require the block products to be torsion or the measure to be a strict record.

Let $R$ be the polynomial in the theorem. Substitute for its variables the first $m$ coefficients after the leading one of

~~~math
                  \prod_{i=1}^m(X^2-(Y_i+Y_i^{-1})X+1).
~~~

The resulting Laurent polynomial $Q$ over $`\mathbb F_p`$ is invariant under inversion of each variable and has exponents in $[-k,k]^m$. It is nonzero. In the independent variables $`Z_i=Y_i+Y_i^{-1}`$, coefficient $j$ is $`(-1)^j e_j(Z)`$ plus a combination of lower elementary symmetric functions. This triangular substitution is injective over any field, as is the separate substitution for the $`Z_i`$.

For **any** nonzero constants $`c_i`$ in an algebraic closure of $`\mathbb F_p`$, the polynomial $`Q(c_1Y_1,\ldots,c_mY_m)`$ does not vanish identically on the product of tori

~~~math
                    \prod_{i\in I}Y_i=1\qquad(\text{every }I).        \tag{5}
~~~

Indeed otherwise $Q$ vanishes on the product with block constants $`\prod_{i\in I}c_i`$ on the right. Fix the variables in every block but one at points of their respective level sets. In the remaining block, independent inversions force vanishing on each of the hypersurfaces

~~~math
           \prod_{i\in I}Y_i^{\sigma_i}=\prod_{i\in I}c_i,
              \qquad \sigma_i\in\{-1,1\}.
~~~

Keep just signs positive on the first coordinate of that block. The $2^{a-1}$ expressions solving for that coordinate are distinct Laurent monomials times a constant in the other coordinates. Over their rational function field these are distinct roots. Yet multiplication by the $`k`$th power of the first variable gives degree at most $`2k<2^{a-1}`$ in this variable. Hence the restriction is identically zero on the entire first block. Repeat, one block at a time, keeping all previously released variables arbitrary. This would give $Q=0$.

It follows from (4) and (5) that for any integer $`t_0`$, grouping the Laurent terms of $Q$ after multiplication of their coefficients by the reductions of $`u^{t_0 v}`$, according to the class of $v$ modulo $\mathcal R$, leaves at least one nonzero coefficient. Otherwise all the terms cancel on (5), with $`c_i`$ the reductions of $`u_i^{t_0}`$ at any chosen prime of $K$ over $p$.

## Transfer of arbitrary sampling sets to the original prime

Use

~~~math
        N=(2k+1)^m,\qquad
        T=\left\lfloor\frac{n}{8Nk}\right\rfloor .
~~~

Here $\ln(Nk)=O(d^{1.9})=o(\ln n)$ uniformly, so $T=n^{1-o(1)}$. Use the [modulo-four exponent and finite binomial argument](rank-of-a-family-of-two-evaluation-digit-relations.md#arbitrary-sets-of-exponents) for $B$, with its integer $`L\le 4\mathrm e d\,2^m`$. All $`u_i^L`$ lie in $`1+4\mathcal O_K`$. Hence $u^{Lv}=u^{Lw}$ exactly when $v-w\in\mathcal R$. A torsion element in $`1+4\mathcal O_K`$ is one by taking the absolute norm of its difference from one.

Suppose there are $2N$ hits in a common residue class modulo $L$ in an interval of $T$ integers. Start at the smallest hit $`t_0`$, even if the interval is far from the origin. Write the hits as $`t_0+Lz`$ with $`0\le Lz<T`$. For one representative $v$ of each class represented in the Laurent support put $`\lambda_v=u^{Lv}`$. Let $h\le N$ be their number. The matrix

~~~math
                         (\lambda_v^z)_{z,v}                         \tag{6}
~~~

has full column rank over $K$. Indeed any dependence can be cleared of denominators. The linked binomial argument shows that a nonzero sum of $h'\le h$ distinct exponentials with bases in $`1+4\mathcal O_K`$ has fewer than $2h'$ distinct nonnegative integer zeros.

Choose a nonzero square minor of size $h$, using **all** columns. Its determinant $`D_0`$ satisfies $`D_0^2\in\mathbb Z\setminus\{0\}`$. Indeed the Laurent support of $Q$ is invariant under permutations and independent changes of signs, even with coefficients taken in $`\mathbb F_p`$. The Galois group acts by signed permutations on the oriented roots and preserves the equivalence up to torsion. Thus it permutes the full column set in (6), sending the determinant to itself up to sign. The entries are algebraic integers, so its square is a rational integer.

The sum of absolute log moduli over one root per inverse pair is $H$. Thus every entry of the minor has modulus at most $e^{kTH}$. By the determinant expansion

~~~math
                  \ln|D_0^2|\le 2N(\ln N+kTH)<\ln p,                            \tag{7}
~~~

since $H\le0.64$ and $N\ln N=o(n)$. In particular (6) retains full rank at **every** prime of $K$ over $p$. The hit equations now force every grouped coefficient at $`t_0`$ to vanish modulo this prime, contrary to (5). The large starting exponent only affects the grouped coefficients and has no cost in (7).

Splitting an interval of $n$ integers into pieces of length at most $T$ proves the explicit upper bound

~~~math
                   2LN\left\lceil n/T\right\rceil                     \tag{8}
~~~

on the hits. This gives (3), and completes the proof of (2).

## A linear version without a block hypothesis

For degree-one equations one can bypass the alternating block input. On the free abelian group generated by the roots modulo torsion choose a real linear functional nonzero on every root and separating all distinct root classes. Orient the inverse pairs to have positive values, ordered strictly decreasing. In coefficient $j$ of $`B_t`$, counted from the leading one, the unique term of greatest value in the formal expansion is the product of the first $j$ oriented roots before taking the $`t`$th power, with coefficient $(-1)^j$. The maxima for $j=0,\ldots,m$ increase strictly. Thus any nonzero affine linear combination has a unique highest term up to torsion, which survives every translation and reduction of its nonzero coefficient. The argument from (6) proves (8) with $N=3^m$ at all degrees.

In characteristic zero, already **any arithmetic progression of $3^m$ different positive powers** gives full affine span. Group bases after raising them to the common step. The highest term still survives, and the usual Vandermonde matrix on the different bases has full column rank. Thus the monic reciprocal polynomials $`B_t`$ in such a progression have linear span of dimension $m+1$. This count concerns the canonical polynomials, whereas the [rank bound for arbitrary relations](rank-of-a-family-of-two-evaluation-digit-relations.md#exponential-growth-from-overlapping-relations) also permits extra polynomial factors.

## A convergent rank series and its missing mass

Use the [finite probability experiment and estimates (5)–(8)](counting-the-two-evaluation-relations-and-an-abel-test-for-their-lengths.md#the-probability-of-eligibility) at $s=j$, $r$ the least prime at least $10^7j^4$, $b=\lceil r/10^7\rceil$, $n=2^{jb}$ and $q=2^b$. Thus $`p_j`$ is the probability of eligibility for a uniform coefficient vector in $`[-q,q]_{\mathbb Z}^{2j+1}`$. Write

~~~math
      \widehat W_j=\min(1/2,-\ln p_j/((2j+1)\ln q)),\qquad
      w=\min(1/2,H_*/\lambda),\qquad \lambda=(\ln2)/10^7 ,
~~~

using $1/2$ at zero probability. Here $`H_*`$ is the infimum of log measures of nontorsion units. The earlier [corrected average (14)](counting-the-two-evaluation-relations-and-an-abel-test-for-their-lengths.md#a-correction-with-a-uniform-tail-estimate) measures a log ratio of the $W$ values. Here the summands are ranks in prime fields, and the series always converges.

Set $`b_j=0`$ when $`p_j<1/n`$. Otherwise sample conditionally on eligibility. Select **any** eligible $n$-bit prime $p$ and multiplier $x$ for that vector. They exist at all sufficiently large indices. Form $`C_t`$ as above. Choose any $\lceil\exp(5j)\rceil$ different $t$ in any interval of $n$ consecutive integers. Write $\rho$ for the rank of the rows $`(1,C_t)`$ over $`\mathbb F_p`$, and set

~~~math
       z=\frac{4(\rho-1)}{2j+1},\qquad
       b_j=\mathbb E\left[\min\left(2,\frac z{1-z}\right)
                                        \ \middle|\ \text{eligible}\right].
~~~

At small indices with unavailable choices take the integrand to be zero. The same convention applies to nonreciprocal factors. Always $z\le2j/(2j+1)$. For large $j$ one may sample within $[2,n/(20j)]$, so for the stable factors the two-evaluation words alone give the rows.

Uniformly over all the choices, as $A$ tends to infinity,

~~~math
    \boxed{\displaystyle
       \sum_{j=A}^\infty\frac{b_j}{j}
        =\ln\frac{1-w}{1-\widehat W_A}+O(1/A).}                      \tag{9}
~~~

Furthermore we may **discard** a sampled vector, giving it integrand zero without renormalizing, if some nonzero polynomial of degree at most $K(d)$ vanishes on $`C_t`$ at $\lceil\exp(5j^2)\rceil$ or more indices in any interval of $n$ consecutive integers. This costs $O(1/A)$ in (9). So any missing mass above the error scale must be tested on the families passing the nonlinear rank bounds.

Here is the proof. With $`V_j`$ from the linked experiment put $`W_j=\min(1/2,V_j)`$. We have $`W_j\downarrow w`$ and $`\widehat W_j=W_j+O(j^{-3})`$. At a retained index $`V_j\le j/(2j+1)+O(j^{-3})<1/2`$ for large $j$. The conditional probability of any factor of the common relation having cost more than $`V_j+j^{-2}`$ is at most $\exp(-c j^3)$. Outside this exception every factor is a strict degree record and has no torsion quotients by the argument after (8) of the linked experiment. Thus $P=B$, and the factor picked by the chosen prime root has degree $d$, normalized log measure $h=H/\lambda$ and cost

~~~math
           v=h+(1-h)\frac{2d}{2j+1}\in[V_j,V_j+j^{-2}].
~~~

It is reciprocal by the log measure bound. The linear case of (8) here has right side $`O(d\,18^{d/2})<\exp(5j)`$, as $d\le j$. Therefore $\rho=1+d/2$, so $z=2d/(2j+1)$ exactly. In particular $z\le v\le0.51$, clipping does nothing and

~~~math
                 \frac z{1-z}
                  =\frac{z(1-h)}{1-V_j}+O(j^{-2}).
~~~

Write $`D_j=(W_j-W_{j+1})/(1-W_j)`$. Testing the same factor at the adjacent indices gives

~~~math
   W_j-W_{j+1}\ge\frac{2z(1-h)}{2j+3}-j^{-2},\qquad
   W_{j-1}-W_j\le\frac{2z(1-h)}{2j-1}+j^{-2}.
~~~

Indeed $`d<j`$ and clipping only decreases the backward difference. Also $`D_j=O(1/j)`$ everywhere by testing a minimizer at $j+1$ at the previous index when $`V_{j+1}<1/2`$. The denominators $`1-W_j`$ are at least $1/2$ and change by $O(1/j)$. Consequently after averaging, including the bounded contribution on the exceptional set,

~~~math
                 D_{j-1}-O(j^{-2})\le b_j/j\le D_j+O(j^{-2}).
~~~

At discarded indices $`p_j<1/n`$ we have $`W_j\ge1/2-O(1/j)`$. The sum of $`D_{j-1}`$ over those $j\ge A$ is $O(1/A)$ by monotonicity through the last such index or by taking limits. Thus the sum from $A$ through any $J\ge A$ differs from $`\sum_{j=A}^J D_j`$ by $O(1/A)$, including both endpoints. Replace $`D_j`$ by $`\ln(1+D_j)`$ at cost $O(1/A)$ and telescope. Sending $J$ to infinity and using the measured starting value proves (9).

Finally (3) gives an upper bound $\exp(O(j^{1.9}))$ for large $d$. Hence the optional nonlinear exclusion only affects bounded $d$ at sufficiently large $j$, where $\rho\le 1+d/2$ bounds the integrand by $O(1/j)$. This proves the assertion on discarding.

By nonnegativity the sum in (9) also equals its Abel limit. In particular uniform exponential growth is equivalent to the following **strict deficit** at arbitrarily large starting indices,

~~~math
       -\ln(1-\widehat W_A)-\sum_{j=A}^\infty b_j/j
                                        \ \ge\ \frac{\ln A}{A}.
~~~

Indeed the left side is $-\ln(1-w)+O(1/A)$ and the [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) identifies $w>0$ with uniform growth. Convergence of this rank series is proved. A strict deficit beyond the error remains open.
