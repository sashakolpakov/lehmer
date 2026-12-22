# A polynomial bound for sparse congruences at all auxiliary primes

## A test with a growing number of terms

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, and write $d=\deg P$ and $H=\ln M(P)$. Suppose that for some prime $\ell$ there is a nonzero polynomial $S$ over $`\mathbb F_\ell`$ with at most $k\ge2$ terms and exponent span at most $N$, such that

~~~math
                       \deg\gcd(\bar P,S)\ge\eta d
                          \qquad(0<\eta\le1).
~~~

The bar denotes reduction at $\ell$. Set $V=k\ln(4k/\eta)$. We prove, with an absolute implied constant,

~~~math
 \boxed{\displaystyle
       \frac{NH}{d}\gg
          \frac{\eta^2(\ln(2V))^3}{V^4}
                            \min\{\ln\ell,V/\eta\}.}                  \tag{1}
~~~

In particular, if the gcd accounts for at least half the degree, at **any prime**,

~~~math
                       H\gg\frac{d}{N k^4\ln(2k)}.                    \tag{2}
~~~

Multiplicity counts throughout. There is no condition on the coefficients or on the rational independence of the powers on the support. With $N\le C d$ and fixed $\eta,C>0$, the minimum number of terms of any such test as $H\to0$ is now at least

~~~math
                     \gg_{\eta,C} (H\ln(1/H))^{-1/4}.
~~~

The [earlier modular estimate](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#how-many-terms-would-a-vanishing-retained-fraction-require) gave a lower bound of order $\ln(1/H)/\ln\ln(1/H)$. Compare also [Chen, Theorem 3 and equation (6.2)](https://hexagonmath.org/pdf/2612.04014v1#page=13), whose bound for a congruence has reciprocal $`\exp(O_{\eta,C}(k\ln(k+1)))`$. For actual divisibility over the integers, Chen's first bound in Theorem 3 has the stronger dependence $1/k^2$.

The key step is to keep the covolume of the **whole lattice of rational relations** when taking a minor on the conjugates. If the rank of the powers is small, that covolume is expensive by exponent compression. If their rank is large, many independent columns in the minor can be replaced at each prime by multiples of a high power of the test. Both contributions occur in the same inequality.

## Combining primes and allowing sumsets as supports

Take $`A=\{0,a_1,\ldots,a_k\}\subseteq[0,N_0]\cap\mathbb Z`$ with the $`a_i`$ distinct and positive, $k\ge1$. Write $jA$ for sums of $j$ members with repetition and $`0A=\{0\}`$. Fix a positive integer $R$. At each prime put

~~~math
   \eta_\ell=\frac1d\max_{\substack{0\ne S\in\mathbb F_\ell[T]
                             \\ \mathop{\mathrm{supp}}S\subseteq RA}}
                            \deg\gcd(\bar P,S).
~~~

For $`0<\eta\le1`$ use

~~~math
 \begin{aligned}
   V&=k\ln(4kR/\eta),\qquad \tau=\left(\frac{\ln(2V)}{V}\right)^3,
   \qquad u=R N_0 H/d,
   \\ W&=\min\left\{\eta V,\ \sum_{\ell:\eta_\ell\ge\eta}
                                       \eta_\ell^2\ln\ell\right\}.
 \end{aligned}
~~~

The sum may be infinite. The estimate with multiple primes is

~~~math
             \boxed{\displaystyle u\gg \frac{\tau W}{V}.}           \tag{3}
~~~

At different primes one may change all coefficients and use different subsets of $RA$. To get (1), trim the initial monomial, take $R=1$ and let $A$ be the resulting support. Trimming preserves the gcd because $P(0)$ is a unit. The parameter $k$ in (3) is then at most the term count minus one. Equivalently one may pad the list of generators by zeros in the estimates below. With a single prime and gcd fraction at least $\eta$, we have $W\ge\eta^2\min(\ln\ell,V/\eta)$.

For example, if the sum reaches $\eta V$, then $u\gg\eta\tau$. At fixed positive $\eta$ and $R=1$ this is $`\gg_\eta k^{-3}`$. The same conclusion holds with one prime for which $\ln\ell\ge V/\eta$. The estimate does not require a fixed number of primes or a condition of good reduction.

## The real covolume and the local factors

Let $E$ be any nonempty finite set of integers. Write $`K_E=|E|`$ and let $`r_E`$ be the dimension over $\mathbb Q$ of the span of the powers $\alpha^e$ for $e\in E$. Let $`J_E`$ be the covolume in its span of the lattice of integral relations on these powers, with $`J_E=1`$ in rank zero. For $s\ge1$ put

~~~math
          b_E(s)=K_E-|\{y\in E:y+(sR)A\subseteq E\}| .
~~~

The available shifts are counted separately from the rank. With $`D_E=\max E-\min E`$ we have

~~~math
 \boxed{\displaystyle
     \ln J_E+\sum_\ell\ln\ell\,\sum_{s\ge1}(r_E\eta_\ell-b_E(s))_+
          \le r_E\left(\tfrac12\ln K_E+D_E H/d\right).}              \tag{4}
~~~

Here $`(z)_+=\max(0,z)`$ and the inner sum ends once no translates fit.

Translate $E$ to minimum zero, preserving all these data. Take the $d$ by $`K_E`$ matrix of powers $`\alpha_i^e`$ at the conjugates of $\alpha$ in a splitting field $F$. Its rank is $`r_E`$ by the embedding isomorphism. Fix a list $I$ of $`r_E`$ independent rows. Their exterior product is

~~~math
                               \Delta\, v ,
~~~

where $v$ is a primitive integral vector spanning the rational exterior line and $`\|v\|_2=J_E`$. Indeed the relation lattice is primitive in $`\mathbb Z^{K_E}`$. The exterior product of a basis is primitive by basis completion, and the complementary signed minors give $v$ by orthogonality. They have the same Euclidean norm. All entries of $\Delta v$ are algebraic integers. Since the coordinates of $v$ have gcd one, $\Delta$ is a nonzero algebraic integer as well.

Under a uniform Galois automorphism each conjugate occurs in the moved list with probability $`r_E/d`$. Each row has norm at most $`\sqrt{K_E}\max(1,|\alpha_i|)^{D_E}`$. Hadamard's inequality averaged over automorphisms gives

~~~math
         \ln J_E+\frac{\ln |N_{F/\mathbb Q}\Delta|}{[F:\mathbb Q]}
                    \le r_E\left(\tfrac12\ln K_E+D_E H/d\right).      \tag{5}
~~~

Fix a prime $\ell$, a valuation $`v_\ell`$ on $F$ with $`v_\ell(\ell)=1`$, and an integral lift $S$ of a maximizing polynomial on $RA$, using only these exponents. Put $`z_i=\min(1,v_\ell(S(\alpha_i)))`$. The [local nullity inequality](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#from-modular-nullity-to-divisibility-of-a-norm) gives

~~~math
                              \sum_i z_i\ge d\eta_\ell.
~~~

Indeed the matrix $B$ of multiplication by $S$ modulo $P$ has nullity $`d\eta_\ell`$ after reduction. Integral row operations invertible at $\ell$ make that many rows of $\ell ZI-B$ divisible by $\ell$. In the determinant $`\prod_i(\ell Z-S(\alpha_i))`$, the minimum coefficient valuation adds across factors by the polynomial Gauss norm. This also handles ramified places.

Use as columns of a change of basis in the coefficient module on $E$ the polynomials

~~~math
                         T^y S^s,\qquad y+(sR)A\subseteq E .
~~~

For each $s$ these are independent modulo $\ell$ since the reduced polynomial ring is a domain. Thus their span over $`\mathbb Z_\ell`$ is primitive of codimension $`b_E(s)`$. The spans are nested as $s$ increases. Indeed $T^yS^{s+1}$ expands as a linear combination of $T^{y+a}S^s$ with $a\in RA$ and every such shift still fits. Take one integral basis adapted to this finite chain, extending bases from the smallest space upward. Every extension exists by primitivity.

In a determinant term on the moved rows $\sigma I$, at most $`b_E(s)`$ rows use columns outside the $`s`$th span. A row $i$ using a column in that span contributes valuation at least $`s z_i`$. Charge $`z_i`$ for each positive level to which its column belongs. Thus every transformed maximal minor has valuation at least

~~~math
                     \sum_{s\ge1}\left(\sum_{i\in\sigma I}z_i-b_E(s)\right)_+ .
~~~

The inverse basis change is integral at $\ell$, so this holds also for the original minors. Some coordinate of $v$ is a unit at $\ell$. Hence the same bound applies to $`v_\ell(\sigma\Delta)`$.

Averaging over $\sigma$ and using convexity yields

~~~math
        \frac{v_\ell(N_{F/\mathbb Q}\Delta)}{[F:\mathbb Q]}
                        \ge \sum_{s\ge1}(r_E\eta_\ell-b_E(s))_+ .
~~~

Multiply by $\ln\ell$ and sum over primes in (5) to get (4).

## Short intervals in a large sumset

Put $`E_0=(LR)A`$, $`K=|E_0|`$ for an integer $L\ge1$, and write

~~~math
              B=k\ln(4kLR),\qquad \theta=\left(\frac{\ln(2B)}B\right)^3 .
~~~

We have $\ln K\le k\ln(1+LR)\le B$. For **every nonempty subset** $`E\subseteq E_0`$ we claim that

~~~math
                       \ln J_E\gg\theta(K_E-r_E).                    \tag{6}
~~~

This is the [compression theorem (1) and the proof of its determinant bound](../2026-12-18/compressing-the-parameters-of-a-system-of-sparse-relations.md#a-determinant-bound-with-no-loss-in-the-number-of-sites) with coefficients up to $LR$ in the exponent vectors. We detail the parameter dependence. If the relation lattice is nonzero, take a sublattice of least log covolume per rank, say $\lambda$, and suppose $\lambda\le1$. The minimum exists by integrality of the squared covolumes. Every orthogonal quotient of rank $h$ of this sublattice by a primitive kernel has determinant at most $e^{h\lambda}$ by comparison with that kernel. Consequently one can take a basis of norm at most $2K e^\lambda$ per vector. Choose a shortest vector in each successive projected lattice, of norm at most $2\sqrt K e^\lambda$ by Minkowski. Lift it, reducing the coefficients along earlier Gram–Schmidt vectors into $[-1/2,1/2]$ in reverse order. These primitive steps give a basis with the claimed bound for $K\ge2$.

Represent each exponent of $E$ by a vector in $[0,LR]^k$ applied to the $`a_i`$. The basis equations have row one-norms at most $2 K^{3/2} e^\lambda$. By [exponent compression (1)](../2026-12-18/compressing-the-parameters-of-a-system-of-sparse-relations.md) there are distinct new exponents and a nontorsion algebraic number $\beta$ satisfying all the same equations with

~~~math
                 \ln(2\deg\beta)\ll k\ln(2kLR+\ln(2K))\ll B.
~~~

The log Mahler measure of $\beta$ is at most $\lambda$. Order the columns by the new exponents and shift the minimum to zero. Take an integer echelon basis with increasing highest positions. Each polynomial is divisible integrally by the primitive minimal polynomial of $\beta$. Orthogonalization leaves the leading coefficients unchanged, so each orthogonalized row is that minimal polynomial times a real polynomial with leading coefficient of magnitude at least one. Jensen and Parseval give the assertion after multiplication of the lengths. Now [Dobrowolski's bound in the degree](https://arxiv.org/pdf/1211.3110#page=2) gives $\lambda\gg\theta$, using the absolute gap for nonunits and for bounded degrees. This proves (6).

Partition the integers into intervals of

~~~math
                         w=\lceil LR N_0/k\rceil
~~~

consecutive integers, choosing the offset uniformly modulo $w$. Use for $E$ the nonempty intersections of $`E_0`$ with these intervals. Define $`\bar r=\mathbb E\sum_E r_E`$ and $x=K/\bar r\ge1$. Every piece satisfies $`D_E<w`$ and in fact $`D_E\le LR N_0/k`$. For $1\le s\le L$ we have

~~~math
                     \mathbb E\sum_E b_E(s)\le 2ksK/L.               \tag{7}
~~~

Indeed each $y\in((L-s)R)A$ has $`y+(sR)A\subseteq E_0`$. The probability this translate crosses an interval boundary is at most $`sR N_0/w\le sk/L`$. The number of other sites is at most $ksK/L$ since

~~~math
  \frac{|((L-s)R)A|}{K}
      \ge \frac{\binom{(L-s)R+k}{k}}{\binom{LR+k}{k}}
      =\prod_{i=1}^k\left(1-\frac{sR}{LR+i}\right)
      \ge 1-\frac{ks}{L}.
~~~

For the first inequality take the lexicographically first weak composition into $k+1$ multiplicities giving each sum. Every subcomposition of a first composition is first at its own total, by adding back the deleted entries. Removing a uniformly chosen ball from a uniform weak composition gives a uniform weak composition at total one less, since the sum of incoming probabilities at each output before division by the number of compositions is $(m+k)/m$ for starting total $m$. Iterating proves the comparison. This also works with a list padded by repeated zeros.

## Optimizing the interval length

Sum (4) over the pieces, average in the offset and divide by $\bar r$. By (6), (7) and convexity of the positive part, for an absolute $c>0$,

~~~math
        c\theta(x-1)+\sum_\ell\ln\ell\sum_{s=1}^L
                        (\eta_\ell-2ksx/L)_+
                    \ \le\ B/2+(L/k)u.                               \tag{8}
~~~

All averages can first use an arbitrary finite list of primes. The interval partition saves a factor of $k$ in the height term while increasing the bound on the number of lost shifts by at most a factor of two.

Suppose $W>0$, so $\eta^2\ln2\le W\le\eta V$. With a large absolute constant $C$ put

~~~math
                  L=\left\lceil C k V^2/(\tau W)\right\rceil,
                           \qquad D=1+\ln C .
~~~

Then $V\le B\ll D V$ and $\theta\gg\tau/D^3$ with absolute implied constants, by taking logarithms and using $V=k\ln(4kR/\eta)$. Suppose $`(L/k)u<V`$. Equation (8) implies $x\ll D^4 V/\tau$. In particular

~~~math
                \delta=2kx/L\ll \frac{D^4 W}{CV}\le \frac{D^4\eta}{C}
                          \le\eta/4
~~~

for large enough $C$. For every $`\eta_\ell\ge\eta`$ we can use all $`1\le s\le\lfloor\eta_\ell/(2\delta)\rfloor`$ in (8), since $\delta L=2kx\ge2$. Each term is at least $`\eta_\ell/2`$. The prime sum is therefore at least

~~~math
                \frac1{8\delta}\sum_{\ell:\eta_\ell\ge\eta}
                                    \eta_\ell^2\ln\ell
                       \ge \frac{W}{8\delta}\gg\frac{CV}{D^4}.
~~~

The right side of (8) is $O(D V)$, a contradiction for a sufficiently large absolute $C$. Thus $u\ge kV/L\gg\tau W/V$. This proves (3).

## A bound using only collisions in a prime cycle

At an $n$-bit prime $p$ let $x$ have order at least $n$. Write $`Y_j`$ for the set of ordinary binary sums of $1,x,\ldots,x^{j-1}$. Put $v=\lceil\ln n\rceil$ and use the inputs with

~~~math
                              \ln|Y_v|\le v/1000 .
~~~

These suffice for the uniform growth problem by the [reversal test (8)–(10)](the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). List the integer rows of length $n$ given by differences of binary words agreeing at $x$. Let $d$ be the nullity of this matrix over $`\mathbb F_p`$, and $`J_*`$ the first length at which some two words agree but their reversals disagree. For **any prime** $\ell$, take any linear combination of the listed rows over $`\mathbb F_\ell`$ giving a nonzero vector. If it has $k$ nonzero entries and the last and first such indices differ by $N$, then for all sufficiently large $n$ we have $k\ge2$ and

~~~math
 \boxed{\displaystyle
       \frac{\ln |Y_n|}{n},\quad \frac{n}{J_*}
               \ \gg\ \frac d{N k^4\ln(2k)}
                               \min\{\ln\ell,k\ln(2k)\}.}            \tag{9}
~~~

The same holds for reductions of integral vectors in the rational span of the rows. Indeed the cited theorem gives a nontorsion unit of degree exactly $d$ whose polynomial $P$ divides every row over the integers. All integral points in the span are multiples by monic division. Their reductions are multiples of $\bar P$, which has nonzero constant and degree $d$, so $N\ge d$. Now (1) with $\eta=1$ applies, since $`\ln|Y_n|\ge nH`$ and $`J_* H\le\ln p+H`$.

One may use just the positions where two words disagree. Suppose they are distinct, have equal sums and disagree on a union of $b$ nonempty maximal intervals of consecutive sites, inside a window of $m$ sites in the first $n$. Multiplication of their difference by $1-T$ **modulo two** leaves just the two endpoints of each interval, taking the right endpoint one past the last included site. The new polynomial is still a multiple of $\bar P$, with $2b$ terms and span at most $m$. Thus

~~~math
          \frac{\ln |Y_n|}{n},\quad\frac n{J_*}
                         \ \gg\ \frac{d}{m\, b^4\ln(2b)} .           \tag{10}
~~~

In particular even when almost every site differs, (10) can give a positive constant. For fixed $C$, on any sequence with $`J_*/n\to\infty`$ every such pair inside $Cd$ consecutive sites must have

~~~math
                      b\gg_C\left(\frac{J_*/n}{\ln(2J_*/n)}\right)^{1/4}.
~~~

These are tests at the original prime, with no search for a defining polynomial. The missing step is to force enough modular dependence with a bound independent of the degree, or to bound $`J_*/n`$ for inputs where every such dependence is spread over many sites.
