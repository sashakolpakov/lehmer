# When differences of palindromic binary sums realize every slope

For an odd prime $p$, a multiplier $x\in\mathbb F_p^\times$ and a width $N\ge1$, let $C_N(x)$ be the values of all zero-one words on $0,\ldots,N-1$ symmetric about $(N-1)/2$, including words with zero end digits. Set $D_N=(C_N-C_N)\setminus\{0\}$ and $R_N=D_N/D_N$. A slope $z\ne0$ belongs to $R_N$ exactly when the map $(a,b)\mapsto a+zb$ on $C_N^2$ has a collision between two distinct pairs. All four words use the same positions and center.

Let $N_z$, $N_{\rm all}$ and $N_{\sqrt p}$ respectively be the least widths at which $z\in R_N$, $R_N=\mathbb F_p^\times$, and $|C_N|>\sqrt p$, with value infinity if necessary. The definitions allow either parity of the width.

1. Write $Q=\ln p$. Along any sequence of reciprocal nontorsion algebraic units $\alpha$ of degree $d$ and $H=\ln M(\alpha)\to0$ such that $d\ln(2+Q/H)=o(Q)$, every scalar reduction $x\ne x^{-1}$ satisfies

   ```math
        N_x\ \sim\ N_{\rm all}\ \sim\ N_{\sqrt p}\ \sim\ Q/H .                    \tag{1}
   ```

   The same asymptotic holds for $N_z$ simultaneously for every $z^2=-m\pmod p$, where $1\le m<p$ and $d\ln(2m)=o(Q)$ uniformly over the chosen range. In particular both square roots of $-1$ attain the threshold at primes $p\equiv1\pmod4$.
2. At the original width $n=\lceil\log_2p\rceil$ let $Y$ be the number of unrestricted binary sums of $1,x,\ldots,x^{n-1}$. On a density-one set of primes, for every sufficiently large $p$ and every $x$ of order at least $n$, the following implication holds. If **any** $R_b$ with $1\le b\le n$ contains $x$, or contains a slope whose square is $-m\pmod p$ for some $1\le m\le p^{1/20}$, then

   ```math
                 Y\ge 2^{s_{\rm nr}n},\qquad 0.40361289\le s_{\rm nr}<0.405686 .        \tag{2}
   ```

   Here $s_{\rm nr}$ is the infimum of the base-two binary support rate at nonreciprocal nontorsion algebraic units. Thus one collision, with signed palindromic differences of the **same** center even at the full width, implies an exponential count. For nontrivial remote dilations of shorter differences there is a complementary range of lags. [Definition and bounds on the nonreciprocal rate](../2026-12-15/strides-without-distant-power-quotients-of-ordinary-binary-words.md) · [Remote dilations](long-dilations-of-differences-of-symmetric-binary-blocks.md)
3. A positive uniform Mahler gap is equivalent to the following assertion about prime fields alone. There is an absolute $K>0$ such that, outside a relative density-zero set of primes $p\equiv1\pmod4$, every $x\in\mathbb F_p^\times$ of order greater than $\sqrt p$ has a collision on $C_N(x)^2$ for the fixed slope $i_p^2=-1$, with $N=2\lceil K\ln p\rceil+1$. Either choice of square root works. The existence of such an absolute $K$ is open.

## An imaginary quadratic slope in a trace field

Let $L=\mathbb Q(\alpha)$ and write $\iota(\alpha)=\alpha^{-1}$. If the fixed field of $\iota$ contains an imaginary quadratic field $E$ of discriminant $\Delta$, then

```math
       M(\alpha)\ \ge\ \left(\frac{\sqrt{|\Delta|}+\sqrt{|\Delta|+16}}4\right)^2>2 .   \tag{3}
```

Indeed the minimal polynomial $f$ of $\alpha$ over $E$ is monic integral. Since $\iota$ fixes $E$, its roots are closed under inversion. Thus its constant coefficient $c$ satisfies $c^2=1$ and $f(T)=c T^{\deg f} f(1/T)$. The monic polynomial $f$ differs from its coefficient conjugate $\bar f$, since otherwise it would be rational of degree $[L:E]<[L:\mathbb Q]$. Its monic conjugate reversal is $\bar f$. At their first different coefficient the difference $a-\bar a$ is a nonzero integer multiple of $\sqrt\Delta$, by the integral basis of a quadratic field. The disk coefficient inequality gives $|a-\bar a|\le 2(B-B^{-1})$ for $B=M(f)$. Here the two polynomials have the same modulus on the unit circle and the same constant coefficient. Dividing each by the common exterior factor with value $B$ at zero gives disk functions, each with the absolute value of its first differing Taylor coefficient bounded by $1-B^{-2}$ by rotational averaging and Schwarz–Pick. Solving for $B$ and using $M(\alpha)=M(f\bar f)=B^2$ proves (3). At $E=\mathbb Q(i)$ it gives $M(\alpha)\ge(3+\sqrt5)/2$. [Disk coefficient inequality and construction of the common factor](../2026-12-11/the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#a-coefficient-bound-over-a-cyclotomic-subfield)

If $U,V$ are signed differences of width-$N$ palindromes with nonzero values at $\alpha$, then $U(\alpha)/V(\alpha)$ lies in the fixed field. Indeed $\iota$ multiplies both values by $\alpha^{1-N}$. Thus their quotient cannot be $\alpha$. If $M(\alpha)<2$, it cannot square to a negative rational integer, by (3).

## The first width for all slopes

For $x\in R_N$, choose $U,V$ with $U(x)=xV(x)\ne0$. The algebraic integer $U(\alpha)-\alpha V(\alpha)$ is nonzero by the fixed-field argument and its norm is divisible by $p$. Bounding the polynomial at every conjugate by its coefficient one-norm times the growing power gives

```math
                     Q\ \le\ d\ln(2N)+NH .                             \tag{4}
```

For $z^2=-m$ with $z\in R_N$, take $U(x)=zV(x)\ne0$. The nonzero polynomial value $W(\alpha)=U(\alpha)^2+mV(\alpha)^2$ now vanishes at both $x$ and $x^{-1}$ on reduction. Indeed $W(T)=T^{2N-2}W(1/T)$. The norm is divisible by $p^2$ even at primes of bad discriminant: on the order $\mathbb Z[\alpha]$ the multiplication matrix of $W(\alpha)$ modulo $p$ has cokernel mapping onto the two residue evaluations at the distinct roots. Two Smith factors are divisible by $p$. Hence

```math
             2Q\ \le\ d\ln((1+m)N^2)+2(N-1)H .                         \tag{5}
```

For $N\le 2Q/H$ equations (4) and (5) give $N\ge(1-o(1))Q/H$ under their respective assumptions. Larger $N$ already satisfies this lower estimate.

For the upper bound choose any fixed $1/2<\theta<1$ and $r=\lceil\theta Q/H\rceil$. The trace-mask estimate, valid at every indicated scalar reduction under precisely $d\ln(2+Q/H)=o(Q)$ and $H\to0$, gives a subset of $C_{2r+1}(x)$ of size at least $p^{\theta-o(1)}$. In fact one of its masks already has a probability law of maximum mass $p^{-\theta+o(1)}$, and the other mask may be fixed. This exceeds the square-root threshold in cardinality. Whenever $|C_N|^2>p$, pigeonholing $(a,b)\mapsto a+zb$ gives a collision for **every** nonzero $z$ at this same width. In a nontrivial collision both coordinates differ. Taking $\theta$ arbitrarily close to $1/2$ and using $N_x\le N_{\rm all}\le N_{\sqrt p}$ proves (1), as well as the upper bound simultaneously for the quadratic slopes. [Trace-mask estimate, equation (2)](../2026-12-13/when-one-product-of-two-palindromic-binary-sums-reaches-a-prescribed-residue.md#a-binary-digit-split-with-two-large-trace-supports)

## Detecting a collision at full original width

On a density-one set, at any eligible mark with $Y<2^{s_{\rm nr}n}$ one can choose a reciprocal nontorsion unit $\alpha$ from a common catalogue of $p^{o(1)}$ polynomials per prime dyad. Its degree is at most $n$ and its width-$n$ binary support has exactly $Y$ values. Necessarily $M(\alpha)<2$. Indeed the finite atom bound gives $\ln Y/n\ge I(H)\ge (1-e^{-2H})/2$, which is at least $3/8>s_{\rm nr}\ln 2$ at $H\ge\ln2$. [Catalogue and exact native binary support](long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set) · [Finite atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Let $D$ be the set of all native signed palindromic differences at one width $b\le n$, including zero. On $D^2$ the map $(u,v)\mapsto u+\alpha v$ is injective. Applying $\iota$ to the difference of any two representations gives the same difference equation with $\alpha^{-1}$ in place of $\alpha$, and $\alpha\ne\alpha^{-1}$. The image uses digits from $-2$ to $2$ on $n+1$ sites. The sharp digit alphabet inequality, and the binary count at most $2Y$ on $n+1$ sites, give

```math
                      |D|^2\ \le\ (2Y)^{\log_2 5}.                     \tag{6}
```

Choose one signed word for each native value. All modular differences are reductions of these representatives. For every pair of nonzero values $u,v$, test the nonzero norms of $u-\alpha v$ and of $u^2+mv^2$ for $1\le m\le(2X)^{1/20}$ on the dyad $X<p<2X$. Their logarithms are $O(n^2)$ uniformly by the coefficient bound in (4) or (5). Only catalogued sources with native support below $2^{s_{\rm nr}n}$ need to be tested. Across all those sources, all $b\le n$ and all pairs, the total log weight of prime divisors is at most

```math
                X^{\,s_{\rm nr}\log_2 5 + 1/20 +o(1)}=o(X),
```

since $0.405686\log_2 5+0.05<0.993$. Thus they remove $o(X/\ln X)$ primes per dyad. Outside the removed set every modular hit with nonzero differences would kill a tested nonzero norm. This proves (2). [Sharp digit alphabet inequality](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

## One fixed slope on the split primes

Given a positive uniform gap, joint ordinary binary support at the two eligible marks $x,x^{-1}$ exceeds $p^{3/2}$ at length $r=\lceil K\ln p\rceil$ for a suitable absolute $K$ on a density-one prime set. Summing the two readings for exponents $1,\ldots,r$ loses at most a factor $p$. Multiplying by $x^r$ realizes these sums as ordinary width-$2r+1$ palindromes. Thus $|C_{2r+1}|>\sqrt p$ and the required collision follows. Replacing $i_p$ by $-i_p$ does not affect membership in $R_N$, since $D_N=-D_N$. [Two-mark support and palindrome projection](../../research/lehmer-mahler-measure/one-binary-collision-tests-the-mahler-gap.md)

Conversely, if there is no positive gap, fix any proposed $K$ and take a reciprocal nontorsion unit $\alpha$ with $H<\min(1/4,1/(4K))$. At a positive proportion of primes $p\equiv1\pmod4$ it has a scalar reduction of order greater than $\sqrt p$. Indeed take degree-one primes of $E=\mathbb Q(\alpha,i)$. They lie above primes splitting in $\mathbb Q(i)$ apart from the ramified prime. Their total log weight on $X<p\le 2X$ is $X+o_E(X)$ by the prime ideal theorem. At most two such primes lie over a given marked root outside the finitely many index primes. The total weight where that root has order at most $\sqrt p$ is at most $2\sum_{j\le\sqrt{2X}}(d\ln2+jH)=(2H+o(1))X$, by charging each residue root at its exact order to the norm of $\alpha^j-1$. Thus a positive lower proportion survives on each dyad. At any remaining prime a collision at $i_p$ satisfies (5) with $m=1$ and $N=2\lceil K\ln p\rceil+1$. As $\alpha$ is fixed, (5) would give $1\le 2KH+o(1)$, a contradiction. This proves the equivalence. The norm argument uses a fixed unit here and does not require the varying-source hypothesis of (1). [Square-root order at scalar reductions of a fixed unit](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval)
