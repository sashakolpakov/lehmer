# A congruence bound from repeated sums of the exponents

## A test using a single sumset in the integers

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$. Put $d=\deg P$ and $H=\ln M(P)$. Take a finite set $A$ of integers with minimum zero and maximum $N>0$. Write $mA$ for the set of sums of $m$ elements with repetition. At each prime $\ell$ let

~~~math
        \eta_\ell=\frac1d\max_{\substack{0\ne S\in\mathbb F_\ell[T]
                            \\ \mathop{\rm supp} S\subseteq A}}
                                    \deg\gcd(\bar P,S).
~~~

The maximum counts multiplicities and the polynomial can change with $\ell$. Fix any $\epsilon>0$. Suppose

~~~math
      V\ge4,\qquad m=\lceil V^{1+\epsilon}\rceil,\qquad
                      \ln|m A|\le V .
~~~

Then for every $1/V\le\eta\le1$,

~~~math
 \boxed{\displaystyle
     \frac{NH}{d}\gg_\epsilon\frac{(\ln(2V))^3}{V^4}
        \min\left\{\eta V,\ \sum_{\ell:\eta_\ell\ge\eta}
                                      \eta_\ell^2\ln\ell\right\}.}     \tag{1}
~~~

This uses only the count at one value of $m$. The quantity $V$ can be much smaller than the number of nonzero terms in the test.

For example, let the support of a nonzero multiple of $\bar P$ at a single prime be covered by $b$ translates of a common arithmetic progression of $w$ sites, with arbitrary gaps and overlaps. Take $A$ to be that support shifted to minimum zero. The constant term of $P$ is a unit, so the shift preserves divisibility. With $B=b\ln(2b)+\ln(2w)$, one has

~~~math
                   \frac{NH}{d}\gg\frac{(\ln(2B))^3}{B^4}.           \tag{2}
~~~

Indeed $`|m A|\le(m+1)^b(mw+1)`$ by counting how many times each translate is used and summing the offsets. Take $\epsilon=1$ and $V=C B$ with a large absolute $C$. Then $b\ln B=b\ln b+b\ln(B/b)\le b\ln b+B$, so $`\ln|m A|\le V`$. The coefficient pattern within each translate is unrestricted.

## Compressing the positions

We show that $A$ is contained in a set of the form

~~~math
     F_1=\left\{\sum_{i=1}^h c_i g_i:\ c_i\in\mathbb Z,\ |c_i|\le a\right\},
     \qquad a=\lceil V\rceil,\qquad h\ll_\epsilon V/\ln(2V),          \tag{3}
~~~

with integral $`g_i`$. No bound on the sizes of the generators and no uniqueness of representations will be needed.

Take a maximal subset $`z_1,\ldots,z_t`$ of $A$ with all binary sums distinct. Since zero belongs to $A$, we have $`2^{\min(t,m)}\le|m A|`$. Hence $t\le V/\ln 2$ for all sufficiently large $V$ depending on $\epsilon$. For smaller $V$ use $`|A|\le e^V`$ and take the sites themselves as generators, so we may assume $V$ sufficiently large. By maximality every site of $A$ is a signed sum of the $`z_i`$ with coefficients in $`\{-1,0,1\}`$.

Put $q=1+\lfloor m/t\rfloor$. The sums of the $`z_i`$ with digits from $0$ to $q-1$ belong to $mA$. Since $q\ge(\ln2)V^\epsilon\ge128V^{\epsilon/2}\ln(8t)$ for large $V$, the [logarithmic digit alphabet theorem (1)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md) gives a sublattice $M$ of the integral kernel of $z\cdot y=0$ with

~~~math
              j=t-\mathop{\rm rank}M,\qquad
              j(\epsilon/2)\ln V+\ln\det M\le V .
~~~

Here and below determinants are Euclidean covolumes in the span. Saturate $M$ in $\mathbb Z^t$, which can only decrease its covolume. Its integral orthogonal complement $L$ contains $z$ and has rank $j$ and determinant $\det M$ by complementary primitive minors. Thus $`1\le j\ll_\epsilon V/\ln(2V)`$. By the [basis estimate following Minkowski's second theorem](../2026-12-18/compressing-the-parameters-of-a-system-of-sparse-relations.md#bounding-the-torus) take a basis $`u_1,\ldots,u_j`$ of $L$ with

~~~math
             \prod_i\|u_i\|_2\le(2j)^{2j}\det L=\exp(O_\epsilon(V)).
~~~

Write $`z=\sum_i b_i u_i`$ with integers $`b_i`$. Each signed sum on $z$ is now a sum on the $`b_i`$ with integral coefficients of magnitudes at most $`\sqrt t\,\|u_i\|_2`$. Expand each coefficient in base $a$, applying its sign to all its digits. Using the generators $`a^l b_i`$ for the needed digit positions $l$ gives (3), since the number of positions is at most

~~~math
         j+\frac{j\ln(t)/2+\sum_i\ln\|u_i\|_2}{\ln a}
                            \ll_\epsilon V/\ln(2V).
~~~

## Taking intervals after enlarging the box

For integral $L\ge1$ let $`F_L`$ denote the set in (3) with coefficient bound $La$. Write $`F_0=\{0\}`$. For $1\le s\le L$ we have $`F_{L-s}+sA\subseteq F_L`$ and

~~~math
        \frac{|F_{L-s}|}{|F_L|}
          \ge \left(\frac{2(L-s)a+1}{2La+1}\right)^h
          \ge 1-hs/L.                                                \tag{4}
~~~

To verify the first inequality translate the boxes to start at zero. For any fixed finite set $Y$ and generator $g$, the cardinality of $`Y+\{0,g,\ldots,ig\}`$ has nonincreasing increments from initial value zero at $i=-1$. Indeed its increment at $i$ is the size of $`Y\setminus\bigcup_{l=1}^i(Y-lg)`$. Hence reducing the number of choices in a coordinate leaves at least the same fraction of the cardinality. Apply this one coordinate at a time.

Partition $`F_L`$ into nonempty sets $E$ by intervals of $\lceil LN/h\rceil$ consecutive integers with uniform random offset. Write $`K=|F_L|`$, $`K_E=|E|`$, and $`r_E`$ for the rational rank of $\alpha^e$ with $e\in E$. Use the notation

~~~math
      B_L=V+h\ln(4hLa),\qquad
      \theta_L=\left(\frac{\ln(2B_L)}{B_L}\right)^3,\qquad
      X=\frac K{\mathbb E\sum_E r_E}.
~~~

In particular $`\ln K\le B_L`$. In the [local determinant inequality (4)](a-polynomial-bound-for-sparse-congruences-at-all-auxiliary-primes.md#the-real-covolume-and-the-local-factors) take $R=1$ and use $A$ itself for the shifts. By (4) the expected number of lost shifts at level $s$, summed over the pieces, is at most $2hsK/L$. Indeed for $`y\in F_{L-s}`$ the translate $y+sA$ crosses an interval boundary with probability at most $sN/\lceil LN/h\rceil$. Only the diameter of $A$ enters here, even for very large $`g_i`$.

The [real covolume bound (6)](a-polynomial-bound-for-sparse-congruences-at-all-auxiliary-primes.md#short-intervals-in-a-large-sumset) gives $`\ln J_E\gg\theta_L(K_E-r_E)`$ for the lattice of integral relations on each piece. In that proof choose the exponent vectors from $[-La,La]^h$ using (3). The compression theorem allows signed digits and arbitrary integral generators, and $`h\ln(2hLa+\ln(2K))\ll B_L`$.

Sum the determinant inequality over the pieces and average. Convexity of the positive part and $\max E-\min E\le LN/h$ give, for an absolute $c>0$,

~~~math
    c\theta_L(X-1)+\sum_\ell\ln\ell\sum_{s=1}^L
                       (\eta_\ell-2hsX/L)_+
                      \le B_L/2+(L/h)NH/d.                           \tag{5}
~~~

Let $W$ be the minimum on the right of (1), and suppose $W>0$. Put $\tau=(\ln(2V)/V)^3$ and choose

~~~math
             L=\left\lceil C h V^2/(\tau W)\right\rceil,\qquad
                                   D=1+\ln C .
~~~

Then $W\ge(\ln 2)/V^2$ by $\eta\ge1/V$. Thus $`V\le B_L\ll_\epsilon DV`$ and $`\theta_L\gg_\epsilon\tau/D^3`$. If $`(L/h)NH/d<V`$, then (5) gives $`X\ll_\epsilon D^4 V/\tau`$. Consequently $`\delta=2hX/L\ll_\epsilon D^4 W/(CV)\le\eta/4`$ for large $C$ depending only on $\epsilon$. Taking the first $`\lfloor\eta_\ell/(2\delta)\rfloor`$ terms for each $`\eta_\ell\ge\eta`$ in (5) gives a contribution at least $`W/(8\delta)\gg_\epsilon CV/D^4`$. All these terms fit since $\delta L\ge2$. This contradicts the upper bound $`O_\epsilon(DV)`$ for sufficiently large $C$. Therefore $`NH/d\ge hV/L\gg_\epsilon\tau W/V`$, as claimed.

## Complex coefficients and partial lists of conjugates

If a nonzero complex polynomial supported on $A$ vanishes at a fraction at least $\eta\ge 1/V$ of the conjugates of $\alpha$, then

~~~math
                        NH/d\gg_\epsilon\eta\tau.                     \tag{6}
~~~

Indeed take any $`r_E`$ independent rows of the matrix of conjugate powers on a piece $E$. Each row corresponding to a zero annihilates every coefficient column of a shift of the polynomial by $y$ with $y+A\subseteq E$. These columns are independent by polynomial multiplication, so at most $`b_E(1)`$ of the rows can be zeros. The same count holds for every Galois translate of the independent list, keeping the complex polynomial fixed. Transitivity gives $`r_E\eta\le b_E(1)`$ by averaging. Summing and averaging over the partitions yields $\eta\le2hX/L$. Take $L=\lceil ChV/(\eta\tau)\rceil$. The same bound $`X\ll_\epsilon D^4 V/\tau`$ under $`(L/h)NH/d<V`$ contradicts this last inequality for $C$ sufficiently large. This proves (6).

## What an integer jump requires in the prime cycle

Here is a formulation entirely in terms of binary words. At an $n$-bit prime $p$, take $x$ of order at least $n$. Write $`D_m`$ for the matrix of differences of binary words of length $m$ having the same reading at $x$, and $`R_m`$ for its nullity over $`\mathbb F_p`$. Put $`u=\lfloor\log_2\log_2 n\rfloor`$ and keep inputs with $`R_u<u`$. Suppose

~~~math
            R_{tn}=R_u=d,\qquad t\ge 300\text{ an integer}.
~~~

Form the integer lattice $`D=\mathbb Z^n\cap\mathop{\rm rowspan}_{\mathbb Q} D_n`$. A labeling modulo $q\ge2$ is a vector in $(\mathbb Z/q)^n$ annihilated by every element of $D$. Saturation includes every integral consequence of the rational row space, even when reduction of the listed rows alone would lose rank.

**Independence of blocks.** Fix $C\ge 1$. For all sufficiently large $n$ the values of a uniformly random labeling on any set $I$ of positions of span at most $Cd$ are jointly independent and uniform modulo **every** $q\ge2$ if $I$ is covered by $b$ translates of a common progression of $w$ sites and

~~~math
              b\ln(2b)+\ln(2w)
                    \le c_C t^{1/4}(\ln(2t))^{3/4}.                 \tag{7}
~~~

Here $`c_C>0`$ is sufficiently small. At $q=p$ one can replace the right side by $`c_C t^{1/3}\ln(2t)`$. Thus at growing $t$ one can prescribe arbitrary labels even on a growing number of exponentially long blocks, with the exponential taken in the right side of (7).

To prove it, the [integer threshold theorem and the upper direction of its proof](the-integer-part-of-the-last-constant-nullity-length.md#proof-of-the-integer-equality) give a unit with minimal polynomial $P$ of degree $d$, $H\le(\ln 2)/t$, dividing every row of $`D_n`$. The rational rank of $`D_n`$ is at least its rank $n-d$ modulo $p$. Hence $D$ consists of all fitting integral multiples of $P$ by dimension and monic division. It follows that the quotient $\mathbb Z^n/D$ identifies with $\mathbb Z[\alpha]$, taking a site $i$ to $\alpha^i$.

If the selected powers are dependent modulo some prime $\ell$, a nonzero multiple of $\bar P$ is supported in $I$. By (2),

~~~math
           (\ln 2)/t\ge H\gg_C (\ln(2B))^3/B^4,\qquad
                             B=b\ln(2b)+\ln(2w).
~~~

This contradicts (7) for small $`c_C`$, by monotonicity for $B\ge 3$ and adjustment for bounded $B$. Thus the selected columns extend to a basis of the free integral quotient by Smith normal form. A uniform homomorphism from this quotient to $\mathbb Z/q$ takes independent uniform values on them, which proves the assertion for every modulus. For $q=p$ it suffices to check independence at $p$ alone. The proof of (2) with $\ell=p$ then gains a factor $B$ from (1) since $\ln p$ exceeds the chosen $V$ in the asserted range by the [upper bound on the number of blocks](the-integer-part-of-the-last-constant-nullity-length.md#the-finite-statistic). This gives the larger threshold.

There is also a version without a progression cover. Put $`V=c_{C,\epsilon}t^{1/4}(\ln(2t))^{3/4}`$ for a sufficiently small constant and $m=\lceil V^{1+\epsilon}\rceil$. For large $t$, any failure of independence at any modulus within span $Cd$ implies

~~~math
                             |mI|> e^V .                             \tag{8}
~~~

Indeed if independence holds at every prime, the integral basis argument gives it at every modulus. Apply (1) at a prime of failure, shifting $I$ to minimum zero. The case of a singleton is automatic since $\alpha$ is a unit.

## One obstruction per maximizing length would suffice

As in the [radial test](the-integer-part-of-the-last-constant-nullity-length.md#radial-samples-and-integer-jumps), let $`b_n`$ be the largest integer $t\ge300$ attained in the rank test above, with a floor of 300. Uniform exponential growth of the ordinary binary sums is equivalent to the following finite condition with one unknown constant.

> There is a fixed integer $K$ such that at arbitrarily large $n$ either $`b_n=300`$, or **some** input attaining $`t=b_n`$ has a set of at most $K$ positions of span at most $2d$ on which the binary labelings, taken modulo two, fail to realize all patterns.

Indeed, on taking $w=1$ and $b\le K$ in (7), this condition bounds $`b_n`$ along a subsequence, which suffices by eventual monotonicity. In the other direction, under uniform growth $`b_n`$ stabilizes by the integer threshold theorem. If it stabilizes above 300, choose a polynomial attaining that value at one sufficiently late prefix. Its native nullity condition persists at every later prefix. The [reverse direction of the same theorem](the-integer-part-of-the-last-constant-nullity-length.md#proof-of-the-integer-equality) supplies maximizing inputs of this **fixed** degree $d$ at all sufficiently large $n$. The first $d+1$ sites cannot realize all patterns since the quotient has rank $d$. Take $K=d+1$.

Equivalently in the displayed test one may ask for any modulus $q\ge2$, allowed to depend on the input. Inequality (7) still applies and the converse still uses $q=2$. The existence of such a fixed $K$ remains open.
