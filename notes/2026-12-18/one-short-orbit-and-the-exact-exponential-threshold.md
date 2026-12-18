# One short orbit and the exact exponential threshold

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $[u]_p$ the integer representative in $(-p/2,p/2)$. Write
~~~math
         E_L(p,x,\xi)=\frac1{p^2}
             \sum_{j=0}^{L-1}[\xi x^j]_p^2,\qquad x,\xi\in\mathbb F_p^\times .
~~~
This is the squared length of **one** orbit of multiplication in the prime cycle, normalized by $p^2$.

**Finite implication.** Let $L\ge2\log_2 p$ be an integer, $`r=\mathop{\mathrm{ord}}_p(x)`$, and $b=\min(\varphi(r),L/2)$. Then
~~~math
   \boxed{\displaystyle
   E_L(p,x,\xi)\lt p^{-2/b}
       \quad\Longrightarrow\quad
       \text{there exists a nontorsion unit }\alpha
        \text{ with } M(\alpha)< p^{1/L}.}                              \tag{1}
~~~
The unit has degree less than $b$ and reduces to $x$ at this same prime. It can be extracted using the first linear dependence of the rows of a Hankel matrix. There is no asymptotic error in (1).

**Exact test.** Fix $1<\theta\le\sqrt2$ and put $L=\lceil\ln p/\ln\theta\rceil$. The following statements are equivalent.

1. Every nontorsion algebraic unit has Mahler measure at least $\theta$.
2. For every odd prime, every $x$ with $\varphi(r)\ge n$ and every $\xi\ne0$,
~~~math
                4\sum_{j=0}^{L-1}[\xi x^j]_p^2\ge p^2 .                \tag{2}
~~~
3. For every odd prime, every $x$ with $r\ge n$ and every $\xi\ne0$,
~~~math
               (2n)^4\sum_{j=0}^{L-1}[\xi x^j]_p^2\ge p^2 .            \tag{3}
~~~

In statements 2 and 3 it is enough for the converse to assume the inequality for every sufficiently large prime in a density-one set, only for $r>2n^2$.

In particular the [uniform exponential subset-sum question](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) is equivalent to the following problem about integer residues alone. Is there one fixed integer $K\ge2$ such that for every odd prime and every multiplier of order greater than $2n^2$, all nonzero starting points satisfy
~~~math
                 4\sum_{j=0}^{Kn-1}[\xi x^j]_p^2\ge p^2\ ?             \tag{4}
~~~
The same equivalence holds with the multiplier condition $\varphi(r)\ge n$. The original support question includes **all** $r\ge n$.

## A finite obstruction at four times the bit length

The [integer certificate and verifier](verify_one_short_orbit.py) give $p=2^{1279}-1$ and explicit $x,\xi$ with order of $x$ greater than $2\cdot1279^2$ and
~~~math
               0.002888\lt E_{5116}(p,x,\xi)<0.002889 .
~~~
Thus $K=4$ fails (4), and shorter lengths fail on the same orbit. Any successful integer $K$ is at least five. This is consistent with the degree-ten benchmark. The polynomial recovered from this orbit is
~~~math
                T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
~~~

The search used the first ten powers of a modular root of this polynomial. It looked for short vectors among integer lifts of scalar multiples of this vector, with the norm taken over all $5116$ terms of the recurrence. Verification does not require the search. Run `python3 verify_one_short_orbit.py` in the directory of this note. The verifier checks primality by the [Lucas–Lehmer test, Theorem 2.2](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/lucas-lehmer-test.pdf), rules out small orders by comparing two lists of powers, and reconstructs the orbit by modular multiplication. It checks the energy bounds, the nonzero ten-row Hankel minor and all windows of the displayed recurrence by integer arithmetic.

## A determinant from one orbit

Let $y_j=[\xi x^j]_p$ and $\delta=\sqrt{E_L(p,x,\xi)}$. For $1\le a\le L$ form
~~~math
       H_a=(y_{i+j})_{0\le i\lt a,\ 0\le j\le L-a}.
~~~
Over $\mathbb F_p$ every such matrix has rank one. Every nonzero minor of size $t$ is divisible by $p^{t-1}$, by subtracting multiples of one row modulo $p$. Every row has norm at most $p\delta$, so a rank $t$ over the rationals implies
~~~math
                      1\le p\delta^t .                                 \tag{5}
~~~

Assume $\delta<p^{-1/b}$. Then every rank is strictly below $b$. Let $a=t+1$ be the first row count with dependent rows. It exists because $H_L$ has one column, and $H_1$ is nonzero. In particular $H_t$ has rank $t<b\le L/2$.

The rank of $H_{t+1}$ is exactly $t$. Indeed as soon as the row kernel is nonzero its dimension increases by at least one at each subsequent step. Both zero paddings carry it into the next row kernel, and the shifted copy enlarges the span, by considering the last nonzero position. Thus from $t+1$ onward the ranks are nonincreasing. But $H_{L-t+1}$ is the transpose of $H_t$, so its rank is $t$. This proves the assertion.

Take a primitive integer generator $(f_0,\ldots,f_t)$ of the row kernel of $H_{t+1}$. Set $F(T)=\sum_{i=0}^t f_i T^i$. The first column shows $F(x)=0\bmod p$. Its reduction is nonzero by primitivity.

In the ambient space of dimension $L-t$, the orthogonal complement of the rows of $H_{t+1}$ has dimension $L-2t$. It is precisely the span of the coefficient vectors of
~~~math
                       F,TF,\ldots,T^{L-2t-1}F .
~~~
Indeed each pair of rows, one from the matrix and one from this list, has inner product equal to a recurrence equation from a column of $H_{t+1}$. The shifts are independent. They generate a saturated lattice, by Gauss's lemma, even if $f_0$ or $f_t$ vanishes. Write $V$ for their covolume. The integral points in their orthogonal complement also have covolume $V$, by completing the saturated lattice to a unimodular basis and dualizing its orthogonal projection.

Select $t$ independent rows of $H_{t+1}$. The gcd of their maximal minors is their index in the saturated row lattice, by Smith normal form. It is divisible by $p^{t-1}$. Thus the volume of those rows is at least $p^{t-1} V$. Hadamard gives
~~~math
                M(F)^{L-2t}\le V\le p\delta^t.                         \tag{6}
~~~
The first inequality follows by orthogonalizing the shifts in order. Each orthogonalized polynomial is $F$ times a real monic polynomial and has norm at least $M(F)$ by Jensen and Parseval.

As $\delta<p^{-1/b}\le p^{-2/L}$, (6) yields $M(F)<p^{1/L}\le\sqrt2$. Choose any primitive irreducible factor $P$ vanishing at $x$ modulo $p$. Its measure is at most $M(F)$ by multiplicativity and the unit lower bound for integer polynomials. Its leading and constant coefficients have magnitude one since $x\ne0$ and its measure is below two. If it were cyclotomic of conductor $l$, we would have $r\mid l$, hence $\deg P=\varphi(l)\ge\varphi(r)>t$, impossible. This proves (1).

More precisely, whenever the hypothesis of (1) holds, the same construction gives
~~~math
         (L-2t)\ln M(\alpha)+t\ln(1/\delta)\le\ln p,\qquad
                      \deg\alpha\le t\lt b.                              \tag{7}
~~~
The coefficient $2$ multiplying the rank in (7) comes from using the overlapping rows and their complementary recurrence. No choice of auxiliary lattice or a second orbit is needed.

## Thresholds and the converse

For (2) we have $b\ge\log_2 p$, so $\delta<1/2$ suffices. For (3) use
~~~math
           \frac r{\varphi(r)}
            =\prod_{\ell\mid r,\ \ell\ {\rm prime}}\frac{1+1/\ell}{1-1/\ell^2}
            \le2\sum_{d\mid r}1/d\le2(1+\ln r).
~~~
When $r\ge n$ we get $(\ln p)/\varphi(r)\le2(\ln 2)(1+\ln n)\le2\ln(2n)$ by monotonicity of $(1+\ln r)/r$. The other part of $(\ln p)/b$ is at most $\ln 2$. Thus $\delta<(2n)^{-2}$ suffices. Since $p^{1/L}\le\theta$, (1) proves both necessary bounds.

Conversely fix a nontorsion unit with monic minimal polynomial $P$ of degree $d$ and $H=\ln M(P)<\ln\theta$. At a positive proportion of primes in each sufficiently large dyad, $P$ has a root $x$ of order $r>2n^2$ by the [fixed-field count and order exclusion](abel-derivative-ratios-of-the-prime-average-by-rank.md#the-uniform-exponential-rate-of-the-coefficients). This implies $\varphi(r)\ge n$ from $\varphi(r)\ge\sqrt{r/2}$.

Let $A$ be the lattice of the first $L-d$ shifts of $P$ in $\mathbb Z^L$. It is saturated by monicity. Its covolume is at most
~~~math
                    L^{d/2}\exp((L-1)H).
~~~
For example, the complementary minors are those of the matrix evaluating at the $d$ roots, divided by its first Vandermonde minor up to sign. That minor has absolute value at least one by the discriminant and the corresponding shift minor is one. Cauchy–Binet and the row norms give the stated bound.

Let $\Lambda$ be the full kernel of evaluation at $x$ modulo $p$ in $\mathbb Z^L$. Its determinant is $p$, and its dual is
~~~math
          \Gamma=\mathbb Z^L+p^{-1}(1,x,\ldots,x^{L-1})\mathbb Z .
~~~
Here the coordinates use any integer lifts. Orthogonal projection of $\Lambda$ off $A$ has covolume $p/\det A$. Its dual $\Gamma\cap A^\perp$ therefore has rank $d$ and covolume $\det A/p$. Minkowski's theorem gives a nonzero vector of norm at most
~~~math
       2\sqrt d\,(\det A/p)^{1/d}
         \le 2\sqrt{dL}\exp\left(\frac{(L-1)H-\ln p}{d}\right).
~~~
This is exponentially small in $n$ since $P$ is fixed and $H<\ln\theta$. In particular it is less than $(2n)^{-2}$ for large $n$. The vector is nonintegral, so its residue class in $\Gamma/\mathbb Z^L$ gives some $\xi\ne0$. Centering can only decrease its norm. Both (2) and (3) fail.

A density-one restriction cannot omit these primes. This proves the equivalences. For (4), a gap permits any sufficiently large $K$ by (1). Conversely a unit of measure below $2^{1/K}$ gives the same exponentially small vector by taking $L=Kn$, since $n=\log_2 p+O(1)$. Thus (4) at one integer $K$ would imply the explicit gap $M(\alpha)\ge2^{1/K}$.

## An escape time with an exact limit

In each dyad $2^{n-1}<p\le2^n$ let $T_n$ be the longest integer length at which (2) fails for some $x$ of order above $2n^2$ and some $\xi\ne0$. Use zero if necessary. This is finite since each squared residue is at least one. If $`H_*`$ denotes the infimum of the log measures of nontorsion units, then
~~~math
                     \lim_{n\to\infty}\frac{T_n}{n}
                                  =\frac{\ln2}{H_*}.                  \tag{8}
~~~
The right side is infinite for $`H_*=0`$. Indeed fix any $0<H<\ln\sqrt2$. At lengths $\lceil\ln p/H\rceil$ the comparison holds for all primes when $`H\le H_*`$, and fails in every sufficiently late dyad when $`H>H_*`$. Use monotonicity in the length and $`H_*<\ln\sqrt2`$ from the polynomial $T^3-T-1$ to conclude.

The [pointwise spectral count](a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md) gives information on how many such frequencies occur. Here the presence or absence of a single nonzero frequency suffices. Boundedness of $T_n/n$ is open.

## A comparison at every bit length

Write $H_s$ for the least log measure of a nontorsion unit of degree at most $s$. Put $d=\lfloor n/(\ln n)^4\rfloor$. For all large $n$ we have
~~~math
         \left(1-O((\ln n)^{-3})\right)\frac{n\ln2}{H_d}
            \le T_n<\frac{n\ln2}{H_n}.                                 \tag{9}
~~~
The same bounds hold for the maximum length $S_n$ with any order $r\ge n$ and the smaller radius $\delta<(2n)^{-2}$ from (3). In particular both lengths are bounded above by
~~~math
              \left(\frac{4\ln2}9+o(1)\right)n
                           \left(\frac{\ln n}{\ln\ln n}\right)^3 .
~~~

For the upper bound use (1) with the maximizing length. Lengths below $2n$ already satisfy the bound, and otherwise (5) gives $t<n$ since $\delta<1/2$. Thus $H_n\le\ln M(\alpha)<\ln p/L$. Apply [Louboutin's lower bound as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2).

For the lower bound choose a polynomial attaining $H_d$, of degree $s\le d$. Since $s\ln(2s)=o(n)$, the [moving prime count](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound) gives a reduction in this dyad with $r>2n^2$. Use
~~~math
                L=\left\lfloor
                      \frac{n\ln2-Cn/(\ln n)^3}{H_d}\right\rfloor
~~~
for a large absolute constant $C$. Then $L=O(n(\ln n)^3)$, and the bound for the Minkowski vector above is less than $(2n)^{-2}$. Indeed
~~~math
        s\ln(2\sqrt{sL}\,(2n)^2)=O(n/(\ln n)^3)
                            <\ln p-(L-1)H_d
~~~
for $C$ sufficiently large. This gives the lower bound simultaneously for both maxima.

For complete periods and lower orders there is also a [stronger energy estimate from prime-order cosets](complete-periods-and-the-prime-coset-constraint.md). The [derivative test for an arbitrary collision](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md) recovers the same gap from the location of a first crossing in an average over these prime intervals.
