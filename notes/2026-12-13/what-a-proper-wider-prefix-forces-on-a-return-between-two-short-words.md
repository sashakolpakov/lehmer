# What a proper wider prefix forces on a return between two short words

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$. Write $Y_n(x)$ for the number of sums with coefficients zero or one on its first $n$ powers. A cap $b$ is proper through width $m$ at $y$ if all $(b+1)^m$ sums with digits in $[0,b]$ on its first $m$ powers are distinct. Equivalently no nonzero integer polynomial of degree below $m$ and coefficient height at most $b$ vanishes at $y$ modulo $p$.

Suppose that at one tested stride $u\ge1$, the cap is proper at $y=x^u$. Take nonzero polynomials $A,B\in\mathbb Z[T]$ of degrees at most $r$ and a relation

```math
                  x^R A(y)=B(y),\qquad R\in\mathbb Z .
```

Put $`K=\|A\|_1+\|B\|_1`$. Assume $2r<m$ and the nonzero Laurent polynomial

```math
                 D(T)=A(T)A(T^{-1})-B(T)B(T^{-1})
```

has coefficient height at most $b$. The height condition holds whenever $b\ge K^2$. At every sufficiently large prime, uniformly over all orders, the **original consecutive binary support** satisfies

```math
     \ln Y_n(x)\gg\frac{n}{1+\ln K+(|R|+ur)/n}.                         \tag{1}
```

In particular a polynomial of bounded coefficient sum expressing one power $x^R=f(x^u)$ forces $Y_n(x)\ge p^c$ whenever $|R|+u\deg f=O(n)$, $2\deg f<m$, the cap tends to infinity, and $f$ is different from a signed monomial. For example the criterion applies to $x^R=1+x^{uj}$ throughout $2j<m$, including growing $j$. The conditions concern observable modular word equalities, and neither the size nor the existence of an annular set of frequencies enters (1).

## How the digit test separates the two orientations of the relation

Properness gives $D(y)\ne0$, since $T^rD$ has degree at most $2r$. If the relation also held at $x^{-1}$, multiplying the two identities would give $A(y)A(y^{-1})=B(y)B(y^{-1})$. Thus this return distinguishes $x$ from its inverse, even when the two multisets of individual exponents are long distances apart.

Put $S=\ln Y_n(x)$. When $S/n$ is sufficiently small the measured-rank construction provides a monic irreducible unit polynomial $P$ vanishing at $x$, of degree $d\ll S$ and log Mahler measure $H\ll S/n$. This version allows cyclotomic factors. The lattice construction and the mask estimate giving native rank at most three times the modular rank precede the exclusion by order. A marked cyclotomic factor already has $H=0$. The binary rank is at most $S/\ln 2$. Shrinking the fixed small-support cutoff, a root $\alpha$ of $P$ is conjugate to $\alpha^{-1}$, by Smyth's lower bound for a nonreciprocal unit. [Measured-rank source at every order](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) · [Nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

Multiply the Laurent polynomial $T^R A(T^u)-B(T^u)$ by a suitable power of $T$ to obtain a polynomial $F$ of degree at most $|R|+ur$ and coefficient sum at most $K$. If $F(\alpha)=0$, its conjugate at $\alpha^{-1}$ also vanishes, and reduction gives both orientations at $x$, contradicting $D(y)\ne0$. Thus $N(F(\alpha))$ is a nonzero integer divisible by $p$. At each embedding bound $|F(\lambda)|$ by $K\max(1,|\lambda|)^{|R|+ur}$. This gives $\ln p\le d\ln K+(|R|+ur)H$ and proves (1). If $S/n$ is above the fixed cutoff, (1) follows directly. The proof also works by directly testing $D(y)\ne0$ without the wider alphabet.

In fact the largest fair binary atom has negative logarithm $E$ with

```math
 \frac E n \gg \min\left\{\frac{n}{n+|R|+ur},
                           \frac{\ln(2+\ln K)}{\ln(2K)}\right\} .
```

The source obtained from the observed largest atom satisfies $H\ll E/n$ and $d\ll E/\ln(2+n/E)$ at every order, including cyclotomic sources. For small $E/n$ it is reciprocal. Substitution in the same norm inequality gives either $(E/n)(|R|+ur)/n\gg1$ or $(E/n)\ln K/\ln(2+n/E)\gg1$. Inverting the latter increasing function gives the displayed estimate. The same strengthening applies to the several-block test below with degree $k|R|+ur$. [Observed-atom degree bound and inversion](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

For fixed $K$ and $|R|+ur\le n^{O(1)}$, there is a stronger bound on a set of primes of relative density one. Binary exponentiation builds the orientation test with $O_K(\ln(2+|R|+ur))$ additions, subtractions and multiplications. The arithmetic separation theorem gives $Y_n(x)\ge2^{s_{\rm nr} n}$ simultaneously for these tests, where $s_{\rm nr}\ge0.40361289$. [Separation by short arithmetic expressions](when-an-arithmetic-expression-separates-a-power-from-its-inverse.md)

## A test for several short coefficient blocks

Let $F(V,T)$ be an integer polynomial with degrees $k\ge1$ and $r\ge0$ in $V$ and $T$ respectively, and coefficient sum $`K=\|F\|_1`$. Put $F^\dagger(V,T)=V^k T^r F(V^{-1},T^{-1})$. Suppose

```math
 F(x^R,x^u)=0,\qquad G(T)=\mathop{\mathrm{Res}}_V(F,F^\dagger)\ne0,
 \qquad 2kr\lt m,\qquad K^{2k}\le b .
```

Then (1) holds with $|R|+ur$ replaced by $k|R|+ur$. Indeed $G$ has degree at most $2kr$. At each point of the unit circle the Euclidean length of each row in its Sylvester determinant is at most $K$, because the sum of the absolute values of the coefficients in either specialized polynomial is at most $K$. By Hadamard, $|G|\le K^{2k}$ there, so the same bounds every integer coefficient of $G$. Properness now gives $G(x^u)\ne0$. If the modular return held at both $x$ and $x^{-1}$, then $x^R$ would be a common root of the two specialized polynomials at $T=x^u$, making the resultant vanish. This argument remains valid when the specialization lowers a degree. Thus $F(T^R,T^u)$ distinguishes the two orientations. After shifting away any negative exponent, its degree is at most $k|R|+ur$ and its coefficient sum is at most $K$, so the same norm proof applies. This criterion allows, for example, a quadratic relation in $x^R$ whose three coefficient polynomials are supported on the shorter stride. It uses only their resultant against reversal.

## The equality case for the two autocorrelations

Remove monomial factors and the polynomial gcd of $A,B$ over $\mathbb Q$. For the remaining coprime polynomials $U,V$ with nonzero constant terms, equality of the Laurent autocorrelations persists. Their degrees are then equal, because the highest Laurent exponent of $U(T)U(T^{-1})$ is exactly $\deg U$. Write $`U^*(T)=T^{\deg U}U(T^{-1})`$ and likewise for $V$. The identity $`UU^*=VV^*`$ and coprimality imply $`U\mid V^*`$. Equality of degrees and substitution back into the identity give $`V=\pm U^*`$. Conversely these pairs do have equal autocorrelations, including after reinsertion of a common factor and arbitrary monomial shifts. For fixed $K$ and large $b,p$, properness also guarantees that the original nonzero endpoint polynomials have nonzero evaluations at $y$, so cancelling a primitive common factor is legitimate there. The autocorrelation test leaves precisely these reciprocal endpoint pairs after cancellation. The following estimate also handles them when the endpoints are fixed.

## Every fixed pair of endpoints gives growth without a digit test

Fix nonzero $A,B\in\mathbb Z[T]$. Write $q$ for the order of $x$. At every sufficiently large prime, if $x^R A(x)=B(x)$ and $T^R A(T)-B(T)$ is not identically zero as a Laurent polynomial, then

```math
             \ln Y_n(x)\gg_{A,B}\min\{q,\ n/(1+|R|/n)\}.                \tag{2}
```

In particular every such return with $|R|=O(n)$ and $q\ge\epsilon n$ gives a positive original exponent, including returns with reciprocal endpoints. This bound does not require any wider-digit injectivity. It also applies at a fixed stride $u$ by replacing $A(T),B(T)$ by $A(T^u),B(T^u)$.

First there is a constant $h_{A,B}>0$ such that every reciprocal nontorsion algebraic unit $\alpha$ satisfying any of these nonidentity relations has $\ln M(\alpha)\ge h_{A,B}$. A root of the common polynomial gcd is among a fixed finite set. Otherwise cancel the gcd and remove monomials, shifting $R$ to an integer $s$, to obtain $\alpha^s U(\alpha)=V(\alpha)$ with $U,V$ coprime and having nonzero constant terms. Since $\alpha^{-1}$ is a conjugate, $U(\alpha)U(\alpha^{-1})=V(\alpha)V(\alpha^{-1})$. If the two Laurent polynomials differ, this again puts $\alpha$ in a fixed finite set.

In the other case $`V=\pm U^*`$ by the preceding section. The polynomials $`U,U^*`$ are coprime. Since $U$ has real coefficients, a zero on the unit circle would also be a zero of $`U^*`$, so both are free of zeros on some closed annulus $e^{-\delta}\le |z|\le e^\delta$ with $\delta>0$. The rational function $J=V/U$ satisfies $|J|=1$ on the circle. Take $L$ to be the maximum of $|zJ'(z)/J(z)|$ on this annulus. Integration along each radius gives

```math
                     |\ln|J(z)||\le L |\ln|z|| .
```

If $H=\ln M(\alpha)<\delta$ then every conjugate $\lambda$ is inside the annulus. In fact $|\ln|\lambda||\le H$ for a unit, since the sums of the positive and negative parts of the conjugate logarithms agree. A nontorsion algebraic unit has a conjugate with $|\lambda|\ne1$. From $\lambda^s=J(\lambda)$ at this conjugate we get $|s|\le L$. The finitely many nonzero Laurent polynomials for these integers $s$ have only finitely many nontorsion roots. Their positive log measures and the preceding finite sets prove the asserted fixed minimum. This radial estimate treats each irreducible factor separately. [Classical root behavior of Salem–Boyd sequences](https://www.math.fsu.edu/~hironaka/papers/SalemBoyd.pdf#page=8)

For example take $U=T-2$, $V=1-2T$. On $3/4\le |z|\le4/3$ the logarithmic derivative bound is at most $(4/3)(4+3/2)=22/3$. Thus for $R\ge8$ every reciprocal nontorsion unit factor of $T^R(T-2)-(1-2T)$ has Mahler measure at least $4/3$. There is a nontorsion unit root for every $R\ge4$. The polynomial is monic with constant term $-1$, vanishes at one with derivative $3-R<0$, and is positive at two. Each fixed root in $(1,2)$ therefore gives infinitely many scalar reductions of order exceeding $\ln p$ by the prime norm count and positive-density splitting. Letting $p$ grow after choosing each $R$ also gives examples with $R\to\infty$. [High-order reductions of a fixed unit](when-a-shrinking-annulus-contains-only-the-constant-character-at-a-slow-power-list.md#choosing-all-the-radicals-on-the-same-primes)

To deduce (2), at small $S/n$ take the measured source as before. If $q\le K_0 S$ for a sufficiently large absolute $K_0$, then $S\gg q$. Otherwise the measured source can be chosen nontorsion by the order bound in the rank theorem. Shrink the cutoff again so $H<h_{A,B}$ and the source is reciprocal. The modular relation cannot hold at that source, so its nonzero integer norm is divisible by $p$. The same estimate as in (1) gives $S\gg_{A,B} n/(1+|R|/n)$. Together the alternatives give (2). The largest-atom exponent $E$ satisfies the same lower bound. For the observed-atom source the cyclotomic alternative gives $E\gg\min(q,n)$ by its native prefix estimate. In the nontorsion case the native height bound and the same norm argument apply with $E$ in place of $S$. [Cyclotomic prefix estimate for the observed atom](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#separating-a-power-return)

There is a further use of the native fixed-end estimate at a moving stride. Suppose $S=o(n)$ at marks with $q\ge\epsilon n$, and let $\alpha$ be their measured nontorsion unit. Suppose $x^R A(x^u)=B(x^u)$ with $|R|+u\max(\deg A,\deg B)=O(n)$ and fixed coprime $A,B$. Exclude polynomial identities. The norm bound lifts the relation to $\alpha$. Put $e_u=[\mathbb Q(\alpha):\mathbb Q(\alpha^u)]$. Then

```math
                              u/e_u\longrightarrow\infty .
```

Indeed $A(\alpha^u)\ne0$ by coprimality, so $\alpha^R\in\mathbb Q(\alpha^u)$. For $g=\gcd(|R|,u)$, Bézout gives $\mathbb Q(\alpha^g)=\mathbb Q(\alpha^u)$ and $e_u\le g$. If $u/e_u$ stayed bounded on a subsequence, $u/g$ could take only finitely many values $v$. The reciprocal nontorsion unit $\beta=\alpha^g$ would have log measure $(g/e_u)H=o(1)$, by the degree and height formula for taking powers. It satisfies $\beta^{R/g}A(\beta^v)=B(\beta^v)$. The fixed-end estimate just proved for each of these finitely many endpoint pairs gives a contradiction.

## A fixed unitary matrix in place of a rational function

Let $U(T)$ be any fixed square matrix over $\mathbb Q(T)$ regular and unitary at every point of the complex unit circle. Suppose $U(x)$ is defined in the prime field and $x^R$ is an eigenvalue there. If $\det(T^R I-U(T))$ is not the zero rational function, then

```math
            \ln Y_n(x)\gg_U\min\{q,\ n/(1+|R|/n)\}.
```

In fact, $U$ and its inverse are regular on a fixed closed annulus around the circle. The bounded radial derivatives of their entries, and their unit operator norms on the circle, give a constant $L$ there for which

```math
 \max\{\|U(z)\|,\|U(z)^{-1}\|\}\le 1+L|\ln|z||\le e^{L|\ln|z||} .
```

Here the norm is the Euclidean operator norm. Every eigenvalue of $U(z)$ lies between the reciprocal of the inverse norm and the operator norm in absolute value. Thus at a point $z$ in the annulus with $|z|\ne1$, the equality $\det(z^R I-U(z))=0$ forces $|R|\le L$. Multiplying the characteristic polynomial $\det(VI-U(T))$ by an integer polynomial denominator gives a fixed $F(V,T)\in\mathbb Z[V,T]$. Any roots of its chosen denominator belong to a fixed finite set. The preceding annulus argument and the finitely many $R$ with $|R|\le L$ give a positive lower bound for the measure logarithm of every nontorsion algebraic unit at which $F(T^R,T)$ vanishes, whenever this Laurent polynomial is nonzero. Its coefficient sum is bounded uniformly and its span is at most $(\dim U)|R|+O_U(1)$. The proof of (2) now applies. For example, one may multiply a fixed rational orthogonal matrix by a diagonal matrix with entries $T$ and $(1-2T)/(T-2)$, obtaining a quadratic eigenvalue relation with nonconstant coefficients.

## The binary collision estimate provided by a single proper prefix

There is a weaker lower bound that needs no return or algebraic source. Assume only that the first $m$ consecutive powers of $x$ have a proper cap $b$. For any integer $1\le t\le\min(b,\lfloor n/m\rfloor)$, the collision probability of the fair binary word on the original $n$ positions is at most

```math
                         \left[4^{-t}\binom{2t}{t}\right]^m.             \tag{3}
```

Indeed let $\nu$ be the fair binary endpoint law on $m$ positions. For the first $mt$ positions the collision probability is the average of $\prod_{j<t}|\widehat\nu(hx^{jm})|^2$. Hölder and permutation of frequencies bound this by the average of $|\widehat\nu(h)|^{2t}$. The latter is the probability that two independent sums of $t$ copies of the original block law agree. Their per-site totals are independent binomial variables with parameters $t,1/2$. Properness makes equality equivalent to equality at each site. One site has coincidence probability $4^{-t}\binom{2t}{t}$. Adding further independent bits only decreases the collision probability. [Related Hölder estimates for consecutive binary positions](../../solved-conjectures/research/lehmer-mahler-measure/merging-congruent-power-relations-on-one-original-binary-word.md)

In particular for $b\to\infty$, $\ln b=o(n)$ and proper width $m\sim\ln p/\ln b$, taking $t=\lfloor n/m\rfloor$ gives

```math
               \frac{\ln Y_n(x)}{\ln p}
                   \ge (\tfrac12+o(1))\frac{\ln\ln b}{\ln b}.
```

The estimate is a direct consequence of the wider-prefix hypothesis even when every stride passes that test. Its right side still tends to zero.

## Constructing distinct binary words directly from a polynomial return

For one alignment of the two scales there is also a proof by constructing many distinct ordinary words. It uses the digit box and Fourier analysis of polynomials on the complex circle, with no algebraic lift. Suppose $b\to\infty$, $\ln b=o(n)$, $m\asymp n/\ln b$, and the cap $b$ is proper on the first $m$ powers of $x$. Suppose

```math
 x^R=f(x),\qquad m\le R\le C m,\qquad
 \deg f\le Cm/\ln b,\qquad \|f\|_1\le K ,
```

where $f$ is a nonzero integer polynomial other than a signed monomial and $C,K$ are fixed. Choose $w=\lfloor m/2\rfloor$ and $\tau=\sqrt{3/2}$. The portion $E$ of the unit circle on which $|f|\ge\tau$ has normalized length $\rho\ge1/(2K^2)$, by Parseval, $\sum |f_i|^2\ge2$ and the pointwise bound $|f|\le K$.

There is a list of at least $\exp(c_K w)$ binary polynomials of width $w$ such that the distances satisfy $`\|P-P'\|_{L^2(E)}\ge\sqrt{\rho w}/2`$ for distinct $P,P'$. Indeed the real Gram matrix $G$ of the first $w$ Fourier powers on $E$ is positive semidefinite with trace $\rho w$ and norm at most one, hence $`\|G\|_{\mathrm{HS}}^2\le\rho w`$. It is real because $E$ is conjugation invariant. For the difference $Z$ of two independent fair binary coefficient vectors, $\mathbb E[Z^tGZ]=\rho w/2$. Hanson–Wright bounds the probability of falling below $\rho w/4$ by $2\exp(-c\rho w)$. Taking $\exp(c_K w)$ independent samples and a union bound over pairs gives the list for large $w$. Also every binary difference has full-circle $L^2$ norm at most $\sqrt w$. [Rudelson and Vershynin, Theorem 1.1](https://public.websites.umich.edu/rudelson/papers/rv-Hanson-Wright.pdf#page=2)

Fix an integer $L$ with $1/(\tau^L-1)<\sqrt{\rho}/2$, uniformly using the lower bound for $\rho$. In the polynomial ring all the words $\sum_{j<s} f^{Lj}P_j$ are different as the $P_j$ vary independently over the list. Were two equal, divide their difference on $E$ by $`f^{Lj_*}`$ at the largest differing row $`j_*`$. The other rows have total $L^2(E)$ norm at most $\sqrt w/(\tau^L-1)$, too small to cancel that row difference.

Choose $s=\lfloor c_0\ln b\rfloor$ with a sufficiently small positive constant depending only on the displayed hypotheses. Each difference polynomial has degree at most $w-1+L(s-1)\deg f<m$. Its coefficient height is at most $\sum_{j<s}K^{Lj}\le b$, since each row difference has coefficients of modulus at most one. Properness therefore keeps all the constructed polynomials different at $x$. Their ordinary binary representatives occupy disjoint rows of width $w$ starting at the sites $LjR$; by decreasing $c_0$, all these sites are below $n$. This exhibits $\exp(c_K w s)\ge p^{c'}$ distinct original binary sums. For the remaining nonzero polynomials $f=\pm T^a$ the observable relation is just a multiplicative order constraint.
