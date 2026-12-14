# How many prime-stride failures occur at the seven-term limit

Use the finite count $N_t(p)$ of multipliers from the [prime-average problem](a-prime-average-using-only-cardinalities-of-subset-sums.md). It requires strictly fewer than $e^{ta}$ binary sums at width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, order greater than $2(a-1)^2$, and a strict loss in the product of the class sumset sizes at every prime stride. Set
```math
 P(X,Y)=(1+X)(1+XY^2)+(1+X+X^2)Y,\qquad H=\ln M(P)=0.22748122\ldots .
```
Here $H$ is the torus average of $\ln|P|$. The polynomial occurs in the small-limit-point table of Boyd and Mossinghoff. An integer-arithmetic integral bound gives $H<\ln(157/125)$. [Boyd and Mossinghoff](https://doi.org/10.1080/10586458.2005.10128936) · [Integral and certificate](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md#the-share-of-the-measure-carried-by-one-factor)

Take the uniform mean over $X<p\le2X$ and put $A=\lfloor\log_2\lceil\log_2 X\rceil\rfloor$. There is an absolute $\delta_0>0$ such that for all sufficiently large $X$ and every $0\le\delta\le\delta_0$,
```math
 \mathbb E_X N_{H-\delta}(p)\ \gg \min\!\left\{\delta^{-4/3},\ (A/\ln A)^{4/5}\right\}.                 \tag{1}
```
The first entry is infinity at zero. For every fixed $H<t<\ln2$ the stronger lower bound $\mathbb E_X N_t(p)\gg_t(A/\ln A)^2$ holds. In particular the endpoint $t=H$ itself fails the bounded-average test. For fixed sufficiently small $\delta>0$, (1) gives at least order $\delta^{-4/3}$ distinct spacing-one source polynomials with limiting binary rate strictly below $H-\delta$. Boundedness at some smaller fixed positive rate remains open.

## Two independent integer exponents

For coprime positive odd $u,v$ take the seven-term polynomial $P(T^u,T^v)$. Use $D\le v\le2D$ and $u/v$ in a fixed short closed interval $I$ of positive length just below one. There are absolute constants $c_1,c_2>0$ such that, at every sufficiently large $D$, at least $c_1D^2$ of these pairs satisfy
```math
  0<\ln M(P(T^u,T^v))\le H-c_2 D^{-3/2}.                         \tag{2}
```

Here is the phase and the counting argument. On the torus, up to a monomial, $P$ becomes $1+2\cos x+2\cos y+2\cos(x+y)$. Write $f$ for its log absolute value, with Fourier coefficients normalized by Haar probability. Its zero curve near $(b,-b)$, $b=\arccos(-3/4)$, has a real graph $x=s(y)$ with $s'(-b)=1$ and $s''(-b)=-5/(2\sin b)$. For $r$ near one let $y_r$ solve $s'(y_r)=r$ on this graph and put $\phi(r)=s(y_r)-r y_r$, $\beta_r=|s''(y_r)|$. The stationary-phase estimate for this curve, with its uniform error on a neighborhood of one, gives
```math
 \widehat f(-kv,ku)
 =-\frac{\cos(kv\phi(u/v)-\pi/4)}{\sqrt{2\pi\beta_{u/v}}\,(kv)^{3/2}}
     +O((kv)^{-2}),\qquad k\ge1 .
```
The coefficient calculation uses the slope $r$ as a real parameter. The only two stationary points continue from $(b,-b)$ and its negative. On the remaining arcs the integration-by-parts remainder is uniform on a sufficiently small fixed $I$. This is the same coefficient estimate used for consecutive exponents in the earlier proof. [Fourier coefficient calculation and uniform stationary-phase remainder](../2026-12-12/how-many-components-one-collision-pattern-forces-below-boyds-exponent.md#the-oscillating-specialization)

The difference of the specialized measure from $H$ is twice the sum of these coefficients over $k\ge1$. Indeed, average $f(u\theta,v\theta+w)$ over $\theta$. The slice is continuous in $w$ by the one-variable root formula, since the leading coefficient has modulus one for every $w$. Its nonconstant Fourier modes occur at integer multiples of $u$, by coprimality. Fubini gives the coefficients above and their conjugates, and absolute summability allows evaluation at $w=0$. Hence with $L(z)=\sum_{k\ge1}k^{-3/2}\cos(kz-\pi/4)$ the discrepancy is
```math
 -\sqrt{2/(\pi\beta_{u/v})}\ v^{-3/2}L(v\phi(u/v))+O(v^{-2}).
```
In particular it is uniformly $O(D^{-3/2})$. On a fixed open arc about zero, $L$ exceeds a positive constant because $L(0)=\zeta(3/2)/\sqrt2$.

The angles $v\phi(u/v)$ equidistribute modulo $2\pi$ on the indicated primitive odd pairs. Indeed $\phi'=-y_r$ and $\phi''=-1/s''(y_r)$ is bounded above and below by positive constants. For any fixed nonzero Fourier frequency, first impose divisibility of $u,v$ by a fixed odd $d$ as part of Möbius inversion. With $v$ fixed, sum over an arithmetic progression in $u$ of step $2d$. As a function of the progression index the second derivative of the phase has absolute value comparable to $d^2/D$, with constants allowed to depend on the frequency. The second derivative estimate bounds this inner sum by $O_d(\sqrt D)$, and summation in $v$ gives $O_d(D^{3/2})$. Terms with $d>M$ in Möbius inversion cost at most $\sum_{M<d\le2D}(2D/d+1)^2=O(D^2/M+D\ln D)$. Divide by $D^2$, first send $D$ and then $M$ to infinity. The zero frequency gives the area of the region times $\tfrac14\prod_{q>2}(1-q^{-2})>0$, where the product is over primes. The Fourier criterion for equidistribution proves (2). [Van der Corput's second derivative estimate](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

## Every selected factor already mixes the strides

Choose any nontorsion irreducible factor for each pair in (2). Such a factor exists by positivity of the measure. It has degree at most $8D$, constant term one in absolute value and logarithmic measure at most the right side of (2). At its root $z$, the seven positive terms give a signed return. If all its minimal zero subwords lie in individual classes at a prime stride $\ell$, its sum in each class is zero. For $\ell\ge3$ the middle three exponents $v,u+v,2u+v$ give three different classes if $\ell\nmid u$. If $\ell\mid u$, the occupied classes include $0,v,2v$, again distinct. A nontorsion power list cannot have a one- or two-term signed return. Three nonempty vanishing classes would therefore need at least nine terms. At stride two the even part of the seven-term word is $1+T^{u+v}+T^{2(u+v)}$, whose zeros are roots of unity. Thus every prime stride has a mixed minimal return already on this host. [Seven-term stride test and the modular reductions](how-many-slow-sources-can-share-their-reductions-at-small-primes.md)

At least $c_3D^2$ different conjugacy classes occur. In fact only boundedly many coprime pairs in this construction can belong to the same Galois orbit of rational multiplicative lines. The point $(z^u,z^v)$ lies on the fixed irreducible curve $P=0$. After conjugating a chosen root onto one such line, all possible points lie in the division group of a rank-two subgroup of the torus. Evertse's uniform theorem bounds their number since $P=0$ contains no positive-dimensional translate of a subtorus. Each point determines the slope $u/v$ from its power relations. This argument applies to any choice of nontorsion factor. [Verification for this curve](../../research/lehmer-mahler-measure/the-mean-small-binary-support-count-at-boyds-limit-point.md#quadratically-many-multiplicative-lines-of-bounded-degree) · [Evertse, Corollary 1.4](https://pub.math.leidenuniv.nl/~evertsejh/00-torus.pdf#page=4)

## The finite-width margin

Set $D$ to the integer part of a sufficiently small absolute constant times $\min(\delta^{-2/3},(A/\ln A)^{2/5})$. Choose $\delta_0$ small enough for (2). For $a=A$ or $A+1$ the conjugate-box bound at any selected root gives
```math
       \ln Y_a(z)\le a(H-c_2D^{-3/2})+8D\ln(6a)< a(H-\delta).
```
Indeed both $\delta$ and $8D\ln(6a)/a$ can be made at most $c_2D^{-3/2}/3$ by the choice of the absolute constant. The degree of the seven-term word is at most $8D<a$, so its stride witnesses all fit in the actual prefix. At fixed $t>H$ take $D$ the integer part of $c_t A/\ln A$ for sufficiently small $c_t>0$ instead. The packing loss per site is then less than $(t-H)/2$ for large $A$.

At any prime of reduction all the native binary equalities persist. Every signed subreturn of width $a$ also lifts, since a nonzero resultant with a selected factor of degree $d$ has magnitude at most $a^d\exp(aH)<p$. The nonzero resultants against $T^j-1$ for $j\le2(a-1)^2$ have magnitude at most $2^d\exp(2a^2 H)<p$. Pairwise resultants are nonzero and smaller than $p$ as well, since each logarithm is $O(D^2)$ by the bounded moduli of the roots. Thus all distinct scalar roots of the selected factors pass and are counted separately.

Each selected factor has prime mean root count $1+o(1)$ uniformly. The uniform effective Frobenius estimate for the short prefix applies to all bounded-measure monic irreducibles of degree at most $c A/\ln A$ for any fixed $c<(\ln2)/3$. Its proof uses the degree factorial and the polynomial discriminant bound; choose $8c_t<c$ in the fixed-$`t`$ case. Summing over the chosen factors proves (1) and the asserted stronger bound above the endpoint. [Uniform prime estimates for factors of bounded measure](the-prime-mean-near-the-plastic-subset-sum-cutoff.md#uniform-transfer-and-prime-means)

## How often many of the roots occur at the same prime

With $D$ chosen as above, a proportion at least $c/(\ln(2D))^{26}$ of the primes in the same dyad have at least $cD^2$ counted multipliers. In the case of fixed $t>H$, take the constant $c_t$ smaller if necessary. The constants are independent of the dyad.

Choose one factor on each of the distinct Galois orbits of rational multiplicative lines furnished above, and write $R_i(p)$ for its number of roots modulo $p$ and $d_i$ for its degree. There are $K\asymp D^2$ choices. For $i\ne j$ every pair of roots is multiplicatively independent. Each orbit of ordered pairs has size $u=[\mathbb Q(\alpha_i,\alpha_j):\mathbb Q]\le d_i d_j$. Pontreau's two-height inequality gives
```math
  \frac{H^2}{d_i d_j}\ge h(\alpha_i)h(\alpha_j)
     \gg\frac{1}{u(\ln(3u))^{26}} .
```
Here $h$ is absolute logarithmic height. Thus the number of orbits is $O((\ln(2D))^{26})$. It equals the mean of the product of the two fixed-point counts in the joint Galois group. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) · [Orbit count for pairs](../2026-12-11/how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#the-density-from-pairs-of-conjugates)

This mean transfers uniformly to the dyad with additive error $o(1)$. Apply the same effective estimate to the splitting field of the product of the two polynomials. Their product is squarefree of degree at most $16D$ and logarithmic measure at most $2H$. Its discriminant therefore satisfies the same Vandermonde bound as above with these parameters. The weighted class function is at most $(8D)^2$, a polynomial factor absorbed by the exponential remainder. Choose $16c_t<(\ln2)/3$ above the endpoint. At and below the endpoint $D=o(A/\ln A)$ already suffices.

Put $R=\sum_i R_i$. Distinct factors have disjoint scalar roots here, so $R\le N_{H-\delta}$ in (1), or $R\le N_t$ in the fixed-$`t`$ case. The first moment is $(1+o(1))K$. For the diagonal use $R_i^2\le d_iR_i$. The second moment is therefore $O(KD+K^2(\ln(2D))^{26})$. Cauchy–Schwarz applied on the event $R\ge\mathbb E_X R/2$ gives the claimed proportion.
