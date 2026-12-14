# Two explicit sets of positions for every large exponent gcd

Take the first $a$ powers of a nontorsion algebraic unit $\beta$. Say that positions are independent when all their binary subset sums are distinct. Let $L=\lfloor a/36\rfloor\ge1$. If the gcd of the positive exponents in the minimal polynomial of $\beta$ is at least $L$, one of the following two predetermined sets of $6L$ positions is independent:
```math
 I=\{0,\ldots,6L-1\},\qquad
 J=\bigcup_{j=0}^5\{7jL,\ldots,7jL+L-1\}.
```
At width 36 this covers every nontorsion unit, since every exponent gcd is at least one. Either the first six powers or the powers at positions $0,7,14,21,28,35$ give 64 distinct sums. At every width $36L$ the same construction keeps exactly a sixth of the list throughout the stated interval of gcd values. Every eligible prime-field input whose signed equalities lift to such a unit inherits the result. A collision-free input permits every position. [Transfer at the prescribed prime width](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

These two choices also give polynomial divisibility tests. Any binary divisor may be assigned to each set, since independence ensures there is no signed zero on it. In particular at $a=36L$ these choices have fixed mask density $1/6$ and their common exceptional polynomial has no irreducible factor with exponent gcd $h\ge L$. The uniform gap would follow from a bounded count at a single $h=o(a)$ at fixed positive density. [One-gcd criterion](counting-common-factors-with-one-prescribed-exponent-gcd.md)

## Separating powers in each residue class

More generally take any $h\ge L$ and put $\alpha=\beta^h$, $d=[\mathbb Q(\alpha):\mathbb Q]$ and $e=[\mathbb Q(\beta):\mathbb Q(\alpha)]\le h$. The degree of $\beta$ is $ed$. If its minimal polynomial is $P(T^h)$ for an irreducible $P$, then $e=h$ by the tower law. Conversely taking $h$ equal to the exponent gcd of the minimal polynomial always gives such a representation.

If $dh\ge6L$, the first set contains at least $(e/h)6L$ independent positions, since the first $ed$ powers are linearly independent over the rationals. Suppose $dh<6L$, so $d\le5$. In each residue class modulo $h$, a block of $J$ supplies at most one exponent. Two selected exponents in the same class have positive difference at least $6L+1$. Their exponents as powers of $\alpha$ thus differ by at least $d+1$.

For degrees $2\le d\le5$ there is a conjugate $z$ of $\alpha$ with $\max(|z|,|z|^{-1})^{d+1}\ge2$, as shown below. Within a residue class, the moduli of successive powers at this conjugate increase or decrease by at least a factor two. The largest exceeds the sum of the other finitely many moduli by the geometric series bound. Every class is therefore independent. The $h$ cyclic intervals of $e$ consecutive residue classes together cover each class exactly $e$ times. The powers of $\beta$ labeling one such interval are independent over $\mathbb Q(\alpha)$, including after a wrap since $\beta^h=\alpha$. Choosing the most populated interval retains at least $(e/h)6L$ independent positions. At $e=h$ the entire second set passes.

For a nonreciprocal irreducible polynomial, Smyth's theorem gives $M\ge\rho$, where $\rho^3=\rho+1$ and $\rho>1$. At most $\lfloor d/2\rfloor$ conjugates lie on the less populated of the two sides of the unit circle. The product of their moduli, inverted on the inside, equals $M$. The largest two-sided modulus is at least $\rho^{1/\lfloor d/2\rfloor}$. Since $\rho^3>2$ and $\rho^5=1+\rho+\rho^2>4$, this gives the claimed spacing for $2\le d\le5$. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

The remaining irreducible reciprocal polynomials have degree two or four. In degree two the integer $y=z+1/z$ has $|y|\ge3$ at a nontorsion unit, so the larger modulus exceeds two. In degree four write the polynomial as $T^2 f(T+1/T)$ for a monic irreducible quadratic $f\in\mathbb Z[Y]$. If every two-sided modulus were at most $\sqrt2$, both roots of $f$ would have imaginary part of magnitude at most $1/\sqrt2$ and real part of magnitude at most $3/\sqrt2$. Nonreal quadratic roots have imaginary part of magnitude at least $\sqrt3/2$ by the integral discriminant. Hence the roots of $f$ are real. At least one has absolute value greater than two by Kronecker's theorem. On replacing $Y$ by $-Y$ if necessary let this root exceed two. Then
```math
 0<|f(2)|\le(3/\sqrt2-2)(3/\sqrt2+2)=1/2,
```
contradicting integrality. This proves the spacing bound for reciprocal quartics.

At width 36 both alternatives can be necessary. At a root of $T^3-T-1$ the initial six powers contain a collision, while the six powers spaced by seven are independent. At a root of $T^{21}-T^7-1$ the initial six are independent and the powers spaced by seven contain the cubic collision. The following calculation counts all 64 ordinary binary sums by exact remainders.
```gp
num_sums(P,S)=#Set(vector(2^#S,b,sum(i=1,#S,bittest(b-1,i-1)*x^S[i])%P));
P=x^3-x-1; R=subst(P,x,x^7); initial=[0..5]; spaced=7*initial;
if(!polisirreducible(P)||!polisirreducible(R),error("marked factor"));
if(num_sums(P,initial)>=64||num_sums(P,spaced)!=64||num_sums(R,initial)!=64||num_sums(R,spaced)>=64,error("width 36"));
```

## The same construction at an arbitrary stride threshold

Choose any integer $1\le L\le a$, and let $B$ be the largest positive integer with $(4B^2-3B)L\le a$. Set $k=BL$. Use as the first mask the initial $k$ exponents and as the second the $B$ blocks of length $L$ starting at $j(L+4k)$ for $0\le j<B$. For every $h\ge L$ the same two masks give at least $(e/h)k$ independent positions in one of them. In particular a fully independent extension, $e=h$, retains the whole selected mask.

If $dh\ge k$ use the initial mask exactly as before. Otherwise two selected powers in one class of the second mask are separated in their $\alpha$-exponents by at least $4d$. Dimitrov's house bound gives a conjugate with modulus at least $2^{1/(4d)}$ (apply the small-root form to the reversed polynomial). The geometric series and residue-class arguments give the result in every degree. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

For $L=o(a)$ the number of predetermined positions obtained at full relative degree is $(1/2+o(1))\sqrt{aL}$. Thus the construction also excludes every exponent gcd at least $L$ at unbounded sublinear thresholds, with mask density tending to zero in that regime. Keeping a fixed density while excluding even one such gcd remains open.
