# The first two families of nearly minimal cyclic subset sums

Let $p$ be a prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Put $Y_t(x)$ for the number of distinct sums of subsets of the first $t$ powers, starting with $1$, and $Y_0=1$. Among nonzero polynomials $W$ with coefficients in $`\{-1,0,1\}`$, degree $m<a$ and $W(x^k)=0$ at a positive stride $k$ with $km\le\ln p/\ln a$, take the least $m$. Use $m=a$ if no such polynomial exists. For $2\le t\le a$ set

~~~math
 U_t(x)=(\ln\max(8,m))^3\,\frac{\ln(Y_t(x)/2)}{t-1}.
~~~

Let $\lambda$ and $\theta$ be the positive exterior roots of the following two polynomials, respectively.

~~~math
 L=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1,\qquad
 O=T^8-T^5-T^4-T^3+1 .
~~~

Their weighted rates are $C_{10}=(\ln10)^3\ln\lambda=1.982073\ldots$ and $C_8=(\ln8)^3\ln\theta=2.22416\ldots$. At every sufficiently large prime, if $U_t(x)\le2.23$ for even one prefix, there are a **unique** $`P\in\{L,O\}`$, exponent $e\ge1$ and sign $`\sigma\in\{1,-1\}`$ such that

~~~math
                 e\deg P\lt a,\qquad P(\sigma x^e)=0 .
~~~

For every eligible $x$ satisfying one of these equations, $m=\deg P$. Writing $u=\lambda$ or $\theta$ according to $P$, the entire word count at the original prime is given by

~~~math
  Y_j(x)=Y_{q+1}(u)^rY_q(u)^{e-r},\qquad j=eq+r,\quad 0\le r\lt e,\quad 0\le j\le a.       \tag{1}
~~~

This also decides exactly which of the detected multipliers pass the chosen threshold. The infimum in the limit over primes at width $a$ is $C_{10}$. Upon removing the explicit degree-ten family, the exact infimum in the limit is $C_8$. These two values persist on restriction to any prescribed set of primes of density one. [First weighted bound and prime-field lifting](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

## Which stable degrees can occur

If the ordinary width-$`a`$ row is injective, every $U_t$ is at least $(\ln8)^3\ln2>2.23$. Otherwise use the common lift $\beta$ from a monic irreducible factor of an ordinary signed collision. Its degree is strictly less than $a$. Ordinary binary equality partitions through width $a$ agree in both characteristics, as do all the tested signed returns at the specified strides. If $b$ denotes the least degree of any power of $\beta$, then $b\le m$. Taking the relative norm to a power field of degree $b$ gives a unit $\gamma$ of degree $b$ with $H=\ln M(\beta)=\ln M(\gamma)$. All positive powers of $\gamma$ have degree $b$. With $s(\beta)=\lim_j\ln Y_j(\beta)/j$ the shared-digit estimate gives $Y_t(x)\ge2\exp((t-1)s(\beta))$. [Proofs of the lift, stable norm and finite-prefix inequality](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero)

For $b\ge56$, the finite degree estimates give $(\ln b)^3s(\beta)>2.23$. In reciprocal degree $56\le b\le8192$, use the height bounds $h_b$ of the confluent determinant and check $(\ln b)^3(1-\exp(-2h_b))/2>2.40$ over the even degrees; the certificate below performs this comparison. In larger reciprocal degrees put $h=(\ln\ln b/\ln b)^3/4<0.02$ using Voutier. Since the binary rate is bounded below by $(1-e^{-2H})/2$, it is at least $h/(1+2h)$ here, and $(\ln\ln8192)^3/4.16>2.23$. A nonreciprocal stable polynomial has measure above $1.3$ by Smyth and then the binary rate exceeds $0.2$ by the atom estimate below. When $b\le55$ and $m\ge11$, the stable-degree binary theorem gives $(\ln11)^3s(\beta)\ge(\ln11)^3\ln\lambda>2.23$. [Confluent bounds](a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-bounds-in-degrees-at-least-56) · [Stable-degree bound and catalogue](a-56-position-collision-forces-sharp-binary-growth.md#binary-sums-at-bounded-stable-degree)

Two estimates handle $m\le10$. First, set $z=\sqrt{1-M^{-2}}$ and $`I(M)=z\mathop{\mathrm{arctanh}}z-\ln M`$, with $M=M(\beta)$. The binary atom bound gives $s(\beta)\ge I(M)$, where $I$ is increasing. Second, if $M\le B$, the one-step Gaussian collision bound yields

~~~math
     s(\beta)\ge\ln M-\ln\!\left(\frac{1+v}{1-v}\right),
                     \qquad v=\exp(-\pi^2/B^2).                         \tag{2}
~~~

Indeed apply the fair-digit bound (6) in the reference at one convolution and invert the collision probability. Its theta numerator is at most $1+2\sum_{j\ge1}v^j$ and its denominator is at least one. [Fair-digit Gaussian bound, equation (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums) · [Binary atom bound](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

If $M\ge1.355$, then $(\ln8)^3 I(1.355)>2.23$. For $1.3\le M\le1.355$ use (2) with $B=1.355$ and the lower endpoint in $\ln M$, again exceeding $2.23/(\ln8)^3$. When $b\le9$ and $M<1.3$ the stable norm is, up to conjugation and sign, the octic Salem root $\theta$. Its division line has $s(\beta)\ge\ln\theta$. Hence $m\ge9$ would give $(\ln9)^3s(\beta)>2.23$, and $b=m=8$ is necessary. When $b=10$, we already have $m=10$. For $1.21\le M\le1.3$ use (2) with $B=1.3$ to get $(\ln10)^3s(\beta)>2.23$. The exhaustive degree-ten census below $1.21$ leaves only $\lambda$ up to conjugation and sign. Both $\theta$ and $\lambda$ generate the positive real units on their respective rational multiplicative lines in their own fields. [Octic census and primitivity](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero) · [Degree-ten census](the-first-switch-in-the-degree-weighted-gram-determinant.md#the-two-small-degree-computations) · [Growth on Salem division lines](../../research/lehmer-mahler-measure/the-exact-binary-cutoff-on-a-salem-division-line.md)

## Which radicals the shortest signed return permits

In the two remaining cases let $u$ denote the exterior root of the stable norm, choosing a conjugation and a sign. Let $k$ attain the least degree $m$ in the tested strides. Then $\beta^k$ has degree exactly $b=m$ and its monic minimal polynomial has signed coefficients, since it divides the signed degree-$`m`$ return. Its field is $K=\mathbb Q(u)$. Indeed a common further power gives a subfield of $\mathbb Q(\beta^k)$ of stable degree $b$ and also generates the field of the stable norm. In the real embedding $\beta^k$ is a unit on the rational line of $u$, hence $\beta^k=\pm u^{\pm j}$ for an integer $j\ge1$. We may invert the base as both polynomials are reciprocal. With $E=\mathbb Q(\beta)$ and $e=[E:K]$, the power law for height gives $k=ej$. The coefficient norm of this signed minimal polynomial gives $u^j\le\sqrt{b+1}$, so $j\le7$ for $\lambda$ and $j\le4$ for $\theta$.

The largest absolute coefficients of the minimal polynomials of the successive powers are respectively $1,1,2,3,9,13,29$ for $\lambda$ and $1,2,5,9$ for $\theta$. All powers still generate their original field. Thus the only extra possibility is $\beta^{2e}=\pm\lambda^2$. A positive sign gives $\beta^e=\pm\lambda$. A negative sign would give $\beta^e=\pm i\lambda$. Put $F=K(i)$. For every odd prime $q$, the element $\pm i\lambda$ has no $`q`$th root in $F$. Taking the norm to $K$ would express $\lambda^2$ as a $`q`$th power of a positive unit on the primitive line. Nor is $\pm i\lambda$ a square in $F$. Equating parts in $(c+id)^2=\pm i\lambda$ with $c,d\in K$ would give $c=\pm d$ and $\lambda=2c^2$. Every place of $K$ over two is unramified since the discriminant of $L$ is odd, contradicting this equality of valuations. The exceptional elements $-4F^4$ are squares in $F$. Vahlen–Capelli therefore makes $T^e-(\pm i\lambda)$ irreducible over $F$. Since $F\subset E$, this would give $[E:K]=2e$. This proves $\beta^e=\pm u$ in both families, allowing conjugation and inversion. [Vahlen–Capelli, Theorem 8.2](https://arxiv.org/pdf/0904.3057#page=27)

Conversely, $T^e-(\pm u)$ is irreducible over $K$ for every $e$ by the same criterion. A prime power extraction contradicts positivity or primitivity in $K\subset\mathbb R$. If $\pm u=-4v^4$, positivity forces $u=(2v^2)^2$, also impossible. Thus $P(\pm T^e)$ is irreducible of degree $be$. At any residue root with $be<a$ it is a signed return within the original row. The common lift is a root of this very polynomial by division and irreducibility. Two different such polynomials are distinct monic irreducibles by their degree and occupied exponents (the exponent gcd of $P(\pm T^e)$ is $e$); hence at most one can occur at the marked root. Here stride $e$ is tested for all sufficiently large $p$ and produces $m=b$ because $b$ is the stable degree. Splitting the first $j$ powers by their exponents modulo $e$ yields (1), since $1,\ldots,\beta^{e-1}$ are a basis over $K$. Sign changes and inversion of $u$ preserve every finite word count by complementing alternate bits and reversing the digits, respectively.

## How often either family occurs

For any fixed $C_{10}<c<C_8$, the natural density of primes admitting an eligible $x$ with $U_a(x)\le c$ is $63/160$. For every $C_8<c\le2.23$, that density is $38839/61440$. Outside a set of primes of density zero, every visible root of $L$ or $O$ has order at least $n$, by the norm sieve through $n$ for the two fixed polynomials. At a root one can take $e=1$, and its normalized counts converge to the stated weighted rate. Conversely the classification forces a visible root of the corresponding polynomial. The finite-prefix bound $Y_j\ge2u^{j-1}$ and $m=\deg P$ put the entire octic family above every threshold $c<C_8$. This reduces both counts to the existence of a linear factor modulo $p$. [Norm sieve and sharp prime-field transfer](a-56-position-collision-forces-sharp-binary-growth.md#transfer-from-a-progression-of-powers-in-the-prime-field)

For $L$ the proportion of Galois elements fixing a root is $756/1920=63/160$. For $O$ the reciprocal trace quartic is $T^4-4T^2-T+1$. Its factorizations at $2,7$ have types $(4),(1,3)$ and give the full $S_4$ action on the pairs. Indeed the group order is divisible by twelve, and an index-two subgroup of $S_4$ is $A_4$, which has no four-cycle. At $821$ the octic type $(1,1,1,1,1,1,2)$ gives one pair flip. Its conjugates give all four independent flips. In the resulting group of order $384$, inclusion–exclusion on the four possible fixed unflipped pairs gives probability $\sum_{j=0}^4(-1)^j/(2^j j!)=233/384$ of missing every root. The two polynomial discriminants are $36497^2$ and $-3\cdot19^2\cdot103^2$. Their splitting fields consequently have intersection unramified at every finite prime and hence equal to $\mathbb Q$ by Minkowski's discriminant bound. Chebotarev now gives $1-(97/160)(233/384)=38839/61440$ for the union. In particular the second constant is attained even on the primes missing every root of $L$. [Degree-ten Galois action and fixed-point count](../2026-12-11/the-first-five-powers-of-a-lehmer-root-at-a-density-of-primes.md)

At fixed $p$, (1) gives an exact count in this range. For each permitted $P,e$, test (1) against the threshold and count the solutions to $x^e=y$ for the signed visible roots $y$. Before the order filter, each contributes $\gcd(e,p-1)$ if $y^{(p-1)/\gcd(e,p-1)}=1$ and zero otherwise. Distinct entries cannot count the same eligible $x$ by uniqueness. Along a sequence of radicals in either family, the full-width weighted count tends to its family's minimum exactly when $e=o(a)$. Sufficiency follows from (1) and the fixed-root limiting rate. For necessity, (1) gives $Y_a\ge2^e u^{a-e}$, so the excess over the normalized minimum is at least $(\ln b)^3(e-1)\ln(2/u)/(a-1)$. The classification concerns the degree-weighted rate. A positive unweighted lower rate for unbounded $m$ remains open.

## Reproducing the numerical and polynomial comparisons

The following Python block runs in the note directory with python-flint. The rational endpoints for $\lambda$ and $\theta$ are certified by opposite polynomial signs in the linked interval script. [Root intervals](verify_first_collision_weighted_binary_growth.py)

~~~python
from flint import arb
from verify_confluent_logarithmic_degree_cutoff import LOW, PRIMES, height, majorants, odlyzko
from verify_first_collision_weighted_binary_growth import atom_exponent

goal = arb("2.23")
def gaussian(low, high):
    v = (-arb.pi()**2 / arb(high)**2).exp()
    return arb(low).log() - ((1+v)/(1-v)).log()

for b, s in [(8, arb(2).log()), (8, atom_exponent(arb("1.355"))),
             (8, gaussian("1.3", "1.355")), (9, arb("1.28063").log()),
             (10, gaussian("1.21", "1.3")), (11, arb("1.17628081825991").log())]:
    assert arb(b).log()**3 * s > goal
assert atom_exponent(arb("1.3")) > arb(".2")
low = majorants(LOW)
profiles = [(9,13),(9,15),(9,16),(9,18),(9,19),(10,22),(10,24)]
regular = [majorants({1:k, **dict.fromkeys(PRIMES[:r],1)}) for k,r in profiles]
for d in range(56,8193,2):
    if d <= 64:
        h = height(low,d,arb("14.39").log())
    else:
        h = max(height(low,d,odlyzko(d)), height(regular[(d-1).bit_length()-7],d,odlyzko(d)))
    assert arb(d).log()**3 * (-(-2*h).expm1()) / 2 > arb("2.40")
assert arb(8192).log().log()**3/arb("4.16") > goal
~~~

The exact polynomial computations use PARI/GP.

~~~gp
L=y^10+y^9-y^7-y^6-y^5-y^4-y^3+y+1;
oct=y^8-y^5-y^4-y^3+1;
Q=y^4-4*y^2-y+1;
maxima(f,t)=vector(t,j,vecmax(abs(Vec(polresultant(f,x-y^j,y)))));
typeat(f,p)=vecsort(apply(poldegree,factor(Mod(1,p)*f)[,1]~));
print(maxima(L,7), " ", maxima(oct,4));
print(poldisc(L), " ", poldisc(oct));
print(typeat(Q,2), " ",typeat(Q,7)," ",typeat(oct,821));
~~~
