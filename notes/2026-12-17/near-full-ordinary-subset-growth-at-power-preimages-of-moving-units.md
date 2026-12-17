# Near-full ordinary subset growth at power preimages of moving units

For an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$ and let $`Y_n(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. A power relation is an equality $`Q(x^m)=0\bmod p`$, where $`m\ge1`$ and $`Q`$ is the monic minimal polynomial of a nontorsion algebraic unit $`\beta`$. Write $`D_Q=\deg Q`$, $`H_Q=\ln M(Q)`$ and $`h(\beta)=H_Q/D_Q`$. The polynomial, its field and the exponent can all vary. There is no order restriction on $`x\ne0`$.

**Bounded degree, moving fields.** Fix an integer $`D\ge2`$ and real numbers $`A>1`$, $`B>0`$. There are constants $`C_D,C_{D,A,B}>0`$ such that at a set of primes of relative density one, simultaneously at all such relations,

~~~math
 D_Q\le D,\qquad h(\beta)\le B\ln n,\qquad
 C_D B n\ln n\lt m\le n^A
 \quad\Longrightarrow\quad Y_n(x)\ge\frac{p}{n^{C_{D,A,B}}}.           \tag{1}
~~~

**Varying degree, bounded measure.** Fix $`H_0>0`$ and $`A>0`$. There is an absolute $`C>0`$ such that, at a set of primes of relative density one, if $`D_Q\le n`$, $`H_Q\le H_0`$, $`m\le n^A`$ and

~~~math
 mD_Q>C H_0 n\left(\frac{\ln(2n)}{\ln\ln(3n)}\right)^3,
~~~

then

~~~math
                  Y_n(x)\ge p\exp\!\left(-C_{H_0,A}\frac n{\ln n}\right).       \tag{2}
~~~

Thus $`m=\lceil(\ln n)^4\rceil`$ suffices throughout $`n/2\le D_Q\le n`$ for large $`n`$. If $`\beta`$ is primitive modulo roots of unity in its own unit group, the same conclusion (2) holds under the simpler condition $`mD_Q\ge n`$. In this degree interval, squaring alone suffices for primitive targets. All target polynomials in the specified degree and height ranges are tested simultaneously.

## When a power preimage cannot have a binary collision over the integers

A nonzero difference of two width-$`n`$ binary words, after removing an initial monomial and fixing its leading sign, gives a monic polynomial $`W`$ of degree below $`n`$, with constant coefficient $`\pm1`$. All its roots are algebraic units. If one root $`\alpha`$ satisfies $`\alpha^m=\beta`$ after choosing a conjugate of $`\beta`$, write $`E=\mathbb Q(\alpha)`$, $`K=\mathbb Q(\beta)`$, $`e=[E:K]`$ and $`\gamma=N_{E/K}(\alpha)`$. Then

~~~math
       eD_Q=[E:\mathbb Q]\lt n,\qquad \gamma^m=\beta^e,\qquad
       m h(\gamma)=e h(\beta).
~~~

The unit $`\gamma\in K`$ is nontorsion. For degree at most $`D`$ there exists $`b_D>0`$ bounding its absolute logarithmic height from below. Indeed there are finitely many such minimal polynomials of height at most one, by the coefficient bounds from their products of linear factors, and height zero for a unit forces torsion. Thus $`m b_D<n h(\beta)/D_Q`$, impossible under (1) with $`C_D=1/b_D`$.

For varying degrees the absolute height identity $`m h(\alpha)=h(\beta)`$ gives

~~~math
             \ln M(\alpha)=\frac{e H_Q}{m}<\frac{n H_Q}{mD_Q}.
~~~

Voutier's estimate gives $`\ln M(\alpha)\gg(\ln\ln(3n)/\ln(2n))^3`$ uniformly for nontorsion units of degree below $`n`$. This follows by eventual monotonicity of the degree bound and the positive bound in each of the finitely many smaller degrees. It excludes a common root under the hypothesis preceding (2). [Voutier's effective degree–height bound](https://arxiv.org/abs/1211.3110)

There is also an exact divisibility test. In the free abelian group $`\mathcal O_K^\times/\mu(K)`$, write the class of $`\beta`$ as $`r\ge1`$ times a primitive vector. The norm equation gives $`m[\gamma]=e[\beta]`$, so $`m\mid er`$ by taking a coordinate homomorphism which sends the primitive vector to one. In particular, no width-$`n`$ word difference can share a root with $`Q(T^m)`$ whenever

~~~math
                         D_Q\,\frac{m}{\gcd(m,r)}\ge n .                  \tag{3}
~~~

The case $`r=1`$ yields the primitive-target assertion. For any target with $`D_Q\ge n`$, field inclusion already excludes every common root regardless of $`m`$.

## One estimate for the whole family of power relations

Let $`X=2^{n-1}`$. Choose any finite set $`\mathcal T_n`$ of pairs $`(Q,m)`$ before selecting a prime in $`(X,2X)`$. Suppose none shares a characteristic-zero root with any nonzero width-$`n`$ binary word difference after removal of its initial monomial. The preceding degree, norm and primitivity tests can be used in any combination. Define

~~~math
    J_n=\sum_{(Q,m)\in\mathcal T_n}
          \left(D_Q+H_Q+\frac{mD_Q\ln(2n)}n\right).
~~~

Draw two independent uniform binary words of width $`n`$ and let $`\rho_p(x)`$ denote the probability that their readings at $`x`$ coincide. At each prime let $`Z_p`$ consist of all nonzero $`x`$ with $`Q(x^m)=0\bmod p`$ for at least one listed pair. There is an absolute constant $`C_1`$ with

~~~math
 \sum_{X\lt p\lt 2X}\max_{x\in Z_p}\big(\rho_p(x)-2^{-n}\big)\le C_1 J_n,       \tag{4}
~~~

where an empty maximum is zero. In particular at most $`C_1 J_n/u`$ primes have any listed multiplier with $`\rho_p(x)>2^{-n}+u`$, for every $`u>0`$.

For a nonidentical draw form $`W`$ as above. The nonzero integer $`\prod_{(Q,m)}\prod_{W(\alpha)=0} Q(\alpha^m)`$ is the product of the corresponding resultants, retaining all multiplicities. It is one if $`W=1`$. For one pair, summing $`\ln|\alpha^m-\beta'|\le\ln2+m\ln^+|\alpha|+\ln^+|\beta'|`$ over all roots of $`W`$ and all conjugates $`\beta'`$ bounds the log magnitude by

~~~math
       nD_Q\ln2 + mD_Q\ln M(W) + nH_Q .
~~~

Jensen's inequality and Parseval give $`M(W)\le\|W\|_2\le\sqrt n`$. The product therefore has at most $`C_1 J_n`$ distinct prime divisors greater than $`X`$. Whenever this draw collides at a marked $`x`$, reduction of the resultant forces $`p`$ to divide the product. Choose a maximizing multiplier at each nonempty $`Z_p`$ before drawing the words, and take expectations. Identical draws have probability $`2^{-n}`$, giving (4).

For any $`\omega(n)\to\infty`$ take $`u=n(1+J_n)\omega(n)/X`$. Except for $`O(X/(n\omega(n)))`$ primes in the dyad, Cauchy–Schwarz and (4) give simultaneously

~~~math
     Y_n(x)\ge\frac1{\rho_p(x)}
          \ge\frac{p}{1+2n(1+J_n)\omega(n)}\qquad(x\in Z_p).            \tag{5}
~~~

The factor two uses $`p<2X`$ and $`p2^{-n}<1`$. By the prime number theorem the exceptions have relative density zero. Whenever $`\ln(1+J_n)=o(n)`$ one can take $`\omega(n)=n`$ and obtain $`Y_n(x)\ge p^{1-o(1)}`$. Formula (4) also applies when the exponent limit and the size of the target family grow faster. [Prime number theorem](https://dlmf.nist.gov/27.12)

## Counting targets and applying the bounds

For (1), the coefficients of each target have magnitude at most $`2^D M(Q)\le 2^D n^{DB}`$. The number of monic polynomials of degree at most $`D`$ with those coefficient bounds is polynomial in $`n`$ for fixed $`D,B`$. There are at most $`n^A`$ possible powers and each summand in $`J_n`$ is also polynomial in $`n`$. Using $`\omega(n)=n`$ in (5) proves (1).

Such powers occur on actual prime-field multipliers on a positive-density set of primes. For example, fix the quadratic unit given by $`T^2-3T+1`$ and take primes $`p\equiv1\bmod5`$, where it splits. For large $`n`$ choose a constant $`c>C_D B`$. The primes between $`c n\ln n`$ and $`2c n\ln n`$ have product greater than $`p`$ by the prime number theorem, so at least one of them does not divide $`p-1`$. This exponent is eventually below $`n^A`$, and powering by it permutes $`\mathbb F_p^\times`$. Each reduced root then has a preimage covered by (1) at every surviving prime of this progression. [Prime number theorem in arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html)

For (2), the bounded-measure census puts all monic integer polynomials of degree at most $`n`$ and measure at most $`e^{H_0}`$ on a single list of size $`\exp(O_{H_0}(n/\ln n))`$. Including all qualifying powers $`m\le n^A`$ adds only a polynomial factor to the estimate for $`1+J_n`$. Equation (5) now proves (2), both for the height criterion and for (3). [Bounded-measure polynomial census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

This last conclusion also applies to the polynomials minimizing the score $`2^{D_Q}\|Q^{[2^j]}\|_1`$, with the roots raised to the indicated power. Their log measures are bounded uniformly in $`j`$ by testing the fixed degree-ten benchmark and using $`M(Q)^{2^j}\le\|Q^{[2^j]}\|_1`$. Among $`j\le J`$ at most $`O(\ln(2+J))`$ dyadic widths have any imprimitive winner. At all other widths every winning target of degree at most $`n`$ gives (2) at every reduction of a power preimage with $`n\le mD_Q`$ and $`m\le n^A`$, on the same set of primes. This conclusion concerns ordinary binary sums at these preimages. A positive lower bound for arbitrary multipliers remains open. [Frequency of imprimitive score winners](how-often-an-imprimitive-unit-can-win-at-a-dyadic-width.md)
