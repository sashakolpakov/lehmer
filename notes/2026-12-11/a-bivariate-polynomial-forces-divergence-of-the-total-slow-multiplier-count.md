# A bivariate polynomial forces divergence of the total slow multiplier count

Let $`n=\lfloor\log_2p\rfloor`$, let $`K_n(y)`$ be the number of binary subset sums of $`1,y,\ldots,y^{n-1}`$ in $`\mathbb F_p`$, and define

```math
   W_p(u)=\frac1n\#\{y\in\mathbb F_p^\times:
       \mathrm{ord}_p(y)>p^{1/3},\ K_n(y)\le e^{un}\}.
```

For the polynomial $`Q(x,y)=(x+1)y^2+(x^2+x+1)y+x(x+1)`$, write $`h=m(Q)`$ for logarithmic Mahler measure. For every fixed $`u>h`$ and all sufficiently large $`X`$,

```math
       \mathbb E_{X\lt p\le2X}W_p(u)
              \gg_u\frac{\ln\ln X}{(\ln\ln\ln X)^3}.                   \tag{1}
```

Moreover $`0<h<0.2304<(\ln2)/3`$, so (1) applies to the cutoff $`K_n(y)\le p^{1/3}`$. For $`h<u<(\ln2)/2`$, the entire limiting sequence of normalized class sizes also has infinite expected sum. This last assertion takes the prime limit first on any fixed finite collection of source lines and then increases the collection. It rules out attributing the divergence of the mean solely to exceptional sets that disappear in every fixed finite limit. The existence of some smaller positive rate at which all high-order multipliers have exponential binary growth remains open. [Limiting class profile](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md) · [Boyd and Mossinghoff, small bivariate limits](https://doi.org/10.1080/10586458.2005.10128936)

## The threshold and the specializations

On writing $`x=e^{it}`$ and $`y=e^{it/2}z`$, the normalized quadratic in $`z`$ has constant and leading coefficients one and middle coefficient $`v-1/v`$, where $`v=2\cos(t/2)`$. Its discarded leading factor has mean log modulus zero. Jensen's formula gives, with $`a=\sqrt2-1`$,

```math
 h=\frac2\pi\int_0^a
       \frac{\mathrm{arcosh}((1/v-v)/2)}{\sqrt{4-v^2}}\,dv
  =\frac a\pi\int_0^{\pi/2}
       \frac{\arcsin(a\sin t/2)}{a\sin t/2}
       \frac{1+a^2\sin^2 t}{\sqrt{1-a^4\sin^2t}}\,dt .                 \tag{2}
```

Indeed the quadratic root outside the circle contributes only when $`|v|<a`$. Integration by parts in the first integral uses the derivative $`-(1+v^2)/(v\sqrt{1-6v^2+v^4})`$ of its numerator, with zero boundary terms. Substituting $`v=a\sin t`$ yields the second integral. The integrand is positive. For $`0\le x\le a/2`$, integrating the derivative bound for $`\arcsin`$ gives $`\arcsin(x)/x\le1+x^2/(6(1-x^2)^{3/2})<1.008`$, with its continuous value at zero. Since $`a<0.4143`$, also $`(1-a^4)^{-1/2}<1.016`$. Hence $`h\le (a/2)(1+a^2/2)(1.008)(1.016)<0.2304`$. Finally $`(\ln2)/3>(2/3)(1/3+1/81)>0.2304`$ by the power series for $`\mathrm{arctanh}(1/3)`$.

The discriminant of the quadratic in $`y`$ is $`x^4-2x^3-5x^2-2x+1`$. After division by $`x^2`$ this is $`s^2-2s-7`$, $`s=x+1/x`$. Its roots $`1\pm2\sqrt2`$ are distinct from each other and from $`\pm2`$, giving four simple roots in $`x`$. Thus the quadratic is irreducible over $`\mathbb C(x)`$. Its coefficients have no common nonconstant divisor; consequently its Laurent zero set is irreducible and is not a translate of a subtorus, since its defining polynomial has more than two monomials.

Take ordered coprime pairs $`M\le i,j\le2M`$, $`i\ne j`$. There are $`\gg M^2`$ such pairs by elementary Möbius inversion. The extremal exponents in $`Q(T^i,T^j)`$ are $`\min(i,j)`$ and $`\max(i+2j,2i+j)`$, each with coefficient one. Trimming the initial monomial gives a monic integer polynomial of degree at most $`6M`$ with constant coefficient one. The shortest nonzero integer relation between $`i,j`$ has sup norm $`\max(i,j)`$, so Boyd–Lawton convergence is uniform over these pairs as $`M\to\infty`$. Choose $`\delta=(u-h)/2`$. For all sufficiently large $`M`$ the log measures of all the trimmed polynomials lie in $`(0,u-\delta)`$. For each pair choose one monic irreducible factor $`P_{ij}`$ with positive log measure. Every root is a nontorsion unit and the factor's log measure is at most $`u-\delta`$. [Boyd–Lawton convergence, Theorem 1.1](https://arxiv.org/abs/2203.12259)

## A uniform bound on overlap of power families

There is a constant $`C_Q`$ such that for any nontorsion $`z\in\overline{\mathbb Q}^{\times}`$,

```math
           \#\{(A,B)\in\mathbb Z^2:Q(z^A,z^B)=0\}\le C_Q .              \tag{3}
```

Partition the terms of the vanishing Laurent polynomial evaluation into disjoint minimal vanishing sums. Only finitely many partitions are possible. In each block divide by one term, obtaining a nondegenerate unit equation; a block of size two simply specifies one ratio. The vector of its remaining monomial ratios ranges in the image of $`\mathbb Z^2`$ under a fixed homomorphism and has rank at most two, independent of $`z`$. Evertse, Schlickewei and Schmidt give a uniform bound on the number of possible ratio vectors depending only on the block size and rank. This bound also applies after including the fixed scalar coefficients in the equation.

The exponent differences within all the blocks of a realized partition together span rank two. Otherwise they lie on a rational line. All the terms of each block acquire the same multiplier along the one-dimensional subtorus annihilating these differences. Each block therefore vanishes identically on its translate through $`(z^A,z^B)`$. This would put the translate inside the irreducible curve of $`Q`$, forcing equality, which was excluded above. Two independent exponent differences determine $`(A,B)`$ uniquely from the recorded ratios, since $`z`$ has infinite order. Multiplying the block bounds and summing over partitions proves (3), including degenerate evaluations of the original full sum. [Uniform unit-equation theorem](https://arxiv.org/abs/math/0409604)

There exists a fixed $`c_u>0`$ such that if $`k\le c_u n/(M\ln(2M))`$, every complex $`z`$ with $`P_{ij}(z^k)=0`$ has $`K_n(z)\le e^{un}`$. Indeed the power-basis zonotope estimate at any root $`\beta`$ of $`P_{ij}`$ gives $`\ln K_t(\beta)\le t(u-\delta)+O_u(M\ln(2M)+M\ln(1+t/M))`$ for $`t\ge6M`$, using the absolute discriminant lower bound one. For $`t\ge C_u M\ln(2M)`$ this is at most $`ut`$, uniformly in the pair. Partition the positions at $`z`$ into their $`k`$ residue classes modulo $`k`$. At every class its binary support is the support of a sufficiently long word at $`\beta=z^k`$, up to a scalar. The support of the whole word is at most the product of the class supports. The same upper bound holds for scalar reductions of these roots. [Native zonotope estimate (5)](../../solved-conjectures/research/lehmer-mahler-measure/the-discriminant-in-the-loss-between-binary-word-lengths.md#the-first-width-at-which-the-count-approaches-the-mahler-rate)

A root shared by several of these families supplies $`Q(z^{ik},z^{jk})=0`$ for each one. The positive exponent pair recovers the triple $`(i,j,k)`$ since its greatest common divisor is $`k`$. Thus (3) bounds the multiplicity of the union by $`C_Q`$, independently even of the power cutoff.

## Divergence within the limiting profile

First hold $`M`$ fixed. All roots of all the $`P_{ij}`$ define a fixed finite collection of Galois orbits of rational multiplicative lines. Fix a large word length $`n`$ and a Haar-uniform absolute Galois element $`g`$. Each rational polynomial $`P_{ij}(T^k)`$ has at least one orbit of roots, all simple, so its expected number of roots fixed by $`g`$ is at least one by Burnside's lemma. Sum over the pairs and all admissible $`k`$, then divide by $`C_Q n`$ using (3). This gives expected normalized mass at least $`c_u M/\ln(2M)`$ in the limit inferior in word length.

For clarity, the characteristic-zero fixed-point count just made is bounded by the full finite-line mass used to construct the prime limiting profile. All its roots meet the native binary bound and have log measure at most $`u-\delta`$ by multiplicativity of Mahler measure. The chosen lines have bounded stable degree for fixed $`M`$. Each such root consequently has its unique canonical power on the finite list of the limiting-profile construction at the relevant cap. In that construction the normalized counts of all selected exponents against the Haar fixed-point counts converge in mean to the associated line masses. Thus the limiting expected sum on this finite collection is at least $`c_u M/\ln(2M)`$ as well. Letting $`M`$ grow proves the infinite expectation assertion by monotonicity of the sum over all lines. [Canonical powers and mean convergence on fixed line collections](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md#from-one-finite-list-to-its-limiting-random-vector)

## A lower bound on every sufficiently large prime dyad

Write $`N=\lfloor\log_2 X\rfloor`$, let $`M=\lfloor c\ln N/\ln\ln N\rfloor`$ for a sufficiently small fixed $`c>0`$, and take $`K=\lfloor c_u N/(M\ln(2M))\rfloor`$. For each selected $`P=P_{ij}`$ let $`Z_p(P)`$ be its number of scalar roots in $`\mathbb F_p`$. Uniformly over the pairs,

```math
                            \mathbb E_X Z_p(P)=1+o(1).                  \tag{4}
```

For a root field $`F`$ the degree $`D\le6M`$ and the absolute discriminant satisfies $`\ln\Delta_F\le D\ln D+2(D-1)(u-\delta)\ll_u M\ln(2M)`$ by the polynomial discriminant bound. Apply the effective prime ideal theorem, namely the identity-class case of Thorner and Zaman's Theorem 1.1 for the trivial extension $`F/F`$. At both dyadic endpoints its relative error tends uniformly to zero since $`\ln(\Delta_F D^D)\ll_u \ln N`$ and $`D=O(\ln N)`$. Any exceptional real zero satisfies Stark's bound

```math
       1-\beta\gg (D^D\ln(2\Delta_F)+\Delta_F^{1/D})^{-1}
                        \ge N^{-1/2}
```

for all sufficiently large dyads, on choosing $`c`$ small. The exceptional logarithmic integral is thus negligible at both endpoints. Prime ideals of residue degree greater than one through $`2X`$ are $`O(D\sqrt X)`$ in number, by counting rational primes through $`\sqrt{2X}`$. The dyadic primes exceed the entire polynomial discriminant in absolute value, so the remaining prime ideals of norm a rational prime correspond bijectively to scalar roots of $`P`$. This proves (4). [Thorner and Zaman, Theorem 1.1 and Stark's bound (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=4)

Set $`B=M(\ln(2M))^2`$. Among $`1\le k\le K`$, inclusion-exclusion at the primes at most $`B`$ dividing $`p-1`$ retains at least $`c_1K/\ln(2B)-2^{\pi(B)}`$ by Mertens' estimate. Since $`\pi(B)=O(M\ln(2M))`$, decreasing the fixed $`c`$ if necessary gives $`2^{\pi(B)}\le N^{1/3}=o(K/\ln(2B))`$. For larger primes $`q\le K`$ dividing $`p-1`$ the loss is at most $`K\sum_{B<q\le K,\,q\mid p-1}1/q`$. Weight by $`Z_p(P)\le6M`$ and average. Rational Brun–Titchmarsh bounds the loss by $`O(KM\sum_{q>B}1/(q(q-1)))=O(KM/B)`$, uniformly since the moduli required are at most $`K\ll\ln X`$. Combining with (4) gives

```math
       \mathbb E_X\left[Z_p(P)\,
              \#\{k\le K:\gcd(k,p-1)=1\}\right]\gg_u K/\ln(2M).
```

We can discard the dyadic primes where a selected polynomial has a scalar root of order at most $`(2X)^{1/3}`$. For each $`P`$ and each positive integer $`a\le(2X)^{1/3}`$, such a prime divides the nonzero norm of $`\beta^a-1`$, of log absolute value at most $`D\ln2+a(u-\delta)`$. The total number discarded across all pairs is $`X^{2/3+o(1)}`$, and the contribution removed from the last weighted average is $`o(1)`$ since its summand is at most $`6MK`$.

Finally form the squarefree part of the product of all $`P_{ij}(T^k)`$ over the selected pairs and $`k\le K`$. This is monic integral; its degree and its log measure are bounded by fixed powers of $`N`$ by summing the degrees and log measures of the factors. Its nonzero discriminant therefore has logarithm bounded by a fixed power of $`N`$. Discarding its dyadic prime divisors again changes the averages by $`o(1)`$. At every remaining prime, all characteristic-zero roots of this single squarefree polynomial have distinct reductions at a fixed common place. Thus any shared scalar root of the original polynomials lifts to a shared nontorsion algebraic root, and its multiplicity over the triples is at most $`C_Q`$ by (3). For each coprime $`k`$, every scalar root of $`P_{ij}`$ has a unique $`k`$th root of the same order. Summing the last average over $`\gg M^2`$ pairs and dividing by $`C_Q n`$ (with $`n\le N+1`$ throughout) proves a lower bound $`\gg_u M/(\ln(2M))^2`$. Substitution of $`M`$ proves (1).

## The contribution of a single primitive line orbit

For a fixed sufficiently small $`u>0`$, consider the Galois orbit of a rational multiplicative line modulo torsion. Let $`\alpha`$ be a primitive nontorsion unit on it in its stable power field, $`d=\deg\alpha`$ and $`H=\ln M(\alpha)`$. Here primitive means that its class generates the units of that field on the line modulo roots of unity. Let $`A_{[\alpha]}(u)`$ be the expected sum of the normalized limiting class sizes over this line orbit. For $`0<H\le u/2`$ one has

```math
 \frac{c_u}{dH\ln(2d)}
       \le A_{[\alpha]}(u)
       \le\frac{C_u(\ln(2d))^{C}}{dH}.                                  \tag{5}
```

The upper bound holds throughout a fixed small measure cap. Thus the total expected mass of the limiting profile is at least $`c_u\sum_{[\alpha]:H\le u/2}1/(dH\ln(2d))`$. A sufficient hypothesis for an infinite normalized first mean at a smaller rate is divergence of this series. Positivity of infinitely many individual contributions alone is insufficient. [Primitive generator and stable power field](../../solved-conjectures/research/lehmer-mahler-measure/counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#the-smallest-measure-and-degree-on-one-line)

For the lower bound put $`J=\lfloor u/(2H)\rfloor`$. For each $`1\le j\le J`$ all conjugates of $`\alpha^j`$ have the same degree $`d`$, since every positive power of $`\alpha`$ generates the stable field. Their log measures are $`jH\le u/2`$. The uniform zonotope bound as above shows that every $`k`$th root passes the binary test at width $`n`$ if $`k\le c_u n/(d\ln(2d))`$. Restrict to $`(k,j)=1`$. Two conjugate choices producing a common root at fractions $`j/k,j'/k'`$ must have equal fractions by comparing their positive absolute logarithmic heights. Coprimality then gives the same indices. At these indices distinct conjugates of $`\alpha^j`$ are distinct values. All pairs of indices therefore give disjoint root sets over distinct reduced fractions. Burnside gives expected count at least one for each rational polynomial, regardless of whether its power substitution is irreducible. Comparing with the finite orbit's normalized limiting mass, exactly as above, gives

```math
         A_{[\alpha]}(u)\ge
         \frac{c_u}{d\ln(2d)}\sum_{j\le J}\frac{\varphi(j)}j
                            \gg_u \frac1{dH\ln(2d)} .
```

The estimates on the totients follow, for instance, by Möbius inversion. This counts all root families of the permitted exponents, including reducible power substitutions.

For the upper bound, the expected contribution from a canonical seed polynomial of a root $`\gamma`$ is $`w_\gamma(u)\varphi(E_\gamma)/E_\gamma\le1/\deg\gamma`$, using the notation in the limiting profile. Indeed the first $`\deg\gamma`$ powers are linearly independent over the rationals, so the integrand defining $`w_\gamma(u)`$ vanishes for all $`t\ge1/\deg\gamma`$ when $`u<\ln2`$. All canonical seeds on the fixed line lie in $`K\mathbb Q^{\mathrm{ab}}`$ where $`K=\mathbb Q(\alpha)`$, and have log measure bounded by a fixed height cap $`H_0=H_0(u)`$. The relative height inequality over $`\mathbb Q^{\mathrm{ab}}`$ bounds $`e=[\mathbb Q(\gamma):K]\ll_u(\ln(2d))^4`$. Indeed their degree over the abelian ground field is at most $`d`$, while their absolute height is at most $`H_0/(ed)`$. Let $`\eta=N_{\mathbb Q(\gamma)/K}\gamma`$. On this line its class is an integer multiple of the class of $`\alpha`$, and

```math
             \gamma^e=\xi\alpha^j,\qquad
              1\le |j|\le H_0/H,\qquad
              \varphi(\mathrm{ord}(\xi))\ll_u(\ln(2d))^4 .
```

The first two assertions follow by relative norm and comparison of heights. For the last, $`\xi\in\mathbb Q(\gamma)\cap\mathbb Q^{\mathrm{ab}}`$. The relative-height estimate applied again to $`\gamma`$, now with its actual relative degree, bounds the degree of this abelian intersection by $`O_u((\ln(2d))^4)`$. There are polynomially many in $`\ln(2d)`$ roots of unity of the allowed orders, by $`\varphi(m)\ge\sqrt{m/2}`$. For each $`e,j,\xi`$ there are at most $`e`$ possible $`\gamma`$. Every canonical Galois orbit over this line orbit has a representative on this particular line, and each has $`\deg\gamma\ge d`$. Summing gives (5). Tonelli's theorem also identifies the expected full limiting mass with the sum of the nonnegative canonical expectations, without asserting convergence of the uncapped total finite-prime means in the other direction. [Mean per canonical orbit](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md#from-one-finite-list-to-its-limiting-random-vector) · [Abelian intersection bound (4)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

In particular, if Lehmer fails, one can select a sequence of actual primitive line orbits of positive measure tending to zero whose **entire combined expected normalized mass is finite**, uniformly over all rates through a fixed sufficiently small positive $`u`$. Choose a subsequence with $`d_j\ge2^j`$, possible by Northcott finiteness. Dobrowolski gives $`H_j\gg(\ln(2d_j))^{-3}`$, so (5)'s upper estimates are summable. Monotonicity in the rate gives the uniform assertion and the same conclusion after integration against any finite positive measure on this rate interval. This leaves open whether the sum over *all* primitive line orbits must diverge under failure at every positive rate. The bivariate example obtains divergence from two independent specialization exponents.

There is a corresponding finite weighted test. In each prime-field class let $`m_\ell`$ be the smallest degree of a nonzero signed binary-word difference, at the original width, vanishing at any member of that class. Count its normalized size with weight $`m_\ell\ln(2m_\ell)`$. At sufficiently small fixed rates every slow mark has a collision. On the census primes all these collisions lift and the classes agree with the native lines, so $`m_\ell\ge d_\ell`$, the stable degree of that line. If Lehmer fails, at every such rate the bounded-cutoff lower prime means of this weighted total diverge as the cutoff is removed. Indeed (5) multiplied by $`d\ln(2d)`$ gives a contribution $`\gg_u 1/H`$ from even one chosen orbit of measure $`H\le u/2`$. At fixed orbit the capped expectation transfers by finite-profile convergence, and monotone convergence removes the cap. Then take $`H\to0`$. Conversely under Lehmer a sufficiently small rate has zero prime density even of one mark, so all its bounded-cutoff means vanish. This weight is computable from prime-field word equalities. [Full-width class and collision comparison](removing-the-largest-multiplicative-classes-of-slow-binary-sums.md)

## A lower density for the full tail and divergence of every positive moment

For each fixed $`u>h`$ and all sufficiently large $`R`$, the lower relative prime density, also on dyads, satisfies

```math
         \underline{\mathrm{dens}}\{p:W_p(u)\ge R\}
                         \gg_u (\ln R)^{-26}.                             \tag{6}
```

In particular the dyadic prime means of $`W_p(u)^t`$ tend to infinity for every real $`t>0`$. For $`h<u<(\ln2)/2`$ the sum of the entries of the limiting profile has infinite $`t`$th mean for each such $`t`$. There is also a statement on the prime's own scale. For every sufficiently large dyad with $`N,M`$ chosen as in (4), a proportion $`\gg_u (\ln M)^{-26}`$ of its primes satisfy

```math
                      W_p(u)\gg_u
                          \frac{M}{\ln(2M)\ln\ln(3M)} .                  \tag{7}
```

The multiplicity bound underlying (3) has a further consequence. Fix an actual rational multiplicative line modulo torsion and take its full divisible group $`\Gamma\subset\overline{\mathbb Q}^{\times}`$, including roots of unity. There are at most $`C'_Q`$ points of the curve in $`\Gamma^2`$, uniformly over lines. Indeed the rank of $`\Gamma^2`$ is two and the same minimal-block unit equations apply. Two independent exponent differences now pin the point down to a fiber of a torus homomorphism of finite degree, at most the absolute determinant of those two exponent differences, which is bounded in terms of $`Q`$ alone. For any such point $`(x,y)=(\beta^i,\beta^j)`$ with $`i,j`$ positive coprime and $`\beta`$ nontorsion, the ratio of the absolute logarithmic heights $`h(x)/h(y)=i/j`$ identifies the ordered pair of exponents. Bézout's identity then determines $`\beta`$. Thus each actual line contains at most $`C'_Q`$ root-label triples $`(\beta,i,j)`$ across the whole collection, even with the same polynomial selected at different pairs.

Write $`Z=\sum_{i,j}Z_p(P_{ij})`$ and let $`H_1=u-\delta`$ bound the log measures of the selected factors. The number of diagonal Galois orbits of ordered pairs of their conjugates, retaining both labels, is $`O_u(M^4(\ln(2M))^{26})`$. To see this, take root values $`\beta_i,\beta_j`$ of degrees $`d_i,d_j`$ that are independent modulo torsion. Their absolute heights are at most $`H_1/d_i,H_1/d_j`$. Pontreau's two-height inequality bounds the degree of their joint field below by $`c_u d_i d_j/(\ln(2M))^{26}`$, since its degree is at most $`d_i d_j\le36M^2`$. This joint degree is the orbit size. All independent pairs for fixed labels therefore occupy at most $`O_u((\ln(2M))^{26})`$ orbits. There are $`O(M^4)`$ label pairs. For the dependent pairs, each of the $`O(M^3)`$ labeled roots has at most $`C'_Q`$ partners on its own line, by the preceding argument. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3)

For fixed $`M`$, Chebotarev and Burnside identify the limiting second moment of $`Z`$ with this orbit count. Uniformly at the moving scale in (4) one still has $`\mathbb E_X Z^2\ll_u M^4(\ln(2M))^{26}`$. Indeed each ordered orbit is counted by degree-one prime ideals of its joint field $`F=\mathbb Q(\beta_i,\beta_j)`$, of degree at most $`36M^2`$. This follows by reducing the embeddings at unramified primes, where a pair is rational over the residue field exactly if Frobenius fixes both entries. All dyadic primes exceed the discriminants of the input polynomials. In the tower adjoining the two roots the relative different at each step divides the ideal of the derivative of the corresponding monic polynomial at its root, by divisibility by the relative minimal polynomial. The root discriminant of $`F`$ is thus at most the product of the two absolute polynomial discriminants to the powers $`1/d_i,1/d_j`$. Hence $`\ln\Delta_F=O_u(M^2\ln(2M))`$, and the degree times its logarithm has the same bound. These quantities are $`o(\ln X)`$. The prime-ideal Brun–Titchmarsh upper bound for the trivial extension $`F/F`$ gives an absolute $`O(1)`$ upper dyadic mean per orbit. Summing proves the desired uniform second moment. [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1606.09238#page=3)

By (4) and Paley–Zygmund, $`Z\gg M^2`$ on a proportion $`\gg_u(\ln(2M))^{-26}`$ of primes. This holds at the moving scale, and in the limit for every fixed sufficiently large $`M`$. Take the small-prime sieve above with cutoff $`B=(\ln(2M))^{30}`$. Its wheel error is $`o(K/\ln(2B))`$ in both cases at sufficiently large prime scales. The unweighted prime mean of $`\sum_{B<q\le K,\,q\mid p-1}1/q`$ is $`O(1/B)`$ by Brun–Titchmarsh. By Markov's inequality this costs at most $`O(\ln(2B)/B)`$ in upper proportion when requiring the sum to be at most half the wheel lower density. This is smaller than half the preceding Paley–Zygmund bound for large $`M`$. On the remaining primes there are $`\gg K/\ln(2B)`$ coprime exponents simultaneously for the entire list. The discriminant and order exclusions in (4)'s proof have negligible additional proportion in either range. Thus on these primes the disjoint-root estimate with overlap at most $`C_Q`$ gives $`W_p(u)\gg_u M/(\ln(2M)\ln\ln(3M))`$, proving (7). Taking fixed $`M\asymp_u R(\ln(2R))^2`$ and then letting the prime dyad grow proves (6). Summing dyads transfers the lower bound to natural lower density.

At each fixed $`M`$ these witnesses use a finite collection of line orbits. Its normalized total converges in distribution by the finite-line theorem. The inequality for the closed tail event transfers to that limiting total by the portmanteau theorem, hence to the full sum. The bound (6) forces all its positive moments to be infinite. It also implies divergence of the uncapped prime moments by bounded truncations, or directly by taking $`R`$ arbitrarily large after the prime lower limit. This argument leaves open whether the full sum is infinite with positive probability.
