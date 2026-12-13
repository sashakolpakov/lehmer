# Large prime factors in the orders of small-support multipliers

Let $n=\lceil\log_2p\rceil$ and let $Y_p(x)$ count the distinct binary subset sums of $1,x,\dots,x^{n-1}$ in the prime field. Let $\tau=1.176280818\ldots$ be Lehmer's Salem number. On a set of primes of lower dyadic proportion at least $29/480$, its minimal polynomial has a scalar root and **every** such root $x$ has the following properties. Writing $q$ for its multiplicative order, some prime $\ell\mid q$ satisfies

```math
    \ell>p^{1/4},\qquad
    Y_p(x)\le p^{\log_2\tau+o(1)},\qquad \log_2\tau=0.234232521\ldots .
```

Inside the coset $xH_\ell$ of the subgroup of order $\ell$, a proportion tending to one of the multipliers $z$ have the very same order $q$ and satisfy $Y_p(z)\ge p^{1/4-o(1)}$. Thus the actual support exponents separate inside a single prime-order coset through a root, even with the order held fixed. This puts an upper limit of $\log_2\tau$ on any density-one lower-bound exponent for all multipliers with such an order factor. The existence of a smaller absolute positive lower-bound exponent remains open. [Lehmer's polynomial and its Salem number](https://arxiv.org/pdf/math/0308213#page=1)

## Binary supports on one multiplicative coset

Write $C(z)$ for the probability that independent uniform binary words of length $n$ give the same sum at $z$. For a set $B$ of $b$ nonzero residues, a nonidentical pair of words collides at at most $n-1$ elements of $B$, by the polynomial root bound. Hence

```math
       \frac1b\sum_{z\in B}C(z)\le 2^{-n}+\frac{n-1}{b}\le\frac n b .
```

Cauchy–Schwarz gives $Y_p(z)\ge1/C(z)$. In particular a proportion at least $1-1/\ln p$ of any such $B$ has support at least $b/(n\ln p)$. For $B=xH_\ell$ with $\ell\mid q$, write its elements as $x^{1+jq/\ell}$ for $0\le j<\ell$. Their exponents are coprime to the prime-to-$`\ell`$ part of $q$. All the exponents are coprime to $\ell$ if $\ell^2\mid q$, and exactly one is divisible by $\ell$ otherwise. This proves the coset assertion once the order factor is supplied.

For a fixed monic irreducible unit polynomial $P$ and any scalar root $x$, evaluation maps the algebraic binary sums at a complex root $\alpha$ onto those at $x$. In the Minkowski embedding the algebraic sums belong to the fixed full lattice $\mathbb Z[\alpha]$. At a conjugate $u$ they have modulus at most $n\max(1,|u|)^n$. Covering the product of these archimedean balls with translates of a bounded fundamental cell gives

```math
      \ln Y_p(x)\le n\ln M(P)+O_P(\ln(2n)).
```

A complex place contributes two real dimensions. This gives the claimed upper bound for every root of Lehmer's polynomial.

## How often the small prime factors can account for the order

Use uniform prime means on $X<p\le2X$, set $L=\ln X$, and let $0<\beta\le1/4$ be fixed. Put

```math
      Z_\beta(p)=L^{-1}\sum_{\ell\le (2X)^\beta}
                    v_\ell(p-1)\ln\ell
```

with $\ell$ ranging over primes. Then

```math
    \mathbb E Z_\beta=\beta+o(1),\qquad
    \mathbb E Z_\beta^2=\tfrac32\beta^2+o(1),\qquad
    \mathop{\mathrm{Var}}Z_\beta=\tfrac12\beta^2+o(1).
```

For the first powers truncate the prime sum at $y=X^\beta/L^B$ with a sufficiently large fixed $B$. The normalized first moment lost above $y$ is $O(\ln L/L)$ by Brun–Titchmarsh and partial summation. The lost second moment is $o(1)$ because the normalized smooth mass is bounded by $1+O(1/L)$. The contribution of exponents beyond the first has unnormalized expectation $O(1)+o(1)$. Indeed Brun–Titchmarsh for $\ell^k\le\sqrt X$ gives the convergent sum of $O(\ln\ell/\varphi(\ell^k))$ over primes and $k\ge2$. For prime powers $m=\ell^k>\sqrt X$ with $k\ge2$, at most $O(X^{3/4}\ln X)$ integers $p\le2X$ have such a divisor of $p-1$. This follows by summing $2X/m+1$ using the bound $O(\sqrt t\ln t)$ for the number of prime powers with exponent at least two up to $t$. Their entire smooth mass is at most $\ln(2X)$. [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

Expand the square of the truncated first-power sum. Bombieri–Vinogradov in its prime-counting form replaces the mean of each divisibility indicator $m\mid p-1$ by $1/\varphi(m)$ in the aggregate. The moduli are primes $\ell\le y$ and products of two distinct such primes, at most $X^{1/2}/L^{2B}$. Each modulus has at most two orderings and each numerator weight is at most $L^2$. The theorem with a sufficiently large logarithmic saving absorbs both the weights and normalization by the dyadic prime count. The diagonal main term before division by $L^2$ is

```math
     \sum_{\ell\le y}\frac{(\ln\ell)^2}{\ell-1}
                  =\tfrac12(\ln y)^2+o(L^2).
```

The off-diagonal contributes $(\ln y)^2+o(L^2)$ by multiplicativity and $\sum_{\ell\le y}\ln\ell/(\ell-1)=\ln y+o(L)$. The same computation gives the first moment for any fixed $0<\beta<1/2$ without squaring. [Bombieri–Vinogradov theorem](https://kskedlaya.org/ant/chap-bombieri.html)

For each fixed monic irreducible nontorsion unit $P$ the orders of **all** its scalar roots exceed $\sqrt p/(\ln p)^2$ outside a set of dyadic prime proportion tending to zero. Indeed, if one root has order $j$, then $p$ divides the nonzero norm of $\alpha^j-1$. Its log absolute norm is at most $j\ln M(P)+(\deg P)\ln2$. Summing this up to $j\le\sqrt{2X}/L^2$ gives $O_P(X/L^4)$, and each exceptional prime costs at least $L$. [Counting orders by norms](counting-primes-with-small-binary-support-at-prescribed-orders.md#counting-multiplicative-orders)

At a remaining prime, if some scalar root has order with no prime factor exceeding $p^\beta$, then $Z_\beta(p)\ge1/2-O(\ln L/L)$. The one-sided variance inequality at $\beta=1/4$ bounds the upper dyadic proportion of these primes by

```math
       \frac{1/32}{1/32+(1/2-1/4)^2}=\frac13 .
```

Thus for any such $P$ with scalar-root prime density $\rho$, a lower dyadic proportion at least $\rho-1/3$ admits a scalar root and every scalar root has a prime factor exceeding $p^{1/4}$ in its order. More generally, at $1/4\le\eta<1/2$ the same lower bound is $\rho-1/3-\ln(4\eta)$. Exclude primes with any divisor $\ell$ of $p-1$ in $(X^{1/4},(2X)^\eta]$. By first-moment Bombieri–Vinogradov and the prime harmonic sum their upper proportion is at most $\ln(4\eta)+o(1)$.

## The scalar-root density for Lehmer's polynomial

For $P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, the trace polynomial is $Q(y)=y^5+y^4-5y^3-5y^2+4y+3$, so $P(T)=T^5Q(T+T^{-1})$. Modulo two, $Q$ has neither a linear factor nor the irreducible quadratic factor, hence is irreducible. Modulo five its irreducible factors are $y^2-2y-1$ and $y^3-2y^2+2y+2$. The unsigned action on the five inverse pairs is transitive and contains a permutation of cycle type $(2,3)$. Cubing gives a transposition. Its conjugates generate the full symmetric group because their edge graph is invariant and transitivity on five vertices forces the graph to be connected.

Choose one root $a_i$ from each inverse pair. The product of the $a_i-a_i^{-1}$ has square $Q(2)Q(-2)=1$, so every signed permutation of the five pairs induced by Galois has even flip parity. Complex conjugation flips the four pairs on the unit circle while fixing the real pair. Conjugating supplies every flip of four of the five coordinates. Multiplying two such flips gives each two-coordinate flip. Thus the kernel on the pairs comprises all 16 even sign patterns, and the full action comprises all $16\cdot120=1920$ signed permutations of even parity.

A group element fixes scalar-root labels precisely at its unflipped fixed pairs. For each permutation with $k$ fixed pairs, count even sign patterns by how many of those $k$ positions are unflipped. For $k<5$, each prescription on the $k$ positions has $2^{4-k}$ extensions. For $k=5$, the number of flipped positions must be even. The numbers of permutations on five letters with $k=0,1,2,3,4,5$ fixed positions are $44,45,20,10,0,1$. The resulting counts of group elements with $j$ unflipped fixed pairs are

| $j$ | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Count | 1164 | 585 | 140 | 30 | 0 | 1 |

By Chebotarev the dyadic density of primes with any scalar root is $(1920-1164)/1920=63/160$. Subtracting $1/3$ proves the lower dyadic proportion $29/480$. The interval extension yields a positive lower proportion for every $\eta<\tfrac14\exp(29/480)$ with $\eta\ge1/4$. [Chebotarev density theorem and Frobenius on roots](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

## The cubic with a scalar root on an entire quadratic progression set

For $T^3-T-1$ the discriminant is $-23$, and irreducibility and its nonsquare discriminant give splitting group $S_3$. On every unramified prime with negative quadratic character for $-23$, Frobenius is a transposition and fixes a root. Condition on those primes, a union of reduced residue classes modulo $23$ of total prime density $1/2$. On each class the mean of $Z_\eta$ is $\eta+o(1)$ for every fixed $0<\eta<1/2$. Apply first-moment Bombieri–Vinogradov to the moduli $23\ell$ and use the Chinese remainder theorem. The single prime $23$ and higher prime powers have bounded unnormalized mean.

Markov's inequality at $1/2-o(1)$ leaves a lower dyadic proportion at least $(1-2\eta)/2$ of **all** primes with a cubic root whose order has a prime factor exceeding $p^\eta$. Its support is at most $p^{0.405685232+o(1)}$, by the box count at its real root $1.324717957\ldots$. At $\eta=9/20$ this yields lower proportion $1/20$ and gives a second strict separation of supports in a coset at the same order.

There is also a range above the square root for this cubic. On each of the same residue classes use first-moment Bombieri–Vinogradov up to $U=\sqrt X/L^B$ for a sufficiently large fixed $B$. The mean contribution of prime factors up to $U$, with multiplicity, is $(1/2+o(1))L$. For $1/2<\eta<1$, the contribution from $U<\ell\le(2X)^\eta$ has conditional mean bounded above by

```math
    (2+o(1))L\int_{1/2}^\eta\frac{dt}{1-t}
    =-2L\ln(2(1-\eta))+o(L).
```

Indeed the interval Brun–Titchmarsh bound on a fixed class modulo $23\ell$ is $2X/(\varphi(23\ell)\ln(X/(23\ell)))$. Divide by the dyadic prime count of the fixed class, multiply by $\ln\ell$, and sum over $\ell$ by partial summation. Prime powers beyond the first have bounded unnormalized mean as before. Each $\ln(p-1)=(1+o(1))L$, and the fraction of this weight furnished by prime factors above $(2X)^\eta$ is bounded by the indicator that at least one exists, up to $o(1)$. If $\ell$ is such a factor, then $(p-1)/\ell<\sqrt p/(\ln p)^2$ for large $p$. The order estimate therefore forces $\ell$ into the order of every scalar root at the retained primes.

The resulting lower dyadic proportion among all primes is at least $1/4+\ln(2(1-\eta))$. At $\eta=3/5$ this is $1/4+\ln(4/5)>0.02685$. On these primes the cubic root has support at most $p^{0.405686}$ for large $p$, while a proportion tending to one of the points in its coset have the same order and support at least $p^{3/5-o(1)}$.

## A rank-weighted criterion for an arbitrary fixed polynomial

For the splitting group $G$ of $P$, let $r(g)$ be the multiplicative rank modulo torsion of the complex roots fixed by $g$. Set $u(g)=r(g)/(1+r(g))$, $A=|G|^{-1}\sum_g u(g)$, and $a=\max_g u(g)>0$. For any $0<\eta<\min(A,1/2)$ a lower dyadic proportion at least $(A-\eta)/a$ supplies **some** scalar root whose order has a prime factor larger than $p^\eta$. The root still obeys the box estimate.

To prove this, fix a common place over $p$ in the splitting field $K$. For Frobenius $g$ let $Q_p$ be the order of the subgroup generated by all scalar roots. Outside a set of prime proportion tending to zero one has $\ln Q_p/L\ge u(g)-o(1)$ simultaneously for all possible $g$. For positive rank $r$ choose $r$ independent fixed roots. If $Q_p\le X^{r/(r+1)}/L^2=U$, then exponent vectors in the box $[0,\lceil U^{1/r}\rceil]^r$ give more products than $Q_p$. Two agree in the residue field. Their nonzero difference $e$ gives a unit product $\alpha^e\ne1$ with $p\mid N_K(\alpha^e-1)$. There are $O_K(B^r)$ differences of norm at most $B=\lceil U^{1/r}\rceil$ in the maximum coordinate, and each log absolute norm is $O_K(B)$. Thus these primes number $O_K(B^{r+1}/L)=o(X/L)$. Only finitely many choices occur.

When no scalar root has the desired prime factor, the order $Q_p$, the least common multiple of the individual orders, has all its prime factors at most $p^\eta$. Then $Z_\eta(p)\ge u(g)-o(1)$. On the complementary event $u(g)\le a$. Averaging by Chebotarev and the first-moment formula yields the criterion.

For a Salem source a choice of one representative of each inverse pair is multiplicatively independent modulo torsion. In any relation, apply an automorphism sending one chosen representative to the expanding real root. Every other chosen root maps to a root of modulus one, so the exponent of the chosen root vanishes. In the degree-ten example $r(g)=j$ in the table and $A=491/2304$. For the cubic the two nonreciprocal conjugates $\theta,z$ with $\theta>1$ real are independent modulo torsion. Taking absolute values in a proposed relation gives $2e_\theta=e_z$, and applying the transposition interchanging them gives $2e_z=e_\theta$. The third conjugate is determined by their product. The rank is two at the identity and one at a transposition, yielding $A=13/36$. The fixed-progression argument above gives the larger admissible range for this particular cubic.
