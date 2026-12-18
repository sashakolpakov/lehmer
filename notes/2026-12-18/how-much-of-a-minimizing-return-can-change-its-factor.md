# How much of a minimizing return can change its factor

Let $F_m$ be the difference of two independent uniform binary polynomials of length $m$. For a monic irreducible polynomial $Q$ of a nontorsion algebraic unit put
~~~math
 s_m(Q)=-\ln\Pr(Q\mid F_m),\qquad H_Q=\ln M(Q),\qquad
 a_j=\min_{Q,\,1\le m\le 2^j}s_m(Q)/m.
~~~
Call $(Q,m)$ a winner at $j$ when it attains this minimum and $2^{j-1}<m\le 2^j$. Let $D_j$ be the **largest** degree of a winner. We use the [dyadic overlap and carry estimates (7)](splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#a-dyadic-comparison-using-only-ordinary-binary-collisions). In particular the winners exist, $a_j<0.17$ eventually, $a_j\gg(\ln j/j)^3$, and $a_{j+1}<a_j$ for all sufficiently large $j$.

## Degrees on a tail of scales

Uniformly for all sufficiently large $J$,
~~~math
 \boxed{\displaystyle
   \sum_{j\ge J}\frac{D_j}{2^j a_j}
       \ll\frac{a_J^{1/3}}{\ln(1/a_J)}.}                               \tag{1}
~~~
A version closer to the limiting exponent is
~~~math
 \sum_j\frac{D_j}
 {2^j a_j^{4/3}(1+\ln\ln(1/a_j))^{1+\epsilon}}<\infty
              \qquad(\epsilon>0),                                    \tag{2}
~~~
starting at any sufficiently large index. Thus outside a set of indices of finite harmonic sum the maximum degree is
~~~math
 D_j=o_\epsilon\left(\frac{2^j a_j^{4/3}}{j}
          (1+\ln\ln(1/a_j))^{1+\epsilon}\right).
~~~
Indeed for any nonnegative summable $v_j$ one has $jv_j\to0$ off such a set. Choose $J_k$ increasing to infinity with tail sums below $2^{-k}$, and discard indices $j\ge J_k$ with $jv_j>1/k$ for any $k$.

For (1) use the lower half of the dyadic comparison at a winner of largest degree. Writing $L_j=\ln(1/a_j)$ gives
~~~math
 \frac{D_j}{2^j a_j}\ll\frac{a_j-a_{j+1}}{a_j^{2/3} L_j}
       \le\frac{3}{L_J}(a_j^{1/3}-a_{j+1}^{1/3})\qquad(j\ge J).
~~~
For (2) the same comparison bounds the summand up to a constant by
~~~math
 \frac{a_j-a_{j+1}}{a_j L_j(1+\ln L_j)^{1+\epsilon}}.
~~~
If $a_j$ stays bounded below this is summable by telescoping. Otherwise, for sufficiently small $a_j$, it is bounded by the integral from $a_{j+1}$ to $a_j$ of $1/(tL(1+\ln L)^{1+\epsilon})$ with $L=\ln(1/t)$, since the integrand increases towards zero. This is integrable there by substituting $1+\ln L$.

## A single edit, including adding the next bit

Condition on $Q\mid F_m$ for a winner $(Q,m)$ at $j$. Allow one change of a digit in $F_m$, or append one new digit, always in $`\{-1,0,1\}`$. Include making no change. The probability that **some** such operation yields a multiple of a different nontorsion unit polynomial $R$, monic irreducible of degree at most $2^{j+1}$ with $H_R\le1$, is at most
~~~math
                          e^{-m a_j/5}.                                 \tag{3}
~~~
This holds for all winners outside a common exceptional set having $O((\ln J)^2)$ indices up to $J$. It includes exchanges to every different winner at the current or next scale. All the choices can depend on the sampled word. The zero polynomial counts as divisible by every candidate.

For the proof take $h_j=\lceil 6\log_2 j\rceil$. For any polynomial $P$ of the specified type and degree at most $2^{j+1}$ the [carry estimate (4)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#estimates-at-one-divisor) at width $2^{j+h_j}$ gives
~~~math
                    H_P\ge a_{j+h_j}-O(j^{-5}).
~~~
Discard indices with $a_{j+h_j}<0.96a_j$. Through $J$ each term $\ln(a_i/a_{i+1})$ occurs in at most $h_J$ of the corresponding sums $\ln(a_j/a_{j+h_j})$. Their total is $O((\ln J)^2)$ by the lower bound on $a_i$. Thus for all remaining sufficiently large indices $H_Q,H_R\ge0.95a_j$.

For distinct $Q,R$ the conditions $Q\mid F_m$ and $R\mid F_m+E$ prescribe at most one residue modulo $QR$ for fixed $E$, since the two factors are coprime over the rationals and monic. Each residue has probability at most the return probability by Cauchy–Schwarz. The [Gaussian estimate (4)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at stride one works unchanged for $QR$. The only input on a monic polynomial at this stride is the lower bound $M(QR)$ on each orthogonalized shift length. Consequently the probability is at most
~~~math
 \exp(-m I(H_Q+H_R)),\qquad
 I(u)=\ln\frac{\sum_{k\in\mathbb Z}e^{-k^2}}
                {\sum_{k\in\mathbb Z}e^{-e^{2u}k^2}} .
~~~
For $0\le u\le0.34$, put $x=e^{2u}\in[1,2]$. Then $I'(u)\ge4x/(e^x+3)\ge2/3$. Indeed the denominator sum is at most $1+3e^{-x}$ by a geometric series, and $6x-e^x-3$ is concave and positive at both endpoints. Monotonicity now gives $I(H_Q+H_R)\ge (19/15)a_j$.

The [bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives $e^{o(d)}$ candidates in degree $d$. Up to degree $3ma_j$ their total is $e^{o(ma_j)}$. For larger degrees use instead the bound $2^{-\min(d,m)}$ for a prescribed residue modulo $R$, by fixing the other digits and using independence of the first $\min(d,m)$ powers. Summing these bounds through $2^{j+1}\le4m$ costs at most $\exp(-(3\ln2-o(1))ma_j)$, using $a_j<0.17$. There are only $O(m)$ edit polynomials. Divide by $\Pr(Q\mid F_m)=e^{-ma_j}$ to prove (3).

## Retaining just one interval

Suppose now that $a_j\to0$. Fix $0<\delta<1$. Condition as in (3), but keep only some consecutive interval of at least $\delta m$ digits and allow **arbitrary replacement of all other digits** in the same length. Outside a set of indices of finite harmonic sum, the probability of obtaining a multiple of any different winning polynomial at scale $j$ or $j+1$ is at most
~~~math
                        \exp(-\delta ma_j/2).                           \tag{4}
~~~
In particular a typical winning return determines its factor from each such interval among all those candidates, even if the interval and the new digits are selected after seeing the return.

First, (1) implies $j(D_j+D_{j+1})=o(2^j a_j)$ outside a set of finite harmonic sum. Apply the summability observation after (2), using also $a_{j+1}\le a_j$. For any winning $P$ at either scale, the carry estimate at width $2^j$ now gives $H_P\ge(1-o(1))a_j$. The [single-factor bound (5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) gives $H_P\le(1+o(1))a_j$ since its winning rate is at most $a_j$ and $I(H_P)\le a_j$ first gives $H_P\to0$.

### Winners preserve degree at every odd prime power

This conclusion is unconditional outside the smaller exceptional set of (3), even without assuming $a_j\to0$. For a winning $P$ at either scale we have $I(H_P)\le a_j$, so the derivative bound used in (3) gives $H_P\le 3a_j/2$ since $I(0.34)>0.17$. Write $\alpha$ for a root. No $P$ has the form $P_0(T^q)$ for an integer $q>1$. Otherwise its collision cost is the sum of the costs at $\alpha^q$ of the residue classes modulo $q$, since the first $q$ powers of $\alpha$ are independent over $\mathbb Q(\alpha^q)$. Every nonempty class fits the previous dyadic cutoff, contradicting strict decrease.

Fix an odd prime $q$ and suppose $s=q^l$ is the first power at which the degree drops. Set
~~~math
 K=\mathbb Q(\alpha^s),\qquad e=[\mathbb Q(\alpha):K]>1.
~~~
In the orbit of $\alpha$ over $K$, write the conjugates as $\alpha\zeta^v$ for a primitive $s$-th root of unity $\zeta$. Their $e$ indices are distinct modulo $q$ since raising to $s/q$ preserves the degree. Hence $e\le q$.

In fact $e<q$. For $l=1$ equality forces a pure composition by comparing degrees with the polynomial of $\alpha^q$ evaluated at $T^q$. For $l>1$, use a finite Galois extension containing $\alpha,\zeta$ and take the subgroup fixing $K$. It acts by affine maps $v\mapsto u v+b$ modulo $s$. Equality would make its reduction modulo $q$ transitive. By orbit-stabilizer and Cauchy's theorem this image contains an element of order $q$, necessarily a nonzero translation. A lift therefore has $u\equiv1\bmod q$ and $q\nmid b$. Its $q$-fold iterate sends zero to $b(1+u+\cdots+u^{q-1})\equiv bq\bmod q^2$, using oddness. This contradicts distinctness modulo $q$.

Now $e$ is coprime to $s$. The norm $z$ of $\alpha$ to $K$ equals $\alpha^e$ times a root of unity. Choose integers $c,b$ with $ec+sb=1$. Then $z^c(\alpha^s)^b$ is a root-of-unity twist of $\alpha$ lying in $K$. It has the same absolute logarithmic height and degree at most $\deg(P)/e$, hence log measure at most $H_P/2$. The carry lower bound used in (3) gives this unit log measure at least $0.95a_j$, impossible. This proves the claim simultaneously for all odd prime powers.

### Joint returns with exponentially small rate error

For distinct winners $Q,R$ at the current or next scale outside the exceptional set of (3), uniformly for every width $w$ and some absolute $c,C>0$,
~~~math
        -\ln\Pr(QR\mid F_w)\ge w(H_Q+H_R-Ce^{-c/a_j}).                \tag{5}
~~~
Take a power of three $k\ge3$ with $k\asymp 1/a_j$ and form the polynomial $B$ whose roots are the distinct $k$-th powers of the roots of $QR$. The two individual powered polynomials have their original degrees by the preceding argument. If different they are coprime, and $H_B=k(H_Q+H_R)$. Use $k$ groups of one residue class modulo $k$ each, with exponent $r=k$.

If the powered polynomials coincide, then $H_Q=H_R$ and $H_B=kH_Q$. Use the $k$ pairs of cyclically consecutive residue classes, with exponent $r=k/2$. Within each pair the two progression groups form a direct sum. Indeed $A(T^k)+TC(T^k)$ vanishing modulo $QR$ implies $A(y)+xC(y)=0$ for both distinct preimages $x$ of each root $y$ of $B$, one from each factor. Hence $B$ divides both $A$ and $C$. Shifting the pair preserves the assertion, allowing Laurent polynomials since $T$ is invertible, which also covers the wrap from $k-1$ to zero. In both cases each individual progression has precisely the relations given by $B$.

Apply Fourier inversion on the character torus of the additive group modulo $QR$. The factors for individual sites are squared cosines. In the paired case allocate the square root of each nonnegative factor to each of its two groups. Apply Hölder with exponent $k$ across groups. This raises each original site factor to the indicated $r$ inside each integral. Within a pair Haar restriction gives independent characters on the two progression groups by the direct sum. The [Gaussian progression estimate in the proof of (4)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) thus gives, per site, negative log at least
~~~math
 \frac1r\ln\frac{D_\sigma}{D_{\sigma e^{-H_B}}},
 \qquad \sigma^2=r/2,\qquad
 D_z=\sum_{i\in\mathbb Z}e^{-i^2/(2z^2)}.
~~~
Here the Gaussian shift argument works for the monic product $B$ as before, and the Gaussian majorant of a power of the absolute cosine allows real exponents. Since $H_B=O(1)$ and $r\asymp k$, Poisson summation gives $(H_B+O(e^{-c k}))/r$. In both cases $H_B/r=H_Q+H_R$, proving (5).

### Counting the replacement values

A block of $b$ digits in $[-2,2]\cap\mathbb Z$ has at most
~~~math
                    (1+4b)^{\deg R} e^{bH_R}
~~~
possible residues modulo $R$. Indeed at each root $z$ their values have modulus at most $2b\max(1,|z|)^b$. Distinct residues are separated by at least one in the maximum of the embedding distances by the nonzero integer norm of their difference. Pack intervals or complex disks of radius $1/2$ in the enlarged intervals or disks, taking one disk for a conjugate pair. Shifting a block preserves its count.

Return to $a_j\to0$ and discard also the exceptional set in (3), which has finite harmonic sum by summation by parts. For a retained interval, the two outside blocks together therefore supply at most $\exp(((1-\delta)+o(1))ma_j)$ residues of the edit polynomial modulo $R$, using $jD_{j+1}+jD_j=o(ma_j)$. Each such residue, combined with divisibility by $Q$, gives probability at most $\exp(-(2-o(1))ma_j)$ by (5) and Cauchy–Schwarz. There are at most $m^2$ intervals and $e^{o(ma_j)}$ possible $R$ by the degree and measure bounds. Divide by the conditioning probability to obtain (4).

These bounds distinguish changing a factor on a sampled return from changing the maximizer of its probability. Two different factors can have comparable probabilities on essentially disjoint sets of words. The estimates do not bound how often the maximizing factor changes in this way, and (1)–(2) do not prove positivity of the limiting rate.
