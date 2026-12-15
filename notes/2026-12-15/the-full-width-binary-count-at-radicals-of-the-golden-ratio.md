# Full-width binary sums at radicals of the golden ratio

For an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$. Let $`Y_n(x)`$ count sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Prescribe any $`U(p)\ge1`$ satisfying $`U(p)=p^{o(1)}`$. There is a set of primes of relative density one on which the following holds **simultaneously** for all positive integers $`k\le U(p)`$ and every root in the prime field of

~~~math
                      x^{2k}-x^k-1=0 .
~~~

Write $`n=jk+s`$, $`0\le s<k`$. With the Fibonacci numbers $`F_0=0,F_1=1`$, set $`Z_i=F_{i+3}-1`$. Then

~~~math
 \log Y_n(x)=(k-s)\log Z_j+s\log Z_{j+1}+o(n).                     \tag{1}
~~~

The error is uniform. The right-hand side without the error is the logarithm of an upper bound at every prime. In particular every such multiplier has $`Y_n(x)\ge p^{\log_2\varphi-o(1)}`$, where $`\varphi=(1+\sqrt5)/2`$. For $`k=o(n)`$ its exponent tends to $`\log_2\varphi`$. At $`k\ge n/2`$ its exponent is one. For $`n/3\le k\le n/2`$ the comparison count is exactly $`4^{3k-n}7^{n-2k}`$. In (1) the power $`x^k`$ may be either root of $`T^2-T-1`$ in the prime field. There is no requirement on the multiplicative index of $`x`$ or on its order. The onset may depend on $`U`$.

## Comparing full-width supports at many polynomials at once

On each dyad $`X=2^h<p<2X`$, let $`\mathcal P_X`$ be a finite list of monic irreducible integer polynomials and put

~~~math
             B_X=1+\sum_{P\in\mathcal P_X}
                    \big(\deg P+\log M(P)\big).
~~~

Here $`M`$ denotes Mahler measure. For each $`P`$ take a complex root $`\alpha`$ and let $`K_n(P)`$ count the distinct native binary endpoints at $`\alpha`$. For all but $`O(X/(\log X)^2)`$ primes on the dyad, every residue root $`x`$ of every polynomial on this list satisfies

~~~math
  \frac{1}{K_n(P)}\ \le\ \frac1{Y_n(x)}\ \le
  \ \frac1{K_n(P)}+O\!\left(\frac{B_X(\log X)^2}{X}\right).           \tag{2}
~~~

All constants are absolute. The native count is independent of the complex root by irreducibility. Every native equality descends to a residue root, proving $`Y_n(x)\le K_n(P)`$. For the reverse estimate, fix exactly one binary word for each native endpoint and sample independently and uniformly from the selected representatives twice. Here $`n=h+1`$ is constant on the dyad. Any two different representatives have a difference polynomial $`W`$ with a nonzero integer resultant with $`P`$. Its absolute value is at most $`n^{\deg P}M(P)^{n-1}`$ by evaluation at the complex roots. A dyadic prime where these representatives collide at *any* root of $`P`$ divides that resultant. The number of such primes is $`O(\deg P+\log M(P))`$ since $`n=O(\log X)`$.

For each $`P`$ let $`b_{p,P}`$ be the probability of picking different representatives that collide at any root modulo $`p`$. Sum over dyadic primes and interchange the finite sums with the expectation for that particular $`P`$. The bound on prime divisors gives $`\sum_p\sum_P b_{p,P}=O(B_X)`$. By Markov's inequality the inner sum is $`O(B_X(\log X)^2/X)`$ outside the stated exceptional set. At each specified root the collision probability is at most $`1/K_n(P)+b_{p,P}`$ and at least $`1/Y_n(x)`$ by Cauchy–Schwarz. This proves (2). In particular, whenever $`B_X=X^{o(1)}`$, the logarithms of the two counts differ by $`o(n)`$ uniformly at all the marked roots, since $`K_n(P)\le2^n<2p`$. If $`K_n(P)\le p^{1-\epsilon}`$ for fixed $`\epsilon>0`$, then even the ratio $`Y_n(x)/K_n(P)`$ tends to one with error $`O(p^{-\epsilon+o(1)})`$. The prime number theorem and summation over dyads turn the discarded sets into a single density-zero exception.

For example, take all irreducible factors of $`Q(T^k)`$ for $`1\le k\le V`$ and for monic integer polynomials $`Q`$ on a dyadic list. The sum of the degrees at each $`k,Q`$ is at most $`k\deg Q`$, and the sum of the log measures is at most $`\log M(Q)`$ by multiplicativity and $`M(Q(T^k))=M(Q)`$. Thus (2) applies simultaneously with $`B_X\ll1+V^2\sum_Q(\deg Q+\log M(Q))`$. Even when $`V=X^{\kappa+o(1)}`$ and this last sum over $`Q`$ is $`X^{o(1)}`$, for $`0\le\kappa<1/2`$ we obtain $`Y_n(x)\ge\tfrac12\min(K_n(P),p^{1-2\kappa-o(1)})`$ outside a density-zero set. Each $`P`$ may use its own sampling law.

## The native count is explicit for every radical

Let $`\alpha^k=\varphi`$ and $`K=\mathbb Q(\sqrt5)`$. The units in $`K`$ are exactly $`\pm\varphi^a`$ for integers $`a`$. Indeed $`\varphi`$ has norm $`-1`$. After adjusting a unit by its sign and a power of $`\varphi`$, its positive real value $`t`$ lies in $`[1,\varphi)`$. If its norm is $`1`$ its integer trace is $`t+t^{-1}\in[2,\sqrt5)`$, forcing $`t=1`$. For norm $`-1`$ the integer trace is $`t-t^{-1}\in[0,1)`$, again forcing $`t=1`$.

The field $`K`$ is contained in $`\mathbb Q(\alpha)`$ and $`\alpha`$ is a unit. Write $`e=[\mathbb Q(\alpha):K]`$. Its relative norm $`u`$ satisfies $`u^k=\varphi^e`$. The unit description forces $`k\mid e`$, and $`e\le k`$ from $`T^k-\varphi`$. Thus $`e=k`$ for every positive $`k`$, including multiples of four. This proves that $`T^{2k}-T^k-1`$ is irreducible, without a restriction on the prime factors of $`k`$. The powers $`1,\ldots,\alpha^{k-1}`$ are linearly independent over $`K`$. Splitting the binary positions by their residues modulo $`k`$ therefore gives a product of independent choices. Exactly $`s`$ classes have $`j+1`$ positions and the other $`k-s`$ have $`j`$ positions. Their scalar endpoint counts are $`Z_{j+1}`$ and $`Z_j`$, respectively, once the following count for $`\varphi`$ is known.

At width $`i`$ replace adjacent occupied positions $`t-1,t`$ by position $`t+1`$ using $`\varphi^{t-1}+\varphi^t=\varphi^{t+1}`$. Choose the upper end of a run of at least two occupied sites, so that $`t+1`$ was empty. The number of occupied positions decreases. The resulting binary expansion has no adjacent ones and uses only positions $`0,\ldots,i`$, since the original value is at most $`\sum_{t<i}\varphi^t=\varphi^{i+1}-\varphi`$. Such expansions are unique: the largest possible sum from nonadjacent sites below a position $`t`$ is strictly less than $`\varphi^t`$ by the alternating geometric series.

Of all the nonadjacent words on $`0,\ldots,i`$, exactly the largest, occupying $`i,i-2,\ldots`$, is missing. Its sum exceeds $`\varphi^{i+1}-\varphi`$ by $`1`$ if $`i`$ is even and by $`\varphi-1`$ if $`i`$ is odd. For any other such word containing $`i`$, the chain of occupied positions $`i,i-2,\ldots`$ first misses a nonnegative position. Starting with the lowest occupied site just above that gap and moving up the chain, split each occupied site $`t`$ into $`t-1,t-2`$. Both sites are vacant at each split, by nonadjacency and the preceding split. This gives an original binary word of width $`i`$. Words lacking $`i`$ already fit. There are $`F_{i+3}`$ nonadjacent words on $`i+1`$ positions, by conditioning on the last position. Hence $`Z_i=F_{i+3}-1`$, including $`Z_0=1`$. In particular $`Z_i\ge F_{i+2}\ge\varphi^i`$, and $`\log Z_i=i\log\varphi+O(1)`$.

This proves the native formula. For $`k\le U(p)=p^{o(1)}`$ take $`V`$ to be the largest integral cutoff on the dyad and use (2) with $`Q=T^2-T-1`$. Its budget is $`X^{o(1)}`$, proving (1). If $`k\ge n/2`$ all nonempty classes have one or two sites, where there is no collision. For the larger polynomial cutoff $`k\le p^{\kappa}`$ with $`\kappa<1/2`$, the same proof gives the lower bound in (2) with the explicit Fibonacci product and loss exponent $`1-2\kappa`$.

## A continuum of exponents among generators of the same subgroup

There is a set of relative density one among the primes splitting in $`\mathbb Q(\sqrt5)`$ such that, for either residue root $`b`$ of $`T^2-T-1`$ and $`H=\langle b\rangle\subset\mathbb F_p^\times`$,

~~~math
 \sup_{t\in[\log_2\varphi,1]}\ \min_{\langle x\rangle=H}
                  \left|\frac{\log Y_n(x)}{\log p}-t\right|\longrightarrow0.
~~~

Every tested multiplier can thus have the same order at each prime. These orders exceed $`n`$ at sufficiently large retained primes. Indeed a reduction of $`b`$ of order $`i\le n`$ would give a prime divisor of $`\mathop{\mathrm{Res}}(T^2-T-1,T^i-1)`$. This integer is nonzero and has log absolute value $`O(i+1)`$. The product for $`1\le i\le n`$ excludes $`O(n^2/\log X)`$ primes on the dyad. The splitting primes have density one half, by the prime number theorem in the two invertible residue classes $`\pm1`$ modulo five. [Prime number theorem in arithmetic progressions](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_pset9.pdf#page=7)

To prove the exponent assertion, let $`k/n\to\lambda>0`$. Put $`j=\lfloor1/\lambda\rfloor`$. Formula (1), with $`U(p)=2n`$ and $`0<\lambda\le1/2`$, gives the limiting exponent

~~~math
 E(\lambda)=((j+1)\lambda-1)\log_2 Z_j+
                 (1-j\lambda)\log_2 Z_{j+1} .
~~~

The two adjacent formulas coincide at every reciprocal integer. The function extends continuously to $`E(0)=\log_2\varphi`$, by $`\log Z_j=j\log\varphi+O(1)`$, and $`E(1/2)=1`$. Its image contains the entire interval between the endpoints.

Fix one such $`\lambda>0`$ and on each dyad take the first two primes $`k_1,k_2`$ larger than $`\lambda n`$. Both have $`k_i/n\to\lambda`$ by the prime number theorem. At most $`O_\lambda(X/n^2+1)`$ integers on the dyad equal one modulo $`k_1k_2`$. At all remaining primes at least one of $`k_1,k_2`$ is coprime to $`p-1`$. For that $`k`$ the power map is an automorphism and its unique preimage $`x`$ of $`b`$ generates the same subgroup. Equation (1) therefore realizes $`E(\lambda)+o(1)`$ at almost every splitting prime, for either $`b`$. At $`\lambda=0`$ use $`k=1`$.

For each integer $`a\ge1`$, choose a fixed finite set of values of $`\lambda`$ whose images are $`1/a`$-dense in the asserted interval. The finite union of exceptional sets on a dyad has relative size tending to zero. Choose increasing dyadic starting indices $`h_a`$ beyond which this relative size is at most $`1/a`$ and the approximation error for this finite set is at most $`1/a`$, also excluding the small-order primes and the exceptions of (2). On dyads with $`h_a\le h<h_{a+1}`$ use the corresponding finite set. The discarded primes have relative density zero and the distance bound is $`2/a`$. At the large indices producing interior points one may have $`[\langle x\rangle:\langle x^k\rangle]=1`$ even though $`k\to\infty`$; the proof of (1) permits this.

## The interval for a fixed unit and for the degree-ten Salem number

Let $`\beta`$ be any fixed nontorsion algebraic unit with monic irreducible polynomial $`Q`$ of degree $`d`$. Write $`A_i(\beta)`$ for its ordinary binary support, including $`|A_0|=1`$. The limit $`h_\beta=\lim_{i\to\infty}(\log |A_i(\beta)|)/i`$ exists by subadditivity. Among primes where $`Q`$ has a residue root, a set of relative density one has the following property, simultaneously for **every** such root $`b`$. The generators of $`\langle b\rangle`$ have binary exponents approaching every point of $`[h_\beta/\log2,1]`$ in the same uniform distance sense as above. All their orders exceed $`n`$. Primes with a residue root have positive density by Chebotarev, since they include those splitting completely in a splitting field of $`Q`$. The property of having a root is itself determined away from finitely many primes by whether Frobenius fixes a root. The exceptions for order at most $`n`$ are bounded by the same resultant product with $`Q`$, of log absolute value $`O_Q(n^2)`$. [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)

In the unit group of $`K=\mathbb Q(\beta)`$ modulo torsion write $`a\ge1`$ for the greatest common divisor of the coordinates of $`\beta`$ in a free basis. For a prime $`k\nmid a`$ and $`\alpha^k=\beta`$, taking the norm from $`K(\alpha)`$ to $`K`$ gives $`k\mid ae`$ where $`e=[K(\alpha):K]`$. Thus $`e=k`$ and $`Q(T^k)`$ is irreducible of degree $`kd`$. The two primes exceeding $`\lambda n`$ used above eventually exceed $`a`$. The same proof of (1) applies along those prime indices with $`Z_i=|A_i(\beta)|`$. The continuous piecewise linear exponent formula extends to $`\lambda=0`$ with value $`h_\beta/\log2`$ by the defining limit. At $`\lambda=1/d`$ it equals one because the first $`d`$ powers of $`\beta`$ are linearly independent. For the endpoint at zero take $`k=1`$ in (2). The same dyadic choice of prime exponents and the finite-net argument now apply on $`[0,1/d]`$.

In particular take $`\beta=\tau=1.1762808\ldots`$, the real exterior root of the degree-ten Salem polynomial $`T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. In this case $`h_\tau=\log\tau`$. For the lower bound, the largest gap between consecutive elements of $`A_i(\tau)`$ is at most one for $`i\ge1`$. At $`i=1`$ it equals one. To pass to $`i+1`$, adjoin the translate by $`\tau^i`$ of the whole support. Its first point lies at most one beyond the previous maximum since $`\tau^i-\sum_{t<i}\tau^t\le1`$ for $`1<\tau<2`$. Each of the two sets has gaps at most one throughout its own span, giving the assertion for their union. Consequently $`|A_i(\tau)|\ge1+\sum_{t<i}\tau^t`$. For the upper bound place $`\mathbb Z[\tau]`$ in its real and complex embedding space as a fixed full lattice. At the exterior embedding all sums have magnitude $`O_\tau(\tau^i)`$, at the interior real embedding $`O_\tau(1)`$, and at each of the eight real coordinates from the four complex pairs $`O(i)`$. Disjoint translates of a bounded fundamental parallelepiped enlarge these box sides by constants, giving $`|A_i(\tau)|=O_\tau((i+1)^8\tau^i)`$. The matching exponential rates prove the claimed limit. In particular a single high-order subgroup supplies the full interval $`[\log_2\tau,1]`$ of limiting original binary exponents at the retained primes. This interval concerns the choice of generator; a global lower bound for all generators is still open.

The interval of exponents also occurs on a positive-density set of primes at orders strictly above the square root and at most half the group order. Take primes splitting completely in the splitting field of $`Q`$ with the square roots of all its roots adjoined. Each residue root $`b`$ is a square, hence has order at most $`(p-1)/2`$. For fixed $`Q`$, the product of the nonzero resultants of $`Q`$ with $`T^i-1`$ through $`i\le\sqrt X/\log X`$ has log absolute value $`O_Q(X/(\log X)^2)`$ on a dyad. Its prime divisors remove a vanishing proportion of primes. The shifted-prime divisor estimate then removes the narrow interval up to $`\sqrt p`$ for divisors of $`p-1`$. Intersecting with the preceding density-one set preserves the positive density of the splitting primes. All generators used for a given $`b`$ have its exact order. [Removing the narrow interval of divisors](ordinary-subset-sum-growth-through-orders-above-the-square-root.md#removing-the-remaining-narrow-interval-of-divisors)

## Exact comparison at every prime for small indices

The Fibonacci product in (1) holds **exactly at every prime** with a marked root if

~~~math
                  \varphi^n(k\varphi^4)^k\lt p .
~~~

In particular, fix any $`c<\log(2/\varphi)`$. For all sufficiently large odd primes this includes every positive $`k\le cn/\log n`$. To see this take a signed binary difference $`W`$, and evaluate it at the $`k`$ complex roots of $`T^k=\varphi`$. Splitting the positions into lanes modulo $`k`$, these evaluations are the unnormalized discrete Fourier transform of $`k`$ numbers. In lane $`r`$, the absolute value is at most $`\varphi^{r/k}\sum_{t:\,r+kt<n}\varphi^t\le\varphi^2\varphi^{n/k}`$. Parseval and the arithmetic-geometric mean inequality bound the product of the $`k`$ absolute values by $`(\sqrt{k}\,\varphi^2)^k\varphi^n`$. At the $`k`$ roots of $`T^k=-1/\varphi`$ each lane has magnitude at most $`(1-1/\varphi)^{-1}=\varphi^2`$. The product over these roots is at most $`(\sqrt{k}\,\varphi^2)^k`$. Multiplying gives the displayed bound for the absolute norm. Any new modular collision would make this nonzero integer a multiple of $`p`$, proving exact comparison.

There is also an **every-prime exponential bound throughout $`k\le Cn`$**, for each fixed $`C`$, valid more generally for $`Q(x^k)=0`$ at an eligible $`x`$ when $`Q`$ is the fixed minimal polynomial of any nontorsion unit $`\beta`$. Its exponent may depend on $`Q`$ and $`C`$. In fact for any sequence with $`g=(\log Y_n(x))/n\to0`$ one must have

~~~math
                      \liminf (k/n)g\ \ge\ \frac{\log2}{\deg Q} .
~~~

Let $`a`$ be the unit-group content defined above. For an algebraic $`\alpha`$ with $`\alpha^k=\beta`$, the same norm argument at an arbitrary positive $`k`$ gives $`k\mid a[K(\alpha):K]`$. Heights give $`\log M(\alpha)=[K(\alpha):K]\log M(\beta)/k\ge(\log M(\beta))/a>0`$. This holds over every conjugate of $`\beta`$. Along a sequence with $`g\to0`$, the all-prime inverse gives a marked unit polynomial $`P`$ of degree $`d=o(n)`$ and logarithmic measure $`H\le(1+o(1))g`$. Thus $`P`$ has no common root with $`Q(T^k)`$ eventually. Evaluating $`Q(T^k)`$ at each conjugate of a root of $`P`$ gives

~~~math
            \log p\le\log|\mathop{\mathrm{Res}}(P,Q(T^k))|
                    \le d\log\|Q\|_1+k(\deg Q)H .
~~~

The asserted lower limit follows since $`\log p/n\to\log 2`$. A sequence with $`k\le Cn`$ and $`g\to0`$ is impossible. [All-prime inverse for the original word, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For the golden-ratio equation, eligibility is automatic for all sufficiently large primes, uniformly in $`k`$. If $`b=x^k`$ had order $`s<n`$, its marked norm $`|N(\varphi^s-1)|`$ would be a nonzero multiple of $`p`$ of size at most $`4\varphi^s\le4\varphi^n<p`$. Thus $`\mathop{\mathrm{ord}}_p(x)\ge\mathop{\mathrm{ord}}_p(b)\ge n`$.
