# One fixed power removes every bounded-arity test on a small-measure line

Given integers $`s\ge2`$ and $`C\ge1`$, there is an effective integer $`K=K(s,C)`$ with the following property. From **any** nontorsion algebraic unit of logarithmic Mahler measure $`H`$, one obtains a unit $`w`$ of the same measure such that **every** $`w^k`$, $`k\ge K`$, avoids all nonzero integer Laurent polynomial relations with at most $`s`$ terms and coefficient moduli at most $`C`$. Its logarithmic measure is exactly $`kH`$. Thus one may use the same exponent $`K`$ for every input, at cost $`K H`$.

The earlier construction selects an escaping prime exponent separately for each input, at a logarithmic-measure cost $`O_{s,C}(H\ln(2+1/H))`$. It already proves the qualitative obstruction from local grid balls and gives estimates when $`s,C`$ grow. The point of the fixed exponent here is the linear cost for fixed tests and the simultaneous conclusion at all larger exponents. [Earlier relation removal and local grid balls](../../solved-conjectures/research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md)

## The stable power field and the threshold

Partition the conjugates of the input unit $`a`$ according to whether their ratio is a root of unity. The normal closure acts transitively on the classes, which therefore all have the same cardinality $`e`$. Let $`w`$ be the product of the class containing $`a`$. Every class product is the $`e`$th power of any representative times a root of unity. If two products had torsion quotient, the $`e`$th power of the ratio of the representatives would be torsion, so the two classes would coincide. Consequently the class products are exactly the distinct conjugates of $`w`$, and they remain distinct after every positive powering. It follows that $`\mathbb Q(w^k)=\mathbb Q(w)`$ for all $`k\ge1`$. The members of a class have the same modulus at this embedding. Its contribution to the log measure is exactly the positive log modulus of its product, proving $`H(w)=H(a)`$ and $`H(w^k)=kH(a)`$. The product $`w`$ is again a nontorsion unit. [Power-stable representative of the same measure](../../solved-conjectures/research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md#a-prime-exponent-that-eliminates-all-sparse-relations)

Let $`J_{s,C}`$ be the effective constant in the bounded-arity division-line comparison. If $`w^k`$ has one of the specified relations, that comparison gives $`H(w^k)\le J_{s,C}H(w)`$. Since $`H(w)>0`$, this forces $`k\le J_{s,C}`$. Taking $`K=\lfloor J_{s,C}\rfloor+1`$ proves the theorem. In particular $`\beta=w^K`$ and all $`\beta^v`$ for $`v\ge1`$ pass the tests with no restriction on their exponent spans over the number field. [Division-line comparison, equation (4)](a-bounded-arity-collision-controls-the-degree-at-every-common-stride.md#an-exponent-bound-on-the-entire-rational-division-line)

## The equivalent finite-field obstruction

Set $`n=\lfloor\log_2p\rfloor`$ and let $`S_n(x)`$ consist of all binary subset sums of the first $`n`$ powers of $`x\in\mathbb F_p^\times`$. The failure of Lehmer's conjecture is equivalent to the following assertion. For every $`\epsilon>0`$, $`A\ge1`$ and fixed $`s,C`$ as above, a positive fraction of the primes in **every** sufficiently large dyadic interval have a multiplier $`x`$ of order greater than $`p^{1/3}`$ such that

```math
 \frac{\ln|S_n(x)|}{n}<\epsilon,\qquad
 Q(x^v)\ne0\pmod p
 \quad\text{whenever }v\ge1,\quad v\deg Q\le An .                         \tag{1}
```

Here $`Q`$ ranges over all nonzero integer polynomials with the specified term and coefficient bounds. One may always trim an initial monomial. The lower bound on prime proportion may depend on the parameters. In fact one can require a consecutive interval of any prescribed length $`L`$ of powers of a single mark to satisfy (1) on those primes.

Assume failure. Fix $`K,L`$, put $`k_1=K+L-1`$, and take the stable $`w`$ with $`k_1 H(w)<\min(\epsilon/2,(\ln2)/(2A))`$. At any reduction root $`t`$ of $`w`$ set $`x=t^k`$ for $`K\le k\le k_1`$. Native nonvanishing gives, for $`d=[\mathbb Q(w):\mathbb Q]`$,

```math
 1\le |N_{\mathbb Q(w)/\mathbb Q} Q(w^{kv})|
       \le (Cs)^d\exp(An kH(w))\lt p
```

for all sufficiently large primes, uniformly in the indicated window. A modular zero would make this norm divisible by $`p`$. Also $`|S_n(t^k)|\le O_{w,k}((n+1)^d)\exp(nkH(w))`$: pack the distinct algebraic integer sums in the fixed order lattice in its conjugate embedding space. At an embedding $`\sigma`$ the radius is at most $`n\max(1,|\sigma w^k|^{n-1})`$, the product over embeddings gives the stated bound, and thickening by a fixed fundamental cell changes only the constant. Thus every power in the finite interval has the required ordinary support.

Chebotarev's theorem gives a positive proportion of completely split primes in every sufficiently large dyadic interval $`(X,2X]`$ for the fixed normal closure. Discard dyadic primes dividing the product of the nonzero integers $`N(w^j-1)`$ for $`1\le j\le k_1(2X)^{1/3}`$. Its log absolute value is $`O_{w,k_1}(X^{2/3})`$, since each factor has log absolute value at most $`d\ln2+jH(w)`$. It removes $`O_{w,k_1}(X^{2/3}/\ln X)`$ dyadic primes. Every reduction root $`t`$ at a remaining split prime has order greater than $`k_1 p^{1/3}`$. The indicated powers are distinct and each has order greater than $`p^{1/3}`$. [Split-prime order sieve](../../solved-conjectures/research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md#transferring-the-test-to-the-whole-logarithmic-window)

Conversely, arbitrarily small ordinary support exponents at such high-order marks imply failure even without the local tests. The negative log peak divided by $`n`$ is at most $`\ln|S_n(x)|/n`$, and the every-prime inverse at a sufficiently small peak rate gives a nontorsion unit of log measure $`O(\epsilon)`$. By choosing $`s,C,A,L`$ successively larger and $`\epsilon`$ successively smaller, (1) also gives a diagonal sequence with all these test bounds tending to infinity. This last assertion supplies arbitrarily large primes for each fixed list of parameters and imposes no density bound uniform in that list. [Every-prime height inverse, equation (2)](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)

## What the Hamming-ball pigeonhole gives on one progression

Fix any set of $`m`$ sites in the original word, including the sites of any progression in $`[0,n)`$. Put $`E=-\ln\max_a\Pr(U(x)=a)`$ for a fair binary word $`U`$. If two distinct readings of those sites never have the same endpoint while differing at $`2r`$ or fewer sites, then

```math
              \sum_{j=0}^{\min(r,m)}\binom mj\le e^E.                     \tag{2}
```

Indeed, slice a largest endpoint fiber by the bits on all the other sites. The average density of the slices in the $`m`$-cube is $`e^{-E}`$, so one slice has at least that density. Its minimum Hamming distance is at least $`2r+1`$. The radius-$`r`$ balls around its words are disjoint, proving (2). Thus exceeding the right side forces a collision of arity at most $`2r`$; for fixed $`r`$ the logarithm of the left side is at most $`O_r(\ln(2n))`$ at every stride. By (1), a theorem forcing a bounded-arity return on some progression from a sufficiently small ordinary rate would imply Lehmer’s conjecture itself.

## Identical local Cayley balls at slow and near-full multipliers

Fix $`r\ge1`$ and use $`s=C=2r+1`$ and $`A=1`$ in (1). In the additive Cayley graph at each slow mark, label steps by $`\pm x^j`$, $`0\le j<n`$. The map $`z\mapsto\sum_{j<n} z_jx^j`$ identifies the induced radius-$`r`$ ball about zero in $`\mathbb Z^n`$, with coordinate step labels, with the induced radius-$`r`$ ball about zero in this graph. Two distinct grid vertices in the ball cannot be identified since their difference would be a nonzero kernel vector of $`\ell^1`$ norm at most $`2r`$. An extra labeled edge between ball vertices gives such a vector with norm at most $`2r+1`$. Every path of length $`r`$ or less lifts by its labels. In particular closed walks at the root have exactly the grid counts through length $`2r+1`$, since at those lengths a zero displacement can only be a zero grid vector.

At the very same prime, a positive fraction of all multipliers $`y`$ have the identical labeled ball and have reciprocal fair collision probability $`K_2(y)\gg p/n`$, hence $`|S_n(y)|\gg p/n`$. Indeed for two independent fair words $`U,V`$, the event of equality as words has probability $`2^{-n}`$. Every other difference has at most $`n-1`$ roots modulo $`p`$. Therefore

```math
 \frac{1}{p-1}\sum_{y\ne0}\frac1{K_2(y)}
             \le 2^{-n}+\frac{n-1}{p-1}.
```

At least half the marks have collision probability at most twice this mean. Excluding any nonzero polynomial of degree below $`n`$, arity at most $`2r+1`$ and coefficient moduli at most $`2r+1`$ as a relation removes $`O_r(n^{2r+2})`$ marks, by counting such polynomials and roots. The marks of order at most $`p^{1/3}`$ remove at most $`\sum_{j\le p^{1/3}}j=O(p^{2/3})`$ more. These two deletions leave at least $`(1/2-o(1))(p-1)`$ near-full high-order marks with exactly the same labeled ball as the slow mark. This strengthens the size bound on the comparison support when the two orders can differ. The earlier same-order construction gives a separate comparison preserving the order. [Same-order pairing](../../solved-conjectures/research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md#a-second-generator-of-the-same-order)
