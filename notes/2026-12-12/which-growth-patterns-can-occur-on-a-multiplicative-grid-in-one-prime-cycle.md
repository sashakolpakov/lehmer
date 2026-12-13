# Which growth patterns can occur on a multiplicative grid in one prime cycle

Let $S_n(z)$ be the ordinary binary subset sums of $1,z,\ldots,z^{n-1}$. Fix a finite set of nonzero integer vectors $v$ in $r$ dimensions. Label each slow or fast, using the same label on rationally proportional vectors. There are primes of positive lower density with simultaneous choices $z_1,\ldots,z_r\in\mathbb F_p^\times$ for which the following holds. Write $z^v=\prod z_j^{v_j}$ and $m=\lfloor(\log_2p)/2\rfloor$. Every tested multiplier has order greater than $p^{1/3}$.

* At every slow $v$ one has $\log |S_m(z^v)|=m\log\lambda+O(\log m)$, where $\lambda=1.176280818\ldots$ is Lehmer's Salem number.
* At every fast $v$ all $2^m$ words have different sums.

The finite grid and its labels are fixed before the prime varies. They may be arbitrarily large. The constants and the positive proportion of primes may depend on them. In fact the same construction works at every width up to $(1-\eta)\log_3p$ for any fixed $0<\eta<1$, outside a zero-density set of the splitting primes used below. At the slow directions there is also an exact formula for the first collision. [Lehmer's polynomial and its conjugates](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf)

For example, one may require $z_1,z_2,z_1/z_2$ to be slow and $z_1z_2$ to have all words distinct. One may specify the outcomes independently at every primitive slope in an arbitrarily large two-dimensional grid. The generators can all be powers of one common generator of a subgroup. There is a corresponding statement for one list of consecutive powers: among $x^{K+1},\ldots,x^{K+t}$ any prescribed slow and fast pattern occurs. Here $K$ can be chosen before $p$. This latter claim also follows by taking the two-generator slopes $(1,j)$ in the explicit construction below with coefficient pairs $(1,0),(0,1)$.

## Separating the integer exponents

Choose two integer vectors $a,b$ such that $A_v=a\cdot v\ne0$ at every tested $v$, and $A_v B_u-A_u B_v\ne0$ for each nonproportional pair, where $B_v=b\cdot v$. One first avoids finitely many hyperplanes for $a$. For this $a$, the condition on $b$ excludes finitely many proper hyperplanes since $A_v u-A_u v\ne0$ for a nonproportional pair. For a large positive integer $K$ set

```math
            E_v=|KA_v+B_v|,\qquad R=\mathop{\rm lcm}_{u\ {\rm slow}} E_u .
```

An empty least common multiple is one. At a slow label $E_v$ divides $R$. At a fast label,

```math
  \gcd(E_v,R)\ \mid\ \mathop{\rm lcm}_{u\ {\rm slow}} |A_v B_u-A_u B_v|.
```

Indeed the gcd with a least common multiple is the least common multiple of the individual gcds, each of which divides the indicated determinant. Thus the reduced numerator $E_v/\gcd(E_v,R)$ grows without bound at every fast label as $K$ grows. This construction assigns all labels at once.

## Computing the ordinary word count

Let $\beta$ be a nontorsion algebraic unit with $K_0=\mathbb Q(\beta^j)=\mathbb Q(\beta)$ for every $j\ge1$, primitive in $\mathcal O_{K_0}^\times$ modulo roots of unity. Fix $w^R=\beta$ and use $z_i=w^{K a_i+b_i}$ natively. For $E=E_v$ set $g=\gcd(E,R)$, $a'=R/g$ and $b'=E/g$. The word count at an inverse is the same by reversal. At $w^E$ the binary positions split into $a'$ independent residue classes, each with ordinary multiplier $\beta^{b'}$.

Indeed $T^{a'}-\beta$ is irreducible over $K_0$ by the binomial irreducibility criterion. Primitivity excludes every prime power obstruction, including the exceptional fourth-power case $\beta=-4c^4=-(2c^2)^2$. The element $w^g$ therefore has degree $a'$ there. Its $`b'`$th power $w^E$ generates the same extension by Bézout, since $(w^g)^{a'}=\beta$. Moreover $(w^E)^{a'}=\beta^{b'}$ generates $K_0$ over the rationals. The first $a'$ powers of $w^E$ are linearly independent over $K_0$. Splitting by the exponent modulo $a'$ thus gives an exact Cartesian product of the word partitions at $\beta^{b'}$, with component lengths $\lfloor n/a'\rfloor$ or $\lceil n/a'\rceil$. [Binomial irreducibility for primitive units](../../solved-conjectures/research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md)

At a fast label choose $K$ large enough that a conjugate of $\beta^{b'}$ has modulus at least two. The largest differing term then dominates all preceding terms of a finite signed word. Every component is injective at all widths. At a slow label $b'=1$ and $a'=R/E_v$. If the first collision at $\beta$ has width $n_0$, the first collision here has width exactly $a'(n_0-1)+1$.

## An unconditional source with a known rate

For $\beta=\lambda$, the unique conjugate of largest modulus shows $\mathbb Q(\lambda^j)=\mathbb Q(\lambda)$: all fibers of the conjugate map $\theta\mapsto\theta^j$ have equal size, and its fiber over $\lambda^j$ is a singleton. The field is real at its specified embedding, so the only roots of unity in it are the two signs.

To check primitivity, write $L(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. The simple root $48$ modulo $103$ has $L'(48)=21\bmod103$ and $48^{51}=-1\bmod103$. Hensel lifting embeds the field in $\mathbb Q_{103}$ at this root. The reduction excludes a square root of $\lambda$, while the positive real embedding excludes a square root of $-\lambda$. For an odd prime $q$ a $`q`$th root up to sign would give a positive real $\alpha\in\mathbb Q(\lambda)$ with $\alpha^q=\lambda$. Its degree is ten and its conjugates consist of $\alpha,\alpha^{-1}$ and eight points on the unit circle. Here the second real embedding of $\mathbb Q(\lambda)$ is real also on $\alpha$, and $q$ is odd. The degree-five totally real algebraic integer $t=\alpha+\alpha^{-1}$ has four remaining conjugates in $[-2,2]$. Consequently

```math
       1\le |N_{\mathbb Q(t)/\mathbb Q}(t-2)|
                \le 4^4(\alpha-1)^2/\alpha <1 ,
```

since $\lambda<1.18$ and $\alpha\le\lambda^{1/3}<1.057$. This contradiction proves primitivity.

The native set $S_n(\lambda)$ has $\log |S_n(\lambda)|=n\log\lambda+O(\log(2n))$. For the lower bound the unit intervals starting at its elements cover the whole interval from zero to $1+\sum_{i<n}\lambda^i$. Induct on $n$ using $\lambda^n\le1+\sum_{i<n}\lambda^i$. For the upper bound the one expanding coordinate of each sum is $O(n\lambda^n)$ and its other coordinates are $O(n)$. Counting the fixed order lattice in this box gives the stated exponent. The exact Cartesian product transfers this rate to every designated slow label. The signed polynomial $L$ itself gives a width-11 collision, and its degree excludes every shorter collision. Thus the slow labels have first collision at width $10R/E_v+1$.

## Returning to a single prime cycle

Fix the construction, then take rational primes splitting completely in the normal closure of $\mathbb Q(w)$. Their proportion tends to a positive constant by Chebotarev. Choose a common reduction. To obtain order greater than $p^{1/3}$ exclude primes in $[Y,2Y]$ dividing the norms of $(w^{E_v})^j-1$ for any $1\le j\le(2Y)^{1/3}$ and any tested $v$. The sum of log norms is $O_w(Y^{2/3})$ with constants depending on the finite exponent list; finitely many units and their inverses occur. This removes a zero proportion.

A nonzero signed-word value of width $n$ at a fixed tested algebraic unit has absolute norm at most $n^d M^{n-1}$ in its native degree $d$ and measure $M$. For $n\le(1-\eta)\log_3(2Y)$ this norm has $O(1)$ prime divisors in the dyad. There are $O(Y^{1-\eta})$ signed words through the largest such integer width. Discard their exceptional prime divisors over all the finitely many targets. Every native nonzero difference now stays nonzero, while every native collision reduces to a collision. This transfers all the partitions simultaneously, including at $m$ on choosing $\eta$ sufficiently small.

## A single generator with a long interval of maximal growth

More generally, at a fixed rational power $\lambda^{a/b}$ in lowest terms, with $b>0$, the exact limiting native support rate is
```math
           \lim_{n\to\infty}n^{-1}\log |S_n(\lambda^{a/b})|
                           =\min(\log2,\ |a|\log\lambda).
```
For $a\ne0$ use the $b$ independent lanes and reversal. If $\lambda^{|a|}<2$, apply the interval and embedding bounds above at $\lambda^{|a|}$, which has one expanding conjugate. If $\lambda^{|a|}\ge2$, dominance separates every word. At $a=0$ there are $n+1$ distinct sums. In particular any fixed rational choice of exponents for $z_1,\ldots,z_r$ has an explicit native rate at every direction, obtained from the numerator of the resulting reduced rational exponent. The same fixed list transfers to prime cycles as above.

One can test many exponents on the very same prime. Take a reduction $x$ of $\lambda$. At $j=1,2,3,4$ the width-$`m`$ log support is $jm\log\lambda+O(\log(2m))$. At **all** $5\le j\le p^{1/10}$ the support has exactly $2^m$ elements, outside a zero-density set of the splitting primes. Indeed $\lambda^4<2<\lambda^5$, so all the latter tests are injective natively. At exponent $j$, a nonzero signed difference has log norm at most $10\log m+(m-1)j\log\lambda$. Its number of dyadic prime divisors is $O(j+1)$. Summing over $j\le(2Y)^{1/10}$ and over the signed words through the largest dyadic width costs
```math
                         O(Y^{1/5+(\log_2 3)/2})=o(Y/\log Y)
```
primes. The four small exponents transfer deterministically by the norm bound at fixed $j$. One may also impose order exceeding $p^{1/3}$ for every listed multiplier. It suffices to discard primes where $x$ has order at most $(2Y)^{1/3+1/10}$ by the power norm sieve. Thus the long run of exact binary separation occurs inside one high-order multiplicative subgroup.

## What an arbitrarily small slow rate would imply

If Lehmer's conjecture fails, then for every $\epsilon>0$ the same finite pattern can be realized with $\log |S_n(z^v)|\le\epsilon n$ at all slow labels, simultaneously for $\lfloor\sqrt m\rfloor\le n\le m$. Choose the source before choosing $K$. A nontorsion unit of sufficiently small measure can be replaced by one of no larger measure satisfying the field and primitivity hypotheses above. For the first step take the product within each class of conjugates whose quotients are roots of unity. The classes have equal size, their products are pairwise distinct modulo torsion and their total positive log modulus is preserved. Divide the resulting unit in its native unit group modulo torsion to get a primitive class. The power field is preserved, since embeddings identifying a positive power of this primitive unit would send the previous unit to conjugates with torsion ratio. The fixed-source archimedean box bounds the slow rate by $\log M(\beta)+O(\log(2n)/n)$, with fixed constants also for its finitely many radicals. [Power-stable descent](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#ordinary-witnesses-in-the-fixed-size-window)

Conversely, even one designated slow high-order label at rates tending to zero on the short prefix $b=\lfloor\sqrt m\rfloor$ implies failure of Lehmer. A signed prefix collision gives a monic unit factor marked at that residue of degree at most $b$ and measure at most $\sqrt b$. The order cutoff excludes a cyclotomic factor. The norm bound $b^d M^{b-1}<p$ transfers the entire prefix partition to the native unit. Its support rate is bounded below by the increasing positive function $I(\log M)$ from the finite binary fiber bound, so its log measure tends to zero. [Prefix transfer](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#a-model-valid-at-this-prime) · [Finite binary fiber bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md)

Rational lines are precisely the compatibility condition in this limiting statement. For every fixed positive $j$, $|S_n(x^j)|\le |S_n(x)|^j$ by blocking the first $jn$ powers, and $|S_n(x)|\le |S_n(x^j)|^j$ by splitting the positions modulo $j$. Inversion preserves support size. Hence two proportional integer directions cannot have rates tending respectively to zero and to $\log2$. All other finite prescriptions are realized under failure of the conjecture. The existence of arbitrarily small slow rates remains open.

## Independently prescribed small rates

One can also distinguish the small rates from each other. Fix a finite list of pairwise nonproportional rational directions, and choose for each designated slow line $l$ a distinct sufficiently large prime $q_l$. A modification produces reduced numerator exactly $q_l$ at every specified vector on that line. First work modulo $q_l$: choose a vector orthogonal to that line and to no other tested line. This is possible for large $q_l$, since the finitely many other hyperplanes cut proper subspaces of the first hyperplane. Avoid primes dividing the multiplier between a tested vector and its primitive representative. Lift the vector modulo $q_l^2$ so that its scalar product with the primitive representative is divisible by $q_l$ exactly once. The Chinese remainder theorem combines these choices. Choose $b$ in the resulting class and choose $a$ divisible coordinatewise by $\prod_l q_l^2$, retaining all the nonvanishing and determinant conditions for $a,b$ by generic choices in these full-rank classes. For $E_v=|Ka\cdot v+b\cdot v|$ use $R=\mathop{\rm lcm}_{v\ {\rm slow}}(E_v/q_{[v]})$. Each marker prime is absent from $R$. Hence the reduced numerator on the corresponding line is its marker prime, and the previous determinant estimate still forces the fast numerators to grow. A list with just one rational line uses the same construction; in one dimension divisibility exactly once is imposed directly on the integer $b$.

As a consequence, suppose Lehmer fails and one prescribes a positive target $s_l$ for each slow line along a sequence of stages, with all these targets tending to zero at arbitrary relative rates. At each stage choose a primitive power-stable unit with $H$ sufficiently small compared with all its targets. By the prime number theorem one can choose distinct marker primes with $q_lH/s_l\to1$ along the stages. The native bases are now $\beta^{q_l}$ with exact measure $q_lH$ by power stability. Their support rates lie between $I(q_lH)$ and $q_lH$, where $I(h)/h\to1$ at zero, so the ordinary rates at all designated lines are $(1+o(1))s_l$. The independent lanes preserve those rates. At each stage take the prime limit after fixing the construction, and take it far enough to attain these relative errors. All remaining selected directions can simultaneously have exactly $2^m$ outputs. This constrains any proposed test comparing small ordinary rates along finitely many nonproportional multiplicative directions.
