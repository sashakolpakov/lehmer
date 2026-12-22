# Products of consecutive binary sums up to the prime size

At an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$ put

~~~math
        Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
        S=\ln|Y|,\qquad s=S/n,\qquad \lambda=\ln p .
~~~

Consider a minimizing pair $p,x$ for this $n$. We give a necessary restriction under failure of uniform exponential growth. The factors in the products use **only the first $n$ positions**. The number of factors at saturation tends to infinity. This requires a different divisor estimate from the [fixed product moments for reflection slopes](the-product-moments-of-the-small-projection-slopes.md).

## Simultaneously for all numbers of factors

Suppose uniform exponential growth fails. Take $n=2^j$. Outside a set of $j$ with finite sum of $1/j$, the following assertions hold at every minimizing pair. Here $s\to0$ and $`Y^\times=Y\setminus\{0\}`$.

Choose independent factors $`Z_i`$ in $Y^\times$. Use either the uniform distribution on distinct nonzero values or the distribution of the sum of independent fair bits conditioned to be nonzero. For every $k\ge1$, uniformly, put $L=\min(kS,\lambda)$. Then

~~~math
 \boxed{\begin{aligned}
  H_{8/3}(Z_1\cdots Z_k)&=(1+o(1))L,
  \\ -\ln\max_z\Pr(Z_1\cdots Z_k=z)&\ge (5/8-o(1))L .
 \end{aligned}}                                                       \tag{1}
~~~

Here $`H_a(\mu)=\ln(\sum_z\mu(z)^a)/(1-a)`$ for $a>1$. The first line also holds for collision entropy, Shannon entropy and log support. In particular $k=\lfloor\lambda/S\rfloor\sim(\ln 2)/s$ gives $p^{1-o(1)}$ distinct products. The same support conclusion holds even if in each factor an arbitrary subset of $Y^\times$ of size $\exp(S-o(S))$ is used, with the error uniform in the factors. The **sum** of this many copies of $Y$ has log size $(1+o(1))S$.

The proof gives a bound in terms of the finite multiplication table alone. For the number $`r_k(z)`$ of ordered factorizations of $z$ into $k$ elements of $Y^\times$,

~~~math
        \boxed{\displaystyle
         \sum_{z\ne0}r_k(z)^a=\exp(kS+o(kS))
                    \qquad(1\le k\le\lambda/S,\quad 1\le a\le8/3).}                     \tag{2}
~~~

In particular at $a=2$ this counts equal products of two ordered $k$-tuples. A fixed positive excess in the exponent on indices of divergent reciprocal sum, at even one minimizing pair per such index, would prove uniform exponential growth.

## A dissociated array with one extra ratio

There is a second restriction using just **one** extra coefficient from the same ordinary sums. Set $k=\lfloor\lambda/S\rfloor$. Remove at most $\exp((1-\eta+o(1))S)$ values from $Y$ for fixed $`0<\eta<1`$. For any sequence $`z_1,\ldots,z_{k-1}`$ of remaining values, including a constant sequence, put

~~~math
       a_0=1,\quad a_j=\prod_{l=1}^j z_l,\qquad
       Y_I=\sum_{i\in I}\{0,x^i\},\quad I\subseteq\{0,\ldots,n-1\}.
~~~

Simultaneously for every such sequence and every $I$,

~~~math
            \ln\left|\sum_{j=0}^{k-1} a_jY_I\right|
                   \ge k\ln|Y_I|-\eta kS-o(kS).                    \tag{4}
~~~

In particular one can let $\eta\to0$ sufficiently slowly and keep a $1-o(1)$ fraction of $Y$. Choose $I$ by retaining each site independently with probability $s/\ln2$. With probability tending to one this **single set** gives $`|I|\sim S/\ln2`$ and log count $(1-o(1))\lambda$ in (4) for all the retained choices of coefficients. For every remaining $z$ the array

~~~math
                    \{x^i z^j:i\in I,\ 0\le j\lt k\}
~~~

then contains at least $(1/2-o(1))n$ dissociated entries, meaning all their binary sums are distinct. This conclusion also holds with high probability if $z$ itself is sampled from the uniform binary word on $I$.

## Degree estimates on the original minimizing pairs

Use the [original prime-width theorem and its (10)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set) with its native dyadic rates $`s_j`$ and $`\Delta_j=s_j-s_{j+A}`$ for fixed $A$. Outside the exceptional set there $`s=s_j`$ and a nontorsion algebraic unit $\beta$ reducing to $x$ has degree $d$ and log measure $H$ with

~~~math
         H\le s,\qquad d\ll n\Delta_j s^{1/3}/T,\qquad T=\ln(1/s).
~~~

In addition omit the indices with $`j\Delta_j>s_j\ln^{3/2}(1/s_j)`$. Their reciprocal sum is finite. Indeed the decreasing rates tend to zero, and $1/(u\ln^{3/2}(1/u))$ is decreasing as a function of $u$ for small $u$ and integrable at zero. Integrate over $`[s_{j+A},s_j]`$ and sum in each class modulo $A$.

By the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) at $d\le n$ we have $j\gg T s^{-1/3}$. Consequently

~~~math
 \frac{d}{S}\ll \frac{s^{1/3}\sqrt T}{j}\ll\frac{s^{2/3}}{\sqrt T},
 \qquad d\ln n=o(S).                  \tag{3}
~~~

Let $K=\mathbb Q(\beta)$ and work in its full ring of integers. Put $`R_\sigma=n\max(1,|\sigma\beta|)^{n-1}`$ for each complex embedding. The native binary sums lie in the box of these radii, with

~~~math
                  \sum_\sigma\ln R_\sigma\le nH+d\ln n\le S+o(S).
~~~

Their reductions at the chosen prime give $Y$. Distinct sums have distinct reductions since the norm of a nonzero difference is at most $`\exp(S+o(S))<p`$. The [box packing bound](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds) gives $S\le nH+O(d\ln n)$, so $H\sim s$. For $k\le\lambda/S$ the box with radii $`kR_\sigma`$ likewise bounds the log size of $k$ additive copies by $S+o(S)$.

The negative log maximum mass for the ordinary binary word is $S-o(S)$ by the [ideal estimate (4)](one-random-set-of-powers-for-all-ideal-quotients.md#the-sharp-density-for-a-typical-mask) at density one. To check its hypothesis, multiply the power matrix of width $n+d$ by the Vandermonde of the conjugates. Its determinant factor has absolute value at least one by integrality of the discriminant. Hadamard on the resulting rows of powers gives $`D_{n+d}\le(n+d-1)H+(d/2)\ln(n+d)`$ in that notation. Thus $`d+E_P(n)=o(nH)`$ for the minimal polynomial $P$. Removing a zero of mass at most $\exp(-S+o(S))$ does not change the estimate.

## Generators in the first word

Write $A$ for the nonzero native binary sums. For any specified principal ideal there are at most $\exp(O(d\ln n))$ members of $A$ generating it. Indeed ratios with one fixed generator in $A$ are units, with log moduli bounded in absolute value by $O(n)$ since all moduli are bounded above by the box and the norm is at least one. Distinct log vectors are separated in maximum norm by at least $n^{-2}$ for large $n$, by the degree bound for a nontorsion ratio. Equal vectors differ only by roots of unity, of which there are at most $2d^2$ by the elementary totient bound. This is the [unit packing argument for the slope count](the-height-and-distribution-of-all-projection-slopes.md#counting-the-slopes).

To prove (4), exclude zero and elements whose native lift $u$ satisfies $`\ln |N_{K/\mathbb Q}(u)|<(1-\eta)S`$. The number of integral ideals of norm at most $B$ is at most $B^{1+1/n}\zeta(1+1/n)^d$, by bounding their Euler product above each rational prime. The generator count and (3) give the stated exceptional set size, with error uniform in $\eta$.

For each remaining $u$, any fixed residue modulo the principal ideal $(u)$ accounts for at most $\exp(\eta S+o(S))$ native digits from $`A\cup\{0\}`$ by box packing with radii $`R_\sigma`$. In the native sum with coefficients $`1,u_1,u_1u_2,\ldots`$, reduce modulo $`(u_1)`$ to recover the first digit up to this many choices. For each choice subtract that digit, divide by $`u_1`$, and continue. The last digit is determined. Thus each exact sum in $K$ has at most $\exp((k-1)(\eta S+o(S)))$ representations by digit values. All such sums have radii $`kR_\sigma^k`$ at the embeddings, so box packing at the reducing prime bounds the number of distinct exact sums in any one prime-field fiber by

~~~math
       C^d\max\{1,\exp(kS+o(kS))/p\}=\exp(o(kS)).
~~~

This proves (4).

The [ideal estimate (4)](one-random-set-of-powers-for-all-ideal-quotients.md#the-sharp-density-for-a-typical-mask) used above works at the stated retention probability since $H\le s$. Thus the conditional maximum mass is at most $\exp(-S+o(S))$ with high probability, so $`\ln|Y_I|\sim S`$. Concentration gives the size of $I$. Choose $\eta$ tending to zero slowly enough that the exceptional count times the peak tends to zero. For the rank assertion take the lexicographically least representative of every binary sum in the array of $`N=k|I|\sim n`$ entries. Each set of coordinates shattered by this family is dissociated. Otherwise two different patterns there would have the same sum, and no representative could contain the lexicographically later pattern. By Sauer–Shelah the family size is at most $`\sum_{i\le D}\binom{N}{i}`$ for largest dissociated size $D$. The lower bound $2^{N-o(N)}$ from (4) forces $D\ge(1/2-o(1))N$.

## A bound on the small prime ideals

We need the following case of the [Frobenius argument on individual blocks](small-primes-and-frobenius-on-the-blocks-of-a-degree-record.md#applying-the-power-comparison-separately-on-each-block). We prove the estimate directly so that it does not require any hypothesis on torsion quotients or the approach to the degree lower bound.

Write $J=\ln d$ and $X=\exp(T^2)$. The degree bound at $d$ gives $T=O(\ln J)$, hence $X=d^{o(1)}$. For rational primes $\ell\le X$ let $`r_\ell`$ be the number of degree-one primes of $K$ over $\ell$. Then

~~~math
                \sum_{\ell\le X}(r_\ell\ln\ell)^2\ll d^2 J^2 .        \tag{5}
~~~

Indeed $`|\mathrm N_{K/\mathbb Q}(\beta^\ell-\beta)|\ge \ell^{r_\ell}`$ by reduction at these primes. This includes ramified primes since divisibility by each distinct prime ideal of norm $\ell$ contributes at least one factor of $\ell$ to the norm. Form a confluent Vandermonde over $K$ with node $\beta$ of multiplicity $d$ and nodes $\beta^\ell$ of multiplicity $`m_\ell=\lfloor r_\ell\ln\ell/(4J)\rfloor`$. The nodes with positive multiplicity are distinct since $\beta$ is nontorsion. Write $`D=d+\sum m_\ell\le d(1+X)`$ for the matrix size. The determinant up to sign is the product of differences of distinct nodes, each raised to the product of the two multiplicities. This follows by taking divided differences in the ordinary Vandermonde before coalescing the nodes, as in the [relative resultant bound](a-relative-totient-obstruction-and-separated-windows-of-powers.md#a-relative-resultant-at-smaller-degree).

Take absolute norms and keep the factors involving $\beta$, using integrality and nonvanishing for the others. A divided derivative row of order $a$ at $z$ has Euclidean norm at most $`D^{a+1/2}\max(1,|z|)^{D-1}`$. Hadamard at all embeddings thus gives

~~~math
  d\sum_{\ell\le X}m_\ell r_\ell\ln\ell
       \le \frac{d\ln D}2\left(d^2+\sum_{\ell\le X}m_\ell^2\right)
                   + HD^2 X .
~~~

Here $\ln D\le2J$, $HD^2X\le d^{2+o(1)}$, and $`r_\ell\ln\ell\ge4J m_\ell`$. Hence $`\sum m_\ell^2\ll d^2`$. Using $`r_\ell\ln\ell\lt 4J(m_\ell+1)`$ and $X=d^{o(1)}$ proves (5).

Consequently, for $1\le k\le\lambda/S$ and $B=k^{8/3}$,

~~~math
 \sum_{N\mathfrak q\le B}(N\mathfrak q)^{-3/8}
   +k^{5/3}\sum_{B\lt N\mathfrak q\le X}(N\mathfrak q)^{-1}
        \ll \frac{dJ k^{1/3}}{\ln(2k)}=o(S).                        \tag{6}
~~~

These sums run over prime ideals of $K$. Here $B\le X$ for large inputs since $k\ll1/s$. For degree one apply (5) and Cauchy–Schwarz using

~~~math
 \sum_{2\le l\le B}\frac{1}{l^{3/4}\ln^2 l}
       \ll\frac{B^{1/4}}{\ln^2(2B)},\qquad
 \sum_{l>B}\frac{1}{l^2\ln^2 l}
       \ll\frac{B^{-1}}{\ln^2(2B)} .
~~~

These bounds follow by grouping integers in dyadic intervals. For residue degrees at least two, the number of prime ideals of norm at most $y$ is at most $d\sqrt y$, by counting underlying rational primes. Dyadic intervals therefore give a combined cost $O(d(B^{1/8}+k^{5/3}B^{-1/2}))=O(d k^{1/3})$, absorbed since $\ln(2k)\ll T\ll J$. Finally $J\ll j$, and $k^{1/3}/\ln(2k)\ll s^{-1/3}/T$ uniformly in this range by eventual monotonicity. Thus (3) gives an upper bound $O(S/\sqrt T)=o(S)$.

## Charging the assignments of prime ideals

Fix $1\le k\le\lambda/S$. For an integral ideal $\mathfrak a\ne0$ set

~~~math
  W(\mathfrak a)=\sum_{\mathfrak q}
       v_{\mathfrak q}(\mathfrak a)
             \min\left(\ln k,\tfrac38\ln N\mathfrak q\right),
~~~

over prime ideals of $K$. This weight is additive under ideal multiplication. The number of ordered factorizations of $\mathfrak a$ into $k$ integral ideals is at most

~~~math
                        \exp(W(\mathfrak a)+o(kS)).                  \tag{7}
~~~

In fact, at a prime of norm $v$ and multiplicity $b$ the count is $\binom{k+b-1}{b}\le k^b$. For $v\le B=k^{8/3}$ use instead

~~~math
             \binom{k+b-1}{b}\le v^{3b/8}(1-v^{-3/8})^{-k}
~~~

from the binomial series. The extra log cost summed over these primes is $o(kS)$ by the first sum in (6).

In the other direction the weight has the following exponential moment on the single consecutive word,

~~~math
                \sum_{a\in A}\exp(\tfrac53W((a)))
                               \le \exp(S+o(S)).                    \tag{8}
~~~

Each principal ideal in this sum has norm at most $\exp(S+o(S))$. Use the generator count above and weight all integral ideals by $(N\mathfrak a)^{-u}$ with $u=1+4/T$. The cost of undoing the latter weight is at most $\exp(S+o(S))$. The remaining sum is bounded by the Euler product

~~~math
       \prod_{\mathfrak q}
        \left(1-(N\mathfrak q)^{-u}
                 \min(k^{5/3},(N\mathfrak q)^{5/8})\right)^{-1}.
~~~

Each subtracted term is at most $2^{-3/8}$. Up to norm $X$ the log product is $o(S)$ by (6), splitting at $B=k^{8/3}$. Above $X$ it is at most

~~~math
          Cdk^{5/3}\sum_{l>X}l^{-1-4/T}\ll dk^{5/3}T X^{-4/T}=o(S),
~~~

since there are at most $d$ prime ideals of a given norm and $k\ll e^T$. This proves (8).

## Returning to the finite multiplication table

Let $r(b)$ count ordered factorizations of a nonzero algebraic integer $b$ into $k$ elements of $A$. By (7) and the generator count,

~~~math
                   r(b)\le \exp(W((b))+o(kS)).
~~~

Charge the $5/3$ power of this bound to each tuple giving $b$. Additivity of the weight and (8) give

~~~math
     \sum_b r(b)^{8/3}
       \le \exp(o(kS))
           \left(\sum_{a\in A}\exp(\tfrac53W((a)))\right)^k
       \le \exp(kS+o(kS)).
~~~

All occurring $b$ have radii $`R_\sigma^k`$. At any prescribed residue the differences belong to a prime ideal of norm at least $p$. Thus the number of distinct $b$ per residue is at most

~~~math
             C^d\max\{1,\exp(kS+o(kS))/p\}=\exp(o(kS))
~~~

by box packing. Summing in each fiber and using Hölder therefore costs only $\exp(o(kS))$ in the moment. This proves the upper bound of (2) at $a=8/3$, hence also for smaller $a$. Its lower bound follows from $`r_k(z)^a\ge r_k(z)`$.

For either law in (1), every tuple has probability at most $\exp(-kS+o(kS))$. The same holds with the stated large subsets and uniform sampling on each. Now (2) bounds the sum of the $8/3$ powers of the output masses by $\exp(-5kS/3+o(kS))$. This gives both lower bounds in (1), while the number of tuples gives the entropy upper bound. For $k>\lambda/S$ take the first $\lfloor\lambda/S\rfloor$ factors. Their log count parameter is $\lambda-O(S)=(1-o(1))\lambda$. Multiplying by additional independent nonzero factors averages permutations of the output law and can only decrease the maximum mass and the moment. This proves (1) at every longer length.

The linear dissociation result uses a second ratio drawn from the ordinary sums. We have not obtained a linear dissociated subset of the original consecutive powers alone or a contradiction from the multiplication table.
