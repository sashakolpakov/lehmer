# How many ordinary binary factorizations can be polynomial identities?

Let $B_n$ be the nonzero polynomials of degree less than $n$ with coefficients in $`\{0,1\}`$. Write $D_n$ for the maximum, over nonzero $F\in\mathbb Z[T]$, of the number of ordered pairs $(U,V)\in B_n^2$ with $UV=F$. For an absolute constant $C$ and all $n\ge2$,

```math
                        D_n\le \exp(C\sqrt n).
```

This bounds how much of the multiplicative fiber of ordinary subset sums can come from a single coefficient vector. At the conjecture's target scale $\exp(cn/\log n)$ one must collect many different coefficient vectors that evaluate to the same value. [Ordinary multiplicative fibers and the finite criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

## Counting divisors of a formal product

The degree of $F=UV$ is below $2n$ and its logarithmic Mahler measure is at most $\log n$. Indeed the geometric mean of $|U|$ on the unit circle is at most its quadratic mean, which is the square root of the number of nonzero coefficients. Apply this to both factors. Every first factor is a monic divisor of $F$, and determines the second factor uniquely.

Allocate the noncyclotomic irreducible factors other than $T$ first. Every such factor of degree at most $2n$ has logarithmic measure at least $c/\log^3(2n)$ for some absolute $c>0$. This weakened form of Dobrowolski's bound also covers the bounded degrees, by decreasing $c$. Additivity of the logarithmic measure shows there are $O(\log^4(2n))$ factors counted with multiplicity. They have at most $2^{O(\log^4(2n))}$ allocations. The power of $T$ has at most $2n$ allocations. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

For cyclotomic factors, put $`A(y)=\#\{j:\varphi(j)\le y\}`$. We have $A(y)\ll y$ for $y\ge1$. In fact

```math
 \sum_{j\le X}(j/\varphi(j))^2
 \le X\prod_q\left(1+\frac{(1-1/q)^{-2}-1}{q}\right)\ll X ,
```

where the product ranges over primes. Expand the squared multiplicative ratio as a sum over squarefree divisors to obtain the inequality. In $2^k y< j\le2^{k+1}y$, the condition $\varphi(j)\le y$ forces the ratio above $2^k$. The second-moment bound contributes $O(2^{-k}y)$ integers there. Sum over $k\ge0$ and include $j\le y$.

The counting bound and partial summation give $\sum_j e^{-u\varphi(j)}\ll 1/u$ for every $u>0$. For $t>0$, the number of all products of cyclotomic polynomials of degree at most $2n$ is at most

```math
 e^{2nt}\prod_{j\ge1}(1-e^{-t\varphi(j)})^{-1}.
```

The logarithm of the product is at most $C_0\sum_{k\ge1}1/(tk^2)$. Take $t=n^{-1/2}$ and combine the three allocation counts. Since $\log^4(2n)=O(\sqrt n)$, this proves the stated upper bound.

## Counting distinct coefficient vectors in one residue fiber

For a multiplier $x$ in a field, choose one binary word $W_a$ of width $n$ for each distinct nonzero ordinary endpoint $a$. For any $t\ne0$ let $P_{n,t}$ be the number of ordered endpoint pairs with product $t$ and put

```math
 C_{n,t}=\#\{W_a(T)W_b(T):ab=t\}.
```

Then $C_{n,t}\le P_{n,t}\le D_n C_{n,t}$. The choice of representatives is arbitrary. In particular the largest $C_{n,t}$ and the largest $P_{n,t}$ differ in logarithm by at most $C\sqrt n$, uniformly in the field and multiplier. The preceding finite criterion is therefore unchanged if one counts distinct coefficient vectors of these representative products, after decreasing the absolute lower-bound constant. At every fixed Salem source covered by the ordinary-fiber theorem, their largest count has the same limiting coefficient $2(\log 2)\log\lambda$ on the $n/\log n$ scale. Choosing a representative matters because a single endpoint can have many word representations.

## A constructive lower bound from ordinary digit blocks

Let $\rho=1.72864\ldots$ satisfy $\zeta(\rho)=2$. Then

```math
                   \liminf_{n\to\infty}\frac{\log D_n}{\log n}\ge1+\rho .
```

Write $`[m](T)=1+\cdots+T^{m-1}`$. Given an ordered factorization $m=a_1\cdots a_s$, with $a_i\ge2$, set $g_0=1$ and $g_j=a_1\cdots a_j$. Assign $`[a_j](T^{g_{j-1}})`$ to the first factor for odd $j$ and the second for even $j$. Each product is binary by uniqueness of the mixed-radix expansion, and the two products multiply to $`[m](T)`$. The ordered pair determines the factorization. Indeed the length of the initial run starting at degree zero in the first factor is $a_1$ (including the case $s=1$). Divide out $`[a_1](T)`$, undo the stride $a_1$ in both factors, swap the factors and repeat on the smaller interval.

For any fixed $\epsilon>0$ one can choose $m\ge2$ for which the number $R$ of ordered factorizations exceeds $m^{\rho-\epsilon}$. Place independent choices on $k$ successive base-$`m`$ digits by substituting $T^{m^i}$ in digit $i$. The first factor determines the support in each digit by projecting its support onto that digit. This uses the constant term one in every block. Thus there are at least $R^k$ pairs for $`[m^k](T)`$, with both members binary and having constant term one. [Maximal order of the ordered factorization function](https://arxiv.org/pdf/math/0505352)

Take $k=\lfloor\log_m(n/2)\rfloor$ and $b=\lfloor n/2\rfloor$. For each first factor $U$ and its complement $V$, use $(T^jU,T^{b-j}V)$ for $0\le j\le b$. Both degrees are below $n$ and the common product is $`T^b[m^k](T)`$. The valuation of the first factor recovers $j$. These pairs give $D_n\ge(b+1)R^k$. Take $n\to\infty$ and then $\epsilon\downarrow0$.

At any fixed algebraic integer $\beta$ with an expanding conjugate $z$, the same polynomial lower exponent holds for the ordinary endpoint fiber. Choose a fixed stride $h$ with $|z|^h>2$ and substitute $T^h$ throughout the construction at width $\lfloor n/h\rfloor$. The leading term of a nonzero signed binary difference dominates the sum of its lower terms at $z^h$. Distinct first factors remain distinct after evaluation, and all constructed factors are nonzero. For a fixed nontorsion unit of measure below $\sqrt2$, the ordinary prime-field transfer in the linked fiber theorem preserves this construction at every sufficiently large degree-one reduction. Its width threshold may depend on the source.

At the existing width-88 mark $x=73305401628558440997814828$ modulo $2^{89}-1$, alternating digits for $[72]$ supply 152 ordered polynomial pairs when either side may take the first digit. Distributing a total monomial shift of 51 between the two factors gives 4,960 distinct ordered endpoint pairs of width 88. All have product $577656452734461833050072893$. [Exact width-88 certificate](verify_mixed_radix_binary_factorizations.py)
