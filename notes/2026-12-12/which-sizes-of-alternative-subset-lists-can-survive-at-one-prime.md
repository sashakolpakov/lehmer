# Which sizes of alternative subset lists can survive at one prime

Choose an $m$-bit prime uniformly, and independently choose two distinct binary words of width $m$ uniformly without replacement. Put $N=2^m$. At any multiplier $x$ of order greater than $m^{4/3}$ where the words agree in $C_p$, let $A_x$ count the other binary words with that same sum. Let $B$ be the largest $A_x$, taking zero if there are no eligible matches. Logs are natural. For every fixed $0<u<v<\log2$ one has

```math
 \Pr\{\exists x:\ e^{um}\le 1+A_x\le e^{vm}\}
 \le \exp[-m\min(u,\log2-v)+o_{u,v}(m)].
```

This applies to every matching multiplier simultaneously, even if another multiplier at the same prime has a much larger list. In particular any lists responsible for a zero exponential decay rate of the third-match probability must approach $2^m$ on the logarithmic scale. The underlying one-prime experiment admits a separate test in terms of any small positive fractional moment of the largest list. [One-prime experiment and third-match probability](three-ordinary-subset-sums-at-one-random-prime.md)

## Comparing modular and integral lists

Fix the two distinct words for the moment. Remove the initial monomial and normalize the leading sign of their difference $D$. The distinct monic irreducible factors $F$ of the result have total degree at most $m-1$ and $\sum_F\log M(F)\le(\log m)/2$ by multiplicativity, Jensen and Parseval. All are integral unit polynomials. A root of $D$ at a nonzero eligible multiplier is a root of one of these factors. For all sufficiently large $m$ the order restriction rules out the cyclotomic factors.

For $F(x)=0$ let $L_F$ count all binary words agreeing with the first word modulo $F$ over the integers, including the first two. Every such word agrees with the pair at $x$. For any other word let $W$ be its difference from the first word. If $F$ does not divide $W$, the resultant has

```math
 \log|\mathrm{Res}(F,W)|\le (\deg F)\log m+(m-1)\log M(F).
```

At each prime every distinct scalar root common to $F$ and $W$ costs at least one factor of $p$ in this resultant. This follows from the nullity of the resultant matrix modulo $p$, or from the determinant of multiplication by $W$ in $\mathbb Z[T]/F$. Summing over the factors, then the $N$ possible words, bounds the total weighted number of incidences by $O(Nm\log m)$. An incidence is a tuple of a prime, a common root, a factor and a word outside that integral factor's list. At a uniformly chosen prime in $[P,2P)$ the expected number $Z$ of such incidences is $O(N m\log m/P)$ by the prime number theorem. For $m$-bit primes this is $O(m\log m)$, uniformly in the first pair. In particular every list at this prime satisfies $A_x+2\le L_F+Z$ for each possible factor supplying $x$. Distinct factors with the same modular root cause no difficulty for this bound. [Resultant proof for the first pair](how-many-alternative-words-a-single-integral-factor-of-the-first-collision-explains.md)

Outside an event of probability $\exp[-um+O(\log m)]$ one has $Z<e^{um}/2$. If a multiplier realizes the stated band, at least one nontorsion $F$ then satisfies $e^{um}/2\le L_F\le e^{vm}+1$. The uniform maximum-atom estimate gives $L_F/N\le e^{-m I(\log M(F))}$ with $I(s)\uparrow\log2$ as $s\to\infty$. Consequently every such $F$ has log measure below a fixed cutoff depending only on $u$. The catalogue of possible factors up to degree $m$ under any fixed cutoff has size $e^{o_u(m)}$. For each prescribed $F$, expose the first word. If its list has size at most $e^{vm}+1$, the second distinct word belongs to it with probability at most $e^{vm}/(N-1)$. A union bound proves the band estimate. If $P=e^{am+O(1)}$ with $a\ge\log2$, the same argument gives the stronger exponent $\min(a-\log2+u,\log2-v)$. [Maximum-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

## Fractional moments of the largest list

For $q>1$, let $\mu_{m,F}$ be the endpoint law of one fair binary word modulo a monic irreducible nontorsion unit polynomial $F$, and put

```math
 \lambda_q(F)=\lim_{m\to\infty}\frac{-1}{m}\log\sum_z\mu_{m,F}(z)^q,
 \qquad \Lambda(q)=\inf_F\lambda_q(F).
```

The limit is the infimum of the finite-width exponents. Concatenation convolves two endpoint laws after shifting one by a power of the unit. Merging atoms only increases a sum of $`q`$th powers, so the moments are supermultiplicative. For every $0<s\le1$, in the $m$-bit prime experiment,

```math
 \lim_{m\to\infty}\frac1m\log\mathbb E(1+B)^s
       =\max\{0,\ s\log2-\Lambda(2+s)\}.                 \qquad (1)
```

For any fixed $s>0$ the same formula holds if $P=\exp(am+O(1))$ with $a\ge\max(1,s)\log 2$. This last condition controls the contribution of accidental modular matches to high moments.

To prove the upper bound let $C$ be the largest $L_F$ across nontorsion integral factors of the paired difference, taking zero if there are none. Then $1+B\le 1+C+Z$. For $s\le1$ the $`s`$th moment of $Z$ is at most $(\mathbb E Z)^s$. For $s\ge1$ use $1+B\le1+C+\min(Z,N)$ and $\mathbb E\min(Z,N)^s\le N^{s-1}\mathbb E Z$. At the stated prime sizes the resulting errors cost at most a polynomial, including constants depending only on $s$ when bounding powers of a sum.

Fix a cutoff $h_0$ on log measure. For each factor below the cutoff, the expectation of $L_F^s$ times the indicator that the first pair agrees modulo $F$ is at most

```math
 \frac{N^s}{1-N^{-1}}\sum_z\mu_{m,F}(z)^{2+s}
 \le \frac{N^s e^{-m\Lambda(2+s)}}{1-N^{-1}}.
```

There are $e^{o_{h_0}(m)}$ possibilities. Above the cutoff every possible native list has size at most $N e^{-mI(h_0)}$, even when its factor was chosen after the first pair. This gives an upper exponent of at most the maximum of zero, $s\log2-\Lambda(2+s)$, and $s(\log2-I(h_0))$. Letting $h_0$ increase proves the upper bound in (1).

For the lower bound fix $F$. A positive fraction of primes in the interval admit a high-order root of $F$ for all sufficiently large $m$ by the fixed-field prime ideal theorem and the norm bound for $\alpha^j-1$. At such a prime, if the first pair lies in a native list of size $L\ge2$, then $1+B\ge L-1\ge L/2$. The chance of sampling this list twice without replacement is $L(L-1)/(N(N-1))$. Summing over lists gives a lower bound, up to a fixed positive factor, of $N^s\sum_z\mu_{m,F}(z)^{2+s}-N^{-1}$. The subtracted term covers all singleton lists. The separate bound $(1+B)^s\ge1$ handles negative exponents. Take the width limit before taking the infimum over $F$. [Transfer of fixed sources to the prime interval](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

## A test using arbitrarily small positive moments

Write $`H_*=\inf_F\log M(F)`$, so Lehmer's conjecture is $`H_*>0`$. The endpoint count and maximum-atom inequalities give

```math
 (q-1)I(H_*)\le\Lambda(q)\le(q-1)H_* .
```

Consequently Lehmer is equivalent to the existence of some fixed $s>0$ with $s\le1$ for which $\mathbb E(1+B)^s=e^{o(m)}$. Under a positive gap (1) gives this equality for every $s$ sufficiently close to zero. If $`H_*=0`$, the same moment grows at the maximal possible exponential rate $s\log 2$ for every $s$ in the interval. In particular the right derivative at zero of the limiting log moment divided by $m$ is either zero or $\log2$. This does not interchange the derivative with the width limit. [Native exponent bounds](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

More quantitatively let $s_c$ be the supremum of the set of $s\in[0,1]$ with zero limiting exponent. The set is an interval by monotonicity, includes zero, and $`H_*\le\log(1.18)<(\log2)/2`$. Thus

```math
 \frac{I(H_*)}{\log2-I(H_*)}\le s_c\le\frac{H_*}{\log2-H_*}.
```

The band estimate excludes intermediate alternatives independently of $`H_*`$. A proof that this interval of zero growth has positive length would give the uniform gap.
