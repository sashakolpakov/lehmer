# The first shortcut along the integer axis of a prime cycle

In the additive group of $`\mathbb F_p`$ give each of $`\pm1,\pm x,\ldots,\pm x^{n-1}`$ cost one, with repetition allowed. Write $`d_n(t)`$ for the least cost of reaching $`t`$ from zero. An integer target denotes its residue. The question whether $`d_n(R+1)\le R`$ detects the same logarithmic width threshold as the diameter of the whole graph. It asks for a saving of a single step on a specified walk.

## A finite polynomial identity

For $`n\ge1`$ and $`x\ne0`$ let $`L_n(x)`$ be the least $`c+s`$ over the integral polynomials

```math
 P(T)=c+\sum_{j=1}^{n-1}a_j T^j,\qquad
 s=\sum_{j=1}^{n-1}|a_j|,\qquad c>s,\qquad P(x)=0\bmod p .
```

The constant polynomial $`p`$ is admissible. For each integer $`R\ge0`$,

```math
 d_n(R+1)\le R \quad\Longleftrightarrow\quad L_n(x)\le 2R+1 .
 \tag{1}
```

Indeed if $`F(x)=R+1`$ with $`\deg F<n`$ and coefficient one-norm at most $`R`$, take $`P=R+1-F`$. Its constant $`c=R+1-F(0)`$ exceeds the sum of the absolute values of its other coefficients, and $`c+s\le2R+1`$. Conversely, given $`P`$ as above with $`c+s\le2R+1`$, the word $`R+1-P`$ has cost $`|R+1-c|+s`$. For $`c\le R+1`$ this is at most $`R`$ by strict dominance, and for $`c\ge R+1`$ it is at most $`R`$ by the bound on $`c+s`$.

Thus the first radius with a shortcut to the next integer is $`\lfloor L_n(x)/2\rfloor`$. Every integer from zero through that radius has distance exactly its usual absolute value. At width one, $`L_1(x)=p`$ and the first shortcut goes around the other side of the cycle.

## How long a reduction preserves integer distances

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$, write $`M=M(\alpha)`$ for its multiplicative Mahler measure, and let $`x`$ be any root of its minimal polynomial modulo $`p`$. For every integer $`R\ge0`$ satisfying

```math
                             (2R)^d M^{n-1}\lt p,                      \tag{2}
```

each integer $`t`$ with $`|t|\le R`$ has $`d_n(t)=|t|`$. Its only word of cost at most $`|t|`$ consists of $`|t|`$ copies of the generator $`1`$ with the sign of $`t`$, counting the generator positions as labels. In particular the interval $`[0,R]`$ embeds isometrically with its usual distances.

Kronecker's theorem and the product of the conjugate absolute values give a conjugate $`\beta`$ with $`|\beta|<1`$. If an integral polynomial $`F`$ with $`\|F\|_1\le|t|`$ has $`F(\alpha)=t`$, then

```math
                  |t|=|F(\beta)|\le\sum_j |F_j|\,|\beta|^j\le |t|.
```

Equality forces every nonconstant coefficient to vanish. Now suppose $`F(x)=t`$ and $`\deg F<n`$. If $`F(\alpha)-t`$ were nonzero, its nonzero integral norm would be divisible by $`p`$, since evaluation at $`x`$ maps $`\mathbb Z[\alpha]`$ onto $`\mathbb F_p`$. The absolute norm is at most $`(2R)^d M^{n-1}`$ by applying the coefficient bound to each embedding. This contradicts (2). Any cancellation within a word of length at most $`|t|`$ would give a coefficient vector of smaller cost, which the equality just proved excludes. The same conjugate estimate applied to any polynomial in (1) gives $`L_n(x)\ge p^{1/d}M^{-(n-1)/d}`$ at every such reduction.

## The exact logarithmic width for one target

Put $`h_{\mathrm M}=\inf_\alpha\log M(\alpha)`$ over all nontorsion algebraic units. Fix $`C>0`$, set $`n=\lceil C\log p\rceil`$, and call $`x`$ eligible when $`\mathop{\mathrm{ord}}_p(x)\ge(\log_2 p)^2`$. Use natural logarithms except for the subscripted base. The critical width for the single target is as follows.

- If $`C h_{\mathrm M}\ge1`$, take any $`K\ge (2\sqrt{\mathrm e}/\pi)\exp(2/C)`$. At every sufficiently large prime and every eligible $`x`$, the specified $`R=\lfloor Kn\rfloor`$ satisfies (1). Indeed the ordinary diameter is at most $`(2\sqrt{\mathrm e}/\pi)n p^{2/n}\le Kn`$. Its integrality permits the floor, including at equality in the width condition. [The logarithmic diameter threshold](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md)
- If $`C h_{\mathrm M}<1`$, choose a fixed unit of degree $`d`$ with $`H=\log M(\alpha)<1/C`$. On a set of primes of positive natural density it has eligible reductions. One may take primes splitting in its fixed splitting field and omit primes dividing a norm of $`\alpha^j-1`$ with $`1\le j\le(\log_2 p)^2`$. On each dyad $`[X,2X]`$ the log of the product of these nonzero norms through the larger cutoff is $`O_\alpha((\log X)^4)`$, so the deletion has density zero. At every remaining reduction (2) holds simultaneously up to $`R=\lfloor p^{(1-CH)/d}/4\rfloor`$ since $`n-1<C\log p`$. All fixed linear step budgets $`\lfloor Kn\rfloor`$ therefore fail (1) on the same primes once $`p`$ is sufficiently large in terms of $`K`$. [Eligible reductions of a fixed unit](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

In particular Lehmer's conjecture is equivalent to the existence of fixed $`C,K>0`$ for which the one prescribed shortcut exists at every eligible $`x`$ for a density-one set of primes. Requiring it at every sufficiently large prime gives the same criterion. Equivalently one can ask for a single vanishing polynomial of width $`n`$ with a strictly dominant constant and total coefficient cost at most $`2\lfloor Kn\rfloor+1`$.

There is also a fixed choice of a power of two as target. With $`K`$ as in the first case, put $`J=\lceil\log_2(Kn+1)\rceil`$ and $`R=2^J-1`$. Above or at the width threshold all eligible multipliers reach $`2^J`$ within $`R`$ steps. Below it (2) excludes the same saving on positive-density primes, since $`2^J=O_{C,K}(\log p)`$. The dyadic exponent is only $`\log_2\log p+O_{C,K}(1)`$.

## The same binary support with opposite marked ends

At every odd prime and every $`n\ge2`$, the relation $`2-T`$ gives $`L_n(2)=3`$. A strictly dominant relation of smaller cost could only be a positive constant below three. Reversing the positions multiplies the entire binary support at $`2^{-1}`$ by $`2^{n-1}`$ and gives the support at $`2`$. This same scaling identifies the two undirected Cayley graphs and sends the marked generator $`1`$ to the opposite end of the list. At the original marked generator,

```math
            \frac{p}{2^{n-1}}\le L_n(2^{-1})
                        \le \frac{p}{2^{n-1}}+n+2.                       \tag{3}
```

Indeed, a strictly dominant relation $`F`$ has $`F(1/2)>0`$. The integer $`2^{n-1}F(1/2)`$ is a positive multiple of $`p`$ and is at most $`2^{n-1}\|F\|_1`$. For the converse put $`B=2^{n-1}`$ and $`h=\lfloor n/2\rfloor`$. Choose the least positive $`m`$ with $`mp\ge (h+1)B`$. Write $`mp=qB+r`$, $`0\le r<B`$. Then $`h+1\le q<h+1+p/B`$. If $`r>0`$, use either this expansion or $`mp=(q+1)B-(B-r)`$. In the usual binary expansions of $`r`$ and $`B-r`$ the total number of ones is at most $`n`$: the latter is the bitwise complement of $`r-1`$ in $`n-1`$ bits, and subtracting one from a positive integer lowers its number of ones by at most one. One of the two expansions therefore uses at most $`h`$ lower digits. For $`r=0`$ take no lower digits. Dividing by $`B`$ gives a polynomial at $`1/2`$ with constant $`q`$ or $`q+1`$, strictly larger than its remaining coefficient cost. Its value is $`mp/B`$ and it vanishes at the reduced root. Its total cost gives (3).

For each fixed $`K>1`$, (3) locates the first width with $`L_n(2^{-1})\le Kn`$ at

```math
                   \log_2p-\log_2\log_2p+O_K(1).
```

The lower bound follows by rearranging $`p\le Kn2^{n-1}`$. For the upper bound take the displayed center plus a fixed constant large enough that $`p/2^{n-1}<(K-1)n-2`$. At width two one has $`L_2(2^{-1})=(p+1)/2`$ for $`p\ge5`$, using the relation $`(p-1)/2+T`$ and the integer ceiling of the lower bound. At $`p=3`$ it is three. Thus even while both binary supports have all $`2^n`$ distinct values, the two marked shortcut costs can be three and a power of $`p`$, respectively. Both multipliers meet the logarithmic order cutoff outside a density-zero set of primes, by removing the prime divisors of the product of $`2^j-1`$ through the cutoff on each dyadic interval.
