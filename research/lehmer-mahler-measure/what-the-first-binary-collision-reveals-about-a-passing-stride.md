# What the first binary collision reveals about a passing stride

Let $`s_j`$ count the sums of subsets of $`1,x,\ldots,x^{j-1}`$ in $`\mathbb F_p`$, with $`x\ne0`$ and $`s_0=1`$. A stride $`b\le n`$ passes if every collision at width $`n`$ separates into collisions on the individual exponent classes modulo $`b`$. This gives restrictions on the prefix counts at the original multiplier, even when the counts at $`x^b`$ are unavailable. [The scalar stride test](when-binary-power-sums-separate-by-residue-class.md)

## The first loss and subsequent changes of growth

Suppose $`d<n`$ is the last collision-free prefix length. Let $`E=2^{d+1}-s_{d+1}>0`$. For every passing $`b`$,

```math
 b\mid d,\qquad
 E=2^{d-d/b}\bigl(2^{d/b+1}-s_{d/b+1}(x^b)\bigr).                    \tag{1}
```

Indeed, put $`a_i=s_i(x^b)`$ and $`a_0=1`$. Passing descends to every prefix by setting unused bits to zero. For $`j<n`$, increasing the prefix by one bit lengthens just one exponent class. Consequently

```math
                \frac{s_{j+1}}{s_j}=\frac{a_{i+1}}{a_i},
                   \qquad i=\lfloor j/b\rfloor.                       \tag{2}
```

The first ratio below two occurs at the beginning of one of these blocks, at $`d=bi`$. The other $`b-1`$ classes then each have $`2^i`$ possible values, proving (1). Every first return is supported entirely on class zero. A nonempty return on another class would have width at most $`i`$ in the compressed variable, and that entire window is collision-free.

In particular, a dyadic passing stride must divide $`d`$ and satisfy $`d-d/b\le v_2(E)`$. If $`E\le 2^{(1-\eta)d}`$ for $`0<\eta\le1`$, then $`b\le1/\eta`$. An odd first loss rules out every stride above one. More generally, (2) implies that $`b`$ divides every $`j\in[1,n-1]`$ for which $`s_{j-1}s_{j+1}\ne s_j^2`$. These upper bounds use only the original prefix trajectory.

## How much support a shorter prefix must lose

For a passing $`b\ge2`$, put $`q=\lfloor n/b\rfloor`$. The exact class product gives $`a_q^b\le s_n\le p`$. All base supports through length $`q`$ are therefore proper subsets of $`\mathbb F_p`$. Adding the next nonzero bit enlarges each by at least one, since only the whole group and the empty set are invariant under that translation. Equation (2) gives, for every $`1\le L\le n`$,

```math
 s_{n-L}\le s_n(1+1/a_q)^{-L}
         \le p(1+p^{-1/b})^{-L}.                                      \tag{3}
```

For example, if $`s_{n-L}\ge\delta p`$ for fixed $`0<\delta<1`$ and $`L\to\infty`$, then $`b\le\log p/(\log L-O_\delta(1))`$. Take logarithms in (3) and use $`\log(1+u)\ge u/2`$ for $`0\le u\le1`$. At $`n=\lceil C\log p\rceil`$ with $`L\ge\epsilon n`$, even $`s_{n-L}\ge p^{1-o(1)}`$ forces $`b=o(n)`$. A fixed positive fraction $`b/n`$ would make the last factor in (3) exponentially small in $`n`$.

A separate bound uses only the final width. Fix $`C>0`$, $`0<\eta<1`$ and $`B\ge2`$. Among $`X<p\le2X`$, the number of primes admitting any multiplier with a passing dyadic stride $`b\ge B`$ and $`s_n\ge p-p^{1-\eta}`$ is at most

```math
                         X^{1-\eta+2/B+o(1)}.                          \tag{4}
```

Indeed, the dyad has $`O_C(1)`$ choices of $`n`$ and $`O(\log\log X)`$ dyadic strides. With $`r=n-bq`$, the integer $`s_n=a_q^{b-r}a_{q+1}^r`$ has $`a_q\le(2X)^{1/b}`$ and $`a_{q+1}\le2a_q`$. This gives $`O(X^{2/B})`$ possible integers per choice, each within $`(2X)^{1-\eta}`$ below $`p`$. In particular $`B>2/\eta`$ gives a power saving without any hypothesis on Mahler measure.

For each fixed $`D\ge2`$ the additional assumption $`b\ge n/D`$ bounds both $`a_q`$ and $`a_{q+1}`$ by $`2^{1+D}`$ and leaves $`O_D(1)`$ strides per width. Hence even the weaker condition $`s_n\ge(1-\epsilon_X)p`$ with $`\epsilon_X\to0`$ occurs with such a stride on only $`o(X/\log X)`$ primes per dyad. For fixed $`\epsilon>0`$, each of the $`O_{C,D}(1)`$ candidate sizes places $`p`$ in an interval of length $`2\epsilon X`$ once $`\epsilon_X\le\epsilon`$. The prime number theorem at both endpoints gives $`O(\epsilon X/\log X)+o(X/\log X)`$ uniformly for intervals in the dyad. Take the prime limit first and then let $`\epsilon`$ decrease to zero.

## Exact reconstruction for an irreducible trinomial

Suppose the multiplier has irreducible minimal polynomial $`P(T)=T^d\pm T^a\pm1`$, with $`0<a<d`$. The same conclusions hold at any reduction where the signed returns in the windows being considered agree with the native ones. The maximal passing dyadic stride at any width at least $`d+1`$ is the largest power of two dividing $`\gcd(d,a)`$. The trinomial itself has no vanishing proper subsum, so every passing stride divides both exponents. Conversely, if $`b`$ divides them, $`P`$ is a polynomial in $`T^b`$. Separating the cofactor of every multiple of $`P`$ by exponent classes then separates the return.

This stride can be recovered from the scalar prefix counts through
$`d+\lfloor d/2\rfloor`$, even without knowing $`P`$. The last collision-free length is $`d`$. Put $`g=\min(a,d-a)`$. For $`0\le t\le g`$, the $`t`$ shifts of $`P`$ giving all relations at width $`d+t`$ have disjoint three-site supports. Each identifies exactly one binary pair on its triple. Therefore

```math
                        s_{d+t}=7^t2^{d-2t}.                            \tag{5}
```

At $`t=g+1`$, precisely the shifts by zero and $`g`$ have intersecting supports. They share $`k=1`$ or $`2`$ sites. All other shifts are disjoint triples, and unused sites are free. The word partition is a product across these components because every zero difference is $`P Q`$, $`\deg Q<t`$, and retaining just the cofactor coefficients in any one component gives the restriction of that difference to its sites. If (5) persisted, the two intersecting triples on $`6-k`$ sites would have to contribute $`49/2^k`$ distinct sums after removing the factors from the independent triples and free sites. This is impossible. Thus the first deviation gives $`g`$. If none has occurred by $`t=\lfloor d/2\rfloor`$, then $`g=\lfloor d/2\rfloor`$. The desired gcd is $`\gcd(d,g)`$.

## Identical prefix counts with different maximal strides

For instance, at $`p=71`$ both $`x=3`$ and $`x=10`$ have order $`35`$ and prefix counts $`1,2,4,8,16,28`$. At width five, stride two passes for $`3`$ since the class counts are $`4`$ and $`7`$. It fails for $`10`$ since the class counts are $`4`$ and $`8`$.

For every power of two $`m\ge2`$ there are two algebraic units with the same prefix counts through $`3m-1`$. At each width from $`2m+1`$ to $`3m-1`$, their maximal dyadic strides are respectively $`m`$ and $`1`$. These data also occur together in prime fields.

Take the positive root of $`F_a(T)=T^{2m}-T^a-1`$ for $`a=m`$ and for $`a=m-1`$. Both polynomials are irreducible. For $`a=m`$ the first square root of the golden ratio gives a degree-two extension since the golden ratio has norm $`-1`$. Each square root obtained by this tower has a negative real conjugate, so the next square root again gives a quadratic extension. For $`a=m-1`$, the exponents $`2m,m-1`$ are coprime. A cyclotomic root $`z`$ would make $`z^{m-1}`$ a primitive cube root and $`z^{2m}=1+z^{m-1}`$ a primitive sixth root. Coprimality would put $`z`$ in $`\mu_6`$, contradicting the latter order. Ljunggren's trinomial theorem now gives irreducibility. [Ljunggren's theorem in Boyd, Martin and Thom](https://personal.math.ubc.ca/~gerg/papers/downloads/SVTD.pdf#page=10)

At either root the first $`2m`$ digits are independent. At width $`2m+t`$, $`1\le t\le m-1`$, every vanishing signed word is an integral multiple $`F_a Q`$ with $`\deg Q<t`$. The triples $`\{j,j+a,j+2m\}`$ for $`0\le j<t`$ are pairwise disjoint. Thus the word partition is the product of $`t`$ three-site partitions, each with seven sums, and the remaining two-choice sites. For both roots,

```math
                   s_{2m+t}=7^t 2^{2m-2t}.                            \tag{6}
```

For $`a=m`$ all these triples lie within classes modulo $`m`$. The gcd test gives the asserted maxima. At $`d=2m`$ the two trajectories coincide through $`d+\lfloor d/2\rfloor-1`$, proving sharpness of the reconstruction horizon for infinitely many degrees.

For each fixed $`m`$, take the real field generated by the two positive roots. Their multiplicative group is torsion-free by positivity. A positive density of its prime ideals give the group odd order. Degree-one primes yield a positive lower proportion of the rational primes in each sufficiently large dyad. Excluding finitely many divisors of the norms of nonzero signed values through $`3m-1`$ preserves the complete native partitions. Both reduced orders can also be required to exceed $`(\log_2 p)^2`$. Indeed, for each root the product of the norms of $`\alpha^j-1`$ through $`j\le(\log_2(2X))^2`$ has log absolute value $`O_m((\log X)^4)`$. This example takes the width before the prime limit. [Perucca and Sgobba, Theorem 6](https://pcwww.liv.ac.uk/~karpenk/JournalUDT/vol15/no1/04%20Sgobba.pdf#page=4)

The comparison also holds at logarithmic widths in a smaller range of $`C`$. Fix $`0<C<1/\log3`$ and $`m`$ as above. Both root fields have even degree and the roots have norm $`-1`$. Taking positive square roots repeatedly gives quadratic extensions at every step by the negative-conjugate argument. For each dyadic $`b`$, the substituted polynomials $`F_a(T^b)`$ are therefore irreducible. Their binary counts at every width through $`(3m-1)b`$ agree by splitting into the $`b`$ classes and using (6) and the collision-free earlier widths. Above $`2mb`$ the two maximal dyadic strides are $`mb`$ and $`b`$ by the gcd test.

As $`b\to\infty`$, choose dyads with $`X=\tfrac12\exp(((3m-1)b-1)/C)`$. Throughout each such dyad, $`n=\lceil C\log p\rceil`$ is greater than $`2mb`$ and at most $`N=(3m-1)b`$ for large $`b`$. Use the same fixed field of the two original roots to get simultaneous odd-order reductions, then take their unique $`b`$th roots within the odd-order subgroup. For either substituted root, each nonzero signed value of width $`N`$ has an integral norm with log absolute value at most $`2mb\log N+(N-1)\log M(F_a)`$, by taking the product over conjugates. There are at most $`2\cdot3^N`$ words across the two tests. Hence at most $`X^{C\log3+o_m(1)}`$ primes on the dyad can introduce any additional return. Both root orders remain above $`(\log_2 p)^2`$ after the earlier polylogarithmic deletion. Thus a positive proportion of the primes on these dyads have the same two complete scalar trajectories and the asserted unequal strides. The proportion may depend on $`m`$.

Taking successively larger powers $`m`$ and then a sufficiently large dyad for each gives a sequence where one maximal stride is comparable to $`n`$ and the other is $`o(n)`$. There are genuine collisions at both multipliers throughout these windows. The estimate $`C<1/\log3`$ puts them below the width where pigeonhole alone would force a collision.
