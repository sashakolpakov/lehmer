# How many permutations recover a word from the rank of its signed relations

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x\in\mathbb F_p^\times$ have order at least $n$. A reading assigns all the powers $1,x,\ldots,x^{a-1}$ in some prescribed order to the bits of an unknown word and returns their weighted sum. Write $K$ for the least number of readings which together recover every word. The following rank test works at the given prime. [Permutation problem and previous bounds](recovering-every-subset-by-permuting-one-prime-power-list.md)

Let $R\subset\mathbb Q^a$ be the rational span of the vectors $`e\in\{-1,0,1\}^a`$ with $\sum e_i x^i=0$ in the prime field. Put $r=a-\dim R$. Call the returns balanced if $\sum e_i=0$ for all of them. For $a\ge2$,

```math
  K\le
  \begin{cases}
   \lceil a/r\rceil,&\text{if some return is unbalanced},
   \\ \lceil(a-1)/(r-1)\rceil,&\text{if all returns are balanced}.
  \end{cases}
```

In particular if the prime equalities lift to a nontorsion algebraic number of degree $d$, then $K\le\lceil a/d\rceil$. Five readings suffice at every such width $a\le5d$. One can obtain additional savings from the actual signed words left by some prescribed readings. In the unbalanced case, if **any** four readings leave common ternary returns of rational rank at most $r$, one further permutation recovers every word. In the balanced case the corresponding threshold is $r-1$.

## Permuting a rational row space

Use the usual dot product, put $\mathbf1=(1,\ldots,1)$ and $H=\mathbf1^\perp$. Suppose a row space $V\subset\mathbb Q^a$ of dimension $r$ satisfies $V\not\subset H$ and $\mathbf1\notin V$. Given any space $T$ of possible word differences, some coordinate permutation of $V$ cuts its dimension by $t=\min(r,\dim T)$. The assertion for $T=0$ is immediate. For $t>0$ select a $t$-plane $U\subset V$ containing a vector outside $H$.

The exterior power $\bigwedge^t\mathbb Q^a$ splits as the sum of $\bigwedge^t H$ and $\mathbf1\wedge\bigwedge^{t-1}H$. The two are irreducible and inequivalent under the symmetric group, corresponding to the distinct hook partitions $(a-t,1^t)$ and $(a-t+1,1^{t-1})$. Here $t\le r<a$. These facts can be applied after extension of scalars to $\mathbb C$. [Fulton and Harris, Section 3.2](https://mat.uab.cat/~pitsch/ReadingSeminar/Fulton-Harris.pdf#page=46) · [Marin, Section 1](https://www.lamfa.u-picardie.fr/marin/arts/HOOKSbig.pdf)

A wedge of a basis of $U$ has nonzero components in both summands. Its projection into $\bigwedge^tH$ is nonzero since orthogonal projection onto $H$ is injective on $U$. Its contraction with $\mathbf1$ is nonzero since $U\not\subset H$. The linear span of the permutations of this wedge is therefore the entire exterior power, by complete reducibility and the two inequivalent summands.

Restriction of linear forms to $T$ maps $\mathbb Q^a$ onto $`T^*`$. Its $`t`$th exterior power is nonzero, so it cannot annihilate every permuted basis wedge. For some permutation the restrictions of the $t$ rows are independent. Intersecting $T$ with the kernel of that reading removes $t$ dimensions. Successive permutations can be selected in advance by rational rank tests.

There is a version entirely inside $H$. For any nonzero row space $V_0\subset H$ and $T\subset H$, the same argument, using just the irreducible representation $\bigwedge^t H$, removes $\min(\dim V_0,\dim T)$ dimensions. This holds also when $t=a-1$.

## Computing the row space at the original prime

Every integral vector in $R$ has zero reading modulo $p$. To see this, choose independent ternary generators and a nonsingular square minor of their matrix. Its absolute determinant is at most $a^{a/2}$ by Hadamard, and $a^{a/2}<p$ since $p>2^{2^a-1}$. For $a\ge2$ the latter comparison follows from $a\log_2 a/2\le 2^a-1$. Solving on the chosen coordinates expresses any integral vector in $R$ as a combination of the generators with denominator invertible modulo $p$. The empty basis gives the assertion for $R=0$.

The complete sum $1+x+\cdots+x^{a-1}$ is nonzero by the order assumption, so $\mathbf1\notin R$. Put $V=R^\perp$. It follows that $V\not\subset H$. Two binary words give the same reading exactly when their difference belongs to $R$. Thus for distinguishing words one can use $V$ as the row space of the ordinary reading, permuting its columns in each subsequent reading.

An unbalanced return gives $\mathbf1\notin V$. Starting with the full difference space $T=\mathbb Q^a$, successive readings remove $r$ dimensions until fewer remain, at which point one more removes the remainder. In the balanced case $\mathbf1\in V$. Use $V_0=V\cap H$ of dimension $r-1$ and start in $H$, since the $\mathbf1$ row of the first reading recovers total Hamming weight. Here $r\ge2$. Otherwise $R=H$ would contain all $e_i-e_j$, making two distinct powers equal in the prime field. Each reading supplies $r-1$ rows in $H$, giving the second bound. These reading counts are optimal for recovering all rational vectors from unrestricted copies of the linear map with row space $V$, by row count and, in the balanced case, the shared row $\mathbf1$.

After any $j\ge1$ prescribed readings, form $T_j$ by taking the rational span of the ternary vectors which vanish on all of them. Additional readings need only annihilate the ambiguity in $T_j$. The construction uses at most $\lceil\dim T_j/r\rceil$ additional readings in the unbalanced case, or $\lceil\dim T_j/(r-1)\rceil$ in the balanced case, since then $T_j\subset H$. Thus failure at five would force

```math
 \dim T_j>(5-j)\bigl(r-\mathbf1_{\{\text{all returns balanced}\}}\bigr)
 \qquad(1\le j\le4)
```

for every initial choice of $j$ permutations. Recomputing the span of the surviving ternary vectors can give a smaller space than intersecting the rational kernels alone.

## Using all the conjugates of a lift in each reading

Suppose every ternary equality at the original prime also holds at a nontorsion algebraic number $\alpha$ of degree $d$. If $a\le d$, one reading already recovers the bits by independence of the first $a$ powers. Otherwise expand the powers as columns on a rational basis of $\mathbb Q(\alpha)$. The resulting native row space $V$ has dimension $d$. It is not contained in $H$ because the complete geometric sum is nonzero. It does not contain $\mathbf1$ either. Indeed a linear functional sending each power to $1$ would give $f(1)=0$ upon application to the relation $f(\alpha)=0$ on the first $d+1$ positions, where $f$ is the minimal polynomial. The row-space argument gives $\lceil a/d\rceil$ permutations that recover even the native rational input. A pair of binary words colliding in these prime readings would collide in every native row, proving binary recovery at the prime. Taking the same native row space on $T_j$ shows that failure at five forces $\dim T_j>(5-j)d$ after every choice of $1\le j\le4$ prescribed readings.

## An explicit construction at positive real conjugates

If a lift has a positive real conjugate $z\ne1$, let $L$ be any prefix length with distinct binary sums at the original prime. At any width $a\le kL+1$ with $k\ge2$, the identity and at most $k-1$ interval rotations recover every binary word. This can reach beyond $kd$ if the first signed relation occurs after the degree.

In one additional reading rotate a contiguous interval of $h+1$ powers forward by one, with $1\le h\le L$, leaving everything else as in the identity. If two words agree on both readings, subtract and divide by the first power of the interval and by $z-1$. With temporary interval indices their signed difference satisfies

```math
                 \sum_{i\lt h}(e_i-e_h)z^i=0.
```

The same rotation identity holds at $x$ in the prime field. For $e_h=0$ prefix dissociation there gives $e_i=0$. For $e_h=1$ all coefficients are nonpositive, and for $e_h=-1$ they are all nonnegative. Positivity at $z$ forces them to vanish in both cases. Thus the whole interval has constant difference.

Take a contiguous block of $b=\min(a,1+(k-1)L)$ positions at the heavy end of the positive geometric progression, last for $z>1$ and first for $z<1$. Cover it by at most $k-1$ such intervals with consecutive intervals sharing one site. If $a=1$ the identity suffices. Otherwise the comparisons force a common constant on the whole block. The other $a-b$ positions are contiguous and number at most $L$, strictly fewer than the $b$ heavy positions. Their total weight is strictly less than that of the heavy block. The identity reading therefore forces the common constant to be zero, after which prefix dissociation recovers the remaining positions. All the permutations depend only on the list. These rank and rotation arguments leave the general five-reading question open.

## Five readings from a complex conjugate below the modulus cutoff

Let $z$ be an expanding conjugate of a lift or its inverse, and put $w=z^k$. At a chosen length $h$ evaluate every nonzero ternary word at $w$. Let $\delta$ and $B$ be the minimum and maximum absolute values of these evaluations. If

```math
                 \delta>0,\qquad B\le\delta(|w|^h-1),
```

then $k$ readings suffice at every width. Indeed any nonzero finite ternary lane $U$ at $w$ has modulus at least $\delta$. Group its digits in blocks of $h$, padding at the upper end. A leading nonzero block at index $j$ contributes at least $\delta|w|^{hj}$, and the preceding blocks contribute at most $B(|w|^{hj}-1)/(|w|^h-1)$. For a lane of length $l$ one also has $|U|<\delta|w|^l$. To see this, divide by $w^l$ and group from the top, padding the last group with zeros at the lower end. The triangle bound is a finite initial sum of $\sum_{j\ge1}B|w|^{-hj}$.

Rotate the powers in full blocks of $k$ as in the [permutation construction](recovering-every-subset-by-permuting-one-prime-power-list.md#rotations-in-full-blocks-and-at-the-two-possible-ends). At a remainder $0<b<k$, put the short block first if $|1-z^b|<\delta|z|^b|1-w|$. The differences of consecutive equal readings give $|U_i|=|1-z^b||e_j|/(|z|^b|1-w|)<\delta$ on each visited lane, so $U_i=e_j=0$. Otherwise put the short block last. A nonzero $e_j$ would give $|U_i|=|w|^l|1-z^b|/|1-w|\ge\delta|z|^b|w|^l$, exceeding the lane upper bound. The $k-1$ comparisons visit all $b$ short sites and all but one full lane. One reading recovers the remaining lane. For widths divisible by $k$ the full-block differences recover each lane directly, and widths below $k$ use all cyclic rotations. For an inverse conjugate reverse the assigned powers in each row.

For example take $f(T)=T^7-T^3-1$. All conjugate and inverse moduli are less than $2^{1/5}$. An expanding inverse conjugate $z$ gives $1.95<|z^5|<1.96$ and $`|\mathop{\mathrm{Re}}(z^5)|<0.19`$. With $k=5$, $h=2$, the possible nonzero magnitudes are $1,|w|,|w+1|,|w-1|$. Hence $\delta=1$ and $B^2\le1+1.96^2+0.38<(1.95^2-1)^2$. This proves recovery at every width for the native source and at every sufficiently large eligible reducing prime by the fixed-source norm comparison. [Transfer to the prime](recovering-every-subset-by-permuting-one-prime-power-list.md#the-exact-answer-when-one-conjugate-accounts-for-the-measure)

Here is a rational certificate for the numerical enclosures. The polynomial $f$ is irreducible modulo two. Modulo $T^7+T^3+1$, one has $T^{128}=T$ by repeated squaring and neither field element is a root, which suffices since seven is prime. Set $g(T)=T^7+T^4-1$, the monic reciprocal associate, and $u=10^{-5}$. Take the centers

```math
 u\{87859,\ -97951\pm30260i,\ 65416\pm93771i,\ -11394\pm90302i\}.
```

For each center $c$, direct substitution gives $4|g(c)|^2<u^2|g'(c)|^2$, $|g'(c)|>5$, and $0.878+u<|c|<1.144-u$. On $|T-c|=u$ the sum of Taylor terms of order at least two is bounded by $\sum_{j=2}^7u^j[\binom7j(1.15)^{7-j}+\binom4j(1.15)^{4-j}]<6\cdot10^{-9}$. Rouché's theorem against the linear term $g'(c)(T-c)$ gives one root per disjoint disk. Both $1.144^5$ and $(1/0.878)^5$ are less than two. For $c=u(65416+93771i)$ one has $|z^5-c^5|\le5u(1.15)^4<10^{-4}$. Substitution gives $1.9501<|c^5|<1.9599$ and $`|\mathop{\mathrm{Re}}(c^5)|<0.1899`$, proving the stated bounds.
