# Polynomial growth and rectification of binary subset sums

Let $`B`$ be the image of an integer box under an additive map into an abelian group. Translations preserve all the cardinalities below, so write $`B=\sum_i\{0,b_i\}`$. Repeating a generator represents an interval of any integer length. Write $`mB`$ for the sum of $`m`$ copies and $`m\cdot B`$ for pointwise multiplication. Put $`K=|2B|/|B|`$. For every integer $`m\ge1`$,

```math
       |mB|\le K^{1+6\lfloor\log_2 m\rfloor}|B|.                       \qquad (1)
```

This applies with any number of generators, including repetitions and arbitrary torsion. It gives a length-independent consequence for marked lifts. Suppose a box image $`A\subset\mathbb F_p`$ admits a map into $`\mathbb Z/p^a`$, $`a\ge2`$, reducing to the identity and preserving every equality of two pair sums. Set $`K=|2A|/|A|`$ and $`r=\max(1,\lceil7\log_2 K\rceil)`$. Then $`A`$ admits such a map into the integers whenever

```math
                    (a-1)\log p\ge64r\log(2r).                         \qquad (2)
```

In particular, a lift modulo $`p^2`$ without an integral lift requires $`K\ge\exp(c\log p/\log\log p)`$ for all large $`p`$ and an absolute $`c>0`$. For the binary sums of powers of a multiplier, the integral lift preserves the prescribed residues at every power. [Marked lifts and quinary relations](a-single-extra-residue-digit-for-binary-sets-with-small-doubling.md).

## Growth at dyadic scales

Set $`D=B-B`$. Negating a subset sum and adding the sum of all the generators takes it to the complementary subset sum, so $`D`$ is a translate of $`2B`$ and $`|D|=K|B|`$. Choose a maximal set $`X\subset B+2\cdot D`$ for which the translates $`x+B`$ are disjoint. Maximality gives $`B+2\cdot D\subset X+D`$, and the Plünnecke–Ruzsa inequality gives

```math
     |X||B|\le |(B+2\cdot D)+B|\le |4B-2B|\le K^6|B|.
```

Put $`t=1+\lfloor\log_2m\rfloor`$. In a sum in $`mB`$ each generator has an integer coefficient between zero and $`m`$. Expanding each coefficient in binary gives

```math
     mB\subset B+2\cdot B+\cdots+2^{t-1}\cdot B
           \subset D+\sum_{j=0}^{t-2}2^j\cdot X.
```

For the second inclusion, replace the highest copy of $`B`$ by $`D`$, using $`0\in B`$. At each successive lower position replace $`B+2\cdot D`$ by $`X+D`$. Counting proves (1). In particular $`|mB|\le m^r|B|`$ for all $`m\ge1`$. The exponent must grow on the order of $`\log K`$ in general. The box $`\{0,1\}^s\subset\mathbb Z^s`$ has $`K=(3/2)^s`$ and $`|mB|/|B|=((m+1)/2)^s`$.

The order of the upper bound also follows by applying Bukh’s binary-digit estimate to the dilates with multipliers $`1,2,\ldots,2^{t-1}`$ taken in geometric progression. The covering proof above gives (1) directly. [Bush and Zhao, Theorems 1 and 7](https://arxiv.org/pdf/1607.04888#page=4).

## A character on every difference

Let $`B`$ now be any subset of a finite abelian group $`G`$ satisfying $`|jB|\le j^r|B|`$ for all positive integers $`j`$, with $`r\ge1`$. Assume

```math
                        |G|\ge e^{64r\log(2r)}|B|.                      \qquad (3)
```

There is a nontrivial character $`\chi`$ with $`|\chi(b-b')-1|\le1/25`$ for all $`b,b'\in B`$. Sanders proves a Bohr-set statement for a whole set of characters under the same polynomial growth hypothesis. Here a single character suffices. [Sanders, Proposition 9.1](https://arxiv.org/pdf/1212.0458#page=24).

Take $`L=\lceil2^{16}r\log(2r)\rceil`$. Since $`L\le2^{17}r^2`$ and $`r\log(2L+1)\lt L\log(1.01)`$, telescoping the growth ratios gives an integer $`L\le m\le2L`$ such that $`|(m+1)B|\le1.01|mB|`$. Write $`E=mB`$. Then

```math
       |LE|\le(2L^2)^r|B|,\qquad
       \log\bigl(2(2L^2)^r\bigr)\le50r\log(2r),\qquad
       |LE|\le |G|/2.
```

For the uniform probability measure $`\mu`$ on $`E`$, use the Fourier transform $`\widehat\mu(\chi)=\sum_z\mu(z)\overline{\chi(z)}`$. Cauchy–Schwarz gives $`\sum_z|\mu^{*L}(z)|^2\ge1/|LE|`$. After subtracting the trivial character in Parseval and using $`\sum_\chi|\widehat\mu(\chi)|^2=|G|/|E|`$, we obtain

```math
   \max_{\chi\ne1}|\widehat\mu(\chi)|^{2L-2}
       \ge \frac{|E|}{|LE|}\left(1-\frac{|LE|}{|G|}\right)
       \ge \frac{1}{2(2L^2)^r}.
```

The displayed choice of $`L`$ gives $`|\widehat\mu(\chi)|\ge1/2`$ for some nontrivial $`\chi`$. For any $`b,b'\in B`$, the translates $`E+b`$ and $`E+b'`$ lie in $`(m+1)B`$. Their symmetric difference has size at most $`2(|(m+1)B|-|E|)\le |E|/50`$. Comparing their character sums proves the assertion on every difference.

## Recovering the marked integral lift

Translate the original box to contain zero and normalize the lift $`h`$ by $`h(0)=0`$ in the translated coordinates. Writing $`A=\sum_i\{0,a_i\}`$, successive applications of the pair-sum equalities give $`h(\sum_{i\in S}a_i)=\sum_{i\in S}h(a_i)`$ for every subset $`S`$. Thus $`B=h(A)`$ is a box image, and reduction gives bijections $`B\to A`$ and $`2B\to2A`$. Because $`|B|\le p`$, (2) implies (3) in $`G=\mathbb Z/p^a`$.

Write the character as $`\chi(z)=\exp(2\pi i uz/p^j)`$ where $`1\le j\le a`$ and $`p\nmid u`$. The bound on differences from zero and $`|e^{2\pi i t}-1|\ge4\|t\|_{\mathbb R/\mathbb Z}`$ place the centered integer representatives of $`uh(A)\bmod p^j`$ in $`[-p^j/100,p^j/100]`$. Every pair-sum congruence among them is therefore an equality of integers. Multiply the representatives by an integer inverse of $`u`$ modulo $`p`$, then undo the translation of $`A`$. This gives the required integral marking, including when $`j\lt a`$.

## How much room a single character can require

There are marked boxes modulo $`p^2`$ with $`|G|/|B|=\exp(\Theta(\log K\log\log K))`$ for which every nontrivial character fails to put $`B`$ in an arc of relative length $`1/3`$. The bounds concern the one-character argument. The examples themselves have integral lifts.

For large integers $`s`$, choose a prime $`(s/10)^{s/2}\le p\le2(s/10)^{s/2}`$ by Bertrand’s postulate, and select $`s`$ independent uniform elements of $`G=\mathbb Z/p^2`$ as generators of $`B`$. The probability of a nonzero relation modulo $`p`$ with all coefficients in $`[-2,2]`$ is at most $`(5^s-1)/p=o(1)`$. In its absence $`|B|=2^s`$, $`|2B|=3^s`$, and choosing any integer representative of each generator produces an integral marked lift of the projected subset sums.

For a fixed character of order $`N=p`$ or $`p^2`$, the phases of the generators are independent uniform multiples of $`1/N`$. If the image of $`B`$ lies in an arc of length $`1/3`$, choose a real representative for each subset phase in the same interval. The difference across any edge adding generator $`i`$ then equals its centered phase $`\theta_i`$, since every such difference has magnitude at most $`1/3`$. Thus the range of all the real subset sums is $`\sum_i|\theta_i|\le1/3`$. Counting lattice points by absolute values bounds this probability by

```math
       \frac{2^s}{N^s}\binom{\lfloor N/3\rfloor+s}{s}
                     \le (3/s)^s
```

for all sufficiently large $`s`$, since $`N\ge p`$ grows faster than $`s`$. A union bound over fewer than $`p^2`$ characters gives $`o(1)`$. Both claimed properties therefore hold for some choice, where $`K=(3/2)^s`$ and $`\log(|G|/|B|)=s\log s-O(s)`$.
