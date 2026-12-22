# Block count fluctuations at the critical peak split

Let $U,W$ be uniformly random disjoint $m$-sets of positions on a list of length $n$ in an abelian group, $2m\le n$. Write $V=U\cup W$, $`Y_I`$ for the set of binary subset sums on $I$ and $N(I)$ for the largest number of subsets giving one reading. Use natural logarithms. Consider the [peak split deficit](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#two-statistics-using-the-same-subsets)

~~~math
       \Gamma=m\ln2-\mathbb E\ln\frac{N(V)}{N(U)N(W)}.
~~~

The number $m$ is fixed before sampling. Even so, a cut makes the number of selected sites in each block fluctuate. A split close to equality requires enough common signed values across the cuts to absorb those fluctuations.

**Consequence for powers.** Take a nontorsion algebraic unit $\alpha$ of degree $d$ with $H=\ln M(\alpha)\le1/1000$, and put $D=d\ln(2d)$. Use its first $n$ powers, or their reductions to a prime cycle preserving binary equalities. For absolute constants,

~~~math
  \boxed{\begin{aligned}
   m\ge C D^2 &\quad\Longrightarrow\quad \Gamma/m\gg 1/D,
   \\ C D\le m\le C D^2 &\quad\Longrightarrow\quad
                 \Gamma/m\gg m^{-1/2}\exp(-C' D^2/m).
  \end{aligned}}                                                    \tag{1}
~~~

One can enlarge $C$ in both lines with a corresponding change of absolute constants. There is no separation condition between $m\ln2$ and the full log support $S$ or the [lattice cost](the-active-codimension-during-thinning-of-ordinary-powers.md#the-rank-term-at-the-remaining-scale) $B$. In particular when $m\ln2$ is the nearest multiple of $\ln2$ to $B$ or $S$, these estimates apply provided $m\ge CD$ and $2m\le n$.

For an $n$-bit prime and multiplier $x$ with $\alpha$ reducing to $x$, the first line in (1) needs no separate assumption on binary equalities. For the second line too they hold for sufficiently large $n$ if $m\ln2\asymp S$ and $S=o(n)$. The last section proves these transfers. The dependence on $d$ leaves the uniform positive margin open.

## A finite inequality on any list

Partition the positions into $r\ge2$ blocks $`I_1,\ldots,I_r`$ whose lengths differ by at most one. For $`V_i=V\cap I_i`$, $`V_{>i}=\bigcup_{j>i}V_j`$, put

~~~math
 C_i(V)=\left|(Y_{V_i}-Y_{V_i})\cap
                           (Y_{V_{>i}}-Y_{V_{>i}})\right|,\qquad
                 C_*(V)=\sum_{i=1}^{r-1}\ln C_i(V).
~~~

The intersection contains zero. For absolute $c,C>0$, if $m\ge C r$ and $1\le z\le c\sqrt{m/r}$, then

~~~math
       \boxed{\displaystyle
                 e^{C z^2}\Gamma+\mathbb E C_*(V)
                            \ge c z\sqrt{rm}.}                        \tag{2}
~~~

The blocks need not be contiguous in this estimate. At $z=1$ it gives a necessary size for the common signed readings at every scale. More precisely, if $\Gamma=o(\sqrt{rm})$ and $m/r\to\infty$, then $`\mathbb E C_*(V)/\sqrt{rm}\to\infty`$, by taking any fixed $z$ first.

To prove (2), write $L(I)=\ln N(I)$ and $`A(I)=|I|\ln2-L(I)`$. Both are nondecreasing under inclusion, by fixing the extra bits or conditioning on them. By $N(V)\le2^mN(W)$ and the definition of $\Gamma$,

~~~math
     \mathbb E L(U)\le\Gamma,\qquad
     \mathbb E A(V)\le m\ln2+\Gamma.                                \tag{3}
~~~

On disjoint sets $L$ is superadditive by choosing largest classes separately. When a reading on $`V_i\cup V_{>i}`$ is prescribed, all possible readings on $`V_i`$ differ from a fixed one by elements in the intersection for $`C_i(V)`$. Thus there are at most $`C_i(V)`$ possibilities. Applying this at each cut gives

~~~math
       \sum_i L(U\cap I_i)\le L(U),\qquad
       A(V)\ge\sum_i A(V_i)-C_*(V).                                \tag{4}
~~~

Fix one block of length $l$, put $\mu=ml/n\asymp m/r$, and take
$k=\lceil\mu+z\sqrt\mu\rceil$. We use

~~~math
 \Pr(|U\cap I_i|\ge k)\ge e^{-C_1 z^2},\qquad
 \Pr(|V_i|< k)\ll1/\mu .                                           \tag{5}
~~~

Indeed both counts are hypergeometric, with means $\mu,2\mu$ and variances at most their means. The second inequality follows by Chebyshev as $k\le3\mu/2$ for small $c$ and large $C$. For the first let $`p_j=\Pr(|U\cap I_i|=j)`$. Within $2\sqrt\mu$ of $\mu$ some $`p_j\gg 1/\sqrt\mu`$, again by Chebyshev. The ratio

~~~math
             \frac{p_{j+1}}{p_j}=
            \frac{(l-j)(m-j)}{(j+1)(n-l-m+j+1)}
~~~

has log of absolute size $`O((|j-\mu|+1)/\mu)`$ in the interval from $\mu-2\sqrt\mu$ to $k+3\sqrt\mu$. In fact $m/n\le1/2$, $l/n\le 3/5$ for large $C$, and at $j=\mu$ the four factors with the ones omitted are at least constant multiples of $\mu$, with numerator and denominator equal. The whole interval stays in the support for the indicated choices of constants. Multiplying the ratios or their inverses gives $`p_j\gg e^{-O(z^2)}/\sqrt\mu`$ on $[k,k+\sqrt\mu]$. This proves (5).

Conditionally on its size, each block restriction is uniform. Let $`L_i(k)`$ be the mean of $L$ on a uniform $k$-set of this block. By monotonicity, using the first part of (5),

~~~math
           L_i(k)\le e^{C_1z^2}\mathbb E L(U\cap I_i).
~~~

By the second part of (5) and monotonicity of $A$,

~~~math
 \mathbb E A(V_i)\ge k\ln2-L_i(k)-O(1)
     \ge \mu\ln2+c_1 z\sqrt\mu - e^{C_1z^2}\mathbb E L(U\cap I_i).
~~~

Here $m/r$ is at least a large absolute constant. Sum over the blocks and apply (3)–(4) to get (2).

## The cost of a cut at a unit

Use consecutive blocks ordered from left to right. We claim

~~~math
             \mathbb E C_*(V)\ll r d\ln(2d+2m/r).                   \tag{6}
~~~

For a cut just after the block $`I_i`$ let $a$ be the first index to its right, with exponents starting at zero. Multiply each common signed value by $\alpha^{-a}$. The result is an algebraic integer, expressible both as a signed sum of at most $`|V_i|`$ negative powers and as a signed sum of distinct nonnegative powers. At any conjugate of modulus at least one its absolute value is at most $`|V_i|`$. At a contracting conjugate $w$ the latter representation bounds its absolute value by $`1/(1-|w|)`$.

The [paired discriminant bound (2)](../2026-12-21/the-permanent-of-the-contracting-power-rows.md#a-bound-from-the-discriminant) implies

~~~math
           \sum_{|w|<1}\ln\frac1{1-|w|}\ll d\ln(2d).
~~~

Indeed $`0<-\ln |w|\le H`$ and $`1-|w|\ge(-\ln|w|)/2`$. The small measure hypothesis ensures reciprocity as in the cited bound. In the product of the conjugate coordinates, partition each real axis into intervals of length $1/3$ and each complex plane into squares of side $1/3$, using one plane per conjugate pair. Two distinct values cannot lie in the same cell since the norm of their nonzero difference has absolute value at least one. Hence

~~~math
           \ln C_i(V)\ll d\ln(2d)+d\ln(2+|V_i|).
~~~

In particular the bound depends on local occupancy even when the suffix is much longer than this block. Taking expectations and using concavity proves (6).

For $`m\ge C_2D^2`$ take $r=\lfloor m/(K D^2)\rfloor$ with a large absolute $K$ and $`C_2\ge2K`$. Then $m/r$ lies between $KD^2$ and $2KD^2$, and $d\ln(2d+2m/r)\ll (1+\ln K)D$. Use $z=1$ in (2). Since $\sqrt K$ dominates $1+\ln K$, (6) costs at most half the right side of (2). This gives $\Gamma\gg\sqrt{rm}\gg m/D$.

For $`C_3 D\le m\le C_2D^2`$ take $r=2$. Now (6) costs $`O_{C_2}(D)`$. Choose $z=K'(1+D/\sqrt m)$, first making $K'$ large enough to absorb this cost and then choosing $`C_3`$ large enough that $z\le c\sqrt{m/2}$. This yields $\Gamma\gg\sqrt m\exp(-O(1+D^2/m))$. With the constants adjusted, these prove (1).

## Exact reduction to a prime cycle

For a root $x$ modulo an $n$-bit prime $p$ of the minimal polynomial of $\alpha$, it suffices that

~~~math
                    d\ln(2n)+n H< (n-1)\ln2.                       \tag{7}
~~~

Indeed any binary difference $f$ of length $n$ satisfies $`|\mathop{\mathrm{Norm}}(f(\alpha))|\le(2n)^d e^{nH}`$. If $f(x)=0$, this norm is divisible by $p$ and (7) forces $f(\alpha)=0$. The reverse follows by reduction. Thus all binary partitions agree. One can apply (1) directly to the native sums, without having to identify the two signed difference sets after reduction.

In the first line of (1), $n\ge2m\ge 2 C D^2$ ensures (7) on taking $C$ sufficiently large. In the second line, when $m\ln2\asymp S=o(n)$ and $m\ge C D$, one has $d\ln(2n)=o(n)$ since $d\ln(2d)=o(n)$ and $(\ln t)/t\to0$ for $t=n/d\to\infty$. Thus (7) again holds.
