# Which shifts distinguish every nonzero signed word in a small cyclic code?

Let $n=\lceil\log_2p\rceil$. At a scalar power list, shifting by $h$ multiplies every signed word value by $x^h$. In particular if $`1\le h<\mathop{\mathrm{ord}}_p(x)`$, the shift preserves every zero and changes every nonzero value. There are lists in the same additive group with $\exp(o(n))$ binary sums that satisfy the first test at all shifts and the second simultaneously at all but arbitrarily slowly many shifts up to $n$. They also start with a long segment of the powers of a genuine primitive root. An earlier example used integer moments and had a nonzero template fixed at every shift. [Moment lists and affine-window comparisons](../2026-12-09/which-translation-invariant-fiber-tests-a-triangle-free-prime-list-can-pass.md)

## A finite cyclic shift with simple eigenvalues

Given any $\omega(n)\to\infty$, choose a real $f=f(n)\to\infty$ sufficiently slowly that $f\le\ln\ln(10+n)$ and $10 f^2\le\omega(n)$ eventually. Put $u=n/f$, $r=\lfloor\sqrt f\rfloor$ and choose $r$ primes $q\in[u,2u]$ with distinct subset sums as integers. At each choice exclude the at most $3^r$ signed sums of the previous primes. The prime number theorem gives more remaining choices for all large $n$. Set

```math
 P(T)=\prod_q\Phi_q(T),\qquad d=\deg P=\sum_q(q-1),\qquad L=\prod_q q.
```

The shift $T$ on $\mathbb Q[T]/P$ has order $L$ and is diagonalizable over $\mathbb C$. We have $d\asymp n/\sqrt f$, $\ln L\asymp r\ln n=o(n)$ and $L$ exceeds every fixed power of $n$. The word of width $n$ can start at any integer site in this periodic list.

One coordinate of a signed word $F$ at a primitive $q$-th root is given by its $q$ residue sums of coefficients. Translation permutes these residue sums. The binary words on any width-$`n`$ window in the simultaneous quotient have at most

```math
 U=\prod_q(1+\lceil n/q\rceil)^q,
 \qquad \ln U=O\!\left(\frac{n\ln(2f)}{\sqrt f}\right)=o(n)
```

values. The same logarithmic bound holds with digits from $-2$ to $2$ by using $1+4\lceil n/q\rceil$ in place of $1+\lceil n/q\rceil$. A residue vector in the $q$-coordinate gives zero exactly when its $q$ entries are all equal, since $\Phi_q=1+T+\cdots+T^{q-1}$. This test has the same answer modulo $p$ for all differences of two of the indicated words, including words from different windows. All entries and all differences of entries have magnitude less than $p$ for large $n$. The factors of $P$ reduce pairwise coprimely since $p\nmid L$ and $T^L-1$ is squarefree modulo $p$.

For $x\in\mathbb F_p$, read the periodic list as

```math
                  a_j=(T^j\bmod P)(x),\qquad 0\le j\lt L,
```

using the polynomial remainder of degree less than $d$. For a difference between two native window values that are distinct, the difference of their readings is a nonzero polynomial modulo $p$ of degree less than $d$. There are at most $L^2\exp(o(n))=p^{o(1)}$ such comparisons, by the preceding count with starts taken modulo $L$. Excluding all roots costs $p^{o(1)}$ marks. Every remaining mark preserves all these comparisons. In particular the ordinary width-$`n`$ support has at most $U$ elements and some binary fiber has at least $2^n/U$ words. At every mark we have $a_j=x^j$ for $0\le j<d$.

One can further take $x$ primitive and require all $a_i/a_j$ for distinct $0\le i,j<L$ to have order greater than $p^{1/3}$. First exclude the zeros of the $L$ individual nonzero remainders. For distinct indices the corresponding remainders are not proportional over $\mathbb F_p$. Otherwise $T^{i-j}$ equals a scalar in every component modulo $P$. In each $q$-component this scalar is a $q$-th root of one, so it must equal one because the primes $q$ are distinct. This would require $L\mid i-j$. For any specified ratio each candidate value therefore costs fewer than $d$ marks. The total number of elements of $\mathbb F_p^\times$ of order at most $p^{1/3}$ is at most $\sum_{j\le p^{1/3}}j=O(p^{2/3})$. All ratio exclusions cost $p^{2/3+o(1)}$ marks. The elementary bound $`\varphi(N)\ge N/2^{\#\{q:q\mid N\}}=N^{1-o(1)}`$ for $N\to\infty$ leaves a primitive root. The estimate on the number of prime divisors follows since a product of $k$ distinct primes is at least $k!$.

## All templates at once

Multiplication by $T$ in the simultaneous quotient is invertible, so a signed template has value zero on one window exactly when it has value zero on every window translate. For a shift $h$ coprime to $L$, multiplication by $T^h-1$ is invertible as well. Thus every nonzero signed template changes value at every such spacing and every start. Among $1\le h\le n$ the only possible exceptions are multiples of the $q$, at most $rf\le\omega(n)$ many. In fact all of them occur. For each chosen prime $q$ take the product of $1-T^\ell$ over the other chosen primes $\ell$. Its coefficients belong to $`\{-1,0,1\}`$ by distinctness of the subset sums, and its degree is at most $2ru<n-1$ eventually. Its only nonzero component has exact period $q$. In particular every spacing $0<h<u$ passes, and the exact primitive-root prefix has length at least $n/\omega(n)$ eventually. The next term differs from $x^d$ by $-P(x)\ne0$, since a primitive root has order larger than all the chosen primes.

For sparse templates there is a longer guaranteed range. Let a nonzero signed $F$ in a width-$`n`$ window have $k\le r/3$ occupied sites and fix any one occupied site $j$. If $F$ vanishes at a primitive $q$-th root, its $q$ residue sums vanish individually, since $k<q$ leaves an empty residue. Some other occupied site $i$ therefore satisfies $q\mid j-i$. The product of the primes where the word vanishes divides $\prod_{i\ne j}|i-j|\le n^{k-1}$, using only the other occupied sites. On each surviving component the orbit of its nonzero value has period exactly $q$. Its total period is consequently at least $L/n^{k-1}\ge n^{r/2}$ eventually since $u=n^{1-o(1)}$. All translates of such a word at positive spacings less than $n^{r/2}$ have different readings in the prime field. This also excludes any nonzero signed zero of weight at most $r/3$.

The construction puts the large order in a product of different prime orders. Each individual irreducible cyclotomic component has order at most $2n/f$, while multiplication by a scalar at the original mark has the same large order on every nonzero value. The estimates leave open whether exact scalar multiplication on the entire width forces a positive uniform exponent.

## The number of rules that reduce every word to a minimum-weight representative

For an arbitrary list in an abelian group, choose the least representative of each binary endpoint by Hamming weight and use lexicographic order to break ties. A signed replacement switches two complementary bit patterns on its specified support, with all other bits free. Orient a replacement from the larger word to the smaller one in this order. A dictionary is complete through width $n$ if every noncanonical word of this width admits a listed replacement at some allowed translate. Listing all differences from a smaller representative always gives such a dictionary. Write $a_D$ for the number of required ones in the forbidden side of a listed rule, $w_D$ for its support size, and $t_D$ for the number of its allowed translates. Then $a_D\ge\lceil w_D/2\rceil$.

Let $h=n-\log_2 M$, where $M$ is the size of the largest binary fiber. At every $0<b<1$ one has

```math
          h\ \ge\ bn-\sum_D t_D b^{a_D}.
```

Select sites independently with probability $b$ and delete one site for each translate whose required ones were all selected. At least the displayed expected number of sites remains. Every bit string supported on the remaining set avoids every replacement and so is canonical by completeness. The remaining set is dissociated. Conditioning on the bits outside any dissociated set $E$ gives $M\le2^{n-|E|}$.

In particular, when all the rules have support at least three and there are only $K$ translation classes, one has $h\ge n/(2K+1)$. Choose two required ones in each rule. Join two sites when their difference up to sign is one of the at most $K$ selected differences. The graph has maximum degree $2K$ and an independent set of size at least $n/(2K+1)$. Every subset of this set is canonical by the same reasoning. On genuine powers the support hypothesis holds whenever $`\mathop{\mathrm{ord}}_p(x)>2n`$. This bounds even dictionaries with arbitrarily many unspecified bits in each rule. The use of weight as the primary order guarantees two required ones. The earlier result for ordinary lexicographic order concerns bounded dictionaries of concrete bit strings. [Concrete lexicographic dictionaries](../2026-12-09/how-many-concrete-forbidden-blocks-can-explain-slow-normal-words.md)
