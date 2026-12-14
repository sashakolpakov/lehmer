# Recovering every subset by permuting one prime power list

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x\in\mathbb F_p^\times$ have order at least $n$. In one reading choose a permutation $\pi$ of $[0,a)$ and observe $\sum_{i<a} w_i x^{\pi(i)}$ for an unknown binary word $w$. All readings use the same word. Let $K$ be the least number of permutations chosen in advance for which **every** word can be recovered from the resulting residues.

The original weighted selection question is equivalent to asking whether $K$ is bounded by an absolute constant. Let $D$ be the largest size of a set of positions with distinct ordinary subset sums, including the empty subset. At every width $a\ge2$,
```math
       \frac{a\ln 2}{\ln |\Sigma_a(x)|}\ \le\ K
          \ \le\ 4\left\lceil\frac{a-1}{D-1}\right\rceil .              \tag{1}
```
Here $D\ge2$ because distinct powers in this prefix cannot be equal or opposite, by the order bound. At $a=1$ a single reading suffices. For every fixed nontorsion algebraic unit with just one expanding or just one contracting conjugate, the exact answer at every sufficiently large eligible reducing prime is $K=\lceil\ln2/\ln M\rceil$, where $M$ is its Mahler measure. The degree-ten example therefore requires exactly five readings at all its sufficiently large reductions.

For the left inequality, each reading can take at most $|\Sigma_a(x)|$ values. The shattering bound gives $|\Sigma_a(x)|\le\sum_{j\le D}\binom aj$. Thus a fixed bound $K\le k$ gives a positive dissociated fraction, at least the smaller solution $u\in[0,1/2]$ of $-u\ln u-(1-u)\ln(1-u)=(\ln2)/k$. Dissociation implies the weighted cap. Conversely any passing weighted selection of size $m>0$ contains a dissociated subset of size greater than $0.14027m$. Equation (1) then gives a fixed number of permutations if $m/a$ is bounded below. [Shattering and the weighted cap](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md)

For a small example take $p=131$ and $x=12$. The order is $65$, and $a=3$. The first three powers are $(1,12,13)$, with $1+12=13$. Their subset sums occupy seven residues. Reading the same bits once more against $(1,13,12)$ separates the only colliding pair, since $1+13\ne12$ in $\mathbb F_{131}$. Thus these two readings recover all eight words and $K=2$.

## Four permutations compare all ternary differences on a block

Fix a dissociated list of $b\ge2$ residues. There are four permutations of these residues such that the only vectors $`e\in\{-1,0,1\}^b`$ whose scalar products with the four permuted lists are all equal are the constant vectors. The permutations may depend on the residues.

Fix any reference permutation and draw three further permutations independently and uniformly. For a fixed nonconstant ternary vector, sort its three symbol counts as $A\ge B\ge C$, so $B\ge1$. Conditional on the sites occupied by the symbol with count $C$, there are $N=\binom{A+B}{B}$ equally likely placements of the other two symbols. They give distinct scalar products. The difference between the values on two such placements is the difference of the two symbols times a difference of distinct binary subset sums. The symbol difference is a unit modulo $p$. Each new permutation therefore has probability at most $1/N$ of matching the reference value. For fixed labeled counts the number of ternary vectors is $\binom bC N$. The events for $e$ and $-e$ coincide, so the probability of missing any nonconstant difference is at most
```math
 \frac12 \sum_{\substack{a_1+a_2+a_3=b\\\text{nonconstant}}}
         \frac{\binom b C}{\binom{A+B}{B}^{2}} .                        \tag{2}
```

For $2\le b<40$ the unhalved rational sum is at most $43/24$, attained at $b=4$. The following exact computation gives the finite check.
```python
from fractions import Fraction
from math import comb

def bound(b):
    total = Fraction(0)
    for i in range(b + 1):
        for j in range(b - i + 1):
            A, B, C = sorted((i, j, b-i-j), reverse=True)
            if B:
                total += Fraction(comb(b, C), comb(A+B, B)**2)
    return total

assert max(bound(b) for b in range(2, 40)) == Fraction(43, 24)
```

For $b\ge40$ observe that $\binom bC/\binom{A+B}{C}\le2^C$ by taking ratios of individual factors, since $A+B-C\ge C$. Also $\binom{A+B}{C}\le N$. Thus the unhalved summand is at most $2^C/N$. At each middle count $B$ there are at most $6(B+1)$ labeled count types. For $B<14$, use $C\le B$ and $N\ge\binom{40-B}{B}$. For $B\ge14$ use $N\ge\binom{2B}{B}\ge4^B/(2B+1)$. The resulting upper bound for the unhalved sum is
```math
   \sum_{B=1}^{13}\frac{6(B+1)2^B}{\binom{40-B}{B}}
   +\frac{6(4\cdot14^2+14\cdot14+20)}{2^{14}} < \frac65 .
```
The second term sums $6(B+1)(2B+1)2^{-B}$ over $B\ge14$. Equation (2) is strictly below one at every size. The four desired permutations exist.

## Comparing overlapping blocks in the original prime group

Choose a dissociated set of $D$ powers. Cover the $a$ input coordinates by $\lceil(a-1)/(D-1)\rceil$ intervals of length $D$ whose consecutive members meet. For example, start the intervals at multiples of $D-1$ and move the last start down to $a-D$ when necessary. For each interval send exactly the $D$ chosen powers to its sites, using the four permutations above, and assign the remaining powers to the other input coordinates in one common order for these four readings.

If two words agree on every reading, subtract corresponding outputs. The contribution from outside each interval is fixed, so the four scalar products with the ternary difference inside it are equal. The difference is thus constant on the interval. The overlaps force it to be constant on the whole word. Every permutation sums its coefficients to $1+x+\cdots+x^{a-1}\ne0$ since the order of $x$ exceeds $a$. Consequently the global constant must be zero. This proves the right inequality in (1).

## Rotations in full blocks and at the two possible ends

For $k\mid a$ put $V_i=\sum_{j<a/k}w_{kj+i}x^{kj}$, $0\le i<k$. In reading $t$, rotate the $k$ powers cyclically by $t$ inside every consecutive $k$-site block. Its output is $Y_t=\sum_{i<k}x^{(i+t)\bmod k} V_i$, and with cyclic row numbering,
```math
           Y_{t+1}-xY_t=(1-x^k)V_{k-1-t},\qquad 0\le t\lt k.
```
If the stride-$`k`$ binary sums are distinct on these $a/k$ sites, these $k$ permutations recover the full word. The order hypothesis ensures $x^k\ne1$.

Suppose every binary equality at $x$ on the full prefix also holds at an algebraic number $\alpha$. For any expanding conjugate $z$ put $r=|z|$. If $r^k\ge2$ then $k$ permutations suffice, without a divisibility condition on $a$. For $a<k$ take all $a$ cyclic rotations, which distinguish all bits by the full-block formula. For $a\ge k$, write $a=lk+b$, $0\le b<k$. When $b=0$, use full blocks as above. A ternary word on the powers of $z^k$ has either all coefficients zero or absolute value at least one. Indeed the modulus of its highest nonzero term minus the sum of the lower moduli is at least one.

For $b>0$, take $l$ full blocks and one short block of length $b$. In row $t$ rotate the powers forward by $t$ within every block, using each block's own length as modulus. If two input words agree on the $k$ prime readings, the equality in every row lifts to $z$. Write $U_i$ for the signed lane difference on the $l$ full blocks at powers $1,z^k,\ldots,z^{(l-1)k}$, and $e_j$ for the bit differences on the short block. For $0\le t<k-1$ put $i=k-1-t$ and $j=(b-1-t)\bmod b$.

If $|1-z^b|<r^b|1-z^k|$, put the short block **first**. Subtracting $z$ times row $t$ from row $t+1$ gives
```math
              (1-z^b)e_j+z^b(1-z^k)U_i=0 .
```
Here $|U_i|<1$, forcing all bits in that lane to agree, and then $e_j=0$.

Otherwise put the short block **last**. The row differences now give
```math
              (1-z^k)U_i+z^{lk}(1-z^b)e_j=0 .
```
The short block was placed last only when $|1-z^b|\ge r^b|1-z^k|\ge |1-z^k|/(r^k-1)$. Every lane satisfies $|U_i|\le (r^{lk}-1)/(r^k-1)$. A nonzero $e_j$ would require $|U_i|\ge r^{lk}/(r^k-1)$, which exceeds this bound. Thus $e_j=0$ and $U_i=0$.

In both cases the $k-1$ differences visit all $b$ initial or final bits. All but one full lane have also been recovered. Any one row recovers the last lane. The same conclusion applies if a contracting conjugate $z$ has $|z|^{-k}\ge2$. Apply the construction at $1/z$ and replace every assigned exponent $i$ by $a-1-i$ in the actual rows. Under equality at $z$, division by $z^{a-1}$ gives equality of the intended rows at $1/z$. Thus $K>k$ forces **every** conjugate of any such lift to lie in the open annulus
```math
                       2^{-1/k}<|z|<2^{1/k}.
```

## The exact answer when one conjugate accounts for the measure

Fix a nontorsion algebraic unit of degree $d$ and multiplicative Mahler measure $M$. Suppose either that just one conjugate is outside the unit disk or that just one is inside. In the first case its modulus is $M$. In the second case its inverse modulus is $M$ by the unit norm. This includes positive or negative real expanding conjugates and inverses of these sources. For a positive Pisot number with no unit assumption the same argument uses its sole expanding conjugate.

At a root $x$ of the minimal polynomial modulo any sufficiently large eligible prime, a signed difference polynomial of width $a$, if nonzero at the source, has absolute norm at most $a^d M^{a-1}<p$. Hence a modular equality implies native equality; reduction gives the converse. Conjugate-coordinate packing gives $|\Sigma_a(x)|\le(6a)^d M^{a-1}$. Indeed at conjugate $v$ the sum has modulus at most $a\max(1,|v|)^{a-1}$. Partition the real coordinates and both real components of each chosen complex coordinate into intervals of length at most $1/2$. Different endpoints in the same box would have a nonzero integral difference of absolute norm less than one.

Take $k=\lceil\ln2/\ln M\rceil$. The conjugate or inverse conjugate of modulus $M$ gives $k$ readings by the block construction. Since $M^{k-1}<2$, at large widths $|\Sigma_a(x)|^{k-1}<2^a$. Fewer than $k$ readings cannot recover all words. This proves $K=k$ at every sufficiently large eligible reduction of the fixed source.

For the degree-ten root $\rho=1.176280818\ldots$ of $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, we have $\rho^4<2<\rho^5$. Moreover every sufficiently large reduction is eligible: if its order were $j<n$, then $p\le |N(\rho^j-1)|\le2^{10}\rho^j$, impossible for large $p$ since $\rho<2$. Thus exactly five readings are necessary and sufficient at every sufficiently large prime with a root. There are arbitrarily large primes with a root. At a sufficiently large multiple of any proposed finite list of primes, the polynomial takes an integer value greater than one and congruent to one modulo every listed prime. [Degree-ten source and original finite test](a-periodic-weighted-subset-of-the-degree-ten-power-list.md)

## The same exact count for growing full-degree radicals

Let $f$ be the fixed minimal polynomial of a source $\lambda$ in the preceding exact-count theorem, write $M=M(f)$ and let $d_0=\deg f$. Allow a positive integer $s$ for which $f(T^s)$ is irreducible. If $s=o(a)$ along any sequence of growing primes, every eligible root $x$ of $f(T^s)$ has
```math
                       K=\left\lceil\frac{\ln2}{\ln M}\right\rceil
```
eventually. In particular this holds at each fixed full-degree radical. The proof uses the single conjugate accounting for the measure of $\lambda$ inside each lane, even when many conjugates of the radical expand.

Let $\alpha^s=\lambda$. Irreducibility gives $[\mathbb Q(\alpha):\mathbb Q(\lambda)]=s$. Powers with exponents congruent to $i\bmod s$ have common factor $\alpha^i$ and then advance by powers of $\lambda$. The $s$ factors for $0\le i<s$ are independent over $\mathbb Q(\lambda)$. On each lane use the $k=\lceil\ln2/\ln M\rceil$ permutations above for its length $n_i$. Choosing the $`t`$th permutation on every lane at once gives a single permutation of the entire original power list. Native equality in each row forces equality on every lane separately, and the $k$ lane readings recover its bits. When $s=o(a)$ all lengths tend to infinity. More generally the same upper construction works on a lane of length $0<n_i<k$ by using all $n_i$ cyclic rotations on that one block and repeating any row until $k$ rows have been supplied. The cyclic difference formula recovers each single bit there.

The polynomial $f(T^s)$ has degree $s d_0$ and measure $M$. For any nonzero native value of a ternary difference word $G$ of width $a$, the absolute norm of $G(\alpha)$ is at most $a^{s d_0}M^{a-1}<p$ eventually on the stated schedule. Hence none of the row partitions acquires a new equality at $x$. Finally, the product over the lanes of the bounds $|\Sigma_{n_i}(\lambda)|\le(6n_i)^{d_0}M^{n_i-1}$ gives
```math
        \ln |\Sigma_a(x)|\le a\ln M+O_\lambda(s\ln(2+a/s)).
```
The error is $o(a)$ for $s=o(a)$. The same strict inequality $(k-1)\ln M<\ln2$ therefore forces at least $k$ readings. When $M<2$ the roots are automatically eligible eventually in this range. An order $j<n$ would give $p\le|N(\alpha^j-1)|\le2^{s d_0}M^j$, which fails at sufficiently large $p$.
