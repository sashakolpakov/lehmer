# The density of very bad primes at fixed parameters

Breuillard and Varjú call a prime $`p`$ **$`(\delta,\varepsilon)`$-very bad** if some $`x\in\mathbb F_p^\times`$ of order at least $`\sqrt{p/\log_2p}`$ has at most $`p^\delta`$ values for the integer polynomials of degree at most $`d`$ and coefficients in $`[-K,K]`$, for every $`d\le(\log_2p)/\delta`$ and $`K\le2^{\varepsilon d}`$. Denote this value set by $`S_d^K(x)`$. For fixed $`0<\delta<1/2`$ and $`\varepsilon>0`$ form the set of minimal polynomials of nontorsion algebraic units

```math
          \mathcal F_{\delta,\varepsilon}
            =\{Q:\log_2 M(Q)+\varepsilon\deg Q<\delta^2\}.             \tag{1}
```

**The natural density of very bad primes equals the fraction of elements of the Galois group of the splitting field of (1) fixing at least one root in the list.** The empty list gives density zero. This is a finite test at fixed rational parameters. The degree is $`<\delta^2/\varepsilon`$, every conjugate has absolute value $`\le M(Q)<2`$, and raising to a common denominator makes (1) a comparison between real algebraic numbers. The original Lehmer equivalence requires a single positive $`\delta`$ working for every $`\varepsilon`$, while this finite degree bound diverges as $`\varepsilon`$ decreases. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363).

## Finding the same factor for two alphabets

If $`\varepsilon\ge\delta^2`$, take $`d=\lfloor(\log_2p)/\delta\rfloor`$. The constants alone give more than $`p^\delta`$ residues for large $`p`$, since $`2\lfloor2^{\delta^2d}\rfloor+1\ge(2^{1-\delta^2}-o(1))p^\delta`$. Assume $`0<\varepsilon<\delta^2`$ and take $`d_0=\lfloor(\log_2 X)/\delta\rfloor`$, $`n=d_0+1`$ and $`K_0=\lfloor2^{\varepsilon d_0}\rfloor<X`$. Let $`F`$ be a difference of independent length-$`n`$ binary words and $`G`$ an independent difference of uniform words on $`[0,K_0]`$. Condition both differences to be nonzero. At a very bad witness with $`p\in[X,2X]`$, each polynomial vanishes at $`x`$ with conditional probability $`\gg X^{-\delta}`$ by Cauchy–Schwarz. The excluded diagonal probabilities are $`2^{-n}`$ and $`(K_0+1)^{-n}`$.

Assign a colliding polynomial one primitive irreducible factor vanishing at $`x`$, with positive leading coefficient. Since $`p>K_0`$, it cannot divide the content or leading coefficient. Apply the [discriminant budget](an-averaged-resultant-bound-for-full-length-prime-field-collisions.md#a-discriminant-budget-for-disagreement) to the primitive squarefree part $`D`$ of $`FG`$. Its degree is $`<2n`$ and $`M(D)\le K_0n`$. The same Vandermonde bound $`|\mathrm{disc}(D)|\le (\deg D)^{\deg D}M(D)^{2\deg D-2}`$ includes the leading coefficient for nonmonic $`D`$. Thus the sum over all $`(p,x)`$ of probabilities that both words vanish with different labels is $`O(n\log(2K_0n)/\log X)=O_{\delta,\varepsilon}(\log X)`$.

For two probability vectors with no common label carrying at least half of each, their dot product is at most $`1/2`$. Indeed if the first has a strict majority of mass $`a`$, the second assigns it mass $`b\le1/2`$, and the dot product is at most $`ab+(1-a)(1-b)\le1/2`$. Thus outside $`O_{\delta,\varepsilon}(X^{2\delta}\log X)`$ pairs every very bad witness has a common label $`Q`$ accounting for at least half of each modular collision law. The binary factor $`Q`$ is monic with constant term $`\pm1`$ because $`x\ne0`$. Its conjugates have absolute value less than two by comparison with the leading term of a signed word. For $`r=\deg Q`$, the probability that $`Q`$ divides the unconditioned large-digit difference is at most $`(K_0+1)^{-r}`$, by fixing all but the first $`r`$ digits in one of the independent words. This probability is $`\gg X^{-\delta}`$ by the common label. Therefore $`r\le\delta^2/\varepsilon+o(1)`$. Only finitely many $`Q`$ remain, including the endpoint degree. Cyclotomic members of this list have bounded root order after reduction and cannot be witnesses for large $`p`$.

## A lower bound with its endpoint constant

Fix one candidate $`Q`$ and a root $`\alpha`$. Let $`A`$ be multiplication by $`\alpha`$ in the integral power basis of $`\mathbb Z[\alpha]\simeq\mathbb Z^r`$, and $`v_j`$ the column of $`\alpha^j`$. For $`d\ge2r-1`$ and sufficiently large $`K`$ we have

```math
    (2K-O_Q(1))^r M(Q)^{d+1-r}
     \le |S_d^K(\alpha)|
     \le O_Q\!\left(((d+1)K+1)^r M(Q)^d\right).                     \tag{2}
```

For the upper bound partition each real Minkowski coordinate into intervals of length $`1/4`$, using real and imaginary coordinates at complex places. Distinct algebraic integers cannot occupy the same box by the nonzero norm bound. Each word at $`\sigma`$ has size at most $`K(d+1)\max(1,|\sigma(\alpha)|)^d`$.

For the lower bound put $`Z=\sum_{j=0}^d[-v_j,v_j]`$ and $`B=\|Q\|_1/2`$. A lattice point $`y\in(K-B)Z`$ has a real coefficient representative $`f`$ bounded by $`K-B`$ and an integer representative $`g`$ of degree below $`r`$. The real kernel of the power-basis column map consists of the multiples of $`Q`$ by polynomial division with remainder. Write $`f-g=Qb`$ and round the coefficients of $`b`$ to the nearest integers. This gives an integer representative within $`B`$ of $`f`$ in each coefficient. The first $`r`$ columns are the identity, so $`Z`$ contains $`[-1,1]^r`$. The unit cubes centered on realized lattice points therefore cover $`(K-B-1/2)Z`$.

The volume of $`Z`$ equals $`2^r`$ times the sum of the absolute maximal minors. Its first and last $`r`$ columns together form $`[I,A^{d+1-r}]`$. Their maximal minors include all the $`k\times k`$ minors of $`A^{d+1-r}`$, by completing complementary rows using columns of the identity. The sum of their absolute values dominates the spectral radius of its $`k`$th exterior power. Taking $`k`$ to count the expanding eigenvalues gives $`M(Q)^{d+1-r}`$, proving (2).

## Testing the candidate at every allowed degree

Put $`h=\log_2 M(Q)+\varepsilon r`$. At every root $`x`$ of $`Q\bmod p`$, all distinct values of $`S_d^K(\alpha)`$ remain distinct upon reduction provided

```math
                           (2K(d+1))^r M(Q)^d\lt p .                    \tag{3}
```

Indeed a nonzero difference evaluating to zero at $`x`$ has norm divisible by $`p`$ by the resultant, and its absolute norm is bounded by the left side.

If $`h>\delta^2`$, take $`0<c\le1`$ with $`\delta^2<ch<\delta`$. At $`d=\lfloor c(\log_2p)/\delta\rfloor`$ and $`K=\lfloor2^{\varepsilon d}\rfloor`$, (3) holds and (2) gives more than $`p^\delta`$ values. If $`h=\delta^2`$ use $`c=1`$. Condition (3) still holds. The lower bound in (2), divided by $`p^\delta`$, is at least

```math
             (1-o(1))\,2^{r-\delta^2}M(Q)^{1-r}>1
```

for large $`p`$, since $`1\le M(Q)\le2^{\delta^2}<2`$. This excludes equality, including for polynomials with no unit-circle conjugates. If $`h<\delta^2`$, the upper bound in (2), also valid for $`d<2r-1`$, gives at most $`p^{h/\delta+o(1)}<p^\delta`$ values at every allowed degree and coefficient bound, hence also after reduction.

For each member of (1), only $`O_Q(X/\log^2 X)`$ primes in this dyadic interval have a reduced root with order below $`\sqrt{p/\log_2p}`$. Such a prime divides a nonzero $`\mathrm{Res}(Q,T^j-1)`$ for $`j\ll\sqrt{X/\log X}`$. The sum of their logarithmic absolute values is $`O_Q(X/\log X)`$ by the product over conjugates. Outside this density-zero set and the $`O_{\delta,\varepsilon}(X^{2\delta}\log X)`$ exceptions above, very badness is exactly the presence of a linear root of one of the polynomials in (1). Chebotarev's density theorem gives the fixed-point fraction, with the finitely many ramified primes immaterial. [Degree-one primes and the order estimate used by Breuillard and Varjú](https://arxiv.org/pdf/1810.13363#page=4).

## A positive-density obstruction at explicit parameters

At $`\delta=49/100`$ and $`\varepsilon=1/2000`$, at least $`63/160`$ of the primes are very bad. Lehmer's polynomial

```math
              P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1
```

belongs to (1). Indeed $`P(T)=T^5 q(T+T^{-1})`$ with $`q(Y)=Y^5+Y^4-5Y^3-5Y^2+4Y+3`$. Sign changes give four roots of $`q`$ in $`(-2,2)`$ and one above two. The expanding root $`\lambda`$ of $`P`$ lies between one and $`11763/10000`$, and $`(11763/10000)^{10000}<2^{2351}`$. Thus $`\log_2 M(P)<2351/10000=\delta^2-10\varepsilon`$.

The trace quintic is irreducible modulo two and has squarefree factor degrees two and three modulo five. Its Galois group is transitive of prime degree and contains a transposition by cubing the latter Frobenius element. A primitive permutation group containing a transposition is the full symmetric group: the graph of its conjugate transpositions is connected by primitivity, and its edges generate the symmetric group. On the five reciprocal pairs of $`P`$, complex conjugation flips exactly four pairs. Its conjugates therefore generate all the even sign changes. Since $`\mathrm{disc}(P)=36497^2`$, all permutations on the ten roots are even. It follows that the group is exactly the even signed permutations on five pairs. This action is transitive on the ten roots, which also proves irreducibility of $`P`$. Of its $`16\cdot120`$ elements, $`756`$ fix a root: for each permutation of the five pairs, count the even flip sets omitting at least one of its fixed coordinates. Chebotarev therefore gives density $`756/1920=63/160`$ from this polynomial alone. [Exact polynomial and permutation checks, using SymPy](verify_full_length_prime_field_collisions.py).
