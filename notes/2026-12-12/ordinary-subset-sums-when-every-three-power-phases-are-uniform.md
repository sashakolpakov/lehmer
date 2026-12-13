# Ordinary subset sums when every three power phases are uniform

Let $n=\lceil\log_2 p\rceil$, and let $S_n(x)$ consist of all sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Call $x$ eligible when its order is at least $(\log_2p)(\log_2\log_2\log_2p)$. For uniform $h\in\mathbb F_p$, place the residues $hx^j/p$ on the circle $\mathbb R/\mathbb Z$, using integer representatives.

For every $\epsilon>0$ there is $a>0$ with the following property. Outside $O_\epsilon(X^\epsilon)$ primes in $[X,2X)$, at each eligible $x$ with $|S_n(x)|\le X^a$, every choice of three distinct positions of diameter at most $X^a$ satisfies

```math
 \sup_{I_1,I_2,I_3}
 \left|\Pr_h\left(\frac{hx^{j_i}}p\in I_i\ (1\le i\le3)\right)
                 -\prod_{i=1}^3 |I_i|\right|
 \ll X^{-a}\log^3 X.                                                  \tag{1}
```

The supremum is over arbitrary circular intervals, and $|I_i|$ denotes normalized length. One interval may be the whole circle, giving the two-position conclusion as well. Conditioning on $h\ne0$ costs at most $1/p$. Both the range of positions and the precision in (1) are polynomial in the prime. Any larger discrepancy gives polynomially many ordinary subset sums at the original $x$. This restricts the remaining case of the finite-field formulation of Lehmer's problem. [Finite-field formulation, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## A count of short integer relations among three powers

Write $K\ge1$, $T\ge2$, $2\le Z<X$, and use $`n_*=1+\lfloor\log_2(2X)\rfloor`$. For an absolute $c>0$ and $2\lceil K\rceil\le X^c$, the number of dyadic primes admitting an eligible $x$ with $|S_n(x)|\le K$ and a nonzero relation on at most three distinct positions of diameter $\le T$ with product of the absolute nonzero coefficients $\le Z$ is

```math
 \ll (1+K) T^2 Z\log^2(2Z)
        \frac{T\log(2n_*)+n_*\log(3Z)}{\log X}.                        \tag{2}
```

Translate the first occupied exponent to zero. There are $O(T^2)$ choices of the other exponents. Counting signed coefficient triples with product at most $Z$ costs $O(Z\log^2(2Z))$, by first fixing two absolute values and summing their reciprocals. This includes binomials and monomials. Divide out the coefficient gcd, which is smaller than $p$, to obtain a primitive polynomial $F$. A monomial cannot vanish at the mark. For larger supports let $P$ be a primitive irreducible factor vanishing at $x$ modulo $p$, and let $\alpha$ be a complex root. Such a factor exists by Gauss's lemma.

There is an absolute $c>0$ such that every $P$ able to mark an eligible $x$ has at least $X^c$ distinct native binary sums of width $n$ for large $X$. If $P$ is cyclotomic, say $\Phi_q$, the order of $x$ divides $q$, hence $\varphi(q)\ge\varphi(\mathop{\rm ord}_p x)\gg n$ by the classical totient bound and the order cutoff. The first $\min(n,\varphi(q))$ positions are rationally independent. For a nontorsion $\alpha$ which is not an algebraic unit, every distinct pair of binary words has distinct values, since a trimmed nonzero difference has leading and constant coefficients $\pm1$. If $\alpha$ is a nonreciprocal unit, Smyth's theorem gives a uniform Mahler gap. For a reciprocal nontorsion unit root of $A+Bz^s+Cz^t$, evaluating at $\alpha,\alpha^{-1}$ and multiplying after isolating the last term gives

```math
 \alpha^s+\alpha^{-s}=(C^2-A^2-B^2)/(AB).
```

This rational algebraic integer has absolute value greater than two, since the other integral values give roots of unity. Thus $\alpha^s$ generates a real quadratic field. The norm of $\alpha$ down to that field is a nontorsion quadratic unit, as its $s$-th power is a positive integral power of $\alpha^s$. Its measure is at least the golden ratio by the integer trace bound, and at most $M(P)$ by taking products over norm fibers. A nontorsion algebraic unit cannot be a root of a binomial. This gives a uniform Mahler gap for all nontorsion unit factors in question. The native support theorem then gives the asserted $X^c$. It applies at each finite width by submultiplicativity under concatenation. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Native support theorem](https://arxiv.org/pdf/1810.13363#page=1) · [Quadratic norm argument](../../solved-conjectures/research/lehmer-mahler-measure/turning-a-bounded-integer-return-into-one-signed-binary-collision.md#removing-inverse-pairs-of-known-measure) · [Totient bound](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=25)

Split the dyad into its at most two widths. For each $P$ capable of marking an eligible multiplier and each applicable width, fix $2\lceil K\rceil$ binary words pairwise distinct at $\alpha$. At any prime with the indicated slow mark and factor, at least $\lceil K\rceil$ unordered pairs of these words agree at $x$, since at most $\lfloor K\rfloor$ distinct residues occur. For each chosen pair its difference $W$ has a nonzero integer resultant with $P$, and

```math
       \log|\mathop{\rm Res}(P,W)|
         \le (\deg P)\log n + n\log M(P).
```

Indeed $|W(z)|\le n\max(1,|z|)^{n-1}$, and the leading coefficient in the resultant is included in $M(P)$. Every dyadic prime with that collision divides the resultant. Sum the bound over word pairs and divide by $\lceil K\rceil\log X$. Finally sum over irreducible factors of $F$, using $\sum_P\deg P\le T$ and $\sum_P\log M(P)\le\log M(F)\le\log(3Z)$. This gives (2). The native words may depend on the factor, since this last sum uses only their count, width and coefficient bound.

## From relations to the interval discrepancy

For $r\le3$ distinct sites fix $v_i=x^{j_i}$. A nonconstant frequency vector on the discrete torus contributes to the box probability exactly when $\sum_i k_i v_i=0$ modulo $p$. Use the centered representatives $|k_i|\le(p-1)/2$. For an interval the magnitude of its discrete Fourier coefficient at $k_i\ne0$ is at most $1/(2|k_i|)$ by the geometric sum. At $k_i=0$ it is at most one. The constant term equals the product of the discrete marginals and differs from the product of lengths by $O(r/p)$.

If there is no nonzero relation with $\prod_{k_i\ne0}|k_i|\le Z$, separate nonzero modes by support, coordinate signs and dyadic ranges $U_i\le|k_i|<2U_i$ there. Put $V=\prod U_i$. An occupied box must have $2^r V>Z$. It has $O_r(1+V/Z)$ dual points. To see this, take dyadic subboxes of integral side widths dividing the $U_i$. When $V>Z$, choose the widths with product the largest power of two at most $Z$ by successively halving widths. Otherwise use the original box. Two distinct dual points in one subbox have a nonzero centered difference with product of its nonzero absolute entries at most the product of the widths. Their difference contradicts the assumption. Thus each occupied box contributes at most $O_r(1/Z)$ to the absolute Fourier sum. There are $O_r((1+\log p)^r)$ boxes, which proves the asserted discrepancy bound at $r=3$. Taking $K=T=Z=X^a$ in (2), the exceptional count is $X^{5a+o(1)}$. Choose $a<\min(c/2,\epsilon/6,1/12)$ to obtain (1).

One can recover the smallest product from box counts up to these logarithmic factors. For a nonzero dual vector supported on $J$, take circles of arc length $1/(2|k_i|)$ on $J$ and full circles elsewhere. As the box translates, its signed discrepancy relative to continuous volume has Fourier coefficient of magnitude $\prod_{i\in J}1/(\pi|k_i|)$ at that vector. Some translate attains at least this discrepancy. This uses the Fourier series only through one coefficient of the translated, bounded discrepancy function.

## Two growth exponents with the same three-position bounds

There is a positive-density family of primes admitting multipliers $x,x^2$ for which (1) holds for both marks, and nevertheless

```math
  \log |S_n(x)|=n\log\lambda+O(\log n),\qquad
  \log |S_n(x^2)|=2n\log\lambda+O(\log n),                             \tag{3}
```

where $1<\lambda<\sqrt 2$ is the largest real root of $P(L)=L^6-L^4-L^3-L^2+1$. For every fixed $0<a<1/4$ the discrepancy is $O_a(X^{-a}\log^3 X)$ at all triples through diameter $X^a$ for both marks, outside $O_a(X^{4a+o(1)})$ primes in each dyad. The more precise cost is $O(T^2 Z\log^2(2Z)(T+\log(3Z))/\log X)$.

Dividing $P$ by $L^3$ yields the trace cubic $z^3-4z-1$, $z=L+1/L$. Its roots lie in $(-2,-1),(-1,0),(2,3/\sqrt2)$ by signs. It has no rational root. The discriminant $z^2-4$ is negative at two real embeddings of this cubic field, so it has no square root in the field. This proves irreducibility of $P$ and gives the conjugates $\lambda,\lambda^{-1}$ and four numbers of modulus one. The upper endpoint $3/\sqrt2=\sqrt2+1/\sqrt2$ proves $\lambda^2<2$.

Neither $\lambda$ nor $\lambda^2$ satisfies any nonzero integer relation on at most three distinct powers. For a trinomial the reciprocal calculation above would make $\lambda^m+\lambda^{-m}$ rational at some $m>0$. At its real embedding that number exceeds two. At an embedding taking $\lambda$ to the unit circle it lies in $[-2,2]$. A binomial gives a rational power, ruled out by the same embeddings. Consequently all norms $N_{\mathbb Q(\lambda)/\mathbb Q} F(\lambda^k)$ for $k=1,2$ in the preceding count are nonzero and have log absolute value at most $6\log(3Z)+2T\log\lambda$. Removing their dyadic prime divisors gives the stated cost and the uniform discrepancy bounds, as well as order greater than $T$ when $Z\ge1$. Primes splitting completely in the splitting field have positive density by Chebotarev, so they supply a simultaneous reduction $\lambda\mapsto x$ on a positive-density subset after the stated exclusions when $a<1/4$. [Split-prime argument](https://arxiv.org/pdf/1810.13363#page=4)

For $b=\lambda$ or $\lambda^2$, put $L=1/(b-1)$. Since $1<b<2$, the two intervals $[0,L]$ and $1+[0,L]$ cover $[0,bL]$. Iteration gives $S_n(b)+[0,L]=[0,b^nL]$ and $|S_n(b)|\ge b^n$. For each nonzero difference between two distinct native values, the contracting conjugate is bounded at every width and the four circle conjugates have modulus at most $n$. Its nonzero integral norm gives a separation of at least $c_b n^{-4}$ at the real embedding. All values fit in an interval of length $O_b(b^n)$, giving $|S_n(b)|\ll_b n^4 b^n$. The absolute norm of each such difference is at most $C_b n^4 b^n<p$ for large $p$. Thus on every reducing prime all native distinctions survive at width $n$, simultaneously for both marks. This proves (3).

The example gives different positive exponential rates under the same pair and triple tests. Proving a positive uniform lower bound for all eligible multipliers satisfying (1) is still needed. [Fourth-order tests at logarithmic width](which-four-logarithmic-fourier-correlations-can-persist-at-a-slow-prime.md)

## Counting the frequencies in a fixed outer annulus

At each of the same reducing primes, let $y=x$ or $x^2$ and $b=\lambda$ or $\lambda^2$ respectively. For $0<t<1$ fixed, the normalized binary Fourier amplitude satisfies

```math
 U_y(h)=\prod_{j\lt n}|\cos(\pi hx_y(j)/p)|,\qquad x_y(j)=y^j\bmod p,
 \qquad
 \frac{1}{p-1}\#\{h\ne0:U_y(h)\ge t\}=b^{-n+o(n)}.                    \tag{4}
```

The absolute value makes the choice of representative immaterial. Thus even with the three-position marginals of both marks polynomially close to independent, the counts of frequencies in the same outer annulus differ by a factor $\lambda^{n+o(n)}$. The estimate also holds for $t=t_n\to1$ when $\log(1/(1-t_n))=o(n)$.

For the lower bound, a sum of $k$ independent copies of the ordinary binary word has support at most $O((k+1)^6(n+1)^4 b^n)$. Indeed its native real range is $O(kb^n)$, its contracting coordinate is $O(k)$, and its four circle coordinates are $O(kn)$. The norm of a nonzero difference bounds the real spacing below by a constant times $(k+1)^{-5}(n+1)^{-4}$. Reduction only decreases support. Parseval and Cauchy–Schwarz now give the reciprocal of that support bound as a lower bound on $\mathbb E_h U_y(h)^{2k}$. The contribution of $h=0$ is $1/p$, and the part with $U_y(h)<t$ contributes at most $t^{2k}$. For fixed $t$ take $k=\lceil C_t n\rceil$ with $2C_t\log(1/t)>\log b$. For moving $t_n$ take $k=\lceil C n/\log(1/t_n)\rceil$ with $2C>\log b$. Then $k=e^{o(n)}$, and both removed contributions are exponentially smaller than $b^{-n-o(n)}$ because $b<2$.

For the upper bound fix $t>0$. At any frequency with $U_y(h)\ge t$ the centered phases $\theta_j=hy^j/p\bmod1$, represented in $[-1/2,1/2]$, satisfy $\sum_j\theta_j^2\le A_t$ by $|\cos(\pi u)|\le\exp(-2u^2)$ on this interval. Choose an integer block length $m$ and split the word into consecutive length-$`m`$ blocks, dropping the final remainder. Discard blocks with $\sum_{j\in B}\theta_j^2>1/(100m)$. At most $100A_t m$ are discarded. On every retained block all possible subset phases have absolute value before reduction bounded by $(m\sum_{j\in B}\theta_j^2)^{1/2}\le1/10$. The real part of the Fourier transform of any probability distribution on its binary words is consequently at least $\exp(-C m\sum_{j\in B}\theta_j^2)$, by the cosine bound from below on this smaller interval.

Choose a subset $D_m\subset S_m(b)$ of size at least $c_b b^m$ whose distinct real elements are more than $1/(b-1)$ apart. The interval covering used in (3) gives a maximum gap at most $1/(b-1)$, so greedy selection in increasing order reaches successive points within $2/(b-1)$ of each other and covers the span up to one last gap. Choose one binary representative per selected value. Every concatenation of these selected blocks in the retained positions, using all-zero blocks in the other positions, has a distinct native evaluation. At the highest differing block the two block values differ by more than $1/(b-1)$ before scaling, whereas the entire earlier digit span after the same normalization is strictly less than $1/(b-1)$. The exact preservation of native distinctions at large reducing primes therefore also gives distinct modular sums.

For each fixed pattern of $r$ retained blocks take the uniform independent distribution on their selected words. The full-frequency average of its squared transform is $|D_m|^{-r}$ by this injectivity. At every frequency having that pattern and $U_y(h)\ge t$, the transform modulus is at least $\exp(-C m A_t)$ by the block estimate. Markov's inequality bounds the proportion by $\exp(2C m A_t)|D_m|^{-r}$. There are at most $\exp(O_t(m\log(2n)))$ possible patterns, and $r\ge\lfloor n/m\rfloor-O_t(m)$. Taking $m=\lfloor n^{1/3}\rfloor$ gives an upper bound $\exp(-n\log b+O_{b,t}(n^{2/3}))$. For moving thresholds tending to one the same bound holds by using any fixed lower threshold for all sufficiently large $n$. This proves (4).

At the completely split prime $p=130147$ the choice $x=11976$ gives $x^2=2582$ and $n=17$. Direct enumeration finds 45308 and 85075 ordinary sums respectively. At threshold $t=1/10$ the two counts of nonzero frequencies are 86 and 6. This prime has extra collisions compared with characteristic zero at width 17. Formula (3) uses eventual injectivity and (4) is an asymptotic count. [Finite checks](verify_log_fourier_covariance.py)

The sharp count is $\asymp_t p b^{-n} n^{-2}$ for each of these two marks. This follows from the four unit-circle embeddings and a uniform count of small phase energies at the fixed algebraic unit. [General count and shrinking annuli](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)
