# How long a second binary reading must be to distinguish every message

Let a word $u$ of length $m$ stand for $U(T)=\sum_{i=0}^{m-1}u_iT^i$, with $`u_i\in\{0,1\}`$. For each input word assign a second binary word $c(u)$ of length $n$. At a scalar $x$ read both sums $U(x)$ and $c(u)(x)$. Choose the assignment in advance. Its two readings must distinguish all $2^m$ messages for every nontorsion algebraic unit $x$.

The requirement has a finite test. For each $u\ne v$ compute the rational gcd of $U-V$ and $c(u)-c(v)$. All its irreducible factors must be $T$ or cyclotomic. Indeed a nonzero signed difference, after removal of its initial monomial and adjustment of its leading sign, is monic with unit constant. In particular taking the gcd with a zero second difference is allowed. Write $r(m)$ for the smallest possible second length, allowing zero.

For all sufficiently large $m$ one has
```math
    3.26m\ \le\ r(m)\ \ll
                        \ m\left(\frac{\ln m}{\ln\ln m}\right)^3.
```
The upper bound can use a binary affine map described by two elements of a field of $2^n$ elements. Its parameters can be found by finite search. A fixed upper bound for $r(m)/m$ on an unbounded sequence of widths is equivalent to the uniform positive growth question. Determining whether such an upper bound exists remains open.

The same assignment works on the original cyclic inputs at every sufficiently large prime with prefix width at least $\max(m,n)$, using the prescribed schedule $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and multipliers of order at least $\lceil\log_2p\rceil$. The complete partition of the binary sums at these sites is either discrete or is the partition at a nontorsion unit, so equality of both readings transfers. For $N=\max(m,n)$, their values lie in a product of two copies of the ordinary length-$`N`$ subset-sum set. Consequently that set has at least $2^{m/2}$ elements. [Transfer of every signed equality at the original width](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Extending an arbitrary message by one binary word

Let $\mathcal P_m$ consist of the distinct monic irreducible noncyclotomic unit factors of nonzero signed words of length $m$. It is finite. If it is empty, the first word alone suffices. Otherwise put $H_m=\min_{P\in\mathcal P_m}\ln M(P)$ and
```math
                   s_m=\frac{0.67}{\lceil\ln23/(2H_m)\rceil}.
```
At a root of any candidate the maximum probability of any given sum of a uniform $n$-bit word is at most $2^{-ns_m}$. Indeed the native selection estimate provides at least $ns_m$ positions with distinct subset sums. After the other bits are fixed, at most one setting of the selected bits can give the target. [All-width selection estimate](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

Process messages in any order. In assigning the next check word, every earlier message contributes fewer than $m$ possible factors of the difference of the two first readings. For each such factor, matching the earlier second reading has probability at most $2^{-ns_m}$. If
```math
                         n s_m > m+\log_2 m ,
```
the union of all these forbidden choices has probability less than one. A valid check word exists at each step. All candidates have degree below $m$. Voutier's lower bound for logarithmic Mahler measure, together with finiteness at bounded degree for bounded measure, gives $H_m\gg(\ln\ln m/\ln m)^3$ for large $m$. This proves the upper bound. [Voutier, An effective lower bound for the height of algebraic numbers](https://arxiv.org/abs/1211.3110)

The same construction restricted to nonreciprocal irreducible factors gives a fixed linear check length on that entire class, in unbounded degree. Smyth's theorem gives $M(P)>13/10$ there, and $(13/10)^{12}>23$ makes the fraction at least $0.67/6$. Thus $n=9m$ works for every sufficiently large $m$, simultaneously at all those inputs. The remaining unrestricted question includes reciprocal factors of even degree. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

There is also a short description of an assignment with the same order of redundancy. Take $n\ge m$, fix a polynomial basis for $\mathbb F_{2^n}$ and view the message as a field element in its first $m$ coordinates. Choose the coordinates of $Au+B$ as the check word. For uniform independent seeds $A,B$, the words for each two distinct messages are independent and uniform since their two field evaluations determine $A,B$. The preceding single-factor bound now applies to each pair. If $ns_m>2m+\log_2m$, a union bound over all pairs and their factors gives some valid seed. The comparison of outputs in the finite test still takes place over the rationals.

For the converse let $P$ be any fixed nontorsion unit polynomial, let $H=\ln M(P)$ and write $Y_k(P)$ for its number of distinct length-$`k`$ sums. Its power-basis lattice gives $Y_k(P)\le C_P(k+1)^{\deg P} e^{kH}$ for every $k$. An encoder requires $2^m\le Y_m(P)Y_n(P)$. On any sequence with $n/m$ bounded it follows that
```math
                 \liminf_{m\to\infty} r(m)/m\ \ge\ \ln2/H-1
```
for optimal lengths $n=r(m)$. The same conclusion holds if the lower limit is infinite. The degree-ten Salem polynomial with measure $1.1762808\ldots$ already gives a lower limit exceeding $3.26$. In general a bound $r(m)\le Cm$ on unbounded widths gives $H\ge\ln2/(1+C)$ for every unit. Conversely a uniform gap makes the selection fraction $s_m$ uniformly positive and the greedy construction gives $r(m)=O(m)$ at every width. [Finite bound from the lattice of ordinary sums](two-binary-polynomial-divisibility-tests-at-each-original-width.md#what-one-width-proves-about-every-degree-up-to-a-cutoff) · [Degree-ten Salem number](how-far-apart-the-summands-of-a-salem-collision-can-be.md)

## A change in the size of a single list between one and two readings

Let $A_j(m)$ be the largest number of $j$-tuples of length-$`m`$ binary words in a single list with distinct tuples of outputs at every nontorsion unit. At each width with nonempty $\mathcal P_m$,
```math
       A_1(m)\le \exp(O(\sqrt m)),\qquad
       A_2(m)\ge \frac{2^{m s_m}}{m+1}.
```
Thus the largest size with one reading is subexponential even if the conjecture holds. Two readings already give $\exp(\Omega(m(\ln\ln m/\ln m)^3))$ unconditionally. Uniform positive exponential rate for two readings is equivalent to the gap by the selection estimate and the lattice count. The two components can be read by taking the indicated subsets in the *same* finite cyclic group. Their distinct output pairs imply at least $\sqrt{A_2(m)}$ different ordinary sums there whenever the prime width permits transfer.

For the first bound fix a reference word in the list. Its difference from every other word must be a signed monomial times a product of cyclotomic polynomials, allowing repeated factors. Different words give different differences. To count the possible products, first note that $`\#\{k:\varphi(k)\le x\}=O(x)`$ for $x\ge1$. Indeed put $g(p)=(p/(p-1))^2-1$ and expand $(n/\varphi(n))^2$ as the sum of $\prod_{p\mid d}g(p)$ over squarefree divisors $d$ of $n$. Its summatory function through $y$ is at most $y\prod_p(1+g(p)/p)\ll y$. In $2^j x<n\le2^{j+1}x$, the count with $\varphi(n)\le x$ is therefore $O(2^{-j}x)$. Partial summation gives $\sum_{k\ge1}e^{-z\varphi(k)}\ll1/z$ for $z>0$. For $t>0$ the log of the product-count generating function is thus
```math
      \sum_{k\ge1}\sum_{j\ge1}\frac{e^{-tj\varphi(k)}}j\ll\frac1t.
```
Every product of degree at most $m$ contributes weight at least $e^{-tm}$. Taking $t=m^{-1/2}$ and allowing the two signs and the initial monomial proves the estimate.

There is a quantitative version for lists allowed to have exceptions. Set $K_m=C(\ln m)^4/(\ln\ln m)^3$ for a sufficiently large absolute $C$ and large $m$. Each nonzero signed difference has at most $K_m$ noncyclotomic irreducible factors with multiplicity, since its logarithmic Mahler measure is at most $(\ln m)/2$ and each such factor satisfies the degree bound used above. Fix one word of a list of at least $e^{\epsilon m}$ messages, for fixed $\epsilon>0$. If $B$ different noncyclotomic unit factors occur in its differences from the other words, at most $(B+1)^{\lceil K_m\rceil}$ lists of factors are possible. Including the cyclotomic products counted above forces
```math
                         B\ge \exp(c_\epsilon m/K_m).
```
Moreover at least half this lower bound (with a possibly smaller $c_\epsilon$) must already occur at exponent gcd at most $C_\epsilon K_m$. Indeed if an irreducible is $P(T^h)$ for some $h>r$, splitting a signed difference modulo $h$ shows that $P$ divides each nonempty signed row of length at most $\lceil m/h\rceil$. Over all such $h$ there are at most $m^2 3^{\lceil m/r\rceil}$ possible irreducibles: enumerate one signed row and its irreducible factors, and then choose $h$. Taking $r=C_\epsilon K_m$ with $C_\epsilon$ sufficiently large makes this count less than half the preceding bound. This locates a large family of small-stride collisions for *every* single list of positive rate, even when only differences from one reference word are inspected.

For the second bound draw two independent, uniform pairs of words. When their first words agree, count a potential conflict at cost $2^{-m}$. Otherwise that first difference leaves fewer than $m$ candidate factors. At each candidate the second words have equal readings with probability at most $2^{-m s_m}$. Include identical pairs as conflicts. The fraction $q$ of ordered pairs in conflict is at most $2^{-m}+m2^{-m s_m}$. The graph joining distinct conflicting vertices has an independent set of size at least $1/q$ by the average-degree bound: select vertices earlier than all their neighbors in a random ordering and apply convexity to the reciprocal closed-neighborhood sizes. This proves the claim. The probability argument only needs the bound on atoms for the factors of the first difference. Related common-root estimates for random polynomials use the same conditioning. [Kozma and Zeitouni, On common roots of random Bernoulli polynomials](https://arxiv.org/abs/1109.2316) · [Uniform signed-word comparison](../../research/lehmer-mahler-measure/when-almost-all-signed-words-return-to-zero.md)

## Four message bits need exactly two check bits

Number the four-bit words by their binary integers, low-order bit first. The five words $0,11,4,3,13$ form an odd cycle when two messages are joined if their difference has a nontorsion unit factor. A single check bit would have to differ at every edge. Two check bits suffice by copying the low two message bits. When these are equal the first difference is a monomial times a signed word on at most two consecutive sites. When they differ the second difference has that property. Neither can have a nontorsion unit root. These exact gcd checks verify the cycle and all 120 pairs.
```gp
word(i,n)=sum(k=0,n-1,bittest(i,k)*x^k);
bad(F)=my(V=factor(F)[,1]);for(i=1,#V,if(V[i]!=x&&!poliscyclo(V[i]),return(1)));0;
cycle=[0,11,4,3,13];
for(j=1,#cycle,if(!bad(word(cycle[j],4)-word(cycle[j%#cycle+1],4)),error("cycle edge")));
for(u=0,15,for(v=u+1,15,if(bad(gcd(word(u,4)-word(v,4),word(u%4,2)-word(v%4,2))),error("two check bits"))));
```
