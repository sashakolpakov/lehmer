# Factorial moments of binary sums that mix exponent classes

At a prime $p$ let $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and let $S_t(x)$ be the set of sums of subsets of $1,x,\ldots,x^{t-1}$ in the prime field. The following test for the degree tail uses ordinary subset-sum sets at powers of a multiplier. At $T=6/5$ its unweighted mean has a gap: it is exactly four if the known four signed polynomials exhaust the power-stable exceptions, and at least six otherwise.

Fix $1<T\le6/5$. Take each $x$ of order at least $n$ admitting a binary collision at width $a$. Put $q$ equal to the minimum size of a symmetric difference in such a collision minus two. Retain $x$ if $|qS_a(x)|<T^a$. For each prime $\ell<a$ set $m_r=\lceil(a-r)/\ell\rceil$ for $0\le r<\ell$. Count the retained $x$ if for every such $\ell$
```math
               |S_a(x)| < \prod_{r=0}^{\ell-1}|S_{m_r}(x^\ell)|.       \tag{1}
```
Write $C_T(p)$ for this count. The product is the number of different lists of subset sums obtained by reading the exponent classes modulo $\ell$ separately. Strict inequality says that two such lists give the same total. Equivalently there is a signed return at which some individual class sum is nonzero. No test against either of the known exceptional polynomials occurs in the definition.

## Which sources can survive the test

For a nontorsion algebraic unit $\alpha$ write $P$ for its monic minimal polynomial and $H=\log M(P)$. Distinct polynomials are counted separately, including reflection of the argument. Define $\mathcal C_T$ to be the set of $P$ with $M(P)<T$ such that for each prime $\ell$ there is a signed polynomial $W$ with $W(\alpha)=0$ and with at least one nonvanishing class sum modulo $\ell$. The signed coefficients belong to $`\{-1,0,1\}`$. This condition is invariant under conjugacy, inversion of a unit and $\alpha\mapsto-\alpha$.

Every source in $\mathcal C_T$ has exponent gcd one. More generally, whenever the prime-field test passes at a sufficiently large prime its lifted polynomial has exponent gcd one. Indeed, from a retained mark the natural-width resultant argument gives an irreducible unit polynomial $P$, degree $d<a$ and $M(P)<T$, and identifies all signed equalities at the marked root with their characteristic-zero equalities. If $P=B(X^\ell)$ with $\ell$ prime, then every multiple $W$ splits as $\sum_{r<\ell}X^r W_r(X^\ell)$ with every $W_r$ divisible by $B$. This follows by monic division or the free power basis over $\mathbb Z[X^\ell]$. For that $\ell\le d<a$, every colliding pair already has its sums equal in each class. [Natural-width lift and sharp digit test](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies)

Conversely, every **power-stable** source of measure less than $T$ is in $\mathcal C_T$. Here power-stable means that all positive powers generate the same number field. Write $s(\alpha)=\lim_t t^{-1}\log|S_t(\alpha)|$. Embedding bounds give $s(\alpha)\le H$. For $\ell\ge2$ power stability gives $\log M(\alpha^\ell)=\ell H$. The all-width binary Gram lower bound therefore gives
```math
 s(\alpha^\ell)\ge (1-e^{-2\ell H})/2>H \qquad(0\lt H\le\log(6/5)).
```
For the strict inequality compare at $\ell=2$. The function $(1-e^{-4H})/2-H$ is strictly concave, vanishes at zero and is positive at $\log(6/5)$ since $(1-(5/6)^4)/2>1/5>\log(6/5)$. At increasing width the logarithm of the product in (1), divided by width, tends to $s(\alpha^\ell)$. It eventually exceeds the corresponding full-word rate $s(\alpha)$, so the required signed return exists. [Gram estimate and embedding bound](counting-common-refinements-of-binary-sums-at-prime-roots.md#passing-from-a-joined-reading-to-a-product-polynomial)

For a fixed $P$ that has passed all these characteristic-zero conditions, finitely many signed returns suffice. Start with one nonzero signed multiple $W_0$ of $P$, which exists because $s(\alpha)\le H<\log2$. For every $\ell>\deg W_0$, its distinct sites lie in distinct classes. Choose one witness for each of the remaining finitely many primes. For all sufficiently large primes having a root $x$ of $P$, the nonzero class sums in these fixed witnesses stay nonzero by their norms. The witness $W_0$ also bounds $q$ by a constant depending only on $P$. The fixed-alphabet embedding bound $(1+2qa)^d M(P)^{a-1}$ then makes $|qS_a(x)|<T^a$ at sufficiently large width. Every such root is eligible: if $x^j=1$ with $j<n$ then $p\le|N(\alpha^j-1)|\le2^d T^j<p$ at large $p$, since $T<2$. Consequently each fixed source in $\mathcal C_T$ contributes all its scalar roots eventually.

For a fixed source of measure below $T$ outside $\mathcal C_T$, choose a prime $\ell$ for which every signed return is classwise zero. At large primes the signed equalities of width $a$ at a residue root lift by the bound $a^d M(P)^{a-1}<p$. It follows that no such root passes (1) once $a>\ell$. Other sources of measure at least $T$ cannot be lifts of retained marks by the digit bound.

## The unweighted prime mean

Let $\mathcal P_T$ be all the monic power-stable nontorsion unit polynomials with measure below $T$. Then $\mathcal P_T\subseteq\mathcal C_T$, and these sets are finite or infinite together. To see the other direction of the finiteness assertion, if $\mathcal P_T$ is finite every unit below $T$ has bounded stable degree. Its class norm has the same measure, is power-stable, and has degree equal to that stable degree. At any fixed bound on stable degree, only finitely many monic irreducibles of exponent gcd one can have measure below $T$. This last assertion accounts also for torsion twists. [Class norm and finite template theorem](the-rational-degree-series-at-bounded-stable-degree.md#the-finite-list-of-polynomials-before-substitution)

In the finite case a finite list therefore contains every possible lifted polynomial at all large primes. The preceding classifications give, uniformly for sufficiently large $p$,
```math
             C_T(p)=\sum_{P\in\mathcal C_T}\#\{x\in\mathbb F_p:P(x)=0\}.
```
Distinct fixed polynomials have disjoint reductions away from the primes dividing their nonzero pairwise resultants. Chebotarev and the transitive fixed-point formula give dyadic mean one for the root count of each irreducible. If there are infinitely many sources, the same argument applied to each finite subcollection gives divergence. Thus, writing $\mathbb E_X$ for the average over primes $X<p\le2X$,
```math
                        \lim_{X\to\infty}\mathbb E_X C_T(p)
                          = |\mathcal C_T|.                           \tag{2}
```
These statements about means persist after discarding a fixed density-zero set of primes. Each finite-subcollection root statistic is bounded. In particular any finite upper bound on the lower limit in (2) proves that only finitely many exceptional power-stable polynomials exist. It therefore gives a uniform positive measure gap, even when the bound exceeds the known low-degree contribution. [Fixed-field Chebotarev and the root-count formula](../../research/lehmer-mahler-measure/the-exact-binary-cutoff-on-a-salem-division-line.md#exact-contribution-to-the-prime-field-count)

At $T=6/5$ the exponent-gcd-one sources of stable degree through 55 are exactly $L(X),L(-X),S(X),S(-X)$ of degrees 10 and 18, and all four are power-stable. Any further source implies a power-stable source of degree at least 56, together with its distinct sign partner. Consequently (2) is either four or at least six. A proved upper bound strictly below six would identify the full list below $6/5$. The unrestricted upper bound is open. [Exact small-degree census and sign pairs](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

## A degree cutoff from a factorial moment

Write $b(p)=\lfloor C_T(p)/4\rfloor$ and $(b)_k=b(b-1)\cdots(b-k+1)$, taken to be zero for $k>b$, with $(b)_0=1$. If $\mathcal C_T$ is finite, partition all its algebraic roots into four-element sets $`\{\alpha,\alpha^{-1},-\alpha,-\alpha^{-1}\}`$. The sources are reciprocal by Smyth's theorem. The two signs give distinct minimal polynomials since the exponent gcd is one. Choose one of these polynomials per sign pair, for example the one having positive coefficient at its smallest odd exponent with nonzero coefficient. Each four-element set then has two distinguished orientations, the reciprocal pair lying in the chosen polynomial. The Galois action preserves the distinction. Let
```math
             B_T=\tfrac14\sum_{P\in\mathcal C_T}\deg P
```
be the total number of four-element sets, with $B_T=+\infty$ for infinite $\mathcal C_T$.

For each fixed integer $k\ge1$ the prime mean of $2^k(b(p))_k$ converges in the extended nonnegative reals. In the finite case the limit is exactly the number of Galois orbits on ordered lists of $k$ distinct four-element sets with one orientation chosen per set. Indeed each oriented set consists of a chosen root, with the other three recovered rationally from it. At an unramified prime, a fixed orientation is equivalent to all four roots reducing to distinct scalars in $\mathbb F_p$, away from the finitely many discriminant and resultant primes. There are exactly $2^k(b(p))_k$ fixed lists. Chebotarev followed by Burnside's lemma proves the formula. With infinitely many sources, choose any number of distinct sign-paired sources from $\mathcal P_T$. Lists choosing one set from each of $k$ distinct source pairs have distinct Galois orbits for distinct ordered choices of the pairs. Finite-subcollection lower bounds therefore give divergence for every fixed $k$. This proof also works after any fixed density-zero deletion.

It follows that the first $k\ge1$ with
```math
                  \liminf_{X\to\infty} \mathbb E_X\,2^k(b(p))_k<1     \tag{3}
```
is exactly $B_T+1$ when the catalogue is finite. There is no such $k$ when it is infinite. In generating-function form the mean of $(1+2z)^{b(p)}$ has, coefficientwise in the finite case, a polynomial limit of degree $B_T$. Its coefficient of $z^k$ times $k!$ is the integer orbit count. Any single certified inequality (3) at $k$, with no requirement to find the first one, bounds $B_T\le k-1$. At $T=6/5$ the known roots already occupy $5+9=14$ sets. A new power-stable sign pair at degree $d$ occupies $d/2$ further sets, so (3) cuts every possible residual degree down to $d\le 2(k-15)$. In particular **the test at $k=42$ would exclude the entire tail**, since its first possible degree is 56. This is an unweighted subset-sum statistic; degrees enter through the proof of its prime averages. [A separate prime-field statistic recovering the degree sum directly](recovering-the-degree-weighted-mahler-count-from-one-prime-cycle.md)

There is a corresponding real-variable test with all falling factorials at once. For integer $b\ge0$ put
```math
        F(b)=\sum_{k=0}^{b}2^k(b)_k
             =\int_0^\infty e^{-t}(1+2t)^b\,dt.
```
Each order through $B_T$ contributes an orbit in the finite case. Thus $1+B_T\le\liminf_X\mathbb E_X F(b(p))$, with divergence in the infinite case by the first moment alone. A finite upper bound $K$ here gives the numerical cutoff $B_T\le\lfloor K\rfloor-1$. The finite ordinary work remaining then has the same degree bound as (3) at $k=\lfloor K\rfloor$. None of these upper estimates follows from a calculation at finitely many primes.

## Exact polynomial for the known low-degree contribution

At $T=6/5$ let $b_0(p)$ count just the four-element sets from the known four polynomials that appear over $\mathbb F_p$. Unconditionally, the complete generating polynomial for this contribution is
```math
 \lim_{X\to\infty}\mathbb E_X (1+2z)^{b_0(p)}
   =G_5(z)G_9(z),\qquad
 G_r(z)=\sum_{k=0}^{r-1}\frac{z^k}{k!}+\frac{2z^r}{r!}.               \tag{4}
```
This is the full limit for $b(p)$ if no further power-stable source occurs. Its coefficient of $z$ equals two, giving the four scalar roots on average in (2). Its degree is 14. Replacing $z$ by $(t-1)/2$ gives the ordinary probability generating polynomial for the number of four-element sets. In particular (4) determines all the low-degree prime frequencies without sampling primes.

Here are the field calculations. Write $P(X)=X^r f(X+X^{-1})$ using the positive-exterior representatives $L,S$. Their trace polynomials for $r=5,9$ have respective Galois groups $S_5,S_9$. Both are irreducible modulo 2. Factor degrees modulo 5 for $r=5$ are $2,3$ and modulo 11 for $r=9$ they are $2,7$, all factors simple. Each group therefore contains a transposition. The transitive action in degree five is primitive. In degree nine the 7-cycle precludes a block system of three triples since its permutation group has order dividing $6^4$. A primitive group containing a transposition is the whole symmetric group: the graph formed by its conjugate transpositions is connected by primitivity and its edges generate the symmetric group.

All trace roots $t_i$ are real. The reciprocal splitting field is obtained over the trace splitting field by adjoining the square roots of $t_i^2-4$. Their product before taking square roots is one, since $P(1)=-1$, $P(-1)=1$ and $r$ is odd. Label the square roots with product one. Every field automorphism then acts by a permutation and an even number of sign changes. Complex conjugation fixes the one real reciprocal pair and flips the other $r-1$ pairs. Conjugating by lifts of the transitive trace group gives every sign vector with a single missing index. These vectors generate the full even sign subgroup $V_r$ because their pairwise differences generate the even vectors. As the trace projection is onto, the full group is $V_r\rtimes S_r$. [Christopoulos and McKee, Galois theory of Salem polynomials](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/galois-theory-of-salem-polynomials/44CA319D739B51FD5EC394A81B70478E)

The two splitting fields are linearly disjoint. Their only nonabelian simple composition factors are $A_5$ and $A_9$ respectively. A common quotient must be solvable. In each group $V_r\rtimes A_r$ is perfect: $A_r$ is perfect and $[V_r,A_r]=V_r$, as differences between two overlapping coordinate pairs generate $V_r$ and $A_r$ acts transitively on pairs. Thus the only possible nontrivial common solvable quotient is the sign quotient of $S_r$. The two corresponding quadratic fields differ, since the two trace discriminants are distinct positive primes, $36497$ and $53995179961$.

Chebotarev now gives independent uniform elements of the two even signed permutation groups in the dyadic mean. In one group, $b_r$ counts the fixed labels of the permutation at which the sign is positive. For a prescribed ordered list of $k$ distinct labels the probability that the permutation fixes them is $1/(r)_k$. Conditional on this, the probability that all $k$ signs are positive is $2^{-k}$ for $k<r$ and $2^{1-r}$ for $k=r$. Expanding $(1+2z)^{b_r}$ gives $G_r$, proving (4). The exact PARI/GP check below uses only integer discriminants and finite-field factorizations.

```gp
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
S=x^18-x^17+x^16-x^15-x^12+x^11-x^10+x^9-x^8+x^7-x^6-x^3+x^2-x+1;
tracepol(P)={my(r=poldegree(P)/2,t0=2,t1=x,f=polcoef(P,r));for(i=1,r,f+=polcoef(P,r+i)*t1;[t0,t1]=[t1,x*t1-t0]);f};
degrees(f,p)={my(g=factormod(f,p));if(vecmax(Vec(g[,2]))!=1,error("multiple root"));vecsort(apply(poldegree,Vec(g[,1])))};
check(P,p,parts,D)={my(f=tracepol(P),r=poldegree(f));if(degrees(f,2)!=[r] || degrees(f,p)!=parts,error("factor types"));if(poldisc(f)!=D || !isprime(D),error("trace discriminant"));if(subst(P,x,1)!=-1 || subst(P,x,-1)!=1,error("radicand product"));};
check(L,5,[2,3],36497);
check(S,11,[2,7],53995179961);
```

The known polynomial also gives an explicit gap in each of its factorial moments. If one further power-stable sign pair has degree $2r$, $r\ge28$, its oriented lists of every length $j\le r$ form at least one orbit. Choose which slots of a $k$-tuple come from that pair. The Galois action on any product of two nonempty orbits has at least one orbit, even if the two splitting fields meet. Thus, coefficientwise,
```math
 \liminf_X\mathbb E_X\,2^k(b(p))_k
 \ \ge\ k!\,[z^k]\, G_5(z)G_9(z)\sum_{j=0}^{28} z^j/j! .
```
For $k=1,2,15$ the known contributions are respectively $2,4,0$, while the lower bounds with one additional source are $3,9,12168347$. In particular a bound strictly below $12168347$ for the normalized fifteenth factorial moment also rules out the entire residual tail. These numbers follow by multiplying the sequences of coefficients times factorials using binomial convolution.

## A single parity test repeated under squaring

There is an alternative that tests only the even and odd classes. Fix a nonnegative integer $r$. Ask for a mark $x$ such that the endpoint $x^{2^r}$ has order at least $n$ and passes the calibrated inequality $|qS_a(x^{2^r})|<T^a$ from the definition above. At each of the preceding marks $y=x,x^2,\ldots,x^{2^{r-1}}$, require the single mixed collision
```math
              |S_a(y)|<|S_{\lceil a/2\rceil}(y^2)|\,
                           |S_{\lfloor a/2\rfloor}(y^2)|.
```
At all sufficiently large primes any such path certifies the existence of a nontorsion unit with $M<T^{1/2^r}$. Conversely, if a nontorsion unit of such measure exists, paths occur on a positive proportion of every sufficiently large prime dyad. Thus proving absence of paths of **any one fixed length** on a density-one set of primes would give the explicit uniform bound $M\ge T^{1/2^r}$ for nontorsion units.

For the forward implication every mark admits a signed return of width $a$ and is eligible because multiplicative order can only decrease under squaring. Let $P_i$ be its natural irreducible lift of degree below $a$, measure at most $\sqrt a$. The resultant of $P_i(X)$ and $P_{i+1}(X^2)$ vanishes: otherwise it would be a multiple of $p$ of absolute value at most $2^{2a^2}a^{3a/2}<p$. Thus squaring a root of $P_i$ gives a root of $P_{i+1}$. A strict even/odd collision excludes $P_i\in\mathbb Z[X^2]$ by the lane argument. Since the field extension from a square to its square root has degree at most two, this forces degree preservation: degree two would include both square roots over each square and would make $P_i$ even. Hence $\log M(P_{i+1})=2\log M(P_i)$ at every edge. The endpoint has $M(P_r)<T$. The argument compares only adjacent marks, so its size bounds are independent of the length, including paths longer than $\log_2 a$.

Conversely take the power-stable class norm of a fixed unit of measure $M<T^{1/2^r}$. Each of its first $r$ squares preserves degree. The strict rate comparison proved above at $\ell=2$ supplies a mixed collision at each preceding mark. A single witness continues to work at every larger width. At the endpoint the measure is $M^{2^r}<T$, so a fixed signed return bounds the calibrated alphabet and the embedding-box bound proves the required finite-width inequality. The fixed witnesses and their nonzero class sums transfer to all sufficiently large completely split primes, and the endpoint root has order at least $n$ by the norm bound above.

There is an unconditional quantitative restriction. If such a path exists, it satisfies
```math
               r\le 3\log_2\log a-3\log_2\log\log a+O_T(1).
```
Indeed $2^r\log M(P_0)<\log T$. For all degrees $d<a$ the lower bound of Voutier gives $\log M(P_0)\gg(\log\log a/\log a)^3$ for large $a$, handling fixed small degrees separately and using monotonicity for $d\ge e^e$. A uniform bound on $r$ independent of $a$ is open. [Voutier's explicit lower bound](https://doi.org/10.4064/aa-74-1-81-95) · [Earlier one-step binary crossing bound](../../research/lehmer-mahler-measure/how-soon-even-and-odd-binary-powers-have-a-crossing-collision.md)
