# Common roots of equal subset sums of increasing integers

Let $v_0<\cdots<v_{m-1}$ be positive integers. Whenever two different subsets $I,J$ have the same sum of these integers, record the polynomial
```math
                     R_{I,J}(T)=\sum_{i\in I}T^i-\sum_{j\in J}T^j.
```
Call it a return. Given $m$ and the list, this is a finite family. The following is a standalone question.

**Does there exist an absolute $c>0$ such that for every sufficiently large $m$ and every such list with $v_{m-1}\le e^{cm}$, every nonzero complex root common to all the returns is a root of unity?**

One may assume $c<\ln 2$. Then $2^m>1+mv_{m-1}$ eventually and the family is nonempty. Computationally the question asks whether the monic gcd over $\mathbb Q$ has only monomial and cyclotomic factors. The quantifier concerns the common roots. Equivalently, strip the initial monomial from the gcd and ask if the result divides $(T^q-1)^m$, where $q$ is the least common multiple of the integers through $2m^2$. Indeed $\varphi(s)\le m$ implies $s\le 2m^2$, and multiplicities are at most $m$. This version uses only integer arithmetic. Even with polynomially bounded entries and many equalities, every individual return can have a noncyclotomic factor.

## How small integer labels can encode a power list

This question is equivalent to uniform exponential growth of binary power sums of nontorsion algebraic units, and hence to the uniform positive fraction in the weighted prime-cycle question. The equivalence persists if the lists under test must satisfy
```math
       |v_i-(A+Bi)|\le B/m^2\qquad(0\le i\lt m)
```
for some positive integers $A,B$. It also persists upon testing only widths $m=4^j$. [Binary growth and the prime-cycle question](which-short-word-slopes-must-occur-on-the-even-positions.md#exact-quantifiers-at-stride-two)

For one direction, a common nonzero root $\alpha$ is an algebraic unit. Indeed, removing initial zero coefficients from any return leaves leading and constant coefficients of absolute value one. There is a well-defined map from integer subset sums onto the distinct sums $\Sigma_m(\alpha)$ of the powers $1,\alpha,\ldots,\alpha^{m-1}$. Consequently
```math
                     |\Sigma_m(\alpha)|\le 1+mv_{m-1}.
```
If every nontorsion unit satisfies $|\Sigma_m(\alpha)|\ge e^{g m}$ for a fixed $g>0$, every $c<\min(g,\ln 2)$ works eventually.

For the converse we give an exact integer construction. Fix a nontorsion unit $\alpha$, put $K=\mathbb Q(\alpha)$, let $d=[K:\mathbb Q]$, $H=\ln M(\alpha)$ and let $d_0$ count its unit-circle conjugates. For every $m\ge2$ we can choose positive increasing labels within the displayed tolerance, with
```math
                  v_{m-1}\ll_\alpha m^{d_0+5}e^{(m-1)H},
```
such that the signed words $R=\sum_{i<m}\epsilon_i T^i$, $`\epsilon_i\in\{-1,0,1\}`$, giving integer equalities are **exactly** the ones satisfying
```math
                       R(\alpha)=R(1)=R'(1)=0.                       \tag{1}
```

To construct them, for each embedding $\sigma$ set $U_\sigma=\sum_{i<m}|\sigma\alpha|^i$ and $V=(\prod_\sigma U_\sigma)^{1/d}$, with conjugate embeddings counted separately. In the Minkowski embedding of the integer ring choose $0\ne u\in\mathcal O_K$ satisfying $|\sigma u|\le C_K V/U_\sigma$ at all embeddings. The symmetric convex body given by these intervals and disks has volume a positive field constant times $C_K^d$, independent of $m$, so Minkowski's theorem gives such a point. Multiplication by $u$ is injective. In a fixed integral basis, *every* signed sum of the $u\alpha^i$ has coordinates bounded in absolute value by $D=\lceil C'_K V\rceil$, by boundedness of the inverse embedding matrix. Use the integer linear functional
```math
              (z_0,\ldots,z_{d-1})\longmapsto
                          \sum_{j\lt d}z_j(2D+1)^j .
```
A vector with all coordinates in $[-D,D]$ maps to zero only if it vanishes, by successive reduction modulo $2D+1$. Let $k_i$ be its value on $u\alpha^i$. Then $\sum_i\epsilon_i k_i=0$ is exactly $R(\alpha)=0$. With $K_m=\max_i|k_i|$ we have
```math
               K_m\ll_K V^d=\prod_\sigma U_\sigma
                          \ll_\alpha m^{d_0}e^{(m-1)H}.
```
The last inequality uses a geometric series at each nonneutral embedding, and $U_\sigma=m$ at each neutral embedding.

Take $B=2m^2(K_m+1)$, $A=2m^2 B$, and $v_i=A+Bi+k_i$. These are positive, strictly increasing and satisfy the claimed size and tolerance. In a return, $A$ dominates the total possible contribution of the other two terms, forcing $\sum\epsilon_i=0$. Then $B$ dominates $\sum\epsilon_i k_i$, forcing $\sum i\epsilon_i=0$ and $\sum\epsilon_i k_i=0$. This proves (1) in both directions.

In particular for each $c>H$ these lists violate the proposed conclusion at every sufficiently large width. The degree-ten unit with $M=1.176280818\ldots$ thus rules out every $c>\ln(1.176280818\ldots)$, where the logarithm refers to that exact unit. If the logarithmic measures of nontorsion units approach zero, the construction rules out every positive $c$. Conversely a positive infimum gives the uniform native binary growth used in the first direction. [Finite power-sum entropy bound](a-five-fourths-sumset-test-on-a-squaring-cycle.md) · [Degree-ten polynomial](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-consecutive-tests-can-fail)

## A range where the common-root assertion holds

For any fixed $0<\epsilon<9/4$, every sufficiently large list, in any order, passes the common-root test if
```math
          \ln(\max_i v_i)\le(9/4-\epsilon)m
                              \left(\frac{\ln\ln m}{\ln m}\right)^3.       \tag{2}
```
Indeed if a nontorsion unit is a common root, its degree $d$ is below $m$. Louboutin's asymptotic form of the height bound gives $H\ge(9/4-o(1))(\ln\ln d/\ln d)^3$ as $d\to\infty$. The function $\ln\ln d/\ln d$ decreases for $d>e^e$. At bounded degrees the possible signed roots form a finite set, since their conjugates have modulus at most two and the coefficients of their minimal polynomials are bounded. Thus $H\ge(9/4-o(1))(\ln\ln m/\ln m)^3$ uniformly for large $m$. The binary support estimate $\ln|\Sigma_m(\alpha)|\ge m(1-e^{-2H})/2$ and the integer upper bound $1+m\max_i v_i$ contradict (2). This proves the assertion also for all polynomially bounded lists. The remaining gap is between the rate in (2), which tends to zero after division by $m$, and a fixed positive rate. [Louboutin's asymptotic bound in Smyth's survey](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5) · [Binary entropy estimate and its proof](a-five-fourths-sumset-test-on-a-squaring-cycle.md#proof-of-the-sumset-criterion)

## Three subsets in a single sum fiber suffice

Write $W_I(T)=\sum_{i\in I}T^i$ and call the subsets with one specified integer sum a fiber. An equivalent open problem asks for **three distinct subsets in a largest fiber** such that
```math
                     \gcd(W_I-W_J,\ W_I-W_K)
```
has only monomial and cyclotomic factors. It suffices to require this for one largest fiber at each list. In fact a positive uniform growth rate gives a stronger conclusion at some fixed $c>0$. In *every* largest fiber there is a family of size exponential in $m$ in which **every three** distinct members have this property.

For example the list $(1,2,3,4,5)$ has three subsets summing to five, which is a sum of maximum multiplicity. Their position polynomials are $T^4$, $1+T^3$ and $T+T^2$. The difference of the last two is $(1-T)(1-T^2)$, and the first two differ at both $1$ and $-1$. Their common difference gcd is one.

Suppose the peak probability of a fair binary power sum of length $m$ is at most $e^{-U}$ at every nontorsion unit that is a root of a nonzero signed word of this width. Write $B=\max_i v_i$. In any largest fiber, a selection of $s$ subsets with the three-subset property can be enlarged whenever
```math
           s + m\binom{s}{2}2^m e^{-U} < \frac{2^m}{1+mB}.
```
A largest fiber contains at least the right-hand side. Each selected pair has a difference polynomial with at most $m-1$ roots. At each nonzero root which is not a root of unity, at most $2^m e^{-U}$ words can have the common value of this pair. These and the already selected words are the only exclusions. In particular, for any fixed pair in a largest fiber, a uniform third member of that fiber is either a repeated word or fails the gcd test with probability at most $(1+mB)(2^{1-m}+m e^{-U})$. In range (2) this is at most $\exp(- (\epsilon-o(1))mF_m)$. Conversely, a unit with $H<c$ gives lists by (1) on which every fiber is constant on evaluation at that unit. Even one qualifying triple then fails to exist.

In the unconditional range (2), with $F_m=(\ln\ln m/\ln m)^3$, **every largest fiber contains at least**
```math
                         \exp\big((\epsilon/2-o(1))m F_m\big)
```
**subsets with the property for every triple.** At a source with $H$ bounded below, the binary support estimate and the Sauer–Shelah bound give $\delta m$ dissociated positions for some fixed $\delta>0$. Conditioning on the remaining bits bounds each atom by $2^{-\delta m}$. This also proves the assertion at a fixed positive $c$ under a uniform gap. [Dissociated positions from support size](which-short-word-slopes-must-occur-on-the-even-positions.md#direct-bounds-for-the-original-positions)

When $H\to0$, the native digit estimate gives $U\ge(1-o(1))mH$ uniformly in the degree. Take the least power of two $r$ with $rH\ge\frac1{10}\ln(1/H)$, put $h=rH$, and take radix $D=\lfloor\exp(h)/h\rfloor$. There is a power of two $t$ with $t=r e$, where $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]$. Indeed as the exponent doubles, its ratio to the relative degree stays fixed or doubles, and is unbounded. The measure of $\alpha^t$ is $\exp(h)$. In each class $\lfloor i/e\rfloor\bmod r$, split again by $i\bmod e$. The streams combine injectively over $\mathbb Q(\alpha^t)$ using the basis $1,\ldots,\alpha^{e-1}$. On each stream the digit-erasure estimate at radix $D$ keeps a fraction $1-O((1+\ln h)/h^2)$ with all radix-$`D`$ sums distinct. The Fourier bound over the $r$ classes gives
```math
    U\ge \frac{(1-o(1))m}{r}\ln\frac1{D^{-1}+\sqrt{2/(\pi r)}}
       =(1-o(1))mH,
```
since $D=o(\sqrt r)$ and $\ln D=h-o(h)$. The finite-group Fourier argument applies to integral basis coordinates reduced modulo any integer large enough to preserve the finitely many binary and digit sums. The height estimate used in (2) gives $U\ge(9/4-o(1))mF_m$ in both regimes. The greedy inequality proves the claim, since $\ln m=o(mF_m)$. [Digit erasure, dyadic classes and Fourier estimate, equations (1), (3), (4) and (6)](../../research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md)

The whole family may additionally have the same first $k=\lfloor\sqrt m/(\ln m)^2\rfloor$ binomial moments. In the largest integer-sum fiber, first retain the largest class of the vectors $(\sum_{i\in I}\binom{i}{j})_{0\le j<k}$. There are at most $\prod_{j<k}(1+\binom{m}{j+1})$ vectors, with logarithm $O(k^2\ln m)=o(mF_m)$. This loss leaves the displayed family-size exponent unchanged. Every difference in the family is then divisible by $(T-1)^k$, since these moments are its Taylor coefficients at one. Thus a prescribed root can have increasing multiplicity while no nonzero noncyclotomic root is shared by the two differences of any triple.

## Why a single return can never be required

For every sufficiently large $m$ there is a strictly increasing list of polynomially bounded positive integers with all three properties below.

* Every nonzero return has a nonzero root which is not a root of unity.
* Two explicit returns have gcd $(T-1)^2$, which is also the gcd of the entire family.
* All entries lie within $B/m^2$ of one arithmetic progression $A+Bi$.

Choose an odd prime $p\le m^5$ with $`\mathop{\mathrm{ord}}_p(2)>2m^2`$. Such a prime exists since the logarithm of $\prod_{j\le 2m^2}(2^j-1)$ is $O(m^4)$ whereas $\sum_{p\le m^5}\ln p\sim m^5$. Write $`r=\mathop{\mathrm{ord}}_p(2)`$. Then $\varphi(r)\ge\sqrt{r/2}>m$ by the prime-power formula for $\varphi$. We will take $v_i\equiv2^i\bmod p$. Every return must therefore vanish at $2\bmod p$. If $\Phi_s(2)=0\bmod p$, then $s/p^{v_p(s)}=r$, by the factorization of cyclotomic polynomials in characteristic $p$. In particular $\varphi(s)\ge\varphi(r)>m$. A return of degree below $m$ thus cannot be a signed product of a monomial and cyclotomic polynomials. Its leading coefficient is a unit, so this proves the first assertion. [Prime number theorem in terms of the Chebyshev function](https://mathworld.wolfram.com/ChebyshevFunctions.html)

For an integer $n\ge0$, let $D_n(T)$ be its binary expansion as a polynomial, with $D_0=0$. Put $R_n=D_{p+n}-D_n$. Choose $`N\in\{0,2\}`$ with $p+N\equiv1\bmod4$. Incrementing $p+N$ changes its two low bits from $01$ to $10$, while incrementing $N$ sets its low bit. Hence
```math
            R_{N+1}-R_N=T-2,\qquad R_N(2)=R_{N+1}(2)=p .
```
The two ternary polynomials are coprime over $\mathbb Q$, $R_N(0)=1$, and at least one is nonzero at one.

Choose distinct primes $s_1,s_2>\max(\deg R_N,\deg R_{N+1})+2$, both $O(\ln m)$, by Bertrand's postulate. Multiply the first return by $(1-T^{s_1})(1-T^{s_1^2})$ and the second by $(1-T^{s_2})(1-T^{s_2^2})$. Shift the second by a power of $T$ so that the two supports are disjoint. Each consists of four disjoint translated copies of its original word, hence still has ternary coefficients. Both fit inside $O((\ln m)^2)$ positions. The new multipliers have only the root $1$ in common, with multiplicity two. Their other cyclotomic factors have degree larger than either original polynomial. Since the original polynomials are coprime and $R_N(0)=1$, the gcd of the two new words is exactly $(T-1)^2$.

On each support choose one nonzero coefficient as a pivot. At every other site take $k_i$ equal to the least nonnegative residue of $2^i$ modulo $p$. Solve the two independent integer linear equations on the pivots to make both new words exact returns of the $k_i$. The pivot coefficients are $\pm1$. Both prescribed residues are preserved because the new words vanish at $2\bmod p$. Now $K_m=\max_i|k_i|\le mp$. Take $B$ to be the smallest multiple of $p$ above $2m^2(K_m+1)$, put $A=2m^2B$, and use $v_i=A+Bi+k_i$. The dominance argument proves that every integer return is divisible by $(T-1)^2$. The two prescribed ones still hold, since both have zero constant and first index moments. This proves the gcd assertion and the claimed polynomial size. A fiber contains at least $2^m/(1+mv_{m-1})$ binary words, so the example also has exponentially many words sharing an integer sum.

For explicit parameters take $m=1024$, $p=10007$, $N=2$, $s_1=17$ and $s_2=19$. The integers $10007$ and $5003$ are prime and $2^{5003}\equiv1\pmod{10007}$, so the order is $5003$ and its totient is $5002>m$. Shift the second word by $320$ positions. The two degrees are $319$ and $713$. Choosing the pivot at the least exponent in each support gives largest label $64{,}669{,}635{,}549{,}688{,}922$. The same two returns can be realized from one anchor subset by taking their negative supports together, then exchanging either negative support for its positive support.
