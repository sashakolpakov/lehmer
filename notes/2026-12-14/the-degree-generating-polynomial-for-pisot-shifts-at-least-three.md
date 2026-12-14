# The degree generating polynomial for Pisot shifts of at least three

Let $A$ range over the minimal polynomials of all Pisot numbers. A Pisot number is a real algebraic integer greater than one whose other conjugates are strictly inside the unit circle. Put $`A^*(T)=T^{\deg A}A(1/T)`$. Let $\mathcal F$ contain the distinct monic noncyclotomic irreducible factors $P$ of $`T^nA\pm A^*`$ for $n\ge3$. Count each $P$ once across both signs, all shifts and all seeds. For $d=\deg P$, let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$, where $\Delta_k$ is the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{k-1}P$. Then

~~~math
 \sum_{\substack{P\in\mathcal F \\ R(P)\le (61/50)^2}} z^{\deg P}
    =z^{10}+z^{18},\qquad
 \sum_{\substack{P\in\mathcal F \\ M(P)\le 61/50}} z^{\deg P}
    =2z^{10}+z^{14}+2z^{18}.
~~~

In particular, **degree 18 is the exact cutoff** for either threshold. The minimum of the determinant ratio is $1.479652613337731\ldots$, attained by just one polynomial,

~~~math
 P=T^{18}-T^{17}+T^{16}-T^{15}-T^{12}+T^{11}-T^{10}+T^9
     -T^8+T^7-T^6-T^3+T^2-T+1.
~~~

Its positive exterior root is $1.1883681475\ldots$. The smallest exterior root in the family is $\lambda=1.1762808182\ldots$, the root of $L=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. These two minima answer different questions at finite degree. [Exact root and Gram determinant checks](verify_pisot_shift_minimum.gp)

## Why the finite check is exhaustive

For any $n\ge1$ the host has at most one exterior root, counted with multiplicity. On the circle apply Rouché to $`T^nA\pm v A^*`$ with $0<v<1$, then let $v$ approach one. The unique exterior root before the limit stays real and positive by continuity from $v=0$ and conjugate pairing. Each host is a monic unit. Every noncyclotomic irreducible factor must therefore contain that exterior root $\tau$, and $M(P)=\tau$. For the sign $`-\mathop{\mathrm{sgn}} A(0)`$ the root is at least the Pisot seed $\theta$. Indeed the product of the moduli of its interior conjugates equals $|A(0)|/\theta$, so each has modulus at least $1/\theta$. Hence $A(1/\theta)$ has the sign of $A(0)$ or vanishes. Evaluation at $\theta$ proves the assertion. The smallest Pisot number $\rho$, the real root of $T^3-T-1$, exceeds $1.3$. [Smallest Pisot number and the large-shift cutoff](when-a-degree-generating-function-certifies-a-finite-cutoff.md)

At shift three, the exact tree and the regular-family estimates exclude every exterior root in $(1,11/10]$. The tree uses integer coefficients of rational generating functions attached to the seeds. Its recursion ends at depth 42 without imposing a depth limit. For the sign $`\mathop{\mathrm{sgn}} A(0)`$, Boyd's exhaustive search counts 22 distinct seeds with shift-three output in $[1.1,1.3]$, and six with shift-four output in $(1,1.3]$. The verifier exhibits all 22 and all six. The seeds are distinct within each list, irreducible, and each has exactly one root larger than one and all others strictly within the disk. Sturm counts on their factors put every listed output in $(1.1,1.3)$. Thus the published counts leave no unlisted seed in either interval. [Exact search below 1.1](a-finite-pisot-tree-for-the-shift-three-gap-above-one.md) · [Boyd, 1978, §§4–5, especially p. 1255](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

For shifts $n\ge5$, evaluation at $61/50$ leaves only seven possible seeds and the four shifts $5,6,7,8$. The verifier factors these 56 hosts as well. Taking the union gives exactly five distinct factors of measure at most $61/50$. Only $L$ has an exterior root below $59/50$. Exact integer Toeplitz determinants at the five respective degrees give the first generating polynomial, since $R(P)\ge M(P)^2$ for every $P$. The ratio at the degree-18 minimizer is

~~~math
 \frac{177026737615310940484504729769169044814119421796043357066828864602516865}
      {119640742711887146656047441868708241099343595414825080930777214564429589}.
~~~

The ratio at $L$ is $1.487382612740950\ldots$. [Seven-seed bound](when-a-degree-generating-function-certifies-a-finite-cutoff.md#a-degree-cutoff-with-the-seed-also-varying) · [Gram inequality and its finite-degree error](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## Where the large-degree tail begins

For **every rational $1<b<\rho$**, the degree generating function counting $P\in\mathcal F$ with $M(P)\le b$ is a computable polynomial. For a rational determinant threshold $1<c<\rho^2$, enumerate the factors below any rational $b$ between $\sqrt c$ and $\rho$, then compare their integer Gram determinants. This computes the degree generating polynomial for $R(P)\le c$. At the measure threshold $b=\rho$, the series has infinite support. In particular,

~~~math
 \liminf_{\substack{P\in\mathcal F \\ \deg P\to\infty}} M(P)=\rho,
 \qquad
 \liminf_{\substack{P\in\mathcal F \\ \deg P\to\infty}} R(P)=\rho^2.
~~~

Choose a rational $u$ with $b<u<\rho$. At $b$, every interior conjugate $v$ contributes a factor $|1-bv|/|b-v|\le1$ to $`|A^*/A|`$. The exterior factor is at most $(bu-1)/(u-b)$, since $\theta\ge\rho>u$. Consequently as soon as $b^n>(bu-1)/(u-b)$, both hosts are negative at $b$ and their exterior roots exceed $b$. This is the dominant term of the two-pole generating function in the shift index. It removes all but a computable finite list of shifts simultaneously for all seeds.

The finite calculation above gives $M(P)\ge\lambda>1.1$ throughout $\mathcal F$. If $b>1.1$, choose a rational $b'$ strictly between $b$ and $\rho$. For each remaining shift, Boyd's Lemma 4 gives a finite, finitely branching coefficient tree on $[1.1,b']$, an interval disjoint from one and the Pisot numbers. Its extremal polynomials and bounds at rational endpoints can be calculated exactly. Traverse the tree until it ends, retaining and factoring the terminal seed polynomials. One may enlarge the interval slightly within $(1,\rho)$ or test equality with the target $b$ by polynomial evaluation. The sign with output at least $\theta$ has already been excluded. A reciprocal Pisot seed has $`A^*=A`$, so its host adds only cyclotomic factors to $A$ and its exterior root also exceeds $b'$. This gives the claimed algorithm. [Boyd, 1978, Lemma 4 and equations (29)–(36)](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

Conversely, fix $A=T^3-T-1$. For the minus sign, the host is positive at $\rho$ and eventually negative at every fixed $t\in(1,\rho)$. Thus its exterior roots approach $\rho$ from below. They are distinct because a fixed $\tau>1$ with $A(\tau)\ne0$ determines $n$ by $`\tau^n=A^*(\tau)/A(\tau)`$. Their degrees tend to infinity by finiteness of the monic integral polynomials with bounded degree and bounded roots. For bounded measure the Gram estimate gives $\tfrac12\log R(P)=\log M(P)+O(\log d/d)$, proving the second limit inferior. [Finite-index error bound](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## The minimum at each exact even degree

Every even degree $d\ge100$ occurs using the single seed $A=T^3-T-1$. Consequently the large-degree statement strengthens to an ordinary limit. If $`m_d=\min_{P\in\mathcal F,\,\deg P=d}R(P)`$, then

~~~math
                  \lim_{d\to\infty,\ d\ {\rm even}}m_d=\rho^2
                        =1.7548776662\ldots .
~~~

To see why every degree occurs, fix $s=\pm1$, write $`B=A^*`$ and put $U=-s B/A$. A primitive $q$-th root $\zeta$ is a zero of the host exactly when $\zeta^n=U(\zeta)$. Some Galois automorphism sends $\zeta$ to $e\zeta^k$, where $(k,e)$ is $(2,1)$ for $q$ odd, $(2,-1)$ for $q\equiv2\pmod4$, and $(1,-1)$ for $4\mid q$. The three exponents implementing these maps are $2$, $2+q/2$, and $1+q/2$ in the respective cases. Thus $\zeta$ is a zero of the numerator of $U(eT^k)-e^nU(T)^k$, of degree at most 12. This rational function is nonzero. For $k=2$ the first term has simple poles while the second has double poles. For $k=1$ the pole sets of $U(-T)$ and $U(T)$ differ. Consequently $\varphi(q)\le12$ and $q\le2\varphi(q)^2\le288$.

For each such $q$, work modulo $\Phi_q$ to find all $r$ with $T^r=U(T)$, $0\le r<q$. Every order found divides 360. A multiple circle root would also require $n=T(B'/B-A'/A)$ modulo $\Phi_q$. The verifier checks that none of these congruences gives an integer $n\ge8$. Let $c_s(i)$ be the sum of $\varphi(q)$ over the orders found with $i\equiv r\pmod q$. For $n\ge97$ both hosts have their single exterior root in $(13/10,4/3)$, by direct evaluation at the endpoints. All the remaining factors besides the unique noncyclotomic irreducible are the cyclotomics just counted. Its degree is therefore $n+3-c_s(n\bmod360)$.

As $i$ ranges from zero through 359, $i+3-c_s(i)$ takes 169 residue classes modulo 360 for $s=+1$ and 167 for $s=-1$. Their union is precisely the 180 even classes. Given an even $d\ge100$, choose $s,i$ representing its class and set $n=d-3+c_s(i)$. Then $n\ge97$, $n\equiv i\pmod{360}$ and the factor has degree exactly $d$. Its root $\tau$ satisfies $|A(\tau)|=|B(\tau)|/\tau^n=O((13/10)^{-n})$. Thus $\tau\to\rho$ for these witnesses at every even degree. The preceding lower cutoff and the Gram error estimate prove the limit. [Exact cyclotomic and residue computations](verify_pisot_shift_minimum.gp)

## A uniform bound that also applies to shifts one and two

For a regular Pisot seed below two, both signs and **every** shift $n\ge1$ satisfy $M(P)\ge1+\delta_{16}$ for the explicit absolute constant
$\delta_{16}=\exp(-3^{14/4}16^2\log 16)$. Indeed the defining rows give a polynomial $H=AC$ with at most eight nonzero terms, where $C$ is a product of cyclotomic polynomials. In the two geometric-sum rows multiply by $T-1$ to telescope, and in every row strip all monomial factors before reversal. The same construction applies to the limit seeds. The circle inequalities prove that $C$ contains the entire cofactor. Each $`T^nH\pm H^*`$ has at most 16 terms and equals $C$ times one of $`T^n A\pm A^*`$, with the choice of sign depending on $C(0)$. If a noncyclotomic factor $P$ occurs, it is the only one, with multiplicity one, so the whole sparse polynomial has measure $M(P)$. Dobrowolski's bound in terms of the number of monomials gives the claimed constant. [Defining rows and cofactor proof](a-uniform-shift-three-bound-for-every-regular-pisot-seed.md#the-regular-families-and-their-cyclotomic-factors) · [Dobrowolski, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=2)

For every fixed $\eta>0$, there are only finitely many irregular Pisot seeds below $2-\eta$. Each fixed $A$ gives at most twice its number of terms in $`T^n A\pm A^*`$, independently of $n$. Taking the minimum of these finitely many positive bounds and the regular bound gives a uniform gap for every shift and every seed in $(1,2-\eta]$. This argument gives a constant depending on the cutoff on the irregular seeds. [Talmoudi's finiteness and Boyd's effective enumeration, §4](https://doi.org/10.1090/S0025-5718-96-00693-X)

## Consequence for sums of subsets

Put $`S_j(y)=\{\sum_{i=0}^{j-1}\epsilon_i y^i:\epsilon_i\in\{0,1\}\}`$. For every $P\in\mathcal F$ with exterior root $\tau$ and every $j\ge1$,

~~~math
                 |S_j(\tau)|\ \ge\ \min(2,\tau)^j\ \ge\ \lambda^j .
~~~

For $1<\tau\le2$ consecutive sorted sums are at most one apart. Induct from $`S_1=\{0,1\}`$ by taking the union with its translate by $\tau^j$. The gap between their bounding intervals is at most one since $\tau^j\le1+\sum_{i<j}\tau^i$. If the intervals overlap, their union still has gaps at most one. This gives at least $1+\sum_{i<j}\tau^i\ge\tau^j$ sums. For $\tau\ge2$ the largest differing power exceeds all smaller powers together. The common exponential base is sharp. For the root $\lambda$ of $L$, the integral norm of a nonzero difference gives spacing at least $(1-\lambda^{-1})j^{-8}$, using its inverse conjugate and eight unit-circle conjugates. All sums lie in an interval of length $(\lambda^j-1)/(\lambda-1)$. Hence $|S_j(\lambda)|^{1/j}\to\lambda$.

The same lower bound holds at the original finite-group multiplier under a checkable hypothesis. Write $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$. Suppose $x\in\mathbb F_p^\times$ is a root of the reduction of a $P\in\mathcal F$ which divides a nonzero signed polynomial $W$ of degree $<a$ over the integers, with coefficients in $`\{-1,0,1\}`$. Then $|S_j(x)|=|S_j(\tau)|$ for every $j\le a$ at every sufficiently large prime. Indeed $d<a$ and $M(P)\le M(W)\le\sqrt a$ by Jensen and Parseval. If a signed difference $D$ of degree $<a$ vanishes at $x$, its resultant with $P$ is divisible by $p$ and has absolute value at most $a^dM(P)^{a-1}<p$. Hence $P$ divides $D$. Divisibility also implies vanishing at $x$ and at $\tau$. The two evaluations therefore have exactly the same binary equalities. If $x$ has no nonzero signed relation of degree $<a$, all $2^a$ sums are distinct.

The full determinant problem ranges over arbitrary eligible reciprocal irreducibles. Boyd's representation of every Salem number allows shift one, and reciprocal units may also have several expanding conjugates. The finite cutoff proved here applies to the displayed class $\mathcal F$. A uniform bound on the remaining inputs is still open. [Full determinant problem](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#the-integer-inequality-to-prove) · [Smyth on Boyd's shift-one representation, §3.1](https://arxiv.org/pdf/1408.0195#page=6)
