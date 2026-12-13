# A single sumset test on the residue classes of the original powers

For a prime $p$, put $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2n\rfloor$. An eligible multiplier has multiplicative order at least $n$. Write $\Sigma_b(z)$ for the set of distinct subset sums of $1,z,\ldots,z^{b-1}$, including zero. Choose an integer $2\le k\le a$, put $m=\lfloor a/k\rfloor$, and form two ordinary sets in the additive group of the prime field,
```math
 B=\Sigma_m(x^k),\qquad S=B+xB+\cdots+x^{k-1}B=\Sigma_{km}(x).
```
The last equality partitions the original positions by their residues modulo $k$. The question is whether a **single fixed integer $k$** makes
```math
                            |S|^4>|B|^5                                      \tag{1}
```
hold at every sufficiently large prime and every eligible $x$. The order requirement applies only to $x$. All subsets used in both counts lie inside the original prefix.

This is equivalent to the existence of a uniform positive fraction in the weighted selection problem. For sufficiency one may restrict (1) to $x$ of odd squarefree order exceeding $\sqrt p$ on a set of primes of relative density one. Unconditionally, for every $\epsilon>0$ and every sufficiently large prime, (1) holds at every eligible $x$ simultaneously for every integer $k$ in the range
```math
        (5\ln2+\epsilon)\left(\frac{\ln a}{\ln\ln a}\right)^3
                                  \le k\le a.                                \tag{2}
```
Every fixed $k$ from two through five fails at the degree-ten example on a positive proportion of primes. The first open choice is six. One failure at six, even at a single eligible prime with $a\ge6$, would produce a reciprocal algebraic unit of degree at least 56 and Mahler measure strictly between one and $1.1742$.

## What a failed comparison implies at the original width

If the $km$ positions have distinct subset sums then $|S|=2^{km}$ and $|B|=2^m$, giving (1). Otherwise a nonzero signed polynomial of degree below $km$ vanishes at $x$. The short-prefix resultant bound gives a nontorsion algebraic unit $\alpha$ with exactly the same binary equalities at **every** submask of the first $a$ powers. Indeed, remove any monomial factor from a signed collision and choose an irreducible factor reducing to zero at $x$. Up to sign it is monic with constant coefficient $\pm1$. Its resultant with any signed word on the prefix has absolute value less than $p$ by the root product estimate. Divisibility by $p$ forces that resultant to vanish. The eligible order excludes all cyclotomic factors reducing to zero. This argument applies at every eligible prime with $a\ge2$. [Every-prime signed lifting theorem and explicit bounds](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Let $d=[\mathbb Q(\alpha):\mathbb Q]$ and $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]\le k$. The first $e$ residue classes produce $|B|^e$ distinct elements of $S$ since $1,\alpha,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\alpha^k)$. A failure of (1) forces $e=1$, because $|B|\ge2$. The first $d$ consecutive positions are independent over the rationals, with $d<km$ by the collision, so $2^d\le |S|\le2^{5m/4}$. In particular $d\le\lfloor5m/4\rfloor$.

For $H=\ln M(\alpha)$ let
```math
 I(H)=\sum_{j\ge1}\frac{(1-e^{-2H})^j}{2j(2j-1)} .
```
Every native binary list has $\ln|\Sigma_b(\alpha)|\ge bI(H)$. One proof bounds the information recovered from a fair digit using a linear functional on the contracting conjugates, then sums over the successive digits. The function is increasing and $I(h)=h+O(h^2)$ as $h\downarrow0$. Hence failure implies
```math
           I(H)\le\frac{5\ln|B|}{4km}\le\frac{5\ln2}{4k}.                 \tag{3}
```
Voutier's bound at degree $d\le a$ gives $H>\tfrac14(\ln\ln a/\ln a)^3$ for sufficiently large $a$, absorbing the bounded degrees using their positive minimum. Monotonicity and the expansion of $I$ show that (3) is impossible throughout (2). [Finite binary entropy inequality and monotonicity](a-five-fourths-sumset-test-on-a-squaring-cycle.md#numerical-constants-and-a-test-that-passes-at-the-original-multiplier) · [Voutier, main theorem](https://arxiv.org/pdf/1211.3110#page=2)

## Why a fixed number of residue classes suffices

A uniform weighted fraction $\delta>0$ gives $H\ge\delta\ln(3/2)$ for every nontorsion algebraic unit. Thus any fixed $k>5\ln2/[4I(\delta\ln(3/2))]$ gives (1) at every eligible prime with $a\ge k$. [Uniform selection and the measure lower bound](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

Conversely, suppose there is a nontorsion unit of logarithmic measure $0<H\le\ln(7/5)/k$. The norm over conjugates with torsion ratio gives a unit $\alpha$ with the same $H$ whose every positive power generates the same field. Then $\ln M(\alpha^k)=kH$. For this fixed unit the embedding lattice count gives $\ln|\Sigma_{km}(\alpha)|\le kmH+O_\alpha(\ln(km))$. The denominator has $\ln|\Sigma_m(\alpha^k)|\ge mI(kH)$. The previously certified strict inequality $I(s)>4s/5$ for $0<s\le\ln(7/5)$ forces failure at every sufficiently large $m$.

On a positive proportion of primes in every sufficiently large dyadic interval, $\alpha$ has a scalar reduction of odd squarefree order greater than $\sqrt p$. The prime family follows from the transfer of a fixed strictly failing weighted block, available here since $H\le\ln(7/5)/2<\ln(3/2)/2$. At every sufficiently large reducing prime all signed equalities through width $a$ agree with their native counterparts, since a nonzero word has absolute norm bounded by $a^{\deg\alpha}\exp(aH)<p$. Both sets in (1) therefore have their native sizes. This proves the density-one assertion. A fixed $k$ working in (1) gives the explicit lower bound $H>\ln(7/5)/k$ and a uniform retained fraction $0.67/\lceil k\ln23/(2\ln(7/5))\rceil$ with all retained subset sums distinct. [Power normalization and small-unit construction](a-five-fourths-sumset-test-on-a-squaring-cycle.md#proof-of-the-sumset-criterion) · [Positive-proportion prime family](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices) · [Distinct-sum fraction from a measure bound](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## Why six is the first open choice

For a fixed Salem number $u$, the binary support of any positive integer power $v=u^j$ satisfies $\lim_{b\to\infty} b^{-1}\ln|\Sigma_b(v)|=\min(\ln v,\ln2)$. For $1<v\le2$ the sorted real sums have consecutive gaps at most one and total span $(v^b-1)/(v-1)$. Their count also has the lattice upper bound $(6b)^{\deg v}v^{b-1}$. For $v>2$ every sum is distinct by dominance of the leading term. Consequently at reductions of $u$ the limiting ratio $\ln|S|/\ln|B|$ is
```math
              \frac{k\min(\ln u,\ln2)}{\min(k\ln u,\ln2)}.
```
Take the degree-ten root $\rho$ of $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ above one. Its isolating interval gives $1.176<\rho<1.177$. The rational comparisons $(1177/1000)^{20}<32<(1176/1000)^{24}$ show that the ratio is strictly below $5/4$ for $2\le k\le5$ and strictly above it for $k\ge6$. A single positive-proportion prime family transfers all five comparisons for $2\le k\le6$. [Salem sum growth, isolating interval and order transfer](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-consecutive-tests-can-fail)

At $k=6$, (3) forces $M(\alpha)<5871/5000=1.1742$. For a rational certificate put $t=1-(5000/5871)^2$ and $b=6932/10000$. Clearing denominators gives $\sum_{j=1}^5 t^j/[2j(2j-1)]>5b/24$, and $\sum_{j=0}^7 b^j/j!>2$ gives $b>\ln2$. The degree theorem of Mossinghoff, Rhin and Wu then gives $d\ge56$, and Smyth's bound forces reciprocity. The degree bound already established gives $56\le d\le5\lfloor a/6\rfloor/4$. The additive estimate below strengthens the degree bound enough to prove (1) for six classes at every eligible prime with $6\le a\le731$. The same argument proves success at every width $a\ge6$ for every native source of measure at least $1.1742$. [Mossinghoff, Rhin and Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

There is a criterion using the actual multiplicative order $R$ as well. If $\varphi(R)\le4.31n$, the six-class test passes at every sufficiently large prime. Indeed the cyclotomic resultant gives $H\ge(\ln p)/\varphi(R)-o(1)$ uniformly on this width schedule. The order bound makes its lower limit at least $(100/431)\ln2>\ln(5871/5000)$, where the strict comparison is the integer inequality $2^{100}5000^{431}>5871^{431}$. [Cyclotomic resultant and uniform error estimate](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)

There is also a uniform statement for arbitrary radical and torsion modifications of Salem numbers. Suppose the native source lies on the division line of a primitive real Salem generator $u$, meaning some nonzero powers of the two are equal. Over this entire line the ordinary binary growth rate is at least $\min(\ln u,(\ln2)/4)$. At finite width $b$ the shared-position inequality gives $\ln|\Sigma_b|\ge\ln2+(b-1)g$, where $g$ denotes the rate. Thus $u\ge 2^{5/24}$ already excludes failure at $k=6$, including equality. This covers all lines generated by Salem numbers of degree at most 55 because their primitive real generators are Salem numbers in the same field and the degree theorem applies. [Exact cutoff on a Salem division line and strict finite-width bound](../../research/lehmer-mahler-measure/the-exact-binary-cutoff-on-a-salem-division-line.md)

A sharper theta estimate for the same six-class comparison forces $M(\alpha)<1.1553551$ and gives a degree bound relative to the width near the limiting threshold. [Sharper measure and degree cutoffs](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md)

## Bounding repeated sums of one residue class

At any failure put $N=|B|$. For nonnegative $r,s$ with $t=r+s\ge2$, let $rB-sB$ denote the sum of $r$ copies of $B$ and $s$ copies of $-B$, taking the empty sum to be zero. Then
```math
          |rB-sB|\le N^{\,1+1/[4(1-(1-1/t)^{k-1})]}.                         \tag{4}
```
In particular when $k=6$, both $|B+B|$ and $|B-B|$ are at most $N^{39/31}$. Formula (4) holds separately in the finite field and in the native field at its lifted sets.

Let $C_i=B+xB+\cdots+x^{i-1}B$ and $u_i=\log_N |C_i|$. The Plünnecke–Ruzsa inequality with summand $x^iB$ gives
```math
        L=\log_N|rB-sB|\le u_i+t(u_{i+1}-u_i)\qquad(1\le i\lt k).
```
Indeed the growth ratio on adding that summand is $N^{u_{i+1}-u_i}$, and multiplication by $x^i$ preserves cardinality. Iterating $u_{i+1}\ge(1-1/t)u_i+L/t$ from $u_1=1$ and using $u_k\le5/4$ proves (4). The argument over the native field uses its binary sets directly. [Petridis, Theorem 1.2](https://arxiv.org/pdf/1101.3507#page=2)

For the native $B$, the first $\min(d,m)$ powers of $\alpha^k$ are independent over the rationals, since $\mathbb Q(\alpha)=\mathbb Q(\alpha^k)$. Taking $r=t$, $s=0$ gives the lower bound $|tB|\ge (t+1)^{\min(d,m)}$ by allowing independent digits from zero to $t$. At $k=6,t=13$ the exponent in (4) is $861137/489844$. Since $2^{19}<14^5$ and $N\le2^m$,
```math
                 d<\frac{226615}{489844}\,m .
```
Indeed the same strict upper bound on $\min(d,m)$ is less than $m$. Its right side at $m=121$ is less than 56, proving the stated range through $a=731$.

## Common additive differences and frequencies at a failure

These consequences use only the finite sets. Write $N=|B|$ and suppose $|S|\le N^{5/4}$. For any $1\le t\le\min(3,k-1)$ distinct indices $i_1,\ldots,i_t\in[1,k-1]$, some $C\subseteq B$ with $|C|\ge N^{1-t/4}$ is contained in a translate of $-x^{i_j}B$ for every $j$. Indeed choose each translation independently and uniformly from $B+x^{i_j}B$. For any fixed $b\in B$ the chance of inclusion is $N/|B+x^{i_j}B|\ge N^{-1/4}$ since the two-term sumset lies in $S$. Averaging over the translations proves the claim. In particular $C-C$ lies in all the corresponding dilates of $B-B$ and in $B-B$ itself.

For a Fourier version let $\mu$ be uniform on the distinct elements of $B$, and set $\widehat\mu(\xi)=N^{-1}\sum_{b\in B}\exp(2\pi i\xi b/p)$. At least $p/(2N^{5/4})$ frequencies obey
```math
         |\widehat\mu(x^i\xi)|\ge (2k)^{-1/2}N^{-1/8}
                  \qquad\text{for every }0\le i\lt k .
```
To see this, add $k$ independent uniform elements of the respective dilates. The resulting law is supported on $S$, so its squared mass sums to at least $1/|S|$. By Parseval the prime-field average of $\prod_{i<k}|\widehat\mu(x^i\xi)|^2$ is therefore at least $N^{-5/4}$. If one squared factor is less than $(2k)^{-1}N^{-1/4}$, keep one other squared factor in the upper bound for the product. Its average is $1/N$. Summing the resulting losses over $k$ indices costs at most $N^{-5/4}/2$. The product is at most one everywhere, giving the asserted frequency count.

## Keeping just two of the residue classes

One can ask for the same exponent using only the first two classes for every $k$. With the same $B=\Sigma_m(x^k)$, the question is whether there exists a fixed $k\ge2$ such that at every sufficiently large prime and every eligible $x$,
```math
                               |B+xB|^4>|B|^5.                                \tag{5}
```
This uses just the original positions congruent to zero or one modulo $k$. The existence assertion is again equivalent to the uniform weighted fraction. Every failure at any eligible prime with $a\ge k$ gives a nontorsion unit $\alpha$ satisfying
```math
           \mathbb Q(\alpha)=\mathbb Q(\alpha^k),\qquad
                         M(\alpha)^k<16/3.                                   \tag{6}
```
In particular, a failure of (5) at $k=11$ already forces a measure below the degree-ten value, since $(1176/1000)^{11}>16/3$. The smaller value $k=6$ in the earlier measure bound concerns the sum of all six classes.

To prove (6), failure gives two different pairs with the same sum, because $|B|^{5/4}<|B|^2$. After lifting, the resulting equation $b_1+\alpha b_2=b_3+\alpha b_4$ has all $b_i\in\mathbb Q(\alpha^k)$ and $b_2\ne b_4$, proving field equality. Now use $B$ for its native copy and put $\beta=\alpha^k$. Complementing every digit makes $-B$ a translate of $B$. Ruzsa's triangle inequality gives
```math
                  |2B|=|B-B|\le\frac{|B+\alpha B|^2}{|B|}
                           \le |B|^{3/2}\le 2^{3m/2}.                        \tag{7}
```
The set $2B$ is a translate of the support of all words on $1,\beta,\ldots,\beta^{m-1}$ with digits in $`\{-1,0,1\}`$.

Write $h=\ln M(\beta)$. The contracting-conjugate functional used for binary entropy has values $s_j$ on $\beta^j$, with $s_0=1$ and $\sum_{j\ge1}s_j^2=(e^{2h}-1)^{-1}$. Take independent uniform ternary digits. Given the full native sum and all previous digits, subtract those digits and divide by the current power. Applying the functional gives the current digit plus independent future noise $Z$. The centered ternary digit $D$ satisfies $\mathbb E e^{tD}=(1+2\cosh t)/3\le e^{t^2/3}$, by comparing coefficients of every even power. Thus $\mathbb E e^{tZ}\le\exp(t^2/[3(e^{2h}-1)])$. The exponential moment bound gives $\Pr(Z\ge1/2)\le\exp(-3(e^{2h}-1)/16)$, and the lower tail has the same bound.

Round the functional's answer to the nearest permitted digit. For a middle digit both tails can cause error, and each outer digit has just one error tail. Hence the error probability is at most $(4/3)\exp(-3(e^{2h}-1)/16)$. If $e^h\ge16/3$ this is at most $1/125$. Indeed the exponential series through degree ten at $247/48$ exceeds $500/3$. Fano's inequality bounds the conditional entropy lost per digit by $(1+\ln250)/125<7/125$, using $\ln250<6$. This is smaller than $\ln(3/\sqrt8)$, since $\ln(9/8)\ge1/8-1/128=15/128>14/125$. The entropy chain rule gives $\ln|2B|>m\ln\sqrt8$, contradicting (7). This proves (6). [Contracting functional and digit entropy](a-five-fourths-sumset-test-on-a-squaring-cycle.md#proof-of-the-sumset-criterion)

A uniform positive fraction now gives a fixed $k$ for (5) by (6) and the uniform measure lower bound. Conversely (5) implies the earlier test (1) since $B+xB\subseteq S$. The restricted density-one prime criterion also follows. By Voutier, every integer $k$ between $(4\ln(16/3)+\epsilon)(\ln a/\ln\ln a)^3$ and $a$ works at every eligible prime of sufficiently large width.

For every native source with a real conjugate $v$ satisfying $\max(|v|,|v|^{-1})>2^{5/(4k)}$, test (5) passes at every width. To see this put $s=\max(|v|,|v|^{-1})>1$ and $R=s^k$. Inversion reverses the two classes and exchanges them up to scaling. Replacing the base by its negative only complements the digits in some positions and translates each support. Thus the cardinality in this embedding is the number of length-$`m`$ base-$`R`$ sums with the four digits $0,1,s,1+s$. If $R>2+s$, restrict to $0,1,1+s$. Their minimum separation is one and the entire tail after a leading digit has span at most $(1+s)/(R-1)<1$. All $3^m$ such sums are distinct. If $R\le2+s$, then $s\le2$ since $k\ge2$. The largest gap of the four digits is one and the interval $[0,(1+s)/(R-1)]$ is the union of its images under $v\mapsto(v+d)/R$ for the four digits $d$. Its level-$`m`$ images cover its length with at least $R^m$ distinct translations. Together these cases give at least $\min(3,R)^m$ sums, which exceeds $2^{5m/4}$ under the stated hypothesis.

The degree-ten reductions fail (5) for $2\le k\le5$ by their failure of (1). They pass (5) at $k=6$ since their real conjugate satisfies $\rho^{24}>32$. At a failure of (5) for any $k\ge6$, the source is reciprocal by (6) and Smyth's bound. Indeed $M(\alpha)<(16/3)^{1/6}<1.324$, whereas the real root of $T^3-T-1$ exceeds $1.324$. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

The real-conjugate test extends through all full-degree radicals. Suppose $\alpha^l=\gamma$ with $[\mathbb Q(\alpha):\mathbb Q(\gamma)]=l$ and a real conjugate of $\gamma$ has absolute value or reciprocal absolute value greater than $2^{5/(4k)}$. Then (5) passes at every native width. For $g=\gcd(k,l)>1$, the two residue classes belong to independent subspaces over $\mathbb Q(\alpha^g)$, since $[\mathbb Q(\alpha):\mathbb Q(\alpha^g)]=g$ by the full-degree hypothesis. The numerator is then exactly $|B|^2$.

For $(k,l)=1$, split both classes by the exponent modulo $l$. Distinct residues give independent coefficients in the basis $1,\alpha,\ldots,\alpha^{l-1}$ over $\mathbb Q(\gamma)$. In each coefficient the first class has exponents of $\gamma$ in one progression of step $k$, and the second class in another. The offsets differ by $d$ modulo $k$, with $ld\equiv1\bmod k$. Use the representative $0<|d|\le k/2$. For fixed $k,l$ and each coefficient, trimming a bounded number of end digits leaves $m/l+O_{k,l}(1)$ consecutive pairs. Conjugate into the indicated real embedding, reverse the powers if necessary, and complement signs or exchange the classes so the paired digits are $0,1,s,1+s$ up to scaling and translation. The radix is $R=u^k$ and $s=u^{|d|}$ with $u$ the larger of the absolute conjugate modulus and its reciprocal. Since $1<s\le\sqrt R$, the preceding interval or three-separated-digit argument gives at least $\min(3,R)^{m/l+O_{k,l}(1)}$ sums in each coefficient. Multiplying over the $l$ independent coefficients and letting $m\to\infty$ gives lower exponential rate $\ln\min(3,R)$ per pair. The pair-support cardinalities are submultiplicative in $m$ by splitting digit blocks. Thus the rate gives the lower bound $\min(3,R)^m$ at every width, proving strict success.
