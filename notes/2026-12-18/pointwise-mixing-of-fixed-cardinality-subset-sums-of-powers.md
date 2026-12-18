# Pointwise mixing of fixed-cardinality subset sums of powers

Let $p$ be a sufficiently large prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$ and $D=(\ln Q/\ln\ln Q)^3$. Fix any multiplier $x$ of order at least $n$. Choose a uniformly random $k$-subset $I$ of $`\{0,\ldots,m-1\}`$ and put $W=\sum_{i\in I}x^i$ in $\mathbb F_p$. An absolute constant $C$ gives
~~~math
 \max_{y\in\mathbb F_p}|p\,\Pr(W=y)-1|\le\eta
 \quad\hbox{if}\quad
 \min(k,m-k)\ge C QD\bigl(\ln Q+\ln(1/\eta)\bigr),
 \qquad 0<\eta\le1/2.                                                   \tag{1}
~~~
The estimate is uniform in $m$ and in the sampling density $k/m$. At a fixed precision it requires only $`O(\ln p\,(\ln\ln p)^4/(\ln\ln\ln p)^3)`$ positions of the minority type. All endpoints then occur with the prescribed cardinality. The proof uses the Gaussian prefix bound for the unrestricted word and eliminates the Fourier variable introduced by conditioning. [Unrestricted mixing and the prefix argument](one-step-returns-to-arbitrary-sets-for-ordinary-binary-subset-sums.md#a-pointwise-bound-for-one-longer-ordinary-binary-walk)

## A bound for Gaussian frequencies

Use $`\|u\|`$ for distance to the nearest integer and put
~~~math
 G_j(a)=\sum_{i\lt j,\ i\ge0}\|a x^i/p\|^2.
~~~
All field entries inside real phases stand for integer representatives. For $0<v\le 2$ and $0<\epsilon\le1/2$, the previous prefix estimate implies
~~~math
 \sum_{a\ne0}\exp(-v G_L(a))\le\epsilon
 \qquad\hbox{when}\qquad
 vL\ge C QD\bigl(\ln Q+\ln(1/\epsilon)\bigr).                          \tag{2}
~~~
Here are the details of this implication, including the dependence on precision. If $`r=\mathop{\mathrm{ord}}_p(x)\ge5Q`$, choose $j=\lceil C_1QD\rceil$ as in the all-prime argument. At $n\le r<5Q$ choose $j=\lceil30Q\rceil$. The proof before its passage from the centered Gaussian to the Fourier transform bounds, for $u$ sufficiently large,
~~~math
       \sum_a\exp(-uG_j(a))
                 \le\exp\!\bigl(C_2j\exp(-c_2u/E)\bigr).
~~~
Here $E=1$ at high order and $E=(\ln r)^{5/2}$ at low order, and it suffices that $u/E$ exceed an absolute constant. Indeed its Gaussian parameter satisfies $g^2=u/\pi$, and its determinant main term is $Q$ in both ranges. At low order the varying slope is $w=C_3+(5/4)\ln\ln r$, giving $e^{2w}\asymp E$. In particular $Ej=O(QD)$ and $\ln j=O(\ln Q)$ uniformly. Divide the first $L$ sites into $R=\lfloor L/j\rfloor$ complete blocks and discard the leftover sites. Hölder's inequality over $a\ne0$ bounds the sum of their products by $\sum_{a\ne0}\exp(-vR G_j(a))$, because the block dilations permute the nonzero frequencies. Removing the term $a=0$ subtracts one exactly. Taking $vR\ge C_4 E(\ln(2j)+\ln(1/\epsilon))$ gives (2). [Centered Gaussian majorant and determinant](one-step-returns-to-arbitrary-sets-for-ordinary-binary-subset-sums.md#an-exponential-error-for-the-fourier-moment-at-every-width)

## Conditioning on the number of chosen positions

Write $q=k/m$, $w=q(1-q)$ and $e(u)=e^{2\pi i u}$. Under independent Bernoulli bits with parameter $q$, conditioning their sum to equal $k$ gives the required uniform distribution. Put $f(u)=|1-q+qe(u)|$. The identity $f(u)^2=1-4w\sin^2(\pi u)$ gives $`f(u)\le\exp(-8w\|u\|^2)`$. For frequency $a$ write $u_i=t+a x^i/p$. Adjacent differences and the triangle inequality give
~~~math
             G_{m-1}((x-1)a)\le4\sum_{i=0}^{m-1}\|u_i\|^2 .
~~~
Half the product of the moduli is therefore at most $\exp(-wG_{m-1}((x-1)a))$, independently of $t$. Hölder bounds the integral of the other half by
~~~math
 \int_0^1\prod_{i=0}^{m-1}f(t+a x^i/p)^{1/2}\,dt
        \le\int_0^1 f(t)^{m/2}\,dt
        \le C(1+mw)^{-1/2}.
~~~
The last estimate integrates the real Gaussian bound on the centered unit interval. Stirling's bounds at the mean give $`\Pr(\mathop{\mathrm{Bin}}(m,q)=k)\ge c(1+mw)^{-1/2}`$ for every $1\le k<m$. Fourier inversion in $t$, followed by conditioning, now bounds the absolute characteristic function of the slice at $a$ by $C_5\exp(-wG_{m-1}((x-1)a))$. Since $x\ne1$, multiplication by $x-1$ permutes the nonzero frequencies. Apply (2) with $\epsilon=\eta/\max(1,C_5)$, then use finite Fourier inversion in $a$. The inequality $mw\ge\min(k,m-k)/2$ proves (1).

## Conditioning on polynomial moments of the positions

For independent Bernoulli bits $B_i$ with parameter $0<q<1$, prescribe an integer value for each $\sum_{i<m} i^j B_i$, $0\le j\le d$, using $i^0=1$. Write $\rho>0$ for the probability of this joint event and $e_0=d+1$. On this event all choices have the same probability, since their cardinality is fixed. For all sufficiently large $p$, the relative pointwise error in the endpoint is at most $\eta$ provided
~~~math
 q(1-q)(m-e_0)\ge C\,4^{e_0}QD
        \bigl(\ln Q+\ln(1/\eta)+\ln(1/\rho)\bigr).                       \tag{3}
~~~
To extract the event, integrate the characteristic function on the $(d+1)$-torus with phases $u_i=a x^i/p+\sum_{j=0}^d t_j i^j$. The $`e_0`$th forward difference removes the polynomial and has value $a(x-1)^{e_0}x^i/p$ modulo one. Its integer coefficients have absolute sum $2^{e_0}$. The triangle inequality and weighted Cauchy–Schwarz, summed over the starting indices, give
~~~math
        G_{m-e_0}\bigl((x-1)^{e_0}a\bigr)\le4^{e_0}\sum_{i\lt m}\|u_i\|^2 .
~~~
Bounding the entire absolute product by the Gaussian and dividing by $\rho$ proves (3) by (2), since $8q(1-q)/4^{e_0}\le2$. In particular for fixed $d,A$, sampling densities bounded away from zero and one, and fixed precision, every joint fiber of probability at least $m^{-A}$ mixes at width $m$ of order $QD\ln Q$ with sufficiently large constant and at all longer widths. The loss in (3) can depend on rarity in the additional moments. Formula (1) removes that loss for cardinality alone.

## The probability of an individual sum at the original width

Keep $m=n$ and set $j=n-1$. Let $h_{\lfloor j/2\rfloor}$ denote the least logarithmic Mahler measure of a nontorsion algebraic unit of degree at most $\lfloor j/2\rfloor$. Put
~~~math
             H=\max\bigl(h_{\lfloor j/2\rfloor},n/r\bigr)\le1 .
~~~
There are absolute constants $c,C>0$ such that at every sufficiently large prime, for $1\le k<n$,
~~~math
 \max_y\Pr(W=y)\le C
    \exp\!\left[-c\,\min(k,n-k)\,\frac{H}{\ln(2/H)}\right].             \tag{4}
~~~
In particular, throughout $n\le r\le Bn$ with fixed $B\ge1$, the uniform size-$`k`$ word has at least $C^{-1}\exp(c_B\min(k,n-k))$ distinct sums. This includes minority cardinalities tending to infinity arbitrarily slowly.

At a fixed sufficiently large filtration slope, the Gaussian proof of the all-width theorem gives
~~~math
         \frac1p\sum_a e^{-uG_j(a)}
                 \le \exp(-c_1jH+C_1j e^{-c_2u})
~~~
for all sufficiently large $u$. We give the extra main term from $n/r$. A prefix of zero high codimension pays $Q$. A prefix of high codimension at least $j/2$ pays a constant times $j$ from the slope term alone. Otherwise at the last equal pair of high codimensions $b\ge1$, the prefix dimension $t$ satisfies $t-b\ge j-2b$. If $b>j/4$ the high codimension again pays a constant times $j$. If $b\le j/4$ and a marked irreducible factor $F$ is noncyclotomic, then its resultant with $T^r-1$ is a nonzero integer divisible by $p$ and at most $2^{\deg F}M(F)^r$ in magnitude. Hence $\ln M(F)\ge(Q-b\ln2)/r\gg n/r$ and $\ln M(F)\ge h_{\lfloor j/2\rfloor}$, the latter also holding for a nonunit factor since its measure is at least two. The low lattice contributes at least $(t-b)\ln M(F)\gg jH$. At a marked cyclotomic factor the established entropy estimate together with the high-rank term pays $\min(j,r)/5=j/5$. These are all the cases of the original prefix proof. [Equal codimensions, the marked factor and the cyclotomic bound](one-step-returns-to-arbitrary-sets-for-ordinary-binary-subset-sums.md#an-exponential-error-for-the-fourier-moment-at-every-width)

Take $U=C_2\ln(2/H)$ with a sufficiently large absolute constant. The preceding Gaussian average at $u=U$ is at most $\exp(-c_1jH/2)$. By concavity of the power $w/U$ on nonnegative reals, the average at $u=w=q(1-q)$ is at most $\exp(-c_1jHw/(2U))$. Finite Fourier inversion and the pointwise majorant from the conditioning proof give (4). For the polynomial-moment version with $d+1\le n/2$, repeat the prefix argument at $j_0=n-d-1\ge n/2$. Its degree minimum is at least the one used in $H$, and the dimension and resultant estimates hold with absolute constants. Each conditional atom is then at most $`\rho^{-1}\exp(-c\,4^{-(d+1)}nwH/\ln(2/H))`$.

There is also a loss-free estimate at the unconditional degree scale. Write $t=\lfloor n/2\rfloor$. A dissociated subset of $K$ of the first $t$ powers means its binary subset sums are all different. At each prime we may take
~~~math
        cn(\ln\ln n/\ln n)^3\le K\le n/4
~~~
by the all-prime dissociation bound and shrinking the set if necessary. Pair each of these sites $i$ with $i+t$. After conditioning on the unordered bits in each pair, and on the unused bits, every mixed pair has an independent fair orientation. This remains true under the size-$`k`$ condition. Each mixed orientation adds the nonzero multiple $(1-x^t)x^i$ of its dissociated power to the binary choices, up to translation and a common sign. Thus if $J$ pairs are mixed, the conditional peak is at most $2^{-J}$. [Dissociation at every eligible prime](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

Under independent $q$-bits the number of mixed pairs is binomial with $K$ trials and probability $2w$. Given all pair data, the remaining $n-2K\ge n/2$ bits have a binomial count with maximum probability at most $C(1+nw)^{-1/2}$, by Stirling's bounds. Dividing by the comparable unconditional probability of total size $k$ gives
~~~math
       \max_y\Pr(W=y)\le \mathbb E[2^{-J}\mid |I|=k]
                \le C\mathbb E[2^{-J}]
                =C(1-w)^K
                \le C\exp\!\left[-c\min(k,n-k)
                       (\ln\ln n/\ln n)^3\right].                         \tag{5}
~~~
In this formula $I$ before conditioning denotes the sites of the independent $q$-bits. The estimate applies to every $k$ and gives an individual probability bound at the original width.

## A fixed moment vector at the original width

For $j\ge1$ let $Y_j(x)$ be the number of ordinary binary subset sums of the first $j$ powers. At the original width $n=\lceil\log_2p\rceil$ and every $1\le k<n$, put $t=\min(k,n-k)$. The support of the uniform size-$`k`$ slice contains a translate of $(1-x^t)S_t(x)$, where $S_t(x)$ is the ordinary support at width $t$. Choose one of the two positions $i,i+t$ at each $0\le i<t$, and fix another $k-t$ positions outside those pairs. The scalar is nonzero because $1\le t<n\le r$. Also $Y_n(x)\le Y_t(x)^{\lceil n/t\rceil}$ by consecutive blocks. Thus the size-$`k`$ support has at least $Y_n(x)^{1/\lceil n/t\rceil}$ elements. For example a central slice at even width contains at least $\sqrt{Y_n(x)}$ endpoints, at the same multiplier and prime.

For every fixed $d\ge0$ the same inputwise transfer holds on one prescribed joint moment vector through degree $d$. Put $L=2^{d+1}$ and $t=\lfloor n/L\rfloor\ge1$. Divide $0,\ldots,L-1$ according to whether the sum of the binary digits is even or odd. The two parts have equal power sums through degree $d$, since
~~~math
      \prod_{\ell=0}^d(1-z^{2^\ell})
       =\sum_{j=0}^{L-1}(-1)^{s_2(j)}z^j
~~~
has a zero of order $d+1$ at one. At each $0\le i<t$ take either the even part or the odd part of the positions $i+jt$, and take no site in the final incomplete block. By the binomial theorem the two choices have the same moment sums in the actual positions. Prescribe the common total vector, obtained for example by taking the even part at every $i$. Its fiber contains a translate of
~~~math
       \left(\prod_{\ell=0}^d(1-x^{2^\ell t})\right) S_t(x).
~~~
All factors are nonzero since $1\le2^\ell t\le n/2<r$. Thus this prescribed fiber alone has at least $Y_n(x)^{1/\lceil n/t\rceil}$ endpoints. For fixed $d$ it has positive exponential growth exactly on the input sequences on which the ordinary width-$`n`$ support has positive exponential growth, with a bounded factor between their normalized log sizes. A uniform positive exponent for the unrestricted natural-width problem remains open.

## Shannon entropy on a slice

Let $K$ be the size of a dissociated subset of the $n$ weights, let $q=k/n$, $`k_*=\min(k,n-k)`$, and write $H_2(q)=-q\ln q-(1-q)\ln(1-q)$. For the uniform size-$`k`$ sum $W_k$ one has
~~~math
 H(W_k)\ge K H_2(q)-\tfrac12\ln(1+nq(1-q))-C .
~~~
Indeed after fixing every bit outside the dissociated positions, the remaining bits are determined by their endpoint. Their conditional entropy is the entropy $\ln\binom nk$ of the entire input less the entropy of the outside bits. The latter is at most $(n-K)H_2(q)$ by subadditivity. Stirling's lower bound proves the claim. Thus the all-prime rank bound above contributes the binary entropy $H_2(q)$ even at vanishing sampling densities. For support alone there is a simple additional lower bound $`\binom K{\min(k_*,\lfloor K/2\rfloor)}`$ if $K\le n/2$. Use complements to assume $k\le n/2$, choose that many sites inside the dissociated family and fill the remaining places by fixed outside sites.

For central sampling there is an additive comparison applying to every list in every finite abelian group. Let $W$ be the sum with independent fair bits and $k=\lfloor n/2\rfloor$. Then
~~~math
                     |H(W)-H(W_k)|=O(\sqrt n\ln(2n)).
~~~
Take one uniformly random permutation of the sites and an independent $J$ with law $\mathrm{Bin}(n,1/2)$. Use its first $J$ entries for $W$ and its first $k$ entries for $W_k$. Their difference is the signed sum of $|J-k|$ entries. Its entropy is at most $H(J)+\mathbb E\ln\binom n{|J-k|}=O(\sqrt n\ln(2n))$, by $\mathbb E|J-k|\le1+\sqrt n/2$. Each endpoint is determined by the other and the difference, proving the inequality in both directions. In particular the normalized Shannon entropy has the same limiting rate on the ordinary word and on this single prescribed slice.

Write $q_0=\Pr(W=W')$ and $q_k=\Pr(W_k=W'_k)$, using an independent copy. If $a=\Pr(J=k)$, then $q_0\ge a^2 q_k$ by the event that both counts equal $k$. In the reverse direction, for $1\le t\le n/2$ and $B_t=2\sum_{j=0}^t\binom nj$ the coupling gives
~~~math
     q_0\le 2\Pr(|J-k|>t)+B_t^2 q_k .
~~~
When both edits involve at most $t$ sites, equality of the two ordinary endpoints forces the two slice endpoints to differ by one of at most $B_t^2$ values. At each value the difference has probability at most $q_k$ by Cauchy–Schwarz. If $q_0=\exp(-o(n))$ along an input sequence, take $t=\lceil 2+\sqrt{2n\ln(8/q_0)}\rceil=o(n)$. The binomial tail bound makes the error at most $q_0/2$, and $\ln B_t=o(n)$. Thus $q_k=\exp(-o(n))$ along that sequence. Conversely $q_k=\exp(-o(n))$ gives $q_0=\exp(-o(n))$ since $a\gg n^{-1/2}$. This identifies subexponential collision probabilities for the two samplings at the same input.

## Exact growth on the prescribed moment fiber at each fixed algebraic unit

Fix a nontorsion algebraic unit $\alpha$ and $d\ge0$. Write $a_\alpha=\lim_{j\to\infty}j^{-1}\ln Y_j(\alpha)$, which exists by submultiplicativity. At $n=Lt$, $L=2^{d+1}$, the prescribed vector in the preceding construction is exactly half the sum of each position moment of the whole word. Let $V_n(\alpha)$ count the distinct endpoints on this fiber. Then
~~~math
                    \lim_{t\to\infty}\frac{\ln V_{Lt}(\alpha)}{Lt}
                       =a_\alpha.                                        \tag{6}
~~~
For general $n$ with $t=\lfloor n/L\rfloor$, use the same vector on the first $Lt$ positions and allow words on all $n$ positions. Their support lies between $V_{Lt}(\alpha)$ and $Y_n(\alpha)$, proving the same limit.

Partition a word of length $Lt$ into $L$ consecutive blocks of length $t$. In one block there are at most $\prod_{j=0}^d(1+t^{j+1})$ possible vectors of the position moments. One vector accounts for at least $Y_t(\alpha)/\prod_{j=0}^d(1+t^{j+1})$ distinct endpoints. Choose one representative per such endpoint, making a set of words $A$. At each block $b$ of even binary digit sum take any word in $A$. At each block of odd binary digit sum take any complement of a word in $A$ instead, independently. Half the full moment vector is integral and attained by every concatenation. Indeed if $M_j$ is the common local moment and $T_j$ the total local moment, the excess above half in a block is a linear combination of $M_j-T_j/2$ with coefficients polynomial in $b$ of degree at most $d$. Its sign reverses on the complement blocks. The Thue–Morse polynomial identity cancels this excess for every moment through $d$.

A fixed full endpoint has only polynomially many decompositions of this kind, with constants depending on $\alpha,d$. To see this, compare any one representation of the endpoint with all others. At cut $u=bt$, $1\le b<L$, let $c_u$ be the difference of the two prefix values divided by $\alpha^u$. It equals minus the difference of the two unshifted suffix values. This is an element of the fixed lattice $\mathbb Z[\alpha]$ in its archimedean embedding. At embeddings where $|\sigma\alpha|>1$ the prefix formula gives $|\sigma c_u|\le1/(|\sigma\alpha|-1)$. At embeddings with $|\sigma\alpha|<1$ the suffix formula gives $|\sigma c_u|\le1/(1-|\sigma\alpha|)$. At the unit-circle embeddings both bounds by word length give $|\sigma c_u|\le n$. Counting lattice points in this box gives $O_\alpha((1+n)^v)$ choices, where $v$ counts unit-circle embeddings with complex pairs counted twice. For example enlarge the box by a fixed bounded fundamental parallelepiped and compare volumes. The $L-1$ carries determine all prefix endpoints, hence all the block endpoints, and the representatives are unique within each block. Dividing $|A|^L$ by this polynomial multiplicity and using $V_n(\alpha)\le Y_n(\alpha)$ proves (6).

## Reduction at primes for the exact native rate

If $a_\alpha<(\ln2)/2$, all the native endpoints of width $n$ stay distinct under reduction at each root of the minimal polynomial modulo any $n$-bit split prime, apart from at most $\exp((2a_\alpha+o(1))n)$ primes. Indeed choose one binary representative for every native endpoint. Each pair difference has a nonzero algebraic integer norm of magnitude at most $n^{[\mathbb Q(\alpha):\mathbb Q]}M(\alpha)^n$ by the archimedean word bounds. It has $O_\alpha(1)$ distinct $n$-bit prime divisors. Sum over all pairs. Native equalities always persist, so this proves equality of the entire binary partitions and of the restricted counts. Primes where any root has order less than $n^2$ divide the product of the nonzero norms of $\alpha^i-1$ for $1\le i<n^2$. The total logarithmic absolute norm is $O_\alpha(n^4)$, so this removes another $O_\alpha(n^3)$ primes. The splitting primes in the fixed normal closure occupy a positive fraction of every sufficiently large dyad by Chebotarev. On the remaining such primes the marked roots have the exact limiting rate (6) for the fixed moments. [Dyadic splitting, order sieve and the native ordinary exponent](the-lower-quantile-of-ordinary-subset-sums-over-natural-width-primes.md#the-two-sides-of-the-quantile)

There is also a bound with the multiplier minimized at each prime. Let $b=\inf_\alpha a_\alpha$ over nontorsion units. Use the half-moment fiber at $n=Lt$ and at each $n$-bit prime minimize its support over multipliers of order at least $n^2$. Denote the lower $1/\ln(2n)$ quantile across these primes by $`V_n^*`$. Then
~~~math
           b/L\ \le\ \liminf_{n=Lt\to\infty}\frac{\ln V_n^*}{n}
               \ \le\ \limsup_{n=Lt\to\infty}\frac{\ln V_n^*}{n}
               \ \le\ b .                                                \tag{7}
~~~
The lower bound follows directly from the inputwise comparison with $Y_n(x)^{1/L}$, since the corresponding quantile for $Y_n(x)$ has exact exponent $b$. For the upper bound one can either use the inclusion in the unrestricted support at every mark or reduce a fixed near-minimizing unit on the positive proportion of primes above, as $b\le\ln(1.177)<(\ln2)/2$. The ordinary quantile proof also gives (7) at the smaller fraction $2^{-n/2}$. Positivity of these restricted quantile rates is thus equivalent to positivity of $b$. The equality in (6) is for each fixed unit. Its carry constants depend on that unit, so equality of the two outer bounds in (7) remains open.

## Degrees at which the native moment count could lose rate

There are uniform restrictions on when (6) can have a finite-width loss. If $0<\epsilon<b$, $n=Lt$ is sufficiently large in terms of $d,\epsilon$, and a nontorsion unit of degree $D_0$ satisfies $\ln V_n(\alpha)\le(b-\epsilon)n$, then
~~~math
 \frac{\epsilon n}{2(L-1)\ln(2n+1)}
        \le D_0
        \le \frac{b-\epsilon}{\ln2}\,n+O_d(\ln(2n)).                      \tag{8}
~~~
Indeed the carry in (6) has modulus at most $n$ at every embedding, with no unit-dependent constant. At an expanding embedding use the prefix divided by $\alpha^u$, and at all others use the suffix. Distinct carries differ by a nonzero algebraic integer, so their distance in the maximum of the archimedean moduli is at least one by the integral norm. Disjoint open balls of radius $1/2$ in this norm fit in the ball of radius $n+1/2$ in real dimension $D_0$. There are at most $(2n+1)^{D_0}$ possibilities at each cut. Since $Y_t(\alpha)\ge e^{bt}$ by the definition of $b$ and submultiplicativity, (6)'s construction gives $\ln V_n(\alpha)\ge bn-(L-1)D_0\ln(2n+1)-O_d(\ln(2n))$. This proves the first inequality.

For the other direction take $v=L\lfloor\min(D_0,n)/L\rfloor$. The powers at the first $v$ sites are linearly independent over $\mathbb Q$. In each of $L$ consecutive blocks of length $v/L$, a most frequent moment vector occurs on at least $2^{v/L}/\prod_{j=0}^d(1+(v/L)^{j+1})$ words. Use these words and their complements according to the block digit-sum parity as above. Distinct concatenations give distinct endpoints by independence. They all have exactly half the total moments on the first $v$ sites. On the remaining $n-v$ sites fix one half-moment word, possible by the same construction since $L\mid n-v$, also allowing an empty tail. Translating a half-moment word preserves its half-total identities by the binomial theorem. Thus $\ln V_n(\alpha)\ge \min(D_0,n)\ln2-O_d(\ln(2n))$. Since $b<\ln2$, the hypothesized loss excludes $D_0\ge n$ for large $n$ and proves (8).

## The precise exceptional-prime assertion on a single cardinality

For an odd prime $p$, put $n=1+\lfloor\log_2p\rfloor$ and $k=\lfloor n/2\rfloor$. Denote the number of distinct size-$`k`$ sums by $C_n(x)$. At every order at least $n$ the paired-site construction gives
~~~math
                  C_n(x)\le Y_n(x)\le 2C_n(x)^2 .
~~~
Indeed the first $2k$ sites are two blocks of length $k$, giving at most $Y_k(x)^2$ unrestricted sums. The one possible extra site costs a factor of at most two, and the paired sites in the size-$`k`$ slice produce $Y_k(x)$ different endpoints.

In the published prime-field equivalence the binary polynomials have degree at most $\lfloor\log_2p\rfloor$, so their endpoint count is exactly $Y_n(x)$. Requiring an upper bound at every smaller degree is equivalent to requiring it at the last degree, by nesting. Consequently the following single-cardinality assertion is equivalent to the uniform Mahler gap. All logarithms in the order cutoff below are base two. [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

For every $\epsilon>0$ there is $\delta>0$ such that the number of primes $p\le X$ admitting $x\in\mathbb F_p^\times$ with
~~~math
        \mathop{\mathrm{ord}}_p(x)\ge (\log_2p)\log_2\log_2\log_2p,
               \qquad C_n(x)\le p^\delta
~~~
is $O_\epsilon(X^\epsilon)$. The finitely many small primes may be discarded. If the published unrestricted assertion holds with exponent $\delta_0$, choose $\delta=\delta_0/3$, so $2p^{2\delta}\le p^{\delta_0}$ for large $p$. The reverse uses $C_n(x)\le Y_n(x)$ with the same exponent. The order cutoff here eventually exceeds each fixed multiple of $n$ in the bounded-order estimate (4).
