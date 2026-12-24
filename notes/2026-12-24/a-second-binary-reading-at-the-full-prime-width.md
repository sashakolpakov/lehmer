# A second binary reading at the full prime width

## Two counts of ordinary pairs

Uniform exponential growth here means that the number of distinct sums of subsets of the first $n$ powers is at least $e^{cn}$ for some absolute $c>0$, at every sufficiently large $n$-bit prime and every multiplier of order at least $n$.

Let $p$ be an $n$-bit prime and $x$ of order at least $n$ modulo $p$. Read a binary word of length $j$ in two ways, as

~~~math
       \sum_{i\lt j} b_i x^i\bmod p,\qquad
       \sum_{i\lt j} b_i 2^i\bmod M .
~~~

Here $M$ is odd. Let $`C_j`$ be the probability that two independent uniform words agree on both readings, and $`T_j`$ the probability that the first minus the second equals $(x^j,2^j)$ in the two groups. Use

~~~math
      Q_j=T_j/C_j,\qquad
      \frac{C_{j+1}}{C_j}=\frac{1+Q_j}{2}.                            \tag{1}
~~~

The identity follows by exposing the last pair of bits. In particular $`0\le Q_j\le1`$ by translation and Cauchy–Schwarz. Equivalently these are counts in **one** cyclic group of order $pM$ for the multiplier congruent to $x$ and $2$ respectively. We will take $`M<p`$.

The simplest choice with no other checks is

~~~math
        L=\lceil n/2+\log_2 n\rceil,\qquad M=2^L-1.
~~~

There is also an exact half-length version. Use $L=\lceil n/2\rceil$, $M=2^L-1$, and require agreement also on the two integers

~~~math
                   \sum b_i,\qquad\sum i b_i .
~~~

For $`T_j`$ require differences $1,j$ on these two integers. Thus (1) holds unchanged. Write $X=2^n$.

**Theorem.** Either choice works. Outside $O(X\ln n/n^2)$ primes, simultaneously at every eligible multiplier and every $L\le j\le n$,

~~~math
        \boxed{\displaystyle
        1-Q_j\ge\left(\tfrac94-o(1)\right)
                      \left(\frac{\ln\ln n}{\ln n}\right)^3 .}        \tag{2}
~~~

With the two integer checks the exceptional bound improves to $O(X\ln n/n^4)$. Both are vanishing fractions of the primes at that bit length. No initial lower bound on $`C_j`$ or upper bound on the size of the ordinary sumset is imposed.

Uniform exponential growth of the original binary sumsets is equivalent to the following assertion. There is a constant $\epsilon>0$ such that, along arbitrarily large bit lengths, at a proportion tending to one of the primes, every $x$ of order in $(\sqrt p,(p-1)/2]$ has

~~~math
        \boxed{\displaystyle
              \min_{L\le j\lt n} (1-Q_j)\ge\epsilon.}                \tag{3}
~~~

We can instead use the **mean** of $`1-Q_j`$ over those lengths, or the median. We may include all orders $r\ge n$ if the threshold for $r\le2n^2$ is reduced to $\epsilon\varphi(r)/r$. In fact, under failure, given any $\epsilon>0$, at a positive fraction of the primes of every sufficiently large bit length there are $`\gg_\epsilon n`$ generators of a single subgroup in the smaller range for which **all but an $\epsilon$ fraction** of those lengths have $`Q_j>1-\epsilon`$. At those generators the conclusion holds for every odd $2^{n/2}\le M\le 2^{3n/4}$ using $`\lceil\log_2 M\rceil`$ as starting length, with or without the integer checks. The estimate (2) concerns prescribed choices. The fixed positive constant in (3) is open. A [longer checksum](#when-the-entire-partition-lifts-at-full-width) gives an exact statement at $L=\lceil4n/5\rceil$. One simultaneous collision of distinct binary words then forces all simultaneous collisions to share the same algebraic explanation, outside an exponentially small fraction of primes.

The extra reading matters for an unqualified full-length test. For instance, if $x=2$ the ordinary sum before reduction is uniform on $[0,2^n)$. When $p/2^n\to1$ its reduction has multiplicity one except on $o(p)$ residues of multiplicity two. So the ordinary ratio at $j=n$ tends to one although all residues occur and the order is at least $n$. Such primes exist by the prime number theorem in fixed proportional intervals.

## A general estimate for prescribed auxiliary readings

Choose any additive group and fixed elements $`a_0,\ldots,a_n`$ independently of the multiplier and the prime at a given bit length. The auxiliary reading of a word is $`\sum b_i a_i`$. Use auxiliary target $`a_j`$ for $`T_j`$. For independent differences $`d_i=b_i-b_i'`$ define the purely auxiliary probabilities

~~~math
                  u_j=\Pr\left(\sum_{i\lt j}d_i a_i=a_j\right).
~~~

Fix $`q_0>0`$ and any set of lengths $J\subseteq[1,n]$. The cost in exceptional primes will be

~~~math
                \boxed{\displaystyle
              O_{q_0}\left(\ln(2n)\sum_{j\in J}4^j u_j^2\right).}   \tag{4}
~~~

Outside these primes, whenever $j\in J$ and $`Q_j\ge q_0`$, there is a monic irreducible polynomial $P$ of an algebraic unit of degree at most $j$, with $P(x)=0\bmod p$. At a root $\alpha$, keep the same auxiliary reading, replacing just $x$ by $\alpha$ and the prime-field equality by equality in its number field. Then

~~~math
         Q_{j,\alpha}\ge Q_j/2,\qquad H=\ln M(P)\ll_{q_0}1.           \tag{5}
~~~

Here $M(P)$ denotes Mahler measure. In fact one can replace $1/2$ by any fixed factor less than one at the cost of its own implied constant. We give the proof since the **square** of the auxiliary probability allows all $n$ positions in (2).

### Charging two independent differences

Write $`F=T^j-\sum_{i\lt j}d_i T^i`$ and call it a hit if the auxiliary target is met and $F(x)=0\bmod p$. Any hit has a monic irreducible factor $P\ne T$ vanishing at $x$, with unit constant term after stripping initial zeros from $F$. For each such $P$ write $`T_j(P)`$ for the probability of meeting the auxiliary target with $P$ dividing the word polynomial. Then $`T_j(P)\le T_j`$.

Take two independent copies $F,G$. Given these polynomials meeting their auxiliary targets, count all incidences $(p,x,P)$ such that $P\mid F$, $P\nmid G$ and $P(x)=G(x)=0\bmod p$. For each $P$, the product of $p$ over these pairs $(p,x)$ divides the absolute norm of $G(\alpha)$ for a root of $P$. Indeed the distinct evaluation ideals are comaximal in $\mathbb Z[\alpha]$, and the quotient by $G(\alpha)$ has size equal to this nonzero absolute norm. Its log is at most

~~~math
                (\deg P)\ln(j+1)+j\ln M(P).
~~~

Summing over factors gives $O(j\ln(j+1))$ since the degrees sum to at most $j$ and $M(F)\le\sqrt{j+1}$ by Parseval and Jensen. Thus the total number of incidences is $O(\ln(2n))$. The probability that both auxiliary targets are met is $`u_j^2`$. This is the [two-word norm argument](../2026-12-09/a-single-terminal-collision-ratio-at-each-prime.md#a-two-word-estimate-moves-the-test-to-half-the-binary-width) with both auxiliary restrictions retained.

If $`Q_j\ge q_0`$ but every factor at every hit has $`T_j(P)<T_j/2`$, the expected charge at this $(p,x)$ is at least $`T_j^2/2`$. Indeed on a first hit the second word contributes at least $`T_j-T_j(P)`$ in expectation from just one of its factors. Since $`C_j\ge2^{-j}`$ by the diagonal, summing proves (4). At a remaining pair choose a factor with $`T_j(P)\ge T_j/2`$. Reduction gives $`C_j(P)\le C_j`$, proving the ratio assertion in (5).

### The estimate at the unit

Let $f$ be the law of one of the two words at the unit together with its auxiliary reading, normalized to have squared sum one. Write $v$ for the joint target. For any additive real functional $U$ on the first coordinate alone, put $`V=\sum_{i\lt j} U(\alpha^i)^2`$. Then for $V>0$,

~~~math
               Q_{j,\alpha}=\langle f,T_v f\rangle
                        \le \exp(-U(\alpha^j)^2/(2V)),               \tag{6}
~~~

where $`T_v`$ translates functions by $v$. If $V=0$ and the target has nonzero functional, there is no representation.

Indeed the law $f^2$ is that of the common reading given equality. Conditional on the entire difference word in such a pair, the bits at agreement sites are still independent fair bits. The remaining sites contribute exactly half their total weight to the first reading, since the two readings agree. Thus the moment generating function for $U$ centered at half the total is at most $\exp(s^2 V/8)$ at parameter $s$, using $\cosh z\le\exp(z^2/2)$. In the overlap of $f$ with its translate, tilt the two factors with opposite signs and use Cauchy–Schwarz. This gives $\exp(-sU(\alpha^j)/2+s^2V/8)$, proving (6) on optimization. This [tilt at the common endpoint](../2026-12-09/what-near-invariance-of-one-binary-collision-forces-on-the-native-discriminant.md#exponential-tilts-at-both-ends) tolerates arbitrary additive checks.

If $H>0$, use the [expanding conjugate projection](the-multiplicity-of-one-endpoint-ratio-on-a-connected-set-of-generators.md#a-finite-bound-at-fixed-colors) normalized by $U(\alpha^j)=1$. The squared sum on all previous powers, including negative ones, is $(e^{2H}-1)^{-1}$. Indeed projecting the initial coordinate onto the span of the geometric sequences of inverse expanding conjugates has squared norm $1-e^{-2H}$. Dividing the projection by this number gives initial value one and leaves precisely the stated squared sum on the tail. Consequently

~~~math
             Q_{j,\alpha}\le \exp(-(e^{2H}-1)/2)\le e^{-H}.           \tag{7}
~~~

This proves the measure bound in (5), also immediate when $H=0$.

In the torsion case the order of $\alpha$ equals $`r=\mathop{\mathrm{ord}}_p(x)`$, as its order is at most $`2n^2<p`$ by $\varphi(r')\ge\sqrt{r'/2}$ for every $r'$, and reduction preserves order prime to $p$. Use the normalized trace of $\alpha^{-j}$ times the input for $U$. Then $U(\alpha^j)=1$ and $V\le r/\varphi(r)$, by orthogonality over the full period since $j\le n\le r$. This gives

~~~math
          Q_{j,\alpha}\le\exp(-\varphi(r)/(2r)).
~~~

Here $`r/\varphi(r)\le\zeta(2)\sum_{d\mid r}1/d\ll\ln(2n)`$ by the Euler products. This estimate will be stronger than needed for (2).

### Transferring all large ratios to exponential precision

For a given choice of checks suppose both $`u_j`$ and the auxiliary probability of zero are $O(2^{-L})$ on $J$, $L\ge n/2-O(1)$. Fix $`q_0=1/2`$. In addition to (4) we may exclude $O(2^{3n/4})$ primes and require

~~~math
            Q_j=Q_{j,\alpha}+O(2^{-n/8})\quad
            \text{whenever }Q_j\ge1/2.                              \tag{8}
~~~

The same statement holds with $`u_j\le1`$ if $j\le n/2$ throughout $J$.

Indeed the possible polynomials in (5) number $\exp(o(n))$ by the [fixed-measure polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md), including the $O(n^2)$ possible torsion orders. For a fixed polynomial and $j$, the sum of $`T_j-T_j(P)`$ over $n$-bit primes and marked roots is $`O(u_j\ln(2n))`$ by the same norm argument with one word. The same bound for $`C_j-C_j(P)`$ uses the auxiliary probability of zero instead of $`u_j`$. Exclude any mark where either difference exceeds $2^{-j-n/8}$. This costs at most $2^{5n/8+o(n)}$ primes after summing over the list and lengths. Since $`C_j\ge2^{-j}`$ and $`T_j(P)\le C_j(P)`$, this proves (8).

For $H>0$ use the [real-weight determinant bound (2), (4)](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights). The class product has degree at most $n$ and nonzero integral discriminant, so $`H\ge F_0(\ln n)\sim(9/4)(\ln\ln n/\ln n)^3`$. Combining (8) with (7) or the torsion estimate proves (2) as soon as we verify the auxiliary probabilities.

## How often the second reading agrees

Take $J=[L,n]$ in integers. Without the two integer checks, condition on all bits except the first $L$ in one of the words. Their binary value is uniform on $[0,2^L)$, so its mass in any class modulo $2^L-1$ is at most $2^{1-L}$. Thus (4) is $O(4^{n-L}\ln n)$, which gives the first assertion.

With both integer checks we claim that the largest auxiliary probability for the difference of the two words is

~~~math
                      O\left(\frac{2^{-L}}{(1+j-L)^2}\right).
                                                                         \tag{9}
~~~

Write $`\|t\|`$ for distance to the nearest integer. By Fourier inversion all these probabilities are bounded by the one at zero,

~~~math
   \int_0^1\int_0^1\frac1M\sum_{v=0}^{M-1}
     \prod_{i\lt j}\cos^2(\pi\theta_i)\,du\,dw,\qquad
             \theta_i=u+iw+2^i v/M .
~~~

At fixed $u,w$ the mean over $v$ of the first $L$ factors is at most $2^{1-L}$. Expand over the first $L$ bits of two words and keep their equal binary residues, bounding the remaining phases by one in modulus. On the rest of the factors use

~~~math
             2\theta_i-\theta_{i+1}=u+(i-1)w .
~~~

Since $`\cos^2(\pi t)\le\exp(-4\|t\|^2)`$, these factors are bounded independently of $v$ by

~~~math
           \exp\left(-c\sum_{i=L}^{j-2}\|u+(i-1)w\|^2\right).
~~~

For any $a\ge2$ and fixed $c>0$ the integral over $u,w$ of $`\exp(-c\sum_{i\lt a}\|u+iw\|^2)`$ is $`O_c(a^{-2})`$. Here are details. When $`\|w\|\ge1/a`$ the geometric sum of the $a$ phases has modulus at most $`1/(2\|w\|)\le a/2`$, giving a lower bound $\gg a$ on the sum of squares. When $`\|w\|<1/a`$, differences of indices spaced by $\lfloor a/2\rfloor$ give a lower bound $`\gg a^3\|w\|^2`$ by the triangle inequality. The sum also bounds $`a\|u\|^2/2-O(a^3\|w\|^2)`$ from below, so it dominates a constant times $`a\|u\|^2+a^3\|w\|^2`$. Integrate the two Gaussian bounds. A translation of $u$ handles any consecutive range, proving (9) including bounded $j-L$.

Now (4) is $O(4^{n-L}\ln n/n^4)$, by summing the geometric tail from $j=n$ and using $n-L\asymp n$. This proves the claimed exceptional bound with the two checks.

## Why a fixed gap is equivalent to uniform growth

If uniform growth holds, then the infimum of the positive $H$ is positive. Indeed, a fixed unit with $H$ arbitrarily small would reduce at primes of arbitrarily large bit length with order above $\sqrt p$ by the [degree-one count](one-short-nonzero-sum-of-forward-and-reverse-powers.md#keeping-the-prescribed-orders-in-every-bit-interval). Its log binary support at length $n$ is at most $nH+D\ln(1+2n)$ for its fixed degree $D$ by [embedding packing](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction), and reduction cannot increase that support. Thus (7) and (8) give the fixed gap at orders above $\sqrt p$, since a torsion candidate has order at most $2n^2$.

At orders $r\le 2n^2$ the threshold $\epsilon\varphi(r)/r$ in place of $\epsilon$ follows in the same way by the period estimate. The bound in (8) is negligible compared with $\varphi(r)/r$. At all larger orders the fixed $\epsilon$ works without change.

Suppose uniform exponential growth fails. For each fixed $\delta>0$, at a positive fraction of the $n$-bit primes for every sufficiently large $n$ one can find $`\gg_\delta n`$ generators of a single subgroup in the smaller range, each with ordinary log support $`S_n(x)\le\delta n`$. Indeed take a fixed unit with $H$ sufficiently small by the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). Use the [interleaved rows (7)–(9)](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-exact-product-on-many-residue-classes) with a fixed row length $m$ so large that the support rates at $m,m+1$ are below $\delta$ by the embedding bound. The [prime and subgroup selection](one-ratio-of-three-digit-counts-shared-by-many-generators.md#choosing-the-same-subgroup-at-a-positive-fraction-of-primes) gives the stated multiplicity. For the support upper bound even additional collisions upon reduction are harmless.

For any one of those generators and **any** odd $M$ in the stated range put $`L'=\lceil\log_2 M\rceil`$. The auxiliary reading alone gives $`C_{L'}\le2^{1-L'}`$. At length $n$ there are at most $M(n+1)^3$ auxiliary values with the two integer checks, and at most $M$ without them. Thus $`C_n\ge e^{-\delta n}/(M(n+1)^3)`$ by Cauchy–Schwarz. Telescoping (1) gives

~~~math
          \frac12\sum_{j=L'}^{n-1}(1-Q_j)
                     \le\ln(C_{L'}/C_n)\le\delta n+O(\ln n).         \tag{10}
~~~

The same estimate holds for the two specified moduli since $L'=L$. Choose $\delta$ sufficiently small in terms of $\epsilon$ and use $n-L'\ge n/4-O(1)$. This proves the claimed simultaneous conclusion, including for the mean and the median.

## When the entire partition lifts at full width

The simple reading with no integer checks has a stronger form for longer checksums. Fix $`1/2<\lambda<1`$, set $L=\lceil\lambda n\rceil$ and use $M=2^L-1$. Put

~~~math
                   \Lambda=\frac{5+\sqrt{17}}2.
~~~

Outside $O(2^{(1-c)n})$ primes for some $c>0$ depending on $\lambda$, the following statements hold simultaneously for all $x$ of order at least $n$.

1. If $`(1-\lambda)\ln\Lambda<\ln2`$, then even **one** $`Q_j\ge1/2`$ with $L\le j\le n$ gives one algebraic unit reducing to $x$ that preserves all equalities of the two readings through **$`n+1`$ positions**.
2. If $`2(1-\lambda)\ln\Lambda<\ln2`$, then any single equality of the two readings for **distinct** words through $n+1$ positions suffices. No ratio needs to be estimated first.

The first condition holds at $\lambda=11/20$ and the second at $\lambda=4/5$. In both statements only the first coordinate changes to evaluation at the unit. The second coordinate is still the original binary integer modulo $M$. The unit is nontorsion for $r>2n^2$. The bound (2) and the equivalence (3) hold at each fixed $\lambda>1/2$ by the same argument, using $`n-L\asymp_\lambda n`$ in (10).

### Counting the candidate relations by three carries

Any such equality gives a polynomial of degree at most $n$ with coefficients $0,\pm1$ vanishing at $2\bmod M$. Fold the coefficients onto positions modulo $L$. For $k=n+1-L$ positions the folded digit $`d_i`$ is a sum of two signs or zeros. For the remaining positions it is a single digit. The condition at $2$ is equivalent to integers

~~~math
        c_i+d_i=2c_{i+1}\qquad(0\le i\lt L),\qquad c_L=c_0 .
~~~

The initial carry is uniquely determined as $`\sum_i d_i2^i/M`$. This is integral under the condition, and the subsequent carries are integral as well by rotating the digits, since $2$ is invertible modulo $M$. In every rotation the absolute folded value is strictly less than $2M$ because some position holds just one digit. Thus the carries are $-1,0,1$.

In this order the matrices for a double and a single position, counting the choices of the original signed digits, are

~~~math
      D=\begin{pmatrix}2&2&0\\1&3&1\\0&2&2\end{pmatrix},
          \qquad A=\begin{pmatrix}1&1&0\\0&1&0\\0&1&1\end{pmatrix}.
~~~

The count including the zero polynomial is $`\mathop{\mathrm{tr}}(D^k A^{L-k})=O(n\Lambda^k)`$. Indeed $D$ has three distinct eigenvalues $2,(5\pm\sqrt{17})/2$, and $(A-I)^2=0$.

For the first assertion use (4) with $`u_j\le2^{1-L}`$ to get the bounded-measure list (5) at any indicated mark. The exceptional cost here is $O(4^{n-L}\ln n)$. For each polynomial on that list exclude all $n$-bit prime divisors of nonzero norms of the candidate signed values. Each norm has $O(\ln n)$ such divisors, so the additional cost is $\Lambda^k\exp(o(n))$. For the second assertion use **all** nonzero candidate polynomials and each of their at most $n$ distinct monic irreducible factors other than the variable, after normalizing signs. Their log measures are at most $\tfrac12\ln(n+1)$. Exclude by the same norm test against every candidate. This costs $\Lambda^{2k}\exp(o(n))$ primes. At a remaining prime choose any marked factor of one nonzero equality. Every other equality at $x$ then holds at its root, and every equality there reduces to one at $x$. The strict inequalities on $\lambda$ give the claimed savings.

## Two integer checks alone at exactly half the width

There is a variant using just the original prime cycle and the two integers. Set $m=\lfloor n/2\rfloor$. Let $`Q^*_m`$ denote the ratio at this length using **only** the cardinality and sum of indices as auxiliary readings. Write $`Q^0_m`$ for the ordinary ratio with no checks. Here $x$ has order above $\sqrt p$. The extra conditions close the logarithmic loss in the [earlier two-word sieve](../2026-12-09/a-single-terminal-collision-ratio-at-each-prime.md#a-two-word-estimate-moves-the-test-to-half-the-binary-width).

* Outside $O(2^n\ln n/n^4)$ primes, $`Q^*_m\ge1/2`$ forces **every ordinary binary equality** through $\lfloor5n/8\rfloor$ positions to hold exactly at a common nontorsion unit reducing to $x$, and conversely. In particular both ratios are preserved, and both have deficit at least the right hand side of (2).
* In the other direction take a fixed nontorsion unit $\beta$ and an integer $l\ge1$ with $`H(\beta)<1/8`$ and ordinary ratio $`Q_{l,\beta}^0>0`$. At a positive fraction of the primes at each sufficiently large bit length, $`\gg_{\beta,l} n`$ generators of one subgroup of order in $(\sqrt p,(p-1)/2]$ satisfy

~~~math
       \boxed{\displaystyle
         Q^0_m=Q^0_{l,\beta},\qquad
          Q^*_m=Q^0_{l,\beta}\big(1+O_{\beta,l}(1/n)\big).}       \tag{11}
~~~

Consequently it also suffices to prove (3) for the **single** ratio $`Q^*_m`$, or even for the minimum of $`Q^*_m,Q^0_m`$ in place of $`Q_j`$, with no range of lengths. To see necessity under failure, choose $\beta$ with $H(\beta)$ arbitrarily small. The binary support estimate and (1) without auxiliary readings give ordinary ratios arbitrarily close to one at suitable $l$. More precisely $`\sup_l(1+Q^0_{l,\beta})/2\ge e^{-H(\beta)}`$ by the geometric mean. Under uniform growth use (7) and exact lifting.

For the first assertion, the auxiliary probability is $O(m^{-2})$ by the two-variable integral used in (9). Apply (4) and (5) just at $m$ with $`q_0=1/2`$. For every candidate unit exclude primes dividing a nonzero norm of a signed polynomial value through $\lfloor5n/8\rfloor$ positions. There are at most $3^{5n/8}$ words per unit and $O(\ln n)$ prime divisors in the interval per norm. Since $`3^{5/8}<2`$, this additional exclusion is exponentially smaller than the stated budget. This proves exact lifting, which includes the auxiliary restrictions since they are independent of the prime.

### Why the extra checks disappear on interleaved rows

Use the [product construction](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-exact-product-on-many-residue-classes) at width $m$, with stride $b$ coprime to the fixed integer of (7) there and

~~~math
                  \frac m{l+3/4}\le b\le\frac m{l+1/4}.
~~~

Write $m=lb+h$ with $b/4\le h\le3b/4$. The construction chooses $x^b=y$ with $y$ a reduction of $\beta$. The [selection of primes](one-ratio-of-three-digit-counts-shared-by-many-generators.md#choosing-the-same-subgroup-at-a-positive-fraction-of-primes) gives $`\gg_{\beta,l}n`$ strides coprime to $p-1$ on a positive fraction of the primes. It applies with $m$ in the stride interval since $m\asymp n$. To preserve the binary partition now exclude the divisors of nonzero norms over all these strides and all signed words of length $m+1$. The degree is $`b\deg\beta=O_\beta(n)`$ and log measure $H(\beta)$, so this costs $`O_\beta(n\ln n)3^{m+1}=o(2^n/n)`$. No small support hypothesis on either row length is needed.

The rows are independent over $\mathbb Q(\beta)$ in the sense of the product construction. Rows $0,\ldots,h-1$ have length $l+1$, the others length $l$. All ordinary difference words must give zero on each row except that row $h$ is asked for $\beta^l$ in the numerator. This proves the first identity of (11).

On the rows other than $h$ condition separately on ordinary equality. A row difference word $d$ with local statistics $`A=\sum d_i`$, $`B=\sum i d_i`$ at row $s$ contributes

~~~math
                        v_s(d)=(A,sA+bB)
~~~

to the two integer checks. Write $Y$ for the sum over these rows. Each conditional characteristic function is nonnegative, since it is a mixture of squared moduli by conditioning on the common row value. Let $\Psi$ be their product on the two-torus in turns. Thus $\Pr(Y=0)=\int\Psi$ is a largest atom, at least $`c_l b^{-3}`$ by the possible ranges of the two coordinates.

Fix any difference word $d$ of length $l+1$ giving ordinary equality at $\beta$ and write $`v=v_h(d)`$. We claim

~~~math
                  \frac{\Pr(Y=-v)}{\Pr(Y=0)}=1+O_l(1/b).
~~~

The case $v=0$ is immediate. Otherwise use the $\gg b$ disjoint triples $`(s_1,s_2,s_3)=(h-a,h-2a,h-3a)`$, with $`h/5<a<h/4`$ integral. The three ranges are disjoint and $`s_1+s_2-s_3=h`$. The contribution of each triple has probability bounded below in terms of $l$ alone at $0,v,-v$. Use the zero words and the two choices of overall sign of $(d,d,-d)$.

Independently in each triple we may therefore use a fixed positive mixture weight for the law on $-v,0,v$ with masses $1/4,1/2,1/4$. Except with probability exponentially small in $b$, at least $`c_l b`$ triples use this law, by the binomial tail bound. Conditional on the mixture choices and all other contributions, these $k$ triples supply a centered binomial on the line in direction $v$. Its masses $`p_t=4^{-k}\binom{2k}{k+t}`$ satisfy

~~~math
                     p_{t-1}+p_{t+1}\ge\frac{2k}{k+1}p_t .
~~~

For $`|t|\le k`$ divide by $`p_t`$ and add the ratios $(k+t)/(k-t+1)$ and $(k-t)/(k+t+1)$, minimized in sum at zero. Off the support the claim is immediate. Apply this at the shift giving $Y=0$ when possible. Average, use symmetry and the polynomial lower bound on $\Pr(Y=0)$, and recall that zero is a largest atom. This proves the claim.

In row $h$ append a zero to any ordinary return, or append $-1$ to any word giving the target $\beta^l$. Both are among the allowed $d$ of length $l+1$. In each case the remaining two integer conditions are exactly $`Y=-v_h(d)`$. Averaging the last display over row $h$ in numerator and denominator proves (11).
