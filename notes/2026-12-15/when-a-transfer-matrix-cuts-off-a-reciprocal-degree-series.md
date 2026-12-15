# When a transfer matrix cuts off a reciprocal degree series

Let $P$ be the monic irreducible reciprocal minimal polynomial of a nontorsion algebraic unit, of degree $d$. Put $H=\log M(P)$, and let $w$ be its full word of $d+1$ coefficient parities, read from the constant coefficient. This word is a palindrome. For $k\ge1$ let $R_k(P)=\Delta_k(P)/\Delta_{k-1}(P)$, where $\Delta_k$ is the Gram determinant of the first $k$ coefficient shifts. We use $R_k(P)\ge e^{2H}$. [Gram inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

For a positive integer $r$, set

~~~math
 h=\lceil\log_2(2r)\rceil,\qquad L=512h,\qquad
 K=(L+1)(Lr+1),\qquad \delta_r=\frac1{512LK}.
~~~

**Finite test.** Consider a weighted word series $f$ over a field. It assigns a scalar $f(v)$ to each finite binary word $v$, and vanishes on every nonpalindrome. Suppose $d>2r$, $f(w)\ne0$ and $H<\delta_r$. Write $u_i$ for the first $i$ symbols of $w$ and $v_j$ for the suffix after its first $j$ symbols. Then the exact matrix on $0\le i,j\le r$ is

~~~math
                   \big(f(u_i v_j)\big)=f(w)I_{r+1}.                 \tag{1}
~~~

Consequently the prefix/suffix Hankel rank of $f$ is at least $r+1$. This conclusion uses a single accepted word. It applies over fields of any characteristic. The arithmetic estimate $\delta_r$ is of order $1/(r\log^3(2r))$.

## What a single palindrome splice forces

When $i<j$, the splice $u_i v_j$ deletes the block between positions $i$ and $j$. When $i>j$, it duplicates the intervening block. In either case let $a=\min(i,j)$ and $s=|i-j|$. The longer and shorter words share their first and last $a$ symbols since $d>2r$ and the edit ends within the first $r$ original symbols. If both are palindromes, removing those end caps gives two palindromes $M$ and $VM$, where $V$ is the deleted or inserted block of length $s$. Palindromicity gives

~~~math
                         VM=M V^{\mathrm{rev}} .
~~~

Thus $M$ matches the prefix of $VM$ for its full length. This makes $M$ and $VM$ prefixes of $VVV\cdots$, by comparing the first $s$ symbols and then successive positions $s$ apart. The original word therefore has period $s$ after removing its first and last $a$ symbols.

Write $\overline P$ for reduction modulo two and put $S=(1+X^s)\overline P$. The two shifted parity words agree in the periodic middle. In the coefficient word of $S$, of total length $d+s+1$, only the first and last $a+s\le r$ positions can be nonzero. In particular the support of $S$ lies in

~~~math
 A=\{0,\ldots,r-1\}+\{0,N\},\qquad N=d+s+1-r .
~~~

The span $d+s$ is at most $2d$. The constant term of $S$ is one, and $\overline P$ divides $S$.

## A polynomial bound from the two end intervals

We apply the [sparse modular lattice argument](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#two-possibilities-for-the-same-digit-box) with the enlarged support $A$. For clarity, the part of that argument needed here is as follows. For even $t$, let $K_j=|jA|$. If $L\ge t$, $K_{L-t}\ge3K_L/4$, $\max A\le2d$ and $2^{t/2}\ge eK_L$, a nonzero binary multiple $S$ of $\overline P$ supported in $A$ gives

~~~math
                         H\ge \frac1{512 L K_L}.                     \tag{2}
~~~

Indeed with $V_j$ the integer polynomials supported on $jA$, multiplication by $S^t$ over $\mathbb F_2$ is injective on $V_{L-t}\bmod2$. Choosing an integral lift of $S$, the index of $2^t V_L+S^tV_{L-t}$ in $V_L$ is at most $2^{t(K_L-K_{L-t})}$. The digit box of side $2^{t/2}$ now satisfies the index hypothesis in the cited proof. Two words in one coset with different values at a root give $2LH\ge(t/2)\log2-\log K_L\ge1$ by the norm comparison. In the other case the powers indexed by $LA$ span dimension at most $K_L/2$, and the angular Gram estimate in the same proof gives (2). Enlarging the support introduces no extra arithmetic condition because $S^t V_{L-t}\subseteq V_L$ still holds.

Here $jA$ is the union of the $j+1$ intervals $iN+[0,j(r-1)]$ for $0\le i\le j$. Hence

~~~math
 K_j=j\min\{N,j(r-1)+1\}+j(r-1)+1 .
~~~

With $t=64h$ and $L=8t$, each of $j$, $j(r-1)+1$ and $\min(N,j(r-1)+1)$ shrinks by at most a factor $7/8$ when $j$ drops from $L$ to $L-t$. Therefore $K_{L-t}/K_L\ge(7/8)^2>3/4$. Also $K_L\le K\le4L^2r$, so $eK<2^{22}h^2r\le2^{22+3h}\le 2^{32h}$. Formula (2) now gives $H\ge\delta_r$ whenever an off-diagonal splice is palindromic. This proves (1).

## A rank-four minor at the threshold $36/25$

For $r=3$ there is a much larger all-degree margin. If $d\ge8$ and any one of the twelve off-diagonal splices is a palindrome, then

~~~math
            R_{d^2}(P)\ge 2^{(d-3)/(d+1)}\ge 2^{5/9}>36/25.         \tag{3}
~~~

Indeed the two end intervals of $S$ are disjoint and have length at most three. Its left block gives a polynomial $B$ with constant coefficient one and degree $e\le2$. Every such binary polynomial is reciprocal in its own degree, as its leading and constant coefficients are both one. The full word of $S$ is also reciprocal. Consequently

~~~math
       (1+X^s)\overline P=B(1+X^m),\qquad m=d+s-e .
~~~

Hence $g=\deg\gcd(\overline P,1+X^m)\ge d-e$, including repeated irreducible factors. Each of $X^m-1,X^m+1,X^{2m}+1$ reduces to a multiple of $1+X^m$ modulo two. Multiplication by each in the integral power basis of a root of $P$ thus has nullity at least $g$ modulo two and its determinant is divisible by $2^g$. Those three determinants are nonzero, since $P$ has no torsion root. Multiplying them gives

~~~math
               2^{3g}\le |\mathrm{Res}(P,X^{4m}-1)|
                        \le 2^d M(P)^{4m}.
~~~

It follows that $\log_2 R_{d^2}(P)\ge(2d-3e)/(2(d+s-e))$. This fraction decreases in $e$ and $s$ on $0\le e\le2$, $1\le s\le3$ and $d\ge8$. Taking $e=2,s=3$ gives (3), whose last comparison follows from $32\cdot25^9>36^9$. Thus every admissible polynomial with $R_{d^2}(P)\le36/25$ gives a full-rank four-by-four splice matrix for every series supported on palindromes with nonzero weight on its coefficient word. [Binary nullity and the resultant test](a-finite-degree-test-from-repeated-blocks-of-coefficient-parities.md#cutting-off-degrees-using-the-denominator-of-a-binary-generating-function)

## A degree cutoff for a five-by-five splice matrix

Take $r=4$. If any off-diagonal splice is a palindrome, every degree $d\ge10^{10}$ satisfies

~~~math
                          H>1/50,\qquad R_{d^2}(P)>26/25.             \tag{4}
~~~

The left binary end block has degree $e\le3$. If it is reciprocal, the same resultant estimate as above gives $\log_2 R_{d^2}(P)\ge (2d-9)/(2(d+4))$, which implies both conclusions by the underlying estimate $2H\ge(2d-9)\log2/(2(d+4))$.

The two nonreciprocal possibilities are $1+X+X^3$ and $1+X^2+X^3$. Lift the left block to $B=1+X-X^3$ or its reciprocal $`B^*(X)=X^3 B(1/X)`$, choosing the orientation matching that block. Both choices have measure $\rho$ where $\rho^3=1+\rho$ and $13/10<\rho<4/3$. Set $V=B$ and $`W=X^m B^*`$, where $m=d+s-3$. Then $W+V$ reduces to $S$ modulo two.

Suppose $H\le1/50$. Every conjugate $z$ of the unit has $|\log|z||\le H$. Throughout the annulus $|\log|z||\le1/50$ we have

~~~math
               \big|\log |B^*(z)/B(z)|\big|\le100|\log|z||.          \tag{5}
~~~

Indeed the roots of $B$ and $`B^*`$ have moduli $\rho^{\pm1}$ and $\rho^{\pm1/2}$, by the complex conjugate pair of the plastic cubic and its constant term. Each root is at radial distance greater than $9/100$ from the annulus, which lies between $98/100$ and $103/100$. Each factor $z-\beta$ has logarithmic modulus derivative in the radial variable $\log|z|$ bounded in magnitude by $|z|/|z-\beta|$. Summing over the six roots bounds the derivative in (5) by $100$. At $|z|=1$ the two moduli are equal since the coefficients are real.

At any exterior root of $P$ we have $|W/V|>1$ by (5) and $m>100$. Consequently $P$, being irreducible, is coprime to $W^4-V^4$. The three factors $W-V,W+V,W^2+V^2$ are multiples of $\overline P$ after reduction modulo two. Each multiplication determinant is therefore divisible by $2^d$. At the complex embeddings, (5) and $\sum_{P(z)=0}|\log|z||=2H$ give

~~~math
 2^{3d}\le |\mathrm{Res}(P,W^4-V^4)|
   \le 2^d M(P)^{4m}e^{800H}|\mathrm{Res}(P,B)|^4 .
~~~

The resultant in the last factor is at most $`\|P\|_1^3\rho^d`$ by evaluation at the roots of $B$. Thus

~~~math
       (m+200)H\ge d\big((\log2)/2-\log\rho\big)-3\log\|P\|_1 .    \tag{6}
~~~

For the coefficient bound, take $b=\lceil\sqrt d\rceil$ and $N=d+b$. The confluent Vandermonde estimate gives

~~~math
 \log\|P\|_1\le\log(d+1)+(N-1)H/b+(d+b^2)\log N/(2b)
                      \le5\sqrt d\log(2d).
~~~

Here $b\le2\sqrt d$, $N\le2d$ for $d\ge8$ and $H\le1/50$. In degrees $d\ge10^{10}$ the last term of (6) divided by $d$ costs less than $1/250$, since $15\log(2d)/\sqrt d$ decreases there and $\log(2\cdot10^{10})<24$. Also $\sqrt2/\rho>18/17$ and $\log(18/17)\ge1/18>1/20$. The right side of (6) divided by $d$ therefore exceeds $1/20-1/250$, while its left side is at most $(1+204/d)/50$. This is a contradiction and proves (4). [Confluent coefficient bound](a-uniform-error-for-reading-the-degree-from-two-prime-field-word-tests.md#integer-representatives-of-the-separating-relation)

Thus, on this explicitly testable class, the rational target $26/25$ leaves only degrees below $10^{10}$. At the smaller target $1001/1000$ the finite part is already covered by the powered-discriminant bound, so the full inequality holds in every admissible degree on this class. [Powered-discriminant bound for the finite part](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md)

## How a transfer would bound the last degree

Fix $s_0>1$. Suppose all the above coefficient words arising from admissible $P$ with $R_{d^2}(P)<s_0$ in degrees $d>D_0$ receive nonzero weights from a series supported on palindromes with a proved representation

~~~math
      f(b_1\cdots b_n)=v A_{b_1}\cdots A_{b_n} u
~~~

of dimension $r$, independent of $n$. Every prefix/suffix matrix then factors through $r$ columns. Equation (1) rules out $H<\delta_r$ for such inputs above $2r$. Consequently every admissible degree $d>\max(D_0,2r)$ has $R_{d^2}(P)\ge\min(s_0,e^{2\delta_r})$. Only the finite coefficient lists through that cutoff remain to be inspected. A finite union of transfers has the maximum of their cutoffs and the minimum of their margins.

For a complex approximate representation it even suffices that the exact transfer values on the off-diagonal nonpalindromes in each required matrix have magnitude at most $\eta |f(w)|$, with $\eta<1/r$. Indeed if all off-diagonal splices are nonpalindromes, strict diagonal dominance gives rank $r+1$. More generally the trace and Frobenius norm give rank at least $(r+1)/(1+r\eta^2)$.

A recurrence for a length-counting series only supplies aggregate counts. The transfer hypothesis concerns individual words and must hold across all the stated degrees. The rank estimate (1) and its arithmetic lower bound are unconditional. A bounded transfer covering the unrestricted small-ratio inputs remains to be found. [Earlier bounded-language criterion](a-finite-degree-test-from-repeated-blocks-of-coefficient-parities.md#a-generating-function-certificate-from-a-grammar)
