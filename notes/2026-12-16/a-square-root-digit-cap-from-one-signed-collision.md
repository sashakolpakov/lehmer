# A square-root digit cap from one signed collision

Let $\alpha$ be a nontorsion algebraic unit, and let $S_N(\alpha)$ be the binary sums of $1,\alpha,\ldots,\alpha^{N-1}$. Suppose $F(\alpha)=0$ for a polynomial $F$ with coefficients $0,\pm1$. After removing initial zeros, let $b=\deg F+1$ and let $w$ be its number of nonzero coefficients. Write $H=\ln M(\alpha)$.

There exists a digit cap $q$ satisfying

~~~math
        |qS_N(\alpha)|\ge e^{NH}\quad\text{for every }N\ge1,\qquad
        \lim_{N\to\infty}N^{-1}\ln |qS_N(\alpha)|=H.                  \tag{1}
~~~

One may always take $q=2\lceil800\sqrt b\rceil$. The exponent $1/2$ is sharp over all signed relations. In terms of their weight, there is a choice

~~~math
 q\ll
 \begin{cases}
    \sqrt w & w\ge \ln^2(2b),\\
    \sqrt{w\ln(2w)} & w<\ln^2(2b).
 \end{cases}
 \qquad\text{In particular}\qquad q\ll\sqrt{w\ln(2b/w)}.              \tag{2}
~~~

The second assertion follows because $w<\ln^2(2b)$ gives $w\le\sqrt b$ for sufficiently large $b$. All caps in (1) may be enlarged. The previously proved $w-2$ cap can be used whenever it is smaller. It allows general integral coefficients and is sharp in that larger class. [Earlier digit theorem](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md)

## Rounding in blocks of fixed length

Let $m>2b$ be divisible by $b$ and by the orders of all the roots of unity of $F$. On $\mathbb Z^m$ form the matrix $A$ of multiplication by $F$ modulo $T^m+1$, in the monomial basis. It is invertible over $\mathbb R$ because $F$ has no root with $m$th power $-1$. Each row and column has $w$ entries of magnitude one. The columns contributing to any fixed row lie in a cyclic interval of length $b$.

Suppose every $y\in\mathbb R^m$ admits an integer vector $z$ with $\|A(y-z)\|_\infty\le D$. Apply this to $y=A^{-1}t$ for each integral target $t$. The resulting integral errors represent every class of $\mathbb Z[T]/(F,T^m+1)$ with digits in $[-\lfloor D\rfloor,\lfloor D\rfloor]$. Translating all digits by $\lfloor D\rfloor$ translates the quotient bijectively. The same digit cap $q=2\lfloor D\rfloor$ covers the quotient formed with the minimal polynomial of $\alpha$ in place of $F$. Its size is $|N_{\mathbb Q(\alpha)/\mathbb Q}(1+\alpha^m)|$.

There are arbitrarily large such multiples $m$ for which all conjugates of modulus one have $m$th powers tending jointly to one, by recurrence of powers in a compact torus. To see this, take a convergent subsequence of the joint powers of a fixed allowed multiple and difference pairs of subsequence indices whose gaps tend to infinity. The unit-circle factors then approach two. The contracting conjugates contribute factors tending to one, and the expanding conjugates give the exponential rate $H$. Consequently $\limsup_m m^{-1}\ln|qS_m(\alpha)|\ge H$. Subadditivity from concatenation identifies the limit with the infimum over widths, giving (1)'s lower bound at every width. The upper limit is at most $H$: at a conjugate $\beta$ each sum has modulus at most $qN\max(1,|\beta|)^{N-1}$, and distinct algebraic integers cannot differ by less than one in modulus at every conjugate. Counting bounded cells in the real and complex embedding boxes gives $\ln|qS_N(\alpha)|\le (N-1)H+d\ln(10qN)$, where $d=\deg\alpha$.

Partition the columns of $A$ into consecutive blocks of length $b$. Each block affects at most $2b-1$ rows, including rows wrapping across the endpoints. Conversely each row sees at most two blocks. If every restriction of the columns in one block has a signing with row discrepancies at most $B$, then every fractional vector on that block can be rounded to a zero-one vector with row errors at most $B$. For dyadic fractions of denominator $2^j$, sign just the columns with odd numerators and add those signs to the numerators. This changes every row by at most $B/2^j$ and halves the denominator. Summing the geometric series and passing to limits gives the claim for all fractions. Rounding independently block by block and restoring the integer parts gives $D=2B$ for the full convolution.

## A direct square-root bound

For completeness, consider any restriction leaving $r\le b$ columns of one block, with $r\ge1$. To sign at least $r/4$ of them at once, take independent uniform signs. Each row sum $S$ satisfies $\Pr(|S|\ge t)\le 2e^{-t^2/(2r)}$ by the exponential-moment bound $\cosh t\le e^{t^2/2}$. Put $u=16\ln(16b/r)$, $\Delta=\sqrt{2ru}$ and round each $S/(2\Delta)$ to a nearest integer $Z$. Then $\Pr(|Z|\ge j)\le 2e^{-u(2j-1)^2}$ for $j\ge1$. Its Shannon entropy in nats is at most $5e^{-u/2}$. Indeed, comparing with probabilities proportional to $e^{-u|j|/2}$ gives the upper bound

~~~math
       \ln\sum_{j\in\mathbb Z}e^{-u|j|/2}+(u/2)\,\mathbb E|Z|,
~~~

and summing the tail bound proves the estimate since $u\ge16\ln16$. Joint entropy of all the rounded row sums is therefore at most $10b(r/(16b))^8<r/20$. Some fiber contains at least $2^re^{-r/20}$ sign vectors. This exceeds the size of a Hamming ball of radius $\lfloor r/4\rfloor$, since that size is at most $\exp(r[-\tfrac14\ln(\tfrac14)-\tfrac34\ln(\tfrac34)])$. Half the difference of two vectors in the fiber, chosen at distance greater than $r/4$, is a partial signing with row discrepancies at most $\Delta$.

Repeat on the remaining columns. After $j$ steps their number is at most $b(3/4)^j$. The function $r\ln(16b/r)$ increases up to $b$. Summing the successive discrepancies gives

~~~math
       B\le \sqrt{32b}\sum_{j\ge0}(\sqrt{3/4})^j
                    \sqrt{\ln16+j\ln(4/3)}<400\sqrt b ,
~~~

where replacing the square root by $2+j$ proves the last inequality by geometric summation. This works on every initial column restriction. The block argument therefore proves (1) with the stated explicit cap, independently of the period $m$.

## Weight-sensitive bounds

In the same block each column has at most $w$ nonzero entries. The signed sparse-matrix theorem of Bansal and Jiang gives row discrepancy $O(\sqrt w)$ when $w\ge\ln^2(2b)$. It applies to every column restriction, since each has at most $b$ columns and the same upper bound on column degree. Dyadic rounding and the two-block overlap prove the first line of (2). [Bansal and Jiang, Theorem 5.1](https://arxiv.org/pdf/2508.03961#page=25)

For all $w$, independently round the coordinates of $y$ up or down with mean $y_i$. Each row error sums $w$ independent centered variables of range length one, so its probability of magnitude greater than $t$ is at most $2e^{-2t^2/w}$ by Hoeffding's inequality. Its coordinates are disjoint from those of all but at most $D_0=\min(w(w-1),2b-2)$ other rows. The symmetric Lovász local lemma with $t=\sqrt{(w/2)\ln(2e(D_0+1))}$ supplies a rounding with all errors of magnitude at most $t$. This gives the explicit alternative $q=2\lfloor t\rfloor$ and proves the second line.

## Five blocks and the scope of sharpness

In the original prime field take $n=\lceil\log_2p\rceil$, $b_0=\lfloor\log_2 n\rfloor$, $\operatorname{ord}_p x\ge n$, and $|S_{b_0}(x)|\le e^{b_0/4}$. Use the prescribed cap $q=2\lceil800\sqrt{b_0}\rceil$. A signed collision of width at most $b_0$ gives a marked nontorsion unit with $d<b_0$ and $H\le(\ln2)/2$, by the short-prefix inverse. All $q$-digit differences at width $n$ transfer, since their nonzero native norms are at most $(qn)^d e^{(n-1)H}<p$ for large $p$. Thus $|qS_n(x)|\ge e^{nH}$. Five injective blocks with this alphabet would give $e^{5nH}\le p<2^n$, hence $M(\alpha)<2^{1/5}$.

Conversely fix a unit of measure strictly below $2^{1/5}$. At a positive proportion of primes its reductions pass the short filter. Take $L=\lceil\sqrt{2n}+b_0^3\rceil$ and base $E_L(x)=\prod_{i=1}^L(1-x^i)$. The native product norm exceeds $(qn)^d e^{(n-1)H}$ by the same surplus estimate as for binary digits, which absorbs the extra $d\ln q$. It separates the digits modulo its principal ideal. Distinct five-tuples of digits then remain distinct after reduction because the norm bound for the five-block difference is $\exp(5nH+o(n))<p$. This proves the exact $2^{1/5}$ equivalence with this cap. Since $S-S$ is a translate of $2S$, the alphabet uses $\lceil800\sqrt{b_0}\rceil$ ordinary difference sets. Whether even one collision among the five blocks is forced for every retained multiplier remains open. [Prime-field packing and fixed-unit reductions](packing-ordinary-subset-sums-with-a-finite-euler-product.md) · [Short-prefix inverse](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies)

To see sharpness of the signed-relation bound in unrestricted measure, take $b=2^k\to\infty$. There are Littlewood polynomials of degree $b-1$ with modulus at least $c\sqrt{b-1}$ everywhere on the unit circle. Choose the leading sign positive and if necessary flip one other coefficient so the value at one is $2\bmod4$. This changes the circle lower bound by at most two. The resulting $F$ has $F(T)\equiv (T+1)^{b-1}\bmod2$, so $F(T+1)$ is Eisenstein at two. Therefore $F$ is the minimal polynomial of a unit of measure $\gg\sqrt b$. Even width one in (1) requires $q+1\ge M(F)$. These examples have growing measure; the optimal cap on the small-measure family can be smaller. [Balister, Bollobás, Morris, Sahasrabudhe and Tiba, Theorem 1.1](https://annals.math.princeton.edu/2020/192-3/p06)
