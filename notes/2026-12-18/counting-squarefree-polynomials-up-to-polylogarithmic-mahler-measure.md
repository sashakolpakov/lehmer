# Counting squarefree polynomials up to polylogarithmic Mahler measure

For every fixed $A>0$, the number of squarefree integer polynomials of degree at most $2n$ with positive leading coefficient and Mahler measure at most $M=(\ln n)^A$ has logarithm
~~~math
                       O_A\left(\frac{n(\ln\ln n)^2}{\ln n}\right).      \tag{1}
~~~
We need this for the squarefree parts only, so no count of multiplicity patterns is required. The point is to track the dependence on the measure in the [bounded analytic filter proof](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md). We spell out the parameter choices.

Fix degree $d$ and leading coefficient $a\le M$. For $d<n^{1/3}$ all coefficients have absolute value at most $2^d M$ by expansion in the roots. The log count at these degrees is $O_A(n^{2/3}+n^{1/3}\ln\ln n)$, so suppose $n^{1/3}\le d\le2n$.

## The sample count

Use the notation of [equations (3)–(5)](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#fold-the-roots-outside-a-variable-circle), writing $J$ here for the rational function denoted there by $A$. Set $L=(\ln d)/8$, $R=e^{L/d}$, and $v_i=z_i/R$ for the roots $z_i$. Then
~~~math
       J(z)=\prod_{|v_i|>1}\frac{1-v_i z}{1-z/\overline{v_i}},
       \qquad
       U(z)=\sum_{k\ge1}\left(\sum_i v_i^k\right)z^k
                  =B(z)-zJ'(z)/J(z)
~~~
as series at the origin. We have $`\|J\|_\infty\le M`$ in the disk, $J(0)=1$, and the number $r$ of factors is at most $d\ln M/L$. With $D=d\ln(2d)$, the folded-root series $B$ satisfies
~~~math
          \|B\|_d^2\ll D,\qquad
          \|V\|_d^2=\sum_{k=1}^d\frac{|[z^k]V|^2}{k}.
~~~
The constant can be taken absolute for all sufficiently large $n$ depending on $A$. Indeed the discriminant calculation in (3) there adds $2(d-1)\ln M$ to terms $O(d\ln(2d)+dL)$, and $\ln M\le\ln d$ here.

Set $C_M=(100M)^8$ and $\epsilon=C_M^{-200}$. Sample $J$ on the circle of radius $e^{-1/d}$, with $O(d M/\epsilon)$ equally spaced samples and real and imaginary grids of mesh $\epsilon/4$. Cauchy's estimate bounds its derivative there by $O(dM)$, so fixed sufficiently large constants in the sample count give uniform error at most $\epsilon$ between members of a class. The threshold tests in the [sign-condition argument (5)](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#a-bounded-rational-function-records-all-exterior-roots) number $O(d M^2/\epsilon^2)$. They use degree at most two in $2(r+1)$ real variables. By the [Warren–Alon bound including zero signs](https://library.slmath.org/books/Book52/files/05basu.pdf#page=3) the logarithm of the number of classes is therefore
~~~math
        O\left((r+1)\ln\frac{C d M^2}{(r+1)\epsilon^2}\right)
                    \ll_A \frac{d(\ln\ln n)^2}{\ln n},                 \tag{2}
~~~
by $r\ll_A d\ln\ln n/\ln n$, monotonicity in $r+1$ in this range and $\ln(1/\epsilon)=O_A(\ln\ln n)$.

## Accuracy of the filter

Choose one representative $J_0$ in each nonempty class and set
~~~math
       s=\left\lfloor\frac{\ln d}{16\ln C_M}\right\rfloor,\quad
       F=J_0^s-(J_0-J)^s=JG,\qquad V=FU=FB-zGJ'.
~~~
For large $n$ the integer $s$ is at least $\ln d/(32\ln C_M)$. Both $F$ and $G$ are analytic in the disk and have supremum at most $(4M)^s$ by the finite geometric sum. Moreover $F(0)=1$ and $|F-J_0^s|\le\epsilon^s$ on the sampling circle. As in [the multiplier estimate (6)](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#amplifying-the-accuracy-of-one-coarse-classification), multiplication by a bounded analytic function costs at most its supremum for $`\|\cdot\|_d`$ on series with zero constant term. Parseval gives $`\|zJ'\|_d\le\sqrt d M`$. Hence
~~~math
         \|V\|_d+\|J_0^sV\|_d\ll C_M^s\sqrt D,\qquad
           C_M^s\le d^{1/16},\qquad (\epsilon C_M)^s\le d^{-6}.
~~~

Record the nearest integers $h_k$ to $[z^k]J_0^s V$ divided by $kR^{-k}/(8M)$ through $d$. These satisfy
~~~math
      \sum_{k\le d}k|h_k|\le\sum_{k\le d} k h_k^2
                       \ll M^2 e^{2L} C_M^{2s} D.
~~~
By the signed partition count in the cited proof, the additional log cost is $O(M e^L C_M^s\sqrt D)=O(Md^{11/16}\sqrt{\ln(2d)})$, absorbed by (2).

For two polynomials with the same description and first differing power sum at $k\le d$, Newton's identities give
~~~math
                  |[z^k]F_1 F_2(U_1-U_2)|\ge kR^{-k}/M .
~~~
In $F_2 V_1-F_1 V_2$ replace both multipliers by $J_0^s$. The resulting coefficient has magnitude at most $kR^{-k}/(8M)$ by the shared rounding. For the error, truncate each $V_i$ through $k$, use its circle two-norm at most $`\sqrt{k}\|V_i\|_d`$, and pay $e^{k/d}\le e$ in coefficient extraction. This gives error $O((\epsilon C_M)^s\sqrt{kD})=o(kR^{-k}/M)$ uniformly since $R^{-k}\ge d^{-1/8}$. Thus no power sum can differ. The leading coefficient and these power sums determine the polynomial. Summing the counts over $r,d,a$ adds $O_A(\ln n)$ to the logarithm, proving (1).
