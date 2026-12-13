# Reading the degree and Mahler measure from two explicit matching gaps

Use the selected prime $2^n<p<2^{n+1}$ and multiplier $x$ at width $n$. They have a nontorsion algebraic unit lift of degree $d\le\ln n$ and $H=\ln M(\alpha)\le(25/44)\ln2$, and $x$ has multiplicative order exceeding $\sqrt p/\ln n$. Set $X=\ln p$, $k=\lceil\ln n\rceil$, and $N=4k\lfloor n/(4k)\rfloor$. At either width $j=N/2,N$, divide the first $j$ powers into blocks of length $2k$ and pair position $i$ in the first half of each block with $i+k$ in its second half. Choose one endpoint on every pair by a fair coin. Subtract two independent resulting sums. Write $\gamma_j$ for one minus the largest nonprincipal eigenvalue of this convolution on $C_p$ and $A_j=\ln(1/\gamma_j)$. These two positive gaps are determined entirely by $p,x$ and the explicit pairings.

Uniformly at large selected inputs, one has
```math
 A_j=\frac{2(X-jH)}{d}+O((\ln n)^3),\qquad
 d=\mathop{\mathrm{round}}\!\left(\frac{2X}{2A_{N/2}-A_N}\right),\qquad
 H=\frac{2X}{N}\frac{A_{N/2}-A_N}{2A_{N/2}-A_N}
               +O\!\left(\frac{(\ln n)^4}{n}\right).                  \tag{1}
```
In particular, Lehmer's conjecture is equivalent to a fixed positive saving from one in $A_N/A_{N/2}$ along infinitely many selected widths. The error in (1) tends to zero even when the lift varies with $n$. This comparison still requires a new bound on the two gaps to establish that saving. [Selection by finite prime-field tests](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md)

## Completing the missing half of the powers

Put $`R_j=\{i<j:i\bmod 2k<k\}`$ with positions starting at zero. Since $1-x^k\ne0$, it permutes the characters by scalar multiplication. The eigenvalues at width $j$ are exactly
```math
                \prod_{i\in R_j}\cos^2(\pi h x^i/p),\qquad h\in C_p.
```
Let $B_j(a)$ count characters for which all the first $j$ phases have distance at most $e^{-a}$ from zero in circle turns. Let $D_j(a)$ count eigenvalues at least $1-e^{-2a}$. There is an absolute $C$ such that
```math
 B_j(a+\tfrac12\ln j+C)\le D_j(a)
    \le B_j(a-k(d\ln2+H)-C).                                           \tag{2}
```
For the lower bound sum the defects $\sin^2(\pi h x^i/p)$ over the retained sites. For the upper bound each of those defects is at most $e^{-2a}$ since the product passes. The minimal polynomial is monic and its coefficient absolute sum is at most $2^d e^H$ by the product over conjugates. The modular recurrence then bounds the distance of the next phase to the nearest integer by $2^d e^H$ times the largest of the previous $d$ distances. Each omitted stretch has length $k$ and immediately follows at least $d$ retained sites. Iterating separately on every stretch gives (2), including the final omitted stretch.

The centered arc count for a marked unit gives $\ln B_j(b)=(X-jH-db)_++O(d\ln X)$ when $C_0\ln X\le b\le X$, $j\asymp X$, $d\ln X=o(X)$ and $jH\le(1-\epsilon)X$ with fixed slack. All these width and degree conditions hold here. In particular throughout $a=(X-jH)/d+O((\ln n)^4)$ both arguments in (2) are in range: $d\ge2$, $d\le\ln n$ and the slack is absolute. It follows that
```math
              \ln D_j(a)=(X-jH-da)_++O((\ln n)^3) .                    \tag{3}
```
The same bound holds throughout the interior range of $a$ for which both arguments of (2) meet the arc hypotheses. [Uniform centered arc count, equation (2)](counting-the-dilations-that-put-the-power-orbit-in-a-short-arc.md)

## Two actual annuli of one graph suffice

Take $a=\sqrt n$ at width $N$. For $l=1,2$, let $J_l$ be the number of characters in the band
```math
       e^{-2(l+1)a}<1-\lambda\le e^{-2la}.
```
Then at every sufficiently large selected input,
```math
 \begin{aligned}
 \ln J_l &= X-NH-dla+O((\ln n)^3),
 \\ d &= \mathop{\mathrm{round}}\!\left(\frac{\ln J_1-\ln J_2}{\sqrt n}\right),
 \\ H &= \frac{X-\ln J_1-d\sqrt n}{N}+O\!\left(\frac{(\ln n)^3}{n}\right).
 \end{aligned}                                                          \tag{3a}
```
Indeed the untruncated argument in (3) is positive with linear slack at $a,2a,3a$, since $d\sqrt n=o(n)$. The next cumulative count is smaller by a factor $\exp[-d\sqrt n+O((\ln n)^3)]$. Subtracting it preserves the displayed logarithmic accuracy. In particular a uniform $c>0$ with $J_1\le p e^{-cn}$ at infinitely many of the prescribed widths is equivalent to Lehmer's conjecture. This test counts the eigenvalues in one specified band of a deterministic graph, with multiplicity and with the principal character automatically excluded. The selection of $p,x$ is the same finite prefix procedure as in (1). The implication for varying measures uses the support comparison below.

## Isolating the first nonprincipal eigenvalue

Write $`a_*=(X-jH)/d`$ and $E=C_1(\ln n)^3$ with an absolute constant dominating the error in (3). At $`a_*-2E`$, the count exceeds one. At $`a_*`$ it is at most $e^E$. If a nonzero character had defect at most $`e^{-2(a_*+3E)}`$, all its positive multiples up to $\lfloor e^{2E}\rfloor$ would pass the $`a_*`$ test. In fact the defect at multiple $l$ is at most $l^2$ times the sum of the original edge defects, which is bounded by $l^2$ times the negative logarithm of the original eigenvalue. This uses $|\sin(lu)|\le l|\sin u|$. These multiples are distinct since $e^{2E}<p$ for large $n$. This contradicts (3), proving the first estimate in (1).

Now $2A_{N/2}-A_N=2X/d+O(E)$, so the error in the unrounded degree is $O(d^2 E/X)=o(1)$. Also $A_{N/2}-A_N=NH/d+O(E)$. Substituting gives the height estimate with error $O(dE/n)$. The saving $1-A_N/A_{N/2}$ is $NH/(2X-NH)+O(dE/n)$.

Finally the selected widths realize the infimum of the ordinary binary support exponent. If Lehmer fails this exponent tends to zero, and so does $H$ on the selected sequence: the ordinary maximum-atom bound gives the support exponent at every width at least $I(H)$, where $I$ is strictly positive away from zero on the bounded range of $H$. The selected reduction preserves all ordinary binary equalities at that width. Conversely Lehmer gives $H$ bounded below at every selected input. This proves the claimed equivalence. [Native maximum-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Full-width transfer](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

## A gap comparison stated at every large prime

There is also a test with no selector or matching. On the additive group $C_p$ choose uniformly among the signed generators $\pm x^i$ for $0\le i<j-1$, with multiplicities. Let $g_j$ be its normalized Laplacian gap and put $U_j=\ln(1/g_j)$. Set $m=\lfloor X/(2\ln2)\rfloor$. Lehmer's conjecture is equivalent to the existence of an absolute $\epsilon>0$ for which, at every sufficiently large prime and every multiplier of order greater than $5X$,
```math
                U_{2m}\ge8\sqrt X\quad\Longrightarrow\quad
                U_{2m}\le(1-\epsilon)U_m .                              \tag{4}
```
The indices $j-1$ in the definition of the generating list are intentional. On the domain of (4) the unconditional estimate is
```math
   1-\frac{U_{2m}}{U_m}\gg
            \left(\frac{\ln\ln(8X/U_m)}{\ln(8X/U_m)}\right)^3.          \tag{5}
```
Thus a sequence violating every absolute saving must have $U_m/X\to0$ along the sequence of vanishing savings.

For the comparison, let $L_j$ be the least number of consecutive residues in a circular interval containing some nonzero dilation of $1,x,\ldots,x^{j-1}$. At every $p$, $x\ne0,1$ and $j\ge2$,
```math
                U_j=2\ln(p/L_j)+O(\ln(2j)).                             \tag{6}
```
If a dilation fits in an arc of length $b=(L_j-1)/p$ in turns, all its successive differences have distance at most $b$ from zero. These differences form the original signed-walk generator phases at a nonzero frequency, after multiplication by $x-1$. The gap is therefore at most $2\pi^2 b^2$. Conversely take a minimizing character for the gap and divide its frequency by $x-1$. Lift its consecutive power phases to a path on the real line with each increment the shortest signed lift. Since $`1-\cos(2\pi u)\ge8\|u\|^2`$, the sum of the absolute increments is at most $(j-1)\sqrt{g_j/8}$ by Cauchy-Schwarz. The circular interval needed has length at most this much in turns, which gives $b\le(j-1)\sqrt{g_j/8}$. Finally $L_j\ge2$, proving (6).

The hypothesis $U_{2m}\ge8\sqrt X$ implies $\ln(p/L_{2m})\ge3\sqrt X$ for large $p$. The two-interval theorem then gives (4) under Lehmer and gives (5) unconditionally, since the $O(\ln X)$ error in (6) is negligible against $\sqrt X/(\ln X)^3$. For the reverse implication, failure of Lehmer supplies fixed nontorsion units of arbitrarily small positive $H$. For each such unit, the split high-order reductions in the converse to the interval theorem have $d\ln(p/L_j)=X-jH+o(X)$ at both widths. The prime limit for each fixed $d,H$ passes the $8\sqrt X$ threshold. The limiting ratio $U_{2m}/U_m=(\ln2-H)/(\ln2-H/2)+o(1)$ approaches one as the units vary, contradicting any absolute saving. [Two-interval equivalence, converse, and unconditional lower bound](two-shortest-arithmetic-progressions-detect-a-mahler-gap.md)
