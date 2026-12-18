# Simultaneous prime windows for the modular duplication ratio

At a positive integer width $m$ let $G_m$ be the minimum of $2^{\deg P}\lVert P^{[m]}\rVert_1$ over minimal polynomials of nontorsion algebraic units. The roots of $P^{[m]}$ are the $`m`$th powers of those of $P$, with multiplicity. For $0<s\le\ln2$ let $S_s$ contain the odd indices with $G_m\ge e^{sm}$. The quantities measured at the cusp are

~~~math
 U_s(t)=t^{-1}\prod_{m\in S_s}(1-t^m)^{24},\qquad
 R_s(t)=\frac{(U_s(t)+16)^3 U_s(t^2)^2}
               {U_s(t)(U_s(t^2)+256)^3}.
~~~

Write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Fix $B,\gamma>0$, and put

~~~math
 K_j=2^j,\qquad W_j=\frac{K_j}{(1+\gamma)\ln K_j},\qquad
 B K_j\le n\le2 B K_j,\qquad X=2^{n-1}.
~~~

**Prime-window theorem.** Outside one set of indices $j$ with finite harmonic sum, the following implication holds for every sufficiently large $j$, every integer $n$ in this range and every threshold $s$. If some odd $m\le K_j$ is missing, take *any* polynomial attaining the minimum at the first missing odd index. For at least $X^{1-o(1)}$ distinct rational primes $X<p<2X$, a reduction $x$ of a root of that polynomial satisfies

~~~math
        \mathrm{ord}_p(x)\ge p^{1/2-o(1)},\qquad
        \frac{\ln Y_n(x)}n\le s+o(1).
        \tag{1}
~~~

The reductions preserve the entire partition of binary words into equal subset sums. The errors are uniform in the width, threshold and chosen polynomial. The primes themselves may depend on all three. If instead every odd $m\le K_j$ survives, then

~~~math
  |\ln R_s(e^{-1/W_j})|\ll_\gamma K_j^{-\gamma}/\ln K_j .
  \tag{2}
~~~

In particular an upper bound of $X^{1-\delta}$ on the number of primes admitting a witness with order greater than $p^{1/2-\delta}$ and normalized log support at most $s+\delta$, for any fixed $0<\delta<1/2$, certifies both the entire prefix through $K_j$ and (2) on these indices. A single tested width in the displayed range suffices. Its length is proportional to $W_j\ln W_j$. The previous implication available at every height uses a width proportional to $W(\ln W)^2$. [Prime test valid at every height](the-height-at-which-modular-duplication-detects-an-ordinary-score-omission.md#a-lower-bound-from-one-prime-interval-at-the-natural-binary-width)

**Relative form.** Given $0<\epsilon,\eta<1$, take $B\ge C/(\eta\epsilon)$ for an absolute $C$. On a common set of indices $j$ of lower logarithmic density at least $1-\eta$, the same implications hold with the upper bound $(1+\epsilon)s$ in (1). This also allows the prime-count test for the prefix to use $(1+\epsilon)s$ in place of $s+\delta$. Here lower logarithmic density means the lower limit of $(\ln J)^{-1}\sum_{j\le J}1/j$ over admissible indices. The relative loss can be made arbitrarily small simultaneously for moving thresholds by increasing the fixed width multiplier $B$.

## Bounding every first-omission degree through a common prefix

Set $b=\ln2$ and let $t_i$ be the minimum of $b$ and all $(\ln G_m)/m$ with $m$ odd and $m\le 2^i$. This is a decreasing sequence in the weak sense. For a first missing odd index $2^{i-1}<M\le 2^i$, all preceding odd scores survive, so $s\le t_{i-1}$. The index $1$ always survives since $G_1\ge2$. Let $P$ be any winner at $M$, of degree $d$, with log Mahler measure $H$. Jensen's inequality and multiplication of the linear factors imply

~~~math
       db+mH\le\ln(2^d\lVert P^{[m]}\rVert_1)\le2db+mH .
~~~

Thus $H+db/M<s$. Testing the same polynomial at the odd index $2^{i+2}-1\ge3M$ gives $t_{i+2}<s-db/(3M)$. In particular

~~~math
 \frac d M\le\frac3b(t_{i-1}-t_{i+2}),\qquad
 \frac d {Ms}\le\frac3b\ln\frac{t_{i-1}}{t_{i+2}} .
 \tag{3}
~~~

The last step uses $1-t_{i+2}/s\le1-t_{i+2}/t_{i-1}\le\ln(t_{i-1}/t_{i+2})$. Define

~~~math
 a_j=\sum_{i=1}^j 2^{i-j}(t_{i-1}-t_{i+2}),\qquad
 q_j=\sum_{i=1}^j 2^{i-j}\ln(t_{i-1}/t_{i+2}).
~~~

When $M\le K_j$, equation (3) gives $d/K_j\le3a_j/b$ and $d/(sK_j)\le3q_j/b$, regardless of which dyadic interval contains $M$. The geometric weights have total mass at most two in the sum over $j$ for each $i$. Telescoping then gives

~~~math
 \sum_{j\ge1}a_j\le6b,\qquad
 \sum_{j\le J}q_j\le6\ln(t_0/t_{J+2}).
 \tag{4}
~~~

Choose positive $u_j\uparrow\infty$ sufficiently slowly that $\sum_j u_ja_j<\infty$, using tails of the first series in (4). For $`E=\{j:j u_ja_j>1\}`$ we have $\sum_{j\in E}1/j<\infty$. On its complement, $ja_j\to0$. In particular uniformly for all the indicated polynomials and widths,

~~~math
                       d\ln(2n)/n=o(1).
 \tag{5}
~~~

For the second series, either $t_{J+2}=b$ or a winner of density at most $b$ at some $m\le 2^{J+2}$ has $d\le m$ by the score lower bound. Voutier's inequality $H>2/(\ln(3d))^3$ gives $t_{J+2}\gg(J+1)^{-3}$. Hence $\sum_{j\le J}q_j\le18\ln J+O(1)$. The indices with $j q_j>19/\eta$ have upper logarithmic density at most $18\eta/19$. Removing these indices and $E$ leaves lower logarithmic density at least $1-\eta$. There $d\ln(2n)/n\le C s/(B\eta)$ for an absolute $C$ and all sufficiently large $j$ for the fixed $B$. [Voutier, theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)

## Shorter prescribed widths on a smaller set of heights

The additive conclusion also holds with a saving of $\ln\ln W_j$ in the tested width. More generally let $L(j)\ge1$ satisfy $\ln L(j)=o(j)$ and $\sum_{j\ge1}1/(jL(j))=\infty$. Replace the binary-width interval by

~~~math
                  B K_j/L(j)\le n\le 2B K_j/L(j).
~~~

There is a set $E_L$ with $\sum_{j\in E_L}1/(jL(j))<\infty$ outside which (1), (2) and the entire prefix certificate hold uniformly as before. In particular the remaining indices carry divergent weight. With $L(j)=\ln(j+2)$ the binary width has order $W_j\ln W_j/\ln\ln W_j$. Products with further iterated logarithms are allowed whenever the displayed series still diverges.

Indeed use the same $u_j$ and remove the indices for which $jL(j)u_ja_j>1$. Their total weight is at most $\sum_j u_ja_j$. At a retained index the bound on $d/K_j$ gives $d\ln(2n)/n\ll_B jL(j)a_j=o(1)$, and $\ln L(j)=o(j)$ ensures $n\to\infty$. These are the only width conditions used in the proof of (1) below.

## Counting marked rational primes and controlling the cusp

There is an absolute $\kappa>0$ with $H\le b-\kappa$ for all first-omission winners in this proof. For $s\le s_0=(b+\ln((1+\sqrt5)/2))/2$ this follows from $H<s$. For $s>s_0$ the fixed candidate $T^2-T-1$ has score at most $16((1+\sqrt5)/2)^m$ and forces an omission by some fixed odd width. There are then only finitely many possibilities for a winner, since $d\le M$, $H<b$ and the coefficients are bounded in terms of $d$ and $H$. Their measures all satisfy $H<b$, proving the uniform margin.

Let $\alpha$ be a root of the chosen polynomial. The norm of any nonzero difference of subset sums is a nonzero integer in absolute value at most $n^d e^{(n-1)H}$. By (5) and the margin just established, this is strictly less than $X$ uniformly for large $j$. Thus every degree-one reduction above $p>X$ preserves all equalities and inequalities between the $2^n$ words.

For clarity, the prime-ideal counting bound for these fields depends only on bounded $H$ and (5). Put $A=(d+1)\ln(2n)$. The discriminant bound $\ln(|\mathrm{disc}(\mathbb Q(\alpha))|d^d)\ll A$ and $A=o(n)$ put $X,2X$ in the uniform relative-error range of the prime ideal theorem. Including the possible exceptional zero leaves at least $Xe^{-C_0 A}$ prime ideals with norms in this dyadic interval. The ideals of residue degree at least two contribute $O(d\sqrt X)$. For $T=\lfloor\sqrt{2X}e^{-C_1 A}\rfloor$, the prime ideals of order at most $T$ divide some $\alpha^k-1$ with $k\le T$ and cost at most $(Tdb+HT(T+1)/2)/\ln X$. Choosing $C_1>C_0+2$ leaves at least $Xe^{-C_2 A}$ rational primes after dividing by $d$. Their reductions have order at least $`\sqrt p\,e^{-C_2 A}`$. These assertions hold uniformly by (5). [Prime-ideal estimate, exceptional-zero factor and order sieve](../2026-12-17/natural-prime-binary-counts-at-the-actual-winning-polynomial.md#counting-prime-ideals-while-allowing-an-exceptional-real-zero) · [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2)

For $n\ge d$ the integral power-basis zonotope bound gives $Y_n(\alpha)\le2^d\binom nd^{1/2} n^{d/2}e^{(n-1)H}$. It follows that $\ln Y_n(x)/n\le H+d\ln(2n)/n$ at every marked reduction. Applying (5) gives (1), and applying the second bound from (4) gives the relative form at the stated $B$. [Zonotope volume in the integral power basis](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

Finally, when the full prefix survives, the missing Euler factors at $t=e^{-1/W_j}$ have total logarithmic weight $O((1+W_j)e^{-K_j/W_j})$. This follows by summing $-\ln(1-t^m)\le2t^m$ for $m>K_j$. The logarithmic derivatives of $(u+16)^3/u$ and $(u+256)^3/u^2$ have absolute value at most two, and the full odd product obeys the duplication identity. The same bound therefore holds for $|\ln R_s(t)|$, proving (2). An arithmetic upper bound on the number of primes with slow ordinary growth at a fixed positive threshold along an unbounded sequence of the qualifying widths remains open. [Full product and cusp estimate](the-height-at-which-modular-duplication-detects-an-ordinary-score-omission.md#measuring-the-missing-euler-factors)
