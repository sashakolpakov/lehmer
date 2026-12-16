# How many disjoint binary blocks match a larger digit alphabet

Let $Q=\ln p$, $D=(\ln Q/\ln\ln Q)^3$, and fix $0<\delta<1$. At every sufficiently large prime and every $x\in\mathbb F_p^\times$ with $\varphi(\operatorname{ord}_p x)>2Q$, there is an odd width

~~~math
            N\ll_\delta QD\,[\ln(2D)]^{\delta/2}
            \quad\text{with}\quad |C_N(x)|>p^\delta,                  \tag{1}
~~~

where $C_N(x)$ consists of the sums on $1,x,\ldots,x^{N-1}$ with palindromic binary digits. The unrestricted ordinary sums at this width satisfy the same lower bound. At $\delta=1/2$ this realizes every ratio of two nonzero palindrome differences, including either Gaussian slope when $p\equiv1\pmod4$, at width $O(QD[\ln(2D)]^{1/4})$. The previous covering estimate gives exponent $1/2$ on this last factor. The totient hypothesis includes every order greater than $\sqrt p$ for all large $p$. [Previous palindrome covering estimate](a-uniform-width-for-realizing-every-slope-with-palindromic-binary-sums.md)

There is an estimate for **all multipliers at each prime** if a stated number of exceptions is allowed. Let $K=K(p)\to\infty$ and take the largest odd width at most $KQ$. The number of multipliers whose palindromes at that width have at most $p^\delta$ values is at most

~~~math
          Q^{O(1)}
          \exp\!\left(O_\delta\!\left(
              \frac{Q[\ln(2K)]^{\delta/2}}{K}\right)\right).
          \tag{2}
~~~

In particular a width $DQ$ suffices outside an explicit $p^{o(1)}$ set at every prime. A width $O(Q)$ at every high-order multiplier is still open.

## Comparing arbitrary dilates of a binary box

Let $A$ be the set of subset sums of a fixed list in an additive group, and let $BA$ denote its $B$-fold sumset. Suppose $B\ge4$ and $J=\ln|BA|>0$. Take any sequence of group automorphisms $s_j$ and put $U_j=s_1A+\cdots+s_jA$, with $U_0=\{0\}$. Then

~~~math
       (B+1)^{\ln|U_j|/J}\ge \min(1+j/4,B/4).                       \tag{3}
~~~

To see this, write $v=(B+1)^{\ln|U_j|/J}$ and $v'$ for its value after adding the next block. For every integer $1\le b\le B$, the sharp comparison between the digit alphabets $0,\ldots,b$ and $0,\ldots,B$ gives $\ln|bA|\ge J\ln(b+1)/\ln(B+1)$. Plünnecke's inequality gives $|bA|\le |U_j|(|U_{j+1}|/|U_j|)^b$: a nonempty subset of $U_j$ with that growth bound has, after adding $b$ copies of $s_{j+1}A$, at least $|bA|$ elements. Combining yields

~~~math
                  \ln(v'/v)\ge\frac{\ln(b+1)-\ln v}{b}.
~~~

When $1\le v<B/4$ choose $b=\lceil e v\rceil$. Then $b\le4v\le B$ and $\ln(b+1)-\ln v\ge1$, so $v'\ge v\exp(1/(4v))\ge v+1/4$. Once $v\ge B/4$, monotonicity preserves that inequality. This proves (3). When all automorphisms are the identity and the digit sums through $B$ are free on $d$ sites, the quantity on the left equals $j+1$ for $j\le B$. [Sharp digit-alphabet comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md) · [Petridis, Plünnecke's inequality](https://arxiv.org/abs/1101.2532)

## Applying the comparison to consecutive powers

Suppose $0<h\le1/2$ bounds from below the logarithmic Mahler measures of all nontorsion unit minimal polynomials of degree at most $2Q$ vanishing at $x$ modulo $p$. If that list is empty take $h=1/2$. When $\varphi(\operatorname{ord}_p x)>2Q$, the two-mark filtration and covering argument produces $t\ll Q/h$ and the binary trace box $A$ on the directions $x^v+x^{-v}$ for $1\le v\le t$. Its digit bound can be taken with

~~~math
       B\asymp_\delta\sqrt{\ln(2+1/h)},\qquad
       J=\ln|BA|\ge(1-\eta)Q,\qquad 0\le\eta\le(1-\delta)h/2 .
       \tag{4}
~~~

Indeed the quotient vectors after balanced rounding at exponent $s$ have log count at most $C t4^{-s}\ln(2\cdot4^s)$, with $B\ll\sqrt{s}$ since the filtration cutoff $1+2Q/\varphi(r)$ is bounded. Set $s=C_\delta\ln(2+1/h)$ with sufficiently large $C_\delta$ to make that count at most $(1-\delta)hQ/2$. Increasing $B$ by a fixed $\delta$-dependent factor is harmless. [Prefix lemma and balanced-rounding bound](a-uniform-width-for-realizing-every-slope-with-palindromic-binary-sums.md#bounding-the-cost-of-the-large-digits)

Use (3) with a number of blocks strictly greater than $4(B+1)^{\delta/(1-\eta)}$. The cutoff $B/4$ in (3) also exceeds $(B+1)^{\delta/(1-\eta)}$ after ensuring $B$ exceeds a fixed $\delta$-dependent constant in (4). Thus $\ln|U_j|>\delta Q$. This takes only $O_\delta(B^\delta)$ blocks, since $\eta\ln(B+1)=O_\delta(1)$. To place each new block choose $u$ equal to $(2t+3)j$ or $(2t+3)j+1$ so that $s_j=x^u+x^{-u}\ne0$. Two consecutive choices cannot both vanish at the orders in question. Multiplying each trace generator by $s_j$ gives the sum of the two trace generators at $u-v$ and $u+v$. These pairs are disjoint across sites and blocks. Set both bits together and reflect about a common center, which multiplies the resulting trace sums by one nonzero power of $x$. The palindrome width is $O(tj)$. Consequently

~~~math
           N\ll_\delta (Q/h)[\ln(2+1/h)]^{\delta/2}.
           \tag{5}
~~~

Voutier's estimate allows $h=c/D$ for a sufficiently small absolute constant, proving (1). With more than $\sqrt p$ values the map $(u,v)\mapsto u+zv$ has a collision for each $z\ne0$, and then both differences are nonzero. [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

## The number of exceptional multipliers

In (5) take $h=A_\delta[\ln(2K)]^{\delta/2}/K$ for a sufficiently large fixed $A_\delta$. It tends to zero and makes the width at most $KQ/2$. Padding a palindrome by zeros at both ends multiplies it by a nonzero scalar, so its cardinality persists at all larger odd widths. Therefore any exception with $\varphi(\operatorname{ord}_p x)>2Q$ must be a root of a nontorsion unit polynomial of degree $d\le2Q$ and log measure below $h$.

At a degree where such a polynomial exists, Louboutin's lower bound gives $h\ge(9/4-o(1))(\ln\ln d/\ln d)^3$. Bounded degrees contribute nothing as $h\to0$. The counting theorem of Dubickas and Konyagin then bounds the number of candidates of that degree by $\exp(O(dh))$; for large $K$ the upper measure cap $e^h$ is below the plastic number. Sum over degrees and allow at most $d$ roots of each polynomial at each prime. This costs at most $O(Q^2)\exp(O(Qh))$. The remaining orders have $r\le2\varphi(r)^2\le8Q^2$; the first inequality follows by multiplying the ratios $\varphi(\ell^a)^2/\ell^a$ over prime powers, all at least one except $\ell^a=2$, with ratio $1/2$. There are only $O(Q^4)$ residues of such orders even if all these integers divide $p-1$. This proves (2). [Dubickas and Konyagin, Theorem (ii) and the lower cutoff](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)
