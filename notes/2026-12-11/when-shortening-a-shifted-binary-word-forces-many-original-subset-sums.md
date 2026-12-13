# When shortening a shifted binary word forces many original subset sums

Let $`n=\lfloor\log_2p\rfloor`$ and let $`S_n(x)`$ be the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$. In the additive Cayley graph of $`\mathbb F_p`$ with edges $`\pm1,\pm x,\ldots,\pm x^{N-1}`$, write $`\ell_N(y)`$ for the distance from zero to $`y`$. Equivalently it is the minimum coefficient one-norm of any integral polynomial of degree below $`N`$ representing $`y`$ at $`x`$. An ordinary route to $`F(1+x)`$, for a binary polynomial $`F`$ of degree $`m<N`$, uses $`F(2)`$ edges by expanding the binomial powers.

Fix $`\kappa>0`$ and $`\mathrm{ord}_p(x)\ge\kappa n`$. For every sufficiently large prime, without exceptional primes, a shortening at the original width gives the following bounds for $`1\le m<n`$.

* If $`\ell_n(F(1+x))<F(2)`$, then

  ```math
      \frac{\ln |S_n(x)|}{n}\ \gg_\kappa
              \left(\frac{\ln(2+m)}{1+m}\right)^3 .                       \tag{1}
  ```

* If $`\ell_n(F(1+x))\le(1-\epsilon)F(2)`$ for fixed $`0<\epsilon<1`$, the lower bound improves to

  ```math
     \frac{\ln |S_n(x)|}{n}
        \gg_{\kappa,\epsilon}
        \frac{(\ln(3+m))^{3/2}}
             {(1+m)\sqrt{\ln\ln(8+m)}} .                                 \tag{2}
  ```

In particular saving one edge at any bounded degree certifies a positive exponential rate for the original binary words. The statements allow the shortcut to use any of the $`n`$ original jumps, with repetition and either sign. They also hold at $`1-x`$, since the binomial expansion then has alternating coefficient signs and the same one-norm.

## A finite bound for Cayley distance

Write $`h=n^{-1}\ln|S_n(x)|`$, $`V(t)=t^{3/2}/\sqrt{\ln t}`$ for $`t\ge3`$. For sufficiently small $`h`$ the every-prime inverse provides a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, with degree $`d\ll_\kappa nh/V(\ln(1/h))`$ and log Mahler measure $`H\ll_\kappa h`$. Take $`h`$ small enough that $`M(\alpha)`$ is below the plastic number. Smyth's theorem then makes $`\alpha`$ reciprocal. All constants in what follows are independent of the label. [Every-prime inverse, equation (2)](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

Put $`s_d=C\sqrt{\ln(2d)/d}`$. Every point of the unit circle has a conjugate $`z`$ of $`\alpha`$ within distance $`s_d`$ **in the closed unit disk**. In fact the bounded-measure arc estimate gives a conjugate with angular discrepancy and absolute log radius both $`O(\sqrt{\ln(2d)/d})`$. An exterior conjugate may be replaced by its reciprocal complex conjugate, which is another conjugate since the polynomial is real and reciprocal. This preserves its angle. [Uniform arc estimate and proof](short-multiplicative-relations-between-two-bit-sums-force-ordinary-binary-growth.md#multiplicative-independence-at-bounded-mahler-measure)

For any integer polynomial $`A`$ of degree $`k<N`$ and coefficient one-norm $`R\ge1`$, if

```math
                d\ln(2R)+(N-1)H<\ln p,
```

then

```math
  \ell_N(A(x))\ \ge
      (1-e k s_d)\max_{|u|=1}|A(u)|.                                    \tag{3}
```

Indeed take a minimizing representative $`W`$. Its coefficient one-norm is at most $`R`$, and the log absolute norm of a nonzero $`A(\alpha)-W(\alpha)`$ is at most $`d\ln(2R)+(N-1)H`$. Modular equality makes that norm divisible by $`p`$, so the two native values agree. If $`u`$ maximizes $`|A|`$ on the circle, choose the conjugate $`z`$ near $`u`$ in the closed disk. There $`\|W\|_1\ge |W(z)|=|A(z)|`$. Writing $`M_\infty=\max_{|u|=1}|A(u)|`$, the maximum principle on the disk and on the reversed polynomial gives $`|A(v)|\le M_\infty\max(1,|v|)^k`$. For $`k\ge1`$ Cauchy's derivative formula on circles of radius $`1/k`$ centered in the closed disk thus gives $`|A'|\le e k M_\infty`$. Integrate along the segment from $`u`$ to $`z`$. For $`k=0`$ the inequality follows directly. This proves (3). For instance the distance to an integer $`R`$ is exactly $`R`$ throughout this norm range. The formula compares the actual word metric on the cyclic group with the usual supremum of the polynomial on the unit circle.

For $`A(T)=F(1\pm T)`$, its coefficient one-norm and its unit-circle supremum are both $`R=F(2)<2^{m+1}`$, attained at $`T=\pm1`$. In (3) use $`N=n`$. If $`h`$ is small and $`m+2\le c_\kappa V(\ln(1/h))/h`$ with a sufficiently small constant, the norm condition holds. Thus an integer saving forces $`e m s_d F(2)\ge1`$, while a fractional saving forces $`e m s_d\ge\epsilon`$.

For clarity, Dobrowolski's bound and $`H\ll_\kappa h`$ give $`\ln(2d)\gg_\kappa h^{-1/3}\ln(1/h)`$ at sufficiently small $`h`$. This follows by inverting $`H\gg(\ln\ln d/\ln d)^3`$, using the positive minimum in bounded degree. Consequently, if $`h<c_\kappa(\ln(2+m)/(1+m))^3`$ for sufficiently small $`c_\kappa`$, then $`d`$ is at least exponential in a sufficiently large multiple of $`m+1`$. Both the norm condition and $`e m s_d 2^{m+1}<1`$ follow, contradicting a shortening. This proves (1). For (2), suppose $`h<c_{\kappa,\epsilon}V(\ln(3+m))/(1+m)`$ at large $`m`$. Then $`\ln(1/h)\ge(1-o(1))\ln m`$, the norm condition holds by the inverse degree bound, and Dobrowolski gives $`m s_d=o(1)`$. This contradicts a fractional saving. Compact ranges of $`m`$ are covered by (1) after reducing the constant. The replacement of $`\sqrt{\ln\ln(3+m)}`$ by $`\sqrt{\ln\ln(8+m)}`$ in the displayed estimate keeps the expression well defined at small $`m`$. [Dobrowolski's inequality, recalled by Beukers and Zagier](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=1)

## Returns of arbitrary positive shifted words on a density-one set of primes

Fix $`0<\epsilon<1`$. There is a constant $`c_\epsilon>0`$ such that on a density-one set of primes the following holds for every $`x`$ of order greater than $`n^2`$. If **any** binary polynomial $`F`$ of degree $`m`$ satisfies

```math
    (1+\epsilon)\log_2 n\le m\le(1-\epsilon)n,\qquad
                 F(1+x)\in S_n(x),
```

then $`|S_n(x)|>p^{c_\epsilon}`$. The same holds at $`1-x`$. The shifted word and its putative original representative may both be chosen after seeing the prime and multiplier.

To prove this, choose small $`c=c_\epsilon<\min(\epsilon/2,1/4)`$. Outside a density-zero set, any mark with $`Y\le p^c`$ has a native nontorsion unit label with $`|S_n(\alpha)|\le2(2X)^c`$ on $`X<p\le2X`$, and $`I(H)\le c\ln2+o(1)`$ by the native atom estimate. Thus $`H`$ is arbitrarily small for small $`c`$ and $`P`$ is reciprocal. The catalogue again has $`\exp(O(\ln X/\ln\ln X))`$ labels. At each label test all original native representatives against every binary $`F`$ through degree $`(1-\epsilon)n`$ at $`1\pm\alpha`$. A nonzero difference has norm of logarithm $`O(n^2)`$, by bounding the one-norm of $`F(1\pm T)`$ by $`2^{m+1}`$. Hence all such equalities lift outside $`X^{1-\epsilon+c+o(1)}=o(X/\ln X)`$ primes. [Source and representative estimates](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#the-sharp-ordinary-support-bound-on-a-density-one-set-of-primes)

At the conjugate $`z`$ in the disk near $`1`$ (near $`-1`$ for the minus sign), put $`w=1\pm z`$. As $`c`$ decreases, $`d`$ tends uniformly to infinity, so the lower bound for $`|w|`$ approaches two. For $`r=|w|\ge 7/4`$ we have $`\Re(1/w)\ge0`$ and, uniformly in all lower bits,

```math
       |F(w)|\ge r^m\left(1-\sum_{a=2}^\infty r^{-a}\right)
                 =r^m\left(1-\frac1{r(r-1)}\right).
```

Indeed divide by $`w^m`$ and take real parts. Choose $`c`$ so small that the available $`r`$ satisfies $`(1+\epsilon)\log_2 r>1`$ with uniform slack. Then the last display exceeds $`n`$ once $`m\ge(1+\epsilon)\log_2 n`$ and $`n`$ is large. Every original binary representative has absolute value at most $`n`$ at this conjugate. This contradiction proves the assertion. For a single monomial the explicit near-square-root conclusion begins at $`3m\ge n+4`$. [Sharp shifted-power threshold](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md)
