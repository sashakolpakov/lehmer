# The distance to one fixed matrix in the unshifted binary-sum graph

Let $`Q=\ln p`$, $`n=\lceil\log_2p\rceil`$ and $`A`$ be the binary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Use the word length $`\ell_x`$ in $`\mathrm{SL}_2(\mathbb F_p)`$ with generators $`g_a=\left(\begin{smallmatrix}a&-1\\1&0\end{smallmatrix}\right)`$, $`a\in A`$, and their inverses. Put $`U_t=\left(\begin{smallmatrix}1&t\\0&1\end{smallmatrix}\right)`$ and $`D_t=\mathop{\mathrm{diag}}(t,t^{-1})`$. Omit the prime two.

Lehmer's conjecture is equivalent to the existence of an absolute bound on $`\ell_x(U_{1/2})`$ for every $`x`$ of order greater than $`\sqrt p`$ on a density-one set of primes. The same is true with $`D_2`$ in place of $`U_{1/2}`$, or with any one fixed matrix in $`\mathrm{SL}_2(\mathbb Q)`$ having a nonintegral entry, away from its denominators. For a small-measure source in the range specified below, each of these fixed targets already realizes the order of the full diameter at every reducing prime.

## The obstruction from an entry

Suppose $`x`$ reduces an algebraic unit $`\alpha`$ of degree $`d`$ and log Mahler measure $`H`$. Set $`S=(n-1)H+d\ln(1+n)`$. If a matrix $`M`$ has an entry equal modulo $`p`$ to a reduced fraction $`r/s`$ with $`s\ge2`$ and $`p\nmid s`$, then

```math
          \ell_x(M)\,S\ \ge\ Q-d\ln(|r|+s).                             \tag{1}
```

Indeed every generator and its inverse lift to an integral matrix in $`\mathrm{SL}_2(\mathbb Z[\alpha])`$. At an embedding $`\sigma`$ the maximum row-sum norm of a lifted generator or inverse is at most $`B_\sigma=(1+n)\max(1,|\sigma\alpha|)^{n-1}`$. For the corresponding entry $`z`$ of a product of $`m`$ letters, $`|\sigma z|\le B_\sigma^m`$. The algebraic integer $`sz-r`$ is nonzero since $`r/s`$ is nonintegral. Evaluation at $`x`$ kills it, so $`p`$ divides its norm. For example multiplication by $`sz-r`$ on $`\mathbb Z[\alpha]`$ has determinant its norm and its cokernel surjects onto $`\mathbb F_p`$. Taking the product of $`(s+|r|)B_\sigma^m`$ over the embeddings proves (1). The same proof allows any number of targets to be chosen after $`p,x`$ are known.

Along any sequence with $`H\to0`$ and $`d\ln(2n)=o(nH)`$, (1) gives $`\ell_x(M)\ge(1-o(1))Q/(nH)`$ simultaneously for all such targets with $`d\ln(|r|+s)=o(Q)`$. The known unshifted continued-fraction bound gives diameter $`O(Q/(nH))`$ **at every reduction** along this sequence. For the equivalence, Lehmer implies uniform exponential binary support at the indicated high-order marks and hence bounded diameter by Helfgott's theorem. Conversely, fix any nontorsion unit, then take $`p`$ to infinity along its scalar reductions of order above $`\sqrt p`$. These occur on a positive fraction of the primes in every sufficiently large dyad, and hence meet any density-one set. Formula (1) gives $`\liminf\ell_x(U_{1/2})\ge(\ln2)/H`$ there. A proposed absolute length bound $`m_0`$ therefore forces $`H\ge(\ln2)/m_0`$ for every nontorsion algebraic unit. Nonunit algebraic integers with nonzero norm of magnitude greater than one already have measure at least two. [Binary support and unshifted diameter](the-diameter-of-the-matrix-group-generated-by-binary-sums-and-inversion.md) · [Order of fixed-unit reductions](../2026-12-09/which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

When the **whole matrix** $`M\in\mathrm{SL}_2(\mathbb Q)`$ is specified and has a nonintegral entry, there is a factor of two improvement. Take a common positive denominator $`b_M`$, and put $`C_M=b_M+\|b_MM\|_\infty`$, using the maximum row-sum norm. At each prime $`p\nmid b_M`$,

```math
      \left\lceil\frac{\ell_x(M)}{2}\right\rceil S
                     \ge Q-d\ln C_M.                                     \tag{2}
```

Bisect a shortest word and lift its halves to integral matrices $`F,G`$, each of length at most $`\lceil\ell_x(M)/2\rceil`$. The matrix $`b_M F-(b_M M)G^{-1}`$ is integral, vanishes entrywise at the mark and has a nonzero native entry since otherwise $`M=FG`$ would be integral. Bound this entry at $`\sigma`$ by $`C_M B_\sigma^{\lceil\ell_x(M)/2\rceil}`$, then take its norm. This proves (2). In the range $`H\to0`$, $`d\ln(2n)=o(nH)`$ the resulting lower bound for each fixed target is $`(2-o(1))Q/(nH)`$ at every reducing prime. For a proposed uniform bound $`m_0`$ on this one target, fixing a unit first and passing to its high-order reductions gives $`H\ge(\ln 2)/\lceil m_0/2\rceil`$. The degree-ten Lehmer unit has $`H< (\ln 2)/4`$, so already $`m_0\ge9`$. [Lehmer's degree-ten unit](https://mathworld.wolfram.com/LehmersMahlerMeasureProblem.html)

For example, for any $`2\le q<p`$ the $`q`$ elements $`U_{j/q}`$, $`0\le j<q`$, have pairwise distances $`m`$ satisfying $`\lceil m/2\rceil S\ge Q-d\ln(3q)`$. Every nonzero difference of parameters is a nonintegral fraction, and the common-denominator estimate applies to its upper unipotent. This gives an explicit separated subset even when the source varies with the prime.


A short path to a fixed nonintegral matrix also gives an unconditional ordinary subset-sum estimate at an **individual** high-order mark. Fix $`M`$ and an integer $`r\ge1`$. At every sufficiently large prime and every mark of order greater than $`p^{1/3}`$, if $`\ell_x(M)\le r`$ then

```math
 \ln |A|\gg_{M,r}
        \frac{n(\ln\ln n)^{3/2}}{\ln n\sqrt{\ln\ln\ln n}} .
```

Indeed write $`h=(\ln|A|)/n`$, $`v=\ln(1/h)`$ and $`F(v)=v^{3/2}/\sqrt{\ln v}`$ for $`v\ge3`$. At small enough $`h`$ the high-order inverse estimate gives a marked unit with $`H\ll h`$ and $`d\ll nh/F(v)`$. Thus (2) implies $`1\ll_{M,r}h(1+\ln n/F(v))`$. If $`h\ge1/\sqrt{\ln n}`$ the claimed estimate follows directly. Otherwise $`v\ge\tfrac12\ln\ln n`$ and the inequality gives the conclusion by monotonicity of $`F`$. The remaining loss in the exponent is the degree contribution $`d\ln(1+n)`$ in $`S`$. [Marked-factor height and degree estimates](../2026-12-11/how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)


## An additive-constant bound at almost every prime

There is a density-one set of primes on which every nonzero multiplier, every reduced nonintegral fraction $`r/s`$ with $`p\nmid s`$, and every matrix $`M`$ having an entry equal to $`r/s`$ modulo $`p`$ satisfy, simultaneously,

```math
       \ell_x(M)\ \ge\ \frac{\ln p-2\ln(|r|+s)}{\ln(2|A|)}-O(1).      \tag{3}
```

The constant is absolute. In particular, for a fixed rational target such as $`U_{1/2}`$ the lower bound is the counting scale $`\ln p/\ln(2|A|)`$ up to an additive constant, without any specified lift, degree bound or order hypothesis. Together with the unshifted upper bound this gives $`\ell_x(U_{1/2})\asymp \ln p/\ln|A|`$ simultaneously at all nonzero multipliers on a density-one set. Quantitatively, for each fixed $`\epsilon>0`$ the latter order estimate with constants depending on $`\epsilon`$ fails at some multiplier on at most $`O_\epsilon(X^\epsilon)`$ primes of $`X<p\le2X`$. [Upper bound at the same offset](positive-continued-fraction-words-on-the-original-prime-subset-sums.md)

Here is a counting proof of (3). On one dyad put $`Q_X=\ln X`$ and $`N=\lceil\log_2(2X)\rceil`$. Use each of the at most two widths $`n`$ separately. For a band $`|A|\le T`$, let $`l=\lceil\log_2(2T)\rceil\le n`$. Some two distinct binary strings on the first $`l`$ powers agree modulo $`p`$. Stripping the initial monomial of the difference and factoring gives a monic irreducible factor $`P`$ with $`P(x)=0\bmod p`$, degree $`d<l`$, unit constant term and $`M(P)\le\sqrt l`$. The measure bound follows from Parseval and Jensen at the signed difference. The complete catalogue over all ternary differences has at most $`l3^l=O(NT^\gamma)`$ factors with $`\gamma=\ln3/\ln2`$.

For each candidate, choose a root $`\alpha`$ and fix one binary representative for every distinct native value at width $`n`$, in any deterministic order. If there are more than $`T`$ values, choose just the first $`\lfloor T\rfloor+1`$. The difference of two different chosen values is nonzero and its absolute norm has logarithm at most $`d\ln(2n)+n\ln M(P)`$. Each such pair can therefore agree at a root modulo only $`N^{O(1)}`$ dyadic primes. Outside $`N^{O(1)}T^{\gamma+2}`$ primes all candidates with more than $`T`$ native values yield more than $`T`$ prime values whenever they reduce. Thus every mark in this band and outside those primes has a lift with at most $`T`$ native values.

For any remaining candidate with at most $`T`$ values there are at most $`(2T)^m`$ native signed-generator words of exact length $`m`$. Each has four integral entries. For a reduced nonintegral $`r/s`$ with $`|r|+s\le B\le 4X`$, the logarithm of the absolute norm of $`sz-r`$ at any one such entry $`z`$ is at most $`d\ln B+mS`$ as in (1), where $`H=\ln M(P)`$. It is nonzero. For $`0\le m\le2N`$ this allows only $`N^{O(1)}`$ dyadic primes per word, entry and fraction. There are $`O(B^2)`$ fractions. Hence the number of primes from this comparison, for given $`n,T,B,m`$, is at most $`N^{C_0}T^\gamma B^2(2T)^m`$ for an absolute $`C_0`$.

Take $`T=(1+N^{-2})^i`$ up to $`2X^{1/10}`$ and take dyadic $`B\le4X`$. These parameters and $`m\le2N`$ have at most $`O(N^5)`$ choices. All the native-digit exclusions together cost $`X^{(\gamma+2)/10+o(1)}`$ primes. Also exclude the word-hit primes for every choice satisfying

```math
     \gamma\ln T+2\ln B +m\ln(2T)\le Q_X-(C_0+10)\ln N.
```

These exclusions cost $`O(X/N^5)`$ primes. At a remaining prime take $`T`$ and $`B`$ immediately above the observed size and height, allowing equality. For any $`x\ne0`$ one has $`Y=|A|\ge n+1`$ at large $`p`$, since adjoining a nonzero power increases every proper subset of the prime cycle by at least one. Thus $`\ln N=O(\ln(2Y))`$, and the band rounding in $`m\ln(2T)`$ costs $`O(1)`$ for $`m\le2N`$. The failure of the displayed condition yields (3). For $`Y>X^{1/10}`$ the proposed right side without its $`O(1)`$ is already bounded. For $`|r|+s>\sqrt p`$ it is nonpositive, and for $`m>2N`$ the conclusion is automatic. Passing to successive dyads gives the simultaneous density-one assertion.

For the $`X^\epsilon`$ exception estimate with one fixed target, choose positive $`\delta,\eta`$ with $`(\gamma+2)\delta<\epsilon`$ and $`\gamma\delta+\eta<\epsilon`$. Use the same argument for bands up to $`2X^\delta`$ and lengths with $`m\ln(2T)\le\eta Q_X`$. All exceptions are then $`O_\epsilon(X^\epsilon)`$. At larger $`Y`$ the fixed target has length at least one for all sufficiently large primes. This proves the lower bound with $`\epsilon`$-dependent constants. The corresponding upper bound for the whole diameter has the same exceptional-prime estimate.


## A criterion using only addition and multiplication in the prime field

Equivalently, it suffices to find fixed positive integers $`s,t`$ for which, at every indicated high-order mark on a density-one set of primes,

```math
                 \frac12\in
                 \underbrace{A^{(t)}+\cdots+A^{(t)}}_{s},
       \qquad A^{(t)}=\{a_1\cdots a_t:a_i\in A\}.                       \tag{4}
```

The expression in (4) has positive coefficients and its shape is independent of the prime. In fact a bound on the number of factors alone has the quantitative consequence $`H\ge(\ln2)/t`$ for all nontorsion units, provided the number $`s`$ of summands is fixed. More generally the same conclusion holds for $`s=p^{o(1)}`$ uniformly on the tested marks. To see this, lift the sum of products at a fixed unit. Its value $`z`$ is integral and satisfies $`|\sigma z|\le sB_\sigma^t`$. Hence $`2z-1`$ is nonzero with norm divisible by $`p`$, giving $`Q\le tS+d\ln(2s+1)`$. For a fixed unit, $`d`$ is fixed as $`p\to\infty`$ through its high-order reductions. This gives the asserted lower bound on $`H`$.

Conversely, if $`|A|\ge p^\delta`$ for fixed $`\delta>0`$, there are $`s,t`$ depending only on $`\delta`$ for which the sum in (4) is the whole field. Start with $`B=A`$, and while $`|B|\le\sqrt p`$ replace $`B`$ by the larger of $`B+B`$ and $`BB`$. The prime-field sum-product theorem gives $`\max(|B+B|,|BB|)\gg |B|^{6/5}`$ in this range. Thus $`O_\delta(1)`$ iterations suffice for $`|B|>\sqrt p`$. Glibichuk's product-set covering theorem then gives $`16BB=\mathbb F_p`$, where the coefficient denotes repeated addition. Distributivity expresses every resulting value as a bounded sum of bounded-length products from $`A`$. Every shorter product can be padded by ones and the sums by zeros, both in $`A`$. The high-order binary-support criterion now proves the forward implication. The uniform containment (4) at small support remains open. [Roche-Newton, Rudnev and Shkredov, sum-product theorem](https://arxiv.org/abs/1408.2432) · [Glibichuk, product-set covering theorem](https://arxiv.org/abs/0801.2021) · [High-order binary-support criterion](../../solved-conjectures/research/lehmer-mahler-measure/one-prescribed-sign-sequence-detects-all-slow-finite-power-sums.md)

For each fixed $`t\ge1`$ one can evaluate the worst growth exponent of the least allowable number $`K_t(p,x)`$ of positive summands in (4). On all primes, or after deleting any density-zero set,

```math
 \limsup_{p\to\infty}\ \max_{\mathop{\mathrm{ord}}_p(x)>\sqrt p}
      \frac{\ln K_t(p,x)}{\ln p}
    =\sup_{\alpha}\frac{(1-t\ln M(\alpha)/\ln2)_+}
                             {[\mathbb Q(\alpha):\mathbb Q]},             \tag{5}
```

with the supremum over nontorsion algebraic units. The lower bound is the same norm estimate $`Q\le tS+d\ln(2K_t+1)`$ at fixed units and their high-order reductions. For the upper bound let $`w=t(n-1)+1`$. Each power $`x^i`$, $`0\le i<w`$, is a product of $`t`$ members of $`A`$ by splitting $`i`$ into $`t`$ exponents in $`[0,n-1]`$. If the signed additive diameter on the first $`w`$ powers is $`D`$, the integer coefficient cube $`[-D,D]^w`$ covers the prime field. Translating it to $`[0,2D]^w`$ gives $`K_t\le 2wD`$.

Use the repository's formula for the limsup of $`\ln D/\ln p`$ at fixed width $`\lceil C\ln p\rceil`$ and orders at least $`(\log_2 p)^2`$. It is the supremum of $`(1-C\ln M(P))_+/\deg P`$ over all primitive irreducible noncyclotomic polynomials with nonzero constant term. The high-order marks here are among those tested. Since $`w=tQ/\ln2+O_t(1)`$, apply its upper bound for every fixed $`C<t/\ln2`$ and then let $`C\uparrow t/\ln2`$. The supremum is continuous there: near a positive $`C_*`$, only measures with log at most $`2/C_*`$ can contribute positive terms. At the limit nonunit polynomials have measure at least two, and therefore contribute zero as $`t\ge1`$. This proves (5). [Exact prime-cycle diameter exponent](../../solved-conjectures/research/lehmer-mahler-measure/a-single-rational-target-for-the-mahler-gap.md#the-worst-cost-exponent-at-a-prescribed-width)

Consequently $`K_t=p^{o(1)}`$ uniformly at high order precisely when every nontorsion unit has $`M(\alpha)\ge2^{1/t}`$, with equality allowed. The known degree-ten unit gives $`t\ge5`$ as a necessary condition. The question whether any finite $`t`$ achieves exponent zero is precisely the uniform gap. Equation (4) with a bounded number of summands is the stronger type of finite representation obtained above when the factor count may also be chosen.


## Distances inside the diagonal subgroup

The diagonal powers of the original multiplier exhibit short steps at one scale and diameter-order distances at another. Write $`Y=|A|`$ and suppose $`k\ge1`$ satisfies $`2^{1+\lfloor(n-1)/k\rfloor}>Y`$. Two distinct binary selections from $`1,x^k,x^{2k},\ldots`$ then agree. Strip the smallest exponent of their signed difference and normalize its sign. Dividing the resulting relation by $`x^k`$ expresses $`x^{-k}`$ as a signed sum of distinct original powers, so $`x^{-k}\in A-A`$. For $`k<n`$, $`x^k\in A`$. For $`v\in A-A`$ both $`U_v`$ and $`L_v=\left(\begin{smallmatrix}1&0\\v&1\end{smallmatrix}\right)`$ cost at most two steps, since $`g_a g_b^{-1}=U_{a-b}`$ and $`g_a^{-1}g_b=L_{a-b}`$. Now

```math
           D_u=U_u L_{-1/u} U_u J,\qquad J=g_0 .
```

This gives $`\ell_x(D_{x^k})\le7`$. In particular if $`\log_2 Y=o(n)`$ along a sequence, then for all $`j\ge1`$, splitting $`j`$ into blocks of size at most $`\lfloor(n-1)/\lceil\log_2Y\rceil\rfloor`$ gives $`\ell_x(D_{x^j})\ll 1+j\ln(Y)/n`$.

For a nontorsion unit put $`a=\max_\sigma(-\ln|\sigma\alpha|)>0`$ and $`b=\ln(1+1/(1-e^{-a}))`$. Whenever $`j\ge1`$, a complementary lower bound at every reducing prime is

```math
 \ell_x(D_{x^j})\ \ge
         \ \min\left\{2\frac{Q-jH-d\ln2}{S}-1,\,\frac{ja}{b}\right\}.        \tag{6}
```

Bisect a word of length $`m`$ and lift its halves to integral matrices $`F,G`$. If $`F\ne D_{\alpha^j}G^{-1}`$, at least one nonzero entry of their difference vanishes at the mark. In its row the multiplier is either $`\alpha^j`$ or $`\alpha^{-j}`$. Either choice has total positive conjugate logarithm $`jH`$ since $`\alpha`$ is a unit. Hence that entry has absolute norm at most $`2^d\exp(\lceil m/2\rceil S+jH)`$. Otherwise $`FG=D_{\alpha^j}`$ natively. At an embedding with $`|\sigma\alpha|=e^{-a}`$ every letter and its inverse have row-sum norm at most $`e^b`$. The lower right entry of the full product then gives $`e^{ja}\le e^{mb}`$. This proves (6).

Under $`H\to0`$ and $`d\ln(2n)=o(nH)`$, every integer $`b/(aH)\le j\le Q/(2H)`$ therefore gives $`\ell_x(D_{x^j})\asymp 1/H`$ uniformly at all reductions. The interval is nonempty eventually: $`H/d\le a\le H`$, $`d/H=o(n)`$, and $`b=O(\ln(2n))`$, so $`b/a=O(d\ln(2n)/H)=o(Q)`$. For a Salem source $`a=H`$, so its left endpoint is of order $`\ln(1/H)/H^2`$. Formula (6) gives distances to specified torus elements as well as the rational targets from (1). Uniformly bounded distance at all the qualifying high-order marks remains the unresolved assertion.

## First visits to small rationals by the positive continued fractions

On one density-one set of primes, along every sequence of nonzero marks with $`\ln Y=o(\ln p)`$ there is a single subalphabet $`A'\subset A`$ of size $`Y^{1-o(1)}`$ with the following property. If a positive word of length $`m\ge1`$ over $`A'`$ sends infinity to the reduction of a rational $`r/s`$ with $`s\ge1`$, $`p\nmid s`$, and $`|r/s|<3`$, then

```math
             m\ \ge\ \frac{\ln p-2\ln(|r|+s)}{\ln Y}-O(1).
```

This includes the projective targets zero and one. The subalphabet may simultaneously be taken to be one of the large native classes for which the positive endpoints have log count $`(1+o(1))\min(m\ln Y,\ln p)`$ at every length.

Indeed use the short-relation candidate and exterior class in the positive continued-fraction counting theorem. Along such slow sequences the chosen candidate has exactly $`Y`$ native digits reducing faithfully and a class of size $`Y^{1-o(1)}`$. At an exterior embedding every nonempty continued fraction over the class has modulus at least three. Such an embedding exists once the class has more than one digit. For the first column $`(u,v)`$ of the word, $`su-rv`$ is consequently nonzero as an algebraic integer. If the modular endpoint is $`r/s`$ then its norm is divisible by $`p`$, and its logarithm is at most $`d\ln(|r|+s)+mS`$. Include these exclusions in the band argument for (3), testing every candidate with at most $`T`$ digits and a chosen class of size at least two. There are at most $`T^m`$ positive words per candidate, and every other count is the same. Thus one replaces $`m\ln(2T)`$ by $`m\ln T`$ and obtains the displayed estimate simultaneously for every qualified candidate. Intersecting with the density-one set of the positive continued-fraction counting theorem allows its chosen class here. Full alphabets contain $`g_0`$ and $`g_1`$, which reach these two projective targets in one step. [Positive-word growth and the common exterior class](positive-continued-fraction-words-on-the-original-prime-subset-sums.md)

Every projective target, and in fact every determinant-one matrix, is reached at **every exact length** $`m\ge C\ln p/\ln Y`$ with these retained positive letters along the same slow sequences, for an absolute $`C`$. To prove this, take $`j=\lceil\ln p/\ln Y\rceil`$. The previous positive-word result gives $`p^{1-o(1)}`$ distinct endpoints from the retained class at this length by its collision estimate. Thus the set $`B`$ of exact length-$`j`$ positive matrices has at least $`p^{1/2}`$ elements eventually. It generates the whole group: if $`a,b`$ are distinct retained parameters, the two words with leading digits $`a,b`$ and a common suffix give $`U_{a-b}`$ as their quotient, and a pair with common prefix and final digits $`a,b`$ gives $`L_{a-b}`$. Multiples of that single nonzero parameter span the prime field, so these elementary groups generate. The same argument works at every exact positive length. The strengthened finite-field product theorem, for a generating set $`B`$ without a symmetry hypothesis, gives either $`|B^3|\ge |B|^{1+\delta}`$ or $`B^3=\mathrm{SL}_2(\mathbb F_p)`$, with absolute $`\delta>0`$. At each tripling the current set is an exact positive-length set and still generates. Since the group has fewer than $`p^3`$ elements, a bounded number of triplings suffices. After the first full exact length, appending one fixed letter preserves fullness at each subsequent length. Accordingly the first positive visit to any fixed reduced rational $`|r/s|<3`$ by the retained class has length of order $`\ln p/\ln Y`$, with the preceding explicit lower bound. [Helfgott, strengthened form after Theorem 1.1](https://arxiv.org/pdf/1303.0239#page=3)

For the entire original unshifted alphabet this also gives a quantitative statement: outside $`O_\epsilon(X^\epsilon)`$ dyadic primes, all nonzero multipliers simultaneously have full **positive** matrix coverage at every exact length $`m\ge C_\epsilon\ln p/\ln Y`$. In the cited positive-word estimate, when $`Y<X^\delta`$ the proof already finds $`\gg X^\eta`$ positive endpoints at $`j=\lceil2\ln X/\ln Y\rceil`$, with fixed $`\delta,\eta>0`$ depending on $`\epsilon`$. At larger $`Y`$ use the original letters at length one. The same positive product theorem completes the proof. The word count $`Y^m\ge |\mathrm{SL}_2(\mathbb F_p)|`$ is necessary for full exact-length coverage. [Quantitative positive endpoint count](positive-continued-fraction-words-on-the-original-prime-subset-sums.md#recovering-the-entire-growth-curve-at-the-original-offset)
