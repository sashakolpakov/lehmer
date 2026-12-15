# A degree cutoff from counts at half the degree

An upper bound on the increase in one integer count when its index doubles would give a finite stopping rule for the unrestricted Gram determinant problem. The argument allows an error growing faster than any polynomial factor. The estimate on this increase is open. The coefficient estimate used to start the induction holds unconditionally and recovers even determinant margins tending to zero with relative error tending to zero.

## The degree coefficients

At degree $`d=2n\ge8`$ use all monic irreducible reciprocal noncyclotomic integer polynomials $`P`$ with coefficient magnitudes at most $`2^{d+1}`$ and with no root-of-unity quotient of distinct roots. Write $`\Delta_k(P)`$ for the Gram determinant of the coefficient vectors of $`P,XP,\ldots,X^{k-1}P`$, and set

~~~math
 R(P)=\frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)},\qquad
 B_n=\max\!\left(1,\sum_{\deg P=2n}\left\lfloor(2/R(P))^{2n}\right\rfloor\right),
 \qquad U(z)=\sum_{n\ge1}B_n(z/4)^n .
~~~

Use $`B_n=1`$ on empty lists and below degree eight. The floor counts positive integers, so all coefficients before normalization can be computed by integer comparisons. The known first values with $`B_n>1`$ are $`B_4=8`$, $`B_5=112`$ and $`B_6=134`$. Every listed $`P`$ has $`R(P)\ge M(P)^2>1`$. Write $`s_d`$ for the minimum of $`\log 2`$ and all $`\log R(P)`$ at degree $`d`$. [Exact degree counts](an-ordinary-degree-recurrence-would-give-a-finite-determinant-search.md) · [Gram estimate and reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Uniformly through even degrees tending to infinity,

~~~math
 -\frac1{2n}\log(B_n/4^n)
   =s_{2n}\left(1+O\!\left(\frac{\log\log n}{\log n}\right)\right).       \tag{1}
~~~

In particular the radius of $`U`$ is exactly $`\exp(2\liminf s_{2n})`$. A radius greater than one would give the uniform gap. The coefficients also recover the least log Mahler measure itself, with the same relative error. In fact, if $`h_d`$ is the least such value on the degree list, capped at $`(\log2)/2`$ and set equal to the cap on an empty list, the finite Gram comparison gives $`2h_d\le s_d\le 2h_d+O(\log d/d)`$. This additive error is negligible compared with $`h_d\log\log d/\log d`$ by Voutier's bound. [Finite Gram comparison](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Formula (1) gives the unconditional estimate, with $`L(x)=(\log\log x/\log x)^3`$,

~~~math
          \log(B_n/4^n)\le -(9-o(1))\,n L(n).                              \tag{2}
~~~

Here is the counting detail behind the relative error. Fix the measure cap $`M_0=\sqrt2`$. For $`1/(\log d)^3\le t\le\log M_0`$, let $`N_d(t)`$ count the eligible degree-$`d`$ polynomials with $`\log M(P)\le t`$. The squarefree polynomial encoding at the fixed cap uses a circle of radius $`\exp(\log d/(8d))`$. At most $`r\le 8dt/\log d`$ roots lie outside it. For each $`r`$, the logarithm of the number of possible descriptions before rounding the traces is $`O((r+1)\log(Cd/(r+1)))`$. The logarithm of the number of rounded descriptions in each such class is $`O(d^{11/16}\sqrt{\log d})`$, with constants depending only on $`M_0`$. The descriptions distinguish the polynomials. These are the bounds (5)–(7) of the encoding, applied at the fixed cap so that the constants are uniform in $`t`$. [Exterior roots and the rounded trace count](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#newtons-identities-separate-the-polynomials)

Increasing $`C`$ makes the first bound increasing throughout the required range of $`r`$. Substitution of its upper bound gives $`O(dt\log\log d/\log d)`$, since $`\log(C\log d/t)=O(\log\log d)`$. The rounded descriptions and the $`O(\log d)`$ cost of specifying $`r`$ fit inside the same estimate even at the smallest $`t`$. Thus

~~~math
       \log\max(1,N_d(t))=O\!\left(dt\frac{\log\log d}{\log d}\right).
~~~

By Voutier's lower bound, $`s_d/2\ge1/(\log d)^3`$ for all sufficiently large $`d`$. For $`s_d\le u\le\log 2`$, the number of contributors with $`\log R(P)\le u`$ is bounded by $`N_d(u/2)\le e^{\eta_d d u}`$, for $`\eta_d=O(\log\log d/\log d)`$. Beyond $`\log2`$, keep the contributors fixed at that endpoint. Below $`s_d`$ there are none. Each contributor has weight $`R(P)^{-d}=\int_{\log R(P)}^\infty d\,\exp(-d u)\,\mathrm du`$. Summing this identity integrates the counting function. The floor gives at least half this contribution at a minimizer when $`s_d<\log2`$, and $`B_n\ge1`$ handles the cap. Consequently

~~~math
 \tfrac12 e^{-d s_d}\le B_n/4^n
       \le 2^{-d}+\frac{e^{-(1-\eta_d)d s_d}}{1-\eta_d}.
~~~

Since $`ds_d\gg d/(\log d)^3`$, these inequalities prove (1). Louboutin's asymptotic lower bound for $`\log M(P)`$ is $`(9/4-o(1))L(d)`$. Combining it with $`\log R(P)\ge2\log M(P)`$ gives (2). [Voutier, Theorem](https://arxiv.org/abs/1211.3110) · [Louboutin's asymptotic as stated by Waldschmidt](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/dalag.pdf#page=109)

## An integer stopping rule

Let $`J_n=\lceil\log_2 n\rceil`$. It would suffice to prove the following inequality for some integers $`C\ge1`$, $`n_0\ge4`$ and all $`n\ge n_0`$.

~~~math
 B_n^{J_n^4}
 \le 2^{Cn}\big(B_{\lfloor n/2\rfloor}B_{\lceil n/2\rceil}\big)^{J_n^4}.   \tag{3}
~~~

Given $`C,n_0`$, the following procedure terminates. Choose $`K=\lceil C/3\rceil`$. Try successive powers of two $`N\ge n_0`$ until for every $`N\le n<2N`$,

~~~math
                       B_n/4^n\le 2^{-2Kn/J_n^3}.                         \tag{4}
~~~

These are exact integer comparisons after taking powers. Bound (2) guarantees success for every fixed $`K`$, since $`J_n^3L(n)\to\infty`$. Put $`\gamma=\min(1,K/J_{2N}^3)>0`$. Throughout the checked block one has $`B_n/4^n\le 2^{-\gamma n-Kn/J_n^3}`$. For $`n\ge2N`$ both child indices are at least $`N`$ and their $`J`$ values are at most $`J_n-1`$. The exponents from the two children absorb the allowed error in (3), since

~~~math
              K\big((J-1)^{-3}-J^{-3}\big)\ge 3K/J^4\ge C/J^4 .
~~~

Induction gives $`B_n/4^n\le2^{-\gamma n}`$ for every $`n\ge N`$. For $`R(P)\le2`$ its floor contribution gives $`R(P)^{-2n}/2\le B_n/4^n`$. Hence **at every degree $`2n`$ with $`n\ge \max(N,\lceil 2/\gamma\rceil)`$ the ratio is at least $`2^{\gamma/4}>1`$**. Ratios above two already pass. The remaining bounded degrees have finite coefficient lists, and their individual ratios exceed one. This is a computable last degree once (3) and its onset are supplied.

## Which polynomials need the comparison

There is an unconditional way to remove degrees from the comparison for an individual polynomial. Let $`\alpha`$ be an admissible root, $`K=\mathbb Q(\alpha)`$ and $`E`$ any proper subfield of $`K`$. If $`\beta=N_{K/E}(\alpha)`$ is nontorsion, then

~~~math
             [\mathbb Q(\beta):\mathbb Q]\le d/2,
             \qquad 0<\log M(\beta)\le\log M(\alpha).
~~~

Indeed the embeddings of $`K`$ split into blocks according to their restriction to $`E`$. The positive part of the log modulus of each block product is at most the sum of the positive parts in that block. Summing counts the conjugates of $`\beta`$ with multiplicity $`[E:\mathbb Q(\beta)]`$. The degree inequality follows from $`[K:E]\ge2`$.

In particular any second involution $`\sigma`$ of $`K`$, distinct from $`\iota:\alpha\mapsto\alpha^{-1}`$, gives such a descent with $`E=K^\sigma`$. If $`\alpha\sigma(\alpha)`$ were torsion, the two conjugates $`\sigma(\alpha)`$ and $`\alpha^{-1}`$ would have torsion quotient. Admissibility forces equality, and an automorphism of $`K`$ is determined by its value on $`\alpha`$. The involution $`\iota`$ itself has relative norm one.

Thus one can use in (3) **only the polynomials whose root has torsion norm to every proper subfield**. This restriction is decidable at each finite degree, for instance from the subgroup lattice of the splitting field and the usual cyclotomic test. The coefficient estimates and the induction apply verbatim to the restricted list with its own counts and minima. To verify that it suffices, start at any admissible root of measure below $`6/5`$. Whenever a nontorsion norm exists, pass to it. Its polynomial is reciprocal in this measure range. If it has a torsion quotient of distinct roots, collapse each torsion class to its product, preserving the measure. The degree decreases by at least a factor of two at each norm step, so the process reaches the restricted list or bounded degree. [Small degrees, reciprocity and collapsing torsion classes](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

A tail bound $`R\ge T>1`$ on the restricted list gives an effective measure bound there. Beyond a computable degree the finite Gram error in $`\log R-2\log M`$ is less than $`(\log T)/2`$ for $`M\le6/5`$, giving $`M\ge T^{1/4}`$. The lower degrees have a positive effective gap by Voutier. Every descent preserves or decreases measure, so the minimum of $`T^{1/4}`$, $`6/5`$ and the bounded-degree lower bound propagates back to every input.

This restriction retains every admissible Salem root. In the embedding with $`\alpha>1`$, the block defining $`N_{K/E}(\alpha)`$ contains $`\alpha`$, and the product is real. If the block omits $`\alpha^{-1}`$, every other member has modulus one. The product must then be $`\pm\alpha`$, impossible in a proper subfield. Thus the block contains $`\alpha^{-1}`$ and its real product is $`\pm1`$.

## How much growth a failure would force

In fact a larger error is admissible. Write $`a=\lfloor n/2\rfloor`$, $`b=\lceil n/2\rceil`$ and $`\log^+x=\max(0,\log x)`$. If the uniform determinant gap fails, then

~~~math
 \limsup_{n\to\infty}
 \frac{(\log n)^4}{n(\log\log n)^3}
             \log^+\!\frac{B_n}{B_a B_b}\ \ge\ 27\log 2 .                  \tag{5}
~~~

Indeed, put $`F(x)=xL(x)`$. Differentiation, or expansion at $`\log(n/2)=\log n-\log2`$, gives

~~~math
 F(a)+F(b)-F(n)=(3\log2+o(1))\frac{n(\log\log n)^3}{(\log n)^4}.
~~~

Rounding the two indices changes the left side by $`O(1)`$ since $`F'`$ is bounded at large $`x`$. If the upper limit in (5) were smaller than $`27\log2`$, one could choose $`0<\kappa<9`$ so that eventually $`\log(B_n/(B_aB_b))\le\kappa[F(a)+F(b)-F(n)]`$. By (2), on a sufficiently large finite block $`N\le n<2N`$, some $`g>0`$ has $`\log(B_n/4^n)\le-gn-\kappa F(n)`$. The same inequality propagates to all $`n\ge N`$ by addition at the two child indices. The floor estimate then gives a positive uniform gap.

The scale and the constant in this last summation argument are sharp given only (2). The abstract integer sequence $`\max(1,\lfloor4^n e^{-9F(n)}\rfloor)`$ has normalized radius one and gives equality in (5), as follows from the same expansion and an exponentially small rounding error. Its initial values can be freely replaced by the actual counts on any finite list. This example says precisely what the arithmetic still has to supply. Neither (3) nor a strict upper bound below (5) has been proved for the actual $`B_n`$.
