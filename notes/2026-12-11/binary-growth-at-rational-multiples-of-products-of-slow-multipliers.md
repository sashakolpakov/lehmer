# Binary growth at rational multiples of products of slow multipliers

Fix $`C>0`$ and sufficiently small fixed $`\delta>0`$. Call $`x\in\mathbb F_p^\times`$ slow if the sum of independent fair bits times the first $`\lfloor C\ln p\rfloor`$ powers of $`x`$, starting with one, has an atom of mass at least $`p^{-\delta}`$. This includes every multiplier whose sum has at most $`p^\delta`$ possible values. At a density-one set of primes, **every** solution of

```math
       y^s=c\prod_{i=1}^k x_i^{r_i},\qquad c\in\mathbb Q^\times
                        \setminus\{1,-1\},\quad s\ge1                     \tag{1}
```

with slow inputs has collision entropy $`(1-o(1))\ln p`$ at width $`n=\lfloor\log_2p\rfloor`$. In particular its binary sum has $`p^{1-o(1)}`$ distinct values. This is simultaneous in the inputs, which may coincide, at every multiplicative order. It holds for every fixed choice of the displayed parameters and also for the growing families specified below. For example, $`2x`$, $`2/x`$ and all cube roots of $`2xz`$ have this growth for arbitrary slow $`x,z`$. One may take $`k=o(\ln\ln p)`$.

The rational factor in (1) matters. Without it, $`x=y=1`$ would qualify at every sufficiently large prime, and the output support would be at most $`n+1`$. The following estimates concern a rational number that has a nonzero valuation at some finite prime. They do not count the slow multipliers on a single algebraic unit's own division line.

## A finite inequality for arbitrary binary supports

Write $`b_{j,p}(x)`$ for the probability that two independent fair binary words of width $`j`$ have the same sum at $`x`$ and are different as words. The full collision probability is $`b_{j,p}(x)+2^{-j}`$. Take $`c=a/b`$ in lowest terms with $`b>0`$, $`|a|\ne b`$ and $`a\ne0`$. Set $`h_c=\ln(|a|+b)`$. Let $`e_1,\ldots,e_t`$ be integers, $`n_i\ge2`$ and $`D_i=n_i-1`$. Then

```math
 \sum_{p\nmid ab}\ln p
    \sum_{\substack{z_1,\ldots,z_t\in\mathbb F_p^\times
                   \\ \prod_i z_i^{e_i}=a/b}}
      \prod_i b_{n_i,p}(z_i)
 \le h_c\prod_iD_i+
       \frac12\sum_i |e_i|\ln n_i\prod_{j\ne i}D_j .                      \tag{2}
```

For each variable draw an independent pair of binary words. If any pair is identical, discard the draw. Otherwise subtract those words, remove the initial monomial and fix the leading sign. The resulting monic integral polynomial $`P_i`$ has constant coefficient $`\pm1`$, degree $`d_i\le D_i`$, and $`\ln M(P_i)\le(\ln n_i)/2`$ by Jensen and Parseval. A constant $`P_i`$ gives no solutions.

On the free integral module $`A=\bigotimes_i\mathbb Z[T_i]/(P_i)`$ of rank $`D=\prod_i d_i`$, take the determinant of multiplication by $`b\prod_iT_i^{e_i}-a`$. Negative exponents are integral since each $`T_i`$ is a unit. Over the complex numbers this determinant is the product of its values at all tuples of roots, counted with multiplicity, by triangularizing each companion matrix. Each product of roots is an algebraic unit. Its equality to the rational nonunit $`a/b`$ is impossible, so the determinant is a nonzero integer. The logarithm of its absolute value is at most

```math
      D h_c+\sum_i |e_i|\ln M(P_i)\prod_{j\ne i}d_j.                     \tag{3}
```

Indeed each factor is bounded by $`(|a|+b)\prod_i\max(1,|\alpha_i^{e_i}|)`$. For a unit polynomial the sums of the positive and negative log moduli are equal in absolute value, allowing either sign of $`e_i`$.

At each prime the distinct residue tuples supply independent evaluation functionals on $`A/pA`$ by interpolation in each variable. All functionals from tuples satisfying the multiplicative equation kill the displayed multiplication map. Thus $`p`$ to the power of their count divides its determinant, by integral Smith normal form. Summing over primes and averaging (3) proves (2).

For example, take $`c=2`$, the exponents $`(-1,1)`$ and equal widths $`n=\lfloor\log_2p\rfloor`$. For any fixed $`\epsilon>0`$, the total number of pairs $`(p,x)`$ in $`X<p\le2X`$ satisfying
$`K_n(x)K_n(2x)\le p^{1-\epsilon}`$ is $`O_\epsilon(X^{1-\epsilon}\ln X)`$. Here $`K_n`$ denotes binary support size. Indeed each individual support is then below $`2^{n-1}`$ for large $`X`$, and $`b_{n,p}(x)\ge1/K_n(x)-2^{-n}\ge1/(2K_n(x))`$. Apply (2) separately at the bounded number of widths. This estimate uses only binary words and the integer determinant.

## Slow input at a fixed positive rate

In a dyad $`X<p\le2X`$ put $`Q=\ln X`$. The every-prime lift and small-measure count provide a single catalogue of $`N`$ monic integral unit polynomials whose reductions cover all slow multipliers. Its degrees are at most $`D_0=O_C(Q^2)`$, all log measures are at most one, and for sufficiently small fixed $`\delta`$,

```math
 \ln N\ll_C
     \delta^2\sqrt{\frac{\ln\ln(1/\delta)}{\ln(1/\delta)}}
                   \frac{Q}{\ln Q}                                        \tag{4}
```

once $`X`$ is sufficiently large depending on $`C,\delta`$. Indeed the high-order lift has degree $`O_C(\delta Q/F(\ln(1/\delta)))`$, where $`F(v)=v^{3/2}/\sqrt{\ln v}`$, and log measure $`O_C(\delta)`$. Counting **all** such integer polynomials gives (4) uniformly over the dyad. For order below $`(\log_2p)^2`$ add the polynomials $`\Phi_j`$ through $`j\le(\log_2(2X))^2`$. This adds $`O(Q^2)`$ candidates of degree $`O(Q^2)`$ and log measure zero. [Height-sensitive count and every-prime lift](https://github.com/1337isnot1337/solved-conjectures/blob/b3e0248d9591a89de7f98f73cc4acd76ba0ba5b1/research/lehmer-mahler-measure/counting-polynomials-of-small-log-mahler-measure.md#consequence-for-the-number-of-slow-multipliers)

Prescribe a nonempty finite list of patterns $`(c,s,r_1,\ldots,r_j)`$ on this dyad, with $`j\le k`$, $`s\ge1`$, integral $`r_i`$, $`p\nmid ab`$ when using $`c=a/b`$, and $`|a|\ne b`$. Let $`T`$ count the patterns and let $`U`$ bound $`1+h_c+s+\sum_i|r_i|`$ for every pattern. Write $`Y_p`$ for all their outputs (1) on slow inputs. For $`m\le 2\log_2(2X)`$, fixed across the dyad, one has

```math
       \sum_{X\lt p\le2X}\ \sum_{y\in Y_p} b_{m,p}(y)
            \ll T U (N D_0)^k\ln(2Q).                                    \tag{5}
```

Choose all input polynomials from the catalogue, keep them fixed, and draw just the last difference polynomial, for the output at width $`m`$. Use the exponents $`(-r_1,\ldots,-r_j,s)`$ in (3). An ordered tuple of catalogue roots covers every output together with some inputs. Its contribution summed over primes is bounded by the log determinant divided by $`Q`$. Formula (3), the input log-measure bound one, and the output degree and log measure bounds $`m-1,(\ln m)/2`$ give $`O(U D_0^j\ln(2Q))`$ per ordered choice. Summing these counts can overcount an output but cannot discard it. The same argument works when some inputs are equal. If $`Y_p`$ is empty, its contribution is zero.

At all but $`O(X/Q^2)`$ primes the maximum $`b_{n,p}(y)`$ on $`Y_p`$ is at most $`X^{-1}Q^2`$ times the right side of (5), up to an absolute constant. Use Markov at the bounded number of relevant values of $`n`$. Since $`2^{-n}<2/p`$, this proves the stated collision entropy whenever

```math
          k=o(\ln Q),\qquad \ln(TU)=o(Q).
```

These conditions refer to the prescribed dyadic lists. The choices of pattern, individual input residues and output root within those lists may be made after seeing the prime. Each prescribed sequence of lists has a density-one set of primes for the assertion. One can also choose lists growing sufficiently slowly to cover every fixed pattern on a single such set. For fixed $`k`$ and $`TU=\exp(o(Q/\ln Q))`$, the loss in collision entropy from $`\ln p`$ is at most $`O_C(k\delta^2\sqrt{\ln\ln(1/\delta)/\ln(1/\delta)}\,Q/\ln Q)+o(Q/\ln Q)`$ at the same primes. More generally each $`y\in Y_p`$ has at least the reciprocal of its collision probability in distinct binary sums. This provides an upper bound on joint slow events while allowing the original slow set itself to be large.

If the output is also required to be slow at a sufficiently small fixed exponent $`\delta'`$ and a fixed logarithmic width $`C'\ln p`$, there is a sharper count. Use its catalogue of size $`N'`$ and degree bound $`D'_0`$ in the last slot, with log measures at most one. Formula (3) now bounds the number of ordered incidences $`(p,x_1,\ldots,x_j,y)`$, summed over all the patterns and restricted to those slow inputs and outputs, by

```math
          \frac{T U}{Q} (ND_0)^k N'D'_0 .                                 \tag{6}
```

The bound follows for the tuples themselves because distinct residue tuples at a fixed prime give independent evaluations. For $`k=o(\ln Q)`$ and $`\ln(TU)=o(Q)`$ the total is $`X^{o(1)}`$ across the entire dyad. For fixed parameters and one pattern it is at most $`\exp(O_{C,C'}((kA(\delta)+A(\delta'))Q/\ln Q))`$, with $`A(t)=t^2\sqrt{\ln\ln(1/t)/\ln(1/t)}`$, by (4). Thus even the joint count with independently chosen slow inputs has subpolynomial total, without averaging the signs of its individual contributions.

There is also exact dissociation below the ternary word threshold. Fix $`0<\eta<1`$ and $`m=\lfloor(1-\eta)\log_3 X\rfloor`$. Under the same growing-list conditions, outside $`X^{1-\eta+o(1)}`$ primes in the dyad, all $`2^m`$ binary sums are distinct at every output. Check all $`3^m-1`$ nonzero signed differences in place of the random output polynomial. Each determinant contributes $`O(U D_0^k\ln(2Q))`$ primes by (3). Their union has the asserted size. Taking a sufficiently slowly decreasing $`\eta`$ yields this conclusion to width $`(1-o(1))\log_3p`$ on a density-one set.

The earlier projective estimate controls two random word differences for Möbius maps that separate their complex root sets. The present nonvanishing uses the finite-prime valuation of the rational factor and applies to products of independent inputs and their power preimages. [Projective collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/slow-binary-multipliers-on-a-projective-expander.md#separation-over-the-complex-numbers)
