# The logarithmic correction to the largest exception count

## Conjugates on the unit circle

Use the two [exception counts](a-uniform-error-for-the-number-of-exceptions-in-one-coset.md#the-finite-bound) $`N_n(\tau)`$ based on spacing or support. Their common leading term is $`\sqrt n\, C(\tau)`$. The second term below is the same for both as well.

Consider a family $F$ of reciprocal nontorsion units attaining the [limit formula (2)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles), all with the same $m$-th power. Write

~~~math
       J=|F|,\qquad D=\max_{z\in F}\deg z,\qquad H=\max_{z\in F}\ln M(z),
       \qquad \delta=\frac{\#\{z'\text{ conjugate to }z:|z'|=1\}}{\deg z}.
~~~

Here $\delta$ is the same for every $z\in F$. Taking a positive power leaves this fraction invariant since all conjugates of the power have the same number of preimages among the conjugates of the original element. Absolute logarithmic height is also constant across $F$, so $D$ and $H$ are achieved together.

**Theorem.** For fixed $\tau\in[0,0.17]$ with $C(\tau)>0$, put

~~~math
  \delta_*(\tau)=
      \min_{\text{attaining }(m,F)}
        \begin{cases}
           0,&2(\tau-H)/D>1/m,
           \\ \delta,&2(\tau-H)/D\le 1/m .
        \end{cases}
~~~

Then

~~~math
     \boxed{\displaystyle
        N_n(\tau)= C(\tau)\sqrt n
              -\tfrac12 C(\tau)\delta_*(\tau)\ln n+O_\tau(1).}        \tag{1}
~~~

In particular the two counts differ by a bounded number at each such threshold. If $C(\tau)=0$, both counts vanish eventually by [finite domination](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#all-the-exceptions-in-one-coset-lift-together).

We also give the changing-threshold version. For fixed $\epsilon>0$ and all $\tau$ with $C(\tau)\ge\epsilon$, a fixed finite list of families gives

~~~math
 \boxed{\displaystyle
 N_n(\tau)=\max_{m,F}
    J\min\left\{\frac{\sqrt n}{m},
     \frac{2n(\tau-H)_+}{D(\sqrt n+\frac12\delta\ln n)}\right\}
                                      +O_\epsilon(1).}                \tag{2}
~~~

This handles ties and transitions within $O((\ln n)/\sqrt n)$ of a change of maximizer. In both statements one may require a coset of squares with common power of order above $\sqrt p\exp(-(\ln n)^2)$ and omit up to $2^n\exp(-(\ln n)^2)$ primes in advance.

## A large alphabet at a fixed unit

Take a fixed algebraic unit $z$ of degree $d$ with log measure $`H_z`$. Write $\nu$ for its number of conjugates on the unit circle. For $\ell\ge d$ and all sufficiently large integers $B$ we have

~~~math
      \ln\left|\sum_{j=0}^{\ell-1}\{0,\ldots,B\}z^j\right|
           = d\ln B+\ell H_z+\nu\ln\ell+O_z(1).                       \tag{3}
~~~

Here is a direct proof. Work with the lattice $\mathbb Z[z]$ in its real embedding space, one plane per conjugate pair. The continuous centered unit cube of coefficient vectors maps to a zonotope $`Z_\ell`$. It lies between two homothetic boxes with real half lengths and complex radii

~~~math
                 S_\sigma=\sum_{j=0}^{\ell-1}|\sigma z|^j
~~~

times fixed positive constants depending only on $z$. The upper bound is immediate. For the other inclusion use real linear functionals written as $`\sum_\sigma c_\sigma v_\sigma`$ on the full list of coordinates, with conjugate coefficients on conjugate pairs. Their support functions on the zonotope are

~~~math
                  \tfrac12\sum_{j=0}^{\ell-1}
                              \left|\sum_\sigma c_\sigma(\sigma z)^j\right|.
~~~

Inverting the fixed Vandermonde matrix on each block of $d$ consecutive indices starting at $j$ bounds $`\sum_\sigma |c_\sigma||\sigma z|^j`$ by a constant times the sum of absolute values on that block. All $d$ terms per embedding on that block are within fixed factors of the first. Summing over all full blocks, overlapping if necessary, covers all positions with multiplicity at most $d$. This proves the lower support bound. Hence $`\ln\mathop{\mathrm{vol}} Z_\ell=\ell H_z+\nu\ln\ell+O_z(1)`$, counting the two real dimensions for each complex coordinate.

The image of the continuous digit cube $[0,B]^\ell$ is a translate of $`B Z_\ell`$. Every lattice point of the image of $[c,B-c]^\ell$ has an integral lift in the full cube when $c$ is the coefficient one-norm of the minimal polynomial of $z$. Indeed start with any integral preimage, available by the power basis. The difference from the continuous preimage is a real combination of shifts of the minimal polynomial, by division. Subtract those shifts with coefficients rounded to the nearest integers. The remaining coordinate error is at most $c/2$. The boxes above contain a ball of fixed positive radius before scaling. Tiling with a fixed fundamental cell therefore bounds the counts above and below by constant multiples of $`B^d\mathop{\mathrm{vol}}Z_\ell`$ for large $B$, uniformly in $\ell$. This proves (3).

## Splitting the positions of a radical

Let $y^r=z$ with $z$ fixed and reciprocal, $r\asymp\sqrt n$ and $R=\lceil e^{\sqrt n}\rceil$. For $B=R$ or $2R$ put

~~~math
             U_B(y)=\sum_{i=1}^n\{0,\ldots,B\}(y^i-y^{-i}).
~~~

Then

~~~math
     \ln|U_B(y)|\le
            nH_z+\frac{rd}{2}\sqrt n+
                    \frac{r\nu}{4}\ln n+O_z(\sqrt n) .                \tag{4}
~~~

Equality up to this error holds when $[\mathbb Q(y):\mathbb Q(z)]=r$. Constants may also depend on the comparison constants in $r\asymp\sqrt n$.

For $`0<j<r/2`$ pair positions congruent to $j$ and $r-j$ modulo $r$. Write $`a_j`$ for the number in the first class and $`a_{r-j}`$ for the number in the other. In the expression in powers $1,y,\ldots,y^{r-1}$ the coefficient of $y^j$ is

~~~math
              c_j=\sum_{h=0}^{a_j-1} u_h z^h
                      -\sum_{h=0}^{a_{r-j}-1} v_h z^{-1-h}
~~~

with independent digits in $[0,B]$. The other coefficient is $`-z^{-1}\iota(c_j)`$, where $\iota(z)=z^{-1}$. Multiplication by $`z^{a_{r-j}}`$ and a translation turn the first coefficient set into an ordinary digit list of length $`a_j+a_{r-j}`$. All pairs use disjoint digits. They therefore contribute a product of counts as an upper bound, with exact multiplication under the stated degree equality.

The classes zero and, for even $r$, $r/2$ each contribute at most $`\exp(O_z(\sqrt n))`$ possibilities. Each uses $O(n/r)$ consecutive digits at the fixed unit and its reversal, determined by the ordinary reading at $z$. Now sum (3) over the pairs. There are $r/2+O(1)$ pairs, their total length is $n-O(n/r)$, and each has log length $\tfrac12\ln n+O(1)$. This proves (4). Also $`U_R(y)-U_R(y)`$ is a translate of $`U_{2R}(y)`$.

## The uniform expansion away from zero

Use the [finite cutoff](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#an-explicit-finite-approximation) for compressed scores at least $\epsilon/4$ on $[0,0.17]$. It gives finitely many families independent of $\tau$. Repeated removal of common radicals preserves or improves the score. More precisely, if the net power removed is $r$, the original exponent becomes $m$ after division by $r$, degrees are divided by $r$, log measures and fractions on the circle stay unchanged, and the size decreases by at most a factor $r$. Therefore this compression preserves or improves the expression maximized in (2) as well. Allow all fully compressed families that reach score $\epsilon/4$ somewhere in the interval.

For the lower bound take a family maximizing the finite expression in (2). Uniformly over the finite list the expression divided by $\sqrt n$ differs from the leading score by $`O_\epsilon((\ln n)/\sqrt n)`$. Thus the maximum is at least $\epsilon\sqrt n/2$ eventually. Write $`r_*`$ for the minimum in (2) for the chosen family, without $J$, and use the largest odd integer $`r\le r_*-A_0`$ for a sufficiently large fixed $`A_0`$. Then $`r\asymp_\epsilon\sqrt n`$ and $mr\le\sqrt n$. For every $r$-th root $y$ of every $z\in F$, (4) gives

~~~math
       \ln|U_{2R}(y)|\le nH+
           \frac{rD}{2}\left(\sqrt n+\frac\delta2\ln n\right)
                  +O_\epsilon(\sqrt n)\le\tau n-\sqrt n
~~~

by increasing $`A_0`$. As in the [odd radical count](a-uniform-error-for-the-number-of-exceptions-in-one-coset.md#odd-radicals-over-a-moving-field), there are at least $`X/n^{O_\epsilon(1)}`$ primes with the full coset of size $mr$ consisting of squares, where $X=2^n$. The initial discards and the high order restriction cost a negligible fraction, by [removing the norms of the short powers of the common value](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#producing-many-exceptions-at-the-same-prime). These fields are fixed before taking the radical and cyclotomic extensions, with only finitely many choices.

The minimal polynomial of $y$ is reciprocal because its log measure is at most $`H<\tau\le0.17`$ by the [unit-disc bound](inverse-moments-of-the-ordered-coset-exceptions.md#why-the-singular-weights-are-allowed). The nonzero integer targets of modulus at most $Xe^{-\tau n}$ therefore differ from every algebraic signed reading. The same norm exclusion as in [the uniform bound](a-uniform-error-for-the-number-of-exceptions-in-one-coset.md#fitting-the-number-of-roots-to-a-given-length), using the bound for $`U_{2R}`$, costs at most $`Xe^{-\sqrt n} n^{O_\epsilon(1)}`$ primes. Consequently all $rJ$ reductions can be made exceptional at once for the spacing test, establishing the lower estimate in (2) with bounded rounding error.

For the upper bound take a coset attaining the weak count. Its number of exceptions is at least $\epsilon\sqrt n/3$ eventually by the lower bound. [Lift those residues at one prime](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#all-the-exceptions-in-one-coset-lift-together) and repeatedly compress. The final family has leading score at least $\epsilon/4$ by the finite domination argument applied to this single coset. Thus it belongs to the same list. With $r$ the net power removed, the original coset size is $mr$ and $`r\asymp_\epsilon\sqrt n`$ because $`N_n(\tau)\le rJ`$ for this weak maximum and $J$ is bounded.

For each compressed member $z$ there was an original lift $y$ with $y^r=z$, of degree $r\deg z$ and log measure $`H_z`$. Thus (4) holds with equality to the stated error. Reduction of $`U_R(y)`$ is injective. Indeed a nonzero difference has log absolute norm at most

~~~math
                     2nH_z+r(\deg z)\ln(2nR)
                      \le 2\tau n+O(\sqrt n\ln n)<\ln p
~~~

by the [initial lift estimate (3)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#all-the-exceptions-in-one-coset-lift-together). Apply (4) to a member of degree $D$ to get

~~~math
         nH+\frac{rD}{2}\left(\sqrt n+\frac\delta2\ln n\right)
                                   \le\tau n+O_\epsilon(\sqrt n).
~~~

Together with $mr\le\sqrt n$ and the bound $rJ$ on the number of exceptions, this gives the upper bound in (2).

At fixed $\tau$ only leading maximizers in the finite list survive for large $n$. For each such candidate the strict cap case contributes $C(\tau)\sqrt n$. Otherwise expansion of the second term in the minimum gives $C(\tau)(\sqrt n-\tfrac12\delta\ln n)+o(1)$, including at equality of the two leading terms. Maximization selects the smallest penalty. Since compression increases the finite expression as well as the leading one, extending this minimum to all leading maximizers leaves it unchanged. This proves (1).

For instance, at a positive threshold where no cap is strictly active, a zero logarithmic correction is equivalent to having a maximizing family with no conjugate on the unit circle. A positive correction rules out all such maximizing families. These alternatives concern the attaining families only. They do not decide whether $C$ vanishes at some positive threshold.
