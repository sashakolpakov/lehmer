# Recovering the first rank drop from a short Abel average

## An exact integer from widths below the bit length

At an $n$-bit prime $p$ take $x$ of order at least $n$. Let $`R_m`$ be the nullity over $`\mathbb F_p`$ of the matrix of all rows

```math
          c\in\{-1,0,1\}^m,\qquad \sum_{i=0}^{m-1} c_i x^i=0 .
```

Put $`v=\lfloor\log_2\log_2 n\rfloor`$. Consider the [last complete block before the first drop](../2026-12-21/the-integer-part-of-the-last-constant-nullity-length.md#the-finite-statistic),

```math
    b_n=\max\big(\{300\}\cup
       \{ k\ge1:\ R_{kn}=R_v\lt v\text{ for some }p,x\}\big)
```

with $k$ integral. Once $`R_v<v`$, shifting a nonzero signed relation shows $`R_m`$ cannot increase for $m\ge v$. This maximum is over **all** primes of the given bit length.

Here is a second calculation. Use only widths at most $L$ with

```math
     Y=\exp((\ln n)^{4/5}),\qquad
                      L=\lceil Y(\ln n)^4\rceil=n^{o(1)} .
```

Put $w=\lceil\ln n\rceil$. At each prime use all eligible pairs

```math
        R_w=R_v\lt v,\quad \mathop{\mathrm{ord}}_p(x)\ge n,\quad
        q\text{ prime},\quad q\mid p-1,\qquad
        Y\le\ell=\ln q\le 2Y .
```

For each coset $C$ of $`(\mathbb F_p^\times)^q`$ let $`t_C`$ be the first width $m$ at which it meets $`\sum_{i=0}^{m-1}\{0,x^i\}`$, capped at $L$. Give a coset missed throughout the calculation the value $L$ as well. Form

```math
       A_L=\frac1q\sum_C e^{-t_C/\ell},\qquad
       T_L=\max_C t_C .
```

Equivalently $`A_L`$ is the Abel average of the fractions of cosets hit, using $r=e^{-1/\ell}$ and setting the fraction equal to one from $L$ on.

At each prime take the maxima of $`-\ln A_L`$ and $`T_L/\ell`$ separately over eligible pairs, using zero for empty maxima. For each statistic take the $`\lceil\pi_n/n\rceil`$-th largest value among the $`\pi_n`$ primes, giving $`U'_n,V'_n`$ respectively.

**Theorem.** For every sufficiently large $n$,

```math
 \boxed{\displaystyle
 b_n=\max(300,\lfloor(\ln2)U'_n\rfloor)
    =\max(300,\lfloor(\ln2)V'_n\rfloor).}                             \tag{1}
```

Thus an Abel average observed through $n^{o(1)}$ positions recovers the exact integer even though the first rank drop can occur beyond the original bit length. The input prime, multiplier and quotient that attain the two order statistics can differ from one another and from any maximizer in the definition of $`b_n`$.

## The margin for taking an integer part

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $`d<v`$, and $H=\ln M(P)$. Write $`R^{\rm nat}_v(P)`$ for the rational nullity of the width-$`v`$ signed relations vanishing at $\alpha$. By the [integer threshold theorem (1)](../2026-12-21/the-integer-part-of-the-last-constant-nullity-length.md#proof-of-the-integer-equality),

```math
 b_n=\max\left(\{300\}\cup
       \left\{\left\lfloor\frac{\ln2}{H}\right\rfloor:
          d\lt v,\quad H<(\ln2)/300,\quad R^{\rm nat}_v(P)=d\right\}\right). \tag{2}
```

Both sides of the rounding margin matter. Put $M=M(P)$. For $`0<H<(\ln2)/300`$ the polynomial is reciprocal by [Smyth's bound](../2026-12-21/the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). The number $M$ is a unit given up to sign by a product of roots with at most one from each inverse pair. Thus each conjugate has magnitude at most $M$, and $D=[\mathbb Q(M):\mathbb Q]\le 3^{d/2}$. The choice of the window uses

```math
            D\le (\log_2 n)^{(\log_2 3)/2}
                       =o(\ln Y),\qquad (\log_2 3)/2<4/5 .
```

For $j$ either integer adjacent to $(\ln 2)/H$ the algebraic integer $2-M^j$ is nonzero since $2$ is not a unit. All its other conjugates have magnitude below five since $M^j\le 2e^H$. Its norm gives $`|2-M^j|\ge 5^{1-D}`$. The mean value theorem now yields, uniformly,

```math
          \mathop{\mathrm{dist}}((\ln2)/H,\mathbb Z)
                    \gg 5^{1-D}=Y^{-o(1)} .                          \tag{3}
```

## Coset estimates at the shorter scale

Take all nontorsion roots of trimmed signed words of length at most $v$. There are at most $v3^v$ candidates, each of degree $`d<v`$ and log measure $H\le(\ln v)/2$. As in the [short collision argument](an-abel-average-predicts-the-last-power-coset.md#which-units-can-occur), every eligible $x$ lifts to such a root. Since $d\ln L+LH=o(n)$, the binary partitions are preserved through $L$ at every reduction by the norm bound.

Use the [family estimate (3)](all-intervals-of-power-cosets-from-additive-doubling.md#a-version-for-families-of-lifts) for singletons, with cost $W=10(\ln n)^2$. Here we need its extension to $Y\le\ln q\le2Y$ with $\ell\le S\le3\ell$, where $S$ is the log number of nonzero readings. To check this extension, in that proof the lower restriction on $\ln q$ enters the rank preservation argument and the optional removal of reductions in the power subgroup. For rank preservation it suffices that $`(r_0+1)\ln n=o(\ln q)`$ for the even moment order $`r_0`$. The choice there gives $`r_0\ll(S/\ln n)^{1/3}`$ by (3), or $`r_0=2`$ for the separate singleton estimate. Both suffice. The optional removal also works since $W=o(Y)$. The discriminant and Fourier error estimates only use upper bounds on $q$ and $\ln q$, and the same summation of exceptions works. Thus these estimates hold outside $O(2^n\exp(-(\ln n)^2))$ primes.

Put $u=(\ln2)/68$. For $H\ge u$, the [ordinary support bound (4)](an-abel-average-predicts-the-last-power-coset.md#which-units-can-occur) gives at least $e^{mu}$ native readings at width $m$. Take the first width with $S\ge2\ell+C W$ for the constant in the separate singleton estimate. The increment of $S$ is at most $\ln 3$ once the first nonzero value has appeared. Thus $S\le3\ell$ there, and the width is at most $3\ell/u$. Every coset is hit by then. It follows that

```math
              -(\ln2)\ln A_L\le(\ln2)T_L/\ell\le204 .
```

For $`H<u`$ put $E=Y^{3/4}$ and take the two widths $\lfloor(\ell-E)/H\rfloor$ and $\lceil(\ell+E)/H\rceil$. Both are below $L$ since $1/H\ll\ln^3 n$ by the [degree bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md). At both widths the same ordinary support estimate and its sumset bound give $S=mH+O(d\ln(2m))$ and log additive doubling $O(d\ln(2m))$. At the earlier width at most a fraction $e^{-E/2}$ of the cosets can occur. At the later width every coset occurs by the family estimate, since $S-\ell\ge E-1$ and

```math
             W+d\ln(2L)+(Y^2\ln n)^{1/3}+Y^2/n=o(E).
```

Consequently $`T_L\le\lceil(\ell+E)/H\rceil`$ and
$`A_L\le e^{-E/2}+\exp(-\lfloor(\ell-E)/H\rfloor/\ell)`$. Together with $`-\ln A_L\le T_L/\ell`$ this gives

```math
       -(\ln2)\ln A_L,\quad (\ln2)T_L/\ell
              \quad\text{both equal}\quad
       \frac{\ln2}{H}+O(Y^{-1/4}\ln^3 n).                             \tag{4}
```

## Why the short rank test selects the correct polynomials

If either scaled statistic is at least $301$, the preceding estimates force $`H<(\ln2)/300`$. For such a small $H$ we have $`H<1/400`$. At every width through $w$ the native and reduced binary partitions agree, since any nonzero signed evaluation has log absolute norm at most $`d\ln w+wH<\ln p`$. Rational and modular ranks also agree, as every nonzero minor has magnitude at most $`w^{w/2}<p`$. The [rational rank theorem (6)](../2026-12-21/a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) applies at $w$ since $\sqrt d\ln(2d)=o(\ln w)$. Hence $`R_w=d`$ and the eligibility test gives $`R^{\rm nat}_v(P)=d`$. By (3) the integer part in (4) is exact. Equation (2) gives the upper bound in (1) for every retained prime and hence for the stated order statistics.

Conversely if $`b_n>300`$, take $P$ attaining (2). There is a signed relation by $`R^{\rm nat}_v(P)=d<v`$. The [degree-one place count with a suitable prime divisor](an-abel-average-predicts-the-last-power-coset.md#reaching-the-required-fraction-of-primes) supplies $`\gg\pi_n/d`$ primes with reductions of order at least $n$ and a suitable divisor. For the new range the same proof applies since the prime divisors are unramified by the discriminant bound $O(v\ln(2v))=o(Y)$ on the log absolute discriminant, the cyclotomic conductors have log at most $4Y=o(n)$, and the reciprocal prime sum is again $\ln2+o(1)$. This count still exceeds $`\lceil\pi_n/n\rceil`$ after deleting exceptional primes. The preceding norm and minor bounds and the rank theorem give $`R_v=R_w=d`$ at each reduction. The two individual estimates (4) and the separation (3) give integer part $`b_n`$ in both cases. This proves the lower bound. For $`b_n=300`$ it follows from the lower cutoff of 300 in (1).

A uniform bound on these integers remains open. By the [first drop equivalence](../2026-12-21/the-first-drop-of-binary-rank-in-one-prime-cycle.md#two-ranks-to-compare), a fixed positive lower bound on $`A_L`$ for all eligible pairs outside fewer than $`\lceil\pi_n/n\rceil`$ primes at arbitrarily large bit lengths is still needed to obtain uniform exponential growth by this route.
