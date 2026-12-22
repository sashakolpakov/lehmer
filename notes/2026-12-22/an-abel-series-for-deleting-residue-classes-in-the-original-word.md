# An Abel series for deleting residue classes in the original word

For $j\ge2$ set $n=2^j$. Among $n$-bit primes $p$ and $x$ of order at least $n$ modulo $p$ choose a pair minimizing the number of distinct subset sums of

~~~math
                           1,x,\ldots,x^{n-1} .
~~~

Use any tie rule throughout. Let $`S_j`$ be the natural log of the minimum count and $`s_j=S_j/n`$. For each $k\ge2$ let $`S_j(k)`$ be the log count at the **same pair** using just positions divisible by $k$, beginning with zero. Define the fractional loss and its generating function

~~~math
     L_j(k)=1-\frac{S_j(k)}{S_j},\qquad
     F_k(z)=\sum_{j\ge2}L_j(k)z^j,\qquad 0\lt z<1 .
~~~

In particular $`0\le L_j(k)\le1`$. There is no count beyond the first $n$ positions in these definitions.

## The two possible growth rates

**If uniform exponential growth fails**, for every fixed prime $k$ we have

~~~math
 \boxed{\displaystyle
       \sum_{j\le T}L_j(k)\ll_k \ln^2(2+T),\qquad
       F_k(z)\ll_k \ln^2\!\left(\frac{2}{1-z}\right).}                \tag{1}
~~~

**If uniform exponential growth holds**, for every sufficiently large fixed $k$ one has $`L_j(k)\ge1/2`$ eventually. In particular

~~~math
              \liminf_{z\uparrow1}(1-z)F_k(z)\ge1/2.                 \tag{2}
~~~

Indeed if $`s_j\ge c>0`$, then $`S_j(k)\le(n/k+1)\ln2`$. Thus the following is equivalent to uniform exponential growth.

> For **one fixed prime** $k$, the function
>
> ~~~math
>                \frac{F_k(z)}{\ln^2(2/(1-z))}
> ~~~
>
> is unbounded as $z\uparrow1$.

One can instead require unbounded partial sums divided by $\ln^2(2+T)$. The equivalence of the two upper bounds in (1) for an individual series is elementary. With $\delta=1-z$, split at $1/\delta$ and then into intervals with endpoints $2^i/\delta$. The weights on the $`i`$th such interval are at most $\exp(-2^i)$, proving the Abelian direction. Conversely take $z=\exp(-1/T)$. The weights through $T$ are at least $1/e$, proving the Tauberian direction by nonnegativity.

## Uniformity in the stride and the width

Here is the stronger estimate giving (1). Fix any $K\ge2$ and at each index allow the strides

~~~math
    2\le k\le \max\left(K,\frac{\ln2}{68s_j}\right)
~~~

that are either two or odd, with no two distinct prime divisors $l,r$ satisfying $l\mid r-1$. This includes all primes in the range and all powers of odd primes there. One can take the maximum of the loss over all these strides and over all minimizing pairs. Denote it by $`L_j^*`$.

Under failure, put $`H_j=h_{2^j}`$ for the least positive log measure through degree $2^j$. For all sufficiently large $j$ we prove

~~~math
       L_j^*\ll\frac{s_j-H_j}{s_j}.                                  \tag{3}
~~~

Consequently

~~~math
 \boxed{\displaystyle
    \sum_{j\le T}\frac{L_j^*}{\ln(2+j)}
                \ll_K 1+\ln(1/H_{\lfloor T\rfloor}),\qquad
    \sum_{j\ge2}\frac{s_j L_j^*}{\ln(2+j)}<\infty .}                   \tag{4}
~~~

The estimates also hold for losses measured using the **smallest** log count on any one residue class for each stride, as explained below. The [earlier long-block estimate (4)](../2026-12-19/long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#bounds-on-the-loss) uses primes of bit length $n^2$ and a stride of $n$ terms. Here both the prime width and the span of the sampled positions are $n$.

### Pointwise bound in the original prime

Assume failure. The [prime comparison (7)](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#charging-the-exceptional-bands) and the [all-prime bound (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) give

~~~math
            H_j\le s_j\le H_{j-b_j}+O(j^{-6}),\qquad
               b_j=\lceil7\log_2 j\rceil .                          \tag{5}
~~~

In particular $`s_j\to0`$. If $`s_j\ge3H_j/2`$, (3) holds trivially with constant three. Otherwise take the [full-width lift (1)–(2)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with parameter $`\lfloor(\ln2)/(2s_j)\rfloor`$. The lift $z$ has degree at most $n$, and its minimal polynomial divides the initial gcd $G$. Since $`\ln M(G)\le s_j<3H_j/2`$, this minimal polynomial accounts for the whole log measure $H=\ln M(G)$, with multiplicity one. Put $d=\deg G$ and $`X=S_j-nH`$. Then

~~~math
           d\ln(1/s_j)\ll X\le n(s_j-H_j),\qquad H\ge H_j .
~~~

All masks of the first $n$ sites have log counts at $z$ exceeding their modular log counts by at most $O(dUe^{-2U})=o(X)$, where $U\to\infty$ is the parameter of that lift. The [descent (6)](the-log-count-on-a-repeated-pattern-at-prime-periods.md#no-substitution-at-an-actual-minimum) excludes any nontrivial substitution at this minimizer. It applies to the chosen lift, since the initial minimizing lattice is the same at $z$ and $x$.

For every allowed $k$ we have $\ln M(z^k)=kH$. Indeed the [degree argument](the-last-whole-block-after-taking-powers-of-a-minimizer.md#which-powers-can-identify-two-roots) uses only the exclusion of substitution and the impossibility of a nontorsion unit of degree at most $n$ and log measure at most $H/2$. The latter follows from $`H<3H_j/2`$. The degree argument is independent of the length bound on $k$.

Eventually $`K s_j\le(\ln2)/68`$. Thus $kH\le(\ln2)/68$ and the [native support bound (10)](../2026-12-19/ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives at least $\lceil n/k\rceil kH\ge nH$ in log count at $z^k$. On any other residue class there are at least $\lfloor n/k\rfloor$ terms and the initial nonzero factor does not change the count. The possible additional loss is at most $kH=O(1)=o(X)$. Transferring back gives

~~~math
                 S_j-S_j(k)\le X+o(X)\le(1+o(1))n(s_j-H_j).
~~~

All constants are uniform in the indicated choices. This proves (3).

### Summing across degrees

We have $`H_j\gg j^{-3}`$ by the [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). Since $1-1/u\le\ln u$ for $u\ge1$, (3) and (5) imply

~~~math
 \begin{aligned}
     L_j^*&\ll \ln H_{j-b_j}-\ln H_j+j^{-3},
     \\ s_jL_j^*&\ll H_{j-b_j}-H_j+j^{-6}.
 \end{aligned}
~~~

Expand each difference into consecutive drops. Each drop at $i$ occurs in $O(\ln(2+i))$ intervals, all with $j$ comparable to $i$. Dividing by $\ln(2+j)$ and telescoping proves (4). Removing the weight through $T$ costs at most $\ln(2+T)$, and $`\ln(1/H_{\lfloor T\rfloor})=O(\ln(2+T))`$. This proves (1) for the maximum as well.

The remaining step is a lower bound exceeding the logarithmic square for one fixed prime stride. The Abelian and Tauberian implications transfer such a bound between the two formulations. Neither supplies it.

## A lower target after weighting by the observed rate

The degree bound for the lifted unit gives a further gain. Under failure, for the same $`L_j^*`$,

~~~math
 \boxed{\displaystyle
   \sum_{2\le j\le T}\frac{L_j^*}{j s_j^{1/3}}
            \ll_K 1+\ln\ln(3+T),\qquad
   \sum_{j\ge2}\frac{L_j^* z^j}{j s_j^{1/3}}
            \ll_K 1+\ln\ln\!\left(\frac{3}{1-z}\right).}             \tag{6}
~~~

Thus a lower bound $`L_j(k)\ge c s_j^{1/3}`$ for one fixed prime $k$ on a set $E$ of **positive upper logarithmic density** suffices for uniform growth. Indeed along some unbounded sequence of $T$ the sum of $1/j$ over $j\le T$ in $E$ is then at least a positive constant times $\ln T$. Conversely, under uniform growth every sufficiently large fixed prime gives this lower bound at all large indices since the loss is then at least $1/2$ and $`s_j\le\ln2`$. More generally even

~~~math
   \limsup_{T\to\infty}\frac{1}{\ln\ln(3+T)}
                  \sum_{\substack{j\le T\\ j\in E}}\frac1j=\infty
~~~

suffices in this argument.

### Charging the loss to a single decrease

Let $`t_j`$ be the minimum log count per site in width $n=2^j$ over nontorsion algebraic units. These numbers are nonincreasing by concatenation and tend to zero under failure by the [native minimum theorem](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). Write

~~~math
          A_j(u)=\frac{j u^{1/3}}{\ln(1/u)},\qquad
          \Delta_j=t_j-t_{j+a},
~~~

where $a\ge2$ is the fixed integer in Theorem 1 there. At all sufficiently large indices, $`s_j,t_j\gg(\ln j/j)^3`$ by the degree bound used in (5) and the same bound for the native minimizing gcd. Thus $`A_j(s_j),A_j(t_j)\gg1`$.

Outside the exceptional set in that theorem, $`s_j=t_j`$ and every minimizing labeled partition is a native minimizing partition. This equality of partitions on the full binary cube gives equality of all the masked counts by fixing the omitted bits to zero. Choose such a native minimizer $\alpha$, of degree $d$ and log measure $`H_0`$. Using its own initial gcd of log measure $H$ put $`X=nt_j-nH`$. By the [two-block decrement and degree bound (4), (8)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime),

~~~math
          X\ll n(t_j-t_{j+1}),\qquad
          d\ll X\,t_j^{1/3}/\ln(1/t_j).
~~~

The first estimate follows by comparing the doubled word at $\alpha$ with the minimum at $2n$. The minimal polynomial of $\alpha$ admits no substitution of exponent greater than one. The proof of [descent (6)](the-log-count-on-a-repeated-pattern-at-prime-periods.md#no-substitution-at-an-actual-minimum) applies directly, using the native count at each end and no reduction.

Every nontorsion unit $u$ of degree at most $d$ satisfies

~~~math
   t_j\le\ln M(u)+C d\ln(2n)/n .
~~~

Indeed in each conjugate coordinate the sums have modulus at most $`n\max(1,|u_i|)^n`$. Partition into real intervals or complex squares of diameter less than one. Two distinct algebraic integers cannot lie in a single product cell, by the integral norm of their difference. Count each complex pair twice. In particular

~~~math
       0\le t_j-H_0\le C d\ln(2n)/n\ll A_j(t_j)\Delta_j .           \tag{7}
~~~

If the middle upper bound is at least $`t_j/3`$, we can bound $`L_j^*`$ by one. Otherwise every nontorsion unit of degree at most $d$ has log measure greater than $`2t_j/3`$. Since $`H_0\le t_j`$, the degree argument for (3) applies again. It only uses norms or roots of smaller or equal degree, and excludes a drop by producing a unit of log measure at most $`H_0/2`$ or a substitution. Thus every allowed $k$ preserves degree. The native support bound on the progression gives at least $`nH_0-kH_0`$ in log count, including the possible loss from the shortest class. Since $`kH_0=O(1)`$, this error is absorbed by $O(d\ln(2n))$. In both cases

~~~math
                     \frac{L_j^*}{A_j(s_j)}
                             \ll \frac{\Delta_j}{t_j}.              \tag{8}
~~~

### Even at the exceptional widths

At every exceptional index $`A_j(t_j)\Delta_j\gg1`$ by definition. The [comparison (3) including exceptional bands](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments) at word length and prime bit length both $n$ gives

~~~math
          s_j\ge t_j-C\exp(-c\ln(1/t_j)/\Delta_j)=(1-o(1))t_j
~~~

as a lower bound since $`\Delta_j\le t_j\to0`$. In particular $`A_j(s_j)\gg A_j(t_j)`$. Thus $`L_j^*/A_j(s_j)\ll\Delta_j`$, summable by telescoping. This proves (8) also at these indices.

Divide (8) by $`\ln(1/s_j)`$. The exceptional terms just bounded remain summable, and at all other indices $`s_j=t_j`$. For $`u_j=\ln(1/t_j)\ge1`$,

~~~math
        \frac{\Delta_j}{t_j u_j}
        =\frac{1-e^{-(u_{j+a}-u_j)}}{u_j}
                       \le 2\ln\frac{u_{j+a}}{u_j}.
~~~

For an increment at most $`u_j`$ use $\ln(1+v)\ge v/2$ on $[0,1]$, and for a larger increment use $\ln2$. Telescoping and $`u_j=O(\ln j)`$ give the first bound in (6), and the same dyadic splitting as for (1) gives the second. The required lower bound for the losses is open.

## A single convergence question

Equivalently, uniform growth holds if and only if **for some fixed prime** $k$,

~~~math
       \boxed{\displaystyle
          \sum_{j\ge2}
             \frac{L_j(k)}
             {j\,s_j^{1/3}\,(1+\ln\ln(3+j))^2}=\infty .}            \tag{9}
~~~

Under failure, group the terms according to $`2^a\le1+\ln\ln(3+j)<2^{a+1}`$. By (6) the sum in each group is $`O_k(2^{-a})`$. Under uniform growth, for any sufficiently large fixed prime $k$ the numerator is eventually at least $1/2$, and $`s_j\le\ln2`$. The series then diverges by comparison with $`\sum_{j\ge3}1/(j\ln j)`$. Equivalently one may multiply each term of (9) by $z^j$ and ask whether its sum is unbounded as $z\uparrow1$, by monotone convergence. No divergence proof is known here.
