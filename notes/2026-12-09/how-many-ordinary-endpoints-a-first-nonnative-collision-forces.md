# How many ordinary endpoints a first nonnative binary collision forces

Set $n=\lfloor\log_2p\rfloor$, and let $K_I(y)$ count the distinct binary sums on an index set $I$. Write $K_m(y)=K_{[0,m)}(y)$. On a single density-one set of primes, consider the marked nontorsion unit $\alpha$ in the all-length inverse theorem, at a multiplier $y$ of order greater than $p^{1/3}$ with $K_n(y)=p^{o(1)}$. Let $d=[\mathbb Q(\alpha):\mathbb Q]$ and $H=\ln M(\alpha)$, so $H=o(1)$ and $d\le n+1$. Let $m$ be the least width where some nonzero signed polynomial $F$ vanishes at $y$ but has $F(\alpha)\ne0$. There is an absolute $C$ such that **each** such witness satisfies
```math
          K_m(y)\,K_{\mathop{\mathrm{supp}}F}(y)
                          \ge p\exp[-C(\ln(2n)+dH)].                       \tag{1}
```
Thus if even one witness has $o(\ln p)$ nonzero coefficients, the ordinary support at that width is $p^{1-o(1)}$. The same conclusion holds for a dense witness if its occupied sites are contained in $t$ intervals of length $n$ with $t\ln K_n(y)=o(\ln p)$. Indeed translation of an interval of exponents just dilates the endpoint set, and the contributions of the occupied sites have at most $K_n(y)^t$ distinct sums. A separate estimate below gives $p^{1-o(1)}$ for every witness if $d=o(\ln p/\ln\ln p)$. The general all-length theorem gives $K_m(y)\ge p^{\log_3 2-o(1)}$ without either additional condition. [The marked source and all-length inverse theorem](one-algebraic-factor-controls-every-digit-box-before-its-signed-support-fills-the-prime.md)

## Translating a collision on the unused sites

Write $A=S_m(\alpha)$, $Y=|A|$, and let $I$ be the support of a witness. Write $F=U-V$ with $U,V$ binary and with disjoint supports in $I$. Put $J=[0,m)\setminus I$. For each distinct $v\in S_J(\alpha)$, the ordered pair
```math
                         (U(\alpha)+v,V(\alpha)+v)
```
consists of distinct native elements of $A$ with the same prime reduction. Distinct choices of $v$ give distinct ordered pairs. The native difference is $F(\alpha)$ for all of them. As $A=S_I(\alpha)+S_J(\alpha)$, this supplies at least $Y/K_I(\alpha)$ ordered pairs.

On the retained primes, for each candidate $\alpha$ and each $m\le4(n+1)^2+1$ the fraction of all $Y^2$ ordered pairs which are distinct natively but coalesce at a marked reduction is at most $p^{-1}\exp[C(\ln(2n)+dH)]$. To see this, choose one binary representative for each native endpoint and sample two of the distinct **values** uniformly and independently, allowing the two choices to coincide. A pair of unequal native values can coalesce at some reduction only at a dyadic prime dividing the nonzero norm of their difference. The log absolute norm is at most $d\ln m+(m-1)H$, yielding $O(n)$ dyadic prime divisors throughout these widths. Thus the sum over dyadic primes of the maximum excess collision probability, taken over all reduction roots at each prime, is $O(n)$ per factor and width. Grouping the candidates by $d$ and $\lceil dH\rceil$ and applying Markov as in the inverse theorem gives the stated bound outside $O(2^n/n^2)$ primes per dyad. The width range includes the first nonnative collision, since the native binary support already exceeds $p$ by its last width, using the spaced powers in the inverse theorem.

At the first such width all shorter binary equalities lift. Removing the terminal site from any mask shows
```math
                K_I(\alpha)\le2K_I(y),\qquad Y\le2K_m(y).
```
The modular images at the shorter width agree in size with the native ones even for a mask chosen after the collision. Comparing the translated-pair count to the sieve proves (1), absorbing absolute factors into $C$.

Several witnesses strengthen the estimate. Choose a finite family of witnesses $F_z$ whose nonzero native values $z=F_z(\alpha)$ are pairwise distinct. The translated pairs from distinct $z$ have different native differences, so their counts add. Hence
```math
        K_m(y)\ge p\exp[-C(\ln(2n)+dH)]
             \sum_z\frac1{K_{\mathop{\mathrm{supp}}F_z}(y)} .                 \tag{2}
```
A native value with several witnesses may use whichever support gives the highest reciprocal weight.

## The reflected resultant and the degree of the marked factor

This comparison at the first nonnative width holds at every reducing prime for any monic nontorsion unit polynomial of degree $d$ and log measure $H$. Put $v=\sqrt{1-e^{-2H}}$ and $`I(H)=v\mathop{\mathrm{arctanh}}(v)-H`$. A fair native binary word of length $m-1$ has largest atom at most $\exp(-(m-1)I(H))$, with $I(H)/H\to1$ as $H\to0$. The whole partition at $m-1$ lifts by definition of $m$. For a witness with $w$ nonzero coefficients, its nonzero native norm is divisible by $p$ and has log absolute value at most $(m-1)H+d\ln w$. Consequently
```math
          \ln K_m(y)\ge (m-1)I(H)
                \ge \frac{I(H)}{H}(\ln p-d\ln w).                         \tag{3}
```
[Finite native maximum-atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For dense words the reflected resultant estimate gives
```math
 \ln p\le (m-1)H+\tfrac d2\ln m
       +\tfrac d2\ln\!\left[C_1\left(1+\frac md(\ln(2m)+H)\right)\right].
```
Along a slow sequence with $d\ln n=O(\ln p)$ this proves
```math
       \frac{\ln K_m(y)}{\ln p}
              \ge 1-\frac{d\ln n}{2\ln p}-o(1).                           \tag{4}
```
Indeed if $(m-1)H\ge\ln p$, use the first inequality in (3). Otherwise Dobrowolski's bound at degree $d\le n+1$ implies $m\ll n(\ln(2n))^3$, so $\ln m\le\ln n+O(\ln\ln(3n))$. The last term of the reflected estimate is $O(d\ln(2+n/d)+d\ln\ln(3n))=o(n)$ when $d=O(n/\ln n)$. Now use $I(H)/H\to1$. In particular (4) gives a larger exponent than $\log_3 2$ whenever $\limsup d\ln n/\ln p<2(1-\log_3 2)$. [Reflected resultant estimate (3)](../../solved-conjectures/research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#evaluating-a-bounded-word-on-a-full-conjugacy-class) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)
