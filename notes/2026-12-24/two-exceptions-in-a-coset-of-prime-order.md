# Two exceptions in a coset of prime order

## A common polynomial from two residues

Let $p$ be an $n$-bit prime. Put

~~~math
 R=\lceil e^{\sqrt n}\rceil,\qquad u=\ln R,\qquad
 \frac{\sqrt n}{2\ln n}\le r\le\sqrt n,\qquad f=\frac{\sqrt n}{r},
~~~

where $r$ is prime. In particular one can choose $r$ between $\sqrt n/(2\ln n)$ and $\sqrt n/\ln n$, by Bertrand's postulate. For $x$ of order at least $n$ put $`D(x)=-\ln\Delta_R(p,x)`$, where $`\Delta_R`$ is the least **nonzero** value of

~~~math
           \frac1p\left|\sum_{i=1}^n h_i(x^i-x^{-i})\right|_p ,
                       \qquad h_i\in\mathbb Z,\quad |h_i|\le R .
~~~

Here $`|\cdot|_p`$ is circular distance to zero. Call $x$ exceptional if $D(x)\le(\ln p)/100$.

**Theorem.** Suppose two distinct exceptional residues $x,y$ satisfy $x^r=y^r=b$. For all sufficiently large $n$ there is a monic irreducible reciprocal polynomial $Q$ of a nontorsion unit, of degree $d$ and log Mahler measure $H$, such that

~~~math
 \boxed{\begin{aligned}
     &Q(b)=0\bmod p,\qquad Q(Z^r)\text{ irreducible over }\mathbb Q,
     \\ &nH+rd\big(u/2-\ln n-1\big)\le\min(D(x),D(y)).
 \end{aligned}}                                                     \tag{1}
~~~

Both residues have the very same polynomial $Q(Z^r)$ in the [pointwise degree cutoff (7)](a-degree-cutoff-from-one-missing-short-sum.md#an-explicit-finite-cutoff-and-a-lower-bound-for-the-exponent). In particular $d\le(0.02\ln 2+o(1))f$. This bounds the degree by $O(\ln n)$ throughout the range, using just two exceptions.

Two consequences hold at every prime.

* If $x,y,z$ have order at least $n$ and the orders of $y/x,z/x$ are **different primes** in the displayed range, at least one of $x,y,z$ has $`\Delta_R\lt p^{-1/100}`$.
* If $f\to\infty$, in any coset of the group of $r$-th roots of unity all but at most one of the residues of order at least $n$ satisfy

~~~math
          D(x)\ge(9/4-o(1))n
                         \left(\frac{\ln\ln f}{\ln f}\right)^3 .       \tag{2}
~~~

For $r$ between $\sqrt n/(2\ln n)$ and $\sqrt n/\ln n$, the quotient in (2) is asymptotic to $\ln\ln\ln n/\ln\ln n$. For bounded $f$, (1) gives a positive constant times $n$ for all but at most one residue instead. A [two-dimensional grid](#exceptions-in-a-product-of-two-prime-cycles) gives the fixed exponent $1/100$ outside at most one row's or column's worth of exceptions. We also obtain a matching optimization formula when the optimum is small.

## A height bound over a prime cyclotomic field

We give the elementary estimate needed to handle reducible substitutions. Let $`E=\mathbb Q(\zeta_r)`$ with $`\zeta_r`$ primitive, and let $\gamma$ be any nontorsion algebraic unit. Write $t=[E(\gamma):E]$ and $h(\gamma)$ for its absolute logarithmic height, namely its log Mahler measure divided by its degree over $\mathbb Q$. Then

~~~math
                        h(\gamma)\ge\frac{\ln 2}{34t^2}.              \tag{3}
~~~

Choose a prime $\ell$ between $4t$ and $16t$ distinct from $r$, by applying Bertrand to the two successive doubling intervals. Let $P$ be the monic minimal polynomial over $E$ with roots $`\gamma_i`$. These roots have distinct $\ell$-th powers. Otherwise $s=[E(\gamma):E(\gamma^\ell)]$ satisfies $1\lt s\le t\lt\ell$. The relative norm $w$ of $\gamma$ for this extension satisfies $w^\ell=(\gamma^\ell)^s$. Since $s$ and $\ell$ are coprime, Bézout gives an $\ell$-th root of $\gamma^\ell$ in $E(\gamma^\ell)$. Taking its ratio with $\gamma$ puts a primitive $\ell$-th root of unity in $E(\gamma)$. This would require $t\ge\ell-1$ by the cyclotomic degree formula.

Put $`P_\ell(Z)=\prod_i(Z-\gamma_i^\ell)`$ and let $\tau$ act on $E$ by $`\zeta_r\mapsto\zeta_r^\ell`$. The two monic polynomials $`P_\ell`$ and $\tau P$ agree modulo $`\ell\mathcal O_E`$, by taking $\ell$-th powers of the elementary symmetric functions and using $`\mathcal O_E=\mathbb Z[\zeta_r]`$. They have no common root since the heights of their roots are $\ell h(\gamma)$ and $h(\gamma)>0$. Their resultant belongs to $`\ell^t\mathcal O_E`$, by evaluating the difference of the polynomials at the roots of either one. Hence the nonzero discriminant of $`P_\ell\cdot\tau P`$ belongs to $`\ell^{2t}\mathcal O_E`$.

At each embedding of $E$ apply Hadamard to the Vandermonde on the $2t$ roots. Each row at $z$ has norm at most $`\sqrt{2t}\max(1,|z|)^{2t-1}`$. Across all embeddings the sum of the positive log radii is $[E:\mathbb Q]t(\ell+1)h(\gamma)$, since the extensions list all conjugates with the same multiplicity. Comparing the log discriminant norms and dividing by $2t[E:\mathbb Q]$ gives

~~~math
                \ln\ell\le\ln(2t)+(2t-1)(\ell+1)h(\gamma).
~~~

This proves (3). In particular if $\mathbb Q(\gamma)$ contains $E$ and $`m=\deg_{\mathbb Q}\gamma`$ then

~~~math
                  \ln M(\gamma)\ge
                           \frac{(\ln 2)(r-1)^2}{34m}.              \tag{4}
~~~

For $m\le0.015\sqrt n$ this lower bound tends uniformly to infinity in the stated prime range.

## Forcing an irreducible substitution

By the pointwise cutoff, each exceptional $x$ has an irreducible monic polynomial $`P_x`$ of a nontorsion unit $`\beta_x`$ with degree $`m_x\le0.015\sqrt n`$ and log Mahler measure $`H_x\lt0.015`$ eventually. The polynomial is unique within these bounds. For two distinct monic irreducibles of degrees $`m_1,m_2`$ and log measures $`H_1,H_2`$ the log absolute resultant is at most

~~~math
                        m_1m_2\ln2+m_1 H_2+m_2 H_1,                 \tag{5}
~~~

by bounding the differences of roots. This is less than $\ln p$ here, excluding a common root modulo $p$.

The minimal polynomial $`Q_x`$ of $`\beta_x^r`$ has degree at most $`m_x`$ and log measure at most $`rH_x`$. It has $b$ as a root modulo $p$, since $`P_x`$ divides $`Q_x(Z^r)`$. The same statements hold for $y$. Even with the enlarged log measures the bound in (5) is at most $(\ln2+2)(0.015)^2n\lt\ln p$. Thus $`Q_x=Q_y=Q`$. The polynomial $Q$ is separable modulo $p$, since its nonzero discriminant has log absolute value at most $`d\ln d+2(d-1)rH_x\lt\ln p`$, again by Hadamard.

Fix a root $\alpha$ of $Q$ and put $K=\mathbb Q(\alpha)$. Choose the conjugates of $`\beta_x,\beta_y`$ so both have $r$-th power $\alpha$. If $Z^r-\alpha$ is reducible over $K$, a root in an extension of degree less than $r$ gives an $r$-th root $\lambda\in K$ by the same relative norm argument as in (3). Any different root $\beta$ generates a field over $\mathbb Q$ containing $K$ and the primitive root $\beta/\lambda$. By (4) neither $`\beta_x`$ nor $`\beta_y`$ can be such a root. Consequently both equal $\lambda$, and $\mathbb Q(\lambda)=K$.

In this case $`P_x=P_y`$ has degree $d$, and raising each of its roots to the $r$-th power gives exactly the roots of $Q$, once each. This polynomial identity persists on reduction, by symmetry in the roots. The two distinct roots $x,y$ of the reduction of $`P_x`$ would therefore give a repeated root $b$ of the reduction of $Q$, a contradiction.

Thus $Z^r-\alpha$ is irreducible over $K$. The tower degree is $rd$, proving $`P_x=P_y=Q(Z^r)`$. Taking $r$-th roots preserves the total log measure in this substitution, so $`H_x=H_y=H`$. The unit $\alpha$ is reciprocal since $`\beta_x`$ is, and the pointwise bound proves (1).

For the two different prime directions, if all three residues were exceptional then $`P_x`$ would have degree divisible by both primes. Their product exceeds $0.015\sqrt n$ eventually. This proves the fixed exponent assertion. For (2) any violating pair along a sequence would be exceptional, with $H\to0$ and $d\to\infty$ by finiteness at bounded degree and measure. Since $d\le f$ eventually, apply the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) to $Q$ and use eventual monotonicity. For bounded $f$ use $d\ge2$ in (1).

## Exceptions in a product of two prime cycles

Take distinct primes $r,s$ in the stated range with $rs\mid p-1$. In a coset of the subgroup of order $rs$, take the cosets of order $r$ as rows and those of order $s$ as columns. Count exceptions only among residues of order at least $n$. They lie in one row, in one column, or form a partial matching. In particular,

~~~math
      \#\{\text{exceptions in the grid}\}\le\max(r,s).
~~~

Indeed suppose one row has two exceptions. By (1) their common $r$-th power $b$ lifts to a unit $\alpha$ of degree $d$ with $rd\le0.015\sqrt n$ and log measure $H\lt0.015$. Suppose an exception in another row lifts to $\beta$ of degree $m\le0.015\sqrt n$ and log measure $H'\lt0.015$. Then the minimal polynomials of $\alpha^s$ and $\beta^{rs}$ have the common root $b^s$ modulo $p$. If distinct, their log resultant bound (5) is at most

~~~math
              dm\ln2+d\,rsH'+m\,sH
                   \le(\ln2+2)(0.015)^2n\lt\ln p ,
~~~

a contradiction. Choose conjugates so $\alpha^s=\beta^{rs}$.

We have $\mathbb Q(\alpha)=\mathbb Q(\alpha^s)$, since $d=O(\ln n)\lt s-1$. Indeed a strict extension would give an $s$-th root of $\alpha^s$ in the smaller field by the norm argument, putting a primitive $s$-th root of unity in the larger field. Thus raising the conjugates of $\alpha$ to the $s$-th power lists the roots of the common minimal polynomial once each. Its log discriminant bound $d\ln d+2(d-1)sH$ is less than $\ln p$. If $\beta^r=\alpha$, the different row labels would be two reductions of $\alpha$ with the same $s$-th power, contradicting this separability.

Hence $\beta^r/\alpha$ is a primitive $s$-th root of unity. Its field together with $\beta$ lies in $\mathbb Q(\alpha,\beta)$, so the relative degree of $\beta$ over $`\mathbb Q(\zeta_s)`$ is at most $dm/(s-1)$. Now (3) gives

~~~math
                H'=m h(\beta)\ge
                     \frac{(\ln2)(s-1)^2}{34d^2m}
                     \gg\frac{\sqrt n}{(\ln n)^4},
~~~

which is impossible. All exceptions therefore lie in the first row. The same argument applies to columns, proving the assertion.

## The minimum over cosets

Restrict to $n$-bit primes and $b$ such that $Z^r=b$ has $r$ distinct roots in the prime field, all squares, and

~~~math
        \mathop{\mathrm{ord}}_p(b)>p^{L_n},\qquad
                L_n=\frac12-\frac{(\ln n)^2}{\sqrt n}.
~~~

One may first discard any $2^n\exp(-\sqrt n(\ln n)^2)$ primes. For $2\le j\le r$ write $`C_j(n,r)`$ for the minimum, over the remaining cosets, of the $j$-th smallest value of $D(x)$ among the roots. Define

~~~math
       M_r=\min_\alpha\left(n\ln M(\alpha)+\frac{ru}2\deg\alpha\right)
~~~

over all nontorsion algebraic units. As in the [one-residue minimum](a-degree-cutoff-from-one-missing-short-sum.md#recovering-the-minimum-with-a-degree-penalty), the degree penalty and bounded coefficients give existence. Whenever $`M_r\le n(\ln2)/2000`$, uniformly in $j$ and the discards,

~~~math
       \boxed{\displaystyle
                C_j(n,r)=M_r\left(1+O\left(\frac{\ln n}{\sqrt n}\right)\right).}
                                                                    \tag{6}
~~~

For the lower bound, if the second smallest value exceeds $(\ln p)/100$ there is nothing to prove. Otherwise take the first two roots in (1). As $`rd\,u/2`$ is at most $`nH+rd\,u/2`$, the error $rd(\ln n+1)$ is at most a relative $2(\ln n+1)/u$. This proves the lower bound for all the indicated $j$.

## Finding enough primes with the full coset

For the upper bound use a minimizing unit $\alpha$ of degree $d$, log measure $H$ and field $K$. Thus $dr\le n(\ln2)/(1000u)=O(\sqrt n)$. We need a lower bound for primes supporting all the roots at once. Put

~~~math
     E=K(\zeta_{2r},\sqrt\alpha),\qquad
     F=E(\alpha^{1/(2r)}),\qquad a=[E:\mathbb Q].
~~~

Choose the radicals compatibly. Then $a\le2dr$ and $F/E$ is cyclic of degree $s$ equal to one or $r$, since $E$ contains the $r$-th roots of unity. The log absolute discriminant of $E$ is $O(dr\ln n)$. Indeed $\mathbb Q(\sqrt\alpha)$ has degree at most $2d$ and log measure at most $H$, so Hadamard bounds its log discriminant by $O(d\ln(2d))$. Adjoining $`\zeta_{2r}`$ has relative degree at most $r-1$. At every embedding the relative power basis has squared Vandermonde at most $(r-1)^{r-1}$. The tower discriminant formula gives the claim.

Let $`Q_0`$ be the largest absolute conductor norm of a character of $`\mathop{\mathrm{Gal}}(F/E)`$. If $s=r$, the power basis of the radical gives a relative discriminant dividing $(r^r)$, by the discriminant of $Z^r-\sqrt\alpha$ and the unit property. All $r-1$ nontrivial characters are powers of one another by exponents prime to $r$, so their kernels and conductor ideals coincide. By the [conductor-discriminant formula (2.18)](https://arxiv.org/pdf/1803.02823#page=11),

~~~math
                Q_0^{r-1}\le r^{ra},\qquad
      \ln\mathcal Q:=\ln(|\Delta_E|Q_0 a^a)=O(dr\ln n).
~~~

This also holds for $s=1$ with $`Q_0=1`$.

Apply [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) to $F/E$ with the identity class and the whole group as the abelian subgroup. With $X=2^n$, the count of primes of $E$ splitting completely up to $X$ has main term $`\mathop{\mathrm{Li}}(X)/s`$ with a possible subtraction $`\mathop{\mathrm{Li}}(X^\rho)/s`$ for a real exceptional zero $\rho$. The relative errors at $X$ and $X/2$ tend uniformly to zero because $\ln\mathcal Q=O(\sqrt n\ln n)$ and $a=O(\sqrt n)$. By [Theorem 3.3 there](https://arxiv.org/pdf/1803.02823#page=12), $(1-\rho)\ln\mathcal Q\gg\mathcal Q^{-2}$. The difference of the two logarithmic integrals is

~~~math
                \int_\rho^1 X^v\,\frac{dv}{v}
                   \gg X\min(1-\rho,1/\ln X).
~~~

At $X/2$ it is at most $2^{-\rho}$ times this, and $\rho>1/2$. Without an exceptional zero the dyadic main term is of order $X/(s\ln X)$. Thus after discarding at most $a\sqrt X$ prime ideals of higher residue degree and dividing by $a$, there remain at least

~~~math
                         X\exp(-O(dr\ln n))                          \tag{7}
~~~

distinct rational primes with a degree-one reduction of $F$. The conductor estimate is important here, since the full degree of $F$ can be of order $dr^2$.

At these primes the reduction of $`\zeta_{2r}`$ retains its order since $p\nmid2r$. The reduction $b$ of $\alpha$ therefore has $2r$ distinct $2r$-th roots. Their squares supply the required coset. Remove primes dividing the absolute norm in $K$ of the product of $\alpha^i-1$ for $`1\le i\le X^{L_n}`$. Its log norm is at most $`d X^{L_n}\ln2+H X^{L_n}(X^{L_n}+1)/2`$. This costs $o(X\exp(-C\sqrt n\ln n))$ primes for every fixed $C$, so (7) survives both the order restriction and the allowed initial discards.

## Simultaneously bounding all the distances

Each root $\beta$ of $Z^r=\alpha$ is a nontorsion unit of degree $m\le rd$ and log measure $`H_\beta\le H`$, by averaging over the embeddings in the tower. It is reciprocal by the [unit-disc estimate](one-short-nonzero-sum-of-forward-and-reverse-powers.md#why-the-reverse-powers-are-useful), since $H\le(\ln2)/2000$. The [packing in the negative eigenspace of reversal](a-degree-cutoff-from-one-missing-short-sum.md#recovering-the-minimum-with-a-degree-penalty) bounds the number of values

~~~math
            v=\sum_{i=1}^n h_i(\beta^i-\beta^{-i}),\qquad |h_i|\le R
~~~

by $`\exp(nH_\beta+mu/2+O(m\ln n))\le\exp(M_r+O(dr\ln n))`$. Every $v$ is negated by reversal and therefore differs from every nonzero rational integer. Test all nonzero integers $z$ with

~~~math
                |z|\le X\exp(-M_r-C_1dr\ln n).
~~~

Each nonzero norm of $v-z$ in $\mathbb Q(\beta)$ has log magnitude $O(mn)$ by the embedding bounds, giving $O(m)$ possible prime divisors in the dyadic interval. Summing over $v,z$ and the $r$ roots, with $`C_1`$ a sufficiently large absolute constant, removes fewer primes than (7). At a surviving prime every root therefore has $`D(x)\le M_r+C_1dr\ln n`$. Since $`dru/2\le M_r`$, this proves (6).

## The fixed exponent question

Choose any sequence of primes $r$ in the stated range with $f=\sqrt n/r\to\infty$. Such a sequence can have $f$ tending to infinity arbitrarily slowly. Uniform exponential binary growth is equivalent to finding an absolute $\eta>0$ such that along infinitely many lengths, after the allowed prime discards, every eligible coset has at least one root with $`\Delta_R\le p^{-\eta}`$. One may equally require all but one root to work.

Indeed growth gives the conclusion for every root by [the two adjacent evaluations](one-short-nonzero-sum-of-forward-and-reverse-powers.md#two-adjacent-evaluations-give-the-forward-implication). Under failure there are nontorsion units of arbitrarily small positive log measure. Testing each fixed unit and then letting its measure tend to one gives $`M_r=o(n)`$, so (6) for $j=r$ rules out even one successful root in some coset at every sufficiently late length. A fixed positive exponent on a single such prime direction remains open.
