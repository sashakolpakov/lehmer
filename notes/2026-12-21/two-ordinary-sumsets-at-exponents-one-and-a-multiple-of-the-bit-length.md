# Two ordinary sumsets at exponents one and a multiple of the bit length

## A two-count question in a prime cycle

Fix a sufficiently small absolute $\rho>0$. For an $m$-bit prime $p$ take $y,z$ in $`\mathbb F_p^\times`$ with $`\mathop{\mathrm{ord}}_p(y)\ge m`$ and $`\mathop{\mathrm{ord}}_p(z)>m`$. Form

~~~math
                    B=\sum_{i=0}^{m-1}\{0,y^i\},\qquad
                    S=\ln|B|\le \rho m.
~~~

**Question.** Does there exist a positive integer $b$ such that, at every sufficiently large bit length $m$, at all but a vanishing proportion of the primes of that length, every such input satisfies

~~~math
            \boxed{\displaystyle
              \max\{|B+zB|,\,|B+z^{bm}B|\}>|B|^{3/2}\ ?}             \tag{1}
~~~

This is equivalent to uniform exponential binary growth. The same equivalence holds if the test is required at just an unbounded sequence of bit lengths. In all cases the integer $b$ must be fixed first. Each input uses the original full set $B$ in both counts.

**Bound proved here.** Let $`h_m`$ be the smallest positive log measure of a unit of degree at most $m$. With $s=S/m$, $L=\ln(1/s)$ and $\eta=(\ln L)/L$, uniformly outside at most $\exp((100\rho+o(1))m)$ primes of each length,

~~~math
  \boxed{\displaystyle
    |B+zB|,\ |B+z^r B|\le |B|^{3/2}
        \quad\Longrightarrow\quad
         r h_m\le (1+O(\eta))\ln\frac{|B+z^r B|}{|B|}
                \le (1+O(\eta))S/2
          \qquad(1\le r\le m^2).}                                   \tag{2}
~~~

The exceptional primes are independent of $y,z,r$. Thus (1) holds with a growing integer $b$ of order $(\ln m/\ln\ln m)^3$ by the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md), taking the constant sufficiently large. The outstanding step is to replace this choice by one fixed integer.

## The list of possible lifts

By [the ordinary estimates (2)–(4)](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set), the common field $F=\mathbb Q(\beta)$, of degree $d\le 2K/v$, works at $v=\ln\sqrt2+L/2$ with $K=S+O(\eta S)$. Every $a$ with $`|B+aB|\le |B|^{3/2}`$ and $a\ne0$ has a lift $\ell(a)\in F$ reducing to $a$ at one common prime above $p$, with

~~~math
                   d h(\ell(a))\le(1+O(\eta))\ln\frac{|B+aB|}{|B|}.
~~~

Here $h$ is absolute logarithmic Weil height. By choosing $\rho$ small enough, $v\ge1$, $K\le 3S/2$ and $d\le 3\rho m$. All the indicated lifts have $d h\le R=2\rho m$.

There are at most $\exp((4\ln3+o(1))\rho m)$ possible $\beta$, for fixed $\rho$ as $m$ tends to infinity. Indeed the [single-row cost at the lifted unit](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#the-height-of-a-multiplier) is $K$, so its log binary support at length $m$ is at most $2K\le3\rho m$. To get a short relation we use the sharper $K\le(1+O(\eta))S$ and choose $\rho$ small enough that $2K\le (5/2)\rho m$. The first $\lfloor4\rho m\rfloor$ positions alone have more binary words than this support has values, since $4\ln2>5/2$. Thus $\beta$ is a root of one of at most $3^{\lfloor4\rho m\rfloor}$ nonzero signed polynomials of that width.

In a fixed such field the number of nonzero elements $\gamma$ with $d h(\gamma)\le R$ is at most

~~~math
                       e^{5R+6d}.                                   \tag{3}
~~~

For clarity, the denominator ideal $\mathfrak b$ has norm at most $e^R$. The number of possibilities is at most $e^{2R}2^d$ by summing the inverse squared norms of integral ideals. The Euler product is at most $`\zeta(2)^d<2^d`$, since above each rational prime there are at most $d$ prime ideals and each has norm at least that rational prime.

For each embedding $\sigma$ round $`\ln^+|\sigma\gamma|`$ upwards to an integer $`n_\sigma`$, with conjugate embeddings counted twice. The sum is at most $R+d$, so there are at most $2^{R+2d}$ lists by counting weak compositions. For one list all candidates belong to $\mathfrak b^{-1}$, hence any nonzero difference has absolute norm at least $e^{-R}$. Divide the embedding coordinates by $`e^{n_\sigma}`$. The points lie in unit intervals in absolute value or unit disks, and the product of the absolute differences over the embeddings is at least $e^{-2R-d}$. Divide each real coordinate, including the two coordinates of a complex place, into intervals of length at most $e^{-(2R+d)/d}/2$. No two points fit a common box, so there are at most $8^d e^{2R+d}$ points. Multiplication of the three bounds proves (3).

## Transferring the long power

For every listed field, every pair $\gamma,\delta$ on its height list and every $1\le r\le m^2$, consider $\gamma^r-\delta$. If nonzero, its numerator ideal has log norm at most

~~~math
          d h(\gamma^r-\delta)\le (r+1)R+d\ln2=O(m^3).
~~~

Discard each $m$-bit rational prime below a divisor of this ideal. Each choice costs at most $O(m^2)$ such primes. The log number of choices is at most

~~~math
        4\rho m\ln3+2(5R+6d)+o(m)\le (100\rho+o(1))m .
~~~

The prime number theorem makes the discarded proportion exponentially small. At a remaining prime satisfying the premise of (2), take $\gamma=\ell(z)$ and $\delta=\ell(z^r)$. Their residues are nonzero and fulfill the power identity, so $\gamma^r=\delta$ exactly. Since $`\mathop{\mathrm{ord}}_p(z)>m`$ and the [number of roots of unity in the field](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set) is $o(m)$, $\gamma$ is nontorsion. Consequently $`r h_m\le r d h(\gamma)=d h(\delta)`$, proving (2).

## The two implications and an all-prime variant

If the infimum $`h_*`$ of positive log measures of algebraic units is positive, take an integer $`b>2\rho/h_*`$. For large $m$ the exponent $bm$ lies in the allowed range, and (2) proves (1) after the specified deletions.

If $`h_*=0`$, fix any positive integer $b$. Use the [construction with a fixed unit](the-abel-bound-for-two-rows-without-a-prefix-condition.md#why-either-absolute-bound-suffices) there with exponent $4b$ in place of $b$. At a positive proportion of primes of each sufficiently large bit length it gives $`S\ge 4bm H_0`$ with fixed $`H_0>0`$, and

~~~math
             \ln\frac{|B+z^jB|}{|B|}\le jH_0+O(\ln m).
~~~

Thus both counts in (1) are at most $`|B|^{3/2}`$. This proves the equivalences, including on any unbounded sequence of lengths.

At **every** prime one can instead take any strictly increasing addition chain from $1$ to $bm$, meaning that every exponent after the first is a sum of two earlier entries, possibly equal. Binary expansion produces such a chain with $O(\ln(bm))$ entries by doubling and adding one when needed. Test whether at least one count along this chain exceeds $`|B|^{3/2}`$. If none does, [the short product identities](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-finite-statistic-at-the-full-width) already imply $\ell(z^{bm})=\ell(z)^{bm}$ by induction. Hence the bound in (2) holds at $r=bm$ with that premise and no deletions. The same construction in the zero-infimum case defeats every increasing chain, so this all-prime version is also equivalent.
