# A single power removes all short signed relations

For every integer $r\ge 2$ we construct an exponent $`M_r`$ depending **only on the cost bound** $r$. If $\alpha$ is a nontorsion algebraic unit and no quotient of distinct conjugates is torsion, then

~~~math
       \boxed{\displaystyle
          F(\alpha^{M_r})\ne0
           \quad\text{for every }0\ne F\in\mathbb Z[T]
                         \text{ with }\|F\|_1\le r .}                \tag{1}
~~~

Here $`\|F\|_1`$ is the sum of absolute coefficients. There is **no restriction on the degree**. We can take $`\ln M_r=O(r)`$. In particular one can enforce (1) for a growing $r$ while keeping the log Mahler measure small. This lets us work with a whole geometric progression in the [two-position chain](a-two-position-chain-interpolates-coordinate-capture.md#an-unbounded-threshold-on-the-full-list).

## Gaps in a minimal relation

Write $d=\deg\alpha$ and $H=\ln M(\alpha)>0$. Every $\alpha^v$ for a positive integer $v$ has degree $d$, since the conjugate powers are distinct. Its log measure is $vH$.

Write an integer relation on $\alpha^v$ as a signed sum of $\ell$ terms, allowing multiplicity and cancelling opposite terms at one exponent. Call the relation primitive when it contains no nonempty proper zero subsum. If $g$ is the gap between two successive distinct exponents of a primitive relation, then

~~~math
                          gvH\le d\ln\ell .                           \tag{2}
~~~

Indeed divide the sum up to the gap by the last power used there. It is a nonzero algebraic integer since the base is a unit. At an embedding sending $\alpha$ to $\gamma$ with $`|\gamma|\ge1`$ its absolute value is at most $\ell$. For $`|\gamma|<1`$ use the negative of the remaining sum, giving at most $`\ell|\gamma|^{vg}`$. The product of all contracting radii is $e^{-H}$. The absolute norm is at least one, proving (2). Thus after removing the initial monomial a primitive relation of cost at most $r$ has degree at most $rd\ln r/(vH)$.

## Descent through prime powers

Put $`D=\mathop{\mathrm{lcm}}(1,2,\ldots,r)`$, take a prime $`2r^2\ln r<q<4r^2\ln r+2`$ by Bertrand's postulate, and set

~~~math
                            M_r=qD^2 .
~~~

For the size estimate, primes in $(2^{i-1},2^i]$ divide $\binom{2^i}{2^{i-1}}\le 2^{2^i}$. Summing to the first power of two at least $y$ gives $`\sum_{p\le y}\ln p\le4y`$ for $y\ge2$, summing over primes. Thus

~~~math
             \ln D=\sum_{1\le h\le\log_2 r}\sum_{p\le r^{1/h}}\ln p
                      \le 4r+O(\sqrt r\ln r),
       \qquad \ln M_r\le (8+o(1))r .
~~~

Write $`U_v`$ for the monic minimal polynomial of $\alpha^v$. For a prime $p$ and $`b=v_p(mp)`$ we will need

~~~math
                       U_{mp}\equiv U_m\pmod {p^b}.                 \tag{3}
~~~

Here is a direct proof. The coefficients up to sign are elementary symmetric functions of the $d$ conjugate powers, since these powers are distinct. Hence each is the trace of the $`v`$th power of a fixed integer matrix, the appropriate exterior power of the companion matrix of $`U_1`$. It suffices to show that for every integer matrix $C$,

~~~math
           \mathop{\mathrm{tr}}(C^{p^b})\equiv
             \mathop{\mathrm{tr}}(C^{p^{b-1}})\pmod{p^b},
~~~

taking $C$ to be the matrix raised to the $p$-free part of $mp$. Expand each trace as a sum over cyclic words of matrix indices with a marked start, weighted by the product of successive entries including the closing edge. Group by primitive period and rotation. For a primitive cycle of length $p^i$, $`i<b`$, with weight $w$, the difference is

~~~math
                p^i\big(w^{p^{b-i}}-w^{p^{b-1-i}}\big).
~~~

This is divisible by $p^b$, by Fermat's congruence followed by induction since taking $`p`$th powers raises congruence modulo $p^a$ to congruence modulo $p^{a+1}$ for $a\ge1$. Cycles of full period $p^b$ already have a factor $p^b$ from rotation. This proves (3).

Suppose (1) fails. Take one primitive zero subsum, remove its initial monomial and denote its polynomial by $P$. It is nonzero, of cost at most $r$, and

~~~math
             P(\alpha^{M_r})=0,\qquad
             \deg P\le rd\ln r/(M_r H).
~~~

We claim that the **same polynomial** vanishes at $\alpha^m$ for every $D\mid m\mid D^2$. First remove the prime $q$ from $`M_r`$ to reach $D^2$. Then remove prime factors in any order while retaining divisibility by $D$. At each step from $mp$ to $m$ we have $m\le D^2$ and

~~~math
                   p^b\ge p^{v_p(D)+1}>r
~~~

by the choice of the least common multiple. Since $`U_{mp}`$ divides $P$ integrally, (3) gives $P(\alpha^m)\in p^b\mathbb Z[\alpha]$. A nonzero value would have absolute norm at least $(r+1)^d$. But

~~~math
       |N(P(\alpha^m))|
             \le r^d\exp(mH\deg P)
             \le \big(r\exp(r\ln r/q)\big)^d
             < (r+1)^d
~~~

since $\ln(1+1/r)>1/(2r)$. This proves the descent, including at ramified primes.

Write $`P(T)=\sum_{i=1}^u c_i T^{e_i}`$ with distinct exponents and $u\le r$. Every $aD$ for $1\le a\le u$ divides $D^2$. Hence

~~~math
                \sum_{i=1}^u c_i\big(\alpha^{De_i}\big)^a=0
                               \qquad(1\le a\le u).
~~~

The bases $`\alpha^{De_i}`$ are nonzero and distinct by nontorsion. The matrix is a Vandermonde matrix times an invertible diagonal matrix, a contradiction. This proves (1).

## A growing exclusion in the prime cycle

At a prime of bit length $n$ and a multiplier $x$ of order at least $n$ let $S$ be the log in base two of the number of distinct binary sums of $1,x,\ldots,x^{n-1}$. Set $s=S/n$, $A=\ln(1/s)$ and, for $A$ sufficiently large,

~~~math
                          r(A)=\left\lfloor
                            A/32\right\rfloor.
~~~

If uniform exponential growth fails, there are inputs with $s\to0$ and order above $p^{1/3}$ having **no nonzero relation of cost at most $r(A)$** in the entire list. In particular all unordered sums with repetition of at most $\lfloor r(A)/2\rfloor$ entries have distinct values for distinct multisets, including comparisons across different lengths.

To prove this take [strict degree records](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums) with $H\to0$ as in the [choice of powers](one-parity-deletion-at-the-same-word-length.md#choosing-powers-with-no-degree-loss). Write $L=\ln(1/H)$ and choose $r=r(L)$. Then

~~~math
     \ln M_r\le (1/4+o(1))L,\qquad
     \beta=\alpha^{M_r},\qquad H'=\ln M(\beta)=M_r H\to0 .
~~~

Use [arbitrarily long reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) now at $\beta$. Choose $n$ so large that $d/H'\le\ln n$, $r\le\ln n$ and $s\sim H'/\ln2$. Then $`A=L-\ln M_r+\ln(\ln2)+o(1)\le L`$, so $r(A)\le r$. Every relation of cost at most $2n$ on the list lifts to $\beta$ by the norm bound $`e^{nH'}(2n)^d<p`$. Equation (1) proves the assertion.

In fact every primitive relation of cost at most $2n$ on these lists has all successive gaps at most

~~~math
               G=\lceil\ln n\cdot\ln(2n)\rceil                      \tag{4}
~~~

by (2). Primitivity transfers because all subsums transfer. This gives two simultaneous restrictions, a growing lower bound on the cost and an upper bound on gaps even in much longer relations. The exclusion alone gives only subexponentially many distinct small sums at the chosen widths.

## Prescribing the support rate and the cost independently

In fact one can fix the support rate in a small interval **before** choosing the cost bound. The following order of quantifiers is useful for the [half-length comparison](a-two-position-chain-interpolates-coordinate-capture.md#unbounded-doubling-inside-each-fixed-band).

Assume failure of uniform exponential growth. For every sufficiently large integer $m$, for every fixed integer $r\ge2$, there are arbitrarily large inputs with

~~~math
      m\le A\lt m+1,\qquad \mathop{\mathrm{ord}}_p(x)>p^{1/3}
~~~

having no nonzero signed relation of cost at most $r$ in the full list. Moreover we can replace the gap bound (4) on these inputs by

~~~math
          G_0=\left\lceil\ln\ln n\cdot\ln(2n)\right\rceil .
~~~

Here is the proof by contradiction. Otherwise there are bad bands $m\to\infty$ with a chosen cost $`r=r_m`$ and a width cutoff $`N_m`$ beyond which no such inputs exist. For each band put $h=(\ln2)\exp(-m-1/2)$. Choose a strict record so small that $`M_r H\le h/m`$. Take

~~~math
             v=\left\lfloor h/(M_r H)\right\rfloor,\qquad
             \beta=\alpha^{vM_r}.
~~~

The exclusion (1) survives **every further positive power**, since a relation $F$ would give $F(T^v)$ of the same cost. Also $H'=\ln M(\beta)$ satisfies $(1-1/m)h\le H'\le h$. Take the long reductions with $`n>N_m`$, $n>r$, $d/H'\le\ln\ln n$ and $s\sim H'/\ln2$, possible as $H'\to0$. They give $A=m+1/2+o(1)$, with the asserted absence of relations and the new gap bound by (2). This contradicts the choice of the bands.

This argument only uses the support asymptotic along measures tending to zero. It never needs a uniform error estimate with a prescribed positive measure held fixed.
