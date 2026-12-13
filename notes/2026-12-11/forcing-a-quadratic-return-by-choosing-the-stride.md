# Forcing a quadratic return by choosing the stride

Let $n=\lfloor\log_2p\rfloor$, $j=\lfloor\log_3 n\rfloor$ and let $D_{n,x}(t)$ be the least number of signed additions of the powers $1,x,\ldots,x^{n-1}$ that sum to $t$ in the prime field. The binary subset sums of those powers form $S_n(x)$. Consider the one inequality

```math
                 D_{n,x}((2-x^{2a})^j)\le 2^j.                         \tag{1}
```

The binomial expansion has coefficient one-norm $3^j$ and fits in the original window when $2aj<n$. The test uses at most $2^j$ additions, with $2^j\le n^{\log_3 2}$. For any specified function $A(n)\to\infty$, however slowly, the following assertions are equivalent.

1. Lehmer's conjecture holds.
2. There is an absolute $c>0$ such that, on a set of primes of relative natural density one, every $x$ of order greater than $n^2$ satisfying (1) at some $1\le a\le A(n)$ has $|S_n(x)|\ge p^c$.

For a **fixed** cap $A$, the second assertion is true with $c$ depending on $A$. More quantitatively, for any fixed $B>0$, outside a set of primes of relative density zero, at every mark of order greater than $n^2$, a witness to (1) with $1\le a\le n^B$ gives

```math
       \frac{\ln |S_n(x)|}{n}\gg
             \left(\frac{\ln\ln(4+a)}{\ln(4+a)}\right)^3 .              \tag{2}
```

The implied constant can be chosen independent of $B$. The prime threshold and exceptional set can depend on $B$. The unproved requirement is a positive lower bound independent of the witness stride for some unbounded cap. The argument below establishes existence of the inexpensive representation at every fixed algebraic unit, in all signatures.

## A witness at every fixed algebraic unit

Fix a nontorsion algebraic unit $y$ of degree $d$. By putting the angle vectors for the consecutive powers of $y^2$ in $5^d$ equal torus boxes (five intervals per coordinate), there is a stride $1\le a\le5^d$ at which the arguments of **all** conjugates of $y^{2a}$ are within $2\pi/5$ of zero. If $z$ is any conjugate of $y$, write $v=z^{2a}$. Then

```math
                    R=\max_z\frac{|2-v|}{\max(1,|v|)}<2 .
```

Indeed $\cos(2\pi/5)>1/4$. For $|v|\le1$ expand $|2-v|^2=4+|v|^2-4|v|\cos(\arg v)<4$. For $|v|\ge1$ put $u=1/|v|$. The squared ratio is $1+4u^2-4u\cos(\arg v)$, strictly below four by convexity and the endpoint bounds on $[0,1]$.

Use $m=2aj+1$ original sites. There is an integer representative of $(2-y^{2a})^j$ of cost at most $C_y R^j+O_y(m)$. To see this, interpolate separately at each conjugate using its degree-$`(d-1)`$ Lagrange cardinal polynomial. For an outside conjugate $z$, multiply its cardinal polynomial by $(T/z)^{m-d}$. The resulting real interpolant has degree below $m$ and one-norm at most $C_y R^j$ for $m\ge d$; the extra factor $|z|^{d-1}$ is fixed. Conjugate pairs give real coefficients together. Subtract the interpolant from the original integer polynomial, divide by the monic minimal polynomial and round the real quotient coefficientwise to the nearest integers. Subtracting the resulting integer multiple from the original word costs at most $`C_y R^j+(m-d)\|P_y\|_1/2`$. For this fixed $a$ the cost is less than $2^j$ for all sufficiently large $j$. At the specified $j=\lfloor\log_3 n\rfloor$ we have $m\le n$ eventually. Every reduction of $y$ inherits the representation. [General interpolation and rounding](which-short-dual-characters-detect-the-coefficient-cost-of-a-chosen-residue.md)

If Lehmer fails, choose a fixed nontorsion unit with $\log_2 M(y)<c/2$. At every reduction, $|S_n(x)|\ll_y n^d M(y)^n<p^c$ for large $p$, by packing the integral word values in the fixed embedding lattice. Completely split primes have positive density. Outside a density-zero set they give reductions of order greater than $n^2$: the product of the nonzero norms of $y^k-1$ for $k\le n^2$ has logarithm $O_y(n^4)$ per dyadic interval. The fixed stride eventually lies under the specified cap. This contradicts assertion 2. Conversely, under Lehmer, Theorem 4(c) of the published finite-field equivalence gives a uniform lower bound outside a density-zero set even without (1). Its degree convention includes the constant and final site; removing one site can cost at most a factor of two, absorbed by decreasing the exponent. [Breuillard and Varjú, Theorem 4 and Lemma 5](https://arxiv.org/pdf/1810.13363#page=3)

The equivalence also holds if the prescribed exponent $j=j(n)$ tends to infinity arbitrarily slowly, with $j(n)\le\lfloor\log_3 n\rfloor$. For the fixed unit and fixed stride in the proof, interpolation still beats $2^j$ eventually and its width fits. The finite-field implication under Lehmer is unchanged. The same witness sieve and half-plane argument below give (2) for every such choice. In fact one may sieve all $1\le j\le\lfloor\log_3 n\rfloor$ simultaneously at the cost of this many norm tests.

## Every lifted witness places the conjugates in one half-plane

Let $h=n^{-1}\ln |S_n(x)|$. For small $h$, the inverse for the largest binary atom at a high-order mark supplies a nontorsion unit label $y$ reducing to $x$, with degree $d\le n+1$ and logarithmic Mahler measure $H\le Ch$. Indeed the largest atom is at least $1/|S_n(x)|$. We choose the small threshold on $h$ so $y$ is reciprocal by Smyth's nonreciprocal lower bound. [Every-prime inverse, equation (2)](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)

All witnesses in (1) lift to this label on a common set of primes of relative density one. On the dyad with the same $n$, the bounded-measure label list has $\exp(O(n/\ln n))$ entries. The number of possible integer coefficient vectors of width $n$ and cost at most $s=2^j$ is at most $2^s\binom{n+s}{s}=\exp(o(n))$. For each label, vector $U$ and $a\le n^B$, a nonzero norm of $(2-y^{2a})^j-U(y)$ has logarithm polynomial in $n$. This follows by bounding it by $(3^j+s)^d M(y)^{\max(2aj,n-1)}$. Discarding all dyadic prime divisors of the nonzero norms costs $\exp(o(n))$ primes. At every remaining prime the observed equality holds in the number field. [Bounded-measure label count](bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

At an inside conjugate $z$, the equality implies $|2-z^{2a}|^j\le2^j$. Hence $4\mathop{\mathrm{Re}}(z^{2a})\ge |z^{2a}|^2>0$. Reciprocity transfers the positive real part to each outside conjugate. There is an absolute height cost for this half-plane condition, with an elementary constant:

```math
                           2a H\ge d\ln(2)/294 .                        \tag{3}
```

Use $P(T)=(T^2+1)(T^2-T+1)(T-1)^2$. For $|z|=1$ and $\mathop{\mathrm{Re}} z\ge0$, put $u=z+z^{-1}\in[0,2]$. Then $|P(z)|=|u(u-1)(u-2)|\le2/(3\sqrt3)<1/2$. The coefficient one-norm of $P'$ is $72$. For $w$ in the right half-disk with $r=|w|>0$, radial comparison gives $|P(w)|\le 1/2+72(1-r)\le\exp(144|\ln r|)/2$. For $r>1$, reciprocity of $P$ gives the same upper bound multiplied by $r^6$. The nonzero norm of $P(y^{2a})$ has modulus at least one, since $P$ has only torsion zeros. Summing these logarithms over the $d$ embeddings, the sum of the positive log radii of $y^{2a}$ is $2aH$ and the sum of their absolute values is twice that. This proves (3), including when powering reduces the degree.

The known optimal bound for the whole right half-plane improves (3) to $2aH/d\ge\ln(1.12933793\ldots)$. Indeed $2aH/d$ is the absolute logarithmic height of $y^{2a}$, even when its field is smaller. Apply Rhin and Smyth's sector theorem to its nontorsion minimal polynomial. The elementary constant above suffices for (2). [Rhin and Smyth, sector theorem](https://doi.org/10.1090/S0025-5718-1995-1257579-6)

Thus $d\ll aH\ll a$ at a small-support mark. Dobrowolski's bound $H\gg(\ln\ln(4+d)/\ln(4+d))^3$ and $H\le Ch$ give (2); the bounded-degree cases have a fixed positive lower bound. This proves the fixed-cap assertion. [Dobrowolski, *On a question of Lehmer and the number of irreducible factors of a polynomial*](https://doi.org/10.4064/aa-34-4-391-401)

## Exactly how many strides work at a Salem number

Fix a Salem number $\beta>1$, write $H=\ln\beta$, and let $r=(\deg\beta-2)/2$. Use the same $j=\lfloor\log_3 n\rfloor$. Count the positive integers $a$ for which $(2-\beta^{2a})^j$ has an integer representation of cost at most $2^j$ in the first $n$ powers, including the constant. Over **all** strides this count satisfies

```math
    \#\{a\ge1:\ D_{n,\beta}((2-\beta^{2a})^j)\le2^j\}
        \ \sim\ \left(\frac{\arccos(1/4)}{\pi}\right)^r
                           \frac{\ln j}{2H}.                            \tag{4}
```

Here $D_{n,\beta}$ denotes the integer coefficient cost in the number field. In particular the total grows on the scale $\ln\ln n$. If $\beta<2$ and $n=\lfloor\log_2 p\rfloor$, the same asymptotic holds at **every sufficiently large reducing prime** when counting all strides with $2aj<n$. All implicit limits in (4) hold for fixed $\beta$.

Write $z_1,\ldots,z_r$ for one member from each neutral pair. The angles of these numbers together with $2\pi$ are rationally independent. Indeed if a product of powers of the $z_i$ is torsion, send $z_i$ to $\beta$ by a Galois automorphism. The inverse of $z_i$ goes to $\beta^{-1}$, and all the other selected numbers stay neutral. Absolute values force the exponent at $i$ to vanish. The vectors of arguments of $(z_1^{2a},\ldots,z_r^{2a})$ thus equidistribute on the full torus. A witness requires $|2-z_i^{2a}|\le2$ for all $i$. This is the arc $\cos(2a\arg z_i)\ge1/4$ at each place, of simultaneous density equal to the parenthesized factor in (4) raised to the $`r`$th power. [Akiyama and Tanigawa, *Salem numbers and uniform distribution modulo 1*](https://math.tsukuba.ac.jp/~akiyama/papers/Salem8.pdf#page=3)

There is also an upper endpoint for every successful stride. Put $b=\beta^{-1}$, $N=2^j$ and let $U$ be a witness. If $k=N-U(0)$, the total cost of its nonconstant terms is at most $k$. Evaluating at $b$ gives

```math
    0\le k/N\le \frac{1-(1-b^{2a}/2)^j}{1-b}
                         \le \frac{j b^{2a}}{2(1-b)} .                  \tag{5}
```

At each neutral $z$ this implies $|(2-z^{2a})^j/N-1|\le 2k/N$. Suppose $j b^{2a}\le(1-b)/4$. Taking logarithms of the moduli, using $|\ln u|\le2|u-1|$ for $|u-1|\le1/2$, gives $|\ln(|2-z^{2a}|/2)|\ll_\beta b^{2a}$. Consequently

```math
        |2(z^{2a}+z^{-2a})-1|=\big||2-z^{2a}|^2-4\big|
                                      \ll_\beta b^{2a}.                 \tag{6}
```

For $r\ge2$ the nonzero algebraic integer $2(\beta^{2a}+\beta^{-2a})-1$ has norm in $\mathbb Q(\beta+\beta^{-1})$ of absolute value at most $C_\beta\beta^{2a}(C_\beta b^{2a})^r$. The $r+1$ embeddings of this trace field correspond to the real pair and the $r$ neutral pairs because $\beta$ satisfies a quadratic equation over its totally real trace field and has a nonreal conjugate. The displayed upper bound tends to zero as $a\to\infty$, which is impossible for a nonzero norm.

For $r=1$ the two zeros $v$ on the circle of $2(T+T^{-1})-1$ are distinct and have $v+v^{-1}=1/2$. They are not algebraic integers, whereas $z^{2a}$ is a unit. For each fixed $v$ the lower bound for a nonzero linear form in logarithms gives $|z^{2a}-v|\gg_\beta (1+a)^{-C_\beta}$. Apply it to $2a\log z-\log v-2m\log(-1)$ with the nearest multiple of $2\pi i$, so $|m|=O(a+1)$. This polynomial lower bound also contradicts (6) for all sufficiently large $a$. Thus in every Salem degree a witness implies $2aH\le\ln j+O_\beta(1)$. [Baker–Wüstholz lower bound, Theorem 5.2.3](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2)

Conversely fix $0<\epsilon<1/4$. Take $2aH\le(1-\epsilon)\ln j$ and require every neutral conjugate to satisfy $|2-z_i^{2a}|\le2-\epsilon$. In the interpolation bound above, the normalized outside value $|2\beta^{-2a}-1|$ is at most one. The contracting value is $2-b^{2a}$. Hence

```math
       R^j/N\le\max\{(1-\epsilon/2)^j,\ \exp(-j^\epsilon/2)\}.
```

The constants in interpolation depend only on $\beta$; the width $2aj+1=O_\beta(j\ln j)$ is below $n$. The integral cost is therefore at most $N$ throughout this range for large $j$. The upper endpoint and the necessary arcs give the upper asymptotic bound in (4) by equidistribution. Counting the stricter arcs up to $(1-\epsilon)\ln j/(2H)$ and sending $\epsilon$ to zero gives the matching lower bound.

For the prime statement at $\beta<2$, a nonzero difference whose reduction vanishes would have norm divisible by $p$. When $2aj<n$ that norm is bounded by $(3^j+2^j)^{\deg\beta}\beta^{n-1}<p$ for all sufficiently large reducing primes, uniformly over the candidates. Every modular witness in this range lifts, and every native witness reduces. The native upper endpoint lies inside this range for large $n$, giving the asserted count. For a fixed stride alone, radical extensions can instead prevent even a one-addition saving at high-order reductions. [Fixed-stride obstruction](moving-radicals-preserve-the-exact-cost-of-a-quadratic-trace-power.md)

## A degree bound independent of the stride at Salem sources

If a Salem number of degree $d$ has **any native witness** of cost at most $2^j$, at any positive stride $a$ and any width, then

```math
                            d\ll\ln(2j).                                \tag{7}
```

The implied constant is absolute. To see the uniformity in the number field, take $r\ge2$ and keep the factor $1-b$ in (5). If $j b^{2a}>(1-b)/4$ we have $2aH<\ln j+\ln(4/(1-b))$. Otherwise the logarithm argument giving (6) bounds its left side by $32 b^{2a}/(1-b)$: use $|\ln(|2-z^{2a}|/2)|\le2 b^{2a}/(1-b)$ and $e^t-1\le2t$ for $0\le t\le1$. At the real embedding the trace factor has magnitude at most $4\beta^{2a}$. Its nonzero norm now gives

```math
              (r-1)2aH\le \ln4+r\ln(32/(1-b)).
```

Since $r/(r-1)\le2$, both cases imply $2aH\ll\ln(2j)+\ln^+(1/H)$ with an absolute constant (use $1-b=1-e^{-H}$). The half-plane bound (3) gives $d\ll 2aH$. Dobrowolski gives $\ln^+(1/H)\ll1+\ln\ln(4+d)$, so the last term can be absorbed for all sufficiently large $d$. Degree four satisfies (7) after increasing the absolute constant. This proves (7) for every Salem number, independently of its measure.

For the prime test with $j=\lfloor\log_3 n\rfloor$, a small-support mark whose inverse label is Salem therefore has $d\ll\ln\ln n$ after the simultaneous lift. The measure bound in terms of degree and $H\le Ch$ give a stride-independent lower bound for $h$ of order $(\ln\ln(5+\ln(2j))/\ln(5+\ln(2j)))^3$. This still tends to zero. The proof of (7) uses the single expanding conjugate of a Salem number in the trace norm.

At Lehmer's degree-ten Salem number $\tau$, the first successful stride is **exactly 17** for all sufficiently large $n$, including at all its sufficiently large reducing primes at natural width. For $1\le a\le17$, the numbers of neutral pairs with $\cos(2a\arg z)>1/4$ are, in order,

```text
1  1  1  1  2  1  1  3  3  2  2  3  1  1  1  1  4
```

There are no boundary equalities. The trace polynomial for $\tau+\tau^{-1}$ is $X^5+X^4-5X^3-5X^2+4X+3$. To verify the counts, reduce $C_0=2$, $C_1=X$, $C_{m+1}=XC_m-C_{m-1}$ modulo this polynomial and take the signs of $2C_{2a}-1$ on its four roots in $(-2,2)$. At $a=17$ all neutral inequalities are strict, the contracting value is less than two, and interpolation gives (1) eventually. At every preceding stride a neutral value alone rules it out. [Exact rational interval check](verify_first_affordable_stride_at_lehmer.py)

## How many conjugates can lie outside the circle in other signatures?

The argument gives a constraint for **every** nontorsion reciprocal algebraic unit with a native witness of cost at most $2^j$. If $m$ conjugates lie strictly outside the unit circle, counted individually, then

```math
                              d\ll m\ln(2mj) .                          \tag{8}
```

There is no restriction on the stride or the original width. Thus a possible small-measure source with a bounded number of expanding conjugates has the same logarithmic degree control as in the Salem case. On the prime set of (2) this conclusion applies to the reciprocal label of each small-support mark with a witness.

For a proof put $r=d/2-m$, $b=\min_\sigma|\sigma y|$, $L=-\ln b$ and $H=\ln M(y)\le mL$ by reciprocity. We may assume $d>8m$, so $r>3m$. As above let $N=2^j$ and $k=N-U(0)$. Even if the smallest conjugate $v$ is nonreal, $\mathop{\mathrm{Re}}U(v)\le N-(1-b)k$. If $j b^{2a}\le (1-b)/16$, the binomial theorem gives

```math
       |N-U(v)|/N\le (1+b^{2a}/2)^j-1\le j b^{2a}.
```

It follows that $k/N\le j b^{2a}/(1-b)$. At every neutral $z$, the same logarithm argument as in (6) now gives $|2(z^{2a}+z^{-2a})-1|\le C b^{2a}/(1-b)$ for an absolute $C$. In the trace field $\mathbb Q(y+y^{-1})$ the embeddings correspond to reciprocal pairs: inversion gives a nonidentity automorphism of $\mathbb Q(y)$ and $y$ is quadratic over the trace field. The $m$ remaining pairs each contribute at most $5|z|^{2a}$ to the norm of $2(y^{2a}+y^{-2a})-1$, taking $|z|>1$. This algebraic integer is nonzero because $y^{2a}+y^{-2a}$ cannot be the nonintegral rational number $1/2$. Its norm gives

```math
          1\le 5^m e^{2aH}\big(C b^{2a}/(1-b)\big)^r .
```

Because $H\le mL$ and $r>3m$, it follows that $2aL\ll1+\ln^+(1/L)$ in this case. In the complementary case the defining inequality gives $2aL\le\ln(16j/(1-b))$. The half-plane bound therefore yields $d/m\ll\ln(2j)+\ln^+(1/L)$. Now $L\ge H/m$ and Dobrowolski gives $\ln^+(1/H)\ll1+\ln\ln(4+d)$. Writing $d=mt$, the last double logarithm is $O(\ln(2m)+\ln\ln(4+t))$; its $t$-dependent part can be absorbed in the bound for $t$. This proves (8).
