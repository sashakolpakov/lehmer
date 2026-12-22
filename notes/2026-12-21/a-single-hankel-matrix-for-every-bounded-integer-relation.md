# A single Hankel matrix for every bounded integer relation

## Two finite questions

For an $n$-bit prime $p$ and $x$ of order at least $n$ put $v=(1,x,\ldots,x^{n-1})$ over $`\mathbb F_p`$. Use an integer word $`z_0,\ldots,z_{2n-2}`$ with $`|z_i|\le n`$ and the Hankel matrix

```math
                       A_{ij}=z_{i+j}\qquad(0\le i,j\lt n).
```

Require $v$ to belong to the row span of $A$ modulo $p$.

**Each of these statements is equivalent to uniform exponential growth of ordinary subset sums.**

1. There is an absolute $c>0$ such that $`\mathop{\mathrm{rank}}_{\mathbb F_p}A\ge cn/\ln n`$ for all such inputs at all sufficiently large $n$.
2. For some absolute positive integer $k$, every such input at all sufficiently large $n$ admits $u\in\mathbb Z^n$ with

```math
             \|u\|_\infty\le n^k,\qquad v u=0\bmod p,
                             \qquad Au\ne0\text{ over }\mathbb Z .    \tag{1}
```

One may restrict both questions to $x$ of order greater than $p^{1/3}$ and entries $`|z_i|\le n^{1/2+\epsilon}`$ for any fixed $`0<\epsilon<1/2`$. The last test in (1) uses ordinary integer arithmetic.

A positive result in the second question only requires **one** short relation detected by **one** row. It also has a formulation without the Hankel requirement. For fixed $k$ form the finite set

```math
     Z_k=\{a\in\mathbb Z^n:\ \|a\|_\infty\le n,\quad
                 au=0\ \text{whenever }u\in\mathbb Z^n,
           \ \|u\|_\infty\le n^k\text{ and }vu=0\bmod p\}.
```

Uniform growth is equivalent to the existence of a fixed $k$ for which $v$ lies outside the span of $`Z_k`$ over $`\mathbb F_p`$ at every sufficiently large input. In fact it suffices that for every such input some two distinct elements of the original subset sum set cannot be distinguished by any of these integer rows, as proved below.

## Lower bounds from any family of rows

Let $Y$ denote the original subset sums. If $v$ is in the span of $r$ integer rows of entries bounded by $n$ in absolute value, then

```math
                    |Y|\le(2n^2+1)^r.                               \tag{2}
```

Indeed the $r$ integer dot products on a binary word determine the residue. This proves the first lower bound under growth. More precisely the [row budget inequality (2)](the-least-number-of-residues-with-a-budget-on-each-summand.md#a-lower-bound-using-just-the-number-of-residues) gives $`(3r/2)\ln n\ge(n-r)\min\{(\ln2)/3,h_{3r}\}`$, with $`h_D`$ the least positive log measure through degree $D$.

For the other test, assume every distinct pair in $Y$ is separated by a row of $`Z_k`$, with $k\ge3$. These rows give well-defined integer labels on $Y$ since each respects all equalities of binary words. In particular separation holds if their span modulo $p$ contains $v$. Put $b=2n^2+1$ and $l=\lfloor k/3\rfloor$. Then

```math
          (y_0,\ldots,y_{l-1})\longmapsto\sum_{j\lt l} b^j y_j
                 \quad\text{is injective on }Y^l.                    \tag{3}
```

Take any collision and choose binary representatives of the digits. Subtract the weighted words to form an integer vector $u$ with $`\|u\|_\infty\le b^l\le n^k`$ for $n\ge3$. Then every row in $`Z_k`$ kills $u$. Each label difference has absolute value at most $n^2$, so reducing modulo $b$ and dividing successively gives equality of all corresponding labels. Separation proves (3). Consequently

```math
                     \frac{\ln |Y|}{n}\le\frac{\ln p}{nl}.
```

Thus under uniform growth some fixed $k$ excludes separation at all sufficiently large inputs. In particular if (1) failed all rows of $A$ would lie in $`Z_k`$, contradicting its span condition.

## A common short integer word under failure

Suppose uniform growth fails. We prove that at arbitrarily large $n$ there is **one** word $z$, independent of the prime, working at $2^{n-o(n)}$ primes with some $x$ of order greater than $p^{1/3}$. It satisfies

```math
       \max_i|z_i|\le n^{1/2+o(1)},\qquad
        d:=\mathop{\mathrm{rank}}_{\mathbb Q}A=
                   \mathop{\mathrm{rank}}_{\mathbb F_p}A=o(n/\ln n).
```

For an integer $k=k(n)\to\infty$ the equivalence

```math
           vu=0\bmod p\quad\Longleftrightarrow\quad Au=0
                         \text{ over }\mathbb Z                       \tag{4}
```

holds for **every** $u\in\mathbb Z^n$ with $`\|u\|_\infty\le n^k`$. We give the construction and verify the span requirement separately.

By the [ordinary minimum equivalence](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments) take nontorsion algebraic units $\beta$ of degrees $d$ and positive log measures $H\to0$. Their degrees tend to infinity by finiteness in bounded degree. Write $P$ for the minimal polynomial and take

```math
          n=\left\lceil d\ln d/\sqrt H\right\rceil,\qquad
          k=\left\lfloor\sqrt{\frac n{d\ln n}}\right\rfloor .
```

Then $d\ln n=o(n)$ and $nH/d=o(\ln n)$. The [degree-one prime ideal count at a moving degree](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) gives $2^{n-o(n)}$ primes of the stated kind with $P(x)=0\bmod p$. The proof there needs only $`\ln(D_F d^d)=o(n)`$ for the absolute field discriminant $`D_F`$, and $H=O(1)$. These hold by $`D_F\le d^d e^{2dH}`$. In particular it applies with the present varying coefficient $1/\sqrt H$ in the choice of $n$.

Let $N=2n-1$. Consider the lattice of integral solutions of the recurrence $P$ through length $N$, on every window where the recurrence fits. It has rank $d$. Its covolume is at most

```math
                       N^{d/2}\exp(NH).                              \tag{5}
```

Indeed the orthogonal lattice consists of the fitting shifts of $P$ and their integer combinations, saturated by monicity. Equivalently a solution has the form $`z_i=f(\beta^i)`$ with $f:\mathbb Z[\beta]\to\mathbb Z$ additive, arbitrary on the first $d$ powers. Using the matrix of the conjugate powers and dividing by the absolute Vandermonde of the first $d$ columns gives the row volume in this integral basis. The Vandermonde has modulus at least one and Hadamard gives (5).

For clarity, the section of the unit cube $[-1,1]^N$ by any $d$-dimensional linear subspace has volume at least $(c/\sqrt{\ln(2N)})^d$. For a standard Gaussian on the subspace, every coordinate has variance at most one. By a union bound the cube of radius $\sqrt{2\ln(4N)}$ has Gaussian probability at least $1/2$. Bound the density by $(2\pi)^{-d/2}$ and scale down. Minkowski's convex body theorem applied to (5) now supplies a nonzero solution with

```math
            \max_i |z_i|\ll \sqrt{N\ln(2N)}\,e^{NH/d}
                               = n^{1/2+o(1)}.
```

### Rank and the two kernels

Extend the additive functional $f$ for this solution linearly to $\mathbb Q(\beta)$. The pairing $f(ab)$ is nondegenerate since multiplication by a nonzero element is invertible. Hence the leading $d$-by-$`d`$ minor of $A$ is nonzero. Its log absolute value is $O(d\ln n)=o(n)$ by Hadamard, so it is invertible modulo every prime under consideration. If $V$ has the power-basis columns of $1,\ldots,\beta^{n-1}$, then $`A=V^{\mathsf T} A_0 V`$ with $`A_0`$ this leading block. Since $V$ starts with an identity block, the row spans of $A$ and $V$ agree both over the rationals and modulo $p$. Evaluation of the basis at $x$ gives $v$ in that row span.

For an integer column $u$ in (4) let $`g(T)=\sum_{i<n} u_i T^i`$. If $g(\beta)\ne0$, the log absolute norm is at most

```math
                      d(k+1)\ln n+nH=o(n).
```

It cannot be divisible by the prime. Thus $vu=0\bmod p$ implies $Vu=0$ over the integers, hence $Au=0$. The reverse implication follows from the span condition. This proves (4), so the rows of the very same $A$ lie in $`Z_k`$ and separate all distinct subset sums. This proves the converses.

## An unconditional range for a witness

There is a simple bound for (1) when the modular rank $r$ is large. Take $b=\lfloor p^{1/r}\rfloor+1$ and choose $r$ columns of $A$ independent modulo $p$. More than $p$ words on those positions with digits from $0$ through $b-1$ give two with equal $v$-reading. Their difference is nonzero under $A$ even modulo $p$ if $r\ge2$, since $`b-1<p`$. For $r=1$ take $p$ times a column selector with nonzero image. Thus one can always find $u$ with

```math
                          \|u\|_\infty\le p^{1/r}.
```

This gives a polynomial-sized witness as soon as $r\gg n/\ln n$. Proving that a fixed polynomial works in the remaining ranks, or ruling out those ranks, is the open step.

For the matrices constructed under failure this general estimate is asymptotically sharp on a logarithmic scale. Let $T$ be the minimum sup norm in (1), omitting the constraint $`\|u\|_\infty\le n^k`$. Then

```math
          \frac{\ln p-nH}{d}-\ln n\le\ln T\le\frac{\ln p}{d}.
```

Indeed $Au\ne0$ implies $g(\beta)\ne0$, while $vu=0\bmod p$ makes its norm divisible by $p$. Bound the absolute norm by $(nT)^d e^{nH}$. Since $H\to0$ and $d\ln n=o(n)$, this gives $\ln T\sim (\ln p)/d$ uniformly at the selected primes.
