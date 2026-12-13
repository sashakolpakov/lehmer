# What primality adds to the local tests on a geometric prefix

For every $0<\theta<1$ there are cyclic groups of order $N\to\infty$ and multipliers $x$ of order $N^{1-o(1)}$ with the following properties at the width $a=\lfloor\log_2\lceil\log_2 N\rceil\rfloor$. The largest subset of positions with distinct binary sums has size $a^{\theta+o(1)}$. The same estimate holds for the largest mask passing the nonempty dyadic test, which limits the total weight $2^{-|S|}$ of the nonempty subsets at each endpoint to one. Every signed relation uses more than $a^{\theta/2+o(1)}$ positions, and the alternating sum on **every proper cube** of exponent positions is nonzero.

The moduli are prime powers. Their binary endpoint partitions are exactly equality of a list of binomial moments. For a prime-field geometric prefix we construct two binary words with the same prescribed moments and different endpoints. The uniform positive-density question at prime moduli remains open. [Prime-field criterion](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

## The prime-power construction

Put $\gamma=\theta/2$. For integers $d\to\infty$, set $U=\lceil d^{1/\gamma}\rceil$ and choose a prime $B$ between $2^{2^U}$ and $2\cdot2^{2^U}$ by Bertrand's postulate. Set $N=B^d$ and $x=1+B\bmod N$. Then $a=U+O(\log d)$, $d=(1+o(1))a^\gamma$ and $B>a^{d+1}$. The valuation identity $v_B((1+B)^j-1)=1+v_B(j)$ follows from the binomial theorem, first for $j$ coprime to $B$ and then by successive $`B`$th powers. Thus the order of $x$ is $B^{d-1}$.

For any signed word $W(T)=\sum_{i<a}w_iT^i$, its reading is

```math
 W(1+B)\equiv\sum_{j=0}^{d-1}c_j B^j\pmod{B^d},
 \qquad c_j=\sum_{i\lt a}w_i\binom{i}{j}.
```

Each $|c_j|\le\binom a{j+1}<B$. Successively reducing modulo $B$ and dividing shows that this reading is zero exactly when $c_0=\cdots=c_{d-1}=0$, or equivalently when $(T-1)^d$ divides $W$ in $\mathbb Z[T]$. A relation with $h\le d$ nonzero coefficients at distinct indices would annihilate the first $h$ binomial polynomials at these indices. Their evaluation matrix has nonzero Vandermonde determinant divided by $\prod_{j<h}j!$, so no such relation exists.

A proper cube with positive steps $v_1,\ldots,v_h$ and initial position $s$ has $2^h$ distinct sites in the prefix. Its alternating reading comes from $T^s\prod_{i=1}^h(1-T^{v_i})$. Its order of vanishing at one is exactly $h\le\log_2 a<d$ for large $a$, proving the assertion for all these cubes.

Every binary word has between $0$ and $\binom a{j+1}$ inclusive as its $`j`$th moment. The number of distinct endpoints is therefore at most

```math
                  \prod_{j\lt d}\left(1+\binom a{j+1}\right)
                    \le\exp\big(O(d^2\ln(2a))\big).
```

A passing mask of size $r$ requires at least $(3/2)^r-1$ endpoints, by adding the weights of all its nonempty subsets. Thus $r=O(d^2\ln(2a))$.

For the matching power exponent, take all primes $\ell\in[\gamma d/4,\gamma d/2]$. Write $\zeta$ for a primitive $`\ell`$th root of unity. If a signed return $W$ has $W(\zeta)\ne0$, divisibility by $(T-1)^d$ makes the absolute integer norm of $W(\zeta)$ a multiple of $\ell^d$. Each conjugate has absolute value at most $a$, so this norm is at most $a^{\ell-1}$. But $d\ln\ell>(\ell-1)\ln a$ for all sufficiently large $d$ in this range, since $\ln d/\ln a\to\gamma$. Hence $\Phi_\ell$ divides every signed return. The product of these distinct cyclotomic polynomials has degree $L\gg_\gamma d^2/\ln d$ by the prime number theorem, and $L\le d^2<a$ eventually. The first $L$ powers are dissociated. Together the two bounds give the claimed exponent for both mask sizes.

At $B=2^{127}-1$, $d=3$, the actual width is eight. Exact enumeration of all 256 binary words gives 247 different endpoints, maximum dissociated size seven and maximum dyadically passing size eight. The shorter width seven gives 126 endpoints from 128 words. These counts agree using either modular powers or the first three integer binomial moments.

## Copying the same binary partition into a prime group

At each of the widths $a$ above, choose a prime $p$ strictly between $2^{2^a}$ and $2^{2^a+1}$. Then $\lceil\log_2p\rceil=2^a+1$ and its test has exactly width $a$. Put $b=2(a+1)^{d+1}$ and take the following **distinct residues**, in their given order:

```math
                  y_i=\sum_{j\lt d}b^j\binom ij\pmod p,
                         \qquad 0\le i\lt a .
```

Their integer representatives are positive and strictly increasing for $d\ge2$. Indeed $b^d=\exp(O(d^2\ln(2a)))<p$ for large $a$, and even the sum of all $y_i$ as integers is less than $b^d$. For any signed difference its $`j`$th coefficient in base $b$ is $c_j$ above, with $|c_j|<b$. Reduction modulo $p$ creates no zero other than integer zero, which by successive reductions modulo $b$ requires all $c_j=0$. These positions in the prime cyclic group therefore give the same entire binary partition, every mask and every weighted fiber as the prime-power orbit. They are values of a polynomial in $i$ of degree $d-1$ over $\mathbb F_p$. The agreement bound below shows that genuine high-order geometric powers can match only $O(\sqrt{ad})=o(a)$ of these positions.

In the width-eight example, $p=2^{256}+297$ and $b=13122$ give the same 247 classes, with the same binary words in each class.

## Tests on a true prime-field orbit

Given any $d\ge1$, there is a fixed nonzero signed polynomial $F$ of width $m=O(d^2\ln(2d))$ divisible by $(T-1)^d$. Indeed the moment count above at length $m$ is at most $(2m)^{d(d+1)/2}$, less than $2^m$ for $m=\lceil C d^2\ln(2d)\rceil$ with sufficiently large absolute $C$. Take the difference of two colliding binary words. For a prime $p$ and $x\in\mathbb F_p^\times$ of order at least $m$, some $F(x^k)$ with $1\le k\le m$ is nonzero. These are $m$ distinct arguments in a field and $F$ has degree less than $m$. Each $F(T^k)$ still vanishes to order at least $d$ at one. Its positive and negative supports consequently give the required two binary words, at width at most $m(m-1)+1$.

At the double-logarithmic width $a$ the list of tested strides can be much shorter. Take $x$ of order at least $\lceil\log_2p\rceil$. There is an absolute constant $C_1$ for which it suffices to test

```math
    1\le k\le K=\left\lceil
         C_1\frac{\ln^4(2m)}{(\ln\ln(3m))^3}\right\rceil,
               \qquad 1+(m-1)K\le a .
```

If every test vanishes, the short-prefix lifting theorem supplies a nontorsion algebraic unit $\alpha$ with $F(\alpha^k)=0$ for every $k\le K$. Its degree is below $m$ by the test at $k=1$. Put $H=\ln M(\alpha)>0$. The powers have distinct absolute logarithmic heights $k h(\alpha)$, so their monic minimal polynomials are distinct factors of $F$. Each has log Mahler measure $kH/[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]\ge H$, since the relative degree is at most $k$. Jensen's inequality and Parseval would then give $K H\le\ln M(F)\le(\ln m)/2$. Dobrowolski's degree bound contradicts this at the displayed $K$, after adjusting $C_1$ for bounded degrees. In particular the list fits for $d\le\sqrt a/(\ln a)^3$ and all sufficiently large $a$. [Exact prefix lifting](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

There is also a direct test of pointwise agreement. Suppose $a\le\mathop{\mathrm{ord}}_p(x)$ and $G\in\mathbb F_p[T]$ is a nonzero polynomial of degree $e$. For $`S=\{0\le i<a:x^i=G(i)\}`$ one has

```math
                      |S|(|S|-1)\le 2e(a-1).
```

At distance $1\le h<a$ each agreeing pair forces $G(i+h)-x^hG(i)=0$. This polynomial has degree $e$ because $x^h\ne1$. The possible $i$ are distinct in $\mathbb F_p$, so there are at most $e$ such pairs at each distance. Summing proves the bound. Thus even agreement on a fixed positive fraction of the sites requires a polynomial of degree comparable to the entire prefix length.
