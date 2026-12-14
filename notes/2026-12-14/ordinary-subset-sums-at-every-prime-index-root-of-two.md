# Ordinary subset sums at every prime-index root of two

For an odd prime $`p`$, consider every prime $`\ell`$ and every $`x\in\mathbb F_p^\times`$ with $`x^\ell=2`$ and $`\ell\mid\mathop{\mathrm{ord}}_p(x)`$. Among the roots of $`x^\ell=2`$, the divisibility condition selects exactly those for which $`\langle2\rangle`$ has index $`\ell`$ in $`\langle x\rangle`$. At width $`t`$ the binary sums are $`\sum_{j=0}^{t-1}b_jx^j`$ with $`b_j\in\{0,1\}`$.

**For every prescribed integer width $`t(p)=o(\ln p)`$, a set of primes of relative density one has all $`2^{t(p)}`$ sums distinct at every such $`x`$, simultaneously for all prime indices.** At the width $`a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor`$, the exceptional primes have a convergent sum of reciprocals. If the prime index is at least $`a`$, the near-maximal frequency count also agrees with the independent-phase prediction to relative error $`o(1)`$ on such a prime set. [The two group cases at a prime return](the-binary-growth-exponent-at-prime-roots-of-two.md)

## A uniform bound for colliding primes

Write $`B(X,T)`$ for the number of primes $`X<p\le2X`$ at which at least one of these multipliers has a binary collision of width $`T`$. For $`X`$ sufficiently large and every integer $`2\le T\le(\ln X)/(2\ln3)`$,

~~~math
                   B(X,T)\ll\frac{X(T+\ln\ln X)}{(\ln X)^2}.             \tag{1}
~~~

The constant is absolute. Thus for every fixed $`0<\delta<1/(2\ln3)`$ the proportion of exceptional primes for $`T=\lfloor\delta\ln X\rfloor`$ in a large dyad is $`O(\delta)+o(1)`$. Width $`o(\ln p)`$ follows by taking the dyadic maximum of the prescribed widths. At width $`a`$, divide (1) by $`X`$ and sum over $`X=2^k`$ to get the convergent reciprocal sum. The same reasoning works, for instance, through width $`\ln p/(\ln\ln p)^{1+\epsilon}`$ for every fixed $`\epsilon>0`$.

To prove (1), put

~~~math
             L=\sqrt X\,3^{-T/2}(\ln X)^{-2},\qquad U=\sqrt X\ln X.
~~~

Here $`\ln L\ge(1/4-o(1))\ln X`$. A collision gives a signed polynomial $`W`$ with degree below $`T`$ and $`W(x)=0`$. Trim the initial zeroes and choose the sign so $`W`$ is monic with constant term $`\pm1`$. There are at most $`3^T`$ choices (pad the trimmed coefficient vector with zeroes). Every root of $`W`$ is an algebraic unit. Hence $`R(W,j)=\mathop{\mathrm{Res}}(W,Z^j-2)`$ is nonzero for every $`j\ge1`$. The root product and the coefficient norm bound $`M(W)\le\sqrt T`$ for the Mahler measure give

~~~math
               \ln |R(W,j)|\le T\ln3+j\ln M(W)\le T\ln3+(j/2)\ln T .
~~~

* For $`\ell\le L`$, the marked prime divides $`R(W,\ell)`$. Charging its weight $`\ln p\ge\ln X`$ to the product over all $`W`$ and even all integers $`1\le j\le L`$ gives $`O(3^T(LT+L^2\ln T)/\ln X)`$ primes. This is $`O(X/(\ln X)^2)`$ uniformly in the stated range, since $`3^T\le\sqrt X`$.
* For $`L<\ell\le U`$, each prime satisfies $`p\equiv1\pmod\ell`$. Brun–Titchmarsh gives $`O(X/(\ell\ln X))`$ primes per prime modulus $`\ell`$ since $`\ln(2X/U)\gg\ln X`$. On a dyadic interval $`[D,2D]`$ Chebyshev's bound gives $`\sum_{D\le\ell\le 2D}1/\ell\ll1/\ln D`$ over primes. The full sum over $`(L,U]`$ is therefore $`O((1+\ln(U/L))/\ln L)=O((T+\ln\ln X)/\ln X)`$. [Montgomery and Vaughan, *The large sieve*](https://doi.org/10.1112/S0025579300004708)
* For $`\ell>U`$, the positive integer $`s=(p-1)/\ell`$ is at most $`2\sqrt X/\ln X`$, and $`2^s=x^{p-1}=1`$ in the field. Every such $`p`$ divides $`\prod_{1\le j\le 2\sqrt X/\ln X}(2^j-1)`$. Its logarithm is $`O(X/(\ln X)^2)`$, giving $`O(X/(\ln X)^3)`$ primes.

The three counts prove (1). The assertion includes actual extensions at a positive proportion of primes. For example, at each $`p\equiv1\pmod 8`$ two is a square and at least one of its two square roots has order $`2\mathop{\mathrm{ord}}_p(2)`$, as follows by writing the roots in a generator of the cyclic group.

## Relative frequency count for long prime indices

For the width $`a`$ above write $`F(p,x)`$ for the fraction of $`\xi\in\mathbb F_p`$ with $`|\sum_{j<a}\exp(2\pi i\xi x^j/p)|\ge a-1`$. Except at $`O(X(\ln\ln X)^2\ln\ln\ln X/(\ln X)^2)`$ primes in a sufficiently large dyad, every prime-index root of two with $`\ell\ge a`$ satisfies, uniformly,

~~~math
 F(p,x)=(1+o(1))H_a,\qquad
 H_a=e^{1/4}\sqrt a\left(\frac{e}{\pi a}\right)^{a/2}(1+O(1/a)).
~~~

Here $`H_a`$ is the probability for $`a`$ independent uniform circle phases. The dyadic exceptional counts again give a convergent sum of reciprocal primes. The estimate includes extensions whose order exceeds $`\sqrt p`$.

To check the arithmetic input, let $`A`$ be the largest possible $`a`$ in the dyad, $`K=\lceil A^{12A}\rceil`$, and $`J=(2K+1)^A`$. Consider every nonzero integer polynomial $`W`$ of degree $`d<A`$ with coefficients of magnitude at most $`K`$. In the small-index sieve include $`R(W,j)`$ only for $`j>d`$. These integers are nonzero even for nonmonic $`W`$, since $`Z^j-2`$ is irreducible over $`\mathbb Q`$ by Eisenstein. Their log absolute values are at most $`A\ln3+j\ln(K\sqrt A)`$ by the same root product, including the leading coefficient in $`M(W)`$. Set $`L=\sqrt X J^{-1/2}(\ln X)^{-2}`$ and use the same $`U`$ as above. Now $`\ln J=O(A^2\ln(2A))`$ and $`J=X^{o(1)}`$. The first range contributes $`O(J(LA+L^2\ln(K\sqrt A))/\ln X)=O(X/(\ln X)^2)`$. The prime-modulus sum in the middle costs $`O(X(\ln J+\ln\ln X)/(\ln X)^2)`$, and the last range is unchanged.

Consequently for every surviving $`p,x,\ell`$ with $`\ell\ge a`$, the only coefficient vector of length $`a`$ in $`[-\lceil a^{12a}\rceil,\lceil a^{12a}\rceil]^a`$ vanishing at $`x`$ is zero. Every polynomial it could give has degree below this actual $`\ell`$, including when $`a`$ changes inside the dyad. Convolution with independent Fejér kernels of that cutoff makes the finite phase law exactly Haar on the $`a`$-torus. The linked smoothing estimate gives absolute error $`o(H_a/a)`$ at the indicated threshold, and the independent integral gives the displayed $`H_a`$. [Relative smoothing and evaluation of the independent integral](the-independent-phase-count-at-every-order-through-the-square-root-on-typical-primes.md#transferring-a-small-probability-at-relative-accuracy)

## Exact finite check

In $`257\le p<512`$ there are $`63`$ proper-index pairs $`(p,x)`$. Only $`p=331`$ has a binary collision of width five, at two of the ten proper-index eleventh roots. At that prime $`x=93`$ satisfies $`1+x+x^2+x^4=0`$ and $`x=107`$ satisfies $`1+x+x^2-x^3-x^4=0`$. The following census determines the prime index from the two exact orders. It also verifies the large-index divisibility used in the proof for every pair.

~~~python
from math import isqrt

def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))

def order(x, p):
    y, r = x, 1
    while y != 1:
        y, r = y*x % p, r+1
    return r

def subset_count(x, p, t):
    sums = {0}
    for j in range(t):
        step = pow(x, j, p)
        sums |= {(u+step) % p for u in sums}
    return len(sums)

pairs, collisions = [], []
for p in range(257, 512):
    if not prime(p):
        continue
    d = order(2, p)
    for x in range(1, p):
        r = order(x, p)
        ell, tail = divmod(r, d)
        if tail or not prime(ell) or pow(x, ell, p) != 2:
            continue
        assert (p-1) % ell == 0 and pow(2, (p-1)//ell, p) == 1
        pairs.append((p, x, ell))
        if subset_count(x, p, 5) < 32:
            collisions.append((p, x, ell))
assert len(pairs) == 63
assert sum(p == 331 and ell == 11 for p, x, ell in pairs) == 10
assert collisions == [(331, 93, 11), (331, 107, 11)]
assert (1 + 93 + 93**2 + 93**4) % 331 == 0
assert (1 + 107 + 107**2 - 107**3 - 107**4) % 331 == 0
~~~
