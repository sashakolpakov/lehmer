# Recovering the collision cost from one central coefficient

At an odd prime take $n$ consecutive powers of a nonzero $x$, starting at one. Use the [balanced return polynomial](one-central-coefficient-for-the-real-parts-of-the-roots.md#a-single-integer)

~~~math
  Q(z)=\sum_j N_j z^{n-2j},\qquad
  D(X)=(1-X)^{2n} Q\left(2\frac{1+X}{1-X}\right),
      \qquad E=(-1)^n[X^{2n}]D(X)^2 .
~~~

Here $`N_j`$ counts ordered pairs of disjoint $j$-sets with equal sums. Write $a$ for minus the natural log probability that two independent fair subsets have equal sums, and $A$ for the same cost requiring equal sizes as well. Put $`S=\ln|\Sigma|`$ for the log number of distinct ordinary subset sums.

## Quantitative comparison in both directions

There are absolute constants in

~~~math
                 \boxed{\displaystyle
               \ln(64^n/E)\asymp A \quad\text{at every width}.}      \tag{1}
~~~

At order at least $n$ we have

~~~math
                \boxed{\ln(64^n/E)\asymp a\asymp S.}                \tag{2}
~~~

The comparison (1) uses only finite Fourier analysis and relative entropy. In the regime $`n=\lceil\log_2p\rceil`$, $a/n\to0$ there is also the sharper [one-sided estimate](two-collision-bounds-for-the-central-coefficient.md#the-bounds)

~~~math
        \ln(64^n/E)\ \ge\ 2a+\tfrac12\ln n
                                    -O\big(1+a/\ln(n/a)\big).       \tag{3}
~~~

We will prove that the coefficient two is sharp on sufficiently long reductions under failure of uniform growth. The bound $S\gg n$ itself is still open.

## From a nearly full return to the coefficient

Use $P(\rho)$ for the probability of a balanced return when each site is independently zero with probability $\rho$ and otherwise gets a fair sign. Then

~~~math
     P(\rho)=\sum_j N_j \rho^{n-2j}\left(\frac{1-\rho}{2}\right)^{2j},
      \qquad 8^{-n}D(2\rho-1)=(1-\rho)^nP(\rho).                    \tag{4}
~~~

By reversal symmetry $E$ is the sum of the squares of the coefficients of $D$. Thus $`|D(X)|^2\le (2n+1)E`$ on the closed unit disk. If $A/n\le1/2$ choose $\rho=A/n$. By the [bound without a logarithmic loss](the-cost-of-filling-nearly-all-sites-with-a-balanced-return.md#no-logarithmic-loss-in-the-number-of-stages) the right side of (4) is at least $e^{-CA}$. Otherwise choose $\rho=1/2$, when $P(\rho)=e^{-A}$ gives the same conclusion. Since even agreement of sizes has probability $4^{-n}\binom{2n}n\ll n^{-1/2}$, and $A\ge\ln2$, the factor $2n+1$ can be absorbed. This proves $\ln(64^n/E)\ll A$.

For the other direction use the unit circle $X=(iu-2)/(iu+2)$ and put $v=4/(u^2+4)$. The [product formula](one-central-coefficient-for-the-real-parts-of-the-roots.md#a-pointwise-bound-on-the-imaginary-axis) gives

~~~math
  8^{-n}|D(X)|\le v^{n/2}\,\mathbb E
            \prod_i\sqrt{1-v\sin^2\theta_i},
        \qquad \theta_i=y+2\pi k x^i/p,
~~~

with $y$ a uniform angle and $k$ uniform modulo $p$. At $v\le1/2$ this is at most $2^{-n/2}$, and $A\le n\ln2$. At $v>1/2$ the product is at most $`\prod_i(1-\sin^2\theta_i/4)`$. By doubling angles its average equals the probability that a fair word and its independent bit flips at rate $1/8$ agree in sum and size. This is $K(3/4)$ in the [cube estimate](the-cost-of-filling-nearly-all-sites-with-a-balanced-return.md#the-upper-bounds). The same nonnegative-coefficient interpolation there gives $K(3/4)\le\exp(-A\ln(4/3)/(2\ln3))$. Parseval now proves (1).

If the order is at least $n$, take a largest set of $b$ sites with distinct subset sums. Every power on the list is a ternary combination of those $b$ powers by maximality. Hence $n\le3^b$ and $a\ge b\ln2$ by conditioning on the other sites of one word. Splitting each sum by its size gives $a\le A\le a+\ln(n+1)\ll a$. Finally $a\le S\le96a$ by the [binary comparison](../2026-12-21/the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count), which uses the [arbitrary-list bounds](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). This proves (2).

## The constant two on long reductions

For a nontorsion algebraic unit of degree $d$ and sufficiently small log measure $H>0$, count at the unit itself. The same result applies at an $n$-bit prime reduction when $`n^d e^{nH}<p`$, since then no nonzero signed difference can reduce to zero. Put

~~~math
                       \sigma=\frac{d\ln(6n)}n+e^{-c/H}
~~~

with a sufficiently small absolute $c>0$. For sufficiently small $\sigma$ we have

~~~math
     \boxed{\displaystyle
        \frac1{2n}\ln(64^n/E)=H+O(\sigma^{2/3}).}                    \tag{5}
~~~

Consequently on sequences with $H\to0$ and $d\ln(6n)=o(nH^{3/2})$, the left side is asymptotic to $H$ and to $a/n$. This includes [arbitrarily long reductions under failure of growth](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs), since the width may be made arbitrarily large at each fixed unit.

Write $B(X)=4^{-n}(1-X)^n Q(2(1+X)/(1-X))$. Then $B(0)=e^{-A}$ and $D(X)/8^n=((1-X)/2)^n B(X)$. For $`|X|\le1`$ one has $`|B(X)|\le1`$ by the product representation in characters. For $`|X|\le1`$, $`|1-X|\ge1/2`$, we claim

~~~math
                    n^{-1}\ln|B(X)|\le -H+e^{-c/H}.                 \tag{6}
~~~

In fact for a single angle $\theta$ the factor is $(1+\cos\theta)/2+X(1-\cos\theta)/2$. Its squared modulus is at most $`1-\sin^2(\theta)|1-X|^2/4`$, by the identity for the squared modulus of a convex combination. Thus its modulus is at most $\exp(-\sin^2(\theta)/32)$ in this region. Use the [Gaussian argument (3)](../2026-12-20/a-complex-disk-for-balanced-signings-near-the-full-size.md#a-uniform-upper-bound-on-a-disk) with this fixed exponent. More explicitly, write $`\theta_i=y+2\pi t_i`$ for the uniform phase offset $y$ and the character turns $`t_i`$ at the powers. Expand $`\exp((\cos(2\theta_i)-1)/64)`$ in nonnegative Fourier coefficients. Dropping the average in $y$ and setting it to zero can only increase the integral, and doubling the Haar character preserves Haar probability. We obtain an upper bound by the character average of $`\exp(-\sum_i\|t_i\|^2/8)`$, where the norm is distance to the nearest integer. By the [truncated Gaussian estimate and its error (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) each site costs at least $H-O(\sqrt H e^{-1/(64H)})$ in the negative logarithm, since each half log Gram increment is at least $H$. This proves (6) on decreasing $c$.

On the rest of the unit circle the factor $`|(1-X)/2|^n`$ is at most $4^{-n}$. Thus Parseval gives the lower bound for the cost in (5). The same Gaussian bound without the size condition and the [embedding box count](one-parity-deletion-at-the-same-word-length.md#how-little-support-can-be-lost) give

~~~math
               H-e^{-c/H}\le a/n\le A/n\le H+O(d\ln(6n)/n).
~~~

For the opposite bound consider the disk with center $-1/4$ and radius $3/4$. It is contained in the region of (6) and touches $-1$. On it the nonnegative superharmonic deficit $`-H+e^{-c/H}-n^{-1}\ln|B|`$ is $O(\sigma)$ at zero. Its average on the boundary is $O(\sigma)$ by the Poisson inequality, since the normalized distance of zero from the center is $1/3$ and the kernel is at least $1/2$. Boundary zeros cause only integrable logarithmic singularities, as is seen by factorization or by Fatou's lemma on concentric disks.

Take $w=\sigma^{1/3}$. Somewhere on the arc $X=-1/4-(3/4)e^{\mathrm i\theta}$ with $`|\theta|\le w`$ the deficit is $O(\sigma/w)$. At such a point $`|(1-X)/2|\ge1-Cw^2`$. Therefore

~~~math
       \frac1n\ln(|D(X)|/8^n)
                \ge -H-O(\sigma/w+w^2).
~~~

Use $`|D(X)|^2\le(2n+1)E`$ and absorb $\ln(2n+1)/n$ to prove (5). The quadratic cost of moving along the tangent arc is what gives the power $2/3$.
