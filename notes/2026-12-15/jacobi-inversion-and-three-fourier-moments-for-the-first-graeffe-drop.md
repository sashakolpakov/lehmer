# Jacobi inversion and three Fourier moments for the first Graeffe drop

For a nontorsion unit polynomial $`P`$, let $`S_m(P)=2^{\deg P}\sum_i|[X^i]P^{[m]}|`$, where the roots of $`P^{[m]}`$ are the $`m`$th powers of the roots of $`P`$. Take $`G_m`$ to be the minimum of this score over monic irreducible integer unit polynomials with nontorsion roots. Write $`P_0`$ for the degree-ten Lehmer polynomial and set

```math
 r_0=1,\qquad r_j=G_{2^{j+5}}/S_{2^{j+5}}(P_0)\quad (j\ge1).
```

One has $`0<r_j\le1`$ and $`r_1=r_2=r_3=1`$. The first unknown is $`r_4`$, at width 512. If $`J`$ is the first index with $`r_J<1`$, then $`J\ge4`$ and $`r_{J+s}\le 2^{-26(2^s-1)}r_J^{2^s}`$ for every $`s\ge1`$. In particular, $`\sum_{s\ge1}r_{J+s}<2^{-25}`$. Equality at all widths in this grid is equivalent to $`P_0`$ minimizing Mahler measure among nontorsion units. [Exact prefix, persistence estimate and equivalence](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## One modular identity

Form the Jacobi series of the actual score ratios and its value at zero elliptic argument,

```math
 K(z,t)=1+2\sum_{j\ge1}r_j e^{-\pi j^2t}\cos(2\pi jz),\qquad F(t)=K(0,t),\quad t>0.
```

For every $`t>1`$, $`F(1/t)\le\sqrt t F(t)`$. Equality at **any single** $`t>1`$ holds precisely when every $`r_j=1`$. Indeed for the unweighted theta function the two sides agree. Subtracting gives

```math
 \sqrt t F(t)-F(1/t)=2\sum_{j\ge1}(1-r_j)
 \big(e^{-\pi j^2/t}-\sqrt t\,e^{-\pi j^2t}\big).
```

Each bracket is positive because $`t-1/t\ge 2\log t`$ for $`t\ge1`$. At the self-dual point the equivalent local test is $`F(1)+4F'(1)=0`$. Its left side equals $`2\sum_{j\ge1}(1-r_j)(4\pi j^2-1)e^{-\pi j^2}`$ by differentiation of Jacobi inversion for the unweighted series. [Jacobi's transformation for the third theta function](https://dlmf.nist.gov/20.7.E32)

The two cases also have different behavior at the cusp. After a first drop, the series $`1+2\sum_{j\ge1}r_j q^{j^2}`$ is entire in $`q`$ by the double-exponential bound. In particular $`F(t)`$ has a finite, strictly positive limit at $`t=0`$. Without a drop, $`F(t)\sim t^{-1/2}`$ there. Thus any positive-weight holomorphic modular interpretation of this *same* series on a congruence subgroup, with a finite-order multiplier and holomorphy at the cusp zero, would force absence of a drop. The usual expansion at that cusp makes $`F(t)`$ either asymptotic to a nonzero multiple of $`t^{-k}`$ for weight $`k>0`$, or exponentially small times $`t^{-k}`$. Neither is a finite positive limit.

## A rational elliptic argument detecting width 512

If the first drop occurs at $`J`$, then

```math
 K\left(\frac{3}{4J-2},\frac1{1000J^2}\right)<-\frac13. \tag{1}
```

Consequently $`K(3/14,1/16000)\ge-1/3`$ suffices to prove $`G_{512}=S_{512}(P_0)`$. The bounds $`K\ge-1/3`$ at the displayed points for all $`J\ge4`$ are equivalent to absence of a drop. In the absence of a drop, Gaussian Poisson summation gives $`K(z,t)=t^{-1/2}\sum_{k\in\mathbb Z}e^{-\pi(k-z)^2/t}>0`$.

To prove (1), put $`z=3/(4J-2)`$ and $`s=\sin(\pi z)`$. Before damping, the sum through $`J-1`$ is the Dirichlet kernel $`\sin((2J-1)\pi z)/\sin(\pi z)=-1/s`$. The $`J`$th term is at most $`2s`$, since $`\cos(2\pi Jz)=s`$. The absolute contribution of all later terms is less than $`2^{-24}`$. Damping the first $`J`$ terms at $`t=1/(1000J^2)`$ changes them by at most $`2\pi t\sum_{j=1}^J j^2`$. For $`J=4`$, $`s=\sin(3\pi/14)<5/8`$, so $`-1/s+2s<-7/20`$ and the damping error is below $`3/200`$. The sine bound follows already from $`\pi<22/7`$ and the degree-five upper Taylor polynomial. For $`J\ge5`$, $`s\le1/2`$ and $`1/s\ge(4J-2)/(3\pi)`$. Using $`\pi<4`$ gives an overall upper bound $`1-(4J-2)/12+8J/1000+2^{-24}<-1/3`$.

## A finite positive-moment test with a fixed tolerance

It suffices at width 512 to realize just three approximate moments. Suppose a probability measure on the circle has cosine moments $`c_j=\int\cos(2\pi jz)\,d\mu(z)`$ satisfying

```math
 |c_j-r_j|\le 1/5\qquad (j=2,3,5).
```

Then $`r_4=1`$. Indeed, for any $`a,b`$ the Gram matrix of $`1,e^{-2\pi iaz},e^{2\pi ibz}`$ in the symmetrized measure gives

```math
 c_{a+b}\ge c_a c_b-\sqrt{(1-c_a^2)(1-c_b^2)}.
```

For $`a=2,b=3`$ both lower moments are at least $`4/5`$, so $`c_5\ge7/25`$ and $`r_5\ge2/25>2^{-26}`$. Persistence excludes a drop at $`r_4`$. For the all-width version, at each $`J\ge4`$ take $`a=\lfloor(J+1)/2\rfloor`$ and $`b=J+1-a`$. The same tolerance at $`a,b,J+1`$ suffices, even with a different probability measure at each $`J`$. At a putative first drop the two earlier ratios equal one, and the next ratio is at most $`2^{-26}`$.

The inversion identity, the elliptic lower bound and the positive-moment hypothesis for the score ratios still require an arithmetic proof. The classical modularity statement supplies the comparison with the unweighted kernel.
