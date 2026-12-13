# What an improved bound on the number of scales would imply

Use natural logarithms and put $`n=\lceil\ln p/\ln2\rceil`$. At a multiplier $`x\in\mathbb F_p^\times`$, pool $`k`$ dilations of the original list $`1,x,\ldots,x^{n-1}`$. The symmetric additive walk chooses one of the $`kn`$ sites uniformly and then a uniform sign. Define

```math
 F(v)=\left(\frac{\ln(4+v)}{\ln\ln(4+v)}\right)^3 .
```

Suppose there are a fixed $`\delta>0`$ and a function $`K(n)=o(F(n))`$ such that, at every sufficiently large prime and every $`x`$ of multiplicative order greater than $`n^2`$, some $`k\le K(n)`$ nonzero dilations give normalized Laplacian gap at least $`\delta`$. Then, uniformly over nontorsion algebraic units $`\alpha`$ of degree $`d`$,

```math
                    F(d)\ln M(\alpha)\longrightarrow\infty
                    \qquad(d\longrightarrow\infty).                    \tag{1}
```

Here $`M`$ is Mahler measure. Dobrowolski's theorem gives an absolute positive lower bound for the left side. The known all-prime graph construction uses $`O(F(n))`$ scales even at orders as small as a fixed positive multiple of $`n`$. The implication concerns improvement of that scale count while keeping the gap and prime onset uniform in the multiplier. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401) · [The all-prime dilation bound](how-many-dilations-make-the-power-cayley-graph-expand.md#an-absolute-gap-for-geometric-lists-at-every-prime)

## A prime reduction of large order

It suffices to treat $`H=\ln M(\alpha)\le1`$. Let $`P`$ be the monic minimal polynomial and $`\Delta=|\mathrm{disc}(P)|`$. Every conjugate has modulus at most $`\mathrm e`$. Hadamard's inequality on the Vandermonde matrix gives $`\Delta\le d^d e^{2(d-1)H}`$ because the column at a root $`z`$ has length at most $`\sqrt d\max(1,|z|)^{d-1}`$. Put $`T=\lceil e^{d^2}\rceil`$ and $`L=2d^3`$. For every sufficiently large $`d`$ we claim that some prime $`p`$ and root $`x`$ of $`P`$ modulo $`p`$ satisfy

```math
          d^2/2<\ln p\le L,\qquad \mathop{\mathrm{ord}}_p(x)>4L^2>n^2. \tag{2}
```

Form the product of $`|P(\Delta i)|`$ over the $`T`$ integers $`T\le i<2T`$. Its logarithm is at least $`dT\ln(T-\mathrm e)=(1-o(1))dT\ln T`$, while each factor has logarithm at most $`d\ln(2\Delta T+\mathrm e)\le L`$. No prime dividing $`\Delta`$ occurs, since $`P(0)=\pm1`$. For any other prime $`\ell`$ the roots modulo $`\ell`$ are simple, so at each power $`\ell^j`$ the congruence $`P(\Delta i)=0\bmod\ell^j`$ has at most $`d`$ residue classes. There are at most $`L/\ln\ell`$ relevant powers. Thus the contribution from a given prime to the logarithm of the product is at most $`dT\ln\ell/(\ell-1)+dL`$.

Sum this bound over primes up to $`\sqrt T`$ using the elementary Mertens estimate $`\sum_{\ell\le z,\,\ell\ \mathrm{prime}}(\ln\ell)/(\ell-1)=\ln z+O(1)`$. Their contribution is at most $`dT(\tfrac12\ln T+O(1))+O(dL\sqrt T)`$. Among the larger primes, exclude those at which even one marked root has order at most $`R=4L^2`$. Each divides the positive integer

```math
                    N_R=\prod_{j=1}^R |N_{\mathbb Q(\alpha)/\mathbb Q}
                          (\alpha^j-1)|,\qquad
                    \ln N_R\le dR\ln 2+\tfrac12 R(R+1)H .
```

Indeed each nonzero norm is, up to sign, the resultant of $`P(Z)`$ and $`Z^j-1`$. Summing the prime contribution over divisors $`\ell>\sqrt T`$ of $`N_R`$ costs at most $`dT\ln N_R/(\sqrt T-1)+dL\ln N_R/\ln2=o(dT\ln T)`$. A prime divisor of some $`P(\Delta i)`$ therefore remains, with marked root $`x=\Delta i\bmod p`$. It satisfies $`p>\sqrt T`$ and $`\ln p\le L`$. The cutoff $`4L^2`$ exceeds $`(\lceil L/\ln2\rceil)^2`$ for large $`d`$, proving (2).

## Applying the gap at that prime

Choose a fixed integer $`Q\ge2`$ with $`2(1-\cos(\pi/(Q+1)))<\delta`$. For each embedding $`\sigma`$, scale the coordinate at $`z=\sigma\alpha`$ by $`\max(1,|z|^n)^{-1}`$. The space with paired conjugate coordinates has real dimension $`d`$. Distinct elements of $`\mathbb Z[\alpha]`$ differ by at least $`e^{-nH/d}`$ in the scaled maximum norm, since the product of the unscaled moduli of their difference, counting both conjugates at a complex place, is at least one. Native sums with digits $`0,\ldots,Q-1`$ lie in a ball of radius $`Qn`$ after scaling. Disjoint balls of half the separation bound their number by $`(1+2Qn e^{nH/d})^d\le(3Qn)^d e^{nH}`$.

Reduction, dilation and independent addition of $`k`$ such lists give at most the $`k`$th power of this count. If their support has size at most $`p/2`$ the sine-squared digit law gives gap at most $`2(1-\cos(\pi/(Q+1)))`$. Its square root has this Rayleigh bound after centering, because convolution and reduction contract Hellinger distance. Thus at the mark in (2) the hypothesized scales must satisfy

```math
                   \ln(p/2)< k\,[d\ln(3Qn)+nH].                       \tag{3}
```

The bracket is uniform in the unit. By (2), $`n`$ is between constant multiples of $`d^2`$ and $`d^3`$, so $`F(n)\asymp F(d)`$ and $`d\ln(3Qn)/n=O_\delta(\ln d/d)`$. Consequently $`k=o(F(d))`$ and $`k d\ln(3Qn)/n=o(1)`$. Dividing (3) by $`n`$ gives $`kH\ge\ln2-o(1)`$, which proves (1). [Sine-digit test](a-six-regular-schreier-graph-for-the-binary-power-sums.md#minimum-number-of-scaled-power-lists-at-a-fixed-unit)
