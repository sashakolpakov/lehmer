# Which powers of a primitive root lie in one deep Fourier band?

At an odd prime take $`n=\lfloor\log_2p\rfloor`$ and $`y\in\mathbb F_p^\times`$. Let $`S`$ be the set of binary sums on $`1,y,\ldots,y^{n-1}`$. Write $`K=|S|`$, $`h=(\ln K)/n`$, $`b=\ln(1/h)`$ and

```math
 E_y(v)=\frac1n\sum_{i=0}^{n-1}\sin^2(\pi v y^i/p).
```

Consider any sequence with $`h\to0`$. Choose integers $`m\ge1`$ with $`mh\ln(2+b)\to0`$, fix $`0<c<(\ln2)/2`$, and set $`s=\exp[-c b/(mh)]`$. There are at least

```math
                p^{\,1-c/\ln2-o(1)}
```

primitive roots $`a`$ modulo $`p`$ for which $`E_y(a^j)\le s`$ for every $`1\le j\le m`$. More generally the same count holds with $`a^j`$ replaced by $`P_j(a)`$ for any $`m`$ polynomials over the prime field that are linearly independent modulo constant polynomials and have maximum degree $`D=p^{o(1)}`$. The coefficients and the growing list of powers can depend on the prime. The original multiplier $`y`$ can have any order.

## A finite inequality for polynomial values

For a positive cutoff $`s`$, write $`Q=\ln p`$, $`f(v)=\exp[-2Q E_y(v)/s]`$ and $`J=p^{-1}\sum_v f(v)`$. For any $`1\le D<p`$ in the polynomial statement, the number of admissible primitive parameters is at least

```math
       \varphi(p-1)J^m-2\tau(p-1)D\sqrt p-p^{-1}.                     \tag{1}
```

Indeed the additive Fourier coefficients of $`f`$ are nonnegative and sum to $`f(0)=1`$. Each individual factor is $`\exp[-u(1-\cos\theta)]`$ with $`u=Q/(ns)>0`$. The exponential series for $`\exp[(u/2)e^{i\theta}]\exp[(u/2)e^{-i\theta}]`$ has nonnegative coefficients. The zero Fourier coefficient of $`f`$ equals $`J`$.

For each $`e\mid p-1`$ let $`H_e`$ be the subgroup of nonzero $`e`$th powers. For every nonconstant polynomial $`F`$ of degree at most $`D`$, its additive character sum on $`H_e`$ has absolute value at most $`2D\sqrt p`$. If $`eD<p`$, sum instead over all nonzero $`u`$ with argument $`F(u^e)`$ and divide by $`e`$. Its degree is positive and less than $`p`$, so the additive Weil bound applies. If $`eD\ge p`$ then $`|H_e|=(p-1)/e\le D`$. [Lai, Marino, Robinson and Wan, Theorem 4 and Proposition 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10941333/)

Expand $`\prod_{j=1}^m f(P_j(a))`$ on each $`H_e`$. The all-zero frequency tuple contributes $`|H_e|J^m`$. Every other tuple gives a nonconstant phase by the independence assumption, and the total mass of its coefficients is at most one. Inclusion-exclusion with weights $`\mu(e)`$ now restricts to primitive roots. Outside the desired band pattern the product weight is at most $`p^{-2}`$, proving (1).

## How deep the pattern is forced

Let $`W(T)=\ln(p/\#\{v:E_y(v)\le e^{-T}\})`$. For $`\gamma=m^2/h`$ and $`T=\ln(\gamma/s)`$ the definition gives

```math
                    -\ln J\le W(T)+2Q/\gamma .
```

Write $`A`$ for the negative logarithm of the largest original binary atom and $`w=\ln(n/A)`$. Then $`A\le nh`$, $`w\ge b`$ and $`T=c b/(mh)+O(b)`$, since eventually $`m\le1/h`$. In particular $`\min(T,w)\ge b`$ eventually. The integrated rank bound gives

```math
 W(T)\le(1+O(1/b))
      \left(nh+2A\ln(1+w)+\frac{AT}{w-C}+O(A)\right).
```

The function $`u\ln(1+\ln(1/u))`$ increases near zero, so $`A\ln(1+w)\le nh\ln(1+b)`$. We also have $`A/(w-C)\le nh/(b-C)`$. Consequently $`mW(T)\le(c+o(1))n`$, and $`mQ/\gamma=o(n)`$. Since $`\varphi(p-1)=p^{1-o(1)}`$, $`\tau(p-1)=p^{o(1)}`$ and $`Q/n\to\ln2`$, the main term in (1) is at least $`p^{1-c/\ln2-o(1)}`$. It exceeds the error for the indicated range of $`c`$. For the monomials take $`D=m`$. Indeed $`K\ge2`$ implies $`m\le1/h=O(n)`$. [Integrated bound at the original binary word, (7)](how-deep-a-band-of-fourier-frequencies-a-concentrated-binary-sum-forces.md#summing-the-ranks-at-consecutive-digit-widths)

## Exact independence between copies of the original word

Put $`\alpha=1-c/\ln2`$. Fix $`0<\varepsilon<\alpha`$ and let $`k=\lfloor(\alpha-\varepsilon)\ln p/(2\ln K)\rfloor`$. The same lower count of primitive parameters holds with the additional requirement that

```math
              S^k\longrightarrow\mathbb F_p,\qquad
              (u_0,\ldots,u_{k-1})\longmapsto\sum_{j\lt k}u_j a^j
```

be injective. A collision makes $`a`$ a root of a nonzero polynomial of degree less than $`k`$ with all coefficients in $`S-S`$. There are at most $`(k-1)|S-S|^k\le kK^{2k}=p^{\alpha-\varepsilon+o(1)}`$ such parameters. Discard them from (1).

At every remaining parameter the binary array of powers $`y^i a^j`$, $`0\le i<n`$, $`0\le j<k`$, therefore has exactly $`K^k`$ distinct endpoints. If the collision probability of one original word is $`u`$, the collision probability of this entire array of independent fair bits is exactly $`u^k`$. Equality of two arrays forces the two original endpoints at each fixed $`j`$ to agree separately. Here $`k\asymp1/h`$ and the first $`m`$ positive powers of the same primitive parameter meet the low-energy conditions. This gives a necessary configuration at the actual prime whenever binary growth is deficient. An unconditional exclusion for the original high-order multipliers remains open.
