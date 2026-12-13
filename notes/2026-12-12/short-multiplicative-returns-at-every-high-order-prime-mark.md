# Short multiplicative returns at every high-order prime mark

Put $n=\lfloor\log_2p\rfloor$ for a prime $p$ and assume $x\in\mathbb F_p^\times$ has order greater than $p^{1/3}$. Put $b=\lceil\log_2 n\rceil$. Take as tags the monic degree-$`b`$ irreducible polynomials over $\mathbb F_2$, lifting each coefficient to zero or one in $\mathbb Z$. There are $k\sim 2^b/b\asymp n/\log n$ tags. There is an integer stride $h$ with $bh<n$ such that evaluation at $y=x^h$ gives distinct nonzero tags and distinguishes *all multisets of tags* of size at most
```math
            r=\left\lfloor c\sqrt{\frac{n}{b\log(2b)}}\right\rfloor
```
by their products. Here $c>0$ is absolute. Each tag is one of the ordinary subset sums of the first $n$ powers of $x$. The stride need not be prime. This makes available a single power list with a growing number of factors, uniformly over all the eligible multipliers. [Comparison for a fixed number of factors](a-prime-stride-preserving-ordinary-binary-product-tables.md)

## Raising the measure without overshooting the norm budget

Let $D=rb$ and $K_0=2(b+1)^r$. We show that every nonzero integer polynomial of degree at most $D$ and coefficient one-norm at most $K_0$ survives at the same $x^h$. Try $h=2$. If this test fails for some polynomial $F$, remove its content and initial monomial; its content is prime to $p$ since $K_0<p$. A primitive irreducible integral factor $Q$ of $F(T^2)$ then vanishes at $x$ modulo $p$. A root $\alpha$ of $Q$ is nonzero and nontorsion. Indeed $\deg Q=d\le2D$ and the cyclotomic case would give $`\mathop{\mathrm{ord}}_p x\le 2d^2`$ by $j\le2\varphi(j)^2$ for the index of a cyclotomic polynomial. Put $H=\log M(Q)>0$. Multiplicativity and $M(F(T^2))=M(F)\le K_0$ give $H\le\log K_0$.

For every positive integer $h$, the primitive minimal polynomial $Q_h$ of $\alpha^h$ vanishes at $x^h$ modulo $p$. The resultant of $T^h-Y$ and $Q(T)$ is primitive as a polynomial in $Y$; modulo any rational prime the nonzero reduction of primitive $Q$ has no common root with $T^h-Y$ over the rational function field. The resultant is thus $\pm Q_h^{e_h}$, where $e_h=[\mathbb Q(\alpha):\mathbb Q(\alpha^h)]$. The leading coefficient and the product formula for the roots give $H_h=\log M(Q_h)=hH/e_h$, including for nonmonic $Q$.

Put $L=(\log K_0)/H$. If $L\ge A\log(2d)$, take a degree-preserving prime $2L<h\le4L$. For sufficiently large absolute $A$ such a prime exists: the sum of log primes at which the field degree drops is $O(\log(2d))$, whereas primes in that interval have log sum comparable to $L$. We get $\log K_0<H_h\le4\log K_0$. Also $h\ll(\log K_0)(\log n)^3$ by the weakened Dobrowolski bound for a nontorsion integral root, or by $H\ge\log2$ if the primitive leading coefficient is not one in absolute value. [Degree-preserving primes and the measure lower bound](a-prime-stride-preserving-ordinary-binary-product-tables.md#choosing-a-marked-factor-and-a-degree-preserving-prime)

If $L<A\log(2d)$, take the first power $h$ of two for which $H_h>\log K_0$. Such a power exists because $e_h\le d$. At each doubling the relative degree is one or two. Thus $H_h$ stays constant or doubles and $H_h\le2\log K_0$. The identity for $H_h$ then gives $h\le2dL\ll d\log(2d)$. In both cases $bh=O(\sqrt n(\log n)^{O(1)})<n$ for large $n$.

At the chosen stride any nonzero integer polynomial $V$ of the stated degree and one-norm has no common factor with $Q_h$ because $M(V)\le K_0<M(Q_h)$. The log absolute value of their nonzero integer resultant is bounded by
```math
             (\deg Q_h)\log K_0+D H_h\le6D\log K_0<\log p
```
when $c$ is sufficiently small. Therefore $V(x^h)\ne0$. The difference of any two distinct formal products of at most $r$ tags meets these bounds. Distinct multisets give different formal products by unique factorization already modulo two. The degree-$`b`$ tag count follows by counting the roots of $T^{2^b}-T$ by their degrees over $\mathbb F_2$.

## Return probability and a test for genuinely different products

Take the symmetric uniform walk in $\mathbb F_p^\times$ on the $k$ evaluated tags and their inverses. Its unrestricted return after $2s$ steps, with $s=\lfloor r/2\rfloor$, agrees exactly with that of the signed basis walk in $\mathbb Z^k$: a relation compares two products each of at most $2s$ tags. Paired increments therefore give
```math
        \frac{(2s-1)!!}{(2k)^s}\frac{(k)_s}{k^s}
                \le \mu^{*2s}(1)\le\frac{(2s-1)!!}{(2k)^s},
```
where $(k)_s=k(k-1)\cdots(k-s+1)$. Consequently
```math
       -\log\mu^{*2s}(1)=s\log(k/s)+O(s)
                \asymp\sqrt{n\log n/\log\log n}.
```
The new bound concerns the genuine multiplicative walk in the prime field, uniformly at each high-order mark. It gives an explicit remaining spectral condition. If its largest eigenvalue after restriction to the nonzero ordinary endpoints is at least $n^{-1/4+\epsilon}$, for fixed $0<\epsilon<1/4$, the finite-time inequality implies
```math
                 \log P(A_n(x))\gg_\epsilon\sqrt{n\log n/\log\log n}.
```
Indeed $\log(k/s)=(1/2+o(1))\log n$, while $2\log\rho\ge(-1/2+2\epsilon)\log n$. A single integer polynomial product supplies at most $\exp(O(\sqrt n))$ pairs even after a representative is chosen for each endpoint. The conditional bound therefore forces many different integer polynomials at one product residue, for every such choice. The return estimate is unconditional; the required lower bound for this eigenvalue at all slow multipliers is open, and the displayed multiplicity scale would itself still fall below $\exp(c'n/\log n)$. [Finite-time inequality](how-short-random-walk-returns-detect-products-with-vanishing-eigenvalues.md) · [Maximum contribution of one formal product](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md)
