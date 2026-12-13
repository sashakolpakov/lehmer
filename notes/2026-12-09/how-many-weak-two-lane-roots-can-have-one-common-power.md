# How many weak two-lane roots can have one common power?

Let $`S_m(z)`$ be the set of sums of subsets of $`1,z,\ldots,z^{m-1}`$. At a prime $`p`$ put $`m=\lfloor(\log_2 p)/5\rfloor`$, $`A_y=S_m(y^5)`$, $`a_y=|A_y|`$, and $`v_y=\ln(|A_y+yA_y|/a_y)`$. Call $`y`$ weak when $`v_y\le(\ln a_y)/5000`$. For $`x\in\mathbb F_p^\times`$ write

```math
W_p(x,L)=\{1\le k\le L:y^k=x\text{ for some weak }y\in\mathbb F_p^\times\}.
```

Outside a set of primes of density zero, every $`x`$ of order greater than $`p^{1/3}`$ satisfies

```math
 |W_p(x,p^{3333/10000})|\lt m/12000.                                      \tag{1}
```

Furthermore, when this set is nonempty its largest index divided by its smallest is less than $`m/12000`$. In particular, if $`x`$ itself is weak, every $`k`$-th root of $`x`$ has $`v_y>(\ln a_y)/5000`$ throughout $`m/12000\le k\le p^{3333/10000}`$.

One may require the roots to have the same order as $`x`$. In that case each qualifying index has just one root in the subgroup of that order. The count in (1) concerns indices even when the orders differ and an index admits several roots.

There is also a finite test for the **common power**. For every fixed $`B,c>0`$ there is an effective finite list of monic unit polynomials depending only on $`B,c`$. If $`|W_p(x,Bm)|\ge cm`$, then one of those polynomials vanishes at $`x`$ modulo $`p`$. Both conclusions use one exceptional set independent of $`x,B,c`$. A simultaneous transfer at shorter ranges recovers the entire pair of observed subsets at all marked roots.

## Forcing the power equalities at one place

Write $`D=(1+10^{-6})m\ln2/(5000\ln(3/2))`$ and $`h_*=0.1396`$. At every sufficiently large prime, each weak $`y`$ has a unit lift $`\beta`$ of degree at most $`D`$ and logarithmic Mahler measure $`H(\beta)=\ln M(\beta)<h_*`$. Indeed the individual-prime bound gives degree at most $`(1+10^{-6})v_y/\ln(3/2)`$ and, in its proof, $`H(\beta)<0.1396`$. Fix any extension of the $`p`$-adic place to $`\overline{\mathbb Q}`$, and choose a conjugate of each lift reducing to $`y`$ there. These are nontorsion when $`y^k=x`$ has order greater than $`p^{1/3}`$. [Individual-prime degree and height estimates](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md)

On a dyadic interval $`[X,2X)`$ take the catalogue of **all** conjugate roots of degree at most the largest such $`D`$ and measure below $`23/20`$. Its size is at most $`\exp[(\tfrac12\ln(23/20)+o(1))D]`$ after restricting to nontorsion units. This follows by summing the Dubickas–Konyagin bound in each degree and allowing all conjugates. For fixed catalogue entries $`\beta,\eta`$ and indices $`j,k\le L`$, if $`\beta^j-\eta^k\ne0`$, its absolute norm in $`\mathbb Q(\beta,\eta)`$ has logarithm at most

```math
 D^2\ln2+D(j+k)h_* .                                                     \tag{2}
```

Indeed $`|u-v|\le2\max(1,|u|)\max(1,|v|)`$ at every embedding, and each conjugate of either entry occurs at most $`D`$ times. In (2) restrict to entries of measure less than $`e^{h_*}`$, as suffices for the lifts. A modular equality at the chosen place forces $`p`$ to divide this nonzero integer. Consequently all modular equalities between these short powers are genuine outside at most

```math
 X^{\rho+o(1)}(L^2+L^3),\qquad
 \rho=\frac{(1+10^{-6})\ln(23/20)}{25000\ln(3/2)}\lt 0.000014             \tag{3}
```

primes in the dyad. The powers of $`D`$ are absorbed in $`X^{o(1)}`$. With $`L=(2X)^{3333/10000}`$ the exponent is smaller than $`0.999914+o(1)`$. The measure cutoff lies below the plastic number, as needed for the reciprocal polynomial count. [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

Thus, given an $`x`$ with at least one weak root in this range, choose its lift and raise it to the marked power to define $`\alpha`$. Every other weak root at any index $`k`$ in the range has a lift satisfying $`\beta^k=\alpha`$. In fact every qualifying choice of lift at the fixed place works. The construction did not assume a number field or choose a common power before observing the prime.

## Counting reduced fractions in the unit group

Let $`K=\mathbb Q(\alpha)`$, $`d=[K:\mathbb Q]`$, and write $`\alpha=\xi\gamma^e`$, where $`\xi`$ is a root of unity in $`K`$, $`e\ge1`$, and $`\gamma`$ is primitive in the free quotient of $`\mathcal O_K^\times`$. Set $`H_0=d h(\gamma)>0`$, with $`h`$ the absolute logarithmic Weil height. For a weak root $`\beta^k=\alpha`$ put $`b=[K(\beta):K]`$. Taking the relative norm gives $`N_{K(\beta)/K}(\beta)^k=\alpha^b`$. A homomorphism from the free quotient to $`\mathbb Z`$ sending $`\gamma`$ to $`1`$ gives $`k\mid eb`$. Moreover $`K(\beta)=\mathbb Q(\beta)`$, so

```math
 db\le D,\qquad H(\beta)=db h(\beta)=beH_0/k\lt h_* .
```

The reduced fraction $`k/e=w/u`$ therefore has $`w\mid b`$, $`w\le D/d`$, and $`uH_0\le H(\beta)`$. Each fraction specifies its index uniquely. In particular

```math
 |W_p(x,L)|\le \lfloor D/d\rfloor\lfloor h_*/H_0\rfloor.              \tag{4}
```

To evaluate (4), put $`s=[\mathbb Q(\gamma):\mathbb Q]`$. We have $`\ln M(\gamma)=(s/d)H_0\le H_0<h_*`$. Smyth's nonreciprocal bound and the degree minima of Mossinghoff, Rhin and Wu force $`s\ge56`$. A proper substitution $`Q(T^a)`$ preserves the measure and reduces the degree, so the degree minima for substitution-primitive inputs suffice here. Voutier's effective lower bound gives

```math
 dH_0\ge s\ln M(\gamma)\gt \frac{s}{4}\left(\frac{\ln\ln s}{\ln s}\right)^3
 \ge \frac{56}{4}\left(\frac{\ln\ln56}{\ln56}\right)^3\gt 0.5797 .
```

The displayed function increases for $`s\ge56`$ by differentiation. Substituting in (4) gives (1), since $`(1+10^{-6})\,0.1396\ln2/(5000\ln(3/2)\,0.5797)<1/12000`$. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Voutier, effective lower bound](https://arxiv.org/abs/1211.3110)

For the range of the indices themselves, choose the smallest weak index $`q`$ and a witness $`\eta^q=\alpha`$. Then $`eH_0=H(\alpha)=qd h(\eta)\le q h_*`$ since $`\mathbb Q(\alpha)\subseteq\mathbb Q(\eta)`$. Every weak index $`k=e w/u`$ therefore satisfies $`k/q\le D h_*/(dH_0)<m/12000`$.

The assertion for a weak $`x`$ as anchor extends to $`k\le p^{49999/100000}`$. Fixing $`j=1`$ in (2) costs $`X^{\rho+o(1)}L^2`$ instead of (3), and $`\rho+2(49999/100000)<1`$. More generally the directed graph on weak marks of order $`>p^{1/3}`$ with edges $`y\mapsto y^k`$ for $`2\le k\le p^{49999/100000}`$ is acyclic. All edge equalities hold simultaneously at the chosen place for the fixed lifts, so the absolute logarithmic height strictly increases along each edge. For a path with successive labels $`k_i`$, its last lift is the first raised to $`k=\prod_i k_i`$. The preceding argument in characteristic zero gives $`\prod_i k_i<m/12000`$, even when the path length varies with $`p`$.

## Controlling all weak generators in one subgroup

For all but a density-zero set of primes and every exact order $`p^{1/3}<N\le p^{0.9947}`$, at most $`O(\ln p)`$ generators of that order are weak. To see this, denote half of the exact exponent $`\rho`$ in (3) by $`s_0`$. Fix $`r\ge1`$ and $`0<a<1`$ satisfying

```math
       r s_0+(1+1/r)a\lt 1.                                                 \tag{7}
```

At the common reduction place all nontorsion weak lifts whose residues lie in any one subgroup of size at most $`p^a`$ span a multiplicative group of rank at most $`r-1`$ modulo roots of unity. Indeed, for an independent $`r`$-tuple of catalogue units $`\beta_i`$ in such a subgroup, take $`T=\lfloor (2X)^{a/r}\rfloor`$. The $`(T+1)^r`$ products of their reductions with coordinates in $`[0,T]`$ exceed the size of the subgroup, forcing a relation with a nonzero integer vector $`b`$, $`\max_i |b_i|\le T`$. Each such relation requires $`p`$ to divide the nonzero norm of $`\prod_i\beta_i^{b_i}-1`$. In their compositum the logarithm of its absolute norm is at most $`D^r\ln2+rTD^{r-1}h_*`$. Negative exponents preserve integrality and height because the entries are units. There are at most $`X^{r s_0+o(1)}`$ catalogue tuples and $`(2T+1)^r`$ exponent vectors. The union of the prime divisors has size at most $`X^{r s_0+(1+1/r)a+o(1)}`$, which proves the rank bound. For $`r=380`$ and $`a=0.9947`$ the exact exponent is less than $`0.99994`$. Applying the bounded-rank exact-order count with degree cap $`D`$ yields the assertion. The constant implicit in $`O(\ln p)`$ can depend on the fixed rank cap $`379`$. [Counting at one exact order for bounded multiplicative rank](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

## The finite test for a linear family

Suppose now that $`|W_p(x,Bm)|\ge cm`$. Equation (4) bounds $`dH_0\le (D/m)h_*/c`$. The degree $`d`$ is effectively bounded in terms of $`c`$. Indeed if $`s\ge 56`$, the function $`(\ln\ln t/\ln t)^3`$ decreases for $`t\ge56`$ and $`s\le d`$. Voutier's inequality gives $`H_0\ge\ln M(\gamma)>\tfrac14(\ln\ln d/\ln d)^3`$. The resulting lower bound on $`dH_0`$ tends to infinity with $`d`$. It also supplies a positive lower bound on $`H_0`$ at bounded $`d`$.

Set $`T=\lfloor h_*/H_0\rfloor`$. For each possible denominator $`u\le T`$ of $`k/e`$, the index $`k`$ is a multiple of $`e/u`$ and $`u\mid e`$. Hence

```math
 cm\le\sum_{\substack{u\mid e\\u\le T}}\lfloor Bmu/e\rfloor
 \le \frac{Bm}{e}\frac{T(T+1)}2 .                                     \tag{5}
```

This bounds $`e`$, and $`H(\alpha)=eH_0`$ is therefore bounded in terms of $`B,c`$. The coefficient of $`T^{d-j}`$ in a minimal polynomial of $`\alpha`$ has absolute value at most $`\binom dj e^{H(\alpha)}`$. Enumerating the resulting finite integer boxes produces the claimed list. If the indices range up to $`p^{3333/10000}`$ instead, (4) still puts $`\gamma`$ in a finite list whenever $`cm`$ weak indices occur. The last bound (5) on $`e`$ uses the linear range $`Bm`$.

## Exact simultaneous two-lane transfer

Here is a second version with a smaller range and stronger local information. Fix any $`0<\kappa_0\le 1/100`$ and call a mark weak here if $`v_y\le\kappa_0\ln a_y`$. For $`L\le (2X)^{1/20}`$, outside at most

```math
 2^{(1+\kappa_0)m}3^{2m}L^3m^{O(1)}                                    \tag{6}
```

primes for each possible dyadic width $`m`$, every $`x`$ with one weak root $`y_0^{k_0}=x`$, $`k_0\le L`$, admits a lift $`\alpha`$ such that **all** $`k`$-th roots $`y`$ of $`x`$ in $`\mathbb F_p`$ for $`k\le L`$ lift to $`\beta^k=\alpha`$ with exactly the same two-lane equality partition. The exponent in (6) is below one, including at $`\kappa_0=1/100`$. At high-order $`x`$ the lift is nontorsion. This version includes the roots that have large expansion.

For a proof, sample $`F`$ as the difference of two independent uniform binary words on the $`2m`$ sites $`5i,5i+1`$, $`0\le i<m`$. A weak root has nonidentical collision probability at least $`2^{-(1+\kappa_0)m}-2^{-2m}`$. For each nonzero realized $`F`$, strip the initial powers and normalize the leading sign. The resulting polynomial is monic with unit constant. Form

```math
 P_j(Z)=\prod_{F(\eta)=0}(Z-\eta^j)\in\mathbb Z[Z],
```

with multiplicity, and test each signed two-lane polynomial $`G`$, of which there are $`3^{2m}`$. For $`j,k\le L`$, let $`Q`$ be the product of distinct monic irreducible factors of $`P_j(T^k)`$ which do not divide $`G`$. The nonzero resultant of $`Q,G`$ has logarithmic absolute value at most $`5m(j+k)\ln(2m)`$. Indeed $`\deg Q\le5mk`$ and $`\ln M(Q)\le\ln M(P_j(T^k))=j\ln M(F)\le j\ln(2m)`$. The zero test $`G=0`$ can be omitted. Thus the set of primes dividing these resultants for the **fixed host** has size at most $`3^{2m}L^3m^{O(1)}`$.

If a prime fails the assertion, fix a failing $`x`$ and a weak anchor $`y_0^{k_0}=x`$. Any nonzero host returning at $`y_0`$ puts $`p`$ in its exceptional set. To see this, suppose $`p`$ avoids that set, and fix a place over $`p`$. Choose a root $`\eta`$ of the host reducing to $`y_0`$ and put $`\alpha=\eta^{k_0}`$. For each $`y^k=x`$, the factorization of $`T^k-\alpha`$ at the place gives a root $`\beta`$ reducing to $`y`$. Its minimal polynomial divides $`P_{k_0}(T^k)`$. At any test $`G(y)=0`$, failure of $`G(\beta)=0`$ would put the marked minimal polynomial in $`Q`$, forcing the nonzero resultant to vanish modulo $`p`$. The converse follows by reduction. Averaging the fixed-host exception bound over $`F`$ and dividing by the nonidentical collision probability proves (6). A torsion $`\eta`$ would have degree at most $`5m`$, hence order at most $`2(5m)^2`$ by the elementary totient inequality. This contradicts the order assumption on $`x`$.

For any selected subset of weak indices let $`a_{\max}`$ and $`v_{\max}`$ be the largest $`a_y`$ and $`v_y`$ of the chosen witnesses. The exact partition and the native degree and measure estimates allow (4) to be used with

```math
 D=v_{\max}/\ln(3/2),\qquad h_*=I^{-1}((\ln a_{\max}+13v_{\max})/(5m)),
```

where $`I(h)=z\mathop{\mathrm{arctanh}}z-h`$ and $`z=\sqrt{1-e^{-2h}}`$. Indeed a collision between distinct endpoint pairs expresses $`\beta`$ as a quotient of two values at $`\beta^5`$, because $`|A_y+yA_y|<a_y^2`$. The native cube inequality bounds $`\min(m,\deg\beta)\ln(3/2)`$ by $`v_y<m\ln(3/2)`$, and the native five-lane support bounds $`5m I(H(\beta))`$ by $`\ln a_y+13v_y`$. This sharper form handles varying weakness parameters at the same primes. [Degree and measure of the individual lift](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#degree-and-measure-of-the-individual-lift)

For example, if $`\ln a_y\le\epsilon\ln p`$ and $`v_y\le\kappa\ln a_y`$ with $`\kappa\le1/100`$, then $`h_*=O(\epsilon)`$ and $`D=O(\kappa\epsilon m)`$ uniformly for small $`\epsilon>0`$, since $`I(h)/h\to1`$. Voutier forces $`\ln s\gg\epsilon^{-1/3}\ln(1/\epsilon)`$ for $`H_0\le h_*`$. The bound $`s\ln M(\gamma)\gg\sqrt{s}`$ for all sufficiently large $`s`$ now gives

```math
 \frac{\#\{\text{such indices}\}}m\ll
 \kappa\exp[-c_0\epsilon^{-1/3}\ln(1/\epsilon)]
```

with an absolute $`c_0>0`$. These bounds concern common powers with many weak roots. Ruling out one weak root for every high-order mark at a fixed positive expansion exponent remains open.
