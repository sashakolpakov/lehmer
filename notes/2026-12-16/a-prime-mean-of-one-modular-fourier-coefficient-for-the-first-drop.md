# A prime mean of one modular Fourier coefficient for the first drop

Let $`\mu_*`$ be the infimum of the Mahler measures of nontorsion algebraic units. For each sufficiently large prime $`p`$ the following holomorphic modular form is constructed from the prime field alone. A threshold $`1<t<\sqrt2`$ selects one Fourier coefficient.

Put $`n=\lceil\log_2p\rceil`$, $`r=4\lfloor\sqrt n/6\rfloor`$, and let $`h,k`$ be the two largest distinct primes at most $`(n-1)/r`$. Write $`S_p=\{x\in\mathbb F_p^\times:\mathop{\mathrm{ord}}_p(x)\ge n\}`$. Identify $`a\in\mathbb Z^r`$ with $`A(T)=\sum_{i=0}^{r-1}a_i T^i`$. With $`q=e^{2\pi iz}`$ put

~~~math
 \Lambda_{p,x}=\{a\in\mathbb Z^r:A(x^h)=A(x^k)=0\bmod p\},\qquad
 F_p(z)=\theta(z)^4\sum_{x\in S_p}\sum_{a\in\Lambda_{p,x}}q^{\|a\|_2^2},
 \qquad \theta(z)=\sum_{j\in\mathbb Z}q^{j^2}.
~~~

Set $`R=t^{h+k}`$ and $`K=\lceil R^2\rceil-1`$. Let $`r_4(j)`$ count representations of $`j`$ by four ordered signed squares, with $`r_4(0)=1`$. Subtract the contribution of $`a=0`$ and average over primes:

~~~math
 E_p(t)=[q^K]F_p-|S_p|r_4(K),\qquad
 \mathcal E_t(X)=\frac{\sum_{X\lt p\le2X} E_p(t)}{\pi(2X)-\pi(X)} .
~~~

**Theorem.** Each $`F_p`$ has weight $`r/2+2`$ and trivial character on $`\Gamma_0(4p^2)`$. The nonnegative excess satisfies

~~~math
 \lim_{X\to\infty}\frac{\log(1+\mathcal E_t(X))}{\log X}
       =2\max\{0,\log_2(t/\mu_*)\}.
~~~

If $`t\le\mu_*`$ then $`\mathcal E_t(X)\le X^{2\log_2t-1+o(1)}`$, including at equality. If $`t>\mu_*`$ then $`\mathcal E_t(X)=X^{2\log_2(t/\mu_*)+o(1)}`$. At the degree-ten benchmark $`t=\tau=1.1762808\ldots`$, a bound $`\mathcal E_\tau(X)\ll X^{2\log_2\tau-\delta}`$ for $`0<\delta\le 2\log_2\tau`$ gives $`\mu_*\ge2^{\delta/2}`$. Subpolynomial growth at that threshold excludes every first drop. The final section constructs a cusp form whose single Fourier coefficient has the same growth law in absolute value. An independent estimate giving any fixed saving remains open. [Benchmark and dyadic score comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

## Modularity and the four-square coefficient

The two evaluations are independent modulo $`p`$. Their constant and linear columns have determinant $`x^k-x^h\ne0`$ since $`0<|h-k|<n`$. Thus the lattice has index $`p^2`$ in $`\mathbb Z^r`$. With bilinear form twice the dot product it is even, of determinant $`2^rp^4`$. Its dual lies in $`(2p)^{-1}\mathbb Z^r`$ since the original lattice contains $`p\mathbb Z^r`$. Multiplication by $`4p^2`$ makes the dual quadratic norms integral. The classical theta transformation law gives weight $`r/2`$ on $`\Gamma_0(4p^2)`$. The discriminant character is trivial since $`4\mid r`$ and the determinant is a square. Appending four standard square coordinates gives the stated law for $`F_p`$. [Theta transformation law and level of an even lattice](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_40)

Each pair $`(x,A)`$ satisfying both congruences with $`0<\|A\|_2<R`$ contributes exactly $`r_4(K-\|A\|_2^2)`$ to the excess. This is at least one by the four-square theorem, including when the argument is zero. Jacobi's formula gives $`r_4(j)=8\sum_{d\mid j,\,4\nmid d}d`$ for $`j>0`$. Hence each weight is at most $`p^{o(1)}`$, since $`h+k=O(\sqrt{\log p})`$. [Jacobi's four-square formula](https://dlmf.nist.gov/27.13)

## Lifting the two congruences

The parameters $`n,r,h,k`$ are constant on at most two subintervals of a dyadic prime interval. The prime number theorem gives $`h,k\sim n/r`$ and $`r(h+k)\sim2n`$. At each width there are at most $`(2R+1)^r=X^{2\log_2t+o(1)}`$ possible nonzero integer vectors.

For each $`A`$, remove its content, which is less than $`p`$. Divide the two substitutions of its primitive part at $`T^h`$ and $`T^k`$ by their primitive common polynomial factor over $`\mathbb Q`$. Their coprime cofactors have nonzero integer resultant of logarithmic absolute value $`O((\log X)^2)`$. Indeed their degrees are below $`n`$ and their Mahler measures are at most $`M(A)\le\|A\|_2<R`$, by multiplicativity and $`M(A(T^h))=M(A)`$. The product formula bounds the absolute resultant by $`2^{n^2}M(A)^{2n}`$. Unit constant cofactors cost no primes. At every prime dividing this resultant the primitive part of $`A(T^h)`$ still has at most $`n`$ roots modulo $`p`$. Thus the discarded incidences for this one vector, with their four-square weights, contribute $`X^{o(1)}`$ on the whole dyad. Summing by vector and then dividing by the number of primes bounds the exceptional part of the mean by $`X^{2\log_2t-1+o(1)}`$.

At a remaining incidence some common primitive irreducible factor $`P`$ vanishes at $`x`$ modulo $`p`$. For its root $`\alpha`$, the two powers $`\alpha^h,\alpha^k`$ are nonzero roots of $`A`$, of degree less than $`r`$. Both generate $`\mathbb Q(\alpha)`$. Indeed a degree loss in raising $`\gamma`$ to a prime exponent $`\ell`$ requires $`\ell\le\deg(\gamma)+1`$. If the relative degree $`e`$ equals $`\ell`$ the bound is immediate. Otherwise $`1<e<\ell`$ and the relative norm $`u`$ satisfies $`u^\ell=(\gamma^\ell)^e`$. Bézout gives an $`\ell`$th root of $`\gamma^\ell`$ in $`\mathbb Q(\gamma^\ell)`$, so $`\mathbb Q(\gamma)`$ contains a primitive $`\ell`$th root of unity. If distinct conjugates of $`\alpha`$ merged under $`h`$, their $`k`$th powers would stay distinct and merge under $`h`$. Applying the bound to $`\gamma=\alpha^k`$ contradicts $`h>r+1`$. Interchange $`h,k`$ for the other power.

A cyclotomic $`P`$ is impossible. The order of $`x`$ would divide that of $`\alpha`$, giving $`\deg P\ge\varphi(\mathop{\mathrm{ord}}_p x)\ge\sqrt{n/2}>r`$. The totient bound follows by multiplication over prime powers. The two powered roots now have different positive absolute logarithmic Weil heights. Their primitive minimal polynomials are distinct and their product $`Q`$ divides $`A`$. The preserved degrees give $`M(P)^{h+k}=M(Q)\le\|A\|_2<t^{h+k}`$. Thus $`M(P)<t`$ strictly and $`2\deg P<r`$. Since $`M(P)<2`$, its leading and constant coefficients have absolute value one. Take $`P`$ monic. For $`t\le\mu_*`$ there are no surviving incidences. [Two-stride lifting argument](a-single-short-polynomial-on-two-prescribed-readings-of-the-prime-word.md)

## The contribution of genuine algebraic factors

There are $`\exp(O(r^{3/2}\log(2r)))=X^{o(1)}`$ possible monic irreducible $`P`$ of degree up to $`r`$ and measure below $`t`$. To verify this, put $`d=\deg P`$, $`H=\log M(P)`$ and reflect each root $`\alpha_i`$ outside the unit circle to $`1/\bar\alpha_i`$, writing $`w_i`$ for the resulting list. Put $`S_j=\sum_i w_i^j`$. The nonzero integer discriminant and the inequality

~~~math
 |\alpha_i-\alpha_j|\le\max(1,|\alpha_i|)\max(1,|\alpha_j|)
                              |1-\bar w_iw_j|
~~~

bound the sum of $`-\log|1-\bar w_iw_j|`$ over ordered distinct pairs by $`2(d-1)H`$. With $`v=e^{-1/d}`$ apply $`|1-vz|\ge\sqrt v\,|1-z|`$ for $`|z|\le1`$, add diagonal terms and expand the logarithm. This gives

~~~math
 \sum_{j\ge1}\frac{v^j|S_j|^2}{j}
 \le 2(d-1)H+\tfrac12d(d-1)\log(1/v)+d\log(1/(1-v)).
~~~

On the unit circle the same smoothing bounds $`\log|P(z)|`$ above by $`H+(d/2)\log(1/v)+\sum_{j\ge1}v^j|S_j|/j`$. Cauchy–Schwarz and the last display give $`O(\sqrt d\log(2d))`$ uniformly in $`z`$. Cauchy's coefficient bound and integrality now give the count. [Related discriminant estimate for the square-width scores](the-fifth-hecke-digit-in-the-transition-of-the-actual-square-width-scores.md#a-uniform-finite-estimate-on-square-windows)

Fix such a $`P`$. It supplies at most $`d`$ reduced roots and a fixed monic $`Q`$ at the specified strides. Write $`A=QC`$ over $`\mathbb Z`$. Given the higher coefficients of $`C`$, two choices differing by $`b`$ at the next coefficient have a difference polynomial with leading coefficient $`b`$. Thus

~~~math
            |b|M(Q)\le M(Q(C_1-C_2))\le\|Q(C_1-C_2)\|_2<2R .
~~~

There are at most $`1+2R/M(Q)`$ choices at each of $`r-\deg Q`$ positions. For $`t>\mu_*`$ this bounds the number of vectors by $`[3(t/\mu_*)^{h+k}]^r`$. Summing over possible $`P`$, roots, and weights gives the upper bound $`X^{2\log_2(t/\mu_*)+o(1)}`$ for the mean of surviving incidences.

For the reverse estimate fix any nontorsion unit of measure $`\mu<t`$ and degree $`d`$. At every completely split prime of its splitting field choose a reduced root $`x`$. Eventually its order is at least $`n`$, since order $`j`$ implies $`p\le|N(\alpha^j-1)|\le2^d\mu^j`$ and $`\mu<2`$. Use $`Q=P^{[h]}P^{[k]}`$, where $`P^{[h]}`$ powers every root with multiplicity. Then $`\deg Q=2d`$ and $`\|Q\|_1\le4^d\mu^{h+k}`$. Every nonzero integer $`C`$ of degree below $`r-2d`$ with coefficients bounded by $`\lfloor R/(2\sqrt r\,4^d\mu^{h+k})\rfloor`$ gives a distinct $`A=QC`$ in the ball since $`\|QC\|_2\le\|Q\|_1\|C\|_2\le R/2`$. There are $`p^{2\log_2(t/\mu)+o(1)}`$ such choices. Completely split primes form a fixed positive proportion of each sufficiently large dyadic interval. Taking fixed $`\mu`$ arbitrarily close to $`\mu_*`$ proves the lower exponent. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

## An unconditional saving

Put $`L_1=\log X`$, $`L_2=\log L_1`$, $`L_3=\log L_2`$. For every fixed $`1<t<\sqrt2`$ there is $`c>0`$ such that, for all sufficiently large $`X`$,

~~~math
       \mathcal E_t(X)\le X^{2\log_2t}
                   \exp\!\left(-c L_1(L_3/L_2)^3\right).
~~~

Indeed each surviving $`P`$ has degree at most $`r=O(\sqrt{L_1})`$. Voutier's bound gives $`\log M(P)\gg (L_3/L_2)^3`$ throughout this range. Bounded degrees follow by finiteness at bounded measure, and $`(\log\log d)/\log d`$ is ultimately decreasing. In the count of multiples use $`1+2R/M(Q)\le3R/M(Q)`$, since $`M(Q)<R`$. In the exponent $`r(h+k)\log t`$ is at most $`2(n-1)\log t`$, while $`r(h+k)\log M(P)\gg L_1(L_3/L_2)^3`$. The factor count and the four-square weights together cost at most $`\exp(O(r^{3/2}\log(2r)+\sqrt{L_1}))`$. This is absorbed in the saving, as is the exceptional contribution. A fixed exponent saving would require replacing the factor $`(L_3/L_2)^3`$ by a positive constant. [Voutier's degree-dependent lower bound](https://arxiv.org/abs/1211.3110)

## Comparison with all pairs of linear conditions

Replace $`\Lambda_{p,x}`$ by the preimage of a uniformly chosen codimension-two subspace $`W\subset\mathbb F_p^r`$. Write $`\Theta_W`$ for its theta series. For a fixed nonzero residue, the inclusion probability is $`v_p=(p^{r-2}-1)/(p^r-1)`$ by transitivity and counting. Hence the exact mean is

~~~math
      \mathbb E_W\Theta_W(z)=v_p\theta(z)^r+(1-v_p)\theta(p^2z)^r.
~~~

Since $`K<p^2`$, only the zero vector from $`p\mathbb Z^r`$ occurs at this scale. Replacing the lattice sum in $`F_p`$ by $`|S_p|\mathbb E_W\Theta_W`$ therefore gives excess at most $`p^{2\log_2t-1+o(1)}`$ at each prime. There are at most $`(2R+1)^r`$ vectors, each four-square weight is $`p^{o(1)}`$, and $`|S_p|v_p=O(p^{-1})`$. The open estimate concerns the specific subspaces cut out by $`A(x^h)=A(x^k)=0`$. Their concentration is the information lost on averaging over all subspaces.

## Isolating the coefficient of a cusp form

There is a stronger comparison that preserves the genus of each individual lattice. Use the finite orthogonal group $`O=O_r(\mathbb F_p)`$ for the standard sum of squares. For each kernel $`W_x=\Lambda_{p,x}\bmod p`$ replace its theta series by the uniform average over $`gW_x`$ for $`g\in O`$. Call the resulting form $`F_p^{\rm av}`$, including the same four square coordinates. Define $`f_p^\circ=F_p-F_p^{\rm av}`$. Then

~~~math
 f_p^\circ\in S_{r/2+2}(\Gamma_0(4p^2)),\qquad
 \left|\,|[q^K]f_p^\circ|-E_p(t)\,\right|\le p^{2\log_2t-1+o(1)}.
~~~

In particular **the mean absolute value of a single cusp-form coefficient** satisfies the theorem and its unconditional saving. There is no unknown constant term to estimate in this version.

For cuspidality, the preimages of $`W_x`$ and $`gW_x`$ are isometric over $`\mathbb Z_p`$. Every $`g`$ lifts to an orthogonal matrix over $`\mathbb Z_p`$: given a lift $`B`$ with $`B^\mathsf{T}B=I+p^jD`$, right multiplication by $`I-p^jD/2`$ removes the error modulo $`p^{j+1}`$. Iterate from $`j=1`$ at this odd prime. At every other finite prime both lattices localize to the standard lattice. They are therefore in the same genus, so the difference of their theta series vanishes at all cusps. Multiplication by the holomorphic $`\theta^4`$ preserves cuspidality. [Cuspidality of differences inside a genus](https://www.sciencedirect.com/science/article/pii/S0022314X84710651)

For the coefficient bound, a nonzero candidate vector has integral norm $`0<\|a\|_2^2\le K<p`$ for large $`p`$. Its residue has nonzero norm $`s`$. The orbit of the residue under $`O`$ is the entire norm-$`s`$ sphere by Witt's extension theorem. That sphere contains $`p^{r-1}+O(p^{r/2})`$ vectors, by additive character orthogonality: each nonzero additive frequency contributes a product of $`r`$ quadratic Gauss sums of magnitude $`\sqrt p`$, with normalization $`1/p`$. Inside any codimension-two subspace the number with norm $`s`$ is at most $`2p^{r-3}`$ by the polynomial root bound in $`r-2`$ variables. The polynomial obtained by subtracting $`s`$ from the restricted quadratic form has nonzero constant term. Thus $`\Pr_g(a\bmod p\in gW_x)=O(p^{-2})`$, uniformly in $`x`$ and the vector. The excess for $`F_p^{\rm av}`$ lies between zero and $`p^{2\log_2t-1+o(1)}`$ by the preceding counting argument. Subtract it from $`E_p(t)`$ and use the reverse triangle inequality. [Witt's extension theorem over finite fields](https://www.math.ubc.ca/~cass/siegel/FiniteFields.pdf#page=8)
