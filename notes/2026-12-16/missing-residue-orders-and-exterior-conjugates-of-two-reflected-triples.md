# Missing residue orders and exterior conjugates of two reflected triples

Let $`0<a<D<m`$ and consider the ordinary equality of two reflected triples, whose polynomial is

~~~math
   W(T)=1+T^a+T^D-T^m(1+T^{D-a}+T^D).
~~~

Two restrictions on individual factors hold uniformly in the three exponents. First, a single explicitly determined order is missing at **every** prime ideal of the field of any nontorsion root. All its divisors have an exact cyclotomic resultant formula. Second, allowing arbitrary signs on the six sites, at polynomial separations every nontorsion factor has a growing number of exterior conjugates. In particular each fixed upper bound on that number leaves only finitely many hosts with $`m\le D^C`$ for fixed $`C`$.

## The orders excluded by an ordinary equality

Put $`k_1=m-a`$, $`k_2=m`$, $`k_3=m+D-a`$, and $`K=k_1+k_2+k_3=3m+D-2a`$. The pair sums of $`k_1,k_2,k_3`$ are the three upper exponent positions translated by $`m-a`$. Thus

~~~math
    T^{m-a}W(T)=1-T^K-\prod_{j=1}^3(1-T^{k_j}).                      \tag{1}
~~~

For every root $`\alpha`$ and every prime ideal of $`\mathbb Q(\alpha)`$, its reduction is nonzero because $`\alpha`$ is a unit. If the multiplicative order of that reduction divides $`K`$, (1) implies it divides some $`k_j`$. In particular **the order $`K`$ never occurs**. For a nontorsion $`\alpha`$, the algebraic integer $`\alpha^K-1`$ has no primitive prime-ideal divisor. More generally the same conclusion holds at every $`L\mid K`$ dividing none of the $`k_j`$.

For each such $`L`$ put $`h_j=L/\gcd(L,k_j)>1`$. At primitive $`L`$th roots the first term $`1-T^K`$ vanishes. Raising the primitive roots to the power $`k_j`$ covers every primitive $`h_j`$th root equally often. Taking absolute products in (1) yields

~~~math
       |\mathop{\mathrm{Res}}(\Phi_L,W)|=
                \prod_{j=1}^3\Phi_{h_j}(1)^{\varphi(L)/\varphi(h_j)}.   \tag{2}
~~~

When all three $`h_j`$ have at least two different prime divisors the right side is one. Then $`\Phi_L(\alpha)`$ is an algebraic unit for every root $`\alpha`$. For a prime power $`h_j=\ell^e`$ the corresponding base $`\Phi_{h_j}(1)`$ is $`\ell`$, so (2) also bounds the norms factor by factor when it exceeds one.

The original six-term mass formula makes the missing order relevant at the degree scale. Along a hypothetical sequence with $`H=\ln M(\alpha)\to0`$ in this family, $`m/D\to\infty`$ and $`mH/d=\ln M(1+T^a+T^D)+o(1)`$ for $`d=\deg\alpha`$, after excluding the reciprocal seed which already factors. In particular $`K/d\to\infty`$. The usual primitive-divisor theorem supplies a cutoff depending on $`d`$. A bound $`K\le C d`$ on these absent orders, with absolute $`C`$, would supply the positive gap for ordinary reflected triples. The formula above gives the absence and leaves that linear bound open. [Six-term reduction](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md) · [Factorwise mass formula](../../research/lehmer-mahler-measure/the-mahler-mass-of-each-factor-in-reciprocal-trinomial-pairs.md) · [Schinzel's primitive prime-ideal divisor theorem](https://www.mathnet.ru/links/46b20cbbedfef6ee0d9f2cc34193045f/sm3975_eng.pdf#page=1)

The missing order extends to **all sign choices in the unresolved six-term family**. Write $`A=1+cT^a+eT^D`$ and $`W_\sigma=A+\sigma T^m A^*`$, where $`c,e,\sigma`$ are signs and $`A^*(T)=T^D A(1/T)`$. Set $`t=-\sigma ce`$ and let $`(Z_1,Z_2,Z_3)=(tT^{k_1},tcT^{k_2},teT^{k_3})`$. Then

~~~math
    tT^{m-a}W_\sigma=(Z_1+Z_2+Z_3)-(Z_1Z_2+Z_2Z_3+Z_3Z_1)
                    =1+\sigma T^K-\prod_{i=1}^3(1-Z_i).
~~~

If $`\sigma=-1`$ then no reduction of a root has order $`K`$. Otherwise its $`K`$th power would be one and some $`Z_i=1`$ would give $`K\mid2k_i`$, impossible since $`2k_i\le2k_3<K`$. If $`\sigma=1`$ the missing order is $`2K`$. In residue characteristic two an even order is impossible, and in odd characteristic a point of order $`2K`$ has $`K`$th power $`-1`$, again forcing $`2K\mid2k_i`$. Thus a degree-linear upper bound on these particular missing primitive indices would give the uniform gap for every signed six-term factor, by the preceding reduction.

## The unique factor at a prime missing order

Suppose $`K`$ itself is prime. Since $`k_j<K`$, (2) gives $`|\mathop{\mathrm{Res}}(\Phi_K,W)|=K^3`$. Let $`W_0=W/(T-1)`$. Differentiating (1) at one gives $`W_0(1)=-K`$. In $`\mathbb F_K[T]`$, the term $`1-T^K`$ vanishes to order $`K`$ at one while each $`1-T^{k_j}`$ has a simple zero there. Here $`K>3`$, so $`W_0`$ has residual multiplicity exactly two at one.

Over $`\mathbb Z_K`$, Hensel factorization of the monic associate of $`W_0(1+U)`$ splits the residual factor $`U^2`$ from a complementary factor whose value at zero is a unit. The quadratic factor has constant term of valuation one and is Eisenstein. Hence precisely one rational irreducible factor $`P_*`$ of $`W_0`$ has $`K\mid P_*(1)`$, it occurs with multiplicity one, and $`|P_*(1)|=K`$. In its field the local factor defines a ramified quadratic extension of $`\mathbb Q_K`$. This factor is nontorsion. Indeed the only cyclotomics with value at one divisible by $`K`$ are $`\Phi_{K^j}`$ for $`j\ge1`$, whose degrees are at least $`K-1>\deg W_0=m+D-1`$. Every other monic irreducible factor of $`W_0`$ has $`|P(1)|=1`$.

## How many exterior conjugates a factor must carry

Allow the six coefficients on $`0,a,D,m,m+D-a,m+D`$ to be arbitrary signs. Let $`P`$ be a noncyclotomic irreducible factor, $`d=\deg P`$, $`H=\ln M(P)`$, and let $`v`$ count its roots strictly outside the unit circle. For $`1\le v\le 2D`$ one has

~~~math
 H\le \frac{2v}{D}\log\frac{2eD}{v}.                                   \tag{3}
~~~

The third-highest exponent is exactly $`D`$ below the highest. Write $`\ell_z=\ln^+|z|`$. The Jensen estimate for a signed six-term host gives $`\sum_{W(z)=0}(\ell_z-u/D)_+\le4e^{-u/2}`$ for all $`u\ge0`$, counting multiplicities. It follows by normalizing at the top monomial on $`|T|=e^{u/D}`$. The leading binomial has logarithmic mean zero and its modulus is at least the circular angular distance of the second term from cancellation divided by $`\pi`$. The remaining four terms have modulus at most $`4e^{-u}`$. Integrating the logarithmic excess gives the stated estimate. The same upper bound applies to the sum over the subset of roots of $`P`$. Consequently $`H\le vu/D+4e^{-u/2}`$. Taking $`u=2\ln(2D/v)`$ proves (3). [Jensen estimate, equation (2)](../2026-12-14/how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md#a-bound-from-the-three-highest-terms)

Writing $`N=m+D`$, there is an absolute $`c>0`$ such that, for all sufficiently large $`N`$,

~~~math
             v\ \ge\ c D\frac{(\ln\ln N)^2}{(\ln N)^3}.                \tag{4}
~~~

For large $`d`$, Voutier gives $`H>\tfrac14(\ln\ln d/\ln d)^3`$, which is at least $`\tfrac14(\ln\ln N/\ln N)^3`$ once $`d\ge16`$ because $`d\le N`$. The bounded degrees have a fixed positive gap by Northcott and Kronecker. Set $`\rho=(\ln\ln N/\ln N)^3`$. For $`y=v/D\le2`$ the function $`2y\ln(2e/y)`$ increases. Comparing (3) with $`H\gg\rho`$ gives $`y\gg\rho/\ln(2/\rho)`$, since taking $`y=c_0\rho/\ln(2/\rho)`$ gives $`2y\ln(2e/y)\le 4c_0\rho`$ for all sufficiently small $`\rho`$. This yields (4), and $`v>2D`$ already satisfies it. [Voutier, effective lower bound on heights](https://doi.org/10.4064/aa-74-1-81-95)

At $`m\le D^C`$ for fixed $`C`$, the bound in (4) is $`\gg_C D(\ln\ln D)^2/(\ln D)^3`$. More generally it diverges when $`D\to\infty`$ and $`\ln m=o(D^{1/3}(\ln D)^{2/3})`$. In the latter statement, if $`\ln N\le D^{1/4}`$ divergence follows immediately from (4). Otherwise $`\ln\ln N\ge (\ln D)/4`$, giving divergence under the stated hypothesis. Thus for any fixed exterior-count bound and $`m\le D^C`$ only finitely many host polynomials can have such a nontorsion factor. This argument allows nonreal exterior roots and imposes no condition on their multiplicative dependence. A positive uniform lower bound for factors with unrestricted exterior count and separation remains open.
