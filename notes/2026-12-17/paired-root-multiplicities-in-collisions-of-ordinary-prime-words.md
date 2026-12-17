# Paired root multiplicities in collisions of ordinary prime words

At a prime $`p`$ set $`n=\lceil\log_2p\rceil`$. Subtract two independent fair binary words of length $`n`$ as polynomials to obtain $`F`$. Write $`m_y`$ for the multiplicity of any nonzero $`y\in\overline{\mathbb F}_p`$ as a root, zero off the roots, when $`F\ne0`$. Fix $`q\ge2`$ and $`\kappa>0`$. At every sufficiently large prime,

~~~math
 \Pr\left\{F\ne0,\quad
   \sum_{y\ne0}\max_{\substack{\lambda^q=1\\\lambda\ne1}}
                   \min(m_y,m_{\lambda y})^2\ge\kappa n\right\}
                      \le \exp(-c_{\kappa,q}n).                         \tag{1}
~~~

Orders of the roots themselves can be arbitrarily large. A single pair with multiplicities of order $`\sqrt n`$ can meet the hypothesis. If a fraction $`\eta`$ of the pairs colliding at any multiplier $`x`$ satisfy the event in (1), the number $`Y_n(x)`$ of distinct subset sums of its first $`n`$ powers is at least $`\eta\exp(c_{\kappa,q}n)`$. Indeed $`\Pr(F(x)=0)\ge1/Y_n(x)`$ by Cauchy–Schwarz. [Simple roots related by powers](power-related-roots-of-one-ordinary-binary-collision.md) · [Multiplicity bounds for one collision](which-roots-can-occur-in-a-typical-collision-of-ordinary-prime-words.md)

## Comparing a fixed polynomial with a fresh word

For nonzero polynomials write $`K_p(F,H)`$ for the sum of squared multiplicities of the nonzero roots of their gcd modulo $`p`$. Fix $`C\ge1`$. Uniformly over primitive nonzero integer polynomials $`H`$ of degree at most $`Cn`$, with Mahler measure at most $`n^C`$ and both extreme nonzero coefficients prime to $`p`$,

~~~math
 \Pr\{ F\ne0,\ K_p(F,H)\ge\kappa n\}\le \exp(-c_{\kappa,C}n).          \tag{2}
~~~

In particular $`H`$ may be chosen as any nonzero difference independently sampled conditional on a collision at $`x`$. If $`Y_n(x)=\exp(o(n))`$, two independent differences sampled conditional on collisions at $`x`$ have exponentially small probability of both being nonzero and sharing squared multiplicity at least $`\kappa n`$. This includes simple roots at all orders.

Trim powers of $`T`$ from both polynomials and normalize the leading sign of $`F`$ to get a monic unit polynomial $`W`$. Jensen and Parseval give $`M(W)\le\sqrt n`$. Write $`a_i,c_i`$ for the respective exponents in $`W,H`$ of the primitive rational irreducibles $`P_i`$. At each residue root of $`WH`$ choose among factors vanishing there one maximizing $`a_i+c_i`$. The excess $`E_y`$ of the residue multiplicity over that maximum satisfies

~~~math
                  \sum_y E_y=O_C(\ln n).
~~~

Indeed in each squarefree layer $`S_j=\prod_{a_i+c_i\ge j}P_i`$ of degree $`s`$, the difference between its degree and its number of distinct residue roots is at most $`v_p(\mathrm{disc}(S_j))`$. The leading coefficient is a $`p`$-adic unit, so the Sylvester rank defect gives this bound. The Vandermonde estimate $`|\mathrm{disc}(S_j)|\le s^s M(S_j)^{2s-2}`$ holds also for nonmonic layers. The layer degrees sum to at most $`(C+1)n`$, and every layer has measure at most $`n^{C+1/2}`$. Dividing the sum of the log discriminant bounds by $`\ln p\asymp n`$ gives the estimate. A root occurs in exactly $`\max_i(a_i+c_i)`$ distinct layers. [Squarefree layers and discriminants](which-roots-can-occur-in-a-typical-collision-of-ordinary-prime-words.md#bounding-the-effect-of-reduction-on-root-multiplicities)

At the chosen $`i`$ the gcd multiplicity at $`y`$ is at most $`\min(a_i,c_i)+E_y`$, since the two nonnegative excesses in $`W,H`$ sum to $`E_y`$. At most $`\deg P_i`$ residue roots are assigned to $`i`$. For the monic rational gcd $`G`$ and the sum $`K(G)`$ of squared complex root multiplicities the Euclidean triangle inequality gives

~~~math
               \sqrt{K_p(F,H)}\le\sqrt{K(G)}+O_C(\ln n).                \tag{3}
~~~

There are $`\exp(o_C(n))`$ candidate monic unit divisors of $`H`$, uniformly for fixed $`C`$. At each fixed degree cutoff $`D`$ only finitely many monic factors of degree at most $`D`$ have measure at most $`e`$, by the coefficient bounds. Those cost $`O_D(\ln(2+Cn))`$ in the logarithm of the number of divisors. Factors of measure above $`e`$ have total multiplicity $`O_C(\ln n)`$, and factors of degree above $`D`$ have total multiplicity at most $`Cn/D`$. On these use $`\ln(1+a)\le a\ln2`$ at multiplicity $`a`$. Divide by $`n`$ and let $`D`$ increase.

For any fixed nonconstant monic unit $`G`$, the chance $`G\mid F`$ is at most $`\exp[-cK(G)\ln(1+n/K(G))]`$ by the native collision-entropy theorem. In (2), (3) implies $`K(G)\ge\kappa n/2`$ eventually. The function $`u\ln(1+n/u)`$ increases for $`u>0`$. Summing over the divisors proves (2). Conditioning the fresh pair on collision at $`x`$ costs at most $`Y_n(x)`$. [Collision entropy with multiplicities, inequality (1)](../../research/lehmer-mahler-measure/how-every-root-multiplicity-affects-the-entropy-of-a-binary-word.md)

## Revealing all but one residue class

First test multipliers of one exact order $`a\mid q`$, $`a\ge2`$, with $`p>q`$. Reveal all coefficients outside the positions divisible by $`a`$, giving $`F(T)=R(T)+A(T^a)`$. The difference $`A`$ still has $`\lceil n/a\rceil`$ independent ordinary positions. The event $`R=0`$ has probability $`2^{-(n-\lceil n/a\rceil)}`$. Otherwise, for a primitive complex $`a`$th root $`\zeta`$, form the nonzero integer polynomial

~~~math
            H_0(T)=\prod_{u\in(\mathbb Z/a\mathbb Z)^\times}
                           (R(\zeta^uT)-R(T)).
~~~

Both extreme nonzero coefficients have absolute value at most $`2^{\varphi(a)}`$ and are nonzero, being up to sign norms of $`1-\zeta^j`$ with $`a\nmid j`$. Its degree is at most $`\varphi(a)n`$, and its measure is at most $`(2n)^{\varphi(a)}`$ by the circle supremum. Trim it and take its primitive part $`H`$. For large $`p`$ the nonzero residue roots with multiplicities are preserved, and the norm factors use all primitive $`a`$th roots in characteristic $`p`$.

For every such $`\lambda`$, $`F(\lambda T)-F(T)=R(\lambda T)-R(T)`$. At $`y`$ the multiplicity of the corresponding factor of $`H`$ is at least $`\min(m_y,m_{\lambda y})`$. If the sum using only rotations of this exact order reaches $`\kappa'n`$, then $`K_p(F,H)\ge\kappa'n`$. The estimate (3) and the divisor count still apply. It remains to bound the conditional probability that a fixed candidate $`G`$ divides $`F`$, since the coefficients of $`R`$ have already been exposed.

Define $`G_a`$ by mapping the roots $`\alpha`$ of $`G`$ to $`\alpha^a`$, using the maximum multiplicity in each fiber. It is a monic integral unit polynomial by conjugacy and integrality. Each fiber has at most $`a`$ roots, so $`K(G_a)\ge K(G)/a`$. For every integer polynomial $`B`$,

~~~math
              G(T)\mid B(T^a)\quad\Longleftrightarrow\quad G_a\mid B.
~~~

This uses nonvanishing of the derivative of the power map at nonzero complex roots. Hence $`G\mid R(T)+A(T^a)`$ prescribes one class of $`A`$ modulo $`G_a`$ if possible. An independent difference has its largest atom at zero by Cauchy–Schwarz. The same native entropy estimate at width $`\lceil n/a\rceil`$ bounds this atom by $`\exp(-c_{\kappa',a}n)`$ for $`K(G)\ge\kappa'n/2`$. Sum over the divisor list and average over $`R`$. The squared maximum in (1) is bounded by the sum of squared maxima over the nontrivial exact orders dividing $`q`$. One such order therefore contributes at least $`\kappa'n`$ with $`\kappa'=\kappa/\#\{a>1:a\mid q\}`$. This proves (1).
