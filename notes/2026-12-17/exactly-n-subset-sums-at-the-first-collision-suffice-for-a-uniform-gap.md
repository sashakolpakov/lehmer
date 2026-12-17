# Exactly n subset sums at the first collision suffice for a uniform gap

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`Y_j(x)`$ the number of distinct subset sums of $`1,x,\ldots,x^{j-1}`$ in $`\mathbb F_p`$. Set $`g=(\ln Y_n(x))/n`$. Call $`a`$ the first width at which $`Y_a(x)<2^a`$. Fix any function $`L(p)\to\infty`$, however slowly, and any $`K>0`$.

It suffices for a positive Mahler gap to prove a uniform lower bound $`g\ge c>0`$ on a density-one set of primes just for the following multipliers.

* The multiplier $`x`$ is a square and $`K\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$.
* The number of distinct sums at the first collision is **exactly** $`Y_a(x)=n`$. Here $`a=b\ell+1`$ with a prime $`b\ge(\ell+1)^{10}`$ and $`1\le\ell\le L(p)`$.
* At width $`a`$, two words with the same sum agree at every site outside $`0,b,\ldots,b\ell`$. Restricted to these sites their equivalence relation is exactly the subset-sum partition of $`1,x^b,\ldots,(x^b)^\ell`$, independently of the shared digits elsewhere.

The exponent $`c`$ must hold for all these marks on the density-one set. The dyads in the proof can be sparse. An unrestricted failure would give a fixed positive proportion of counterexamples on infinitely many of them, which suffices against natural prime density one. Conversely the published finite-field criterion gives exponential growth without these extra tests on a density-one set if a positive Mahler gap holds. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

There is also an all-prime estimate independent of any positive-gap assumption. For every sufficiently large prime with $`\mathrm{ord}_p(x)\ge n`$, the first two width conditions $`Y_a(x)=n`$, $`a=b\ell+1`$, and just **one** collision on the indicated progression, with $`b`$ prime and $`b\ge(\ell+1)^{10}`$, imply

~~~math
             g\gg \left(\frac{\ln\ln(3+\ell)}{\ln(3+\ell)}\right)^3 .
~~~

The implied constant is absolute. Thus bounded compressed length gives the full positive exponent on that class. Proving a constant independent of the unbounded compressed lengths remains open.

## Fixing the integer dyad from the native first collision

Suppose nontorsion units have arbitrarily small positive log measure. Choose one $`\beta`$ with $`H=\ln M(\beta)`$ sufficiently small for the required order and any proposed positive exponent $`c`$. Fix $`E=\mathbb Q(\beta)`$ of degree $`d`$ and $`D=E(\sqrt\beta)`$, so each degree-one reduction in $`D`$ makes the image of $`\beta`$ a square. Write $`Y_j(\beta)`$ for the native subset count. All logarithms are natural unless a base is shown. The embedding-box bound gives $`Y_j(\beta)\le C_\beta(1+j)^d e^{jH}`$: the sums are algebraic integers with embedding radii bounded by $`j\max(1,|\sigma\beta|)^{j-1}`$, and enlargement by a fixed lattice fundamental domain costs a bounded volume factor. Since $`H<\ln2`$ there is a first native collision at some width $`\ell+1`$. Its count $`m_0=Y_{\ell+1}(\beta)`$ satisfies

~~~math
                        2^\ell\lt m_0<2^{\ell+1}.
~~~

Adding the nonzero last site strictly enlarges the finite support in a characteristic-zero additive group. The compressed width $`\ell+1`$ and the integer $`m_0`$ remain fixed while the new dyad varies.

For all sufficiently large primes $`b`$, $`\beta`$ is not a $`b`$th power in $`E`$. Any such root is a nontorsion algebraic unit generating $`E`$, with log measure $`H/b`$; a fixed degree admits only finitely many positive log measures at most $`H`$ by the coefficient bound. For prime $`b`$, reducibility of $`T^b-\beta`$ over $`E`$ would imply a $`b`$th root in $`E`$. Indeed an irreducible factor of degree $`1\le m<b`$ has a root $`\alpha`$ with $`\alpha^b=\beta`$ and $`N_{E(\alpha)/E}(\alpha)^b=\beta^m`$. Bézout for $`m,b`$ gives a $`b`$th root of $`\beta`$ in $`E`$. Thus the minimal polynomial of a radical $`\alpha=\beta^{1/b}`$ over $`\mathbb Q`$ is $`P_\beta(T^b)`$, of degree $`bd`$, where $`P_\beta`$ is the minimal polynomial of $`\beta`$. Its log measure is still $`H`$.

The basis $`1,\alpha,\ldots,\alpha^{b-1}`$ over $`E`$ makes the $`b`$ classes of positions modulo $`b`$ independent for equality of native sums. At width $`b\ell`$ each row has $`\ell`$ bits and no collisions. At width $`a=b\ell+1`$ the row starting at zero has $`\ell+1`$ bits and contributes $`m_0`$ distinct sums. All other rows still have $`\ell`$ bits. Hence $`a`$ is the first colliding width and its support has size

~~~math
                         n_b=2^{(b-1)\ell}m_0 .
~~~

In particular $`2^{b\ell}<n_b<2^{b\ell+1}`$ and $`a=\lceil\log_2 n_b\rceil`$. The full partition at this width has exactly the claimed row structure.

Put $`X=2^{n_b-1}`$, so every prime in $`(X,2X]`$ has natural width $`n=n_b`$. The prime ideal theorem gives total weight $`(1+o_D(1))X`$ of degree-one prime ideals of $`D`$ in that dyad, counting each with $`\ln p`$. Removing the ideals where $`\beta`$ has order at most $`K\sqrt{2X}`$ costs at most $`O_K([D:E]H X)+o_{D,K}(X)`$: sum the log norms of the nonzero $`\beta^i-1`$, bounded separately by $`[D:\mathbb Q]\ln2+i[D:E]H`$. Take $`H`$ sufficiently small at the start. Also remove primes $`p\equiv1\pmod b`$. The Brun–Titchmarsh inequality bounds their count by $`O(X/((b-1)\ln(X/b)))`$. Thus even after lifting them to $`D`$ their weight is $`o_D(X)`$ as $`b\to\infty`$. The fixed field $`D`$ permits these estimates on the moving dyads with a remaining proportion bounded below independently of $`b`$. [Degree-one ideals and order estimate](reversing-local-powers-in-simultaneous-ordinary-subset-sum-tests.md) · [Brun–Titchmarsh inequality](https://ems.press/content/serial-article-files/39043#page=5)

At each remaining ideal, raising to the $`b`$th power is an automorphism of $`\mathbb F_p^\times`$. The unique $`b`$th root $`x`$ of the image of $`\beta`$ has the same order and is a square. It is a root of $`P_\beta(T^b)`$ modulo $`p`$. Every native equality therefore reduces. Conversely any difference at width $`n`$ that is nonzero at $`\alpha`$ has log absolute norm at most $`bd\ln(2n)+nH<\ln p`$ for large $`b`$, since $`b=O_\beta(\ln n)`$ and $`H`$ is small. Thus reduction preserves the entire partition at width $`n`$, and by padding with zeros also at width $`a\le n`$. In particular the integer $`Y_a(x)=n`$ is attained exactly.

At every width $`j`$ the row decomposition and the native box bound give $`Y_j(\alpha)\le [C_\beta(2+j/b)^d]^b e^{jH}`$ by multiplying the bounds for rows of lengths $`\lfloor j/b\rfloor`$ and $`\lceil j/b\rceil`$. Consequently $`g\le H+o_\beta(1)`$ on these marks. Choosing $`H<c`$ contradicts the proposed exponent. Every prime accounts for at most $`[D:\mathbb Q]\ln(2X)`$ surviving weight, so the selected rational primes have a positive lower proportion independent of $`b`$. For large $`b`$ one has $`b\ge(\ell+1)^{10}`$ and $`L(p)\ge\ell`$ throughout each selected dyad. This proves the sufficiency.

## A lower bound from the compressed degree at any eligible prime

Now start with an arbitrary prime mark satisfying the all-prime hypotheses. Independence at width $`a-1`$ and the equality $`Y_a(x)=n`$ give $`b\ell=a-1\le\log_2 n`$. The difference of two colliding words supported on the progression gives, after a monomial and sign normalization, an integral polynomial $`J(T)`$ of degree at most $`\ell`$ with coefficients in $`\{-1,0,1\}`$ and unit leading and constant coefficients, vanishing at $`x^b`$. The order of $`x^b`$ is at least $`n/b>2\ell^2`$ for sufficiently large $`n`$, uniformly since $`b\ell\le\log_2 n`$. Thus any irreducible factor $`P`$ of $`J`$ vanishing at $`x^b`$ is nontorsion. Indeed a cyclotomic factor $`\Phi_v`$ of degree at most $`\ell`$ has $`v\le2\varphi(v)^2\le2\ell^2`$, by the elementary product formula for $`\varphi`$. A reduction root of $`\Phi_v`$ always satisfies $`z^v=1`$.

Write $`\psi`$ for a root of $`P`$ and $`H_0=\ln M(\psi)`$. Each monic integral factor has measure at least one, so Jensen and Parseval give $`0<H_0\le\frac12\ln(\ell+1)`$. Put

~~~math
                  f(u)=\left(\frac{\ln\ln(3+u)}{\ln(3+u)}\right)^3.
~~~

Voutier's degree bound and positivity at bounded degree give $`H_0\gg f(\ell)`$, uniformly for degrees at most $`\ell`$. If $`\psi`$ has a $`b`$th root in $`\mathbb Q(\psi)`$, the root generates the same field and is a nontorsion unit of log measure $`H_0/b`$, hence $`H_0/b\gg f(\ell)`$ as well. In this case $`b\ll\ln(\ell+1)/f(\ell)`$. With $`b\ge(\ell+1)^{10}`$ this can occur for only bounded pairs $`(b,\ell)`$. [Voutier's degree bound](https://doi.org/10.4064/aa-74-1-81-95)

Outside these bounded pairs, the prime-degree norm argument above shows that $`P(T^b)`$ is irreducible. Its root $`\xi`$ has log measure $`H_0`$ and degree at most $`b\ell`$, and $`P(x^b)=0`$ gives the marked reduction at $`x`$. For the bounded exceptional pairs choose instead any irreducible factor of $`P(T^b)`$ vanishing at $`x`$. Its root $`\xi`$ remains a nontorsion unit, since its $`b`$th power is conjugate to $`\psi`$. There are only finitely many such possibilities from the bounded signed coefficient boxes and bounded $`b`$. Thus, writing $`H'=\ln M(\xi)`$, after adjusting absolute constants the same inequalities hold in both cases:

~~~math
        H'\gg f(\ell),\qquad H'\ll\ln(2+\ell),\qquad
        \deg \xi\le b\ell\le\log_2n .
~~~

Take $`q=\min\{n,\lfloor(\ln p)/(2\max(1,H'))\rfloor\}`$. At width $`q`$, any difference nonzero at $`\xi`$ has log absolute norm at most $`qH'+(\deg\xi)\ln(2q)\le\frac12\ln p+O((\ln n)^2)<\ln p`$. Hence the native and reduced binary partitions there agree. The maximum-atom bound gives $`Y_q(\xi)\ge e^{q I(H')}`$, where $`I(u)`$ increases on $`u>0`$ and $`I(u)/u\to1`$ as $`u\downarrow0`$. Monotonicity of support in the width yields

~~~math
                  g\ge (q/n)I(H')\gg
                              \frac{\min(1,H')}{\max(1,H')} .
~~~

For $`H'\le1`$ this is $`\gg f(\ell)`$. For $`H'>1`$ it is $`\gg1/\ln(2+\ell)\gg f(\ell)`$. This proves the all-prime lower bound with no dependence on $`b`$ in the final rate. [Native finite-word atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
