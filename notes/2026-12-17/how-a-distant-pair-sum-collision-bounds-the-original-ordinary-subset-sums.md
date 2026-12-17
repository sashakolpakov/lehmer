# A distant collision of pair sums forces growth at the original binary width

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`Y_n(x)`$ count the sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. There is a set of primes of relative density one on which the following holds at every sufficiently large prime and **every** multiplier of order at least $`n`$. If two different unordered pairs of indices from

~~~math
                    0,\ldots,\lfloor p^{6/25}\rfloor
~~~

give the same sum of powers, then $`Y_n(x)>\exp(n/55)`$. Repeated indices within a pair are allowed, and the common sum can be zero. The conclusion counts only the first $`n`$ powers. The gap estimate below extends the window to $`p^{1/4}\exp(-C n/\ln n)`$ and permits longer strides when the positions share a short description. A previous theorem established this implication at every prime for pairs through $`32n`$. An earlier reduction showed that a hypothetical failure could be selected to have long Sidon windows. Here the bound applies to every marked multiplier on the stated set of primes. [Every-prime bound through 32n](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Earlier selection of multipliers with Sidon windows](../2026-12-15/additive-and-multiplicative-sidon-conditions-on-long-power-windows.md)

There is a stronger conclusion for distant collisions. Fix $`A\ge1`$. Suppose two unordered pairs give the same nonzero sum and differ as multisets of field values. If their exponents are at most $`n^A`$ and span at least $`11n`$, then $`Y_n(x)\ge p/n^{C_A}`$ for a constant $`C_A`$, simultaneously on a density-one set of primes. This assertion needs no lower bound on the order.

## A bound that uses each gap and their common divisor

There is an absolute $`C>0`$ with the following stronger property at a density-one set of primes. Suppose $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $`Y_n(x)\le e^{n/55}`$. Consider any nonzero integer polynomial $`F`$ with coefficient one-norm at most four and $`F(x)=0\bmod p`$. Remove its initial monomial and let $`d_1,\ldots,d_{s-1}`$ be the positive gaps between its consecutive nonzero coefficients, where $`s`$ is the number of occupied sites. For sufficiently large $`p`$ one has $`2\le s\le4`$. Put $`h=\gcd(d_1,\ldots,d_{s-1})`$. Then

~~~math
       \left(\max_i d_i\right) h\prod_{i=1}^{s-1}\frac{d_i}{h}
                  >p\exp\left(-\frac{Cn}{\ln n}\right).                \tag{A}
~~~

In particular, with a suitable absolute $`C'`$, all pair sums through exponent $`p^{1/4}\exp(-C'n/\ln n)`$ determine their unordered index pairs. Indeed a collision would give a nonzero polynomial of one-norm at most four, and the left of (A) is at most the fourth power of the largest exponent. For two pairs each lying in a block of length at most $`n^A`$, with $`A`$ fixed, (A) tests separations up to $`p^{1/2}\exp(-C''n/\ln n)`$ for sufficiently large $`p`$. Two of the three gaps are then at most $`n^A`$ when the blocks are disjoint, so the cost is at most $`n^{2A}`$ times the square of the largest gap. If the blocks overlap the whole span is at most $`2n^A`$. Combining terms at identical indices only reduces the number of gaps and obeys the same bound. The common-divisor factor in (A) also handles patterns obtained by a long dilation.

To prove (A), use the all-prime inverse bound. A slow multiplier as above is a residue root of some monic irreducible nontorsion unit polynomial $`P`$ of degree $`d\le(\ln p)/12`$ and log measure $`H<3/160`$. It is reciprocal by Smyth's theorem. The bounded-measure polynomial count gives a list of at most $`\exp(C_0 n/\ln n)`$ possible $`P`$ for a whole dyad $`2^{n-1}<p<2^n`$. Both ingredients concern the multiplier where the subset sums are measured. [Inverse bound with explicit constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Count of the integer polynomials, equation (3)](how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#counting-irreducibles-with-a-varying-measure-cap)

A root $`\alpha`$ of $`P`$ cannot satisfy $`F(\alpha)=0`$. Split the coefficients into at most four signed slots $`w_j=\pm\alpha^{e_j}`$. At a reciprocal root both the sum of the slots and the sum of their inverses vanish. For four slots their monic root polynomial is even, since the first and third elementary symmetric functions vanish. Its roots pair into opposites. For three slots its first and second elementary symmetric functions vanish, so all quotients of slots are cube roots of unity. For two slots they are opposites. In each case either different exponents have torsion quotient up to sign, forcing $`\alpha`$ to be torsion, or all cancelling slots occur at one exponent with opposite signs, impossible after the coefficients have been combined. The one-slot case has no solution. Consequently every such $`F`$ gives a nonzero integer norm at $`\alpha`$. For the normalized polynomial,

~~~math
           \ln |N F(\alpha)|\le d\ln4+(\deg F)H .
~~~

Every prime where both $`P(x)`$ and $`F(x)`$ vanish divides this integer.

For the count, put $`X=2^{n-1}`$ and split $`h`$ and the $`s-1`$ quotients $`d_i/h`$ into dyadic intervals, with respective upper endpoints $`V,U_1,\ldots,U_{s-1}`$ within a factor two of their entries. In one box there are $`O(V\prod U_i)`$ signed words. Each has degree at most $`3V\max U_i`$. The sum of their log norms for any one $`P`$ is therefore

~~~math
               O\left((n+V\max U_i)V\prod_i U_i\right).
~~~

Since $`V\max U_i`$ is within a fixed factor of the largest gap, this is bounded by $`O(n)`$ times the largest cost permitted in (A) for any box meeting that cost cutoff. Each parameter of a word below the cutoff is at most $`2X`$, so there are $`O(n^4)`$ boxes for all the supports. Multiply by the polynomial census and divide by $`\ln X`$ to count exceptional dyadic primes. Choosing $`C>C_0+1`$ makes the count $`o(X/n)`$. This proves (A) on a density-one set.

The same counting proof gives a reversal condition at any fixed coefficient one-norm bound $`L`$, with a constant depending on $`L`$. For all words below the corresponding gap-cost cutoff, $`F(x)=0`$ implies $`F(x^{-1})=0`$. A failure of reversal would prevent the reciprocal $`P`$ from dividing $`F`$, so the same nonzero norm suffices. The converse follows by applying this implication at $`x^{-1}`$, whose ordinary subset count is the same by reversing the bits and scaling. In particular, for fixed $`j`$, equalities between two sums of $`j`$ powers persist upon inversion throughout a window of length $`p^{1/(2j)}\exp(-C_j n/\ln n)`$ at every slow multiplier on the stated density-one set.

### Long strides with small offsets

The same count allows a long stride shared by several exponents, even when each individual gap is large and their gcd is one. Fix $`A>0`$. At every slow multiplier on a density-one set of primes, the set of exponents

~~~math
       \{am+b: 0\le a,b\le n^A,\ a,b\in\mathbb Z\}
~~~

has distinct unordered pair sums of powers for **every** integer $`1\le m\le\sqrt p\,\exp(-C_A n/\ln n)`$. Here one counts a given exponent once even if it has several representations.

More generally, fix the number $`v`$ of positive integer strides $`m_1,\ldots,m_v`$ and allow exponents $`b+\sum_i a_i m_i`$ with $`|a_i|,|b|\le n^A`$. Distinct exponent pairs again give distinct sums at every slow mark provided

~~~math
                 \big(\max_i m_i\big)\prod_{i=1}^v m_i
                    \le p\exp(-C_{v,A}n/\ln n).
~~~

Indeed, group the strides into dyadic intervals with upper bounds $`M_i`$. There are $`O(n^{O_{v,A}(1)}\prod M_i)`$ candidate relations in a box. After trimming the least exponent, each has span at most $`O_v(n^A\max M_i)`$. The nonzero norm estimate in the proof of (A) now gives a total at most $`n^{O_{v,A}(1)}(\max M_i)\prod M_i`$ per polynomial in the census. All coordinates under the cutoff lie in $`O(n)`$ bins. Summing over boxes and the census gives the same vanishing exceptional fraction. A common shift of all exponents multiplies every pair sum by the same nonzero scalar, so it is unrestricted.

## Averaging the primes where a short word acquires an extra zero

Put $`X=2^{n-1}`$ and consider primes $`X<p<2X`$. Use any finite list of nonzero integer polynomials $`F`$ chosen before the prime. For each $`F`$ fix a width $`1\le j\le n`$ and a rule for which roots $`x\ne0`$ of $`F\bmod p`$ qualify. Suppose every nonzero width-$`j`$ signed word $`W`$, after trimming its initial monomial and making it monic, has this property: each of its irreducible factors over the integers shared with $`F`$ has nonzero reduction at every qualifying $`x`$. Each such $`W`$ has constant term $`\pm1`$. The list can include several widths or rules for the same polynomial.

Let $`\rho_j(x)`$ be the probability that two independent fair binary words of width $`j`$ have the same sum. With an absolute implied constant, set

~~~math
 J_n=\sum_{(F,j)}\left(\ln(2\|F\|_1)+\frac{\deg F}{n}\ln(2n)\right).
~~~

For every nonidentical pair of words remove **all copies** from $`W`$ of factors it shares with $`F`$, obtaining a monic $`W_0`$. If the pair collided at a qualifying mark, $`W_0(x)=0`$, so $`p`$ divides the nonzero integer $`\mathop{\mathrm{Res}}(W_0,F)`$. The constant polynomial $`W_0=1`$ cannot give such a collision. Jensen's inequality gives $`M(W_0)\le M(W)\le\|W\|_2\le\sqrt n`$. Evaluating $`F`$ at the roots of $`W_0`$ shows that the log absolute resultant is at most

~~~math
                n\ln\|F\|_1+\tfrac12(\deg F)\ln n.
~~~

Dividing by $`\ln X`$ bounds the number of possible primes for this draw. For each listed test and each prime choose a qualifying root maximizing the collision probability, if one exists. Take expectations and then sum over the tests. The identical draw has probability $`2^{-j}`$ for that test. Markov's inequality gives, outside $`O(X/n^2)`$ primes per dyad, simultaneously at every qualifying mark,

~~~math
 \frac1{Y_n(x)}\le \rho_j(x)
       \le 2^{-j}+O\left(\frac{n^2(1+J_n)}p\right).                 \tag{1}
~~~

Here the first inequality uses inclusion of the width-$`j`$ support in the width-$`n`$ support and Cauchy–Schwarz. The exceptional dyads together have relative density zero by the prime number theorem. [Related averaged-resultant estimate for power preimages](near-full-ordinary-subset-growth-at-power-preimages-of-moving-units.md#one-estimate-for-the-whole-family-of-power-relations) · [Prime number theorem](https://dlmf.nist.gov/27.12)

## A gap at which a signed relation does not split

Suppose $`F(T)=C(T)+T^mB(T)`$ has two nonzero blocks, with gap $`\Delta=m-\deg C>0`$. Take roots satisfying $`F(x^{-1})\ne0`$ and $`C(x)\ne0`$. Write $`L=\max(\|C\|_1,\|B\|_1)`$ and let $`\theta>1`$ be the real root of $`T^3-T-1`$. The list hypothesis for (1) holds for every width $`j`$ satisfying

~~~math
                         \Delta\ln\theta>(j-1)\ln L .                 \tag{2}
~~~

Indeed, an irreducible reciprocal factor of $`W`$ shared with $`F`$ cannot vanish at $`x`$, since it would also vanish at $`x^{-1}`$. For a nonreciprocal shared factor let $`\alpha`$ be a complex root, $`d\le j-1`$ its degree and $`H=\ln M(\alpha)`$. Smyth's theorem gives $`H\ge\ln\theta`$. At embeddings with $`|\alpha|\ge1`$ bound $`|C(\alpha)|`$ by $`L|\alpha|^{\deg C}`$. At embeddings inside the circle use $`C(\alpha)=-\alpha^m B(\alpha)`$. Since $`\alpha`$ is a unit, multiplication over the embeddings gives

~~~math
             \left|N_{\mathbb Q(\alpha)/\mathbb Q} C(\alpha)\right|
                     \le L^d e^{-\Delta H}.
~~~

Under (2) this integer norm is zero. Thus the shared factor divides $`C`$ and cannot vanish at the mark. The argument depends on the gap even if the second block extends much farther to the right. [Smyth's nonreciprocal bound, equation (15)](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

## Applying the estimate to pair sums

Fix a bound $`M`$ on the largest exponent. First suppose the two field-value multisets differ and the common sum is nonzero. The equality of their inverse sums would give the equality of their products, because the inverse sum of two values is their sum divided by their product. The sum and product would then determine the same unordered pair. Consequently the pair relation fails at $`x^{-1}`$. Also no proper nonempty subcollection of the four signed slots sums to zero. For two slots, cancellation between opposite sides would identify a common element of the two pairs and force equality of the multisets. Cancellation on one side would make the common sum zero. Three slots cannot cancel, since the remaining single slot has nonzero value.

Translate the smallest exponent to zero. Keep all four signed slots, including repetitions, in nondecreasing exponent order and let $`b`$ be their span. The gaps $`\Delta_i`$ after slots $`i=1,2,3`$ sum to $`b`$. A positive gap gives a split with $`L\le L_i=\max(i,4-i)`$ and $`C(x)\ne0`$. Since $`\sum_i\ln L_i=\ln18`$, some positive gap satisfies $`\Delta_i/\ln L_i\ge b/\ln18`$. Thus (2) holds at width

~~~math
                j=\min\left(n,\left\lceil b\,\frac{\ln\theta}{\ln18}
                                            \right\rceil\right).
~~~

In particular $`j=n`$ already for $`b\ge11n`$, since $`\theta^{11}>18`$. If $`b\le32n`$ and the order is at least $`n`$, the cited every-prime bound gives $`Y_n(x)>e^{n/55}`$ regardless of reversal.

After normalization the list for the long spans has $`O((1+M)^3)`$ words, since one of at most four occupied exponents is zero. Fix a maximizing split for each word. Its contribution to $`J_n`$ is at most $`O((1+M)^3(1+M\ln(2n)/n))`$. For $`M\le n^A`$ this proves the stated $`p/n^{C_A}`$ estimate by (1). For any fixed $`0<\delta<1/4`$ take $`M=\lceil(2X)^\delta\rceil`$. At all these long-span marks the resulting bound is

~~~math
                         Y_n(x)\ge p^{\,1-4\delta-o(1)} .                \tag{3}
~~~

## Repeated powers and opposite pairs

When $`r=\mathop{\mathrm{ord}}_p(x)>2M`$, the powers through index $`M`$ are distinct and no two of them are opposites. Thus every pair collision in the stated index sense already falls under the previous section. It remains to treat $`n\le r\le2M`$. The following argument treats all these orders simultaneously, including those at which both pair sums are zero or coincide because indices repeat modulo the order.

For $`\varphi(r)\ge n`$ use $`F=\Phi_r`$, the cyclotomic polynomial. No nonzero word of degree below $`n`$ shares this irreducible factor. The prime $`p`$ does not divide $`r`$, and $`x`$ is a root of $`F\bmod p`$. At each primitive root of unity the absolute value of a signed word is at most $`n`$, so $`\ln|\mathop{\mathrm{Res}}(W,\Phi_r)|\le\varphi(r)\ln n`$. The total dyadic prime cost is $`O(\sum_{r\le2M}\varphi(r))=O(M^2)`$. The argument of (1) gives $`Y_n(x)\ge p^{1-2\delta-o(1)}`$ in this range for $`M=\lceil(2X)^\delta\rceil`$.

For $`\varphi(r)<n`$ one has $`r\le2n^2`$ by $`\varphi(r)^2\ge r/2`$, obtained by multiplying the prime-power formulas. At a complex primitive $`r`$th root the first $`n`$ powers are distinct. Their binary sums have at least $`e^{n/5}`$ values by the entropy bound for sets of distinct complex roots of unity. For each such $`r`$ fix one word for each of $`\lceil e^{n/5}\rceil`$ distinct values. For each pair of representatives the nonzero norm of their difference has absolute value at most $`n^{\varphi(r)}`$. Exclude the dyadic primes dividing these norms. Over all $`r`$ this excludes at most $`e^{2n/5}n^{O(1)}`$ primes, a vanishing fraction since $`2/5<\ln2`$. At every surviving prime **all** representatives are distinct at every residue root of exact order $`r`$, so $`Y_n(x)\ge e^{n/5}`$. [Entropy bound for distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#an-explicit-exponent-for-fair-binary-digits)

With $`\delta=6/25`$, $`(1-4\delta)\ln2=(\ln2)/25>1/55`$. Combining the three ranges with the every-prime short-span theorem proves the assertion for all unordered index pairs. Any fixed $`\delta`$ satisfying $`(1-4\delta)\ln2>1/55`$ works in its place. The order argument by itself also shows that every eligible order through $`p^{12/25}`$ gives $`Y_n(x)>e^{n/55}`$ on a density-one set, since the estimate for orders only uses $`(1-2\delta)\ln2>1/55`$.

## A sharper threshold for signed trinomials

Suppose $`F=1+uT^a+vT^b`$, with $`0<a<b`$, $`u,v\in\{1,-1\}`$, and set $`g=\gcd(a,b)`$. At any root with $`x^{6g}\ne1`$ we can take $`j=\min(n,\deg F_{\rm nc})`$ in (1), where $`F_{\rm nc}`$ is the part remaining after all cyclotomic factors are removed. Ljunggren's theorem says this part is irreducible if nonconstant. Every cyclotomic factor divides $`T^{6g}-1`$, and the total degree of these factors is at most $`2g`$. Indeed, at a complex torsion root $`z`$ the two unit complex numbers $`uz^a,vz^b`$ summing to $`-1`$ are the two primitive cube roots of unity, in either order. Each assignment admits at most $`g`$ choices of $`z`$. They are simple roots since the two terms in the logarithmic derivative have magnitudes $`a,b`$. Thus no factor shared with a word of degree below $`j`$ can vanish at the specified mark. A wholly cyclotomic trinomial has no such mark. [Ljunggren's trinomial theorem](https://tidsskrift.dk/math/article/view/10593) · [Formulation including common exponent divisors, Lemma 4.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/0C82118581459F6857846D6BA21018C1/S1461157014000436a.pdf#page=10)

In particular, for fixed $`A\ge1`$, on a density-one set of primes any signed trinomial with $`g=1`$ and $`n\le b\le n^A`$ at a multiplier of order at least $`n`$ gives $`Y_n(x)\ge p/n^{C_A}`$. Here $`j\ge n-2`$. Moreover all the binary sums through width

~~~math
            t=\min\left(j,\left\lfloor\frac{\ln2}{\ln3}n
                                      -C_A\ln n\right\rfloor\right)
~~~

are pairwise distinct, with $`C_A`$ sufficiently large and $`n`$ sufficiently large. Apply the same resultant estimate to **every** nonzero signed word of width $`t`$. For each of the polynomially many tests there are at most $`3^t`$ such words, each costing $`n^{O_A(1)}`$ exceptional dyadic primes. The stated choice makes their total $`o(X/n)`$. The assertion about full distinctness at this shorter width also applies to the polynomially long pair-sum tests satisfying (2).

These results give a necessary condition for slow growth at the measured multiplier itself. It remains open whether the first $`n`$ powers also have uniform exponential subset growth when pair sums stay distinct throughout the longer window.
