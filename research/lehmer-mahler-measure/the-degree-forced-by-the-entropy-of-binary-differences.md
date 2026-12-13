# The degree forced by the entropy of binary differences

Fix $`C>0`$. At an odd prime $`p`$ let $`n=\lceil C\ln p\rceil`$ and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Take independent fair bits and an independent copy of their sum. Put
```math
 X=\sum_{i=0}^{n-1} B_i x^i,\qquad h=H(X),\qquad
 \Delta=H(X-X')-h,\qquad
 g(v)=\left(\frac{\ln\ln(4+v)}{\ln(4+v)}\right)^3 .
```
Entropy is in nats. At every sufficiently large prime, uniformly in the mark,
```math
                          h/n\gg_C g(\Delta).                           \tag{1}
```
More precisely there are positive constants $`a_C,c_C,K_C`$ such that for $`h\le c_C n`$ there is a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$ with
```math
 [\mathbb Q(\alpha):\mathbb Q]\ln2\le 2\Delta+K_C(1+\Delta)e^{-a_C n/(1+\Delta)},\qquad
 \log M(\alpha)\ll_C h/n.                                              \tag{2}
```
If in addition $`\Delta\le c_C n/\ln n`$, all equalities between width-$`n`$ words with digits in $`\{-1,0,1\}`$ agree before and after reduction, and the degree is at most $`2\Delta/\ln2`$. For example, if $`\Delta\le(\ln n)^A`$ for fixed $`A>0`$, (1) gives $`h/n\gg_{C,A}(\ln\ln\ln n/\ln\ln n)^3`$ for large $`n`$.

## What the sum and the difference know in common

For any $`n`$ jumps in an odd prime cycle let $`W\subseteq\mathbb F_2^n`$ be the span of the coefficient parities of all modular zero words with integer coefficients in $`[-2,2]`$. The two vectors of bits defining $`X,X'`$ have a uniform sum modulo two. Its image $`Z`$ in $`\mathbb F_2^n/W`$ can be read from either $`U=X+X'`$ or $`V=X-X'`$. Indeed a pair of representations of either output differ by a word counted in $`W`$, and addition and subtraction agree modulo two. The invertible transformation $`(X,X')\mapsto(U,V)`$ preserves joint entropy. By complementing bits, $`U`$ and $`V`$ have the same entropy. Hence
```math
  2\Delta=I(U;V)=(n-\dim W)\ln2+I(U;V\mid Z).                         \tag{3}
```
In characteristic zero, for a degree-$`d`$ algebraic integer and $`n\ge d`$, the common information includes the native sum modulo $`2\mathbb Z[\alpha]`$. The first $`d`$ powers form an integral basis of this order, so the native residue is uniform on $`2^d`$ values. Below we bound its ambiguity given a single modular output before establishing exact agreement.

## Large digit alphabets at small difference entropy

Write $`h_Q(t)`$ for the entropy at $`x`$ of $`t`$ independent uniform digits from $`0,\ldots,Q-1`$. For $`Q=2^j`$ we have
```math
 h_Q(n)\le h+3(j-1)\Delta \qquad (j\ge1).                    \tag{4}
```
For independent $`A,B,D`$ the gain $`H(A+B+D)-H(A+B)`$ is bounded by $`H(A+D)-H(A)`$, by data processing on the information about $`D`$. For independent copies $`X,Y,Y'`$ the pair $`(X+Y+Y',Y-Y')`$ determines $`X+2Y`$ and has conditional entropy $`h`$ given $`X,Y`$. Therefore
```math
 H(X+2Y)\le H(X+Y+Y')+H(Y-Y')-h\le h+3\Delta .
```
A uniform $`2^j`$-digit word is a sum of independent binary digit planes $`2^i X_i`$ for $`0\le i<j`$. On adding plane $`i\ge1`$, compare its entropy gain with that for the single preceding plane $`2^{i-1}X_{i-1}`$. The remaining lower planes are independent noise, so each gain is at most $`H(X+2Y)-h\le3\Delta`$. This proves (4). If $`n\le t\le2n`$, splitting the sites into two blocks gives $`h_Q(t)\le2h_Q(n)`$, since entropy of a shorter prefix is at most that of the whole word.

## A common factor with few possible native values per modular output

Write $`L=\ln p`$, $`w=a n/(1+\Delta)`$ and $`b=\lfloor L/w\rfloor`$. We first take $`a=a(C)>0`$ sufficiently small, then take $`c_C`$ small relative to $`a`$. Since $`\Delta\le h\le c_C n`$, we may assume $`w\ge\max(2,4/C)`$ and $`1\le b<n-1`$ for all sufficiently large $`n`$, by taking $`a<1/(4C)`$. For $`n\le t\le n+b+1`$ let $`L_t\subseteq\mathbb Z^t`$ be the evaluation kernel at $`x`$, of determinant $`p`$. Among sublattices primitive in $`L_t`$ minimize $`\ln\det M-w\,\mathrm{rank}(M)`$, choosing largest rank in a tie. Such minima exist by integrality of squared determinants. Denote the rational span by $`V_t`$ and its codimension by $`k_t`$. In the Euclidean quotient metric every rank-$`i`$ quotient of $`M`$ by a primitive kernel has determinant at most $`e^{wi}`$ (compare with the kernel). Every nonzero rank-$`i`$ sublattice of the orthogonal projection $`\Gamma_t`$ of $`L_t`$ off $`V_t`$ has determinant strictly larger than $`e^{wi}`$ (compare with its saturated preimage). Multiplying determinants and using $`\det M\ge1`$ gives $`k_t\le b`$. The two isometries padding a polynomial $`F`$ to $`F`$ or $`TF`$ carry $`V_t`$ into $`V_{t+1}`$ by the quotient bounds and contraction of orthogonal projection. [Evaluation-kernel filtration](binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Each $`k_t`$ is positive under the hypotheses of (2). Otherwise every sublattice of the dual of $`e^{-w}L_t`$ has determinant at least one by the quotient bound. The Euclidean covering theorem for such lattices gives every integral coset of $`L_t`$ a representative of Euclidean norm at most $`A e^w\sqrt t`$, hence one-norm at most $`R=A e^w t`$, with $`A`$ absolute. Translate one fiber of the $`Q`$-digit cube by those $`p`$ representatives. The translates are disjoint, and their integral unit cells fit in a cube of side $`Q`$ enlarged by the one-norm ball of radius $`R`$. The relative volume is $`\sum_{i=0}^t\binom ti(2R/Q)^i/i!\le\exp(2\sqrt{2tR/Q})`$, by partitioning according to the coordinates outside the cube. Choose the least power of two $`Q=2^j\ge A_C e^w`$ with $`A_C`$ large enough that this volume ratio is at most $`p^{1/4}`$ for $`t\le2n`$. The largest atom is at most $`p^{-3/4}`$, giving $`h_Q(t)\ge3L/4`$. Yet $`j\le w/\ln2+O_C(1)`$ and (4) gives $`h_Q(t)\le2h+6(j-1)\Delta\le O_C(c_C)n+6an/\ln2<3L/4`$ by our successive choices of $`a,c_C`$. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

The positive codimensions do not increase since $`V_t\ne0`$ and $`\dim(V_t+TV_t)\ge1+\dim V_t`$ by top degree. Two consecutive codimensions agree for some $`n\le t\le n+b`$. On this pair $`V_t=D\mathbb Q[T]_{<\dim V_t}`$ for a primitive integral polynomial $`D`$ of degree at most $`k_t`$. Indeed equality holds in the dimension bound. For dimension one take a generator. Otherwise $`V'=\{F\in V_t:TF\in V_t\}`$ has codimension one in $`V_t`$, and $`V'+TV'=V_t`$, giving induction. All integer points of $`V_t`$ vanish at $`x`$, since otherwise their kernel $`M`$ has index $`p`$ in those points and determinant at least $`p`$, whereas $`\det\Gamma_t>1`$. In particular $`D(x)=0`$.

Pad width-$`n`$ words with zeros. For binary words and for both digit alphabets $`\{0,1,2\}`$ and $`\{-1,0,1\}`$ the coefficient vectors lie in a ball of radius at most $`\sqrt n`$ about a fixed center. In each modular fiber their projections lie in a translate of $`\Gamma_t`$. The centered Gaussian sum dominates the sum on any translate by Poisson summation. The Gaussian mass bound for lattices all of whose nonzero sublattices have determinant at least one, applied to $`e^{-w}\Gamma_t`$, bounds the number of distinct projections in the ball by
```math
 \exp(\pi n/s^2)
 \left(1-\exp[-e^{2w}/(2\mathrm e s^2)]\right)^{-k_t}\le e^\Lambda,
 \qquad s^2=\frac{e^{2w}}{4\mathrm e(1+w)},\qquad
 \Lambda=O(n(1+w)e^{-2w}).
```
The implied constant is absolute since $`k_t\le t\le2n`$. Hence $`\Lambda\ll_C(1+\Delta) e^{-a n/(1+\Delta)}\ll_C h`$, using $`n=(1+\Delta)w/a`$, $`\Delta\le h`$ and $`h\ge\ln2`$. By reducing $`c_C`$ we may also ensure $`\Lambda/n`$ is smaller than any prescribed constant, uniformly for large $`n`$. [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

The most probable binary endpoint has probability at least $`e^{-h}`$. Its $`2^n e^{-h}`$ or more words meet at most $`e^\Lambda`$ projections, so two agree in projection. Their nonzero signed difference lies in $`V_t`$ and is divisible by $`D`$. Trimming its initial zeros gives a monic integer unit polynomial up to sign. Because $`D(x)=0`$ and $`x\ne0`$, a nonmonomial irreducible factor $`P`$ of $`D`$ vanishes at $`x`$ and can be chosen monic with constant term $`\pm1`$. Let $`\alpha`$ be a root, $`d=\deg P\le b<n`$ and $`H=\log M(\alpha)`$. Agreement in projection implies agreement at $`\alpha`$. Thus in each of the three alphabets **each modular output allows at most $`e^\Lambda`$ native outputs**. In particular the largest native binary atom is at least $`e^{-h-\Lambda}`$.

The native dissociation bound gives at least $`c n\min(1,H)`$ dissociated sites, so the native peak is at most $`2^{-c n\min(1,H)}`$. Hence $`H\ll(h+\Lambda)/n`$ after reducing $`c_C`$. If $`\alpha`$ has finite order $`r`$, then $`r\ge\mathrm{ord}_p(x)\ge n`$. The uniform cyclotomic prefix bound gives absolute $`c_0>0,A_0`$ such that the peak at $`\ell=\lfloor n/A_0\rfloor`$ is at most $`e^{-c_0\ell}`$. Adding the remaining independent bits preserves this upper bound, contradicting the lower bound by again decreasing $`c_C`$. [Native dissociation bound](periodic-dissociated-powers-and-the-mahler-gap.md#erasing-positions-from-prescribed-supports) · [Uniform cyclotomic prefix estimate](near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md#from-phase-interpolation-to-a-bound-on-every-fiber)

## Recovering the full partition

On the same two independent binary words let $`Z`$ be the native sum modulo $`2\mathbb Z[\alpha]`$. Given either modular output $`U`$ or $`V`$, at most $`e^\Lambda`$ native values are possible, each giving a unique value of $`Z`$. Therefore
```math
 d\ln2=H(Z)\le I(U;V)+H(Z\mid U)+H(Z\mid V)\le2\Delta+2\Lambda .
```
The first inequality follows from the chain rule for mutual information. This proves (2). If also $`\Delta\le c_C n/\ln n`$, then $`\Lambda=o(n/\ln n)`$ uniformly by its exponential bound. The dimension estimate and the bound on $`H`$ now give $`d\ln(2n)+(n-1)H<L`$ upon decreasing $`c_C`$. For any integer word $`F`$ of width $`n`$ with coefficients in $`[-2,2]`$, a nonzero $`F(\alpha)`$ has absolute norm at most $`(2n)^d e^{(n-1)H}<p`$. If $`F(x)=0`$ this norm is divisible by $`p`$ by evaluation at the marked root. This proves agreement of the entire signed partition. Now $`Z`$ is determined by each modular output without ambiguity, so $`d\ln2\le2\Delta`$.

For (1), if $`h\le c_C n`$ then (2) gives $`d\ll_C1+\Delta`$. Apply Dobrowolski's theorem to this unit to obtain $`h/n\gg_C H\gg g(d)\gg_C g(\Delta)`$, using its positive lower bound in each bounded degree. For $`h>c_C n`$ use that $`g`$ is bounded. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)
