# The degree and measure budget at a missing binary determinant

Write $`Q=\ln p`$, let $`A_n(x)`$ be the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$, and put $`k=n/Q`$. There is an absolute $`k_0`$ and a density-one set of primes with the following property. Suppose $`k_0\le k\le Q`$, $`\mathop{\rm ord}_p(x)>\sqrt p`$, and $`1/2`$ is missing from $`A_n(x)A_n(x)-A_n(x)A_n(x)`$. There is a nontorsion algebraic unit $`\alpha`$ of degree $`d\le2Q`$ and log Mahler measure $`H`$ reducing to $`x`$, for which **every** positive integer $`t`$ satisfies
```math
  n A_t(2H)+\min(2d,n/t)C_t(2H)\le Q+O(1),                         \tag{1}
```
where
```math
 C_t(h)=\ln\sum_{j\in\mathbb Z}\exp(-j^2e^{2th}/t),
 \qquad A_t(h)=(C_t(0)-C_t(h))/t.
```
The estimate holds also if there are no two fixed nonzero $`a,b\in A_n(x)`$ with $`aA_n(x)-bA_n(x)=\mathbb F_p`$. All constants in (1) are absolute. The prime exclusions apply simultaneously to the whole range of widths. In particular, for some absolute $`c,C>0`$,
```math
  2nH + d(\ln k-C)\le Q\,(1+O(e^{-ck}))+O(1).                     \tag{2}
```
The fixed-source norm obstruction for the prescribed half is $`2nH\ge Q-O_\alpha(\ln n)`$ at a hit. Thus at a large fixed multiple of $`\ln p`$ the rate in the necessary upper condition on the measure of a miss has an exponentially small relative loss. Formula (1) also retains the degree of the witness.

## Transferring all the mask collision probabilities in one prime selection

Fix a dyad $`X<p\le2X`$ and write $`S=\ln X`$. The all-prime logarithmic-width theorem with the fixed cutoff $`h=1/8`$ gives full fixed-row coverage except at scalar reductions (or their inverses) of unit polynomials of degree at most $`2Q`$ and log measure at most $`1/8`$, for $`n\ge k_0 Q`$. Increase the absolute $`k_0`$ when needed. Replace a polynomial by its reciprocal if the mark is its inverse. Positive order exceeding $`\sqrt p`$ excludes cyclotomic labels of this degree. The initial list has size $`\exp(O(S/\ln S))`$ by the fixed-height counting theorem. [All-prime list of possible exceptions](how-many-sites-a-difference-of-two-products-of-binary-words-needs.md#a-logarithmic-window-leaving-only-a-subpower-number-of-possible-exceptions) · [Counting bounded-measure polynomials](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For each such polynomial $`P`$ choose a complex root $`\alpha`$. Square the root until the first time squaring preserves its generated field, and let $`e`$ be the product of all the preceding degree drops. Thus $`e`$ is a power of two, $`e\le d`$, $`[\mathbb Q(\alpha):\mathbb Q(\alpha^{2e})]=e`$ and $`\ln M(\alpha^{2e})=2H`$. Use the two masks according to the parity of $`\lfloor i/e\rfloor`$ on the $`n`$ sites. For either mask let $`u_i`$ be its native collision probability under independent fair bits, and let $`u_{i,p,x}`$ be its analogous probability modulo $`p`$. Let $`z_{i,p,x}=u_{i,p,x}-u_i\ge0`$. For every fixed $`P,n,i`$,
```math
          \sum_{X\lt p\le2X}\ \sum_{x:P(x)=0\bmod p} z_{i,p,x}
                      \le S^{O(1)}.                                   \tag{3}
```
Indeed a nonzero native difference $`v`$ of two sampled words has log absolute norm at most $`d\ln(2n)+nH=S^{O(1)}`$ for all $`n\le(\ln(2X))^2`$. Every prime at which it vanishes at a mark divides this nonzero integer by the resultant formula, with at most $`d`$ marks per prime. Averaging over the pairs gives (3), also at primes dividing the index of the monogenic order. Sum over the polynomial catalogue and the polynomially many widths and masks. Markov's inequality with threshold $`X^{-1}\exp(BS/\ln S)`$ and a sufficiently large absolute $`B`$ excludes $`o(X/\ln X)`$ dyadic primes and gives $`z_{i,p,x}\le p^{-1+O(1/\ln Q)}`$ at every remaining entry of the list.

## The finite inequality for the two masks

The fair slope estimate implies that a missing fixed row forces $`p u_{0,p,x}u_{1,p,x}\ge 1/10`$. Indeed for $`q=p u_{0,p,x}u_{1,p,x}<1/10`$ the chance, over the two initial draws, of a zero entry or a relative pointwise error above $`1/2`$ for the conditional linear functional is at most $`10q<1`$. A missing half in particular forces this inequality. [Fixed rows from the two fair mask laws](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#counting-four-fair-words-at-every-target)

In either mask there are $`e`$ arithmetic progressions of consecutive powers of $`\alpha^{2e}`$, up to fixed scalar factors. Their coefficient directions form a basis over $`\mathbb Q(\alpha^{2e})`$, so native collision probabilities multiply. The lengths $`l`$ of the $`2e`$ progressions across both masks differ by at most one, and their sum is $`n`$. Each progression has underlying multiplier degree $`D=d/e`$ and log measure $`2H`$. The finite reflected Gaussian collision inequality gives log collision cost at least $`l A_t(2H)+\min(D,l/t)C_t(2H)`$ in each progression. This inequality applies to every length and every integer $`t\ge1`$. [Power fields and masks](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#retaining-the-exponent-on-each-side-of-a-partition) · [Finite rank and height inequality](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Ordinary collision specialization, formula (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

Call the sum of these bounds on mask $`i`$ its cost $`B_i`$. Since $`tD`$ is an integer and all lengths differ by at most one, the sum of $`\min(D,l/t)`$ over the $`2e`$ progressions equals $`\min(2d,n/t)`$ exactly. Consequently $`B_0+B_1`$ is precisely the left hand side of (1). All summands are nonnegative, the shortest progression has length at least two for $`k_0`$ sufficiently large since $`e\le2Q`$, and each mask has the same number of progressions. It follows that $`B_0,B_1`$ differ by at most a factor of two. If their sum is below $`Q`$ there is nothing to show. Otherwise $`B_i\ge Q/3`$ for each mask, and $`u_i\le e^{-B_i}`$. At the retained primes (3) therefore yields
```math
    1/(10p)\le u_{0,p,x}u_{1,p,x}
                  \le e^{-B_0-B_1}+p^{-4/3+o(1)} .
```
This proves (1) for every $`t`$ at once.

## Choosing the Gaussian scale

Set $`t=\lfloor k/2\rfloor`$. Poisson summation gives
```math
 C_t(h)=\tfrac12\ln(\pi t)-th+
      \ln\left(1+2\sum_{j\ge1}e^{-\pi^2t e^{-2th}j^2}\right).
```
For $`0\le h\le2/k`$ the last logarithm is $`O(e^{-c k})`$ for an absolute $`c>0`$, uniformly in $`k\ge k_0`$. Since $`A_t`$ is increasing, evaluation at $`h=2/k`$ in (1) would give $`2Q-O(Qe^{-ck})`$ from the first term alone. Hence $`2H<2/k`$. Throughout this range $`A_t(2H)=2H+O(e^{-ck}/k)`$ and $`C_t(2H)=(\ln k)/2+O(1)`$. If the rank term were $`n/t`$, this term alone would cost at least $`(1-o_{k\to\infty}(1))Q\ln k>Q+O(1)`$. Thus $`\min(2d,n/t)=2d`$, proving (2).

For $`k\le(\ln Q)^B`$ with any fixed $`B`$, (2) gives a refined bound on the full count $`E_n(p)`$ of high-order misses:
```math
               E_n(p)\le\exp\left(O_B\!\left(\frac{Q}{k\ln Q}\right)\right).       \tag{4}
```
Indeed $`H\ll1/k`$ and $`d\ll Q/\ln k`$. The logarithm of the number of candidates at degree through $`d`$ and positive log measure cap $`h\le1`$ is $`O(h\ln(\mathrm e/h)d/\ln(2d)+d^{11/16}\sqrt{\ln(2d)})`$. At the displayed caps this is $`O_B(Q/(k\ln Q))`$. Degrees below $`\sqrt Q`$ may instead be absorbed into the error via the fixed-height count. Counting all scalar roots adds only $`O(\ln Q)`$ in the logarithm. This proves (4) on the same density-one prime set. [Height-sensitive polynomial count](../2026-12-11/counting-polynomials-of-small-log-mahler-measure.md)

Let $`F(Q)=(\ln Q/\ln\ln Q)^3`$. The explicit consequence for full fixed-row coverage at every high-order mark on these primes is
```math
             n\ge(2/9+\epsilon)Q F(Q)                                  \tag{5}
```
for any fixed $`\epsilon>0`$ and all sufficiently large such primes. A failure at the first width above this threshold would force $`H\le(1+o(1))Q/(2n)`$ by (2). But Louboutin's refinement of Dobrowolski gives $`H\ge(9/4-o(1))/F(Q)`$ uniformly through degrees $`d\le2Q`$ as $`Q\to\infty`$: bounded degrees have a positive gap at bounded measure, and $`F(q)`$ is eventually increasing. This rules out a failure. Coverage at all larger widths follows by zero padding. The coefficient $`2/9`$ uses the known height lower bound. A fixed multiple of $`Q`$ uniformly in the mark remains open. [Louboutin's constant in Smyth's survey](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

At a fixed large $`k`$ the bound (4) still grows faster than $`Q`$. The desired estimate would bound the number of high-order directions that miss the single determinant by $`O(Q)`$ at some fixed $`k`$ on a density-one set of primes. [Exceptional-multiplier criterion](how-many-high-order-multipliers-must-miss-the-same-binary-determinant.md)

## A single product and the fair distribution

If a single nonzero target is absent from $`A_n(x)A_n(x)`$, formula (1) holds at some label as above with $`3Q/2+O(1)`$ on the right. The uniform estimate on the same density-one primes becomes
```math
          n\ge(1/3+\epsilon)QF(Q)
   \quad\Longrightarrow\quad
          p\Pr(AB=y)=1+O_\epsilon(p^{-c_\epsilon})\quad(y\ne0)           \tag{6}
```
for independent fair ordinary words and some $`c_\epsilon>0`$. In particular every residue is a single product. At the smaller threshold (5), all four-word determinant probabilities have the common lower bound $`(1-O_\epsilon(p^{-c_\epsilon}))/p`$.

For the initial list use the same fixed-height theorem, which already gives (6) away from that list. In it put $`B=B_0+B_1`$ as above. Increase the absolute $`k_0`$ to give each mask cost at least $`4B/9`$: all progression lengths then differ by a factor at most $`5/4`$. If $`B\ge3Q/2`$ each native mask probability is at most $`p^{-2/3}`$. By (3) the product of the two modular collision probabilities is at most $`e^{-B}+p^{-5/3+o(1)}`$. Expanding the two word laws in additive characters and applying the complete Kloosterman bound gives the relative error at nonzero targets at most $`1/p+2p^{3/2}u_{0,p,x}u_{1,p,x}`$. A missing product forces $`B\le3Q/2+O(1)`$, and $`B\ge(3/2+\delta)Q`$ gives a power saving. The same argument for four words gives relative lower error at most $`5p u_{0,p,x}u_{1,p,x}`$. [Fourier expansion and Kloosterman estimate](when-one-product-of-two-palindromic-binary-sums-reaches-a-prescribed-residue.md#the-product-probabilities)

For (6) select the integer width $`n`$ first above the indicated threshold and $`t=\lfloor n/(2Q)\rfloor`$. The lower bound $`h_*=(9/4-o(1))/F(Q)`$ for $`H`$, monotonicity of $`A_t`$, and the Poisson formula at $`2h_*`$ give $`n A_t(2H)\ge 2nh_*-o(Q)\ge(3/2+\delta_\epsilon)Q`$ with fixed $`\delta_\epsilon>0`$. Here $`t h_*`$ stays bounded and $`t\to\infty`$. At (5) the same calculation gives $`n A_t(2H)\ge(1+\delta_\epsilon)Q`$ for the four-word claim. Additional fair positions may be allocated independently to either mask: convolution only decreases the collision probability. Thus the estimates persist at every larger width.
