# How often one Hecke coefficient detects a first drop

One prime and one Fourier coefficient suffice to distinguish both outcomes of the score comparison. Work modulo two and repeatedly apply the Hecke operator at three to the odd part of the score Lambert series. If the benchmark holds, the first Fourier coefficient vanishes at every positive iteration. After any drop the nonzero readings have density zero, but there is at least one in **every sufficiently late block of iteration counts between consecutive powers of two**. The exact count per block is a value of Stern's diatomic sequence.

## The generating function from the scores

For the monic minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[n]}`$ raise each root to its $`n`$th power with multiplicity. Write $`G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1`$, using the sum of absolute coefficients. A benchmark drop means that at some width in $`64,128,256,\ldots`$ the minimum beats the score of the degree-ten Lehmer polynomial. The comparison in the repository identifies this with existence of a unit of strictly smaller measure.

Use the integer bits $`c_d=(G_{64d^6}/1024)\bmod 2`$, with values zero and one. The established score comparison gives $`c_1=1`$ and $`c_{md}\le c_d`$. If the benchmark holds, $`c_d=\mathbf1_{31\nmid d}`$. After a drop only finitely many bits are one. The odd part of its divided logarithmic derivative in characteristic two gives the series

~~~math
 F(q)=\sum_{n\ge1,\ n\ {\rm odd}}
           \left(\sum_{d\mid n} c_d\bmod2\right)q^n .
~~~

On the full branch $`F=\bar\Delta(q)+\bar\Delta(q^{31})`$, by the odd-square expansion of the discriminant modulo two. Use the formal Fourier operator $`[q^n]T_3 f=[q^{3n}]f+\mathbf1_{3\mid n}[q^{n/3}]f`$. This is the good-prime Hecke formula for the benchmark form. It defines an operation on the unrestricted series before any modularity assumption. [Score comparison and divisibility of the selector](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization) · [Odd part of the score Lambert series](../2026-12-15/which-of-two-parity-series-is-an-integral-weight-modular-form.md) · [Discriminant and Hecke operators modulo two, Nicolas and Serre](https://arxiv.org/abs/1204.1036)

Set $`h_k=[q]T_3^{k+1}F`$ for $`k\ge0`$. If the benchmark holds, every $`h_k=0`$. In the other case put $`K=\min\{j:c_{3^j}=0\}\ge1`$. It indexes the first omission on this power-of-three subsequence. Its score width is $`64\cdot3^{6K}`$. The original first dyadic width can differ.

**Theorem.** Let $`s(0)=0`$, $`s(1)=1`$, $`s(2n)=s(n)`$ and $`s(2n+1)=s(n)+s(n+1)`$ for $`n\ge1`$. After a drop, every block $`2^{r-1}\le k<2^r`$ with $`2^{r-1}\ge K+1`$ contains exactly $`s(K)`$ nonzero readings. The earliest in this block occurs at $`k=2^r-K-1`$. Consequently

~~~math
 \#\{0\le k\lt X:h_k=1\}=s(K)\log_2 X+O_K(1).
~~~

In particular, a strict upper bound below one for the lower limit of this count divided by $`\log_2 X`$ would exclude every benchmark drop. Agreement with zero on a set of density one holds on both branches. The first ever nonzero reading occurs at $`k=K-1`$. [Stern's diatomic sequence, Reznick](https://cs.uwaterloo.ca/journals/JIS/VOL11/Reznick/reznick4.pdf)

## Restricting the operator to powers of three

Write $`a_j=[q^{3^j}]F=\sum_{i=0}^j c_{3^i}`$ in $`\mathbb F_2`$. On this sequence $`T_3`$ acts by the adjacency operator $`A`$ of the half-line of nonnegative integers, with $`(Aa)_j=a_{j-1}+a_{j+1}`$ and $`a_{-1}=0`$. Thus $`(Aa)_j=c_{3^j}+c_{3^{j+1}}`$ for every $`j\ge0`$. On the full branch this sequence vanishes. Otherwise it is the single basis vector at $`K-1`$. The reading $`h_k`$ counts modulo two the walks of length $`k`$ from zero to $`K-1`$ on the half-line.

Let $`C(x)=1+xC(x)^2`$ be the Catalan series. A walk from zero to $`K-1`$ has $`K`$ excursions separated by $`K-1`$ steps up, using the last departure from each lower level. An excursion contributes $`C(t^2)`$. The generating series for the readings is therefore $`t^{K-1}C(t^2)^K`$. Over $`\mathbb F_2`$, the series $`S=t^2 C(t^2)`$ satisfies $`S^2+S=t^2`$ and has constant term zero. Hence

~~~math
 S(t)=\sum_{j\ge1} t^{2^j},\qquad
 \sum_{k\ge0} h_k t^k=t^{-K-1}S(t)^K .
~~~

The initial term of the right side has degree $`K-1`$. This also follows directly from the unique shortest walk. [Catalan paths and generating function](https://dlmf.nist.gov/26.5)

## Counting the readings in each block

Put $`P_0=0`$, $`P_1=1`$ and $`P_{m+1}=P_m+t^2P_{m-1}`$ for $`m\ge1`$. The quadratic equation for $`S`$ gives $`S^m=P_m S+t^2P_{m-1}`$ for $`m\ge1`$. Every $`P_m`$ for $`m\ge1`$ has constant term one, only even powers, and degree at most $`m-1`$. Thus $`t^{-K-1}t^2P_{K-1}`$ has only negative powers or is zero. In nonnegative degrees the support comes entirely from the shifted copies of $`P_K`$ at positions $`2^j-K-1`$. Once $`2^{r-1}\ge K+1`$, exactly one copy lies in the specified block, with its earliest term at the stated position.

Squaring the identity for $`S^m`$ gives $`P_{2m}=P_m^2`$. The recurrence also gives $`P_{2m+1}=P_{m+1}^2+t^2P_m^2`$ (or use $`P_{n+1}=P_n+t^2P_{n-1}`$ twice and induct). The two terms have exponents in different classes modulo four. Their support sizes therefore add as ordinary integers, giving precisely Stern's recurrence. This proves the theorem.

After a drop the binary sequence has arbitrarily long zero intervals and infinitely many ones. It cannot be eventually periodic. Its generating function is quadratic algebraic by the displayed equation and is nonrational, since a rational series over a finite field has eventually periodic coefficients. Thus **rationality of this single return series**, or any eventual constant-coefficient linear recurrence for these readings over $`\mathbb F_2`$, would suffice. Any finite-dimensional $`T_3`$-invariant realization supplies such a recurrence by Cayley–Hamilton. The arithmetic of the unrestricted minimum has yet to supply one.

## Testing any positive gap

Fix $`0<\lambda\le\log2`$. In the same odd divisor series replace $`c_d`$ by $`\mathbf1_{G_d\ge e^{\lambda d}}`$ for odd $`d`$. If every nontorsion unit has log measure at least $`\lambda`$, all these bits are one and $`F=\bar\Delta`$. Otherwise the bits eventually vanish. Indeed every candidate of degree $`e`$ and log measure $`H`$ has score between $`2^e e^{dH}`$ and $`4^e e^{dH}`$. Along powers of three they form an initial string of ones since $`G_1\ge2`$ and $`G_{3d}\le G_d^3`$ by taking the product of three rotations of a winner. The same proof and the same logarithmic count apply with this new $`K`$.

It follows that proving the sublogarithmic count for **one** fixed positive $`\lambda`$ would prove a positive uniform gap. In fact a lower limit strictly below one after normalization by $`\log_2 X`$ suffices. This gives a weaker target than proving full modularity of all Fourier coefficients. Establishing that bound for any positive threshold remains open.

### A bounded rate at varying thresholds

There is an alternative that allows an arbitrarily large finite bound. Write $`h=\inf_P\log M(P)`$, and let $`R(\lambda)`$ be the limit of the count divided by $`\log_2 X`$. For every $`0<b\le\log2`$ one has the exact dichotomy

~~~math
 \mathop{\rm ess\,sup}_{0<\lambda\lt b} R(\lambda)=
 \begin{cases}
    0,&b\le h,
    \\ +\infty,&b>h .
 \end{cases}
~~~

Here the essential supremum uses ordinary Lebesgue measure on thresholds. To see the second assertion, put $`v_j=3^{-j}\log G_{3^j}`$. Testing a winner of degree $`e`$ and cubing its coefficient norm gives $`G_{3n}\le 2^{-2e}G_n^3`$. Thus $`v_j`$ decreases strictly, and the score bounds give $`v_j\to h`$. On every nonempty interval $`(v_K,v_{K-1})`$ the first missing exponent is exactly $`K`$, so $`R(\lambda)=s(K)`$ throughout it. For each integer $`u\ge1`$, Stern's recurrence gives $`s(2^u-1)=u`$ and $`s(2^a(2^u-1))=u`$ for every $`a\ge0`$. Hence **every positive integer occurs as the rate on intervals arbitrarily close to $`h`$ from above**, whenever $`h<\log2`$. This also proves the dichotomy with the supremum over rational thresholds.

Consequently a single finite bound on these logarithmic rates, valid for almost every threshold in $`(0,b)`$, would prove $`M(P)\ge e^b`$ for every candidate. The argument gives no lower bound on the lengths of the threshold intervals uniform in $`K`$, so their positive measure does not establish a divergent integral of the rates.
