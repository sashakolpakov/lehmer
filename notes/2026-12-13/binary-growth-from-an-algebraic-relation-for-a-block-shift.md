# Binary growth from an algebraic relation for a block shift

Let $n=\lceil\log_2p\rceil$, and let the digits $0,\ldots,b$ on $1,x,\ldots,x^{m-1}$ have distinct sums modulo $p$. Let $R(T,Z)\in\mathbb Z[T,Z]$ be primitive and irreducible over $\mathbb Q[T,Z]$, of positive degree $s$ in $Z$, degree at most $h<m$ in $T$, and coefficient one-norm at most $K$. Suppose
```math
                          R(x,x^m)=0\pmod p .
```
This is a relation between a power and the multiplier moving a word forward by one block. The curve and horizontal degree may vary with the prime. Take the order of $x$ greater than $2(sm+h)^2$.

For integers $1\le w\le m$, $k\ge1$ with $km\le n$, suppose
```math
       s(w-1)+(k-1)h\lt m,\qquad K^{k-1} k^s w^{s-1}\le b.                  \tag{1}
```
Then, at every such prime,
```math
                \ln |A_{n,1}(x)|\ge \frac{g_K k m}{\lceil m/w\rceil} ,    \tag{2}
```
where $g_K>0$ depends only on $K$. In particular, fix $s,K,C,\epsilon$ and suppose $b=\lceil n^A\rceil$ for fixed $A>s-1+\epsilon$, $m\sim\ln p/\ln(b+1)$ and $h\le C m^2/n$. Then $|A_{n,1}(x)|\ge p^\delta$ for a positive $\delta$ depending only on these fixed parameters. This applies to reciprocal curves as well as to curves separated from their reversals. For degree one in $Z$, (1) has no factor of $w$ in the height condition and also works at slowly growing caps. [Rational block shifts and isolated leading terms](when-a-rational-description-of-the-next-power-forces-binary-growth.md) · [Test comparing a curve with its reversal](what-a-proper-wider-prefix-forces-on-a-return-between-two-short-words.md)

## Passing from the two-variable relation to the actual binary positions

Let $L(T)=R(T,T^m)$. The coefficient blocks have disjoint supports because $h<m$. Consequently $L$ is a nonzero primitive integer polynomial, has norm at most $K$ and degree at most $sm+h$. Remove a power of $T$ to get a primitive polynomial $L_0$ with nonzero constant term. It vanishes at $x$ modulo $p$. If $L_0$ were a product of cyclotomic polynomials up to sign, the order of $x$ would be at most $2(\deg L_0)^2$. Indeed, a root modulo $p$ of $\Phi_j$ has order dividing $j$, and $j\le2\varphi(j)^2$. Thus $L_0$ is noncyclotomic.

Over $\mathbb Q[T]/(L_0)$ the full $N$-site binary word has at least $\exp(g_K N)$ different residues, uniformly in $N$. If a nonzero signed difference is divisible by $L_0$ there, Gauss's lemma and the leading and trailing coefficients imply both end coefficients of $L_0$ are units. Otherwise all words are distinct. In the unit-end case Dobrowolski's fixed-term gap gives $\ln M(L_0)\ge c_K>0$ for the **whole polynomial**, and the binary fiber estimate for monic unit polynomials bounds every probability by $\exp[-N I(c_K)]$, with $I(c_K)>0$. Repeated and cyclotomic factors are permitted in that estimate. One may take $g_K=\min(\ln2,I(c_K))$. [Dobrowolski's fixed-term theorem](https://www.impan.pl/shop/publication/transaction/download/product/83526) · [Whole-polynomial fiber bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Arrange the $km$ sites in $k$ consecutive rows of length $m$. Retain just the first $w$ columns of each row. All the sites are covered by $\lceil m/w\rceil$ horizontally translated copies of this strip, truncating the final strip. Thus the number of residues of the full word modulo $L_0$ is at most the number from the retained strip to the power $\lceil m/w\rceil$. This partition preserves a positive fraction of the logarithmic count even when the retained strip occupies less than half the columns.

It remains to show that every two strip words distinguished modulo $L_0$ stay distinct at $x$. Write their difference as $W(T,T^m)$ where $W(T,Z)$ has $Z$-degree $j<k$, $T$-degree below $w$ and coefficients in $`\{-1,0,1\}`$. If the two words agree at $x$, then
```math
                 G(x)=0,\qquad G(T)=\mathop{\mathrm{Res}}_Z(R,W).
```
The determinant specialization remains valid if a leading coefficient vanishes at $x$, by the polynomial Bézout identity for the resultant. Its degree is at most $s(w-1)+jh$. Its coefficient supremum norm is at most $K^j (j+1)^s w^{s-1}$. To see this, expand the Sylvester determinant by rows. The $j$ shifted $R$ rows each have sum of entry one-norms at most $K$. For $s-1$ of the shifted $W$ rows the corresponding sum is at most $(j+1)w$. On the remaining $W$ row the sum of the coefficient supremum norms is at most $j+1$. The coefficient supremum norm of a product is bounded by that of one entry times the one-norms of the others. Summing over every choice of columns overcounts the determinant terms and gives the claimed bound. This works also for a nonzero $W$ independent of $Z$.

By (1), a nonzero $G$ would give a difference of two permitted prefix words, contradiction. Thus $G=0$. The irreducibility and positive $Z$-degree of $R$ imply that it is primitive as a polynomial over $\mathbb Q[T]$ and irreducible over $\mathbb Q(T)$. The resultant criterion and Gauss's lemma now give $R\mid W$ in $\mathbb Q[T,Z]$. Specializing shows $L_0\mid W(T,T^m)$, proving the required transfer and (2).

For the displayed polynomial-cap consequence take $w=\lfloor m/(3s)\rfloor$ and $k=\lfloor\eta n/m\rfloor$ with sufficiently small fixed $\eta>0$. The horizontal-degree term $kh$ is at most $\eta C m$ and $\ln k=O(\ln\ln n)$. The height bound costs at most $(s-1)\ln n+k\ln K+O_s(\ln\ln n)$ in the logarithm, which fits $\ln b$ after choosing $\eta$. Then $km$ is a positive fraction of $n$ and the denominator in (2) is bounded in terms of $s$.

For a finite implication one must know that the displayed irreducible relation is present. No such bounded-complexity relation has been established at all high-order multipliers with small binary support. In the reduced Lehmer problem one may impose prefix propriety at these polynomial caps simultaneously. [Simultaneous digit thresholds](exact-coverage-at-the-counting-threshold-for-growing-digit-alphabets.md#the-complete-representation-counts-at-the-first-covering-width)

## A smaller digit cap for higher-degree relations

For $s\ge3$ the polynomial-cap consequence in fact holds for every fixed $A>s/2$. More generally the sufficient threshold is $A>\min(s-1,s/2)$. The horizontal-degree and order requirements are unchanged.

Keep the same partition of the $k$ rows into strips. In each row of each strip of width $w'\le w$, retain the binary patterns whose centered polynomial $\sum_{i<w'}(e_i-1/2)T^i$ has supremum norm at most $C_0\sqrt{w\ln(2n)}$ on the unit circle. At least half the full $km$-bit words pass all tests for an absolute $C_0$. Indeed, at a fixed angle each real and imaginary component has tail at most $2\exp(-c u^2/w)$ at height $u$, by the exponential moment of independent centered bits and $\cosh t\le e^{t^2/2}$. The angular derivative is deterministically bounded by $w^2$. A mesh of $O(n^3)$ angles changes the value by at most one, and there are at most $n$ row sections. The union bound proves the assertion.

The full native word has maximum fiber size $2^{km}\exp(-g_K km)$. Its retained half still occupies at least $\exp(g_K km)/2$ native residues. For a pair of retained words in any one strip, the row polynomials of their difference $W$ have unit-circle suprema at most $2C_0\sqrt{w\ln(2n)}$, including in the truncated final strip. At each $|T|=1$ the absolute Sylvester determinant is bounded by the product of its row one-norms there, giving
```math
   \|\mathop{\mathrm{Res}}_Z(R,W)\|_\infty
       \le K^{k-1} k^s\big(2C_0\sqrt{w\ln(2n)}\big)^s .
```
Here the left norm is the coefficient maximum, bounded by the unit-circle supremum using Fourier inversion. If this expression is at most $b$, the digit-prefix test again preserves all distinctions modulo $L_0$ in each strip. Every strip contributes at most $|A_{n,1}(x)|$ different native residues from its retained patterns. Their product bounds the full retained support, so (2) holds with numerator $g_Kkm-\ln2$. With $b=\lceil n^A\rceil$, $w=\lfloor m/(3s)\rfloor$ and $k=\lfloor\eta n/m\rfloor$, the new term costs only $(s/2)\ln n+O_s(\ln\ln n)$ beyond $k\ln K$. Any fixed positive margin in $A>s/2$ suffices.

For example $R(T,Z)=TZ^2-(T^2+3T+1)Z+T$ is invariant under simultaneous reversal after clearing the monomial. Its discriminant $(T^2+T+1)(T^2+5T+1)$ has simple roots, so it is irreducible over $\mathbb Q(T)$. The criterion applies whenever this relation and the stated prefix and order conditions hold.
