# When a rational description of the next power forces binary growth

Let $x\in\mathbb F_p^\times$ and suppose that the maps on $1,x,\ldots,x^{m-1}$ with digits $0,\ldots,b$ are injective. Fix $K\ge2$. Suppose nonzero coprime polynomials $F,G\in\mathbb Z[T]$, normalized to have joint content one, satisfy
```math
 x^mG(x)=F(x),\quad G(x)\ne0,\quad
 \|F\|_1+\|G\|_1\le K,\quad h=\max(\deg F,\deg G)\lt m.
```
Here coprimality is over $\mathbb Q[T]$. If $`\mathop{\mathrm{ord}}_p(x)>2(m+h)^2`$, the ordinary width-$`n`$ binary support at every such prime satisfies, for $n\ge m$ and $b\ge2$,
```math
 \ln|S_n(x)|\ \ge\ c_K m\min\left(\left\lfloor\frac nm\right\rfloor,
                  \ln(b+1),\frac{m}{\max(1,h)}\right).                        \tag{1}
```
In particular, for $n=\lceil\log_2p\rceil$, $b\to\infty$, $\ln b=o(n)$ and $m\sim\ln p/\ln b$, a presentation of width $h\le C m^2/n$ gives a positive binary exponent depending only on $K,C$. For $b=\lceil\ln n\rceil$ this includes two coefficient windows of width comparable to $n/(\ln\ln n)^2$ separated by $m$. For fixed $h$ the positive exponent holds throughout $\ln b=o(n)$, by the second argument below. [Support from proper blocks without a transition hypothesis](binary-growth-from-translates-of-a-proper-digit-prefix.md)

## Count residues modulo the entire polynomial

Let $L=T^mG-F$ and $D=\deg L=m+\deg G$. Its coefficient blocks are disjoint, so $L$ is primitive with at most $K$ nonzero coefficients. Strip any factor $T^v$ and normalize the leading sign. If the leading or constant coefficient of the resulting polynomial has magnitude greater than one, no nonzero signed difference of binary words can be divisible by it in $\mathbb Q[T]$. Indeed Gauss's lemma makes the quotient integral and the first and last nonzero coefficients of a signed difference have magnitude one. In this case the entire binary word is injective modulo $L$.

In the remaining case the stripped polynomial is monic with unit constant coefficient. It cannot be a product of cyclotomic polynomials. Otherwise $x$ would satisfy $x^a=1$ for some cyclotomic factor of order $a$ and degree $\varphi(a)\le D$. The inequality $a\le2\varphi(a)^2$ follows by multiplying the prime-power factors of $\varphi(a)^2/a$, all at least one except possibly the factor at two, which is at least one half. This contradicts the order assumption. Dobrowolski's bounded-term gap now gives log Mahler measure at least $\delta_K>0$ for the stripped polynomial. The binary fiber inequality for monic unit polynomials, valid also with repeated and reducible factors, gives a constant $g_K>0$ such that at every width $N$ there are at least $\exp(g_K N)$ distinct binary residues modulo $L$. Indeed the full ideal is contained in the stripped ideal. Take $g_K\le\ln2$ to include the injective case. The gap applies to the whole stripped polynomial, so the argument does not require a measure bound for each individual factor. [Dobrowolski's bounded-term theorem](https://doi.org/10.4153/CMB-1991-030-5) · [Binary fiber inequality for the full polynomial](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Recovering these residues inside the proper prefix

Take $r$ consecutive blocks of width $m$, with $rm\le n$. Keep the first $w=m-(r-1)h$ sites of every block when $w>0$. Dropping the remaining sites loses at most $r(r-1)h\ln2$ in log cardinality of the binary residues. This follows by decomposing the full residue set into the sum of the kept and dropped sets. Write each retained word as $W=\sum_{j=0}^{r-1}T^{jm}A_j(T)$ with $\deg A_j<w$. Define
```math
 U_W=\sum_{j=0}^{r-1}A_jF^jG^{r-1-j}\equiv G^{r-1} W\pmod L .
```
Since $\gcd(G,L)=\gcd(G,F)=1$, multiplication by $G$ is invertible modulo $L$ over $\mathbb Q$. Distinct native residues therefore yield distinct polynomials $U_W$. These have degree below $m$. Between two words each coefficient difference in $U$ has magnitude at most $r K^{r-1}$, since the coefficient differences in each $A_j$ have magnitude at most one and convolution with any filter costs its coefficient $\ell^1$ norm. If $rK^{r-1}\le b$, the proper prefix distinguishes all such polynomials modulo $p$ at $x$. Their values are $G(x)^{r-1}W(x)$, so this distinguishes the original binary endpoints.

Choose $r$ as a sufficiently small fixed multiple, rounded down, of the minimum in (1). When the minimum is large this makes $rK^{r-1}\le b$ and $(r-1)h\ln2\le g_Km/2$. Thus the kept log count is at least $g_K rm/2$. When the minimum is bounded, the injective binary prefix itself supplies $m\ln2$, proving (1) with an adjusted constant.

## A gap at the leading term allows much wider feedback

Suppose $G=v$ is a nonzero integer, so $v x^m=F(x)$ with $h=\deg F<m$. With the same fixed $K$ and $g_K$, put $s=m-h$. At every such prime,
```math
 \ln |S_n(x)|\ge g_K\min\left(n,\ m+s\left\lfloor\frac{\ln b}{\ln K}\right\rfloor\right).    \tag{2}
```
Thus $h\le(1-\epsilon)m$ suffices for a uniform positive exponent even when $h$ is a fixed fraction of $m$. The same assertion applies to a degree-$`m`$ relation with a gap of size $s$ after its constant term by reversing the word. A proper prefix for $x$ gives one for $x^{-1}$ by reversing and multiplying by $x^{m-1}$, and both width-$`n`$ supports have the same cardinality.

For a proof take a word $W$ of the width $N$ equal to the minimum in (2). Split $W=A+T^m B$ with $\deg A<m$ and replace it by $vA+FB$. This operation is linear and agrees with multiplication by $v$ modulo $L$. Its coefficient supremum norm on differences grows by a factor at most $`|v|+\|F\|_1\le K`$. Its degree is at most $\max(m-1,\deg W-s)$. After $J=\lceil(N-m)/s\rceil$ identical steps each word has a representative of degree below $m$, and its coefficient differences have magnitude at most $K^J\le b$. Distinct native residues stay distinct under multiplication by $v^J$ in the rational quotient. Digit properness now distinguishes all these residues on the actual prime word. Since $v$ is nonzero modulo $p$ by the transition hypothesis, this proves (2).

More generally let a primitive relation $vT^q-F(T)$ at $x$ have $q=m+a\ge m$, $s=q-\deg F>0$, coefficient norm at most $K$, and $`\mathop{\mathrm{ord}}_p(x)>2q^2`$. For $q\le N\le n$ with $J=\lceil(N-q)/s\rceil$ and $K^J\le b$, the same argument gives
```math
 \ln |S_n(x)|\ge g_K N-a\ln(2K^J+1).                                       \tag{3}
```
Indeed the last $a$ coordinates of the degree-below-$`q`$ remainders take at most $(2K^J+1)^a$ joint values. Choose the largest common fiber on these coordinates before using the proper prefix. When $q\sim m$, $s\ge\epsilon m$ and $a=o(s)$, (3) still gives a positive exponent at the near-maximal digit width.

## Fixed degrees at any admissible digit scale

Fix $h$ and $K$. Write $a$ for the leading coefficient of $G$, and take all $m$ columns of every block in the preceding calculation. Now $U_W$ has degree at most $m-1+(r-1)h$. Multiply by $a$ and subtract the current top coefficient times a shifted copy of $L$ to eliminate that top degree. Perform the same number $J=\max(0,(r-1)h-\deg G)$ of steps for every word, taking the top coefficient as zero whenever needed. The result $R_W$ has degree below $D$ and satisfies $R_W\equiv a^J G^{r-1}W\pmod L$. Each step increases the coefficient supremum norm by a factor at most $2K$. Before elimination it is at most $r K^{r-1}$. Thus $`\|R_W\|_\infty\le r B^r`$ for $B=K(2K)^h$. Different residues of $W$ still give different $R_W$.

Take $r\le\lfloor n/m\rfloor$ proportional to $\min(\lfloor n/m\rfloor,\ln(b+1))$, with small enough constant depending on $K,h$ that $2rB^r\le b$ for large $b$. Among the distinct residues select the largest group with the same coefficients on the last $D-m\le h$ sites of $R_W$. There are at most $(2rB^r+1)^h$ such coefficient patterns, so the retained log count is at least $g_Krm-O_{K,h}(r+\ln(2r))$. The remaining coefficient differences lie on the proper $m$-prefix and have magnitude at most $b$. Evaluating $R_W(x)=a^J G(x)^{r-1}W(x)$ now transfers the count, since $p>K$ for large primes. This proves a positive exponent whenever $m\sim\ln p/\ln b$, $b\to\infty$ and $\ln b=o(n)$.

For a concrete example take $x^m=1+x$. This presentation has $h=1$ and $K=3$. The entire polynomial $T^m-T-1$ is retained before reducing to the marked root. The argument isolates a remaining possibility for sublinear growth at large order: the next power could have only descriptions whose coefficient norms or widths exceed the bounds above, or present no such relation.
