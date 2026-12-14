# Reading independent power classes with one permutation

In the prime permutation experiment, $K$ is the minimum number of permutations of $1,x,\ldots,x^{a-1}$ whose readings distinguish every binary word of length $a$. Assume $`\mathop{\mathrm{ord}}_p(x)>a`$ and every binary equality on this prefix also holds at an algebraic unit $\alpha$. Put $H=\ln M(\alpha)>0$, $\beta=\alpha^j$, $E=\mathbb Q(\beta)$ and $e_j=[\mathbb Q(\alpha):E]$.

Suppose the first $\lfloor a/j\rfloor$ powers of $\beta$ have distinct binary sums over the integers in $E$. Put $b=a\bmod j$ and $k=\lceil j/e_j\rceil$. Then
```math
 K\le
 \begin{cases}
 k,&b=0,\ j\le a,
 \\ k+1,&0\lt b< a,\ \text{the first }b\text{ original powers are dissociated at }\alpha,
 \\ k+2,&0\lt b\lt j,\ \lfloor a/j\rfloor\ge b .
 \end{cases}                                                           \tag{1}
```
In the last line the extra final reading uses $b$ positions on a stride-$`j`$ progression. In the second line the dissociation hypothesis holds in particular for $b\le\deg\alpha$. The original list and the input word have the same length in every reading. [Definition of the experiment and its connection to the weighted selection question](recovering-every-subset-by-permuting-one-prime-power-list.md)

## Up to one relative degree of lanes in a row difference

Leave the first $b$ sites fixed, then split the remaining $lj$ sites into $l$ successive blocks of length $j$. Rotate each complete block by the same integer $t$ in the forward direction. At $\alpha$ the reading of a word is
```math
 V+\alpha^b B_t,\qquad
 B_t=\sum_{i=0}^{j-1}\alpha^{(i+t)\bmod j} U_i,\qquad
 U_i=\sum_{h=0}^{l-1} w_{b+jh+i}\beta^h\in E,
```
where $V$ is the reading on the initial $b$ sites. Use $k$ rows, taking for $t$ the left endpoints of a partition of $[0,j)$ into integer intervals of lengths at most $e_j$. Include zero, and identify $B_j=B_0$ at the right end. For an interval $[t,t+c)$,
```math
 B_{t+c}-\alpha^c B_t
       =(1-\beta)\sum_{u=0}^{c-1}\alpha^u U_{(j-t-c+u)\bmod j}.
```
If two words have the same $B_t$ in these rows, the independence of $1,\ldots,\alpha^{c-1}$ over $E$ forces equality of all $c$ indicated subtotals. Every lane occurs in exactly one of the intervals. The assumed stride dissociation then gives equality of all bits in the full blocks. When $b=0$ the $k$ rows already have this property by the lifting assumption.

For $b>0$ add the global cyclic permutation subtracting $b$ from the exponent modulo $a$. Its reading minus $x^{-b}$ times the identity reading is $x^{-b}(x^a-1)$ times the initial $b$-site subtotal at the prime. Thus any two colliding words agree on that subtotal. By padding the two initial subwords with zeros, this equality lifts to $\alpha$ too. All the main rows now have the same $B_t$ for the two words, so the full-block bits agree. When the initial $b$ powers are dissociated at $\alpha$, this also settles those bits.

In the remaining case $l\ge b$. Assign the $b$ unresolved sites to $1,x^j,\ldots,x^{(b-1)j}$ in one further permutation and distribute the other powers arbitrarily. The already identified bits cancel between words. A collision in this row gives a binary equality on the indicated stride, which lifts to $\beta$ and therefore identifies the last unknown bits. This proves (1).

## An upper bound close to the information bound

Suppose $\alpha^s$ has exactly one expanding conjugate or exactly one contracting conjugate for some $s\ge1$. Put $e_s=[\mathbb Q(\alpha):\mathbb Q(\alpha^s)]$, and set
```math
             L=\frac{\ln2}{H},\qquad q=\left\lceil\frac{e_s L}{s}\right\rceil,
             \qquad j=sq .
```
The log measure of $\alpha^s$ is $sH/e_s$. One conjugate or its inverse has that logarithmic modulus, so $\beta=\alpha^j$ has a conjugate or inverse conjugate of modulus at least two. The highest differing power guarantees distinct binary sums on the stride, reversing exponents when using an inverse. Since $e_j\ge e_s$, for $a\ge j^2$ equation (1) gives
```math
       K\le\left\lceil\frac{j}{e_j}\right\rceil+2
         \le\left\lceil\frac{s}{e_s}\left\lceil\frac{e_s L}{s}\right\rceil
            \right\rceil+2
         \le\lceil L+s/e_s\rceil+2 .
```
At multiples of $j$ the final two readings can be omitted. For each fixed source, at every sufficiently large eligible prime reduction, the packing bound $|\Sigma_a(x)|\le(6a)^{\deg\alpha}e^{(a-1)H}$ implies $K\ge\lceil L\rceil$. Consequently on a sequence of such sources with $H\to0$ and bounded $s/e_s$, the large-prime upper and lower bounds have ratio tending to one. This includes partial relative-degree drops. The large-prime lower bound here is taken separately for each fixed source. [Information bound and transfer](recovering-every-subset-by-permuting-one-prime-power-list.md#the-exact-answer-when-one-conjugate-accounts-for-the-measure)

## One reading at prime-power roots of unity times a unit

Let $m=p_0^v$ be a prime power, write $h=m/p_0$, and let $\zeta$ be a primitive $`m`$th root of unity. Suppose $[\mathbb Q(\lambda,\zeta):\mathbb Q(\lambda)]=\varphi(m)$ for an algebraic unit $\lambda$. If some conjugate of $\lambda$ has modulus $R>1$ and
```math
                           R^m-R^h\ge2 ,
```
all binary sums at $\zeta\lambda$ are distinct at every width. Thus every prime input lifting its binary equalities to this source has $K=1$.

Indeed a ternary relation would give $\sum_{i<m}\zeta^i C_i=0$, where $C_i=\lambda^i G_i(\lambda^m)$ and the $G_i$ are ternary polynomials. The polynomial with coefficients $C_i$ is divisible over $\mathbb Q(\lambda)$ by $\Phi_m(T)=1+T^h+\cdots+T^{(p_0-1)h}$. Its degree is less than $m$, so the quotient has degree below $h$. Hence on each group $i=u,u+h,\ldots,u+(p_0-1)h$ all $p_0$ coefficients $C_i$ are equal.

At the chosen embedding put $B=R^m>2$. A nonzero word in one lane with highest original exponent $n_i$ has modulus strictly between $R^{n_i}(B-2)/(B-1)$ and $R^{n_i}B/(B-1)$ by finite geometric summation. In a nonzero group all $p_0$ lanes must be nonzero. Their distinct top exponents are congruent modulo $h$ and span at least $(p_0-1)h$. Equality of the $C_i$ would force $R^{(p_0-1)h}<B/(B-2)$, contrary to $B-2\ge R^h$. Since $B>2$, a zero group also has only zero words. This proves the assertion.

For example, take $\lambda=(1+\sqrt5)/2$ and $m=3$. The field $\mathbb Q(\lambda)$ is real and $\lambda^3-\lambda=\lambda^2>2$. The number $\alpha=\zeta_3\lambda$ has minimal polynomial $T^4+T^3+2T^2-T+1$: its cube is $2\lambda+1$, so $\alpha$ generates both $\lambda$ and $\zeta_3$. Every native binary sum is distinct, although its house is only $\lambda$.

This criterion includes units with house arbitrarily close to one. Take $\lambda$ to be an $`n`$th root of the golden ratio, whose house is then $((1+\sqrt5)/2)^{1/n}$. For each fixed $n$ take a prime $p_0$ unramified in $\mathbb Q(\lambda)$ and sufficiently large for $R^{p_0}-R\ge2$. The polynomial $\Phi_{p_0}(T+1)$ is Eisenstein at any prime above $p_0$, giving the required extension degree. Multiplication by $\zeta$ preserves the moduli of conjugates in the common extension. Thus this family can pass with one reading even when the original house test at one reading gives no conclusion.
