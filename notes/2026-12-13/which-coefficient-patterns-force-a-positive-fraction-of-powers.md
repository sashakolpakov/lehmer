# Which coefficient patterns force a positive fraction of powers

Let $g$ be the monic irreducible polynomial of a nontorsion algebraic unit, $d=\deg g$, $M=M(g)$ and $H=\ln M$. Write $D_L$ for the largest number of its first $L$ powers with distinct binary subset sums. Let $b(g)$ be the limiting fraction that can be retained under the weight cap one, with each nonempty subset of size $j$ contributing $2^{-j}$ at its sum. A dissociated selection passes the cap at every residue. Define

```math
 A(H)=\frac{17}{40\lceil (\ln 10)/(2H)\rceil}.
```

Then $D_L/L\ge A(H)$ at every width and $b(g)\ge A(H)$. The same lower bounds hold at the original prime input whenever the signed zero relations lift to $g$. All conclusions below apply in particular after dividing the common factor out of the exponents of a primitive source. [Dissociation from the measure](decoding-a-binary-power-cube-from-its-real-relation-space.md) · [Exact transfer on the short prime prefix](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

## A computable lower bound from the number of terms

Let $k$ be the number of nonzero coefficients of $g$ and $m=\lceil k/2\rceil$. Dobrowolski's sparse irreducible bound gives

```math
 b(g)\ge A\!\left(\ln\left(1+\frac{0.17}{2^m m!}\right)\right).
```

Use the same right side for $D_L/L$. If $k\le4$, one can use $H\ge\ln(1.3247)$ for these nontorsion units. For the reciprocal trinomial the middle exponent is half the degree and the absolute middle coefficient is at least three. Nonreciprocal polynomials satisfy Smyth's bound, and Dobrowolski's quadrinomial theorem covers four terms. An upper bound on the sum of the absolute coefficients or the sum of their squares also bounds $k$, since the coefficients are integral. [Dobrowolski, Propositions 1 and 2, p. 203](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

In particular, along any sequence with $b=b(g)\to0$,

```math
 k\ge(2-o(1))\frac{\ln(1/b)}{\ln\ln(1/b)}.
```

Indeed $\lceil v\rceil\le v+1$ in $A(H)$ gives $H\le20b\ln10/(17-40b)$ as soon as $b<17/40$. The sparse bound then yields $\ln(1/b)\le m\ln m+O(m)$, which inverts to the displayed inequality.

There is also a restriction on changes of coefficients within each residue class of positions modulo a stride. Extend the coefficients $a_i$ of $g$ by zero outside $[0,d]$. For an integer $s\ge1$ let $`K_s=\#\{i:a_i\ne a_{i-s}\}`$. The polynomial $(1-X^s)g$ has $K_s$ terms and degree $d+s$. Dobrowolski's sparse-factor lemma gives

```math
 M(g)\ge1+\frac{0.31d}{K_s!\,(d+s)} .
```

Consequently $\min_{1\le s\le Cd}K_s\ge(1-o(1))\ln(1/b)/\ln\ln(1/b)$ for every fixed $C>0$ along the same sequence. More generally the same lemma applies to any multiple of known degree. If one allows cyclotomic factors of unrestricted degree as multipliers, the resulting product still has measure $M(g)$, and Dobrowolski's Theorem 1 gives a degree-free bound depending on its term count. [Sparse-factor lemma and Theorem 1](https://doi.org/10.4064/aa123-3-1)

## A test using one coefficient and the exponents around it

Write $g=\sum_{i=0}^{k-1}c_iX^{e_i}$ with $0=e_0<\cdots<e_{k-1}$. Akhtari and Vaaler give $M(g)\ge |c_j|/\binom{k-1}{j}$. Keeping the actual gaps in their derivative argument gives the following finite test. For a fixed $j$ put $q_{s,r}=1$ whenever $j=s$ or $j=r$. At $s<j<r$ put

```math
 q_{s,r}=\max\!\left\{
  \frac{e_j-e_s}{e_r-e_s}q_{s+1,r},\,
  \frac{e_r-e_j}{e_r-e_s}q_{s,r-1}\right\}.
```

Then $M(g)\ge |c_j|q_{0,k-1}$. For a polynomial supported on $e_s,\ldots,e_r$, first shift its least exponent to zero. Differentiating removes its lowest term, multiplies the target coefficient by $e_j-e_s$, and costs a factor of at most $e_r-e_s$ in Mahler measure by the derivative inequality. Reversal and differentiation give the other choice. At the two endpoints the absolute coefficient is already bounded by the measure. Induction proves the formula. It always gives $q_{s,r}\ge1/\binom{r-s}{j-s}$, since the two displayed prefactors sum to one and the two smaller binomial coefficients add to the desired one. As an illustration, the middle coefficient $c$ of a trinomial with exponents $0,e,d$ gives $M\ge |c|\max(e,d-e)/d$. Any coefficient for which $|c_j|q_{0,k-1}>1$ gives a lower bound for the retained fraction by applying $A$ to its logarithm. [Akhtari and Vaaler, Theorem 1.1 and derivative proof](https://arxiv.org/pdf/1810.12413#page=2)

## Two intervals of odd coefficients already give a uniform numerical bound

Suppose the exponents with odd coefficients of $g$ form the union of at most two intervals of consecutive integers. The coefficients themselves can be arbitrarily large. Then

```math
 H\ge\tfrac14\ln2,\qquad D_L>L/16\quad(L\ge1).
```

If $g$ is nonreciprocal, Smyth's bound gives more than the required measure. In the reciprocal case the leading and constant coefficients are odd, and the parity support is symmetric. With two disjoint runs it therefore has the form $[0,b-1]\cup[s,s+b-1]$ with $s\ge b$, and $d=s+b-1<2s$. In $\mathbb F_2[X]$ this gives

```math
 \bar g=(1+X^s)(1+X+\cdots+X^{b-1}).
```

Each of $X^s-1,X^s+1,X^{2s}+1$ has a common factor of degree at least $s$ with $\bar g$ modulo two. The determinant of multiplication by each on $\mathbb Z[X]/(g)$ is divisible by $2^s$. Indeed the dimension of the kernel modulo two is the degree of the gcd, and Smith normal form gives the divisibility. The product of the three polynomials is $X^{4s}-1$. Its nonzero resultant is consequently at least $2^{3s}$ in absolute value and at most $2^d M^{4s}$ by the root product. Thus $\log_2 M\ge(3s-d)/(4s)>1/4$. This also works for any parity support for which $X^s+1$ divides $\bar g$ and $2s\ge d$, with a weak inequality at $2s=d$.

In the single-run case $\bar g=1+X+\cdots+X^d$ divides both $X^{d+1}-1$ and $X^{d+1}+1$ modulo two. The same determinant argument with the product of these two polynomials gives $\log_2 M\ge d/(2(d+1))\ge1/4$. The published odd-coefficient bound gives a larger constant in this one-run case. [Borwein, Dobrowolski and Mossinghoff](https://annals.math.princeton.edu/2007/166-2/p02)

To obtain the stated dissociated fraction, use the stride-seven entropy estimate from the first link. Put $h(v)=-v\ln v-(1-v)\ln(1-v)$ and $J(u)=\ln2-\ln(1+\exp[-(e^{2u}-1)/2])$. At $H\ge(\ln2)/4$ the deficit $\ln2-J(7H)<e^{-5}<1/128$, since $e^{14H}\ge8\sqrt2>11$. Also $\ln2-h(7/16)\ge2(1/2-7/16)^2=1/128$. Therefore $h^{-1}(J(7H))>7/16$, and the stride-seven estimate yields $D_L/L\ge h^{-1}(J(7H))/7>1/16$. All sources covered by these parity patterns also meet the $(\ln 2)/5$ threshold for recovering every subset with eight random permutations. [Stride and entropy estimate](decoding-a-binary-power-cube-from-its-real-relation-space.md#amplifying-by-an-arbitrary-integer) · [Eight readings](eight-random-permutations-of-one-prime-power-list.md)

The term and coefficient-change bounds require growing complexity in any sequence with vanishing retained fraction. They leave open the uniform lower bound for polynomials whose complexity grows.
