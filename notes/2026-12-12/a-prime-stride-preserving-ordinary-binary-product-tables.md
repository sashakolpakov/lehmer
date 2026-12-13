# A prime stride preserving ordinary binary product tables

Let $n=\lfloor\log_2p\rfloor$, let $x\in\mathbb F_p^\times$ have order greater than $p^{1/3}$, and let $B_w$ consist of the binary polynomials of degree below $w$, including zero. Fix an integer $l\ge1$. There is a constant $c_l>0$ such that, at every sufficiently large prime and every such mark, some prime stride $q$ with $(w-1)q<n$ has the following property at width

```math
                 w=\left\lfloor c_l\frac{n(\log\log n)^3}{(\log n)^4}\right\rfloor .
```

Evaluation at $x^q$ is injective on the set of **distinct integer polynomials** $U_1\cdots U_l$ with all $U_i\in B_w$. Thus two ordered tuples give equal products in the prime field exactly when their products are identical polynomials. Constant factors equal to one include the tables with fewer than $l$ factors. Every individual evaluated factor is an ordinary endpoint of the first $n$ powers of $x$.

The case $l=1$ is the existing free-stride theorem, with weaker order hypotheses there. Its conclusion alone already compares formal multiplicities to the largest ordinary fiber. Write $D_w$ for the largest ordered binary factorization count of one nonzero polynomial in $B_wB_w$ and $P_n(x)$ for the largest ordered factorization count of a nonzero residue using distinct ordinary endpoints. Whenever the width-$`w`$ binary list is injective at a stride inside the original window,

```math
                              P_n(x)\ge D_w .
```

Indeed every distinct first factor of a maximizing polynomial survives as a distinct endpoint, and the two nonzero factors both stay nonzero. Different formal product polynomials may still have the same value under the binary-only hypothesis. The assertion for $l=2$ above preserves that distinction as well. By the alternating mixed-radix construction, for every $\epsilon>0$ and all sufficiently large $p$, uniformly in the high-order mark,

```math
 P_n(x)\ge n^{1+\rho-\epsilon},
 \qquad \zeta(\rho)=2,\qquad \rho=1.72864\ldots .
```

Here $\log w/\log n\to1$ and the construction gives $\liminf\log D_w/\log w\ge1+\rho$. The factorization criterion for the Lehmer gap asks for $\exp(cn/\log n)$ at the remaining marks with slow ordinary support growth. [Free binary stride](../../solved-conjectures/research/lehmer-mahler-measure/one-stride-for-independent-binary-choices-in-a-prime-cycle.md) · [Formal mixed-radix factorizations](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md) · [The finite criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

## Comparing integer polynomial values after taking a power

Let $Q\in\mathbb Z[T]$ be primitive and irreducible, with positive leading coefficient and $Q(x)=0\bmod p$. Suppose its root $\alpha$ is nonzero and nontorsion. Put $d=\deg Q$, $H=\log M(Q)>0$. Take a prime $q$ preserving $\mathbb Q(\alpha^q)=\mathbb Q(\alpha)$, and let $Q_q$ be the primitive minimal polynomial of $\alpha^q$ with positive leading coefficient. Then

```math
         Q_q(x^q)=0\bmod p,\qquad \deg Q_q=d,\qquad \log M(Q_q)=qH .
```

For the nonmonic case, form $`G(Y)=\mathop{\mathrm{Res}}_T(T^q-Y,Q(T))`$. It is primitive in $\mathbb Z[Y]$. Indeed, over $\mathbb F_s(Y)$ at every rational prime $s$, each root of $T^q-Y$ is transcendental over $\mathbb F_s$ and hence avoids the nonzero reduction of $Q$. The first polynomial is monic, so its resultant is the product of the values of $Q$ at all these roots, counted with multiplicity, including in characteristic $q$. Over the complex numbers the roots of $G$ are the $`q`$th powers of the roots of $Q$ and the absolute leading coefficient is the $`q`$th power of that of $Q$. The choice of $q$ makes the powered roots distinct. Thus $G=\pm Q_q$ and its measure is $M(Q)^q$. Specializing $Y=x^q$ at $p$ gives a common root $T=x$ and proves the modular claim.

For $K\ge1$ and $L\ge0$, the two bounds

```math
               qH>\log K,\qquad d\log K+LqH<\log p
```

ensure every nonzero integer polynomial $F$ of degree at most $L$ and coefficient $\ell^1$ norm at most $K$ is nonzero at $x^q$ modulo $p$. If $Q_q\mid F$ then $M(F)\ge M(Q_q)>K$, contrary to $`M(F)\le\|F\|_1`$. Otherwise $`0<|\mathop{\mathrm{Res}}(Q_q,F)|\le K^d M(Q_q)^L<p`$, using the archimedean upper bound $|F(z)|\le K\max(1,|z|)^L$ and the leading coefficient in the resultant. A modular zero would make this integer divisible by $p$.

## Choosing a marked factor and a degree-preserving prime

Set $B=l+1$, $K=2n^l\le n^B$ and $m=\lfloor n/(16B\log n)\rfloor$. Test stride two for every nonzero integer polynomial $F$ of degree at most $m$ and coefficient norm at most $K$. If every value at $x^2$ survives, this stride works because differences of $l$-fold binary products at width $w$ have degree at most $l(w-1)\le m$ and coefficient norm at most $2w^l\le K$.

Otherwise take a failing $F$. Remove its initial monomial and content, which is prime to $p$ since $K<p$. A primitive irreducible factor $Q$ of $F(T^2)$ vanishes at $x$ modulo $p$. Its root is nonzero, $d\le2m$, and $H\le\log M(F(T^2))=\log M(F)\le\log K$. These inequalities use multiplicativity and the lower bound one for the Mahler measure of any nonzero integer polynomial. A cyclotomic factor $\Phi_j$ would give $`\mathop{\mathrm{ord}}_p x\mid j`$ and $j\le2\varphi(j)^2=2d^2$, contrary to the order assumption for large $p$. The elementary totient inequality follows by multiplying the factors $r^{a-2}(r-1)^2$ for each prime power $r^a$ exactly dividing $j$ in $\varphi(j)^2/j$; only $r^a=2$ yields a factor below one.

For a monic $Q$, Dobrowolski's theorem, with a smaller absolute constant for bounded degrees, gives

```math
                  H\gg (\log\log n/\log n)^3 .
```

Indeed the corresponding function of degree is eventually decreasing, and $d\le n$. For a nonmonic $Q$, the absolute leading coefficient is at least two, which gives the same bound. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For an odd prime $q$ write $E=\mathbb Q(\alpha)$, $E_0=\mathbb Q(\alpha^q)$ and $r=[E:E_0]$. If $q\mid r$, then $q\mid d$. Otherwise Bézout gives integers $u,v$ with $qu+rv=1$. With $a=\alpha^q$ and $b=N_{E/E_0}(\alpha)$, one has $b^q=a^r$, hence $(a^u b^v)^q=a$. If $r>1$ this makes $\alpha/(a^u b^v)$ a nontrivial $`q`$th root of unity in $E$. The distinct primes dividing $d$ have product at most $d$. For those odd primes $q$ with a primitive $`q`$th root in $E$, the compositum of their cyclotomic fields has degree $\prod(q-1)\le d$. As $q\le(q-1)^2$ for all odd primes, the sum of $\log q$ over all odd degree-dropping primes is at most $3\log d$.

Set $X=A B\log n\max(1,1/H)$ for a sufficiently large absolute $A$. The prime number theorem gives $\sum_{X<q\le2X}\log q\ge X/2$ for all large $n$, uniformly here since $X\ge AB\log n$. Some prime in the interval preserves the degree. It satisfies

```math
 qH>\log K,\qquad
 q\ll_l (\log n)^4/(\log\log n)^3,\qquad
 qH\ll_l(\log n)^2 .
```

Take $c_l$ small enough that $wq\le n$. The choices give $d\log K\le n/8$ and $l(w-1)qH=O_l(n(\log\log n)^3/(\log n)^2)=o(n)$. Their sum is strictly below $\log p\ge n\log2$ for all sufficiently large $n$, uniformly in $x$. Apply the polynomial comparison with $L=l(w-1)$ to every nonzero difference of two product polynomials. This proves the full-table assertion, including products with value zero.
