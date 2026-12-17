# Golden radicals with the same binary growth and different Fourier counts

Put $n=\lceil\log_2p\rceil$ for an odd prime $p$, and put $\varphi=(1+\sqrt5)/2$. Write $Y_n(x)$ for the number of residues obtained by summing subsets of $1,x,\ldots,x^{n-1}$. For every integer $1\le r\le n$ and every $x\in\mathbb F_p$ such that $x^{2r}-x^r-1=0$,
~~~math
             \big|\log Y_n(x)-n\log\varphi\big|\le C r .              \tag{1}
~~~
The constant is absolute and the estimate holds at every reducing prime. In fact every modular fiber contains at most $\exp(Cr)$ different algebraic word values. The density-one formula for arbitrary radicals gives the native count exactly and allows much larger $r$. A previous all-prime result for nonreciprocal factors gives an error $O(r\log(2+n/r))$ in the sublinear range. [Native Fibonacci count](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md) · [All-prime estimate for nonreciprocal factors](binary-word-fibers-at-an-expanding-factor-of-a-bounded-relation.md#nonreciprocal-factors-with-roots-on-both-sides-of-the-circle)

## A bound for every individual fiber

Take the positive real $\beta$ with $\beta^r=\varphi$. Its minimal polynomial is $T^{2r}-T^r-1$. Indeed the real quadratic field $K=\mathbb Q(\varphi)$ has units $\pm\varphi^j$. If $e=[\mathbb Q(\beta):K]$, the relative norm of $\beta$ is a unit of $K$ whose $r$th power equals $\varphi^e$. Hence $r\mid e$, and $T^r-\varphi$ gives $e\le r$. The elementary trace proof of the unit description is in the [native count](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md). Consequently
~~~math
           \mathbb Z[\beta]=\bigoplus_{j=0}^{r-1}\beta^j\mathbb Z[\varphi].
~~~
Evaluation at $x$ defines a surjective homomorphism of this order onto $\mathbb F_p$, with kernel an ideal $I$ of index $p$.

Use a real coordinate for each of the two embeddings $\sigma$ of each block $z_j\in\mathbb Z[\varphi]$. Write $k=\lceil n/r\rceil$. Multiply the coordinate $\sigma(z_j)$ by $|\sigma(\varphi)|^{j/r}/s_\sigma$, where $s_+=\varphi^k$ and $s_-=1$. The support of all native words now fits in a ball of radius $C_1\sqrt{2r}$ about zero. Indeed each $z_j$ is a binary sum of at most $k$ consecutive powers starting with one, and both geometric series give bounded coordinates after scaling. The product of the two weights $|\sigma(\varphi)|^{j/r}$ equals one. The determinant of the ideal in this metric satisfies
~~~math
     \det I=p(\sqrt5)^r\varphi^{-kr}
           \ge \tfrac12(2/\varphi)^n(\sqrt5/\varphi)^r .
~~~
Here $\sqrt5$ is the embedding determinant for the integral basis $1,\varphi$ of the order $\mathbb Z[\varphi]$. Multiplication by $\beta$ acts within each embedding by a cyclic permutation of blocks times $|\sigma(\varphi)|^{1/r}$, with a sign at the wrap in the negative embedding. Its first $2r$ powers, starting at the identity, have operator norm at most $\varphi^2$.

Let $\lambda$ be the minimum, over nonzero sublattices of $I$, of the determinant to the power one over their rank. This minimum is attained by discreteness of the exterior powers. Take a minimizing sublattice $A$ of rank $h$. The sum of $\beta^iA$ for $0\le i<2r$ has full rank because these powers applied to one nonzero field element are independent over $\mathbb Q$. Adjoin these sublattices in order. If a new summand adds $t$ dimensions, the inverse image in $A$ of the old real span has rank $h-t$ and determinant at least $\lambda^{h-t}$ (use one for rank zero). Projecting $A$ orthogonally away from this kernel gives a rank-$t$ lattice of determinant at most $\lambda^t$. Multiplication by $\beta^i$ followed by orthogonal projection away from the old span increases that projected determinant by at most $(\varphi^2)^t$. Adding the summand therefore costs at most $(\varphi^2\lambda)^t$ in determinant. Saturating the old span inside the new sum can only decrease that determinant. The resulting full-rank subgroup lies in $I$, so $\det I\le(\varphi^2\lambda)^{2r}$. In particular $\lambda$ has an absolute positive lower bound.

In dimension $D$, the Gaussian mass $\sum_{v\in\Lambda}e^{-\pi\|v\|^2}$ is at most $C_2^D$ if every nonzero sublattice of $\Lambda$ has determinant at least one. Apply this to $I/\lambda$. Poisson summation bounds each translated Gaussian by its centered value. A ball of radius $C_1\sqrt{2r}$ in any translate of $I$ therefore contains at most $\exp(C_3r)$ points, using the uniform lower bound on $\lambda$. Every fiber of reduction is such a translate. [Letwin, Reis and Rothvoss, Corollary 4.4 and (4.6)](https://arxiv.org/pdf/2610.29238#page=20)

The exact native count for a block of $j$ binary digits at $\varphi$ is $F_{j+3}-1$, with $F_0=0,F_1=1$. The independent block lengths sum to $n$, so the logarithm of the native count is $n\log\varphi+O(r)$. Dividing by the fiber bound gives (1).

There is a second-order estimate. Write $v=n/r$ and $D=2r$. The determinant bound gives $\lambda\ge c(2/\varphi)^{v/2}$. For a ball of radius $C_1\sqrt D$ in a translate, upper-bound its count by a Gaussian of width $t=\lambda/\sqrt{8e\log(2+\lambda)}$ multiplied by $\exp(\pi C_1^2D/t^2)$. The full width-dependent version of the same Gaussian theorem bounds the log of the centered mass by $-D\log(1-\exp(-\lambda^2/(2e t^2)))$. Thus the logarithm of the largest native fiber is at most
~~~math
 O\left(r\frac{\log(2+\lambda)}{\lambda^2}+r(2+\lambda)^{-4}\right)
             = O\left(n(\varphi/2)^{n/r}\right).
~~~
In particular, when $r=o(n)$ the loss is $o(r)$ at every reducing prime. Writing the two native block lengths as $j=\lfloor n/r\rfloor$ and $j+1$, Binet's formula gives $F_{j+3}-1=(\varphi^{j+3}/\sqrt5)(1+O(\varphi^{-j}))$. The resulting expansion is
~~~math
       \log Y_n(x)=n\log\varphi+r\log(\varphi^3/\sqrt5)+o(r).
~~~
When $n(\varphi/2)^{n/r}=o(1)$ every native fiber has size one eventually, by integrality.

## Comparing two multipliers at the same prime

For $x\ne1$ write
~~~math
   Z_n(x)=\#\left\{u\in\mathbb F_p:
       \left|\sum_{j=0}^{n-1}\exp(2\pi i u x^j/p)\right|\ge n-1\right\}.
~~~
The zero frequency is included. For $r=o(n)$ with $2r\log n/n\to c\in[0,\infty]$, the bounded-coefficient recurrence of degree $2r$ gives
~~~math
       \frac{\log Z_n(x)}n\longrightarrow
           \big[\log2-\log\varphi-c/2\big]_+ .                         \tag{2}
~~~
At $c=\infty$ the right side is zero. The Mahler measure of $T^{2r}-T^r-1$ equals $\varphi$ for every $r$. [Uniform near-maximal count and its degree cost](the-critical-degree-for-near-maximal-power-sums-and-ordinary-binary-growth.md)

There are positive-density prime families on which the two exponents in (2) can be seen at the same prime. Take $p\equiv11,19\pmod {20}$. The quadratic $y^2-y-1$ splits by quadratic reciprocity. Its two roots have product $-1$, a nonsquare at these primes. Let $y$ be the unique root that is a square. The square subgroup has odd order, so it contains a unique $x$ with $x^r=y$ for each dyadic $r$, and $x$ and $y$ have equal order. We may discard all primes on which $y$ has order at most $n^2$. In a dyadic prime interval $[X,2X]$ they divide the product of the nonzero integers $|N_{\mathbb Q(\varphi)/\mathbb Q}(\varphi^j-1)|$ up to $j=\lceil\log_2(2X)\rceil^2$, whose total logarithm is $O((\log X)^4)$. Removing them costs only $O((\log X)^3)$ primes on the dyad and preserves the positive relative density of these progressions.

Choose, for example, $r$ as the largest power of two at most $n/\sqrt{\log n}$. Then $Y_n(x)$ and $Y_n(y)$ both have logarithm $n\log\varphi+o(n)$. At $y$ there are $\exp((\log2-\log\varphi+o(1))n)$ near-maximal frequencies. At $x$ there are only $\exp(o(n))$. This separates the fixed-loss frequency count from the ordinary binary growth exponent even at the same prime and the same multiplicative order. A uniform positive growth bound at arbitrary eligible multipliers remains open.
