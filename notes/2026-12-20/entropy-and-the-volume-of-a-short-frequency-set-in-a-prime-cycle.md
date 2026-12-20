# Entropy and the volume of a short frequency set in a prime cycle

We give a finite relation between the number of short frequencies, their exact rank, and the entropy of a digit sum. It uses two lattice determinants in the real span of the rows. In the application to sampled powers, the rank is $o(k)$ at bounded squared energy and **$`o(k/\ln k)`$ at any polynomially decreasing squared energy**. The rank argument in the finite group needs no algebraic lift.

## The finite inequalities

Let $p$ be an odd prime and $a_1,\ldots,a_k\in\mathbb F_p$ a list not identically zero. Write $\langle u\rangle$ for the representative in $[-1/2,1/2)$ modulo one and set

~~~math
    v_\xi=(\langle \xi a_j/p\rangle)_{j=1}^k,\qquad
    B_D=\{\xi\in\mathbb F_p:\|v_\xi\|_2^2\le D\}.
~~~

Here $D>0$. Let $R$ be the real span of these vectors and $r=\dim R$. If $r=0$ then $`B_D=\{0\}`$ and there is no rank to bound. Assume $r>0$.

For any finitely supported random integer vector $W$ of covariance bounded above by $\sigma^2 I_k$ in the positive semidefinite order, let

~~~math
           X=\sum_j W_j a_j,\qquad h=\mathsf H(X).
~~~

Entropy is in nats. For an absolute constant $C$,

~~~math
       \boxed{\displaystyle
          \ln\frac p{|B_D|}
                 \ge h+\frac r2\ln\frac1{C(1+\sigma^2)D}.}           \tag{1}
~~~

For a second bound fix a positive integer $J$ and let $W_j=\sum_{t=0}^{J-1}2^t A_{jt}$. Use mutually independent bits $A_{jt},B_j$ of mean $q=1/4$, and set

~~~math
      Y=X+\sum_j B_j a_j,\qquad G=\mathsf H(Y)-h .
~~~

Then with a constant depending only on $D,J$,

~~~math
       \boxed{\displaystyle
          \ln\frac p{|B_D|}
                   \ge h+\frac r2\ln\frac r{C_{D,J}G}.}             \tag{2}
~~~

In particular $`r\le e C_{D,J}G+2(\ln(p/|B_D|)-h)_+`$. For this last implication separate $r\le e C_{D,J}G$ from its complement. Inequality (2) uses [the common covariance matrix](one-covariance-matrix-for-all-character-rows.md#the-finite-inequality). We give the argument below.

## The two determinants

Use Euclidean volume inside $R$ and write $\pi$ for orthogonal projection onto $R$. Put

~~~math
                   L=R\cap\mathbb Z^k,\qquad \Lambda=\pi\mathbb Z^k.
~~~

These are full lattices in $R$. Indeed $R$ is rational, so the projection matrix is rational by the Gram formula on a rational basis. A vector of $R$ pairs integrally with $\Lambda$ precisely if it pairs integrally with each coordinate vector in the ambient space. Thus $`\Lambda^*=L`$ and $\det\Lambda=1/\det L$ by the dual basis formula.

A lattice containing $r$ independent vectors of lengths at most one has covering radius at most $\sqrt r/2$. In the basis of those vectors round the coefficient on the last vector to the nearest integer, measuring it perpendicular to the earlier span. Subtract the chosen multiple and repeat on the orthogonal projection to the earlier span. Each squared orthogonal error is at most $1/4$. This works even if the vectors generate only a sublattice. In particular it applies to $\Lambda$ by selecting independent projected coordinate vectors.

The projection $\pi W$ determines $X$. Indeed for any nonzero $\xi\in B_D$, the scalar product with $v_\xi$ modulo one gives $\xi X/p$ modulo one, and $\xi$ is invertible. Add to $\pi W$ an independent uniform vector on the Voronoi cell of $\Lambda$ at zero. The translated cells have disjoint interiors and volume $1/\det L$. The differential entropy of the resulting vector is therefore $\mathsf H(\pi W)-\ln\det L$. Its covariance trace is at most $r(\sigma^2+1/4)$ by the covering bound. Comparison with a spherical Gaussian of that variance per coordinate gives

~~~math
         h\le\mathsf H(\pi W)
             \le\ln\det L+\tfrac r2\ln(2\pi e(\sigma^2+1/4)).        \tag{3}
~~~

For the other determinant fix any nonzero $\xi_0\in B_D$ and put

~~~math
               \Gamma=L+\mathbb Z v_{\xi_0},\qquad
                           \det\Gamma=\det L/p .                    \tag{4}
~~~

Indeed $p v_{\xi_0}\in L$ and $v_{\xi_0}\notin L$. Every $v_\xi$ for $\xi\in B_D$ lies in $\Gamma$, since subtracting an integer multiple of $v_{\xi_0}$ with multiplier congruent to $\xi/\xi_0$ leaves an integer vector in $R$. All these points are distinct.

Suppose $Q$ is a positive definite operator on $R$ with $v_\xi v_\xi^{\mathsf T}\preceq Q$ for all $\xi\in B_D$. Then the points $Q^{-1/2}v_\xi$ are in the unit ball and span $R$. The lattice $Q^{-1/2}\Gamma$ therefore has covering radius at most $\sqrt r/2$. Place a Voronoi cell at each of the indicated points. By (4) their disjoint interiors give

~~~math
        \frac{|B_D|\det L}{p\sqrt{\det Q}}
         \le \mathop{\mathrm{vol}}\mathbb B_r(1+\sqrt r/2)
         \le \left(\tfrac32\sqrt{2\pi e}\right)^r .                \tag{5}
~~~

Here $\mathbb B_r(t)$ is the radius-$`t`$ ball. The volume of the unit ball is at most $(2\pi e/r)^{r/2}$ by integrating $`\exp(-r\|u\|_2^2/2)`$ on the ball and on the whole space. Combining (3) and (5) gives (1) with $Q=D I_R$. For (2) we construct $Q$ of trace at most a constant times $G$ and use $\det Q\le(\mathop{\mathrm{tr}}Q/r)^r$.

## The covariance bound

Write $Z_j=\mathbb E[B_j-q\mid Y]$, $S=\mathbb E[ZZ^{\mathsf T}]$ and $S_+=S+\mathop{\mathrm{diag}}(S)$, with the latter summand retaining just the diagonal. Independence of the bits and independence from $X$ give

~~~math
       G=I((B_j)_j;Y)\ge\sum_j I(B_j;Y)
                    \ge 2\sum_j\mathbb E Z_j^2=\mathop{\mathrm{tr}} S_+ .
~~~

The first inequality follows by conditional subadditivity and the second by Pinsker's inequality on each conditional bit law against its original law.

Take $\xi\in B_D$, put $u=v_\xi$, and let $\phi=\mathbb E e(\xi Y/p)$ with $e(t)=\exp(2\pi\mathrm i t)$. The product over the independent bits gives $|\phi|\ge c_{D,J}>0$. Indeed

~~~math
    |1-q+q e(t)|^2=1-4q(1-q)\sin^2(\pi t)
                      \ge \exp(-16\pi^2 q\langle t\rangle^2)
~~~

by $\ln(1-z)\ge-4z$ for $0\le z\le3/4$, and the sum of the squared distances for the bit terms is at most $(1+\sum_{t<J}4^t)D$, starting at $t=0$.

Replacing one bit factor by its centered version in the product yields

~~~math
       \mathbb E[Z_j e(\xi Y/p)]
            =\phi f(u_j),\qquad
       f(v)=q(1-q)\frac{e(v)-1}{1-q+q e(v)} .
~~~

By Cauchy–Schwarz, for each real vector $w$,

~~~math
                 \left|\sum_j w_j f(u_j)\right|^2
                         \le c_{D,J}^{-2}w^{\mathsf T}Sw .
~~~

On $[-1/2,1/2]$ we have $|f(v)|\gg|v|$ by the chord bound, and $f(v)=2\pi\mathrm i q(1-q)v+O(v^2)$ since the denominator stays away from zero. Testing the last inequality on coordinate vectors gives $u_j^2\ll_{D,J} S_{jj}$. Thus the squared Taylor error in the weighted sum is at most a constant times

~~~math
       \left(\sum_j|w_j|u_j^2\right)^2
           \le D\sum_j w_j^2 u_j^2
            \ll_{D,J} w^{\mathsf T}\mathop{\mathrm{diag}}(S)w .
~~~

Consequently $`u u^{\mathsf T}\preceq C'_{D,J} S_+`$ for every row. Take $Q$ to be the compression of $`C'_{D,J}S_+`$ to $R$. This is positive definite there since the rows span $R$, so $G>0$ as well. Its trace is at most $C'_{D,J}G$. Since $\sigma^2$ for these digits is bounded in terms of $J$, (3) and (5) prove (2).

## Polynomially shrinking energy on a spaced sample

Use the sequence of the [exact rank theorem](exact-rank-of-all-short-phase-rows-on-a-spaced-sample.md#one-rank-in-the-prime-cycle) under failure of uniform growth. Thus $p$ has bit length $n$, $x$ has order at least $n$, and $b$ is the ceiling of the base-two log number of ordinary binary sums on the first $n$ powers. We have $b\to\infty$, $b=o(n)$. At the underlying unit $\beta$ with minimal polynomial of degree $d$ and $x$ as a root modulo $p$, write $H=\ln M(\beta)\to0$, $M=nH\sim b\ln2$ and $d\ln(6n)=o(M)$. Take $k/b\to\lambda\in(0,\infty)$. Sample a uniform $k$-set $K$ from $[0,n)$ with successive gaps greater than $g\ge0$, on the line or including the wraparound gap, with $gk/n\le1-\delta$ for fixed $\delta>0$. Use the list $(x^i)_{i\in K}$.

For fixed $a>0$ and $\epsilon>0$ there is $c>0$ such that

~~~math
     \boxed{\displaystyle
       \Pr_K\left\{\dim_{\mathbb R}\mathop{\mathrm{span}}
            \{v_\xi:\xi\in B_{k^{-a}}\}
                        \ge\epsilon k/\ln k\right\}
                                             \le e^{-ck}.}          \tag{6}
~~~

The same conclusion holds with $n^{-a}$ and $\epsilon k/\ln n$ in place of $k^{-a}$ and $\epsilon k/\ln k$.

Here is the size input with the smaller radii. For any list of distinct powers from $[0,n)$, of length $m\le n$, take $D$ fixed positive or $D\ge n^{-a}$ and put $A=\lceil2\sqrt{n/D}\rceil$. Use $n$ independent copies of a sum on this list with independent uniform digits in $[0,A)\cap\mathbb Z$. Call their total $T$. The [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) bounds the log support of $T$ by

~~~math
                 M+d\ln(6(1+n^2 A))=M+o(k).
~~~

Indeed all values lift to the unit with coefficient sum at most $n^2 A$. By Parseval and Cauchy–Schwarz,

~~~math
          \sum_{\xi\in\mathbb F_p}|\mathbb E e(\xi T/p)|^2
                                    \ge p e^{-M-o(k)} .
~~~

Outside $B_D$ some distance $t$ is greater than $\sqrt{D/n}$. At this digit the modulus of the normalized geometric sum is at most $1/(2At)\le1/4$. With all copies the squared contribution is at most $16^{-n}$. Hence uniformly in the list,

~~~math
                       \ln(p/|B_D|)\le M+o(k).                      \tag{7}
~~~

For the entropy input take a fixed $J$ with $J\ln(4/3)>\lim M/k$ in (2). The [simultaneous atom estimate (1)](the-largest-atom-after-choosing-local-polynomial-multipliers.md#the-bound) gives $h\ge M-\eta k$ outside an exponentially small exception for every fixed $\eta>0$, since the largest digit mass is $(3/4)^J$. Also $G\le\eta k+o(k)$ by the embedding count on $Y$. Thus (2) and (7) recover the $o(k)$ rank at any fixed $D$, with exponential exceptions at fixed tolerances. For $D=k^{-a}$ use (1) instead, obtaining

~~~math
                \tfrac r2(a\ln k-O_J(1))\le\eta k+o(k).
~~~

Taking $\eta$ sufficiently small proves (6). The calculation with $\ln n$ gives the second assertion.

In fact on the same good sample all three bounds hold for every list formed by adjoining any of the other powers from $[0,n)$ without repetition, keeping the original $k$ in the thresholds. The estimates (7) and the support bound for the enlarged $Y$ are uniform, and independent addition cannot reduce the entropy of $X$.

## What the recurrence supplies in the other direction

One may choose the [final reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes) sufficiently late at each unit to have $d=o(\ln n)$. In that case, at $D=n^{-a}$ the rank on the **whole** interval is exactly $d$. On every subset $K$ it is at least the rational dimension of the span of the elements $\beta^i$ for $i\in K$.

Indeed write $P=\sum_{j=0}^d P_j T^j$ for the minimal polynomial. Its coefficient norm is at most $2^d e^H$ by expanding over the roots. On the entire interval a short row $v$ satisfies $\sum_{j=0}^d P_j v_{i+j}\in\mathbb Z$ whenever these coordinates fit. This has absolute value at most $2^d e^H\sqrt D<1$ eventually, so the row solves the recurrence over the reals. This gives the upper bound $d$.

Repeat the size calculation (7) with the first $n+d$ powers and the same $D=n^{-a}$, replacing $n$ in the digit length by $n+d$. The upper bound on the log support is now $(n+d)H+O_a(d\ln n)=M+o(k)$. Thus there exists a nonzero frequency with a short row on that longer interval, since $\ln p$ grows faster than $M$. The row solves the same real recurrence and has rational entries. Its first $d$ values define a nonzero rational linear functional $f$ on $\mathbb Q(\beta)$ in the power basis. The recurrence then gives the entries $f(\beta^i)$ throughout. The $d$ shifts of the row by offsets $0,\ldots,d-1$, restricted to the first $n$ sites, are all short rows there since the shifts multiply the frequency by powers of $x$.

The corresponding functionals $y\mapsto f(\beta^j y)$ are independent over $\mathbb Q$. A nonzero dependence would say that $f$ vanishes after multiplication by a nonzero element of the field, which is surjective. Thus these functionals form a basis of the dual and their evaluations on any subset have the claimed rank, the same over $\mathbb R$ as over $\mathbb Q$.

This supplies a degree-dependent lower bound. It is compatible with (6) because $d\ln n=o(k)$. A lower bound of order $k/\ln k$ at polynomially shrinking energy on a positive fraction of the critical samples, uniformly at sufficiently sparse eligible inputs, would contradict (6). That stronger lower bound remains open.
