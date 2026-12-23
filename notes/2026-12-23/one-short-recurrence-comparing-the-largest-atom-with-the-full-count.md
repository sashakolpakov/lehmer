# One short recurrence comparing the largest atom with the full count

## The comparison in every additive image

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$ of degree $d$. Write $`H_j`$ for the entropy in nats of the first $j$ powers of $\alpha$ summed with independent fair bits, starting at $\alpha^0$. Put

~~~math
  \sigma=H_n/n,\quad a=H_n-H_{n-1},\quad e=\sigma-a,\quad
  X=ne,\quad \ell=\ln(1/\sigma).
~~~

Suppose $\sigma$ is sufficiently small, $P$ has no form $F(T^q)$ for $q>1$, and every nontorsion unit in $\mathbb Q(\alpha)$ of degree at most $d$ has log Mahler measure at least $\sigma^{1.01}$. These conditions hold at [all the minimizing inputs on the indicated dyadic bands](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#what-minimality-says-about-the-algebraic-unit) if uniform exponential growth fails. The estimates below are finite and do not assume such failure.

Take **any** additive homomorphism from $\mathbb Z[\alpha]$ into an abelian group. Let $A$ be the image of the binary sums of length $n$. Retain the positions independently with probabilities $`q_i`$, and on retained positions sum with independent bits of probabilities $`p_i`$. Let $Y$ be the resulting image, $J$ the revealed mask and

~~~math
      \rho=\min_i q_i p_i(1-p_i),\qquad
      B=-\ln\mathbb E_J\max_y\Pr(Y=y\mid J).
~~~

**Theorem.** There are absolute $c,\delta>0$ such that for $\rho\ge\sigma^{1/200}$ and every integer $K\ge1$,

~~~math
  \boxed{\begin{aligned}
    0\le\ln|K A|-B
      &\ll \sigma^\delta X
           \left(1+\frac{\ln(1/e)+\ln K}{\ell}\right)
               +n\exp(-c\rho/\sigma)
      \\ &\ll n\sigma^{1+\delta}\left(1+\frac{\ln K}{\ell}\right).
  \end{aligned}}                                                       \tag{1}
~~~

Here $K A$ allows all digits from zero to $K$. In particular at the original input and at every exact reduction, the **same** upper bound for the error in (1) controls both $`\ln|K A|-H_n`$ and $`H_n-B`$, since the latter uses support containment and the former follows by applying (1) to the fair word without erasures. No relation between the order of the image and $n$ is required in (1).

There is also a bound without $\ln(1/e)$. For any random integer vector $V$ of length $n$ with $\mathrm{Cov}(V)\preceq K^2 I$, take its reading $`Y_V`$ in the same image. Then

~~~math
        \mathsf H(Y_V)-B
          \ll \sigma^\delta X(1+\ln K/\ell)+n\exp(-c\rho/\sigma).
                                                                         \tag{2}
~~~

The mask in $B$ may be used in choosing the most frequent output. For instance, Markov's inequality gives the lower bound $B-h$ on the conditional negative log peak outside a set of masks of probability at most $e^{-h}$.

## The recurrence at an early width

Use the parameters

~~~math
     t=\max(\sigma,e\sigma^{-1/100}),\qquad
     m_0=\lceil X/t\rceil,\qquad \lambda=1000t .
~~~

The increments of $`H_j`$ decrease weakly because they give the information about the first bit after adding increasing independent noise. In particular $`H_j\le X+ja`$ for $j\le n$, and $X\ge\ln2-a$. Thus $\sigma\le t\le\sigma^{0.99}$ and $`m_0/n\ll \sigma^{1/100}`$. For an integral polynomial $F$ of degree $`d_F`$ use $`T_F(w)`$ for the integer lattice of fitting multiples in width $w$, and write

~~~math
    h_F=\ln M(F),\qquad f_F(v)=\ln\det T_F(v+d_F),\qquad
    E_F(v)=f_F(v)-v h_F .
~~~

The determinant is covolume in the real span. We will find $`m_0\le m<2m_0`$ and a monic multiple $G$ of $P$ of degree $D$ with unit constant term such that

~~~math
 \boxed{\begin{aligned}
    D\ell&\ll \sigma^\delta X,\qquad h_G\ll t,\qquad f_G(m)\ll X,
    \\ \det U&\ge e^{-\lambda j}\quad
           (U\subseteq T_G(m)^\vee,\ \mathrm{rank}\,U=j),
    \\ \ln\det T_G(m+1)-\ln\det T_G(m)&\le\lambda .
 \end{aligned}}                                                         \tag{3}
~~~

Here the dual is in the lattice span. The degree estimate concerns all factors and all their multiplicities.

For $`m_0\le w\le2m_0`$ minimize $`\ln\det L+\lambda(w-\mathrm{rank}\,L)`$ over sublattices of $`T_P(w)`$, taking greatest rank in ties. The [atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) at price $\ln\sqrt2>\lambda$ bounds the cost by $`48H_w\le 150X`$ for small $\sigma$. Thus the codimension is positive and at most $`0.15m_0`$. By the [consecutive widths construction](a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths) these codimensions decrease weakly, and at a consecutive equality $m,m+1$ the optimizer at $m$ is $`T_G(m)`$ for a primitive multiple $G$ of $P$, with both endpoints nonzero. Its degree $D$ is this codimension.

Orthogonalizing the shifts gives nonnegative nondecreasing concave excess $`E_G`$ by Jensen, Parseval and shifting the previous trial. Hence $`h_G\le150X/(m-D)\ll t`$, forcing both endpoints to be units. Choose $G$ monic. Concavity gives $`f_G(m)\le2 f_G(m-D)\ll X`$. The dual and increment inequalities in (3) follow by [testing the appropriate sublattices](a-stable-recurrence-with-few-extra-roots.md#the-dual-and-the-endpoint-projections). By the [disjoint integral bases bound](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds),

~~~math
       D\ln\lfloor(m+D)/D\rfloor\le2 f_G(m)\ll X .
~~~

First this gives $D\ll X$, then $m/D\gg 1/t$ gives $D\ell\ll X$.

For each monic $F\mid G$ containing $\alpha$, testing $`T_F(m)`$ in the original minimization gives

~~~math
          E_G(m)\le E_F(m)+O(tD).                                    \tag{4}
~~~

Indeed the linear part of the cost for $G$ is $`m h_G+D(\lambda-h_G)`$ and the corresponding expression for $F$ is at most $`m h_G+\lambda D`$. Increasing the number of shifts of $G$ from $m-D$ to $m$ costs $O(X D/m)$ by concavity. On the right the excess only increases when passing to $m$ shifts.

## Counting preimages only over the marked powers

Take all $s$ primes $q$ in $[Q,4Q]$ for $Q=t^{-1/4}$, so $s\asymp Q/\ln Q$. Fix one $q$ and let $`L_q=\mathbb Q(\alpha^q)`$, $`b_q=[\mathbb Q(\alpha):L_q]`$. We have $`b_q\le q`$, and equality would make $P$ a substitution since the minimal polynomial of $\alpha^q$ evaluated at $T^q$ would have degree $d$. The norm $\xi$ of $\alpha$ down to $`L_q`$ satisfies $`\xi^q=\alpha^{q b_q}`$. Taking integers $i,j$ with $`i b_q+j q=1`$ gives $`\gamma=\xi^i(\alpha^q)^j\in L_q`$ with $\gamma^q=\alpha^q$. Thus $\gamma$ generates $`L_q`$, is a nontorsion unit and has log measure $`h_P/b_q`$ by summing over the embeddings. Consequently

~~~math
                          b_q\le h_P/\sigma^{1.01}.
~~~

Consider all pairs $(r,z)$ with $r$ one of the selected primes and $z$ a distinct root of $G$ such that $z^r=\alpha^q$. The same number occurs above each of the $`d/b_q`$ conjugates of $\alpha^q$. Across this entire collection a given $z$ occurs at most once. Indeed its absolute logarithmic height is $`q h_P/(r d)>0`$, determining $r$, and $z^r$ then determines the conjugate. Each such height is at least $`h_P/(4d)`$ and their sum is at most $`h_G`$, by grouping all roots of $G$ into Galois orbits. Hence the number of pairs above $\alpha^q$ is at most

~~~math
              4 b_q h_G/h_P\ll \sigma^{-0.02}=o(t^{-0.04}).           \tag{5}
~~~

There is no restriction on the number of pairs above other points.

At each $y$ list the multiplicities in $G$ of all roots $z$ with $z^q=y$, over all our primes $q$, in decreasing order with zero padding. Write $`V_j`$ for the polynomial given by the $`j`$th entries. Apply [forward decay (1)–(5)](../2026-12-22/forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root) with width $m$, scale $mt\asymp X$, all inputs $G$, and cut exponents $0.04,0.08$. In fact (4) and the error at most $D/2$ between the capped maximum and the excess give admissible tolerance $O(D/X)=o(1)$. Equation (5) keeps all marked points out of the cut. Thus for some integer $t^{-0.04}\le j\le t^{-0.08}$ and $`R_q=\gcd(G,V_j(T^q))`$, some absolute $\kappa>0$ satisfies

~~~math
      \ell\sum_q\deg R_q
               \ll\sum_q E_{R_q}(m)\ll s(D+t^\kappa X).              \tag{6}
~~~

The first inequality is the disjoint bases estimate for divisors, as in (5) of the cited proof.

The top layer $`V_1`$ is the least common multiple of the powered polynomials with maximum multiplicity. The [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives

~~~math
      \min(m/Q,\deg V_1)\ll \sqrt{s}\big(D+f_G(m)/\ln Q\big)
                       \ll\sqrt{s}\,X/\ell=o(m/Q).
~~~

After subtracting the $`j`$th entry from every entry and keeping positive parts, fewer than $j$ entries remain at each point, each at most the top entry. The substitution has nonzero derivative there. Hence

~~~math
       \sum_q\deg(G/R_q)\le j\deg V_1\ll t^{0.03}sX/\ell ,
~~~

since $j/\sqrt{s}\ll t^{0.03}$. Adding (6) gives $D\ell\ll D+(t^\kappa+t^{0.03})X$. Absorbing $D$ proves (3), decreasing $\delta$ if necessary.

## A Gaussian comparison on every quotient

Put $`T=T_G(n)`$, $`W=(\mathrm{span}\,T)^\perp`$, and let $\Pi$ project onto $W$. Write $\Lambda\subseteq\mathbb Z^n$ for the lattice of relations in the chosen image. It contains $T$. Put $\Gamma=\Pi\Lambda$. First we claim

~~~math
    \exp(-B)\ \le
     \ \frac{(C/\sqrt\rho)^D}{\det T}
     \exp\big(O(m e^{-c\rho n/m}+n e^{-c\rho/\lambda})\big)
     \sum_{\gamma\in\Gamma} e^{-c\|\gamma\|^2/\rho}.                  \tag{7}
~~~

Here the same recurrence works for all $\Lambda$. On $W$ let

~~~math
    R=W\cap\mathbb Z^n,\qquad
    F_b(y)=\exp\left(-b\sum_i\mathrm{dist}(y_i,\mathbb Z)^2\right).
~~~

Because $T$ is primitive, $W/R$ is the torus of characters trivial on $T$, with character lattice $\Pi\mathbb Z^n$. Indeed projection of the integer lattice is dual to $R$ by extending integral functionals from this primitive sublattice. The subgroup $U$ annihilating $\Gamma$ consists of the characters trivial on $\Lambda$. Fourier inversion and the [one-site estimate for the revealed mask](weighted-binary-atoms-after-revealing-the-mask.md#rescaling-the-phase-comparison) bound $\exp(-B)$ by the integral of $`F_{8\rho}`$ on $U$ with Haar probability.

Take a Gaussian $g$ on $W$ of density proportional to $`\exp(-8\rho\|g\|^2)`$. The triangle inequality gives

~~~math
    F_{4\rho}(y+g)\ge F_{8\rho}(y)\exp(-8\rho\|g\|^2).
~~~

Averaging the last factor gives $2^{-D/2}$. The convolution of Haar probability on $U$ with the wrapped Gaussian has a density on $W/R$ bounded by the sum in (7), since its Fourier coefficients are $`\exp(-\pi^2\|\gamma\|^2/(8\rho))`$ on $\Gamma$ and zero elsewhere. Thus it remains to bound the integral of $`F_{4\rho}`$ on the full torus.

Choose a uniformly random consecutive interval $I$ of length $m$, put $q=n/(10m)$ and use weights $`a_i=q`$ on $I$, one elsewhere. They have expectations at most $1.2$. By Jensen the full integral is at most the average over $I$ of the integrals with penalties $`b a_i\mathrm{dist}(y_i,\mathbb Z)^2`$ for $b=2\rho$, where on $I$ we also replace each nearest Gaussian by the sum over all integer translates.

Use the [normalized integral calculation](../2026-12-21/a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md#bounding-each-normalized-integral) with this $b$. In power basis coordinates $`v_i=Z^i\bmod G(Z)`$, let $`G_j'`$ be the Gram matrix of the first $j$ included columns with those weights, starting at $I$ and adding neighbors. At $m$ the integral is exactly

~~~math
       \frac{(\pi/b)^{D/2}}{\sqrt{\det G_m'}}
                \sum_{z\in T_G(m)^\vee}e^{-bq\|z\|^2}.
~~~

By (3) and the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) this sum is at most $\exp(O(m e^{-c\rho n/m}))$ since $\rho n/m\to\infty$. At a neighboring column $v$ the scalar $`u=v^{\mathsf T}(G_j')^{-1}v`$ is at most $e^{2\lambda}-1$ by retaining just the nearest $m$ old columns at unit weight. The [one-dimensional comparison](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison) bounds the new factor by

~~~math
        \frac{\int_{-1/2}^{1/2} e^{-b(1+1/u)y^2}\,dy}
             {\int_{-1/2}^{1/2} e^{-by^2/u}\,dy}
                \le (1+u)^{-1/2}\exp(O(e^{-c\rho/\lambda})).
~~~

This error follows by extending the numerator to the line and using the Gaussian tail in the denominator. The main factors telescope by the determinant lemma. Finally $`\sqrt{\det G_n'}\ge\det T`$ by the complementary Gram identity and $q\ge1$. This proves (7).

## Recovering the count and the entropy

Choose a sublattice $L\subseteq\Gamma$ of minimum determinant, allowing the zero lattice. This minimum exists by discreteness in the exterior powers. It is primitive in $\Gamma$. Every sublattice of the orthogonal quotient $\Gamma/L$ has determinant at least one by lifting and adjoining $L$. Every orthogonal quotient of $L$ has determinant at most one by comparing with its kernel. The latter property says $L^\vee$ is weakly stable, by duality for primitive sublattices. Split the sum in (7) over the projected lattice $\Gamma/L$. Translated Gaussian sums are maximal at zero, and $\rho\le1$ lets us use a fixed Gaussian. Apply Poisson summation on $L$ and the weakly stable bound on both $\Gamma/L$ and $L^\vee$. The sum in (7) is at most $C^D/\det L$.

Lift $L$ back to its full inverse image $M$ in $\Lambda$. The kernel is $T$ by primitivity, so $\det M=\det T\det L$. Its codimension $k$ is at most $D$. Hence

~~~math
     B\ge\ln\det M-O\big(D\ln(2/\rho)
                       +m e^{-c\rho n/m}+n e^{-c\rho/\lambda}\big).   \tag{8}
~~~

The [projected cube bound](../2026-12-22/entropy-and-support-on-longer-words-from-one-endpoint.md#counting-the-longer-words) gives

~~~math
         \ln |K A|\le \ln\det M+k\ln(K+1)+\tfrac12\ln\binom nk .
                                                                         \tag{9}
~~~

Also $`\mathsf H(Y_V)\le\ln\det M+O(k\ln(2K))`$. To see this, project off the span of $M$. The projected integer lattice has covolume $`1/\det M_0`$ where $`M_0`$ is the saturation of $M$ in $\mathbb Z^n$. Take $k$ independent projected coordinate vectors. They generate a sublattice of index $I$ in this projected lattice. Condition the projection of $V$ on its coset of that sublattice and add independent uniform noise in the corresponding fundamental parallelepiped. The noise covariance is at most $`I_k/12`$ since the sum of the outer products of all projected coordinate vectors is the identity. Conditional differential entropy is the conditional discrete entropy plus $`\ln(I/\det M_0)`$, by disjointness. The average differential entropy is at most the unconditional one, bounded by $O(k\ln(2K))$ by Gaussian comparison. Recovering the coset costs at most $\ln I$, and the original reading given the projection costs at most $`\ln[M_0:M]`$. This gives the claimed inequality, also immediate for $k=0$.

Now $\rho n/m\gg\sigma^{-1/200}$ and $m\ll X/\sigma$, so the first exponential error in (8) is $O(X\sigma^{10})$. For $t=\sigma$ keep the second error. Otherwise $e>\sigma^{1.01}$ and $\rho/\lambda\gg\sigma^{-0.985}$, so this error too is $O(X\sigma^{10})$. By (3), $D\ln(2/\rho)\ll \sigma^\delta X$. This proves (2). Using $k\le D$ and monotonicity of $z\ln(\mathrm e n/z)$ up to $n$ in (9) gives (1), since $\ln(\ell/\sigma^\delta)=O(\ell)$ and $e\ln(1/e)\le\sigma\ell$. The lower bound follows from support containment for every mask.

## The effect at a minimizing input

Write $`r_n`$ for the least algebraic entropy per site and $`\Delta_n=r_n-r_{2n}`$. For a minimizer, concavity gives $`2n r_{2n}\le H_n+na`$, so $`e\le2\Delta_n`$. On the [bands of exact reduction](a-common-divisor-at-nearly-the-full-joint-depth.md#exact-hasse-readings-for-entropy-minimizers) under failure, $`\sigma=r_n`$ and we can use the actual $n$-bit prime and any winning multiplier. For example, in that prime cycle take $K=1$, $`p_i=1/2`$ and retain **only** a fraction $4\sigma^{1/200}$ in expectation, independently at each site. Equations (1) and (2) give

~~~math
   \ln |A|=n\sigma+O(n\sigma^{1+\delta}),\qquad
   B\ge n\sigma-O\big(n\sigma^\delta\Delta_n+
                                      n e^{-c\sigma^{-199/200}}\big).
~~~

In the second inequality take $V$ to be the full fair word. Thus to first order even the largest conditional atom after random deletions detects the full entropy. All comparisons permit $\sigma$ itself to approach zero. A positive lower bound on this rate remains open.
