# How often one fixed unit has radicals of all small orders at the same prime

Let $\lambda$ be Lehmer's degree-ten Salem number, $\eta=-\lambda$, and $K=\mathbb Q(\eta)$. For $X<p\le2X$ put $n_0=\lfloor\log_2 X\rfloor$. For a common cutoff $U=U(X)\to\infty$, let $M=\operatorname{lcm}(1,\ldots,\lfloor U\rfloor)$. The proportion of primes in this dyad admitting **some** degree-one reduction $z$ of $\eta$ and **some** $x\in\mathbb F_p$ with $x^M=z$ is

$$
  O\left(\frac{1}{\ln(\min(U,\tfrac14\ln n_0))}\right).
$$

In particular, for $U\asymp\ln n_0$ this proportion is $\asymp 1/\ln U$, even if one additionally requires $\operatorname{ord}_p(x)>\sqrt p$. The upper bound applies to all the prime-field roots of the fixed seed and allows roots $x$ whose order exceeds that of $z$. The lower follows from the coprime-order construction, whose prime count uses only $U=O(\ln n_0)$, independently of the later binary-width restriction. For $U\sim\ln n_0$ chosen with $M\le n_0/(\ln n_0)^2$ this gives the precise order of the frequency of primes for the fixed-radical construction that defeats every tested periodic mask at natural width. [The rough-order lower bound and the mask construction](when-every-short-period-fails-to-remove-disjoint-binary-representations.md#the-order-after-removing-small-divisors)

## Fixed roots of affine maps

Put $Y=\min(U,\tfrac14\ln n_0)$ and let $a$ be the product of the primes $5\le\ell\le Y$ other than $36497$. The minimal polynomial of $\eta$ has discriminant $36497^2$, so $K$ and $\mathbb Q(\zeta_a)$ are linearly disjoint: their intersection is unramified at all finite rational primes and hence is $\mathbb Q$ by Minkowski. Here one extension is Galois. Write $E=K(\zeta_a)$. For every $\ell\mid a$, the element $\eta$ has no $\ell$th root in $E$. Indeed a putative root $v$ is a unit in $K(v)$, and the norm of $v^\ell=\eta$ shows $\ell\mid [K(v):K]$ because the free-unit class of $\eta$ is primitive in $K$. Thus $T^\ell-\eta$ is the minimal polynomial over $K$. A subfield of the abelian extension $E/K$ is Galois, which would put all its conjugate roots in $K(v)$ and therefore $\zeta_\ell\in K(v)$. But $[K(\zeta_\ell):K]=\ell-1$ does not divide $\ell$. [Primitivity in the original unit group](the-least-period-that-removes-repeated-nonzero-subset-sums-in-a-radical-family.md#independence-of-the-residue-classes)

Choose $\theta$ with $\theta^a=\eta$ and set $F=E(\theta)$. Its Galois group over $E$ acts faithfully by multiplying $\theta$ by an $a$th root of unity; write $e$ for the subgroup order. Then $e\mid a$ and $\theta^e\in E$. If $e<a$ this gives an $\ell$th root of $\eta$ in $E$ for a prime $\ell\mid a/e$, already excluded. Thus $[F:E]=a$. The Galois group of $F/K$ acts on the $a$ roots $\zeta_a^j\theta$ by affine transformations $j\mapsto uj+b$ modulo $a$. Its order is $a\varphi(a)$, the size of the full affine group, so all such transformations occur. Under the Chinese remainder theorem the actions at the prime divisors of $a$ are independent and uniform for uniform Frobenius in the group. At $\ell$, every $u\ne1$ gives a fixed point and $u=1$ gives one exactly when $b=0$. The probability of failure is $1/\ell$, so the proportion of elements with a fixed root is exactly $\prod_{\ell\mid a}(1-1/\ell)$.

## Uniformity for the growing extension

Let $n_F=[F:\mathbb Q]$ and $D_F$ be the absolute field discriminant. Then $n_F\le10a^2$ and $D_F^{1/n_F}\ll_K a^2$. In fact the compositum root discriminant of $E$ is at most the product of those for $K$ and $\mathbb Q(\zeta_a)$, with the latter at most $a$. The relative field discriminant of $F/E$ divides the polynomial discriminant of $T^a-\eta$, which generates the ideal $(a^a)$ since $\eta$ is a unit. The discriminant tower identity supplies at most another factor $a$ in the root discriminant. Hence

$$
  \ln(D_F n_F^{n_F})\ll_K a^2\ln(2a)=o(\ln X)
$$

by the prime number theorem, since $a\le n_0^{1/4+o(1)}$. For each conjugacy class $C$ in $G=\operatorname{Gal}(F/K)$ the unconditional effective Chebotarev estimate therefore gives $\pi_C(2X)\ll (|C|/|G|)\operatorname{Li}(2X)$ with an absolute uniform constant. Its possible real exceptional-zero term has magnitude at most $\operatorname{Li}(2X)$ inside the class-density factor. Summing over the classes possessing a fixed root retains exactly their combined density. [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=3)

All dyadic primes are unramified here for sufficiently large $X$, since the only possible ramification is at the prime divisors of $a$ and the fixed discriminant. If $x^M=z$, then $x^{M/a}$ is an $a$th root of $z$. At the chosen degree-one place this forces its Frobenius to fix a root of $T^a-\eta$: the roots have distinct reductions since $p\nmid a$ and $\eta$ is a unit. Counting each successful rational prime by at least one such prime ideal, and using Mertens' product estimate, proves the upper bound. This restricts the construction through one fixed seed. It does not bound the frequency of the same binary-mask behavior by other mechanisms.
