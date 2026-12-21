# Tuning the collision rate by roots of unity

The [first-collision formula](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#first-collisions-and-the-abel-transform) detects a single rate on an arithmetic progression. We make many contributions coincide at one prescribed length. This requires keeping the rates in the same interval and retaining irreducibility under every power substitution.

## A test at one length per factorial

Use the [finite prime sum](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#a-finite-inequality-in-prime-cycles) $U_L(r)$ for **first** collisions. For an integer $L\ge2$ put $N=2^{r^2}$ and $n=\lceil\log_2p\rceil$. At each prime of bit length $N/2<n\le N$ count the nonzero multipliers $x$ satisfying the following conditions.

* The order of $x$ is at least $n$.
* All subset sums of the first $r-1$ powers are distinct and two different subsets of the first $r$ powers agree.
* For two independent uniform subsets of the first $LN$ powers the probability $C$ of equal sums satisfies $N^3\le pC<2N^3$.

Weight each pair $(p,x)$ by $(n/p)w(n/N)$ with $w(t)=\max(0,\min(1,10t-5,10-10t))$ and sum to obtain $U_L(r)$.

**Theorem.** If uniform exponential growth fails, then for every fixed integer $L\ge2$,

~~~math
                 \boxed{\displaystyle
                 \lim_{m\to\infty} U_L(1+m!)=+\infty .}              \tag{1}
~~~

Under uniform growth the limit is zero for every sufficiently large fixed $L$. Thus it suffices to prove

~~~math
                \liminf_{m\to\infty} U_L(1+m!)<\infty                 \tag{2}
~~~

for one integer $L\ge2$. One can replace $m!$ by any sequence of positive integers eventually divisible by every fixed positive integer, for instance $`\mathop{\mathrm{lcm}}(1,\ldots,m)`$. The finite sums are large. We do not prove (2).

## The quantitative statement

Let $\beta$ be a nontorsion algebraic unit whose distinct conjugates have no root-of-unity quotient. Put

~~~math
       K=\mathbb Q(\beta),\qquad d=[K:\mathbb Q],\qquad
       H=\ln M(\beta),\qquad t=|\mu(K)| ,
~~~

where $\mu(K)$ denotes the roots of unity in $K$. In particular $\mathbb Q(\beta^i)=K$ for every positive integer $i$. For a monic irreducible unit polynomial $B$ let $J(B)$ be the limiting negative log collision probability per position at a root in characteristic zero. The powers start at zero. Write $a(B)$ for the least degree of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ divisible by $B$, when one exists.

**Construction.** There are absolute positive constants $c,C$ such that if $LH\le c$, there exist at least

~~~math
                      c\,\frac{\varphi(t)}{LH}                         \tag{3}
~~~

distinct monic irreducible nontorsion unit polynomials $B$ with all of the following properties.

1. The positive exponents in the support of $B$ have gcd one, and $B(X^i)$ is irreducible for every $i\ge1$.
2. The rate satisfies $0.6<LJ(B)/\ln 2<0.9$, so its weight is one.
3. With $D_0=d/(LH)$ we have $\deg B\le C D_0$ and $a(B)\le C D_0\ln(2D_0)$.

Consequently for every $m\ge C D_0\ln(2D_0)$, increasing $C$ if necessary,

~~~math
                  U_L(1+m!)\ge c\,\frac{\varphi(t)}{LH}-o_L(1).        \tag{4}
~~~

The error tends to zero with $m$ and is independent of the input unit. The same quantitative assertion holds with $`\mathop{\mathrm{lcm}}(1,\ldots,m)`$.

## Setting the rate interval

Write $H_\gamma=\ln M(\gamma)$ for a nontorsion unit. We will arrange

~~~math
             h=\frac{3\ln 2}{4L}\le H_\gamma\le\frac98 h.             \tag{5}
~~~

This suffices for property 2. The embedding count gives $J(\gamma)\le H_\gamma$. For the lower bound use the [truncated Gaussian estimate and identity (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). With $A=\pi^2/(4(e^{2h}-1))$ we have

~~~math
          J(\gamma)\ge\Phi_{\pi^2}(h)\ge h+\ln\mathop{\mathrm{erf}}(\sqrt A).
~~~

By convexity $A\ge \pi^2L/(4(2^{3/2}-1))\ge4L/3$. Using $`\mathop{\mathrm{erfc}}(\sqrt A)\le e^{-A}/\sqrt{\pi A}`$ by integration gives $`L\mathop{\mathrm{erfc}}(\sqrt A)<1/16`$ for $L\ge2$, since $\sqrt L e^{-4L/3}$ decreases there. Thus $LJ(\gamma)/\ln2\ge 3/4+\log_2(15/16)>0.6$ by Bernoulli's inequality. The upper endpoint in (5) gives $LJ(\gamma)/\ln2\le27/32$.

For any $Y\ge Y_0=3\cdot2^{19}$ there is an integer $k=2^a3^b$ with $a,b\ge1$ and

~~~math
                           Y\le k\le 9Y/8.                             \tag{6}
~~~

Start with $3\cdot2^{\lfloor\log_2(Y/3)\rfloor}$ and multiply by $9/8$ until reaching $Y$. At most six steps suffice since $(9/8)^6>2$, so at least one factor of two remains.

## Taking an exact root before multiplying by powers of two and three

Factor $t=t_0 t_6$ with $t_0$ coprime to six and $t_6$ supported on two and three. Choose any integer $u$ coprime to six with

~~~math
                 1\le u\le \frac{h}{4Y_0 H}.
~~~

Take $j=t_0u$, a primitive $`j`$th root $\rho$, and $F=K(\rho,i,\zeta_3)$ where $i^2=-1$ and $\zeta_3$ has order three. Then $D=[F:K]\le4u$ since $\rho^u\in K$. Choose the largest positive integer $b$ coprime to six for which

~~~math
                          v^b=\beta\rho,\qquad v\in F .               \tag{7}
~~~

Such a maximum exists. All the possible $v$ are units of bounded degree and bounded absolute logarithmic height, hence form a finite set by the coefficient bounds for their minimal polynomials. Their positive heights are $H/(bd)$. The equality in (7) is exact, which will let us distinguish $\rho$ after subsequent power substitutions.

Let $\omega$ generate the group of roots of unity in $F$ of order supported on two and three. Take $k$ from (6) at $Y=hb/(DH)\ge Y_0$ and put

~~~math
       \gamma=\omega v^k,\qquad
       \gamma^b=\omega^b\beta^k\rho^k.                               \tag{8}
~~~

We fix $v,k$ before varying the choice of generator $\omega$. Here $\mathbb Q(\gamma)=F$. Indeed raising (8) to kill the roots of unity shows that $\mathbb Q(\gamma)$ contains $K$. It then contains $\omega^b\rho^k$ and therefore both factors by coprimality of their orders. Each generates the same cyclic group as its original root of unity. Thus $\mathbb Q(\gamma)$ contains $\rho,i,\zeta_3$. We obtain $H_\gamma=DkH/b$, proving (5).

For every prime $q$, the element $\gamma$ is not a $`q`$th power in $F$. If $q=2,3$, this follows since $q\mid k$ and $\omega$ has no $`q`$th root in $F$. If $q>3$, then $\omega$ is a $`q`$th power there, so a $`q`$th root of $\gamma$ would give one of $v$ by Bézout and $q\nmid k$. This would violate maximality in (7).

It follows that $T^l-\gamma$ is irreducible over $F$ for every $l\ge1$. For a prime exponent $q$, a root of degree less than $q$ would give a $`q`$th root in $F$ by taking its norm and using Bézout. After adjoining a root with that prime degree, its norm is $\pm\gamma$, which is still no prime power in $F$ because $-1$ is a square in $F$ and an odd power. So the new root is no prime power in the new field. Induct on the prime factors of $l$. Since $\gamma$ generates $F$, the minimal polynomial $P_\gamma$ has $P_\gamma(X^l)$ irreducible for all $l$.

Write $P_\gamma(X)=B(X^s)$ where $s$ is the gcd of the positive support exponents. Then $B$ has property 1 since a factorization of $B(X^l)$ would persist on substituting $X^s$. Also $J(B)=J(P_\gamma)$. Indeed $\gamma^s$ has minimal polynomial $B$, and the powers $1,\ldots,\gamma^{s-1}$ are a basis over $\mathbb Q(\gamma^s)$ by degrees. Agreement on words of length $sl$ is equivalent to independent agreements at $\gamma^s$ on the $s$ classes of positions, each of length $l$. This proves property 2.

Finally $\deg B\le dD\ll D_0$ and $\ln M(B)=H_\gamma$ by substitution. The [embedding bound](two-limiting-profiles-for-the-forced-first-power.md#information-at-the-first-position) bounds the log support at length $l$ by $lH_\gamma+\deg B\ln(8(1+l))$. For $l=\lceil C D_0\ln(2D_0)\rceil$ this is less than $l\ln 2$ for a sufficiently large absolute constant $C$, proving property 3.

## Distinguishing the polynomials after removing the support gcd

For each $u$, choose $\varphi(t_0)$ primitive roots $\rho$ of order $t_0u$ whose $`u`$th powers run through all primitive $`t_0`$th roots. This is possible by surjectivity of reduction of unit groups modulo divisors, or by choosing the exponents with the Chinese remainder theorem. For each such $\rho$ let $T$ be the order of the subgroup generated by $\omega$. Choose $\varphi(t_6)$ generators $\omega$ whose powers of exponent $T/t_6$ run through all primitive $`t_6`$th roots. The two projected roots of orders $t_0,t_6$ belong to $K$.

Suppose two choices give the same $B$. Use subscripts 1 and 2 on the data. Choose a root $z$ with $B(z^{s_1s_2})=0$. There are embeddings $\sigma_1,\sigma_2$ sending $\gamma_1$ to $z^{s_2}$ and $\gamma_2$ to $z^{s_1}$. By (8) the absolute logarithmic heights of the two images are $k_i H/(b_i d)$. Hence

~~~math
                        s_2 b_1 k_2=s_1 b_2 k_1 .
~~~

Raise the two instances of (8) after embedding to powers $k_2,k_1$ respectively. Their left sides are now equal, so

~~~math
    \sigma_1(\omega_1^{b_1 k_2})\,
               \sigma_1(\beta\rho_1)^{k_1 k_2}
       =\sigma_2(\omega_2^{b_2 k_1})\,
               \sigma_2(\beta\rho_2)^{k_1 k_2}.                      \tag{9}
~~~

The two images of $\beta$ differ by a root of unity and therefore coincide. The embeddings agree on $K$. Separate the parts of order coprime to six in (9). Since $k_1k_2$ is supported on two and three, we obtain $\sigma_1(\rho_1)=\sigma_2(\rho_2)$. In particular $u_1=u_2$ by the orders. The chosen $`u`$th powers in $K$ distinguish the roots, so the choices of $\rho$ are the same.

Now $b,k,v,F$ are the same on both sides. The height equality gives $s_1=s_2$. The two embeddings therefore agree on the value of $\gamma$ in the sense that $\sigma_1(\gamma_1)=\sigma_2(\gamma_2)$. The ratio of their images of $v$ has order dividing $b$ by (7). This is coprime to the order of either image of $\omega$, so $\sigma_1(\omega_1)=\sigma_2(\omega_2)$. Taking powers of exponent $T/t_6$ gives equality of the chosen generators by the same argument in $K$.

Thus there are $\varphi(t_0)\varphi(t_6)=\varphi(t)$ different polynomials for each $u$, and no repetitions across $u$. The number of available $u$ is $\gg 1/(LH)$ for sufficiently small $LH$. This proves (3).

## All the contributions at once

For any $B$ in (3), the least signed degree for $B(X^l)$ is exactly $l a(B)$ by the residue-class argument in the [first-collision proof](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#first-collisions-and-the-abel-transform). Also $J(B(X^l))=J(B)$. Whenever $a(B)\mid m!$, use $l=m!/a(B)$. The polynomials so obtained are distinct since removing the support gcd recovers $B$. Each contributes one to formula (9) there for $U_L(1+m!)$. Property 3 now proves (4).

If uniform growth fails, there exist nontorsion units of log measure arbitrarily close to zero by the [all-prime inverse estimate](../2026-12-18/counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability). One can impose the condition on conjugate quotients without increasing the log measure. Group conjugates by having a root-of-unity quotient and take the product in each group. The groups have the same size by conjugacy, so two distinct products cannot have a root-of-unity quotient. The products form one orbit of algebraic units and preserve the log measure because the moduli are equal within each group. This is the [relative norm construction](../2026-12-13/how-powers-and-squarefree-twists-amplify-the-count-of-weighted-failures.md#a-different-failing-polynomial-for-every-pair-of-indices).

Fix $L$ and any desired lower bound. First take $H$ small enough that (3) exceeds the bound by at least one. Then keep that unit fixed. All sufficiently large $m$ satisfy (4) for it, proving (1). Equivalently, under failure there are infinitely many distinct polynomials of support gcd one with every substitution irreducible and with $0.6<LJ/\ln2<0.9$. The converse statement under uniform growth follows from the upper bound on $T_L(r)$ in the [one-band theorem](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#a-finite-inequality-in-prime-cycles).
