# A ramification-independent factor budget for the squarefree-order test

Let $\alpha$ be a fixed algebraic unit of infinite multiplicative order. Write $\Omega(m)$ for the number of prime factors with multiplicity and $P^-(m)$ for the least prime factor, with $P^-(1)=\infty$. The squarefree-order reduction uses degree-one reductions $y$ of $\alpha$ at primes $p$ for which $p-1=QM$, $(Q,M)=1$, and $y$ has order dividing $M$. The two quantities in the finite test are $\Omega(p-1)$ and $P^-(M)$. Both admit a bound depending only on the degree of $\alpha$ when its logarithmic measure is bounded. For the positive reciprocal unit of degree ten in the finite example, the same integer **seven** controls both quantities. [Exact squarefree-order reduction and finite example](testing-one-exact-squarefree-order-with-no-small-prime-factors.md)

## A sieve over a smaller field

Fix an even positive integer $Q$, a root $\beta^Q=\alpha$, and a number field $E$ such that $L=E(\beta)$ is abelian over $E$. Write $e=[E:\mathbb Q]$ and $D=\max(2,e-2)$. Let $S$ consist of the prime factors of $Q$ and all rational primes ramified in $L$. Suppose there is an element $`b\in\mathop{\mathrm{Gal}}(\mathbb Q^{\mathrm{ab}}/\mathbb Q)=\widehat{\mathbb Z}^{\times}`$ fixing $L\cap\mathbb Q^{\mathrm{ab}}$ pointwise and satisfying $v_\ell(b_\ell-1)=v_\ell(Q)$ for $\ell\in S$.

Put $K_0=\Omega(Q)+2D$. There exist $c,h>0$ such that, for every sufficiently large $X$, at least $cX/(\ln X)^2$ rational primes $X<p\le2X$ admit a degree-one reduction $y$ of $\alpha$ satisfying
```math
 p-1=QM,\qquad (Q,M)=1,\qquad M\text{ squarefree},\qquad
 \Omega(p-1)\le K_0,\qquad P^-(M)>p^{1/K_0},
```
with $`R=\mathop{\mathrm{ord}}_p(y)\mid M`$ and $R>p^{1/2+h}$. The constants and starting scale can depend on all the fixed data.

To prove this, choose $W$ supported on $S$ with each $v_\ell(W)\ge v_\ell(Q)+1$. Since $b$ fixes the intersection, its restriction to $\mathbb Q(\mu_W)$ extends to an automorphism $g$ of $L(\mu_W)$ fixing $L$. The extension $L(\mu_W)/E$ is abelian. Apply Murty and Petersen's Theorem 0.2 to the singleton class of $g$, counting prime ideals of $E$ by absolute norm. For every squarefree $t$ coprime to $W$, the field $L(\mu_W)$ is disjoint from $\mathbb Q(\mu_t)$ over $\mathbb Q$. Their finite ramification sets are disjoint, and $\mathbb Q$ has no nontrivial extension unramified at every finite prime. Thus the additional condition $N\mathfrak p\equiv1\bmod t$ has relative density $1/\varphi(t)$. The sum of absolute progression remainders up to $X^\theta$ is $O_A(X/(\ln X)^A)$ for every fixed $\theta<1/D$. The fixed field of the abelian subgroup in that theorem is $E$ itself. [Murty and Petersen, Theorem 0.2](https://www.math.fsu.edu/~aluffi/archive/paper443.pdf#page=2)

Choose
```math
  \frac{1}{2D+1}<\gamma<\frac{1}{2D},\qquad 2\gamma<\theta<1/D.
```
Sift $N\mathfrak p-1$ by the primes $\ell\le X^\gamma$ outside $S$. The local density $1/(\ell-1)$ gives a dimension-one sieve product of order $1/\ln X$ by Mertens' theorem. The lower linear sieve has a positive main term because $\theta/\gamma>2$. It leaves $\gg X/(\ln X)^2$ prime ideals in the dyad. The ideals of residue degree at least two contribute $O_E(\sqrt X)$, and each rational prime occurs with multiplicity at most $e$. At a remaining degree-one prime the condition on $g$ gives a reduction of $\beta$ into $\mathbb F_p$ and imposes $p\equiv b\bmod W$. Thus $v_\ell(p-1)=v_\ell(Q)$ for $\ell\in S$. Every prime factor of $M$ exceeds $X^\gamma$. Since $(2D+1)\gamma>1$ and $M\le2X/Q$, $\Omega(M)\le 2D$. Also $K_0\ge2D+1$, so $X^\gamma>p^{1/K_0}$ eventually. [Linear sieve bounds and the lower sifting function](https://terrytao.wordpress.com/tag/linear-sieve/)

The number of candidate integers $p-1$ divisible by the square of a prime greater than $X^\gamma$ is $O(X^{1-\gamma}+\sqrt X)$. The norm product of $\alpha^i-1$ for $1\le i\le\sqrt X/\ln X$ discards $O_\alpha(X/(\ln X)^3)$ primes with a reduction of such small order. For the remaining orders up to $(2X)^{1/2+h}$, the two-linear-form upper sieve in the exact-order reduction bounds the number of primes with a divisor of $M$ in this middle range by $O_{Q,\gamma}((h+\ln\ln X/\ln X)X/(\ln X)^2)$. Choose $h>0$ sufficiently small compared with the prime-counting lower constant. Since $y$ is a $Q$-th power, $R\mid M$. This proves the claim. The block bounds for all inverse powers $y^{1/j}$ within $\langle y\rangle$ and the independent coefficient box apply to these very primes. [Middle-divisor estimate and inverse powers](testing-one-exact-squarefree-order-with-no-small-prime-factors.md#sieving-the-shifted-primes)

## Positive-density primes with a prescribed set of inverse indices

Suppose a strict finite failure at density $\delta$ supplies the unit $\alpha$ as in the block transfer. Fix $0<\varepsilon<1$. There are $c,h,\lambda>0$ such that every sufficiently large dyad $(X,2X]$ contains at least $\lambda X/\ln X$ primes where $p-1=QM$, $(Q,M)=1$, $M$ is squarefree, and one reduction $y$ has order $R\mid M$ greater than $p^{1/2+h}$. At every integer $j\le ca$ coprime to $R$ the unique $z_j\in\langle y\rangle$ with $z_j^j=y$ satisfies $B_a(z_j)<\delta a$. At least $(1-\varepsilon)J$ indices work **simultaneously for every** integer $1\le J\le ca$ in the initial segment $[1,J]$.

One may also prescribe sets of primes $\mathcal P(a)\subset[2,ca]$ with $\sum_{q\in\mathcal P(a)}1/q\le C$ for a fixed $C$. All indices $j\in\mathcal P(a)$ work at the same prime $p$, with $\lambda,h$ allowed to depend on $C$. For instance this includes **every prime index** in $[L(a)^v,L(a)]$ for any fixed $0<v<1$ and any prescribed $L(a)\to\infty$ with $L(a)=o(a)$, by Mertens' theorem. A set of rational primes of relative density zero can be deleted from this test.

For the count, retain the fixed fields, modulus and Frobenius element of the first section. For fixed $T>\max S$, preclude $q\mid M$ at all primes $q\le T$ and all $q\in\mathcal P(a)$. The primes of $S$ already have the required valuations. Perform exact inclusion–exclusion over the other primes in this union. Their product is at most $\exp(O(T+a))=(\ln X)^{O(1)}$ by the elementary prime number bound. Every squarefree divisor occurs once, so the sum of all absolute errors is $O_A(X/(\ln X)^A)$ by the progression estimate above. A dyad meets at most two different widths $a$. Apply the estimate to each piece using its uniformity in the interval endpoint. The main term contains the product of $1-1/(q-1)$ over these primes. It is $\gg_{S,C}1/\ln T$ by Mertens' theorem and the bounded reciprocal sum. After passing to distinct rational primes, the preliminary dyadic count is at least $c_0X/((\ln T)\ln X)$, with $c_0>0$ independent of $T$.

Write $`s_T(p)=\sum_{q>T,\,q\mid p-1}1/q`$, summing over primes. Among all dyadic primes, those for which $s_T(p)>\varepsilon$ or $q^2\mid p-1$ for some prime $q>T$ number
```math
       O\left(\frac{X}{\varepsilon T\ln X}\right)+o(X/\ln X).
```
For $T<q\le\sqrt X$, Brun–Titchmarsh bounds the sum of $s_T$ over $p$ by $O((X/\ln X)\sum_{q>T}1/(q(q-1)))$. The larger $q$ contribute $O(X^{-1/2})$ per prime. Apply Markov's inequality. For repeated factors use Brun–Titchmarsh with modulus $q^2$ through $q\le X^{1/4}$ and count all integer multiples of $q^2$ for larger $q$, at cost $O(X^{3/4}+\sqrt X)$. Choose $T$ large enough that the displayed loss consumes less than one quarter of the lower bound. [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

The norm product removes $o(X/\ln X)$ primes with a reduction of order at most $Y=\sqrt X/\ln X$. For $Z=(2X)^{1/2+h}$ and fixed $0<h<1/8$, Ford's Theorems 1(v) and 6 give the proportion of dyadic primes for which $p-1$ has a divisor in $(Y,Z]$ as
```math
 O\left(\frac{u^\kappa}{(\ln(2/u))^{3/2}}\right),\qquad
 u=\frac{\ln(Z/Y)}{\ln Y}\longrightarrow 2h,\qquad
 \kappa=1-\frac{1+\ln\ln 2}{\ln 2}>0.
```
Indeed $Y\le\sqrt{2X}$ and $2Y\le Z\le Y^2$ eventually. Choose $h>0$ after $T$ to leave a positive lower proportion. For every surviving prime, $\sum_{q\mid R}1/q\le s_T(p)\le\varepsilon$. Counting multiples of the divisors $q\mid R$ in each $[1,J]$ proves the simultaneous prefix bound. All $q\in\mathcal P(a)$ were separately excluded from $M$, and the finite block transfers at each invertible index. [Ford, Theorems 1(v) and 6](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf)

The coefficient-box conclusion is available on a positive proportion as well. For any prescribed $\eta>0$, the smooth-index construction supplies $\gg_\eta U$ eligible indices in $(U/2,U]$, with $U=\lfloor ca\rfloor$, before imposing coprimality to $R$. Choose the reciprocal-sum tolerance smaller than half this lower proportion and at most $\varepsilon$. At most that tolerance times $U$ indices are lost. The least common multiple of the retained indices is coprime to $R$ and divides the least common multiple in the original proof, so its resultant estimates give the same box with coefficient bound $\lfloor p^{\exp(-a^\eta)}\rfloor$. [Smooth indices and the coefficient box](testing-one-exact-squarefree-order-with-no-small-prime-factors.md#additive-independence-among-the-inverse-powers)

For any fixed $K$, primes with $\Omega(p-1)\le K$ have relative density zero. For finitely many odd primes $q\le T$, the divisibility indicators $q\mid p-1$ are independent in the limiting prime distribution by the prime number theorem in fixed progressions and the Chinese remainder theorem. Their sum has mean $\sum_{2<q\le T}1/(q-1)\to\infty$ and variance at most the mean. Chebyshev's inequality followed by $T\to\infty$ gives the assertion. The bounded-factor estimate therefore concerns a thinner family of primes.

## Choosing the fixed factor independently of the ramified primes

Let $F=\mathbb Q(\alpha)$ and $d=[F:\mathbb Q]$. Write $w=|\mu(F)|$ for the number of roots of unity in $F$, and write the class of $\alpha$ in the free abelian group $\mathcal O_F^\times/\mu(F)$ as $u$ times a primitive element, $u\ge1$. Put $d_{\rm ab}=[F\cap\mathbb Q^{\rm ab}:\mathbb Q]$.

Suppose an $m$-th root $\lambda$ of $\alpha$ lies in $F_\infty=F\mathbb Q^{\mathrm{ab}}$. For each $`\sigma\in\mathop{\mathrm{Gal}}(F_\infty/F)`$ put $\xi_\sigma=\sigma(\lambda)/\lambda\in\mu_m$, and let $\chi_\sigma$ represent its cyclotomic character modulo $m$. This Galois group is abelian, so
```math
 \xi_\tau^{\chi_\sigma-1}=\xi_\sigma^{\chi_\tau-1}.
```
Consequently $\lambda^{\chi_\sigma-1}/\xi_\sigma$ is fixed by every $\tau$. Taking its $m$-th power gives $\alpha^{\chi_\sigma-1}\in F^{\times m}$. The greatest common divisor of $m$ and all $\chi_\sigma-1$ equals $|\mu_m(F)|=\gcd(m,w)$, by counting the common fixed points in $\mu_m$. Bézout's identity gives $\alpha^{\gcd(m,w)}\in F^{\times m}$. Any such $m$-th root is a unit. Its class in the free unit group gives
```math
                 m\mid u\gcd(m,w),\qquad m\mid uw .
```

Choose compatible radicals of $\alpha$ and roots of unity. Their Galois action over $F$ has closed image $H$ in $G=\widehat{\mathbb Z}\rtimes\widehat{\mathbb Z}^{\times}$, with translation coordinate zero meaning that all chosen radicals are fixed. The cyclotomic projection has index $d_{\rm ab}$. Its kernel in $H$ is a closed subgroup $T$ of the additive $\widehat{\mathbb Z}$. We have $T\subset m\widehat{\mathbb Z}$ precisely when the $m$-th radical lies in $F_\infty$. Each such $m$ divides $uw$ by the preceding calculation. A closed additive subgroup of $\widehat{\mathbb Z}$ is an ideal by continuity of integer multiplication. Its index is the least common multiple, as a supernatural number, of the integers $m$ just described. Thus $[\widehat{\mathbb Z}:T]\mid uw$ and $[G:H]\le d_{\rm ab}uw$.

The subgroup $`V=\{b:(0,b)\in H\}`$ has index $J$ in $\widehat{\mathbb Z}^{\times}$ at most $[G:H]$, by the injection of coset spaces. In particular every $J$-th power of a profinite unit belongs to $V$. Define
```math
 Q_j=2^{v(j)}
 \prod_{\substack{\ell\ {\rm odd\ prime}\\\ell-1\mid j}}
    \ell^{1+v_\ell(j)},\qquad
 v(j)=\begin{cases}1&j\ {\rm odd},\\2+v_2(j)&j\ {\rm even}.\end{cases}
```
There is a $J$-th power $b\in\widehat{\mathbb Z}^{\times}$ with $v_\ell(b_\ell-1)=v_\ell(Q_J)$ **at every prime**. For odd $\ell$, take the $J$-th power of a unit generating $(\mathbb Z/\ell^2\mathbb Z)^\times$. If $\ell-1\nmid J$ the valuation is zero. Otherwise the valuation is $1+v_\ell(J)$ by lifting the exponent. At two take $(-1)^J$ for odd $J$ and $5^J$ for even $J$. These choices for the separate components give one profinite $J$-th power. Its lift with translation zero fixes the chosen $Q_J$-th root $\beta$ of $\alpha$. Thus the sieve lemma applies with $Q=Q_J$ and $L=E=\mathbb Q(\beta)$, of degree at most $dQ_J$.

In particular one can take the budget
```math
 K(d,u,w,d_{\rm ab})=
 \max_{1\le j\le d_{\rm ab}uw}
 \left(\Omega(Q_j)+2\max(2,dQ_j-2)\right).
```
It is independent of the discriminant and of the number of ramified primes. If $H_\alpha=\ln M(\alpha)$ is bounded, the budget can be chosen to depend only on $d$ and that bound. Indeed $\alpha=\xi\epsilon^u$ with $\epsilon$ primitive modulo torsion and $\xi\in\mu(F)$. Thus $H_\alpha=d u h(\epsilon)>2u/(\ln(3d))^3$ by Voutier's Corollary 2. Also $d_{\rm ab}\le d$ and $w\le2d^2$, using $\varphi(w)\le d$ and $w\le2\varphi(w)^2$. For example, for $H_\alpha\le1$ it therefore suffices to maximize over $j\le d^3(\ln(3d))^3$ in the display. The signed block extraction at any threshold $\delta<1/12$ supplies $H_\alpha\le 12(\ln2)\delta<1$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Unit extraction and its height bound](the-polynomial-of-all-failing-weighted-power-masks.md)

## The reciprocal real case and the degree-ten example

If $\alpha$ has a positive real embedding and $\alpha^{-1}$ is a conjugate, take that embedding, set $E=\mathbb Q(\alpha+\alpha^{-1})$, take the positive $\beta=\sqrt\alpha$ and use $Q=2$. Then $[E:\mathbb Q]=d/2$. The polynomial
```math
        T^4-(\alpha+\alpha^{-1})T^2+1
```
splits over $L=E(\beta)$, with roots $\beta,-\beta,\beta^{-1},-\beta^{-1}$. Each automorphism acts on $\beta$ by sign and inversion. These operations commute, so $L/E$ is abelian. Because $L\subset\mathbb R$ in this embedding, complex conjugation fixes $L$ and induces $b=-1$ on the cyclotomic field. This has $v_2(b-1)=1$ and $v_\ell(b-1)=0$ at every odd prime. The sieve gives
```math
       K_0=1+2\max(2,d/2-2)=\max(5,d-3).
```

In particular, for the degree-ten unit $\rho=1.17628081825\ldots$ and $\delta=0.400424$, every sufficiently large dyad contains $\gg X/(\ln X)^2$ primes $p$ for which $(p-1)/2$ is squarefree with at most six prime factors, each exceeding $p^{1/7}$. At one exact order $R>p^{1/2+h}$ the same inverse powers indexed by $1\le j\le ca$ satisfy $\lceil19a/48\rceil\le B_a(y^{1/j})<0.400424a$, with a fixed $c>0$ and $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$. [Certified lower bound and the block upper bound](testing-one-exact-squarefree-order-with-no-small-prime-factors.md#a-numerical-threshold-where-the-configuration-occurs)

The degree dependence in the general finite test remains. If $\mu_t\subset\mathbb Q(\alpha)$, every degree-one prime reduction away from $t$ forces $t\mid p-1$. Thus a transfer that retains the same unit can incur the lower bound $\Omega(t)$ even before sieving. This condition concerns the individual source. Proving a fixed absolute budget for the uniform problem still allows a choice of a different source.
