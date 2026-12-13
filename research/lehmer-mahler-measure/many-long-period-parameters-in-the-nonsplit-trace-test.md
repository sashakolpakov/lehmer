# Many long-period parameters in the nonsplit trace test

At an odd prime $`p`$, take $`z\in\mathbb F_p`$ with $`z^2-4`$ a nonsquare. Start $`C_0=2,C_1=z`$ and set $`C_{j+2}=zC_{j+1}-C_j`$. Write $`r(z)`$ for the first positive index with $`C_j=2`$, and $`T_n(z)`$ for the set of subset sums of $`C_1,\ldots,C_n`$. Let $`\eta(p)\ge0`$ be any fixed function tending to zero along the primes. Put $`n=\lceil c\log p\rceil`$ and
```math
 B_p(c,\epsilon,\eta)=
 \#\left\{z:\ z^2-4\text{ is a nonsquare},\quad
       r(z)>p^{1/2+\eta(p)},\quad |T_n(z)|\le p^\epsilon\right\}.
```
**If Lehmer's conjecture fails**, then for every fixed $`c,\epsilon,L>0`$ a positive proportion of primes in every sufficiently large interval $`(X,2X]`$ satisfy $`B_p(c,\epsilon,\eta)>L\log p`$. The proportion may depend on the fixed parameters. Under Lehmer, for each fixed $`c>0`$ there is an $`\epsilon>0`$ for which $`B_p(c,\epsilon,\eta)=0`$ at all sufficiently large primes. Thus even allowing a fixed multiple of $`\log p`$ exceptions on a density-one set of primes gives an equivalent criterion. [Every-prime nonsplit trace test](testing-lehmer-on-the-nonsplit-norm-one-tori.md)

The construction proves an unconditional version for each fixed reciprocal nontorsion algebraic unit $`\alpha`$. Write $`S_m(\alpha)`$ for the subset sums of $`1,\alpha,\ldots,\alpha^{m-1}`$ and $`h(\alpha)=\lim_m m^{-1}\log |S_m(\alpha)|`$. Whenever $`\epsilon>c h(\alpha)`$, the same positive-proportion conclusion holds for every fixed $`L>0`$. For example the degree-ten Lehmer Salem unit $`\lambda`$ gives this conclusion when $`\epsilon>c\log\lambda`$, since the native support rate is at most logarithmic Mahler measure. If Lehmer fails there are reciprocal units with $`h(\alpha)`$ arbitrarily small, by the native growth bound and Smyth's lower bound for nonreciprocal units. [Native growth comparison](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

## Reductions admitting many roots in the norm-one group

Fix $`\alpha,c,\epsilon`$ as above. Choose $`h'>h(\alpha)`$ with $`ch'<\epsilon`$ and $`m_0`$ such that $`|S_m(\alpha)|\le e^{mh'}`$ for every $`m\ge m_0`$. Set $`B=\lfloor a\log X\rfloor`$, where $`0<a<c/(m_0+1)`$ is fixed. Suppose that $`x`$ is a reduction of $`\alpha`$ in the group $`\{v\in\mathbb F_{p^2}^\times:v^{p+1}=1\}`$ for $`X<p\le2X`$. If $`y`$ belongs to this group and $`y^b=x`$ for some $`1\le b\le B`$, splitting the first $`n`$ exponents into their $`b`$ residue classes gives
```math
 |S_n(y)|\le\prod_{j=0}^{b-1}|S_{m_j}(\alpha)|\le e^{nh'},
 \qquad m_j=\#\{0\le i\lt n:i\equiv j\bmod b\}.
```
Indeed $`m_j\ge m_0`$ for large $`X`$. For $`z=y+y^{-1}`$, the trace of $`yS_n(y)`$ onto $`\mathbb F_p`$ is exactly $`T_n(z)`$. Hence $`|T_n(z)|\le e^{nh'}<p^\epsilon`$. If $`\mathop{\mathrm{ord}}(x)>2B`$, different solutions at different denominators give different $`z`$. An equality would identify two $`y`$'s directly or after inversion, forcing the order of $`x`$ to divide $`|b-b'|`$ or $`b+b'`$. Within one denominator inversion could identify two distinct roots only if $`x=x^{-1}`$.

Let $`K`$ be the normal closure of $`\mathbb Q(\alpha)`$. Form a squarefree integer $`M`$ from arbitrarily many odd primes $`\ell`$ unramified in $`K`$ such that $`\alpha`$ is not an $`\ell`$th power in $`K`$. Only finitely many primes are excluded, since $`\alpha`$ is a nonzero vector in the free part of the unit group modulo torsion. The fields $`K`$ and $`\mathbb Q(\mu_M)`$ are disjoint because their intersection is unramified at every finite prime and hence equals $`\mathbb Q`$ by Minkowski's discriminant bound.

Put $`A=K(\mu_M)`$. For $`\ell\mid M`$, a root of $`X^\ell-\alpha`$ has degree $`\ell`$ over $`K`$ by the prime-degree binomial criterion. Such a root cannot lie in the abelian extension $`A/K`$ because the field it generates would be normal, so it would contain all the roots and their quotients $`\mu_\ell`$. But $`[K(\mu_\ell):K]=\ell-1`$ cannot divide $`\ell`$. Thus $`\alpha`$ is not an $`\ell`$th power in $`A`$ for any $`\ell\mid M`$. For $`\beta^M=\alpha`$, the Galois group of $`A(\beta)/A`$ acts by a subgroup of the $`M`$ possible root-of-unity multipliers. If its order were $`s<M`$, then $`\beta^s\in A`$ and $`\alpha`$ would be an $`\ell`$th power in $`A`$ for some $`\ell\mid M/s`$. The full group of multipliers is therefore available.

Choose an automorphism of $`K`$ taking $`\alpha`$ to $`\alpha^{-1}`$. By disjointness it extends to $`A`$ acting by inversion on $`\mu_M`$. Extend it to $`A(\beta)`$ and correct its action by a root-of-unity multiplier so that $`\beta\mapsto\beta^{-1}`$. In the normal closure $`D`$ of $`A(\beta)`$ over $`\mathbb Q`$, choose a lift of this automorphism. Its Frobenius conjugacy class supplies a fixed positive proportion of primes in every large dyadic interval. Above each such prime take a place with this specific Frobenius. Its reductions of both $`\mu_M`$ and $`\beta`$ belong to the norm-one group, and $`M\mid p+1`$. The only possible rational ramification in $`D`$ lies over $`M\mathop{\mathrm{disc}}K`$, since $`\alpha`$ and all its conjugates are units and the discriminants of their radical polynomials are units away from $`M`$. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

## Counting distinct trace parameters

Let $`W`$ be the product of the distinct primes dividing $`M\mathop{\mathrm{disc}}K`$. On the chosen Frobenius class take $`d\mid M`$ and $`1\le u\le B/d`$ with $`\gcd(u,W(p+1))=1`$. The reduction of $`\beta^{M/d}`$ is a $`d`$th root of $`x`$. Multiplying by $`\mu_d`$ gives $`d`$ such roots in the norm-one group, and raising to $`u`$ is an automorphism of that group. Thus $`y^{du}=x`$ has at least $`d`$ solutions. The denominator $`b=du`$ determines $`d=\gcd(b,M)`$. Write
```math
 A_p=\sum_{d\mid M}d\,\#\{1\le u\le B/d:\gcd(u,W(p+1))=1\}.
```
It suffices to show that the average of $`A_p`$ over this Frobenius class is at least an absolute constant times $`B\tau(M)\varphi(W)/W`$ for large $`X`$, where $`\tau(M)`$ is the divisor count.

First fix $`Z`$ and impose only coprimality with $`W`$ and with primes $`\ell\le Z`$ outside $`W`$ that divide $`p+1`$. The cyclotomic field of the product of all primes $`\ell\le Z,\ \ell\nmid W`$ is disjoint from $`D`$, again by disjoint ramification. Thus the reduced classes of $`p`$ at these primes are jointly uniform even conditional on the chosen Frobenius class. For $`u\le B/d`$ the frequencies of the residue classes modulo this fixed product times $`W`$ tend to uniformity. Consequently the limiting mean fraction of surviving $`u`$ is
```math
 \frac{\varphi(W)}{W}
 \prod_{\substack{\ell\le Z\\ \ell\nmid W}}
       \left(1-\frac{1}{\ell(\ell-1)}\right)
 \ \ge\ c_0\frac{\varphi(W)}{W},
```
where the product is over primes and $`c_0>0`$ is absolute. Each forbidden joint event requires both $`u=0`$ and $`p=-1`$ modulo that prime.

The uncounted exclusions cost at most $`\sum_{\ell\mid p+1,\ Z<\ell\le B}1/\ell`$ summed over primes, as a proportion of $`u`$, since the interval starts at one. Its mean over all dyadic primes is $`O(1/Z)`$. Indeed, for $`\ell\le B=O_{c,\alpha}(\log X)`$, Brun–Titchmarsh bounds the proportion with $`p=-1\bmod\ell`$ by $`O(1/(\ell-1))`$. Divide by the fixed positive Frobenius density to bound the conditional mean, then choose $`Z`$ sufficiently large for the already fixed $`M,D`$. This proves the asserted mean bound with constant $`c_0/2`$ for large $`X`$, after decreasing $`c_0`$ if necessary. Since $`A_p\le B\tau(M)`$, a fixed positive proportion of this class attain at least half the lower bound. [Montgomery and Vaughan, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)

Now $`\varphi(W)/W`$ is a fixed factor depending on $`K`$ times $`\varphi(M)/M`$, and $`\tau(M)\varphi(M)/M=\prod_{\ell\mid M}2(1-1/\ell)`$ is unbounded as the number of chosen primes increases. After fixing $`\alpha,a,L`$, choose $`M`$ so the resulting lower bound exceeds $`L\log(2X)`$. This choice fixes the Frobenius class and precedes the choice of $`Z`$ and the limit in $`X`$.

## Keeping periods above the square root

Write $`Y=\sqrt X/\log X`$. At most $`o(X/\log X)`$ dyadic primes have a reduction of $`\alpha`$ of order at most $`Y`$. Such a prime divides a nonzero norm of $`\alpha^j-1`$ for some $`1\le j\le Y`$. The sum of the log absolute norms is $`O_\alpha(Y^2)`$, whereas each dyadic prime costs at least $`\log X`$.

Set $`Z_X=(2X)^{1/2+\sup_{X<p\le2X}\eta(p)}`$. Ford's shifted-prime divisor bound implies that only $`o(X/\log X)`$ dyadic primes have a divisor of $`p+1`$ in $`(Y,Z_X]`$. Indeed his Theorem 6 bounds their number by $`O(H(2X+1,Y,Z_X)/\log X)`$, where $`H(t,y,z)`$ counts integers at most $`t`$ having a divisor in $`(y,z]`$. Here $`2Y\le Z_X\le Y^2`$ eventually and $`u=\log(Z_X/Y)/\log Y\to0`$. Theorem 1(v) then bounds $`H(2X+1,Y,Z_X)/X`$ by $`O(u^{\delta_0}(\log(2/u))^{-3/2})=o(1)`$ with Ford's absolute $`\delta_0>0`$. [Ford, Theorem 1(v)](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=5) · [Theorem 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12)

On the remaining primes the norm-one order of $`x`$ divides $`p+1`$ and exceeds $`Z_X`$. Every selected $`y`$ has order at least that of $`x=y^{du}`$. In particular all these $`y`$ have degree two, and inversion identifies none of the distinct solutions counted above. Their traces have nonsquare discriminant and first return $`r(y+y^{-1})=\mathop{\mathrm{ord}}(y)>p^{1/2+\eta(p)}`$. The discarded sets have density zero in the dyad, so the previously obtained positive proportion survives.

For each fixed choice of $`\alpha,c,\epsilon,L`$ in the unconditional statement there is also a **fixed** $`\eta_0>0`$ for which the same positive-proportion conclusion holds with $`r(z)>p^{1/2+\eta_0}`$. To see this, let $`\kappa>0`$ be the lower dyadic proportion obtained from $`A_p`$ before any order exclusions. It is independent of the order threshold. For $`0<h<1/4`$ fixed, take $`Z_X=(2X)^{1/2+h}`$. Then $`u\to2h`$ as $`X\to\infty`$. By the same two estimates of Ford, the upper limit of the excluded dyadic proportion is $`O((2h)^{\delta_0}(\log(1/h))^{-3/2})`$, with an absolute implied constant. Choose $`h=\eta_0`$ so this is less than $`\kappa/2`$. The lower-order norm exclusion still has density zero. Under failure of Lehmer this supplies a fixed gain after selecting the source for the given parameters.
