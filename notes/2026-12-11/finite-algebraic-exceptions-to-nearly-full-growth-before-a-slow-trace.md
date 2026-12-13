# Only finitely many algebraic exceptions can precede a slow trace

Write $C_0=2$, $C_1=T$, $C_{m+1}=TC_m-C_{m-1}$. Call $y$ a signed-word root if it is nonzero and two distinct binary polynomials have the same value at $y$. Fix any $B\ge1$. There are only finitely many such $y$ for which

```math
                 M(C_m(y))\le B \qquad\text{for some integer }m\ge2.
```

Here $M$ denotes multiplicative Mahler measure, including $M(0)=1$. The bound on $m$ in this statement is unrestricted. For $n=\lfloor\log_2p\rfloor$, it follows that on a density-one set of primes, **one transformed reading with at most $p^{1/500}$ distinct binary sums forces at least $p\exp(-O_A(\ln p/\ln\ln p))$ distinct sums at the original multiplier**. This holds simultaneously at all $x\ne0,\pm1$ and $2\le m\le n^A$ for each fixed $A>0$. We prove the stronger collision-probability version below. The proof bounds the algebraic exceptions in degree without enumerating the list.

## Fixed trace index

Every signed-word root is an algebraic unit with conjugates in the annulus $`J=\{u:1/2\le|u|\le2\}`$. This follows from a signed difference, after removing its lowest power, by comparing its extreme terms to the geometric tail in each direction. The argument for a fixed index needs only these two consequences.

Fix $f=C_m$. If infinitely many different units $y$ with conjugates in $J$ had $M(f(y))\le B$, their degrees would tend to infinity along a subsequence. Indeed the integer coefficients of their minimal polynomials are bounded at bounded degree. As $\deg f(y)\ge(\deg y)/m$, the absolute logarithmic Weil heights $h(f(y))=\ln M(f(y))/\deg f(y)$ tend to zero.

The equilibrium measure $\mu_f$ of $`E=\{u:|f(u)|\le1\}`$ assigns equal weight to the $m$ preimages (with multiplicity) of each point of the unit circle, averaged against normalized angular measure. Its logarithmic potential in the positive-log convention is

```math
 \int \ln|u-v|\,d\mu_f(v)
     =\frac1m\int_0^{2\pi}\ln|f(u)-e^{it}|\,\frac{dt}{2\pi}
     =\frac1m\ln^+|f(u)|.
```

The first equality uses monicity and the second uses Jensen's formula. In particular $E$ has capacity one and its Green function is the expression on the right. For algebraic integers $y$ the height relative to $E$ is therefore $h(f(y))/m$. Rumely's Theorem 1 implies that the uniform measures on the conjugates of $y$ converge weakly to $\mu_f$. Equivalently, a weak limit is supported on $E$ by the height bound, and the nonzero integer discriminants give logarithmic energy at least zero. The equilibrium measure is the unique probability on $E$ with that energy. [Rumely, *On Bilu's Equidistribution Theorem*, Theorem 1](https://people.math.harvard.edu/~demarco/Math295/Rumely_OnBilu.pdf) · [Pritsker, *Heights of polynomials over lemniscates*, Proposition 1.1](https://arxiv.org/abs/2101.06708)

The limit must be supported on $J$. It must also integrate $\ln|u|$ to zero, since $\ln|u|$ is continuous on this annulus and each unit has absolute norm one.

- For even $m$, $f(0)=\pm2$. The potential formula at zero gives $`\int\ln|v|\,d\mu_f(v)=(\ln2)/m>0`$.
- For odd $m\ge3$, put $v=2\sin(\pi/(6m))$. The identity $C_m(2\cos s)=2\cos(ms)$ gives $C_m(v)=\pm1$. This is a regular value because the critical values of $C_m$ are among $\pm2$, as follows by differentiating the cosine identity. Since $0<v\le2\sin(\pi/18)<1/2$, the inverse branch there puts positive $\mu_f$-mass strictly inside the inner circle of $J$.

Each case contradicts a necessary property of the limit, proving finiteness for fixed $m$. The same proof shows that $h(C_m(y))$ is bounded away from zero off a finite set of these units, since it used only $h(f(y))\to0$.

## Uniformity in the index

If $M(z)\le B$ for $z=C_m(y)$, every conjugate of $z$ has modulus at most $B$. Write each conjugate of $y$ as $u=w+w^{-1}$ with $|w|\ge1$. Then $|w|^m-|w|^{-m}\le B$ and hence

```math
 |\mathop{\mathrm{Im}}u|\le2\sinh\!\left(\frac{\mathop{\mathrm{arsinh}}(B/2)}m\right).
```

Take $m$ large enough in terms of $B$ that the last quantity is at most $3/100$. The integral element $y-y^{-1}$ then has every conjugate in $|\mathop{\mathrm{Re}}v|\le3/2$, $|\mathop{\mathrm{Im}}v|\le3/20$. On this rectangle $|v(v^2-1)(v^2-2)|<1$. Taking norms leaves only $v=0,\pm1$ or $v^2=2$. The last case distinguishes all binary words because its even and odd lanes are linearly independent over $\mathbb Q(\sqrt3)$ and each lane has a conjugate multiplier $2+\sqrt3>2$. The other cases give $y=\pm1,\pm\varphi,\pm\varphi^{-1}$, where $\varphi=(1+\sqrt5)/2$. Thus large indices contribute only these six roots. For $B\le2$, $m\ge60$ already suffices. [Thin-strip norm estimate and quartic calculation](when-two-separated-trace-indices-cannot-both-have-slow-binary-growth.md#a-bound-on-all-conjugates-at-the-earlier-index)

## An explicit degree bound at measure at most 38/25

Let $B=38/25$, $2\le m\le59$, $f=C_m$ and $d=[\mathbb Q(y):\mathbb Q]$. Every unit $y$ whose conjugates lie in $J$ and satisfy $M(f(y))\le B$ has **degree less than $`D_*=3\,000\,000`$**.

Write $\mu$ for the uniform conjugate measure of $y$, $\nu=\mu_f$ for the equilibrium measure above and $G=\ln^+|f|/m$. Take $L=2\cdot5^{m+1}$. The recurrence gives $|C_j(w)|\le2\cdot5^j$ on $|w|\le4$. Cauchy's estimate on a circle of radius one gives $|f'(w)|/m\le L$ on $|w|\le3$. Thus $G$ is $L$-Lipschitz there, since $z\mapsto\ln^+|z|$ is $1$-Lipschitz. Also $`\int G\,d\mu=h(f(y))/m\le(\ln B)/d`$.

Replace every atom of $\mu$ by uniform angular measure on the circle of radius $\epsilon=1/(dL)$ about that atom, obtaining $\mu_\epsilon$. In this paragraph take $`I(\sigma)=\iint-\ln|u-v|\,d\sigma(u)d\sigma(v)`$. For distinct centers the averaged logarithm of the distance is at least their log distance, by subharmonicity applied to the two circles in turn. The sum of the unsmoothed off-diagonal log distances is the log absolute discriminant, hence nonnegative. Each circle's self-energy is $\ln(1/\epsilon)$ by Jensen. Therefore $I(\mu_\epsilon)\le\ln(1/\epsilon)/d$. The potential of $\nu$ in this convention is $-G$ and $I(\nu)=0$. It follows that

```math
 0\le I(\mu_\epsilon-\nu)
 \le \frac{\ln d+\ln L+2\ln B+2}{d}=E_d .
```

For a compactly supported Lipschitz test $\psi$, Green's identity and Cauchy–Schwarz give

```math
 \left|\int\psi\,d(\mu-\nu)\right|
 \le \mathop{\mathrm{Lip}}(\psi)\epsilon+
 \sqrt{\left(\frac1{2\pi}\int_{\mathbb C}|\nabla\psi|^2\,dA\right)E_d}.
```

Indeed the zero-mass potential of $\mu_\epsilon-\nu$ has Dirichlet integral $2\pi I(\mu_\epsilon-\nu)$, while the smoothing moves each atom by $\epsilon$. [Pritsker, *Equidistribution of points via energy*, proof of Theorem 2.1](https://arxiv.org/pdf/1307.6076)

For even $m$ take $\psi(u)=\ln(\min(3,\max(1/2,|u|))/3)$. Its Lipschitz constant is $2$ and its Dirichlet integral divided by $2\pi$ is $\ln6$. The support of $\nu$ lies in $|u|<3$. Indeed, writing $u=w+w^{-1}$ with $|w|\ge1$, the condition $|f(u)|=1$ gives $|w|^m\le\varphi$ and $|u|\le\varphi+\varphi^{-1}=\sqrt5$. The test equals $\ln|u|-\ln3$ on $J$ and bounds this function from above on the support of $\nu$. The unit norm and the potential at zero therefore give $`\int\psi\,d(\nu-\mu)\ge(\ln2)/m`$.

For odd $m$ take $\psi(u)=(1/2-|u|)_+$. It vanishes on $J$, is $1$-Lipschitz and has Dirichlet integral divided by $2\pi$ equal to $1/8$. Every $|z|=1$ has an $f$-preimage

```math
 u=2\sin\!\left(\frac1m\arcsin\!\left((-1)^{(m-1)/2}z/2\right)\right).
```

The positive coefficients of the principal arcsine series bound its modulus at $|z/2|=1/2$ by $\pi/6$. Hence $|u|\le2\sinh(\pi/(6m))<9/25$. For the strict inequality use $\pi/18<7/40$ and $\sinh t\le t/(1-t^2/6)$ at this argument, by the factorial bounds on its series. The balanced pullback gives $`\int\psi\,d\nu\ge7/(50m)`$.

For $`d\ge D_*`$, $E_d$ decreases with $d$ and is less than $`1/25\,000`$. At $`D_*`$ the numerator is below $120$ using $`\ln D_*<15`$, $\ln(2\cdot5^{60})<98$ and $2\ln(38/25)+2<3$. For example $e>19/7$ by summing through $1/5!$, and $`(19/7)^{15}>D_*`$, $(19/7)^{98}>2\cdot5^{60}$ and $19/7>B^2$. In the even case the discrepancy is then at most $`2/D_*+\sqrt{2/25\,000}<1/100<(\ln2)/59`$, using $\ln2\ge2/3$. In the odd case it is at most $`1/D_*+1/\sqrt{200\,000}<1/440<7/(50\cdot59)`$. These rational comparisons give a contradiction in both cases. [Exact arithmetic for the degree and exponent bounds](verify_chebyshev_annulus_degree.py)

An effective finite superset consists of the six large-index roots above and the roots of monic irreducible unit polynomials of degrees $`d<D_*`$ whose coefficient of $T^{d-j}$ has absolute value at most $\binom dj2^j$. One can filter this finite range by testing the annulus and the measure of each of the 58 images using exact algebraic arithmetic. This describes bounds for a search and does not assert that its candidates have been enumerated.

## What this gives for subset sums in a prime field

Put $n=\lfloor\log_2p\rfloor$, let $K(x)$ be the inverse collision probability for two independent fair binary words of length $n$, and let $D(p)=\sqrt p/(\sqrt{\ln p}\ln\ln p)$. There is a **single finite set $\mathcal P$ of integer polynomials**, independent of $p$ and of the polynomial search range, with the following property. For every fixed $A>0$, on a density-one set of primes, simultaneously for every $`x\notin\{0,1,-1\}`$ and $2\le m\le n^A$ with $K(C_m(x))\le D(p)$, one has

```math
 K(x)\ge p\exp\!\left(-c_A\frac{\ln p}{\ln\ln p}\right)
 \quad\text{unless}\quad P(x)=0\bmod p\ \text{for some }P\in\mathcal P .
```

Use the minimal polynomials from the finiteness theorem with $B=38/25$. The averaged inverse at $C_m(x)$ gives a marked polynomial $Q$ with $M(Q)<B$ or $Q=T$ for a zero mark. Factor $Q(C_m(T))$. Outside the reductions of $\mathcal P$, a root of any marked factor separates every binary word by the finiteness theorem. Its native collision probability is exactly $2^{-n}$. The averaged resultant bound transfers this with additive error $p^{-1}\exp(O_A(n/\ln n))$, uniformly in every marked factor and index. In particular there are at most $\sum_{P\in\mathcal P}\deg P$ exceptional original residues per good prime. [Inverse and resultant bounds](when-a-small-quadratic-trace-forces-nearly-all-original-binary-sums.md)

For every eligible original residue the conclusion holds without polynomial exceptions under the single stronger hypothesis

```math
                       K(C_m(x))\le p^{1/500}.
```

First consider a small positive exponent $\kappa$ in place of $1/500$. The pairs of values $(y,z)$ in which $y$ is a signed-word root and $z=C_m(y)$ has measure at most $B$ form a finite set. Bounded indices give finitely many pairs by the theorem, and at the remaining indices the trace recurrence is periodic at the six possible inputs. If $z=0$ or a root of unity, the cyclotomic preimage theorem leaves only $y=\pm1$, whose reductions are excluded here. For nonreal roots of unity its proof establishes irreducibility of $C_m(T)-z$ over $\mathbb Q(z)$ and finds either a nonunit or a conjugate strictly inside the circle of radius $1/2$. Real targets are covered by the totally real signed-word classification. [Cyclotomic preimages](why-a-chebyshev-trace-of-a-signed-word-root-cannot-be-a-nonreal-root-of-unity.md)

At each remaining $z$ its largest conjugate modulus $r$ exceeds one, by Kronecker's theorem. Choose one $k$ such that $r^k\ge2$ at every remaining $z$. The sites $0,k,2k,\ldots$ separate all binary values, so conditioning on the remaining sites gives native collision probability at most $2^{-\lceil n/k\rceil}$. Choose $0<\kappa<\min(1/2,1/k)$. If the marked preimage has a signed root $y$, its corresponding $z$ is a root of the inverse label and has native collision probability at least $1/(2K(C_m(x)))$. The two bounds are incompatible for large $p$. Thus every marked preimage separates all binary words and the averaged resultant bound applies. The following constants make the original hypothesis explicit.

Every exceptional image $z$ has degree at most $`D_*`$, since it lies in $\mathbb Q(y)$ and the large-index inputs have degree at most two. For nonzero nontorsion $z$, Dimitrov's theorem gives $(\deg z)\ln r\ge(\ln2)/4$. Thus the separated-site argument permits $`k=4D_*`$ and $`\kappa=1/(8D_*)`$. [Dimitrov, *A Proof of the Schinzel–Zassenhaus Conjecture*, Theorem 1](https://arxiv.org/pdf/1912.12545)

One may take the larger **$`\kappa=1/500`$**. Write $s=\deg z$ and $H=\ln M(z)$. For $`16\le s\le D_*`$, Voutier's lower bound gives $H>\frac14(\ln\ln s/\ln s)^3>H_0=(9/50)^3/4$. Here $\ln t/t$ decreases for $t>e$, $`\ln D_*<15`$ and $\ln15>27/10$. For $2\le s<16$, his Corollary 2 gives $H>2/(\ln(3s))^3>H_0$. At degree one a nontorsion nonzero integer has measure at least two. [Voutier, *An Effective Lower Bound for the Height of Algebraic Numbers*, Theorem and Corollary 2](https://arxiv.org/pdf/1211.3110)

Put $\Theta(t)=\sum_{j\in\mathbb Z}e^{-t j^2}$. The native scalar Gaussian inequality bounds the collision probability of the exceptional unit $z$ by $\exp(-nS(H))$, where $S(h)=\ln(\Theta(1)/\Theta(e^{2h}))$. This function increases. For $0\le h\le H_0$, put $t=e^{2h}<251/250$. Retaining $j=\pm1,\pm2$ in the numerator gives

```math
 S'(h)=2t\,\frac{\sum_j j^2e^{-tj^2}}{\Theta(t)}
 >\frac{4(4/11+4/57)}{9/5}.
```

Indeed $\Theta(1)\le1+2(q+q^4/(1-q^5))<9/5$ at $q=7/19>e^{-1}$, and $e^{251/250}<11/4$, $e^{4\cdot251/250}<57$. For the last two use $e<68/25$ and $e^v\le1/(1-v)$ for $0<v<1$. The same upper bound on $e$ gives $(68/25)^{27}<15^{10}$ as used above. Consequently $S(H_0)>918/653125>7/5000>(\ln2)/500$. This strict margin contradicts native collision probability at least $1/(2p^{1/500})$ for large $p$, proving the explicit exponent. [Native scalar inequality, formula (3) with one group](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## Return probability of the affine walk

In the affine walk from $0$ with steps $u\mapsto xu$ and $u\mapsto xu+1$, the law after $n$ fair steps is the subset-sum law at $x$. Write $[a]_p$ for any integer representative of $a\in\mathbb F_p$. Parseval's identity gives

```math
  \frac{p}{K(x)}=\sum_{\xi\in\mathbb F_p}\prod_{j=0}^{n-1}
       \cos^2\!\left(\frac{\pi[\xi x^j]_p}{p}\right).
```

In these terms, a sum on the right of size at least $p^{499/500}$ at any $C_m(x)$ forces the sum at $x$ to be at most $\exp(O_A(\ln p/\ln\ln p))$. This estimates two-walk collision probabilities at the original width. An original multiplier whose transformed walks all have small collision probability still falls outside this implication. Even at index two, pulling back the single highest digit gives the polynomial $(T^2-2)^{n-1}$. Its $n$ nonzero coefficients have absolute values summing to $3^{n-1}$, so at least one is $3^{n-1}/n$ or larger. A direct expansion at the original multiplier therefore requires exponentially large coefficients.
