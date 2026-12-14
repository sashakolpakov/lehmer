# How many squarefree twists survive the test on minimal signed returns

Fix a weighted-mask threshold $0<s\le1$. For a nontorsion algebraic unit $z$, put $H=\ln M(z)$, the logarithm of the Mahler measure of its minimal polynomial. Let $V(s)$ be the limiting prime average defined in the companion note. It counts conjugacy classes whose optimal retained fraction is strictly below $s$ and for which the gcd of the spacings in minimal signed returns equals one. Then for sufficiently small $H>0$

```math
 H V(s)\ \ge\ \frac{\pi^2 e^{\gamma_{\rm E}}}{2\mathrm e}\ln\ln(1/H)-O_s(1),
```

where $\gamma_{\rm E}$ is Euler's constant. More precisely, **one source** $z$ gives a finite family of at least the indicated number divided by $H$ of distinct classes passing both tests. This formulation gives a finite witness even when $V(s)$ is infinite. In a prime average each fixed member contributes one in the limit. Boundedness of the average at a fixed positive threshold remains open. [Prime average and definition of the spacing](counting-weighted-failures-with-return-spacing-one.md)

## How a prime stride changes the measure of a twist

Replace $z$ by the product $\beta$ of the conjugates whose ratios to $z$ are roots of unity. The conjugates of $\beta$ have pairwise nontorsion quotients and $\ln M(\beta)=H$. For a positive squarefree integer $j\ge2$, fix a primitive $`j`$th root of unity $\zeta_j$. For $k\ge1$ set $w=\zeta_j\beta^k$ and $u=\ln M(w)$. We have $0<u\le k\varphi(j)H$. Distinct pairs $(j,k)$ give distinct conjugacy classes. Indeed the absolute logarithmic height fixes $k$; equality up to conjugacy at this $k$ identifies the conjugate of $\beta$ by its class modulo roots of unity, and then identifies $j$. [Proof of the product construction and twist bound](how-powers-and-squarefree-twists-amplify-the-count-of-weighted-failures.md#a-different-failing-polynomial-for-every-pair-of-indices)

Let $P$ be the largest prime divisor of $j$. For **every** prime $\ell$,

```math
          \ln M(w^\ell)\ \ge\ \frac{P}{P-1}\,u.                 \tag{1}
```

Every positive power of $\beta$ generates $K=\mathbb Q(\beta)$ since it separates all conjugates. Taking the $`j`$th power of $w$ or of $w^\ell$ therefore recovers $K$ inside the respective field. Thus $\mathbb Q(w)=K(\zeta_j)$ and $\mathbb Q(w^\ell)=K(\zeta_j^\ell)$. Their relative degree $e$ is one if $\ell\nmid j$ and is at most $\ell-1$ if $\ell\mid j$, by squarefreeness and the cyclotomic degree formula. Multiplying the height by degree gives $\ln M(w^\ell)=\ell u/e$. Since $x/(x-1)$ decreases for $x>1$, (1) follows. This also accounts for intersections of $K$ with the cyclotomic field.

## When the spacing is forced to be one

Write $h(v)$ for the limiting log number of distinct binary sums per position at the unit $v$. Packing in its conjugate embeddings gives $h(w)\le u$. The weighted cap then gives $b(w)\le u/\ln(3/2)$. For a uniform lower bound on support, take two independent fair binary words. Cauchy–Schwarz bounds the reciprocal of their collision probability by the number of endpoints. The reflected Gaussian collision estimate, with its nonnegative rank term discarded, gives $h(w)\ge R(u)$, where

```math
 R(t)=\sup_{r\in\mathbb Z_{\ge1}}\frac1r
     \ln\frac{D_{\sqrt{r/2}}}{D_{\sqrt{r/2}\exp(-rt)}},\qquad
 D_a=\sum_{n\in\mathbb Z}\exp[-n^2/(2a^2)] .
```

This function is nondecreasing. For all sufficiently small $t>0$ and an absolute $B$, it satisfies

```math
 R(t)\ge t\big(1-B\exp(-\kappa/t)\big),\qquad
 \kappa=\frac{\pi^2}{2\mathrm e}.
```

Indeed, choose the integer $r$ nearest $1/(2t)$. Poisson summation in the denominator introduces a relative error $O(\exp[-\pi^2r e^{-2rt}])$. Since $r e^{-2rt}=1/(2\mathrm e t)+O(t)$ at this stationary point, its logarithm divided by $r$ costs at most $Bt\exp(-\kappa/t)$. Dropping the positive theta correction in the numerator gives the stated inequality. The finite collision estimate covers degrees that drop on passage to powers. [Finite collision estimate (3), with two independent words](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

For $P$ sufficiently large depending on $s$, put

```math
       t_P=\frac{\kappa}{\ln P+4\ln\ln P}.
```

If $k\varphi(j)H\le t_P$, then $u\le t_P<s\ln(3/2)$, so $b(w)<s$. In particular there is a signed return. If some prime $\ell$ divides the gcd of all spacings in its minimal signed returns, all collisions decompose separately in the classes modulo $\ell$. At length $\ell m$ the binary support is a Cartesian product of $\ell$ length-$`m`$ supports at $w^\ell$, so $h(w)=h(w^\ell)$.

Put $v=Pu/(P-1)$. For every $0<u\le t_P$ and all sufficiently large $P$ one has $Be^{-\kappa/v}<1/P$. Indeed, at the largest allowed $v=Pt_P/(P-1)$ the exponential is

```math
 \exp[-(1-1/P)(\ln P+4\ln\ln P)]
     =O\big(P^{-1}(\ln P)^{-4}\big).
```

Hence $R(v)>v(1-1/P)=u$. Under a splitting stride (1) and monotonicity would give $h(w)=h(w^\ell)\ge R(v)>u$, against the packing bound. Every pair in this budget therefore has spacing one.

## Counting by the largest prime factor

Fix a lower cutoff $P_0=P_0(s)$ large enough for the preceding inequalities. For real $Y\to\infty$,

```math
 \sum_{\substack{2\le j\le Y,\ j\ {\rm squarefree}\\P=P^+(j)\ge P_0}}
                \frac{t_P}{\varphi(j)}
       =\kappa e^{\gamma_{\rm E}}\ln\ln Y+O_s(1).                \tag{2}
```

First sum over all squarefree $j$ with fixed largest prime $P$, without the cutoff $j\le Y$. Their total $1/\varphi(j)$ weight is

```math
        W_P=\frac{1}{P-1}\prod_{q\lt P\ {\rm prime}}(1-1/q)^{-1}.
```

Under these normalized weights each prime $q<P$ occurs independently with probability $1/q$. The expected $\ln j$ is therefore $\ln P+\sum_{q<P}(\ln q)/q=O(\ln P)$. Meanwhile Mertens' product formula gives $W_P=(e^{\gamma_{\rm E}}\ln P+O(1))/(P-1)$. It follows that

```math
 t_P W_P=\frac{\kappa e^{\gamma_{\rm E}}}{P}
       +O\!\left(\frac{1+\ln\ln P}{P\ln P}\right).
```

The error is summable over primes by partial summation and the Chebyshev upper bound. Summing the main term over $P_0\le P\le Y$ gives the right side of (2). Markov's inequality on $\ln j$ bounds the weight lost to $j>Y$ in that sum by $O((\ln Y)^{-1}\sum_{P\le Y}(\ln P)/P)=O(1)$. These estimates prove (2). [Mertens' estimates for primes](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf#page=2)

Finally take $Y=1/H$. Each squarefree $j$ in (2) supplies $\lfloor t_P/(H\varphi(j))\rfloor$ choices of $k$. Rounding down costs at most $Y$, since there is at most one term per integer $j\le Y$. All resulting conjugacy classes are distinct and passed the two tests above. Multiplication by $H$ gives the asserted bound with a bounded additive loss.
