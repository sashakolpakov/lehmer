# When a doubling orbit stays in one Fourier interval

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and put
```math
 U_x(h)=\prod_{t=0}^{n-1}|\cos(\pi hx^t/p)|,\qquad
 A_x=\{h:p^{-a}e^{-w}\le U_x(h)\le p^{-a}\},\qquad
 R_k(p,x)=\#\{h:2^i h\in A_x\text{ for all }0\le i\lt k\}.
```

Fix $0<a<1$ and any integer sequence $k=k(n)\to\infty$ with $k=o(n^{1/3})$. Take any prescribed $0<w=w(p)\le1$ satisfying $\log(1/w)=o(n/k)$. **Lehmer's conjecture is equivalent to the existence of $c>0$ such that, on a set of primes of relative density one, every multiplier of order greater than $(\log_2 p)^2$ satisfies $R_k(p,x)\le p^{1-c}$.** In particular one can test $a=1/2$, $w=n^{-1/4}$ and a run of $\lfloor n^{1/4}\rfloor$ consecutive doublings. Under the conjecture the same bound for a single visit follows from ordinary subset-sum growth and the dissociation tail bound. This proves the forward implication. [Single-visit criterion](a-single-shrinking-annulus-for-the-binary-sum-problem-in-a-prime-field.md) · [Ordinary finite-field formulation](https://arxiv.org/pdf/1810.13363#page=3)

The converse follows from a construction. For **each fixed** nontorsion algebraic unit $\beta$ with $M=M(\beta)<2$, a positive proportion of primes in every sufficiently large dyadic interval admit a multiplier of the required order with
```math
                       R_k(p,x)\ \ge\ p^{\,1-\log_2 M-o(1)}.            \tag{1}
```
The error may depend on $\beta,a$ and the prescribed sequences. Taking a fixed unit with $\log_2 M<c/2$ if Lehmer fails proves the converse. For comparison, at $a=1/2$ even the first two visits cost an extra fixed power beyond the single-visit exponent for almost every multiplier at each prime. At every multiplier the sine product gives $R_k/p\ll_{a,t}e^{-t(1-a)k\log2}$ for $0<t<1$ and $w\le1$, up to a bounded factor for $k=O(n)$. This latter estimate gives the desired power saving at $k$ proportional to $n$. The issue in the theorem is the shorter run. [Typical two-visit estimate and the all-multiplier bound](which-multiplicative-returns-cost-a-power-in-a-shrinking-fourier-annulus.md)

## Choosing the field and its reduction

For each width $n$ choose one prime $\ell$ between $B k(n)$ and $2 B k(n)+2$, with $B=3/(1-a)$, by Bertrand's postulate. Write $\gamma^\ell=\beta$. For all sufficiently large $\ell$, the polynomial $T^\ell-\beta$ is irreducible over $K=\mathbb Q(\beta)$. If a root has relative degree $r<\ell$, taking its norm shows that $\beta^r$ is an $`\ell`$th power in $K$. Since $(r,\ell)=1$, so is $\beta$. But any such root in $K$ is a unit of degree at most $[K:\mathbb Q]$ and absolute logarithmic height $h(\beta)/\ell$. Only finitely many such units have height at most $h(\beta)$, and $\beta$ is nontorsion. Consequently the minimal polynomial of $\gamma$ is $P_\beta(T^\ell)$, its degree is $D=\ell [K:\mathbb Q]$, and $M(\gamma)=M$.

Completely split primes in the fixed normal closure of $K$ have positive relative density by Chebotarev. On $X<p\le2X$ there are at most two possible widths $n$. For each of their primes $\ell$, Brun–Titchmarsh discards $O(X/(\ell\log X))$ primes with $\ell\mid p-1$, a vanishing relative fraction. The primes dividing any nonzero norm $N(\beta^j-1)$ for $j\le\lceil(\log_2(2X))^2\rceil$ cost only a power of $\log X$, since $|N(\beta^j-1)|\le 2^{[K:\mathbb Q]} M^j$. On each remaining split prime any reduction of $\beta$ has a unique $`\ell`$th root $x$ in the prime field, with the same multiplicative order. [Dyadic prime selection for radicals](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md) · [Brun–Titchmarsh inequality, Lemma 11.1](https://www.math.dartmouth.edu/~carlp/aks240817.pdf#page=36)

## Setting the mean loss below the target

The powers with exponents $r+\ell t$, $0\le r<\ell$, split the power basis into $\ell$ lists over $K$. Their lengths $L_r$ differ by at most one. Arbitrary real linear functionals on these lists, specified by a real linear functional on $K\otimes\mathbb R$ for each $r$, combine to a single functional on $\mathbb Q(\gamma)\otimes\mathbb R$. Fix an expanding conjugate $\lambda$ of $\beta$. A trajectory $t\mapsto \Re(v\lambda^t)$ on one list is one such functional, including when $\lambda$ is real. Write $g(z)=-\log|\cos\pi z|$, with mean $\log2$ on the circle.

Reserve $k$ lists for final adjustments. Set $A=\ell-k$ and
```math
 Q=C_{\beta,a}(\sqrt{kn}+k^2)+4\log(1/w),\qquad
 m=\left\lfloor\frac{a\log p-3Q}{A\log2}\right\rfloor .
```
Take the constant sufficiently large for the bounds below. We have $kQ=o(n)$ and $1\le m<\min_r L_r$ for large $n$, since $A/\ell>a$ with fixed slack. On each of the $A$ other lists set the phase to $\Re(v_r\lambda^j)$ with $j=t-(L_r-m)$. Choose the $v_r$ independently with one fixed smooth compactly supported probability density on the real line or complex plane of the embedding. Thus just the last $m$ times on each list have $j\ge0$.

Write $R=|\lambda|>1$. Fix a dilation $d=2^i$. On times with $dR^j\ge c_0$ the circle marginal of $d\Re(u\lambda^j)$ for a random coefficient $u$ has bounded density, with $c_0>0$ fixed small enough in terms of the support. Its nonzero Fourier coefficients are the smooth density's Fourier transform at vectors of norm $|q|dR^j$, $0\ne q\in\mathbb Z$. Rapid decay shows that the sum of the mean errors from $\log2$ over these consecutive times is $O_\beta(1)$. Earlier times contribute a deterministically bounded loss by the quadratic bound for $g$ and geometric decay. At most $O_\beta(k+1)$ of the negative times have $dR^j\ge c_0$.

The variance of the loss on one list is $O_\beta(m+k)$ uniformly in the dilation. Here are details to keep the constants independent of $k$. Put $G=g-\log2$, whose nonconstant Fourier coefficients have absolute values $1/(2|q|)$. Consider a pair of times $j>s$ with $dR^s\ge c_0$. At the earlier time truncate $G$ at frequency $H=\lfloor R^{j-s}/2\rfloor$. For bounded gaps use the bounded marginal densities and Cauchy–Schwarz. For larger gaps the $L^2$ truncation error on the earlier marginal is $O_\beta(H^{-1/2})$. For nonzero harmonics $u$ at the later time and $v$ with $|v|\le H$ at the earlier time, the joint frequency vector has norm at least $|u|dR^j/2$. Summing the rapid-decay estimate against the Fourier coefficients therefore bounds the absolute mixed second moment by
```math
        O_\beta\big(R^{-(j-s)/2}+(1+j-s)(dR^j)^{-2}\big).
```
The sum in $u$ converges absolutely after the Fourier decay. One can first truncate the later Fourier series and then take its $L^2$ limit. Since $dR^j\ge c_0 R^{j-s}$, the bound is summable over gaps. The diagonal terms are bounded by the density estimate. Summing the pairs bounds the second moment of the centered sum about the number of visible times times $\log2$ by $O_\beta(m+k)$. The bounded earlier contribution preserves the variance estimate.

Over the independent $A$ lists the variance is $O_{\beta,a}(n+k^2)$, and the mean differs from $Am\log2$ by $O_{\beta,a}(k^2)$. Chebyshev and a union bound over $i<k$ keep all deviations from their means within $C_\beta\sqrt{kn}$ with probability at least $3/4$, since $k^2=o(n)$. With probability $1-o(1)$ every phase after dilation on all these lists stays at distance at least $n^{-3}$ from a half-integer. Below scale $c_0$ a pole is impossible, and otherwise the density bound gives a total exception probability $`O(kn\,n^{-3})`$. Fix a simultaneous good choice. If $B_i$ denotes the loss already contributed at dilation $2^i$, then uniformly
```math
              B_i=a\log p-3Q+O_{\beta,a}(\sqrt{kn}+k^2).                   \tag{2}
```

## Adjusting the losses at the terminal sites

For $s\ge0$ put $v_s=\Re(C\lambda^{-s})$. Take $C=1$ for a real conjugate. For a complex conjugate take $C=1+i\sqrt q$ with a positive rational prime $q$ such that $\sqrt q$ lies outside the fixed normal closure of $\mathbb Q(\lambda,\bar\lambda,i)$. Then $v_0=1$, and $v_s$ is irrational for $s\ge1$. If $\lambda^{-s}$ is real it is an irrational algebraic unit, since a rational unit is $\pm1$. Otherwise the nonzero coefficient of $\sqrt q$ gives the assertion. In the fixed number field containing these quantities, a fixed integer times $v_s$ is integral for all $s$ and its conjugates have modulus at most $\exp(O_\beta(s+1))$.

In reserved list $j$, $0\le j<k$, put the unperturbed phase $2^{-j-1}v_s$ at distance $s$ from its final position. This is again a permitted expanding-embedding trajectory. Its terminal phase is a pole of the loss at dilation $2^j$, and is regular at all other requested dilations. For each $i$ let $C_i$ be the sum over all reserved lists at dilation $2^i$, omitting its own singular terminal term. Uniformly in $i$,
```math
                              0\le C_i\ll_\beta k^2.                    \tag{3}
```
For $s\ge1$ and $s\le C_\beta' k$, the norm of a nonzero algebraic integer gives $`\mathop{\mathrm{dist}}(2^i v_s,\mathbb Z)\ge\exp[-O_\beta(k)]`$. Indeed subtract a nearest integer after clearing the fixed denominator and bound all other conjugates. The same argument with denominator at most $2^{k+1}$ bounds the distance from half-integers at each individual nonsingular phase below by $\exp[-O_\beta(k)]$. For this fixed $s$, the sum of the losses over $j$ is at most
```math
  \sum_{j=0}^{k-1} g(2^{i-j-1}v_s)
   =k\log2+\log|\sin(\pi 2^{i-k}v_s)|-\log|\sin(\pi 2^i v_s)|
   \le O_\beta(k).
```
Missing sites can be included since all losses are nonnegative. For $s>C_\beta' k$ the sum is $O_\beta(4^k|\lambda|^{-2s})$ by the quadratic bound for $g$ near zero, with $C_\beta'$ sufficiently large. At $s=0$ all nonsingular terminal terms together are bounded, since their arguments are integers or geometrically decreasing from $1/4$. This proves (3).

Set $T_j=a\log p+w/2-B_j-C_j$. Estimates (2) and (3) give $2Q\le T_j\le4Q$ for all large $p$. Replace the factor $2^{-j-1}$ in the whole reserved list $j$ by
```math
             2^{-j-1}-\frac{\arcsin(e^{-T_j})}{2^j\pi}.
```
Its own terminal loss is now exactly $T_j$. At every other reading, the argument changes by at most $O_\beta(2^ke^{-2Q})$ and the unperturbed derivative is bounded in a neighborhood by $\exp(O_\beta(k))$, by the pole separations above. Even after summing all $n$ readings the change is $o(w)$, since $Q\ge4\log(1/w)$ and $Q$ dominates $k+\log n$. Hence all $k$ losses lie in $[a\log p+w/3,a\log p+2w/3]$. All actual dilated readings now avoid a pole by $\exp(-O_\beta(Q))$.

## Counting prime-field characters near this trajectory

Write $O=\mathbb Z[\gamma]$, $I=\ker(O\to\mathbb F_p,\gamma\mapsto x)$, and $J^\vee$ for the trace dual of a lattice $J$. The $p$ characters correspond exactly to $I^\vee/O^\vee$. In embedding coordinates, scale the component at $\tau$ by $D_\tau=\max(1,|\tau\gamma|^{n-1})$ and use the maximum of the real absolute values and complex moduli. A scaled perturbation of radius $u$ changes every original trace reading by at most $Du$. A scaled ball of radius $r=w\exp(-C_\beta Q)/(n2^kD)$ about the trajectory above stays in all $k$ prescribed intervals, by the derivative bound, when $C_\beta$ is sufficiently large. Its center may depend on $p$.

For completeness put $V=M^{n-1}/p$ and $`\Delta=|\mathop{\mathrm{disc}}(P_\beta(T^\ell))|=\ell^{\ell [K:\mathbb Q]}|\mathop{\mathrm{disc}}(P_\beta)|^\ell`$, by differentiating the composed polynomial and using its unit constant coefficient. In ordinary real and imaginary coordinates, the scaled $I^\vee$ has covolume $2^{-r_2}\Delta^{-1/2}V$, where $r_2$ is the number of complex pairs. Any nonzero $z\in I^\vee$ satisfies $zI\subset O^\vee$. Taking covolumes gives $|N(z)|\ge 1/(p\Delta)$. The first successive minimum in scaled coordinates is therefore at least $(V/\Delta)^{1/D}$. The unit ball has volume $2^{D-2r_2}\pi^{r_2}$. Minkowski's second theorem bounds the last minimum by $(2/\pi)^{r_2}\Delta^{1/2-1/D}V^{1/D}$. Rounding in $D$ independent lattice directions bounds the covering radius by
```math
                        \rho\le \exp(O_\beta(\ell\log\ell)) V^{1/D}.
```
Since $M<2$, $\log(1/V)\gg_\beta n$. Since $\ell\asymp k$ and $kQ=o(n)$, we have $\rho=o(r)$. Using a fundamental cell obtained by nearest-point assignment in this norm, cells centered in the radius-$`r`$ ball cover the radius-$`r/2`$ ball. Its volume divided by the covolume is at least $V^{-1}\exp(-o(n))$, since $D\log(1/r)=o(n)$. Also different lattice points in the ball give different characters. Otherwise their first $D$ trace readings differ by integers of size at most $2Dr<1$, so they agree on a power basis. We have $D\le n$ for large $p$. This proves (1). [Trace description for fixed units](how-narrow-a-prescribed-fourier-annulus-can-be-at-a-fixed-unit.md#the-lattice-for-one-reducing-root)
