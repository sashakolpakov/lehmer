# The Gaussian law of the next prime-field phase and the first drop

Let $p$ be a large prime and use natural logarithms unless the base is indicated. Set

```math
 n=\lceil\log_2 p\rceil,\qquad \ell=\lfloor\ln\ln n\rfloor,\qquad
 m=\ell^2+2,\qquad s=(\ln n)^2.
```

Test each $x\in\mathbb F_p^\times$ of order at least $n$ for which two different subsets of the first $\ell$ powers have equal sums. This condition uses only the prime field. For a residue $v$ write $\langle v/p\rangle$ for its centered representative divided by $p$. Give a single frequency $\xi\in\mathbb F_p$ probability proportional to

```math
 \prod_{i=0}^{m-2}w_s(\xi x^i/p),\qquad
 w_s(u)=\sum_{k\in\mathbb Z}e^{-\pi s^2(k+u)^2}.
```

This probability favors frequencies that stayed close to zero on the preceding powers. Denote its expectation by $\mathbb E_x$ and put $Z=s\langle \xi x^{m-1}/p\rangle$. The next phase has a Gaussian limit with an arithmetic variance.

**Theorem.** The short collision determines a unique monic irreducible factor $P$ vanishing at $x$ among the factors of all such signed relations, after removing powers of $T$. It is the polynomial of a nontorsion algebraic unit. Along any sequence of tested marks on which $M(P)\to\mu<\infty$,

```math
                  Z\ \Longrightarrow\ \mathcal N\!\left(0,
                         \frac{\mu^2-1}{2\pi}\right).
```

At $\mu=1$ the limit is a point mass. If $M(P)\to\infty$, the probability of every bounded interval tends to zero. These are statements about the probability on the original $p$ frequencies.

Let $\tau=1.1762808\ldots$ be the degree-ten Salem benchmark and put

```math
 b_\tau=\sqrt{\frac{\tau^2-1}{\pi}}\,\mathop{\mathrm{erf}}^{-1}(1/2).
```

The following statements are equivalent.

1. Every nontorsion algebraic unit has measure at least $\tau$.
2. On a density-one set of primes, every tested mark at all sufficiently large primes satisfies $`\mathbb E_x[w_s(\xi x^{m-1}/p)/w_s(0)]\lt\tau^{-1}`$.
3. On a density-one set of primes, every tested mark at all sufficiently large primes satisfies $\Pr_x(|Z|\le b_\tau)<1/2$.

Under statement 1, both strict inequalities hold at every sufficiently large prime. A unit below the benchmark forces failure by a fixed margin on a positive-density set of primes. Statement 3 also tests any fixed real threshold $1<t<2$, using $b_t$ given by the same formula. Thus a positive gap amounts to keeping strictly more than half of the finite frequency measure outside an arc of half-width $b/(\ln n)^2$ for some fixed $b>0$, at all tested marks on a density-one set of sufficiently large primes. The uniform bound on this mass remains open.

The parity Euler product built from the minimum scores is $\Delta(z)/\Delta(31z)$ precisely under statement 1. The theta functions below have their transformation law for every individual mark, before making any assumption about the minimum. [The parity product and the first-drop equivalence](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Obstruction for the ordinary integer score series](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md)

## Identifying the relation lattice

A collision gives a nonzero signed polynomial with coefficients in $`\{-1,0,1\}`$ of degree below $\ell$. Trim the initial zero coefficients and change its sign to obtain a monic polynomial $F$ with constant term $\pm1$. At least one monic irreducible factor $P$ vanishes at $x$. Its degree $d<\ell$ and $H=\ln M(P)$ satisfy $H\le\frac12\ln\ell$ by Parseval, Jensen and multiplicativity. It is a unit polynomial. A cyclotomic factor of degree $d$ has order at most $2d^2<n$, by the prime-power formula for the totient, so $P$ is nontorsion. For any other marked factor $Q$, the resultant with $P$ is divisible by $p$. In absolute value it is at most $2^{\ell^2}M(P)^\ell M(Q)^\ell<p$ for large $n$, by the root product formula. Thus the resultant vanishes and $Q=P$.

Let $\Lambda_j$ be the integer coefficient vectors of length $j$ that evaluate to zero at $x$ modulo $p$. Write $L_j$ for the integer coefficient vectors of multiples of $P$ of that length, and $D_j$ for their Euclidean covolume in their span. For $j=m-1,m$, these two lattices agree on the ball of radius $sn$. Indeed if $A\in\Lambda_j$ in the ball and $A(\alpha)\ne0$ for $P(\alpha)=0$, the nonzero integer norm would be divisible by $p$ but have log absolute value at most

```math
      d\ln(\sqrt j\,sn)+(j-1)H =O(\ell\ln n+\ell^2\ln(2\ell))=o(\ln p).
```

Every vector of $L_j$ reduces into $\Lambda_j$.

## Changing the weight of the last coordinate

Set $C_j=\sum_\xi\prod_{i<j}w_s(\xi x^i/p)$ and let $C_m(t)$ use $w_{ts}$ in the last position, for fixed $t>0$. Fourier expansion of the periodized Gaussian and character orthogonality give, exactly,

```math
 C_m(t)=\frac{p}{t s^m}\sum_{a\in\Lambda_m}
                       e^{-\pi\|T_t a\|^2/s^2},
 \qquad T_t=\mathop{\mathrm{diag}}(1,\ldots,1,t^{-1}).
```

For $t=1$ the sum is the value of the lattice theta series $`\sum_{a\in\Lambda_m}q^{\|a\|^2}`$ at $q=e^{-\pi/s^2}$. Its dual transformation, including the changed last coordinate, is Poisson summation. [Lattice theta and Poisson summation, Proposition 1.1](https://metaphor.ethz.ch/x/2022/fs/401-4118-22L/notes/Theta_series_and_modular_forms.pdf#page=1)

The Gaussian contribution from $`\|a\|>sn`$ is at most $e^{-c_t n^2}(1+C_t s)^m$ by splitting the exponent in half and summing over $\mathbb Z^m$. We can therefore replace $\Lambda_m$ by $L_m$ with absolute error $O_t(e^{-c'_t n^2})$ inside the sum. Let $B$ have the shifted coefficient columns of $P$ as a basis of $L_m$. On the dual lattice of $T_t L_m$ in its span, the map $y\mapsto (T_t B)^{\mathsf T}y$ is a bijection onto $\mathbb Z^{m-d}$. By the convolution norm bound, the operator norm of $T_t B$ is at most $`\max(1,t^{-1})\|P\|_1`$, with $`\|P\|_1\le 2^\ell\sqrt\ell`$. Poisson summation thus bounds the contribution of all nonzero dual vectors relative to the zero vector by

```math
 \left(\sum_{v\in\mathbb Z}
   \exp\!\left[-\frac{\pi s^2 v^2}{\max(1,t^{-1})^2\,4^\ell\ell}\right]\right)^{m-d}-1.
```

This is $O_t(e^{-(\ln n)^2})$ for large $n$. The zero-vector contribution before restoring the prefactor is $`s^{m-d}/\mathop{\mathrm{covol}}(T_tL_m)\ge1`$ eventually by Hadamard. The same estimates hold at $m-1$ with $t=1$.

Put $\delta=D_m/D_{m-1}$. The first $m-d-1$ shift columns end in zero and the last ends in one. The last column has orthogonal residual of length $\delta$ after projection off the preceding columns. Thus the squared length of the projection of the last coordinate vector onto the column space is $\delta^{-2}$. The rank-one determinant formula gives

```math
 \mathop{\mathrm{covol}}(T_tL_m)
       =D_m\sqrt{1+(t^{-2}-1)\delta^{-2}} .
```

Divide the two Poisson formulas to obtain

```math
 \frac{C_m(t)}{C_{m-1}}
    =\frac{1+O_t(e^{-(\ln n)^2})}
            {\sqrt{1+t^2(\delta^2-1)}}.                                  \tag{1}
```

For a centered representative the noncentral Gaussian images in $w_{ts}$ together contribute $O_t(e^{-c_t s^2})$, including at the ends of the interval. Hence (1) also gives the Laplace transform $\mathbb E_x e^{-\pi t^2 Z^2}$ with additive error $O_t(e^{-(\ln n)^2})$. Normalizing by $w_s(0)$ at $t=1$ changes the same error by a negligible amount. The normalized function is at most one since the Fourier coefficients of $w_s$ are nonnegative.

## Finite width and the exact benchmark comparison

Let $\Delta_k$ be the Gram determinant of the columns $P,TP,\ldots,T^{k-1}P$, with $\Delta_0=1$. At $k=m-d$ we have $\delta^2=\Delta_k/\Delta_{k-1}$. In particular,

```math
 H\le \ln\delta\le H+
           \frac{(d-1)H+(d/2)\ln m}{m-d}
     =H+O\!\left(\frac{\ln(2\ell)}{\ell}\right).                         \tag{2}
```

The lower bound follows because the last Gram–Schmidt length minimizes $`\|PQ\|_2`$ for real monic $Q$ of degree $k-1$, and $`\|PQ\|_2\ge M(PQ)\ge M(P)`$. These lengths decrease with $k$ by shifting the previous minimizer. For the upper bound the complementary minors identify $\Delta_k$ with the Gram determinant of the power remainders modulo $P$. Evaluate them at the $d$ distinct roots. Hadamard and the nonzero integral discriminant give $\sqrt{\Delta_k}\le m^{d/2}e^{(m-1)H}$. Now $\delta^k\le\sqrt{\Delta_k}$ by monotonicity. [Complementary-minor proof and finite prediction bounds](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

By (1) and (2), if $M(P)\to\mu<\infty$ the transforms of $Z^2$ tend to those of the square of the stated centered normal variable. Continuity of Laplace transforms gives weak convergence of $Z^2$, and the exact symmetry $\xi\mapsto-\xi$ gives the law of $Z$. When $M(P)\to\infty$, (1) tends to zero for each fixed $t>0$, which bounds the mass on every bounded interval.

For the strict inequality in statement 2 we must control the error even at the benchmark itself. The positive integers $\Delta_k,\Delta_{k-1}$ are at most $\exp(O(\ell^2\ln(2\ell)))$ by the same Hadamard bound. The number $\tau^2$ is irrational algebraic, since it has a conjugate on the unit circle. For a rational $a/b$ of this size the integer obtained by clearing denominators in its substitution into the minimal polynomial of $\tau^2$ is nonzero. Bounding the other conjugate factors gives

```math
                 |\delta^2-\tau^2|\ge \exp(-O_\tau(\ell^2\ln(2\ell))).
```

This lower bound also holds, with a changed constant, for $|\delta^{-1}-\tau^{-1}|$. It exceeds the error in (1). Hence the finite theta probability in statement 2 lies strictly on the same side of $\tau^{-1}$ as $\delta^{-1}$. If all units have measure at least $\tau$, Jensen gives $\delta\ge\tau$ and irrationality gives strict inequality.

## An interval comparison at a single prime

Let $\nu$ be the law on $\mathbb R/\mathbb Z$ of the unscaled last phase, and let $G$ be the centered real Gaussian of variance $(\delta^2-1)/(2\pi s^2)$, reduced modulo one. Uniformly in the tested mark and over all closed circular intervals $I$, for an absolute $c>0$,

```math
                        |\nu(I)-G(I)|\ll e^{-c(\ln n)^2}.                 \tag{3}
```

To see this, set $K=\lfloor e^{(\ln n)^2}\rfloor$. At each integer $|h|\le K$, character orthogonality expresses $\widehat\nu(h)$ as the ratio of two Gaussian sums over $a\in\mathbb Z^{m-1}$. Writing $A(T)=\sum_{i<m-1}a_i T^i$, the numerator uses $A(x)+hx^{m-1}=0$, the denominator uses $A(x)=0$, and the weight is $`e^{-\pi\|a\|^2/s^2}`$. Either Fourier sign gives the same ratio by symmetry. On $`\|a\|\le sn`$ the first condition is equivalent to $P\mid A(T)+hT^{m-1}$. Indeed the log norm of a nonzero native value is at most $`d\ln(\sqrt m\,sn+K)+(m-1)H=o(\ln p)`$. The omitted tails are $O(e^{-c_0n^2})$ uniformly in $h$ by the previous Gaussian tail bound.

The native numerator runs over one coset of $L_{m-1}$, since $P$ is monic. In $\mathbb R^m$ its vectors with last coordinate $h$ form $h$ times the final shift column plus the earlier shift lattice. The component orthogonal to the earlier span has length $|h|\delta$ and last coordinate $h$. Removing that coordinate leaves squared orthogonal displacement $h^2(\delta^2-1)$. Within the earlier span, Poisson summation on the translated lattice multiplies each dual term by a phase of modulus one. The dual tail estimate at $m-1$ is therefore uniform in the translation, and the denominator is at least one. It follows that

```math
  \sup_{|h|\le K}\left|\widehat\nu(h)-
           e^{-\pi h^2(\delta^2-1)/s^2}\right|\ll e^{-(\ln n)^2}.
```

The displayed exponential is $\widehat G(h)$. By summing its periodized Gaussian density, $G$ has density bounded by $B\ll1+s/\sqrt{\delta^2-1}$. Since $\delta^2>1$ is a ratio of positive integers, $\delta^2-1\ge1/\Delta_{k-1}$, so $\ln(2+B)=O(\ell^2\ln(2\ell))$.

For an interval estimate, take the Fejér kernel $F_K(v)=K^{-1}(\sin(\pi K v)/\sin(\pi v))^2$ of integral one. Outside $`\|v\|_{\mathbb R/\mathbb Z}\le\eta=K^{-1/2}`$ its integral is $O(1/(K\eta))$, by integrating $`1/(4K\|v\|_{\mathbb R/\mathbb Z}^2)`$. Enlarge or shrink $I$ by $\eta$ at each end and convolve both indicators with $F_K$. Adding the tail bound to the enlargement and subtracting it from the shrinkage gives pointwise upper and lower bounds for the closed-interval indicator, including its endpoints. Empty or full modified intervals use their constant indicators. Each convolution has Fourier support $|h|<K$ and coefficient one-norm $O(\ln(2K))$, by the $1/(\pi |h|)$ bound for nonconstant coefficients of interval indicators. Against $G$ each bound differs in integral from $G(I)$ by $O(B\eta+1/(K\eta))$, since outside the $2\eta$-neighborhood of the endpoints only the tail contributes. Comparing Fourier coefficients gives (3).

For $0\le b\le C\sqrt\ell$ with fixed $C$, the corresponding arc for $G$ differs from the real Gaussian interval only when the unwrapped phase has magnitude at least $1/2$. Since $`\delta\le\|P\|_1\le 2^\ell\sqrt\ell`$, this probability is $O(e^{-c(\ln n)^2})$. Consequently

```math
      \Pr_x(|Z|\le b)=\mathop{\mathrm{erf}}\!\left(
                    \frac{b\sqrt\pi}{\sqrt{\delta^2-1}}\right)
                       +O(e^{-c(\ln n)^2}).                              \tag{4}
```

At $b=b_\tau$ the function on the right is strictly decreasing in $\delta>1$ and equals $1/2$ at $\delta=\tau$. Its derivative has magnitude bounded below on a fixed neighborhood of $\tau$. Outside that neighborhood monotonicity gives a fixed positive distance from $1/2$. The rational separation estimate for $\delta^2$ thus puts the Gaussian mass at distance at least $\exp(-O_\tau(\ell^2\ln(2\ell)))$ from $1/2$. This exceeds the error in (4). At every sufficiently large tested prime the central mass is strictly below half when $\delta>\tau$ and strictly above half when $\delta<\tau$.

There is also a uniform comparison at the mark's own measure $u=M(P)>1$. In fact $\delta>u$. The minimizing monic $Q$ in the proof of (2) exists, and Jensen's inequality for $|PQ|^2$ is strict unless $PQ$ has constant modulus on the circle. A polynomial of constant modulus there is a monomial, whereas $P$ has a nonzero root. The number $u^2$ is an algebraic integer of degree at most $2^d$, since $u$ is up to sign the product of the roots outside the unit circle and the conjugates permute the roots. All conjugates of $u^2$ have modulus at most $u^2\le\ell$. Write $\delta^2=a/q$ with $a,q\le\exp(O(\ell^2\ln(2\ell)))$. Taking the nonzero integer norm of $qu^2-a$ gives

```math
                       \delta^2-u^2\ge\exp(-O(2^\ell\ell^2\ln(2\ell))).
```

Put $`a_0=\mathop{\mathrm{erf}}^{-1}(1/2)`$. At $b=b_u$ the Gaussian mass in (4) is $`\mathop{\mathrm{erf}}(a_0\sqrt{(u^2-1)/(\delta^2-1)})`$. On $[0,a_0]$ the derivative of $`\mathop{\mathrm{erf}}`$ is bounded below by a positive constant, and $1-\sqrt z\ge(1-z)/2$ for $0\le z\le1$. Thus its gap below half is at least a constant times $(\delta^2-u^2)/(\delta^2-1)$. This dominates the error in (4), since $\delta^2\le4^\ell\ell$ and $2^\ell\ell^2\ln(2\ell)=o((\ln n)^2)$. It follows that $\Pr_x(|Z|\le b_{M(P)})<1/2$ at every sufficiently large tested prime. In particular $M(P)\ge t$ implies the same strict bound at $b_t$ for every fixed real $1<t<2$.

Conversely, fix a nontorsion unit $\alpha$ with $M(\alpha)=\mu<\tau$. It has a signed binary relation at some fixed width. Indeed its integer power sums with binary coefficients lie in the lattice of its order under the archimedean embeddings. In every embedding their absolute value is at most $h\max(1,|\sigma\alpha|)^{h-1}$ at width $h$. Thickening the resulting box by a fixed fundamental parallelepiped bounds its lattice-point count by $O_\alpha(h^d\mu^h)$. Complex pairs count twice in the volume exponent. This is smaller than $2^h$ eventually. At completely split primes the minimal polynomial has a root $x$, and all sufficiently large such primes meet the order test. Otherwise $p$ would divide a nonzero $N(\alpha^i-1)$ of absolute value at most $2^d\mu^i<p$ for some $i<n$. These primes have positive density by Chebotarev. The fixed relation eventually fits in the first $\ell$ sites. At these marks (1) and (2) give a limiting survival of $1/\mu>1/\tau$ and a limiting central probability strictly greater than $1/2$. The argument with $t$ in place of $\tau$ in the central probability uses only $1<t<2$. [Chebotarev's theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

**Only one more position is needed for the benchmark test.** In statements 2 and 3 one may instead put $m=\ell+1$ while keeping $s=(\ln n)^2$. The last phase is then the very next power after the collision window. The lattice and coset lifting bounds, the Fourier comparison (3), the interval formula (4) and the arithmetic separation all persist. Thus both tests give strict inequalities at each sufficiently large tested prime under the benchmark. For a fixed counterexample the degree is fixed, so the displayed upper error fraction in (2) still tends to zero and both tests fail by a fixed margin. The choice $m=\ell^2+2$ gives the stronger approximation (2) uniformly even when the marked polynomial varies.

## An unconditional interval and the distance to modular forms

The next phase already satisfies a strict quarter-mass bound on a shrinking interval, at every sufficiently large tested prime. For either observation width,

```math
    \Pr_x\!\left(|Z|\le\frac{1}{4(\ln(3\ell))^{3/2}}\right)<\frac14 .
```

Indeed Voutier's Corollary 2 gives $H>2/(\ln(3d))^3$ for every nontorsion algebraic unit of degree $d\ge2$. Hence $\delta^2-1\ge e^{2H}-1>4/(\ln(3\ell))^3$. At the displayed radius the Gaussian mass in (4) is at most $\mathrm{erf}(\sqrt\pi/8)<1/4$, with a fixed positive margin since $\mathrm{erf}(v)<2v/\sqrt\pi$ for $v>0$. The uniform interval error tends to zero. Keeping a fixed positive radius as $\ell$ increases would give a positive gap. [Voutier's explicit height estimate, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

The same observable gives the leading term of the modular approximation error for the score generating function. Use the shorter width $m=\ell+1$. At each prime let $B_p$ be the least lower median of $|Z|$ over tested marks, using $+\infty$ when there are none. The lower median is the least $b$ with $\Pr_x(|Z|\le b)\ge1/2$. Write $`B_*=\liminf_{p\to\infty}B_p`$, $a_0=\mathrm{erf}^{-1}(1/2)$ and $`\mu_*=\inf_\alpha M(\alpha)`$ over nontorsion units. Then

```math
                     B_* =a_0\sqrt{(\mu_*^2-1)/\pi}.
```

The uniform comparison at the mark's own measure gives the lower bound. For the upper bound take any fixed source of measure $\mu<2$. Its reductions at sufficiently large completely split primes are tested. The prediction length $\delta$ tends to $\mu$ there, and (4) gives convergence of the median to $a_0\sqrt{(\mu^2-1)/\pi}$ because the limiting distribution has a strictly increasing continuous distribution function on positive arguments. Such sources approach $`\mu_*`$ since the benchmark has measure below two. In particular every fixed neighborhood above $`B_*`$ is reached or undershot on a set of primes of positive lower density.

To state the generating-function identity, let $G_k$ be the minimum of $`2^{\deg P}\|P^{[k]}\|_1`$ over minimal polynomials of nontorsion units, where the brackets raise all roots to the indicated power with multiplicity. Set $g_j=\ln G_{64\cdot2^j}$, $q=e^{2\pi iz}$, $`E(z)=\sum_{u\ \mathrm{odd},\,u\ge1}\sigma_1(u)q^u`$, and

```math
             R(z)=\sum_{j\ge0}(g_j-64\cdot2^j\ln\tau-15\ln2)E(2^jz).
```

At levels $N=2^{J+2}$, let $d_N(R)$ be the distance to the holomorphic weight-two forms on $\Gamma_0(N)$ with trivial character in the norm $\sup_{\Im z>0}(\Im z)^2|f(z)|$. The dyadic projection formula gives $`\lim_N N d_N(R)=4\ln(\tau/\mu_*)`$. Eliminating $`\mu_*`$ yields the unconditional identity

```math
        \lim_{J\to\infty} N d_N(R)
             =4\ln\tau-2\ln\!\left(1+\frac{\pi B_*^2}{a_0^2}\right).
```

Thus the median on the original finite group determines the leading error of the closest modular form. A uniform lower bound at the benchmark radius, equivalently the vanishing of this leading error, remains open. [Best modular approximant and dyadic projection formula](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md#the-exact-best-approximant-and-the-change-of-exponent)
