# How one-bit switches control the curvature of middle collision counts

Let $p$ be a prime, $x\in\mathbb F_p^\times$, $n=\lfloor\log_2p\rfloor$, and $S_n(x)$ the ordinary subset sums of $1,x,\ldots,x^{n-1}$. Put $h=\ln |S_n(x)|/n$. For two labeled subsets of the $n$ sites set $G_A=\sum_{i\in A}(1-x^i)$. Fix $1\le q<n$, and let $N(k)$ count ordered pairs for which
```math
                         G_B-x^q G_A=k(1-x^q).
```
The following is an **every-prime** growth test. Along any sequence with $n\to\infty$, $q=o(n)$, $k/n\to1/2$ and $h\to0$, and uniformly for $1\le j=o(n)$,
```math
              \frac{n}{j^2}\ln\frac{N(k+j)N(k-j)}{N(k)^2}
                         \ge -8-o(1).                                     \tag{1}
```
We give explicit finite bounds below. They use the original no-repeat masks. In particular an excess of any fixed size below $-8$ at one middle layer already forces an exponential number of ordinary subset sums at that prime. This includes $j=1$.

On the density-one prime set for the earlier two-sided rate estimate at $q=1$, suppose $\mathop{\rm ord}_p(x)>n^2$, $h\to0$, and choose $J=o(n)$ with $h+\ln(n)/n=o((J/n)^2)$. Then for integers $k$ within $J$ of $n/2$, the local curvature $n\ln[N(k-1)N(k+1)/N(k)^2]$ tends to $-8$ in measure. The filling fraction of the shared positions among uniform matched pairs has conditional variance $o(1/n)$ in the same sense and even on average. A proof and the precise variance statistic follow below. [Global rate estimate for the translated matches](when-one-pair-of-centered-subset-sums-uses-many-sites.md#a-two-sided-bound-at-and-near-the-middle-layer)

## Exact edges and binomial fibers

Write $m=n-q$. Align site $i$ in $A$ with site $i+q$ in $B$ for $0\le i<m$. For a matched pair let $u$ be the number of aligned sites where both bits are zero and $w$ the number where both are one. Switching $00$ to $11$ adds $(1-x^{i+q})-x^q(1-x^i)=1-x^q$ to the left side. Counting marked switches in both directions gives
```math
                  N(k)\,\mathbb E_k u=N(k+1)\,\mathbb E_{k+1}w,          \tag{2}
```
where $\mathbb E_k$ is expectation for a uniform matched pair at $k$. Both sides count edges even if $x^q=1$.

Fix the $2q$ unaligned bits and each aligned difference $B_{i+q}-A_i$. At the remaining $z$ tied positions the number $w$ of common ones determines the target, which increases by one unit of $1-x^q$ for each additional one. When $x^q\ne1$ and $n<p$, at most one $0\le w\le z$ fits a given $k$ in a single fiber. Its contribution to $N(k)$ is $\binom zw$, where $u=z-w$. For $u,w\ge j$ the product of its binomial ratios at shifts $j,-j$ is
```math
                 F_j(w,u)=\prod_{i=0}^{j-1}
                     \frac{(u-i)(w-i)}{(u+i+1)(w+i+1)}.
```
Unoccupied fibers at $k$ can contribute to $N(k\pm j)$. Dropping them and using Cauchy–Schwarz gives
```math
         \frac{\sqrt{N(k+j)N(k-j)}}{N(k)}
                    \ge\mathbb E_k[\sqrt{F_j(w,u)}\,;\,u,w\ge j].         \tag{3}
```
If $x^q=1$ all the counts are the same and (1) holds directly.

For an explicit estimate at $0\le k\le m$ put
```math
 \begin{split}
  L&=n h+2q\ln2+2m(\ln2-H_{\rm bin}(k/m))+2\ln(m+1),
  \\ t&=\sqrt{(L+4\ln(n+1))/(2m)},\qquad s=m(1/4-t).
 \end{split}
```
Here $H_{\rm bin}(a)=-a\ln a-(1-a)\ln(1-a)$. Taking equal ordinary sums on the weight-$`k`$ layer of the first $m$ sites and shifting one mask by $q$ proves $N(k)/4^n\ge\binom mk^2/(4^n|S_n(x)|)\ge e^{-L}$. The second inequality uses $\binom mk\ge e^{mH_{\rm bin}(k/m)}/(m+1)$, also at the endpoints. Under two independent fair masks, each of $u,w$ is binomial $(m,1/4)$. The one-sided Hoeffding bound and conditioning on the match event show that both are at least $s$ except with probability $2(n+1)^{-4}$. For $1\le j\le s$, (3) and $\ln(1+y)\le y$ now give
```math
     \ln\frac{N(k+j)N(k-j)}{N(k)^2}\ \ge
                 \ -\frac{2j^2}{s-j+1}+2\ln(1-2(n+1)^{-4}).               \tag{4}
```
Indeed the loss per coordinate in $\ln F_j$ is at most $\sum_{i<j}(2i+1)/(s-j+1)$. Under the hypotheses of (1), $L=o(n)$, $s/n\to1/4$, and (4) proves the assertion.

## Local slope at a prescribed weight

On the same density-one set with $q=1$, suppose $h\to0$ and $\mathop{\rm ord}_p(x)>n^2$. For every fixed closed subinterval of $(0,1)$ and every $\lambda=k/n$ in that subinterval,
```math
             \ln N(k+1)-\ln N(k)=2\ln((1-\lambda)/\lambda)+O(\sqrt h),   \tag{5}
```
with a constant depending on the subinterval. The shifted-layer lower bound gives $\ln N(k)\ge2nH_{\rm bin}(\lambda)-nh-O(\ln n)$. At the mark's exact reciprocal nontorsion label of degree $d<n$, every matched pair satisfies $\bigl||A|+|B|-2k\bigr|\ll n\sqrt{\ln(2d)/d}$. On the small-support branch Dobrowolski's bound implies that this square root and $\ln(n)/n$ are $o(h)$ uniformly as $h\to0$. [Rigidity of weights and exact transfer](when-one-pair-of-centered-subset-sums-uses-many-sites.md#the-whole-profile-under-translation-by-an-integer-multiple-of-the-drift)

Give both masks independent Bernoulli digits of parameter $\lambda$. Within the match event, every individual mask pair has log mass $-2nH_{\rm bin}(\lambda)+O(n\sqrt{\ln(2d)/d})$. Therefore the probability of any event under the uniform matched law is at most $\exp(O(nh))$ times its unconditional biased probability. In this biased law $u$ and $w$ separately have binomial laws with parameter $(1-\lambda)^2$ and $\lambda^2$. Concentration gives $\mathbb E_k u/m=(1-\lambda)^2+O(\sqrt h)$ and $\mathbb E_{k+1}w/m=((k+1)/n)^2+O(\sqrt h)$, using the corresponding tilt at $k+1$. For instance take a sufficiently large constant times $\sqrt h$ in the tail bound and then integrate. Equation (2) proves (5).

## What is forced by curvature saturation

Set $k_0$ to the nearest integer to $n/2$. With $J$ as in the opening statement let $T_l=(J-|l|)/J^2$ for $|l|<J$. Discrete summation of second differences gives
```math
  \sum_{|l|\lt J}T_l\, n\ln\frac{N(k_0+l+1)N(k_0+l-1)}{N(k_0+l)^2}
  =\frac{n}{J^2}\ln\frac{N(k_0+J)N(k_0-J)}{N(k_0)^2}\to-8 .           \tag{6}
```
The limit follows from the two-sided rate estimate, since at the endpoints $2(\ln2-H_{\rm bin}(k/n))=(4+o(1))(J/n)^2$ and the rate error everywhere is $O(h+\ln(n)/n)$. The weights sum to one. The uniform lower bound (1) at $j=1$ shows that the weighted mean absolute deviation of these local curvatures from $-8$ tends to zero. For each fixed $\epsilon>0$ this gives unweighted convergence in measure through $|l|\le(1-\epsilon)J$; the remaining proportion is at most $\epsilon+o(1)$. Let $\epsilon$ decrease to zero.

The same conclusion holds on much shorter intervals. Let $e=-n^{-1}\ln\Pr(U_A=U_B)$ for the ordinary fair masks, $v=\sqrt{\ln(2d)/d}$ at the exact label, and $Q=\ln(n+1)/n$. For $\delta=|k/n-1/2|$ near zero, the all-layer and noise bounds with the tilt likelihood ratio retained give
```math
  -O(e\delta^2+v\delta+Q)\le
  -n^{-1}\ln(N(k)/4^n)-2(\ln2-H_{\rm bin}(k/n))-e\le O(Q).
```
For the lower side the noise factor in the collision rate is $(1-4\delta^2)/(1+4\delta^2)$, the weight displacement costs $O(v\delta)$, and the layer factor costs $O(Q)$. In (6) the additive $e$ cancels exactly between center and endpoints. Thus it suffices that $J/n$ divided by $v+\sqrt Q$ tend to infinity. In particular $J/n=e^A+O(1/n)$ is allowed for every fixed real $A>0$, since the degree exceeds every fixed power of $1/e$. [Collision and noise estimates on the original masks](the-collision-cost-at-the-transition-between-central-and-off-center-subset-sums.md#how-tilting-the-bit-weights-changes-the-collision-entropy)

In fact for almost every integer center in this interval the convergence holds simultaneously over all nonzero radii through $J$:
```math
   \sup_{1\le j\le J}
         \left|\frac n{j^2}\ln\frac{N(k-j)N(k+j)}{N(k)^2}+8\right|
                 \longrightarrow 0\qquad\text{in measure in }k.          \tag{7}
```
Apply (6) with radius $4J$. Its tent weights are $\gg1/J$ on the inner interval of radius $2J$, so the sum of the absolute errors in the one-step curvatures on that inner interval is $o(J)$. Extend those nonnegative errors by zero outside. Their centered maximal average exceeds any fixed $\epsilon>0$ at $o(J)$ points: from the finite collection of offending intervals choose a disjoint subcollection greedily by decreasing length. Every rejected interval meets a chosen one at least as long and lies in its threefold dilation. Thus the number of bad centers is at most three times the total length of disjoint selected intervals, bounded by $3o(J)/\epsilon$. For centers within $J$ of $k_0$ and radii through $J$, the $j$-step curvature is the triangular average of the adjacent curvatures and its absolute error is at most twice the centered maximal average. This proves (7). In particular for each fixed $t>0$ and $j=\lfloor t\sqrt n\rfloor$ the product ratio inside the logarithm tends to $e^{-8t^2}$ in measure on these intervals. They have $J/\sqrt n\to\infty$ under either width hypothesis.

One can recover more than the count. Put
```math
        C=\frac{u-w}{u+w}
```
and take $C=0$ when $u+w=0$. Then the unweighted average of $n\mathop{\rm Var}_k C$ tends to zero over the same integers $k$. Under the unconditional fair law both $u,w$ lie within $o(n)$ of $n/4$ except with probability exponentially small compared with $e^{-L}$. More precisely use simultaneous two-sided bounds with tolerance $t$ as in (4), increasing $4\ln(n+1)$ to $7\ln(n+1)$ if necessary. Conditional on each match, the resulting good event has probability at least $1-O(n^{-6})$ and the tolerances are $o(n)$ uniformly over the interval.

On the good event write
```math
 s_0=\sqrt{uw/((u+1)(w+1))},\qquad
 v=\tfrac12\ln(u(u+1)/(w(w+1))).
```
The two one-step binomial ratios are $s_0 e^{v}$ and $s_0 e^{-v}$. Tilt the good matched measure by $s_0$, renormalizing it to a probability $\pi$. The separate one-step fiber comparisons imply
```math
 \frac{N(k-1)N(k+1)}{N(k)^2}\ge
       (\mathbb E_k[s_0\,;\,\text{good}])^2
           \big(1+\mathop{\rm Var}_{\pi}v\big).                          \tag{8}
```
Indeed for independent $v,v'$ under $\pi$, the remaining factor is $\mathbb E \cosh(v-v')\ge1+\mathop{\rm Var}_{\pi}v$. On the good event $s_0=1-(4+o(1))/n$, and $|v|=o(1)$ uniformly. Use $\ln(1+\mathop{\rm Var}_{\pi}v)\ge\mathop{\rm Var}_{\pi}v/2$ for large $n$. Equations (6) and (8) at radius $2J$ now show that the unweighted average of $n\mathop{\rm Var}_{\pi}v$ on the inner interval of radius $J$ tends to zero. The quantity $v$ differs from $\ln(u/w)$ by $O(1/n)$ there, and $C=\tanh(\ln(u/w)/2)$. The latter function is Lipschitz. The density distortion of the tilt by $s_0$ is $1+O(1/n)$ on the good event, and $|C|\le1$ on the discarded event. Thus $n\mathop{\rm Var}_k C\to0$ as asserted. For comparison, assigning independent fair bits without conditioning gives $n\mathop{\rm Var} C\to2$ for fixed $q$: given $z=u+w$ the tied bits are fair and $\mathop{\rm Var}(C\mid z)=1/z$ for $z>0$.

This gives a possible uniform obstruction to slow growth: a fixed positive residual variance on the $1/n$ scale on a positive fraction of middle layers excludes the slow regime at the specified mesoscopic widths. It does not establish that such a residual variance always occurs.

## Growing orders attaining the coefficient eight

The constant eight in the every-prime statement (1) is attained along a sequence of growing orders at the exact middle. These orders are below $n$; the construction does not decide the case of order above $n^2$.

Let $\ell$ be an odd prime and let $y$ be a primitive $`\ell`$th root of unity. Use $q=1$ and $n=m\ell$ with $m$ even. Write $a_i,b_i$ for the numbers of sites in each mask in residue class $i$ modulo $\ell$, with respective totals $a,b$. Native equality is equivalent to
```math
     (b_i-a_{i-1})_{0\le i<\ell}=(b-k)e_0-(a-k)e_1 ,
```
where $i-1$ is cyclic. Indeed the only rational relation on $1,y,\ldots,y^{\ell-1}$ is their total sum, and both vectors have coordinate sum $b-a$. Thus $b_i=a_{i-1}$ for $2\le i<\ell$ and $k=b_1+a_{\ell-1}+\sum_{i=1}^{\ell-2}a_i$, while $a_0,b_0$ are free. The precise native count is consequently
```math
        N(k)=4^m[t^k](1+t)^{2m}
                 \left(\sum_{j=0}^m\binom mj^2 t^j\right)^{\ell-2}.      \tag{9}
```
For reduction at $x$ of order $\ell$ in the prime field, any nonzero difference of the two sides of the defining equality has norm at most $(4n)^{\ell-1}$ for $0\le k\le n$, by the triangle inequality at the unit-modulus conjugates. Thus (9) remains exact whenever $p>(4n)^{\ell-1}$. For each fixed $\ell$ the prime number theorem in the progression $1\bmod\ell$ gives such primes in $[2^{m\ell},2^{m\ell+1})$ for all sufficiently large even $m$.

Here is the exact middle curvature in the iterated limit. Normalize the polynomial on the right of (9) at one. Its coefficient law is the sum of a binomial $(2m,1/2)$ and $\ell-2$ independent variables $Y$ with masses $\binom mj^2/\binom{2m}m$. The latter is hypergeometric: count marked balls in a uniform sample of size $m$ among $2m$ objects, half marked. The total mean is $n/2$ and the total variance is
```math
                  V=m/2+(\ell-2)m^2/[4(2m-1)].
```
For fixed $\ell$ and $m\to\infty$, the centered law scaled by $\sqrt V$ tends to the standard normal. For the hypergeometric variables this follows directly by Stirling at $j=m/2+s\sqrt m$ for bounded $s$, giving masses asymptotic to $(2/\sqrt{\pi m})e^{-4s^2}$ uniformly on bounded intervals. The variance bound controls the complementary tails. The binomial follows by the same argument and independence gives the convolution limit.

At integer mean, let $\phi(t)$ be the centered characteristic function. It is real by symmetry. Its binomial factor bounds $|\phi(t)|\le|\cos(t/2)|^{2m}\le e^{-m t^2/4}$ for $|t|\le\pi$. After scaling $t=v/\sqrt V$ this dominates by a fixed Gaussian for each fixed $\ell$. The characteristic function limit and dominated convergence therefore give
```math
   1-\frac{N(n/2+1)}{N(n/2)}
      =\frac{\int_{-\pi}^{\pi}(1-\cos t)\phi(t)\,dt}
             {\int_{-\pi}^{\pi}\phi(t)\,dt}
      \sim\frac1{2V}.
```
The integrable majorant for the scaled numerator also has the factor $v^2/2$, since $V(1-\cos(v/\sqrt V))\le v^2/2$. By symmetry the limiting one-step normalized curvature is $-8\ell/(\ell+2)$ as $m\to\infty$. Now let $\ell$ run through unbounded primes and choose $m$ sufficiently large for each. The exponent $h$ tends to zero because $|S_n(x)|\le(m+1)^\ell$, and the normalized curvature tends to $-8$ as claimed.

## Exact one-step limit on high-order reductions of full-degree radicals

Fix a nontorsion algebraic unit $\beta$, an even positive integer $m$, and suppose its ordinary width-$`m`$ support has size $K_m<2^{m/2}$. Sample two independent fair width-$`m`$ words $D,E$, conditional on their ordinary sums at $\beta$ agreeing. Put
```math
                 z_m=\frac1m\mathbb E\#\{i:D_i=E_i\}
```
under this conditional law. There are arbitrarily large primes $p$, indeed a positive proportion of the primes on each dyad $[2^{m\ell},2^{m\ell+1})$ for all sufficiently large prime $\ell$, with a multiplier $x$ of order above $p^{1/3}$ such that at $n=m\ell$, $q=1$, $k_0=n/2$,
```math
        \lim_{\ell\to\infty}n\ln\frac{N(k_0+1)N(k_0-1)}{N(k_0)^2}
                       =-4/z_m .                                        \tag{10}
```
The ordinary support at these marks equals $K_m^\ell$. The width $m$ and source $\beta$ are fixed before taking this limit. Formula (10) resolves the single-integer difference; a twice differentiable limiting macroscopic rate on its own would not imply (10).

Choose $\alpha^\ell=\beta$ of relative degree $\ell$ over $K=\mathbb Q(\beta)$, as holds for all sufficiently large prime $\ell$ by the norm argument for radicals. Split each word into its $\ell$ residue classes of exponents modulo $\ell$. The classes are separate coordinates over $K$ in the basis of powers of $\alpha$. Write $U(C)$ for the ordinary width-$`m`$ value of a class at $\beta$. The interior pairs $(A_i,B_{i+1})$ with $1\le i\le\ell-2$ must satisfy $U(A_i)=U(B_{i+1})$. In the remaining two coordinates the match imposes
```math
         b-k=U(B_0)-\beta U(A_{\ell-1}),\qquad
         a-k=U(A_0)-U(B_1).
```
Here $a,b$ are the total two weights. Fix the four boundary masks; the two right sides must be rational integers. Subtracting the boundary counts from these integers leaves a fixed vector $\delta$ such that the sum of the $L=\ell-2$ interior weight pairs has to equal $k v+\delta$, where $v=(1,1)$. Boundary choices giving the same vector are counted with their multiplicity.

Let $X=(|D|,|E|)$ have the single conditional trial law above. Its support contains $0,v$ and is symmetric about $mv/2$ by complementing both words. It is also invariant under interchange of the coordinates. Write $\Lambda$ for the group generated by its support, of real rank one or two. Only boundary vectors $\delta\in\Lambda$ can contribute since $v\in\Lambda$, and the empty boundary contributes $\delta=0$. Let $T$ be the number of possible single-lane word pairs. For each $j$ the count $N(k_0+j)/T^L$ is the sum, over the retained boundary vectors, of the probabilities that $L$ independent copies of $X-mv/2$ sum to $jv+mv+\delta$. Evenness of $m$ keeps every target in $\Lambda$.

On the real span of $\Lambda$ let $\Sigma$ be the covariance of $X$, positive definite there, and let $\phi(t)$ be the characteristic function of $X-mv/2$. On the dual torus $\phi$ is real and even. It has modulus one only at the identity because the original support contains zero and generates $\Lambda$. Also $\phi(t)=1-t^\top\Sigma t/2+O_m(|t|^4)$ near zero. The additional boundary factor in Fourier inversion is $g(t)=\sum_{\delta}\exp(-it\cdot(mv+\delta))$, with $g(0)>0$. Integration of $\phi(t)^L g(t)e^{-ij t\cdot v}$ against normalized Haar gives the desired sum. Outside a fixed small ball its absolute value is exponentially small in $L$. Inside, the substitution $t=s/\sqrt L$ gives Gaussian domination and a positive leading coefficient for the integral at $j=0$.

For the centered second difference $N(k_0+1)+N(k_0-1)-2N(k_0)$ the integrand gains the factor $2\cos(t\cdot v)-2$. After multiplication by $L$ and division by the value at $j=0$, dominated convergence gives $-v^\top\Sigma^{-1}v$. In the odd difference the extra sine factor integrates to zero against the constant $g(0)$ by symmetry. The remainder $g(t)-g(0)=O_m(|t|)$ shows that the odd difference divided by $N(k_0)$ is $O_m(1/L)$. The logarithmic centered difference therefore has the same leading term as the ordinary normalized centered difference. By interchange symmetry $v$ is an eigenvector, hence $v^\top\Sigma^{-1}v=4/\mathop{\rm Var}(|D|+|E|)$. This remains true in rank one with the inverse taken on its span. Conditional on the signed difference word, each tied bit is independently fair and the total count has conditional mean $m$ and conditional variance equal to the number of ties. Thus $\mathop{\rm Var}(|D|+|E|)=mz_m$. Since $n/L\to m$, this proves (10) over the number field.

For transfer on a dyad $[X,2X)$ with $X=2^{m\ell}$, take primes splitting in the normal closure of $K$. Exclude those congruent to $1\bmod\ell$, at most $O(X/(\ell\ln X))$ by Brun–Titchmarsh, so raising to $\ell$ is invertible modulo each remaining prime. Reducing $\beta$ and taking the unique $`\ell`$th root provides a marked reduction of $\alpha$. The reductions of $\beta$ of order at most $(2X)^{1/3}$ occur at $O_\beta(X^{2/3})$ primes by the norms of $\beta^i-1$; deleting these ensures the required order. For each root label over $K$, the ordinary native support is $K_m^\ell$ by the coordinate decomposition. Keep one binary representative per native value together with its weight. There are at most $(n+1)K_m^\ell$ records. Testing the differences of ordinary values and all pairs in the centered equations for $k_0,k_0\pm1$ removes at most $K_m^{2\ell}n^{O_\beta(1)}=o(X/\ln X)$ primes: each nonzero norm has logarithm $O_\beta(n\ln n)$ since the degree is $O_\beta(\ell)$, the measure is fixed, and the polynomial degree and coefficient one-norm are $O(n)$. Thus all native counts, including their multiplicities, transfer on a positive proportion of each indicated dyad. [Full-degree radicals, high-order prime sieve, and word counts](isolation-of-centered-subset-sums-without-changing-the-worst-growth-exponent.md#a-coordinate-restriction-at-every-width) · [Brun–Titchmarsh, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36)

## The tie fraction at a small-measure source

Write $H=\ln M(\beta)$. Uniformly over nontorsion algebraic units in every signature, for sufficiently small positive $H$,
```math
       0\le\limsup_{m\to\infty}(z_m-1/2)
                  \ll \sqrt H\exp[-\pi^2/(4\mathrm e H)].                \tag{11}
```
In fact $z_m\ge1/2$ at every finite width: given equal ordinary endpoints, the two words are independent draws from the same endpoint fiber, so the conditional tie probability at a site is $p_i^2+(1-p_i)^2\ge1/2$.

For $0\le s\le1/128$ give each site of the two fair masks correlation $s$, independently between sites. Write $\rho_s$ for the resulting ordinary match probability. Condition the $s=0$ law on the match. Its tilt factor at a pair with $z$ tied sites is $(1+s)^z(1-s)^{m-z}$. Jensen's inequality gives
```math
       (z_m-1/2)\ln((1+s)/(1-s))
           \le m^{-1}\ln(\rho_s/\rho_0)-\tfrac12\ln(1-s^2).               \tag{12}
```

To bound $\rho_s$, the one-site difference characteristic function at angle $t$ is $\phi_s(t)=1-(1-s)\sin^2(t/2)$. It satisfies $0\le\phi_s(t)\le e^{-(1-s)t^2/4}$ on $[-\pi,\pi]$. Here are explicit constants for this comparison. Write $w=|t|/2$, $a=1-s$. For $w\le9/10$ use $\sin^2 w\ge w^2-w^4/3$ and $e^{-aw^2}\ge1-aw^2+a^2w^4/2-a^3w^6/6$. Their comparison follows from $a/2-a^2w^2/6\ge (127/128)/2-(9/10)^2/6>1/3$. For $9/10\le w\le\pi/2$, integrating $\tan w\ge w+w^3/3$ gives $\cos^2 w\le e^{-w^2-w^4/6}$. Thus $e^{-w^2}-\cos^2 w\ge e^{-\pi^2/4}(1-e^{-(9/10)^4/6})>1/128$. This covers the increment $s\sin^2w$ in $\phi_s$.

For any positive integer $r$ put $\sigma^2=(1-s)r/2$ and $D_a=\sum_{j\in\mathbb Z}e^{-j^2/(2a^2)}$. The finite native power-progression Gaussian estimate gives
```math
           -m^{-1}\ln\rho_s\ge
                r^{-1}\ln(D_\sigma/D_{\sigma e^{-rH}}).                   \tag{13}
```
In that argument split the sites at a stabilized power $k=re$, where $e=[\mathbb Q(\beta):\mathbb Q(\beta^k)]$, and apply Hölder to $r$ groups. On each resulting progression the one-site factor raised to $r$ has Gaussian upper envelope $e^{-\sigma^2 t^2/2}$, just as for the fair binary comparison with its original variance. The centered discrete Gaussian characteristic function majorizes this envelope by pairing opposite terms in its Poisson expansion. The progression bound on its relation-lattice mass uses $M(\beta^k)=e^{rH}$. Dropping the nonnegative rank term gives (13). [Triangular Gaussian and independent progressions, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

At the fixed unit, the embedding box bound gives $\limsup_m-m^{-1}\ln\rho_0\le\limsup_m m^{-1}\ln K_m\le H$. Choose $r$ nearest to $1/(2H)$. By Poisson summation the loss from $H$ on the right of (13) is $O(H\exp[-(1-s)\pi^2/(2\mathrm e H)])$, since $r e^{-2rH}=1/(2\mathrm e H)+O(H)$. With $s=\sqrt H\exp[-\pi^2/(4\mathrm e H)]$ the factor $e^{O(s/H)}$ is bounded. Equation (12) now gives (11).

For an unconditional instance take Lehmer's degree-ten Salem number $\tau$. At $s=1/250$ and $r=3$, the finite Gaussian ratio in (13) and (12) give
```math
             \limsup_{m\to\infty} z_m < 0.502218395 .
```
The numerical certificate isolates the expanding root by ball arithmetic and bounds the Gaussian tails by geometric series. At these real Salem powers $\lim m^{-1}\ln K_m=\ln\tau$: the real subset sums fill their range with consecutive gaps at most one since $1<\tau<2$, and the fixed embedding box gives the upper bound. Hence the condition $K_m<2^{m/2}$ holds for all sufficiently large $m$. On choosing successive even $m\to\infty$ and sufficiently large radical primes $\ell$, (10) gives high-order prime-field marks of positive limiting ordinary support exponent $\log_2\tau=0.2342\ldots$ whose normalized middle curvature has upper limit below $-7.96466247$ and lower limit at least $-8$. This example leaves less than $0.03534$ between the slow-sequence coefficient and the curvature of these explicit positive-growth families. [Ball-arithmetic certificate](verify_middle_curvature_at_lehmers_number.py)
