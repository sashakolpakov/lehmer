# A single shrinking annulus for the binary sum problem in a prime field

For an odd prime $p$ let $n=\lceil\log_2p\rceil$. For $x\ne0$ put
```math
 U_x(h)=\prod_{i\lt n}|\cos(\pi h x^i/p)|,\qquad
       N(p,x)=\#\left\{h:
         p^{-1/2}e^{-n^{-1/4}}\le U_x(h)\le p^{-1/2}\right\}.
```
Lehmer's conjecture is equivalent to the existence of $c>0$ such that, on a set of primes of relative density one, every $x$ of order greater than $(\log_2p)^2$ satisfies $N(p,x)\le p^{1-c}$. For the normalized binary affine walk $Wf(z)=(f(xz)+f(xz+1))/2$, this counts, with multiplicities, the eigenvalues of $`p(W^n)^*W^n`$ in the single interval
```math
                         [\,e^{-2n^{-1/4}},1\,].                         \tag{1}
```
One may replace $1/2$ in the exponent of $p$ in the definition of $N$ by **any one prescribed** real $0<a<1$. One may also replace $1/4$ in the exponent of $n$ by any one fixed $0<b<1/2$. All parameters are fixed before the primes or multipliers are chosen. The final section also allows relative width of order $(\log n)^2/n$. The positive power saving for even one such annulus remains open.

The equivalence still holds if the test is restricted to the following multipliers. Prescribe any $1\le J(n)=o(n)$, $\omega(n)\to\infty$ and $0<t_n<1$ tending to one. At every $1\le j\le J(n)$ require $B_{1/2}(x^j)\le n^{\omega(n)}$ and $\max_{h\ne0}U_{x^j}(h)<t_n$, where $B_t$ counts frequencies of amplitude at least $t$. Thus the implication back to Lehmer only needs the annulus estimate for multipliers whose large amplitudes are already scarce at all these powers.

## The implication from ordinary growth

Under Lehmer the finite-field counting theorem gives at least $p^\delta$ ordinary subset sums on a relative-density-one set of primes, uniformly over these marks. Changing the convention at the endpoint of the word changes support by at most a factor of two. Exponential support gives a dissociated sublist of at least $c_\delta n$ sites by Sauer–Shelah applied to lexicographically minimal representatives. The concentration bound from translating a dissociated set and applying Hölder to its cosine moments implies a uniform power saving for *all* frequencies with amplitude at least $\exp[-a'n\log2]$, for any fixed $a'<1$. Take $a<a'<1$ to include the annulus and absorb its shrinking lower edge and the rounding of $n$. The constants can depend on $a$. [Finite-field counting theorem](https://arxiv.org/pdf/1810.13363#page=3) · [Dissociation and the Fourier upper tail, estimate (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md)

## Preparing a counterexample to an annular saving if Lehmer fails

Fix $0<a<1$, $0<b<1/2$ and a proposed saving $c>0$. Set $\varepsilon=n^{-b}$. Assume there exist nontorsion units with arbitrarily small positive log Mahler measure. Choose one such unit $\beta$ and then a fixed length $m$ for which $\log |S_m(\beta)|/(m\log2)$ is as small as needed below. This uses the native upper bound $|S_m(\beta)|\le (1+2m)^{[\mathbb Q(\beta):\mathbb Q]}M(\beta)^{m-1}$. With normalized Haar measure on the character torus of $\mathbb Z[\beta]$, write
```math
   u_m(\chi)=\prod_{i\lt m}\left|\cos(\pi\theta_i)\right|,\qquad
   \chi(\beta^i)=e^{2\pi i\theta_i},\qquad
   z_m(s)=\int u_m^s,\qquad \mu_m(s)=-(\log z_m)'(s).
```
Let $`\delta_m=-\log z_m(2)/(m\log2)`$ in this note. It can be made arbitrarily small because $z_m(2)$ is the collision probability and is at least $1/|S_m(\beta)|$. Take it smaller than $\min(c/4,a/4,(1-a)/8)$. At $s=0$ the right derivative gives $\mu_m(0)=m\log2$, since each single phase is uniform. The logarithmic singularities are integrable, giving continuity from the right. Relative entropy of the density $u_m^2/z_m(2)$ gives $2\mu_m(2)\le-\log z_m(2)$. Consequently there exist $0<s_0<2$ and $0<f<1$ such that
```math
      f\mu_m(s_0)+(1-f)\mu_m(2)=a m\log2,\qquad f+\delta_m<1 .
```
Indeed as $s_0\downarrow0$ the required $f$ tends to $(a-v)/(1-v)\le a$, where $v=\mu_m(2)/(m\log2)<a$.

On each dyad choose a prime $\ell\sim(\log_2 X)/m$ and a root $\gamma^\ell=\beta$. The $\ell$ residue classes of the exponents modulo $\ell$ are independent over $\mathbb Q(\beta)$, since $\gamma$ has relative degree $\ell$ for large $\ell$. Their lengths $r_i$ in the first $n$ sites equal $m$ except at $o(\ell)$ classes, with all lengths differing by at most one. Give $\lfloor f\ell\rfloor$ classes exponent $s_0$, and the others exponent $2$. Denote these exponents by $s_i$. This gives two different positive weights on the same binary word at the same frequency. On a positive proportion of primes, reductions $x$ have the required order and meet all the additional tests in the introduction. On them $\log|S_n(x)|/n$ can be made arbitrarily small by the initial choice of $\beta,m$. [Power basis, prime selection and bounds for the other powers](how-far-a-slow-binary-multiplier-can-hide-its-large-fourier-amplitudes.md)

## Prescribing small changes under shifts of the frequency

Write $g(v)=-\log|\cos(\pi v)|$ and $L(h)=-\log U_x(h)$. Choose a number $\lambda$ with $1/2+b<\lambda<1$, and put $R=\lfloor n^\lambda\rfloor$. Then $R=o(\ell)$, $R\log n=o(n)$ and $R\varepsilon/\sqrt n\to\infty$. For $0\le j<R$ the exact identity
```math
       L(x^{j+1}h)-L(x^jh)=g(hx^{n+j}/p)-g(hx^j/p)                   \tag{2}
```
allows a small adjustment after the main word is sampled. Auxiliary restrictions below involve only the first $R$ sites and the next $R$ sites after the word, and some of the sites on their residue classes. All final counts in (1) concern the original width $n$.

Choose a sufficiently small fixed $`u_*>0`$ with $`u_*<1/4`$ and put $`A=g(u_*)`$. Multiply the sampling weight by smooth factors between zero and one at these $2R$ sites. At the starting sites their support, on the positive local branch of $g$, requires $g(v)\in[A,A+\varepsilon/8]$. At the final sites require $g(v)\in[A+\varepsilon/2,A+5\varepsilon/8]$. Choose the bumps to equal one on the middle third of each interval. Each increment in (2) on the supported frequencies is now between $3\varepsilon/8$ and $5\varepsilon/8$.

On every touched residue class insert further fixed smooth factors at its original sites that equal one near phase zero and vanish outside $|v|<1/4$ in centered phase. Choose $`u_*`$ so small that these restrictions coexist with the two bumps. Here are the details. A class contains at most one starting site and one final site since $R<\ell$. In classes with both, their evaluations in the native character torus have coordinates $\chi(1)$ and $\chi(\beta^k)$ for some $k\ge1$ in a fixed finite list. These two coordinates give a surjection of real Lie algebras onto $\mathbb R^2$, because a nonzero power of the nontorsion unit $\beta$ cannot be rational. One chosen coordinate gives a surjection onto $\mathbb R$. Choose a bounded linear right inverse for each of the finitely many patterns. For $`u_*`$ sufficiently small, lifting the two phase targets through this inverse gives all original phases in the neighborhood where the further factors equal one. A ball of radius $c_{\beta,m}\varepsilon$ centered at the lift stays in that neighborhood and the middle parts of the selected bump intervals, on decreasing the constant as necessary. Each touched class therefore retains native Haar mass at least $`c_{\beta,m,u_*}\varepsilon^{[\mathbb Q(\beta):\mathbb Q]}`$. On its support the log loss of the class is bounded by a constant depending only on $m$. There are $O(R)$ such classes. Denote the entire product of extra factors by $G$.

## Transferring the weighted moments

For a real auxiliary tilt $z$ near zero, use the weight $G\prod_{i<\ell}u_i^{s_i+z}$, where $u_i$ is the amplitude on class $i$. Write $`Z_*(z)`$ for its expectation on the native torus and $Z_{p,x}(z)$ for its expectation over $h$ at the reducing root. The native expectation is a product over the classes, including the bumps in the factors they affect. For some fixed $\rho,\eta>0$, outside $O(X^{1-\eta})$ dyadic primes,
```math
       \sup_{|z|\le\rho,\ z\ {\rm real}}
          \left|Z_{p,x}(z)/Z_*(z)-1\right|\le e^{-\eta n}              \tag{3}
```
at every reducing root. The inequality uses a uniform absolute Fourier series majorant, even at the small positive tilt $s_0$.

In detail, let $a_k(s)$ be the Fourier coefficients of $|\cos(\pi v)|^s$. The beta integral, or integration by parts on the positive cosine half-period, gives $a_{-k}=a_k$ and
```math
       (s+2k+2)a_{k+1}(s)=(s-2k)a_k(s),\qquad k\ge0 .
```
On a compact interval of positive $s$ with lower endpoint $s_{\min}$ this gives $|a_k|\le C(1+|k|)^{-1-s_{\min}}$, by taking logs of the ratio at large $k$. Hence the series with weight $\log(2+|k|)$ converges uniformly. For $0<s_0<2$, the coefficients at positive $k$ alternate, starting with $a_1>0$. Evaluating the series at $v=1/2$ shows $\sum_k|a_k(s_0)|=2a_0(s_0)\le2$. At $2$ the sum is one. Thus by shrinking $\rho<s_0/2$, the products of the sums of coefficient suprema over $s_i+[-\rho,\rho]$ cost at most $\exp(n(f\log2+o_{\rho\to0}(1)+o_{n\to\infty}(1)))$. There are $fn+o(n)$ small-tilt positions. Each bump has Fourier coefficients bounded by $C\varepsilon^{-C}/(1+k^2)$ by two integrations by parts, with fixed $C$; there are only $O_{\beta,m}(R)$ bumps. Their combined extra cost, also allowing one factor weighted by $\log(2+|k|)$, is $\exp(O(R\log n))=\exp(o(n))$.

Expand independently all the site weights and bumps. A tuple of Fourier indices contributes an extra modular term only if its integer polynomial of degree below $n+R$ is nonzero at $\gamma$ but zero at some reducing root. The number of dyadic primes that can do this is bounded by the log of its absolute norm divided by $\log X$, hence by $O_{\beta,m}(1+\sum_i\log(2+|k_i|))$. Multiplying the preceding Fourier majorants and summing bounds the dyadic sum of the suprema of the **absolute** errors by $\exp(n(f\log2+o_{\rho\to0}(1)+o_{n\to\infty}(1)))$. At $z=0$ the untouched native factors contribute at least $`\exp[-n\delta_m\log2-o(n)]`$, since $z_m(s_0)\ge z_m(2)$. Each touched factor costs at most $O(\log n)$ in the negative log, by the ball just constructed. On the real interval the untouched factors vary continuously, and the touched log losses are bounded. Thus the native lower bound persists up to $\exp[-O_{\beta,m,s_0}(\rho n)-o(n)]$. Now $`f+\delta_m<1`$ and $\log X=n\log2+O(1)$. Markov's inequality proves (3), choosing $\rho$ sufficiently small. This uses the same prime-divisor averaging as the complex moment comparison for a common tilt. [Moment comparison and the ordinary collision annulus](where-the-collision-mass-lies-when-the-largest-fourier-amplitudes-disappear.md#comparing-complex-moments-at-the-actual-prime)

## Hitting the prescribed interval at the original width

Let $`D_n(z)=-(\log Z_*)'(z)`$. At $z=0$ the untouched classes give $D_n(0)=a\log p+o(n)$ after accounting for the lengths and the $O(R)$ touched classes. The derivative $-D'_n(z)$ is the sum of the tilted class variances. It lies between positive constant multiples of $n$ on a smaller fixed real interval about zero. The untouched length-$`m`$ classes have positive variance at both tilts. The touched log losses are bounded on their supports. Consequently there is a real $z_n=o(1)$ giving exactly
```math
                     D_n(z_n)=a\log p-R\varepsilon/8 .
```
Under the modular probability on $h$ proportional to $G\prod_i u_i^{s_i+z_n}$, all but $o(1)$ of the mass has $|L(h)-D_n(z_n)|\le R\varepsilon/16$. Indeed use (3) at $z_n$ and $z_n\pm t$. Taylor's formula bounds each centered exponential moment by $(1+O(e^{-\eta n}))\exp(Cnt^2)$ for small positive $t$. Taking $t$ a sufficiently small multiple of $R\varepsilon/n$ proves the assertion since $R^2\varepsilon^2/n\to\infty$. The deterministic centering used for this bound is the native $D_n(z_n)$.

All the weights are bounded by one. At least $`p Z_{p,x}(z_n)(1-o(1))\ge p^{1-\delta_m-o(1)}`$ distinct starting frequencies therefore lie below the target loss $a\log p$ and within $3R\varepsilon/16$ of it. At each such start, (2) raises the loss by at least $3\varepsilon/8$ and at most $5\varepsilon/8$ for $R$ consecutive shifts. Some shifted frequency has loss in $[a\log p,a\log p+\varepsilon]$. Each output arises from at most $R+1$ starts, because the shift is multiplication by a power of $x$. We have proved
```math
 \#\{h:p^{-a}e^{-n^{-b}}\le U_x(h)\le p^{-a}\}
                         \ \ge\ p^{1-\delta_m-o(1)}.                        \tag{4}
```
Since $`\delta_m<c/4`$, this violates the proposed saving on a positive proportion of every large dyad, including among the spectrally restricted marks. This proves the converse. The unconditional dissociation estimate currently gives an upper bound with saving $\exp[-c_a n(\log\log n/\log n)^3]$ for this annulus under the indicated order cutoff. Replacing this by $p^{-c}$ in the fraction of frequencies is precisely the missing estimate. [Known dissociation bound and its consequence for the upper tail](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md)

## Thinner prescribed intervals

The same equivalence holds with $n^{-b}$ replaced by any prescribed $0<\varepsilon_n\to0$ such that $n\varepsilon_n/\log n\to\infty$. For example one may take $\varepsilon_n=(\log n)^2/n$ in (1) and (4), replacing their occurrences of $n^{-1/4}$ and $n^{-b}$ respectively. Here one needs some starting frequencies in a short interval below the target. Set
```math
             R=\left\lfloor\sqrt{\frac{n}{\varepsilon_n\log n}}\right\rfloor .
```
Then $R\varepsilon_n\to\infty$ and $R\log n=o(n)$. The bump construction still costs $\exp(o(n))$ since $\log(1/\varepsilon_n)\le\log n$ eventually. Its allowed total increase of loss may now be smaller than $\sqrt n$.

For this choice, (3) holds on a fixed **complex** disk about zero on decreasing its radius. The Fourier recurrence gives the same summable supremum bound there, by expanding the log modulus of its coefficient ratio for large $k$ uniformly on compact subsets of $\Re s>0$. The sums of the coefficient suprema still tend to their real-center sums as the radius shrinks. Each untouched class has a nonzero native moment on a small common disk by continuity. In each touched class the loss $Y=-\log u_i$ is bounded by a fixed constant on the bump support. Relative to its normalized real-center weight the factor $\mathbb E e^{-zY}$ therefore differs from one by $O_{\beta,m}(|z|)$ uniformly over all bump widths and configurations. This supplies a zero-free disk and bounded first three derivatives of the log for every normalized touched factor. It also gives the same uniform lower bound on the unnormalized product as before, up to $\exp[-O(|z|n)]$.

At the same real tilt $z_n$, the Berry–Esseen argument for the finite-block moments now gives a distribution-function error $O(n^{-1/2})$ for $(L-D_n(z_n))/\sqrt{-D'_n(z_n)}$. In fact all normalized class factors have uniformly bounded third log derivatives, the total variance is comparable to $n$, and (3) transfers their characteristic function with exponentially small error on a fixed complex neighborhood. Taylor expansion and smoothing through frequency $c_1\sqrt n$ give the stated bound. [Characteristic-function comparison and smoothing proof](where-the-collision-mass-lies-when-the-largest-fourier-amplitudes-disappear.md#from-moments-to-an-interval-of-fixed-width)

The centered interval of radius $R\varepsilon_n/16$ thus has modular tilted probability at least a fixed positive multiple of $\min(1,R\varepsilon_n/\sqrt n)$ for all large $n$. Its normal mass has this order and $R\varepsilon_n\to\infty$ makes the distribution-function error negligible. The lost factor is only polynomial in $n$. The same crossing and preimage bound yield (4) with $\varepsilon_n$, for the exact one-sided interval at $p^{-a}$.

## Simultaneous targets at the same multiplier

In the converse one can prescribe an entire compact interval $[a_0,a_1]\subset(0,1)$. On the **same** positive proportion of primes, the **same** reducing mark satisfies (4) for every $a$ in this interval. First make $\delta_m$ small in terms of $a_0,1-a_1,c$. Choose one $s_0$ with $\mu_m(s_0)/(m\log2)>a_1$ close enough to one that the required fractions $f(a)$ are uniformly bounded above by some $f_1<1-\delta_m$. For each integer $k=\lfloor f(a)\ell\rfloor$, give the first $k$ classes the tilt $s_0$. There are only $O(n)$ choices of $k$. Their prime exceptions in (3) have a common power saving, so taking their union still leaves a positive proportion of the dyad. The bumps are independent of $a$. The $o(n)$ discrepancy in the initial centering is uniform over these choices. The subsequent real tilt varies continuously and the transfer estimate is uniform over it. This proves the claim, with $\varepsilon_n$ also allowed as in the preceding section.

There is a counting limit on the precision of such a construction. The disjoint log-amplitude bands of width $\varepsilon_n$ with targets in this fixed interval number $\asymp n/\varepsilon_n$. If each contains at least $p^{1-d}$ frequencies of one multiplier, then necessarily $(n/\varepsilon_n)p^{-d}=O(1)$, since the full spectrum has only $p$ frequencies. At the widths proved here, the number of disjoint bands is subexponential in $n$. An unconditional construction achieving this same uniform lower count at width $p^{-e}$ for some $e>d$ on hypothetical low-measure inputs would contradict that finite count. The present moment comparison and frequency shifts do not reach that precision.
