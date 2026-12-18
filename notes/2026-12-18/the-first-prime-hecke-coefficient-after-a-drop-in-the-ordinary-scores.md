# The first prime Hecke coefficient after a drop in the ordinary scores

For a minimal polynomial $P$ of a nontorsion algebraic unit, let $d=\deg P$, $H_P=\ln M(P)$ and let $P^{[m]}$ have the powered conjugates as roots, retaining multiplicities. Put $G_m=\min_P 2^d\lVert P^{[m]}\rVert_1$, where the norm sums the absolute coefficients. Fix $0<s\le\ln 2$. The level-two selector has bits $c_m=\mathbf1_{m\ {\rm odd}}\mathbf1_{G_m\ge e^{sm}}$ and positive Lambert coefficients $a_j=\sum_{m\mid j}mc_m$. At every odd prime $\ell$, $a_\ell=1+\ell c_\ell$. The full selector gives the weight-two Eisenstein coefficient $1+\ell$. The first possible discrepancy on a prime can be localized without testing any powered polynomials.

Write $h=\inf_P H_P$. For $h<s\le\ln 2$, define

~~~math
 T=\min_{H_P\lt s}\frac{d\ln 2}{s-H_P}
~~~

and choose any polynomial attaining this minimum, of degree $d$. A fixed competitor bounds the degrees and measures of all improvements, so a finite coefficient box suffices for attainment. Every odd index through $T$ survives. Fix $0<\gamma<1/3$ and put $z=d^{-\gamma}$. In the interval

~~~math
                 ( (1+z)T,\ (1+2z)T ],
~~~

the proportion of primes with $a_\ell=1+\ell$ is $O_{\gamma,\epsilon}(d^{-1+3\gamma+\epsilon})$ for every $\epsilon>0$ and sufficiently large $d$. In particular the first prime whose coefficient differs from the Eisenstein coefficient lies in $(T,(1+2z)T]$. When $h$ is unattained and $s\downarrow h$, all choices of minimizing degree tend to infinity by finiteness in bounded degree. This includes $s\downarrow0$ under the zero-gap hypothesis. The estimate upgrades the known transition for integer indices to a shrinking interval of primes. Integer density alone loses a factor of order $\ln T$, which can depend on the distance $s-H_P$. [Transition for the integer indices](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md)

More precisely, fix $0<\eta<1/3$. The first omitted prime is at most

~~~math
                   T+2d^\eta(T/\sqrt d+T^{2/3}).
~~~

When $T\ge d^{3/2}$, the relative interval needed is $O(d^{-1/2+\eta})$. The same refined bound with $M$ in place of $T$ holds for the level-31 statement below.

There is also an estimate conditional on the single possible first omission in the original level-31 product. Here $c_m=(G_{4096m}/1024)\bmod 2$, the benchmark has $c_m=\mathbf1_{31\nmid m}$, and $M$ is the first missing index prime to 31. Take any winner of degree $d$ at $4096M$. With $T$ replaced by $M$, the same upper bound holds for the proportion of primes in the displayed interval with $a_\ell=1+\ell$. For large $d$, the first prime away from 31 whose coefficient differs lies in $[M,(1+2z)M]$. This gives a uniform implication from the degree of a hypothetical winner. Whether such a winner exists remains open. [Original parity and benchmark](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## A prime mean square for the coefficient excess

Fix a positive integer $A$ and fixed bounds $H_P\le H_0$, $d\le C X$. Let $I=(X,X+W]$ with $X^{2/3}/C\le W\le X$ and $X/W\le Cd$. For sufficiently large $d$,

~~~math
 \frac1{\#\{\ell\in I:\ell\text{ prime}\}}
 \sum_{\substack{\ell\in I\\\ell\text{ prime}}}
 \left(\frac{\ln\lVert P^{[A\ell]}\rVert_1-A\ell H_P}{d}\right)^2
   \ll_{A,C,H_0,\epsilon} d^\epsilon (d^{-1}+W^{-1}).                 \tag{1}
~~~

The constants are uniform in the start of the interval even when $\ln X$ exceeds every fixed power of $d$. We use the short interval prime number theorem, which gives $`\#\{\ell\in I\}\sim W/\ln X`$ in the stated range and follows from the classical exponent $7/12$ with a fixed positive margin. [Huxley's theorem](https://doi.org/10.1007/BF01418933) · [Statement of the short interval asymptotic](https://math.mit.edu/~drew/MITNT/KaisaMatomakiSlides.pdf#page=11)

For conjugates $\alpha_i$ let $w_i=\min(|\alpha_i|,|\alpha_i|^{-1})\alpha_i/|\alpha_i|$. Define $s_j=d^{-1}\sum_iw_i^j$ for positive $j$. The average of the Poisson probability measures with parameters $w_i$, using point masses on the boundary, has moments $s_j$. The angle difference of two independent samples thus has a probability distribution $\nu$ on $\mathbb R/\mathbb Z$ whose moments are $b_j=|s_j|^2$, $b_0=1$, $b_{-j}=b_j$. For every fixed $D>0$ the discriminant bound gives

~~~math
                 \sum_{j\le d^D} b_j/j\ll_{D,H_0}\ln(2d)/d.          \tag{2}
~~~

Indeed, smoothing the logarithm of the discriminant with radius $r=\exp(-1/d^{D+1})$ costs $O(1/d)$ after division by $d^2$ for $D\ge1$ on the off-diagonal terms, and the diagonal costs $d^{-1}\ln(1/(1-r))$. The unsmoothed off-diagonal cost is at most $2H_P/d$. Expanding the smoothed logarithm bounds $\sum_{j\ge1}r^jb_j/j$, which gives (2) (increase $D$ to at least one). For $E_m=\ln\lVert P^{[m]}\rVert_1-mH_P\ge0$, circle smoothing with parameter $e^{-1/d}$ and the coefficient Cauchy–Schwarz inequality give

~~~math
 \frac{E_m}{d}\ll \frac{\ln(2d)}d+
                  \sum_{k\le d^2}\frac{|s_{km}|}{k}.                 \tag{3}
~~~

The discarded tail of $\sum e^{-k/d}/k$ is $O(e^{-d})$. Thus it suffices to bound the average of $\sum_{k\le d^2} b_{Akm}/k$ in each case below, since squaring (3) costs only another logarithm by Cauchy–Schwarz. [Discriminant and coefficient estimates for arbitrary smoothing radii](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-finite-gcd-bound-and-relative-accuracy-near-the-square-root-of-the-degree)

### Intervals with moderately large starting point

For $B=\min(d,\lfloor W\rfloor)$, averaging over all integers $m\in I$ gives

~~~math
 \underset{m\in I}{\mathop{\mathrm{avg}}}\ b_{Akm}
       \ll B^{-1}\left(1+\sum_{1\le h\le 2B}b_{Akh}\right).
~~~

To see this, cover the interval by $O(W/B)$ blocks of at most $B$ consecutive sites. The triangular weights of the Fejér kernel of order $2B$ centered at the start of each block dominate one half on that block. Since all $b_j$ are nonnegative, and the Fejér kernel is nonnegative, the total weighted moment at any translate is bounded by the same sum centered at zero, by taking the absolute value inside the integral against $\nu$. [Shifted Fejér estimate](the-cusp-profile-of-the-original-first-drop-product.md#mean-square-of-powers-of-the-conjugates-on-an-arbitrary-interval)

Sum with weights $1/k$. At $j=kh$ the coefficient from the double sum is at most $2\tau(j)/j$ because $h\le2B$, where $\tau(j)$ counts divisors. The indices satisfy $j\le2d^3$. The elementary bound $\tau(j)\ll_\eta j^\eta$ and (2) give an integer average $\ll_\eta d^\eta(d^{-1}+W^{-1})$ for any $\eta>0$, after decreasing the exponent used in the divisor bound. Passing to primes in $I$ costs $O(\ln X)$ by nonnegativity. When $\ln X\le d^\delta$ this proves (1) after taking $\delta,\eta$ sufficiently small in terms of $\epsilon$.

### Intervals whose start is large compared with the degree

Suppose $\ln X>d^\delta$ for a fixed $\delta>0$. Normalize the von Mangoldt sum on $I$ by $W$, writing $K_I(\theta)=W^{-1}\sum_{m\in I}\Lambda(m)e^{2\pi i m\theta}$. The linear prime circle method gives the following pointwise bound, with $C_1$ depending on $\delta,C$ and a constant depending on the same parameters.

~~~math
 |K_I(\theta)|
 \ll d^{-2}+\sum_{q\le d^3}\frac1{\varphi(q)}
               \mathbf1_{\|q\theta\|\le q(\ln X)^{C_1}/X}.          \tag{4}
~~~

Here $`\|v\|`$ is distance to the nearest integer. For details, choose $U=(\ln X)^{C_1}$ and approximate $\theta$ by reduced $a/q$ with $q\le X/U$ and $|\theta-a/q|\le U/(qX)$ by Dirichlet approximation (harmless rounding constants can be absorbed in $U$). For $q>U$, Vaughan's estimate on each prefix through $Y\asymp X$ is $O((Xq^{-1/2}+X^{4/5}+\sqrt{Xq})(\ln X)^4)$. Subtracting prefixes and using $X/W\le Cd$ gives $O(d^{-2})$ after increasing $C_1$. For $q\le U$, Siegel–Walfisz and partial summation over the residue classes give

~~~math
 K_I(\theta)=\frac{\mu(q)}{\varphi(q)W}
             \int_I e^{2\pi i(\theta-a/q)t}\,dt+O(d^{-2}).
~~~

The Siegel–Walfisz error allows arbitrary inverse logarithmic powers even after the partial summation cost $1+X|\theta-a/q|$, the number of classes, and $X/W$. The normalized integral has modulus at most one. For $q>d^3$, $1/\varphi(q)\ll q^{-3/4}\ll d^{-2}$. This proves (4). Working with $\Lambda$ retains prime powers with positive weights when we use (4) to upper bound the prime mean of $b_{Ak\ell}$. [Major arc formula and the minor arc estimate](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)

Integrate (4) at $Ak\theta$ against $\nu$. Let $B=d^2$. The intervals in (4) have $q(\ln X)^{C_1}/X<1/(4B)$ for $q\le d^3$ and sufficiently large $d$. A Fejér kernel of order $B$ is at least a positive constant times $B$ on $`\|t\|\le1/(4B)`$. Therefore the probability of the corresponding event at $Ak\theta$ is

~~~math
 \ll B^{-1}\left(1+\sum_{h\le B}b_{Akqh}\right).
~~~

After summing in $k\le d^2$ with weight $1/k$, the constant terms give $d^{-2+o(1)}$, since $q/\varphi(q)=d^{o(1)}$ for $q\le d^3$. In the triple sum collect $j=kqh\le d^7$. For each representation, $1/(Bk\varphi(q))\le(q/\varphi(q))/j$ because $h\le B$. The number of ordered factorizations into three factors is $\le\tau(j)^2=d^{o(1)}$, uniformly in this range. The total is at most $d^{o(1)}\sum_{j\le d^7}b_{Aj}/j\le d^{-1+o(1)}$ by (2). This bounds the von Mangoldt average of the nonnegative harmonic sum. The prime number theorem on $I$ and $\ln\ell\asymp\ln X$ give the same upper bound for its unweighted prime mean. Equation (3) now proves (1).

## Reading the first prime discrepancy

At the level-two threshold choose the minimizing polynomial in the definition of $T$. At any surviving prime $\ell\ge (1+z)T$, testing this one polynomial gives $E_\ell/d\ge z\ln2$. We have $T\ge d$, and $X=(1+z)T$, $W=zT$ satisfy the interval hypotheses of (1) with absolute $C$. In particular $W\gg X^{2/3}$ since $\gamma<1/3$. The surviving proportion is at most $O_\epsilon(d^{2\gamma+\epsilon}(1/d+1/W))=O_\epsilon(d^{-1+3\gamma+\epsilon})$. Choose $\epsilon<1-3\gamma$ to guarantee an omitted prime for sufficiently large $d$.

For the refined bound take $z=d^\eta(d^{-1/2}+T^{-1/3})$. It tends to zero uniformly since $T\ge d$. We have $W=zT\ge T^{2/3}$ and $1/z\le\sqrt d$. Applying (1) with $\epsilon=\eta$ bounds the surviving proportion by a constant times

~~~math
       d^\eta\left(\frac1{dz^2}+\frac1{Tz^3}\right)\ll d^{-\eta}.
~~~

The same calculation below uses $M\gg d$.

At the level-31 omission let $P$ win at $4096M$ and $\tau$ be the degree-ten benchmark measure. The score comparison gives $4096M(\ln\tau-H_P)>(d-20)\ln2$, hence $M\gg d$ for large $d$. At a surviving prime $\ell=M+j$ away from 31 the benchmark score is at least $2^{10}\tau^{4096\ell}$. Testing $P$ there gives

~~~math
 E_{4096\ell}/d\ge\big((1-20/d)j/M-10/d\big)\ln2.
~~~

Throughout the prime interval $j/M\ge z$, the right side exceeds $z(\ln2)/2$ for sufficiently large $d$. Apply (1) with $A=4096$ as above. Every eligible prime below $M$ agrees with the benchmark by the definition of $M$, and $c_1=1$ when $M>1$. [Score comparison at the first omission](the-cusp-profile-of-the-original-first-drop-product.md#the-surviving-indices-past-the-first-omission)

The primes here index Fourier coefficients of the specified generating function. The finite-field question still requires a positive exponential lower bound for ordinary subset sums uniformly over the eligible multipliers. Localization quantifies which prime coefficients must change if a gap threshold fails. Establishing unconditional persistence of the required coefficients remains open.
