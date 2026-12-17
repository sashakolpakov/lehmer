# The spectrum of the walk on reciprocals of ordinary word frequencies

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $\operatorname{ord}_p(x)\ge n$. Let $\mu$ be the law of the ordinary fair subset sum $Z=\sum_{j<n}\epsilon_jx^j$, with indices starting at zero. Write $S$ for its support. From two independent copies define
~~~math
 c_v=\Pr(Z-Z'=v),\qquad \rho=c_0,\qquad
 \sigma^2=\sum_{v\ne0}c_v^2,\qquad
 f(t)=\left|\mathbb E e_p(t Z)\right|^2
     =\sum_v c_v e_p(tv)=\prod_{j<n}\cos^2(\pi t x^j/p).
~~~
Here $e_p(u)=e^{2\pi i u/p}$ and $\rho\ge1/|S|$. On the additive group $\mathbb F_p$, give the step $y\ne0$ weight $f(y^{-1})$, and give zero weight to the step $0$. The weights sum to $p\rho-1>0$ by orthogonality and positivity of the cosine squares at odd primes. Divide by this total to obtain a symmetric Markov operator $P$. Its eigenvectors are the ordinary additive characters, and $\lambda_b$ denotes the eigenvalue of the character with frequency $b$. The constant eigenvalue $\lambda_0=1$ is omitted below.

**Theorem.** At every sequence of eligible multipliers with $|S|=p^{o(1)}$, put $R=\sqrt p\,\sigma/(p\rho-1)$. For any fixed $0\le u<v<\infty$,
~~~math
 \frac{\#\{b\ne0:uR<|\lambda_b|<vR\}}{p-1}
                \longrightarrow \Pr(u<|G|<v),\qquad G\sim N(0,1).           \tag{1}
~~~
In fact $\lambda_b/R$ converges in all moments to a standard real Gaussian, and the eigenvalues of $P^*P$ divided by $R^2$ converge in moments to $\chi^2_1$. The scale $R=p^{-1/2+o(1)}$ tends to zero. At any fixed number of distinct translates $b+h_i$, the limiting Gaussian variables are independent, uniformly in the choice of distinct $h_i$ at each prime. Frequencies $b=-h_i$ are omitted.

There is an implication in the positive-growth direction at each prime. Center the eigenvalues by the exactly known Fourier contribution from $v=0$, writing
~~~math
       T_b=\frac{(p\rho-1)\lambda_b+\rho}{\sqrt p\,\sigma}.
~~~
For each fixed integer $k\ge2$ and $\eta>0$, if the average of $T_b^k$ over nonzero $b$ differs from $\mathbb E G^k$ by at least $\eta$, then
~~~math
                     |S|\gg_{k,\eta}\sqrt n\,p^{1/(2k)}                     \tag{2}
~~~
at all sufficiently large primes. The binary-to-ternary comparison below strengthens this to $|S|\gg_{k,\eta}p^{(\log_3 2)/k}$. At $k=2$ an exact identity gives the exponent $\log_3 2$. In particular any persistent fourth-moment discrepancy from three forces exponential growth of the ordinary subsets. All quantities on the left are those of the walk at the same prime and multiplier. The result also specifies the Gaussian spectral behavior that a putative slowly growing sequence would have to exhibit.

## The Kloosterman expansion and its variance

Define $\mathrm{Kl}(w)=p^{-1/2}\sum_{t\ne0}e_p(t+w/t)$. Expanding $f$ gives the exact identity
~~~math
                      T_b=\sum_{v\ne0}(c_v/\sigma)\mathrm{Kl}(bv).
~~~
Indeed the Fourier transform of the $v=0$ term off the constant character is $-\rho$. The other terms give the displayed Kloosterman sums by the change of variable $t=by$. Cauchy–Schwarz gives $c_v\le\rho$. For each original site $v=x^j$ one also has $c_v\ge\rho/2$. Removing this bit gives a symmetric difference law $a$ with
~~~math
      c_v=(a_0+2a_v+a_{2v})/4,\qquad \rho=(a_0+a_v)/2.
~~~
The $n$ original sites are distinct, so $\sigma\ge\sqrt n\,\rho/2$. Also $\sigma^2\le\rho$. These estimates and $\rho\ge1/|S|$ give the stated scale under slow growth, and $T_b-\lambda_b/R=\rho/(\sqrt p\,\sigma)=o(1)$.

For a fixed product of $k$ trace functions $\mathrm{Kl}(v_i(b+h_i))$, averaged over $b$ with all $b+h_i\ne0$, Fouvry, Kowalski and Michel give the corresponding product moment of independent traces of Haar matrices in $\mathrm{SU}(2)$, with error $O_k(p^{-1/2})$. One independent trace is used per distinct affine map, and repetitions take powers of that same trace. Their Corollary 1.7 supplies the main term when every multiplicity is even, and Corollary 3.3 supplies square-root cancellation when some multiplicity is odd. The rank-two Kloosterman sheaf has equal arithmetic and geometric monodromy. The sign convention on $\mathrm{Kl}$ has no effect on these symmetric model moments. Distinct additive shifts give disjoint sets of affine maps, including when the shifts vary with the prime. [Fouvry, Kowalski and Michel, *A study in sums of products*, Corollaries 1.7 and 3.3](https://people.math.ethz.ch/~kowalski/sums-of-products.pdf#page=18)

In particular, putting $a_v=c_v/\sigma$ for $v\ne0$, the $k$th moment of $T_b$ differs from that of $\sum a_v Y_v$, with $Y_v$ independent Sato–Tate traces, by at most $C_k p^{-1/2}(\sum a_v)^k$. The traces are centered, symmetric, bounded by two, and of variance one. Since $\sum a_v^2=1$, comparison of their weighted sum with the same weighted sum of independent standard Gaussians costs at most $C_k\max a_v^2$. To see this expand the product moment by equality partitions of its indices. Terms containing an odd multiplicity vanish in both models, and terms containing only pairs agree exactly. A remaining term contains a block of size at least four, whose weight sum is at most $\max a_v^2$ after reserving two powers per block. The same argument applies to joint moments, with one independent sum for each shift. Therefore
~~~math
 \left|\frac1{p-1}\sum_{b\ne0}T_b^k-\mathbb E G^k\right|
  \le C_k\left(\frac1n+
        \frac1{\sqrt p}\left(\frac{2|S|}{\sqrt n}\right)^k\right).         \tag{3}
~~~
This proves (2). On a slow sequence every joint moment converges. Gaussian moment determinacy and the zero mass of the interval endpoints prove (1).

## A strictly stronger exponent from distinct subset sums

Let $r$ be the largest number of the $n$ sites having distinct binary sums. There is an additional bound
~~~math
                        \sigma^2\ \ge\ \rho^2\big((5/4)^r-1\big).           \tag{4}
~~~
For a site $v$ let $D_v=(\delta_{-v}+2\delta_0+\delta_v)/4$ be the law of its bit difference. As nonnegative measures,
$(\delta_{-v}+\delta_v)*D_v\ge D_v$, by comparing the five coefficients before projection into the cyclic group. Thus for any subset $J$ of the chosen sites, summing $c_{\sum_{j\in J}s_jx^j}$ over every assignment of signs gives at least $\rho$. Its average square over random signs is at least $\rho^2 4^{-|J|}$. For every fixed orientation of all $r$ sites the signed-orientation binary sums indexed by the subsets are still distinct, by flipping the negatively oriented bits. Sum over nonempty subsets and average over the single random orientation to obtain (4).

To get a sharper exponent in (2), the difference set $S-S$ is a translate of the ternary digit set on the same sites. Compression of wider digit boxes gives $|S-S|\le |S|^{\log_2 3}$. For completeness the compression counts a downward-closed family $\mathcal D$ of $|S|$ binary sets and bounds the ternary support by $\sum_{D\in\mathcal D}2^{|D|}$. Splitting into slices of sizes $a\ge b$ reduces the bound to $a^t+2b^t\le(a+b)^t$ for $t=\log_2 3$ and $0\le b\le a$. The full face-compression argument applies to every homomorphism from the digit cube. [Binary-to-ternary compression](../../research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md#counting-the-binary-faces-of-a-representative-family)

Since $c$ is supported on $S-S$, Cauchy–Schwarz gives $\sum_{v\ne0}a_v=(1-\rho)/\sigma\le \sqrt{|S-S|-1}$. As a result the error term in the Kloosterman moment comparison is at most $C_k p^{-1/2}|S|^{k(\log_2 3)/2}$. The independent-model error still tends to zero by the single-site bound. Thus at a fixed moment discrepancy $\eta$,
~~~math
                         |S|\gg_{k,\eta}p^{(\log_3 2)/k}.                    \tag{5}
~~~
In addition, (4) shows that the natural spectral scale is at least $\sqrt{(5/4)^r-1}/\sqrt p$. The discrepancy hypothesis in (5) is essential to the argument. Establishing exponential growth also for multipliers with Gaussian moments is open.

## An exact second moment

At $k=2$ the exponent in (5) doubles. At every prime the exact identity is
~~~math
 \frac1{p-1}\sum_{b\ne0}T_b^2
      =\frac p{p-1}-\frac{(p+1)(1-\rho)^2}{p(p-1)\sigma^2}.                \tag{6}
~~~
Indeed allowing $b=0$ in $\mathrm{Kl}(bv)$ gives the value $-1/\sqrt p$ there. For $v,w\ne0$, additive orthogonality gives $\sum_b\mathrm{Kl}(bv)\mathrm{Kl}(bw)=p{\bf1}_{v=w}-1$. In the expanded sum the two nonzero summation variables satisfy $v/t+w/s=0$, and the remaining character is $e_p(t(1-w/v))$. Subtract $1/p$ for the zero frequency and sum with weights $c_v c_w/\sigma^2$.

Consequently if the second moment in (6) differs from one by at least $\eta>0$, then $(1-\rho)^2/\sigma^2\gg_\eta p$ for all sufficiently large $p$. This quantity is at most $|S-S|-1$ by Cauchy–Schwarz. Ternary compression therefore gives
~~~math
                            |S|\gg_\eta p^{\log_3 2},
                    \qquad \log_3 2=0.63092975\ldots .
~~~
This particular spectral test uses only the difference counts of the ordinary word. It has an exact finite-group proof independent of any trace-function estimate.

## How many modes carry the squared trace?

On a slow sequence the nonconstant part of the squared trace is $(1+o(1))(p-1)R^2$ by (1) and second-moment convergence. It tends to infinity since $\sigma/\rho\ge\sqrt n/2$, even though every nonconstant eigenvalue tends to zero: the individual Kloosterman bound gives $|\lambda_b|\le(\rho+2\sqrt p)/(p\rho-1)$. For every selection $J$ of $m$ nonconstant eigenmodes, fourth-moment convergence and Cauchy–Schwarz give the uniform inequality
~~~math
 \frac{\sum_{b\in J}\lambda_b^2}{\sum_{b\ne0}\lambda_b^2}
         \le(\sqrt3+o(1))\sqrt{\frac m{p-1}} .
~~~
Thus every section of dimension $o(p)$ carries a vanishing fraction of that trace. More precisely, the largest $\theta(p-1)$ squared eigenvalues, for fixed $0<\theta<1$ and any rounding convention, carry a fraction tending to $2(z\varphi(z)+1-\Phi(z))$, where $\Phi,\varphi$ are the Gaussian distribution and density and $z=\Phi^{-1}(1-\theta/2)$. This is the integral of $u^2\varphi(u)$ on $|u|\ge z$; moment convergence gives uniform integrability and the limiting distribution has no atom at the cutoff. The single constant eigenvalue contributes a vanishing fraction to the total squared trace.

## Which residues the large-frequency steps reach

Restrict attention to the set of steps
~~~math
 C=\{y\ne0:\ \Re\sum_{j<n}e_p(x^j/y)\ge n/3\}.
~~~
Off this set the nonzero step weight is at most $t=(2/3)^n$, by the arithmetic–geometric mean inequality applied to the factors $(1+\Re e_p(x^j/y))/2$. For every fixed $k\ge2$, if even one residue is missing from the ordinary $k$-fold sumset $kC$, then
~~~math
                            |S|\gg_k p^{(k-1)/(2k)}.                         \tag{7}
~~~
In particular a missing two-step destination forces a quarter-power bound, a missing three-step destination forces a cube-root bound, and the exponents tend to one half. On a slow sequence two steps suffice to reach every residue. [Translate patterns and the two-step case](the-smallest-pattern-missing-from-reciprocal-frequencies.md)

For the proof write $w(y)=f(1/y)$ for $y\ne0$, $w(0)=0$ and $\mu_0=p^{-1}\sum w=\rho-1/p$. For each target $b$ average $\prod_{i=1}^k w(y_i)$ over the $p^{k-1}$ tuples with sum $b$. Its zero Fourier mode is $\mu_0^k$. For $b\ne0$ the remaining modes have combined magnitude at most $C_k p^{-(k-1)/2}$. Indeed the normalized Fourier coefficient of $w$ at $s\ne0$ is $p^{-1}(-\rho+\sqrt p\sum_{v\ne0}c_v\mathrm{Kl}(sv))$. Expand its $k$th power and sum against $e_p(-bs)$. For every term with $m\ge1$ Kloosterman factors the additive twist gives an $O_k(\sqrt p)$ bound by Corollary 3.3, even with repeated multipliers. Its normalization is $p^{-k+m/2}$, and the binomial and $c_v$ weights cost only a constant depending on $k$. The constant term uses $\sum_{s\ne0}e_p(-bs)=-1$.

For $b=0$ and odd $k$, any term with all $k$ factors has a multiplier of odd multiplicity and the same cancellation. With $m<k$ the bound $2^m p$ already suffices since at least one factor $\sqrt p$ is absent. For even $k$ at $b=0$ the remaining Fourier modes have nonnegative $k$th powers, so the average is at least $\mu_0^k$. This proves the required lower bound at every target.

If $b\notin kC$, one coordinate of each tuple lies outside $C$. Replacing that factor by $t$ and averaging over the other $k-1$ free coordinates bounds the average by $kt\mu_0^{k-1}$. Hence $\mu_0\le kt+C_k^{1/k}p^{-(k-1)/(2k)}$. Since $t\le p^{-\log_2(3/2)}$ and $\rho\ge1/|S|$, this proves (7).


The annulus law (1) also holds for the walk restricted to these large-frequency steps. To compare the two, let $\nu$ be the original normalized law and $\nu_C$ its conditional law on $C$. On a slow sequence the omitted mass is at most $pt/(p\rho-1)$, so $C$ is nonempty. Every Fourier eigenvalue changes by at most twice this mass. Dividing by $R$ gives a uniform change at most $2\sqrt p\,t/\sigma=o(1)$ since $\log_2(3/2)>1/2$ and $\sigma\ge\sqrt n/(2|S|)$. This preserves (1), as well as the joint Gaussian moment limits by Hölder's inequality and the bounds for every fixed moment.
