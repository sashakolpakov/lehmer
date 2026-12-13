# Counting the eigenvalues near one for a typical matching of powers

Fix a nontorsion algebraic unit $\alpha$ with $0<H=\ln M(\alpha)<\ln2$ and minimal polynomial $P$. Reduce it to $x\in\mathbb F_p$ and use the even width $n=2\lfloor(\log_2p)/2\rfloor$. Choose a uniform perfect matching $M$ of the $n$ original powers. Independently pick one endpoint of every edge with probabilities $q,1-q$, where $0<q<1$ is fixed. Subtract two independent sums made with this same matching. The resulting convolution operator on the prime cycle has eigenvalue
```math
 \lambda_M(\xi)=\prod_{ij\in M}g(\theta_i-\theta_j),\quad
 g(u)=1-t+t\cos(2\pi u),\quad
 t=2q(1-q),\quad \theta_j=\xi x^j/p\bmod 1 .
```
For any $0<\tau_n<1$ with $|\ln\tau_n|+|\ln(1-\tau_n)|=o(n)$, write $N_M$ for the number of eigenvalues at least $\tau_n$, counted with multiplicity. Along every sequence of these reductions,
```math
                   \frac1n\ln\frac{N_M}{p}\ \longrightarrow\ -H
                   \qquad\text{in probability over }M.                 \tag{1}
```
This includes the three thresholds $1-n^{-100}$, $1/2$, and $e^{-\sqrt n}$. For each fixed error in the normalized logarithm the failure probability decays exponentially in $n$. The principal character may be removed since $\ln p/n\to\ln2>H$.

The phases of the counted characters also have a finite set of possible limits. Let $\rho_n=n^{-1}\sum_{j<n}\delta_{\theta_j}$ and let $\mathcal U$ be any open neighborhood, in the weak topology of circle probabilities, of all $\delta_c$ with $P(1)c=0\bmod1$. With probability at least $1-e^{-c_1n}$, the number counted in (1) with $\rho_n\notin\mathcal U$ is at most $p e^{-n(H+c_1)}$ for some $c_1>0$ depending on the source, neighborhood and bias. Each of the $|P(1)|$ possible phases individually contributes at least $p e^{-nH-o(n)}$ characters to any fixed neighborhood of its point mass, for every matching. The limits here fix the algebraic unit before increasing the prime.

## From complete matchings to empirical phase measures

At positive integer $r$, the kernel $g(u-v)^r$ is the inner product of real unit vectors $w_r(u),w_r(v)$ in dimension $D=2r+1$. Indeed the Fourier coefficients of $g$ are nonnegative at $0,1,-1$. Taking the convolution power of those coefficients and using cosine and sine coordinates gives this representation. All these inner products are nonnegative since $0<t\le1/2$. For a probability $\rho$ on the circle define
```math
 L_r(u)=\int g(u-v)^r\,d\rho(v),\qquad
 D_r(\rho)=-\int\ln L_r(u)\,d\rho(u).
```
This measures the fraction of the phase list close to a typical site at resolution of order $r^{-1/2}$ for fixed bias. The following bound holds for the empirical distribution of **any** deterministic list of $n$ phases:
```math
 \mathbb E_M\lambda_M^r
   \le B_{n,r}\exp[-nD_r(\rho_n)/2],\qquad
 B_{n,r}=\prod_{k=1}^r\left(1+\frac{n}{2k-1}\right).                    \tag{2}
```
To prove it, divide the vector at each site by $f(\theta_j)>0$. Wick's formula and radial integration of a standard Gaussian in dimension $2r+1$ produce the factor $`B_{n,r}=\mathbb E\|G_{2r+1}\|^n/(n-1)!!`$. The sphere integrand is a product of the $n$ projections of the rescaled vectors. Its absolute geometric mean is at most their mean absolute projection. This is at most the norm of their mean vector since changing signs can only decrease the squared norm of their sum. Restoring the factors $f$, the normalized logarithm after removing $B_{n,r}$ is at most
```math
 \int\ln f\,d\rho_n+\tfrac12\ln\iint
          \frac{g(u-v)^r}{f(u)f(v)}\,d\rho_n(u)\,d\rho_n(v).
```
Choose $f=\sqrt{L_r}$ on the finite support, where $L_r\ge1/n$. The double integral is at most one since $1/\sqrt{ab}\le(1/a+1/b)/2$. This proves (2). For limit arguments one can use $f=\sqrt{L_r+1/r}$, with the same bound on the integral. The resulting function $`Q_r(\rho)=\tfrac12\int\ln(L_r+1/r)\,d\rho`$ is bounded and continuous for each fixed $r$. [The matching integral at the first power](the-eigenvalue-distribution-for-one-choice-from-each-random-pair.md#an-integral-in-three-real-dimensions)

Write $X$ for the torus dual to $\mathbb Z[\alpha]$, $T$ for the automorphism dual to multiplication by $\alpha$, and $\pi(z)=z(1)\in\mathbb R/\mathbb Z$ in additive character notation. At these prime reductions the empirical phase measure obeys the closed-set large-deviation upper bound obtained from the Haar orbit measures on $X$. Indeed rounding a Haar character to the finite character subgroup moves the sum of the first $n$ circular observation distances by at most $O_\alpha((n^d e^{nH}/p)^{1/d})$. Thus the empirical measures in this coupling are deterministically exponentially close for the fixed source. Haar orbit measures have rate $H-h_\mu(T)$ on invariant measures and infinite rate elsewhere. Their projection gives the phase measures. For any closed set $F$ of circle probabilities, the regularized bound following (2) gives
```math
 \limsup_{p\to\infty}\tfrac1n\ln
    \mathbb E_{\xi,M}[\lambda_M(\xi)^r\,1_{\rho_n\in F}]
 \le \sup_{\mu:\ T_*\mu=\mu,\ \pi_*\mu\in F}
                [h_\mu(T)-H+Q_r(\pi_*\mu)].                            \tag{3}
```
Here $\xi$ is uniform on the whole prime cycle. Slice the bounded continuous $Q_r$ into fixed-width levels, apply the closed-set upper bound to each, then let their width tend to zero. [Native large deviations and the finite coupling](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#coupling-the-finite-characters-to-haar-measure) · [Pfister and Sullivan, weak Gibbs large deviations](https://doi.org/10.1088/1361-6544/aa99a3)

## The cost of a prescribed phase distribution

Define $S(\rho)=-\sum_i p_i\ln p_i$ if $\rho$ consists of atoms of masses $p_i$, allowing an infinite sum. Set $S(\rho)=+\infty$ if there is any nonatomic mass. The functions $Q_r$ decrease to $-S(\rho)/2$: pointwise $`L_r(u)\downarrow\rho(\{u\})`$ because $g$ equals one only at zero, and monotone convergence applies to the logarithm after subtracting its constant upper bound.

If $`S(\pi_*\mu)<\infty`$, then $\mu$ is supported on a countable set. Indeed the first $d=\deg P$ consecutive phases each belong almost surely to the same countable set by invariance. Together these phases specify the character on a basis of $\mathbb Z[\alpha]$. An invariant probability supported on a countable set is a mixture of periodic orbit measures, with entropy zero. This applies in every signature, including units whose powers lie in proper subfields.

Entropy is upper semicontinuous on the compact set of invariant measures here. The suprema in (3) therefore decrease to the supremum of the limiting expression. Take a convergent subsequence of maximizers and bound first by each fixed earlier moment. We obtain
```math
 \limsup_{p\to\infty}\frac1n\ln
 \Pr_{\xi,M}(\lambda_M(\xi)\ge\tau_n,\ \rho_n\in F)
 \le -H-\tfrac12\inf_{\mu:\ T_*\mu=\mu,\ \pi_*\mu\in F} S(\pi_*\mu).
                                                                         \tag{4}
```
Indeed $1_{\lambda\ge\tau_n}\le\tau_n^{-r}\lambda^r$ at each fixed $r$. The function $S$ is lower semicontinuous by its representation through $Q_r$. It vanishes precisely at point masses. If an invariant measure projects to $\delta_c$, then all its consecutive phases equal $c$ almost surely. Its first $d$ phases determine a unique torus point and its recurrence says exactly $P(1)c=0$. Conversely each such phase corresponds to a fixed point. A closed set omitting these finitely many point masses consequently has strictly positive infimum in (4), or infinite infimum. Markov's inequality in $M$ yields the asserted exponentially likely upper bounds. [Upper semicontinuity of metric entropy for toral automorphisms](https://arxiv.org/pdf/1208.3501#page=4)

For the lower bound at an individual fixed point, consider a native $n$-step Bowen ball about it of radius $b_n=c_\alpha\sqrt{(1-\tau_n)/n}$ in archimedean coordinates. Its Haar measure is at least $c'_\alpha b_n^d e^{-(n-1)H}$. This follows by taking a coordinate box with radii proportional to $b_n/\max(1,|\sigma\alpha|^{n-1})$. Rounding to the finite subgroup keeps all the phases within $C_\alpha b_n$ of $c$ since the coupling error is exponentially small and $\ln(1/b_n)=o(n)$. For every matching, $1-\prod g\le\sum(1-g)\ll_\alpha n b_n^2$. Take the constant in $b_n$ sufficiently small. The rounded characters all pass the threshold and their empirical phase measures converge uniformly to $\delta_c$. Their density is at least the Haar mass of the ball. This proves (1) and the lower count at each phase.

More generally, for the phase histogram $\rho$ of any single periodic orbit of period $l$, the extra cost $S(\rho)/2$ in (4) is exact for the joint count over frequencies and matchings, in the limit over shrinking fixed neighborhoods of $\rho$. Use widths $n=2l\lfloor(\log_2p)/(2l)\rfloor$ to allow complete pairing within every equal-phase class. Around that periodic point use the same rounded Bowen ball, now tracking its actual phases. If the counts of the different phases are $n_i=np_i$, a uniform matching pairs equal phases throughout with probability $\prod_i(n_i-1)!!/(n-1)!!=\exp[-nS(\rho)/2+O_l(\ln n)]$ by Stirling's formula. Every such matching passes the threshold on the whole ball, giving the lower bound in each fixed open neighborhood. For the upper bound apply (4) to shrinking closed neighborhoods and use lower semicontinuity. A nonconstant periodic pattern incurs this extra matching cost even when its algebraic period stays fixed.

## Exponentially thin bands and the largest nonprincipal eigenvalue

The degree $d$ enters when the threshold approaches one exponentially fast. For every fixed $s>0$, with $z_+=\max(z,0)$,
```math
 \frac1n\ln\#\{\xi:1-\lambda_M(\xi)\le e^{-sn}\}
      \ \longrightarrow\ (\ln2-H-ds/2)_+
                    \qquad\text{in probability}.                       \tag{8}
```
For $0<s_1<s_2$ and $s_1<2(\ln2-H)/d$, the band $e^{-s_2n}<1-\lambda_M\le e^{-s_1n}$ consequently has $\exp[n(\ln2-H-ds_1/2)+o_{\Pr}(n)]$ eigenvalues. Subtract the two counts in (8), whose exponents differ strictly. For the largest nonprincipal eigenvalue,
```math
 \frac{-\ln(1-\max_{\xi\ne0}\lambda_M(\xi))}{n}
                \ \longrightarrow\ \frac{2(\ln2-H)}{d}
                    \qquad\text{in probability}.                       \tag{9}
```
Both limits fix the unit, including any conjugates it has on the unit circle. A short-block argument gives a quantitative version uniform for the selected moving units. [Uniform thin-band and last-eigenvalue bounds](the-last-nonprincipal-eigenvalue-of-a-random-matching-at-a-moving-unit.md)

To prove them, use the archimedean trace coordinates of the character torus and scale each real coordinate or complex plane by $S_\sigma=\max(1,|\sigma\alpha|^{n-1})$. Count conjugates with multiplicity, so the real determinant of the scaling is $e^{(n-1)H}$. The quotient metric is obtained by minimizing the scaled Euclidean distance over the trace dual of $\mathbb Z[\alpha]$. For a real displacement $v$ in the scaled coordinates, write $b_j v$ for the real trace reading at $\alpha^j$ before reducing modulo one. These row vectors are uniformly bounded for the fixed unit. Let $D_M$ have rows $b_i-b_j$ on matching edges. With probability tending to one,
```math
                     \|D_M v\|_\infty\ge c_\alpha\|v\|
                            \quad\hbox{for every }v.                    \tag{10}
```
Here and below the choice of fixed real coordinates on the complex planes changes only source-dependent constants.

For the columns from unit-circle conjugates, the mean of the rows tends to zero and their empirical second-moment matrix tends to a positive definite matrix. In real sine and cosine coordinates these statements are finite geometric sums: distinct frequencies and their negatives are distinct after keeping one member of each conjugate pair, and none equals its own negative modulo one. The expected sum of squared matched differences of a linear combination of these columns equals $n/(n-1)$ times the sum of its squared deviations from its mean. Their matched Gram matrix divided by $n$ concentrates about that expectation divided by $n$. Indeed realize the matching by pairing consecutive positions of a uniform permutation. A transposition changes any unnormalized entry by a bounded amount, as it changes at most two edges. Exposing the permutation one position at a time, couple two possible choices by that transposition on the remaining lists. The martingale increments are bounded, so the variance of each entry is $O_\alpha(n)$. The number of entries is fixed.

The remaining columns, indexed by contracting or expanding conjugates, have bounded sums of squares independently of $n$. This follows from geometric summation at the initial end for a contracting conjugate and at the terminal end after scaling for an expanding conjugate. The same holds for their matched differences. Decompose $v=v_0+v_1$ into neutral and remaining columns. The Gram estimate and the triangle inequality give
```math
       \|v_0\|\ll_\alpha \|D_Mv\|_\infty+n^{-1/2}\|v_1\|.
```
With probability $1-O_\alpha(n^{-1/2})$, all partners of the first and last $d$ positions are at least $\lfloor\sqrt n\rfloor$ positions from both ends. On those partners all the remaining columns tend uniformly to zero. At the first $d$ positions the contracting columns have full column rank by the Vandermonde matrix, and the expanding columns tend to zero. At the last $d$ positions the expanding columns have full column rank with a uniformly bounded left inverse: read backwards and use the Vandermonde matrix of their inverses, times column factors of modulus one. The contracting columns there tend to zero. Thus $`\|v_1\|\ll_\alpha\|D_Mv\|_\infty+\|v_0\|+o(\|v_1\|)`$. Combining the estimates proves (10). Missing column groups simply drop out.

The finite characters lift to a lattice in these scaled coordinates with separation at least $c_\alpha r_p$ and covering radius at most $C_\alpha r_p$, where
```math
                       r_p=(e^{(n-1)H}/p)^{1/d}.
```
For clarity, if $I$ is the kernel of reduction, its trace dual has covolume $c_\alpha/p$ before scaling. For nonzero $z\in I^\vee$, $zI$ lies in the fixed trace dual of the order. After multiplying by one fixed integer this is an integral ideal in the sense of an additive sublattice of the order, giving $|N z|\gg_\alpha1/p$. The product of the scaled absolute coordinates is therefore $\gg_\alpha r_p^d$. The Euclidean separation follows, and the covolume with Minkowski's second theorem bounds the largest successive minimum and the covering radius. The scaled lattice defining the ambient torus has shortest length bounded below independently of $n$, since $S_\sigma\ge1$. In particular the number of finite characters in any scaled ball of radius $a\ll_\alpha1$ is $O_\alpha((1+a/r_p)^d)$ and is $\gg_\alpha(a/r_p)^d$ if $a/r_p$ is sufficiently large, uniformly in its center. For the lower count the Voronoi cells of the lattice points in the ball cover its concentric ball of radius $a-C_\alpha r_p$. [The trace-dual lattice argument](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#coupling-the-finite-characters-to-haar-measure)

Cover the finite characters satisfying $\lambda_M\ge1/2$ by scaled balls of radius $1/n$ about a maximal $1/n$-separated subset. Their concentric balls of radius $1/(3n)$ are disjoint. Each has at least $p e^{-nH-O_\alpha(\ln n)}$ finite characters, all with $\lambda_M\ge c_\alpha'>0$. Indeed at the center each edge factor is at least $1/2$. All its phases vary by $O_\alpha(1/n)$ on the ball, so the sum of the changes in the logarithms of the edge factors is bounded. By (1) at the fixed lower threshold, the number of covering balls is $\exp(o_{\Pr}(n))$.

If two finite characters in one covering ball satisfy $1-\lambda_M\le e^{-sn}$, every edge difference at each of them has circular distance at most $C_t e^{-sn/2}$ from zero. Their difference has a lift $v$ of norm at most $2/n$ in the scaled coordinates. Every real edge reading of $v$ is $O_\alpha(1/n)$, so its absolute value agrees with its distance to the nearest integer. Thus $`\|D_Mv\|_\infty\le 2C_t e^{-sn/2}`$, and (10) puts the two points within $O_{\alpha,t}(e^{-sn/2})$ of each other. The lattice upper count in this smaller ball proves the upper half of (8). For the lower half a ball about zero of radius $c_{\alpha,t}e^{-sn/2}/\sqrt n$ satisfies the threshold for every matching by summing the squared edge readings. Use its lattice lower count when $s<2(\ln2-H)/d$, and the principal character otherwise.

For (9), the subcritical counts in (8) give a nonprincipal character with probability tending to one. Conversely, if a nonzero $\xi$ satisfies $1-\lambda_M(\xi)\le e^{-sn}$ above the critical $s$, choose $s'$ strictly between the critical exponent and $s$. For positive integral $k$,
```math
  1-\lambda_M(k\xi)\le k^2\sum_{ij\in M}(1-g(\theta_i-\theta_j))
        \le k^2[-\ln\lambda_M(\xi)]\le 2k^2e^{-sn}.
```
The first inequality uses $|\sin(kv)|\le k|\sin v|$. All integers $1\le k\le\min(p-1,\exp[(s-s')n/3])$ then give distinct characters within the $s'$ threshold at large $n$. This is an exponentially large count where (8) gives a subexponential count in probability. The probability of such a nonzero $\xi$ tends to zero, proving (9).

The degree can be eliminated by using the same prime at two widths. Put $m=2\lfloor(\log_2p)/4\rfloor$ and write $\gamma_j=1-\max_{\xi\ne0}\lambda_{M_j}(\xi)$ for uniform matchings at $j=m,2m$, with any coupling of the two matchings. Then
```math
 \frac{\ln(1/\gamma_{2m})}{\ln(1/\gamma_m)}
   \ \longrightarrow\ \frac{\ln2-H}{\ln2-H/2}
                     \qquad\text{in probability}.                      \tag{10a}
```
Indeed all arguments through (9) use the width condition only to keep $\ln p/n$ bounded and separated above $H$. At either width $j$, they give $\ln(1/\gamma_j)=2(\ln p-jH)/d+o_{\Pr}(j)$. The two errors hold simultaneously by a union bound. Thus an absolute saving from one in the ratio of these two observable gap logarithms, in the fixed-source limits uniformly over units with $1<M(\alpha)<2$, is equivalent to the uniform Mahler gap. The count at each width by itself still depends on degree. This equivalence concerns reductions of fixed units and takes the prime limit separately for each unit.

## What a top eigenfrequency forces at a moving unit

Inequality (2) also gives a finite inverse statement, directly on the prime cycle. Assume $p>2^n$, $d\le\ln n$ and $0<H\le(25/44)\ln2$, as for the selected multipliers. Fix $t>0$ and the cutoff $\tau=1/2$. Suppose $H\to0$ along such a sequence. For a typical random matching, all but an $e^{-\Omega(nH^2)}$ fraction of the characters with $\lambda_M\ge1/2$ have at least
```math
             1-\frac{(2+o(1))H}{\ln(1/H)}
```
of their original powers' phases in **one arc of radius $n^{-1/2+o(1)}$**. The center may depend on the character. The exceptional probability in the choice of matching is also at most $e^{-\Omega(nH^2)}$.

Here are the finite estimates. A common lower count for every matching is $p\exp[-nH-O(d\ln(2+n))]$. For an elementary proof put $L(\xi)=\prod_j\cos^2(\pi\theta_j)$. Its $`k`$th moment is the collision probability of a sum of $k$ ordinary fair words. Cauchy-Schwarz gives $\mathbb E_\xi L^k\ge1/|k S_n(x)|\ge (Ckn)^{-d}e^{-(n-1)H}$, using the embedding-box count in the next section. If $L\ge e^{-1/4}$ then $\sum_j|e^{2\pi i\theta_j}-1|^2\le-4\ln L\le1$ and $1-\lambda_M\le t\sum_{ij\in M}(1-\cos(2\pi(\theta_i-\theta_j)))\le t\sum_j|e^{2\pi i\theta_j}-1|^2\le1/2$. Taking $k=8n$ and discarding $L^k\le e^{-2n}$ proves the common lower count.

Now take $r=\lfloor n/(\ln n)^3\rfloor$. The logarithm of $B_{n,r}2^r$ is $O(n/(\ln n)^2)$. By Dobrowolski's degree bound and $d\le\ln n$, this error and $d\ln(2+n)$ are $o(nH^2)$, and $1/H=n^{o(1)}$. By (2), the joint fraction of characters and matchings with $\lambda_M\ge1/2$ and $D_r\ge 2H+4H^2$ is at most $\exp[-nH-2nH^2+o(nH^2)]$. Divide by the common lower count as a fraction of $p$, then use Markov's inequality. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

For every remaining character, Jensen gives $`\iint g(u-v)^r\,d\rho_n(u)d\rho_n(v)\ge e^{-D_r}`$. Some site $u_0$ therefore has $L_r(u_0)\ge e^{-D_r}$. Put $R=\sqrt{\ln(1/H)/(8rt)}$ in circle turns. At distance at least $R$, $g^r\le e^{-8rt R^2}=H$. Hence the mass outside the $R$-arc about $u_0$ is at most $(1-e^{-D_r})/(1-H)=O(H)$. For every site outside the concentric $2R$-arc its $L_r$ is at most this outside mass plus $H$, hence $O(H)$. Integrating $-\ln L_r$ now bounds the mass outside $2R$ by $(2H+4H^2)/\ln(1/(CH))$, as claimed. This locates almost all sites of almost every top eigenfrequency on the original list, with both the arc radius and the exceptional fraction tending to zero.

## The first moment when the unit can vary

There is also a quantitative estimate at one moment, where varying the unit matters for Lehmer's question. Assume $p>2^n$, $d\le\ln n$, $0<H\le(25/44)\ln2$, and a reduction of that unit at $p$. These include the selected prime multipliers. Put $C_M=p^{-1}\sum_\xi\lambda_M(\xi)$ and
```math
 A(H)=\max_{j\ge1,\ j\in\mathbb Z}8jH e^{-2jH}.
```
Uniformly for $2H<t\le1/2$ and sufficiently large even $n$,
```math
 nH-CnH e^{-A(H)t/H}-O(\ln(2+n))
       \le -\ln\mathbb E_M C_M
       \le nH+O(d\ln(2+n)).                                            \tag{5}
```
All constants are absolute. In particular the loss from selecting one endpoint per pair, relative to $nH$, is exponentially small in $t/H$ up to the indicated finite-width errors. Markov gives the same lower bound on $-\ln C_M$ with an additional loss $v$ outside probability $e^{-v}$. The upper bound holds for every matching.

Here are the finite estimates including the localization of that first moment. Write $b=1-|n^{-1}\sum_j e^{2\pi i\theta_j}|$ and $Z_M(s)=p^{-1}\sum_\xi\lambda_M(\xi)^s$. For $0<s\le1$ and $2H\le st$, concavity and (2) at integer moment one give
```math
 \mathbb E_M\lambda_M^s
       \le(n+1)^s\exp[-nst b(1-b/2)].
```
For $b\ge2H/(st)$ the last exponential is at most $e^{-nH}$. For smaller $b$ it is at most $e^{-n(st-H)b}$. The finite radial Laplace estimate at $st-H$ thus gives
```math
 \ln\mathbb E_M Z_M(s)
        \le -nH+CnH e^{-A(H)st/H}+O(\ln(2+n)).                        \tag{6}
```
Indeed the Poisson tail there can be cut at $5n$ with error at most $e^{-5n}$, since $st\le1/2$ and $(5n)^d e^{(n-1)H}<p$ for large $n$. The shift by $H$ in the Laplace parameter costs at most $e^{4/\mathrm e}$ in the absolute constant. Every matching has $C_M\ge 1/K_n(x)$ by Cauchy-Schwarz on its endpoints. Ordinary endpoints at the unit lie in embedding boxes with coordinate radii $n\max(1,|\sigma\alpha|^{n-1})$. Subdividing into fixed small cells separates distinct integral endpoints by the integer norm, giving $K_n(x)\le (Cn)^d e^{(n-1)H}$. This proves (5). [Finite radial Laplace estimate](how-many-fourier-frequencies-align-at-the-selected-prime-multiplier.md#a-finite-width-radial-laplace-bound)

Normalize the eigenvalues of a matching to a frequency probability $w_M(\xi)=\lambda_M(\xi)/(p C_M)$. Take $3H\le t$ and $s=1-H/t$. For every $u,v>0$, outside a set of matchings of probability at most $e^{-v}$,
```math
 w_M\{\xi:\lambda_M(\xi)\le e^{-nu}\}
 \le \exp\!\left(CnH e^{-A(H)t/H}+O(d\ln(2+n))+v-(H/t)nu\right).      \tag{7}
```
Use $\lambda 1_{\lambda\le e^{-nu}}\le e^{-(1-s)nu}\lambda^s$, (6), and the deterministic lower bound on $C_M$. For example, with fixed $t$ on a sequence with $H\to0$ and $d\ln(2+n)=o(nH e^{-A(H)t/H})$, take $v=nH e^{-A(H)t/H}$. Up to probability $e^{-v}$ in the matching, a proportion at least $1-e^{-v}$ of its trace then comes from eigenvalues above $\exp[-C'nt e^{-A(H)t/H}]$ with a sufficiently large absolute $C'$. Estimate (5) still allows $H$ to approach zero. A uniform lower bound for $H$ is the missing step for Lehmer's conjecture.
