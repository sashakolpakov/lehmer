# How accurately noisy observations of the past predict the next prime phase

Let $T$ be uniform in $\mathbb F_p$, let $y\ne0$, and put $e(v)=\exp(2\pi i v)$. At site $j$ observe $Z_j\in\mathbb R/\mathbb Z$ independently given $T$, with density $1+\cos(2\pi(z-Ty^j/p))$ relative to Haar probability. Write $Y_m=\sum_{j<m} B_jy^j$ for the original fair binary sum, $E_m=-\ln\Pr(Y_m=Y_m')$, and $J_m=I(T;Z_0,\ldots,Z_{m-1})$. The following bounds hold at every prime and order, with natural logarithms:
$$
 \frac{1-\ln2}{\ln2}\,H(Y_m)\le J_m\le H(Y_m).                        \tag{1}
$$
The lower factor is sharp. The corresponding lower bound holds separately for each increase in the two entropies. The same bounds hold for arbitrary site vectors in a discrete abelian group, with Haar input on its compact dual. Hence the amount of frequency information recovered by the entire noisy record detects exponential growth, even when individual Fourier tests for interior digits tend to zero.

## A single extrapolation error

Define $M_k=\mathbb E[e(Ty^k/p)\mid Z_0,\ldots,Z_{k-1}]$ and $R_k=1-\mathbb E|M_k|^2$. This is the minimum mean-square error for reconstructing the next unit phase from the noisy past. The process is stationary because multiplication by $y$ preserves Haar measure. Consequently $R_k$ decreases with $k$. For $u=\sqrt{1-|M_k|^2}$ the next information increment is **exactly**
$$
 D_k=J_{k+1}-J_k=\mathbb E[u-\ln(1+u)],\qquad
 (1-\ln2)R_k\le D_k\le R_k/2.                                        \tag{2}
$$
Indeed the predicted next symbol has density $1+\Re(\overline{M_k} e(z))$. For $0\le r\le1$ the integral of $(1+r\cos v)\ln(1+r\cos v)$ with normalized angular measure equals $1-\sqrt{1-r^2}+\ln((1+\sqrt{1-r^2})/2)$. To check it put $w=r/(1+\sqrt{1-r^2})$, use $1+r\cos v=|1+w e^{iv}|^2/(1+w^2)$, and integrate the constant and first Fourier coefficients of its logarithm. Continuity gives the endpoints. Subtract the value at $r=|M_k|$ from the value at $r=1$. Finally $(u-\ln(1+u))/u^2=\int_0^1 t/(1+tu)\,dt$ lies between $1-\ln2$ and $1/2$.

This is a finite criterion even though the recording alphabet is continuous. Put
$$
 C_v(z)=\sum_{\substack{w\in\{-1,0,1\}^k\\\sum_j w_j y^j=v}}
              2^{-|\operatorname{supp}w|} e\Big(\sum_jw_j z_j\Big).
$$
The density of the past is $C_0(z)$, and $M_k=C_{y^k}(z)/C_0(z)$ almost surely, by expanding its likelihood and averaging over $T$. Thus $R_k=1-\int |C_{y^k}|^2/C_0$. The integrand is taken as zero where $C_0=0$. Alternatively $M_k=2\mathbb E[e(Z_k)\mid Z_0,\ldots,Z_{k-1}]$, so the entire risk is determined by the observed joint law.

At $n=\lfloor\log_2 p\rfloor$ the assertion of uniform exponential support on a density-one set of primes for all the eligible multipliers is equivalent to the existence of constants $\theta,\eta>0$, $\theta<1$, with $R_{\lfloor\theta n\rfloor}\ge\eta$ on such a set for every eligible multiplier. Indeed (2) and monotonicity give the support lower bound $(k+1)(1-\ln2)R_k\le\ln|S_{k+1}(y)|$. Conversely a fixed positive support rate forces $E_n\ge\gamma n$ for a fixed $\gamma>0$. To see this, if $b$ is the maximum number of sites with distinct subset sums, conditioning on other sites bounds the peak by $2^{-b}$. Lexicographically least word representatives shatter only sets of such sites: a larger competing pattern on a shattered set could be replaced inside a representative. Sauer's bound then gives $|S_n|\le\sum_{j\le b}\binom nj$. Now $D_j\le1-\ln2$, so $J_n\le k(1-\ln2)+(n-k)R_k/2$. Use (1) and $H(Y_n)\ge E_n$ and take $k$ a sufficiently small positive fraction of $n$. This argument also gives the equivalence along individual sequences. It leaves the uniform lower bound on the error open.

## The cost of the first equality

At every width $k$ the likelihood formula and $|C_v|\le C_0$ give
$$
 1-R_k\le\int |C_{y^k}|\le
 \left(\sum_{\delta\in\{-1,0,1\}^k:\,\sum_j\delta_jy^j=y^k}
                                4^{-|\operatorname{supp}\delta|}\right)^{1/2}.
$$
In particular a uniform fixed deficit below one in this weighted return sum at a positive fraction of the sites suffices for exponential growth by (2). Along a sequence with $\ln|S_n|=o(n)$ the sum must be at least $1-o(1)$ at every $k\asymp n$ with $k<n$, by monotonicity and (2).

At the first width $g$ admitting a nonzero signed return, the density $C_0$ of the first $g-1$ observations is identically one. Parseval now gives the exact formula
$$
  R_{g-1}=1-\sum_F4^{1-|\operatorname{supp}F|},
$$
where the sum runs over all width-$g$ relations with leading coefficient one. This also holds with the four-symbol observations: their equiprobable grids preserve orthogonality of distinct exponent lists in $\{-1,0,1\}^{g-1}$. At shorter widths every next-step risk is one. The normalized collision excess $2^g\Pr(Y_g=Y'_g)-1$ is $\sum_F 2^{1-|\operatorname{supp}F|}$, by counting the signed differences. It is at most one since the injective prefix allows at most two words per endpoint. Thus the first drop in $R$ is at most $2^{1-D}$ where $D$ is the least support size of a first return. At a faithful reduction of the standard Lehmer root, $g=11$ and the only normalized first return is its nine-term minimal polynomial. Hence $R_{10}=65535/65536$. [An eligible faithful reduction](how-forward-and-reversed-integer-readings-bound-the-original-binary-collisions.md#an-example-covering-every-joint-residue-inside-an-eligible-prime-field-observation)

## The sharp constant for each new addition

Consider any list of sites already observed, let $\mu$ be its original binary sum law, and add the site $v$. Set $\nu(x)=\mu(x-v)$. The increase $\Delta h$ of ordinary Shannon entropy is the Jensen–Shannon divergence of these two laws. For the squared error $R$ when predicting $\chi(v)$ from our observations of a hidden Haar character,
$$
 R\ \ge\ \tfrac12\sum_x\frac{(\mu(x)-\nu(x))^2}{\mu(x)+\nu(x)}
 \ \ge\ \frac{\Delta h}{\ln2}.
$$
Use zero for terms of denominator zero. In fact the first bound applies to any measurement of the entire pure state of the preceding sites.

Here is a direct matrix proof. On the space indexed by endpoints $x$ with $\mu(x)>0$, set $\psi_\chi(x)=\sqrt{\mu(x)}\chi(x)$. Its mean projector is $\rho=\operatorname{diag}\mu$. The product-phase observation has density $|a_z^*\psi_\chi|^2$ for a frame with $\int a_za_z^*\,dz=I$. Indeed group the terms of the expansion of $2^{-k/2}\prod_{j<k}(1+\chi(v_j)e(-z_j))$ by their endpoints. The coefficients grouped at $x$ have squared norm $\mu(x)$ by Fourier orthogonality in the independent observation coordinates. Different grouped coefficients are orthogonal. More generally a positive measurement can be refined into rank-one elements; increasing observations can only lower squared prediction error.

The cross moment $K=\mathbb E_\chi[\chi(v)\psi_\chi\psi_\chi^*]$ has entries $K_{x,x+v}=\sqrt{\mu(x)\mu(x+v)}$, all others zero. Put $K_1=(K+K^*)/2$, $K_2=(K-K^*)/(2i)$ and, for $s=1,2$, $B_{s,xy}=2K_{s,xy}/(\mu(x)+\mu(y))$ on the positive support. Then $K_s=(\rho B_s+B_s\rho)/2$. The observations have density $a_z^*\rho a_z$. The squared posterior mean of the real or imaginary part, multiplied by that density, is $(a_z^*K_s a_z)^2/(a_z^*\rho a_z)$. Cauchy–Schwarz bounds this by $a_z^*B_s\rho B_s a_z$, using the real part of the inner product of $\rho^{1/2}a_z$ and $\rho^{1/2}B_s a_z$. Integrate and add the two estimates. Direct substitution gives
$$
 1-R\le\sum_s\operatorname{tr}(\rho B_s^2)
       =\sum_x\frac{2\mu(x)\nu(x)}{\mu(x)+\nu(x)}.
$$
For the second inequality in the claim, average with probabilities $(\mu(x)+\nu(x))/2$ and put $u=(\mu(x)-\nu(x))/(\mu(x)+\nu(x))$. The sum in the claim is then the mean of $u^2$, and $\Delta h$ is the mean of $j(u)=((1+u)\ln(1+u)+(1-u)\ln(1-u))/2$. Its positive even power series gives $j(u)\le j(1)u^2=(\ln2)u^2$.

Combining with (2) proves the lower bound in (1) separately at each addition, and summing proves the assertion at all widths. If all binary sums are distinct, the joint observed density equals one by its signed expansion, while each site's conditional density has relative entropy $1-\ln2$ from the uniform law. Then $J_m=m(1-\ln2)$ and $H(Y_m)=m\ln2$, giving equality. Even if a different quantum measurement is permitted, one site with a Haar-uniform hidden phase prevents a larger universal lower coefficient: any one-site measurement outcome has a normalized likelihood in that phase of the form $1+r\cos(\theta-a)$ with $0\le r\le1$ by positivity of its matrix. Its contribution per unit outcome probability is bounded by the $r=1$ value $1-\ln2$ of the angular integral in (2).

One can also compare the **optimal** collective prediction error with the entropy increase from above. Use as frame the vectors $a_\gamma(x)=\gamma(x)$ for Haar-random dual parameter $\gamma$, with the observation measured as above. Its posterior mean for $\chi(v)$ has constant magnitude $A=\sum_x\sqrt{\mu(x)\nu(x)}$. Its risk is $1-A^2\le 2(1-A)\le 2\Delta h/\ln2$. For the last inequality use $j(u)\ge(\ln2)(1-\sqrt{1-u^2})$. Indeed the ratio of the derivatives of $j(u)$ and $1-\sqrt{1-u^2}$ is $t/\sinh t$ at $u=\tanh t$, decreasing from one to zero, and the endpoint ratios of the functions give the assertion. Thus the infimum of all measurement risks is between $\Delta h/\ln2$ and $2\Delta h/\ln2$ at each individual addition.

## Why the collective information is comparable to collision entropy

For the upper bound, in the complex vector space with orthonormal basis indexed by the $m$-bit words use the normalized vector with coefficients $2^{-m/2} e(TY_m(w)/p)$. Averaging its rank-one projector over $T$ gives a direct sum of constant blocks on the endpoint fibers with eigenvalues $\Pr(Y_m=s)$ and zeros. The independent observations are the product of the one-qubit measurements on the equator: the density of a measurement element at $z$ is the rank-one matrix with diagonal entries one and upper off-diagonal entry $e(-z)$. Its integral is the identity. Measurement cannot increase relative entropy. Applying this to each pure state relative to its mean gives the upper bound in (1). For continuous input or outcome one may first use finite partitions of the outcome and take the supremum. [Holevo bound for accessible information](https://www.preskill.caltech.edu/ph219/chap10_6A_2025.pdf)

For the simpler upper bound $J_m\le\ln |S_m|$, write the observation density as $2^{-m}|\sum_s a_s(z)e(Ts/p)|^2$ by multiplying out the $m$ factors $1+e(Ty^j/p-z_j)$. Its average density is $2^{-m}\sum_s|a_s(z)|^2$. Cauchy–Schwarz gives the upper bound $|S_m|$ for the likelihood ratio pointwise.

Write $f_t$ for the full observation density given $T=t$. For any density $q$, relative entropy satisfies $D(f_t\|q)\ge -2\ln\int\sqrt{f_tq}$. Take $q=\mathbb E_t f_t$, average, apply Jensen and then Cauchy–Schwarz, obtaining
$$
 J_m\ge-\ln\mathbb E_{t,t'}\int\sqrt{f_tf_{t'}}.
$$
The one-site Hellinger affinity at circular phase gap $v\in[0,1/2]$ is $A(v)=(1-2v)\cos(\pi v)+(2/\pi)\sin(\pi v)$, by integrating the product of the two absolute half-angle cosines. As a function of $x=\sin^2(\pi v)$ this lies below $1-(1-2/\pi)x$: the negative derivative in $x$ is $(1-2v)/(2\cos(\pi v))$, decreasing since $u\le\tan u$ on $[0,\pi/2)$. Thus the affinity is convex and lies below its endpoint chord. Independence bounds the full affinity by the product of $\cos^2(\pi v_j)+s\sin^2(\pi v_j)$ for $s=2/\pi$, with $v_j$ the phase gap of the two characters at site $j$.

This supplies the independent pairwise-affinity bound $J_m\ge c E_m$, with $c=(\pi-2)/(\pi+2)$. For completeness the Haar mean of this product is at most $\exp[-(1-s)E_m/(1+s)]$. For each fiber indicator on the uniform input cube, sum its squared Walsh coefficients weighted by $s^{|A|}$. Orthogonality on the endpoint group identifies the sum over all fibers with this Haar product. By Bonami–Beckner each fiber contributes at most its mass to the power $2/(1+s)$. Interpolating between the sums of the masses and their squares proves the estimate. [Walsh identity and noise bound](../../solved-conjectures/research/lehmer-mahler-measure/how-much-fair-binary-collision-mass-stays-away-from-the-fourier-zeros.md#visits-to-the-antipode-under-the-collision-law)

## A four-outcome version

Instead report $l\in\{0,1,2,3\}$ with probabilities $[1+\cos(2\pi Ty^j/p-\pi l/2)]/4$. Then $E_m/7\le I(T;Z_{<m})\le H(Y_m)$. For two phases with half-gap $d\in[0,\pi/2]$, write $c_0=\cos d$. The four-point one-site affinity is
$$
 \tfrac12[\max(c_0,|\cos a|)+\max(c_0,|\sin a|)]
$$
for their mean angle $a$. This follows from $2\cos u\cos v=\cos(u-v)+\cos(u+v)$ before taking absolute values. It is at most $\max(1/\sqrt2,(1+c_0)/2)\le1-(1-c_0^2)/4$. Use the preceding proof with $s=3/4$. For this finite experiment Pinsker gives the lower bound $R_k/8$ on the one-step information, since the one-norm distance from the conditional mean probability vector is at least half the Euclidean distance of the corresponding phases. Directly its increase is at least $R_k/4$: the four-outcome entropy at predicted phase vector $(x,y)$ is $\ln4-[j(x)+j(y)]/2$, and $j^{\prime\prime}(x)\ge1$. Therefore this fully finite experiment has the sitewise lower information bound $\Delta h/(4\ln2)$. The Holevo bound for the one-site posterior gives an upper bound $h_{\mathrm{bin}}(R_k/2)$, where $h_{\mathrm{bin}}$ is binary entropy: its average state's smaller eigenvalue is $(1-|M_k|)/2$ and entropy is concave.

## Every position at an actual Salem reduction

For a fixed Salem number $1<\beta<2$ take Haar input on the additive character torus of $\mathbb Z[\beta]$. With $s_0=\lceil\ln2/\ln\beta\rceil$, the sites in one residue class modulo $s_0$ have distinct subset sums because $\beta^{s_0}\ge2$. Hence $\liminf_m E_m/m\ge(\ln2)/s_0$ by conditioning on the remaining sites. Stationarity makes the conditional information increments $D_k$ nonincreasing, since the next noise entropy given the hidden character is constant after averaging and conditioning on more observations reduces prediction entropy. Their limit equals $\lim J_m/m$. The ordinary Shannon increments also decrease by data processing under independent addition, and their limit is at least $(\ln2)/s_0$ by stride dissociation. The one-step matrix inequality and (2) therefore give at the native mark and **every** $k$,
$$
 D_k\ge (1-\ln2)/s_0,\qquad R_k\ge 1/s_0 .
$$
At a faithful prime reduction through width $n$ the observed laws up to that width are identical. Indeed the expansion of any joint observation likelihood uses only signed polynomials on the available sites. Averaging over each character group retains precisely the vanishing signed polynomials, which agree by faithfulness. The continuous noise conditional entropy is constant for every hidden phase, so the lower bounds transfer without loss at $k<n$. For any fixed Salem source as above, all sufficiently large reducing primes are faithful through $n=\lfloor\log_2 p\rfloor$: the absolute norm of any nonzero signed evaluation is at most $n^{\deg P} \beta^{n-1}<p$ eventually.

At the standard Lehmer root $s_0=5$. Every next phase therefore has mean-square error at least $1/5$ after observation of its entire available past. This extensive information persists while every individual additive Fourier character has vanishing correlation with a deep input bit at this fixed source. These are two different observables of the same power list. [Single-mode obstruction](how-many-binary-parities-remain-predictable-after-the-first-collision.md#which-units-admit-a-single-fourier-character-detecting-a-deep-digit)

The four-outcome conditional noise entropy at an odd prime is
$$
 3\ln2-1-2\sum_{a\ge1}\frac{1}{4pa((4pa)^2-1)},
$$
strictly below its value for Haar phases on the circle. To see this average $(1+\cos v)\ln(1+\cos v)$ on the combined four shifted phase grids, which form the uniform $4p$-grid. Its constant Fourier term is $1-\ln2$; for $j\ge2$ its cosine coefficient is $2(-1)^j/[j(j^2-1)]$, by multiplying the series of $\ln(1+\cos v)$ by $1+\cos v$. The resulting series is absolutely convergent. Thus the finite four-symbol conditional information at faithful primes is at least its native value, in particular at least $1/(4s_0)$.

The four-symbol entropy bounds, its one-site four-to-one comparison with phase risk, and the triangular-discrimination and Shannon-increment bounds for risk were checked by enumerating all observation histories at 876 prime, multiplier and width choices. These used every nonzero multiplier at the primes from 5 through 31 and widths one through six. At each of the 146 first collisions in this range the posterior variance also matched the weighted relation formula. The relation sums were exact rational numbers and the conditional probabilities and entropies were evaluated numerically.
