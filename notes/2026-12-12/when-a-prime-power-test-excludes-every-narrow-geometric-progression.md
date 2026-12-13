# When a prime power test excludes every narrow geometric progression

Take dyads $X=2^j$, a real parameter $f=f(X)\to\infty$ with $f\le(\log_2 X)^{1/3}$, and a prime integer $q=q(X)$. For every prime $X<p\le2X$, put $n=\lceil\log_2p\rceil$, $K=2^{\lceil n/f\rceil}$, $r=1/(2K)$ and $`I=\{z\in\mathbb F_p^\times: |[z]_p|\le pr\}`$. For $b\ne0$ let $T_p(b)$ count the ordered progressions $hx^j$, $0\le j<n$, of distinct elements of $I$ for which $b(hx^j)^q\in I$ at every site. For a nontorsion algebraic unit $\beta$ write $h_\beta=\log_2M(\beta)$ and $d_\beta=[\mathbb Q(\beta):\mathbb Q]$. Let $\theta$ be the positive root of $T^3-T-1$.

Suppose $q/f\to c>0$ is finite. The sharp threshold for the existence of a progression at some coefficient is
```math
                 c_0=\frac{1-\log_2\theta}{3}=0.1981049\ldots .
```
If $c>c_0$, then $T_p(b)=0$ for every coefficient at every sufficiently large prime. If $0<c<c_0$, a positive proportion of primes in every sufficiently large dyad have a coefficient with $T_p(b)>0$. The possible transition is confined to $|q-c_0f|\le C f^2\ln(2f)/n=o(1)$ for an absolute constant $C$. Sequences with $q/f\to c_0$ can realize either outcome. For every fixed $c>0$ there is an unconditional power saving uniform in the coefficient and prime,
```math
                 \max_{b\ne0}T_p(b)
      \le p^{\max(0,1-\inf_\beta(h_\beta+cd_\beta))+o(1)}
      \le p^{\max(0,1-2c)+o(1)} .
```
The coefficient average has the exact exponent
```math
 \limsup_{p\to\infty}\frac{\ln(1+\mathbb E_{b\ne0}T_p(b))}{\ln p}
      =\max\left(0,1-\inf_\beta(2h_\beta+c d_\beta)\right).           \tag{1}
```
The infimum runs over all nontorsion algebraic units. Equation (1) persists after deleting any relative-density-zero set of primes. A relative variance estimate below also gives counts for typical coefficients below the square-root scale. In contrast, when $q\to\infty$ and $q=o(f)$, the limsup exponent for *every* choice of coefficients is $1-2\inf_\beta h_\beta$, as for the reciprocal test. Thus the unconditional saving at $q/f\to c>0$ uses a growing degree cost. [Reciprocal test at the same aperture](counting-long-geometric-progressions-on-one-modular-hyperbola.md)

## The two native recurrences

Include zero in $`B_v(t)=\{h: |[hv^j]_p|\le pt\ (0\le j<n)\}`$ and write $b_v=|B_v(r)|-1$. A surviving progression requires $b_x b_{x^q}>0$ and $\mathop{\rm ord}_p(x)\ge n$. Write $L=\ln p$. For each $v$ with $b_v>0$ the single-survivor argument supplies a monic irreducible unit polynomial $P$ vanishing at $v$ modulo $p$, with $H=\ln M(P)<\ln2$. Its degree $d=O(f)$ follows by pigeonholing coefficient words of length $\lceil2L/\ln K\rceil$ with digits through $\lfloor K/(8\lceil2L/\ln K\rceil)\rfloor$. The resulting modular relation has coefficient sum in absolute value at most $K/8$. Applied to the narrow sequence, the relation vanishes over the integers. It is divisible by the minimal recurrence because it has at least $d$ consecutive zero shifts using the initial degree bound $O(\sqrt L)$. All sequences at radius $2r$ belong to the same recurrence space since they lie in the original recovery arc of radius $1/(2\lceil e^{\sqrt L}\rceil)$. The determinant and packing estimates at the actual radius now give
```math
 (n-2d+1)H+d\ln(K/\sqrt d)\le L,\qquad
 |B_v(2r)|\le e^{O(d\ln(2d))}\max(1,p e^{-nH}K^{-d}).              \tag{2}
```
The trace-dual lattice lower bound, valid for any marked monic unit polynomial irreducible over the rationals with $d\le n$, gives
```math
             |B_v(r/2)|\ge p e^{-nH}(C/(dK))^d                       \tag{3}
```
for absolute $C>0$. Both uses allow growing degree. The factor two in the radius only changes the constants to the power $d$. There are at most $\exp(O(f^2))=p^{o(1)}$ active $x$ by the coefficient bound $`\|P\|_1\le2^dM(P)`$. Their recurrence is nontorsion because $\varphi(\mathop{\rm ord}_p(x))\ge\sqrt{n/2}\gg f$. [Single-survivor determinant](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial) · [Packing and trace-dual lower bound](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#counting-all-starts-in-the-same-box) · [Narrower radius and degree bound](counting-long-geometric-progressions-on-one-modular-hyperbola.md#how-many-ratios-occur)

Let $P,Q$ be the respective recurrences at $x,x^q$. For $qf=o(n)$ a nonzero resultant would be divisible by $p$ yet satisfy
```math
 \ln|\mathop{\rm Res}(P,Q(T^q))|
     \le (\deg P)\ln\|Q\|_1+q(\deg Q)\ln M(P)
     =O(f^2+qf)=o(L).
```
This follows by multiplying the evaluation bound over the complex roots of $P$. Thus for any root $\alpha$ of $P$, $\beta=\alpha^q$ is a root of $Q$ and is nontorsion.

If $q/f\to c>0$, the field extension $\mathbb Q(\alpha)/\mathbb Q(\beta)$ has degree exactly $q$. Indeed its degree $e$ is at most $q$. If $e<q$, the relative norm $w$ of $\alpha$ satisfies $w^q=\beta^e$. Bézout's identity gives a unit $\omega\in\mathbb Q(\beta)$ with $\omega^q=\beta$. Then $\mathbb Q(\omega)=\mathbb Q(\beta)$ and $\ln M(\beta)=q\ln M(\omega)$. Dobrowolski's bound in degrees at most $O(f)$ gives $\ln M(\omega)\gg(\ln\ln f/\ln f)^3$, including bounded degrees by finiteness. This contradicts $\ln M(\beta)<\ln2$. Consequently $P=Q(T^q)$, $\deg P=q d_\beta$, and $M(P)=M(Q)$. Substitution in (2) shows that every counted $x$ obeys
```math
                       h_\beta+(q/f)d_\beta\le1+o(1).                \tag{4}
```
The error here is $O(f\ln(2f)/n)$ uniformly, since $q d_\beta=O(f)$ and $|n\ln2-L|\le\ln2$. In particular $d_\beta=O_c(1)$, and $Q$ is drawn from a finite list independent of $p$. [Norm argument for prime powers](../../solved-conjectures/research/lehmer-mahler-measure/prime-strides-with-nearly-all-binary-positions-independent.md#the-exceptional-prime-strides-of-a-single-unit) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## The extremal unit and the prime construction

The maximum of $(1-h_\beta)/d_\beta$ is attained at the plastic number $\theta$. Its polynomial is irreducible, and its two nonreal roots have absolute value $\theta^{-1/2}$. Degrees at least six contribute at most $1/6<c_0$. Degree one supplies no nontorsion unit. In degree two the smallest possible measure is $(1+\sqrt5)/2$, by solving $T^2+aT\pm1$ for integer $a$. In degrees three and five every irreducible unit polynomial is nonreciprocal, since a reciprocal or antireciprocal polynomial of odd degree has a root in $`\{1,-1\}`$. Smyth gives $M\ge\theta$ in all nonreciprocal cases. [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

For a reciprocal irreducible quartic the constant term is one and the substitution $t=z+z^{-1}$ gives an integral monic quadratic $U(t)$. If $M\le6/5$, both traces satisfy $|\Im t|\le6/5-5/6$ and $|t|\le61/30$. A nonreal conjugate pair from an integral monic quadratic has imaginary part at least $\sqrt3/2$ by its discriminant. Thus both traces are real. At least one trace lies outside $[-2,2]$ by Kronecker's theorem. Taking the nearer endpoint $s=\pm2$, the nonzero integer $|U(s)|$ is at most $(1/30)(121/30)<1$. Hence $M>6/5$. The quadratic and quartic bounds give ratios below $0.153$ and $0.185$, respectively. This proves the maximum and, by (4), the assertion for $c>c_0$ even for independent starts at $x$ and $x^q$.

Fix now any nontorsion unit $\beta$ with polynomial $Q$. For all sufficiently large primes $q$, $Q(T^q)$ is irreducible. Otherwise applying the same relative-norm argument to a root $\alpha$ gives $\omega\in\mathbb Q(\beta)$ of degree $d_\beta$ with $\ln M(\omega)=\ln M(\beta)/q$. Bounded degree and bounded measure admit finitely many monic integer polynomials, so this cannot hold for unbounded $q$. At a positive proportion of primes in every large dyad, $Q$ splits and $q\nmid p-1$. Indeed take primes splitting completely in the fixed normal closure and discard the class $p\equiv1\bmod q$ by Brun–Titchmarsh, at relative cost $O(1/q)$ here. The primes dividing a norm of $\beta^j-1$ for $1\le j\le\lceil\log_2(2X)\rceil$ also have relative density zero by their product's logarithmic size $O_\beta((\ln X)^2)$. At every remaining prime choose a reduction $v$ of $\beta$ and its unique $`q`$th root $x$. Then $x$ has order at least $n$, $Q(T^q)$ marks $x$, and $Q$ marks $v=x^q$. [Split primes, the moving congruence exclusion and the radical construction](what-all-prime-strides-in-a-short-logarithmic-interval-can-miss.md#producing-the-marked-primes)

For this pair (3) gives
```math
 |B_x(r/2)|\ge p^{1-h_\beta-cd_\beta-o(1)},\qquad
 |B_v(r/2)|\ge p^{1-h_\beta-o(1)}.                                  \tag{5}
```
Here $q=O(f)$, so the extra cost $O_\beta(q\ln(2q))=o(L)$. Taking $\beta=\theta$ makes both exponents positive whenever $0<c<c_0$. Choose nonzero starts $h,t$ in the two boxes and set $b=t/h^q$. This proves sharpness for existence. More precisely, near $c_0$ the uniform error in (4) excludes all ratios when $q>c_0f+C f^2\ln(2f)/n$. With $\beta=\theta$ one has $\ln|B_x(r/2)|\ge n\ln2(1-h_\theta-3q/f)-O(f\ln(2f))$ directly from (3). Thus $q<c_0f-C f^2\ln(2f)/n$ suffices for existence on the constructed primes if $C$ is sufficiently large. Here $n$ is constant within each chosen dyad. For example choose primes $q\to\infty$ with $q\le(c_0/2)(\log_2X)^{1/3}$, then take $f=(q+1)/c_0$ or $f=(q-1)/c_0$. These choices give opposite outcomes with the same limiting ratio $c_0$.

## The coefficient average and the square-root scale

For each simultaneously active $x$ the count is at most $b_x$. Apply (2) with $\deg P=q d_\beta$ and $\ln M(P)=h_\beta\ln2$, and sum over the $p^{o(1)}$ ratios. This gives the stated uniform power saving since $d_\beta\ge2$.

Uniform averaging over $b\in\mathbb F_p^\times$ gives an exact mean
```math
                    \mathbb E_b T_p(b)
         =\frac1{p-1}\sum_{\mathop{\rm ord}_p(x)\ge n} b_x b_{x^q}.
```
For $q/f\to c>0$, (2) bounds each positive summand including the denominator by $p^{o(1)}\max(p^{-h_\beta},p^{1-2h_\beta-cd_\beta})$, using $h_\beta<1$. There are $p^{o(1)}$ choices of $x$. This proves the upper bound in (1). Whenever the exponent contributed by a fixed $\beta$ is positive, both exponents in (5) are positive and the single corresponding $x$ gives the matching lower bound on a positive fraction of primes. When the right side of (1) vanishes the lower bound follows from $1+\mathbb E_b T_p(b)\ge1$.

One can retain negative exponents in the mean. Define $S_<(c)$ and $S_\le(c)$ as the maxima of $1-2h_\beta-cd_\beta$ subject respectively to $h_\beta+cd_\beta<1$ and $h_\beta+cd_\beta\le1$, with empty maximum equal to $-\infty$. Then, with $\ln0=-\infty$,
```math
 S_{\lt}(c)\le\limsup_p \frac{\ln\mathbb E_b T_p(b)}{\ln p}
                \le S_{\le}(c).
```
Indeed a strictly feasible unit has both boxes polynomially large in (5), even when the product divided by $p-1$ decays. For the upper bound the finite list and (4) discard all infeasible units. For the remaining units $1-2h_\beta-cd_\beta\ge-h_\beta$, so this term dominates in the earlier bound for each summand. For example throughout $0.185<c<c_0$ only cubics can meet (4) eventually, by the degree bounds above. Smyth's bound is attained there and both maxima equal $1-2h_\theta-3c<0$. Consequently at every large prime at most $p^{2-2h_\theta-3c+o(1)}$ coefficients give even a single progression, while the construction supplies one on a positive fraction of primes.

In this interval the primes admitting some coefficient have relative density exactly $2/3$. In fact the only possible cubic units up to conjugacy are $\pm\theta^{\pm1}$. By (4) and finiteness they have $M\le2^{1-3c}<1.37$. Three real conjugates are impossible because each then has $0<|1-z^2|<1$, contradicting the nonzero integral norm of $1-\beta^2$. With one real conjugate, change sign and take an inverse as needed to make it $\lambda>1$. Its complex conjugates have modulus $\lambda^{-1/2}$, so $M=\lambda$. Write the polynomial as $T^3-aT^2+bT-1$. From $\lambda-2/\sqrt\lambda\le a\le\lambda+2/\sqrt\lambda$ one obtains $0\le a\le3$. Since its value at one is negative, the integer
```math
                   b-a=a(\lambda-1)-\lambda^2+1/\lambda
```
is negative. For $a\ge1$ the right side is at least $(\lambda-1)-\lambda^2+1/\lambda>-1$ on $1<\lambda\le1.37$ by monotonicity and the endpoint value. Thus $a=0$ and $-2<b<0$, giving $b=-1$. All the possibilities have a reduction precisely at primes where $T^3-T-1$ has a root. This irreducible cubic has discriminant $-23$, hence Galois group $S_3$, with four of its six elements fixing a root. Chebotarev gives density $2/3$ in the dyads. Discarding $q\mid p-1$ and low-order reductions still leaves this proportion. On every remaining prime with a root, (5) and the matching upper bound give $\mathbb E_b T_p(b)=p^{1-2h_\theta-3c+o(1)}$. On every sufficiently large prime without a root the mean is zero. [Chebotarev's density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

More holds at the fixed $x$ constructed above. If $3h_\beta+cd_\beta<1$, then for every fixed $\delta>0$, a proportion $1-o(1)$ of the coefficients give a count at this $x$ between $p^{1-2h_\beta-cd_\beta-\delta}$ and $p^{1-2h_\beta-cd_\beta+\delta}$. For the upper side use Markov's inequality and (2). The recurrences in (2) coincide with the marked $Q$ and $Q(T^q)$ since both have degree $O(f)$, measure below two, and any distinct candidate would have a nonzero resultant divisible by $p$ with log absolute value $O(f^2)$. Existence of survivors here follows from (5).

For the lower side use the additive autocorrelation $`W_v=\mathbf1_D*\mathbf1_{-D}/|D|`$ with $D=B_v(r/2)$ and counting convolution. This weight takes values in $[0,1]$, is supported on $B_v(r)$, and its normalized additive Fourier coefficients are nonnegative with sum one. On $G=\mathbb F_p^\times$ its mean is $\mu_v=(|D|-1)/(p-1)$, and its normalized multiplicative Fourier coefficient at any nontrivial character is bounded by $\sqrt p/(p-1)$ by the complete Gauss sum. Apply the same construction at $x$. The count at coefficient $b$ majorizes the weight $Z(b)=\sum_{h\in G} W_x(h) W_v(bh^q)$. Multiplicative Parseval gives
```math
 \frac{\mathop{\rm Var}_b Z}{(\mathbb E_bZ)^2}
  =\sum_{\chi\ne1}
       \frac{|\widehat W_v(\chi)|^2 |\widehat W_x(\chi^q)|^2}
            {\mu_v^2\mu_x^2}
  \le \frac{p}{(p-1)^2\mu_v^2\mu_x}
  \le p^{-1+3h_\beta+cd_\beta+o(1)} .
```
Indeed $q\nmid p-1$ makes the character power map bijective and $\mathbb E_G W_x^2\le\mu_x$. Chebyshev gives the claim since $\mathbb E_bZ=(p-1)\mu_x\mu_v$. For example, the degree-ten Lehmer unit and $c=1/100$ give exponent $0.4315\ldots$ for typical coefficients at this single ratio. [Lehmer's degree-ten example](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n2-p02.pdf#page=2)

Finally suppose $q\to\infty$, $q=o(f)$, and write $`h_*=\inf_\beta h_\beta`$. For every simultaneously active ratio, the resultant argument still makes both recurrences nontorsion, without a degree-collapse hypothesis. Estimate (2) gives $`|B_x(2r)|,|B_{x^q}(2r)|\le p^{1-h_*+o(1)}`$. The smooth majorant $`\mathbf1_{B_x(2r)}*\mathbf1_{B_x(r)}/|B_x(r)|`$ has additive Fourier norm $e^{O(f)}$ by packing in the recurrence subspace, and mean $|B_x(2r)|/p$. Use a majorant for each box and expand the sum over $h\ne0$. A nonconstant polynomial phase $uh+wb h^q$ has complete sum bounded by $(q-1)\sqrt p$ since $1<q<p$. Removing zero costs at most one. The total upper bound after summing over active $x$ is $`p^{1-2h_*+o(1)}+p^{1/2+o(1)}`$. On the positive-proportion prime set of any fixed $\beta$ with $h_\beta<1/4$, (5) now holds with $c=0$. The two autocorrelation minorants have additive Fourier norm one and give a lower main term $p^{1-2h_\beta-o(1)}$ with error $O(q\sqrt p)$ for every $b$. Let $h_\beta$ tend to $`h_*`$, using the degree-ten example with $h_\beta<1/4$. This proves the claimed sublinear-stride exponent even after removing a relative-density-zero set of primes. [Packing and the two smooth weights](counting-long-geometric-progressions-on-one-modular-hyperbola.md#reciprocal-pairs-at-each-active-ratio)

## Combining smaller prime powers

Fix $m\ge2$ and in each dyad choose distinct primes $q_1,\ldots,q_m\asymp f^{1/m}$ with $D=\prod_iq_i$ and $D/f\to c>0$. In addition to $z\in I$ impose $b_i z^{q_i}\in I$ for all $i$ at every entry. Each individual additional test has stride $o(f)$ and hence retains the pointwise Lehmer exponent proved above. Imposing them together has the same sharp existence threshold $c_0$ with independent choices of the $b_i$. The all-prime uniform saving above still holds. The analogue of (1), averaged over independent uniform coefficients, is
```math
           \max\left(0,1-\inf_\beta((m+1)h_\beta+cd_\beta)\right).
```
In particular even two prime powers of order $\sqrt f$ can jointly exclude every progression for every sufficiently large prime and every pair of coefficients.

Indeed each simultaneously active $x$ supplies the same original recurrence $P$. For each $q_i$ the resultant and norm argument applies, since $q_i f=o(n)$ and $q_i(\ln\ln f/\ln f)^3\to\infty$. Thus $P\in\mathbb Z[T^{q_i}]$ for every $i$. Every exponent in $P$ is divisible by $D$. Write $P=Q(T^D)$ with irreducible $Q$ and a root $\beta$ of $Q$. The recurrences at $x^{q_i}$ are exactly $Q(T^{D/q_i})$ by comparison of coefficients in the identity for $P$. They all have the same measure. Equation (4) now holds with $D$ in place of $q$, yielding the upper existence and pointwise bounds. In the coefficient mean the summand at $x$ is $b_x\prod_i b_{x^{q_i}}/(p-1)^m$, where the subscripted quantities denote box cardinalities with zero removed. The secondary degree costs normalized by $L$ sum to $(D/f)d_\beta\sum_i q_i^{-1}+o(1)=o(1)$. Applying (2) to each factor proves the upper mean bound.

For the lower bounds fix $\beta$ and take any $`D`$th root $\alpha$. If the relative degree $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]$ were less than $D$, some prime $q_i$ would not divide $e$ since $D$ is squarefree. Writing $w$ for the relative norm of $\alpha$, the identity $(w^{D/q_i})^{q_i}=\beta^e$ would put a $`q_i`$th root of $\beta$ inside $\mathbb Q(\beta)$. The same bounded-degree argument as above precludes this for all large dyads. Hence $Q(T^D)$ is irreducible, as are the intermediate $Q(T^{D/q_i})$. On the primes admitting $\beta$ discard all congruences $p\equiv1\bmod q_i$ at relative cost $O(\sum_i 1/q_i)=o(1)$. The unique $`D`$th root of a high-order reduction of $\beta$ supplies all marks. Formula (3) gives the original box exponent $1-h_\beta-cd_\beta$ and each secondary exponent $1-h_\beta$, establishing the average lower bound. When the original exponent is positive one can choose nonzero starts in every box and then all the $b_i$. The two-sided threshold at $D=c_0 f+O(f^2\ln(2f)/n)$ follows from the original box alone, since the other boxes have positive exponents at $\beta=\theta$. The cubic argument also gives the same prime density $2/3$ for existence when $0.185<c<c_0$.

An all-prime exclusion uses even smaller powers if the number tested grows. Choose $A=\lceil C_1(\ln f/\ln\ln f)^3\rceil$ with $C_1$ a sufficiently large absolute constant, and test the primes in $[A,2A]$. Then $q_i\ln M(\omega)>\ln2$ in the norm argument by Dobrowolski. Every such prime would have to divide $\deg P$, by the same norm argument applied separately. Their product exceeds $Cf$ for every fixed $C$ at large $f$, since its logarithm is asymptotic to $A$ by the prime number theorem. This contradicts $\deg P=O(f)$ before the coefficients or the starting points of any powered tests are compared. Any subcollection whose product exceeds the available degree bound suffices. For an individual active $x$, at most $\ln(O(f))/\ln A$ primes in this interval can support even one powered start, a proportion $O(\ln f/A)$. Once the original recurrence degree is known, a single prime in the interval that does not divide this degree excludes the powered progression for every coefficient.
