# The ordinary support rate on large families of subsets

Let $n$ be the number of positions and write
~~~math
       W_n(x)=\sum_{i=0}^{n-1} B_i x^i,\qquad
       Y_n(x)=|\mathop{\mathrm{supp}} W_n(x)|
~~~
for independent fair bits $B_i$. At a prime $p$ the sum is in the additive group of $\mathbb F_p$. In characteristic zero take a nontorsion algebraic unit $\alpha$. Use natural logarithms, write $\mathsf H$ for Shannon entropy and let $q_n(x)$ be the probability that two independent copies agree. Define the four infima
~~~math
 \begin{aligned}
   c_2&=\inf_\alpha\lim_n -\frac{\ln q_n(\alpha)}n,
   &b_1&=\inf_\alpha\lim_n \frac{\mathsf H(W_n(\alpha))}n,
   \\ b&=\inf_\alpha\lim_n\frac{\ln Y_n(\alpha)}n,
   &h&=\inf_\alpha\ln M(\alpha).
 \end{aligned}
~~~
All three limits are infima over widths. Splitting a word into consecutive blocks gives subadditivity for log support and entropy, and simultaneous agreement in both blocks guarantees agreement of the whole sum. Thus $c_2\le b_1\le b\le h\le\ln\tau<0.163$ by the standard entropy comparisons and the fixed-unit packing bound, where $\tau$ denotes the degree-ten benchmark. [Packing and the unrestricted support exponent](the-lower-quantile-of-ordinary-subset-sums-over-natural-width-primes.md)

We show
~~~math
               0.99994\,h\le c_2\le b_1\le b\le h .                      \tag{1}
~~~
For the prime-field statement fix an order cutoff $r_n\ge\lceil3n/4\rceil$ with $r_n=o(2^{n/2})$, for example $n$ or $n^2$. For a fixed $n$ take the primes in $2^{n-1}<p<2^n$. For each prime minimize over all $x$ of order at least $r_n$. Given $0<\rho_n<1$ let
~~~math
 \begin{aligned}
 U_n(p)&=\min_x\min_{A:\,\Pr(W_n(x)\in A)\ge\rho_n}|A|,
 \\ E_n(p)&=\min_x\mathsf H(W_n(x)).
 \end{aligned}
~~~
Equivalently $U_n(p)$ minimizes the number of different sums over **every** family of at least $\rho_n2^n$ masks. The family can depend on $p$ and $x$. Both a small retained fraction and a small discarded fraction are allowed. Suppose
~~~math
 \ln(1/\rho_n)+\ln(1/(1-\rho_n))=o(n).
~~~
Write $\mathcal Q_n$ for the lower $\theta_n$ quantile of a statistic over the primes, taking entry $\lceil\theta_n N_n\rceil$ in increasing order when there are $N_n$ primes. If $\theta_n\to0$ and $\limsup_n \ln(1/\theta_n)/n\le\ln2-2b_1$, then
~~~math
         \lim_n\frac{\ln\mathcal Q_n(U_n)}n
          =\lim_n\frac{\mathcal Q_n(E_n)}n=b_1 .                        \tag{2}
~~~
Both $\theta_n=2^{-n/2}$ and $\theta_n=1/\ln(2n)$ are admissible. For any fixed $C>0$ the two fractions $n^{-C}$ and $1-n^{-C}$ give the same rate.

In particular the lower quantile of the minimum number of sums over the single prescribed half-moment family of any fixed degree has lower rate at least $`0.99994\,b`$ and upper rate at most $b$ at either of these quantiles. This improves the factor $2^{-(d+1)}$ in the earlier estimate (7) for moments through degree $d$. The same bounds hold for the exact middle cardinality. A uniform positive lower bound on $b_1$ remains open, as does equality of $b_1$ and $b$. [The prescribed moments](pointwise-mixing-of-fixed-cardinality-subset-sums-of-powers.md#exact-growth-on-the-prescribed-moment-fiber-at-each-fixed-algebraic-unit)

## A probability estimate for every large family

For any finite list of weights in an abelian group, let $W$ be their sum with independent fair bits. For any family of mass at least $\rho>0$ whose sums occupy $T$ values,
~~~math
 \ln T\ge \frac{\mathsf H(W)}{1+u}-\frac{1+u}{u}\ln(1/\rho)
                 \qquad (0\lt u\le3).                                    \tag{3}
~~~
Indeed Hölder applied to the $T$ atoms bounds the captured mass by $T^{u/(1+u)}(\sum_y\Pr(W=y)^{1+u})^{1/(1+u)}$. The binary Rényi comparison gives $\mathsf H_{1+u}(W)\ge\mathsf H(W)/(1+u)$. Thus (3) holds uniformly even for families selected after the weights. For $\rho=e^{-o(n)}$ the loss from $\mathsf H(W)$ is $o(n)$ by taking $u$ of order $\sqrt{(1+\ln(1/\rho))/n}$. [Shannon and Rényi bounds for binary sums](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md)

In the prescribed moment construction take $L=2^{d+1}$ and $t=\lfloor n/L\rfloor$. A most frequent vector of local moments through degree $d$ at width $t$ has at least $2^t/\prod_{j=0}^d(1+t^{j+1})$ words. Concatenate $L$ independent choices from this family, complementing the blocks whose block indices have odd binary digit sum. Their global moments equal half the full moments on the first $Lt$ sites by the Thue–Morse identity. Set the remaining bits to zero. This gives at least $`2^n/\mathop{\mathrm{poly}}_d(n)`$ distinct masks on the prescribed fiber. By (3) their endpoints at any unit number at least
~~~math
                 \exp\bigl(nb_1-O_d(\sqrt{n\ln(2n)})\bigr).
~~~
At primes the same lower bound holds with $nb_1$ replaced by $E_n(p)$. The upper rate follows by inclusion in the ordinary support and the unrestricted quantile theorem. [Unrestricted quantiles](the-lower-quantile-of-ordinary-subset-sums-over-natural-width-primes.md#the-two-sides-of-the-quantile)

## The entropy sieve with a multiplier chosen at each prime

Suppose $0<s<s'<b_1$. For large $n$ set $T=\lfloor e^{sn}\rfloor$, and prescribe any fraction $\rho=\rho_n=e^{-o(n)}$. We show that the number of primes in the dyad admitting a multiplier of order at least $\lceil3n/4\rceil$ and a set of at most $T$ endpoints carrying mass $\rho$ or more is
~~~math
                       O(nT^2\rho^{-4}\ln(2n)).                        \tag{4}
~~~
Fix witnesses at all such primes. A random difference $F$ of two independent uniform binary words is nonzero and vanishes at any given witness with probability at least $\rho^2/T-2^{-n}\ge\rho^2/(2T)$ by Cauchy–Schwarz. Fix one nonzero $F$ and remove any monomial factor. Every remaining irreducible factor $P$, with sign chosen monic, has unit constant term, degree at most $n$ and $M(P)\le\sqrt n$ by Jensen and Parseval.

For each factor that vanishes at a witness, take one complex root $\alpha$. The native law $W_n(\alpha)$ has entropy at least $nb_1$. For nontorsion roots this is the definition of $b_1$ and subadditivity. A torsion root has order at least $\lceil3n/4\rceil$, since the order of each reduction divides the native order. At least $3n/4$ initial powers are therefore distinct. The entropy on these powers is greater than $0.2265\cdot3n/4>0.163n$ by the entropy bound for distinct roots of unity, and convolution with the remaining bits cannot decrease entropy. [Entropy for distinct roots of unity](a-discrete-gaussian-lower-bound-for-binary-sums-of-roots-of-unity.md)

Discard all masks whose native endpoint has mass above $e^{-s'n}$. The discarded endpoints number at most $e^{s'n}$ and their total mass is at most $e^{-\kappa n}$ for a fixed $\kappa>0$. Indeed choose $u>0$ small enough that $b_1/(1+u)>s'$ in (3). This truncation is common to all primes counted for this factor. At each such prime at least $\rho/2$ of the input mass survives inside its own witnessing family. For two independent uniform masks the probability that both belong to this surviving family and agree after reduction is at least $\rho^2/(4T)$. The probability of a native agreement among surviving masks is at most $e^{-s'n}$. Consequently, with probability at least $\rho^2/(8T)$ their difference $R$ vanishes at the modular witness while $R(\alpha)\ne0$.

For any one such pair the nonzero integer $\mathrm{Res}(P,R)$ is divisible by every witnessing prime at which this happens, and has magnitude at most $n^{\deg P}M(P)^{n-1}$. It has $O(\ln(2n))$ distinct prime divisors in the dyad. Averaging over this second pair bounds the number of primes counted for $P$ by $O(T\rho^{-2}\ln(2n))$. The first difference $F$ has at most $n$ factors. Averaging over $F$ and dividing by its per-prime detection probability proves (4). [Two-word detection in the unrestricted sieve](the-lower-quantile-of-ordinary-subset-sums-over-natural-width-primes.md#counting-primes-below-a-native-support-threshold)

There are $\asymp2^n/n$ primes in the dyad. Hence (4) is $o(\theta_n N_n)$, which gives the lower limit $b_1$ in (2) for the log support by taking $s\uparrow b_1$. For the entropy lower limit, if $E_n(p)\le s_0n$ with $0<s_0<s$, the minimizing law places at least $1-s_0/s$ of its mass on at most $e^{sn}$ atoms by Markov applied to the information $-\ln\Pr(W_n(x)=y)$ at a sampled endpoint $y$. Use (4) with this fixed positive fraction. If $b_1=0$ the lower limits follow directly by nonnegativity.

## Matching upper limits

Fix a nontorsion unit $\alpha$ and a block length $t$ with $\mathsf H(W_t(\alpha))/t<b_1+\epsilon$. These choices exist by the infimum definition. In a width $n$ word use $\lfloor n/t\rfloor$ independent blocks of length $t$ and one tail of length less than $t$. The tuple of native block endpoints has entropy at most $(b_1+\epsilon)n+t\ln2$. Its information is a sum of independent random variables between zero and $t\ln2$. By the bounded independent sum inequality, the tuples of information at most $(b_1+2\epsilon)n$ have mass at least $1-e^{-c_{\epsilon,t} n}$ for large $n$, and they number at most $e^{(b_1+2\epsilon)n}$. Each tuple determines the native endpoint.

A positive proportion of each sufficiently large dyad splits completely in the normal closure of the fixed unit field. Removing primes dividing a norm $N(\alpha^j-1)$ for $1\le j<r_n$ costs $O_\alpha(r_n^2/n)=o(N_n)$ primes. At each remaining split prime, a reduction of the unit gives an eligible multiplier. The modular sum is a function of its native endpoint. It has at most the entropy above and captures at least the required $\rho_n$ on at most the stated number of endpoints, since $\ln(1/(1-\rho_n))=o(n)$. As $\theta_n\to0$ this proves the upper limits in (2) on letting $\epsilon\downarrow0$. The same argument without reduction proves the corresponding limit $b_1$ for the characteristic-zero minimum over units and families. [Splitting and the norm sieve](the-lower-quantile-of-ordinary-subset-sums-over-natural-width-primes.md#the-two-sides-of-the-quantile)

## A collision estimate using any integral number of strips

For $R\ge1$ integral, put $\Theta(v)=\sum_{j\in\mathbb Z} e^{-2\pi^2vj^2}$ and
~~~math
 f_R(H)= H-\frac1R\ln
               \frac{\Theta((R/2)e^{-2RH})}{\Theta(R/2)} .
~~~
Then for each nontorsion unit $\alpha$ of log Mahler measure $H$ and every $n$,
~~~math
                 -\ln q_n(\alpha)\ge n f_R(H),
                 \qquad c_2\ge\sup_{R\ge1}f_R(h).                      \tag{5}
~~~
Poisson summation makes $f_R$ increasing. Indeed $e^{-RH}\Theta((R/2)e^{-2RH})/\Theta(R/2)$ is the ratio of $\sum_j\exp(-e^{2RH}j^2/R)$ to its value at $H=0$.

The arithmetic progression estimate for general masks also gives the first inequality of (5) for a consecutive mask, with an additional nonnegative rank term. We give the strip proof here to track the constants in (1) and the dependence on the number of independent words below. [Earlier rank correction and field-degree construction](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

We first explain why an arbitrary integer $R$ is available. For some $k\ge1$,
~~~math
                 k/[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]=R .
~~~
Use strong induction on $R$ simultaneously for every nontorsion unit. The case $R=1$ is immediate. Ratios multiply under successive powering, so the composite case follows from smaller factors. When $R$ is prime, raise the current unit repeatedly to the power $R$ until the first step where the relative field degree $e'$ is less than $R$. Each relative degree is at most $R$ by the power equation and the product cannot exceed the initial degree, so this step occurs. All earlier steps contributed ratio one. The current ratio is $R/e'$, and induction realizes a further factor $e'$ at the new unit. This proves the assertion.

Write $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$ and $\beta=\alpha^k$. The log measure of $\beta$ is $RH$, since each of its conjugates occurs $e$ times among the powered conjugates of $\alpha$. At width $N=kj$, group the positions into $R$ disjoint sets, indexed by $0\le i<R$, with sites
~~~math
         km+ie+l,\qquad 0\le m\lt j,\quad 0\le l\lt e .
~~~
The law $\lambda_i$ of the sum on this set is a fixed scalar multiple of the law of $\sum_{l<e}\alpha^l W_j^{(l)}(\beta)$ with independent copies. The $e$ coordinates are linearly independent over $\mathbb Q(\beta)$. Thus the collision probability of the sum of $R$ independent samples of $\lambda_i$ is the $`e`$th power of the corresponding probability for $W_j(\beta)$. The native Gaussian estimate for $R$-fold convolution bounds this by
~~~math
 \left[
     e^{-RH}\frac{\Theta((R/2)e^{-2RH})}{\Theta(R/2)}
 \right]^{ej}
           = e^{-Nf_R(H)}.
~~~
This uses the collision inequality for every positive log measure, with no smallness hypothesis. [Native Gaussian convolution bound, equation (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

On the character torus of the additive group $\mathbb Z[\alpha]$, with normalized Haar measure, Parseval and Hölder give
~~~math
      q_N(\alpha)=\int\prod_{i\lt R}|\widehat\lambda_i|^2
        \le\prod_{i\lt R}\left(\int|\widehat\lambda_i|^{2R}\right)^{1/R}
        \le e^{-Nf_R(H)} .
~~~
Each integral on the right is precisely the collision probability just bounded. Concatenating $k$ pairs of matching blocks gives $q_n(\alpha)^k\le q_{kn}(\alpha)$, proving (5) at every width.

## The constant and the small-measure error

For the explicit constant in (1), take $R=3$. Put $H_0=163/1000$, $x=3\pi^2e^{-6H}$, and $D(H)=\ln\sum_j e^{-xj^2}$. Throughout $0\le H\le H_0$ we have $x>11.134$ and $e^{11.134}>68400$. For example the first inequality follows from $\pi>3.14159$ and bounding $e^{0.978}$ by its Taylor sum through degree ten plus $(0.978)^{11}/(11!(1-0.978/12))$. The Taylor sum for $e^{11.134}$ through degree $35$ gives the second inequality.

Under weights proportional to $e^{-xj^2}$ write $\mu$ for the mean of $j^2$. Then $\mu<1/2$ by comparison with $2\sum_{j\ge1}j^2/68400^j$, and
~~~math
   D''(H)=36x\bigl(x\mathop{\mathrm{Var}}(j^2)-\mu\bigr)\ge0
~~~
since $`\mathop{\mathrm{Var}}(j^2)\ge\mu-\mu^2`$. Convexity and the geometric series give, for $0<H\le H_0$,
~~~math
 \frac{H-f_3(H)}{H}=\frac{D(H)-D(0)}{3H}
       \le\frac{D(H_0)}{3H_0}
       \le\frac{2}{68399\cdot3H_0}<0.00006 .
~~~
As $h\le H_0$ this proves (1), with $h=0$ immediate.

For small positive $h$ one may take $R$ nearest to $1/(2h)$. The function $v e^{-2v}$ has its maximum at $1/2$ and its first derivative vanishes there, so
~~~math
              \pi^2R e^{-2Rh}=\frac{\pi^2}{2\mathrm e\,h}+O(h).
~~~
The numerator theta series in (5) differs from one by $`O(\exp(-\pi^2/(2\mathrm e\,h)))`$ and the denominator is at least one. Consequently the relative loss in the bound for $c_2$ is $`O(\exp(-\pi^2/(2\mathrm e\,h)))`$. The same statement applies to each individual unit, with $H$ in place of $h$. In particular any discrepancy between the prescribed moment lower rate and the unrestricted upper rate in (1) is confined to this error at small measure.

## Collision of sums of several independent ordinary words

For any integer $R\ge1$, let $q_n^{(R)}(\alpha)$ be the probability that two independent sums of $R$ fair words of width $n$ agree. Then
~~~math
  -\frac{\ln q_n^{(R)}(\alpha)}n
       \ge f_{3,R}(H)
       =H-\frac13\ln\frac{\Theta((3R/2)e^{-6H})}{\Theta(3R/2)}
       \ge h-\frac{2}{3(68400^R-1)} .                                  \tag{6}
~~~
Indeed use three strips in (5). The integrand becomes $\prod_{i<3}|\widehat\lambda_i|^{2R}$. Hölder now requires the collision probability for $3R$ samples of each strip, so the Gaussian bound uses convolution order $3R$ at log measure $3H$. Concatenation again covers every width. Poisson summation gives monotonicity of $f_{3,R}$ as in (5). For $0\le H\le0.163$, the log in (6) is at most $2\sum_{j\ge1}68400^{-Rj}=2/(68400^R-1)$ by the bound on $x$ above. At every unit we can apply this last estimate at $h$ since $f_{3,R}(H)\ge f_{3,R}(h)$.

## Degrees of possible exceptions on the prescribed moment fiber

Fix $d\ge0$, $L=2^{d+1}$ and $n=Lt$. Let $V_n$ count distinct endpoints of the half-moment masks through degree $d$ described above. For fixed $0<\epsilon<b$, suppose a nontorsion unit $\alpha$ of degree $D$ has $V_n(\alpha)\le2e^{(b-\epsilon)n}$. Then for all sufficiently large $n$,
~~~math
  \frac{\epsilon n}{2(L-1)\ln(2n+1)}
      \le D\le \frac{b-\epsilon-b_1}{\ln2-b_1}n
                     +O_d(\sqrt{n\ln(2n)}).                            \tag{7}
~~~
In particular along any such sequence the upper limit of $D/n$ is below $1.85\cdot10^{-5}$ by (1) and $h<0.163$.

To see the upper bound let $H_j=\mathsf H(W_j(\alpha))$, $H_0=0$. The increment $H_j-H_{j-1}$ is the mutual information of the first bit with $W_j$, since conditioning on that bit leaves a scaled independent word. Adding the next independent summand decreases this mutual information, so the increments decrease to the limiting entropy rate, at least $b_1$. For the first $D$ positions the powers are rationally independent. Thus
~~~math
 \ln V_n(\alpha)\ge H_n-O_d(\sqrt{n\ln(2n)})
       \ge nb_1+\min(n,D)(\ln2-b_1)-O_d(\sqrt{n\ln(2n)})
~~~
by (3). The hypothesis excludes $D\ge n$ for large $n$ and gives the upper bound. For the lower bound the uniform estimate by carries gives $\ln V_n(\alpha)\ge nb-(L-1)D\ln(2n+1)-O_d(\ln(2n))$. The fixed factor two is absorbed for large $n$. [Counting possible carries at the block cuts](pointwise-mixing-of-fixed-cardinality-subset-sums-of-powers.md#degrees-at-which-the-native-moment-count-could-lose-rate)

For either quantile $1/\ln(2n)$ or $2^{-n/2}$ and the order cutoffs of (2), suppose the quantile of the primewise minimum of $V_n(x)$ is at most $T=\lfloor e^{(b-\epsilon)n}\rfloor$. For each sufficiently large such $n$ there is a unit as in (7). To prove this, suppose every nontorsion unit has at least $2T$ native endpoints on the prescribed family. A torsion root of order at least $3n/4$ also has at least $2T$ there by its entropy bound above and (3). Repeat the unrestricted support sieve with both sampled words uniform on the prescribed masks. The chance that their nonzero polynomial difference detects a selected witness is at least $1/T-1/|\mathcal A|\ge1/(2T)$, where $`|\mathcal A|\ge2^n/\mathop{\mathrm{poly}}_d(n)`$ is the number of such masks. For each detecting irreducible factor take $2T$ native representatives from this family. At each witness they yield at least $T$ merged pairs, and each pair can merge at only $O(\ln(2n))$ primes by the same nonzero resultant bound as in (4). Summing over the at most $n$ factors and averaging bounds the number of primes by $O(nT^2\ln(2n))$. This is below both quantile ranks since $2b<(\ln2)/2$. This contradiction supplies a unit with $V_n(\alpha)<2T$. Consequently any strict shortfall of the limiting lower quantile rate from $b$ requires unbounded native degrees within (7). [Unrestricted representative sieve](the-lower-quantile-of-ordinary-subset-sums-over-natural-width-primes.md#counting-primes-below-a-native-support-threshold)
