# Positive Fourier vectors at the last entropy increment

## A single family of translations

Let $p$ be an odd prime, $x$ a nonzero residue and $n\ge2$. Use natural logarithms. On $`C_p`$ let $`Y_m`$ be the binary reading on the first $m$ powers of $x$, starting at one, with independent fair bits. Write $`A_m`$ for its support and $`H_m`$ for its entropy. Put

~~~math
   \sigma=H_n/n,\qquad a=H_n-H_{n-1},\qquad e=\sigma-a.
~~~

The increments are nonincreasing by the [first-bit information formula](the-rank-and-the-common-factor-from-one-entropy-increment.md#a-bound-using-the-last-bit), so $`0<a\le\sigma`$. For a vector $f$ of norm one in counting measure, use

~~~math
 \begin{aligned}
   D_i(f)&=\tfrac12\sum_y |f(y+x^i)-f(y)|^2,
   \\ D_m^*(f)&=\sum_{0\le i\lt m} D_i(f),
   \\ S(f)&=-\sum_y |f(y)|^2\ln |f(y)|^2 .
 \end{aligned}
~~~

The index on $`D_i`$ denotes a single site. Define the following log average over all frequencies, including zero,

~~~math
 \begin{aligned}
  V_m(\xi)&=\sum_{i\lt m}(1-\cos(2\pi\xi x^i/p)),
  \\ F_m(t)&=-\ln\left(\frac1p\sum_{\xi\bmod p} e^{-t V_m(\xi)}\right),
                       \qquad t\ge0.
 \end{aligned}
~~~

**Theorem.** For every input and $t\ge1$,

~~~math
  \boxed{\begin{aligned}
 (1-e^{-t})H_n\le F_n(t)&\le H_n+Cna\ln(2+t),
 \\ F_n(t)\le\min_{\|f\|_2=1}\{S(f)+tD_n^*(f)\}
                   &\le F_n(t)+t F_n'(t).
  \end{aligned}}                                                       \tag{1}
~~~

The second upper bound uses a single vector $`f_t`$, strictly positive both in space and in the unitary Fourier transform. This estimate concerns all the translation directions. For the log Sobolev constant of two affine steps see [the affine comparison](../2026-12-21/the-logarithmic-sobolev-constant-of-two-affine-permutations.md).

Now assume $p>2^{n-1}$, $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $\sigma$ sufficiently small. With absolute $c,C>0$ put

~~~math
         b=e+\sigma\exp(-c/\sigma),\qquad L=\ln(1/\sigma).
~~~

Then uniformly in $1\le m\le n$ and $\sigma^{-1}\le t\le\sigma^{-3}$,

~~~math
   \boxed{\begin{aligned}
          F_m(t)&=m\sigma+O(nb),\qquad t F_m'(t)\ll nb,
       \\ S(f_t)&=H_n+O(nb),\qquad
       tD_i(f_t)\ll \min\left(\sigma,\frac{nb}{\min(i+1,n-i)}\right)
                                      \quad (0\le i\lt n).
   \end{aligned}}                                                       \tag{2}
~~~

Here $`f_t`$ always uses width $n$. In particular the bound on **every** site in the middle half is $O(b/t)$. Moreover, $`\sum_y |f_t(xy)-f_t(y)|^2\ll\sigma`$. One can choose a common $t$ in this interval such that $`tD_n^*(f_t)\ll nb/L`$.

The estimate in the regime $e\ll\sigma$ comes from a prefix of length a small fixed fraction of $n$. For every integer $K\ge1$ it gives

~~~math
 \boxed{\begin{aligned}
      0\le \ln |K A_m|-H_m&\le Cnb(1+\ln K/L),
      \\ \mathsf H\left(\sum_{i\lt m} Z_i x^i\right)
                &\le H_m+Cnb(1+\ln K/L)
                       \quad (\mathop{\mathrm{Cov}} Z\preceq K^2 I).
 \end{aligned}}                                                        \tag{3}
~~~

The $`Z_i`$ in (3) are integer digits with finite variances and can be dependent. The notation $`K A_m`$ means the sum of $K$ copies of the support, so the digits in that count range from zero to $K$.

## From entropy to the positive Fourier vector

Write $`T_y`$ for translation by the residue $y$. For any probability law $P$ and an independent fair bit $B$ the information in $U+B x^i$ about $B$, where $U$ has law $P$, is the Jensen–Shannon divergence of $P$ and $`T_{x^i}P`$. We will use

~~~math
   \tfrac12 D_i(\sqrt P)\le
     \mathsf I(B;U+B x^i)\le D_i(\sqrt P).
~~~

Indeed under the average law put $`z=(P-T_{x^i} P)/(P+T_{x^i} P)`$. The information is the mean of $\phi(z)=((1+z)\ln(1+z)+(1-z)\ln(1-z))/2$. The energy is the mean of $1-\sqrt{1-z^2}$. The lower comparison uses $\phi(z)\ge z^2/2$ and the upper one follows by integrating $`\mathop{\mathrm{arctanh}}(z)\le z/\sqrt{1-z^2}`$ for $`0\le z<1`$.

Add independent noise of law $`|f|^2`$ to $`Y_m`$. Entropy cannot decrease, and each extra binary digit on top of this noise costs at most its information in the presence of the original noise alone. Since taking absolute values decreases the energy,

~~~math
                     H_m\le S(f)+D_m^*(f).                            \tag{4}
~~~

Use the unitary Fourier transform in counting measure. The [entropy uncertainty inequality](https://www.math.ucla.edu/~tao/247b.1.07w/notes9.pdf#page=13) gives $S(f)+S(\widehat f)\ge\ln p$. Indeed interpolate the Fourier operator norms at $1\to\infty$ and $2\to2$ to get
$`\|\widehat f\|_{r/(r-1)}\le p^{1/2-1/r}\|f\|_r`$ for $`1<r\le2`$, then differentiate the logarithms at equality at $r=2$. Nonnegativity of the relative entropy of $`|\widehat f|^2`$ against the Gibbs law proportional to $`e^{-tV_m}`$ now gives

~~~math
           S(f)+tD_m^*(f)\ge \ln p-S(\widehat f)
                      +t\sum_\xi |\widehat f(\xi)|^2 V_m(\xi)
                    \ge F_m(t).
~~~

Let $`P_{m,s}`$ be the law of $`\sum_{i<m} Z_i x^i`$, where each $`Z_i`$ is the difference of two independent Poisson digits of mean $s/2$, all digits independent. Its unitary transform is $`p^{-1/2}e^{-sV_m}`$. For $s=t/2$ normalize this law in $\ell^2$ to obtain $`f_{m,t}`$, and write $`f_t=f_{n,t}`$. Positivity follows from the transform formula and the presence of the step one for $t>0$. By Parseval,

~~~math
     D_m^*(f_{m,t})=F_m'(t),\qquad
     S(f_{m,t})\le 2\ln\|f_{m,t}\|_1=F_m(t).
~~~

The entropy inequality here is Jensen's inequality applied to the mean of $`1/|f|`$ under $`|f|^2`$. By (4) we have $`F_m'+F_m\ge H_m`$. Integrate from zero to get $`F_m(t)\ge(1-e^{-t})H_m`$. We will use the further inequality

~~~math
         F_m(t)\le \mathsf H(P_{m,t}).                                 \tag{5}
~~~

Indeed $`e^{-F_m(t)}=P_{m,t}(0)`$ is the largest probability by the nonnegative transform.

## Arbitrary independent digits at cost proportional to the last increment

No size or order assumption is needed here. For independent integer digits with $`\mathbb E |Z_i|^4\le K^4`$, $K\ge1$, we claim

~~~math
         \mathsf H\left(\sum_{i\lt n} Z_i x^i\right)
                    \le H_n+Cna\ln(2K).                              \tag{6}
~~~

The Poisson differences at time $t$ have fourth moment $t+3t^2$, as follows by differentiating $\exp(t(\cosh u-1))$. Thus (6) and (5) finish (1).

Let $`W=Y_{2n}`$, using independent digits separate from those to be estimated. At every one of its positions, one side has at least $n-1$ consecutive sites of noise. The information about a new bit in this direction is therefore at most $a$. For the left side use the last bit in a consecutive list and for the right side the first bit. Hence $`D_i(\sqrt{\mathop{\mathrm{law}}(W)})\le2a`$ for $`0\le i<2n`$. For independent copies $W',W''$,

~~~math
        h=\mathsf H(W+W')-\mathsf H(W)\le 2na,\qquad
           \mathsf H(W+2W')\le \mathsf H(W)+3h .
~~~

The first estimate follows by adding the bits successively. For the second, the mutual information of $W+2W'$ with $W'+W''$ is at most $h$, by giving $W,W'$ instead of their indicated combination. Subtract $W'+W''$ under this conditioning. The entropy of $W+W'-W''$ is at most $\mathsf H(W)+2h$ by symmetry of each word about its center and the decrease of information on adding noise.

Put $`J=\lceil\log_2 K\rceil`$. Add noise $`R=\sum_{j=0}^J 2^j W_j`$ with independent copies $`W_j`$. By retaining just the preceding scale as noise in each addition,

~~~math
        \mathsf H(R)\le H_{2n}+3Jh\le H_n+na+3Jh .
~~~

It remains to bound the information about a single digit $`Z_i`$ in $`R+Z_i x^i`$. Indeed independent digits given one after another cost no more than the sum of these bounds. Write $`Z_i`$ in radix two through position $J-1$, using low digits zero or one and a signed top digit $`\lfloor Z_i/2^J\rfloor`$. Its fourth moment is bounded absolutely. Give the noisy readings of the individual digits separately, with noise $`W_j`$ on digit $j$. Their scaled sum is the required reading. By conditional independence their combined information is at most the sum of the individual informations.

For completeness let $Z$ be an integer digit with bounded fourth moment, with masses $`q_k`$, and $`P_k`$ the law of $W+k x^i$. Put $`Q=\sum q_k P_k`$. For $`q_k>0`$,

~~~math
    D_{\rm KL}(P_k\Vert Q)\le C\ln(\mathrm e/q_k)
                          \|\sqrt{P_k}-\sqrt Q\|_2^2 .
~~~

In fact $`z\ln z-z+1\ll\ln(\mathrm e/q_k)(\sqrt z-1)^2`$ for $`0\le z\le1/q_k`$, by continuity of the ratio through one and the elementary bound at $z\ge4$. The squared distance is at most $`\sum_l q_l\|\sqrt{P_k}-\sqrt{P_l}\|_2^2\ll a(1+k^2)`$ by concavity of the square root and the triangle inequality along integer steps. Average over $k$ to get information $O(a)$, using $`q_k\ln(1/q_k)\le k^2 q_k+e^{-1-k^2}`$. This applies at each of the $J+1$ scales and proves (6).

## Keeping the excess on a short prefix

We now impose the extra hypotheses of (2). We construct one monic integral polynomial $G$ of degree $d$ with unit constant term and $G(x)=0\bmod p$. Write $h=\ln M(G)$ and $`J_G(m)`$ for the log covolume of its first $m$ shifts less $mh$. We claim

~~~math
       \boxed{\displaystyle
          n|h-\sigma|+J_G(n)+dL\ll nb .}                              \tag{7}
~~~

We use two different polynomial choices. First apply [the fixed-price lift (13)–(14)](a-common-divisor-at-nearly-the-full-joint-depth.md#a-smaller-charge-for-the-coefficients) starting at width $2n$. It gives a nontorsion algebraic unit $\alpha$ reducing to $x$ for which the fair binary entropy $`H_i(\alpha)`$ satisfies

~~~math
             H_i(\alpha)\le H_i+O(ne)\le ia+O(ne)
                                   \qquad(1\le i\le n).
~~~

Indeed the cited lift loses at most a fixed small constant times the full degree, which is at most $2ne$. Passing to a marked irreducible factor can only decrease entropy. The proof applies unchanged when $p>2^{n-1}$ rather than only at $n$-bit primes, since its only size requirement is that the tested costs be below $\ln p$. Equivalently this follows from [the fixed price argument (5)](one-series-with-an-exact-adjacent-ratio-and-an-abel-limit.md#paying-for-reduction-with-the-independent-initial-bits) by testing at the full degree $D$, where the entropy before reduction is $D\ln2$ and $`H_D\le Da+ne`$.

Fix a small absolute $\delta>0$ to be chosen below, and take $j=\lfloor\delta n\rfloor$. Let $S$ be the log support of the length-$`j`$ binary sum at $\alpha$. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $`S/j\le96 H_j(\alpha)/j\ll_\delta \sigma`$. Thus the rate is sufficiently small after fixing $\delta$. Take $G$ to be the primitive gcd of the minimizing lattice at price $\ln\sqrt2$ for this native prefix, as in the [peak and full gcd estimates (1)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md). It vanishes at $\alpha$ and hence at $x$. In particular $`0<h\le S/j`$. Those estimates give, with $X=S-jh$,

~~~math
 \begin{aligned}
     J_G(j)+d\ln(j/S)&\ll X,
     \\ X&\le C_1\big(j(a-h)+C_2ne+C_2jh\exp(-c_0/h)\big).
 \end{aligned}                                                        \tag{8}
~~~

Indeed the peak bound gives $`X\ll H_j(\alpha)-jh+Cjh\exp(-c_0/h)`$, and the entropy of this prefix is at most $ja+O(ne)$. The degree term follows from the [codimension estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), since degree is at most codimension. All constants in (8) are independent of the chosen $\delta$. Also $\ln(j/S)\ge L/2$ eventually for each fixed $\delta$. The [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
     J_G(n)\ll (J_G(j)+d)\frac{\ln(n/d)}{\ln(j/d)}\ll X .
~~~

The last constant is absolute independently of $\delta$, since $d/j\to0$ and the logarithm ratio is at most two once $\sigma$ is sufficiently small in terms of $\delta$. By the [recurrence zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width),

~~~math
                      n\sigma\le\ln|A_n|\le nh+C_3 X
~~~

with $`C_3`$ independent of $\delta$. It follows that $`a-h\le C_3 X/n`$. Choose $\delta$ with $`C_1 C_3\delta\le1/2`$. This absorbs the first term on the right of (8). Now $`h\ll_\delta\sigma`$, so for a sufficiently small absolute $c>0$ in the definition of $b$ we have $X\ll nb$. Nonnegativity of the final bracket in (8) also gives $h-a\ll nb/j\ll b$. This proves (7).

For $m\le n$ the excess $`J_G(m)`$ is at most $`J_G(n)`$ by Jensen on orthogonalized shifts. Thus the same zonotope bound gives $`\ln |K A_m|\le mh+O(J_G(n)+d\ln(1+K))`$ for $m\ge d$. For $`m<d`$ use the digit count. Since $`H_m\ge m\sigma`$, this proves the first line of (3).

For the second line let $V$ have columns the first $m$ monomials modulo $G$ in the power basis. For $m\ge d$ we have $VV^{\mathsf T}\succeq I$, and the [complementary minor identity](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives
$`\tfrac12\ln\det(VV^{\mathsf T})=(m-d)h+J_G(m-d)`$. The integer vector $VZ$ determines the residue. Adding independent uniform noise on the unit cube converts its entropy exactly into differential entropy. The covariance of this sum is bounded by $(K^2+1/12)VV^{\mathsf T}$. Comparing to the Gaussian with the same covariance gives

~~~math
          \mathsf H(VZ)\le (m-d)h+J_G(m-d)+O(d\ln(1+K)).
~~~

For $`m<d`$ apply the cube and Gaussian argument directly to $Z$. This proves (3), also for real $K\ge1$ in the covariance statement.

## Positivity and all interior translations

Use the probability on frequencies proportional to $`\exp(\sum_i t_i c_i(\xi))`$ with arbitrary nonnegative weights, where $`c_i(\xi)=\cos(2\pi\xi x^i/p)`$. The covariance of any two cosines is nonnegative. This holds even for any two integer frequencies in place of $x^i$ in the tested pair.

Indeed express the covariance as half the expectation of the product of two differences on independent frequencies $\xi,\xi'$. In the unnormalized double sum substitute $\xi=u+v$, $\xi'=u-v$, an invertible change since $p$ is odd. The weight becomes

~~~math
               \prod_i\exp(2t_i c_i(u)c_i(v)).
~~~

The product of differences is four times $s(u)s(v)$, where $s$ is the product of the two corresponding sines. Expanding the exponentials gives a sum of squares with nonnegative coefficients. This proves the assertion.

Consequently the mean of each $`1-c_i`$ decreases weakly on increasing any weight, by differentiation. With all the weights equal to $t$ on $[0,m)$ and zero elsewhere, these means are the individual energies of $`f_{m,t}`$. Also $`F_m(t)-F_{m-1}(t)`$ decreases weakly with $m$ at fixed $t$. Indeed integrate the mean of $`1-c_0`$ as its weight goes from zero to $t$ while keeping the weights at $1,\ldots,m-1$ fixed at $t$. The omitted-first-site average is the shorter average by invertibility of $x$.

By (3) and (5), since the variance of a Poisson difference at time $t$ is $t$,

~~~math
      m\sigma-O(nb)\le (1-e^{-t})H_m\le F_m(t)
                 \le H_m+O(nb)\le m\sigma+O(nb)
~~~

uniformly on $1/(2\sigma)\le t\le\sigma^{-3}$. Use $`c<1/2`$ in $b$ and $`H_m\le ma+ne`$. Concavity in $t$ gives $`t F_m'(t)\le 2(F_m(t)-F_m(t/2))\ll nb`$ on the interval in (2). Also $`S(f_t)`$ is between $`H_n-F_n'(t)`$ and $`F_n(t)`$ by (4).

For a site $i$ of the full word, turn off its weight and add it back. The gain in log cost is at least $`tD_i(f_t)`$ by monotonicity. If we delete all positions on the shorter side of $i$ first, this gain can only increase. The remaining interval has length $l\ge n/2$ including $i$, and the endpoint gain is $`F_l(t)-F_{l-1}(t)\le F_l(t)/l\ll\sigma`$. To improve this in the interior put $m=\min(i+1,n-i)$. For each $`j<m`$ take a subinterval of length $m$ with $i$ at offset $j$. Dropping the other sites can only raise the energy at $i$. By dilation this gives $`D_i(f_t)\le D_j(f_{m,t})`$. Average over $j$ to get the second estimate in (2).

The scalar product of $`f_t`$ and its dilation is the ratio of two frequency sums. The numerator uses the same $n-1$ common weights $t$ as the denominator and weight $t/2$ on both endpoints of the union. Increasing both to $t$ gives a lower bound $`\exp(F_n(t)-F_{n+1}(t))\ge\exp(-F_n(t)/n)`$ on this scalar product. Finally integrate $`t F_n'(t)`$ against $dt/t$ on $[\sigma^{-1},\sigma^{-3}]$. The total is $O(nb)$, proving the asserted choice of $t$.

## The cost of a sequence of signed translations

Write $`g(y)=\langle f_t,T_y f_t\rangle=P_{n,t}(y)/P_{n,t}(0)`$ and $\lambda(y)=-\ln g(y)$. The covariance argument applies also on pairs of frequencies, with the same invertible change of variables component by component. For two independent Gibbs frequencies $\xi,\xi'$ take the cosines corresponding to the directions $(y,y)$ and $(z,-z)$. Their separate means are $g(y)^2,g(z)^2$. The product-to-sum identity gives

~~~math
                    g(y+z)g(y-z)\ge g(y)^2 g(z)^2 .                    \tag{9}
~~~

This is the geometric mean version of the comparison in [McMurray Price, Corollary 2.6](https://arxiv.org/pdf/1612.07306#page=3). In particular $\lambda(ky)\le k^2\lambda(y)$ for every integer $k$, by summing the second differences along the line with step $y$ and using evenness.

Start at zero. At step $j$ choose an integer $`k_j`$ and a position $`i_j`$ in $[0,n)$ using any past information, then add $`\varepsilon_j k_j x^{i_j}`$ with a fresh fair sign. Positions may repeat. If $Q$ is the resulting law after finitely many steps, conditioning at each step and applying (9) gives

~~~math
   D_{\rm KL}(Q\Vert P_{n,t})+\mathsf H(Q)
      =F_n(t)+\mathbb E_Q\lambda
      \le F_n(t)+\mathbb E\sum_j k_j^2\lambda(x^{i_j}).               \tag{10}
~~~

In the range of (2), $`\lambda(x^i)=-\ln(1-D_i(f_t))\le 2D_i(f_t)`$. For the ordinary sum of independent signs on all $n$ sites, $`\mathsf H(Q)=H_n`$ since $p$ is odd. Hence

~~~math
                       D_{\rm KL}(Q\Vert P_{n,t})\ll nb .
~~~

This uses the same heat law at every site. More generally, (10) bounds the entropy of an adaptive walk confined to the middle half of the list by $`H_n+O(nb+(b/t)\mathbb E\sum_j k_j^2)`$, with no bound on the number of visits to an individual position.

These results leave open an absolute positive lower bound for $a$ on the eligible small-entropy inputs. They show how a small increment and a nearly constant entropy slope constrain a single positive vector and every translation on the middle half of the list.
