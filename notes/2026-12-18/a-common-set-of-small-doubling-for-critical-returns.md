# A common set of small doubling for critical returns

Let $x\in\mathbb F_p^\times$, with $p$ prime. Use the steps $g_i=x^i$ for $0\le i<N$ and put

~~~math
 S(v)=\sum_{i\lt N}v_i g_i,\qquad
 |v|=\#\{i:v_i\ne0\},\qquad
 Z(z)=\sum_{v:\,S(v)=0}z^{|v|},\qquad v\in\{0,1,-1\}^N .
~~~

All sets, sums of sets and convolutions below are in the additive group of $\mathbb F_p$. Suppose along a sequence that

~~~math
 a\to0,\qquad M=aN\to\infty,\qquad z_0=a/2,\qquad
 \ln Z(z_0)=o(M).
~~~

Suppose also that for some $k\sim M$ the number of returning words of weight $k$ is at least $z_0^{-k}e^{-o(M)}$. These are the hypotheses of the [half-word entropy theorem](the-entropy-of-half-of-a-critical-return.md).

**Theorem.** There is one symmetric set $D$ containing zero, chosen before any family of words or power shift, with

~~~math
 \boxed{\begin{aligned}
   \ln |D|&=M+o(M),\qquad \ln |D+D|=M+o(M),
   \\ \ln |D\cap x^jD|&\ge M-a|j|-o(M),
   \\ \ln |D+x^jD|&\le M+a|j|+o(M)
 \end{aligned}}                                                       \tag{1}
~~~

for every integer $j$, with the same errors for all $j$. In particular the intersection and sumset both have log size $M+o(M)$ simultaneously on any range $|j|\le J$ with $J=o(N)$.

There is a simultaneous version. Take integer Laurent polynomials $R_1,\ldots,R_m$ with $R_1=1$ and let $s$ be the largest exponent used minus the smallest. For any fixed bound on the sum of the absolute values of all their coefficients,

~~~math
 \boxed{\displaystyle
      \ln|\{y:R_\ell(x)y\in D\ \text{for all }\ell\}|
                 \ge M-a\min(s,N)-o(M).}                            \tag{2}
~~~

The cost counts the span of exponents just once. For instance a fixed number of shifts in an interval of length $o(N)$ containing zero has a common intersection of log size $M+o(M)$.

Fix $0<u\le1$ and take **any** family $\mathcal F$ of distinct returning words of weight $h\sim uM$ with

~~~math
                         |\mathcal F|z_0^h\ge e^{-o(M)} .             \tag{3}
~~~

Choose $V$ uniformly in $\mathcal F$ and retain each of its nonzero terms independently with probability $1/2$, keeping its sign. Let $Y$ be the sum of the retained terms. Then

~~~math
                   \boxed{\displaystyle
                    \max_t\Pr\{Y\in t+D\}\ge e^{-o(M)} .}             \tag{4}
~~~

In fact, for any list in (2) with span $s=o(N)$ one may replace $D$ in (4) by the simultaneous intersection in (2). The translate may depend on the family and the list. On one such translate there are at least $\exp(uM-o(M))$ distinct such readings. For $u=1$ they form a set $T$ with $\ln|T|=M+o(M)$ and $\ln|T+x^jT|=M+o(M)$ for $|j|\le J=o(N)$. The conclusions on readings use independent fair marking, allowing the number retained to fluctuate.

In particular, if the [complementary profile construction](primitive-returns-or-complementary-fourier-averages.md#splitting-into-two-parts) gives families at two intermediate weights, their readings must be accommodated by translates of the same $D$ as at the full weight. Equation (4) is a lower bound on the exponential scale. It allows a fraction tending to zero.

## A walk whose first and fourth return probabilities have the same exponent

Write $\chi_\xi(y)=\exp(2\pi i\xi y/p)$ and $C(\xi)=N^{-1}\sum_{i<N}\Re\chi_\xi(g_i)$. Integrate frequencies with normalized counting measure. We use the Fourier transform $\widehat f(\xi)=\sum_y f(y)\chi_\xi(y)$ and counting measure for convolution in the original group.

Let $P$ be the distribution of the sum of a Poisson number of independent steps with mean count $M$, each step uniform on the list of $2N$ signed steps. It is symmetric, and summing the Poisson series gives

~~~math
                       \widehat P(\xi)=e^{-M(1-C(\xi))}.
~~~

The transform is nonnegative, so $P(y)\le P(0)$. By orthogonality,

~~~math
 Z(z_0)=\int\prod_{i\lt N}(1+a\Re\chi_\xi(g_i))\,d\xi .
~~~

The log of the product differs from $MC(\xi)$ by $O(Na^2)=o(M)$ uniformly. Thus

~~~math
            \|P\|_\infty=P(0)=e^{-M+o(M)},\qquad
                         P^{*4}(0)=e^{-M+o(M)} .                     \tag{5}
~~~

For the lower bound in the second identity, apply the [positive angular average estimate (4)](primitive-returns-or-complementary-fourier-averages.md#from-a-coefficient-to-a-positive-angular-average) with a single mask and the weight $k\sim M$. It gives a set of frequencies of measure $e^{-M+o(M)}$ with $C(\xi)\ge1-o(1)$. On that set $\widehat P^4\ge e^{-o(M)}$. The reverse bound follows from $0\le\widehat P\le1$.

## Extracting a set with small doubling

Take the threshold $`\rho=P^{*4}(0)/8`$ and put $`L=\{y:P(y)\ge\rho\}`$. Then $|L|\le1/\rho=e^{M+o(M)}$. In $`P^{*4}(0)`$ the contribution where a given one of the four entries lies outside $L$ is at most $\rho$, since the other three determine it and their probabilities sum to one over all triples. By symmetry the additive energy $\mathcal E(L)$, counting ordered solutions of $a+b=c+d$ in $L$, satisfies

~~~math
 \mathcal E(L)\|P\|_\infty^4\ge P^{*4}(0)/2,\qquad
 \mathcal E(L)\ge e^{3M-o(M)} .
~~~

Since $\mathcal E(L)\le |L|^3$, we have $|L|=e^{M+o(M)}$ and $K=|L|^3/\mathcal E(L)=e^{o(M)}$.

The quantitative Balog–Szemerédi–Gowers theorem of [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2) with $\varepsilon=1/4$ gives a subset $B\subseteq L$ with

~~~math
                  |B|\ge\tfrac34 K^{-1/2}|L|,\qquad
                  |B-B|\ll K^4 |B|.
~~~

In particular $|B|=e^{M+o(M)}$ and $P(B)\ge\rho|B|\ge e^{-o(M)}$. Set $D=B-B$.

We record the elementary set estimates used below. For nonempty finite sets $U,V,W$,

~~~math
                 |U-W|\,|V|\le |U-V|\,|V-W| .                       \tag{6}
~~~

Indeed fix one representation $u-w$ of each difference and send that difference and $v$ to $(u-v,v-w)$, an injection. Put $R=|B-B|/|B|$ and choose nonempty $X\subseteq B$ minimizing $r=|X-B|/|X|\le R$. Then $|X+C-B|\le r|X+C|$ for every nonempty finite $C$. To prove it, insert translates $X+c$ successively. If $X'+c$ is the part already covered, at most $|X-B|-|X'-B|\le r(|X|-|X'|)$ new points arise after subtraction of $B$. This also holds for $X'$ empty. Take $C=-B$ and apply (6) with $U=W=B+B$ and $V=X$. It follows that

~~~math
                   |D+D|\le |X-B-B|^2/|X|\le R^4|B| .
~~~

Since $R=e^{o(M)}$, this proves the first line of (1).

## The same set works for every short shift

Use the function $`f=1_B*1_{-B}/|B|`$, so $0\le f\le1_D$, $f(0)=1$ and $\widehat f=|\widehat{1_B}|^2/|B|$. Let $`d\omega(\xi)=\widehat f(\xi)\,d\xi`$, a probability measure. By Parseval and Cauchy–Schwarz,

~~~math
 \Lambda=\int\widehat P^2\,d\omega
    =\frac{\|P*1_{-B}\|_2^2}{|B|}
    \ge\frac{|B|P(B)^2}{|D|}
    \ge e^{-o(M)} .                                                    \tag{7}
~~~

Indeed $`P*1_{-B}`$ has mass at least $P(B)|B|$ on $D$.

For the list in (2), discard any zero polynomials. Set $`A=\sum_\ell\|R_\ell\|_1`$, with coefficient one-norms. By inversion and symmetry, with $X$ of law $P$ and $\zeta=\sum_\ell R_\ell(x)\xi_\ell$,

~~~math
 \|P\|_\infty\,|\{y:R_\ell(x)y\in D\ \text{for all }\ell\}|
     \ge\mathbb E\prod_\ell f(R_\ell(x)X)
     =\int \widehat P(\zeta)\prod_\ell d\omega(\xi_\ell).
~~~

Write $I$ for the sites $i\in[0,N)$ with $i+j\in[0,N)$ for every exponent $j$ used, and $J$ for the remaining sites. As zero is among the exponents, $|J|=\min(s,N)$. Put

~~~math
          Q_I(\zeta)=
          \exp\left(-a\sum_{i\in I}(1-\Re\chi_\zeta(g_i))\right).
~~~

We may discard the $J$ terms in the last integral at cost only $e^{-a|J|}$. Indeed

~~~math
       \widehat P(\zeta)=e^{-a|J|}Q_I(\zeta)
                         \exp\left(a\sum_{i\in J}\Re\chi_\zeta(g_i)\right).
~~~

Both $Q_I$ and the last exponential expand in characters of the tuple of frequencies with nonnegative coefficients. Every character integrates to a nonnegative number against the product measure since the Fourier transform of $\omega$ is $f\ge0$. Thus we can keep just the term of order zero in the expansion of the last exponential.

For $i\in I$, the character $\chi_\zeta(g_i)$ is a product of $A$ complex numbers of modulus one of the form $\chi_{\xi_\ell}(\pm g_{i+j})$, with repetitions given by the absolute coefficients. Telescoping the product and applying Cauchy–Schwarz bounds one minus its real part by $A$ times the sum of one minus the real parts of the factors. For each exponent the shifted indices are distinct in $[0,N)$. Consequently

~~~math
 \sum_{i\in I}(1-\Re\chi_\zeta(g_i))
       \le AN\sum_\ell\|R_\ell\|_1 (1-C(\xi_\ell)),
 \qquad
 Q_I(\zeta)\ge\prod_\ell\widehat P(\xi_\ell)^{A\|R_\ell\|_1}.
~~~

For $A\ge2$ integration and Jensen's inequality bound the product integral below by $\Lambda^{A^2/2}$. For $A=1$ the lower bound $\Lambda$ suffices. Combining with (5) and (7) proves (2). The same proof allows a growing list whenever $A^2\ln(1/\Lambda)=o(M)$.

Use $1$ and the monomial of exponent $-j$ for the intersection in (1). For its last line apply (6) with $U=D$, $W=x^jD$, $V=D\cap x^jD$. Both sets in the numerator have size at most $|D+D|$, using symmetry. There is no union bound over shifts.

## A polynomial in the probability of retaining a term

We transfer (7) to the particular words in (3). We can also use the intersection in (2) with $s=o(N)$. To make this precise, denote the target set by $D_{\ast}$ and take $f_{\ast}(y)=\prod_\ell f(R_\ell(x)y)$, using just $R_1=1$ if $D_{\ast}=D$. We have $0\le f_{\ast}\le1_{D_{\ast}}$ and $f_{\ast}(0)=1$. Its Fourier measure $\omega_{\ast}$ is the law of $\zeta$ under the preceding product measure. In particular,

~~~math
     \Lambda_{\ast}=\int\widehat P^2\,d\omega_{\ast}
           \ge\left(\int\widehat P\,d\omega_{\ast}\right)^2\ge e^{-o(M)}
~~~

by the lower bound for the integral in the proof of (2). This includes growing lists under the same condition on $A$.

For a real $z\in[0,1]$ mark terms of $V$ independently with probability $z$ and call the resulting reading $Y_z$. For an independent variable $X_b$ of law $`P^{*b}`$ put

~~~math
                    H(z)=\mathbb E f_{\ast}(X_b+Y_z).
~~~

It is a polynomial since, conditional on the word, there are $h$ independent marks. We will take $b\ge2$ tending to infinity sufficiently slowly. Jensen's inequality gives

~~~math
          H(0)=\int\widehat P^b\,d\omega_{\ast}
                       \ge\Lambda_{\ast}^{b/2}\ge e^{-o(M)},                 \tag{8}
~~~

where the choice of $b$ requires $b\ln(1/\Lambda_{\ast})=o(M)$.

For every prescribed set $J$ of positions the word satisfies

~~~math
                 \Pr\{J\subseteq\mathrm{supp}\,V\}
                            \le e^{o(M)} a^{|J|} .                   \tag{9}
~~~

The error is uniform. Under the return law weighted by $z_0^{|v|}$, prescribing signs on $J$ costs at most $z_0^{|J|}$. Indeed the partition on the remaining sites at the required target is bounded by the one at zero by nonnegativity of the Fourier factors. The latter is at most $Z(z_0)$ by padding with zeros. Sum over signs, then condition on $\mathcal F$, whose probability is $|\mathcal F|z_0^h/Z(z_0)\ge e^{-o(M)}$.

For complex $|z|\le2$ use the polynomial identity

~~~math
 H(z)=\int \widehat P(\xi)^b\,\mathbb E_V
       \prod_{i\in\mathrm{supp}\,V}
           \big(1+z(\chi_\xi(V_i g_i)-1)\big)\,d\omega_{\ast}(\xi).
~~~

Here the sign of the Fourier argument is immaterial by symmetry of $\omega_{\ast}$. Taking absolute values and expanding a product of nonnegative terms, (9) bounds the inner expectation in modulus by

~~~math
 e^{o(M)}\prod_{i\lt N}(1+2a|\chi_\xi(g_i)-1|)
 \le \exp\left(o(M)+2\sqrt2 M\sqrt{1-C(\xi)}\right).
~~~

The last inequality uses Cauchy–Schwarz. Multiplication by $\widehat P^b$ subtracts $bM(1-C(\xi))$ from the exponent. Maximizing the resulting quadratic in $\sqrt{1-C(\xi)}$ proves

~~~math
                     \sup_{|z|\le2}|H(z)|
                        \le \exp(o(M)+2M/b)=e^{o(M)} .               \tag{10}
~~~

## Interpolating to fair retention

Fix $0<\epsilon\le1/4$. Take $r\ge2$ equally spaced real nodes $t_i$ in $[1/2-\epsilon,1/2+\epsilon]$, including both endpoints. The polynomial interpolating $H$ on these nodes has value at zero bounded in modulus by

~~~math
       \max_i H(t_i)
       \sum_{i=0}^{r-1}\frac{(3/4)^{r-1}}
          {(2\epsilon/(r-1))^{r-1}i!(r-1-i)!}
           \le (C/\epsilon)^r\max_i H(t_i).
~~~

Here $H(t_i)$ is nonnegative. For the error at zero integrate

~~~math
             \frac{H(z)}z\prod_{i=0}^{r-1}\frac{-t_i}{z-t_i}
~~~

around $|z|=2$ with factor $1/(2\pi i)$. The residues give $H(0)$ minus the interpolated value. Thus the error is at most $(3/5)^r\sup_{|z|\le2}|H(z)|$.

By (8) and (10) we may take $r=o(M)$ tending to infinity with the error at most $H(0)/2$. This yields a node with $H(t_i)\ge e^{-o(M)}$ for fixed $\epsilon$. Each marking of the $h$ terms is at most $(1+2\epsilon)^h$ times as probable at this node as at $1/2$. Therefore

~~~math
            \liminf\frac{\ln H(1/2)}M\ge -u\ln(1+2\epsilon).
~~~

Letting $\epsilon$ decrease to zero gives $H(1/2)\ge e^{-o(M)}$. Since $f_{\ast}\le1_{D_{\ast}}$, averaging over $X_b$ proves (4). The choice of the set $D$ preceded the choice of $\mathcal F$.

## How many distinct readings the translate contains

For clarity we give the change of weight in the [half-word moment estimate (2)](the-entropy-of-half-of-a-critical-return.md#proof-of-the-reading-estimate). Let $w_z(y)$ count all signed words of reading $y$, weighted by $z^{|v|}$. Splitting each marked return into its two parts and dropping disjointness gives, for $z>0$,

~~~math
                     \Pr\{Y=y\}\le
                       \frac{w_z(y)^2}{2^h|\mathcal F|z^h}.
~~~

For fixed $r>1$ use $q=2r/(2r-1)$ and $z=z_0/q$. The Hausdorff–Young argument there gives $\sum_y w_z(y)^{2r}\le e^{o(M)}$ using only $\ln Z(z_0)=o(M)$ and $Na^2=o(M)$. Consequently by (3),

~~~math
              \sum_y\Pr\{Y=y\}^r
                  \le \exp(-rh\ln(2-1/r)+o(M)).
~~~

If $T$ is the set of attained readings in a translate realizing (4), Hölder's inequality gives

~~~math
             \liminf\frac{\ln |T|}{M}
                       \ge u\,\frac{r\ln(2-1/r)}{r-1}.
~~~

Taking $r\downarrow1$ proves the claimed lower bound. At $u=1$ apply (1) to the containing translate to obtain the sumset estimate for $T$. These restrictions leave open whether such sets and critical families can coexist as $a\to0$ for the powers in the ordinary growth problem.
