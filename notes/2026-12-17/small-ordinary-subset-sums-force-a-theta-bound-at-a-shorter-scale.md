# Small ordinary subset sums force a large theta average at a shorter scale

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Write

~~~math
 Y_n(x)=\left|\left\{\sum_{j=0}^{n-1}e_jx^j:e_j\in\{0,1\}\right\}\right|,
 \qquad g=\frac{\ln Y_n(x)}{n},\qquad
 \psi(n)=\left(\frac{\ln\ln n}{\ln n}\right)^3,\qquad
 X_n=\frac{n}{\sqrt{\ln n}\,\ln\ln n}.
~~~

For a minimal polynomial $`P`$ of a nontorsion algebraic unit let $`P^{[m]}`$ have its roots raised to the $`m`$th power with multiplicity. Put $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$, where the one-norm sums absolute coefficients. The theta average of the level-two Hecke error is

~~~math
 A(X)=\frac1X\sum_{m\ge1}(2g_m-g_{2m})W(m/X),\qquad
 W(z)=-\frac{d}{dz}\vartheta_4(0,e^{-\pi^2/z^2}).
~~~

**Theorem.** Fix $`B>0`$. On every sequence of eligible prime inputs with $`n\to\infty`$ and $`g\le B\psi(n)`$,

~~~math
 \liminf \frac{\ln(2+A(X_n))}{\ln n}
       \ \ge\ \left(\frac{9}{4B}\right)^{1/3}.                         \tag{1}
~~~

Equivalently, on any sequence of widths with $`A(X_n)\le n^{\sigma+o(1)}`$ for a fixed $`\sigma>0`$, **every** eligible multiplier at **every** prime of these widths satisfies

~~~math
 \frac{\ln Y_n(x)}{n}
       \ \ge\ \left(\frac{9}{4\sigma^3}-o(1)\right)\psi(n).             \tag{2}
~~~

If $`A(X_n)=n^{o(1)}`$, the minimum of $`g/\psi(n)`$ at these widths tends to infinity. The estimates also hold with a finite sum specified below. The scale $`X_n`$ is shorter than the ordinary binary word by a factor $`\sqrt{\ln n}\,\ln\ln n`$. The exponent on the right of (2) still tends to zero for fixed $`\sigma`$.

## Degree forced by a slow input

Set $`v=\ln(1/g)`$ and $`B_0(v)=v^{3/2}/\sqrt{\ln v}`$ for $`v\ge3`$. The all-prime entropy transfer gives a single nontorsion unit of degree $`d`$ and log measure $`H`$ with

~~~math
 H+c_0(d/n)B_0(v)\le g+C e^{-c/g}
~~~

at sufficiently small $`g`$ and sufficiently large $`p`$, with absolute positive constants. Testing that unit at any width $`m`$ gives $`g_m/m\le H+2(d/m)\ln2`$. Consequently, for an absolute $`C_0`$ and $`M=\lceil C_0 n/B_0(v)\rceil`$, every winner at every $`m\ge M`$ has log measure at most $`g+C e^{-c/g}`$. This uses the joint estimate on $`d`$ and $`H`$, so their contributions keep the leading coefficient one. [All-prime entropy transfer, equation (3)](how-far-a-shorter-graeffe-score-controls-an-ordinary-prime-field-subset-sum.md#the-entropy-of-an-initial-segment-of-the-same-word)

Write $`d_m`$ for the degree of any such winner and suppose $`g\le B\psi(n)`$. All these degrees tend to infinity uniformly by bounded-degree finiteness and Kronecker's theorem. Louboutin's lower bound on log measure in degree $`D`$ is $`(9/4-o(1))(\ln\ln D/\ln D)^3`$. For every fixed $`a<(9/(4B))^{1/3}`$ with $`a>0`$, a winning degree at most $`n^a`$ would therefore give log measure at least $`(9/(4a^3)-o(1))\psi(n)`$. The function of $`D`$ in that bound eventually decreases. Since $`C e^{-c/g}=o(\psi(n))`$, this contradicts the upper bound. We have proved

~~~math
                    \inf_{m\ge M}d_m\ge n^{a}
~~~

for all sufficiently large $`n`$ on the sequence. Testing a winner at the doubled width gives $`2g_m-g_{2m}\ge d_m\ln2`$. Thus the degree lower bound passes to every summand past $`M`$. [Louboutin bound in Dubickas and Konyagin, introduction](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1) · [Doubling identity and positivity](a-positive-theta-transform-of-the-actual-hecke-error.md#theta-reciprocity-and-positivity)

## How much of the Gaussian tail is needed

The theta product gives $`W>0`$ on $`(0,\infty)`$, and Jacobi inversion gives $`W(z)\sim z^2 e^{-z^2/4}/\sqrt\pi`$ as $`z\to\infty`$. In particular $`W(z)\ge c_1 e^{-C_1z^2}`$ for all $`z\ge1`$. For $`X\ge2`$, keep just the integers $`m`$ in $`[\max(M,X),\max(M,X)+X]`$. Positivity gives

~~~math
 A(X)\ \ge\ c_2 n^a \exp\!\left[-C_2(1+M/X)^2\right].                  \tag{3}
~~~

On the sequence under consideration $`v\ge3\ln\ln n-3\ln\ln\ln n-O_B(1)`$. Hence
$`M\ll_B 1+n\sqrt{\ln\ln\ln n}/(\ln\ln n)^{3/2}`$. At $`X=X_n`$ the squared ratio is $`O_B(1+\ln n\,\ln\ln\ln n/\ln\ln n)=o(\ln n)`$. The loss in (3) is therefore only $`n^{o(1)}`$. Taking logarithms, then sending $`a`$ to $`(9/(4B))^{1/3}`$, proves (1). If (2) failed by a fixed margin infinitely often, choose $`B`$ strictly between the offending ratio and $`9/(4\sigma^3)`$ along a subsequence and apply (1). Letting $`\sigma`$ tend to zero proves the assertion for subpower averages.

## A finite sum at each width

Set $`b_j=\sum_{m\mid j,\ j/m\ {\rm odd}}(2g_m-g_{2m})`$, the actual Fourier coefficients of the Hecke error. For $`X=X_n`$ and $`N=\lceil4X\sqrt{\ln n}\rceil`$, put

~~~math
 A_n^{\rm fin}=
 \frac{2}{\sqrt\pi X}
 \sum_{j=1}^{N}b_j e^{-j^2/(4X^2)}
                 \left(\frac{j^2}{2X^2}-1\right).
~~~

Differentiating the theta transform gives this formula for $`A(X)`$ with the cutoff removed. One fixed unit bounds $`g_m=O(m)`$, hence $`0\le b_j\ll j(1+\ln j)`$ by the divisor sum. For $`j>N`$, extract a factor $`n^{-7/2}`$ from the exponential, retaining $`e^{-j^2/(32X^2)}`$. Summing the remaining polynomial weights against this Gaussian gives $`O(X\ln(2X))`$ after division by $`X`$, by integral comparison. Thus $`|A_n^{\rm fin}-A(X_n)|=O(n^{-2})`$. Equations (1) and (2) can use this finite sum, with $`2+|A_n^{\rm fin}|`$ in the logarithm. It requires scores through $`2N=O(n/\ln\ln n)`$. This is the largest input width in the finite version, distinct from the Gaussian scale $`X_n`$.

The elementary estimate $`A(X)=O(X)`$ recovers (2) with $`\sigma=1`$. A fixed power saving at these scales gives the larger coefficient in (2) at each corresponding binary width. A fixed positive exponential rate, uniform as $`n`$ tends to infinity, is still open. [Theta transform and its finite-scale benchmark comparison](a-positive-theta-transform-of-the-actual-hecke-error.md)

## The worst prime-field count if the two-scale limit exists

Suppose $`h=\inf_P\ln M(P)=0`$ and the combined doubling and tripling average $`S(X)`$ in the two-height theorem has a finite limit after division by $`X(\ln\ln X)^3/(\ln X)^4`$. Write $`D`$ for the corresponding normalized limiting degree, $`L=\ln2`$, and $`Q=2^{n-1}`$. Then, at **every** sufficiently large binary width, with the error tending to zero as $`n\to\infty`$,

~~~math
 \min_{\substack{Q\lt p\le2Q,\ p\ {\rm prime}
                 \\ x\in\mathbb F_p^\times,\ {\rm ord}_p(x)\ge n}}
          \frac{\ln Y_n(x)}n
       =\left(\frac{LD}{3}+o(1)\right)\psi(n).                           \tag{4}
~~~

For each fixed $`b>0`$, at least $`Q^{1-1/(\ln n)^b}`$ primes in the interval admit a multiplier realizing this asymptotic and having order at least $`p^{1/2-1/(\ln n)^b}`$. These conclusions are conditional on both hypotheses above. [Two-height theorem and normalization of the degree](two-heights-recover-the-minimizing-degree-from-the-actual-theta-averages.md)

In detail, put $`r(t)=\min_P(H_P+d_P L/t)`$ and let $`d(t)`$ be the least degree attaining the minimum. The two-height theorem gives $`r(t)=(LD/3+o(1))\psi(t)`$ and $`d(t)=O(t(\ln\ln t)^3/(\ln t)^4)`$. Also $`D\ge27/(4L)`$. At each eligible input with $`g\to0`$, the joint estimate above gives $`r(n)\le g+Ce^{-c/g}=(1+o(1))g`$, since $`c_0B_0(v)\ge L`$ eventually. Inputs with $`g`$ bounded below already exceed the right side of (4). This proves its lower bound uniformly.

For the upper bound choose $`t=n/(\ln n)^{b+4}`$ and a unit of degree $`d=d(t)`$ attaining $`r(t)`$, with log measure $`H`$. Since $`\psi(t)\sim\psi(n)`$, its native binary word satisfies

~~~math
 n^{-1}\ln Y_n(\alpha)\le H+\frac{d\ln(Cn)}n
             \le r(t)+o(\psi(n)).
~~~

The first inequality is the integral power-basis zonotope bound. Reduction at a degree-one prime can only decrease this support size. Here $`d\ln(2d)+\ln(2n)=o(n/(\ln n)^b)`$. The uniform dyadic prime-ideal estimate with its order sieve supplies at least $`Q\exp[-C'(d\ln(2d)+\ln(2n))]`$ distinct rational primes, each with a reducing root of order at least $`\sqrt p\exp[-C'(d\ln(2d)+\ln(2n))]`$. These satisfy the announced bounds for large $`n`$. Applying the uniform lower bound already proved completes (4). [Zonotope estimate](discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis) · [Uniform prime-ideal estimate and order sieve](the-natural-prime-cycle-minimum-at-almost-every-range-of-ordinary-widths.md) · [Thorner and Zaman, Theorem 1.1](https://arxiv.org/abs/1803.02823)
