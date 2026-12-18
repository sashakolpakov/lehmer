# A large binary Fourier coefficient forces a small-measure unit at the same multiplier

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, and $W_t=\sum_{j<t}B_jx^j$ for independent fair bits $B_j$. All entropies are in nats. Fix a length $n$, put $H=H(W_n)$, $b=\ln2$, $\eta=0.0012$, and $\rho=b/(b-\eta)$. Define
~~~math
 m=\lfloor H/(b-\eta)\rfloor+1,\qquad w=n-m+1,\qquad
 A(s)=J\big(\sqrt{1-e^{-2s}}\big),\quad
 J(z)=\frac{(1+z)\ln(1+z)+(1-z)\ln(1-z)}2 .
~~~
Use continuous endpoint values for $J$. The function $A$ increases from zero to $b$.

**Theorem.** Suppose $m\le w$ and some nonzero frequency has Fourier magnitude $|\widehat W_n(h)|\ge e^{-1/4}$, where $\widehat W_n(h)=\mathbb E\exp(2\pi ihW_n/p)$. Then a monic integer polynomial $D$ of degree $1\le d\le m-1$ satisfies
~~~math
                D(x)=0 \pmod p,\qquad
           d b+(w-d)A(\ln M(D))\le \rho H.                   \tag{1}
~~~
Here $M(D)$ denotes Mahler measure, with $M(T)=1$. All irreducible factors other than $T$ are unit polynomials. If $\varphi(\mathrm{ord}_p(x))>m-1$, a **nontorsion** unit factor $P$ of $D$ satisfies $P(x)=0\bmod p$. In particular
~~~math
        \deg P\le \frac{H}{b-\eta},\qquad
        A(\ln M(P))\le\frac{\rho H}{w}.
        \tag{2}
~~~
The conclusion holds at each prime under the stated hypotheses. A single large character suffices even when $H/n$ is a small fixed positive constant. The proof uses signed differences of ordinary binary words and the actual character at this prime.

For example, at $n=\lceil\log_2p\rceil$, if $\mathrm{ord}_p(x)>2n^2$, $|\mathrm{supp}(W_n)|\le e^{n/55}$ and the character hypothesis holds, then $x$ is a root of a nontorsion unit polynomial with $\deg P<0.027n$ and $M(P)<1.02$. Indeed $w\ge n-H/(b-\eta)$, and $A(\ln(1.02))\ge(1-1.02^{-2})/2>\rho/(55-1/(b-\eta))$, since $J(z)\ge z^2/2$. For every positive integer $r$, $\varphi(r)^2\ge r/2$ follows by multiplying the prime-power factors.

For all sufficiently large primes the same conclusion holds throughout the order range in the finite-field formulation. Write
~~~math
                r_0(p)=(\log_2 p)\log_2\log_2\log_2 p .
~~~
For $r\ge r_0(p)$ the totient bound $\varphi(r)\ge(e^{-\gamma_{\rm E}}-o(1))r/\ln\ln r$ and eventual increase of $r/\ln\ln r$ imply $\varphi(r)\ge(e^{-\gamma_{\rm E}}/\ln2-o(1))n>n/2$, since $r_0(p)\sim n\ln\ln n/\ln2$. Here $\gamma_{\rm E}$ is Euler's constant. Thus even the full theorem's restriction $m\le w$ suffices for the marked factor to be nontorsion at these orders. [Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=9) · [Original order cutoff, definition before Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## Keeping real observations of ordinary words

For each $h$ with $|\widehat W_n(h)|\ge e^{-1/4}$ take $v_j(h)=\langle hx^j/p\rangle$, the representative in $(-1/2,1/2)$. The cosine product and $-\ln\cos(\pi u)\ge\pi^2u^2/2$ give $\sum_{j<n}v_j(h)^2\le1/(2\pi^2)$. At width $t\le n$, form $V_t$ from all length-$`t`$ consecutive windows of these sequences, over every starting site $0\le i\le n-t$ and observed frequency. Observe
~~~math
                    Z_t=(W_t,V_t B),\qquad B=(B_0,\ldots,B_{t-1})^{\mathsf T}.
~~~
If $r_t$ is the real row rank, then
~~~math
         H(Z_t)\le H(W_t)+\eta r_t,\qquad
         (b-\eta)r_t\le H(W_t),\qquad H(Z_t)\le\rho H.           \tag{3}
~~~
For the first inequality use a row basis. For each basis row $v$, the endpoint determines $v\cdot B$ modulo one because the translated row is the character at frequency $hx^i$. For $Y=v\cdot(B-\mathbf1/2)$ the centered fractional part and the integer $K=\lfloor Y+1/2\rfloor$ recover the real value. Hoeffding's inequality gives $\Pr(|K|\ge j)\le2e^{-4\pi^2(j-1/2)^2}$ for $j\ge1$. Comparing with the law proportional to $e^{-\pi^2|k|}$ bounds $H(K)$ by
~~~math
       \ln\frac{1+e^{-\pi^2}}{1-e^{-\pi^2}}
           +\frac{2\pi^2 e^{-\pi^2}}{1-e^{-8\pi^2}}<0.0012 .
~~~
Summation proves the first bound. For the second keep $r_t$ pivot columns. The exact basis readings distinguish all pivot words. Their endpoint together with the corresponding carries recovers the pivot bits, and the same carry bound applies on these columns. Adding independent bits cannot decrease endpoint entropy, by conditioning on them. This also gives $H(W_t)\le H(W_n)$. [Rank and rounded integer observations](a-degree-independent-loss-before-binary-fourier-phases-can-wrap.md#rank-at-a-fixed-cutoff-and-the-number-of-ordinary-sums)

An exact collision is a pair of distinct words with the same $Z_t$. Its signed difference polynomial $F$ satisfies $F(x)=0\bmod p$ and
~~~math
          (F(S)v(h))_j=0\quad\text{over }\mathbb R
          \qquad(0\le j\le n-t)
~~~
for every observed frequency, with $S$ the forward shift. Both $mb$ and $wb$ exceed $\rho H$, so (3) supplies exact collisions at both widths. Choose one difference $F_0$ at width $m$ and consider all differences at width $w$, changing leading signs to make them monic. The collection includes $F_0$ after padding with trailing zeros, since the longer window allows fewer shifts. Let $D$ be their monic gcd over $\mathbb Q$. Gauss's lemma makes it integral. It divides $F_0$, so $\deg D\le m-1$, and its factors other than $T$ have unit constant term by the first nonzero coefficient of $F_0$.

## Why the gcd is still marked at the original prime

Write $F_i=DC_i$ and $e=\deg C_0$. If $e=0$, the equation for $F_0=D$ already holds at site zero. Otherwise the other $C_i$ generate the unit ideal modulo $C_0$. Reduce their Bézout coefficients to representatives $V_i$ of degrees less than $e$. Then
~~~math
         D=V_0F_0+\sum_{i>0}V_i F_i,\qquad
         V_0=(1-\sum_{i>0} V_i C_i)/C_0,\qquad \deg V_0\le w-2
~~~
over $\mathbb Q$, counting the zero polynomial as having degree $-\infty$. For $i>0$ we have $\deg V_i<e\le m-1=n-w$, while $V_0$ requires at most $w-2\le n-m$ shifts of the shorter $F_0$. Thus $(D(S)v(h))_0=0$ over the reals. Multiplying by $p$ and using the **integral coefficients of $D$** gives $hD(x)=0\bmod p$, irrespective of the denominators in the Bézout identity. A nonzero observed $h$ now gives $D(x)=0$ and in particular $\deg D>0$. If a marked factor is cyclotomic of order $k$, then $\mathrm{ord}_p(x)\mid k$ and its degree $\varphi(k)$ is at least $\varphi(\mathrm{ord}_p(x))$. The totient hypothesis excludes this for every marked factor.

## The measure bound from bits in the quotient

The observation $Z_w$ determines the remainder modulo $D$ of the word polynomial, since every difference in its fiber is divisible by $D$. Thus the entropy of a fair binary sum on $1,T,\ldots,T^{w-1}$ in $\mathbb Q[T]/D$ is at most $\rho H$. Its first $d$ bits give entropy $d b$.

Each subsequent site increases this entropy by at least $A(\ln M(D))$, including for repeated or zero roots. Work with signs by an invertible affine change in the rational space. For $k\ge d$ let $u_j$ be the power-basis vector of $T^j$, $G=\sum_{j\le k}u_j u_j^{\mathsf T}$ and $l=u_k^{\mathsf T}G^{-1}u_k$. The squared length of the projection of the last coordinate vector onto the kernel of the power-basis matrix is $1-l>0$. The least norm of a kernel vector with last coefficient one is $(1-l)^{-1/2}$. Such vectors are exactly the real monic multiples of $D$ of degree $k$. Their coefficient norm is at least $M(D)$ by Jensen's formula, Parseval and the fact that a monic cofactor has measure at least one. Hence $l\ge1-M(D)^{-2}$.

For the sign sum $Y$ through site $k$, the statistic $U=u_k^{\mathsf T}G^{-1}Y$ satisfies $\mathbb E U^2=\mathbb E[U\epsilon_k]=l$. Cauchy–Schwarz gives $\mathbb E[\mathbb E(\epsilon_k\mid Y)^2]\ge l$ (trivially if $l=0$). The entropy gain is the last sign's mutual information with $Y$. It is at least $J(\sqrt l)$ by convexity of $J(\sqrt t)$ in $t$, seen from its nonnegative Taylor coefficients. Summing proves (1). Since $A(s)\le b$ and Mahler measure is multiplicative, (2) follows as well. [Finite leverage bound for the entropy increment](which-ranks-and-angular-spacings-force-escape-at-the-next-power.md#accumulating-the-gain-in-the-ordinary-binary-word)

## A version using only sums of sets

Write $S_n=\mathrm{supp}(W_n)$ and $k=\lceil4\ln p\rceil$. If $k S_n\ne\mathbb F_p$, the nonzero character hypothesis holds automatically. At a missing residue, Fourier inversion for the sum of $k$ independent copies gives $1\le\sum_{h\ne0}|\widehat W_n(h)|^k$. Some magnitude is at least $(p-1)^{-1/k}>e^{-1/4}$.

Thus at the large orders in the example, one of three conclusions holds at **every** prime. The ordinary support exceeds $e^{n/55}$, the sum of $\lceil4\ln p\rceil$ copies of that support fills the field, or the same multiplier is the reduction of a nontorsion unit of degree below $0.027n$ and measure below $1.02$. The last family still requires an exclusion. On the coverage branch the growth rate of the original support remains to be bounded. [Finite-field formulations and quantifiers, Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

### Fewer additions when the ordinary entropy is small

At the natural width $n=\lceil\log_2p\rceil$ the preceding alternative also holds with $k=\lceil C\sqrt{nH}\rceil$ for an absolute $C$. In particular, along any sequence with $H=o(n)$, absence of the polynomial in (1) forces coverage by $o(n)$ copies of the original set. This uses a count of the original fair words through their entropy and an explicit distribution supported on the repeated sumset.

Put $g=H/n$. The square-phase entropy inequality gives an absolute $c_0>0$ such that for **every** nonzero $h$ its row $t_j=\langle hx^j/p\rangle$ with $E=\sum_jt_j^2$ satisfies $\max_j t_j^2\le gE/c_0$. If the large-character hypothesis fails, also $E>1/(4\pi^2)$ for every such $h$. Indeed $E\le1/(4\pi^2)$ would force $|t_j|<1/4$ and then $-\ln\cos(\pi t_j)\le\pi^2t_j^2$ by the second derivative bound on that interval. [Square-phase entropy inequality, equation (1)](the-largest-fraction-of-square-phase-energy-at-an-ordinary-power.md)

Let $a=\lceil g^{-1/2}\rceil+1$. The uniform digit on $`\{0,\ldots,a-1\}`$ has Fourier magnitude bounded by $\exp(-c_1\min(a^2t^2,1))$ at every centered turn $t$, with an absolute $c_1>0$. For $|t|\ge1/a$ the geometric sum gives magnitude at most $1/(2a|t|)\le1/2$. For $|t|\le1/a$, subtract its squared magnitude from one, writing the result as the average of $1-\cos(2\pi(j-l)t)$ over all digit pairs. Restrict to differences with $a/4\le|j-l|\le a/2$. A fixed positive fraction of pairs qualifies for all $a\ge2$, and $1-\cos(2\pi u)\ge8u^2$ for $|u|\le1/2$. This proves the claim.

For one independent uniform digit at each of the $n$ sites, the Fourier bound multiplies. Since each nonzero frequency satisfies
~~~math
      \sum_j\min(a^2t_j^2,1)
         \ge \min\big(a^2E,E/\max_jt_j^2\big)
         \ge \min\big(1/(4\pi^2),c_0\big)/g ,
~~~
its magnitude is at most $\exp(-c_2/g)$. Sum $\lceil2g\ln p/c_2\rceil$ independent copies of this digit word. The product bound is now at most $p^{-2}$ at every nonzero frequency. Inversion assigns positive probability to every residue. The resulting sums lie in $kS_n$ for $k=(a-1)\lceil2g\ln p/c_2\rceil$, because every digit in $[0,a-1]$ is a sum of $a-1$ binary digits. Finally $g\le\ln2$, $H\ge\ln2$ by the first bit, and $\ln p\asymp n$. Hence $`k\ll\sqrt g\,n=\sqrt{nH}`$. Increasing $k$ preserves coverage because $0\in S_n$. This proves the assertion.

## What one prime forces at other primes

Suppose that at one sufficiently large prime in the range $\mathrm{ord}_p(x)\ge r_0(p)$ we have $|S_n|\le e^{n/55}$ and $\lceil4\ln p\rceil S_n\ne\mathbb F_p$. Then for every fixed $B>0$ there is a set of primes $q$ of positive relative lower density with a multiplier $y$ of order at least $r_0(q)$ such that, writing $N=\lceil\log_2 q\rceil$,
~~~math
             \big|\lfloor(\ln q)^B\rfloor\, S_N(y)\big|<1.02^N .
~~~
Indeed the unit $\alpha$ just extracted has $M(\alpha)<1.02$. At a fixed algebraic unit, the number of distinct values of length-$`N`$ words with digits between zero and $k$ is at most $C_\alpha(kN)^{C_\alpha}M(\alpha)^N$. For polylogarithmic $k$ the strict measure margin absorbs the fixed polynomial factor. Reduction only decreases this number. Completely split primes of the splitting field of $\alpha$ have positive density. In a dyad $(X,2X)$ exclude prime factors of the nonzero norms of $\alpha^j-1$ for $j\le\lceil r_0(2X)\rceil$. Their total logarithm is at most $\sum_j((\deg\alpha)\ln2+j\ln M(\alpha))=(\ln X)^{2+o(1)}$, so the exclusions have relative density zero. All remaining split primes have the claimed order. The positive density can depend on the original witness. [Native digit counts and split-prime argument, Lemma 5 and its application](https://arxiv.org/pdf/1810.13363#page=4)

In particular, a positive uniform measure gap is equivalent to the following statement using only subsets of one cyclic group at a time. For some $\delta>0$, every sufficiently large prime and every multiplier of order at least $r_0(p)$ satisfy
~~~math
             |S_n|>e^{\delta n}\quad\text{or}\quad
                         \lceil4\ln p\rceil S_n=\mathbb F_p .
~~~
Under a log measure gap $h>0$, choose $\delta>0$ small enough that $m\le w$ and $\rho\delta/(1-\delta/(b-\eta))<A(h)$ whenever $H/n\le\delta$. Failure of both conclusions contradicts (2). Conversely, with no gap choose a fixed nontorsion unit with log measure below $\min(\delta,b)$. The same digit-count and split-prime argument violates both conclusions on a positive-density set of primes. This proof also gives the equivalent version in which the disjunction is required only on a density-one set. Proving the disjunction for some fixed $\delta$ remains open.
