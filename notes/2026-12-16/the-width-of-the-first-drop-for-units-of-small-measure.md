# The width of the first drop for units of small measure

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, with degree $d$ and $H=\ln M(P)$. The polynomial $P^{[j]}$ has roots $\alpha_i^j$ with their original multiplicities. Write $L$ for the sum of absolute coefficients and $S_j(P)=2^dL(P^{[j]})$. Let $B$ be the degree-ten Lehmer polynomial, $\tau=M(B)$ and $\lambda=\ln\tau$.

For any sequence of these units with $H\to0$, put $T=d\ln2/\lambda$. Then **both the first width at which $S_j(P)<S_j(B)$ and the last width at which $S_j(P)\ge S_j(B)$ are asymptotic to $T$**. In particular, for every fixed $\epsilon>0$, the benchmark wins strictly at every positive integer $j\le(1-\epsilon)T$, and the competitor wins strictly at every $j\ge(1+\epsilon)T$, eventually. All comparisons use the exact integer scores.

The previous moving-window theorem treats the unrestricted minimum as the score threshold approaches an unattained infimum. It bounds the proportion of surviving indices in every growing window beyond the predicted cutoff, and rules out all survivors beyond twice that cutoff. Here $H\to0$ gives a bound at each individual width, including the last survivor. These are conclusions about a specified competitor. Existence of a nontorsion unit below the benchmark remains open. [Earlier moving-window theorem and its hypotheses](where-the-odd-index-score-selector-ends-in-a-moving-window.md)

## An effective bound for the powered coefficients

Fix $j$, let $R$ be the monic minimal polynomial of $\beta=\alpha^j$, put $e=\deg R$ and $h=jH/d$. The absolute logarithmic Weil height of $\beta$ is $h$, so $\ln M(R)=eh$. Separability and the equal number of extensions of every embedding give $P^{[j]}=R^{d/e}$. For every integer $1\le s\le e$ put $N=e+s$. Then

~~~math
 \frac{\ln L(P^{[j]})}{d}
 \le \frac{\ln(d+1)}{2d}
  +\frac{N\ln N/2+(N-1)eh+
               \sum_{r=0}^{s-1}\ln\binom{N-1}{r}}{se}.                 \tag{1}
~~~

To prove this, evaluate the monomials $1,X,\ldots,X^{N-1}$ at the $e$ roots of $R$. Append $s$ rows consisting of their derivatives of orders $r=0,\ldots,s-1$ evaluated at a common point $w$ of modulus one and divided by $r!$. The absolute determinant of this confluent Vandermonde matrix is $|\operatorname{disc}R|^{1/2}|R(w)|^s$. This follows by coalescing $s$ distinct evaluation points at $w$ after dividing by their mutual Vandermonde product. The divided derivatives introduce no factorial factor. The discriminant is a nonzero integer. An evaluation row at $z$ has Euclidean norm at most $\sqrt N\max(1,|z|)^{N-1}$. The divided derivative row of order $r$ has norm at most $\sqrt N\binom{N-1}{r}$. Hadamard therefore bounds $s\ln|R(w)|$ by the numerator in (1). Parseval and Cauchy–Schwarz give $L(P^{[j]})\le\sqrt{d+1}\sup_{|w|=1}|R(w)|^{d/e}$, proving (1) also when powered conjugates coincide. [Vandermonde product before coalescing the evaluation points](https://dlmf.nist.gov/1.3.E13)

For $\delta=h+\ln(2e)/e$ sufficiently small, take $s=\lceil e\sqrt{\delta/\ln(2/\delta)}\rceil$. The first two terms of the numerator divided by $se$ are $O(\delta e/s)$. Each binomial coefficient in the sum is at most $\binom{N}{s}\le(\mathrm e N/s)^s$ since $s\le N/2$. Thus its contribution is $O((s/e)\ln(2\mathrm e N/s))$. This proves

~~~math
  \frac{\ln L(P^{[j]})}{d}
       \le \frac{\ln(d+1)}{2d}+O\!\left(\sqrt{\delta\ln(2/\delta)}\right).
                                                                          \tag{2}
~~~

There is also a bound in terms of $h$ alone for the last term. The powered unit is nontorsion. Dobrowolski's bound and bounded-degree finiteness give $eh\gg 1/(\ln(4+e))^3$. If $e\le1/h$, this gives $\ln(2e)/e\ll h(\ln(2/h))^4$. For $e>1/h$ the same bound follows from eventual monotonicity of $\ln(2e)/e$. Thus for all sufficiently small $h>0$,

~~~math
  0\le\frac{\ln L(P^{[j]})}{d}
       \le \frac{\ln(d+1)}{2d}
             +O\!\left(\sqrt h\,(\ln(2/h))^{5/2}\right).               \tag{3}
~~~

In particular $jH/d\to0$ implies $\ln L(P^{[j]})=o(d)$ when $d\to\infty$. The finite bound (1) permits minimizing over $s$ directly at a supplied powered degree. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## The first and last comparisons

For every monic polynomial of degree $d$ the root product gives $M(P^{[j]})=e^{jH}$ and
~~~math
                    d\ln2+jH\le\ln S_j(P)\le 2d\ln2+jH.                \tag{4}
~~~
The upper bound multiplies the factors $1+|\alpha_i|^j$, and the lower one uses $M(F)\le L(F)$. Thus $\ln S_j(B)\in[j\lambda+10\ln2,j\lambda+20\ln2]$. In particular $S_j(P)>S_j(B)$ when $j<T-20\ln2/\lambda$. Since $H\to0$ forces $d\to\infty$, the early comparison in the theorem follows.

For $T\le j\le3T$ the height in (3) is $O_\lambda(H)$. Set
~~~math
              u_d=\sqrt H\,(\ln(2/H))^{5/2}+\frac{\ln(d+1)}d.
~~~
On that interval $\ln S_j(P)\le d\ln2+O_\lambda(d u_d)$. Consequently every $j\ge T(1+C_\lambda u_d)$ there beats $B$ strictly for a sufficiently large constant. For $j\ge3T$, (4) proves the strict comparison as soon as $H<\lambda/4$. These bounds give the asserted first and last widths, including the integer rounding error. The upper cutoff has relative error $O_\lambda(u_d)$.

The argument also applies to the threshold $e^{\lambda' j}$ for varying $0<\lambda'\le C$ with $H/\lambda'\to0$. Use $T'=d\ln2/\lambda'$ and $h=O(H/\lambda')$ on $[T',3T']$. All indices through $T'$ survive, and every index beyond $(1+o(1))T'$ fails, uniformly. For the unrestricted minimum $G_j=\min_P S_j(P)$ the same upper cutoff applies whenever a competitor is supplied. If the supplied polynomial minimizes $d\ln2/(\lambda'-H)$ over units with $H<\lambda'$, (4) gives the matching lower cutoff for $G_j$. This last use requires the stated condition on the minimizing unit.

## The level-31 Lambert series at the transition

For a finite comparison use the actual minimum of the benchmark and this one competitor. At each positive $m$ form the bit
~~~math
  c_m=\left(\frac{\min(S_{64m^6}(B),S_{64m^6}(P))}{1024}\right)\bmod 2,
        \qquad K=\left(\frac{d\ln2}{64\ln\tau}\right)^{1/6}.
~~~
Eventually $d>10$, and the division produces an integer. Whenever the competitor wins, its contribution after division is even. For the benchmark the bit equals one precisely at $31\nmid m$. Indeed $L(F)\equiv F(1)\pmod2$, and the two irreducible quintic factors of $B$ modulo two have roots of order 31. A tie cannot change the bit. By the bounds just proved the only possible disagreements with the sharp cutoff $\mathbf1_{31\nmid m,\,m\le K}$ occur at $m=K+O(Ku_d+1)$. Both the first missing positive index prime to 31 and the last retained index are $K(1+o(1))$. [Benchmark factors at two](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

Put $q=e^{2\pi iz}$ and compare with the benchmark weight-two Eisenstein series on $\Gamma_0(31)$,
~~~math
   L_P(z)=\frac54+\sum_{m\ge1}c_m\frac{m q^m}{1-q^m},
   \qquad E(z)=\frac{31E_2(31z)-E_2(z)}{24}
               =\frac54+\sum_{31\nmid m}\frac{m q^m}{1-q^m}.
~~~
Then for $s>0$, locally uniformly,
~~~math
 \frac{L_P(is/(2\pi K))}{E(is/(2\pi K))}
       =\Psi(s)+O_s(u_d+K^{-1}),\qquad
                \Psi(s)=\frac6{\pi^2}\int_0^s\frac{u}{e^u-1}\,du.       \tag{5}
~~~
The implicit constant may be chosen uniformly on each compact subinterval of $(0,\infty)$. Each index in the possible discrepancy interval contributes $O_s(K)$ at this point. Replacing the bit by the sharp cutoff therefore costs $O_s(K^2u_d+K)$. Put $f_s(t)=t/(e^{st}-1)$ with its continuous value at zero. The sharp numerator divided by $K^2$ is $(30/31)\int_0^1 f_s(t)dt+O_s(K^{-1})$ by Riemann summation in residue classes. The denominator divided by $K^2$ is $(30/31)\int_0^\infty f_s(t)dt+O_s(K^{-1})$ by the same argument, using monotonicity and integrability of $f_s$. Expanding $(e^u-1)^{-1}$ and integrating gives $\int_0^\infty u/(e^u-1)du=\pi^2/6$. This proves (5). [Level-31 normalization and modular comparison in mean square](../2026-12-15/how-close-the-first-drop-series-is-to-a-level-31-modular-form.md)

In particular $\Psi(1)\ge6/[\pi^2(\mathrm e-1)]>0$, and $1-\Psi(s)=(6/\pi^2)(s+1)e^{-s}+O((s+1)e^{-2s})$ as $s\to\infty$. This gives a positive radial comparison at the transition and its approach to the modular benchmark above that scale. It evaluates a two-polynomial minimum. Additional competitors can change the unrestricted bits before this transition.
