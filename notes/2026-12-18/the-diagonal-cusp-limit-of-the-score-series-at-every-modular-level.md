# The diagonal cusp limit of the score series at every modular level

Let $G_m$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over monic minimal polynomials of nontorsion algebraic units. The polynomial $P^{[m]}$ has the $`m`$th powers of the roots of $P$, with multiplicity. Write $m_j=64\cdot2^j$, $g_j=\ln G_{m_j}$, $h=\inf_P\ln M(P)$, and let $\tau$ be the Mahler measure of the degree-ten benchmark. A first drop is a strict loss by that benchmark at one of the widths $m_j$. The arithmetic comparison gives a first drop exactly when $h<\ln\tau$. The score bounds give $g_j/m_j\to h$ by testing each fixed polynomial. [First-drop comparison and score bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For $q=e^{2\pi iz}$ let $E(z)=\sum_{n\ge1,\ n\text{ odd}}\sigma_1(n)q^n$, where $\sigma_1$ sums the positive divisors. Complete the actual log scores to a holomorphic series by setting

~~~math
 F(z)=\sum_{j\ge0}g_j E(2^jz),\qquad
 L(z)=\sum_{j\ge0}2^j E(2^jz)=\frac{E_2(2z)-E_2(z)}{24},\qquad
 R(z)=F(z)-64\ln(\tau)L(z).
~~~

The coefficient of $q^{2^j}$ in $F$ is exactly $g_j$. The divisor sums at the other indices supply the modular structure. The ordinary series with coefficients $G_m$ has a separate obstruction to meromorphic modularity. [The completion and the dyadic approximation theorem](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md) · [The raw series](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md)

**Theorem.** On the ray $z=(1+i)y$ one has

~~~math
 \lim_{y\downarrow0} y\,\Re F((1+i)y)=-\frac{4h}{\pi},\qquad
 \lim_{y\downarrow0} y\,\Re R((1+i)y)=\frac4\pi(\ln\tau-h).
 \tag{1}
~~~

If the benchmark persists, $\Re R((1+i)y)$ stays bounded as $y\downarrow0$. After a drop it grows as $4(\ln\tau-h)/(\pi y)$. More generally, if any unit of degree $d$ attains $h$, then $\Re(F-64hL)((1+i)y)=O(d)$ uniformly for $y>0$, with an absolute implied constant.

For every positive integer $N$ let $d_N$ be the distance from $R$ to the holomorphic weight-two forms on $\Gamma_0(N)$, in the norm $`\|B\|_*=\sup_{x\in\mathbb R,\,y>0}y^2|B(x+iy)|`$. Then

~~~math
 \liminf_{N\to\infty}N d_N\ \ge\ \frac4\pi(\ln\tau-h).
 \tag{2}
~~~

The same lower bound holds for the larger approximation space on $\Gamma(N)$. Consequently an independent $o(1/N)$ fit along **any** sequence of levels tending to infinity would exclude a first drop. The converse holds along the powers of two, where the benchmark gives an $O(1/N^2)$ fit. In particular the equivalence with an $o(1/N)$ subsequence survives arbitrary choices of the odd prime factors of the levels. Equations (1) and (2) leave the estimate for the actual minima open.

## Cancellation of the double pole

For real coefficients $a_j$ with $a_j/2^j\to b$, put $A(z)=\sum_{j\ge0}a_jE(2^jz)$. We prove $y\Re A((1+i)y)\to-b/(16\pi)$. The input is the weight-two identity

~~~math
 E(z)=\frac{-E_2(z)+3E_2(2z)-2E_2(4z)}{24},\qquad
 E_2(z)=z^{-2}E_2(-1/z)-\frac{6}{\pi i z}.
~~~

In $E$ the $1/z$ terms cancel. At $z=(1+i)t$ the remaining leading term is a real constant times $1/z^2$, which is purely imaginary. The Fourier expansion of $E_2$ at infinity therefore gives absolute constants $C,c>0$ for which the real kernel $K(t)=\Re E((1+i)t)$ satisfies

~~~math
 |K(t)|\le C t^{-2}e^{-c/t}\quad(0\lt t\le1),\qquad
 |K(t)|\le C e^{-ct}\quad(t\ge1).
~~~

The second estimate uses the original odd Fourier series. These bounds give $\sum_{j\ge0}|K(2^j y)|\ll1$ and $\sum_{j\ge0}2^j y|K(2^j y)|\ll1$ uniformly for $y>0$. Each interval $[2^k,2^{k+1})$, $k\in\mathbb Z$, contains at most one sampled argument. The small and large tails of both dyadic sums are summable. [Weight-two inversion, Grabner](https://www.math.tugraz.at/~grabner/Publications/Kaneko.pdf#page=3)

It follows that $y\Re(A-bL)((1+i)y)\to0$. For large $j$ the coefficients $|2^{-j}a_j-b|$ are uniformly small, and for each of the remaining finitely many terms $2^jy K(2^j y)\to0$. If $|a_j-b2^j|\le B$ for every $j$, the first dyadic kernel bound gives the stronger unscaled error $|\Re(A-bL)((1+i)y)|\ll B$.

Applying inversion to the two terms of $L$ gives, on the same ray as $y\downarrow0$,

~~~math
 L(z)=-\frac{1}{32z^2}+\frac{1}{8\pi i z}
       +O\big(y^{-2}e^{-c/y}\big),\qquad
 y\,\Re L((1+i)y)\longrightarrow-\frac{1}{16\pi}.
~~~

This proves the claim about $A$. Taking $a_j=g_j$ gives (1). If a degree-$`d`$ unit attains $h$, the score inequalities give $0\le g_j-m_jh\le2d\ln2$ for every $j$. This proves the uniform remainder claim, including the benchmark with $d=10$.

## An obstruction that holds at every level

Put $z_\pm=(\pm1+i)/N$. The matrix with rows $(1,0)$ and $(N,1)$ lies in $\Gamma(N)$, sends $z_-$ to $z_+$, and has $(Nz_-+1)^2=-1$. Hence any eligible form $f$ satisfies $f(z_+)=-f(z_-)$. The coefficients of $R$ are real, so $R(z_-)=\overline{R(z_+)}$. Adding the two errors gives the finite-level estimate

~~~math
              N^2\|R-f\|_*\ge|\Re R((1+i)/N)|.
~~~

This proves (2), including for approximants with complex coefficients. For the converse take $N=2^{J+2}$ and truncate $R$ through $j=J$. The result is holomorphic modular of weight two on $\Gamma_0(N)$. If the benchmark persists, then $|g_j-m_j\ln\tau|\le20\ln2$, and the tail in the indicated norm costs $O(\sum_{j>J}4^{-j})=O(N^{-2})$, since $`\|E\|_*=1/64`$. [Modularity and normalization of the odd divisor sum](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md#a-limit-on-the-whole-upper-half-plane)

## A positive gap allows a fixed relative error

A positive uniform gap has a weaker approximation criterion than benchmark optimality. For a trial value $c>0$ let $R_c=F-64cL$ and let $d_N(c)$ be its distance to the weight-two forms on $\Gamma_0(N)$ in the same norm. The proof above with $c$ in place of $\ln\tau$ gives

~~~math
 \liminf_{N\to\infty} N d_N(c)\ge \frac4\pi|h-c|.
~~~

In particular, if a proof gives $N d_N(c)\le\eta$ along any unbounded sequence of levels, then $h\ge c-\pi\eta/4$. Every fixed $\eta<4c/\pi$ gives a positive gap.

Conversely, suppose $h>0$. Choose a positive rational $c$ with $|h-c|<c/\pi$. On the dyadic levels $N=2^{J+2}$, truncate $R_c$ through $j=J$. From $g_j=64\cdot2^j(h+o(1))$ and $`\|E(2^j\cdot)\|_*=4^{-j}/64`$, the tail costs at most

~~~math
 \sum_{j>J}2^{-j}(|h-c|+o(1))=\frac4N(|h-c|+o(1)).
~~~

It follows that $h>0$ is equivalent to the existence of a positive rational $c$ with $\liminf_N N d_N(c)<4c/\pi$. This criterion permits a fixed positive multiple of $1/N$ and requires no prior knowledge of the optimal benchmark.
