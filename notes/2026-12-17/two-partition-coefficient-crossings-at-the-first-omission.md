# Two partition coefficient crossings at the first omission

Let $`G_j`$ minimize $`2^{\deg P}\|P^{[j]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[j]}`$ are the $`j`$th powers of the roots of $`P`$, with multiplicity. Write

~~~math
 A=\{m\ge1:31\nmid m\},\quad S=\{m\ge1:G_{64m^6}/1024\text{ is odd}\},\quad
 p_S(N)=[q^N]\prod_{m\in S}(1-q^m)^{-1}.
~~~

The comparison coefficients $`p_A(N)`$ have generating function $`q^{-30/24}\eta(31z)/\eta(z)`$ with $`q=e^{2\pi iz}`$. One has $`S\subseteq A`$, with equality if the degree-ten benchmark is optimal. A smaller measure makes $`S`$ finite. Write $`M=\min(A\setminus S)`$ in that case, and let $`d`$ be the degree of a winner at $`64M^6`$. The number $`K=|S\cap[M,\infty)|`$ is $`O_\epsilon(Md^{-1/43+\epsilon})`$ for fixed $`0<\epsilon<1/43`$, and $`d`$ tends to infinity uniformly with a late $`M`$. [Score comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Survivor bound](individual-powered-coefficients-and-sixth-power-windows-at-the-first-omission.md) · [Degree bound](the-cubic-asymptotic-for-the-actual-level-31-cusp-coefficient.md#the-winning-polynomial-at-the-first-omission)

Fix $`0<\gamma<1`$. Let $`N_\gamma`$ be the first positive index with $`p_S(N)/p_A(N)\le\gamma`$, and put $`a=\pi\sqrt{(30/31)/6}`$. Then

~~~math
             N_\gamma=(1+o(1))a^2(M/\log M)^2.
~~~

For fixed $`0<\gamma_1<\gamma_2<1`$ the separation of the crossings satisfies

~~~math
 aM\left(\frac1{\sqrt{N_{\gamma_2}}}-\frac1{\sqrt{N_{\gamma_1}}}\right)
   =\log\frac{\log(1/\gamma_1)}{\log(1/\gamma_2)}+o(1).
~~~

The errors are uniform as a hypothetical omission becomes late. The previous half-mass estimate admitted a factor $`(17/6)^{1/3}`$ between its upper and lower constants. The proof uses the uniform approximation to $`p_S(N)/p_A(N)`$ with absolute error $`o(1)`$ as $`N\to\infty`$ by the product of $`1-\exp(-am/\sqrt N)`$ over omitted parts. [Uniform coefficient-to-radius estimate and earlier bounds](../2026-12-16/partition-coefficients-at-the-first-drop-of-the-score.md)

## Location and width of the transition

Let $`u>0`$ be the unique solution of $`\sum_{m\in A\setminus S}e^{-um/M}=\log2`$. The sum decreases from infinity to zero. At $`u'`$ comparable to $`\log M`$ the full eligible tail over $`m\ge M`$ is $`(30/31)(M/u')e^{-u'}(1+O(u'/M))`$ by the geometric series. Removing the first $`K`$ eligible terms minimizes the remaining sum among deletions of $`K`$ terms. Consecutive eligible integers differ by at most two, so at least the fraction $`e^{-2Ku'/M}`$ of the full tail remains. Using $`K=o(M)`$ and $`u'=(1\pm\eta)\log M`$ for each fixed $`0<\eta<1`$ gives $`u\sim\log M`$. More precisely, if $`we^w=(30/31)M/\log2`$ with $`w>0`$, then

~~~math
                 |u-w|\ll (K+1)(\log M)/M.
~~~

Indeed the tail bounds at $`u`$ give $`u+\log u=\log((30/31)M/\log2)+O((K+1)u/M)`$, and the derivative of $`t+\log t`$ is at least one.

At $`u`$ the weights on omitted indices have total mass $`\log2`$ and concentrate on $`m/M=1+o(1)`$. The tail beyond $`(1+\eta)M`$ is $`O(Me^{-(1+\eta)u}/u)=o(1)`$ for each fixed $`\eta>0`$. This remains true after shifting $`u`$ by a bounded amount. Consequently, uniformly for bounded real $`v`$,

~~~math
 \sum_{m\in A\setminus S}e^{-(u+v)m/M}=(\log2)e^{-v}+o(1),\qquad
 \prod_{m\in A\setminus S}(1-e^{-(u+v)m/M})=2^{-e^{-v}}+o(1).
~~~

The error on replacing the log product by the negative sum is bounded by a constant times the sum times the largest weight, which tends to zero. The uniform coefficient estimate gives the same profile for $`p_S(N)/p_A(N)`$ when $`aM/\sqrt N=u+v+o(1)`$. Rounding such an $`N`$ changes $`aM/\sqrt N`$ by $`O((\log M)^3/M^2)`$.

The radius product decreases with $`N`$ and approximates the coefficient ratio with absolute error tending uniformly to zero over selectors. Bounded indices have ratio one for large $`M`$. Hence bracketing each proportion by $`v_\gamma\pm\eta`$, where $`v_\gamma=\log(\log2/\log(1/\gamma))`$, controls its first crossing even if the coefficient ratios oscillate. Sending $`\eta`$ to zero gives $`aM/\sqrt{N_\gamma}=u+v_\gamma+o(1)`$, proving both assertions.

If the winning polynomial improves the logarithmic measure by a fixed positive amount, the score comparison gives $`M\ll d^{1/6}`$. Then $`u=w+o(1)`$, so even the center is determined by $`M`$ to additive $`o(1)`$. These estimates quantify the effect of a first omission on actual partition coefficients. Whether an omission occurs remains open.
