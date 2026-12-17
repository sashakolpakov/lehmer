# Ordinary cyclic subset growth through 300,000 positions

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y_n(x)`$ count the distinct sums of subsets of the list $`1,x,\ldots,x^{n-1}`$. Then

~~~math
                   n\le300\,000\quad\Longrightarrow\quad Y_n(x)>e^{n/55}.
~~~

The previous unconditional range ended at 17,696. One confluent determinant supplies a height bound decreasing with the degree. Nine power rows supply a support bound increasing with the degree. A tangent to the logarithm combines them over the entire interval. [Earlier bound and the fixed-scale inverse](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

Suppose the stated inequality fails. The fixed-scale inverse supplies a nontorsion algebraic unit $`\alpha`$ of degree $`d<n/316`$ and log Mahler measure $`H<H_0=3/160`$, with $`n^{-1}\ln Y_n(\alpha)\le s=1/55+10^{-7}`$. In particular $`d<950`$.

## A single height bound

There is a nontorsion unit $`\beta`$ of degree $`k\le d`$ and log measure $`H'\le H`$ whose distinct conjugates have no root-of-unity quotient. Indeed, if two conjugates have equal $`l`$th powers, let $`F=\mathbb Q(\alpha^l)`$ and $`e=[\mathbb Q(\alpha):F]>1`$. The relative norm $`b`$ satisfies $`b^l=(\alpha^l)^e`$, so it is nontorsion and has absolute logarithmic height $`e h(\alpha)`$. Its degree is at most $`d/e`$, giving $`\ln M(b)\le H`$. Iterate as long as the degree drops. By the nonreciprocal bound and the reciprocal census through degree 54, $`k\ge56`$. [Degree minima](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

In the confluent determinant inequality use powers and multiplicities

~~~math
\begin{aligned}
j   &=(1,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59),
\\ m_j &=(60,3,5,8,9,10,10,10,9,9,7,6,5,4,2,1).
\end{aligned}
~~~

Write $`T=\sum m_j=158`$, $`U=\sum j m_j=2518`$, $`V=\sum m_j^2=4372`$, and $`B=V/(2TU)`$. With a lower log root discriminant $`\delta`$, the inequality reads

~~~math
 H'\ge A-B\ln k+B(\delta-2.8946),\qquad
 A=\frac{2m_1\sum_jm_j\ln j+V(2.8946-\ln T)+\sum_j C(m_j)}{2TU},
~~~

where $`C(m)=\sum_{i=0}^{m-1}\ln((2i+1)(i!\binom{2i}{i})^2)`$. Here $`A>0.05343`$ and $`0<B<0.005495`$. Unconditionally one may use $`\delta=3.108-8.6k^{-2/3}`$. The latter exceeds $`2.51`$ at $`k=56`$ and $`2.8946`$ at $`k=256`$. For $`56\le k\le256`$ this gives $`H'>0.05343-0.005495(\ln256+0.3846)>H_0`$. Hence $`k>256`$, and

~~~math
                    H\ge H'>0.05343-0.005495\ln d>0.015.
                    \tag{1}
~~~

The final bound uses $`d<950`$. All decimal constants here and below denote rationals. [Confluent determinant inequality and grid volume](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-determinant-with-multiplicities-on-prime-powers-of-the-slope) · [Voutier, discriminant bound in Lemma 4](https://arxiv.org/pdf/1211.3110#page=7)

## The nine-row bound on the original marked unit

Put $`a(t)=(1-e^{-2t})/2`$. The power-row inequality with $`u=9`$ applies to $`\alpha`$ since $`9d\le n`$. The row unit has log measure $`9H`$. Its per-position log support is at least $`a(9H)`$ at every width. With field index $`e\le d`$ and row length $`\lfloor n/(9e)\rfloor`$, at least $`n/9-d`$ row positions count with this rate. The other factor in the power-row bound is $`5^d`$. Thus

~~~math
 s\ge f(H)+\frac dn(\ln5-a(9H)),\qquad f(H)=\frac{1-e^{-18H}}{18}.
~~~

Use $`h=0.015`$ and $`b=e^{-18H_0}>0.713`$. On $`[h,H_0]`$ the derivative of $`f`$ is at least $`b`$, with $`f(h)-bh>0.00244`$. Also $`\ln5-a(9H_0)>1.466`$. Substitution of (1) yields

~~~math
 s>0.00244+0.713(0.05343-0.005495\ln d)+1.466\,d/300000.
~~~

Concavity gives $`\ln d\le \ln804+d/804-1`$. The resulting coefficient of $`d`$ is positive because $`1.466/300000>0.713(0.005495)/804`$. Discard its contribution and use $`\ln804<6.7`$. The constant alone exceeds $`0.01820>s`$, a contradiction. The argument gives a finite width range. [Power-row estimate](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#combining-packets-on-the-original-positions) · [Native binary bound](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)
