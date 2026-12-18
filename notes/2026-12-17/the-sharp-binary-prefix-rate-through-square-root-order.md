# The sharp binary prefix rate through square-root order

Let $`n=\lceil\log_2p\rceil`$ at a prime $`p`$, let $`r=\mathop{\mathrm{ord}}_p(x)`$, and count the ordinary binary endpoints

~~~math
 Y_n(x)=\left|\left\{\sum_{j=0}^{n-1}\epsilon_j x^j:
                     \epsilon_j\in\{0,1\}\right\}\right|.
~~~

Write $`Y(A)`$ for the number of subset sums of a finite set $`A`$ of complex roots of unity. The constant

~~~math
 \kappa=\inf_{0<|A|<\infty}\frac{\ln Y(A)}{|A|}
       =\lim_{s\ {\rm primorial}}\frac{\ln Y(\mu_s)}s,\qquad
 \frac15\le\kappa\le\frac{e^{-\gamma}}2<\frac{\ln2}{2},
~~~

uses the full group $`\mu_s`$ of $`s`$th roots in its limiting formula. [Native support constant and strict finite margin](the-sharp-root-of-unity-support-rate-for-binary-masks-in-prime-cycles.md)

**Theorem.** Fix any $`\eta(p)\ge0`$ tending to zero. There is a set $`\mathcal G_\eta`$ of relative density one among the primes such that every sufficiently large $`p\in\mathcal G_\eta`$ satisfies

~~~math
 Y_n(x)\ge e^{\kappa n}\qquad
             \bigl(n\le r\le p^{1/2+\eta(p)}\bigr).                     \tag{1}
~~~

On this same set the constant is sharp in every sufficiently large dyad. In fact, for $`X=2^{n-1}`$, there is a prescribed even integer $`q=q_n\in[n,n+\sqrt n]`$ such that $`\gg X/(\varphi(q)(\ln X)^2)`$ primes of $`\mathcal G_\eta\cap(X,2X)`$ admit elements of order $`q`$. Every such element has $`\ln Y_n(x)/n=\kappa+o(1)`$, uniformly. Consequently the minimum of $`\ln Y_n(x)/n`$ over retained primes and eligible elements in that dyad tends to $`\kappa`$. This sharpness concerns the specific density-one set constructed below. The prime progression realizing the upper bound can itself have relative density tending to zero.

## Two exceptional sets

Write $`L=\ln X`$, choose $`\kappa/\ln2<s<1/2`$, and put

~~~math
 B=\sqrt X\exp(-L/\sqrt{\ln L}),\qquad
 Z=(2X)^{1/2+\sup_{X\lt p<2X}\eta(p)} .
~~~

There is an exceptional set $`E_X`$ with $`|E_X|\ll_A X/L^A`$ for every fixed $`A>0`$ such that all other primes in the dyad satisfy (1) for every order $`n\le r\le B`$. Up to $`3n^2`$, the exact lower bound in (1) fails at at most $`X^{\kappa/\ln2+o(1)}`$ primes, by the strict native margin and the norm count for binary representatives. [Prefix estimate at subexponential orders](the-sharp-root-of-unity-support-rate-for-binary-masks-in-prime-cycles.md#transfer-to-every-generator-outside-a-counted-set-of-primes)

For $`3n^2<r\le B`$ use the two quantitative estimates in the square-root collision bound. At threshold $`X^{-s}`$, its averaged resultant estimate (3) removes $`O_s(X^{2s}\ln L)`$ primes. Every remaining large conditional probability is attributed to a single irreducible factor of a nonzero difference of two binary words. The only factors with conditional probability above $`X^{-s}`$ that could contribute are on a list of degree below $`n`$ and bounded Mahler measure. For the nontorsion unit factors the list has size $`\exp(O_s(L/\ln L))`$. The product of their nonzero absolute resultants with $`T^j-1`$, $`1\le j\le B`$, has logarithm at most $`\exp(O_s(L/\ln L))O_s(BL+B^2)`$. A prime seeing any such factor at an order at most $`B`$ divides this product. Dividing its logarithm by $`L`$ costs $`O_A(X/L^A)`$ primes for every fixed $`A`$. Cyclotomic factors cannot contribute at the stated orders. A cyclotomic factor of degree below $`n`$ has conductor $`k\le2n^2<p`$ by $`\varphi(k)\ge\sqrt{k/2}`$, so its roots modulo $`p`$ have exact order $`k`$. Off these exceptions the fair collision probability is at most $`2^{-n}+2X^{-s}`$. Cauchy–Schwarz gives (1) for large $`n`$, since $`s\ln2>\kappa`$. This proves the claimed estimate for $`E_X`$. [Averaged resultant, bounded-measure list and product over orders](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md#two-independent-words-and-their-irreducible-factors)

Let $`F_X`$ consist of primes $`p\in(X,2X)`$ for which $`p-1`$ has a divisor in $`(B,Z]`$. Ford's Theorem 6 for the shift $`-1`$ and Theorem 1(v) give $`|F_X|=o(X/L)`$, since $`B\le\sqrt{2X}`$, $`2B<Z<B^2`$ and $`\ln(Z/B)/\ln B\to0`$. Define $`\mathcal G_\eta`$ dyadically by discarding $`E_X\cup F_X`$. Its complement has relative density zero, and all retained orders up to $`p^{1/2+\eta(p)}`$ are at most $`B`$. It remains to prove that the progression realizing sharpness still has primes outside $`F_X`$. [Ford, *The distribution of integers with a divisor in a given interval*, Theorems 1 and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

## Primes retained in even progressions

Uniformly for even $`2\le q\le2n`$, there are $`\gg X/(\varphi(q)L^2)`$ primes $`p\equiv1\bmod q`$ in the dyad for which $`p\notin F_X`$. We first require $`k=(p-1)/q`$ to have no prime factor below $`z=X^\varepsilon`$, where $`\varepsilon>0`$ is a sufficiently small absolute constant. Denote this property by $`z`$-roughness.

Use the prime sequence in the progression and sieve the events $`\ell\mid k`$ for primes $`\ell<z`$. For squarefree $`d`$, their simultaneous occurrence is precisely $`p\equiv1\bmod qd`$, also when $`(q,d)>1`$. With $`V=\mathop{\mathrm{Li}}(2X)-\mathop{\mathrm{Li}}(X)`$, the main term is $`(V/\varphi(q))g(d)`$ for multiplicative local densities

~~~math
 g(\ell)=
 \begin{cases}1/\ell,&\ell\mid q,\\1/(\ell-1),&\ell\nmid q.\end{cases}
~~~

The residue $`1`$ is coprime to every modulus. Since $`q`$ is even, $`g(2)=1/2`$ and each local factor is positive. The product $`\prod_{\ell<z}(1-g(\ell))`$ is comparable to $`1/\ln z`$ with absolute constants. The ratio to the Mertens product is a product of factors $`1-1/(\ell-1)^2`$ over some odd primes. The same comparison over subintervals gives a uniform dimension-one sieve bound.

For $`D_1=X^{1/3}`$ let $`R_d`$ be the error in this progression count. For any fixed $`A>0`$, Bombieri–Vinogradov in its prime-counting form gives, uniformly for the stated $`q`$,

~~~math
 \sum_{\substack{d\le D_1\\d\ \mathrm{squarefree}}}|R_d|
 \le \sum_{h\le 2nD_1}
 \left|\pi(2X;h,1)-\pi(X;h,1)-\frac V{\varphi(h)}\right|
 \ll_A X L^{-A}.
~~~

The map $`d\mapsto qd`$ is injective, and $`2nD_1<X^{2/5}`$ eventually. The fundamental lemma of sieve theory gives the sifted count as

~~~math
 \frac V{\varphi(q)}\prod_{\ell\lt z}(1-g(\ell))
       \bigl(1+O(e^{-\ln D_1/\ln z})\bigr)+O_A(X L^{-A}).
~~~

Choose $`\varepsilon`$ small enough to make the relative error less than $`1/2`$, and take $`A=5`$. The resulting lower bound is $`\gg X/(\varphi(q)L^2)`$. [Bombieri–Vinogradov, Theorem 17 and the prime-indicator formulation](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) · [Fundamental lemma, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)

Suppose one of these primes has a divisor $`d\mid p-1`$ in $`(B,Z]`$. Then $`a=d/(d,q)`$ divides $`k`$ because $`(a,q/(d,q))=1`$. Both $`a`$ and $`b=k/a`$ are $`z`$-rough, and

~~~math
 B/q\lt a\le Z,\qquad p=1+qab .
~~~

Throughout this range $`a=X^{1/2+o(1)}`$ uniformly. For fixed rough $`a`$, first count all integers $`b`$ in $`((X-1)/(qa),(2X-1)/(qa))`$ such that both $`b`$ and $`1+qab`$ have no prime factor below $`z`$. This includes every required prime. The interval has length $`W=X/(qa)=X^{1/2+o(1)}`$. For each $`\ell<z`$ there are $`\nu(\ell)=1`$ forbidden residues if $`\ell\mid qa`$ and $`\nu(\ell)=2`$ otherwise. In the latter case the residues $`0,-(qa)^{-1}`$ are distinct, and $`2\mid q`$ ensures $`\nu(2)=1`$. By the Chinese remainder theorem the squarefree modulus $`d`$ has remainder $`O(\nu(d))`$ about its expected count $`W\nu(d)/d`$, with $`\nu(d)=\prod_{\ell\mid d}\nu(\ell)`$. At level $`D_2=X^{1/10}`$ the total absolute remainder is

~~~math
 \ll \sum_{d\le D_2}2^{\omega(d)}\ll D_2\ln(2D_2).
~~~

The local densities satisfy the uniform dimension-two upper sieve bound since $`\nu(\ell)\le2`$. Compared with $`\prod_{\ell<z}(1-1/\ell)^2`$, each local factor $`1-\nu(\ell)/\ell`$ is at most its comparison factor for $`\ell\nmid qa`$ and contributes the ratio $`(1-1/\ell)^{-1}`$ for $`\ell\mid qa`$. Since $`a`$ is rough, the exceptional local ratios come only from $`q`$. Thus the fundamental lemma bounds the count by

~~~math
 W\prod_{\ell\lt z}(1-\nu(\ell)/\ell)
     \bigl(1+O(e^{-\ln D_2/\ln z})\bigr)+O(D_2\ln(2D_2))
 \ll \frac q{\varphi(q)}\,\frac{W}{L^2}.
~~~

Here $`\ln D_2/\ln z=1/(10\varepsilon)`$ is fixed and large. The interval length absorbs the absolute remainder uniformly. [Fundamental lemma with a bounded sieve dimension](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)

Finally, on any dyadic interval $`[U,2U]`$ meeting $`[B/q,Z]`$, the dimension-one sieve on integers with local density $`1/\ell`$ bounds the number of rough $`a`$ by $`O(U/\ln z+D_2)=O(U/L)`$. Indeed $`U=X^{1/2+o(1)}`$, each squarefree remainder is $`O(1)`$, and the same level $`D_2`$ applies. Summing reciprocals over these dyads gives

~~~math
 \sum_{\substack{B/q\lt a\le Z\\a\ z\text{-rough}}}\frac1a
       \ll \frac{1+\ln(Zq/B)}{L}=o(1).
~~~

Summing the bound for $`b`$ now costs $`o(X/(\varphi(q)L^2))`$ sifted primes. This leaves the asserted number outside $`F_X`$. Also $`|E_X|\ll X/L^5=o(X/(\varphi(q)L^2))`$, so the same lower bound holds inside $`\mathcal G_\eta`$.

## Attaining the rate

Let $`s_n`$ be the largest primorial at most $`\sqrt n`$ and put $`q=s_n\lceil n/s_n\rceil`$. Then $`s_n\to\infty`$, $`q`$ is even for large $`n`$, and $`n\le q\le n+\sqrt n`$. At each retained prime in the prescribed progression, take any generator $`x`$ of its order-$`q`$ subgroup. Evaluation at $`x`$ maps the native sums at a primitive $`q`$th root onto the residue sums. The $`n`$-site prefix lies inside the full native cycle, which partitions into $`q/s_n`$ cosets of $`\mu_{s_n}`$. Consequently

~~~math
 \kappa
 \le\frac{\ln Y_n(x)}n
 \le\frac qn\,\frac{\ln Y(\mu_{s_n})}{s_n}
 =\kappa+o(1).
~~~

The first inequality follows from (1). The upper estimate is uniform over the chosen primes and generators. This proves sharpness throughout the stated order window.
