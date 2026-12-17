# Entropy gained by doubling a block of ordinary binary powers

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$. Write $`h_m`$ for the Shannon entropy in nats of the sum of independent fair bits times $`1,\alpha,\ldots,\alpha^{m-1}`$, and $`Y_m`$ for the number of distinct values. Let $`\rho=\max_\sigma|\sigma(\alpha)|`$ be the house. For an absolute $`c>0`$ and every $`m\ge d`$ we have

~~~math
 h_{2m}-h_m\ \ge\ \tfrac d2\log2+c m\min(1,\log\rho).
 \tag{1}
~~~

In particular at $`n=2^j d`$, for an absolute $`c'>0`$,

~~~math
 Y_n\ \ge\ 2^d (n/d)^{d/2}\exp\!\big(c'(n-d)/d\big).
 \tag{2}
~~~

The first term of (1) comes from a residue shared by two observations of the same pair of words. Their remaining dependence gives the second term, even when the latter is much smaller than the first. Iteration sums the two contributions with no loss per scale. For a Salem unit the house equals the Mahler measure. More generally if at most $`r`$ conjugates expand, $`\log\rho\ge r^{-1}\log M(\alpha)`$. The linear rate in (2) still depends on degree. [Earlier entropy bounds for many independent power bases](../../research/lehmer-mahler-measure/entropy-power-growth-from-independent-binary-bases.md)

## Shared parity and the covariance of two blocks

Use integral power-basis coordinates on $`O=\mathbb Z[\alpha]`$. Let $`U,V`$ be independent width-$`m`$ endpoints and $`T`$ be multiplication by $`\alpha^m`$. Set $`P=U+TV`$ and $`M=U-TV`$. Both have entropy $`h_{2m}`$ by bit complementation and jointly they determine both inputs. Their common parity $`R`$ modulo $`2O`$ is uniform on $`2^d`$ residues and independent of each input separately, since the first $`d`$ bits of each block are uniform modulo two and $`T`$ is invertible there. The entropy identity is therefore

~~~math
             2(h_{2m}-h_m)=I(P;M)=d\log 2+I(P;M\mid R).
 \tag{3}
~~~

There is a quantitative matrix bound. Write $`\Sigma=\mathrm{Cov}(U)`$, $`\Omega=\Sigma+T\Sigma T^\top`$, and let $`s_i`$ be the singular values of $`\Sigma^{-1/2}T\Sigma^{1/2}`$. Then

~~~math
 I(P;M\mid R)\ \ge\ c_0\sum_{i=1}^d\tanh^2(\log s_i),
 \qquad c_0=\tfrac18+\tfrac12\log(15/16)>0 .
 \tag{4}
~~~

Indeed center the two outputs and apply $`\Omega^{-1/2}`$ to get $`X,Y`$. At each parity the means vanish. Every centered fair block satisfies $`\mathbb E e^{v^\top(U-\mathbb EU)}\le e^{v^\top\Sigma v/2}`$ by the bound on the hyperbolic cosine. Conditional Cauchy–Schwarz using the two unchanged block marginals gives $`\mathbb E(e^{v^\top X}\mid R),\mathbb E(e^{v^\top Y}\mid R)\le e^{\|v\|^2}`$. Set

~~~math
 B=\Omega^{-1/2}(\Sigma-T\Sigma T^\top)\Omega^{-1/2}.
~~~

For the product of the two conditional marginal laws, $`\mathbb E e^{u X^\top B Y}\le\det(I-4u^2B^2)^{-1/2}`$ for $`0<u<1/2`$. First integrate in $`Y`$ to get $`e^{u^2\|BX\|^2}`$, write this as $`\mathbb E_G e^{\sqrt2u G^\top BX}`$ with a standard Gaussian $`G`$, and use the bound on $`X`$. Under the true joint law, averaging $`\mathbb E(X^\top B Y\mid R)`$ gives $`\mathrm{tr}(B^2)`$, since $`\mathbb E XY^\top=B`$. The variational bound for relative entropy at $`u=1/8`$ now gives $`I(P;M\mid R)\ge c_0\mathrm{tr}(B^2)`$. Here $`|\lambda_i(B)|\le1`$ and $`\log(1-4u^2 z)\ge z\log(1-4u^2)`$ on $`0\le z\le1`$. The generalized eigenvalues of the pair $`(\Sigma-T\Sigma T^\top,\Omega)`$ are $`(1-s_i^2)/(1+s_i^2)`$, giving (4). In particular $`s_{\max}\ge\rho^m`$ by the spectral radius.

## Information in one expanding conjugate

Choose $`z=\sigma(\alpha)`$ of absolute value $`\rho>1`$. Put $`s=\max(1,\lfloor1/\log\rho\rfloor)`$, and let $`Q`$ round down real and imaginary coordinates in the complex plane in units of $`\sqrt s`$. We claim that

~~~math
                    I(P;M\mid R)\ \ge\ c_1 m/s-C_1                  \tag{5}
~~~

with absolute constants. Write $`A=z^{-m}\sigma(U-\mathbb EU)`$, $`W=\sigma(V-\mathbb EV)`$, where the embeddings of the centered variables are understood by real linearity in power-basis coordinates. The two observed complex values, after centering and scaling, are $`A+W`$ and $`A-W`$. Importantly $`W`$ is independent of the shared parity. Geometric summation gives $`\mathbb E|A|^2\le1/(4(\rho^2-1))\le Cs`$. The integer vectors

~~~math
      Q(A+W)-Q(W),\qquad Q(A+W)+Q(A-W)
~~~

have uniformly bounded second moments, since rounding changes each scaled coordinate by less than one and the $`W`$ terms cancel. Each has bounded entropy, by comparison to the fixed mass function proportional to $`e^{-\|v\|^2}`$ on $`\mathbb Z^2`$. Thus $`H(Q(A+W)\mid R)\ge H(Q(W))-O(1)`$ and $`H(Q(A+W)\mid R,Q(A-W))=O(1)`$. Data processing proves (5) once we show $`H(Q(W))\ge c_1m/s-O(1)`$.

Consider a fresh $`s`$-site packet. All coefficients $`1,z,\ldots,z^{s-1}`$ have absolute values in $`[1,e]`$. Draw two independent values of this packet and let their difference be $`D`$. Then $`\mathbb E|D|^2\asymp s`$ and $`\mathbb E|D|^4\ll s^2`$ with absolute constants. For the second estimate expand the fourth power in centered independent digit differences. Only terms in which every index appears at least twice survive. The second-moment inequality applied to $`|D|^2`$, followed by Markov's upper bound, gives absolute $`a,b,\gamma>0`$ such that $`a\sqrt s\le |D|\le b\sqrt s`$ with probability at least $`\gamma`$.

Choose a fixed integer $`L`$ so large that $`K=e^{L/2}`$ satisfies $`b/(K-1)<a/2`$ and $`Ka/2>2`$. For the original $`m`$-site word use every complete packet of length $`s`$ starting at $`Ls,2Ls,\ldots`$. Successive scale factors grow by $`\rho^{Ls}\ge K`$. Realize each packet as a fair choice between two independent draws. Reveal the draws, all bits outside these packets, and the choices for packets whose two draws fail the separation test. For any two different choices on the good packets, the largest differing start $`j`$ contributes at least $`a\sqrt s\,\rho^j`$ to the distance before the earlier differences are added. All earlier contributions together have modulus at most $`b\sqrt s\,\rho^j/(K-1)`$. Thus the endpoint distance exceeds $`2\sqrt s`$ and the quantized endpoints differ. This argument is unchanged by centering. The remaining choices give one fair bit of conditional entropy each, with expected number at least $`\gamma(m/(Ls)-2)`$. This proves (5).

By Dimitrov's house theorem, $`m\log\rho\ge(\log2)/4`$ whenever $`m\ge d`$. Since $`m/s\ge m\min(1,\log\rho)`$, (5) gives a positive constant multiple of $`m\min(1,\log\rho)`$ when that quantity exceeds an absolute threshold. For smaller values, (4) gives the fixed positive bound $`c_0\tanh^2((\log2)/4)`$ from the largest singular value alone. Reducing the absolute constant joins the two regimes and proves (1) by (3). Sum (1) at $`d,2d,\ldots,n/2`$, use $`h_d=d\log2`$, $`\min(1,\log\rho)\ge(\log2)/(4d)`$, and $`Y_n\ge e^{h_n}`$ to obtain (2). [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

At $`m=d`$ there is an extensive surplus throughout a matrix class. In power coordinates $`\Sigma=I/4`$. Every column of the integer matrix $`T`$ has squared norm at least two. A signed coordinate vector would give $`\alpha^{d+j}=\pm\alpha^i`$ with $`0\le i,j<d`$, impossible at a nontorsion unit. Hence $`\sum_i(s_i^2-1)\ge d`$. If $`\|T\|_{\mathrm{op}}\le K`$, Cauchy–Schwarz applied to the positive terms gives $`\sum_i\tanh^2(\log s_i)\ge d/(1+K^2)^2`$. Formula (4) then gains a constant times $`d`$ beyond the parity term for each fixed $`K`$.

All of these finite-width bounds apply unchanged to a root $`x`$ of the minimal polynomial modulo $`p`$ if the binary equality partition through the stated width $`N`$ agrees with the native partition. For example $`p>N^d M(\alpha)^{N-1}`$ suffices, since each signed difference of width $`N`$ with nonzero native value has absolute norm at most the right side. Any extra modular equality would force that norm to be divisible by $`p`$. A uniform exponential bound over all multipliers and unbounded degrees remains open.
