# Sparse Salem words at the second-order covering width

Let $`1<\lambda<2`$ be a Salem number, $`O=\mathbb Z[\lambda]`$, $`d=[\mathbb Q(\lambda):\mathbb Q]`$ and $`H=\log\lambda`$. For fixed $`K>0`$ and a proper ideal $`I`$ of finite index $`q`$, let $`n_K(I)`$ be the least width at which the words

```math
 \sum_{j=0}^{n-1} a_j\lambda^j,\qquad
 a_j\in\mathbb Z,\qquad \sum_j |a_j|\le Kn
```

cover $`O/I`$. Put $`s=\lfloor1+H^{-1}\log(1/(\lambda-1))\rfloor`$. **For every $`K>2/s`$ one has, uniformly over ideals of increasing index,**

```math
 n_K(I)=\frac{\log q-d\log\log q}{H}+O_{\lambda,K}(1).
```

The coefficient of $`\log\log q`$ uses the full field degree. This includes every prime field reduction at a root of the minimal polynomial. The sufficient budget satisfies $`2/s\sim2H/\log(1/H)`$ as $`H\to0`$. Counting words gives the necessary budget $`(1-o(1))H/\log(1/H)`$ for any such sequence with this covering width. For native support growth, a single sparse greedy stream already attains the leading constant one. [Native sparse Salem sums](how-sparse-can-a-binary-representative-of-a-salem-sum-be.md)

## Controlling all compact coordinates with two greedy words

For $`y\in[0,1)`$ use the first $`n`$ digits $`b_i=\lfloor\lambda T^{i-1}y\rfloor`$ of the greedy expansion, where $`Ty=\lambda y-\lfloor\lambda y\rfloor`$. Define $`G_n(y)=\sum_{i=1}^n b_i\lambda^{n-i}`$. Then $`0\le\lambda^n y-G_n(y)<1`$. After a digit one the new remainder is less than $`\lambda-1`$, forcing at least $`s-1`$ intervening zeros before the next one. The digit cost is at most $`n/s+1`$. [Parry's greedy expansion](https://doi.org/10.1007/BF02020954)

There is a set $`E_n\subset[0,1)`$ of Lebesgue measure $`1-o_\lambda(1)`$ on which every compact conjugate of $`G_n(y)`$ has size $`o_\lambda(n)`$, uniformly in $`y\in E_n`$. To prove this, the greedy transformation has an invariant probability equivalent to Lebesgue measure and is weakly mixing for that probability. If $`z`$ is a compact conjugate of $`\lambda`$, then $`|z|=1`$ and $`z\ne1`$. For $`f(y)=\lfloor\lambda y\rfloor`$, the normalized compact sum, up to a unit scalar, is the ergodic average of $`f`$ for the isometry $`g\mapsto z^{-1}g\circ T`$ on $`L^2`$. Weak mixing makes its fixed subspace zero. The mean ergodic theorem gives convergence to zero in $`L^2`$, hence in Lebesgue measure by equivalence of the two probability measures. Take a common threshold tending to zero sufficiently slowly for the finitely many compact conjugates. [Dajani, Kraaikamp and Solomyak, *The natural extension of the β-transformation*](https://dspace.library.uu.nl/bitstream/handle/1874/2539/909.pdf#page=1)

For every real $`t`$ with $`|t|\le\lambda^n/2`$ we may choose $`y`$ and $`y+t/\lambda^n`$ both in $`E_n`$ at all sufficiently large $`n`$. The two underlying intervals overlap in length at least one half, and the omitted measure on each tends to zero. The difference of the two greedy words has expanding value within one of $`t`$, contracting value $`O_\lambda(1)`$, and all compact coordinates $`o_\lambda(n)`$. The total digit cost is at most $`2n/s+2`$. The error bounds hold uniformly over $`t`$.

## Representatives of every ideal coset

Use real Minkowski coordinates with a real and an imaginary coordinate for each complex place. Scale the expanding coordinate down by $`\lambda^n`$ and leave all others unchanged. The scaled image of $`I`$ has covolume $`c_\lambda q/\lambda^n`$. For every $`0\ne u\in I`$, the ideal $`(u)`$ is contained in $`I`$, so $`|N(u)|`$ is a positive multiple of $`q`$. It follows that the first minimum in the scaled maximum norm is at least $`c'_\lambda(q/\lambda^n)^{1/d}`$. Minkowski's second theorem now bounds the last minimum, and hence the covering radius, by $`C_\lambda(q/\lambda^n)^{1/d}`$. Thus each coset has an integral representative whose scaled coordinates are bounded by this quantity.

The first and last $`d`$ power columns express this representative using real coefficients of total cost $`O_\lambda((q/\lambda^n)^{1/d})`$. Indeed the first block restricted to the nonexpanding coordinates has full row rank by the power-basis Vandermonde matrix. Its expanding row after scaling tends to zero. In the last block the entries of the nonexpanding rows stay bounded and the normalized expanding row has norm bounded below. A sequence of unit row vectors annihilating both blocks up to $`o(1)`$ would first have its nonexpanding entries tend to zero and then its expanding entry tend to zero. This proves a uniform right-inverse bound for the two blocks at large $`n`$.

Fix $`\eta>0`$ with $`K>2/s+2\eta`$. Take

```math
 n=\left\lceil\frac{\log q-d\log\log q}{H}+D_{\lambda,\eta}\right\rceil .
```

A sufficiently large constant $`D_{\lambda,\eta}`$ makes the endpoint cost at most $`\eta n`$. Round those finitely many coefficients to integers. The remaining element of $`O`$ then has bounded contracting and compact coordinates and expanding coordinate of size $`O_\lambda(\lambda^n)`$. An additional integer coefficient of bounded magnitude at position $`n-1`$ reduces the latter to at most $`\lambda^{n-1}/2`$, preserving the other bounds. Apply the preceding two-word construction to that real coordinate. The final integral error has size $`O_\lambda(1)`$ at the two real places and $`o_\lambda(n)`$ at every compact place. Inverting the fixed power-basis embedding writes it on the first $`d`$ positions with integer coefficients of total cost $`o_\lambda(n)`$. All corrections together fit the budget $`Kn`$. This proves coverage.

Conversely, native words of cost $`Kn`$ lie in a Minkowski box of volume $`O_{\lambda,K}(n^d\lambda^n)`$, with each side length at least one after harmless enlargement. A bounded fundamental cell of $`O`$ bounds the number of points by the same order. Coverage therefore forces $`q\le C_{\lambda,K}n^d\lambda^n`$, giving the matching width lower bound. For the separate budget lower bound, the number of integer words of cost at most $`Kn`$ is at most $`e^{nF(K)}`$, where $`F(K)=\mathop{\mathrm{arsinh}}K+K\mathop{\mathrm{arsinh}}(1/K)`$. This follows by the generating function $`(1+u)/(1-u)`$ for the absolute cost of an integer digit. At the asserted covering width this forces $`F(K)>H`$, since equality gives at most $`O_{\lambda,K}(q/(\log q)^d)`$ words. Since $`F(K)=K\log(1/K)+O(K)`$ near zero, the necessary cost has the claimed leading asymptotic. [Digit and shift costs](the-full-mahler-rate-at-small-total-digit-cost.md#when-shifts-also-count-toward-word-length)

## One greedy word covers almost every residue

For each fixed $`0<\theta<1`$, the least width that reaches a fraction $`\theta`$ of $`O/I`$ has the same second-order formula for **every $`K>1/s`$**. In fact the attained fraction tends to one. Its sufficient cost thus has the optimal leading constant as $`H\to0`$.

To prove this, assign to each residue a representative and endpoint corrections as above. These cost at most $`\eta n+O_\lambda(1)`$ and leave an integral remainder $`y`$ with $`|\sigma_+y|\le\lambda^n/2`$ at the expanding embedding $`\sigma_+`$ and bounded size at every other embedding. Choose one real $`U`$ uniformly on $`[0,1)`$, common to all residues. In the unscaled real embedding space take the vector whose expanding coordinate is $`\lambda^n U`$ and whose other coordinates vanish. Round it in a fixed lattice basis of $`O`$ to an element $`v(U)\in O`$. Its error is bounded in every embedding, uniformly in $`n,U`$.

For each assigned $`y`$, put $`t=\sigma_+y+\lambda^n U`$. Subtract an integer multiple $`a\lambda^{n-1}`$ so that $`w=(t-a\lambda^{n-1})/\lambda^n`$ lies in $`[0,1/\lambda)`$. The integer $`a`$ is bounded in terms of $`\lambda`$. For this fixed residue, $`w`$ is the reduction modulo $`1/\lambda`$ of a uniform variable on an interval of length one. Its density against Lebesgue measure is at most $`\lceil\lambda\rceil`$. Thus $`w\in E_n`$ with probability $`1-o_\lambda(1)`$, uniformly in the original residue and ideal.

On that event $`y+v(U)-a\lambda^{n-1}-G_n(w)`$ is integral, with bounded real coordinates and compact coordinates of size $`o_\lambda(n)`$. Use the first $`d`$ positions for this last correction. A single greedy word and the endpoint corrections now realize the *translated* target at cost at most $`n/s+\eta n+o_\lambda(n)`$. Averaging over $`U`$ supplies one translation for which a fraction $`1-o_\lambda(1)`$ of all targets succeed. Since translation by that same $`v(U)`$ permutes the quotient, this is also the fraction reached by the original word ball. Choose $`\eta<K-1/s`$. The word-count and width lower bounds apply to any fixed positive fraction.

For individual $`\lambda`$ one may replace $`1/s`$ in this argument, and $`2/s`$ in the full-coverage proof, by $`m_\lambda`$ and $`2m_\lambda`$ respectively, where $`m_\lambda`$ is the invariant mean of the first greedy digit. Indeed Birkhoff's theorem allows the good set $`E_n`$ to require simultaneously a digit count $`n(m_\lambda+o_\lambda(1))`$. The spacing bound gives $`m_\lambda\le 1/s`$.

## A single greedy word can have linear compact drift

Choose $`m=s+1`$ and fix one compact conjugate $`z`$. Then $`\lambda^{-1}/(1-\lambda^{-m})<1`$. Every finite binary word whose ones are separated by at least $`m`$ is its own greedy representation: at every skipped power, all following digits together have value strictly below that power by the geometric-series bound. This also puts a word of width $`n`$ below $`\lambda^n`$.

Select exactly the positions $`0\le j<n`$ divisible by $`m`$ with $`\mathop{\mathrm{Re}} z^j\ge1/2`$. The number $`z`$ is nontorsion, so equidistribution of its $`m`$th powers gives $`n/(3m)+o_\lambda(n)`$ selected positions. The compact real part of the resulting greedy word is at least $`n/(6m)+o_\lambda(n)`$. Altering $`o(n)`$ binary digits changes its compact value by $`o(n)`$. Thus a uniform single-greedy-word argument with a finite prefix correction cannot replace the two-word step above. The sharp sufficient leading constant for full ideal coverage remains open here.
