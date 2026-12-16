# Overlap of ordinary subset sums in every non-affine projective coordinate

Let $p$ be prime and $n=\lceil\log_2 p\rceil$. For $x\ne0$ let $S_x\subseteq\mathbb F_p$ be all sums of subsets of the first $n$ powers of $x$. Write $Y_x=|S_x|$ and $g_x=(\log Y_x)/n$ with natural logarithms. For a projectivity $T\in\operatorname{PGL}_2(\mathbb F_p)$ and another nonzero multiplier $y$, count the overlap on the projective line, with $\infty$ outside both original sets.

For every $\epsilon>0$ there is $\delta=\delta(\epsilon)>0$ such that, outside $O_\epsilon(X^\epsilon)$ primes $p\le X$, **every** $x,y$ and **every** $T$ with $T(\infty)\ne\infty$ satisfy

~~~math
 \delta\left(1-\frac{Y_x}{p+1}\right)
 \le \frac{g_x}{2}
  +\left(\sqrt{g_y/2}
    +\sqrt{2-\frac{2|S_x\cap T(S_y)|}{\sqrt{Y_xY_y}}}\right)^2.       \tag{1}
~~~

The same bound with $x,y$ interchanged follows by using $T^{-1}$. In particular, if any non-affine projectivity moves at most a $\delta/64$ fraction of the distinct endpoints outside $S_x$, then $Y_x\ge\exp(c_\epsilon n)$ for an absolute-in-$x,p$ positive $c_\epsilon$. There is no multiplicative order hypothesis. Both the pole and the other coefficients of the projectivity can be chosen after the endpoints are known. For $y=x$ and exact set invariance, (1) gives $g_x\ge\delta(1-Y_x/(p+1))$. For distinct $x,y$ with normalized overlap at least $1-\delta/64$, at least one support grows exponentially.

## Deleting one binary position

The following works for any list of nonzero elements $a_1,\dots,a_n$ in an abelian group. Write $S$ for its subset sums, $Y=|S|$, and $S_i$ for its subset sums after deleting position $i$. Choose the lexicographically least binary word representing each endpoint. After omitting coordinate $i$, the resulting word is the least word for its partial endpoint on the remaining positions. Otherwise replacing those positions by a smaller representation while retaining coordinate $i$ would give a smaller representative of the original endpoint. Thus the set of projected representatives has size at most $|S_i|$.

The discrete Loomis–Whitney inequality applied to the representatives gives $Y^{n-1}\le\prod_i|S_i|$. One direct proof takes a uniform random representative and expands its entropy by the chain rule in the natural order. Each coordinate occurs in $n-1$ projections, and removing a conditioning coordinate can only increase its conditional entropy. Summing the projection entropies gives at least $(n-1)\log Y$. Each is at most $\log |S_i|$. This is the deletion case of the cardinality inequalities for sumsets. [Madiman, Marcus and Tetali, §3.4](https://arxiv.org/abs/0901.0055)

Now $S_i+a_i$ lies in $S\cap(S+a_i)$. Since $1-v\le-\log v$ for $0<v\le1$, it follows that

~~~math
       \sum_{i=1}^n \frac{|S\setminus(S+a_i)|}{Y}
       \le\sum_{i=1}^n \log\frac{Y}{|S_i|}\le\log Y.                  \tag{2}
~~~

In particular one translation moves a fraction at most $(\log Y)/n$. Equation (2) bounds the total over all positions, including repeated values.

## Two parabolics at different fixed points

For each $\epsilon>0$, the strong uniform expansion theorem gives a fixed positive upper spectral gap $\delta\le1$ for the normalized symmetric walk of **every generating pair** of $\operatorname{SL}_2(\mathbb F_p)$, with $O_\epsilon(X^\epsilon)$ exceptional primes up to $X$. The same upper gap holds on mean-zero functions of the projective line. Indeed the action is transitive and its permutation representation embeds in the regular representation by pullback along an orbit map. Use counting measure on the line throughout. [Breuillard and Gamburd, Theorem 1.1](https://arxiv.org/abs/0911.3022)

Choose a site in the $x$ list satisfying (2) with boundary at most $g_x$, and take the corresponding translation $U$. Choose a translation $U'$ likewise for $y$ and put $V=TU'T^{-1}$. They have distinct fixed points $\infty$ and $T(\infty)$. In determinant-one matrix lifts, the powers of each trace-two unipotent form its entire one-parameter subgroup over the prime field. The first subgroup contains all translations, so it can shift the second fixed point to zero. The two resulting subgroups are all elementary upper and lower unipotent matrices, which generate $\operatorname{SL}_2(\mathbb F_p)$ by row reduction. Conjugation by $T$ is valid even if its determinant is a nonsquare.

Let $v=\mathbf1_{S_x}/\sqrt{Y_x}$, $w=\mathbf1_{S_y}/\sqrt{Y_y}$, using the projective action by permuting coordinates. Write $D=\|v-Tw\|_2$, whose square is the radicand involving the normalized overlap in (1). The chosen translations give $\|v-Uv\|_2\le\sqrt{2g_x}$ and $\|w-U'w\|_2\le\sqrt{2g_y}$. Thus $\|v-Vv\|_2\le2D+\sqrt{2g_y}$. For the walk averaging $U,U^{-1},V,V^{-1}$, its Dirichlet form at $v$ equals one quarter of the sum of the two squared movements. Its lower bound from the spectral gap is $\delta(1-Y_x/(p+1))$, proving (1). If $Y_x>(p+1)/2$, its rate is already bounded below at every large $p$. Otherwise the left side is at least $\delta/2$. If both rates were at most $\delta/16$ and the overlap at least $1-\delta/64$, the right side would be at most $5\delta/32$. This proves the positive conclusions.

## Fair endpoint probabilities

Let $\mu_x,\mu_y$ also denote the laws of the endpoints for independent unbiased binary digits in their respective lists, with zero mass at infinity. Put $h_x=H(\mu_x)/n$ and $h_y=H(\mu_y)/n$ for Shannon entropy, and put $v=\sqrt{\mu_x}$ and $w=\sqrt{\mu_y}$ coordinatewise. With the same prime exceptions there is a weighted version

~~~math
  \delta\left(1-\frac{(\sum_z\sqrt{\mu_x(z)})^2}{p+1}\right)
      \le h_x+\big(\sqrt{h_y}+\|v-Tw\|_2\big)^2.                       \tag{3}
~~~

To see this, let $I_i$ be the entropy lost on deleting position $i$. For independent summands this loss is the mutual information of bit $i$ with the full endpoint, since conditioning on the bit leaves a translate of the erased law. Independent bits and conditional subadditivity of their joint entropy give $\sum_i I_i\le H(\mu_x)$. Equivalently the endpoint determines this much total information about all bits, and the sum of the individual mutual informations cannot exceed it.

Choose $I_i\le h_x$ and write $\nu$ for its erased law. Then $\mu_x=(\nu+U\nu)/2$ for the translation $U$ at this site. The mean of the two relative entropies $D_{\rm KL}(\nu\|\mu_x)$ and $D_{\rm KL}(U\nu\|\mu_x)$ is $I_i$. The squared Euclidean distance of square roots of two laws is at most their relative entropy, by $-\log t\ge1-t$. The triangle inequality and squaring therefore give $\|\sqrt\nu-\sqrt{U\nu}\|_2^2\le4I_i$. Averaging both laws with their translates contracts this distance by Cauchy–Schwarz coordinatewise, so $\|v-Uv\|_2\le2\sqrt{h_x}$. Applying the same reasoning at $y$ and using the spectral argument proves (3). The effective size $(\sum\sqrt{\mu_x})^2$ is at most $Y_x$ by Cauchy–Schwarz.

For a concrete self-comparison, (1) and (3) apply to every translated and scaled inversion $z\mapsto b+t/(z-a)$ with $a,b\in\mathbb F_p$, $t\ne0$. The binary endpoints do have an affine symmetry, since complementing every bit reflects an endpoint about half the full sum. To force uniform positive growth from this projective test one still needs a non-affine map with sufficiently large overlap for the remaining multipliers. [Projective cycle tests on ordinary endpoints](a-second-cycle-in-the-projective-graph-of-ordinary-subset-sums.md)
