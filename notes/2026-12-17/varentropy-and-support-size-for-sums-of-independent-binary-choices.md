# Varentropy and support size for sums of independent binary choices

Let $`G`$ be an abelian group, take $`a_1,\ldots,a_n\in G`$, and write $`X=\sum_i B_i a_i`$ for independent fair bits $`B_i`$. Put $`\mu(x)=\Pr(X=x)`$, $`H=\mathbb E[-\ln\mu(X)]`$, and $`Y=|\{x:\mu(x)>0\}|`$. All logarithms in entropies are natural. There are two inequalities uniform in the group, the sites and their multiplicities.

~~~math
 \mathop{\mathrm{Var}}(-\ln\mu(X))\le 2\sum_{i=1}^n I(B_i;X)\le 2H .
~~~

For every integer $`m\ge1`$, write $`h_m`$ for the entropy of a binomial count with $`m`$ fair trials. Then

~~~math
 \ln Y\le mH+n(h_{m+1}-h_m)\le mH+\frac{n}{m+1},
 \qquad
 \ln Y\le mH+n(\ln2)2^{-m}.                                             \tag{1}
~~~

In particular $`H\ge(\ln Y)^2/(4n)`$ for $`n\ge1`$. The last bound in (1) gives a sharper conversion at small rates. Writing $`h=H/n`$ and $`s=(\ln Y)/n`$, it gives $`s\le h\log_2(1/h)+O(h)`$ as $`h\downarrow0`$. In particular the existence of a positive exponential support rate for any family of power lists is equivalent to a positive Shannon entropy rate for its fair sums.

## Variance of the information

Put $`X_i=X-B_i a_i`$, and let $`\mu_i`$ be its law. At an attained endpoint $`x`$ define $`q_b(x)=\Pr(B_i=b\mid X=x)`$. For fixed values of the other bits with sum $`y`$, the two possible endpoints have information

~~~math
 -\ln\mu(y+b a_i)=-\ln \mu_i(y)+\ln(2q_b(y+b a_i)).
~~~

Apply the Efron–Stein inequality to the function $`-\ln\mu(X)`$ of the independent bits. Its variance is at most the sum of the conditional variances obtained by varying one bit with all others fixed. In the last display the first term is then constant. Bound each conditional variance by the conditional second moment of the last term. Averaging over all bits bounds the variance by $`\sum_i\mathbb E[\ln^2(2q_{B_i}(X))]`$. [Efron–Stein inequality, Stanford course notes](https://theory.stanford.edu/~jvondrak/MATH233-2018/Math233-notes.pdf#page=20)

For a binary probability vector $`(q,1-q)`$, let $`D=q\ln(2q)+(1-q)\ln(2(1-q))`$. One has

~~~math
 q\ln^2(2q)+(1-q)\ln^2(2(1-q))\le2D .
~~~

The two sides agree at $`q=1/2`$. For $`1/2\le q<1`$, the derivative of the right side minus the left side is $`-\ln(q/(1-q))\ln(4q(1-q))\ge0`$. Symmetry and continuity cover all remaining values, with $`0\ln^2 0=0`$. Apply the inequality at each $`X`$ and average. The expectation of $`D`$ equals the mutual information $`I(B_i;X)`$. Finally, independence gives $`\sum_i H(B_i)=H(B_1,\ldots,B_n)`$, and conditional entropy subadditivity gives $`H(B_1,\ldots,B_n\mid X)\le\sum_i H(B_i\mid X)`$. Subtraction yields $`\sum_i I(B_i;X)\le I((B_i)_i;X)=H`$ as claimed.

## From fair entropy to the number of all sums

Choose an endpoint $`U`$ uniformly from the $`Y`$ distinct endpoints and fix one binary representative $`b(U)`$ of each. Take a noise vector with independent identically distributed integer coordinates $`W_i`$, independent of $`U`$. Let $`Z=\sum_i W_i a_i`$. Write $`\nu_b`$ for the law of $`W_i+b`$ for $`b=0,1`$ and $`\rho=(\nu_0+\nu_1)/2`$. If both divergences $`D(\nu_b\|\rho)`$ equal $`\delta`$, then

~~~math
 \ln Y\le H(U+Z)=H(Z)+I(U;U+Z)\le H(Z)+n\delta .                       \tag{2}
~~~

Indeed, conditioning on $`Z`$ gives the first inequality. The conditional law of $`W+b(U)`$ has divergence $`n\delta`$ from $`\rho^{\otimes n}`$ by independence. Averaging over $`U`$ gives the mutual information between $`U`$ and $`W+b(U)`$ plus the nonnegative divergence of its marginal from $`\rho^{\otimes n}`$. Applying the group sum to the noisy vector can only decrease that mutual information.

First take $`W_i`$ to count the ones in $`m`$ independent fair bits. Then $`Z`$ is the sum of $`m`$ independent copies of $`X`$, giving $`H(Z)\le mH`$. The mixture $`\rho`$ is the binomial law of $`m+1`$ fair trials. Reflection exchanges the two shifted laws, so both divergences equal their average, $`h_{m+1}-h_m`$. At a count $`j`$, their likelihood ratios against $`\rho`$ are $`2j/(m+1)`$ and $`2(1-j/(m+1))`$. Both ratios have mean one and variance $`1/(m+1)`$ under $`\rho`$. For a likelihood ratio $`L=d\nu/d\rho`$, Jensen's inequality gives

~~~math
 D(\nu\|\rho)=\mathbb E_\nu\ln L
 \le \ln\mathbb E_\nu L=\ln\mathbb E_\rho L^2 .
~~~

Thus $`\delta\le\ln(1+1/(m+1))\le1/(m+1)`$. For $`Y>1`$, take $`m=\lceil2n/\ln Y\rceil-1\ge1`$. Then $`n/(m+1)\le(\ln Y)/2`$ and $`m<2n/\ln Y`$, proving the quadratic lower bound on $`H`$. If $`Y=1`$ it is immediate.

For the last inequality in (1), take $`W_i`$ uniform on $`\{0,\ldots,2^m-1\}`$. Its binary expansion consists of $`m`$ independent fair bits, so $`Z`$ is the sum of $`m`$ independently sampled copies of $`X`$ scaled by $`1,2,\ldots,2^{m-1}`$, where the scales are successive powers of two. Again $`H(Z)\le mH`$. The likelihood ratio of either shifted uniform law is one at every interior point of its support shared by both laws and two at its one unshared point. Thus $`\delta=2^{-m}\ln2`$ exactly. Applying (2) proves (1). At $`0\lt h<1/2`$, choose $`m=\lceil\log_2(1/h)\rceil`$ to obtain the stated small-rate bound.
