# The spectral gap of the reflected link on a wrapped interval

Let $`p`$ be an odd prime and $`A=\{0,\ldots,m-1\}\subseteq\mathbb F_p`$, with $`4\le m\le p<2m`$. Choose a uniform ordered triple of distinct sites $`(a,b,c)`$ in $`A`$ and a uniform sign. The law of the directed edge from $`\pm(a-b)`$ to $`\pm(c-b)`$, using the same sign, defines the weighted reflected link. Let $`\lambda`$ be the first nonzero normalized Laplacian eigenvalue. Put
```math
        h=2m-p,\qquad
        \eta=\frac{p^2(h^2-1)}{m^2(m^2-1)} .
```
Then
```math
       \frac{m}{3(m-2)}\,\eta
       \ \le\ \lambda-\frac12
       \ \le\ \frac{m}{2(m-2)}\,\eta .
```
When $`h=o(m)`$ the upper bound gives the leading term, with relative error $`O(h/m)`$. For $`h>1`$ the only real Freiman homomorphisms are constant. Indeed the unit increments force every such map to be affine on the integer interval, and two differences separated by $`p`$ then force its slope to vanish. Thus the excess above Żuk's threshold can tend to zero even when every unit odd link function has distance one from the space of exact half-eigenfunctions. [General half-eigenspace identity](the-half-eigenspace-of-the-binary-subset-sum-link.md).

## The spectrum on integer differences

Use the uniform Hilbert space of ordered pairs of distinct sites. The pair walk keeps one uniformly chosen endpoint and changes the other uniformly to a new site distinct from both. On odd pair functions its adjacency is
```math
       -\frac{1}{m-2}I+\frac{m}{2(m-2)}P_- ,
```
where $`P_-`$ projects onto gradients $`g(a)-g(b)`$. On centered even functions it is $`-I/(m-2)+P_+/2`$, where $`P_+`$ projects onto sums $`g(a)+g(b)`$ of centered endpoint values. These formulas follow by summing over the two choices of fixed endpoint. Conditional expectation onto the observed difference compresses this walk to the reflected link. First observe the integer difference.

For a centered endpoint function write $`G_j=\sum_{i=0}^{j-1}g(i)`$, so $`G_0=G_m=0`$. Only the part of $`g`$ odd about the midpoint contributes to the conditional expectation of a gradient. For this part $`G_{m-j}=G_j`$, and the mean gradient at positive difference $`j`$ is $`-2G_j/(m-j)`$. Its conditional expectation therefore captures the following fraction of the squared pair norm.
```math
       2\,\frac{\sum_{j=1}^{m-1}G_j^2/[j(m-j)]}
                   {\sum_{j=0}^{m-1}(G_{j+1}-G_j)^2}.
```
For an endpoint sum only the even part of $`g`$ contributes. Then $`G_{m-j}=-G_j`$, the mean at a positive difference is also $`-2G_j/(m-j)`$, and the displayed fraction acquires a factor $`m/(m-2)`$. This factor is the ratio of the squared gradient and sum norms for centered $`g`$.

In the inner product with weight $`1/[j(m-j)]`$, the Dirichlet operator $`j(m-j)(2G_j-G_{j+1}-G_{j-1})`$ is self-adjoint, with quadratic form equal to the denominator. Sampling the polynomials vanishing at both $`0,m`$ of degrees at most $`m`$ gives every vector on the interior sites, by interpolation. The operator preserves the degree filtration and acts on the leading term of degree $`t`$ by $`t(t-1)`$. Thus its eigenvalues are $`t(t-1)`$, $`2\le t\le m`$. Reflection about $`m/2`$ has sign $`(-1)^t`$ on the corresponding simple eigenspace.

For gradients the $`t=2`$ vector is the affine slope. Every endpoint gradient perpendicular to it has captured fraction at most $`1/6`$, since the next symmetric degree is four. The same bound holds for the projection of an integer-difference function perpendicular to the slope onto the gradients, since the conditional-expectation map and its adjoint have the same nonzero singular values. For centered even endpoint sums the captured fraction is at most $`m/[3(m-2)]`$, from $`t=3`$. Thus the integer-difference link has odd adjacency eigenvalue $`1/2`$ on the slope, odd adjacency at most $`(m/12-1)/(m-2)`$ on its orthogonal complement, and centered even adjacency at most $`(m/6-1)/(m-2)`$.

## Identifying differences modulo the prime

Let $`v`$ be the integer difference $`a-b`$ normalized to unit pair norm. Write $`\Pi`$ for conditional expectation given the difference modulo $`p`$. The squared norm of the unnormalized integer difference is $`m(m+1)/6`$. At an ambiguous residue the two integer differences are separated by $`p`$ and have multiplicities $`j,h-j`$, once for each $`1\le j<h`$. Conditional variance gives
```math
       1-\|\Pi v\|^2
       = \frac {p^2\sum_{j=1}^{h-1}j(h-j)/h}
               {m(m-1)\,m(m+1)/6}
       =\eta .
```
Every unit function of the modular difference has squared projection onto $`v`$ at most $`1-\eta`$. The preceding integer spectrum bounds the odd excess below by $`5m\eta/[12(m-2)]`$ and the even excess below by $`m/[3(m-2)]`$. This gives the claimed lower bound because $`\eta\le1`$. For the upper bound test the normalized projection $`\Pi v/\|\Pi v\|`$. Its squared projection onto the whole gradient space is at least $`1-\eta`$. If $`\eta=1`$, any nonzero odd direction function gives the same upper bound from the pair walk's bottom eigenvalue.

To obtain the leading constant, work in the endpoint gradient space $`V`$. Let $`K_0`$ and $`K`$ be the positive operators whose quadratic forms at $`G\in V`$ are the squared errors of conditional expectation on the integer and modular differences, respectively. Put $`D=K-K_0`$. The nested projections give $`D\ge0`$, and $`\langle v,Dv\rangle=\eta`$. Only ambiguous pairs contribute. Each site has at most $`2h`$ partners among them. Applying $`|g(a)-g(b)|^2\le2|g(a)|^2+2|g(b)|^2`$ and dividing by the total squared gradient $`2m\sum |g(a)|^2`$ for centered $`g`$ proves $`\|D\|\le4h/m`$. For any unit $`G=sv+w`$, $`w\perp v`$, the integer spectral estimate and positivity give
```math
     \langle G,KG\rangle
       \ge |s|^2\eta-2|s|\sqrt{\eta\,\|D\|}\,\|w\|
                          +\tfrac56\|w\|^2 .
```
Completing the square bounds the smallest eigenvalue of $`K`$ below by $`(1-O(h/m))\eta`$ when $`h/m`$ is small. Testing $`v`$ gives the upper bound $`\eta`$. By equality of the nonzero singular values in the two directions, the odd link excess is $`m/[2(m-2)]`$ times that smallest eigenvalue. The even excess is bounded away from zero. This proves the asymptotic formula.

For this interval, adding arbitrarily weighted tests of the new four-point relations alone also has a quantitative limitation. A relation $`a+b=c+d+p`$ has $`c,d\le h-2`$ and $`a,b\ge m-h+1`$. Set the centered integer affine function to zero on the first and last $`h`$ sites and retain it on the other sites. Every modular relation with a genuine wrap now has zero defect, including after exchanging its two sides. The squared pair-norm change of the gradient from the original affine function is an $`O(h/m)`$ fraction of the squared affine norm. Since the original slope has zero integer-difference defect, the modified gradient, after normalization, has integer-difference conditional variance $`O(h/m)`$ when $`h=o(m)`$. Adding any nonnegative combination of the squared wrap defects to this variance leaves that bound intact. This conclusion uses the original uniform pair norm on gradients. Here $`A-A=\mathbb F_p`$, so filling every translation triangle on the available directions instead yields the complete graph on $`p-1`$ vertices, of gap $`(p-1)/(p-2)`$. It uses relations beyond four-point equalities on the interval. [Completion on the translation subgroup](weighted-triangle-links-for-affine-translations-and-their-growing-word-cost.md).

## High-order binary powers

Take $`m=2^n`$ and $`x=2`$. Then $`A`$ is the binary subset-sum support of the first $`n`$ powers of $`x`$. For every sufficiently large $`n`$ there are primes with
```math
       \mathrm{ord}_p(2)\gg p^{21/80},\qquad
       n=\lceil\log_2 p\rceil-1,\qquad
       0\lt\lambda-\tfrac12\asymp p^{-19/20}.
```
To see this put $`Y=2m`$, $`Z=Y-2Y^{21/40}`$ and use $`[Z,Z+Z^{21/40}]`$. Baker, Harman and Pintz prove on the last page of their paper that this interval contains $`\gg Y^{21/40}/\log Y`$ primes. The log of the product of $`2^j-1`$ for $`j\le cY^{21/80}`$ is $`O(c^2Y^{21/40})`$. Each excluded prime contributes $`\gg\log Y`$, so small absolute $`c>0`$ leaves a positive proportion. For these primes $`h\asymp Y^{21/40}`$, and the two-sided estimate gives the result. This example occurs at the first strict length. At the preceding width, distinct integer differences stay distinct modulo $`p`$ and the slope survives. [Baker, Harman and Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31). [Exact finite checks](verify_wrapped_interval_link.py).
