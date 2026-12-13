# How many random pairs of powers give independent binary choices?

Take even $n\to\infty$, $n\le\kappa\ln p$, and $\mathrm{ord}_p(x)>2n$. Draw a uniform perfect matching of the sites $0,\ldots,n-1$, then retain each edge with probability $r$, independently. On each retained edge choose one of its two powers. Call the experiment successful if **all** $`2^{\#\mathrm{retained}}`$ choices give distinct sums in $\mathbb F_p$. Equivalently, the retained differences $x^i-x^j$ are dissociated.

Write $b$ for the largest number of original individual sites on which all binary sums are distinct. One can take $c_0=1/32$. For every $0\le r\le c_0 b/n$ the success probability tends to one, uniformly in these multipliers. This turns a bound on the best original set of positions into a bound for a random set of paired differences, with constant-factor loss in the number of sites. In particular there is a $c_\kappa>0$ such that, at **every** such multiplier, one can take
```math
              r=c_\kappa\left(\frac{\ln\ln n}{\ln n}\right)^3 .
```
There are then $(1+o(1))rn/2$ retained pairs with probability tending to one. The estimate uses the previously proved all-prime lower bound for $b$ at logarithmic width. [All-prime dissociation bound](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

Equivalently one can choose exactly $k=\lfloor c_0 b/4\rfloor$ disjoint pairs uniformly, with no retention parameter in the experiment. Couple this partial matching to the first $k$ edges of a uniform ordering of a full matching. With retention $c_0 b/n$ the binomial number retained exceeds $k$ with probability tending to one, since $b\to\infty$. Failure is monotone as edges are added, so its probability at exactly $k$ tends to zero as well.

## Counting surviving relations by a biased collision

For a matching $M$, order each edge and write $d_e=x^i-x^j$. Let $N$ be the number of **nonzero** signed vectors supported on retained edges with $\sum_e v_e d_e=0$. For $t=2r/(1+2r)$ consider the paired walk which chooses an endpoint with probabilities $q,1-q$, where $2q(1-q)=t$. Use $r\le1/2$. For two independent such choices on a given edge, their oriented difference has probabilities $1-t,t/2,t/2$ at the coefficient values $0,+1,-1$. Since a fixed signed vector survives thinning with probability $`r^{|\mathrm{supp}\,v|}`$, averaging matching and character gives exactly
```math
               1+\mathbb E N=\frac1p\sum_\xi Y_t(\xi),
       \qquad Y_t=(1-t)^{-n/2}A_t .                                    \tag{1}
```
Here $A_t$ is the Fourier eigenvalue of the averaged paired difference walk. A proof that the right side tends to one therefore gives absence of all signed relations with high probability by Markov's inequality. [Matching integral and limiting eigenvalue distribution](the-eigenvalue-distribution-for-one-choice-from-each-random-pair.md)

Let $m=n^{-1}\sum_{j<n} e_p(\xi x^j)$ and $W=n|m|^2$. There are absolute constants $a,B>0$ with
```math
                  \Pr(W>v)\le4e^{-a(b/n)v},\qquad
                  Y_t\le B\exp\!\left(\frac{t}{2(1-t)}W\right)
                        =B e^{r W}                                    \tag{2}
```
for $0\le t\le1/4$ and large $n$. For the first bound, shift a dissociated set of $b$ sites by each of $-(n-1),\ldots,n-1$ and intersect with the original positions, covering each position $b$ times. On a shifted dissociated piece $J$, the exponential moment of $\sum_{j\in J}\Re(e^{i\theta}e_p(\xi x^j))$ is bounded by $(\cosh u)^{|J|}$ at parameter $u$. Expand the product of chord bounds on $[-1,1]$; each nonconstant character has mean zero by dissociation. Hölder on the translated cover gives the exponential moment bound $(\cosh((2n-1)u/b))^{nb/(2n-1)}$ for the full sum. Apply Chernoff to the two real coordinates and their negatives, using $\ln\cosh u\le u^2/2$. The tail is at most $4\exp(-bv/(4(2n-1)))$, which permits $a=1/8$. For the second inequality use the uniformly bounded prefactor in the three-dimensional formula for $A_t$, followed by arithmetic-geometric mean and $\ln(1+s)\le s$. That prefactor is absolute throughout this interval: the localization proof uses only the lower bound $1-2t\ge1/2$, and includes $t=0$ directly.

The choice $c_0=1/32$ ensures that $t\le1/4$ and $2r\le a b/(2n)$. Integrating the first bound in (2) then gives $\sup\mathbb E_\xi Y_t^2<\infty$. Thus the means in (1) can be recovered from weak limits, uniformly along subsequences. If $t\to t_0>0$, the angular central limit and the matching integral give $Y_t\Rightarrow(1-c)\exp(c Z)$ with $c=t_0/(2-t_0)$ and $Z$ of exponential law of mean one. The estimates proving that limit are uniform near $t_0$. Its expectation is one. If $t\to0$, the normalized maximizing product from the integral is between one and $\exp(rW)$ by testing the first axis and using the geometric-mean upper bound. Here $W$ is tight because $\mathbb E W=1$. The tangential determinant tends uniformly to one: the maximizing vector and all the site vectors are within angle $O(\sqrt t)$ of the first axis, so the tangential second moment is $O(t)$. The uniform Laplace estimate now gives $Y_t\to1$ in probability. Every subsequence has a further subsequence of one of these two types, proving $\mathbb E N=o(1)$.

## What retention probability would settle Lehmer?

At reductions of a fixed nontorsion algebraic unit $\alpha$ with $0<H=\ln M(\alpha)<\ln2$, use the natural even width $n=2\lfloor(\log_2p)/2\rfloor$. All width-$`n`$ binary equalities agree with the native ones at large reducing primes by the bound $n^{\deg\alpha}e^{(n-1)H}<p$. At the high-order reductions, for every fixed $r$ in the indicated ranges there is an absolute $c>0$ such that
```math
    r\lt cH \quad\Longrightarrow\quad \Pr(\mathrm{success})\to1,
       \qquad
    r>2H/\ln2 \quad\Longrightarrow\quad \Pr(\mathrm{success})\to0 .
```
The native dissociation density gives $b/n\gg H$ uniformly over these units. In the other direction the number of possible endpoints is at most $\exp(nH+o_\alpha(n))$, whereas the number of possible choices is $2^{\mathrm{Bin}(n/2,r)}$. When $r>2H/\ln2$, the lower binomial tail even bounds the success probability by $e^{-c_{r,H}n}$. The transition is thus located within absolute constant factors of the logarithmic Mahler measure at small measure. The upper bound is vacuous when it exceeds the allowable retention range. [Dissociation density of powers](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Native growth upper bound](https://arxiv.org/pdf/1810.13363#page=1)

Finally take the single preselected prime and multiplier at each even width. Lehmer's conjecture is equivalent to **one absolute $r>0$ for which the random experiment succeeds with probability bounded away from zero at infinitely many even widths**. Indeed a positive ordinary exponent forces $b/n$ to be bounded below by the binomial bound on support size. Conversely, on the asserted infinite subsequence the number of retained edges exceeds $rn/4$ with probability tending to one, so some successful draw has at least that many pairs and forces $K_n(x)\ge2^{rn/4}$. The ordinary exponent on these preselected inputs has limit $`h_*`$; its positivity is equivalent to Lehmer. The proved success theorem has a retention probability that can still tend to zero. [Single-multiplier construction](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md)

The exact bias and retention identity was also checked for 72 individual finite-field matchings by independently enumerating the binary endpoint law and the signed returning vectors. [Exact verification](verify_matching_sphere_integral.py)
